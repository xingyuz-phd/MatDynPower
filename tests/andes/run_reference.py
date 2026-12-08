"""Independent ANDES trajectories for the two original-load case39 examples."""

import argparse
import csv
import hashlib
import json
import re
import tempfile
from collections import Counter, defaultdict
from importlib.metadata import version
from pathlib import Path

import andes
import numpy as np


DATA = Path(__file__).resolve().parents[2] / "examples" / "case39" / "data"
RAW = DATA / "IEEE39bus_original_Modified_v34.raw"
DYR = DATA / "IEEE39bus_original_Modified5_only_TGOV1.dyr"
ANDES_VERSION = "1.10.0"
ANDES_COMMIT = "3c793ea8dc21a1fd30f339f9e5f2e8819c0d3b65"
BUS_IDS = list(range(1, 40))
GEN_BUSES = list(range(30, 40))
DYNAMICS = {"GENROU": 10, "IEEET1": 10, "HYGOV": 1, "TGOV1": 9}
TSTEP = 0.001
END = 3.0


def fields(line):
    return [v.strip() for v in next(csv.reader([line], quotechar="'", skipinitialspace=True))]


def prepare_raw(dest):
    """Translate this v34 case to the column layout accepted by ANDES 1.10.0.

    Strip PSS/E solution options and headings. Keep the numerical data used by
    the simulation, including transformer taps, generator MBASE and branch B.
    Fail on equipment outside this fixture's supported two-winding network.
    """
    lines = [s.strip() for s in RAW.read_text().splitlines() if s.strip() and not s.lstrip().startswith("@!")]
    header = fields(lines[0].split("/")[0])
    if int(header[2]) != 34:
        raise ValueError("Expected RAW revision 34")
    header[2] = "33"
    blocks = defaultdict(list)
    section = None
    for line in lines[3:]:
        if line.startswith("0 /"):
            match = re.search(r"\bBEGIN (.+?) DATA\b", line)
            section = match[1] if match else None
        elif section is not None and line != "Q":
            blocks[section].append(fields(line))
    expected = {"BUS", "LOAD", "GENERATOR", "BRANCH", "TRANSFORMER"}
    if set(blocks) != expected:
        raise ValueError(f"Unexpected nonempty RAW sections: {set(blocks) ^ expected}")

    with dest.open("w", newline="") as f:
        writer = csv.writer(f, quotechar="'", lineterminator="\n")
        writer.writerow(header)
        f.write("\n".join(lines[1:3]) + "\n")
        for row in blocks["BUS"]:
            writer.writerow(row[:13])
        f.write("0 / END OF BUS DATA\n")
        for row in blocks["LOAD"]:
            # This reference expects PQ demand only in the RAW; ANDES performs
            # the constant-impedance conversion after solving the power flow.
            if any(float(v) for v in row[7:11] + row[14:16]):
                raise ValueError("Expected the case39 static PQ load layout")
            writer.writerow(row[:14])
        f.write("0 / END OF LOAD DATA\n0 / END OF FIXED SHUNT DATA\n")
        for row in blocks["GENERATOR"]:
            writer.writerow(row[:28])
        f.write("0 / END OF GENERATOR DATA\n")
        for row in blocks["BRANCH"]:
            # v34 adds a name and nine additional ratings before the end shunts.
            writer.writerow(row[:6] + row[7:10] + row[19:])
        f.write("0 / END OF BRANCH DATA\n")
        records = blocks["TRANSFORMER"]
        if len(records) % 4:
            raise ValueError("Invalid two-winding transformer block")
        for start in range(0, len(records), 4):
            head, imp, w1, w2 = records[start:start + 4]
            if int(head[2]) or list(map(int, head[4:7])) != [1, 1, 1] or float(w2[0]) != 1:
                raise ValueError("Unsupported case39 transformer winding/base convention")
            writer.writerow(head[:21])
            writer.writerow(imp)
            writer.writerow(w1[:6] + w1[15:])
            writer.writerow(w2)
        f.write("0 / END OF TRANSFORMER DATA\nQ\n")


def prepare_dyr(dest):
    """Normalize delimiters and remove disabled records; preserve parameter order."""
    counts = Counter()
    with dest.open("w") as f:
        for line in DYR.read_text().splitlines():
            line = line.split("//")[0].strip()
            if not line:
                continue
            if not line.endswith("/"):
                raise ValueError(f"Expected one DYR record per line: {line}")
            bus, model, unit, *params = fields(line[:-1])
            if model not in DYNAMICS or not unit.isdigit():
                raise ValueError(f"Unsupported DYR device {bus} {model} {unit}")
            f.write(f"{int(bus)} '{model}' {int(unit)} {' '.join(params)} /\n")
            counts[model] += 1
    if counts != DYNAMICS:
        raise ValueError(f"Unexpected DYR model counts: {counts}")


def simulate(raw, dyr, event, output):
    ss = andes.load(str(raw), addfile=str(dyr), setup=False, no_output=True)
    if ss is None:
        raise RuntimeError("ANDES could not load the translated case")
    counts = {**DYNAMICS, "Bus": 39, "Line": 46, "PQ": 19}
    for model, count in counts.items():
        if getattr(ss, model).n != count:
            raise ValueError(f"Incorrect number of imported {model} devices")

    # Voltage-independent P,Q in the initial power flow; Y=(P-jQ)/|V0|^2
    # in the time domain. No Q-limit switching for the scheduled PV buses.
    ss.PV.config.pv2pq = 0
    ss.PQ.config.pq2z = 0
    for name in ("p2p", "q2q", "p2i", "q2i"):
        setattr(ss.PQ.config, name, 0.0)
    ss.PQ.config.p2z = ss.PQ.config.q2z = 1.0
    if event == "fault":
        vn = ss.Bus.get(src="Vn", idx=16, attr="v")
        if vn != 345 or ss.config.mva != 100:
            raise ValueError("The Bus 16 fault base has changed")
        xf = 0.1 / (vn**2 / ss.config.mva)
        ss.add("Fault", bus=16, rf=0, xf=xf, tf=1.0, tc=1.1)
        event_data = {"bus": 16, "on_s": 1.0, "off_s": 1.1, "r_pu": 0.0, "x_pu": xf}
    else:
        matches = [idx for idx, bus in zip(ss.GENROU.idx.v, ss.GENROU.bus.v) if int(bus) == 32]
        if len(matches) != 1:
            raise ValueError("Expected one GENROU at Bus 32")
        ss.add("Toggle", {"model": "GENROU", "dev": matches[0], "t": 1.0})
        event_data = {"generator_bus": 32, "trip_s": 1.0}

    ss.PFlow.config.tol = 1e-10
    ss.TDS.config.tf = END
    ss.TDS.config.fixt = 1
    ss.TDS.config.tstep = TSTEP
    ss.TDS.config.save_every = 1
    ss.TDS.config.criteria = 0
    ss.TDS.config.tol = 1e-8
    ss.TDS.config.max_iter = 30
    ss.setup()
    if not ss.is_setup or not ss.PFlow.run():
        raise RuntimeError("ANDES setup or initial power flow failed")
    ss.TDS.run(no_summary=True)
    if not ss.TDS.test_ok or ss.TDS.busted:
        raise RuntimeError(f"ANDES {event} initialization/integration failed: {ss.TDS.err_msg}")

    ts = ss.dae.ts
    t = np.asarray(ts.t)
    if not len(t) or abs(t[0]) > 1e-10 or abs(t[-1] - END) > 1e-8 or np.any(np.diff(t) <= 0):
        raise RuntimeError(f"Incomplete or non-increasing ANDES {event} time series")
    if np.max(np.diff(t)) > TSTEP * 1.01:
        raise RuntimeError("ANDES time-series sampling too coarse")
    buses = list(map(int, ss.Bus.idx.v))
    gens = list(map(int, ss.GENROU.bus.v))
    if sorted(buses) != BUS_IDS or sorted(gens) != GEN_BUSES:
        raise ValueError("Unexpected terminal identifiers in the ANDES case")
    ib = [buses.index(b) for b in BUS_IDS]
    ig = [gens.index(b) for b in GEN_BUSES]
    columns = {"time": t}
    outputs = (
        ("V", BUS_IDS, ts.y[:, ss.Bus.v.a[ib]], 1.0),
        ("F", GEN_BUSES, ts.x[:, ss.GENROU.omega.a[ig]], ss.config.freq),
        ("P", GEN_BUSES, ts.y[:, ss.GENROU.Pe.a[ig]], ss.config.mva),
        ("Q", GEN_BUSES, ts.y[:, ss.GENROU.Qe.a[ig]], ss.config.mva),
    )
    for prefix, ids, values, scale in outputs:
        for k, idx in enumerate(ids):
            columns[f"{prefix}{idx}"] = values[:, k] * scale
    values = np.column_stack(list(columns.values()))
    if not np.isfinite(values).all():
        raise RuntimeError(f"Nonfinite ANDES output for {event}")
    np.savetxt(output / f"{event}.csv", values, delimiter=",", fmt="%.12g",
               header=",".join(columns), comments="")
    hydro = ss.HYGOV
    ratio = float(hydro.Sn.v[0])/ss.config.mva
    if abs(ratio-4.8) > 1e-8:
        raise ValueError(f"Unexpected hydro base ratio {ratio}")
    def state(var):
        return ts.x[:, var.a[0]]
    def algebraic(var):
        return ts.y[:, var.a[0]]
    a30 = ts.y[:, ss.Bus.a.a[ib[29]]]
    a2 = ts.y[:, ss.Bus.a.a[ib[1]]]
    radial = ss.config.mva * columns["V30"] * columns["V2"] * np.sin(a30-a2) / (.0181*1.025)
    extra = np.column_stack((t,columns["P30"],state(hydro.LG.y),state(hydro.gtpos)/ratio,
                            state(hydro.LAG.y)/ratio,state(hydro.q.y)/ratio,algebraic(hydro.h),
                            algebraic(hydro.pout)*ss.config.mva,columns["F30"],radial))
    np.savetxt(output/"hydro.csv",extra,delimiter=",",fmt="%.12g",
               header="time,P30,e,xc,g,q,h,pm,F30,radial",comments="")
    return {"event": event_data, "samples": len(t), "mva": ss.config.mva,
            "freq_hz": ss.config.freq, "models": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--event", choices=("both", "fault", "trip"), default="both")
    args = parser.parse_args()
    installed = version("andes")
    if installed != ANDES_VERSION:
        raise RuntimeError(f"Expected andes=={ANDES_VERSION}; found {installed}")
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = {"andes_version": installed, "andes_git_revision": ANDES_COMMIT,
                "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (RAW, DYR)},
                "solver": "implicit trapezoidal", "nominal_step_s": TSTEP, "cases": {}}
    with tempfile.TemporaryDirectory() as tmp:
        raw, dyr = Path(tmp) / "network.raw", Path(tmp) / "dynamics.dyr"
        prepare_raw(raw)
        prepare_dyr(dyr)
        for event in (("fault", "trip") if args.event == "both" else (args.event,)):
            manifest["cases"][event] = simulate(raw, dyr, event, args.output)
    (args.output / "andes-provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
