"""Compare independently generated positive-sequence trajectories on a common time grid."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


GROUPS = {"V": range(1, 40), "F": range(30, 40), "P": range(30, 40), "Q": range(30, 40)}
UNITS = {"V": "pu", "F": "Hz", "P": "MW", "Q": "MVAr"}
# P/Q transient tolerances are fractions of each machine's own MVA rating.
# Initial P/Q tolerances are absolute MW/MVAr. Both peak and RMS must pass.
LIMITS = {"V": (2e-6, .02, .005), "F": (1e-5, .1, .03),
          "P": (.01, .05, .02), "Q": (.01, .05, .02)}
RAW = Path(__file__).resolve().parents[2] / "examples/case39/data/IEEE39bus_original_Modified_v34.raw"


def machine_bases():
    records = RAW.read_text().split("BEGIN GENERATOR DATA", 1)[1].split("END OF GENERATOR DATA", 1)[0]
    bases = {}
    for line in records.splitlines():
        fields = line.split(",")
        if len(fields) > 10 and fields[0].strip().isdigit():
            bases[int(fields[0])] = float(fields[8])
    if set(bases) != set(GROUPS["F"]) or min(bases.values()) <= 0:
        raise ValueError("Invalid generator ratings in the study RAW")
    return bases


def read(path):
    table = np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8")
    expected = {"time"} | {f"{g}{k}" for g, indices in GROUPS.items() for k in indices}
    if set(table.dtype.names) != expected:
        raise ValueError(f"Unexpected channels in {path}")
    if not all(np.all(np.isfinite(table[name])) for name in expected):
        raise ValueError(f"Non-finite data in {path}")
    t = table["time"]
    if len(t) < 2 or t[0] > 1e-8 or t[-1] < 3-1e-8 or np.any(np.diff(t) < 0):
        raise ValueError(f"Incomplete or unordered trajectory in {path}")
    return table


def sample_reference(table, column, times, switches):
    # Select only times strictly inside each continuous segment. Never
    # interpolate across a switching discontinuity or duplicate event stamp.
    answer = np.full(len(times), np.nan)
    for left, right in zip([0.0] + switches, switches + [3.0]):
        target = (times > left+1e-9) & (times < right-1e-9)
        source = (table["time"] > left+1e-9) & (table["time"] < right-1e-9)
        if left == 0:
            target |= np.isclose(times, 0, atol=1e-9, rtol=0)
            source |= np.isclose(table["time"], 0, atol=1e-9, rtol=0)
        if right == 3:
            target |= np.isclose(times, 3, atol=1e-9, rtol=0)
            source |= np.isclose(table["time"], 3, atol=1e-9, rtol=0)
        tx = table["time"][source]; values = table[column][source]
        if len(tx) < 2 or np.max(np.diff(tx)) > .00501:
            raise ValueError("ANDES sample spacing exceeds the comparison spacing")
        if np.min(times[target]) < tx[0]-1e-7 or np.max(times[target]) > tx[-1]+1e-7:
            raise ValueError("Reference does not bracket the requested samples")
        answer[target] = np.interp(times[target], tx, values)
    return answer


def compare_case(case, root, output, bases):
    a = read(root / "andes" / (case + ".csv"))
    m = read(root / "matdynpower" / (case + ".csv"))
    t = m["time"]
    if t.shape != (601,) or np.max(np.abs(t-np.arange(601)/200)) > 1e-8:
        raise ValueError("Expected the 5 ms comparison grid")
    switches = [1., 1.1] if case == "fault" else [1.]
    rows = []
    for group, indices in GROUPS.items():
        init_limit, peak_limit, rms_limit = LIMITS[group]
        for bus in indices:
            col = f"{group}{bus}"
            ref = sample_reference(a,col,t,switches)
            mask = np.isfinite(ref)
            if case == "trip" and col == "F32":
                mask &= t < 1.0   # disconnected rotor has no observable grid frequency
            ts = t[mask]; err = m[col][mask]-ref[mask]
            dynamic = ts > 1.0
            if not dynamic.any():   # F32 only: validate the entire connected period
                dynamic = np.ones(ts.shape,dtype=bool)
            scale = bases[bus] if group in ("P","Q") else 1.
            e = err[dynamic]; worst = np.argmax(np.abs(e))
            peak = abs(e[worst]); rms = np.sqrt(np.mean(e**2))
            initial = abs(err[0])
            rows.append(dict(case=case, channel=col, unit=UNITS[group], n=len(e),
                             initial=initial, peak=peak, rms=rms, worst_time=ts[dynamic][worst],
                             peak_limit=scale*peak_limit, rms_limit=scale*rms_limit,
                             passed=bool(initial<=init_limit and peak<=scale*peak_limit and rms<=scale*rms_limit)))
    # Check each simulation actually implements the benchmark disturbance.
    for record in [a,m]:
        tt=record["time"]
        if case=="fault":
            assert np.max(record["V16"][(tt>1.01)&(tt<1.09)]) < .05, "Fault not applied"
            assert np.min(record["V16"][(tt>1.11)&(tt<1.15)]) > .65, "Fault not cleared"
        else:
            after=tt>1.005
            assert record["P32"][0]>100 and max(abs(record["P32"][after]))<1e-3 and max(abs(record["Q32"][after]))<1e-3, "Machine 32 did not disconnect"
    fig, axes = plt.subplots(2,2,figsize=(9,5.8),constrained_layout=True)
    for ax, col in zip(axes.flat, ["V18","F31","P32" if case=="trip" else "P30","Q31"]):
        ax.plot(a["time"],a[col],label="ANDES",color="#26669b",lw=1.7)
        ax.plot(t,m[col],label="MatDynPower",color="#bb5938",ls="--",lw=1.3)
        for event in switches: ax.axvline(event,color="0.65",lw=.7)
        ax.set(xlabel="Time (s)",ylabel=f"{col} ({UNITS[col[0]]})",xlim=(0,3)); ax.grid(alpha=.2)
    axes[0,0].legend(frameon=False); fig.suptitle("Bus 16 fault" if case=="fault" else "Generator 32 trip")
    fig.savefig(output/f"{case}.png",dpi=150); plt.close(fig)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path,help="Folder containing andes/ and matdynpower/ CSVs")
    args=parser.parse_args()
    output=args.root/"comparison"; output.mkdir(parents=True,exist_ok=True)
    rows=[]
    bases=machine_bases()
    for case in ("fault","trip"):
        rows.extend(compare_case(case,args.root,output,bases))
    with (output/"metrics.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0]); writer.writeheader(); writer.writerows(rows)
    lines=["# ANDES cross-validation", "", "Maximum absolute post-event differences across connected channels.",
           "", "| Event | Voltage (pu) | Frequency (Hz) | P (MW) | Q (MVAr) |",
           "| --- | ---: | ---: | ---: | ---: |"]
    for case in ("fault","trip"):
        values=[max(row["peak"] for row in rows if row["case"]==case and row["channel"].startswith(g)) for g in GROUPS]
        lines.append("| "+case+" | "+" | ".join(f"{v:.6g}" for v in values)+" |")
    failed=[f'{r["case"]}/{r["channel"]}' for r in rows if not r["passed"]]
    lines+=["",f"{len(rows)-len(failed)}/{len(rows)} channel/event checks passed."]
    if failed:
        lines.extend(["", "| Event / channel | Initial error | Peak error / limit | Time of peak (s) | RMS error / limit |",
                      "| --- | ---: | ---: | ---: | ---: |"])
        for r in rows:
            if not r["passed"]:
                lines.append(f'| {r["case"]} / {r["channel"]} ({r["unit"]}) | {r["initial"]:.6g} | '
                             f'{r["peak"]:.6g} / {r["peak_limit"]:.6g} | {r["worst_time"]:.6g} | '
                             f'{r["rms"]:.6g} / {r["rms_limit"]:.6g} |')
    report="\n".join(lines)+"\n"
    (output/"summary.md").write_text(report); print(report)
    if failed: raise SystemExit(1)


if __name__=="__main__":
    main()
