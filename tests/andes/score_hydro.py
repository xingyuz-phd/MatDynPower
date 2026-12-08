"""Compare the original and hybrid equations to one fixed native ANDES trajectory."""
import csv
from pathlib import Path
import numpy as np

from compare import sample_reference

root = Path("results")
native = np.genfromtxt(root/"andes/hydro.csv", delimiter=",", names=True)
fields = ["P30","pm","g","q","h","F30"]
rows = []
for path in sorted((root/"variants").glob("variant-*.csv")):
    mask = int(path.stem.split("-")[-1])
    m = np.genfromtxt(path, delimiter=",", names=True)
    t = m["time"]
    keep = (t > 1) & (np.abs(t-1.1)>1e-8)
    exact = np.isclose(t,1.885)
    out = {"mask":mask}
    for col in fields:
        ref = sample_reference(native,col,t,[1.,1.1])
        delta = (m[col]-ref)[keep]
        out[col+"_peak"] = np.max(np.abs(delta))
        out[col+"_rms"] = np.sqrt(np.mean(delta**2))
        out[col+"_t"] = t[keep][np.argmax(np.abs(delta))]
        out[col+"_delta1885"] = float((m[col]-ref)[exact][0])
    out["radial"] = np.max(np.abs(m["radial"]-m["P30"]))
    out["max_e"] = np.max(abs(m["e"]))
    out["max_gate_lag"] = np.max(abs(m["xc"]+m["e"]/.10416666-m["g"]))
    rows.append(out)

assert [r["mask"] for r in rows] == list(range(16))+[16,31,63]
with (root/"metrics.csv").open("w", newline="") as f:
    writer=csv.DictWriter(f,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
print("mask  Ppeak_MW  Ptime_s   Prms_MW   Pmpeak_MW   Pmrms_MW    q_rms    g_rms   signed_P_at_1.885   max_abs_e  max_abs_c_minus_g")
for r in rows:
    print("AUDIT %2d  %9.4f  %7.3f  %9.4f  %10.4f  %9.4f  %.6f  %.6f  %10.4f  %.6f  %.6f" %
          tuple(r[k] for k in ("mask","P30_peak","P30_t","P30_rms","pm_peak","pm_rms",
                               "q_rms","g_rms","P30_delta1885","max_e","max_gate_lag")))
print("Radial transformer MW reconstruction: native =",np.max(abs(native["radial"]-native["P30"])),
      "max MATLAB =",max(r["radial"] for r in rows))
print("Hydro equilibrium: native q,g,P30 =",[native[k][0] for k in ("q","g","P30")])
print("Flags: 1 integral gain, 2 limiter placement, 4 water flow, 8 turbine damping, "
      "16 torque at hydro, 32 torque at all generators")
if abs(rows[0]["P30_peak"]-54.489)>0.1 or abs(rows[0]["P30_rms"]-22.956)>0.1:
    raise AssertionError("Baseline does not reproduce the published fault benchmark")
