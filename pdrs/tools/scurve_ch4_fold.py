"""Locate the extinction turning point of the S-curve of the methane/air (GRI-Mech 3.0) 1-D manifold
by plain-Newton probes from the last converged upper-branch solution, halving the
step in chi_st whenever a probe fails or leaves the upper branch."""
import sys, json, shutil
from pathlib import Path
import numpy as np
import pdrs_driver as D

fuel = [("CH4", 1.0)]
chi, start = float(sys.argv[1]), str(Path(sys.argv[2]).resolve())
step, tol = float(sys.argv[3]), float(sys.argv[4])
Y0 = D.read_Y(start)
Tm = float(Y0["T[K]"].max())
res = [dict(chi=chi, Tmax=Tm, file=start)]
print("start chi=%g Tmax=%.1f" % (chi, Tm), flush=True)
while step > tol:
    c = chi + step
    d = Path("probe_%.6g" % c)
    if d.exists():
        shutil.rmtree(d)
    d.mkdir()
    D.write_input(d / "in.input", "Z", "gri30", fuel, "CH4", c, out="out", nz=199, grid="stretched", start=start,
                  extra=["Scaling floor : 1e-12", "Maximum steady attempts : 1", "Initial transient : .false.",
                         "KINSOL global strategy : 0", "KINSOL maximum iterations : 15"])
    code, dt = D.run("in.input", d, timeout=1800, threads=1)
    f = D.newest(d / "out")
    ok = False
    if f is not None and code == 0:
        Y = D.read_Y(f)
        if all(np.all(np.isfinite(v)) for v in Y.values()):
            T1 = float(Y["T[K]"].max())
            ok = Tm - 150.0 < T1 < Tm + 1e-6
    if ok:
        chi, start, Tm = c, str(f.resolve()), T1
        res.append(dict(chi=chi, Tmax=Tm, file=start))
        print("  upper  chi=%9.4f  Tmax=%7.1f  (%.0f s)" % (chi, Tm, dt), flush=True)
    else:
        print("  probe  chi=%9.4f  failed/left branch (%.0f s)" % (c, dt), flush=True)
        step *= 0.5
print("fold: chi_q in [%.5f, %.5f]" % (chi, chi + 2 * step), flush=True)
json.dump(dict(points=res, chi_q_lo=chi, chi_q_hi=chi + 2 * step), open("fold.json", "w"), indent=1)
