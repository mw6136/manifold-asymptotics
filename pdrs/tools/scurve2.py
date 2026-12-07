"""S-curve of the 1-D manifold (upper branch) with PDRs maniZ: continuation in chi_st and
bisection of the extinction limit.

usage: python3 scurve2.py mech "FUEL:Y,..." fuel_species chi1,chi2,... [nz] [grid] [bisect_steps]
"""
import sys, json
from pathlib import Path
import pdrs_driver as D
import numpy as np

mech, fuel, fsp = sys.argv[1], sys.argv[2], sys.argv[3]
chis = [float(x) for x in sys.argv[4].split(",")]
nz = int(sys.argv[5]) if len(sys.argv) > 5 else 199
grid = sys.argv[6] if len(sys.argv) > 6 else "uniform"
nbis = int(sys.argv[7]) if len(sys.argv) > 7 else 6
fuelcomp = [(s.split(":")[0], float(s.split(":")[1])) for s in fuel.split(",")]


def solve(chi, start, tag):
    """Plain Newton from the start profile first (fast failure), then PDRs'
    pseudo-transient + line-search KINSOL."""
    d = Path(tag)
    d.mkdir(exist_ok=True)
    tries = [["Maximum steady attempts : 1", "KINSOL global strategy : 0", "KINSOL maximum iterations : 30"],
             ["Maximum steady attempts : 4", "KINSOL global strategy : 1", "KINSOL maximum iterations : 500"]]
    if not start:
        tries = tries[1:]
    dt = 0.0
    for t in tries:
        extra = ["Scaling floor : 1e-12"] + t
        if start:
            extra.append("Initial transient : .false.")
        D.write_input(d / "in.input", "Z", mech, fuelcomp, fsp, chi, out="out", nz=nz, grid=grid,
                      start=start, extra=extra)
        code, dt1 = D.run("in.input", d, timeout=3 * 3600, threads=1)
        dt += dt1
        f = D.newest(d / "out")
        if f is not None and code == 0:
            Y = D.read_Y(f)
            if all(np.all(np.isfinite(v)) for v in Y.values()):
                return str(f.resolve()), Y, dt, code
            f.unlink()
    return None, None, dt, code


res = []
start = None
last_burning = None
for chi in chis:
    f, Y, dt, code = solve(chi, start, "chi_%g" % chi)
    if Y is None:
        print("chi=%g: no output (%s)" % (chi, code), flush=True)
        break
    Tm = Y["T[K]"].max()
    Zm = Y["Z"][Y["T[K]"].argmax()]
    res.append(dict(chi=chi, Tmax=Tm, Zmax=Zm, seconds=dt, file=f))
    print("chi_st = %9.4g  T_max = %7.1f K at Z = %.4f   (%.0f s, code %s)" % (chi, Tm, Zm, dt, code), flush=True)
    if Tm < 600:
        print("extinguished", flush=True)
        break
    start = f
    last_burning = chi

if res and res[-1]["Tmax"] < 600 and last_burning is not None:
    lo, hi = last_burning, res[-1]["chi"]
    start_lo = start
    for k in range(nbis):
        chi = 0.5 * (lo + hi)
        f, Y, dt, code = solve(chi, start_lo, "bis_%.6g" % chi)
        Tm = Y["T[K]"].max() if Y is not None else 0.0
        print("bisect chi_st = %10.5g  T_max = %7.1f K  (%.0f s)" % (chi, Tm, dt), flush=True)
        res.append(dict(chi=chi, Tmax=Tm, Zmax=float(Y["Z"][Y["T[K]"].argmax()]) if Y is not None else None,
                        seconds=dt, file=f, bisection=True))
        if Tm > 600:
            lo, start_lo = chi, f
        else:
            hi = chi
    print("extinction chi_st in [%.6g, %.6g]" % (lo, hi), flush=True)
    res.append(dict(chi_q_lo=lo, chi_q_hi=hi))
json.dump(res, open("scurve.json", "w"), indent=1)
