"""Extinction limit of the two-dimensional methane burning branch at fixed R = chi_LL/chi_ZZ: fold_scan.py for the
methane system, with each solve made as in ch4_sweep.py (python of the residual, ptc.py, brings the
previous solution to the new chi_ZZ; PDRs then converges it, and the PDRs solution is the result).

  python3 ch4_fold.py R [chi1/chi_E chi2/chi_E ...] [--minutes M]

From the converged a = 0 solution at chi_ZZ = 22.1 1/s on the 25 x 25 grid (zl_nlr_floorL/ch4/ll_R<R>), continue
in chi_ZZ at fixed R through the given steps (multiples of chi_E, default 0.92 0.97 0.99 1.00 1.01 1.03 1.06)
until the burning window at Zst is lost, then bisect between the last burning and the first non-burning chi_ZZ
down to 0.5% of chi_E.  Burning means a positive burning margin m* (fold_scan.margin: the largest mdot_L/rho on
the Zst column over Lambda = 0.7-0.95).

A solve that does not converge (ptc.py runs out of its time, --minutes per solve, default 25, or KINSOL fails) is
not counted as extinction: the step from the last burning solution is halved down to 1% of chi_E, as in
fold_scan.py, and only a converged solution with m* <= 0 closes the bracket.

Writes zl_nlr_floorL/ch4/fold/scan/R<R>/chi<chi>/ (PDRs), .../ptc/chi<chi>* (Python) and scan.jsonl in the format
of fold_scan.py, so fig_fold_scan.py reads it.
"""
from paths import RUNS
import sys, json, time, subprocess
from pathlib import Path
import systems as SY
import fold_scan as F
import ch4_pdrs
import ch4_sweep as CS

RUNS = Path(RUNS)
CHI0 = 22.1
STEPS = [0.92, 0.97, 0.99, 1.00, 1.01, 1.03, 1.06]


def main():
    argv = list(sys.argv[1:])
    minutes = 25.0
    if "--minutes" in argv:
        k = argv.index("--minutes")
        minutes = float(argv[k + 1])
        del argv[k:k + 2]
    R = float(argv[0])
    chiq = SY.SYSTEMS["ch4"]["chi_q"]
    steps = [round(float(x) * chiq, 2) for x in argv[1:]] or [round(x * chiq, 2) for x in STEPS]
    base = SY.case("ch4", "floor", "ll_R%g" % R)
    root = SY.fold_root("ch4", "floor") / "scan" / ("R%g" % R)
    (root / "ptc").mkdir(parents=True, exist_ok=True)
    log = open(root / "scan.jsonl", "a")
    s0 = json.loads((base / "summary.json").read_text())
    last = dict(chi=s0["chizz"], file=s0["file"], u=str(CS.GRIDS["L25"]["ptc"] / ("ll_R%g_u.npy" % R)))
    m0, l0 = F.margin("ch4", base)
    print(json.dumps(dict(chi=last["chi"], chi_over_chiq=last["chi"] / chiq, mstar=m0, L_at=l0, ok=True, start=True,
                          case=str(base), vary="chi")), file=log, flush=True)

    def solve(x):
        d = root / ("chi%.2f" % x)
        p = root / "ptc" / ("chi%.2f" % x)
        info = {}
        if (d / "summary.json").exists():
            s = json.loads((d / "summary.json").read_text())
        else:
            t0 = time.time()
            cmd = [sys.executable, "-u", str(RUNS / "ptc.py"), str(CS.GRIDS["L25"]["start"]), str(p), "--mech", CS.MECH,
                   "--chizz", "%.10g" % x, "--chill", "%.10g" % (R * x), "--cross", "0", "--model", "constant",
                   "--resume", last["u"], "--dt0", "1e-6", "--minutes", "%.1f" % minutes]
            with open(str(p) + ".out", "w") as fh:
                subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
            plog = Path(str(p) + ".out").read_text()
            py_ok = "steady Newton converged" in plog or "converged in pseudo-time" in plog
            info = dict(python="converged" if py_ok else "not converged", python_seconds=round(time.time() - t0, 1))
            if py_ok:
                s = ch4_pdrs.run(str(p) + ".prof", str(d), x, R * x, 0.0, "constant", maxit=20, timeout=3000)
            else:
                s = {}
            s["seconds_wall"] = round(time.time() - t0, 1)
        ok = bool(s.get("file") and s.get("kinsol_ok"))
        mstar = Lat = None
        if ok:
            mstar, Lat = F.margin("ch4", d)
        burning = ok and mstar > 0
        print(json.dumps(dict(chi=x, chi_over_chiq=x / chiq, mstar=mstar, L_at=Lat, ok=ok, burning=burning,
                              case=str(d), **info)), file=log, flush=True)
        return ok, burning, s, str(p) + "_u.npy"

    min_step = 0.01 * chiq
    hi = None
    failures = []
    for target in steps:
        if target <= last["chi"]:
            continue
        x = target
        while True:
            ok, burning, s, u = solve(x)
            if burning:
                last = dict(chi=x, file=s["file"], u=u)
                if x >= target:
                    break
                x = target
                continue
            if ok:
                hi = x
                break
            failures.append(x)
            dx = 0.5 * (x - last["chi"])
            if dx < 0.5 * min_step:
                print(json.dumps(dict(result="newton failure", last_burning=last["chi"], failed=failures)), file=log,
                      flush=True)
                return
            x = round(last["chi"] + dx, 2)
        if hi is not None:
            break
    if hi is None:
        print(json.dumps(dict(result="burning at every step", last=last["chi"])), file=log, flush=True)
        return
    lo = last["chi"]
    while hi - lo > 0.005 * chiq:
        mid = round(0.5 * (lo + hi), 2)
        ok, burning, s, u = solve(mid)
        if burning:
            lo = mid
            last = dict(chi=mid, file=s["file"], u=u)
        elif ok:
            hi = mid
        else:
            failures.append(mid)
            break
    print(json.dumps(dict(result="extinction", chi_ext_lo=lo, chi_ext_hi=hi, chi_ext=0.5 * (lo + hi),
                          chi_ext_over_chiq=0.5 * (lo + hi) / chiq, failed=failures)), file=log, flush=True)


if __name__ == "__main__":
    main()
