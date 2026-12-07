"""Extinction limit of the two-dimensional burning branch at fixed R = chi_LL/chi_ZZ.

  python3 fold_scan.py SYSTEM REF R START_CASE_DIR [chi1 chi2 ...]
  python3 fold_scan.py SYSTEM REF R=CHI START_CASE_DIR R1 R2 ...      (scan in R at fixed chi_ZZ = CHI)
  python3 fold_scan.py SYSTEM REF R START_CASE_DIR --from SCAN_DIR [chi1 ...]
  options: --root DIR (write the scan into DIR/R<R>, e.g. for the finer-grid computations), --tol F (bisection down to
           F chi_q, default 0.0025)

--from SCAN_DIR (a scan at another R, e.g. <fold root>/scan/R0.1): start each solve from the solution of
that scan at the nearest chi_ZZ instead of from the last solution of this scan, i.e. continue in R at
fixed chi_ZZ.  At small R the continuation in chi_ZZ stalls (the upwind switches of the Lambda-advection
make the residual non-smooth as the sign pattern of mdot_L moves), while a step in R at fixed chi_ZZ
converges; without chi steps on the command line the steps are those of SCAN_DIR.

From a converged burning solution (START_CASE_DIR, any chi_ZZ), continue in chi_ZZ at fixed R
through the given steps (default: the system's list, in 1/s) until the burning window at Zst
is lost, then bisect between the last burning and the first non-burning chi_ZZ down to 0.25% of
chi_q.  A solution counts as burning when the burning margin m* = max mdot_L/rho over the
system's Lambda band on the Zst column is positive: past the end of the branch Newton either
fails or lands on the extinguished root (mdot_L < 0 over the whole upper manifold).

A step on which Newton fails (KINSOL does not converge) is not counted as extinction: the step from
the last burning solution is halved, down to --min-step (default 1% of chi_q; in R, 5% of R), and
only a converged solution with m* <= 0 closes the bracket.  If the step cannot be refined further the
scan stops with result "newton failure" and the last burning solution.  Failures during the
bisection are treated the same way (the bracket is not narrowed by them).

Writes <fold root>/scan/R<R>/chi<chi>/ and appends one JSON line per solve to
<fold root>/scan/R<R>/scan.jsonl; the last line holds the bracket of chi_ext.
"""
import sys, json, time
from pathlib import Path
import numpy as np
import zl_tools as T
import zl_analysis as A
import systems as SY

BAND = {"z055": (0.35, 0.8), "h2dil": (0.45, 0.85), "ch4": (0.7, 0.95)}
STEPS = {"z055": [470, 490, 500, 505, 510, 515, 520, 525, 530, 540, 560],
         "h2dil": [600, 700, 800, 900, 950, 1000, 1050, 1100, 1150, 1175, 1190, 1200, 1210, 1225, 1250, 1300]}


def margin(system, d):
    f = A.load(d)
    m = A.column(f["mdot"], f["Z"], A.zst(f))
    L = f["L"]
    band = (L >= BAND[system][0]) & (L <= BAND[system][1])
    k = int(np.argmax(np.where(band, m, -np.inf)))
    mstar = float(m[k])
    if 0 < k < len(L) - 1:
        c = np.polyfit(L[k - 1:k + 2] - L[k], m[k - 1:k + 2], 2)
        if c[0] < 0:
            mstar = float(c[2] - c[1] ** 2 / (4 * c[0]))
    return mstar, float(L[k])


def from_scan_solutions(scan_dir):
    """{chi: solution file} of the converged solves of another scan"""
    out = {}
    for d in Path(scan_dir).glob("chi*"):
        sj = d / "summary.json"
        if sj.exists():
            s = json.loads(sj.read_text())
            if s.get("file") and s.get("kinsol_ok"):
                out[float(d.name[3:])] = s["file"]
    return out


def main():
    from_dir = None
    if "--from" in sys.argv:
        k = sys.argv.index("--from")
        from_dir = Path(sys.argv[k + 1])
        del sys.argv[k:k + 2]
    scan_root = None                 # --root DIR: write the scan into DIR/R<R> (finer-grid computations) instead of the fold root
    if "--root" in sys.argv:
        k = sys.argv.index("--root")
        scan_root = Path(sys.argv[k + 1])
        del sys.argv[k:k + 2]
    rel_tol = 0.0025                 # --tol F: bisect down to F chi_q
    if "--tol" in sys.argv:
        k = sys.argv.index("--tol")
        rel_tol = float(sys.argv[k + 1])
        del sys.argv[k:k + 2]
    system, ref, start_dir = sys.argv[1], sys.argv[2], Path(sys.argv[4])
    vary_R = sys.argv[3].startswith("R=")
    if vary_R:
        chi_fixed = float(sys.argv[3][2:])
        R = None
    else:
        R = float(sys.argv[3])
    other = from_scan_solutions(from_dir) if from_dir else {}
    steps = [float(x) for x in sys.argv[5:]] or (sorted(other) if other else STEPS[system])
    Y = SY.SYSTEMS[system]
    chiq = Y["chi_q"]
    root = (scan_root or (SY.fold_root(system, ref) / "scan")) / (("chi%g" % chi_fixed) if vary_R else ("R%g" % R))
    root.mkdir(parents=True, exist_ok=True)
    log = open(root / "scan.jsonl", "a")
    if from_dir:
        print(json.dumps(dict(continued_from=str(from_dir))), file=log, flush=True)
    s0 = json.loads((start_dir / "summary.json").read_text())
    # the scanned parameter: chi_ZZ at fixed R, or R at fixed chi_ZZ
    last = dict(chi=(s0["chill"] / s0["chizz"]) if vary_R else s0["chizz"], file=s0["file"])
    m0, l0 = margin(system, start_dir)
    print(json.dumps(dict(chi=last["chi"], chi_over_chiq=last["chi"] / chiq, mstar=m0, L_at=l0, ok=True, start=True,
                          case=str(start_dir), vary="R" if vary_R else "chi")), file=log, flush=True)

    def solve(x):
        chi, Rx = (chi_fixed, x) if vary_R else (x, R)
        d = root / (("R%g" % x) if vary_R else ("chi%.2f" % x))
        if (d / "summary.json").exists():
            s = json.loads((d / "summary.json").read_text())
        else:
            t0 = time.time()
            start = other[min(other, key=lambda c: abs(c - x))] if other else last["file"]
            s = T.run_case(d, start, chizz=chi, chill=Rx * chi, mech=Y["mech"], fuel=[tuple(f_) for f_ in Y["fuel"]],
                           fuel_species=Y["fuel"][0][0], transient=False, enforce=False, reset_ref=False, attempts=3,
                           rtol=1e-4, atol=1e-9, timeout=900, maxit=40, ttrans=7e-4, meta=dict(R=Rx),
                           ref=[(k, w) for k, w in Y["ref"].items()])
            s["seconds_wall"] = round(time.time() - t0, 1)
        ok = bool(s.get("file") and s.get("kinsol_ok"))
        mstar = Lat = None
        if ok:
            mstar, Lat = margin(system, d)
        burning = ok and mstar > 0
        print(json.dumps(dict(chi=x, chi_over_chiq=x / chiq, mstar=mstar, L_at=Lat, ok=ok, burning=burning,
                              case=str(d), perf=s.get("perf"))), file=log, flush=True)
        return ok, burning, s

    min_step = 0.05 * last["chi"] if vary_R else 0.01 * chiq
    hi = None
    failures = []
    for target in steps:
        if target <= last["chi"]:
            continue
        x = target
        while True:
            ok, burning, s = solve(x)
            if burning:
                last = dict(chi=x, file=s["file"])
                if x >= target:
                    break
                x = target                       # back to the planned step from the new start
                continue
            if ok:                               # converged without a burning window: the branch has ended
                hi = x
                break
            failures.append(x)
            dx = 0.5 * (x - last["chi"])
            if dx < 0.5 * min_step:
                print(json.dumps(dict(result="newton failure", last_burning=last["chi"], failed=failures)), file=log,
                      flush=True)
                return
            x = round(last["chi"] + dx, 4 if vary_R else 2)
        if hi is not None:
            break
    if hi is None:
        print(json.dumps(dict(result="burning at every step", last=last["chi"])), file=log, flush=True)
        return
    lo = last["chi"]
    tol = 0.05 * lo if vary_R else rel_tol * chiq
    while hi - lo > tol:
        mid = round(0.5 * (lo + hi), 4 if vary_R else 2)
        ok, burning, s = solve(mid)
        if burning:
            lo = mid
            last = dict(chi=mid, file=s["file"])
        elif ok:
            hi = mid
        else:
            failures.append(mid)
            break
    print(json.dumps(dict(result="extinction", chi_ext_lo=lo, chi_ext_hi=hi, chi_ext=0.5 * (lo + hi),
                          chi_ext_over_chiq=0.5 * (lo + hi) / chiq, failed=failures)), file=log, flush=True)


if __name__ == "__main__":
    main()
