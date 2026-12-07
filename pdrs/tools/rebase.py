"""Re-solve converged maniZL cases with a new nonlinear reference (warm restarts).

  python3 rebase.py SRC_ROOT DST_ROOT FAM_DIR [--cut C] [--cases a,b,...] [--guess lo,hi] [--bc FILE]
                    [--timeout S] [--global-rescale]

For each case directory in SRC_ROOT (or the listed ones, in that order), the converged solution
is taken as the start profile with only its reference species replaced (floor_start.py --base:
slope floor 0.02 rescaled locally near Lambda = 1, optional chi cut of the family), and the case
is re-solved with its own chi_ZZ, chi_LL, cross and model into DST_ROOT/<case>.  a = 0 cases
are checked for a burning window at Zst (lower and upper edge within 0.1 of --guess).
"""
from paths import RUNS
import sys, json, argparse, subprocess, time
from pathlib import Path
import zl_tools as T

RUNS = Path(RUNS)


def window_at_zst(case_dir, guess, tol=0.1):
    import zl_analysis as A
    f = A.load(case_dir)
    m = A.column(f["mdot"], f["Z"], A.zst(f))
    L = f["L"]
    up = [float(L[q] - m[q] * (L[q + 1] - L[q]) / (m[q + 1] - m[q])) for q in range(1, len(L) - 2) if m[q] < 0 < m[q + 1]]
    dn = [float(L[q] - m[q] * (L[q + 1] - L[q]) / (m[q + 1] - m[q])) for q in range(1, len(L) - 2) if m[q] > 0 > m[q + 1]]
    lo = min(up, key=lambda v: abs(v - guess[0])) if up else None
    hi = min(dn, key=lambda v: abs(v - guess[1])) if dn else None
    ok = lo is not None and hi is not None and abs(lo - guess[0]) < tol and abs(hi - guess[1]) < tol
    return ok, lo, hi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("fam")
    ap.add_argument("--cut", type=float, default=0.0)
    ap.add_argument("--cases")
    ap.add_argument("--guess")
    ap.add_argument("--timeout", type=float, default=1200)
    ap.add_argument("--global-rescale", action="store_true")
    a = ap.parse_args()
    src, dst = Path(a.src), Path(a.dst)
    dst.mkdir(parents=True, exist_ok=True)
    (dst / "profiles").mkdir(exist_ok=True)
    log = open(dst / "rebase.log", "a")
    names = a.cases.split(",") if a.cases else sorted(p.name for p in src.iterdir() if (p / "summary.json").exists())
    guess = [float(x) for x in a.guess.split(",")] if a.guess else None
    for name in names:
        d_src, d_dst = src / name, dst / name
        if (d_dst / "summary.json").exists() and json.loads((d_dst / "summary.json").read_text()).get("kinsol_ok"):
            print("skip %s (done)" % name, file=log, flush=True)
            continue
        s = json.loads((d_src / "summary.json").read_text())
        if not (s.get("file") and s.get("kinsol_ok")):
            print("skip %s (no converged source)" % name, file=log, flush=True)
            continue
        prof = dst / "profiles" / (name + ".prof")
        cmd = [sys.executable, str(RUNS / "floor_start.py"), a.fam, str(prof), "--base", s["file"]]
        if a.cut > 0:
            cmd += ["--chi-cut", str(a.cut)]
        if a.global_rescale:
            cmd += ["--global-rescale"]
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode:
            print("%s: start profile failed\n%s" % (name, r.stdout[-2000:]), file=log, flush=True)
            continue
        t0 = time.time()
        res = T.run_case(d_dst, str(prof), chizz=s["chizz"], chill=s["chill"], cross=s.get("cross", 0.0),
                         model=s.get("model", "constant"), width=s.get("width"), mech=s.get("mech", "ucsd_h2"),
                         fuel=[tuple(x) for x in s["fuel"]], transient=False, enforce=False, reset_ref=False,
                         attempts=4, rtol=1e-4, atol=1e-9, timeout=a.timeout, maxit=40, ttrans=7e-4,
                         meta=dict(rebased_from=str(d_src)))
        msg = "%s: code=%s kinsol_ok=%s %.0fs" % (name, res["code"], res["kinsol_ok"], time.time() - t0)
        if res["kinsol_ok"] and guess and not s.get("cross"):
            ok, lo, hi = window_at_zst(d_dst, guess)
            msg += " window at Zst %s - %s %s" % (lo, hi, "ok" if ok else "MISSING")
        print(msg, file=log, flush=True)


if __name__ == "__main__":
    main()
