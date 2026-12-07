"""Run a continuation chain of maniZL cases.  Each case starts from the previous
converged solution (KINSOL first; PDRs falls back to its pseudo-transient).

usage: python3 chain.py chain.json
chain.json: {"start": path, "root": dir, "defaults": {...run_case kwargs...},
             "window_check": optional {"guess": [lower, upper], "tol": 0.1},
             "cases": [{"name": ..., "chizz": ..., "chill": ..., "cross": ..., "model": ...,
                        "from": optional case name to start from instead of the previous one,
                        "guess": optional [lower, upper] for this case's window check}, ...]}

window_check: after each converged a = 0 case, the burning window (mdot_L > 0 between a lower
and an upper zero crossing) must exist on the column at Zst within tol of the guessed edges.
Newton can converge to a second root of the discrete equations in which the radical pool has
collapsed and mdot_L < 0 over the whole upper part of the manifold (found for the diluted
hydrogen); a chain that lands there stops instead of continuing from it.
"""
import sys, json, time
from pathlib import Path
import numpy as np
import zl_tools as T


def window_at_zst(case_dir, guess, tol):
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


cfg = json.loads(Path(sys.argv[1]).read_text())
root = Path(cfg["root"])
root.mkdir(parents=True, exist_ok=True)
start = cfg["start"]
check = cfg.get("window_check")
done = {}
log = open(root / "chain.log", "a")
for c in cfg["cases"]:
    c = dict(c)
    name = c.pop("name")
    src = c.pop("from", None)
    case_guess = c.pop("guess", None)
    if src is not None:
        start = done[src]
    kw = dict(cfg.get("defaults", {}))
    kw.update(c)
    d = root / name
    if (d / "summary.json").exists():
        s = json.loads((d / "summary.json").read_text())
        if s.get("file") and s.get("kinsol_ok"):
            done[name] = s["file"]
            start = s["file"]
            print("skip %s (done)" % name, file=log, flush=True)
            continue
    t0 = time.time()
    s = T.run_case(d, start, **kw)
    print("%s: code=%s kinsol_ok=%s %.0fs file=%s" % (name, s["code"], s["kinsol_ok"], time.time() - t0, s["file"]),
          file=log, flush=True)
    if not s["file"] or not s["kinsol_ok"]:
        print("chain stopped at %s" % name, file=log, flush=True)
        break
    if check and not kw.get("cross"):
        ok, lo, hi = window_at_zst(d, case_guess or check["guess"], check.get("tol", 0.1))
        print("%s: window at Zst %s - %s %s" % (name, lo, hi, "ok" if ok else "MISSING (other root?)"), file=log, flush=True)
        s["window_at_zst"] = [lo, hi]
        (d / "summary.json").write_text(json.dumps(s, indent=1))
        if not ok:
            print("chain stopped at %s: no burning window at Zst" % name, file=log, flush=True)
            break
    done[name] = s["file"]
    start = s["file"]
