"""Knots of the pinned reference near the lower edge of the window: the progress-variable values of the solutions of
the family that the reference is interpolated through (monotone cubic in Lambda, C1: its second derivative is
discontinuous at each of these values), and the step there of the explicit term chi_LL/2 c_LL/c_L of mdot_L on the
Zst column, which is proportional to chi_LL.

  python3 knots.py OUT.json        (finest grid of each system, R = 1)
"""
from paths import RUNS, OUT
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A
import systems as SY
from fig_p1b import _d1, _d2

RUNS = Path(RUNS)
CASES = {"z055": ("zl_grid/z055/L367/ll_R1", "z055"), "h2dil": ("zl_grid/h2dil/L367/ll_R1", "h2dil"),
         "ch4": ("zl_grid/ch4/L247/ll_R1", "ch4")}


def member_labels(system):
    d = json.loads((RUNS / SY.SYSTEMS[system]["fam"] / "family.json").read_text())
    if system == "ch4":
        lab = {(r["branch"], r["chi"]): r["lam_ref4"] for r in
               json.loads((RUNS / "nlr_ch4n" / "labels_ref.json").read_text())}
        return sorted(lab.values())
    return sorted(m["lam"] for m in d["members"])


def main(out):
    res = {}
    for key, (case, system) in CASES.items():
        d = RUNS / case
        if not (d / "summary.json").exists():
            continue
        f = A.load(d)
        w = SY.SYSTEMS[system]["ref"]
        c = sum(wt * f["Y"][s] for s, wt in w.items())
        cl = _d1(c, f["L"])
        term = np.nan_to_num(0.5 * _d2(c, f["L"]) / np.where(np.abs(cl) > 0, cl, np.nan))
        e = A.column(f["chill"] * term, f["Z"], SY.SYSTEMS[system]["zst"])
        L = f["L"]
        lm = SY.SYSTEMS["ch4c" if system == "ch4" else system]["lam_1d"][0]
        knots = [k for k in member_labels(system) if lm - 0.08 < k < lm + 0.03]
        rows = []
        for k in knots:
            h = 4 * float(np.diff(L)[np.searchsorted(L, k) - 1])
            jump = float(np.interp(k + h, L, e) - np.interp(k - h, L, e))
            rows.append(dict(knot=k, jump_at_R1=jump))
        res[key] = dict(case=case, lambda_m=lm, knots=rows)
        print(key, "lambda_m %.5f" % lm, " ".join("knot %.5f: jump %+.1f 1/s" % (r["knot"], r["jump_at_R1"]) for r in rows))
    Path(out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
