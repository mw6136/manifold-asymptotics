"""Data for the chevron figure of main.tex (fig:chevron_detail): the burning-window edges (mdot_L = 0) of the
nonlinear-reference maniZL solution with the tanh alignment model, the edges of its a = 0 solution, and the
layer inclination dLambda/dZ|layer = chi_ZL/chi_ZZ of main.tex (Eq. tilt) integrated from the a = 0 edges at Zst.

  python3 chevron_data.py [OUT_JSON] [SYSTEM] [R] [REF]   (default out/chevron_h2dil_R1.json h2dil 1 floor)

Edges are tracked outward from Zst column by column (chevron.track), as for the slopes of RESULTS.md section 4.
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A
import analyze_nlr as N
import chevron as C
import fig_fields as F
import systems as SY


def edges(f, guess, zwin, skip):
    out = {}
    for name, sign, g in (("lower", 1, guess[0]), ("upper", -1, guess[1])):
        g0 = C.at_zst(f, g, sign)
        if g0 is None:
            out[name] = None
            continue
        z, l = C.track(f, g0, sign, zwin[0], zwin[1], skip=skip)
        out[name] = dict(Z=z.tolist(), L=l.tolist(), at_zst=float(g0))
    return out


def main(out, system="h2dil", R="1", ref="floor"):
    Y = SY.SYSTEMS[system]
    guess = SY.guess(system, ref)
    skip = Y.get("skip", 0.02)
    fb = A.load(SY.case(system, ref, "ll_R%s" % R))
    zst = A.zst(fb)
    lo, hi, _ = N.main_window(fb, zst, *guess)
    res = dict(system=system, R=float(R), zst=zst, chizz=Y["chizz"], zwin=list(Y["zwin"]),
               base=edges(fb, (lo, hi), Y["zwin"], skip), base_at_zst=[lo, hi])
    for c in ("tanh_p1", "tanh_m1"):
        fc = A.load(SY.case(system, ref, "R%s_%s" % (R, c)))
        tilt = []
        for L0 in (lo, hi):
            z, l = F.tilt_curve(fc, zst, L0, Y["zwin"][0], Y["zwin"][1])
            tilt.append(dict(Z=np.asarray(z).tolist(), L=np.asarray(l).tolist()))
        res[c] = dict(edges=edges(fc, (lo, hi), Y["zwin"], skip), tilt=tilt)
    Path(out).write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    r = main(a[0] if a else OUT + "/chevron_h2dil_R1.json", *(a[1:4] if len(a) > 1 else []))
    for c in ("tanh_p1", "tanh_m1"):
        e = r[c]["edges"]
        print(c, {k: (None if v is None else (len(v["Z"]), round(min(v["Z"]), 3), round(max(v["Z"]), 3))) for k, v in e.items()})
    print("base", {k: (None if v is None else (len(v["Z"]), round(min(v["Z"]), 3), round(max(v["Z"]), 3))) for k, v in r["base"].items()},
          "at Zst", r["base_at_zst"])
