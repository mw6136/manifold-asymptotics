"""P2 tested on the species fields themselves rather than on the mdot_L = 0 edges.

The paper's completed square says that, inside the reaction layer, alignment re-maps the
a = 0 structure along dLambda/dZ = chi_ZL/chi_ZZ.  For each aligned case and each scalar,
fit a shift s and an inclination t such that

    phi_case(Z, Lambda) ~ phi_base(Z, Lambda - s - t (Z - Zst))

over a window around Zst (rich and lean sides separately, since the tanh model reverses
a across Zst), and compare t with the mean chi_ZL/chi_ZZ over the same window.  For hydrogen
the reference species (H2O) is pinned, so its fit returns t = 0 by construction; for methane the
reference is Y_CO2 + Y_CO + Y_H2O + Y_H2, and H2O alone is free to incline.
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares
import zl_analysis as A

import systems as SY
LWIN = (0.40, 0.75)
SIDES = {"lean": (-0.035, -0.004), "rich": (0.004, 0.05)}


def field(f, name):
    return f["T"] if name == "T" else f["Y"][name]


def fit(fb, fc, name, side):
    zst = A.zst(fb)
    Z, L = fb["Z"], fb["L"]
    lo, hi = SIDES[side]
    zm = (Z >= zst + lo) & (Z <= zst + hi)
    lm = (L >= LWIN[0]) & (L <= LWIN[1])
    pb, pc = field(fb, name), field(fc, name)
    it = RegularGridInterpolator((L, Z), pb, bounds_error=False, fill_value=None)
    ZZ, LL = np.meshgrid(Z[zm], L[lm])
    target = pc[np.ix_(lm, zm)]
    scale = np.abs(pb[np.ix_(lm, zm)]).max()

    def res(x):
        s, t = x
        Lq = np.clip(LL - s - t * (ZZ - zst), 0.0, 1.0)
        return ((it(np.stack([Lq.ravel(), ZZ.ravel()], axis=1)) - target.ravel()) / scale)

    r0 = np.linalg.norm(res([0.0, 0.0]))
    # the interpolant is piecewise linear in Lambda, so a fit started on the grid nodes (s = t = 0) can stop
    # where it started; start also from small offsets and keep the best
    sols = [least_squares(res, x0, bounds=([-0.2, -10.0], [0.2, 10.0]))
            for x0 in ([0.0, 0.0], [0.002, 0.2], [-0.002, -0.2])]
    sol = min(sols, key=lambda q: q.cost)
    ratio = np.where(fc["chizz"] > 0, fc["chizl"] / np.where(fc["chizz"] > 0, fc["chizz"], 1.0), 0.0)
    pred = float(ratio[np.ix_(lm, zm)].mean())
    return dict(shift=float(sol.x[0]), shear=float(sol.x[1]), pred=pred,
                misfit_before=float(r0), misfit_after=float(np.linalg.norm(sol.fun)))


def main(system, ref, out=None):
    global LWIN, SIDES
    Y = SY.SYSTEMS[system]
    LWIN, SIDES = Y["shear_L"], Y["shear_sides"]
    rows = []
    for R in SY.SYSTEMS[system]["align_R"]:
        fb = A.load(SY.case(system, ref, "ll_R%s" % R))
        for c in ["const_p05", "const_m05", "tanh_p1", "tanh_m1"]:
            fc = A.load(SY.case(system, ref, "R%s_%s" % (R, c)))
            for side in ("lean", "rich"):
                for name in ("T", "OH", "H", "H2O"):
                    r = fit(fb, fc, name, side)
                    r.update(R=float(R), case=c, side=side, scalar=name)
                    rows.append(r)
                    print("R=%-3s %-10s %-5s %-4s shear %+7.3f (paper %+6.3f)  shift %+.4f  misfit %.4f -> %.4f" % (
                        R, c, side, name, r["shear"], r["pred"], r["shift"], r["misfit_before"], r["misfit_after"]))
    json.dump(rows, open(out or OUT + "/shear_%s.json" % SY.tag(system, ref), "w"), indent=1)
    return rows


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "z055", sys.argv[2] if len(sys.argv) > 2 else "floor")
