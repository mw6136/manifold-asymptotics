"""Start profile on a new Lambda grid from a converged maniZL solution: each scalar interpolated in Lambda
column by column (monotone cubic), then the reference species rescaled at each point so that the reference
variable c = sum_j w_j Y_j equals that of a cold start built on the new grid from the family of 1-D manifold
solutions (the reference is that of the family, not an interpolation of the old one).

  python3 regrid_start.py SOLUTION.Y COLD_ON_NEW_GRID.prof OUT.prof [--ref CO2:1,CO:1,H2O:1,H2:1]
"""
from paths import OUT
import sys, argparse
import numpy as np
from scipy.interpolate import PchipInterpolator
import zl_tools as T

ap = argparse.ArgumentParser()
ap.add_argument("solution")
ap.add_argument("cold")
ap.add_argument("out")
ap.add_argument("--ref", default="CO2:1,CO:1,H2O:1,H2:1")
a = ap.parse_args()
ref = {kv.split(":")[0]: float(kv.split(":")[1]) for kv in a.ref.split(",")}
s = T.read_fields(a.solution)
c = T.read_fields(a.cold)
assert np.allclose(s["Z"], c["Z"]), "the Z grids differ"
Ln = c["L"]
interp = lambda arr: np.array([PchipInterpolator(s["L"], arr[:, p])(Ln) for p in range(arr.shape[1])]).T
Tn = interp(s["T"])
Yn = {sp: np.clip(interp(s["Y"][sp]), 0.0, None) for sp in s["species"]}
cn = sum(w * Yn[sp] for sp, w in ref.items())
ct = sum(w * c["Y"][sp] for sp, w in ref.items())
fac = np.where(cn > 0, ct / np.where(cn > 0, cn, 1.0), 1.0)
for sp in ref:
    Yn[sp] = Yn[sp] * fac
# boundary rows and columns from the cold start (PDRs enforces them anyway)
Tn[0], Tn[-1], Tn[:, 0], Tn[:, -1] = c["T"][0], c["T"][-1], c["T"][:, 0], c["T"][:, -1]
for sp in s["species"]:
    Yn[sp][0], Yn[sp][-1], Yn[sp][:, 0], Yn[sp][:, -1] = c["Y"][sp][0], c["Y"][sp][-1], c["Y"][sp][:, 0], c["Y"][sp][:, -1]
T.write_start(a.out, c["Z"], Ln, Tn, Yn, s["species"])
print("wrote %s: %d x %d (reference rescaled by %.4f-%.4f)" % (a.out, len(Ln), len(c["Z"]), fac[1:-1, 1:-1].min(),
                                                              fac[1:-1, 1:-1].max()))
