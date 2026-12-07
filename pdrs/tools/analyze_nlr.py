"""Measurements on maniZL solutions for the paper's predictions.

window(f, Z0)      : zero crossings of mdot_L/rho along Lambda at Z = Z0 (lower: -/+, upper: +/-)
limit_curves(f)    : Lambda of the lower/upper crossings at each Z column
tilt(f0, f1, ...)  : slope d(Lambda_lower)/dZ near Zst of a solution with alignment minus the a = 0 one,
                     against the predicted chi_ZL/chi_ZZ evaluated on the crossing
"""
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A


def zst_of(f):
    return A.zst(f)


def window(f, Z0, Lmin=0.0, Lmax=1.0):
    m = A.column(f["mdot"], f["Z"], Z0)
    L = f["L"]
    cr = [(x, d) for x, d in A.crossings(L, m) if Lmin <= x <= Lmax]
    lo = [x for x, d in cr if d == 1]
    hi = [x for x, d in cr if d == -1]
    return dict(lower=lo, upper=hi, crossings=cr, mdot=m, L=L)


def main_window(f, Z0, guess_lo=None, guess_hi=None):
    """Lower/upper crossing nearest to the guesses (or the first -/+ and the next +/-)."""
    w = window(f, Z0)
    lo = w["lower"]
    hi = w["upper"]
    if guess_lo is not None and lo:
        lo_v = min(lo, key=lambda x: abs(x - guess_lo))
    else:
        lo_v = lo[0] if lo else None
    if guess_hi is not None and hi:
        hi_v = min(hi, key=lambda x: abs(x - guess_hi))
    else:
        hi_v = next((x for x in hi if lo_v is None or x > lo_v), None)
    return lo_v, hi_v, w


def limit_curves(f, guess_lo=None, guess_hi=None, zmin=0.0, zmax=1.0):
    out = []
    for p in range(1, len(f["Z"]) - 1):
        z = f["Z"][p]
        if z < zmin or z > zmax:
            continue
        lo, hi, _ = main_window(f, z, guess_lo, guess_hi)
        out.append((float(z), lo, hi))
    return out


def local_slope(curve, z0, half_width, which=1):
    pts = [(z, c[which]) for c in curve for z in [c[0]] if c[which] is not None and abs(z - z0) <= half_width]
    if len(pts) < 3:
        return None
    z, y = np.array(pts).T
    return float(np.polyfit(z - z0, y, 1)[0])


def predicted_tilt(f, z0, L0):
    """chi_ZL/chi_ZZ at (z0, L0) from the solution's own dissipation-rate fields."""
    zz = A.column(f["chizz"], f["Z"], z0)
    zl = A.column(f["chizl"], f["Z"], z0)
    return float(np.interp(L0, f["L"], zl) / np.interp(L0, f["L"], zz))


def loglog_slopes(x, y):
    x, y = np.log(np.asarray(x, float)), np.log(np.asarray(y, float))
    loc = list(np.diff(y) / np.diff(x))
    fit = float(np.polyfit(x, y, 1)[0]) if len(x) >= 2 else None
    return loc, fit
