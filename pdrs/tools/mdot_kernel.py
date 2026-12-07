"""mdot_L/rho of a (T, Y) field on a maniZL grid, evaluated as PDRs does:
   mdot_L/rho = [w_ref/rho + chi_ZZ/2 Y_ref,ZZ + chi_ZL Y_ref,ZL + chi_LL/2 Y_ref,LL] / Y_ref,L
with Cantera rates (same mechanism) and the dissipation fields of a PDRs output on the same grid."""
import sys
import numpy as np
import cantera as ct
import zl_tools as T


def d1(y, x, axis):
    """central first derivative on a non-uniform grid (interior), one-sided at the ends"""
    y = np.moveaxis(y, axis, 0)
    out = np.zeros_like(y)
    h0 = x[1:-1] - x[:-2]
    h1 = x[2:] - x[1:-1]
    sh = (-1,) + (1,) * (y.ndim - 1)
    h0, h1 = h0.reshape(sh), h1.reshape(sh)
    out[1:-1] = (-h1 / (h0 * (h0 + h1)) * y[:-2] + (h1 - h0) / (h0 * h1) * y[1:-1] + h0 / (h1 * (h0 + h1)) * y[2:])
    out[0] = (y[1] - y[0]) / (x[1] - x[0])
    out[-1] = (y[-1] - y[-2]) / (x[-1] - x[-2])
    return np.moveaxis(out, 0, axis)


def d2(y, x, axis):
    y = np.moveaxis(y, axis, 0)
    out = np.zeros_like(y)
    h0 = x[1:-1] - x[:-2]
    h1 = x[2:] - x[1:-1]
    sh = (-1,) + (1,) * (y.ndim - 1)
    h0, h1 = h0.reshape(sh), h1.reshape(sh)
    out[1:-1] = 2.0 * (y[:-2] / (h0 * (h0 + h1)) - y[1:-1] / (h0 * h1) + y[2:] / (h1 * (h0 + h1)))
    return np.moveaxis(out, 0, axis)


def wref(Tf, Y, species, mech, ref="H2O", p=101325.0):
    """sum_j w_j mdot_j/rho of the reference variable (ref: a species name or {species: weight})"""
    ref = {ref: 1.0} if isinstance(ref, str) else ref
    gas = ct.Solution(T.YAML[mech])
    ks = [(gas.species_index(s_), w_) for s_, w_ in ref.items()]
    nl, nz = Tf.shape
    w = np.zeros((nl, nz))
    for i in range(nl):
        for j in range(nz):
            gas.TPY = Tf[i, j], p, {s: max(float(Y[s][i, j]), 0.0) for s in species}
            w[i, j] = sum(wt * gas.net_production_rates[k] * gas.molecular_weights[k] for k, wt in ks) / gas.density
    return w


def kernel(f, chi, mech, ref="H2O", w=None):
    """f: fields dict (Z, L, T, Y, species); chi: dict(chizz, chill, chizl) arrays (nl x nz);
    ref: the reference species, or {species: weight} for a weighted reference variable"""
    refd = {ref: 1.0} if isinstance(ref, str) else ref
    Z, L = f["Z"], f["L"]
    y = sum(wt * f["Y"][s_] for s_, wt in refd.items())
    if w is None:
        w = wref(f["T"], f["Y"], f["species"], mech, ref)
    yz = d1(y, Z, 1)
    yl = d1(y, L, 0)
    yzz = d2(y, Z, 1)
    yll = d2(y, L, 0)
    yzl = d1(yz, L, 0)
    terms = dict(chem=w, zz=0.5 * chi["chizz"] * yzz, ll=0.5 * chi["chill"] * yll, zl=chi["chizl"] * yzl)
    m = sum(terms.values()) / np.where(np.abs(yl) > 0, yl, np.nan)
    return m, terms, yl
