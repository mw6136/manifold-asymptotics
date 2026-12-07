"""Post-processing of PDRs maniZL solutions (fields on the (Z, Lambda) grid)."""
import json
from pathlib import Path
import numpy as np
import zl_tools as T

P_ATM = 101325.0


def load(case_dir):
    s = json.loads((Path(case_dir) / "summary.json").read_text())
    # the case's own output (newest .Y in out/), so that moved or unpacked run directories work;
    # the absolute path recorded in summary.json only as a fallback
    outs = sorted((Path(case_dir) / "out").glob("*.Y"), key=lambda x: x.stat().st_mtime)
    path = outs[-1] if outs else Path(s["file"])
    f = T.read_fields(path)
    f["summary"] = s
    return f


def heat_release(f, mech="ucsd_h2"):
    """Heat release rate [W/m^3] and net production rates [kmol/m^3/s] from Cantera."""
    import cantera as ct
    gas = ct.Solution(T.YAML[mech])
    nl2, nz2 = f["T"].shape
    sa = ct.SolutionArray(gas, (nl2, nz2))
    Y = np.zeros((nl2, nz2, gas.n_species))
    for s in f["species"]:
        Y[:, :, gas.species_index(s)] = f["Y"][s]
    Y = np.clip(Y, 0.0, None)
    sa.TPY = f["T"], P_ATM, Y
    return sa.heat_release_rate, sa.net_production_rates, gas.species_names


def column(a, Zgrid, Z0):
    """Linear interpolation of a (nl2, nz2) array at Z = Z0."""
    i = np.searchsorted(Zgrid, Z0) - 1
    i = min(max(i, 0), len(Zgrid) - 2)
    w = (Z0 - Zgrid[i]) / (Zgrid[i + 1] - Zgrid[i])
    return (1 - w) * a[:, i] + w * a[:, i + 1]


def crossings(L, m):
    """Zero crossings of m(L) (interior points only): list of (L*, +1 for -/+, -1 for +/-)."""
    out = []
    for q in range(1, len(L) - 2):
        a, b = m[q], m[q + 1]
        if a == 0.0:
            continue
        if a * b < 0:
            Ls = L[q] - a * (L[q + 1] - L[q]) / (b - a)
            out.append((float(Ls), 1 if b > a else -1))
    return out


def limits(L, m):
    """Lower burning limit (lowest -/+ crossing), upper (next +/- crossing), peak."""
    cr = crossings(L, m)
    lo = next((x for x, d in cr if d == 1), None)
    hi = next((x for x, d in cr if d == -1 and (lo is None or x > lo)), None)
    inner = m[1:-1]
    k = int(np.argmax(inner)) + 1
    return dict(L_lower=lo, L_upper=hi, mdot_max=float(m[k]), L_at_max=float(L[k]), crossings=cr)


def zst(f):
    """Stoichiometric mixture fraction from the stream compositions (H2 or CH4 fuel)."""
    Yo2 = f["Y"]["O2"][0, 0]
    if "CH4" in f["Y"] and f["Y"]["CH4"][0, -1] > 0.0:
        return Yo2 / (2.0 * 31.998 / 16.043 * f["Y"]["CH4"][0, -1] + Yo2)
    Yf = f["Y"]["H2"][0, -1]
    nu = 0.5 * 31.998 / 2.016
    return Yo2 / (nu * Yf + Yo2)


def lower_limit_curve(f, zmin=None, zmax=None):
    """Lambda of the lower ṁ_Λ zero crossing at each interior Z column."""
    Z, L, m = f["Z"], f["L"], f["mdot"]
    out = []
    for p in range(1, len(Z) - 1):
        if zmin is not None and Z[p] < zmin:
            continue
        if zmax is not None and Z[p] > zmax:
            continue
        lim = limits(L, m[:, p])
        out.append((float(Z[p]), lim["L_lower"], lim["L_upper"]))
    return out
