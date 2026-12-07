"""Relax the fast intermediates of a maniZL start profile before Newton.

  python3 relax_start.py IN.prof OUT.prof [--mech gri30n] [--ref CO2:1,CO:1,H2O:1,H2:1] [--t 1e-6]
                         [--rate-min 0] [--rows LO,HI]

A start profile built from a family of 1-D manifold solutions (floor_start.py) is a blend of
their states, the mixing line and equilibrium.  Between the solutions the blend leaves the fast intermediates of a
hydrocarbon mechanism (CH, CH2(S), CH3O, C2H, ...) far from their quasi-steady values: their
relative production rates |w_k|/(rho Y_k) reach 1e8 1/s, the initial maniZL residual is thousands
of times that of the hydrogen computations, and both Newton and the CVODE transient (steps of 1e-12 s,
each with a banded factorization) stall.  Here each interior state whose largest relative rate
exceeds --rate-min is advanced alone in an adiabatic constant-pressure reactor for --t seconds,
short against transport on the manifold (1/(chi N^2) ~ 1e-4 s) and against the balance of
the 1-D manifold solutions, long against the intermediates.  The reference variable c = sum w_j Y_j, which maniZL
pins to its start value and which defines Lambda, is then restored to its start value at each
point (the difference goes to the largest reference species and is taken from N2), and T is
recomputed at the reactor's enthalpy.  The boundary rows and columns are not touched.
"""
from paths import OUT
import sys, argparse
import numpy as np
import cantera as ct
import zl_tools as T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--mech", default="gri30n")
    ap.add_argument("--ref", default="CO2:1,CO:1,H2O:1,H2:1")
    ap.add_argument("--t", type=float, default=1e-6)
    ap.add_argument("--rate-min", type=float, default=0.0)
    ap.add_argument("--rows", default=None, help="only rows with LO <= Lambda <= HI")
    a = ap.parse_args()
    ref = [(s.split(":")[0], float(s.split(":")[1])) for s in a.ref.split(",")]
    f = T.read_fields(a.inp)
    gas = ct.Solution(T.YAML[a.mech])
    sp = f["species"]
    idx = np.array([gas.species_index(s) for s in sp])
    p = 101325.0
    nl, nz = f["T"].shape
    Tn = f["T"].copy()
    Yn = {s: f["Y"][s].copy() for s in sp}
    lo, hi = (float(x) for x in a.rows.split(",")) if a.rows else (-1.0, 2.0)
    stats = dict(relaxed=0, skipped=0, max_rate_before=0.0, max_rate_after=0.0, max_dc_rel=0.0, max_dT=0.0)

    def rates(Y, Tk):
        gas.TPY = Tk, p, Y
        w = gas.net_production_rates * gas.molecular_weights / gas.density
        return np.abs(w) / np.maximum(gas.Y, 1e-10)

    for q in range(1, nl - 1):
        if not (lo <= f["L"][q] <= hi):
            continue
        for j in range(1, nz - 1):
            Y = np.zeros(gas.n_species)
            Y[idx] = [f["Y"][s][q, j] for s in sp]
            r0 = rates(Y, f["T"][q, j]).max()
            stats["max_rate_before"] = max(stats["max_rate_before"], r0)
            if r0 < a.rate_min:
                stats["skipped"] += 1
                continue
            c0 = sum(w * Y[gas.species_index(s)] for s, w in ref)
            gas.TPY = f["T"][q, j], p, Y
            reac = ct.IdealGasConstPressureReactor(gas, energy="on")
            net = ct.ReactorNet([reac])
            net.rtol, net.atol = 1e-8, 1e-20
            net.advance(a.t)
            h = reac.thermo.enthalpy_mass
            Y1 = reac.thermo.Y.copy()
            c1 = sum(w * Y1[gas.species_index(s)] for s, w in ref)
            # restore the reference variable: the difference goes to the largest reference species, from N2
            s_big, w_big = max(ref, key=lambda r: Y1[gas.species_index(r[0])])
            dY = (c0 - c1) / w_big
            Y1[gas.species_index(s_big)] += dY
            Y1[gas.species_index("N2")] -= dY
            gas.HPY = h, p, Y1
            stats["max_dc_rel"] = max(stats["max_dc_rel"], abs(c1 - c0) / max(c0, 1e-30))
            stats["max_dT"] = max(stats["max_dT"], abs(gas.T - f["T"][q, j]))
            Tn[q, j] = gas.T
            for s, k in zip(sp, idx):
                Yn[s][q, j] = gas.Y[k]
            stats["max_rate_after"] = max(stats["max_rate_after"], rates(gas.Y, gas.T).max())
            stats["relaxed"] += 1
    T.write_start(a.out, f["Z"], f["L"], Tn, Yn, sp)
    print(stats)


if __name__ == "__main__":
    main()
