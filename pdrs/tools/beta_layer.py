"""Zel'dovich number of the reaction layer, beta_L, from the one-dimensional S-curves (maniZ) at their
extinction turning point, for comparison with the estimate of main.tex (beta = 5-10, beta_L = beta / zeta,
zeta = 2 Zst (1 - Zst)).

  python3 beta_layer.py [OUT_JSON]          (default out/beta_L.json)

The reaction-layer problem of main.tex (Linan's near-equilibrium regime) at gamma = 0,
h'' = Da (h^2 - xi^2) exp(-h) with xi = beta_L (Z - Zst), has its extinction turning point at
(h_E(0), Da_E) = (2.3423, 0.84936) (main.tex, numerical solution of the S-curve).  With one-step chemistry the
temperature in the layer is T = T_st - (Delta T / beta) h, so two independent measures follow:

  width    the full width at half maximum of the inner reaction rate Da (h^2 - xi^2) exp(-h) is W_xi (computed
           here); that of the heat release rate of the 1-D manifold solution, or of its fuel consumption rate, in Z is W_Z;
           beta_L = W_xi / W_Z;
  deficit  at the turning point T(Zst) = T_st - Delta T h_E(0) / beta, so beta = Delta T h_E(0) / (T_st - T_E(Zst)),
           beta_L = beta / zeta, and the activation temperature is T_a = beta T_st^2 / Delta T.

T_st is the adiabatic temperature of complete combustion at Zst (the Burke-Schumann limit of one-step chemistry),
Delta T = T_st - T_u, T_u = 300 K.  The measures are taken on the near-symmetric diluted hydrogen (gamma = 0.011) at
the last burning solution of its 201-point S-curve (chi_ZZ^st = 1201.25 1/s; extinction between 1201.25 and
1201.88 1/s).

For the Zst = 0.055 hydrogen (gamma = 0.89) the gamma = 0 layer does not apply, and the gamma = 0.9 turning point
of main.tex (h_E(0) = 19.40) gives beta ~ 35 from the same deficit, far above anything hydrogen chemistry
supports (main.tex leaves the regime of extinction at gamma ~ 0.9 open).  Its beta_L is therefore estimated by
carrying over the activation temperature of the diluted hydrogen (the same H2-O2 chemistry):
beta = T_a Delta T / T_st^2.  The width measure with the gamma = 0 layer and the gamma = 0.9 deficit are kept in
the table as cross-checks.

Model checks (h2dil "model_checks", z055 "cross_checks"): one-step theory is not accurate here, and these record by
how much.  The deficit at the turning point is 31 % of T_st (h_E(0) / beta = 0.38), so the O(1/beta) terms are not
small: read through the full Arrhenius factor exp(-T_a / T) instead of its linearization exp(-h), the same deficit
gives a smaller beta.  Along the burning branch, with Da / Da_E = chi_E / chi and h(0) from the burning branch of the
inner problem, the deficit estimate should not depend on chi if the model held; it does.  The widths depend on how
the rate is normalized (per volume, per mass, per mass and chi), and the two rates differ, where one-step chemistry
has one.  For the Zst = 0.055 hydrogen, the gamma = 0.9 layer at the carried-over beta predicts an extinction deficit
(Delta T / beta) h_E(0) far larger than the computed one.  The spread of these numbers, not the spread of the three
estimates at the turning point alone, is the uncertainty of beta_L: "beta_L_range" (and beta_range, T_a_range, and
the carried-over range of the Zst = 0.055 hydrogen) is that spread; "beta_L_turning_point_range" the three estimates.
"""
from paths import RUNS, OUT
import sys, json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import cantera as ct
import pdrs_driver as D
import zl_tools as T
import systems as SY

H_E, DA_E = 2.3423, 0.84936          # gamma = 0 extinction turning point of main.tex
H_E_09 = 19.40                       # gamma = 0.9 (main.tex, Section on gamma = 0.9)
T_U = 300.0


def inner_width(h0=H_E, Da=DA_E, L=26.0):
    """FWHM in xi of the inner reaction rate Da (h^2 - xi^2) exp(-h) at (h0, Da), and h'(L) (should be 1)."""
    f = lambda x, y: [y[1], Da * (y[0] ** 2 - x ** 2) * np.exp(-max(y[0], -50.0))]
    s = solve_ivp(f, (0.0, L), [h0, 0.0], rtol=1e-11, atol=1e-13, dense_output=True, max_step=0.01)
    x = np.linspace(0.0, L, 26001)
    h, dh = s.sol(x)
    r = Da * (h ** 2 - x ** 2) * np.exp(-h)
    k = int(np.where(r < 0.5 * r[0])[0][0])
    xh = float(np.interp(0.5 * r[0], [r[k], r[k - 1]], [x[k], x[k - 1]]))
    return 2.0 * xh, float(dh[-1])


def shoot(h0, Da, L=26.0):
    """h'(L) of h'' = Da (h^2 - xi^2) exp(-h) with h(0) = h0, h'(0) = 0 (-1e3 once h falls away below xi)."""
    def away(x, y):
        return y[0] - (x - 10.0)
    away.terminal = True
    s = solve_ivp(lambda x, y: [y[1], Da * (y[0] ** 2 - x ** 2) * np.exp(-y[0])], (0.0, L), [h0, 0.0],
                  method="DOP853", rtol=1e-11, atol=1e-13, events=away)
    return -1e3 if s.status == 1 else float(s.y[1, -1])


def da_of_h0(h0):
    """Damkoehler number of the inner solution with h(0) = h0 (h'(L) = 1)."""
    return brentq(lambda Da: shoot(h0, Da) - 1.0, 1e-3, 1e3, xtol=1e-13, rtol=1e-12)


def h0_burning(Da):
    """h(0) on the burning branch (h(0) < h_E(0)) of the inner problem at Da >= Da_E."""
    if Da <= DA_E * (1.0 + 1e-12):
        return H_E
    return brentq(lambda h: da_of_h0(h) - Da, 0.3, H_E, xtol=1e-9)


def fwhm(Z, q):
    """Full width at half maximum of a single-peaked profile q(Z) (linear interpolation of the crossings)."""
    k = int(np.argmax(q))
    half = 0.5 * q[k]
    i = k
    while i > 0 and q[i] > half:
        i -= 1
    j = k
    while j < len(q) - 1 and q[j] > half:
        j += 1
    zl = float(np.interp(half, [q[i], q[i + 1]], [Z[i], Z[i + 1]]))
    zr = float(np.interp(half, [q[j], q[j - 1]], [Z[j], Z[j - 1]]))
    return zr - zl, zl, zr


def flamelet(path, mech, fuel_species, full=False):
    """Z, T and the heat release and fuel consumption rates of a maniZ solution (and, with full=True, also the
    density and chi of the file)."""
    d = D.read_Y(path)
    gas = ct.Solution(T.YAML[mech])
    Z, Tk = np.asarray(d["Z"], float), np.asarray(d["T[K]"], float)
    Y = np.zeros((len(Z), gas.n_species))
    for s in gas.species_names:
        if "Y-" + s in d:
            Y[:, gas.species_index(s)] = np.clip(np.asarray(d["Y-" + s], float), 0.0, None)
    sa = ct.SolutionArray(gas, len(Z))
    sa.TPY = Tk, 101325.0, Y
    k = gas.species_index(fuel_species)
    q, w = sa.heat_release_rate, -sa.net_production_rates[:, k] * gas.molecular_weights[k]
    if full:
        return Z, Tk, q, w, np.asarray(d["density[kg/m^3]"], float), np.asarray(d["Chi[1/s]"], float)
    return Z, Tk, q, w


def burke_schumann(system):
    """Adiabatic temperature of complete combustion (H2 + 1/2 O2 -> H2O) and of equilibrium at Zst."""
    Y = SY.SYSTEMS[system]
    gas, Yf, hf, Yo, ho = T.stream_states(Y["mech"], [tuple(c) for c in Y["fuel"]])
    z = Y["zst"]
    y, h = z * Yf + (1 - z) * Yo, z * hf + (1 - z) * ho
    W = gas.molecular_weights
    n = y / W
    iH2, iO2, iH2O = (gas.species_index(s) for s in ("H2", "O2", "H2O"))
    r = min(n[iH2], 2.0 * n[iO2])
    n[iH2] -= r
    n[iO2] -= 0.5 * r
    n[iH2O] += r
    yb = n * W
    gas.HPY = h, 101325.0, yb / yb.sum()
    t_bs = float(gas.T)
    gas.HPY = h, 101325.0, y
    gas.equilibrate("HP")
    return t_bs, float(gas.T)


def main(out):
    w_xi, slope_L = inner_width()
    res = dict(inner=dict(h_E=H_E, Da_E=DA_E, W_xi=w_xi, h_prime_at_L=slope_L))

    # diluted hydrogen: measured at the last burning solution before extinction
    sysd = SY.SYSTEMS["h2dil"]
    zst = sysd["zst"]
    zeta = 2.0 * zst * (1.0 - zst)
    path = sorted((SY.RUNS / "scurve_h2_fine" / "bis_1201.25" / "out").glob("*.Y"))[0]
    Z, Tk, q, wf = flamelet(path, sysd["mech"], "H2")
    t_bs, t_eq = burke_schumann("h2dil")
    t_e = float(np.interp(zst, Z, Tk))
    dT = t_bs - T_U
    wq, wf_ = fwhm(Z, q), fwhm(Z, wf)
    beta_def = dT * H_E / (t_bs - t_e)
    t_a = beta_def * t_bs ** 2 / dT
    bl = dict(width_heat_release=w_xi / wq[0], width_fuel=w_xi / wf_[0], deficit=beta_def / zeta)
    res["h2dil"] = dict(
        chi=1201.25, chi_extinguished=1201.88, Zst=zst, zeta=zeta, T_st=t_bs, T_eq=t_eq, T_E_at_Zst=t_e,
        W_Z_heat_release=wq[0], W_Z_heat_release_bounds=[wq[1], wq[2]], W_Z_fuel=wf_[0], W_Z_fuel_bounds=[wf_[1], wf_[2]],
        beta_L=bl, beta_L_central=bl["deficit"], beta_L_range=[min(bl.values()), max(bl.values())],
        beta=beta_def, T_a=t_a, beta_range=[min(bl.values()) * zeta, max(bl.values()) * zeta],
        T_a_range=[min(bl.values()) * zeta * t_bs ** 2 / dT, max(bl.values()) * zeta * t_bs ** 2 / dT])

    # how far one-step theory holds: full Arrhenius factor, drift along the burning branch, rate normalization
    t_a_full = H_E / (1.0 / t_e - 1.0 / t_bs)
    b_full = t_a_full * dT / t_bs ** 2
    branch = []
    for name, chi in (("chi_1000", 1000.0), ("chi_1100", 1100.0), ("chi_1150", 1150.0), ("chi_1200", 1200.0),
                      ("bis_1201.25", 1201.25)):
        p = sorted((SY.RUNS / "scurve_h2_fine" / name / "out").glob("*.Y"))[0]
        Zc, Tc, qc, wc = flamelet(p, sysd["mech"], "H2")
        da = DA_E * 1201.25 / chi                     # Da / Da_E = chi_E / chi, chi_E at the last burning solution
        h0 = h0_burning(da)
        w_xi_c = inner_width(h0, da)[0]
        tz = float(np.interp(zst, Zc, Tc))
        bc = h0 * dT / (t_bs - tz)
        branch.append(dict(chi=chi, T_at_Zst=tz, h0=h0, beta=bc, beta_L_deficit=bc / zeta,
                           beta_L_width_heat_release=w_xi_c / fwhm(Zc, qc)[0],
                           beta_L_width_fuel=w_xi_c / fwhm(Zc, wc)[0]))
    _, _, _, _, rho, chiz = flamelet(path, sysd["mech"], "H2", full=True)
    pos = np.where(chiz > 0, chiz, np.inf)
    norm = {}
    for key, rate in (("heat_release", q), ("fuel", wf)):
        norm[key] = dict(per_volume=w_xi / fwhm(Z, rate)[0], per_mass=w_xi / fwhm(Z, rate / rho)[0],
                         per_mass_and_chi=w_xi / fwhm(Z, rate / rho / pos)[0])
    allv = [bl["width_heat_release"], bl["width_fuel"], bl["deficit"], b_full / zeta] + \
        [v for n in norm.values() for v in n.values()] + \
        [r[k] for r in branch for k in ("beta_L_deficit", "beta_L_width_heat_release", "beta_L_width_fuel")]
    res["h2dil"]["model_checks"] = dict(
        deficit_over_T_st=(t_bs - t_e) / t_bs, h_E_over_beta=H_E / beta_def,
        full_arrhenius=dict(T_a=t_a_full, beta=b_full, beta_L=b_full / zeta),
        branch=branch, width_normalization=norm,
        note="one-step theory at beta ~ 6: the O(1/beta) terms are not small; the deficit estimate drifts along "
             "the burning branch, and the widths depend on the rate and its normalization")
    # the range used for beta_L (bars of the figures) is the spread of all of these; the three estimates at the
    # turning point alone are kept as beta_L_turning_point_range
    lo_all, hi_all = min(allv), max(allv)
    res["h2dil"].update(beta_L_turning_point_range=[min(bl.values()), max(bl.values())],
                        beta_L_range=[lo_all, hi_all], beta_range=[lo_all * zeta, hi_all * zeta],
                        T_a_range=[x * zeta * t_bs ** 2 / dT for x in (lo_all, hi_all)])

    # Zst = 0.055 hydrogen: activation temperature carried over; cross-checks kept
    sysz = SY.SYSTEMS["z055"]
    zst2 = sysz["zst"]
    zeta2 = 2.0 * zst2 * (1.0 - zst2)
    t_bs2, t_eq2 = burke_schumann("z055")
    dT2 = t_bs2 - T_U
    fam = json.loads((SY.RUNS / sysz["fam"] / "family.json").read_text())
    top = max((m for m in fam["members"] if m["branch"] == "upper"), key=lambda m: m["chi"])
    s_ = top["file"]
    i = s_.find("/runs/")
    path2 = SY.RUNS / s_[i + 6:] if i >= 0 else Path(s_)
    Z2, T2, q2, wf2 = flamelet(path2, sysz["mech"], "H2")
    t_e2 = float(np.interp(zst2, Z2, T2))
    conv = lambda ta: ta * dT2 / t_bs2 ** 2
    b2 = conv(t_a)
    b2r = [conv(x) for x in res["h2dil"]["T_a_range"]]
    res["z055"] = dict(
        Zst=zst2, zeta=zeta2, T_st=t_bs2, T_eq=t_eq2, beta=b2, beta_L_central=b2 / zeta2,
        beta_L_range=[b2r[0] / zeta2, b2r[1] / zeta2], method="activation temperature of the diluted hydrogen",
        cross_checks=dict(
            chi=top["chi"], T_E_at_Zst=t_e2, W_Z_heat_release=fwhm(Z2, q2)[0], W_Z_fuel=fwhm(Z2, wf2)[0],
            beta_L_width_gamma0_layer=[w_xi / fwhm(Z2, q2)[0], w_xi / fwhm(Z2, wf2)[0]],
            beta_deficit_gamma09=dT2 * H_E_09 / (t_bs2 - t_e2),
            deficit=t_bs2 - t_e2, deficit_gamma09_at_beta=dT2 * H_E_09 / b2,
            note="the gamma = 0 layer does not apply at gamma = 0.89; the gamma = 0.9 deficit gives a beta that "
                 "hydrogen chemistry does not support"))
    res["paper_estimate"] = dict(beta=[5, 10], beta_L_h2dil=[10, 20], beta_L_ch4=[48, 96], T_a=[1e4, 2e4])
    Path(out).write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    r = main(sys.argv[1] if len(sys.argv) > 1 else OUT + "/beta_L.json")
    d, z = r["h2dil"], r["z055"]
    print("inner: W_xi = %.4f (h'(L) = %.5f)" % (r["inner"]["W_xi"], r["inner"]["h_prime_at_L"]))
    print("h2dil: W_Z(q) = %.4f, W_Z(fuel) = %.4f, T_st = %.1f K, T_E(Zst) = %.1f K" % (
        d["W_Z_heat_release"], d["W_Z_fuel"], d["T_st"], d["T_E_at_Zst"]))
    print("       beta_L: width(q) %.2f, width(fuel) %.2f, deficit %.2f; beta = %.2f, T_a = %.0f K" % (
        d["beta_L"]["width_heat_release"], d["beta_L"]["width_fuel"], d["beta_L"]["deficit"], d["beta"], d["T_a"]))
    m = d["model_checks"]
    print("       checks: deficit/T_st = %.3f; full Arrhenius beta_L = %.2f; along the branch %s; widths %s; "
          "range %.2f-%.2f (turning point %.2f-%.2f)" % (
              m["deficit_over_T_st"], m["full_arrhenius"]["beta_L"],
              ["%g: %.2f" % (r["chi"], r["beta_L_deficit"]) for r in m["branch"]],
              {k: ["%.2f" % x for x in v.values()] for k, v in m["width_normalization"].items()},
              *d["beta_L_range"], *d["beta_L_turning_point_range"]))
    print("z055:  beta = %.2f, beta_L = %.1f (%.1f-%.1f); cross-checks %s" % (
        z["beta"], z["beta_L_central"], z["beta_L_range"][0], z["beta_L_range"][1],
        {k: v for k, v in z["cross_checks"].items() if k != "note"}))
