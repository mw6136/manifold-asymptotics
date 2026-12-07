r"""Closed-form estimates quoted in the text.

Stoichiometry and the asymmetry parameter, the Zel'dovich number of the
diluted hydrogen system, the location of the published computations in the
regime map, the methane evaluation of the advection coefficient, the l = 1
ceilings of the regime map, the condition number of the diffusion tensor,
and the Scholtissek et al. thresholds.  Inputs that come from the
reaction-layer computations (alpha, mu, kappa_0, the pole shifts) are passed
in by run_all.py.
"""

import math
from statistics import NormalDist

Y_O2_AIR = 0.233


def erfcinv(y):
    """Inverse complementary error function (via the normal quantile)."""
    return -NormalDist().inv_cdf(y / 2.0) / math.sqrt(2.0)


# ------------------------------------------------------------ stoichiometry

FUELS = {   # name: mass of O2 per unit mass of fuel, with C=12, H=1, O=16
    "CH4": 2 * 32 / 16.0,
    "C2H4": 3 * 32 / 28.0,
    "n-C7H16": 11 * 32 / 100.0,
    "H2": 0.5 * 32 / 2.0,
}


def z_st(s, Y_F=1.0, Y_O=Y_O2_AIR):
    return 1.0 / (1.0 + s * Y_F / Y_O)


def stoichiometry_table():
    rows = []
    for name, s in FUELS.items():
        Z = z_st(s)
        rows.append(dict(fuel=name, Zst=Z, gamma=1 - 2 * Z, zeta=2 * Z * (1 - Z),
                         betaL_over_beta=1.0 / (2 * Z * (1 - Z))))
    Z = z_st(FUELS["H2"], Y_F=0.03)
    rows.append(dict(fuel="H2 3% in N2", Zst=Z, gamma=1 - 2 * Z, zeta=2 * Z * (1 - Z),
                     betaL_over_beta=1.0 / (2 * Z * (1 - Z))))
    return rows


def diluted_hydrogen(T_u=300.0, LHV=120e6, cp=1290.0, Y_F=0.03):
    """Section 'The Zel'dovich number for the diluted hydrogen system'."""
    Z = z_st(FUELS["H2"], Y_F=Y_F)
    Y_st = Y_F * Z
    dT = Y_st * LHV / cp
    T_ad = T_u + dT
    coef = dT / T_ad ** 2                 # beta = (E_a/R) * coef
    zeta = 2 * Z * (1 - Z)
    out = dict(Zst=Z, Y_H2_st=Y_st, dT=dT, T_ad=T_ad, beta_per_Ta=coef, zeta=zeta)
    for Ta in (1e4, 2e4):
        out["beta_Ta%g" % Ta] = Ta * coef
        out["betaL_Ta%g" % Ta] = Ta * coef / zeta
    return out


def beta_l(beta, Zst):
    return beta / (2 * Zst * (1 - Zst))


# --------------------------------------------- published cases, regime map

CASES = [  # label, R range
    ("Mueller (2020) Figs. 9, 10", (1.0, 100.0)),
    ("Mueller (2020) Fig. 11", (10.0, 1000.0)),
    ("Mueller (2020) Fig. 12", (100.0, 100.0)),
    ("Novoselov et al. (2021) Figs. 14, 18", (10.0, 10.0)),
]


# Layer Zel'dovich number of the diluted hydrogen, estimated in the paper
# (main.tex, sec:beta) from the one-dimensional S-curve computed with PDRs
# (pdrs/results/beta_L_estimates.json); an input here, not recomputed.
BETA_L_H2 = 12.30
BETA_L_H2_RANGE = (8.46, 15.69)


def published_cases(l_prefactor, betaL=BETA_L_H2, betaL_range=BETA_L_H2_RANGE):
    """Pi = R/beta_L^2, sqrt(Pi), R/beta_L and l = P (R/beta_L)^(2/5), sigma = 1,
    at the estimated beta_L of the diluted hydrogen and over its range
    (Table 'Regimes of published computations', tab:cases of the CNF paper)."""
    lo, hi = betaL_range
    rows = []
    for label, (R1, R2) in CASES:
        Pi = (R1 / betaL ** 2, R2 / betaL ** 2)
        Pi_range = (R1 / hi ** 2, R2 / lo ** 2)
        ell = (l_prefactor * (R1 / betaL) ** 0.4, l_prefactor * (R2 / betaL) ** 0.4)
        ell_range = (l_prefactor * (R1 / hi) ** 0.4, l_prefactor * (R2 / lo) ** 0.4)
        rows.append(dict(case=label, R=(R1, R2), Pi=Pi, Pi_range=Pi_range,
                         sqrtPi=(math.sqrt(Pi[0]), math.sqrt(Pi[1])),
                         sqrtPi_range=(math.sqrt(Pi_range[0]), math.sqrt(Pi_range[1])),
                         R_betaL=(R1 / betaL, R2 / betaL), R_betaL_range=(R1 / hi, R2 / lo),
                         ell=ell, ell_range=ell_range))
    return rows


def betaL_range_factors(betaL=BETA_L_H2, betaL_range=BETA_L_H2_RANGE):
    """Factors by which Pi (~ beta_L^-2) and l (~ beta_L^-2/5) change over the range of beta_L."""
    lo, hi = betaL_range
    return dict(Pi=((betaL / hi) ** 2, (betaL / lo) ** 2),
                ell=((betaL / hi) ** 0.4, (betaL / lo) ** 0.4),
                layer_balance=(betaL ** 2, lo ** 2, hi ** 2))


def geometric_means():
    """sqrt(chi_ZZ chi_LL) for the published parameter sets (main.tex Remark
    'Consequence for testing the advection term'), and the evolution/
    alignment threshold 2 sqrt(chi_ZZ chi_LL) of Eq. (mdotcrit).  Where a
    rate is swept, the representative value is the geometric mean of the
    end points (3e1 for Mueller Figs. 9-10, 1e2 for Fig. 11)."""
    sets = {"Mueller Figs. 9, 10": [(1.0, 1e2), (1e2, 1e2)],
            "Mueller Fig. 11": [(1e1, 1e2), (1e1, 1e4)],
            "Mueller Fig. 12": [(1e2, 1e4)],
            "Novoselov Figs. 14, 18": [(1e3, 1e4)]}
    out = {}
    for k, pairs in sets.items():
        g = [math.sqrt(a * b) for a, b in pairs]
        rep = math.sqrt(min(g) * max(g))
        out[k] = dict(range=(min(g), max(g)), representative=rep, threshold=2 * rep)
    return out


def condition_numbers(chi_zz_st=1e3, chi_ll_ref=1e4, s=1.0, Zst=0.5,
                      Z_values=(0.50, 0.30, 0.10, 0.02)):
    """Table 'tab:cond' (CNF): condition number of the diffusion tensor at
    Lambda = 1/2 for the closures of Novoselov et al. (2021)."""
    dZ = Zst * (1 - Zst)
    prof = lambda Z: math.exp(-2 * erfcinv(2 * Z) ** 2)
    rows = []
    for Z in Z_values:
        czz = chi_zz_st * prof(Z) / prof(Zst)
        cll = chi_ll_ref * prof(Z) / prof(Zst)     # same Z-profile at Zst = 1/2
        a = s * math.tanh(2 * (Zst - Z) / dZ)
        czl = a * math.sqrt(czz * cll)
        tr = 0.5 * (czz + cll)
        det = 0.25 * (czz * cll - czl ** 2)
        disc = math.sqrt(tr * tr - 4 * det)
        lmax, lmin = (tr + disc) / 2, (tr - disc) / 2
        rows.append(dict(Z=Z, chi_zz=czz, chi_ll=cll, one_minus_a2=1 - a * a,
                         cond=lmax / lmin))
    return rows


# --------------------------------------------------- methane, ceilings

def methane_table(alpha, mu, kappa_rich, Zst=0.055,
                  cases=((5, 10), (5, 100), (7, 10), (7, 100), (10, 10), (10, 30), (10, 100))):
    """Table 'methane': kappa_0 = beta_L Zst + kappa_rich, l with sigma = 1,
    |c|/|a| = beta_L l / (sqrt(R) kappa_0) in the saturated regime."""
    pref = (1.0 / (abs(mu) * alpha)) ** 0.2
    rows = []
    for beta, R in cases:
        bl = beta_l(beta, Zst)
        k0 = bl * Zst + kappa_rich
        Pk = R / bl ** 2 * k0
        ell = pref * Pk ** 0.4
        rows.append(dict(beta=beta, betaL=bl, R=R, kappa0=k0, Pi_kappa0=Pk, ell=ell,
                         c_over_a=bl * ell / (math.sqrt(R) * k0), valid=ell < 1))
    return pref, rows


def ceilings(alpha0, mu0, alpha9, mu9, kappa_rich9, Zst9=0.055,
             betaL=(5, 10, 20, 50, 100, 200)):
    """l = 1 ceilings of the regime map: R = beta_L^2 sqrt(|mu| alpha)/kappa_0,
    with kappa_0 = beta_L (unit plateau, gamma = 0) and
    kappa_0 = beta_L Zst + kappa_rich (gamma = 0.9)."""
    g0 = [(b, b * b * math.sqrt(abs(mu0) * alpha0) / b) for b in betaL]
    g9 = [(b, b * b * math.sqrt(abs(mu9) * alpha9) / (b * Zst9 + kappa_rich9)) for b in betaL]
    return g0, g9


def scholtissek_thresholds(betaL=(BETA_L_H2_RANGE[0], BETA_L_H2_RANGE[1], 48, 96)):
    return {b: b ** 1.5 for b in betaL}


def run(sym, asym, pain, log=print):
    out = {}
    out["stoichiometry"] = stoichiometry_table()
    out["diluted_h2"] = diluted_hydrogen()
    out["betaL_methane"] = {b: beta_l(b, 0.055) for b in (5, 7, 10)}
    out["betaL_h2"] = {b: beta_l(b, 0.0283) for b in (5, 10)}
    out["tanh4"] = math.tanh(4.0)
    # premixed peak, Lambda = 1 - 1/beta (one reactant in excess) and 1 - 2/beta (at Zst),
    # at the beta of the diluted hydrogen: beta = 2 Zst (1 - Zst) beta_L, Zst = 0.4945
    zf = 2 * 0.4945 * (1 - 0.4945)
    bets = {"mid": zf * BETA_L_H2, "lo": zf * BETA_L_H2_RANGE[0], "hi": zf * BETA_L_H2_RANGE[1]}
    out["premixed_peak"] = {k: dict(beta=b, one=1 - 1.0 / b, two=1 - 2.0 / b) for k, b in bets.items()}
    out["betaL_range_factors"] = betaL_range_factors()
    out["cond"] = condition_numbers()
    out["geometric_means"] = geometric_means()
    out["scholtissek"] = scholtissek_thresholds()
    # symmetric-layer prefactors (paper values and converged values)
    out["published_cases"] = published_cases(0.8294)
    out["published_cases_converged"] = published_cases(sym["scales_exact"]["l_prefactor_Pihat"])
    # gamma = 0.9 coefficients: dedicated (paper), sweep (paper), converged
    g9 = asym["gamma09"]["modes"]
    conv = g9["tangent_exact_tp"]
    sw9 = asym["sweep"][-1]
    out["methane_paper"] = methane_table(4.094, -0.00126, 9.06)
    out["methane_converged"] = methane_table(conv["alpha"], conv["mu"], conv["kappa0_rich"])
    out["methane_sweep"] = methane_table(sw9["alpha"], sw9["mu"], sw9["kappa0_rich"])
    sw0 = asym["sweep"][0]
    out["ceilings_sweep"] = ceilings(sw0["alpha"], sw0["mu"], sw9["alpha"], sw9["mu"], sw9["kappa0_rich"])
    out["ceilings_converged"] = ceilings(sw0["alpha_exact"], sw0["mu_exact"],
                                         sw9["alpha_exact"], sw9["mu_exact"], sw9["kappa0_rich_exact"])
    # ratios quoted in the text
    gt = asym["gamma_table"][0]
    sym_c = sym["mode_exact_tp"]
    out["mu_alpha_gamma0_plateau"] = abs(sym_c["mu_plateau"]) * sym_c["alpha_plateau"]
    out["mu_alpha_gamma09"] = abs(conv["mu"]) * conv["alpha"]
    r = out["mu_alpha_gamma0_plateau"] / out["mu_alpha_gamma09"]
    out["broadening_ratio"] = dict(product_ratio=r, l_ratio=r ** 0.2)
    rs = (abs(sw0["mu"]) * sw0["alpha"]) / (abs(sw9["mu"]) * sw9["alpha"])
    out["broadening_ratio_sweep"] = dict(product_ratio=rs, l_ratio=rs ** 0.2)
    out["weighting_methane_beta5"] = out["methane_paper"][1][0]["betaL"] / (2 * out["methane_paper"][1][0]["kappa0"])
    # advective displacement (forced Painleve, threshold -60)
    fc = pain["forced_cutoffs"]["-60.0"]
    s = dict(zip(fc["c"], fc["s"]))
    s0 = s[0.0]
    out["advective_shift"] = {c: dict(s=s[c], shift=(s[c] - s0) / s0, displacement=s[c] - s0)
                              for c in (-1.15, -1.09, -1.03, 1.03, 1.09, 1.15)}
    # the same with the slow-manifold start (forced_series, threshold -60)
    if "forced_series" in pain:
        fs = dict(zip(pain["forced_series"]["c"], pain["forced_series"]["s"]))
        f0 = fs[0.0]
        out["advective_shift_series"] = {c: dict(s=fs[c], shift=(fs[c] - f0) / f0, displacement=fs[c] - f0)
                                         for c in (-1.15, -1.09, -1.03, 1.03, 1.09, 1.15)}
    return out
