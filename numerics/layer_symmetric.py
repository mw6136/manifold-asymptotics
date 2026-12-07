r"""Symmetric reaction layer, gamma = 0: Linán's problem by RK4 shooting.

Paper (main.tex), section "The asymptotically nonpremixed limit" and
"The zero mode and its delocalization":

    h'' = Da (h^2 - xi^2) exp(-h),   h'(0) = 0,   h'(L) = 1,

integrated by classical fourth-order Runge-Kutta on [0, L] with L = 26 and
step 3e-3, shooting on h(0) and bisecting on Da to satisfy h'(L) = 1.  The
extinction turning point is the minimum of Da(h(0)), located by golden-
section search.  The zero mode

    phi'' = Da_E G'(h_E) phi,   phi(0) = 1,  phi'(0) = 0,
    G(h) = (h^2 - xi^2) e^{-h},  G' = [2h - (h^2 - xi^2)] e^{-h},
    G'' = [2 - 4h + (h^2 - xi^2)] e^{-h},

is integrated alongside h_E, and the normal-form coefficients

    alpha = int G(h_E) phi,   mu = (Da_E/2) int G''(h_E) phi^3,
    kappa_0 = int phi^2 = phi_inf^2 * (domain length) + const,

are evaluated over the whole line (twice the half-line integral) by the
trapezoidal rule on the integration grid.

All integrations are vectorized over a batch of (h(0), Da) pairs, so a
bisection for several h(0) values advances in lock-step.
"""

import math
import numpy as np

from common import golden_section

L_LAYER = 26.0       # half-domain length used in the paper (shooting)
DXI = 3e-3           # RK4 step used in the paper
L_MODE = 30.0        # the zero-mode run: the printed phi_inf = 0.82263 is the
                     # value at xi = 30 (at xi = 26 it is 0.82277); inferred,
                     # since the paper states no separate domain for the mode


def integrate(h0, Da, L=L_LAYER, dxi=DXI, mode=False, marks=(), keep=False):
    """RK4 integration of the symmetric layer from xi = 0 to xi = L.

    h0, Da   : scalars or arrays (broadcast); one trajectory per pair.
    mode     : also integrate the zero-mode equation and accumulate the
               normal-form integrals (trapezoidal rule on the RK4 grid).
    marks    : xi values at which h, phi, phi' are recorded.
    keep     : keep the full profiles (for a single trajectory).

    A trajectory whose h drops below -5 has Da too small (h falls under
    |xi|, the reaction term turns negative and h runs away); it is frozen
    and reported with h'(L) = -inf so that bisection treats it correctly.
    """
    h0 = np.atleast_1d(np.asarray(h0, float))
    Da = np.atleast_1d(np.asarray(Da, float))
    h0, Da = np.broadcast_arrays(h0, Da)
    h = h0.copy()
    p = np.zeros_like(h)
    n = int(round(L / dxi))
    d = L / n
    alive = np.ones(h.shape, bool)
    out = {}

    if not mode:
        def rhs(x, h, p):
            return p, Da * (h * h - x * x) * np.exp(-np.maximum(h, -50.0))
        x = 0.0
        for i in range(n):
            k1h, k1p = rhs(x, h, p)
            k2h, k2p = rhs(x + d / 2, h + d / 2 * k1h, p + d / 2 * k1p)
            k3h, k3p = rhs(x + d / 2, h + d / 2 * k2h, p + d / 2 * k2p)
            k4h, k4p = rhs(x + d, h + d * k3h, p + d * k3p)
            hn = h + d / 6 * (k1h + 2 * k2h + 2 * k3h + k4h)
            pn = p + d / 6 * (k1p + 2 * k2p + 2 * k3p + k4p)
            x = (i + 1) * d
            dead = alive & (hn < -5.0)
            if dead.any():
                alive &= ~dead
            h = np.where(alive, hn, h)
            p = np.where(alive, pn, p)
        out["h_L"] = h
        out["dh_L"] = np.where(alive, p, -np.inf)
        return out

    # with the zero mode and the coefficient integrals
    ph = np.ones_like(h)
    dph = np.zeros_like(h)

    def rhs(x, h, p, ph, dph):
        e = np.exp(-h)
        q = h * h - x * x
        return p, Da * q * e, dph, Da * (2 * h - q) * e * ph

    def integrands(x, h, ph):
        e = np.exp(-h)
        q = h * h - x * x
        return q * e * ph, (2 - 4 * h + q) * e * ph ** 3, ph * ph

    def step(x, s, dt):
        k1 = rhs(x, *s)
        k2 = rhs(x + dt / 2, *[u + dt / 2 * k for u, k in zip(s, k1)])
        k3 = rhs(x + dt / 2, *[u + dt / 2 * k for u, k in zip(s, k2)])
        k4 = rhs(x + dt, *[u + dt * k for u, k in zip(s, k3)])
        return tuple(u + dt / 6 * (a + 2 * b + 2 * c + e)
                     for u, a, b, c, e in zip(s, k1, k2, k3, k4))

    # marks are recorded at their own xi by one partial RK4 step from the
    # grid point just below them (the grid step does not divide 2, 4, 8, 12)
    below = {}
    for m in marks:
        below.setdefault(int(math.floor(m / d + 1e-12)), []).append(m)

    def record(i, x, s):
        for m in below.get(i, ()):
            dt = m - x
            r = s if abs(dt) < 1e-14 else step(x, s, dt)
            out[m] = (r[0].copy(), r[2].copy(), r[3].copy())

    Ia = np.zeros_like(h); Im = np.zeros_like(h); Ik = np.zeros_like(h)
    fa, fm, fk = integrands(0.0, h, ph)
    prof = [] if keep else None
    if keep:
        prof.append((0.0, h[0], p[0], ph[0], dph[0]))
    x = 0.0
    record(0, x, (h, p, ph, dph))
    for i in range(n):
        h, p, ph, dph = step(x, (h, p, ph, dph), d)
        x = (i + 1) * d
        ga, gm, gk = integrands(x, h, ph)
        Ia += 0.5 * d * (fa + ga); Im += 0.5 * d * (fm + gm); Ik += 0.5 * d * (fk + gk)
        fa, fm, fk = ga, gm, gk
        record(i + 1, x, (h, p, ph, dph))
        if keep:
            prof.append((x, h[0], p[0], ph[0], dph[0]))
    out.update(h_L=h, dh_L=p, phi_L=ph, dphi_L=dph,
               alpha=2.0 * Ia,                 # whole line, even integrand
               mu=Da * Im,                     # (Da/2) * 2 * half-line integral
               int_phi2=2.0 * Ik, L=L)
    if keep:
        out["profile"] = np.array(prof)
    return out


def damkohler(h0, lo=1e-3, hi=1e3, rtol=1e-13, sections=2, **kw):
    """Da for which h'(L) = 1, for each h(0) in h0 (bisection in log Da).

    sections = 2 is plain bisection; larger values evaluate sections - 1
    interior points per pass (a vectorized multi-section that converges to
    the same bracketed root in fewer passes).
    """
    h0 = np.atleast_1d(np.asarray(h0, float))
    M = h0.size
    llo = np.full(M, math.log(lo))
    lhi = np.full(M, math.log(hi))
    K = max(1, sections - 1)
    frac = np.arange(1, K + 1) / (K + 1.0)
    while np.max(lhi - llo) > rtol:
        grid = llo[:, None] + (lhi - llo)[:, None] * frac[None, :]
        r = integrate(np.repeat(h0, K), np.exp(grid.ravel()), **kw)
        big = (r["dh_L"] > 1.0).reshape(M, K)
        idx = np.where(big.any(axis=1), big.argmax(axis=1), K)
        rows = np.arange(M)
        new_lo = np.where(idx > 0, grid[rows, np.maximum(idx - 1, 0)], llo)
        new_hi = np.where(idx < K, grid[rows, np.minimum(idx, K - 1)], lhi)
        llo, lhi = new_lo, new_hi
    return np.exp(0.5 * (llo + lhi))


def turning_point(bracket=(2.0, 2.8), tol=1e-6, da_bracket=(0.80, 0.95)):
    """Golden-section search for the minimum of Da(h(0)): (h_E(0), Da_E)."""
    f = lambda x: float(damkohler(x, *da_bracket, sections=16)[0])
    hE, DaE, it = golden_section(f, bracket[0], bracket[1], tol)
    return hE, DaE, it


def zero_mode(h0, Da, L=L_MODE, dxi=DXI, marks=(2.0, 4.0, 8.0, 12.0)):
    """Zero mode and normal-form coefficients at (h0, Da), phi(0) = 1."""
    r = integrate(h0, Da, L=L, dxi=dxi, mode=True, marks=marks, keep=True)
    phi_inf = float(r["phi_L"][0])
    res = dict(h0=float(h0), Da=float(Da), dh_L=float(r["dh_L"][0]),
               phi={m: float(r[m][1][0]) for m in marks},
               dphi={m: float(r[m][2][0]) for m in marks},
               phi_L=phi_inf, dphi_L=float(r["dphi_L"][0]),
               alpha=float(r["alpha"][0]), mu=float(r["mu"][0]))
    # kappa_0 = int phi^2 over |xi| < l/2 = phi_inf^2 l + const  (const from the
    # converged layer contribution int (phi^2 - phi_inf^2) over the line)
    res["kappa0_const"] = float(r["int_phi2"][0]) - phi_inf ** 2 * 2 * L
    res["phi_inf2"] = phi_inf ** 2
    # the same coefficients with phi rescaled to a unit plateau, phi -> phi/phi_inf
    res["alpha_plateau"] = res["alpha"] / phi_inf
    res["mu_plateau"] = res["mu"] / phi_inf ** 3
    res["kappa0_const_plateau"] = res["kappa0_const"] / phi_inf ** 2
    res["profile"] = r["profile"]
    return res


def painleve_scales(alpha, mu, phi_inf2):
    """Prefactors of Eq. (scales) for the symmetric layer:
    l = P1 (Pi_hat^2/sigma)^(1/5) = P2 ((Pi kappa0)^2/sigma)^(1/5),
    A = P3 sqrt(sigma l), with kappa0 ~ phi_inf^2 beta_L."""
    P2 = (1.0 / (abs(mu) * alpha)) ** 0.2
    P1 = P2 * phi_inf2 ** 0.4
    P3 = math.sqrt(alpha / abs(mu))
    return dict(l_prefactor_Pihat=P1, l_prefactor_Pikappa=P2, A_prefactor=P3)


BRANCH_TABLE_H0 = [0.4, 0.8, 1.2, 1.6, 2.0, 2.4, 3.2]
BRANCH_FIGURE_H0 = [1.2, 1.5, 1.8, 2.1, 2.4, 2.7, 3.0, 3.3, 3.6, 3.9, 4.2]
PUBLISHED_TP = (2.3423, 0.84936)     # values printed in main.tex, Eq. (fold)


def run(log=print):
    out = {}
    log("  symmetric layer: S-curve by shooting (L=26, step 3e-3) ...")
    out["branch_table"] = list(zip(BRANCH_TABLE_H0,
                                   damkohler(BRANCH_TABLE_H0).tolist()))
    out["branch_figure"] = list(zip(BRANCH_FIGURE_H0,
                                    damkohler(BRANCH_FIGURE_H0).tolist()))
    log("  symmetric layer: golden-section refinement of the turning point ...")
    hE, DaE, it = turning_point()
    out["turning_point"] = dict(hE0=hE, DaE=DaE, golden_iterations=it)
    log("  symmetric layer: zero mode and coefficients ...")
    zm = zero_mode(hE, DaE)
    out["mode_exact_tp"] = {k: v for k, v in zm.items() if k != "profile"}
    out["mode_exact_tp_profile"] = zm["profile"][::10].tolist()
    # The mode table printed in main.tex was integrated at the rounded turning
    # point (h(0), Da) = (2.3423, 0.84936); reproduce that run as well.
    zp = zero_mode(*PUBLISHED_TP)
    out["mode_published_tp"] = {k: v for k, v in zp.items() if k != "profile"}
    out["scales_exact"] = painleve_scales(zm["alpha"], zm["mu"], zm["phi_inf2"])
    return out


if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps({k: v for k, v in r.items() if "profile" not in k}, indent=1))
