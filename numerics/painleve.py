r"""Reduced amplitude equations near the turning point.

1. Two-fifths scaling (main.tex, "Numerical verification of the exponent"):

       eps A'' = -|mu| A^2 - alpha sigma (Lambda - Lambda_c),  eps = Pi kappa_0,

   integrated from the quasi-static burning branch at Lambda - Lambda_c = -1
   (A = sqrt(alpha sigma |x| / |mu|), A' = its slope) with fixed-step RK4,
   step 1e-5.  The blow-up x* is the first grid point at which A < -50.

2. Forced Painleve-I equation (main.tex, "Magnitude of the advective
   displacement"):

       A'' + c A' = -A^2 - s,

   integrated from the quasi-static branch A = sqrt(-s), A' = -1/(2 sqrt(-s))
   at s = -6 with RK4, step 1e-3.  The pole s* is where A crosses the
   threshold (-60 for the tabulated values), located by linear interpolation
   within the step.

3. The first real pole of the tritronquee solution of y'' = 6 y^2 + t, the
   reference value t* = -2.384 quoted in the paper, computed independently.

For c < 0 the advection term is a negative damping: oscillations about the
quasi-static branch grow forward in s, so the blow-up location depends on
where (and how) the integration is started.  start_sensitivity() measures
this, and run() also returns the pole curve started on the slow manifold,
A = sqrt(u) + c/(4u) + 1/(8u^2) with u = -s ("forced_series"), which is far
less sensitive to the start.
"""

import math
import numpy as np


# --------------------------------------------------------------------------
# 1. two-fifths scaling
# --------------------------------------------------------------------------

EPS_VALUES = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]


def two_fifths(eps=EPS_VALUES, mu=-0.52552, alpha=2.21997, sigma=1.0,
               x0=-1.0, dx=1e-5, cutoff=-50.0):
    """Blow-up location x* for each eps (vectorized fixed-step RK4)."""
    eps = np.asarray(eps, float)
    m = abs(mu)
    A = np.full(eps.shape, math.sqrt(alpha * sigma * (-x0) / m))
    dA = np.full(eps.shape, -0.5 * math.sqrt(alpha * sigma / m) / math.sqrt(-x0))
    xstar = np.full(eps.shape, np.nan)
    alive = np.ones(eps.shape, bool)

    def f(x, A, dA):
        return dA, (-m * A * A - alpha * sigma * x) / eps

    n = 0
    x = x0
    while alive.any():
        k1 = f(x, A, dA)
        k2 = f(x + dx / 2, A + dx / 2 * k1[0], dA + dx / 2 * k1[1])
        k3 = f(x + dx / 2, A + dx / 2 * k2[0], dA + dx / 2 * k2[1])
        k4 = f(x + dx, A + dx * k3[0], dA + dx * k3[1])
        An = A + dx / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        dAn = dA + dx / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        n += 1
        x = x0 + n * dx
        hit = alive & (An < cutoff)
        if hit.any():
            xstar[hit] = x                       # first grid point past cutoff
            alive &= ~hit
        A = np.where(alive, An, A)
        dA = np.where(alive, dAn, dA)
        if x > 10.0:
            break
    return xstar


def local_slopes(eps, xstar):
    e = np.log(np.asarray(eps)); x = np.log(np.asarray(xstar))
    return np.diff(x) / np.diff(e)


# --------------------------------------------------------------------------
# 2. forced Painleve-I
# --------------------------------------------------------------------------

C_FIGURE = [-1.2, -1.15, -1.1, -1.05, -1.0, -0.95, -0.9, -0.85, -0.8, -0.75,
            -0.7, -0.65, -0.6, -0.45, -0.3, -0.15, 0.0, 0.15, 0.3, 0.45, 0.6,
            0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2]
C_TABLE = [-1.0, -0.6, -0.3, 0.0, 0.3, 0.6, 1.0]
C_METHANE = [-1.15, -1.09, -1.03, 1.03, 1.09, 1.15]


def quasi_static_ic(s0, c, kind="plain"):
    """Initial condition on the burning branch at s0 < 0.
    plain : A = sqrt(-s), A' = d/ds sqrt(-s)                (paper)
    series: A = sqrt(u) + c/(4u) + 1/(8u^2), u = -s, and its derivative
            (the slow-manifold expansion of A'' + cA' = -A^2 - s)."""
    u = -s0
    c = np.asarray(c, float)
    if kind == "plain":
        A = math.sqrt(u) + 0 * c
        dA = -0.5 / math.sqrt(u) + 0 * c
    else:
        A = math.sqrt(u) + c / (4 * u) + 1 / (8 * u * u)
        dA = -0.5 / math.sqrt(u) + c / (4 * u * u) + 1 / (4 * u ** 3)
    return A, dA


def forced_pole(c=C_FIGURE, s0=-6.0, ds=1e-3, cutoff=-60.0, ic="plain"):
    """Pole s*(c) of A'' + cA' = -A^2 - s (vectorized RK4, interpolated)."""
    c = np.asarray(c, float)
    A, dA = quasi_static_ic(s0, c, ic)
    A = np.array(A, float) * np.ones(c.shape); dA = np.array(dA, float) * np.ones(c.shape)
    out = np.full(c.shape, np.nan)
    alive = np.ones(c.shape, bool)

    def f(s, A, dA):
        return dA, -A * A - s - c * dA

    n = 0
    s = s0
    while alive.any() and s < 20.0:
        k1 = f(s, A, dA)
        k2 = f(s + ds / 2, A + ds / 2 * k1[0], dA + ds / 2 * k1[1])
        k3 = f(s + ds / 2, A + ds / 2 * k2[0], dA + ds / 2 * k2[1])
        k4 = f(s + ds, A + ds * k3[0], dA + ds * k3[1])
        An = A + ds / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        dAn = dA + ds / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        n += 1
        sn = s0 + n * ds
        hit = alive & (An < cutoff)
        if hit.any():
            out[hit] = s + ds * (A[hit] - cutoff) / (A[hit] - An[hit])
            alive &= ~hit
        A = np.where(alive, An, A)
        dA = np.where(alive, dAn, dA)
        s = sn
    return out


def start_sensitivity(c=(-1.2, -1.15, -1.03, -0.6, -0.3, 0.0, 1.03, 1.15),
                      starts=(-5.0, -5.5, -6.0, -6.5, -7.0, -8.0),
                      kinds=("plain", "series")):
    """s*(c) for several starting points and initial conditions."""
    table = {}
    for kind in kinds:
        for s0 in starts:
            table[(kind, s0)] = forced_pole(c, s0=s0, ic=kind).tolist()
    return list(c), table


# --------------------------------------------------------------------------
# 3. tritronquee pole (reference value)
# --------------------------------------------------------------------------

def _dopri5_to_threshold(f, t0, y0, threshold, rtol=1e-12, atol=1e-14, h=1e-3):
    """Dormand-Prince 5(4) until y[0] drops below threshold; returns (t, y)."""
    c2, c3, c4, c5 = 1/5, 3/10, 4/5, 8/9
    a = [[], [1/5], [3/40, 9/40], [44/45, -56/15, 32/9],
         [19372/6561, -25360/2187, 64448/6561, -212/729],
         [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656]]
    b = [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]
    e = [71/57600, 0, -71/16695, 71/1920, -17253/339200, 22/525, -1/40]
    t = t0; y = np.array(y0, float); k1 = f(t, y)
    while True:
        k2 = f(t + c2*h, y + h*a[1][0]*k1)
        k3 = f(t + c3*h, y + h*(a[2][0]*k1 + a[2][1]*k2))
        k4 = f(t + c4*h, y + h*(a[3][0]*k1 + a[3][1]*k2 + a[3][2]*k3))
        k5 = f(t + c5*h, y + h*(a[4][0]*k1 + a[4][1]*k2 + a[4][2]*k3 + a[4][3]*k4))
        k6 = f(t + h, y + h*(a[5][0]*k1 + a[5][1]*k2 + a[5][2]*k3 + a[5][3]*k4 + a[5][4]*k5))
        yn = y + h*(b[0]*k1 + b[2]*k3 + b[3]*k4 + b[4]*k5 + b[5]*k6)
        k7 = f(t + h, yn)
        err = h*(e[0]*k1 + e[2]*k3 + e[3]*k4 + e[4]*k5 + e[5]*k6 + e[6]*k7)
        sc = atol + rtol*np.maximum(np.abs(y), np.abs(yn))
        en = math.sqrt(float(np.mean((err/sc)**2)))
        if en <= 1.0:
            t, y, k1 = t + h, yn, k7
            if y[0] < threshold:
                return t, y
        h *= min(5.0, max(0.2, 0.9*en**-0.2)) if en > 0 else 5.0


def tritronquee_pole(s0=-30.0):
    """First real pole of the tritronquee solution of A'' = -A^2 - s, and the
    corresponding t* of y'' = 6 y^2 + t (A = -6^(3/5) y, s = 6^(1/5) t).

    Starts on the slow-manifold expansion A = u^(1/2) + u^(-2)/8
    - (49/128) u^(-9/2), u = -s, integrates to A = -1e6 and corrects with the
    Laurent behavior A ~ -6/(s* - s)^2."""
    u = -s0
    A = math.sqrt(u) + 1/(8*u*u) - 49/(128*u**4.5)
    dA = -(0.5/math.sqrt(u) - 0.25/u**3 + 4.5*49/(128*u**5.5))
    f = lambda s, y: np.array([y[1], -y[0]**2 - s])
    s, y = _dopri5_to_threshold(f, s0, [A, dA], -1e6)
    s_pole = s + math.sqrt(6.0/abs(y[0]))
    return s_pole, -s_pole / 6**0.2


def run(mu=-0.52552, alpha=2.21997, mu_alt=None, alpha_alt=None, log=print):
    out = {}
    log("  Painleve: two-fifths scaling (RK4, step 1e-5) ...")
    x = two_fifths(mu=mu, alpha=alpha)
    out["two_fifths"] = dict(eps=EPS_VALUES, xstar=x.tolist(),
                             ratio=(x / np.asarray(EPS_VALUES) ** 0.4).tolist(),
                             local_slope=local_slopes(EPS_VALUES, x).tolist(),
                             mu=mu, alpha=alpha)
    if mu_alt is not None:
        xa = two_fifths(mu=mu_alt, alpha=alpha_alt)
        out["two_fifths_alt"] = dict(xstar=xa.tolist(), mu=mu_alt, alpha=alpha_alt,
                                     ratio=(xa / np.asarray(EPS_VALUES) ** 0.4).tolist(),
                                     local_slope=local_slopes(EPS_VALUES, xa).tolist())
    log("  Painleve: forced equation, pole against c ...")
    out["forced_figure"] = dict(c=C_FIGURE, s=forced_pole(C_FIGURE).tolist())
    # the same, started on the slow manifold (robust for c < 0; see run_all notes)
    cs = sorted(set(C_FIGURE + C_METHANE))
    out["forced_series"] = dict(c=cs, s=forced_pole(cs, ic="series").tolist())
    cs = C_TABLE + C_METHANE
    out["forced_cutoffs"] = {str(cut): dict(c=cs, s=forced_pole(cs, cutoff=cut).tolist())
                             for cut in (-50.0, -60.0, -200.0)}
    log("  Painleve: tritronquee reference pole ...")
    sp, tp = tritronquee_pole()
    out["tritronquee"] = dict(s_pole=sp, t_pole=tp)
    log("  Painleve: dependence on the starting point ...")
    c, tab = start_sensitivity()
    out["start_sensitivity"] = dict(c=c, runs={"%s s0=%g" % k: v for k, v in tab.items()})
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(run(), indent=1))
