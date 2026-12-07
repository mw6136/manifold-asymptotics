r"""Asymmetric reaction layer: finite differences and Newton continuation.

Paper (main.tex), section "The asymmetric flame and the advection
coefficient":

    h'' = Da (h^2 - xi^2) exp(-h + gamma xi),   h'(-L1) = -1,  h'(L2) = +1,

is discretized with the three-point central difference on a uniform grid
(ghost points carry the Neumann conditions) and solved by Newton's method
with Da as an extra unknown and the central value h(0) pinned as the
continuation parameter.  Each Newton step solves the bordered system

    [ J_h   dF/dDa ] [dh ]     [ F           ]
    [ e_0^T   0    ] [dDa] = - [ h(0) - h0   ]

by block elimination: one Thomas pass for two right-hand sides gives
J_h^{-1} F and J_h^{-1} dF/dDa, and the pinned row fixes dDa.

The turning point is the minimum of Da(h(0)).  The zero mode phi (null
vector of J_h at the turning point) is obtained three ways, as in the paper:
forward marching of the discrete equation from phi(-L1) = 1, phi'(-L1) = 0;
inverse iteration on J_h; and the branch tangent dh/dh(0) by central
differences.  The coefficients use the trapezoidal rule on the grid:

    alpha = int G(h_E) phi,  mu = (Da_E/2) int G''(h_E) phi^3,
    kappa_0 = int phi^2,     C = (phi_+^2 - phi_-^2)/(phi_+^2 + phi_-^2).
"""

import math
import numpy as np

from common import golden_section, linan_correlation, thomas, trapezoid


class Layer:
    """Discretized layer problem at fixed gamma on [-L1, L2]."""

    def __init__(self, gamma, L1, L2, dxi):
        self.gamma = gamma
        self.d = dxi
        n1 = int(round(L1 / dxi)); n2 = int(round(L2 / dxi))
        self.xi = np.arange(-n1, n2 + 1) * dxi
        self.i0 = n1                       # index of xi = 0
        self.N = n1 + n2 + 1
        self.ex = np.exp(gamma * self.xi)
        self.xi2 = self.xi ** 2
        # tridiagonal coefficients of the scaled operator h_{i-1} - 2 h_i + h_{i+1};
        # the Neumann ghost points double the single neighbor in the end rows
        self.a = np.ones(self.N); self.c = np.ones(self.N)
        self.a[0] = 0.0; self.c[-1] = 0.0
        self.c[0] = 2.0; self.a[-1] = 2.0

    def G(self, h):
        return (h * h - self.xi2) * np.exp(-h) * self.ex

    def G1(self, h):
        q = h * h - self.xi2
        return (2 * h - q) * np.exp(-h) * self.ex

    def G2(self, h):
        q = h * h - self.xi2
        return (2 - 4 * h + q) * np.exp(-h) * self.ex

    def residual(self, h, Da):
        """F_i = h_{i-1} - 2 h_i + h_{i+1} - dxi^2 Da G(h_i), scaled by dxi^2."""
        F = np.empty_like(h)
        F[1:-1] = h[:-2] - 2 * h[1:-1] + h[2:]
        F[0] = 2 * h[1] - 2 * h[0] + 2 * self.d       # h'(-L1) = -1
        F[-1] = 2 * h[-2] - 2 * h[-1] + 2 * self.d    # h'(+L2) = +1
        return F - self.d ** 2 * Da * self.G(h)

    def jacobian_diagonal(self, h, Da):
        return -2.0 - self.d ** 2 * Da * self.G1(h)

    def newton(self, h0, h, Da, tol=1e-9, maxit=40):
        """Solve F(h, Da) = 0 with h(0) = h0; returns (h, Da, iterations)."""
        d2 = self.d ** 2
        for it in range(maxit):
            F = self.residual(h, Da)
            b = self.jacobian_diagonal(h, Da)
            fD = -d2 * self.G(h)
            x, y = thomas(self.a, b, self.c, -F, -fD)
            x = np.asarray(x); y = np.asarray(y)
            dDa = (h0 - h[self.i0] - x[self.i0]) / y[self.i0]
            dh = x + dDa * y
            h = h + dh
            Da = Da + dDa
            if not (np.all(np.isfinite(h)) and math.isfinite(Da)):
                raise RuntimeError("Newton diverged at h(0) = %g" % h0)
            if np.max(np.abs(dh)) < tol and abs(dDa) < 1e-12:
                return h, Da, it + 1
        raise RuntimeError("Newton did not converge at h(0) = %g" % h0)

    def hyperbola(self, h0):
        """Initial guess h = sqrt(xi^2 + h(0)^2)."""
        return np.sqrt(self.xi2 + h0 ** 2)

    def trapz(self, f):
        return float(trapezoid(f, self.xi))


class Branch:
    """Solutions on one S-curve (fixed gamma), keyed by h(0).

    solve(h0) walks from the nearest stored solution in steps of at most
    `step` in h(0), using each converged solution as the next initial guess.
    """

    def __init__(self, layer, step=0.1):
        self.layer = layer
        self.step = step
        self.sol = {}

    def add(self, h0, h, Da):
        self.sol[float(h0)] = (h, Da)

    def solve(self, h0):
        h0 = float(h0)
        if h0 in self.sol:
            return self.sol[h0]
        k = min(self.sol, key=lambda x: abs(x - h0))
        h, Da = self.sol[k]
        cur = k
        while abs(h0 - cur) > 1e-14:
            nxt = cur + max(-self.step, min(self.step, h0 - cur))
            h, Da, _ = self.layer.newton(nxt, h + (nxt - cur), Da)
            cur = nxt
        self.sol[h0] = (h, Da)
        return h, Da

    def Da(self, h0):
        return self.solve(h0)[1]


def branch_at_gamma(gamma, L1, L2, dxi, h0=3.0, dg=0.025, log=None):
    """Continue from gamma = 0 (hyperbola guess) to `gamma` at fixed h(0),
    halving the step on failure; returns a Branch holding that solution."""
    lay = Layer(0.0, L1, L2, dxi)
    h, Da, _ = lay.newton(h0, lay.hyperbola(h0), 0.85)
    g = 0.0
    step = dg
    failures = 0
    while g < gamma - 1e-12:
        gn = min(g + step, gamma)
        lay = Layer(gn, L1, L2, dxi)
        try:
            h, Da, _ = lay.newton(h0, h, Da)
            g = gn
            step = min(step * 1.5, dg)
        except RuntimeError:
            step *= 0.5
            failures += 1
            if step < 1e-6:
                raise
    br = Branch(lay)
    br.add(h0, h, Da)
    if log:
        log("    gamma continuation to %.3f: %d step halvings" % (gamma, failures))
    return br


def golden_turning_point(br, lo, hi, tol=1e-8):
    """Minimum of Da(h(0)) on [lo, hi] by golden-section search."""
    hE, DaE, it = golden_section(br.Da, lo, hi, tol)
    return hE, DaE


# -------------------------------------------------------------- zero modes

def mode_forward(layer, h, Da):
    """March phi_{i+1} = 2 phi_i - phi_{i-1} + dxi^2 Da G'_i phi_i from
    phi(-L1) = 1, phi'(-L1) = 0.  Returns phi and phi'(+L2)."""
    d2 = layer.d ** 2
    g1 = (d2 * Da * layer.G1(h)).tolist()
    N = layer.N
    ph = [0.0] * N
    ph[0] = 1.0
    ph[1] = ph[0] + 0.5 * g1[0] * ph[0]           # ghost point phi_{-1} = phi_1
    for i in range(1, N - 1):
        ph[i + 1] = 2 * ph[i] - ph[i - 1] + g1[i] * ph[i]
    ghost = 2 * ph[-1] - ph[-2] + g1[-1] * ph[-1]
    dphi_end = (ghost - ph[-2]) / (2 * layer.d)
    return np.array(ph), dphi_end


def mode_inverse_iteration(layer, h, Da, iterations=30, seed=None):
    """Inverse iteration on the tridiagonal J_h, seeded with a Newton update
    -J_h^{-1} F (F evaluated at a slightly perturbed state when h is already
    converged).  Normalized to phi(-L1) = 1."""
    b = layer.jacobian_diagonal(h, Da)
    if seed is None:
        F = layer.residual(h + 1e-3 * np.cos(layer.xi), Da)
        seed = -F
    zero = np.zeros(layer.N)
    v, _ = thomas(layer.a, b, layer.c, seed, zero)
    v = np.asarray(v)
    for _ in range(iterations):
        v = v / np.max(np.abs(v))
        v, _ = thomas(layer.a, b, layer.c, v, zero)
        v = np.asarray(v)
    return v / v[0]


def mode_tangent(br, h0, step):
    """Branch tangent dh/dh(0) by central differences, phi(-L1) = 1."""
    hp, _ = br.solve(h0 + step)
    hm, _ = br.solve(h0 - step)
    ph = (hp - hm) / (2 * step)
    return ph / ph[0]


def coefficients(layer, h, Da, phi):
    phi_m, phi_p = phi[0], phi[-1]
    C = (phi_p ** 2 - phi_m ** 2) / (phi_p ** 2 + phi_m ** 2)
    k0 = layer.trapz(phi ** 2)
    lean = float(trapezoid((phi ** 2)[:layer.i0 + 1], layer.xi[:layer.i0 + 1]))
    return dict(alpha=layer.trapz(layer.G(h) * phi),
                mu=0.5 * Da * layer.trapz(layer.G2(h) * phi ** 3),
                kappa0=k0, kappa0_lean=lean, kappa0_rich=k0 - lean,
                phi_minus=float(phi_m), phi_plus=float(phi_p), C=float(C))


# --------------------------------------------------------- the computations

GAMMA_TABLE = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]


def run_gamma_table(log=print):
    """Turning point and forward-marched zero mode, gamma = 0..0.5,
    domain [-25, 25], step 0.02 (main.tex 'Validation against Linan's
    correlation' and 'The zero mode and the contrast measure')."""
    rows = []
    for g in GAMMA_TABLE:
        br = branch_at_gamma(g, 25.0, 25.0, 0.02)
        hE, DaE = golden_turning_point(br, 1.8, 4.5)
        h, Da = br.solve(hE)
        phi, dphi_end = mode_forward(br.layer, h, Da)
        co = coefficients(br.layer, h, Da, phi)
        lin = linan_correlation(g)
        rows.append(dict(gamma=g, hE0=hE, DaE=DaE, linan=lin, ratio=DaE / lin,
                         dphi_end=dphi_end, kappa0_over_2L=co["kappa0"] / 50.0, **co))
        log("    gamma=%.1f  h_E(0)=%.4f  Da_E=%.6f  C=%.4f  alpha=%.4f  mu=%.4f"
            % (g, hE, DaE, co["C"], co["alpha"], co["mu"]))
    return rows


def run_gamma09(log=print):
    """gamma = 0.9 on the asymmetric domain [-30, 120]
    (main.tex 'The physically relevant case: gamma = 0.9')."""
    out = {}
    # grid and domain checks at h(0) = 10
    out["grid_check"] = []
    for dx in (0.08, 0.04, 0.02):
        br = branch_at_gamma(0.9, 30.0, 120.0, dx)
        out["grid_check"].append((dx, br.Da(10.0)))
    out["domain_check"] = []
    for L2 in (80.0, 120.0, 200.0):
        br = branch_at_gamma(0.9, 30.0, L2, 0.02)
        out["domain_check"].append((L2, br.Da(10.0)))
    br = branch_at_gamma(0.9, 30.0, 120.0, 0.02, log=log)
    lay = br.layer
    # Newton from the hyperbola guess (fails near the turning point)
    out["hyperbola_guess"] = {}
    for h0 in (10.0, 19.4):
        try:
            lay.newton(h0, lay.hyperbola(h0), 0.25)
            out["hyperbola_guess"][h0] = "converges"
        except RuntimeError:
            out["hyperbola_guess"][h0] = "fails"
    out["table"] = [(h0, br.Da(h0)) for h0 in (16.0, 18.0, 20.0, 22.0, 24.0)]
    hE, DaE = golden_turning_point(br, 18.0, 21.0, tol=1e-6)
    out["turning_point"] = dict(hE0=hE, DaE=DaE, linan=linan_correlation(0.9),
                                ratio=DaE / linan_correlation(0.9),
                                Da_at_19_40=br.Da(19.40))
    j = lambda x: int(round((x + 30.0) / lay.d))
    modes = {}
    for tag, h0 in (("exact_tp", hE), ("published_19.40", 19.40)):
        h, Da = br.solve(h0)
        v = mode_inverse_iteration(lay, h, Da)
        co = coefficients(lay, h, Da, v)
        co["phi_at"] = {x: float(v[j(x)]) for x in (-20.0, -5.0, 0.0, 20.0)}
        modes["inverse_iteration_" + tag] = co
    h, Da = br.solve(hE)
    t = mode_tangent(br, hE, 1e-3)
    modes["tangent_exact_tp"] = coefficients(lay, h, Da, t)
    out["modes"] = modes
    for k, v in modes.items():
        log("    %-34s alpha=%.4f  mu=%.6f  kappa0=%.2f (lean %.2f)"
            % (k, v["alpha"], v["mu"], v["kappa0"], v["kappa0_lean"]))
    return out


def run_inverse_iteration_trap(log=print, points=((0.0, 2.345), (0.1, 2.388))):
    """Inverse iteration on the long domain at the stencil-located turning
    points (gamma = 0 and 0.1), the failure described in the Remark
    'Computing the zero mode: two methods, one trap'."""
    out = []
    for g, h0 in points:
        br = branch_at_gamma(g, 30.0, 120.0, 0.02, h0=2.35)
        h, Da = br.solve(h0)
        v = mode_inverse_iteration(br.layer, h, Da, iterations=50)
        co = coefficients(br.layer, h, Da, v)
        out.append(dict(gamma=g, h0=h0, C=co["C"]))
    return out


SWEEP_GAMMAS = [round(0.025 * k, 3) for k in range(37)]


def run_sweep(log=print, stencil_rel=0.04525, stencil_rel_gamma0=0.02056,
              tangent_rel=0.02, accurate=True):
    """Turning point and coefficients across gamma in [0, 0.9], step 0.025,
    on [-30, 120] with step 0.02 (main.tex 'Coefficients across the full
    range of gamma').

    As in the paper, a seven-point stencil in h(0) is fitted with a parabola
    and recentred on its vertex until the vertex stops moving; the vertex is
    the turning point, and the mode is the branch tangent Eq. (tangentmode)
    from central differences about it.

    The paper does not record the stencil spacing or the tangent step.  The
    defaults were found by matching the published locus and coefficients:
    spacing 0.04525 h(0) (about h(0)/22) for gamma > 0 and 0.02056 h(0) at
    gamma = 0, tangent step 0.02 h(0).  With them the CNF sweep table and the
    |mu| and alpha curves are reproduced to the printed digits except at a
    few rounding boundaries; h(0)/22 and 0.02 h(0) change only the last digit.

    With accurate=True the turning point is also located by golden-section
    search and the tangent taken with a small step, which gives the
    converged values (columns *_exact).
    """
    rows = []
    br = branch_at_gamma(0.0, 30.0, 120.0, 0.02, h0=3.0)
    center = 2.3422
    for g in SWEEP_GAMMAS:
        if g > 0:
            lay = Layer(g, 30.0, 120.0, 0.02)
            k = min(br.sol, key=lambda x: abs(x - center))
            h, Da = br.sol[k]
            h, Da, _ = lay.newton(k, h, Da)            # one step in gamma
            br = Branch(lay)
            br.add(k, h, Da)
        rel = stencil_rel_gamma0 if g == 0 else stencil_rel
        for _ in range(60):
            dh = rel * center
            H0 = center + dh * np.arange(-3, 4)
            D = np.array([br.Da(x) for x in H0])
            p = np.polyfit(H0, D, 2)
            vertex = -p[1] / (2 * p[0])
            if abs(vertex - center) < 1e-9:
                break
            center = vertex
        h, Dv = br.solve(vertex)
        phi = mode_tangent(br, vertex, tangent_rel * vertex)
        co = coefficients(br.layer, h, Dv, phi)
        row = dict(gamma=g, hE0=vertex, DaE=Dv, Da_parabola_min=float(np.polyval(p, vertex)),
                   alpha=co["alpha"], mu=co["mu"], C=co["C"], kappa0=co["kappa0"],
                   kappa0_rich=co["kappa0_rich"], linan=linan_correlation(g))
        if accurate:
            hEx, DaEx = golden_turning_point(br, vertex * 0.985, vertex * 1.01, tol=1e-7)
            hx, Dx = br.solve(hEx)
            phx = mode_tangent(br, hEx, 1e-3)
            cx = coefficients(br.layer, hx, Dx, phx)
            row.update(hE0_exact=hEx, DaE_exact=DaEx, alpha_exact=cx["alpha"],
                       mu_exact=cx["mu"], C_exact=cx["C"],
                       kappa0_exact=cx["kappa0"], kappa0_rich_exact=cx["kappa0_rich"])
        rows.append(row)
        if abs(g * 10 - round(g * 10)) < 1e-9:
            log("    gamma=%.3f  stencil: h_E=%.3f Da_E=%.4f |mu|=%.5f alpha=%.3f   "
                "converged: h_E=%.4f |mu|=%.5f alpha=%.4f"
                % (g, vertex, Dv, -co["mu"], co["alpha"],
                   row.get("hE0_exact", float("nan")), -row.get("mu_exact", float("nan")),
                   row.get("alpha_exact", float("nan"))))
    return rows


FIGURE_BRANCHES = {
    0.3: [round(1.2 + 0.3 * k, 3) for k in range(16)],
    0.5: [round(1.2 + 0.4 * k, 3) for k in range(20)],
    0.6: [round(1.2 + 0.6 * k, 3) for k in range(18)],
    0.7: [round(1.2 + 0.6 * k, 3) for k in range(22)],
    0.8: [round(1.2 + 0.9 * k, 3) for k in range(21)],
    0.9: [round(1.2 + 1.6 * k, 3) for k in range(16)],
}


def run_branches(log=print):
    """S-curve branches plotted in Fig. (scurves_branches), domain [-30, 120]."""
    out = {}
    for g, h0s in FIGURE_BRANCHES.items():
        br = branch_at_gamma(g, 30.0, 120.0, 0.02)
        out[g] = [(h0, br.Da(h0)) for h0 in h0s]
    return out


def run(log=print, sweep=True):
    out = {}
    log("  asymmetric layer: turning points and modes, gamma = 0..0.5 ...")
    out["gamma_table"] = run_gamma_table(log)
    log("  asymmetric layer: gamma = 0.9 ...")
    out["gamma09"] = run_gamma09(log)
    log("  asymmetric layer: branches for the S-curve figure ...")
    out["branches"] = run_branches(log)
    points = ((0.0, 2.345), (0.1, 2.388))
    if sweep:
        log("  asymmetric layer: sweep over gamma (seven-point stencil) ...")
        out["sweep"] = run_sweep(log)
        points = tuple((r["gamma"], r["hE0"]) for r in out["sweep"][:5:4])
    log("  asymmetric layer: inverse-iteration diagnostic ...")
    out["inverse_trap"] = run_inverse_iteration_trap(log, points)
    if sweep:
        log("  asymmetric layer: source of the mu spread at gamma = 0.9 ...")
        s9 = out["sweep"][-1]
        out["mu_decomposition_g09"] = mu_decomposition(s9["hE0"], s9["hE0_exact"])
    return out


def mu_decomposition(vertex, hE, gamma=0.9, rel=0.02, small=1e-3):
    """|mu| from the branch tangent at the stencil vertex and at the true
    turning point, each with the sweep's step (rel * h(0)) and a small step:
    separates the effect of the turning point location from that of the
    finite-difference step."""
    br = branch_at_gamma(gamma, 30.0, 120.0, 0.02, h0=3.0, log=None)
    out = {}
    for tag, h0 in (("vertex", vertex), ("turning_point", hE)):
        h, Da = br.solve(h0)
        for stag, step in (("small_step", small), ("sweep_step", rel * h0)):
            co = coefficients(br.layer, h, Da, mode_tangent(br, h0, step))
            out["%s_%s" % (tag, stag)] = dict(h0=h0, step=step, mu=co["mu"], alpha=co["alpha"])
    return out


if __name__ == "__main__":
    import json
    r = run()
    print(json.dumps(r, indent=1, default=float)[:4000])
