"""Manifold field panels: normalized heat release with the mdot_L = 0 contours (black solid), Zst
(black dotted), and the layer inclination dLambda/dZ|layer = chi_ZL/chi_ZZ of main.tex (Eq. tilt),
integrated from the a = 0 burning-window edges at Zst (red dashed)."""
import sys, json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator
import figstyle as S
import matplotlib.pyplot as plt
import zl_analysis as A
import analyze_nlr as N

LW_CONTOUR = 0.8


def tilt_curve(f, z0, L0, zlo, zhi):
    """Integrate dL/dZ = chi_ZL/chi_ZZ through (z0, L0) using the solution's own fields."""
    ratio = np.where(f["chizz"] > 0, f["chizl"] / np.where(f["chizz"] > 0, f["chizz"], 1.0), 0.0)
    it = RegularGridInterpolator((f["L"], f["Z"]), ratio, bounds_error=False, fill_value=None)

    def rhs(z, y):
        return [float(it([[min(max(y[0], 0.0), 1.0), z]])[0])]
    out = []
    for zend in (zlo, zhi):
        sol = solve_ivp(rhs, (z0, zend), [L0], max_step=0.005, rtol=1e-6)
        out.append((sol.t, sol.y[0]))
    z = np.concatenate([out[0][0][::-1], out[1][0][1:]])
    L = np.concatenate([out[0][1][::-1], out[1][1][1:]])
    return z, L


def panel(ax, f, title=None, ref=None, zwin=(0.25, 0.75), mech="ucsd_h2", tilt=True):
    """Normalized heat release (filled), mdot_L = 0 (black), Zst (gray dotted), and the paper's
    inclination through the reference edges `ref` (red dashed) when the case is aligned."""
    q, _, _ = A.heat_release(f, mech)
    q = q / q.max()
    ZZ, LL = np.meshgrid(f["Z"], f["L"])
    cs = ax.contourf(ZZ, LL, np.clip(q, 0, 1.0), np.linspace(0, 1, 21), cmap=S.SEQ, extend="neither")
    cs.set_rasterized(True)
    m = f["mdot"]
    ax.contour(ZZ[1:-1, 1:-1], LL[1:-1, 1:-1], m[1:-1, 1:-1], [0.0], colors=S.INK, linewidths=LW_CONTOUR)
    z0 = A.zst(f)
    ax.axvline(z0, color=S.BLACK, lw=0.6, ls=":")
    if tilt and ref is not None and np.abs(f["chizl"]).max() > 0:
        for L0 in ref:
            if L0 is None:
                continue
            z, L = tilt_curve(f, z0, L0, zwin[0], zwin[1])
            ax.plot(z, L, "--", color=S.RED, lw=1.0)
    ax.set_xlim(*zwin)
    if title:
        ax.set_title(title)
    ax.grid(False)
    return cs


def colorbar(fig, cs, axs, **kw):
    cb = fig.colorbar(cs, ax=axs, **kw)
    cb.set_label(S.QLAB)
    cb.set_ticks(np.linspace(0, 1, 6))
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(width=0.4, length=2.83, direction="in")
    return cb


def plot(cases, out, ncol=None, zwin=(0.25, 0.75), Lwin=(0.0, 1.0), mech="ucsd_h2", guess=(None, None), height=None,
         cbar="bottom", handles=None, legend="bottom"):
    """cases: list of (case_dir, title).  The first case is the a = 0 reference whose
    window edges at Zst seed the predicted-inclination curves on the others.  cbar: color bar
    "bottom" or "right"; handles: legend entries, in a legend below the panels (legend="bottom") or
    stacked under a right-hand color bar (legend="under_cbar")."""
    fs = [A.load(c) for c, _ in cases]
    f0 = fs[0]
    z0 = A.zst(f0)
    lo, hi, _ = N.main_window(f0, z0, *guess)
    ref = [lo, hi]
    ncol = ncol or len(cases)
    nrow = int(np.ceil(len(cases) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(S.TEXTWIDTH, height or (2.05 * nrow + 0.75)), constrained_layout=True,
                            sharex=True, sharey=True, squeeze=False)
    for k, ((c, t), f) in enumerate(zip(cases, fs)):
        a = axs[k // ncol][k % ncol]
        cs = panel(a, f, None, ref=None if k == 0 else ref, zwin=zwin, mech=mech)
        S.panel_title(a, "abcdefghijkl"[k], t)
        a.set_ylim(*Lwin)
    for a in axs[:, 0]:
        a.set_ylabel(S.LABEL["L"])
    for a in axs[-1, :]:
        a.set_xlabel(S.LABEL["Z"])
    for k in range(len(cases), nrow * ncol):
        axs[k // ncol][k % ncol].set_visible(False)
    if cbar == "right":
        cb = colorbar(fig, cs, axs, location="right", shrink=0.75, aspect=30, pad=0.015)
    else:
        cb = colorbar(fig, cs, axs, location="bottom", shrink=0.6, aspect=40, pad=0.02)
    if handles and legend == "under_cbar":
        # one column under the color bar, right-aligned with its label; it may overlap the corner of the
        # last panel.  The layout is run first so that the color bar has its final place (a legend placed
        # with bbox_to_anchor is not part of the constrained layout, so it does not move it).
        fig.draw_without_rendering()
        pos = cb.ax.get_position()
        bb = cb.ax.get_tightbbox().transformed(fig.transFigure.inverted())
        fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(bb.x1, pos.y0 - 0.025),
                   bbox_transform=fig.transFigure, ncol=1, borderaxespad=0.0)
    elif handles:
        S.bottom_legend(fig, handles=handles, ncol=len(handles))
    S.save(fig, out)
    return dict(ref_lower=lo, ref_upper=hi)
