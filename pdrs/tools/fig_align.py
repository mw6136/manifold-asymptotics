"""Figures for the alignment computations (nonlinear reference, at the system's chi_ZZ^st).

  python3 fig_align.py SYSTEM REF      (SYSTEM z055, h2dil or ch4; REF floor or eps02)

out/<tag>_align_fields_{const,tanh}: normalized heat release with the mdot_L = 0 contours (black),
    the layer inclination dLambda/dZ|layer = chi_ZL/chi_ZZ of main.tex (Eq. tilt) integrated from
    the a = 0 edges at Zst (red dashed), and the zero contour of
    (mdot_L/rho)_{a=0} + chi_ZL (d2Y_ref/dZ dLambda)/(dY_ref/dLambda), the direct cross-diffusion
    term of the pinned reference added to the a = 0 source term (teal dotted).  Rows: the two R of
    the system; columns a = 0, a > 0 (s > 0), a < 0 (s < 0).
out/<tag>_edges: edge displacement Lambda_case - Lambda_base along Z for both edges: maniZL
    (markers), the direct term (solid), the layer inclination (dashed).
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import zl_analysis as A
import analyze_nlr as N
import fig_fields as F
import chevron as C
import budget as Bu
import systems as SY

# panels of the edge figure with no edge at Zst in either case, and why
_CH4_R10 = ("No lower edge at $Z_{\\mathrm{st}}$.\n\n$a=+0.5$: the window\nmerges with the\nband below it.\n\n"
            "$a=-0.5$: no window\non the $Z_{\\mathrm{st}}$ column.")
EMPTY_NOTE = {("ch4c", 0, "const", "10"): _CH4_R10, ("ch4", 0, "const", "10"): _CH4_R10}
# panels whose points are not the window's edge (methane, R = 10, a = -0.5: the upper edge of the band below)
POINT_NOTE = {("ch4c", 1, "const", "10"): ("$a=-0.5$: upper\nedge of the\nband below", (0.97, 0.43))}
CASES = {"const": [("const_p05", r"$a=+0.5$"), ("const_m05", r"$a=-0.5$")],
         "tanh": [("tanh_p1", r"$\tanh$, $s=+1$"), ("tanh_m1", r"$\tanh$, $s=-1$")]}


def fields(system, ref, model, out):
    Y = SY.SYSTEMS[system]
    guess = SY.guess(system, ref)
    fig, axs = plt.subplots(2, 3, figsize=(S.TEXTWIDTH, 5.15), constrained_layout=True, sharex=True, sharey=True)
    k = 0
    for i, R in enumerate(Y["align_R"]):
        fb = A.load(SY.case(system, ref, "ll_R%s" % R))
        zst = A.zst(fb)
        lo, hi, _ = N.main_window(fb, zst, *guess)
        cs = F.panel(axs[i][0], fb, None, ref=None, zwin=Y["zwin"], mech=Y["mech"])
        S.panel_title(axs[i][0], "abcdef"[k], r"$a=0$, $\mathcal{R}=%s$" % R)
        k += 1
        for j, (c, lab) in enumerate(CASES[model]):
            fc = A.load(SY.case(system, ref, "R%s_%s" % (R, c)))
            ax = axs[i][j + 1]
            F.panel(ax, fc, None, ref=[lo, hi], zwin=Y["zwin"], mech=Y["mech"])
            est = Bu.direct_term(fc, Y["ref"]) + fb["mdot"]
            ZZ, LL = np.meshgrid(fc["Z"], fc["L"])
            ax.contour(ZZ[1:-1, 1:-1], LL[1:-1, 1:-1], est[1:-1, 1:-1], [0.0], colors=S.TEAL, linewidths=1.0,
                       linestyles=":")
            S.panel_title(ax, "abcdef"[k], lab + r", $\mathcal{R}=%s$" % R)
            k += 1
        for a in axs[i]:
            a.set_ylim(*Y["Lwin"])
        axs[i][0].set_ylabel(S.LABEL["L"])
    for a in axs[1]:
        a.set_xlabel(S.LABEL["Z"])
    F.colorbar(fig, cs, axs, location="right", shrink=0.75, aspect=30, pad=0.015)
    handles = [Line2D([], [], color=S.INK, lw=F.LW_CONTOUR, label=S.EDGE_ZL),
               Line2D([], [], color=S.RED, lw=1.0, ls="--", label=S.TILT),
               Line2D([], [], color=S.TEAL, lw=1.0, ls=":", label=S.DIRECT),
               Line2D([], [], color=S.BLACK, lw=0.6, ls=":", label=S.ZST_LINE)]
    fig.get_layout_engine().set(h_pad=0.06)
    S.bottom_legend(fig, handles=handles, ncol=2)
    S.save(fig, out)


def edge_curves(system, ref, R, c):
    Y = SY.SYSTEMS[system]
    guess = SY.guess(system, ref)
    base_dir, case_dir = SY.case(system, ref, "ll_R%s" % R), SY.case(system, ref, "R%s_%s" % (R, c))
    fb, fc = A.load(base_dir), A.load(case_dir)
    est = dict(fb)
    est["mdot"] = fb["mdot"] + Bu.direct_term(fc, Y["ref"])
    zwin = Y["zwin"]
    chev = C.compare(base_dir, case_dir, guess=guess, zmin=zwin[0], zmax=zwin[1], sides=Y["sides"], skip=Y.get("skip", 0.02))
    res = {}
    for name, sign, g in (("lower", 1, guess[0]), ("upper", -1, guess[1])):
        gb = C.at_zst(fb, g, sign)
        q = chev[name]
        if gb is None or q is None:
            res[name] = None
            continue
        zb, lb = C.track(fb, gb, sign, *zwin, skip=Y.get("skip", 0.02))
        ze, le = C.track(est, gb, sign, *zwin, skip=Y.get("skip", 0.02))
        common = sorted(set(np.round(zb, 12)) & set(np.round(ze, 12)))
        zd = np.array(common)
        dd = np.array([le[np.argmin(np.abs(ze - z))] - lb[np.argmin(np.abs(zb - z))] for z in zd])
        res[name] = dict(Z=np.array(q["Z"]), meas=np.array(q["d_meas"]), pred=np.array(q["d_pred"]), Zd=zd, direct=dd)
    return res, A.zst(fb)


def edges(system, ref, out, xlim=None, xticks=None):
    Y = SY.SYSTEMS[system]
    Ra, Rb = Y["align_R"]
    cols = [(Ra, "const"), (Ra, "tanh"), (Rb, "const"), (Rb, "tanh")]
    fig, axs = plt.subplots(2, 4, figsize=(S.TEXTWIDTH, 4.3), constrained_layout=True, sharex=True)
    drawn = set()
    for j, (R, model) in enumerate(cols):
        for k, (c, lab) in enumerate(CASES[model]):
            res, zst = edge_curves(system, ref, R, c)
            for i, e in enumerate(("lower", "upper")):
                ax = axs[i][j]
                q = res[e]
                if q is None:
                    continue
                drawn.add((i, j))
                col = (S.BLUE, S.RED)[k]
                ax.plot(q["Z"], q["meas"], "o", color=col, ms=2.6)
                ax.plot(q["Zd"], q["direct"], "-", color=col)
                ax.plot(q["Z"], q["pred"], "--", color=col)
        for i in range(2):
            ax = axs[i][j]
            if (i, j) not in drawn:
                # no edge of this kind at Zst in either case (methane, constant a, R = 10: with a = +0.5 the window
                # merges with the band below it, with a = -0.5 there is no window on the Zst column)
                ax.text(0.5, 0.5, EMPTY_NOTE.get((system, i, model, R), "no edge at $Z_{\\mathrm{st}}$"),
                        transform=ax.transAxes, ha="center", va="center", fontsize=7, linespacing=1.25)
                ax.set_yticks([])
            else:
                ax.axvline(zst, color=S.BLACK, lw=0.6, ls=":")
                ax.axhline(0.0, color=S.BLACK, lw=0.4)
            note = POINT_NOTE.get((system, i, model, R))
            if note:
                ax.text(*note[1], note[0], transform=ax.transAxes, ha="right", va="center", fontsize=6.5, color=S.RED,
                        linespacing=1.2)
            ax.set_xlim(*(xlim or Y["zwin"]))
            if xticks is not None:
                ax.set_xticks(xticks)
            what = "constant $a$" if model == "const" else r"$\tanh$"
            S.panel_title(ax, "abcdefgh"[4 * i + j], r"%s, $\mathcal{R}=%s$" % (what, R))
        axs[1][j].set_xlabel(r"$Z$ " + S.U_1)          # four columns: the long label would collide
    axs[0][0].set_ylabel(r"Lower edge $\Lambda-\Lambda_{a=0}$ " + S.U_1)
    axs[1][0].set_ylabel(r"Upper edge $\Lambda-\Lambda_{a=0}$ " + S.U_1)
    handles = [Line2D([], [], color=S.BLUE, marker="o", ls="", ms=3.5, label=r"$a>0$ ($s>0$)"),
               Line2D([], [], color=S.RED, marker="o", ls="", ms=3.5, label=r"$a<0$ ($s<0$)"),
               Line2D([], [], color=S.BLACK, marker="o", ls="", ms=3.5, label=S.EDGE_ZL),
               Line2D([], [], color=S.BLACK, label=S.DIRECT),
               Line2D([], [], color=S.BLACK, ls="--", label=S.TILT),
               Line2D([], [], color=S.BLACK, lw=0.6, ls=":", label=S.ZST_LINE)]
    S.bottom_legend(fig, handles=handles, ncol=2)
    S.save(fig, out)


if __name__ == "__main__":
    system = sys.argv[1] if len(sys.argv) > 1 else "z055"
    ref = sys.argv[2] if len(sys.argv) > 2 else "floor"
    tag = SY.tag(system, ref)
    fields(system, ref, "const", OUT + "/%s_align_fields_const" % tag)
    fields(system, ref, "tanh", OUT + "/%s_align_fields_tanh" % tag)
    if system == "z055":
        edges(system, ref, OUT + "/%s_edges" % tag, xlim=(0.0, 0.2), xticks=[0.05, 0.10, 0.15])
    elif system in ("ch4", "ch4c"):         # wider y tick labels, narrower panels: two x ticks
        edges(system, ref, OUT + "/%s_edges" % tag, xlim=(0.0, 0.2), xticks=[0.05, 0.15])
    else:
        edges(system, ref, OUT + "/%s_edges" % tag, xlim=(0.2, 0.8), xticks=[0.3, 0.5, 0.7])
