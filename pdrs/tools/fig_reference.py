"""Figure: the regularization artifact of the 2% blend in the nonlinear reference and its removal.

Zst = 0.055 hydrogen, chi_ZZ = 426 1/s, R = 1, a = 0.  Y_ref^1D is the reference interpolated in
the progress variable lambda through the steady one-dimensional manifold solutions (nlr.py).  eps02:
Y_ref = 0.98 Y_ref^1D + 0.02 [Y_ref,u + Lambda (Y_ref,eq - Y_ref,u)] (carries the cusp of Y_ref,eq
at Zst); floor: Y_ref^1D with its Lambda-slopes raised to 0.02 Y_ref,eq from the first interval
below that up to Lambda = 1, and rescaled there to end at equilibrium (inactive near Zst, so no
cusp).
(a) mdot_L/rho along Lambda at Zst, with the progress-variable values lambda_m, lambda_u of the middle- and
    upper-branch 1-D manifold solutions at this chi_ZZ;
(b) mdot_L/rho across Z on the row Lambda = 0.55 inside the burning window.
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt
import zl_analysis as A
import systems as SY

# legend entries: the two regularizations of the reference, as equations
Y1D = r"Y^{\mathrm{1D}}_{\mathrm{ref}}"
YU, YEQ = r"Y_{\mathrm{ref},u}", r"Y_{\mathrm{ref},\mathrm{eq}}"
LAB = {"eps02": r"$" + S.YREF + r"=0.98\," + Y1D + r"+0.02\,[" + YU + r"+\Lambda\,(" + YEQ + "-" + YU + r")]$",
       "floor": r"$" + S.YREF + "=" + Y1D + r"$ with slope floor $0.02\," + YEQ + "$"}


def row(f, lam):
    """mdot_L on the row Lambda = lam (linear interpolation between grid rows)."""
    L = f["L"]
    q = int(np.searchsorted(L, lam)) - 1
    w = (lam - L[q]) / (L[q + 1] - L[q])
    return (1 - w) * f["mdot"][q] + w * f["mdot"][q + 1]


def plot(out, lam_row=0.55):
    Y = SY.SYSTEMS["z055"]
    fe = A.load(SY.case("z055", "eps02", "ll_R1"))
    ff = A.load(SY.case("z055", "floor", "ll_R1"))
    fig, ax = plt.subplots(1, 2, figsize=(S.TEXTWIDTH, 2.85), constrained_layout=True)
    res = {}
    for key, f, col, ls in (("eps02", fe, S.RED, "--"), ("floor", ff, S.BLUE, "-")):
        zst = A.zst(f)
        m = A.column(f["mdot"], f["Z"], zst)
        ax[0].plot(f["L"][1:-1], m[1:-1] / 1e3, ls, color=col, label=LAB[key])
        r = row(f, lam_row)
        ax[1].plot(f["Z"][1:-1], r[1:-1] / 1e3, ls, color=col, marker="o", ms=2.2)
        res[key] = dict(reference=LAB[key], column_at_zst=dict(L=f["L"].tolist(), mdot=m.tolist()),
                        row=dict(Z=f["Z"].tolist(), mdot=r.tolist()))
    for lam, sym in zip(Y["lam_1d"], (S.LAM_M, S.LAM_U)):
        ax[0].axvline(lam, color=S.BLACK, lw=0.6, ls=":")
        ax[0].text(lam + 0.006, 0.97, "$" + sym + "$", transform=ax[0].get_xaxis_transform(), fontsize=9,
                   color=S.BLACK, ha="left", va="top")
    ax[0].axhline(0.0, color=S.BLACK, lw=0.4)
    ax[0].set_xlim(0.3, 0.85)
    ax[0].set_ylim(-12, 6)
    ax[0].set_xlabel(S.LABEL["L"])
    ax[0].set_ylabel(r"Source term $" + S.MDOT + r"$ [$\mathrm{10^3\,1/s}$]")
    S.panel_title(ax[0], "a", r"Along $\Lambda$ at $" + S.ZST + "$")
    ax[1].axvline(A.zst(ff), color=S.BLACK, lw=0.6, ls=":")
    ax[1].axhline(0.0, color=S.BLACK, lw=0.4)
    ax[1].set_xlim(0.0, 0.15)
    ax[1].set_xlabel(S.LABEL["Z"])
    ax[1].set_ylabel(r"Source term $" + S.MDOT + r"$ [$\mathrm{10^3\,1/s}$]")
    S.panel_title(ax[1], "b", r"Across $Z$ at $\Lambda=%g$" % lam_row)
    S.bottom_legend(fig, ncol=2)
    S.save(fig, out)
    return res


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else OUT + "/reference_artifact"
    res = plot(out)
    json.dump(res, open(out + ".json", "w"), indent=1)
