"""Figure: maniL (1-D in Lambda, linear reference) at Z = Zst for the diluted hydrogen:
mdot_L/rho profiles across chi_LL, the peak value and its location, and the fully
linearized limit (all scalars linear in Lambda) evaluated with Cantera."""
from paths import RUNS, OUT
import sys, json, glob
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter, NullLocator
from matplotlib.colors import LogNorm
from matplotlib.cm import ScalarMappable
import pdrs_driver as D

R = Path(RUNS + "/maniL_p4")
# the fully linearized profile (all scalars linear in Lambda): the limit Da_Lambda = omega_c/chi_LL -> 0 of main.tex
DA0 = r"$\mathrm{Da}_\Lambda\rightarrowtriangle0$"      # stmaryrd arrow, as in main.tex
if S.PAPER:
    # the papers name this state in words, and give the peak location at Zst as 1 - 2/beta, with beta = 6.15
    # (4.2-7.8) from the one-dimensional S-curve of this system
    DA0 = r"linear in $\Lambda$"


def load():
    rows = []
    for d, chi in [("chi_1", 1.0), ("chi_10", 10.0), ("chi_100", 100.0), ("long_1000", 1e3), ("long_3000", 3e3),
                   ("long_10000", 1e4), ("long_30000", 3e4), ("long_100000", 1e5), ("long_1e+06", 1e6)]:
        f = glob.glob(str(R / d / "out" / "*.Y"))
        if not f:
            continue
        Y = D.read_Y(f[0])
        L, m = Y["L"], Y["mdotL/rho[1/s]"]
        k = int(np.argmax(m[1:-1])) + 1
        rows.append(dict(chi=chi, L=L, m=m, T=Y["T[K]"], L_peak=float(L[k]), m_peak=float(m[k])))
    sat = json.loads((R / "saturation_profile.json").read_text())
    return rows, sat


def plot(out):
    rows, sat = load()
    fig, ax = plt.subplots(1, 3, figsize=(S.TEXTWIDTH, 2.45), constrained_layout=True)
    cmap = plt.get_cmap(S.SWEEP)
    norm = LogNorm(1.0, 1e6)
    for r in rows:
        ax[0].semilogy(r["L"][1:-1], np.clip(r["m"][1:-1], 1e-1, None), color=cmap(norm(r["chi"])))
    ax[0].semilogy(sat["L"][1:-1], np.clip(sat["mdot"][1:-1], 1e-1, None), "--", color=S.RED, lw=1.2,
                   label=DA0)
    ax[0].set_ylim(1, 1e6)
    ax[0].set_xlim(0, 1)
    ax[0].set_xlabel(S.LABEL["L"])
    ax[0].set_ylabel(S.LABEL["mdot"])
    ax[0].legend(loc="upper right", fontsize=8, handlelength=1.6, borderaxespad=0.35)
    # the chi_LL sweep as an inset color bar (log scale) in the empty band above the profiles
    cax = ax[0].inset_axes([0.07, 0.78, 0.40, 0.05])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([1, 1e3, 1e6])
    cb.ax.tick_params(labelsize=8, length=2.0, pad=1.5, which="both", direction="in", top=False)
    cb.ax.xaxis.set_minor_locator(NullLocator())
    cb.outline.set_linewidth(0.4)
    cb.ax.set_title(r"$" + S.CHILL_REF + r"$ " + S.U_S, fontsize=8, pad=4.0)
    chi = np.array([r["chi"] for r in rows])
    ax[1].loglog(chi, [r["m_peak"] for r in rows], "o-", color=S.BLUE, label=r"\texttt{maniL}")
    ax[1].axhline(sat["peak"], color=S.RED, ls="--", lw=1.2, label=DA0)
    ax[1].set_xlabel(S.LABEL["chill"])
    ax[1].set_ylabel(r"Peak value $(" + S.MDOT + r")_{\max}$ " + S.U_S)
    ax[1].legend(loc="lower left")
    ax[2].semilogx(chi, [r["L_peak"] for r in rows], "o-", color=S.BLUE, label=r"\texttt{maniL}")
    ax[2].axhline(sat["L_peak"], color=S.RED, ls="--", lw=1.2, label=DA0)
    if S.PAPER:
        # 1 - 2/beta at Zst: beta = 6.15 (line) and the range of the estimates, beta_L = 8.5-15.7 (band)
        b0, blo, bhi = 6.15, 2 * 0.4945 * 0.5055 * 8.5, 2 * 0.4945 * 0.5055 * 15.7
        ax[2].axhspan(1 - 2 / blo, 1 - 2 / bhi, color=S.GRAY, alpha=0.18, lw=0)
        ax[2].axhline(1 - 2 / b0, color=S.BLACK, lw=0.8, label=r"$1-2/\beta$")
        ax[2].set_ylim(0.5, 0.9)
        ax[2].legend(loc="upper left")
    else:
        ax[2].axhspan(0.8, 0.9, color=S.GRAY, alpha=0.18, lw=0)
        ax[2].text(1.6, 0.85, r"$1-1/\beta$, $\beta=5$--$10$", fontsize=9, va="center")
        ax[2].set_ylim(0.6, 0.95)
        ax[2].legend(loc="lower right")
    ax[2].set_xlabel(S.LABEL["chill"])
    ax[2].set_ylabel(r"Peak location $\Lambda$ " + S.U_1)
    for a in ax[1:]:
        a.set_xlim(0.5, 2e6)
        a.xaxis.set_major_locator(LogLocator(base=10, numticks=8))
        a.xaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=40))
        a.xaxis.set_minor_formatter(NullFormatter())
    S.letters(ax, [r"Profiles at $" + S.ZST + "$", "Peak value", "Peak location"])
    S.save(fig, out)
    return [dict(chi=r["chi"], L_peak=r["L_peak"], mdot_peak=r["m_peak"]) for r in rows], dict(L_peak=sat["L_peak"], peak=sat["peak"])


if __name__ == "__main__":
    print(json.dumps(plot(sys.argv[1] if len(sys.argv) > 1 else OUT + "/p4_maniL"), indent=1))
