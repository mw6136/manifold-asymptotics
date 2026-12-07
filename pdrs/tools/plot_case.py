"""Contour maps of one maniZL solution, for a quick look: T, mdot_L/rho (with its zero contour),
heat release, and OH on the (Z, Lambda) manifold.  The mechanism is the one in the case's summary.json.

  python3 plot_case.py CASE_DIR [OUT.png]      (default: CASE_DIR/fields.png)
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import zl_analysis as A


def plot(case, out=None, mech="ucsd_h2"):
    f = A.load(case)
    s = f["summary"]
    mech = s.get("mech") or mech                 # the case's own mechanism (methane: gri30n)
    Z, L = f["Z"], f["L"]
    ZZ, LL = np.meshgrid(Z, L)
    q, wdot, names = A.heat_release(f, mech)
    oh = f["Y"]["OH"]
    zst = A.zst(f)
    fig, ax = plt.subplots(1, 4, figsize=(17, 4.2), constrained_layout=True)
    c0 = ax[0].contourf(ZZ, LL, f["T"], 30, cmap="inferno")
    fig.colorbar(c0, ax=ax[0], label=r"Temperature $T$ [K]")
    m = f["mdot"]
    lim = np.abs(m[1:-1, 1:-1]).max()
    c1 = ax[1].pcolormesh(ZZ, LL, m, cmap="RdBu_r", norm=SymLogNorm(linthresh=max(lim * 1e-3, 1e-6), vmin=-lim, vmax=lim), shading="auto")
    fig.colorbar(c1, ax=ax[1], label=r"Source term $\dot{m}_\Lambda/\rho$ [1/s]")
    c2 = ax[2].contourf(ZZ, LL, q / 1e6, 30, cmap="viridis")
    fig.colorbar(c2, ax=ax[2], label=r"Heat release rate [MW/m$^3$]")
    c3 = ax[3].contourf(ZZ, LL, oh, 30, cmap="magma")
    fig.colorbar(c3, ax=ax[3], label=r"OH mass fraction $Y_{\mathrm{OH}}$ [$-$]")
    for a in ax:
        a.contour(ZZ[1:-1, 1:-1], LL[1:-1, 1:-1], m[1:-1, 1:-1], [0.0], colors="k", linewidths=1.0)
        a.axvline(zst, color="w" if a is not ax[1] else "k", ls=":", lw=0.8)
        a.set_xlabel(r"Mixture fraction $Z$ [$-$]")
    ax[0].set_ylabel(r"Progress variable $\Lambda$ [$-$]")
    fig.suptitle(r"%s: $\chi_{ZZ}^{\mathrm{st}} = %g$ [1/s], $\chi_{\Lambda\Lambda}^{\mathrm{ref}} = %g$ [1/s], cross term %g (%s); "
                 r"black lines: $\dot{m}_\Lambda = 0$"
                 % (Path(case).name, s["chizz"], s["chill"], s["cross"], s["model"]))
    out = out or str(Path(case) / "fields.png")
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return out


if __name__ == "__main__":
    print(plot(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
