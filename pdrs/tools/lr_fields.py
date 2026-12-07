"""Figure: the release (linear-reference) maniZL for the diluted hydrogen, chi_ZZ = 1000 1/s:
normalized heat release and mdot_L = 0 contours (black solid) for chi_LL -> 0, R = 10 and the four
alignment cases, with Zst (black dotted).  The contours bound the strip along Zst where mdot_L < 0 at
all Lambda: the equilibrium cusp inherited by Y_ref = Lambda Y_eq.  No burning window crosses Zst,
so there is no inclination curve to draw."""
from paths import RUNS, OUT
import sys
from pathlib import Path
import fig_fields as F
import figstyle as S
from matplotlib.lines import Line2D

ROOT = Path(RUNS + "/zl")
CASES = [("B0_chi1000_ll1", r"$\mathcal{R}=0.001$, $a=0$"), ("LR_chi1000/ll10000", r"$\mathcal{R}=10$, $a=0$"),
         ("LR_chi1000/nov_const_p05", r"$\mathcal{R}=10$, $a=+0.5$"), ("LR_chi1000/nov_const_m05", r"$\mathcal{R}=10$, $a=-0.5$"),
         ("LR_chi1000/nov_tanh_p1", r"$\mathcal{R}=10$, tanh, $s=+1$"), ("LR_chi1000/nov_tanh_m1", r"$\mathcal{R}=10$, tanh, $s=-1$")]

if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else OUT + "/lr_fields_chi1000"
    handles = [Line2D([], [], color=S.INK, lw=F.LW_CONTOUR, label=S.EDGE_ZL),
               Line2D([], [], color=S.BLACK, lw=0.6, ls=":", label=S.ZST_LINE)]
    F.plot([(ROOT / d, t) for d, t in CASES], out, ncol=3, zwin=(0.0, 1.0), Lwin=(0.0, 1.0), height=5.0,
           cbar="right", handles=handles, legend="under_cbar")
