"""Figure: S-curves of the one-dimensional manifold computed with PDRs (maniZ): upper and middle branches of the
three families used for the nonlinear reference (diluted hydrogen, Zst = 0.055 hydrogen,
methane on the 25-point Z grid of the 2-D computations with GRI-Mech 3.0 less its nitrogen chemistry),
with the upper branch of the full GRI-Mech 3.0 on a 199-point grid for comparison."""
from paths import RUNS, OUT
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
from matplotlib.lines import Line2D

R = Path(RUNS)
CASES = [("nlr_h2dil", r"H$_2$/N$_2$ 3/97, $" + S.ZST + "=0.49$"),
         ("nlr_h2z055", r"H$_2$/N$_2$ 50/50, $" + S.ZST + "=0.055$"),
         ("nlr_ch4n", r"CH$_4$/air, $" + S.ZST + "=0.055$")]


def family(path):
    info = json.loads((R / path / "family.json").read_text())
    up = sorted([m for m in info["members"] if m["branch"] == "upper"], key=lambda m: m["chi"])
    mid = sorted([m for m in info["members"] if m["branch"] == "middle"], key=lambda m: -m["chi"])
    return info, up, mid


def plot(out):
    fig, ax = plt.subplots(1, 3, figsize=(S.TEXTWIDTH, 2.6), constrained_layout=True)
    table = {}
    for k, (path, title) in enumerate(CASES):
        a = ax[k]
        info, up, mid = family(path)
        a.plot([m["chi"] for m in up], [m["Tmax"] for m in up], "-", color=S.BLUE)
        a.plot([m["chi"] for m in mid], [m["Tmax"] for m in mid], "--", color=S.RED)
        chiq = info["chi_fold"]
        a.axvline(chiq, color=S.BLACK, lw=0.6, ls=":")
        a.set_xscale("log")
        table[path] = dict(chi_q=chiq, n_upper=len(up), n_middle=len(mid), lam_fold=up[-1]["lam"],
                           Tmax_fold=up[-1]["Tmax"], nZ=len(info["Z"]))
        a.set_xlabel(S.LABEL["chizz"])
        S.panel_title(a, "abc"[k], title)
        if path == "nlr_ch4n":
            p = R / "scurve_ch4b" / "scurve.json"
            if p.exists():
                res = json.loads(p.read_text())
                pts = sorted([(r["chi"], r["Tmax"]) for r in res if "chi" in r and r.get("Tmax", 0) > 600])
                q = [r for r in res if "chi_q_lo" in r]
                a.plot([x for x, _ in pts], [y for _, y in pts], "-", color=S.BLACK, lw=0.6)
                if q:
                    table["ch4_199"] = dict(chi_q=0.5 * (q[0]["chi_q_lo"] + q[0]["chi_q_hi"]), chi_q_lo=q[0]["chi_q_lo"],
                                            chi_q_hi=q[0]["chi_q_hi"])
            a.xaxis.set_major_locator(FixedLocator([2, 5, 10, 20]))
            a.xaxis.set_major_formatter(ScalarFormatter())
            a.xaxis.set_minor_formatter(NullFormatter())
            a.set_xlim(1.4, 40)
        # chi_E (extinction, the turning point), written as in main.tex (value, then unit in brackets), to
        # the left of the turning point, between the two branches
        t_fold = 0.5 * (up[-1]["Tmax"] + mid[0]["Tmax"]) if mid else up[-1]["Tmax"]
        a.text(chiq / 1.4, t_fold, S.value(S.CHIE, chiq, "1/s", "%.4g"), ha="right", va="center",
               fontsize=9, bbox=dict(fc="white", ec="none", pad=1.0))
    ax[0].set_ylabel(S.LABEL["Tmax"])
    # one legend for the three panels; the full GRI-Mech 3.0 branch is drawn in panel (c) only
    handles = [Line2D([], [], color=S.BLUE, label="upper branch"),
               Line2D([], [], color=S.RED, ls="--", label="middle branch"),
               Line2D([], [], color=S.BLACK, lw=0.6, label="upper branch, full GRI-Mech 3.0 (199 grid points)")]
    S.bottom_legend(fig, handles=handles, ncol=3)
    S.save(fig, out)
    return table


if __name__ == "__main__":
    print(json.dumps(plot(sys.argv[1] if len(sys.argv) > 1 else OUT + "/scurves"), indent=1))
