"""Figure: P5b/P5c - shift of the burning-window edges at Zst caused by alignment, for the
near-symmetric diluted hydrogen (gamma = 0.011) and the Zst = 0.055 systems (gamma = 0.89):
the edges mdot_L = 0 of maniZL (filled) and the zero of
(mdot_L/rho)_{a=0} + chi_ZL (d2Y_ref/dZ dLambda)/(dY_ref/dLambda), the direct cross-diffusion
term of the pinned reference added to the a = 0 source term (open), at the two R of each
system.  main.tex predicts no advective shift at gamma = 0 (P5b) and a shift odd in a for
gamma != 0 (P5c).

  python3 fig_p5.py OUT_STEM SYSTEM[:REF] [SYSTEM[:REF] ...]   (reads out/budget_<tag>.json)
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import systems as SY

CASES = [("const_p05", "constant\n$a=+0.5$"), ("const_m05", "constant\n$a=-0.5$"), ("tanh_p1", "$\\tanh$\n$s=+1$"),
         ("tanh_m1", "$\\tanh$\n$s=-1$")]
EDGE = {"lower": ("o", r"lower edge $" + S.LM + "$"), "upper": ("s", r"upper edge $" + S.LU + "$")}


def load(system, ref):
    rows = json.loads(Path(OUT + "/budget_%s.json" % SY.tag(system, ref)).read_text())
    return {r["case"]: r for r in rows}


def plot(systems, out):
    fig, axs = plt.subplots(1, 2, figsize=(S.TEXTWIDTH, 2.75), constrained_layout=True, sharey=False)
    colors = [S.BLUE, S.RED, S.TEAL]
    nsys = len(systems)
    table = {}
    for j in range(2):
        ax = axs[j]
        for i, (system, ref) in enumerate(systems):
            R = SY.SYSTEMS[system]["align_R"][j]
            data = load(system, ref)
            col = colors[i]
            for k, (c, lab) in enumerate(CASES):
                r = data.get("R%s_%s" % (R, c))
                if r is None:
                    continue
                for e, (mk, _) in EDGE.items():
                    q = r.get(e) or {}
                    x = k + (i - (nsys - 1) / 2) * 0.22 + (-0.05 if e == "lower" else 0.05)
                    if q.get("d_zst_meas") is not None:
                        ax.plot(x, q["d_zst_meas"], mk, color=col, ms=4.5)
                    if q.get("d_zst_direct") is not None:
                        ax.plot(x, q["d_zst_direct"], mk, color=col, ms=4.5, mfc="white", mew=0.8)
                    table.setdefault(SY.tag(system, ref), {})["R%s_%s_%s" % (R, c, e)] = (q.get("d_zst_meas"), q.get("d_zst_direct"))
        ax.axhline(0.0, color=S.BLACK, lw=0.4)
        for k in range(1, len(CASES)):
            ax.axvline(k - 0.5, color=S.GRID, lw=0.4)
        ax.set_xticks(range(len(CASES)))
        ax.set_xticklabels([lab for _, lab in CASES])
        ax.set_xlim(-0.5, len(CASES) - 0.5)
        ax.tick_params(axis="x", which="both", top=False, length=0)
        ax.grid(False, axis="x")
        ax.set_ylabel(r"Shift of the edge at $" + S.ZST + r"$, $\Delta\Lambda$ " + S.U_1)
        Rj = {s_: SY.SYSTEMS[s_]["align_R"][j] for s_, _ in systems}
        vals = list(Rj.values())
        main = max(vals, key=lambda v: (vals.count(v), -vals.index(v)))     # most common, ties: first system
        extra = ["%s: $\\mathcal{R}=%s$" % (SY.SYSTEMS[s_]["short"].split(",")[0], v) for s_, v in Rj.items() if v != main]
        S.panel_title(ax, "ab"[j], r"$\mathcal{R}=%s$" % main + (" (" + "; ".join(extra) + ")" if extra else ""))
    # two columns: systems (color) over the computed edges (filled), edges (shape) over the direct-term
    # estimate (open)
    handles = [Line2D([], [], color=colors[i], marker="o", ls="", ms=4.5,
                      label=SY.SYSTEMS[s]["short"] + r", $\gamma=%.2f$" % SY.SYSTEMS[s]["gamma"])
               for i, (s, r) in enumerate(systems)]
    handles += [Line2D([], [], color=S.BLACK, marker="o", ls="", ms=4.5, label=S.EDGE_ZL)]
    handles += [Line2D([], [], color=S.BLACK, marker=mk, ls="", ms=4.5, label=lab) for mk, lab in EDGE.values()]
    handles += [Line2D([], [], color=S.BLACK, marker="o", ls="", ms=4.5, mfc="white", mew=0.8, label=S.DIRECT)]
    S.bottom_legend(fig, handles=handles, ncol=2)
    S.save(fig, out)
    return table


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else OUT + "/p5_shift"
    specs = sys.argv[2:] or ["z055:floor", "h2dil:floor"]
    systems = [tuple((s + ":floor").split(":")[:2]) for s in specs]
    res = plot(systems, out)
    json.dump(res, open(out + ".json", "w"), indent=1)
    print(json.dumps(res, indent=1))
