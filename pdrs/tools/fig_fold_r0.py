"""Figure: where the methane burning branch ends as R -> 0 (fold_grid.py data).

(a) chi_ext/chi_E against R: the end of the burning window at Zst, for python's scans on 25 x 61, 25 x 123
    and 51 x 61 points, and the 25 x 25 PDRs scans of the previous version; each against the one-dimensional limit of
    the same solver and Z grid (PDRs: 26.684 1/s; the copy: 26.692 1/s on 25 Z points, its own value on 51); open
    symbols, dotted: the same measure on the single column Z = 0.0563 (just rich of Zst, on both Z grids);
(b) the window edges at Zst near the end of the branch, at chi_ZZ = 0.99 chi_E (PDRs), against the progress-variable
    values of the copy's steady 1-D manifold solutions at that chi_ZZ: lower edge - lambda_m and upper edge - lambda_u,
    against R;
(c) the burning margin m* at Zst along the scans at R = 0, 0.03 and 0.3 (25 x 61).

  python3 fig_fold_r0.py FOLD_GRID.json OUT_STEM
"""
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt

BLUE = getattr(S, "BLUE", "C0")
RED = getattr(S, "RED", "C3")
TEAL = "#1b9e77"
COL = "0.05627"         # the Z column just rich of Zst on both Z grids


def chiE_of(key, d):
    return d.get("chi_E_Z51", d["chi_E_copy"]) if key.startswith("Z51") else d["chi_E_copy"]


def symlog(ax):
    ax.set_xscale("symlog", linthresh=0.003, linscale=0.4)
    ax.set_xlim(-0.0004, 4)
    ax.set_xticks([0, 0.01, 0.1, 1])
    ax.set_xticklabels(["0", r"$10^{-2}$", r"$10^{-1}$", "1"])


def main(src, stem):
    d = json.loads(Path(src).read_text())
    fig, axs = plt.subplots(1, 3, figsize=(S.TEXTWIDTH, 3.25), layout="constrained")
    a, b, c = axs
    styles = {"L61": ("o", S.BLUE, r"CH$_4$, $25\times61$"), "L123": ("s", S.TEAL, r"CH$_4$, $25\times123$"),
              "Z51_L61": ("D", S.ORANGE, r"CH$_4$, $51\times61$")}
    for g, (mk, col, lab) in styles.items():
        pts = sorted([(v["R"], v["chi_ext"] / chiE_of(k, d)) for k, v in d["ch4"].items()
                      if v.get("grid") == g and "chi_ext" in v])
        if pts:
            R, y = zip(*pts)
            a.plot(R, y, mk + "-", color=col, ms=3.0, lw=0.8, label=lab)
    # a scan at R = 0 that did not bracket the end (51 x 61): the window at Zst still open at its largest chi_ZZ
    for k, v in d["ch4"].items():
        g = v.get("grid")
        if g in styles and v["R"] == 0 and "chi_ext" not in v:
            op = [r["chi"] for r in v.get("rows", []) if r.get("ok") and (r.get("mstar") or 0) > 0]
            if op:
                mk, col, lab = styles[g]
                a.plot([0.0], [max(op) / chiE_of(k, d)], "^", color=col, mfc="white", mec=col, mew=0.7, ms=3.5,
                       label=lab + r", still open (lower bound)")
    # the same measure on one column: Z = 0.0563, just rich of Zst, a column of both Z grids (no interpolation in Z)
    for g, (mk, col, lab) in styles.items():
        if g == "L123":
            continue
        pts = sorted([(v["R"], v["column_chi_ext"][COL] / chiE_of(k, d)) for k, v in d["ch4"].items()
                      if v.get("grid") == g and COL in v.get("column_chi_ext", {})])
        if pts:
            R, y = zip(*pts)
            a.plot(R, y, mk + ":", color=col, mfc="white", mec=col, mew=0.7, ms=3.0, lw=0.8,
                   label=lab.split(", ")[0] + r", $Z=0.0563$ only, " + lab.split(", ")[1])
    prev = d.get("ch4_25x25_pdrs")
    if prev:
        a.plot(prev["R"], prev["over_chiE"], "^--", color=S.GRAY, ms=3.0, mfc="white", mec=S.GRAY, mew=0.7, lw=0.7,
               label=r"CH$_4$, $25\times25$ (\texttt{PDRs})")
    for n, mfc in (("183", S.RED), ("91", "white")):
        pts = sorted([(v["R"], v["over_chiE"]) for k, v in d["hydrogen"].items()
                      if v["system"] == "z055" and str(v["n"]) == n and "over_chiE" in v])
        if pts:
            R, y = zip(*pts)
            a.plot(R, y, "v-" if n == "183" else "v:", color=S.RED, mfc=mfc, mec=S.RED, mew=0.7, ms=3.0, lw=0.7,
                   label=r"H$_2$, $Z_{\mathrm{st}}=0.055$, $41\times%s$" % n)
    a.axhline(1.0, color=S.BLACK, lw=0.6, ls=":")
    symlog(a)
    a.set_xlabel(r"$\mathcal{R}=" + S.CHILL_REF + "/" + S.CHIZZ_ST + r"$ " + S.U_1)
    a.set_ylabel(r"$\chi_{\mathrm{ext}}/" + S.CHIE + r"$ " + S.U_1)
    ys = [l.get_ydata() for l in a.get_lines() if len(l.get_ydata()) > 0 and l.get_linestyle() != ":" or len(l.get_ydata()) > 1]
    ys = [y for y in ys if not (len(y) == 2 and y[0] == y[1] == 1.0)]
    lo_y = min(min(y) for y in ys) if ys else 0.98
    hi_y = max(max(y) for y in ys) if ys else 1.0
    a.set_ylim(min(lo_y, 0.99) - 0.003, max(hi_y, 1.0) + 0.003)
    h, l = a.get_legend_handles_labels()
    fig.legend(h, l, fontsize=6, loc="outside lower center", ncol=3)
    # (b) edges against lambda_m and lambda_u at 0.99 x 26.6836 1/s
    for g, (mk, col, lab) in list(styles.items())[:2]:
        pts = []
        for k, v in d["ch4"].items():
            if v.get("grid") != g:
                continue
            rows = [r for r in v["rows"] if r.get("lower") and r.get("label_lower") and r.get("label_upper")
                    and abs(r["x"] - 0.99) < 1e-6]
            if rows:
                r = rows[0]
                pts.append((v["R"], r["lower"] - r["label_lower"], r["upper"] - r["label_upper"]))
        if pts:
            pts.sort()
            R, lo, up = zip(*pts)
            b.plot(R, up, mk + "-", color=col, ms=3.0, lw=0.8, label=r"$" + S.LU + "-" + S.LAM_U + r"$, " + lab.split(", ")[1])
            b.plot(R, lo, mk + "--", color=col, ms=3.0, lw=0.8, mfc="white", mec=col, mew=0.7,
                   label=r"$" + S.LM + "-" + S.LAM_M + r"$, " + lab.split(", ")[1])
    b.axhline(0.0, color=S.BLACK, lw=0.6, ls=":")
    symlog(b)
    b.set_xlabel(r"$\mathcal{R}$ " + S.U_1)
    b.set_ylabel(r"Edge offset $\Lambda - \lambda$ " + S.U_1)
    ys = [v for l in b.get_lines() for v in l.get_ydata() if len(l.get_ydata()) > 1 or True]
    ys = [float(v) for v in ys if v is not None and abs(float(v)) < 1]
    if ys:
        b.set_ylim(min(ys) - 0.4 * (max(ys) - min(ys)), max(ys) + 0.1 * (max(ys) - min(ys)))
    b.legend(fontsize=5.5, loc="lower right")
    # (c) margins along the scans
    for key, col, mk in (("L61_R0", S.BLACK, "o"), ("L61_R0.03", S.BLUE, "s"), ("L61_R0.3", S.TEAL, "D"),
                         ("L61_R3", S.RED, "^")):
        v = d["ch4"].get(key)
        if not v:
            continue
        rows = sorted([r for r in v["rows"] if r.get("mstar") is not None and r["x"] >= 0.95], key=lambda r: r["chi"])
        x = [r["chi"] / chiE_of(key, d) for r in rows]
        c.plot(x, [r["mstar"] for r in rows], mk + "-", color=col, ms=2.6, lw=0.8,
               label=r"$\mathcal{R}=%s$" % key.split("_R")[1])
    c.axhline(0.0, color=S.BLACK, lw=0.6)
    c.axvline(1.0, color=S.BLACK, lw=0.6, ls=":")
    c.set_xlabel(r"$" + S.CHIZZ_ST + "/" + S.CHIE + r"$ " + S.U_1)
    c.set_ylabel(r"Burning margin $m^*$ at $" + S.ZST + r"$ " + S.U_S)
    c.legend(fontsize=6)
    S.panel_title(a, "a", "End of the branch")
    S.panel_title(b, "b", r"Edges at $0.99\,\chi_E$")
    S.panel_title(c, "c", r"CH$_4$, $25\times61$")
    S.save(fig, stem)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
