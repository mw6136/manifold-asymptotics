"""P1 at the extinction limit from the chi_ZZ scans of fold_scan.py: where does the two-dimensional
burning branch end, and how does its end move with R = chi_LL/chi_ZZ?

  python3 fig_fold_scan.py OUT_STEM SYSTEM[:REF] [SYSTEM[:REF] ...]     (one row per system)

(a) burning margin m* (max mdot_L/rho near the progress-variable value at the turning point, on the Zst column)
    along each scan;
(b) chi_ext(R)/chi_E from the scans in chi_ZZ at fixed R (circles: m* interpolated to zero, bars: the
    bisection bracket) and from the scans in R at fixed chi_ZZ (squares), with a fit chi_ext = A - c R^p
    to both; chi_E is the extinction value of chi_ZZ^st of the one-dimensional manifold (the turning
    point of its S-curve), chi_ext(R) the end of the burning branch of the two-dimensional one;
(c) the shift of the extinction limit relative to its largest value (at R0), log-log, against slopes 2/5
    (the extension of burning of main.tex, Painleve-I) and 1 (a regular perturbation in chi_LL).
"""
from paths import RUNS, OUT
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import systems as SY
import zl_analysis as A
import analyze_nlr as N


def local(path):
    """A run directory recorded in a scan log, re-rooted at this machine's runs/ folder."""
    s = str(path)
    i = s.find("/runs/")
    if i >= 0:
        return SY.RUNS / s[i + 6:]
    return Path(s) if s.startswith("/") else SY.RUNS / s       # relative to runs/ (a command-line argument)


def edges_vs_labels(system, points):
    """Window at Zst of each converged solve of a scan in chi_ZZ, beside the progress-variable values of the steady
    1-D manifold solutions at the same chi_ZZ (lower edge: middle branch, upper edge: upper branch)."""
    out = []
    for p in points:
        if not p.get("ok") or not p.get("case"):
            continue
        lab = SY.labels(system, p["chi"])
        g = lab or SY.SYSTEMS[system]["guess"]
        try:
            f = A.load(local(p["case"]))
        except Exception:
            continue
        lo, hi, _ = N.main_window(f, A.zst(f), *g)
        out.append(dict(chi=p["chi"], lower=lo, upper=hi, label_lower=lab[0] if lab else None,
                        label_upper=lab[1] if lab else None))
    return out


def load_rscans(system, ref):
    """End of the burning branch from scans in R at fixed chi_ZZ: [(R_ext, chi, R_lo, R_hi)]"""
    root = SY.fold_root(system, ref) / "scan"
    res = []
    for d in sorted(root.glob("chi*")):
        f = d / "scan.jsonl"
        if not f.exists():
            continue
        chi = float(d.name[3:])
        lines = [json.loads(l) for l in f.read_text().splitlines() if l.strip()]
        pts = sorted([l for l in lines if "chi" in l and l.get("ok") and l.get("mstar") is not None], key=lambda l: l["chi"])
        pos = [q for q in pts if q["mstar"] > 0]
        neg = [q for q in pts if q["mstar"] <= 0 and pos and q["chi"] > max(r["chi"] for r in pos)]
        if pos and neg:
            a, b = max(pos, key=lambda q: q["chi"]), min(neg, key=lambda q: q["chi"])
            Rx = a["chi"] + a["mstar"] * (b["chi"] - a["chi"]) / (a["mstar"] - b["mstar"])
            res.append((Rx, chi, a["chi"], b["chi"]))
    return res


def load(system, ref):
    root = SY.fold_root(system, ref) / "scan"
    out = {}
    for d in sorted(root.glob("R*")):
        f = d / "scan.jsonl"
        if not f.exists():
            continue
        R = float(d.name[1:])
        lines = [json.loads(l) for l in f.read_text().splitlines() if l.strip()]
        pts = {}
        for l in lines:
            if "chi" in l and l.get("ok"):
                pts[round(l["chi"], 2)] = l
        res = [l for l in lines if l.get("result") == "extinction"]
        ext = dict(res[-1]) if res else None
        if ext:
            # the burning margin m* falls linearly with chi_ZZ through zero, so interpolate it between the
            # bracketing solutions when the non-burning one is still on that branch (|m*| small); a switch to
            # the extinguished root (m* far below zero) keeps the bracket midpoint
            P = [pts[k] for k in sorted(pts) if pts[k].get("mstar") is not None]
            pos = [q for q in P if q["mstar"] > 0]
            neg = [q for q in P if q["mstar"] <= 0 and pos and q["chi"] > max(r["chi"] for r in pos)]
            if pos and neg:
                a, b = max(pos, key=lambda q: q["chi"]), min(neg, key=lambda q: q["chi"])
                if b["mstar"] > -0.5 * a["mstar"] or b["chi"] - a["chi"] < 0.01 * a["chi"]:
                    ext["chi_ext_interp"] = a["chi"] + a["mstar"] * (b["chi"] - a["chi"]) / (a["mstar"] - b["mstar"])
                    ext["chi_ext"] = ext["chi_ext_interp"]
        out[R] = dict(points=[pts[k] for k in sorted(pts)], ext=ext)
    return out


def decades(ax, axis, lo, hi):
    """Limits on whole decades, labels on the decades only (as the paper's log axes)."""
    from matplotlib.ticker import LogLocator, NullFormatter
    lo, hi = 10.0 ** np.floor(np.log10(lo)), 10.0 ** np.ceil(np.log10(hi))
    a = ax.xaxis if axis == "x" else ax.yaxis
    (ax.set_xlim if axis == "x" else ax.set_ylim)(lo, hi)
    a.set_major_locator(LogLocator(base=10, numticks=12))
    a.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1, numticks=12))
    a.set_minor_formatter(NullFormatter())


def plot(systems, out):
    n = len(systems)
    fig, axs = plt.subplots(n, 3, figsize=(S.TEXTWIDTH, 2.45 * n + 0.15), constrained_layout=True, squeeze=False)
    cmap = plt.get_cmap(S.SWEEP)
    table = {}
    Rlim = [np.inf, 0.0]
    shift_x = {}
    for i, (system, ref) in enumerate(systems):
        Y = SY.SYSTEMS[system]
        chiq = Y["chi_q"]
        data = load(system, ref)
        Rs = [R for R in sorted(data) if data[R]["points"]]
        a0, a1, a2 = axs[i]
        for k, R in enumerate(Rs):
            pts = [p for p in data[R]["points"] if p.get("mstar") is not None and p.get("burning", p.get("start"))]
            if not pts:
                continue
            col = cmap(0.25 + 0.75 * k / max(len(Rs) - 1, 1))
            a0.plot([p["chi_over_chiq"] for p in pts], [p["mstar"] / 1e3 for p in pts], "o-", color=col, ms=2.6,
                    label="$%g$" % R)
        a0.axvline(1.0, color=S.BLACK, lw=0.6, ls=":")
        a0.axhline(0.0, color=S.BLACK, lw=0.4)
        a0.set_xlabel(S.LABEL["chizz_e"])
        a0.set_ylabel(r"Burning margin $m^*$ [$\mathrm{10^3\,1/s}$]")
        a0.legend(title=r"$\mathcal{R}$ " + S.U_1, loc="upper right", fontsize=8, title_fontsize=8, ncol=1,
                  handlelength=1.3)
        S.panel_title(a0, "abcdefghi"[3 * i], Y["short"])
        ext = [(R, data[R]["ext"]) for R in Rs if data[R]["ext"]]
        if not ext:
            continue
        x = np.array([R for R, _ in ext])
        y = np.array([e["chi_ext"] / chiq for _, e in ext])
        lo = np.array([e["chi_ext_lo"] / chiq for _, e in ext])
        hi = np.array([e["chi_ext_hi"] / chiq for _, e in ext])
        a1.errorbar(x, y, yerr=[y - lo, hi - y], fmt="o", color=S.BLUE, ms=3.5, capsize=2, elinewidth=0.6, capthick=0.6,
                    label=r"fixed $\mathcal{R}$")
        a1.set_xscale("log")
        rs = load_rscans(system, ref)
        # the scans in R at fixed chi_ZZ end on the same curve chi_ext(R), so they enter the fit too
        xa = np.concatenate([x, [r[0] for r in rs]])
        ya = np.concatenate([y, [r[1] / chiq for r in rs]])
        Rlim = [min(Rlim[0], xa.min()), max(Rlim[1], xa.max())]
        # chi_ext decreases with R beyond the R of its maximum; the power-law fit and the shifts of panel
        # (c) are taken from there (R0)
        kmax = int(np.argmax(ya))
        R0, y0max = float(xa[kmax]), float(ya[kmax])
        sel = xa >= R0
        fit = None
        if sel.sum() >= 4:
            xs_, ys_ = xa[sel], ya[sel]
            try:
                (A0, c0, p0), cov = curve_fit(lambda r, A, c, p: A - c * r ** p, xs_, ys_,
                                              p0=(ys_[np.argmin(xs_)], max(ys_.max() - ys_.min(), 1e-3), 0.7),
                                              bounds=([0.3, -2.0, 0.05], [1.5, 2.0, 3.0]), maxfev=20000)
                fit = dict(A=float(A0), c=float(c0), p=float(p0), p_err=float(np.sqrt(cov[2, 2])), n=int(len(xs_)))
                xf = np.logspace(np.log10(xs_.min()), np.log10(xs_.max()), 80)
                a1.plot(xf, A0 - c0 * xf ** p0, "-", color=S.RED, lw=0.8,
                        label=r"$%.3f-%.3f\,\mathcal{R}^{%.2f}$" % (A0, c0, p0))
            except Exception as e:
                fit = dict(error=str(e))
        for Rx, chi_f, rlo, rhi in rs:
            a1.errorbar([Rx], [chi_f / chiq], xerr=[[Rx - rlo], [rhi - Rx]], fmt="s", color=S.BLUE, mfc="white",
                        mew=0.8, ms=4, capsize=2, elinewidth=0.6, label=r"fixed $" + S.CHIZZ_ST +
                        "=%g$ [$\\mathrm{1/s}$]" % chi_f)
            table.setdefault(SY.tag(system, ref) + "_Rscan", []).append(dict(R_ext=Rx, chi=chi_f, R_lo=rlo, R_hi=rhi))
        a1.axhline(1.0, color=S.BLACK, lw=0.6, ls=":")
        ytop = max(1.0, ya.max())
        span = ytop - ya.min()
        a1.set_ylim(ya.min() - 0.12 * span, ytop + 0.55 * span)       # room for the legend above the points
        a1.legend(loc="upper right", fontsize=8)
        a1.set_xlabel(S.LABEL["R"])
        a1.set_ylabel(r"Extinction $" + S.CHIZZ_ST + "/" + S.CHIE + r"$ " + S.U_1)
        S.panel_title(a1, "abcdefghi"[3 * i + 1], "End of the burning branch")
        # shift of the end of the branch relative to its largest chi_ext (at R0)
        d = y0max - y
        m = (x > R0) & (d > 0)
        xs = np.concatenate([x[m], [r[0] for r in rs]])
        ds = np.concatenate([d[m], [y0max - r[1] / chiq for r in rs]])
        if m.any():
            a2.loglog(x[m], d[m], "o-", color=S.BLUE, ms=3.5)
        for Rx, chi_f, rlo, rhi in rs:
            a2.loglog([Rx], [y0max - chi_f / chiq], "s", color=S.BLUE, mfc="white", mew=0.8, ms=4)
        if len(xs):
            x0, y0 = xs[np.argmin(xs)], ds[np.argmin(xs)]
            xr = np.array([x0, x0 * 10.0])
            # guides from (x0, k y0): k = 0.8 for slope 2/5 and 1.6 for slope 1, so that both run close to
            # the data; each is labeled along its line, clear of the data (figstyle.LineLabel)
            for p, k, ls, lab in [(1.0, 1.6, ":", "slope 1"), (0.4, 0.8, "-", "slope 2/5")]:
                g, = a2.loglog(xr, k * y0 * (xr / xr[0]) ** p, ls, color=S.BLACK, lw=0.8)
                S.line_label(a2, g, lab)
            # limits fitted to the data and guides, as before the labels moved onto the lines
            a2.set_ylim(min(ds.min(), 0.8 * y0) / 1.5, max(ds.max(), 1.6 * y0 * 10) * 1.5)
            shift_x[i] = (min(xs.min(), x0) / 1.6, max(xs.max(), xr[-1]) * 1.6)
        # in the papers the right-hand label is shortened: the full one would run into the middle one
        a2.set_xlabel(r"Dissipation ratio $\mathcal{R}$ " + S.U_1 if S.PAPER else S.LABEL["R"])
        a2.set_ylabel(r"Shift $(\chi_{\mathrm{ext}}(\mathcal{R}_0)-\chi_{\mathrm{ext}})/" + S.CHIE + r"$ " + S.U_1)
        S.panel_title(a2, "abcdefghi"[3 * i + 2], r"Relative to $\mathcal{R}_0=%g$" % R0)
        order = np.argsort(xs)
        ls = list(np.diff(np.log(ds[order])) / np.diff(np.log(xs[order]))) if len(xs) > 1 else []
        table[SY.tag(system, ref)] = dict(R=x.tolist(), chi_ext_over_chiq=y.tolist(), lo=lo.tolist(), hi=hi.tolist(),
                                         fit=fit, R0=R0, shift_R=xs[order].tolist(), shift=ds[order].tolist(),
                                         local_slopes=ls,
                                         edges={"%g" % R: edges_vs_labels(system, data[R]["points"]) for R in Rs})
    for i in range(n):                      # common R axis on each row for panels (b), (e)
        decades(axs[i][1], "x", Rlim[0] / 1.5, Rlim[1] * 1.5)
    # panels (c), (f): the shifts exist only above R0, so their common R axis spans the shifts and guides
    ok = [v for v in shift_x.values() if v]
    from matplotlib.ticker import NullFormatter
    for i in range(n):
        if ok:
            axs[i][2].set_xlim(min(v[0] for v in ok), max(v[1] for v in ok))
        axs[i][2].xaxis.set_minor_formatter(NullFormatter())
        axs[i][2].yaxis.set_minor_formatter(NullFormatter())
    S.save(fig, out)
    return table


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else OUT + "/fold_scan"
    specs = sys.argv[2:] or ["z055:floor", "h2dil:floor"]
    systems = [tuple((s + ":floor").split(":")[:2]) for s in specs]
    res = plot(systems, out)
    json.dump(res, open(out + ".json", "w"), indent=1)
    print(json.dumps(res, indent=1))
