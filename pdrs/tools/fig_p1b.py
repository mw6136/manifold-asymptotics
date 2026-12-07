"""Figure: P1 below the extinction limit - edges of the burning window (mdot_L > 0) at Zst
versus R = chi_LL/chi_ZZ for the nonlinear-reference maniZL at the system's chi_ZZ, and (log-log,
with slopes 2/5 and 1 for reference) the extent of burning past the one-dimensional limit,
lambda_m - Lambda_m(R), with lambda_m the progress-variable value of the middle-branch 1-D manifold solution at this
chi_ZZ
(the R -> 0 limit of the lower edge, which is a source of the Lambda-advection), and the
displacement of the upper edge from the smallest-R solution (the upper edge is a sink and is offset
from its progress-variable value lambda_u at R -> 0, so lambda_u is not its limit).  A lower edge that falls below the top of a
separate mdot_L > 0 band seen under the window at a smaller R, or by more than half the previous window width (such
a band not resolved by the grid), belongs to the window merged with that band: it is drawn open and left out of
the lines and slopes (methane, R = 30).

  python3 fig_p1b.py OUT_STEM SYSTEM[:REF] [SYSTEM[:REF] ...]     (one row per system)
"""
from paths import RUNS, OUT
import sys, json
from pathlib import Path
import numpy as np
import figstyle as S
TITLE_PAD = 7.0                                   # pt; the default axes.titlepad is 4
import matplotlib.pyplot as plt
import zl_analysis as A
import analyze_nlr as N
import systems as SY

RS = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30]


def _d1(c, L):
    out = np.zeros_like(c)
    out[1:-1] = (c[2:] - c[:-2]) / (L[2:] - L[:-2])[:, None]
    return out


def _d2(c, L):
    out = np.zeros_like(c)
    h0, h1 = (L[1:-1] - L[:-2])[:, None], (L[2:] - L[1:-1])[:, None]
    out[1:-1] = 2.0 * (c[:-2] / (h0 * (h0 + h1)) - c[1:-1] / (h0 * h1) + c[2:] / (h1 * (h0 + h1)))
    return out


def direct_chill_edges(system, ref, f0, f):
    """Window at Zst of the smallest-R solution f0 with only the explicit term chi_LL/2 c_LL / c_L of
    mdot_L changed to the chi_LL of f: what the pinned reference alone would do."""
    w = SY.SYSTEMS[system]["ref"]
    c = sum(wt * f0["Y"][s] for s, wt in w.items())
    cl = _d1(c, f0["L"])
    term = np.nan_to_num(0.5 * _d2(c, f0["L"]) / np.where(np.abs(cl) > 0, cl, np.nan))
    est = dict(f0)
    est["mdot"] = f0["mdot"] + (f["chill"] - f0["chill"]) * term
    lo, hi, _ = N.main_window(est, A.zst(f0), *SY.guess(system, ref))
    return lo, hi


def rows_vs_flamelets(system, f):
    """The row of a solution at the progress-variable value of each steady 1-D manifold solution of the family at the
    same chi_ZZ^st (interpolated in Lambda) against that 1-D solution: T at Zst, the largest |T - T_1D| over the Z
    window, and the largest |OH - OH_1D| relative to the peak OH of the 1-D solution."""
    import json as _json
    import zl_tools as T
    Y = SY.SYSTEMS[system]
    fam = _json.loads((SY.RUNS / Y["fam"] / "family.json").read_text())
    labs = SY.member_labels(system)
    out = {}
    # per branch, the solution of the family closest to the chi_ZZ of the computations (within 0.5 1/s), added solutions
    # included
    near = {}
    for m in fam["members"] + SY.extra_members(system):
        if abs(m["chi"] - Y["chizz"]) <= 0.5 and (m["branch"] not in near or
                                                   abs(m["chi"] - Y["chizz"]) < abs(near[m["branch"]]["chi"] - Y["chizz"])):
            near[m["branch"]] = m
    for m in near.values():
        s_ = m["file"]
        i = s_.find("/runs/")
        path = SY.RUNS / s_[i + 6:] if i >= 0 else Path(s_)
        import pdrs_driver as D
        d = D.read_Y(path)
        Zf, Tf, OHf = d["Z"], d["T[K]"], d["Y-OH"]
        L = f["L"]
        lam = labs[(m["branch"], m["chi"])]          # in the system's reference variable
        q = int(np.searchsorted(L, lam))
        w = (lam - L[q - 1]) / (L[q] - L[q - 1])
        Trow = (1 - w) * f["T"][q - 1] + w * f["T"][q]
        OHrow = (1 - w) * f["Y"]["OH"][q - 1] + w * f["Y"]["OH"][q]
        Ti, OHi = np.interp(f["Z"], Zf, Tf), np.interp(f["Z"], Zf, OHf)
        zw = (f["Z"] >= Y["zwin"][0]) & (f["Z"] <= Y["zwin"][1])
        zst = A.zst(f)
        out[m["branch"]] = dict(label=lam, dT_at_zst=float(np.interp(zst, f["Z"], Trow - Ti)),
                                dT_max=float(np.abs(Trow - Ti)[zw].max()),
                                Z_of_dT_max=float(f["Z"][zw][np.argmax(np.abs(Trow - Ti)[zw])]),
                                dOH_rel_max=float(np.abs(OHrow - OHi)[zw].max() / OHf.max()))
    return out


def sweep(system, ref, Rs=RS):
    """(rows with a burning window at Zst, R values whose solution has none: the extinguished root)"""
    rows, ext = [], []
    f0 = None
    for Rr in Rs:
        d = SY.case(system, ref, "ll_R%g" % Rr)
        s = d / "summary.json"
        if not s.exists() or not json.loads(s.read_text()).get("kinsol_ok"):
            continue
        f = A.load(d)
        lo, hi, w = N.main_window(f, A.zst(f), *SY.guess(system, ref))
        if lo is None or hi is None:
            ext.append(Rr)
            continue
        f0 = f0 or f
        dlo, dhi = direct_chill_edges(system, ref, f0, f)
        below = [b for b in bands(f) if b[1] < lo - 1e-9]
        # merged: the window reaches below the top of a separate mdot_L > 0 band seen under it at a smaller R,
        # or its lower edge falls by more than half the window width of the previous R (a band not resolved)
        tops = [b[1] for r in rows for b in r["bands_below"]]
        jump = bool(rows) and rows[-1]["lower"] - lo > 0.5 * (rows[-1]["upper"] - rows[-1]["lower"])
        rows.append(dict(R=Rr, chill=Rr * SY.SYSTEMS[system]["chizz"], lower=lo, upper=hi,
                         lower_direct_chill_term=dlo, upper_direct_chill_term=dhi, bands_below=below,
                         merged=(bool(tops) and lo <= max(tops)) or jump,
                         rows_vs_flamelets=rows_vs_flamelets(system, f) if f is f0 else None))
    return rows, ext


def bands(f):
    """[(lo, hi)] of the Lambda intervals with mdot_L > 0 on the Zst column (crossings interpolated linearly)."""
    m = A.column(f["mdot"], f["Z"], A.zst(f))[1:-1]
    L = f["L"][1:-1]
    out, start = [], None
    for q in range(len(L) - 1):
        a, b = m[q], m[q + 1]
        if a <= 0 < b:
            start = float(L[q] - a * (L[q + 1] - L[q]) / (b - a))
        elif a > 0 >= b and start is not None:
            out.append((start, float(L[q] - a * (L[q + 1] - L[q]) / (b - a))))
            start = None
    return out


def grid_check(out):
    """{R: (lower, upper)} of the methane window on 121 Lambda points (python of maniZL, ch4_gridcheck.py),
    from ch4_grid_check.json next to the output, if there."""
    p = Path(out).parent / "ch4_grid_check.json"
    if not p.exists():
        return {}
    g = json.loads(p.read_text()).get("L121", {})
    return {float(R): (q["lower"], q["upper"]) for R, q in g.items()}


def plot(systems, out):
    n = len(systems)
    l121 = grid_check(out)
    fig, axs = plt.subplots(n, 2, figsize=(S.TEXTWIDTH, 2.55 * n + 0.1), constrained_layout=True, squeeze=False)
    res = {}
    for i, (system, ref) in enumerate(systems):
        Y = SY.SYSTEMS[system]
        rows, ext = sweep(system, ref)
        R = np.array([r["R"] for r in rows])
        lo = np.array([r["lower"] for r in rows])
        hi = np.array([r["upper"] for r in rows])
        mg = np.array([r["merged"] for r in rows], dtype=bool)        # window merged with a band below it
        a0, a1 = axs[i]
        a0.semilogx(R[~mg], lo[~mg], "o-", color=S.BLUE, label=r"lower edge $" + S.LM + "$")
        a0.semilogx(R, hi, "s-", color=S.RED, label=r"upper edge $" + S.LU + "$")
        if mg.any():
            a0.semilogx(R[mg], lo[mg], "o", color=S.BLUE, mfc="white", mew=0.9, label=r"lower edge, merged band")
        a0.axhline(Y["lam_1d"][0], color=S.BLUE, lw=0.6, ls=":")
        a0.axhline(Y["lam_1d"][1], color=S.RED, lw=0.6, ls=":")
        a0.plot([], [], ":", color=S.BLACK, lw=0.8, label=r"1-D manifolds, $" + S.LAM_M + "$ and $" + S.LAM_U + "$")
        a0.set_xlabel(S.LABEL["R"])
        a0.set_ylabel(r"Edge at $" + S.ZST + r"$, $\Lambda$ " + S.U_1)
        if ext:
            a0.text(0.97, 0.75, r"$\mathcal{R}=%s$: no burning window" % ", ".join("%g" % x for x in ext),
                    transform=a0.transAxes, ha="right", va="center", fontsize=8, color=S.BLACK)
        dlo, dhi = Y["lam_1d"][0] - lo, np.abs(hi - hi[0])
        # with an R = 0 solution on the same grid: the displacement from it, Lambda_m(0) - Lambda_m(R), with the
        # edges located by a cubic through four nodes (grid_study.py); the extent past lambda_m drawn open
        d0 = SY.case(system, ref, "ll_R0")
        disp0 = None
        if (d0 / "summary.json").exists():
            import grid_study as GS
            sysk = "ch4" if system.startswith("ch4") else system
            e0 = GS.edges(d0, sysk)
            ec = [GS.edges(SY.case(system, ref, "ll_R%g" % r["R"]), sysk) for r in rows]
            disp0 = np.array([e0["lower"] - e["lower"] for e in ec])
            dhi = np.array([abs(e["upper"] - e0["upper"]) for e in ec])
            ext_c = np.array([Y["lam_1d"][0] - e["lower"] for e in ec])
        m1, m2 = (dlo > 0) & ~mg, dhi > 0
        if disp0 is not None:
            md = (disp0 > 0) & ~mg
            a1.loglog(R[md], disp0[md], "o-", color=S.BLUE, label=r"$" + S.LM + r"(0)-" + S.LM + r"$")
            a1.loglog(R[m1], ext_c[m1], "o:", color=S.BLUE, mfc="white", mew=0.8, lw=0.6,
                      label=r"$\lambda_{\mathrm{m}}-" + S.LM + r"$")
            if mg.any():
                a1.loglog(R[mg], ext_c[mg], "o", color=S.BLUE, mfc="white", mew=0.9)
        else:
            a1.loglog(R[m1], dlo[m1], "o-", color=S.BLUE, label=r"$\lambda_{\mathrm{m}}-" + S.LM + r"$")
            if mg.any():
                a1.loglog(R[mg], dlo[mg], "o", color=S.BLUE, mfc="white", mew=0.9)
        if system == "ch4f" and l121:          # the same cases on 121 points (python): grid sensitivity
            Rg = np.array(sorted(l121))
            a0.semilogx(Rg, [l121[r][0] for r in Rg], "D", color=S.BLUE, mfc="white", mew=0.9, ms=3.6,
                        label=r"lower edge, 121 points")
            a0.semilogx(Rg, [l121[r][1] for r in Rg], "D", color=S.RED, mfc="white", mew=0.9, ms=3.6,
                        label=r"upper edge, 121 points")
            a1.loglog(Rg, [Y["lam_1d"][0] - l121[r][0] for r in Rg], "D", color=S.BLUE, mfc="white", mew=0.9,
                      ms=3.6, label=r"$\lambda_{\mathrm{m}}-" + S.LM + r"$, 121 points")
        a0.legend(loc="lower left" if mg.any() else "center left")
        a1.loglog(R[m2], dhi[m2], "s-", color=S.RED, label=(r"$|" + S.LU + r"-" + S.LU + r"(0)|$") if disp0 is not None
                  else (r"$|" + S.LU + r"-" + S.LU + r"(\mathcal{R}_0)|$"))
        if m1.sum() > 1:
            x0, y0 = R[m1][0], min(dlo[m1][0], dhi[m2][0] if m2.any() else dlo[m1][0])
            if disp0 is not None and ((disp0 > 0) & ~mg).any():
                x0, y0 = R[(disp0 > 0) & ~mg][0], disp0[(disp0 > 0) & ~mg][0]
            # two decades, or the whole R range if wider, within the R axis
            xr = np.array([x0, min(max(R.max(), x0 * 100), max(R.max(), R.min() * 100))])
            # guides from (x0, k y0): k = 0.6 for slope 2/5 and 1.2 for slope 1, so that both run close to
            # the data; each is labeled along its line, where the text keeps clear of the data and the legend
            # (figstyle.LineLabel)
            for p, k, ls, lab in [(1.0, 1.2, ":", "slope 1"), (0.4, 0.6, "-", "slope 2/5")]:
                g, = a1.loglog(xr, k * y0 * (xr / xr[0]) ** p, ls, color=S.BLACK, lw=0.8)
                S.line_label(a1, g, lab)
            yd = np.concatenate([dlo[m1 | mg], dhi[m2]] + ([disp0[(disp0 > 0) & ~mg]] if disp0 is not None else []))
            a1.set_ylim(min(yd.min(), 0.6 * y0) / 1.6, max(yd.max(), 1.2 * y0 * (xr[-1] / xr[0])) * 2.2)
        a1.set_xlabel(S.LABEL["R"])
        a1.set_ylabel(r"Edge displacement $|\Delta\Lambda|$ " + S.U_1)
        a1.legend(loc="upper left")
        a1.set_xlim(R.min() / 1.5, max(R.max(), R.min() * 100) * 1.4)
        sysname = Y["short"] + (r", %s$\times$%s" % tuple(Y["grid"].split(" x ")) if "grid" in Y else "")
        if ref.startswith("g") and ref[1:].isdigit():       # the nested grids of this version (gridfam.py)
            sysname = Y["short"] + r", %d$\times$%s" % (25 if system.startswith("ch4") else 41, ref[1:]) + \
                (r" (\texttt{Python})" if system == "ch4c" else "")
        # titles raised a little above the panels (TITLE_PAD), clear of the top tick labels
        S.panel_title(a0, "abcdef"[2 * i], sysname + r", $" + S.CHIZZ_ST + r"=%g$ [$\mathrm{1/s}$]" % Y["chizz"],
                      pad=TITLE_PAD)
        S.panel_title(a1, "abcdef"[2 * i + 1], r"Past the 1-D limit" if disp0 is not None
                      else r"Past the 1-D limit ($\mathcal{R}_0=%g$)" % R[0], pad=TITLE_PAD)
        sl = lambda d, m: list(np.diff(np.log(d[m])) / np.diff(np.log(R[m]))) if m.sum() > 1 else []
        res[SY.tag(system, ref)] = dict(R=list(R), lower=list(lo), upper=list(hi), label_lower=Y["lam_1d"][0],
                                        label_upper=Y["lam_1d"][1], d_lower_past_label=list(dlo), d_upper_from_R0=list(dhi),
                                        local_slope_lower=sl(dlo, m1), local_slope_upper=sl(dhi, m2), rows=rows,
                                        disp_from_R0_cubic=(list(disp0) if disp0 is not None else None),
                                        local_slope_disp=(sl(disp0, (disp0 > 0) & ~mg) if disp0 is not None else None),
                                        extinguished_R=ext, merged_R=list(R[mg]))
    S.save(fig, out)
    return res


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else OUT + "/p1_window"
    specs = sys.argv[2:] or ["z055:floor"]
    systems = [tuple((s + ":floor").split(":")[:2]) for s in specs]
    res = plot(systems, out)
    json.dump(res, open(out + ".json", "w"), indent=1)
    for k, v in res.items():
        print(k, "R", v["R"])
        print("   lower", ["%.4f" % x for x in v["lower"]], "slopes", ["%.2f" % x for x in v["local_slope_lower"]])
        print("   upper", ["%.4f" % x for x in v["upper"]], "slopes", ["%.2f" % x for x in v["local_slope_upper"]])
