"""Grid convergence of the P1 window at Zst: the a = 0 cases at the systems' chi_ZZ on nested Lambda grids
(gridfam.py; each grid halves each interval of the one before), the observed order of accuracy, the
Richardson-extrapolated extents lambda_m - Lambda_m(R) and their local log-slopes.

Series (the same solver on each grid of a series, and the progress-variable values of the 1-D manifold solutions of
the same solver):
  z055, h2dil  PDRs, Lambda = 91 (the previous computations), 183, 367 points, 41 in Z; lambda_m, lambda_u: the
               1-D manifold solutions of the PDRs family at 426 and 500 1/s (systems.lam_1d)
  ch4          python (maniZL in Python) (zlres.py), Lambda = 61, 123, 247 points, 25 in Z; lambda_m, lambda_u: the
               1-D manifold solutions of the copy at 22.1 1/s (flamelet1d.py, runs/zl_grid/ch4_flamelet1d_L61Z25.json)
  ch4_pdrs     PDRs on 61 points (the reported computations of the previous version) and, where computed, 123

Edges: the zero crossings of mdot_L/rho on the Zst column (linear in Z between the columns), located by linear
interpolation between nodes (as elsewhere) and by a cubic through the four nodes around the crossing; the
study uses the cubic one for the lower edge (the field is smooth at a source edge) and reports both.

Richardson: with extents e1, e2, e3 on grids h, h/2, h/4, p = log2((e1 - e2)/(e2 - e3)) when the differences have
one sign and shrink, e_inf = e3 + (e3 - e2)/(2^p - 1), GCI = 1.25 |e3 - e2|/(2^p - 1) (an error band of e3;
not used below p = 0.5, where e3 is kept with the largest change as its uncertainty);
otherwise e3 is kept with the largest difference as its uncertainty ("not monotone").

  python3 grid_study.py OUT_STEM        -> OUT_STEM.json, OUT_STEM.png/.pdf (figure)
"""
from paths import RUNS
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A
import systems as SY
import gridfam as G

RUNS = Path(RUNS)
RS = [0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30]


def ch4_copy_labels():
    d = json.loads((RUNS / "zl_grid" / "ch4_flamelet1d_L61Z25.json").read_text())
    lab = d["labels"]["22.1"]
    return lab["middle"], lab["upper"], d["chi_E"]


def case_dir(series, n, R):
    name = "ll_R%g" % R
    if series in ("z055", "h2dil"):
        if n == 91:
            d = RUNS / "zl_nlr_floorL" / series / name
            if not (d / "summary.json").exists() or not json.loads((d / "summary.json").read_text()).get("kinsol_ok"):
                d = G.gdir(series, 91) / name                     # z055 R = 0.03, continued from R = 0.1 here
            return d
        return G.gdir(series, n) / name
    if series == "ch4":
        return G.gdir("ch4", n) / name
    if series in ("ch4_z51", "z055_z83", "h2dil_z83"):
        sysn = series.split("_")[0]
        return RUNS / "zl_grid" / sysn / ("Z51_L61" if sysn == "ch4" else "Z83_L91") / name
    if series == "ch4_pdrs":
        return (RUNS / "zl_nlr_floorL" / "ch4f" / name) if n == 61 else (G.gdir("ch4", n) / ("pdrs_" + name))
    raise KeyError(series)


SERIES = {
    "z055": dict(system="z055", grids=[91, 183, 367], solver="PDRs"),
    "h2dil": dict(system="h2dil", grids=[91, 183, 367], solver="PDRs"),
    "ch4": dict(system="ch4", grids=[61, 123, 247], solver="python"),
    "ch4_pdrs": dict(system="ch4", grids=[61, 123], solver="PDRs"),
    # Z refined (each interval halved), on the base Lambda grid; lambda_m, lambda_u of the 1-D manifold solutions
    # of the refined grid
    "ch4_z51": dict(system="ch4", grids=[61], solver="python", zgrid=51),
    "z055_z83": dict(system="z055", grids=[91], solver="PDRs", zgrid=83),
    "h2dil_z83": dict(system="h2dil", grids=[91], solver="PDRs", zgrid=83),
}


def labels(series):
    if series == "ch4":
        m, u, _ = ch4_copy_labels()
        return m, u
    if series.endswith("_z51") or series.endswith("_z83"):
        import zref
        return zref.labels(SERIES[series]["system"])
    return SY.SYSTEMS[SERIES[series]["system"]]["lam_1d"]


def cubic_root(L, m, q):
    """root of m in [L[q], L[q+1]] from the cubic through nodes q-1..q+2 (interior nodes only); None if not
    available or not bracketed"""
    if q - 1 < 1 or q + 2 > len(L) - 2:
        return None
    x, y = L[q - 1:q + 3], m[q - 1:q + 3]
    c = np.polyfit(x - L[q], y, 3)
    from scipy.optimize import brentq
    f = lambda t: np.polyval(c, t)
    a, b = 0.0, L[q + 1] - L[q]
    if f(a) * f(b) > 0:
        return None
    return float(L[q] + brentq(f, a, b, xtol=1e-14))


def edges(d, system):
    f = A.load(d)
    zst = SY.SYSTEMS[system]["zst"]
    m = A.column(f["mdot"], f["Z"], zst)
    L = f["L"]
    g_lo, g_hi = SY.SYSTEMS[system]["guess"]
    cr = []
    for q in range(1, len(L) - 2):
        a, b = m[q], m[q + 1]
        if a != 0.0 and a * b < 0:
            lin = float(L[q] - a * (L[q + 1] - L[q]) / (b - a))
            cub = cubic_root(L, m, q)
            cr.append(dict(lin=lin, cub=cub if cub is not None else lin, sign=1 if b > a else -1))
    lo = [c for c in cr if c["sign"] == 1]
    hi = [c for c in cr if c["sign"] == -1]
    out = dict(n_lambda=len(L) - 2, dmin=float(np.diff(L).min()), solver=f["summary"].get("solver", "PDRs"),
               perf=f["summary"].get("perf"), seconds=f["summary"].get("seconds"))
    if lo:
        c = min(lo, key=lambda c: abs(c["lin"] - g_lo))
        out.update(lower_lin=c["lin"], lower=c["cub"])
    if hi:
        c = min(hi, key=lambda c: abs(c["lin"] - g_hi))
        out.update(upper_lin=c["lin"], upper=c["cub"])
    # spacing at the lower edge
    if lo:
        k = int(np.searchsorted(L, out["lower"]))
        out["h_lower"] = float(L[k] - L[k - 1])
    return out


def explicit_edge(d0, d, system):
    """lower edge at Zst of the R = 0 solution d0 with only the explicit term chi_LL/2 c_LL/c_L of mdot_L set to the
    chi_LL of the solution d (fig_p1b.direct_chill_edges): the part of the displacement the pinned reference makes
    by itself; cubic zero as in edges()"""
    from fig_p1b import _d1, _d2
    f0, f = A.load(d0), A.load(d)
    w = SY.SYSTEMS[system]["ref"]
    c = sum(wt * f0["Y"][s] for s, wt in w.items())
    cl = _d1(c, f0["L"])
    term = np.nan_to_num(0.5 * _d2(c, f0["L"]) / np.where(np.abs(cl) > 0, cl, np.nan))
    m = A.column(f0["mdot"] + (f["chill"] - f0["chill"]) * term, f0["Z"], SY.SYSTEMS[system]["zst"])
    L = f0["L"]
    g_lo = SY.SYSTEMS[system]["guess"][0]
    best = None
    for q in range(1, len(L) - 2):
        a, b = m[q], m[q + 1]
        if a < 0 < b:
            x = cubic_root(L, m, q) or float(L[q] - a * (L[q + 1] - L[q]) / (b - a))
            if best is None or abs(x - g_lo) < abs(best - g_lo):
                best = x
    return best


def richardson(e):
    """e: values on h, h/2, h/4 (None allowed)"""
    v = [x for x in e if x is not None]
    if len(e) < 3 or any(x is None for x in e):
        return dict(status="fewer than three grids", e_best=v[-1] if v else None,
                    unc=abs(v[-1] - v[-2]) if len(v) > 1 else None)
    e1, e2, e3 = e
    d12, d23 = e1 - e2, e2 - e3
    if d12 * d23 > 0 and abs(d23) < abs(d12):
        p = float(np.log2(d12 / d23))
        einf = e3 + (e3 - e2) / (2 ** p - 1)
        gci = 1.25 * abs(e3 - e2) / (2 ** p - 1)
        if p < 0.5:          # too low an order to extrapolate: the finest value, with the largest change
            return dict(status="monotone, order below 0.5", p=p, e_inf=float(einf), gci=float(gci), e_best=float(e3),
                        unc=float(abs(d12)))
        return dict(status="monotone", p=p, e_inf=float(einf), gci=float(gci), e_best=float(einf), unc=float(gci))
    return dict(status="not monotone", e_best=float(e3), unc=float(max(abs(d12), abs(d23))))


def local_slopes(R, e):
    out = []
    for (r0, a), (r1, b) in zip(zip(R, e), list(zip(R, e))[1:]):
        out.append(float(np.log(b / a) / np.log(r1 / r0)) if a and b and a > 0 and b > 0 else None)
    return out


def study():
    res = {}
    for key, sr in SERIES.items():
        try:
            lm, lu = labels(key)
        except Exception:                      # e.g. a refined grid whose lambda_m, lambda_u are not computed yet
            continue
        rows = {}
        zero = {}
        for R in RS:
            per = []
            for n in sr["grids"]:
                d = case_dir(key, n, R)
                if (d / "summary.json").exists() and json.loads((d / "summary.json").read_text()).get("kinsol_ok"):
                    e = edges(d, sr["system"])
                    e["case"] = str(d.relative_to(RUNS))
                    if e.get("lower") is not None:
                        e["extent"] = lm - e["lower"]
                        e["extent_lin"] = lm - e["lower_lin"]
                        e["merged"] = bool(e["lower"] < lm - 0.1)
                    if e.get("upper") is not None:
                        e["upper_offset"] = e["upper"] - lu
                    per.append((n, e))
                else:
                    per.append((n, None))
            if all(e is None for _, e in per):
                continue
            ext = [e.get("extent") if e and not e.get("merged") else None for _, e in per]
            upp = [e.get("upper_offset") if e else None for _, e in per]
            # displacement from the R = 0 solution of the same grid (removes what does not depend on chi_LL: the
            # mismatch of the pinned reference with the 1-D manifold solution at lambda_m and the bias of locating the edge)
            for n, e in per:
                z = zero.get(n)
                if e and z and e.get("lower") is not None and not e.get("merged"):
                    e["disp"] = z["lower"] - e["lower"]
                    e["disp_lin"] = z["lower_lin"] - e["lower_lin"]
                    try:
                        xe = explicit_edge(RUNS / z["case"], RUNS / e["case"], sr["system"])
                        e["disp_explicit"] = (z["lower"] - xe) if xe is not None else None
                    except Exception as ex:
                        e["disp_explicit"] = None
                if e and z and e.get("upper") is not None:
                    e["disp_upper"] = e["upper"] - z["upper"]
            dsp = [e.get("disp") if e else None for _, e in per]
            rows["%g" % R] = dict(R=R, grids={str(n): e for n, e in per}, lower=richardson(ext),
                                  upper=richardson(upp), disp=richardson(dsp) if R > 0 else None)
            if R == 0:
                zero = {n: e for n, e in per if e}
        Rk = [r for r in rows.values() if r["R"] > 0 and r["lower"]["e_best"] is not None and not any(
            (e or {}).get("merged") for e in r["grids"].values())]
        Rk.sort(key=lambda r: r["R"])
        Rd = [r for r in Rk if r.get("disp") and r["disp"]["e_best"] is not None]
        res[key] = dict(solver=sr["solver"], grids=sr["grids"], label_lower=lm, label_upper=lu, rows=rows,
                        slopes_best=dict(R=[r["R"] for r in Rk], slope=local_slopes([r["R"] for r in Rk],
                                                                                   [r["lower"]["e_best"] for r in Rk])),
                        slopes_disp=dict(R=[r["R"] for r in Rd], slope=local_slopes([r["R"] for r in Rd],
                                                                                    [r["disp"]["e_best"] for r in Rd])),
                        slopes_by_grid={str(n): local_slopes(
                            [r["R"] for r in Rk], [(r["grids"][str(n)] or {}).get("extent") for r in Rk])
                            for n in sr["grids"]})
    return res


def knot_bands(key, r):
    """R intervals over which the lower edge on the finest grid crosses the progress-variable value of a solution of
    the family (a knot of the reference, where c_LL and with it the explicit term of mdot_L change abruptly; knots.py)"""
    if SERIES[key]["system"] == "h2dil":
        return []          # a grid column lies 5e-4 from Zst, where c is linear in Lambda: the explicit term is ~0
    try:
        import knots as K
        labs = K.member_labels(SERIES[key]["system"])
    except Exception:
        return []
    n = str(r["grids"][-1])
    rows = [x for x in sorted(r["rows"].values(), key=lambda x: x["R"]) if x["R"] > 0
            and (x["grids"].get(n) or {}).get("lower") is not None and not x["grids"][n].get("merged")]
    out = []
    for a, b in zip(rows, rows[1:]):
        la, lb = a["grids"][n]["lower"], b["grids"][n]["lower"]
        if any(min(la, lb) < k < max(la, lb) for k in labs):
            out.append((a["R"], b["R"]))
    return out


def figure(res, stem):
    """(a-c) the displacement of the lower edge from its R = 0 position on each grid, with the grid-converged values;
    (d-f) its local log-slope between neighboring R, on each grid"""
    import figstyle as S
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    keys = [k for k in ("z055", "h2dil", "ch4") if k in res]
    zref = {"z055": "z055_z83", "h2dil": "h2dil_z83", "ch4": "ch4_z51"}
    titles = {"z055": r"H$_2$/N$_2$ 50/50, $Z_{\mathrm{st}}=0.055$", "h2dil": r"H$_2$/N$_2$ 3/97, $Z_{\mathrm{st}}=0.49$",
              "ch4": r"CH$_4$/air, $Z_{\mathrm{st}}=0.055$"}
    fig, axs = plt.subplots(2, len(keys), figsize=(S.TEXTWIDTH, 5.3), squeeze=False, layout="constrained")
    shades = [S.SWEEP(0.0), S.SWEEP(0.5), S.SWEEP(1.0)]
    for j, key in enumerate(keys):
        r = res[key]
        a0, a1 = axs[0, j], axs[1, j]
        rows = [x for x in sorted(r["rows"].values(), key=lambda x: x["R"]) if x["R"] > 0]
        for lo, hi in knot_bands(key, r):
            for ax in (a0, a1):
                ax.axvspan(lo, hi, color="0.9", lw=0, zorder=0)
        for gi, n in enumerate(r["grids"]):
            pts = [(x["R"], x["grids"][str(n)]["disp"]) for x in rows if (x["grids"].get(str(n)) or {}).get("disp")
                   and not x["grids"][str(n)].get("merged")]
            if not pts:
                continue
            xs, ys = zip(*pts)
            a0.loglog(xs, ys, "o-", color=shades[gi], ms=3, lw=0.8, mew=0.7, mec=shades[gi],
                      mfc="white" if gi < len(r["grids"]) - 1 else shades[gi],
                      label=["coarsest", "middle", "finest"][gi] + r" $\Lambda$ grid")
            sl = [np.nan if v is None else v for v in local_slopes(list(xs), list(ys))]
            xm = [np.sqrt(a * b) for a, b in zip(xs, xs[1:])]
            a1.semilogx(xm, sl, "o-", color=shades[gi], ms=3, lw=0.8, mew=0.7, mec=shades[gi],
                        mfc="white" if gi < len(r["grids"]) - 1 else shades[gi])
        zk = zref.get(key)
        if zk in res:
            zr = res[zk]
            pts = [(x["R"], x["grids"][str(zr["grids"][0])]["disp"]) for x in sorted(zr["rows"].values(), key=lambda x: x["R"])
                   if x["R"] > 0 and (x["grids"].get(str(zr["grids"][0])) or {}).get("disp")]
            if pts:
                xs, ys = zip(*pts)
                lab = r"$Z$ intervals halved (coarsest $\Lambda$ grid)"
                a0.loglog(xs, ys, "^--", color=S.ORANGE, ms=3, lw=0.7, label=lab)
                xm = [np.sqrt(a * b) for a, b in zip(xs, xs[1:])]
                a1.semilogx(xm, [np.nan if v is None else v for v in local_slopes(list(xs), list(ys))], "^--", color=S.ORANGE, ms=3, lw=0.7)
        conv = [(x["R"], x["disp"]["e_inf"], x["disp"]["gci"]) for x in rows if x.get("disp") and x["disp"].get("e_inf")
                and x["disp"].get("p") and x["disp"]["p"] > 0.5]
        if conv:
            xb, yb, eb = zip(*conv)
            a0.errorbar(xb, yb, yerr=eb, fmt="s", color="k", ms=3, capsize=1.5, lw=0.6, label="extrapolated", zorder=5)
        # slope guides from the smallest R of the finest grid
        n = str(r["grids"][-1])
        first = next(((x["R"], x["grids"][n]["disp"]) for x in rows if (x["grids"].get(n) or {}).get("disp")), None)
        if first:
            x0, y0 = first
            xr = np.array([x0, max(x["R"] for x in rows if not any((e or {}).get("merged") for e in x["grids"].values()))])
            # the guides are labeled along their lines, where the text keeps clear of the data (figstyle.LineLabel).
            # They start from (x0, 0.6 y0); for methane the slope-1 guide from there runs between the 25- and
            # 51-point Z series, with no room for its label, so both start from (x0, 0.3 y0).  The axes keep the
            # limits of the guides from 0.6 y0: the guides themselves do not enter the data limits and are
            # clipped at the axes
            k = 0.3 if key == "ch4" else 0.6
            for p_ in (1.0, 0.4):
                a0.update_datalim(np.column_stack([xr, 0.6 * y0 * (xr / x0) ** p_]))
            g1 = a0.add_artist(Line2D(xr, k * y0 * (xr / x0) ** 1.0, ls=":", color="k", lw=0.7))
            g2 = a0.add_artist(Line2D(xr, k * y0 * (xr / x0) ** 0.4, ls="--", color="k", lw=0.7))
            S.line_label(a0, g1, "slope 1")
            S.line_label(a0, g2, "slope 2/5")
        for v, ls, lab in ((1.0, ":", "slope 1"), (0.4, "--", "slope 2/5")):
            S.line_label(a1, a1.axhline(v, color="k", lw=0.7, ls=ls), lab)   # the same slopes as local slopes
        a1.set_ylim(-0.1, 1.6)
        S.panel_title(a0, "abc"[j], titles[key])
        a0.text(0.03, 0.97, r"$N_\Lambda=%s$" % ", ".join(str(n) for n in r["grids"]) + "\n" +
                r"$N_Z=%d$ (%d)" % ({"z055": 41, "h2dil": 41, "ch4": 25}[key], {"z055": 83, "h2dil": 83, "ch4": 51}[key]),
                transform=a0.transAxes, ha="left", va="top", fontsize=7)
        S.panel_title(a1, "def"[j], "")
        a0.set_xlabel(r"$\mathcal{R}=" + S.CHILL_REF + "/" + S.CHIZZ_ST + r"$ " + S.U_1)
        a1.set_xlabel(r"$\mathcal{R}$ " + S.U_1)
        if j == 0:
            a0.set_ylabel(r"$" + S.LM + r"(0)-" + S.LM + r"(\mathcal{R})$ " + S.U_1)
            a1.set_ylabel(r"local slope $\mathrm{d}\ln(" + S.LM + r"(0)-" + S.LM + r")/\mathrm{d}\ln\mathcal{R}$")
    h, l = axs[0, 0].get_legend_handles_labels()
    if len(h) == 5:          # three grids in the first row, the halved Z intervals and the extrapolation in the second
        h, l = [h[i] for i in (0, 3, 1, 4, 2)], [l[i] for i in (0, 3, 1, 4, 2)]
    S.bottom_legend(fig, handles=h, labels=l, ncol=3, fontsize=7)
    S.save(fig, stem)


if __name__ == "__main__":
    stem = sys.argv[1]
    res = study()
    Path(stem + ".json").write_text(json.dumps(res, indent=1))
    try:
        figure(res, stem)
    except Exception as e:
        print("figure failed:", e)
    for k, r in res.items():
        print("==", k, r["solver"], "labels", r["label_lower"], r["label_upper"])
        for x in sorted(r["rows"].values(), key=lambda x: x["R"]):
            ex = ["%.3e" % e["extent"] if e and e.get("extent") is not None else "    -    " for e in x["grids"].values()]
            lo = x["lower"]
            print("  R %-5g extents %s  -> %s %s" % (x["R"], " ".join(ex), lo["status"],
                  ("p %.2f e_inf %.3e GCI %.1e" % (lo["p"], lo["e_inf"], lo["gci"])) if lo.get("p") is not None else ""))
        print("  slopes (best):", r["slopes_best"])
        for x in sorted(r["rows"].values(), key=lambda x: x["R"]):
            if x.get("disp"):
                ds = ["%.3e" % e["disp"] if e and e.get("disp") is not None else "    -    " for e in x["grids"].values()]
                d = x["disp"]
                print("  R %-5g displacement from R=0 %s -> %s %s" % (x["R"], " ".join(ds), d["status"],
                      ("p %.2f e_inf %.3e GCI %.1e" % (d["p"], d["e_inf"], d["gci"])) if d.get("p") is not None else ""))
        print("  slopes (displacement):", r["slopes_disp"])
