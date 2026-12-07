"""End of the two-dimensional burning branch on the finer grids, and its R -> 0 limit.

Methane: the extinction scans with python on the nested Lambda grids (ch4_grid.py fold; 61, 123, ...
points), each against the copy's own one-dimensional extinction limit chi_E = 26.692 1/s on the same Z grid
(flamelet1d.py; PDRs: 26.684); the window edges along each scan against the progress-variable values of the 1-D manifold
solutions of the copy at the same chi_ZZ (the S-curve inverted on each branch).  Hydrogen: the scans on 183 points
(fold_scan.py --root) against those of the previous 91-point computations.  The 25 x 25 PDRs methane scans of the previous version are listed with them.

  python3 fold_grid.py OUT_STEM          -> OUT_STEM.json and a figure
"""
from paths import RUNS
import sys, json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
import systems as SY
import gridfam as G

RUNS = Path(RUNS)


def copy_scurve():
    d = json.loads((RUNS / "zl_grid" / "ch4_flamelet1d_L61Z25.json").read_text())
    lam = np.array([r["lam"] for r in d["curve"]])
    chi = np.array([r["chi"] for r in d["curve"]])
    return d["chi_E"], d["lam_fold"], lam, chi


def copy_labels(chi):
    chiE, lf, lam, c = copy_scurve()
    out = {}
    for name, sel in (("middle", lam < lf), ("upper", lam > lf)):
        lv, cv = lam[sel], c[sel]
        o = np.argsort(cv)
        out[name] = float(PchipInterpolator(cv[o], lv[o])(chi)) if cv.min() <= chi <= cv.max() else None
    return out


def _margin(m, L, band=(0.70, 0.95)):
    sel = (L >= band[0]) & (L <= band[1])
    k = int(np.argmax(np.where(sel, m, -np.inf)))
    ms = float(m[k])
    if 0 < k < len(L) - 1:
        c = np.polyfit(L[k - 1:k + 2] - L[k], m[k - 1:k + 2], 2)
        if c[0] < 0:
            ms = float(c[2] - c[1] ** 2 / (4 * c[0]))
    return ms


def column_margins(case, zmin=0.025, zmax=0.09):
    """burning margin of each Z column between zmin and zmax (the largest mdot_L/rho in the band)"""
    import zl_analysis as A
    f = A.load(case)
    return {"%.5f" % f["Z"][j]: _margin(f["mdot"][:, j], f["L"]) for j in range(1, len(f["Z"]) - 1)
            if zmin <= f["Z"][j] <= zmax}


def column_ends(rows):
    """chi_ext of each column: where its margin crosses zero between consecutive solves (ordered in chi)"""
    rows = sorted([r for r in rows if r.get("columns")], key=lambda r: r["chi"])
    out = {}
    if not rows:
        return out
    for z in rows[0]["columns"]:
        for a, b in zip(rows, rows[1:]):
            ma, mb = a["columns"].get(z), b["columns"].get(z)
            if ma is not None and mb is not None and ma > 0 >= mb:
                out[z] = a["chi"] + (b["chi"] - a["chi"]) * ma / (ma - mb)
                break
    return out


def ch4_scans():
    chiE_copy = copy_scurve()[0]
    out = {}
    dirs = [(gd, gd.name, int(gd.name[1:])) for gd in sorted((RUNS / "zl_grid" / "ch4").glob("L*"))]
    # the R = 0 scan on 61 points was run in its own directory (R0_L61), the Z-refined grid in Z51_L61
    for gd in sorted((RUNS / "zl_grid" / "ch4").glob("R*_L61")):       # R = 0, 0.01, 0.003 in their own dirs
        dirs.append((gd, "L61", 61))
    if (RUNS / "zl_grid" / "ch4" / "Z51_L61").exists():
        dirs.append((RUNS / "zl_grid" / "ch4" / "Z51_L61", "Z51_L61", 61))
    z51 = RUNS / "zl_grid" / "ch4" / "Z51_L61" / "flamelet1d.json"
    chiE_z51 = json.loads(z51.read_text())["chi_E"] if z51.exists() else None
    for gd, key, n in dirs:
        for sd in sorted((gd / "fold").glob("R*")):
            R = float(sd.name[1:])
            scan = json.loads((sd / "scan.json").read_text()) if (sd / "scan.json").exists() else []
            res = json.loads((sd / "result.json").read_text()) if (sd / "result.json").exists() else None
            rows = []
            base = gd / ("fold_R%g" % R) / "base"
            if (base / "summary.json").exists():
                b = json.loads((base / "summary.json").read_text())
                rows.append(dict(x=b["chizz"] / 26.6836, chi=b["chizz"], ok=True, base=True,
                                 columns=column_margins(base)))
            for r in scan:
                # progress-variable values of the 25-point 1-D manifold solutions of the copy; none for the 51-point Z grid (its
                # S-curve was not tabulated)
                lab = copy_labels(r["chi"]) if not key.startswith("Z51") else dict(middle=None, upper=None)
                cd = gd / ("fold_R%g" % R) / ("x%.4f" % r["x"])
                rows.append(dict(x=r["x"], chi=r["chi"], ok=r["ok"], mstar=r.get("mstar"), lower=r.get("lower"),
                                 upper=r.get("upper"), label_lower=lab["middle"], label_upper=lab["upper"],
                                 wall_s=(r.get("perf") or {}).get("wall_total_s"),
                                 columns=column_margins(cd) if r["ok"] and (cd / "summary.json").exists() else None))
            e = dict(n=n, R=R, grid=key, rows=rows, column_chi_ext=column_ends(rows), dir=str(gd.relative_to(RUNS)))
            ce = chiE_z51 if key.startswith("Z51") else chiE_copy
            if res:
                # chi_ext against the copy's own 1-D limit on the same Z grid (the scan's x is chi/26.6836, the PDRs
                # chi_E on 25 Z points)
                e.update(chi_ext=res["chi_ext"], over_chiE_pdrs=res["chi_ext"] / 26.6836,
                         over_chiE_copy=(res["chi_ext"] / ce) if ce else None,
                         bracket=[res["lo"] * 26.6836, res["hi"] * 26.6836])
            out["%s_R%g" % (key, R)] = e
    return out


def h2_scans():
    out = {}
    for system in ("z055", "h2dil"):
        chiq = SY.SYSTEMS[system]["chi_q"]
        roots = {"91": SY.fold_root(system, "floor") / "scan"}
        for gd in sorted((RUNS / "zl_grid" / system).glob("L*")):
            if (gd / "fold" / "scan").exists():
                roots[gd.name[1:]] = gd / "fold" / "scan"
        for n, root in roots.items():
            for sd in sorted(root.glob("R*")):
                lines = [json.loads(l) for l in (sd / "scan.jsonl").read_text().splitlines() if l.strip()] \
                    if (sd / "scan.jsonl").exists() else []
                res = [l for l in lines if l.get("result") == "extinction"]
                solves = [l for l in lines if "chi" in l and "result" not in l and not l.get("start")]
                e = dict(system=system, n=int(n), R=float(sd.name[1:]), solves=len(solves))
                if res:
                    r = res[-1]
                    # chi_ext where m* = 0 between the bracketing solves (linear), as section 3b
                    lo = [l for l in lines if l.get("chi") == r["chi_ext_lo"] and l.get("ok") and l.get("mstar") is not None]
                    hi = [l for l in lines if l.get("chi") == r["chi_ext_hi"] and l.get("ok") and l.get("mstar") is not None]
                    if lo and hi:
                        a, b = lo[-1], hi[-1]
                        xe = a["chi"] + (b["chi"] - a["chi"]) * a["mstar"] / (a["mstar"] - b["mstar"])
                    else:
                        xe = r["chi_ext"]
                    e.update(chi_ext=xe, over_chiE=xe / chiq, bracket=[r["chi_ext_lo"], r["chi_ext_hi"]])
                out["%s_L%s_R%g" % (system, n, e["R"])] = e
    return out


def write_jsonl(scans, chiE=26.6836):
    """the copy's methane scans (R > 0) also in the format of fold_scan.py, under zl_grid/ch4/L<N>/fold/scan/R<R>/,
    so that fig_fold_scan.py draws them (system ch4c, ref g<N>)"""
    for k, v in scans.items():
        if v["grid"] not in ("L61", "L123", "L247") or v["R"] == 0 or "chi_ext" not in v:
            continue
        root = RUNS / "zl_grid" / "ch4" / v["grid"] / "fold" / "scan" / ("R%g" % v["R"])
        root.mkdir(parents=True, exist_ok=True)
        lines = []
        for r in sorted(v["rows"], key=lambda r: r["chi"]):
            case = RUNS / v["dir"] / ("fold_R%g" % v["R"]) / ("base" if r.get("base") else "x%.4f" % r["x"])
            ms = r.get("mstar")
            if r.get("base"):
                import ch4_grid as C
                ms = C.window(case)[2]
            lines.append(dict(chi=r["chi"], chi_over_chiq=r["chi"] / chiE, mstar=ms, ok=r["ok"],
                              burning=bool(r["ok"] and ms is not None and ms > 0), case=str(case), start=bool(r.get("base"))))
        lo, hi = v["bracket"]
        lines.append(dict(result="extinction", chi_ext_lo=lo, chi_ext_hi=hi, chi_ext=v["chi_ext"],
                          chi_ext_over_chiq=v["chi_ext"] / chiE, failed=[]))
        (root / "scan.jsonl").write_text("\n".join(json.dumps(l) for l in lines) + "\n")


def main(stem):
    res = dict(ch4=ch4_scans(), hydrogen=h2_scans(), chi_E_copy=copy_scurve()[0], chi_E_pdrs=26.6836)
    z51 = RUNS / "zl_grid" / "ch4" / "Z51_L61" / "flamelet1d.json"
    if z51.exists():
        res["chi_E_Z51"] = json.loads(z51.read_text())["chi_E"]
    # the previous version's PDRs scans on 25 x 25 points (its results/fold_scan.json, "ch4"), against PDRs' chi_E
    res["ch4_25x25_pdrs"] = dict(R=[0.3, 1.0, 3.0], over_chiE=[1.0057245101434586, 1.0006010370252698, 0.9915955944369153])
    Path(stem + ".json").write_text(json.dumps(res, indent=1))
    write_jsonl(res["ch4"], res["chi_E_copy"])
    for k, v in sorted(res["ch4"].items()):
        print("ch4 %-14s chi_ext/chi_E (copy) %s" % (k, ("%.5f" % v["over_chiE_copy"]) if v.get("over_chiE_copy") else "-"))
    for k, v in sorted(res["hydrogen"].items()):
        print("%-18s chi_ext/chi_E %s (%d solves)" % (k, ("%.5f" % v["over_chiE"]) if "over_chiE" in v else "-", v["solves"]))


if __name__ == "__main__":
    main(sys.argv[1])
