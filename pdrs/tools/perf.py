"""Cost of the computations: wall time, CPU time, peak memory and iteration counts of each solve that recorded them
(PDRs through meter.py: wall/CPU time, peak resident memory, KINSOL iterations; python through ptc.py:
wall time split into Jacobians, factorizations, solves and residuals, their counts, peak resident memory), with
the number of unknowns (species + T at each interior node), the solver and the grid; plus the linear-solver
benchmark of this version (SuperLU against PARDISO on one 61-point methane Jacobian) and, from their logs, the
wall times of the previous computations (PDRs on the previous grids; the copy with SuperLU).

  python3 perf.py OUT_STEM      -> OUT_STEM.json, OUT_STEM.csv, OUT_STEM.png/.pdf
"""
from paths import RUNS
import sys, json, re, csv
from pathlib import Path
import numpy as np

RUNS = Path(RUNS)
NV = {"z055": 10, "h2dil": 10, "ch4": 37}          # unknowns per node: species + T (ucsd_h2: 9 species)
BENCH = RUNS / "zl_grid" / "bench" / "linear_solver_benchmark.json"


def system_of(path):
    s = str(path)
    for k in ("z055", "h2dil", "ch4"):
        if "/%s" % k in s:
            return k
    return None


def kind_of(name):
    if name.startswith("ll_R"):
        return "a = 0"
    if "fold" in name or name.startswith("chi") or name.startswith("x"):
        return "extinction scan"
    if "const" in name or "tanh" in name:
        return "alignment"
    return "other"


def collect():
    rows = []
    for sj in sorted(RUNS.glob("zl_grid/**/summary.json")):
        s = json.loads(sj.read_text())
        p = s.get("perf") or {}
        if not p:
            if s.get("seconds") and s.get("kinsol_ok") and s.get("nz"):     # a PDRs solve without the meter record
                p = dict(wall_s=s["seconds"], cpu_s=None, peak_rss_MB=None, kinsol_its=None, threads=None)
            else:
                continue
        system = system_of(sj)
        nz, nl = s.get("nz"), s.get("nl")
        solver = "PDRs (KINSOL, band LU)" if "kinsol_its" in p else "python (PTC, PARDISO)"
        r = dict(case=str(sj.parent.relative_to(RUNS)), system=system, kind=kind_of(sj.parent.name if "fold" not in str(sj) else "fold"),
                 nz=nz, nl=nl, unknowns=(nz * nl * NV[system]) if nz and nl and system else None, solver=solver,
                 ok=s.get("kinsol_ok"))
        if "kinsol_its" in p:
            r.update(wall_s=p["wall_s"], cpu_s=p["cpu_s"], peak_MB=p["peak_rss_MB"], iterations=p["kinsol_its"],
                     threads=p.get("threads"))
        else:
            r.update(wall_s=p.get("wall_total_s", p.get("wall_s")), peak_MB=p.get("peak_rss_MB"),
                     iterations=p.get("steps"), jacobians=p.get("jacobians"), jac_s=p.get("jac_s"),
                     factorizations=p.get("factorizations"), factor_s=p.get("factor_s"), solve_s=p.get("solve_s"),
                     rhs_s=p.get("rhs_s"), steady_newton_its=p.get("steady_newton_its"))
        rows.append(r)
        # hydrogen through the copy first (h2_grid.py --via-copy, zref.py): the copy's own record
        cp = (s.get("copy") or (s.get("meta") or {}).get("copy") or {}).get("perf")
        if cp and system in ("z055", "h2dil"):
            rows.append(dict(case=r["case"] + " (python)", system=system, kind=r["kind"], nz=nz, nl=nl,
                             unknowns=r["unknowns"], solver="python (PTC, PARDISO)", ok=s.get("kinsol_ok"),
                             wall_s=cp.get("wall_s"), peak_MB=cp.get("peak_rss_MB"), iterations=cp.get("steps"),
                             jacobians=cp.get("jacobians"), jac_s=cp.get("jac_s"), factorizations=cp.get("factorizations"),
                             factor_s=cp.get("factor_s"), solve_s=cp.get("solve_s"), rhs_s=cp.get("rhs_s"),
                             steady_newton_its=cp.get("steady_newton_its")))
    # previous computations (wall time only): PDRs summaries of zl_nlr_floorL, the copy logs of ch4_fine / ch4_fine121
    early = []
    for sj in sorted((RUNS / "zl_nlr_floorL").glob("*/*/summary.json")):
        s = json.loads(sj.read_text())
        system = system_of(sj)
        if system is None or not s.get("kinsol_ok") or "ch4_" in str(sj) and "/ch4f/" not in str(sj) and "/ch4/" not in str(sj):
            continue
        sec = s.get("seconds")
        if s.get("nz") and s.get("nl") and sec:
            early.append(dict(case=str(sj.parent.relative_to(RUNS)), system=system, nz=s["nz"], nl=s["nl"],
                              unknowns=s["nz"] * s["nl"] * NV[system], wall_s=sec, solver="PDRs, earlier runs"))
    for d in ("ch4_fine", "ch4_fine121"):
        for out in sorted((RUNS / d).glob("ll_R*.out")):
            t = out.read_text()
            mm = re.search(r"n = (\d+) unknowns", t)
            dm = re.findall(r"done: .*?, ([0-9.]+) min", t)
            if mm and dm:
                n = int(mm.group(1))
                early.append(dict(case="%s/%s" % (d, out.stem), system="ch4", unknowns=n, nl=n // (25 * 37), nz=25,
                                  wall_s=float(dm[-1]) * 60, solver="python, SuperLU (previous version)"))
    return rows, early


def figure(rows, early, stem):
    """(a) wall time per solve and (b) peak memory against the number of unknowns, by solver (marker) and system
    (color); (c) where the copy's time goes on the three methane grids (a = 0 cases)"""
    import figstyle as S
    import matplotlib.pyplot as plt
    from matplotlib.ticker import NullFormatter, LogLocator
    from matplotlib.lines import Line2D
    cols = {"z055": S.BLUE, "h2dil": S.RED, "ch4": S.TEAL}
    names = {"z055": r"H$_2$/N$_2$ 50/50", "h2dil": r"H$_2$/N$_2$ 3/97", "ch4": r"CH$_4$/air"}
    mk = {"PDRs (KINSOL, band LU)": "o", "python (PTC, PARDISO)": "s", "PDRs, earlier runs": "o",
          "python, SuperLU (previous version)": "s"}
    fig, axs = plt.subplots(1, 3, figsize=(S.TEXTWIDTH, 3.0), layout="constrained")
    a0, a1, a2 = axs
    for r in early + rows:
        if not r.get("unknowns") or not r.get("wall_s"):
            continue
        old = "earlier" in r["solver"] or "previous" in r["solver"]
        kw = dict(color=S.GRAY if old else cols[r["system"]], ms=2.6, mew=0.6, ls="",
                  mfc="white" if old else cols[r["system"]], alpha=1.0 if old else 0.75)
        a0.loglog(r["unknowns"], r["wall_s"] / 60.0, mk[r["solver"]], **kw)
        # PDRs solves that stop before the Jacobian (0 KINSOL iterations) do not show its memory
        if r.get("peak_MB") and not (r["solver"].startswith("PDRs") and r.get("iterations") == 0):
            a1.loglog(r["unknowns"], r["peak_MB"] / 1024.0, mk[r["solver"]], **kw)
    from matplotlib.ticker import FixedLocator, FixedFormatter
    for a in (a0, a1):
        a.set_xlim(2e4, 3e5)
        a.xaxis.set_major_locator(FixedLocator([3e4, 1e5, 3e5]))
        a.xaxis.set_major_formatter(FixedFormatter([r"$3\times10^4$", r"$10^5$", r"$3\times10^5$"]))
        a.xaxis.set_minor_formatter(NullFormatter())
        a.set_xlabel(r"Unknowns " + S.U_1)
    a1.yaxis.set_major_locator(FixedLocator([0.3, 0.5, 1, 2, 3]))
    a1.yaxis.set_major_formatter(FixedFormatter(["0.3", "0.5", "1", "2", "3"]))
    a1.yaxis.set_minor_formatter(NullFormatter())
    a0.set_ylabel(r"Wall time per solve [min]")
    a1.set_ylabel(r"Peak memory [GB]")
    groups = {}
    for r in rows:
        if r["solver"].startswith("python") and r["system"] == "ch4" and r["nz"] == 25 and r["kind"] == "a = 0" \
                and r.get("jac_s") is not None:
            groups.setdefault(r["nl"], []).append(r)
    ks = sorted(groups)
    parts = [("jac_s", "Jacobian"), ("factor_s", "factorization"), ("rhs_s", "residuals"), ("solve_s", "solves")]
    pc = [S.BLUE, S.ORANGE, S.TEAL, S.VIOLET]
    bottom = np.zeros(len(ks))
    for (key, lab), c in zip(parts, pc):
        v = np.array([np.mean([g[key] or 0.0 for g in groups[k]]) / 60.0 for k in ks])
        a2.bar([str(k) for k in ks], v, bottom=bottom, label=lab, width=0.6, color=c, edgecolor="white", lw=0.5)
        bottom += v
    other = np.array([np.mean([(g["wall_s"] or 0) / 60.0 for g in groups[k]]) for k in ks]) - bottom
    a2.bar([str(k) for k in ks], np.maximum(other, 0), bottom=bottom, label="other", width=0.6, color="0.8",
           edgecolor="white", lw=0.5)
    a2.set_xlabel(r"$N_\Lambda$, CH$_4$ ($N_Z=25$, \texttt{Python})")
    a2.set_ylabel(r"Mean wall time, $\mathcal{R}$ sweep [min]")
    a2.legend(fontsize=6.5, loc="upper left")
    h = [Line2D([], [], marker="o", ls="", color="k", mfc="k", ms=3, label=r"\texttt{PDRs} (KINSOL)"),
         Line2D([], [], marker="s", ls="", color="k", mfc="k", ms=3, label=r"\texttt{Python} (PARDISO)"),
         Line2D([], [], marker="o", ls="", color=S.GRAY, mfc="white", mec=S.GRAY, mew=0.8, ms=3.5,
                label=r"preliminary solutions (\texttt{PDRs}; \texttt{Python} with SuperLU)")]
    h += [Line2D([], [], marker="s", ls="", color=c, mfc=c, ms=3, label=names[k]) for k, c in cols.items()]
    S.bottom_legend(fig, handles=h, ncol=3, fontsize=7)
    S.panel_title(a0, "a", "Time")
    S.panel_title(a1, "b", "Memory")
    S.panel_title(a2, "c", r"\texttt{Python}, CH$_4$")
    S.save(fig, stem)


if __name__ == "__main__":
    stem = sys.argv[1]
    rows, early = collect()
    bench = json.loads(BENCH.read_text()) if BENCH.exists() else None
    Path(stem + ".json").write_text(json.dumps(dict(runs=rows, earlier=early, linear_solver_benchmark=bench), indent=1))
    keys = sorted({k for r in rows + early for k in r})
    with open(stem + ".csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows + early:
            w.writerow(r)
    figure(rows, early, stem)
    print("%d runs with metrics, %d earlier runs" % (len(rows), len(early)))
