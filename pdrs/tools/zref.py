"""Z-refinement check of the P1 window: the a = 0 cases on a Z grid with each interval halved (hydrogen 41 -> 83
interior points, methane 25 -> 51), on the base Lambda grid of each system (91 points for hydrogen, 61 for methane),
against the same cases on the original Z grid.  Each refined grid has its own family of 1-D manifold solutions
(nlr_h2z055_Z83, nlr_h2dil_Z83, nlr_ch4n_Z51: build.py of the original family with the refined Z grid), its own
progress-variable values at the chi_ZZ of the computations (members_at.py; methane: flamelet1d.py of the copy) and its own reference (floor_start.py, with the original
options: chi cut 100 1/s for the diluted hydrogen, CO2+CO+H2O+H2 for methane).

  python3 zref.py prep SYSTEM                 lambda_m, lambda_u and the cold start on the refined grid
  python3 zref.py run SYSTEM R [R ...]        hydrogen: PDRs (as h2_grid.py); methane: python (as ch4_grid.py)

Computations: runs/zl_grid/SYSTEM/Z<NZ>_L<NL>/<case>.
"""
from paths import RUNS
import sys, json, glob, subprocess, time
from pathlib import Path
import numpy as np
import zl_tools as T
import gridfam as G
import systems as SY

RUNS = Path(RUNS)
CFG = {"z055": dict(fam="nlr_h2z055_Z83", nz=83, nl=91, chi=426.0, ref="H2O:1", cut=0.0),
       "h2dil": dict(fam="nlr_h2dil_Z83", nz=83, nl=91, chi=500.0, ref="H2O:1", cut=100.0),
       "ch4": dict(fam="nlr_ch4n_Z51", nz=51, nl=61, chi=22.1, ref="CO2:1,CO:1,H2O:1,H2:1", cut=0.0)}


def gdir(system):
    c = CFG[system]
    return RUNS / "zl_grid" / system / ("Z%d_L%d" % (c["nz"], c["nl"]))


def prep(system):
    c = CFG[system]
    fam = RUNS / c["fam"]
    d = gdir(system)
    (d / "profiles").mkdir(parents=True, exist_ok=True)
    cold = d / "profiles" / "cold.prof"
    if not cold.exists():
        cmd = [sys.executable, str(RUNS / "floor_start.py"), str(fam), str(cold), "--grid", G.spec(system, c["nl"]),
               "--ref", c["ref"]]
        if c["cut"] > 0:
            cmd += ["--chi-cut", str(c["cut"])]
        print(subprocess.run(cmd, capture_output=True, text=True).stdout.strip().splitlines()[-1])
    if system == "ch4":
        out = d / "flamelet1d.json"
        if not out.exists():
            fj = json.loads((fam / "family.json").read_text())
            up = max((m for m in fj["members"] if m["branch"] == "upper"), key=lambda m: m["chi"])
            f = up["file"]
            f = RUNS / f[f.find("/runs/") + 6:]
            r = subprocess.run([sys.executable, str(RUNS / "flamelet1d.py"), str(cold), str(f), str(out), "--mech",
                                T.YAML["gri30n"], "--chi0", "%.10g" % up["chi"], "--lam", "0.70:0.95:0.0025", "--chi",
                                "22.1"], capture_output=True, text=True)
            print(r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-2000:])
    else:
        r = subprocess.run([sys.executable, str(RUNS / "members_at.py"), str(fam), "%g" % c["chi"]], capture_output=True,
                           text=True)
        print(r.stdout.strip() or r.stderr[-2000:])
    return cold


def labels(system):
    """(lambda_m, lambda_u) at the chi_ZZ of the computations on the refined Z grid"""
    c = CFG[system]
    if system == "ch4":
        lab = json.loads((gdir(system) / "flamelet1d.json").read_text())["labels"]["22.1"]
        return lab["middle"], lab["upper"]
    fam = RUNS / c["fam"]
    rows = json.loads((fam / "members_at.json").read_text()) if (fam / "members_at.json").exists() else []
    rows += json.loads((fam / "family.json").read_text())["members"]
    pick = lambda b: next(r["lam"] for r in rows if r["branch"] == b and abs(r["chi"] - c["chi"]) < 1e-9)
    return pick("middle"), pick("upper")


def run(system, R):
    c = CFG[system]
    name = "ll_R%g" % R
    d = gdir(system)
    cold = d / "profiles" / "cold.prof"
    start = d / "profiles" / (name + "_start.prof")
    if system == "ch4":
        src = G.gdir("ch4", 61) / name / "out" / (name + ".Y")
    else:
        sd = RUNS / "zl_nlr_floorL" / system / name
        if not (sd / "summary.json").exists() or not json.loads((sd / "summary.json").read_text()).get("kinsol_ok"):
            sd = G.gdir(system, 91) / name               # R = 0 (and z055 R = 0.03): the computations of this version
        src = sorted((sd / "out").glob("*.Y"))[-1]
    if not start.exists():
        r = subprocess.run([sys.executable, str(RUNS / "regrid2d_start.py"), str(src), str(cold), str(start), "--ref",
                            c["ref"]], capture_output=True, text=True)
        print(r.stdout.strip() or r.stderr[-2000:])
    if system == "ch4":
        import ch4_grid as C
        case = d / name
        if (case / "summary.json").exists():
            return
        pre = d / "ptc" / name
        ok, perf = C.run_ptc(start, pre, c["chi"], R * c["chi"], minutes=150.0)
        if not ok:
            print("%s Z%d %s: not converged" % (system, c["nz"], name))
            return
        s = C.write_case(case, start, np.load(str(pre) + "_u.npy"), c["chi"], R * c["chi"], 0.0, "constant", perf)
        lo, hi, ms = C.window(case)
        s.update(window_at_zst=[lo, hi], mstar=ms)
        (case / "summary.json").write_text(json.dumps(s, indent=1))
        print("%s Z%d %s: window [%s, %s], %.1f min, peak %s MB" % (system, c["nz"], name, lo, hi,
                                                                    perf["wall_total_s"] / 60, perf.get("peak_rss_MB")))
    else:
        Y = SY.SYSTEMS[system]
        s0 = json.loads((sd / "summary.json").read_text())
        case = d / name
        if (case / "summary.json").exists() and json.loads((case / "summary.json").read_text()).get("kinsol_ok"):
            return
        t0 = time.time()
        # python first (ptc.py), then PDRs, as h2_grid.py --via-copy
        import os
        pre = d / "ptc" / name
        pre.parent.mkdir(parents=True, exist_ok=True)
        chill = R * s0["chizz"]
        cmd = [sys.executable, "-u", str(RUNS / "ptc.py"), str(start), str(pre), "--mech", T.YAML[Y["mech"]],
               "--fuel", ",".join("%s:%g" % tuple(f) for f in Y["fuel"]), "--chizz", "%.10g" % s0["chizz"],
               "--chill", "%.10g" % chill, "--ref", "H2O", "--keep-bcs", "--floor", "1e-12", "--dt0", "1e-6",
               "--minutes", "120", "--target", "1e-8"]
        with open(str(pre) + ".out", "w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=dict(os.environ, MKL_NUM_THREADS="1"))
        copy_state = json.loads(Path(str(pre) + "_state.json").read_text())
        alt = d / "ptc" / "ll_R0.3.prof"
        if R == 0 and not copy_state.get("fnorm", 1.0) < 1e-6 and alt.exists():
            # R = 0 from the regridded R = 0 solution stopped: continuation from R = 0.3 on this grid instead
            print("%s Z%d ll_R0: the copy stopped at %.3g from the regridded start; from R = 0.3 on this grid"
                  % (system, c["nz"], copy_state.get("fnorm", float("nan"))), flush=True)
            cmd[3] = str(alt)
            with open(str(pre) + ".out", "a") as fh:
                subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=dict(os.environ, MKL_NUM_THREADS="1"))
            copy_state = json.loads(Path(str(pre) + "_state.json").read_text())
            copy_state["from"] = str(alt.relative_to(RUNS))
        start = Path(str(pre) + ".prof")
        s = T.run_case(case, str(start), chizz=s0["chizz"], chill=chill, mech=Y["mech"],
                       fuel=[tuple(f) for f in Y["fuel"]], fuel_species=Y["fuel"][0][0], transient=False, enforce=False,
                       reset_ref=False, attempts=4, rtol=1e-4, atol=1e-9, timeout=7200, maxit=40, ttrans=7e-4,
                       meta=dict(regridded_from=str(sd.relative_to(RUNS)), copy=dict(perf=copy_state.get("perf"),
                                                                                       fnorm=copy_state.get("fnorm"))))
        msg = "%s Z%d %s: kinsol_ok=%s %.0f s" % (system, c["nz"], name, s["kinsol_ok"], time.time() - t0)
        if s["kinsol_ok"]:
            import zl_analysis as A
            import analyze_nlr as N
            f = A.load(case)
            lo, hi, _ = N.main_window(f, Y["zst"], *Y["guess"])
            s["window_at_zst"] = [lo, hi]
            (case / "summary.json").write_text(json.dumps(s, indent=1))
            msg += " window [%s, %s]" % (lo, hi)
        print(msg, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "prep":
        prep(a[1])
    elif a[0] == "run":
        for R in a[2:]:
            run(a[1], float(R))
    elif a[0] == "labels":
        print(labels(a[1]))
