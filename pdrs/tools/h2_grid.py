"""Hydrogen maniZL computations (PDRs) on the nested Lambda grids of gridfam.py (91 -> 183 -> 367 interior points, 41 in Z).

  python3 h2_grid.py SYSTEM N CASE [CASE ...]     each case from the same case on the next coarser grid, regridded
                                                  (N = 183: from runs/zl_nlr_floorL/SYSTEM/, the previous computations)
  python3 h2_grid.py SYSTEM N ll_R0.03 --from ll_R0.1   continuation in R on the same grid (start: that solution)

Cases: ll_R<R> (a = 0) and R<R>_const_p05/m05, R<R>_tanh_p1/m1 (alignment), with chi_ZZ, chi_LL, the cross term
and its model taken from the case on the coarser grid (or, for --from, chi_LL = R chi_ZZ).  PDRs settings as rebase.py (KINSOL
from the start, PDRs' transient as fallback; boundary rows not re-enforced).  Each case's summary.json carries the
run's cost ("perf": wall and CPU time, peak memory, KINSOL iterations) and, for a = 0, the window at Zst.
"""
from paths import RUNS
import sys, json, time
from pathlib import Path
import zl_tools as T
import gridfam as G
import systems as SY

RUNS = Path(RUNS)
NESTED = [91, 183, 367]


def src_dir(system, n, name):
    k = NESTED.index(n)
    if NESTED[k - 1] == 91:
        d = RUNS / "zl_nlr_floorL" / system / name
        ok = (d / "summary.json").exists() and json.loads((d / "summary.json").read_text()).get("kinsol_ok")
        return d if ok else G.gdir(system, 91) / name            # R = 0, z055 R = 0.03: the 91-point computations of this version
    return G.gdir(system, NESTED[k - 1]) / name


def window_check(system, d):
    import zl_analysis as A
    import analyze_nlr as N
    f = A.load(d)
    lo, hi, _ = N.main_window(f, SY.SYSTEMS[system]["zst"], *SY.SYSTEMS[system]["guess"])
    return lo, hi


def run(system, n, name, from_case=None):
    Y = SY.SYSTEMS[system]
    d = G.gdir(system, n) / name
    if (d / "summary.json").exists() and json.loads((d / "summary.json").read_text()).get("kinsol_ok"):
        print("skip %s/L%d/%s (done)" % (system, n, name), flush=True)
        return
    if from_case:
        sd = G.gdir(system, n) / from_case if n != 91 else RUNS / "zl_nlr_floorL" / system / from_case
        s0 = json.loads((sd / "summary.json").read_text())
        R = float(name.split("_R")[1])
        chizz, chill, cross, model, width = s0["chizz"], R * s0["chizz"], 0.0, "constant", None
        start = s0["file"]
        meta = dict(continued_from=str(sd.relative_to(RUNS)))
    else:
        sd = src_dir(system, n, name)
        s0 = json.loads((sd / "summary.json").read_text())
        assert s0.get("kinsol_ok"), "source not converged: %s" % sd
        chizz, chill, cross, model, width = s0["chizz"], s0["chill"], s0.get("cross", 0.0), s0.get("model", "constant"), s0.get("width")
        start = G.gdir(system, n) / "profiles" / (name + "_start.prof")
        if not start.exists():
            start.parent.mkdir(parents=True, exist_ok=True)
            G.regrid(system, n, s0["file"] if Path(s0["file"]).exists() else sorted((sd / "out").glob("*.Y"))[-1], start)
        meta = dict(regridded_from=str(sd.relative_to(RUNS)))
    t0 = time.time()
    if VIA_COPY:
        # python of the residual (ptc.py) brings the start to its steady solution first, and PDRs converges
        # it from there, as for methane: KINSOL alone crawls from a regridded start at small R (the upwind switches)
        import subprocess, os
        pre = G.gdir(system, n) / "ptc" / name
        pre.parent.mkdir(parents=True, exist_ok=True)
        cmd = [sys.executable, "-u", str(RUNS / "ptc.py"), str(start), str(pre), "--mech", T.YAML[Y["mech"]],
               "--fuel", ",".join("%s:%g" % tuple(f) for f in Y["fuel"]), "--chizz", "%.10g" % chizz,
               "--chill", "%.10g" % chill, "--cross", "%.10g" % cross, "--model", model, "--ref", "H2O", "--keep-bcs",
               "--floor", "1e-12", "--dt0", "1e-6", "--minutes", "90", "--target", "1e-8"]
        if width is not None:
            raise ValueError("ptc.py has no alignment width option")
        env = dict(os.environ, MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        with open(str(pre) + ".out", "w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
        st = json.loads(Path(str(pre) + "_state.json").read_text())
        meta["copy"] = dict(perf=st.get("perf"), fnorm=st.get("fnorm"),
                            converged="steady Newton converged" in Path(str(pre) + ".out").read_text()
                            or "converged in pseudo-time" in Path(str(pre) + ".out").read_text())
        start = Path(str(pre) + ".prof")
    s = T.run_case(d, str(start), chizz=chizz, chill=chill, cross=cross, model=model, width=width, mech=Y["mech"],
                   fuel=[tuple(f) for f in Y["fuel"]], fuel_species=Y["fuel"][0][0], transient=False, enforce=False,
                   reset_ref=False, attempts=4, rtol=1e-4, atol=1e-9, timeout=5400, maxit=40, ttrans=7e-4, meta=meta)
    msg = "%s/L%d/%s: kinsol_ok=%s %.0f s" % (system, n, name, s["kinsol_ok"], time.time() - t0)
    if s["kinsol_ok"] and not cross:
        lo, hi = window_check(system, d)
        s["window_at_zst"] = [lo, hi]
        (d / "summary.json").write_text(json.dumps(s, indent=1))
        msg += " window [%s, %s]" % (lo, hi)
    p = s.get("perf", {})
    msg += " (KINSOL its %s, peak %s MB)" % (p.get("kinsol_its"), p.get("peak_rss_MB"))
    print(msg, flush=True)


VIA_COPY = False

if __name__ == "__main__":
    a = sys.argv[1:]
    if "--via-copy" in a:
        VIA_COPY = True
        a.remove("--via-copy")
    frm = a[a.index("--from") + 1] if "--from" in a else None
    if frm:
        a = a[:a.index("--from")] + a[a.index("--from") + 2:]
    system, n = a[0], int(a[1])
    for name in a[2:]:
        try:
            run(system, n, name, from_case=frm)
        except Exception as e:                  # e.g. the source case did not converge: go on with the others
            print("%s/L%d/%s: not run (%s)" % (system, n, name, str(e).splitlines()[0][:200]), flush=True)
