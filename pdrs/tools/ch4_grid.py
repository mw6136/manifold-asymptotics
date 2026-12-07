"""Methane maniZL computations on the nested Lambda grids (gridfam.py: 61, 123, 247 interior points, 25 in Z) with the
python of the residual (zlres.py, ptc.py with PARDISO), written as PDRs-like case directories so that the
analysis of the PDRs computations reads them unchanged.

  python3 ch4_grid.py sweep N R [R ...]          a = 0 cases at chi_ZZ = 22.1 1/s: each from the same case on the
                                                 next coarser grid of the family, regridded (N = 123: from the
                                                 61-point copy solutions of ch4_fine/)
  python3 ch4_grid.py align N [R ...]            alignment cases (constant a = +-0.5, tanh s = +-1; default R = 1 10)
                                                 from the a = 0 solution at the same R and grid
  python3 ch4_grid.py fold N R [--steps s1 s2 ..] end of the burning branch at fixed R: continuation in chi_ZZ
                                                 (multiples of chi_E) from the a = 0 solution until the burning
                                                 margin at Zst turns negative, then bisection down to --tol (0.2% of
                                                 chi_E); chi_ext where the margin is zero, interpolated linearly
  python3 ch4_grid.py window CASE_DIR            window at Zst of a case directory

Case directories: runs/zl_grid/ch4/L<N>/<case>/ with summary.json (solver "python copy", the ptc.py perf record)
and out/<case>.Y (the state with mdot_L/rho and the density from the copy).  N = 61 uses the copy solutions of
ch4_fine/ (ll_R*_u.npy) for the a = 0 cases.
"""
from paths import RUNS
import sys, json, time, subprocess, os, shutil
from pathlib import Path
import numpy as np
import zlres
import zl_tools as T
import gridfam as G

RUNS = Path(RUNS)
ROOT = RUNS / "zl_grid" / "ch4"
MECH = T.YAML["gri30n"]
CHI = 22.1
CHI_E = 26.6836
NESTED = [61, 123, 247]
ALIGN = [("const_p05", 0.5, "constant"), ("const_m05", -0.5, "constant"), ("tanh_p1", 1.0, "tanh"),
         ("tanh_m1", -1.0, "tanh")]
BAND = (0.70, 0.95)            # burning margin: largest mdot_L/rho on the Zst column in this band (fold_scan.margin)


GDIR = None            # --gdir NAME: the computations of another grid of zl_grid/ch4 (e.g. Z51_L61, zref.py), as grid n


def gdir(n):
    return ROOT / GDIR if GDIR else ROOT / ("L%d" % n)


def write_case(case, start, u, chizz, chill, cross, model, perf, extra=None):
    """PDRs-like case directory of a copy state: summary.json and out/<name>.Y"""
    P = zlres.Problem(str(start), MECH, [("CH4", 1.0)], chizz, chill, cross=cross, model=model, floor=1e-6)
    P.rhs(u)
    Y, Tf = P.full(u)
    m = np.zeros_like(Tf)
    m[1:-1, 1:-1] = P.last_mdot
    mm = 1.0 / (Y / P.W[:, None, None]).sum(0)
    rho = P.P * mm / (zlres.R_PDRS * Tf)
    case = Path(case)
    (case / "out").mkdir(parents=True, exist_ok=True)
    name = case.name
    W = 20
    hdr = "".join("%20s" % h for h in ["Z", "L", "Chi_ZZ[1/s]", "Chi_ZL[1/s]", "Chi_LL[1/s]", "T[K]"]
                  + ["Y-" + s for s in P.species] + ["diffusivity", "viscosity", "density", "mdotL/rho[1/s]"])
    rows = [hdr]
    for q in range(len(P.L)):
        for p in range(len(P.Z)):
            vals = [P.Z[p], P.L[q], P.chizz[q, p], P.chizl[q, p], P.chill[q, p], Tf[q, p]] + \
                   [max(Y[i, q, p], 1e-99) for i in range(P.ns)] + [0.0, 0.0, rho[q, p], m[q, p]]
            rows.append("".join("%20.12E" % v for v in vals))
        rows.append("")
    f = case / "out" / (name + ".Y")
    f.write_text("\n".join(rows) + "\n")
    s = dict(case=str(case.relative_to(RUNS)), start=str(start), chizz=chizz, chill=chill, cross=cross, model=model,
             width=None, mech="gri30n", fuel=[["CH4", 1.0]], code=0, file=str(f.resolve()), nz=int(P.NZ),
             nl=int(P.NL), kinsol_ok=True, solver="python copy (zlres.py, ptc.py)", perf=perf)
    if extra:
        s.update(extra)
    (case / "summary.json").write_text(json.dumps(s, indent=1))
    return s


def run_ptc(start, prefix, chizz, chill, cross=0.0, model="constant", resume=None, minutes=90.0):
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-u", str(RUNS / "ptc.py"), str(start), str(prefix), "--mech", MECH, "--fuel", "CH4:1",
           "--chizz", "%.10g" % chizz, "--chill", "%.10g" % chill, "--cross", "%.10g" % cross, "--model", model,
           "--dt0", "1e-6", "--minutes", "%.1f" % minutes, "--target", "1e-8"]
    if resume:
        cmd += ["--resume", str(resume)]
    env = dict(os.environ)
    env.setdefault("MKL_NUM_THREADS", "1")
    env.setdefault("OMP_NUM_THREADS", "1")
    t0 = time.time()
    with open(str(prefix) + ".out", "w") as fh:
        subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
    log = Path(str(prefix) + ".out").read_text()
    ok = "steady Newton converged" in log or "converged in pseudo-time" in log
    st = json.loads(Path(str(prefix) + "_state.json").read_text()) if Path(str(prefix) + "_state.json").exists() else {}
    perf = st.get("perf", {})
    perf["wall_total_s"] = round(time.time() - t0, 1)
    perf["fnorm"] = st.get("fnorm")
    return ok, perf


def window(case):
    """(lower, upper) edge of the window at Zst (analyze_nlr.main_window) and the burning margin m*"""
    import zl_analysis as A
    import analyze_nlr as N
    import systems as SY
    f = A.load(case)
    lo, hi, _ = N.main_window(f, SY.SYSTEMS["ch4"]["zst"], *SY.SYSTEMS["ch4"]["guess"])
    m = A.column(f["mdot"], f["Z"], A.zst(f))
    L = f["L"]
    band = (L >= BAND[0]) & (L <= BAND[1])
    k = int(np.argmax(np.where(band, m, -np.inf)))
    mstar = float(m[k])
    if 0 < k < len(L) - 1:
        c = np.polyfit(L[k - 1:k + 2] - L[k], m[k - 1:k + 2], 2)
        if c[0] < 0:
            mstar = float(c[2] - c[1] ** 2 / (4 * c[0]))
    return lo, hi, mstar


def solve_case(n, name, chizz, chill, cross, model, start, resume=None, minutes=90.0, extra=None):
    """ptc.py from start (a profile on grid n; resume: a u.npy of the same grid), then the case directory"""
    case = gdir(n) / name
    if (case / "summary.json").exists():
        return json.loads((case / "summary.json").read_text())
    pre = gdir(n) / "ptc" / name
    ok, perf = run_ptc(start, pre, chizz, chill, cross, model, resume=resume, minutes=minutes)
    if not ok:
        print("  %s on L%d: not converged (%s)" % (name, n, perf.get("fnorm")), flush=True)
        (gdir(n) / "ptc" / (name + "_failed.json")).write_text(json.dumps(perf))
        return None
    u = np.load(str(pre) + "_u.npy")
    s = write_case(case, start, u, chizz, chill, cross, model, perf, extra)
    lo, hi, ms = window(case)
    s.update(window_at_zst=[lo, hi], mstar=ms)
    (case / "summary.json").write_text(json.dumps(s, indent=1))
    print("  %s on L%d: window [%s, %s], m* %.1f, %.1f min, peak %.0f MB" % (
        name, n, lo, hi, ms, perf["wall_total_s"] / 60, perf.get("peak_rss_MB", 0)), flush=True)
    return s


def source_profile(n, name):
    """the converged state of case `name` on the next coarser grid of the family, as a profile"""
    k = NESTED.index(n)
    if k == 0:
        raise ValueError("no coarser grid")
    m = NESTED[k - 1]
    if m == 61 and name.startswith("ll_R"):
        p = RUNS / "ch4_fine" / (name + ".prof")
        if name == "ll_R0.1" and not p.exists():
            p = RUNS / "ch4_fine" / "R0.1_L61.prof"
        if not p.exists():                       # R = 0, 0.01, 0.003: the computations of this version on 61 points
            for q in [ROOT / "L61" / "ptc" / (name + ".prof"), ROOT / ("R%s_L61" % name[4:]) / "ptc" / (name + ".prof")]:
                if q.exists():
                    return q
            if name == "ll_R0":
                return RUNS / "zl_grid" / "ch4" / "R0test" / "ll_R0.prof"
        return p
    return gdir(m) / "ptc" / (name + ".prof")


def sweep(n, Rs):
    for R in Rs:
        name = "ll_R%g" % R
        src = source_profile(n, name)
        start = gdir(n) / "profiles" / (name + "_start.prof")
        if not start.exists():
            G.regrid("ch4", n, src, start)
        print("==> L%d %s (from %s)" % (n, name, src.relative_to(RUNS)), flush=True)
        solve_case(n, name, CHI, R * CHI, 0.0, "constant", start, minutes=120.0)


def zero(n):
    """R = 0 (chi_LL = 0) on grid n, from the R = 0.03 solution of the same grid"""
    start, u = base_case(n, 0.03)
    print("==> L%d ll_R0 (from ll_R0.03)" % n, flush=True)
    solve_case(n, "ll_R0", CHI, 0.0, 0.0, "constant", start, resume=u, minutes=120.0)
    # the start profile of the grid under the name of the case, so that base_case(n, 0) finds it
    sp = gdir(n) / "profiles" / "ll_R0_start.prof"
    if not sp.exists():
        shutil.copy(start, sp)


def base_case(n, R):
    """(start profile, u.npy) of the a = 0 solution at 22.1 1/s on grid n"""
    name = "ll_R%g" % R
    if n == 61 and not GDIR:
        u = RUNS / "ch4_fine" / (name + "_u.npy")
        if name == "ll_R0.1" and not u.exists():
            u = RUNS / "ch4_fine" / "R0.1_L61_u.npy"
        return RUNS / "ch4_fine" / "start_R0.1_L61.prof", u
    return gdir(n) / "profiles" / (name + "_start.prof"), gdir(n) / "ptc" / (name + "_u.npy")


def align(n, Rs):
    for R in Rs:
        start, u = base_case(n, R)
        for tag, cross, model in ALIGN:
            name = "R%g_%s" % (R, tag)
            print("==> L%d %s" % (n, name), flush=True)
            solve_case(n, name, CHI, R * CHI, cross, model, start, resume=u, minutes=120.0)


def fold(n, R, steps=None, tol=0.002, from_scan=None):
    """continuation in chi_ZZ at fixed R; the scan record in L<n>/fold/R<R>/scan.json.  from_scan = (R0, x0): begin
    at x0 = chi_ZZ/26.6836 from the burning solution of the R0 scan there"""
    steps = steps or [0.90, 0.95, 0.98, 0.99, 0.995, 1.0, 1.005, 1.01, 1.015, 1.02, 1.03, 1.05]
    root = gdir(n) / "fold" / ("R%g" % R)
    root.mkdir(parents=True, exist_ok=True)
    start, u0 = base_case(n, R)
    recf = root / "scan.json"
    rec = json.loads(recf.read_text()) if recf.exists() else []
    done = {round(r["x"], 6): r for r in rec}

    def save():
        recf.write_text(json.dumps(sorted(rec, key=lambda r: r["x"]), indent=1))

    def solve(x, resume):
        if round(x, 6) in done:
            r = done[round(x, 6)]
            return r
        name = "x%.4f" % x
        chi = x * CHI_E
        s = solve_case(n, "fold_R%g/%s" % (R, name), chi, R * chi, 0.0, "constant", start, resume=resume,
                       minutes=60.0)
        r = dict(x=x, chi=chi, ok=s is not None)
        if s is not None:
            r.update(lower=s["window_at_zst"][0], upper=s["window_at_zst"][1], mstar=s["mstar"],
                     u=str(gdir(n) / "ptc" / ("fold_R%g" % R) / (name + "_u.npy")), perf=s["perf"])
            r["burning"] = r["mstar"] > 0
        rec.append(r)
        done[round(x, 6)] = r
        save()
        return r

    if from_scan:
        # start at x0 from the solution of another R's scan at the same chi_ZZ (a step in R), not from 22.1 1/s
        R0, x0 = from_scan
        src = json.loads((gdir(n) / "fold" / ("R%g" % R0) / "scan.json").read_text())
        s0 = next(r for r in src if abs(r["x"] - x0) < 1e-9 and r.get("ok") and r.get("burning"))
        last = solve(x0, s0["u"])
        if not (last["ok"] and last["burning"]):
            print("  fold R%g L%d: no burning solution at x = %.4f from R = %g" % (R, n, x0, R0), flush=True)
            return
        last["from"] = "R%g x%.4f" % (R0, x0)
        save()
    else:
        base = gdir(n) / ("fold_R%g" % R) / "base"
        if not (base / "summary.json").exists():
            write_case(base, start, np.load(u0), CHI, R * CHI, 0.0, "constant", perf={})
        m0 = window(base)
        last = dict(x=CHI / CHI_E, u=str(u0), mstar=m0[2], lower=m0[0], upper=m0[1], ok=True, burning=m0[2] > 0)
    hi = None
    for x in steps:
        if x <= last["x"]:
            continue
        tgt = x
        while True:
            r = solve(tgt, last["u"])
            if r["ok"] and r["burning"]:
                last = r
                if tgt >= x:
                    break
                tgt = x
                continue
            if r["ok"]:
                hi = r
                break
            tgt = round(last["x"] + 0.5 * (tgt - last["x"]), 6)
            if tgt - last["x"] < 0.001:
                print("  fold R%g L%d: no convergence past x = %.4f" % (R, n, last["x"]), flush=True)
                return
        if hi is not None:
            break
    if hi is None:
        print("  fold R%g L%d: burning at every step" % (R, n), flush=True)
        return
    lo = last
    while hi["x"] - lo["x"] > tol:
        mid = round(0.5 * (lo["x"] + hi["x"]), 6)
        r = solve(mid, lo["u"])
        if not r["ok"]:
            break
        if r["burning"]:
            lo = r
        else:
            hi = r
    xe = lo["x"] + (hi["x"] - lo["x"]) * lo["mstar"] / (lo["mstar"] - hi["mstar"])
    res = dict(R=R, n=n, x_ext=xe, chi_ext=xe * CHI_E, lo=lo["x"], hi=hi["x"])
    (root / "result.json").write_text(json.dumps(res, indent=1))
    print("  fold R%g L%d: chi_ext/chi_E = %.5f (bracket %.4f-%.4f)" % (R, n, xe, lo["x"], hi["x"]), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--gdir" in a:
        k = a.index("--gdir")
        GDIR = a[k + 1]
        del a[k:k + 2]
    if a[0] == "sweep":
        sweep(int(a[1]), [float(x) for x in a[2:]])
    elif a[0] == "align":
        align(int(a[1]), [float(x) for x in a[2:]] or [1.0, 10.0])
    elif a[0] == "fold":
        fr = None
        if "--from" in a:
            k = a.index("--from")
            fr = (float(a[k + 1]), float(a[k + 2]))
            del a[k:k + 3]
        st = [float(x) for x in a[a.index("--steps") + 1:]] if "--steps" in a else None
        fold(int(a[1]), float(a[2]), steps=st, from_scan=fr)
    elif a[0] == "zero":
        zero(int(a[1]))
    elif a[0] == "window":
        print(window(a[1]))
