"""Methane (GRI-Mech 3.0 without NOx) maniZL cases at chi_ZZ^st = 22.1 1/s, by continuation from the converged
R = 1 solution: python of the residual (ptc.py) brings each case to its steady solution, and PDRs
(KINSOL) then converges it from there; the PDRs run is the result.

  python3 ch4_sweep.py chain  [--minutes M] [--grid L25|L61]   continuation in Python, case after case
  python3 ch4_sweep.py polish [--minutes M] [--grid L25|L61]   PDRs on each case the chain has finished

  L25: the 25 x 25 grid of the previous attempts, all cases (ch4_ptc/, zl_nlr_floorL/ch4/)
  L61: Lambda refined to 61 points (2-6 times finer around the window), the a = 0 cases (ch4_fine/,
       zl_nlr_floorL/ch4f/), from the R = 0.1 solution regridded by regrid_start.py

Both are restartable: finished cases are skipped.
"""
from paths import RUNS, OUT
import sys, json, time, subprocess, shutil
from pathlib import Path
import numpy as np
import zl_tools as T

RUNS = Path(RUNS)
MECH = T.YAML["gri30n"]          # GRI-Mech 3.0 without NOx (zlres rescales its activation energies to PDRs' R)
CHI = 22.1
GRIDS = {"L25": dict(ptc=RUNS / "ch4_ptc", out=RUNS / "zl_nlr_floorL" / "ch4",
                     start=RUNS / "nlr_floor" / "ch4n_ref4_relaxed1e-6.prof", first="ll_R1"),
         "L61": dict(ptc=RUNS / "ch4_fine", out=RUNS / "zl_nlr_floorL" / "ch4f",
                     start=RUNS / "ch4_fine" / "start_R0.1_L61.prof", first="ll_R0.1")}
PTC, OUT, START = GRIDS["L25"]["ptc"], GRIDS["L25"]["out"], GRIDS["L25"]["start"]
# (name, parent, R, alignment s or a, model)
CASES = [
    ("ll_R3", "ll_R1", 3.0, 0.0, "constant"),
    ("ll_R10", "ll_R3", 10.0, 0.0, "constant"),
    ("ll_R0.3", "ll_R1", 0.3, 0.0, "constant"),
    ("ll_R0.1", "ll_R0.3", 0.1, 0.0, "constant"),
    ("R1_tanh_p1", "ll_R1", 1.0, 1.0, "tanh"),
    ("R1_tanh_m1", "ll_R1", 1.0, -1.0, "tanh"),
    ("R1_const_p05", "ll_R1", 1.0, 0.5, "constant"),
    ("R1_const_m05", "ll_R1", 1.0, -0.5, "constant"),
    ("ll_R30", "ll_R10", 30.0, 0.0, "constant"),
    ("ll_R0.03", "ll_R0.1", 0.03, 0.0, "constant"),
    ("R10_tanh_p1", "ll_R10", 10.0, 1.0, "tanh"),
    ("R10_tanh_m1", "ll_R10", 10.0, -1.0, "tanh"),
    ("R10_const_p05", "ll_R10", 10.0, 0.5, "constant"),
    ("R10_const_m05", "ll_R10", 10.0, -0.5, "constant"),
]
CASES_L61 = [
    ("ll_R0.3", "ll_R0.1", 0.3, 0.0, "constant"),
    ("ll_R1", "ll_R0.3", 1.0, 0.0, "constant"),
    ("ll_R3", "ll_R1", 3.0, 0.0, "constant"),
    ("ll_R10", "ll_R3", 10.0, 0.0, "constant"),
    ("ll_R0.03", "ll_R0.1", 0.03, 0.0, "constant"),
    ("ll_R30", "ll_R10", 30.0, 0.0, "constant"),
]


def status(name):
    p = PTC / (name + "_status.json")
    return json.loads(p.read_text()) if p.exists() else {}


def chain(minutes):
    t0 = time.time()
    for name, parent, R, cross, model in CASES:
        if status(name).get("python") in ("converged", "failed"):
            continue
        if not (PTC / (parent + "_u.npy")).exists() or status(parent).get("python", "converged") != "converged":
            print("skip %s: parent %s not converged" % (name, parent), flush=True)
            continue
        left = minutes - (time.time() - t0) / 60.0
        if left < 5:
            print("time budget used", flush=True)
            return
        init = PTC / (name + "_init.npy")
        shutil.copy(PTC / (parent + "_u.npy"), init)
        cmd = [sys.executable, "-u", str(RUNS / "ptc.py"), str(START), str(PTC / name), "--mech", MECH,
               "--chizz", str(CHI), "--chill", "%.10g" % (R * CHI), "--cross", str(cross), "--model", model,
               "--resume", str(init), "--dt0", "1e-6", "--minutes", "%.1f" % min(45.0, left - 2)]
        print("==> %s from %s (R = %g, %s %g)" % (name, parent, R, model, cross), flush=True)
        with open(PTC / (name + ".out"), "w") as fh:
            r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
        log = (PTC / (name + ".out")).read_text()
        ok = "steady Newton converged" in log or "converged in pseudo-time" in log
        st = json.loads((PTC / (name + "_state.json")).read_text()) if (PTC / (name + "_state.json")).exists() else {}
        (PTC / (name + "_status.json")).write_text(json.dumps(dict(
            python="converged" if ok else "failed", fnorm=st.get("fnorm"), tau=st.get("tau"), R=R, cross=cross,
            model=model, parent=parent, code=r.returncode)))
        print("    %s: %s, scaled norm %s" % (name, "converged" if ok else "not converged", st.get("fnorm")), flush=True)


def polish(minutes):
    import ch4_pdrs
    t0 = time.time()
    first = [(GRIDS[GRID]["first"], None, 0.1 if GRID == "L61" else 1.0, 0.0, "constant")]
    while (time.time() - t0) / 60.0 < minutes:
        todo = [c for c in first + CASES if status(c[0]).get("python") == "converged" and not status(c[0]).get("pdrs")]
        pending = [c for c in CASES if not status(c[0]).get("python")]
        if not todo:
            if not pending:
                print("nothing left", flush=True)
                return
            time.sleep(20)
            continue
        name, parent, R, cross, model = todo[0]
        print("==> PDRs %s" % name, flush=True)
        s = ch4_pdrs.run(str(PTC / (name + ".prof")), str(OUT / name), CHI, R * CHI, cross, model, maxit=20,
                         timeout=5400)
        st = status(name)
        st["pdrs"] = "converged" if s["kinsol_ok"] else "failed"
        st["pdrs_seconds"] = s["seconds"]
        log = (OUT / name / "run.log").read_text(errors="ignore")
        st["pdrs_fnorm"] = [float(l.split("fnorm =")[1]) for l in log.splitlines() if "fnorm =" in l]
        (PTC / (name + "_status.json")).write_text(json.dumps(st))
        print("    %s: PDRs %s in %.0f s, fnorm %s" % (name, st["pdrs"], s["seconds"],
                                                        ["%.3g" % x for x in st["pdrs_fnorm"]]), flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    minutes = float(sys.argv[sys.argv.index("--minutes") + 1]) if "--minutes" in sys.argv else 110.0
    GRID = sys.argv[sys.argv.index("--grid") + 1] if "--grid" in sys.argv else "L25"
    PTC, OUT, START = GRIDS[GRID]["ptc"], GRIDS[GRID]["out"], GRIDS[GRID]["start"]
    if GRID == "L61":
        CASES = CASES_L61
    else:
        (PTC / "ll_R1_status.json").write_text(json.dumps(dict(python="converged", pdrs="converged", R=1.0)))
    chain(minutes) if mode == "chain" else polish(minutes)
