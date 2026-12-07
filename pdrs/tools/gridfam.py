"""Nested Lambda grids for the grid-convergence study, and start profiles on them.

Each Lambda grid of the computations is zl_tools.clustered_grid(n, center, d_min, d_max, width), whose points depend
only on the ratio d_min/d_max: the grid with 2(n + 1) - 1 interior points contains all points of the n-point grid and
halves each interval.  The base grids (fitted to the previous computations to 1e-13):

  z055   91 interior points, center 0.546, d_min/d_max = 0.004/0.03, width 0.15   (-> 183, 367)
  h2dil  91,                 center 0.638, 0.004/0.03, 0.15                        (-> 183, 367)
  ch4    61,                 center 0.82,  0.0035/0.06, 0.15                       (-> 123, 247)

  python3 gridfam.py cold SYSTEM N [--bc SOLUTION.Y]        cold start on the N-point grid (the reference of the computations,
                                                             floor_start.py), runs/zl_grid/SYSTEM/L<N>/profiles/cold.prof
  python3 gridfam.py regrid SYSTEM N SOLUTION.Y OUT.prof     a converged solution moved onto the N-point grid
                                                             (regrid_start.py; the reference is that of the cold start)

Hydrogen cold starts take their boundary rows from a solution of the previous computations (PDRs runs them with
"Enforce new boundary conditions : .false."), so the reference and the Lambda = 0, 1 rows are those of the
previous grid; the diluted hydrogen drops the middle-branch solutions below 100 1/s (--chi-cut 100), as before.
"""
from paths import RUNS, OUT
import sys, subprocess, glob
from pathlib import Path
import numpy as np
import zl_tools as T

RUNS = Path(RUNS)
ROOT = RUNS / "zl_grid"
BASE = {
    "z055": dict(n=91, center=0.546, dmin=0.004, dmax=0.03, width=0.15, fam="nlr_h2z055", ref="H2O:1", cut=0.0,
                 bc="zl_nlr_floorL/z055/ll_R1/out"),
    "h2dil": dict(n=91, center=0.638, dmin=0.004, dmax=0.03, width=0.15, fam="nlr_h2dil", ref="H2O:1", cut=100.0,
                  bc="zl_nlr_floorL/h2dil/ll_R1/out"),
    "ch4": dict(n=61, center=0.82, dmin=0.0035, dmax=0.06, width=0.15, fam="nlr_ch4n", ref="CO2:1,CO:1,H2O:1,H2:1",
                cut=0.0, bc=None),
}


def spec(system, n):
    b = BASE[system]
    f = (b["n"] + 1.0) / (n + 1.0)
    return "c:%d:%.10g:%.10g:%.10g:%.10g" % (n, b["center"], b["dmin"] * f, b["dmax"] * f, b["width"])


def grid(system, n):
    b = BASE[system]
    return T.clustered_grid(n, b["center"], b["dmin"], b["dmax"], b["width"])


def gdir(system, n):
    return ROOT / system / ("L%d" % n)


def cold(system, n, bc=None):
    b = BASE[system]
    out = gdir(system, n) / "profiles" / "cold.prof"
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(RUNS / "floor_start.py"), str(RUNS / b["fam"]), str(out), "--grid", spec(system, n),
           "--ref", b["ref"]]
    if b["cut"] > 0:
        cmd += ["--chi-cut", str(b["cut"])]
    bc = bc or (sorted(glob.glob(str(RUNS / b["bc"] / "*.Y")))[-1] if b["bc"] else None)
    if bc:
        cmd += ["--bc", bc]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stdout + r.stderr)
    g = T.read_fields(out)["L"]
    assert np.allclose(g, grid(system, n), atol=1e-12), "grid of the cold start differs"
    return out


def regrid(system, n, solution, out):
    c = cold(system, n)
    r = subprocess.run([sys.executable, str(RUNS / "regrid_start.py"), str(solution), str(c), str(out), "--ref",
                        BASE[system]["ref"]], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stdout + r.stderr)
    return out


def nested_check():
    for s, b in BASE.items():
        g1, g2, g3 = grid(s, b["n"]), grid(s, 2 * b["n"] + 1), grid(s, 4 * b["n"] + 3)
        ok12 = np.allclose(g2[::2], g1, atol=1e-12)
        ok23 = np.allclose(g3[::2], g2, atol=1e-12)
        print("%-6s %d -> %d -> %d nested: %s %s; min spacing %.5f %.5f %.5f" % (
            s, len(g1) - 2, len(g2) - 2, len(g3) - 2, ok12, ok23, np.diff(g1).min(), np.diff(g2).min(), np.diff(g3).min()))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "check":
        nested_check()
    elif a[0] == "cold":
        print(cold(a[1], int(a[2]), a[a.index("--bc") + 1] if "--bc" in a else None))
    elif a[0] == "regrid":
        print(regrid(a[1], int(a[2]), a[3], a[4]))
