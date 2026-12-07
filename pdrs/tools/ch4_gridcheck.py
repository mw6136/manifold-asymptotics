"""Grid check of the methane window at Zst: the a = 0 cases on the 121-point Lambda grid (ch4_fine121/, converged with
python (the maniZL residual in Python) only, tools/zlres.py and ptc.py) beside the 61-point ones, whose PDRs solutions
are the results of RESULTS.md section 7.  For the 61-point cases the window is also evaluated from their Python
states, which shows how far python and PDRs differ on the same grid.

  python3 ch4_gridcheck.py OUT.json

Needs Cantera (the reaction rates of mdot_L).
"""
from paths import RUNS, OUT
import sys, json
from pathlib import Path
import numpy as np
import zlres
import zl_tools as T
import zl_analysis as A
import analyze_nlr as N
import systems as SY

RUNS = Path(RUNS)
CHI = 22.1


def python_window(start, u_path, R):
    """Window at Zst of a Python state: mdot_L from the residual copy, as maniZL writes it (mdot_L/rho)."""
    P = zlres.Problem(str(start), T.YAML["gri30n"], [("CH4", 1.0)], CHI, R * CHI, floor=1e-6)
    u = np.load(u_path)
    P.rhs(u)
    Y, Tf = P.full(u)
    m = np.zeros_like(Tf)
    m[1:-1, 1:-1] = P.last_mdot
    f = dict(Z=P.Z, L=P.L, T=Tf, mdot=m, Y={s: Y[i] for i, s in enumerate(P.species)})
    lo, hi, _ = N.main_window(f, SY.SYSTEMS["ch4"]["zst"], *SY.SYSTEMS["ch4"]["guess"])
    return lo, hi, len(P.L) - 2


def main(out):
    res = {"L121": {}, "L61_python": {}, "L61_pdrs": {}}
    for d in sorted((RUNS / "ch4_fine121").glob("ll_R*.out")):
        name = d.stem
        R = float(name[4:])
        log = d.read_text()
        if "steady Newton converged" not in log and "converged in pseudo-time" not in log:
            continue
        lo, hi, n = python_window(RUNS / "ch4_fine121" / ("start_R%g_L121.prof" % R), RUNS / "ch4_fine121" / (name + "_u.npy"), R)
        res["L121"]["%g" % R] = dict(lower=lo, upper=hi, n_lambda=n)
        st = RUNS / "ch4_fine" / (name + "_status.json")
        if st.exists() and json.loads(st.read_text()).get("python") == "converged":
            lo6, hi6, n6 = python_window(RUNS / "ch4_fine" / "start_R0.1_L61.prof", RUNS / "ch4_fine" / (name + "_u.npy"), R)
        elif R == 0.1 and (RUNS / "ch4_fine" / "ll_R0.1_u.npy").exists():
            lo6, hi6, n6 = python_window(RUNS / "ch4_fine" / "start_R0.1_L61.prof", RUNS / "ch4_fine" / "ll_R0.1_u.npy", R)
        else:
            lo6 = hi6 = None
        if lo6 is not None:
            res["L61_python"]["%g" % R] = dict(lower=lo6, upper=hi6)
        case = SY.case("ch4f", "floor", name)
        if (case / "summary.json").exists():
            f = A.load(case)
            lo6, hi6, _ = N.main_window(f, A.zst(f), *SY.SYSTEMS["ch4"]["guess"])
            res["L61_pdrs"]["%g" % R] = dict(lower=lo6, upper=hi6)
    lm, lu = SY.labels("ch4", CHI)
    res["labels"] = dict(lambda_m=lm, lambda_u=lu)
    for k, v in res.items():
        if k != "labels":
            for R, q in v.items():
                print("%-11s R = %-4s lower %.5f (lambda_m - lower %+.2e)  upper %.5f" % (
                    k, R, q["lower"], lm - q["lower"], q["upper"]))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else OUT + "/ch4_grid_check.json")
