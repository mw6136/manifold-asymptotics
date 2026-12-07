"""PDRs (maniZL, KINSOL) for the methane system from a start profile, e.g. one brought near the steady solution by
ptc.py.

  python3 ch4_pdrs.py START.prof CASE_DIR CHI_ZZ CHI_LL [CROSS MODEL] [--maxit N]

Same settings as the methane attempts of RESULTS.md section 7 (GRI-Mech 3.0 without NOx, reference
CO2 + CO + H2O + H2, boundary rows enforced, scaling floor 1e-6, line search), no transient.
"""
import sys, json
import zl_tools as T

REF = (("CO2", 1.0), ("CO", 1.0), ("H2O", 1.0), ("H2", 1.0))


def run(start, case, chizz, chill, cross=0.0, model="constant", maxit=30, timeout=7000):
    return T.run_case(case, start, chizz=chizz, chill=chill, cross=cross, model=model, mech="gri30n",
                      fuel=(("CH4", 1.0),), fuel_species="CH4", transient=False, enforce=True, reset_ref=False,
                      timeout=timeout, threads=int(__import__("os").environ.get("PDRS_THREADS", "2")), rtol=1e-4, atol=1e-9, attempts=1, maxit=maxit, strategy=1,
                      ref=REF, scaling_floor=1e-6)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    maxit = int(sys.argv[sys.argv.index("--maxit") + 1]) if "--maxit" in sys.argv else 30
    if "--maxit" in sys.argv:
        a = [x for x in a if x != str(maxit)]
    start, case, chizz, chill = a[0], a[1], float(a[2]), float(a[3])
    cross = float(a[4]) if len(a) > 4 else 0.0
    model = a[5] if len(a) > 5 else "constant"
    s = run(start, case, chizz, chill, cross, model, maxit=maxit)
    print(json.dumps(s, indent=1))
