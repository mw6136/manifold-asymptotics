#!/usr/bin/env python3
r"""Recompute the numbers behind the figures and tables of the Manifold
Asymptotics paper.

    python run_all.py                 # everything (about 6 minutes)
    python run_all.py --only symmetric painleve
    python run_all.py --tables        # rewrite the tables from saved results

Modules (each can also be run on its own):
    layer_symmetric.py   gamma = 0 layer: RK4 shooting, golden section,
                         zero mode, normal-form coefficients
    painleve.py          two-fifths scaling, forced Painleve-I pole,
                         tritronquee reference pole
    layer_asymmetric.py  gamma > 0 layer: finite differences, Newton
                         continuation with a bordered Thomas solve, zero
                         modes, gamma = 0.9, the seven-point-stencil sweep,
                         S-curve branches
    estimates.py         stoichiometry, regime map, methane table,
                         ceilings, condition numbers

Results go to results/: one JSON file per module, CSV tables and
pgfplots_coordinates.tex (data blocks in the format of the figure sources in
../figures).  Requires Python 3.8+ and NumPy.
"""

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import layer_symmetric
import layer_asymmetric
import painleve
import estimates
from common import write_csv, coords, linan_correlation

MODULES = ("symmetric", "painleve", "asymmetric", "estimates")


def jsonify(o):
    """Convert to JSON-compatible types: str keys, plain floats and lists."""
    try:
        import numpy as np
        if isinstance(o, np.ndarray):
            return [jsonify(v) for v in o.tolist()]
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
    except ImportError:
        pass
    if isinstance(o, dict):
        return {str(k): jsonify(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonify(v) for v in o]
    return o


def load(outdir, name):
    p = outdir / (name + ".json")
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def save(outdir, name, obj):
    (outdir / (name + ".json")).write_text(json.dumps(jsonify(obj), indent=1), encoding="utf-8")


def write_tables(R, outdir):
    s = R["symmetric"]
    write_csv(outdir / "symmetric_branch.csv", ["h0", "Da"], s["branch_table"] + s["branch_figure"])
    a = R["asymmetric"]
    keys = ["gamma", "hE0", "DaE", "linan", "ratio", "phi_plus", "C", "alpha", "mu", "kappa0_over_2L"]
    write_csv(outdir / "asymmetric_gamma_table.csv", keys, [[r[k] for k in keys] for r in a["gamma_table"]])
    keys = ["gamma", "hE0", "DaE", "alpha", "mu", "C", "hE0_exact", "DaE_exact", "alpha_exact", "mu_exact", "C_exact"]
    write_csv(outdir / "sweep.csv", keys, [[r[k] for k in keys] for r in a["sweep"]])
    rows = []
    for g, pts in a["branches"].items():
        rows += [[g, h0, Da] for h0, Da in pts]
    write_csv(outdir / "branches.csv", ["gamma", "h0", "Da"], rows)
    p = R["painleve"]
    tf = p["two_fifths"]
    write_csv(outdir / "two_fifths.csv", ["eps", "xstar", "xstar/eps^0.4"],
              list(zip(tf["eps"], tf["xstar"], tf["ratio"])))
    ff = p["forced_figure"]
    fs = dict(zip(p["forced_series"]["c"], p["forced_series"]["s"])) if "forced_series" in p else {}
    write_csv(outdir / "forced_painleve.csv", ["c", "s_star (start s=-6, A=sqrt(-s))", "s_star (slow-manifold start)"],
              [[c, s, fs.get(c, "")] for c, s in zip(ff["c"], ff["s"])])
    e = R["estimates"]
    write_csv(outdir / "methane.csv", ["coefficients", "beta", "betaL", "R", "kappa0", "Pi_kappa0", "ell", "c_over_a"],
              [[tag, r["beta"], r["betaL"], r["R"], r["kappa0"], r["Pi_kappa0"], r["ell"], r["c_over_a"]]
               for tag in ("methane_paper", "methane_converged") for r in e[tag][1]])


def write_pgfplots(R, outdir):
    s, a, p, e = R["symmetric"], R["asymmetric"], R["painleve"], R["estimates"]
    L = ["% Data blocks for the figures of main.tex (sources in ../figures), written by run_all.py.",
         "% Each block is the body of an \\addplot ... coordinates {...}.", ""]
    tp = s["turning_point"]
    br = [coords([(Da, h0)], ("%.4f", "%.3f")) for h0, Da in s["branch_figure"]]
    br.insert(4, coords([(tp["DaE"], tp["hE0"])], ("%.5f", "%.4f")))   # the turning point
    L += ["% fig:scurve_linan / fig:scurves_branches, gamma = 0 branch (Da, h(0))",
          "{" + "".join(br) + "}", ""]
    for g, pts in a["branches"].items():
        L += ["%% fig:scurves_branches, gamma = %s branch" % g,
              "{" + coords([(Da, h0) for h0, Da in pts], ("%.4f", "%.3f")) + "}", ""]
    sw = a["sweep"]
    L += ["% fig:scurves_branches, turning-point locus, seven-point stencil (as published)",
          "{" + coords([(r["DaE"], r["hE0"]) for r in sw], ("%.4f", "%.3f")) + "}", "",
          "% fig:scurves_branches, turning-point locus, converged (golden section)",
          "{" + coords([(r["DaE_exact"], r["hE0_exact"]) for r in sw], ("%.4f", "%.3f")) + "}", ""]
    tenth = [r for r in sw if abs(r["gamma"] * 10 - round(r["gamma"] * 10)) < 1e-9]
    L += ["% fig:scurves_branches, Linan Eq. (82) marks: Da_E(Linan), centered on the stencil h_E(0) +/- 1.85"]
    for r in tenth:
        if round(r["gamma"], 1) in (0.0, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9):
            x = linan_correlation(r["gamma"])
            L.append("{" + coords([(x, r["hE0"] - 1.85), (x, r["hE0"] + 1.85)], ("%.4f", "%.2f")) + "}  %% gamma=%.1f" % r["gamma"])
    L += ["", "% fig:scurves_coeffs, |mu| against gamma (stencil sweep, as published)",
          "{" + coords([(r["gamma"], -r["mu"]) for r in tenth], ("%.1f", "%.5f")) + "}",
          "% fig:scurves_coeffs, |mu| against gamma (converged)",
          "{" + coords([(r["gamma"], -r["mu_exact"]) for r in tenth], ("%.1f", "%.5f")) + "}",
          "% fig:scurves_coeffs, alpha against gamma (stencil sweep, as published)",
          "{" + coords([(r["gamma"], r["alpha"]) for r in tenth], ("%.1f", "%.3f")) + "}",
          "% fig:scurves_coeffs, alpha against gamma (converged)",
          "{" + coords([(r["gamma"], r["alpha_exact"]) for r in tenth], ("%.1f", "%.3f")) + "}", ""]
    tf = p["two_fifths"]
    L += ["% fig:twofifths, (eps_Pi, x*)",
          "{" + coords(list(zip(tf["eps"], tf["xstar"])), ("%g", "%.6f")) + "}", ""]
    ff = p["forced_figure"]
    L += ["% fig:painleve_shift, (c, s*), start s = -6 with A = sqrt(-s), threshold -60 (as published)",
          "{" + coords(list(zip(ff["c"], ff["s"])), ("%.2f", "%.3f")) + "}", ""]
    if "forced_series" in p:
        fs = p["forced_series"]
        L += ["% fig:painleve_shift, (c, s*), start s = -6 on the slow manifold",
              "% A = sqrt(u) + c/(4u) + 1/(8u^2), u = -s; far less dependent on the start for c < 0",
              "{" + coords(list(zip(fs["c"], fs["s"])), ("%.2f", "%.3f")) + "}", ""]
    g0, g9 = e["ceilings_sweep"]
    L += ["% fig:regime, l = 1 ceiling, gamma = 0 (stencil coefficients)", "{" + coords(g0, ("%g", "%.2f")) + "}",
          "% fig:regime, l = 1 ceiling, gamma = 0.9 (stencil coefficients)", "{" + coords(g9, ("%g", "%.3f")) + "}"]
    g0c, g9c = e["ceilings_converged"]
    L += ["% fig:regime, l = 1 ceiling, gamma = 0 (converged coefficients)", "{" + coords(g0c, ("%g", "%.2f")) + "}",
          "% fig:regime, l = 1 ceiling, gamma = 0.9 (converged coefficients)", "{" + coords(g9c, ("%g", "%.3f")) + "}", ""]
    (outdir / "pgfplots_coordinates.tex").write_text("\n".join(L) + "\n", encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--only", nargs="+", choices=MODULES, help="recompute only these parts")
    ap.add_argument("--tables", action="store_true",
                    help="only rewrite the tables and pgfplots_coordinates.tex from saved results")
    ap.add_argument("--outdir", default=str(HERE / "results"))
    args = ap.parse_args(argv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    todo = [] if args.tables else list(args.only or MODULES)
    if "estimates" not in todo and todo:
        todo.append("estimates")
    R = {m: load(outdir, m) for m in MODULES}
    t0 = time.time()
    for m in MODULES:
        if m not in todo:
            continue
        t = time.time()
        print("[%s]" % m)
        if m == "symmetric":
            R[m] = jsonify(layer_symmetric.run())
        elif m == "painleve":
            sym = R.get("symmetric")
            alt = sym["mode_exact_tp"] if sym else None
            R[m] = jsonify(painleve.run(mu_alt=alt["mu"] if alt else None,
                                        alpha_alt=alt["alpha"] if alt else None))
        elif m == "asymmetric":
            R[m] = jsonify(layer_asymmetric.run())
        elif m == "estimates":
            if not all(R.get(k) for k in ("symmetric", "painleve", "asymmetric")):
                sys.exit("estimates needs the symmetric, painleve and asymmetric results; run them first")
            R[m] = jsonify(estimates.run(R["symmetric"], R["asymmetric"], R["painleve"]))
        save(outdir, m, R[m])
        print("  done in %.0f s" % (time.time() - t))
    if not all(R.get(k) for k in MODULES):
        missing = [k for k in MODULES if not R.get(k)]
        sys.exit("missing results for %s; run without --tables first" % ", ".join(missing))
    write_tables(R, outdir)
    write_pgfplots(R, outdir)
    print("wrote the tables and pgfplots_coordinates.tex to %s" % outdir)
    if todo:
        print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
