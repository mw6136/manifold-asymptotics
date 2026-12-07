# numerics — the computations behind *Manifold Asymptotics*

This folder recomputes the data of the analysis figures and the computed numbers in
`main.tex`, `cnf-template.tex`, and `cnf-supplement.tex`, using the methods the paper describes.

```
python run_all.py            # everything, about 5 minutes
python run_all.py --only painleve           # one part (estimates are redone too)
python run_all.py --tables   # rewrite the tables from saved results
```

Requires Python 3.8 or later and NumPy (nothing else).

## What each module computes

| Module | Paper | Method |
|---|---|---|
| `layer_symmetric.py` | S-curve at γ = 0, turning point, zero mode, α, μ, ‖φ‖², Eq. (scales) prefactors | RK4 shooting on [0, 26], step 3·10⁻³; bisection on Da for h′(L) = 1; golden-section search for the turning point; zero mode φ″ = Da G′(h) φ integrated alongside h; trapezoidal quadrature |
| `layer_asymmetric.py` | γ = 0–0.5 table, γ = 0.9 computation, the sweep over γ ∈ [0, 0.9], S-curve branches | three-point finite differences with ghost-point Neumann conditions; bordered Newton with h(0) pinned, solved by the Thomas algorithm and block elimination; continuation in h(0) and γ; zero modes by forward march, inverse iteration, and the branch tangent Eq. (tangentmode); seven-point parabolic stencil for the sweep |
| `painleve.py` | two-fifths scaling test, forced Painlevé-I pole s*(c), tritronquée pole | RK4 at step 10⁻⁵ to the first point with A < −50; forced equation from s = −6 at step 10⁻³ with linear interpolation of the blow-up threshold; Dormand–Prince for the tritronquée with a Laurent correction |
| `estimates.py` | stoichiometry, diluted-hydrogen Zel'dovich number, regime map and published cases, methane table, ℓ = 1 ceilings, condition numbers, Scholtissek thresholds | closed-form evaluation with the coefficients from the modules above |
| `common.py` | — | Liñán's correlation, golden section, Thomas solver, and CSV and pgfplots helpers |

## Output (`results/`)

* `symmetric.json`, `asymmetric.json`, `painleve.json`, and `estimates.json` hold all results.
* `symmetric_branch.csv`, `asymmetric_gamma_table.csv`, `sweep.csv`, `branches.csv`,
  `two_fifths.csv`, `forced_painleve.csv`, and `methane.csv` are the tables.
* `pgfplots_coordinates.tex` holds the data of each figure as `\addplot coordinates` bodies
  (the form used by the figure sources in `../figures`),
  both as published (the paper's procedure) and converged.

## Two kinds of result

The paper's procedure is followed as published, including the tolerances and
the rounded inputs it used. Where that procedure is not converged, the package
also computes the accurate value (the `*_exact` entries of the results).

Three choices are not recorded in the paper and were inferred by matching the
published numbers.

* The zero-mode computation at γ = 0 extends to ξ = 30 (the printed φ∞ = 0.82263 is φ(30)).
* The stencil spacing of the sweep is 0.04525 h(0) (0.02056 h(0) at γ = 0), and the
  tangent step is 0.02 h(0).
* The dedicated mode at γ = 0.9 is evaluated at h(0) = 19.40, as printed (the printed
  coefficients correspond to 19.403).
