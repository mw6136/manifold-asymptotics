# `PDRs` tests of the manifold-asymptotics predictions

All computations use the patched `PDRs` Release 1.0 in this folder (`PDRs/`) or `Python`, the same `maniZL` equations solved in
Python (`tools/zlres.py`, `tools/ptc.py`; section 7a), with unity Lewis numbers, 1 atm, 300 K streams, and air as
oxidizer.  All numbers below are in the JSON/CSV tables of `results/` (`README.md`, "Result files", explains their
names).  The figures are in the paper's `../figures` folder as PDF and 1200 dpi PNG, under the names the papers use
(`PDRs_*`), drawn in the style of the paper's figures (notes at the end).  The text refers to each figure by the name of its data in `results/` (`results/P1_edges_vs_R_finest_grids.*` is `../figures/PDRs_P1_edges.*`; `README.md` maps the names).
The run directories are in `run_archives/`.

The main changes since the previous version follow.

* **The 1.008 chi_E of the methane branch end is explained** (section 7c).  It was a straight line through the ends
  at R = 0.3 and 1, extrapolated to R -> 0.  Scanned down to R = 0 itself, the branch ends at the one-dimensional
  limit there (0.9997 chi_E on 25 x 61 points and 1.0006 on 25 x 123; on the column just rich of Zst, which both Z grids have, 0.9994 and 1.0006 chi_E on 25 Z points and 0.9981 on 51), .  On 25 Z points, chi_ext(R) is not linear in R.  It rises as soon as
  chi_LL is switched on, passes chi_E between R = 0.003 and 0.01, levels off at about 1.005 chi_E for R = 0.1-0.3,
  and falls below chi_E from R ~ 1 on, so the line through R = 0.3 and 1 overshoots R = 0.  The rise, up to 0.5% of chi_E, is the same on 61 and 123 Lambda points (+0.0024 and +0.0025 chi_E from R = 0 to 0.03).  The rise comes from chi_LL heating the rows of the window near the turning point through diffusion in Lambda, not from the explicit term of mdot_L.
  That rise does not survive halving the Z intervals, though.  On 51 Z points, the end at R = 0.1 lies within 0.0016 chi_E of the R = 0 value, both for the window at Zst (about 1.0194 and 1.0197 chi_E at R = 0 and 0.1) and on the column just rich of Zst (0.9981 and 0.9965).  On that grid, the window at Zst also ends 2% past chi_E at both R, because the burning window closes at different chi_ZZ on different Z columns (near chi_E on the column just rich of Zst, on both Z grids; past it on those lean of it) and the window at Zst is interpolated between two of them.  So the R -> 0 limit is the one-dimensional one and the 1.008 an artifact of the straight line, but whether chi_LL moves the end past chi_E at small R at all is below what these grids resolve, and for R >~ 1, chi_LL moves the end below chi_E (25 Z points).
* **P1 is converged in the grid** (sections 3a, 7b, 12).  All a = 0 cases were recomputed on three nested Lambda grids
  (hydrogen 91, 183, and 367 points; methane 61, 123, and 247) and at R = 0, with a check on a Z grid with each interval halved (hydrogen 83 points, methane 51).  The displacement of the extinction-side edge from the R = 0
  position is linear in chi_LL for small chi_LL in all three systems (local log-slopes 0.94-1.02), converged to
  0.05-3% (for methane, whose three grids are not monotone, between the two finest grids; the 61-point values are
  6-8% lower).  For the diluted hydrogen, converged at all R, the slope then falls continuously (0.83, 0.62, and
  0.34 up to R = 3) and passes 2/5 near R = 1.4 (eps_Pi ~ 0.09) without settling there.  The large-R values of the
  other two systems (Zst = 0.055 at R = 10, with R = 3 converged on the two finer grids only; methane at R >= 1,
  where at R = 3 only the total converges) do not converge, because there the edge crosses a knot of the interpolated
  reference, where the explicit term chi_LL/2 c_LL/c_L of mdot_L is discontinuous (section 8).
* **The other computations on the finer grids** (sections 3b, 4, 5, 7c-7e).  These are the hydrogen alignment cases (P2, P5)
  on 41 x 183 points and the extinction scans on 41 x 183, and for methane, the alignment cases on 25 x 123 and the
  extinction scans on 25 x 61, 25 x 123, and 51 x 61.  P2 and P5 do not change.  Of the 57 hydrogen slopes, 56 keep their
  sign on 183 points, and the one that does not is not a converged change (section 4).  For methane on 25 x 123 points, the upper edge moves against the prediction in 14 of the 15 slopes with a nonzero prediction, the lower edge with it in 5 of 6, and OH and H incline the predicted way in all 32 fits.
* **A faster `Python`, now also for hydrogen** (section 13).  The linear solver is MKL PARDISO (factorizations 8 times
  faster than with SuperLU on one core, 16 on two, at a third of the memory) and the Jacobian recomputes the rates only at the perturbed
  nodes (3 times faster), so a 25 x 61 methane case takes 2 min instead of 19 and 25 x 247 points fit in 3.5 GB.
  The hydrogen cases on the finer grids are converged by `Python` first and then by `PDRs`, in 0-2 KINSOL iterations
  for 49 of the 50 cases computed that way (the a = 0 cases of Zst = 0.055 at R = 0.3-10 and the diluted hydrogen at R = 0.03
  on 183 points were computed by `PDRs` alone, in 5-30 iterations), and R = 0.01 (diluted hydrogen) and R = 0 now converge.
* **Cost** (section 13, `results/solver_cost_time_memory.*`), with the wall time, CPU time, peak memory, and iterations of each solve.
* **Edges are located by a cubic** through the four nodes around the zero of mdot_L instead of linearly (section 12).

## Summary

| prediction (paper) | test | outcome |
|---|---|---|
| P1 - chi_LL extends burning past the 1-D extinction limit, over a range in Lambda ~ chi_LL^(2/5) | NLR `maniZL` at fixed chi_ZZ^st, giving the window at Zst for R = chi_LL/chi_ZZ = 0-10 (both hydrogen systems) and 0-30 (methane) on three nested Lambda grids, and the end of the burning branch chi_ext(R) by continuation in chi_ZZ | the sign, not the exponent.  Below the limit, the extinction-side (lower) edge moves past the progress-variable value of the middle-branch 1-D manifold solution, in proportion to chi_LL for small chi_LL, with converged local log-slopes 0.97-1.01 at Zst = 0.055 (R = 0.03-1), 0.94-0.96 for the diluted hydrogen (R = 0.01-0.1), and 1.00-1.02 for methane (R = 0.01-0.3).  For the diluted hydrogen, the paper's gamma ~ 0 system and converged at all R, the slope then falls continuously, 0.83, 0.62, and 0.34 between R = 0.1, 0.3, 1, and 3, and passes 2/5 near R = 1.4 (eps_Pi ~ 0.09) on the way to the closing of the window at R ~ 8.35; the paper's reduced equation gives 0.387-0.394 over the same eps_Pi.  The large-R slopes of Zst = 0.055 and methane (0.36 at R = 3-10, 0.30 at R = 1-3) are not converged, because the edge there crosses a knot of the interpolated reference.  At the limit, the methane branch ends at chi_E at R = 0 (0.9997 and 1.0006 chi_E on 25 x 61 and 25 x 123 points), past it by up to 0.5% for R = 0.01-0.3 (P1's sign; the rise from R = 0 to 0.03 is the same on both Lambda grids; on 51 Z points, though, R = 0.1 ends within 0.0016 chi_E of R = 0, so the rise is not converged in Z) and before it from R ~ 1 on (0.9985 and 0.9878 chi_E at R = 1 and 3), so the 1.008 of the previous version came from a straight line through R = 0.3 and 1, across that maximum.  The hydrogen branches end before chi_E at each R scanned (at 0.9983, 0.9971, and 0.9942 chi_E for Zst = 0.055 at R = 0.3, 1, and 3 on 41 x 183 points, and at 0.74-0.81 chi_E for the diluted hydrogen, where the sink edge leaves the 1-D manifold solution), moving to lower chi_ZZ roughly in proportion to chi_LL beyond R ~ 0.3 |
| P2 - the reaction layer inclines along dLambda/dZ = chi_ZL/chi_ZZ; tanh alignment gives a chevron | 8 aligned NLR solutions per system (constant a = +-0.5, tanh s = +-1; R = 1 and 10 at Zst = 0.055 and for methane, R = 1 and 3 for the diluted hydrogen), hydrogen on 41 x 183, methane on 25 x 123 | partly.  The upper edge of the burning window moves against the prediction in all 30 hydrogen slopes, and the explicit cross-diffusion term of the pinned reference accounts for it (43-126% of each slope).  The lower edge moves the predicted way in 11 of 11 slopes at Zst = 0.055 and 12 of 16 for the diluted hydrogen.  OH and H incline the predicted way on the lean side at Zst = 0.055 (16 of 16 fits, 14-44% of chi_ZL/chi_ZZ) and on both sides for the diluted hydrogen (32 of 32, 8-73%).  For methane (25 x 123, `Python`), the upper edge moves against the prediction in 14 of the 15 slopes with a nonzero prediction (the direct term with the measured sign in all 16), the lower edge with it in 5 of 6, and OH and H incline the predicted way in 32 of 32 fits |
| P4 - mdot_L is slaved to the reference; peak at Lambda = 1 - 1/beta, saturation at large chi_LL (not ~ sqrt(chi_LL)) | `maniL` at Zst, chi_LL = 1 to 1e6 1/s | no sqrt growth.  The peak falls from ~7e3 to ~1e2 1/s and climbs back toward the all-linear limit (399 1/s at Lambda = 0.70).  Lambda = 0.70 implies beta ~ 3.3, below the paper's 5-10 |
| P5 - temperature nearly insensitive to alignment, radicals strongly sensitive | the same 24 NLR cases; 4 release-reference cases | confirmed.  T changes 1.4-3.1% at Zst = 0.055 and 0.3-0.6% for the diluted hydrogen, and OH and H 4-19% and 7-33%, that is, 2.6-11 and 19-48 times more than T.  For methane (25 x 123), T changes 0.6-2.1%, OH 3.2-12%, and H 6.5-24% (3.9-16 times T) |
| P5b and P5c - no advective displacement of the burning limit at gamma = 0; odd in a for gamma ~ 0.9 | shift of the window edges at Zst, constant a = +-0.5, all three systems | P5b holds for the lower (extinction-side) edge.  At R = 1, the edge moves by 0.004 and 0.001 for gamma = 0.011, against 0.049 and 0.039 for gamma = 0.89, where it is odd in a to 24% (P5c).  The upper edge moves at both gamma by the same order (0.004-0.031), through the cross-diffusion term of the pinned reference, which the paper's inner problem does not contain.  For methane (gamma = 0.89, 25 x 123) at R = 1, the lower edge moves by -0.016 and +0.021, odd in a to 28% (5% on 25 x 25) |
| (new) release linear reference | diluted hydrogen, chi_ZZ = 0.83 chi_E | mdot_L < 0 along the whole Zst column for each chi_LL, from the equilibrium cusp inherited by Y_ref = Lambda Y_eq.  The nonlinear reference is necessary, not only convenient |
| (new) R -> 0 limit of the 2-D manifold | the window at Zst at R = 0 (no diffusion in Lambda) on each grid, all three systems | the lower edge of the window (a source of the Lambda-advection) reproduces the 1-D manifold solution to within 1.5e-4 on each Lambda grid (3e-7 at Zst = 0.055, whose family has a solution at the chi_ZZ of the computations, and 3.4e-3 on the 51-point Z grid of methane, whose nearest solutions are farther away).  The upper edge (a sink) does not, not even in the limit of the grid (about +0.005, -0.031, and +0.016 from the progress-variable value of the 1-D manifold solution), and for the diluted hydrogen, this ends the two-dimensional burning branch at 0.74-0.81 chi_E instead of chi_E (sections 3b, 8, 12) |
| (new) grid convergence | nested Lambda grids, computations at R = 0, a halved Z grid (section 12) | P1 below the limit converged to 0.05-3% in Lambda where the edge does not cross a knot of the reference (for methane, between the two finest grids, with the 61-point values 6-8% lower); halving the Z intervals changes the hydrogen displacements by 3-6% and the methane ones by about 45%, through the explicit term (without it, by 4-6%); P2 and P5 unchanged on the finer grids; the branch ends of Zst = 0.055 within 0.0015 chi_E, those of the diluted hydrogen 0.007-0.012 chi_E lower; the methane 1-D manifold solutions themselves need more Z points (chi_E 26.69 1/s on 25 points, 28.13 on 51) |

## 1. Systems, 1-D manifold solutions, and the nonlinear reference

| system | fuel stream (mass) | Zst | gamma = 1 - 2 Zst | chi_E [1/s] | turning-point value lambda_E | 2-D computations at chi_ZZ^st |
|---|---|---|---|---|---|---|
| diluted hydrogen | 3% H2, 97% N2 | 0.4945 | 0.011 | 1201.1 | 0.658 | 500 1/s (0.42 chi_E) |
| Zst = 0.055 hydrogen | 50% H2, 50% N2 | 0.0554 | 0.889 | 513.48 | 0.566 | 426 1/s (0.83 chi_E) |
| methane/air | CH4 | 0.0552 | 0.890 | 26.68 (25-point grid; 28.12 on 51, 28.61 on 199 points) | 0.842 (0.867 with H2O as the reference) | 22.1 1/s (0.83 chi_E) |

For hydrogen, `UCSD_H2_reduced.yaml` was converted to `PDRs` format (`tools/mech2pdrs.py`; rates
and equilibria checked against Cantera with `tools/ratecheck/`).  For methane, GRI-Mech
3.0 (added to `Mechanism/`) gives the S-curve on 199 points, and the two-dimensional computations use
GRI-Mech 3.0 without nitrogen chemistry (36 species, 219 reactions,
`tools/make_gri30_nonox.py`), which moves the extinction limit of the 25-point 1-D manifold solution
from 26.66 to 26.68 1/s.  `results/S-curves_1D_manifolds.*` shows the upper and middle branches of the
three families.  The grids (interior points, Z x Lambda) are 41 x 91 for the hydrogen computations, clustered around Zst in Z (Delta Z from 0.004 at Zst = 0.055, 0.015 for the diluted
hydrogen) and in Lambda around the burning window (Delta Lambda = 0.004-0.006 over
0.45-0.65 and 0.54-0.74, up to 0.03 elsewhere), and 25 x 25 and 25 x 61 for methane (section 7).  This
version adds nested grids with each Lambda interval halved once and twice (41 x 183 and 41 x 367,
25 x 123 and 25 x 247) and with the Z intervals halved (83 x 91 and 51 x 61), described in section 12.

The release implements only the linear reference, Y_ref = Lambda Y_eq.  The paper
assumes the nonlinear reference (NLR) of Novoselov et al. (2021), imposed here through
the start profile (`maniZL` does not change the reference variable; `README.md`).


## 2. No burning window at Zst with the release (linear) reference

`results/linear_reference_fields_H2-diluted_chi1000.*`, `results/linear_reference_sweep_H2-diluted_chi1000.*`.  Diluted hydrogen,
chi_ZZ = 1000 1/s (0.83 chi_E), 41 x 49 grid, R = chi_LL/chi_ZZ = 0.001 to 10.

* mdot_L/rho on the grid column nearest Zst is negative over the whole Lambda
  range for each R, between -2.6e3 and -1.26e5 1/s, while 86-93% of the
  manifold as a whole has mdot_L > 0.
* The cause is the reference itself.  Y_ref = Lambda Y_eq(Z) has the cusp of the
  equilibrium profile at Zst, so chi_ZZ/2 d2Y_ref/dZ2 is a large negative spike
  there, and mdot_L, which is set pointwise by the reference-species budget,
  inherits the spike.  The nonlinear reference, smooth at Zst by construction, removes the spike.
* In `linear_reference_fields_H2-diluted_chi1000`, the black lines are the mdot_L = 0 contours (solid) and Zst
  (dotted).  With a = 0, the two solid lines next to Zst bound that negative strip, and the
  curve at the bottom of the left and middle panels of the top row bounds a nearly frozen region on the lean side
  at small Lambda where mdot_L/rho is slightly negative (-0.2 to -0.6 1/s, against
  1e3 1/s in the burning region).  With a = +0.5, the negative
  region extends over the rich side (one line, on the lean edge of the strip), with
  a = -0.5 over the lean side, and with tanh s = -1 mdot_L <= 0 everywhere, so no line is
  drawn.  No burning window crosses Zst, so there is no inclination curve in this figure.

So the paper's premise that Lambda is homogeneous in an asymptotically
nonpremixed flame matters quantitatively.  The mdot_L magnitudes the paper takes
from Mueller (2020) (Figs. 9-10 of that paper, computed with the linear reference) come
from a different reference than the one analyzed.


## 3. P1 - progress-variable dissipation and the extinction limit

The paper's test is to sweep chi_LL at fixed chi_ZZ^st and read the log-log slope (2/5) of
the extent of burning past the one-dimensional limit.  Section 3a does that below the
extinction limit; section 3b follows the end of the burning branch itself.  Methane is in sections 7b and 7c, and the grid convergence
in section 12.


### 3a. The window at Zst against R, below the limit

`results/P1_edges_vs_R_finest_grids.*` (367 points), `results/P1_grid_convergence.*` (all grids; section 12).  The edges of the
burning window (mdot_L > 0) at Zst are the zeros of mdot_L/rho on the Zst column.  The paper's measure of P1 is
the extent of burning past the one-dimensional limit on the extinction side, lambda_m - Lambda_m(R), with
lambda_m the progress-variable value of the steady middle-branch 1-D manifold solution at the same chi_ZZ.  Each case is now
computed on three nested Lambda grids (91, 183, and 367 points, each halving all intervals of the one before) and also at
R = 0, with no diffusion in Lambda.  That gives a second measure, the displacement of the lower edge from the R = 0
position on the same grid, Lambda_m(0) - Lambda_m(R), which isolates the effect of chi_LL.  At R = 0, the lower edge
sits at lambda_m, 3.4e-6, 8.9e-7, and 2.5e-7 below it on the three grids at Zst = 0.055 (the family has a solution at
426 1/s) and 9.9e-5, 7.7e-5, and 7.0e-5 below it for the diluted hydrogen (solutions at 383 and 576 1/s, with the
reference interpolated between them), so the two measures differ only by these offsets.

**Zst = 0.055** (426 1/s, 0.83 chi_E; lambda_m = 0.43751)

| R | displacement Lambda_m(0) - Lambda_m(R) on 91 \| 183 \| 367 points | grid-converged | local log-slope | lambda_m - Lambda_m (367 points) |
|---|---|---|---|---|
| 0.03 | 6.42e-5 \| 6.09e-5 \| 6.07e-5 | 6.07e-5 +- 2.90e-8 | - | 6.09e-5 |
| 0.1 | 2.13e-4 \| 1.99e-4 \| 1.97e-4 | 1.96e-4 +- 7.84e-7 | 0.97 | 1.97e-4 |
| 0.3 | 6.43e-4 \| 5.93e-4 \| 5.76e-4 | 5.67e-4 +- 1.08e-5 | 0.97 (0.95-0.99) | 5.76e-4 |
| 1 | 2.23e-3 \| 2.04e-3 \| 1.96e-3 | 1.92e-3 +- 6.06e-5 | 1.01 (0.97-1.05) | 1.96e-3 |
| 3 | 7.14e-3 \| 7.64e-3 \| 7.52e-3 | 7.52e-3 +- 1.21e-4 (two finest grids) | 1.24 (1.20-1.29) | 7.52e-3 |
| 10 | 1.28e-2 \| 1.23e-2 \| 1.16e-2 | 1.16e-2 +- 6.70e-4 (not converged) | 0.36 (0.30-0.42) | 1.16e-2 |

**Diluted hydrogen** (500 1/s, 0.42 chi_E; lambda_m = 0.50910)

| R | displacement Lambda_m(0) - Lambda_m(R) on 91 \| 183 \| 367 points | grid-converged | local log-slope | lambda_m - Lambda_m (367 points) |
|---|---|---|---|---|
| 0.01 | 6.07e-4 \| 5.92e-4 \| - | 5.92e-4 +- 1.49e-5 (two grids) | - | - |
| 0.03 | 1.76e-3 \| 1.74e-3 \| 1.72e-3 | 1.70e-3 +- 2.29e-5 | 0.96 (0.93-1.00) | 1.79e-3 |
| 0.1 | 5.30e-3 \| 5.28e-3 \| 5.27e-3 | 5.27e-3 +- 1.50e-5 (two finest grids) | 0.94 (0.92-0.95) | 5.34e-3 |
| 0.3 | 1.31e-2 \| 1.31e-2 \| 1.31e-2 | 1.31e-2 +- 7.45e-6 (two finest grids) | 0.83 | 1.32e-2 |
| 1 | 2.77e-2 \| 2.76e-2 \| 2.76e-2 | 2.76e-2 +- 1.98e-5 (two finest grids) | 0.62 | 2.77e-2 |
| 3 | 4.14e-2 \| 4.10e-2 \| 4.08e-2 | 4.03e-2 +- 5.45e-4 | 0.34 (0.33-0.36) | 4.08e-2 |

("Grid-converged" means Richardson extrapolation from the three grids, with the GCI, where they converge monotonically
with an observed order above 0.5, and otherwise the finest value, with the change between the two finest grids as the
uncertainty (section 12 gives the largest change between any two grids instead).  The local log-slope is from the
previous R, with the range the uncertainties allow.)

* **The results are converged in the grid up to R = 1 at Zst = 0.055 and at all R for the diluted hydrogen.**  At
  Zst = 0.055, the three grids converge monotonically (observed orders 1.3-3.6), and the extrapolated displacements are
  known to 0.05-3%.  For the diluted hydrogen, the displacements change by less than 1.4% between grids at each R
  (0.06-0.4% at R = 0.1-1, and 2.5% between the two grids at R = 0.01), too little for a meaningful order (0.35-0.8
  where the values are monotone).  The 91-point extents of the previous version were 16-19% too large at Zst = 0.055
  (2.35e-4, 6.73e-4, and 2.27e-3 at R = 0.1-1, against 1.97e-4, 5.76e-4, and 1.96e-3 on 367 points), half of the excess
  at R = 0.1 and most of it at R = 1 from the grid and the rest from locating the edge by linear interpolation between
  nodes (section 12), and they were 1-8% too large for the diluted hydrogen.  Halving the Z intervals (83 x 91 against
  41 x 91 points, section 12) changes the displacements by 2.9-6.2% at R = 0.3 and 1, by +6.2% and +2.9% at
  Zst = 0.055 (all but 1.0% and 2.1% of it the explicit term, which the 83-point grid hardly has) and by +3.3% and
  +5.8% for the diluted hydrogen (more than the Lambda-grid error, with the local slope between R = 0.3 and 1 going from
  0.62 to 0.64).
* **For small chi_LL, the displacement is linear in chi_LL** in both systems, with local log-slopes 0.97, 0.97, and 1.01
  at Zst = 0.055 (R = 0.03-1; Lambda_m(0) - Lambda_m = 1.9e-3 to 2.0e-3 R), and 0.96 and 0.94 for the diluted
  hydrogen (R = 0.01-0.1; about 0.06 R), where R = 0.01 now converges (continued from R = 0.03 on the same grid,
  section 8).  This is the response of a regular edge.  chi_LL adds an O(chi_LL) term to mdot_L at a point where
  dmdot_L/dLambda is finite, and the edge moves by that term divided by the slope.
* **For the diluted hydrogen, the slope then falls continuously**, to 0.83, 0.62, and 0.34 between R = 0.1, 0.3, 1, and 3
  (to +-0.01), on the way to R ~ 8.35, where the window closes (section 3b).  The slope passes 2/5 at about R = 1.4
  (eps_Pi = 0.065 R ~ 0.09, section 11; each slope placed at the geometric middle of the interval) and keeps
  falling, so 2/5 is a value the slope passes through, not a regime the slope settles in.  Over eps_Pi = 2e-3 to 0.19
  (R = 0.03-3), the paper's reduced equation gives 0.387-0.394 (Fig. 6 of the paper), while the computed slope goes from
  0.96 to 0.34 over the same range and moves away from 2/5 as chi_LL decreases.
* **Zst = 0.055 at R = 10 is not converged, and the cause is the reference, not chi_LL.**  The explicit term
  chi_LL/2 c_LL/c_L of mdot_L vanishes at Zst (c is linear in Lambda there, by the construction of the reference), but not on the grid
  columns on either side, between which the window at Zst is interpolated (Z = 0.0525 and 0.0568).  On those columns,
  the reference, a monotone cubic in Lambda through the progress-variable values of the solutions in the family, has a step in c_LL at each of these values, and the explicit term changes abruptly with the step, by an amount proportional to chi_LL (`results/P1_reference_knots.json`).
  Between R = 3 and 10, the lower edge (0.4300 and 0.4259 on 367 points) crosses the progress-variable value of the solution at 412.9 1/s, Lambda = 0.4278, where the term has a step of -17 R 1/s.  At R = 10, the displacement changes by 4% and 5% per
  refinement (1.28e-2, 1.23e-2, 1.16e-2), and the local slope between R = 3 and 10, 0.36, is that of an edge crossing
  a step in mdot_L, not a property of chi_LL.  At R = 3, the two finer grids agree to 1.6% (7.64e-3 and 7.52e-3; the
  91-point value, 7.14e-3, is off the other way, with the edge 0.4 cells above the knot), so R = 3 is converged on the two
  finer grids only; the slope between R = 1 and 3 is 1.24 (1.19 for the part that is not the explicit term).  For the diluted hydrogen, the term is zero at all R, because a grid column lies 5e-4 from Zst, where the reference is linear in Lambda.  At small R, the explicit term carries
  -12% of the displacement at Zst = 0.055 (on 183 and 367 points; -5% on 91, where the step at the solution at 426 1/s, Lambda = lambda_m, is smeared over more of the edge).  The rest, the response of the species and
  temperature to diffusion in Lambda through w_c, is linear in chi_LL by itself (2.2e-3 R).  This part is not yet
  converged by itself, though.  It changes by 0.4-0.6% per halving at R = 0.1 and by 2-3.4% at R = 0.3 and 1,
  without slowing (only at R = 0.03 does it converge, to 0.14%), while the total converges because the explicit
  term changes the other way.
* So the extension of burning past the one-dimensional limit is there in both systems, and with the grid converged, the exponent is 1 for small chi_LL, not 2/5.  Smaller exponents appear only toward the end of the
  diluted hydrogen's window, where the slope falls through 2/5 without stopping, and at Zst = 0.055 only where the
  edge crosses a knot of the reference (R = 3-10).  The paper expects the 2/5 law at small chi_LL (small eps_Pi), which is where
  the computed slope is closest to 1.

### 3b. The end of the burning branch

`results/branch_end_scans_all_systems.*`, `results/branch_end_by_grid.json`.  From the solution at the chi_ZZ of the computations, chi_ZZ was raised at fixed R
(`tools/fold_scan.py`) until the burning window at Zst closed, then bisected.  The burning margin m* (the largest
mdot_L/rho on the Zst column in the band around the turning-point value lambda_E) falls linearly with chi_ZZ through zero, so chi_ext is
where m* = 0, interpolated between the bracketing solutions.  This version repeats the scans on 41 x 183 points
(Zst = 0.055 at R = 0.3, 1, and 3; the diluted hydrogen at R = 0.1, 0.3, and 1), each solve with `PDRs` from the
previous one, as before.  A scan at R = 0 with `PDRs` did not get past the first step (section 9); the methane scans
of section 7c, made with `Python`, include R = 0.  For the diluted hydrogen, the end was also found by raising
R at chi_ZZ = 500 1/s (R = 8.35, bracket 8.25-8.5, 41 x 91 points).

| system | R | chi_ext/chi_E, 41 x 91 | chi_ext/chi_E, 41 x 183 | bracket on 183 points [1/s] |
|---|---|---|---|---|
| Zst = 0.055 (chi_E = 513.5 1/s) | 0.3 | 0.9986 | 0.9983 | 512.5-513.8 |
|  | 1 | 0.9970 | 0.9971 | 511.2-512.5 |
|  | 3 | 0.9927 | 0.9942 | 510.0-511.2 |
| diluted H2 (chi_E = 1201 1/s) | 0.03 | 0.7899 | - | - |
|  | 0.1 | 0.7923 | 0.7808 | 937.5-939.1 |
|  | 0.3 | 0.8092 | 0.7969 | 956.2-957.8 |
|  | 1 | 0.7475 | 0.7403 | 889.1-890.6 |

`results/branch_end_scans_all_systems.json` also lists, for each solve, the window at Zst beside the progress-variable values of the steady 1-D manifold solutions at
the same chi_ZZ ("edges").

* **Zst = 0.055.**  Near R = 0, the two-dimensional branch ends close to the one-dimensional limit (0.9983 chi_E at R = 0.3 on 183 points, 0.9986 on 91), and at R = 0.3, both edges stay within 0.013 of the values lambda_m and lambda_u of the 1-D manifold solutions up to 510 1/s (0.993 chi_E; 91 points).  chi_LL moves the end to lower chi_ZZ, to 0.9971 and 0.9942 chi_E at R = 1 and 3 on 183 points (0.9970 and 0.9927 on 91), a shift from R = 0.3 that grows about in proportion to R (log-slope 1.1 between R = 1 and 3; 1.2 on 91 points).  The Lambda grid moves these ends by at most 0.0015 chi_E.  Unlike methane (section 7c), the end does not rise past chi_E at R = 0.3.
* **Diluted hydrogen.**  The branch ends at 0.74-0.81 chi_E, where the one-dimensional window at Zst is still 0.17 wide
  ([0.572, 0.747] at 950 1/s).  On 183 points, the branch ends at a lower chi_ZZ than on 91, by 0.007-0.012 chi_E, because the
  window closes from above, and the upper (sink) edge sits farther below the upper-branch value lambda_u on the finer grid
  (at R = 0 and 500 1/s, 0.011 below it on 91 points, 0.021 on 183, and 0.026 on 367; section 12).  The lower (source)
  edge stays within 0.002 (R = 0.03) and 0.0055 (R = 0.1) of the middle-branch value lambda_m up to 900 1/s, while the
  upper edge falls away from lambda_u as chi_ZZ grows (0.012, 0.025, 0.044, 0.073, and 0.115 below it at 500, 600, 700,
  800, and 900 1/s, at R = 0.03 on 91 points).  Between R = 0.03 and 0.3, the gap shrinks as R grows, so the end
  does not approach chi_E as R -> 0.  Past R = 0.3, the end moves to lower chi_ZZ, to 0.74 chi_E at R = 1 and to 500 1/s
  (0.42 chi_E) at R = 8.35.
* So at the end of the branch, chi_LL works against P1 in both hydrogen systems.  chi_LL brings extinction forward,
  roughly in proportion to chi_LL, instead of extending burning past the limit as chi_LL^(2/5).  The one increase, for the diluted
  hydrogen from 0.79 chi_E at R = 0.03-0.1 to 0.81 at R = 0.3 on 91 points (0.78 -> 0.80 between R = 0.1 and 0.3 on
  183), comes with the sink-edge gap closing as chi_LL grows.  For
  that system, the end of the two-dimensional branch is set by the upper edge leaving the 1-D manifold solution, not by
  the turning point of the family of 1-D manifold solutions.  Methane behaves differently for R <= 0.3 (section 7c).

## 4. P2 - inclination of the reaction layer (constant a and tanh chevron)

`results/P2_fields_const_a_<sys>.*`, `results/P2_fields_tanh_<sys>.*`, `results/P2_edge_shift_<sys>.*`,
`results/P2_edge_slopes_<sys>.csv`, `results/P2_chevron_<sys>.json`, `results/P2_direct_term_budget_<sys>.json`,
`results/P2_species_shear_<sys>.json`, with <sys> = H2-Zst0.055_41x183 and H2-diluted_41x183, hold the eight aligned
cases of each system on 41 x 183 points (`Python`, then `PDRs`, from the 91-point solutions of the previous version,
whose slopes and fitted inclinations are kept as `P2_edge_slopes_*_41x91.csv` and `P2_species_shear_*_41x91.*`).  Each aligned solution is continued from the a = 0 solution with the same
reference.  The two edges of the burning window (mdot_L = 0) are tracked along Z and compared with the a = 0 edges;
the tables give the slope of the displacement, fitted over Zst < Z <= Zst + 0.06 (rich side, Zst = 0.055; the lean
side spans only 0.055 in Z and is in the CSV files) or over 0.15 on each side (diluted hydrogen).  On 183 points,
50 of the 57 slopes change by less than 0.1 from their 91-point values, the largest relative changes are 10-25% (the
steep lean-side upper-edge slopes at Zst = 0.055 and R = 10, and two diluted-hydrogen slopes at R = 3), and all but
one keep their sign (below).

**Zst = 0.055 hydrogen** (gamma = 0.89, chi_ZZ = 426 1/s), rich side

| R | alignment | edge | measured | direct cross term of the reference | paper, chi_ZL/chi_ZZ |
|---|---|---|---|---|---|
| 1 | a = +0.5 | lower | +0.92 | +0.73 | +0.35 |
| 1 | a = +0.5 | upper | -0.26 | -0.21 | +0.32 |
| 1 | a = -0.5 | lower | -0.75 | -0.66 | -0.35 |
| 1 | a = -0.5 | upper | +0.28 | +0.22 | -0.32 |
| 1 | tanh s = +1 | lower | -0.45 | -0.41 | -0.48 |
| 1 | tanh s = +1 | upper | +0.27 | +0.23 | -0.44 |
| 1 | tanh s = -1 | lower | +0.56 | +0.47 | +0.48 |
| 1 | tanh s = -1 | upper | -0.52 | -0.32 | +0.44 |
| 10 | a = +0.5 | lower | +4.33 | +2.80 | +1.07 |
| 10 | a = +0.5 | upper | -1.49 | -1.08 | +1.09 |
| 10 | a = -0.5 | lower | -1.98 | -1.76 | -1.01 |
| 10 | a = -0.5 | upper | +1.04 | +1.11 | -1.04 |
| 10 | tanh s = +1 | lower | -1.77 | -1.66 | -1.54 |
| 10 | tanh s = +1 | upper | +1.34 | +1.03 | -1.44 |
| 10 | tanh s = -1 | lower | +1.01 | +0.12 | +1.35 |
| 10 | tanh s = -1 | upper | -1.91 | -0.83 | +1.25 |

**Diluted hydrogen** (gamma = 0.011, chi_ZZ = 500 1/s), lean | rich side

| R | alignment | edge | measured | direct cross term | paper |
|---|---|---|---|---|---|
| 1 | a = +0.5 | lower | -0.73 \| +0.81 | -0.78 \| +0.21 | +0.50 \| +0.49 |
| 1 | a = +0.5 | upper | -0.17 \| -0.44 | -0.18 \| -0.35 | +0.35 \| +0.37 |
| 1 | a = -0.5 | lower | -0.39 \| +1.23 | -0.01 \| +1.24 | -0.50 \| -0.49 |
| 1 | a = -0.5 | upper | +0.16 \| +0.26 | +0.19 \| +0.28 | -0.35 \| -0.37 |
| 1 | tanh s = +1 | lower | +0.15 \| -0.31 | -0.61 \| +0.10 | +0.38 \| -0.34 |
| 1 | tanh s = +1 | upper | -0.35 \| +0.36 | -0.38 \| +0.45 | +0.33 \| -0.40 |
| 1 | tanh s = -1 | lower | -0.99 \| +1.69 | +0.03 \| +0.24 | -0.42 \| +0.43 |
| 1 | tanh s = -1 | upper | +0.39 \| -0.64 | +0.39 \| -0.47 | -0.33 \| +0.36 |
| 3 | a = +0.5 | lower | -1.15 \| +0.80 | -0.40 \| +0.05 | +0.86 \| +0.85 |
| 3 | a = +0.5 | upper | -0.48 \| -0.84 | -0.49 \| -0.66 | +0.64 \| +0.67 |
| 3 | a = -0.5 | lower | -0.16 \| -0.33 | +0.26 \| +0.42 | -0.86 \| -0.86 |
| 3 | a = -0.5 | upper | +0.55 \| +0.69 | +0.50 \| +0.69 | -0.63 \| -0.70 |
| 3 | tanh s = +1 | lower | -0.27 \| -0.53 | -0.37 \| +0.35 | +0.48 \| -0.49 |
| 3 | tanh s = +1 | upper | -0.90 \| +0.83 | -0.91 \| +0.92 | +0.61 \| -0.76 |
| 3 | tanh s = -1 | lower | -0.12 \| +1.13 | +0.39 \| +0.03 | -0.57 \| +0.57 |
| 3 | tanh s = -1 | upper | +1.04 \| -0.60 | +0.89 \| -0.48 | -0.48 \| +0.45 |

(R = 10 has no burning window for the diluted hydrogen at this chi_ZZ, section 3b;
R = 3 is used instead.  For Zst = 0.055, R = 10, a = +0.5, the lower edge no longer
reaches Zst, where mdot_L > 0 from Lambda = 0 up to the upper edge, so the shift of the lower edge at Zst (section 5) is
not defined.)

* **The upper edge moves against the prediction in all cases, in both systems** (14 of 14
  slopes at Zst = 0.055, lean and rich, and 16 of 16 for the diluted hydrogen), and the
  explicit cross-diffusion term of the pinned reference reproduces the motion.  `maniZL`
  writes mdot_L = [w_c + chi_ZZ/2 c_ZZ + chi_ZL c_ZL + chi_LL/2 c_LL]/c_L for the
  reference variable c.  c is the same in an aligned solution and in the a = 0 base, and
  adding only chi_ZL c_ZL / c_L to the base mdot_L moves the upper edge by 43-117% of the
  measured slope at Zst = 0.055 and by 74-126% for the diluted hydrogen, with the same sign.  The completed square of the paper reorients the *other* species.  The reference
  variable cannot reorient, because it defines Lambda, and the mismatch goes into mdot_L.
* **The lower edge inclines the predicted way at Zst = 0.055** (11 of 11 slopes; on the
  rich side, 0.75-4 times the prediction, mostly through the same direct term, which gives 12-94% of
  the slope), **and in 12 of 16 slopes for the diluted hydrogen** (0.2-3.9 times the
  prediction), where the direct term does not account for the inclination.  For that flame, the reference is nearly
  symmetric about Zst, the cross derivative changes sign there, and the direct term has
  the measured sign in only 9 of the 16.  The one slope that changed with the grid, R = 1, a = -0.5 on the rich side
  (-0.44 on 91 points, +1.23 on 183), is not a converged change.  On 183 points, mdot_L has a second zero below the
  edge on those columns, and the tracker follows that zero (the direct term moves with it, +0.93 -> +1.24); on 91 points, the
  count was 13 of 16.  With the tanh model, the lower edge has the sign of the chevron in 6 of 6 slopes at
  Zst = 0.055 and 7 of 8 for the diluted hydrogen.
* So the band does not incline as a whole.  It opens on one side of Zst and closes on
  the other (constant a, Zst = 0.055); for the near-symmetric flame the lower edge forms
  a partial chevron while the upper edge follows the direct term.
* Do the species fields themselves incline?  Each field with alignment was fitted as the field without alignment
  displaced in Lambda by an amount linear in Z - Zst, phi_case(Z, Lambda) = phi_base(Z, Lambda - s - t (Z - Zst)), over
  the window (`results/P2_species_shear_<sys>.json`).  The slope t is the inclination dLambda/dZ of the field.
  - At Zst = 0.055, OH and H incline the predicted way on the lean side in all 16 fits, by
    14-44% of chi_ZL/chi_ZZ, while on the rich side, there is no consistent inclination (7 of 16 fits
    with the predicted sign, by at most 21%).
  - For the diluted hydrogen, OH and H incline the predicted way on **both** sides in all 32 fits,
    by 8-28% (lean) and 18-73% (rich) of chi_ZL/chi_ZZ.
  - Temperature hardly inclines (|t| <= 0.27 at Zst = 0.055 and <= 0.02 for the diluted
    hydrogen), and the reference variable cannot incline (t = 0).

## 5. P5 - what alignment changes; P5b and P5c at Zst

`results/P5_T_OH_H_response_<sys>.*` (<sys> = H2-Zst0.055_41x183, H2-diluted_41x183; the 91-point tables as `*_41x91`), `results/linear_reference_alignment_sensitivity_H2-diluted.json`.  The table gives the largest change relative to the a = 0 solution,
normalized by the a = 0 maximum (hydrogen on 41 x 183 points).

| reference, system | cases | T | OH | H |
|---|---|---|---|---|
| NLR, Zst = 0.055 | constant a, R = 1, 10 | 1.4-1.9% (33-46 K) | 4.2-9.0% | 10-18% |
| NLR, Zst = 0.055 | tanh, R = 1, 10 | 1.7-3.1% (39-73 K) | 5-10% | 13-33% |
| NLR, diluted H2 | constant a, R = 1, 3 | 0.3-0.6% (5-10 K) | 11-19% | 7-13% |
| NLR, diluted H2 | tanh, R = 1, 3 | 0.4-0.6% (6-10 K) | 7-18% | 8-14% |
| release, diluted H2 | constant a and tanh, R = 10 | < 0.08% (< 1.3 K) | 9-26% | 14-67% |

P5 holds in all cases.  Radicals respond many times more than temperature (OH 2.6-5.1 and
H 7-11 times more at Zst = 0.055), and most for the near-symmetric flame (OH 19-48 and
H 21-31 times more than T), in line with the 4% / 50% split the paper quotes from
Novoselov et al. (2021) for the same system.  From 91 to 183 points, the ranges move by up to 2 percentage points (for the diluted hydrogen with constant a, OH 9-17% ->
11-19% and H 6-11% -> 7-13%; at Zst = 0.055 with tanh, OH up to 8.8% -> 10.4%).

**P5b and P5c, the shift of the window at Zst** (`results/P5bc_edge_shift_at_Zst_all_systems.*`,
`results/P5bc_edge_shift_at_Zst_<sys>.csv`).  The paper predicts no advective displacement at
gamma = 0 (any alignment effect there is the geometric inclination) and a displacement
for gamma ~ 0.9, odd in a.

| | R | edge | a = +0.5 | a = -0.5 | tanh s = +1 | tanh s = -1 |
|---|---|---|---|---|---|---|
| Zst = 0.055 (gamma = 0.89) | 1 | lower | -0.049 | +0.039 | -0.007 | +0.007 |
|  | 1 | upper | +0.004 | -0.011 | -0.003 | +0.002 |
|  | 10 | lower | (no lower edge at Zst) | +0.122 | -0.016 | +0.040 |
|  | 10 | upper | +0.013 | -0.031 | +0.003 | -0.003 |
| diluted H2 (gamma = 0.011) | 1 | lower | +0.004 | -0.001 | -0.008 | +0.011 |
|  | 1 | upper | +0.009 | -0.010 | -0.001 | -0.000 |
|  | 3 | lower | +0.011 | -0.008 | -0.015 | +0.014 |
|  | 3 | upper | +0.019 | -0.020 | +0.001 | -0.002 |
| methane, 25 x 123 (gamma = 0.89) | 1 | lower | -0.016 | +0.021 | +0.000 | -0.000 |
|  | 1 | upper | +0.003 | -0.004 | -0.000 | +0.000 |
|  | 10 | lower | -0.141 | (no window at Zst) | +0.001 | -0.034 |
|  | 10 | upper | +0.012 | (no window at Zst) | -0.002 | -0.002 |

* **With constant a, P5b holds for the lower (extinction-side) edge.**  At R = 1, the edge moves by
  0.004 and 0.001 for the near-symmetric flame against 0.049 and 0.039 for gamma = 0.89,
  11 and 33 times less.  For gamma = 0.89, the shift is odd in a to 24% (P5c), and the
  direct cross term gives 78-88% of the shift.
* **The upper edge moves at both gamma**, by the same order (0.004-0.031) and with the
  sign of a.  For the near-symmetric flame, the shift is odd in a (to 14% at R = 1 and 7% at
  R = 3), and the direct cross term gives 60-72% of the shift.  At Zst = 0.055, the shift for a = -0.5 is 2.4-2.7 times that for
  a = +0.5.  This is not an advective displacement of the reaction layer but the cross-diffusion of the pinned
  reference, which is absent from the paper's inner problem.
* **With the tanh model**, a = 0 at Zst, so the direct term vanishes there, yet the lower edge
  moves at both gamma (by 0.007-0.040), odd in s.  This is a non-local response carried in from
  the aligned regions on either side, of the same size for gamma = 0.011 and 0.89 at
  R = 1 (0.008-0.011 against 0.007), so it is not the gamma-driven advection either.

## 6. P4 - mdot_L in the premixed limit (`maniL` at Zst)

`results/P4_maniL_peak_vs_chiLL.*`.  `maniL` (one-dimensional in Lambda, release reference, which
is the case the paper's P4 section analyzes), diluted hydrogen at Z = Zst.

| chi_LL [1/s] | 1 | 10 | 100 | 1e3 | 3e3 | 1e4 | 3e4 | 1e5 | 1e6 | all-linear limit |
|---|---|---|---|---|---|---|---|---|---|---|
| peak mdot_L/rho [1/s] | 6543 | 6770 | 7380 | 7258 | 4072 | 179 | 82 | 149 | 330 | 399 |
| Lambda of the peak | 0.72 | 0.715 | 0.705 | 0.68 | 0.705 | 0.72 | 0.815 | 0.80 | 0.72 | 0.70 |

* There is no sqrt(chi_LL) growth.  The peak is flat while chemistry dominates, collapses
  between 1e3 and 3e4 1/s, and then rises toward the value computed with Cantera
  for the all-linear state (all scalars linear in Lambda), which is the
  saturation the paper predicts.
* The peak sits at Lambda = 0.68-0.72 at both ends.  Read through the paper's
  Lambda = 1 - 1/beta, this is beta = 3.1-3.6, below the beta = 5-10 the paper
  assumes for this system (the "weakest quantitative link" of the paper).


## 7. Methane

GRI-Mech 3.0 without nitrogen chemistry (36 species) at chi_ZZ^st = 22.1 1/s (0.83 chi_E), with the
reference variable c = Y_CO2 + Y_CO + Y_H2O + Y_H2, because H2O alone exceeds the equilibrium value on the rich side of
the methane 1-D manifold solutions (Z >= 0.078), so no reference built on H2O rises monotonically to equilibrium (`README.md`,
"Nonlinear reference").  The previous version's results are `PDRs` (`maniZL`, KINSOL) solutions on 25 x 25 and
25 x 61 points (`runs/zl_nlr_floorL/ch4/` and `ch4f/` in `run_archives/runs_4_CH4_25x25.tar.xz` and `run_archives/runs_5_CH4_25x61_PDRs_25x121_python.tar.xz`).  This version's
finer grids, 25 x 123 and 25 x 247 (and 51 x 61 for the Z check), and the extinction scans of this version are solutions of `Python`
(`maniZL` in Python; section 7a), converged on the steady residual of `Python` to a scaled norm of 1e-8.  On the same 61-point
solutions, `Python` and `PDRs` differ by 1e-5 to 3e-5 in the extents for R = 0.03-3 and by 7e-5 at R = 10
(section 12).  On the 25 x 123 solution of `Python` at R = 1, the initial scaled residual of `PDRs` is 0.015, as small as
that of the 61-point starts that `PDRs` converged in 1-3 iterations (section 12).  The computations are in
`runs/zl_grid/ch4/` in `run_archives/runs_6_CH4_*.tar.xz`.

The progress-variable values of the steady 1-D manifold solutions at Zst, in this reference variable, are
lambda_m = 0.78255 (middle branch) and lambda_u = 0.87824 (upper branch) for the solutions of `PDRs` computed at
chi_ZZ^st = 22.1 1/s on the Z grid of the family (`runs/nlr_ch4n/members_chizz.json`), and 0.78251 and 0.87826 for
those of `Python` (`tools/flamelet1d.py`, `runs/zl_grid/ch4_flamelet1d_L61Z25.json`), against which the solutions of
`Python` are measured.  The solutions of the family are at other chi_ZZ (the nearest at 21.57 and 24.68 1/s), and
interpolating lambda_m between them is uncertain by about 1e-3, more than the displacements at small R, which is why
section 7b measures from the R = 0 solution.  The progress-variable value of the last upper-branch solution before the
turning point is 0.842 (0.867 with H2O).

### 7a. Why the attempts of the previous version stalled, and how they converge now

The eight attempts of the previous version (`runs/zl_nlr_floor/ch4` and `runs/zl_nlr_floorL/ch4_*`, kept in
`run_archives/runs_2_H2-Zst0.055_41x91_CH4-families.tar.xz`) started from states assembled from the steady 1-D manifold solutions and did not converge.  The scaled
residual of KINSOL started at 377-737 with the reduced mechanism and the reference used now (856 with H2O as the
reference, 2552 with the full mechanism, against 0.02-0.15 for the hydrogen computations), dominated by C1/C2 radicals
(CH2(S), CH2CHO, C2H, HCCO, CH3O, ...) far out of balance between the 1-D manifold solutions, and Newton lowered the
residual by a few percent per 2-minute iteration (23,125 unknowns, banded Jacobian of half-bandwidth 998 built from about
2,000 residual evaluations).  The pseudo-transient of `PDRs` advanced in steps of 1e-7 to 3e-6 s, because those radicals relax in 0.1-1 microsecond while
diffusion acts over about 70 microseconds on this grid.  KINSOL needs a start much closer to the solution than
the 1-D manifold solutions give, and a cheaper way to get there than the transient of `PDRs`.

They now converge in two steps.

1. `tools/zlres.py` is the `maniZL` residual in Python, `Python` (the terms of `maniZL_computerhs` and the
   constraint row of `FKFUN_ZL`, with maniZL's metrics, dissipation-rate profiles, and boundary rows) with
   Cantera's rates of the same mechanism.  To match `PDRs`, it uses the same atomic weights (C 12.01, N 14.01,
   O 16.00), the same gas constant in the density and in the activation energies, and the same raw (unnormalized) mass
   fractions, because the net rates of the fast radicals are small differences of large gross rates, and with the molar
   masses of Cantera alone, they are off by up to 2% on a converged 1-D manifold solution of `PDRs`.  `Python` reproduces
   the initial KINSOL norms of the two previous start profiles, 376.81 and 736.22, to 1e-4, and on converged 61-point
   solutions, the window at Zst differs from that of `PDRs` by less than 1e-4 in Lambda (`results/python_vs_PDRs_CH4_check.json`).
2. `tools/ptc.py` drives a start toward the steady solution in pseudo-time (implicit Euler on the transient
   equations of maniZL, which keep c fixed, with a sparse finite-difference Jacobian from a 3 x 3 coloring of
   the nodes, 333 residual evaluations instead of about 2,000, and SuperLU), switching to Newton on the steady
   residual when the state is close.  From the relaxed start of the last attempt, the scaled norm fell from 377 to
   6.6e-3 over a pseudo-time of 2.9 ms (11 min), and Newton took the norm to 3e-7.  `PDRs`, started from that state,
   converged by itself, with KINSOL norms 0.038 -> 7.6e-4 -> 2.8e-7 in two iterations (131 s).

Each other case is continued from a converged neighbor in `Python` (R by factors of about 3, then the
alignment cases from the a = 0 solution at the same R) and then converged by `PDRs`, in one to three KINSOL
iterations from initial norms of 0.002-0.05, 3-8 min per case on 25 x 25 and 13-17 min on 25 x 61
(`tools/ch4_sweep.py`, `tools/ch4_pdrs.py`; the 61-point cases start from the R = 0.1 solution moved onto that
grid by `tools/regrid_start.py`).  All of them converged except R = 0.03 on the 25-point grid, where the
pseudo-transient oscillated between scaled norms of 0.006 and 0.035 and was stopped after 9 min (twice; the
first try ended on a non-physical iterate).  On the 61-point grid, R = 0.03 converged.

The linear solver of `Python` is now MKL PARDISO, and the Jacobian recomputes the rates only at the perturbed nodes
(section 13), so `Python` now takes 1-5 min per case on 25 x 61 points instead of 10-25.

### 7b. P1 - the window at Zst against R

`results/P1_edges_vs_R_finest_grids.*` (bottom row, 25 x 247 points), `results/P1_grid_convergence.*`, section 12.  The a = 0 cases at
22.1 1/s were computed on 61, 123, and 247 Lambda points and at R = 0 with `Python` (on 61 points, the `PDRs` solutions
of the previous version agree with those of `Python` to 3e-5 in the extent; section 12).  As for hydrogen, the table gives
the displacement of the lower edge from the R = 0 position and the extent past lambda_m = 0.78251, the progress-variable
value of the middle-branch 1-D manifold solution of `Python` at 22.1 1/s (`tools/flamelet1d.py`).

| R | displacement Lambda_m(0) - Lambda_m(R) on 61 \| 123 \| 247 points | grid-converged | local log-slope | lambda_m - Lambda_m (247 points) |
|---|---|---|---|---|
| 0.01 | 2.71e-5 \| 2.92e-5 \| 2.89e-5 | 2.89e-5 +- 3.91e-7 (two finest grids) | - | 1.75e-4 |
| 0.03 | 8.18e-5 \| 8.84e-5 \| 8.73e-5 | 8.73e-5 +- 1.11e-6 (two finest grids) | 1.01 (0.98-1.03) | 2.33e-4 |
| 0.1 | 2.74e-4 \| 2.98e-4 \| 2.93e-4 | 2.93e-4 +- 5.55e-6 (two finest grids) | 1.00 (0.98-1.03) | 4.38e-4 |
| 0.3 | 8.28e-4 \| 9.21e-4 \| 8.99e-4 | 8.99e-4 +- 2.20e-5 (two finest grids) | 1.02 (0.98-1.06) | 1.05e-3 |
| 1 | 2.44e-3 \| 2.61e-3 \| 3.03e-3 | 3.03e-3 +- 4.24e-4 (not converged) | 1.01 (0.86-1.14) | 3.18e-3 |
| 3 | 4.63e-3 \| 4.34e-3 \| 4.24e-3 | 4.20e-3 +- 5.15e-5 | 0.30 (0.17-0.45) | 4.39e-3 |
| 10 | 8.12e-3 \| 6.67e-3 \| 5.57e-3 | 5.57e-3 +- 1.46e-3 (not converged) | 0.23 (-0.03-0.44) | 5.72e-3 |
| 30 | (merged with a second band) | - | - | 1.47e-1 |

* **As R -> 0, the lower edge reproduces the 1-D manifold solution.**  At R = 0, the edge is 1.5e-4 below lambda_m on
  123 and 247 points (9e-5 on 61), the offset of a reference interpolated between solutions at 21.57 and 24.68 1/s
  (section 12).  The upper edge does not reproduce lambda_u.  It sits 0.013-0.015 above lambda_u = 0.87826, and farther above it on finer grids (the
  source/sink asymmetry of section 8).
* **For small chi_LL, the displacement is linear in chi_LL**, as for both hydrogen systems, with local log-slopes 1.01,
  1.00, and 1.02 between R = 0.01, 0.03, 0.1, and 0.3 on 247 points (1.00-1.03 on each grid) and Lambda_m(0) - Lambda_m =
  (2.9-3.0)e-3 R.  The values on 123 and 247 points agree to 1.3-2.4%; those on 61 points are 6-8% lower.
* **For R >= 1, the values are set by a knot of the reference.**  At R = 1 and 10, the values do not converge (2.44e-3, 2.61e-3,
  and 3.03e-3 at R = 1; 8.1e-3, 6.7e-3, and 5.6e-3 at R = 10).  At R = 3, the total converges monotonically (4.63e-3,
  4.34e-3, 4.24e-3), but with the edge on the knot, and the parts of the total do not converge.  The part without the
  explicit term falls from 2.4e-3 to 1.7e-3 and 0.9e-3, while the explicit term grows by as much.  Between R = 1 and 3,
  the edge crosses the progress-variable value of the solution at 21.57 1/s, Lambda = 0.7782, where the explicit term has
  a step of +29.5 R 1/s on the columns beside Zst (section 12).  On 247 points, the edge is at 0.7793, 0.7781, and
  0.7768 at R = 1, 3, and 10.  The local slopes there (0.31 between
  R = 1 and 3 on 247 points, 0.46 on 123, 0.58 on 61) are not those of chi_LL alone, and the 0.78, 0.51, and 0.30 of
  the 121-point check of the previous version (R = 0.3-10) do not survive refinement either, with 1.01 at R = 0.3-1 on
  247 points.
* **Explicit term and Z grid.**  Zst lies between the columns Z = 0.0510 and 0.0563 of the 25-point Z grid, where c
  is curved in Lambda, and the explicit term carries +37% of the displacement there at small R (+34% on 61 points).
  On 51 Z points (columns 0.0536 and 0.0563), the term carries -27%, so the term depends on where Zst falls between
  columns.
  The rest, the response of the species and temperature through w_c, is the same on both Z grids to 4-6% for
  R <= 0.3 (5.4e-5, 1.8e-4, and 5.5e-4 at R = 0.03, 0.1, and 0.3 on 25 x 61 points; 5.7e-5, 1.9e-4, and 5.7e-4 on
  51 x 61), and linear in chi_LL on both (local log-slopes 1.00 and 1.00 between R = 0.03, 0.1, and 0.3 on 51 Z points, 1.00 and 1.01 on 25; then 0.93 and 0.85 up to R = 1).  At R = 1, the two differ by 14%, and at R = 3 and 10, the
  51-point grid gives a different picture (displacements 3.4e-3 and 1.9e-2, against 4.6e-3 and 8.1e-3 on 25 x 61; at R = 10, the lower edge on that grid is at 0.750, 0.016 below the R = 3
  position).
* **The Z grid of the methane computations is coarse for the 1-D manifold solutions themselves.**  The 1-D manifold
  solutions of `Python` end at chi_E = 26.69 1/s on 25 Z points and 28.13 1/s on 51 (26.68, 28.12, and 28.61 on 199
  points with `PDRs`), and lambda_m at 22.1 1/s is 0.7825 on 25 points and 0.7726 on 51.  So 22.1 1/s is 0.83 chi_E on
  the 25-point grid and 0.79 chi_E on the 51-point grid.  The comparisons above are at the same chi_ZZ, each against the
  1-D manifold solutions of the same grid.
* **At R = 30, the window merges with the bands below it**, as before.  Bands with mdot_L > 0 open below the window
  on the Zst column (on 247 points already at R = 3, at 0.572-0.575 and 0.597-0.614; at R = 10 three bands span
  0.558-0.645; on 61 points one band, 0.59-0.63, at R = 10), and at R = 30, the window has merged with them on all
  grids, down to 0.517 at Zst on 61 points
  and to 0.636 on 123 and 247 points.  This is not the continuous motion of the
  extinction-side edge that P1 is about and is left out of the slopes.

### 7c. P1 at the extinction limit (the end of the branch as R -> 0)

`results/branch_end_CH4_vs_R.*`, `results/branch_end_scans_all_systems.*` (third row), `results/branch_end_by_grid.json`.  The previous version scanned the
end of the methane branch at R = 0.3, 1, and 3 on 25 x 25 points (1.0057, 1.0006, and 0.9916 chi_E) and, extrapolating
linearly from R = 0.3 and 1, put it near 1.008 chi_E as R -> 0, where it should be chi_E if the two-dimensional
solution reduced to the 1-D manifold solutions there.  This version scans down to R = 0 itself, with `Python`, by
continuation in chi_ZZ at fixed R (`tools/ch4_grid.py fold`, 6-11 solves of 1-9 min per R), bisection to 0.2% of
chi_E, and chi_ext where the burning margin m* (the largest mdot_L/rho on the Zst column in the band of the window)
is zero, interpolated between the bracketing solves (m* falls linearly with chi_ZZ, right panel).  Each scan is
measured against the one-dimensional limit of the same solver and Z grid.  The 1-D manifold solutions of `Python`, followed
through the turning point in lambda (`tools/flamelet1d.py`), end at chi_E = 26.692 1/s on 25 Z points (26.684 1/s with
`PDRs`) and 28.13 1/s on 51.  As a check of the measure, the same end is also found on single Z columns
(`tools/fold_columns.py`, `results/branch_end_CH4_by_Z_column.json`).

The table gives chi_ext/chi_E (the end of the burning window at Zst, interpolated in Z between the two columns around it,
and on the column Z = 0.0563 alone).

| grid | R = 0 | R = 0.003 | R = 0.01 | R = 0.03 | R = 0.1 | R = 0.3 | R = 1 | R = 3 |
|---|---|---|---|---|---|---|---|---|
| 25 x 61 (`Python`) | 0.9997 | 0.9998 | 1.0003 | 1.0021 | 1.0047 | 1.0049 | 0.9985 | 0.9878 |
| 25 x 123 (`Python`) | 1.0006 | - | - | 1.0031 | - | - | - | - |
| 51 x 61 (`Python`) | > 1.0151 | - | - | - | 1.0197 | - | - | - |
| 25 x 61, column Z = 0.0563 alone | 0.9994 | 0.9995 | 1.0005 | 1.0019 | 1.0028 | 1.0021 | 0.9958 | 0.9817 |
| 25 x 123, column Z = 0.0563 alone | 1.0006 | - | - | 1.0028 | - | - | - | - |
| 51 x 61, column Z = 0.0563 alone | 0.9981 | - | - | - | 0.9965 | - | - | - |
| 25 x 25 (`PDRs`, previous version) | - | - | - | - | - | 1.0057 | 1.0006 | 0.9916 |

* **At R = 0, the branch ends at the one-dimensional limit**, at 0.9997 chi_E on 25 x 61 points and 1.0006 on
  25 x 123, within 0.06% of the limit of the 1-D manifold solutions of `Python` on both grids.  On the column just rich of
  Zst, which both Z grids have, the branch ends at 0.9994 and 1.0006 chi_E on 25 Z points and 0.9981 on 51 (the window
  at Zst on 51 Z points ends later, at R = 0 as at R = 0.1, for a reason that has nothing to do with chi_LL, given in
  the Z-grid bullet below).  `Python` solves R = 0 itself (chi_LL = 0, with the upwinded Lambda-advection alone),
  continued from R = 0.03 (on 51 Z points, from R = 0.1).  So the two-dimensional solution reduces to the 1-D manifold
  solutions at the turning point, and the
  1.008 of the previous version was not the R -> 0 limit.
* **The end of the branch is not linear in R.**  On 25 x 61 points, it rises as soon as chi_LL is switched on, by
  0.0001, 0.0007, 0.0024, and 0.0050 chi_E at R = 0.003, 0.01, 0.03, and 0.1 (from the R = 0 value; it passes chi_E
  between R = 0.003 and 0.01), levels off (0.0052 at R = 0.3), and falls below chi_E from R ~ 1 on (0.9985 at R = 1, 0.9878 at R = 3).  So the straight line
  through R = 0.3 and 1 overshoots R = 0.  Below R ~ 0.1, the rise is faster than linear in chi_LL (local log-slopes
  1.3 and 1.2 between R = 0.003, 0.01, and 0.03), and there the grid matters, because the numerical diffusion of the
  upwind scheme in the window near the turning point (0.15 1/s on 61 points, 0.08 on 123; section 8) equals chi_LL/2 at
  R = 0.011 and 0.006.  On 25 x 123 points, where that numerical diffusion is half as large, the rise at R = 0.03 is the
  same, +0.0025 chi_E (1.0006 -> 1.0031), against +0.0024 on 61 points (0.9997 -> 1.0021).  So the rise is resolved in Lambda at R = 0.03, and the finer grid moves the whole curve by about +0.001 chi_E.
* **Lambda grid.**  The 25 x 25 `PDRs` scans of the previous version give 1.0057, 1.0006, and 0.9916 chi_E at R = 0.3, 1,
  and 3 (each against the chi_E of `PDRs`), against 1.0049, 0.9985, and 0.9878 on 25 x 61 points, so the coarser Lambda
  grid put the ends 0.001-0.004 chi_E higher, the more so the larger R.  Between 25 x 61 and 25 x 123 points, the ends move by +0.0009 (R = 0) and +0.0010 (R = 0.03) chi_E.  The Z grid moves them by more (next bullet).
* **Z grid.  The window at Zst locates the end only to about 2%.**  On 51 Z points (chi_E = 28.13 1/s), the window at Zst ends at about 1.0194 chi_E (open at 1.0151 chi_E with m* = 25 1/s, extrapolated to m* = 0 with the slope of the R = 0.1 scan) at R = 0 and 1.0197 chi_E at R = 0.1 (R = 0 started twice, from the R = 0.1 solutions at 1.045 and 1.07 x 26.684 1/s), about 2% past the one-dimensional limit and the same at both R, so on this grid, chi_LL does
  not move the end at R = 0.1 (by +0.0004 chi_E, against +0.0050 on 25 x 61 points).  The margins themselves hardly
  change.  At 1.045 x 26.684 1/s, m* is 147 1/s at R = 0 and 151 at R = 0.1, whereas on 25 Z points, R = 0.1 adds 25 1/s to the 30 of R = 0 at 0.995 x 26.684 1/s (next bullet).  The window does not close at the same chi_ZZ on all Z columns.  The column at Z = 0.0563, just
  rich of Zst and a column of both Z grids, ends near chi_E on both, at 0.9994 and 1.0028 chi_E at R = 0 and 0.1 on
  25 x 61 points and 0.9981 and 0.9965 on 51 x 61 (the R = 0 value interpolated between the solves at 1.045 and 1.07 x 26.684 1/s, margins +43 and -107 1/s).  The columns lean of it keep a window past chi_E at all R, R = 0 included.
  On 51 points, Z = 0.043-0.054 are still burning at 1.0246 chi_E (R = 0.1; at R = 0, the same columns at 1.0151), the last
  of them, Z = 0.0536, between Lambda = 0.815 and 0.859 at 1.016 chi_E, and on 25 points, Z = 0.046 and 0.051 burn at
  chi_E, there only near lambda_u (Lambda ~ 0.87).  The window at Zst is interpolated between the two columns around
  it.  Zst = 0.0552 lies between 0.0510 and 0.0563 on 25 points (79% of the weight on the column at 0.0563) but between 0.0536 and 0.0563 on 51 (58%), so on the finer grid, a column that is still burning carries more of the weight, and the window at Zst ends 2% later.  This measure therefore locates the end of the methane branch only to about 2%, more than the whole variation of the end with R below R ~ 1.
* **On 25 Z points, the burning margin moves the end, through w_c.**  The margin m* at a given chi_ZZ grows with R up to
  R = 0.3 (30, 40, 55, and 61.5 1/s at R = 0, 0.03, 0.1, and 0.3, at 0.995 x 26.684 1/s; right panel), not through the
  explicit term chi_LL/2 c_LL/c_L, which adds -0.1 to -0.8 1/s there, but through w_c, the response of the species
  and temperature to diffusion in Lambda.  At R = 0.1, the rows of the window are 0.7-3.7 K hotter than at R = 0 (most
  next to the sink, below the steep rise of T toward the upper branch; OH within 1%), because T curves upward in
  Lambda there and diffusion in Lambda carries heat down into the window.  That heat keeps the window open past chi_E.
  Closer to the turning point, at 0.9997 chi_E, the window at R = 0.1 is still [0.8324, 0.8494], 0.017 wide, where at
  R = 0, there is none.  For R >~ 1, the upper edge falls below lambda_u instead (as for the diluted hydrogen at all R,
  section 3b), and the window closes from above, before chi_E.  The edges alone do not carry this.  At 0.99 x
  26.684 1/s, the lower edge stays within 0.0023 of lambda_m for R <= 1 (0.0007-0.0023 below it), and the upper (sink)
  edge sits above lambda_u by an amount that depends on the grid (on 25 x 61, +0.0010 at R = 0, then +0.0025, +0.0052,
  +0.0059, and +0.0046 at R = 0.01, 0.03, 0.1, and 0.3, and -0.0002 at R = 1; on 25 x 123, +0.0127 at R = 0 and
  +0.0118 at R = 0.03; middle panel), yet the R = 0 ends of the two grids agree to 0.1%, and the rise to R = 0.03 is the same
  on both.
* So on 25 Z points, chi_LL extends burning past the one-dimensional extinction limit by up to 0.5% in chi_ZZ for R
  between about 0.01 and 1, the sign of P1, though not as a power of chi_LL.  On 51 Z points, chi_LL does not extend
  burning at R = 0.1.  Whether chi_LL extends burning at all at small R is below what these grids resolve.  What holds is
  the R = 0 limit, the fall below chi_E for R >~ 1 (25 Z points), and the finding that the 1.008 of the previous version
  was a straight line drawn through R = 0.3 and 1 across a curve that returns to chi_E at R = 0.  The Zst = 0.055
  hydrogen, with the same gamma, does not show the rise.  On 41 x 183 points, the branch ends at 0.9983, 0.9971, and
  0.9942 chi_E at R = 0.3, 1, and 3, below chi_E at each R scanned (section 3b).

### 7d. P2 - alignment (25 x 123)

`results/P2_fields_const_a_CH4_25x123.*`, `results/P2_fields_tanh_CH4_25x123.*`, `results/P2_edge_shift_CH4_25x123.*`,
`results/P2_edge_slopes_CH4_25x123.csv`, `results/P2_chevron_CH4_25x123.json`, `results/P2_direct_term_budget_CH4_25x123.json`,
`results/P2_species_shear_CH4_25x123.json`.  These files hold the eight aligned cases (constant a = +-0.5 and tanh s = +-1 at R = 1
and 10) on 25 x 123 points with `Python`, each continued from the a = 0 solution at the same R on that grid.  The `PDRs`
cases of the previous version on 25 x 25 points are compared in the text (their tables as `*_CH4_25x25`; displacements
of 1e-3 were not resolved there).  The table gives the slopes of the edge displacement, lean | rich side.  The lower edge
is tracked only on the lean side, because on the rich side, the region with mdot_L > 0 opens downward instead of closing.

| R | alignment | edge | measured | direct cross term of the reference | paper, chi_ZL/chi_ZZ |
|---|---|---|---|---|---|
| 1 | a = +0.5 | lower | +0.23 \| - | +0.23 \| - | +0.52 \| - |
| 1 | a = +0.5 | upper | -0.73 \| -0.27 | -0.71 \| -0.13 | +0.33 \| +0.19 |
| 1 | a = -0.5 | lower | +0.03 \| - | -0.20 \| - | -0.48 \| - |
| 1 | a = -0.5 | upper | +0.76 \| +0.08 | +0.62 \| +0.71 | -0.30 \| -0.24 |
| 1 | tanh s = +1 | lower | +0.82 \| - | +0.87 \| - | +0.66 \| - |
| 1 | tanh s = +1 | upper | -0.97 \| -0.34 | -1.08 \| -0.17 | +0.42 \| -0.11 |
| 1 | tanh s = -1 | lower | -0.87 \| - | -1.24 \| - | -0.52 \| - |
| 1 | tanh s = -1 | upper | +1.36 \| -0.79 | +1.33 \| -0.55 | -0.33 \| +0.27 |
| 10 | a = +0.5 | lower | -0.18 \| - | -0.77 \| - | - \| - |
| 10 | a = +0.5 | upper | -0.67 \| -0.34 | -0.47 \| -0.38 | +0.94 \| +0.63 |
| 10 | a = -0.5 | lower | -0.15 \| - | +0.38 \| - | - \| - |
| 10 | a = -0.5 | upper | +0.29 \| +0.64 | +4.06 \| +0.63 | -0.00 \| -0.59 |
| 10 | tanh s = +1 | lower | +0.80 \| - | +0.81 \| - | +2.19 \| - |
| 10 | tanh s = +1 | upper | -0.87 \| +0.54 | -0.89 \| +0.48 | +1.20 \| -0.88 |
| 10 | tanh s = -1 | lower | -2.24 \| - | -2.24 \| - | -2.19 \| - |
| 10 | tanh s = -1 | upper | +2.12 \| -0.23 | +2.17 \| -0.23 | -1.20 \| +0.88 |

* **The upper edge moves against the prediction in 14 of the 15 slopes with a nonzero prediction** (the 16th, R = 10,
  a = -0.5, lean side, has a predicted slope of 0.000), and the direct cross-diffusion term of the pinned
  reference has the measured sign in all 16 (48-113% of the slope in 14 of them; the other two are small slopes, +0.08
  and +0.29, which the term exceeds 9 and 14 times).  The one slope with the predicted sign, R = 1, tanh s = +1 on the rich
  side, is -0.34 where the paper's slope is only -0.11.  On 25 x 25 points, the count was 16 of 16, and for both
  hydrogen systems, all 30.
* **The lower edge has the predicted sign in 5 of 6 slopes** (4 of 6 on 25 x 25), all four tanh slopes (the chevron)
  among them, and a = +0.5 at R = 1 (+0.23 against +0.52), while a = -0.5 at R = 1 gives +0.03 against -0.48.  At R = 10,
  the constant-a cases have no lower edge at Zst to compare with the prediction.  With a = +0.5, the window merges with
  the band below it (lower edge at 0.635 on the Zst column), and with a = -0.5, there is no window on the Zst column
  itself (only the band at 0.598-0.619), as on 25 x 25 points.
* **Inclination of the species fields** (`results/P2_species_shear_CH4_25x123.json`).  OH and H incline the predicted
  way in all 32 fits (21-37% of chi_ZL/chi_ZZ on the lean side and 41-58% on the rich side at R = 1; 9-39% and 1-56% at
  R = 10), whereas on 25 x 25 points, 5 of the 16 fits at R = 10 had the other sign.  The fitted slope of the temperature
  field is at most 0.28 in magnitude.  H2O is not pinned here (the reference is the sum of four species) and inclines
  like the radicals.

### 7e. P5 - what alignment changes; P5b and P5c at Zst

`results/P5_T_OH_H_response_CH4_25x123.*`, `results/P5bc_edge_shift_at_Zst_all_systems.*` (teal), `results/P5bc_edge_shift_at_Zst_CH4_25x123.csv`.  The table gives the
largest change relative to the a = 0 solution, normalized by the a = 0 maximum.

| reference, system | cases | T | OH | H |
|---|---|---|---|---|
| NLR, methane (25 x 123) | constant a, R = 1, 10 | 0.6-1.5% (14-33 K) | 4-12% | 7-24% |
| NLR, methane (25 x 123) | tanh, R = 1, 10 | 0.8-2.1% (17-47 K) | 3.2-9.9% | 6-22% |

* P5 holds.  OH responds 3.9-8.9 times and H 7.8-16 times more than temperature (4-8 and 8-17 times on 25 x 25
  points).
* For P5c at R = 1, the lower edge moves by -0.016 (a = +0.5) and +0.021 (a = -0.5), odd in a to 28% (on 25 x 25
  points, -0.020 and +0.019, odd to 5%), against -0.049 and +0.039 for the Zst = 0.055 hydrogen, and the direct cross
  term gives -0.025 and +0.023.  The upper edge moves by +0.003 and -0.004.  With the tanh model, which has no alignment at Zst
  itself, the edges move by at most 0.0003 at R = 1.  At R = 10, the windows with constant a merge with the band below
  (a = +0.5, lower edge shifted by -0.141) or leave the Zst column (a = -0.5), and with tanh s = -1, the lower edge
  moves by -0.034 (+0.001 with s = +1), so P5c is read at R = 1 only.

## 8. Numerical notes

**The two edges of the window are not equivalent.**  Inside the burning window,
mdot_L > 0, and outside it, mdot_L < 0, so in Lambda the lower edge is a source of the
advection term mdot_L dY_k/dLambda (states move away from it) and the upper edge a sink
(states from both sides move into it).  As R -> 0, the row at a source is the steady
1-D manifold solution.  At R = 0, the lower edge at Zst is 3e-7, 7e-5, and 1.5e-4 from lambda_m on the finest grids
(Zst = 0.055, diluted hydrogen, methane), the offsets of a reference interpolated between solutions of the family
(section 12), and at R = 0.03 on 41 x 367 points, the row at lambda_m matches that 1-D manifold solution to 0.03 K and to
0.03% of the peak OH over the whole Z window at Zst = 0.055 (0.45 K and 2% for the diluted hydrogen, and 0.36 K and 0.25%
for methane on 25 x 247 points at R = 0.01; `results/P1_edges_vs_R_finest_grids.json`, key `rows_vs_flamelets`).  The row at
the sink receives states advected from both sides, which are not 1-D manifold solutions.  At lambda_u, the temperature is
66 K above that of the 1-D manifold solution at Zst and up to 266 K above it on the rich side (Z = 0.12) for Zst = 0.055, with OH off by up to 18% of
the peak, 87 K above it at Zst for the diluted hydrogen, with OH off by up to 94%, and 12 K (36 K at Z = 0.078) for
methane, with OH off by up to 5%.  The sink edge does not converge to lambda_u with the grid either, even at R = 0
(section 12), with offsets of +0.0115, +0.0088, and +0.0072 from lambda_u at Zst = 0.055 on 91, 183, and 367 points (about +0.005 in
the limit), -0.011, -0.021, and -0.026 for the diluted hydrogen (about -0.031), and +0.013, +0.014, and +0.015 for
methane on 61, 123, and 247 (about +0.016).  For the diluted hydrogen, the gap grows with chi_ZZ (0.011, 0.020, 0.034, 0.055, and 0.094 at 500, 600,
700, 800, and 900 1/s, at R = 0.1 on 91 points, while the lower edge stays within 0.0055 of lambda_m), which is what ends
the burning branch at 0.74-0.81 chi_E (section 3b).  The family of 1-D manifold solutions is therefore the R -> 0 limit
of the two-dimensional solution only on the rows that are sources.  The paper's analysis, which starts from the states
of the 1-D manifold solutions on the manifold, holds for the lower (extinction-side) edge as it stands.

**Knots of the pinned reference.**  The reference is interpolated in Lambda between the solutions of the family
with a monotone cubic (PCHIP), which is C1, so the second derivative c_LL is discontinuous at the progress-variable value
of each solution.  At Zst, c is linear in Lambda by construction, and the steps vanish, but on the columns beside Zst they
do not, and the explicit term chi_LL/2 c_LL/c_L of mdot_L changes abruptly with them, by an amount proportional to
chi_LL.  At R = 1, the term changes by -17 and -19 1/s at Lambda = 0.4278 and 0.4375 at Zst = 0.055, and by +13, +30, and +25 1/s at 0.7451, 0.7782, and 0.8054 for
methane (`results/P1_reference_knots.json`; zero for the diluted hydrogen, which has a column 5e-4 from Zst).  An edge that
crosses such a value as R grows sees a step in mdot_L, and the finer the Lambda grid, the sharper the step.  This is
why the lower edge does not converge with the grid at Zst = 0.055 at R = 10 (at R = 3 only the two finer grids
agree) and for methane for R >= 1 (at R = 3 only the total converges, not the parts) (sections 3a, 7b, 12).  A C2 monotone interpolant, or solutions closer together in Lambda near the window, would reduce the steps,
but neither was tried.

**Advection-dominated limit.**  `maniZL` upwinds mdot_L dY/dLambda, which adds a numerical diffusion of order
|mdot_L/rho| Delta Lambda / 2 in Lambda.  The numerical diffusion vanishes at the edges of the window, where mdot_L = 0, but not next to
them.  In the window near the end of the methane branch (0.99 chi_E, mdot_L/rho up to 61-64 1/s), it is 0.15 1/s on
61 points and 0.08 1/s on 123, which chi_LL/2 = 13.3 R 1/s matches at R = 0.011 and 0.006, and above the sink, where
|mdot_L/rho| reaches 1.1e4 1/s next to Lambda = 1, it is up to 80 and 40 1/s (11 and 5 1/s below Lambda = 0.92).
At 22.1 1/s, inside the methane window (mdot_L/rho up to 1,000 1/s), it is 2.4 1/s on 61 points and 0.6 1/s on 247,
chi_LL/2 at R = 0.22 and 0.055.  Newton slows down or stagnates at small R, because the
upwind switches make the residual non-smooth where mdot_L changes sign.  From a start interpolated onto a finer grid,
KINSOL needed 30 iterations and 28 min for the diluted hydrogen at R = 0.03 on 183 points.  The pseudo-transient of
`Python` does not have this problem, and each small-R case is now continued in `Python` first.  R = 0.01 converges for the
diluted hydrogen (it did not before, with KINSOL flag -15 after 18 min), as does R = 0.03 at Zst = 0.055, and R = 0 itself
(no diffusion in Lambda) is reached from R = 0.03 on the same grid.  An R = 0 start interpolated from another
grid does not converge in `Python` (the time step collapses), because the sink edge of the R = 0 solution is a discontinuity that interpolation smears and advection alone has to sharpen again.

**Extinguished root.**  Section 1.  Past the end of the burning branch, Newton either
fails or lands on the extinguished root, so `fold_scan.py` counts a step as past the end only when the solve
converges without a burning window, and halves the step when Newton fails.

**mdot_L in the paper.**  The nomenclature gives mdot_L in [1/s], but in Eq. (manifold),
mdot_L multiplies dY_k/dLambda beside rho chi/2 d2Y_k/dZ2 and the source term mdot_k
[kg/(m^3 s)], so there mdot_L is a mass rate [kg/(m^3 s)], while the scalings (e.g.
epsilon_m = 2 mdot_L/(chi_ZZ beta_L^2)) need the [1/s] form, mdot_L/rho.  `PDRs` writes
mdot_L/rho [1/s], and all figures here plot that.

## 9. What did not converge or was not computed

* A reference with smaller knots was not tried.  The large-R edges of Zst = 0.055 (R = 10; at R = 3 only the two finer
  grids agree) and methane (R >= 1; at R = 3 only the total, not the parts) do not converge with the Lambda grid because
  they cross the progress-variable values of solutions of the family, where the C1 interpolation of the reference
  makes the explicit term of mdot_L discontinuous (sections 8, 12).  A family with more solutions near the window, or a
  C2 monotone interpolant, would reduce this.
* All methane results of this version are `Python` solutions only (pseudo-transient and Newton on the steady residual of
  `Python` to a scaled norm of 1e-8).  These are the a = 0 cases on 25 x 61 (as used in the grid study), 25 x 123,
  25 x 247, and 51 x 61 points, the alignment cases on 25 x 123, and all extinction scans (25 x 61, 25 x 123, and
  51 x 61).  On the same 25 x 61 solutions, `Python` and `PDRs` agree to 1e-5 to 3e-5 in the extents for
  R = 0.03-3 and 7e-5 at R = 10 (section 12), and the initial residual of `PDRs` on the 25 x 123 solution of `Python` at R = 1 is as small as on those
  (0.015).  The Newton step of `PDRs`, which needs about 3 GB for the band Jacobian, ran out of memory twice on the 8 GB
  machine while the other computations were going.
* The R = 0.01 case of the diluted hydrogen was computed on 91 and 183 points only, the extinction scans of that system
  on 183 points at R = 0.1, 0.3, and 1 (not at R = 0.03), and the Zst = 0.055 scans on 183 points at R = 0.3, 1, and 3.
  The Zst = 0.055 scan at R = 0 was started with `PDRs` (`fold_scan.py`) and stopped.  From the 426 1/s solution, KINSOL
  did not converge in
  15 min at 470 1/s nor in 8 min at 448 1/s (scaled residual stuck near 0.74; at R = 0 the upwind switches make the
  residual non-smooth, section 8).  The scan would need `Python` for each step, as the methane scans have
  (`runs/zl_grid/z055/L183/fold/stalled_R0_pdrs`).  The R = 0.01 computations of Zst = 0.055 were dropped for time.
* The Z-refinement check covers the a = 0 cases at R = 0, 0.3, 1, and 3 (Zst = 0.055), R = 0, 0.3, and 1 (diluted hydrogen), and R = 0, 0.03, 0.1, 0.3, 1, 3, and 10 (methane), on the base Lambda grid of each system (91 points for
  hydrogen, 61 for methane), not the alignment cases.
* The methane branch end on 51 Z points was scanned at R = 0 and 0.1 only, not at R >= 0.3, and no finer Z grid
  was computed.  At R = 0, the pseudo-transient of `Python` did not converge close to the end (with no diffusion in
  Lambda, the sink edge moves by advection alone).  The solve at 1.05 x 26.684 1/s from the first start was stopped
  after 28 min, and the one at 1.075 from the second after 22 min, so the R = 0 end there is extrapolated from the margin at
  1.07 x 26.684 1/s (section 7c; `runs/zl_grid/ch4/Z51_L61/ptc/fold_R0`, `Z51b_L61`).
* Methane at 0.83 chi_E on the 51-point Z grid was not computed.  The computations stay at chi_ZZ = 22.1 1/s, which is
  0.79 chi_E there (section 7b).
* The diluted hydrogen at 0.83 chi_E (1000 1/s), the operating point first planned, has no burning solution at R = 1,
  only the extinguished root, because the burning branch ends at 0.74-0.81 chi_E.  The computations of this system are
  at 500 1/s.
* P6 (the width of the Painleve transition) was not measured separately.

## 10. Changes to `PDRs`

There are none in this version (`Python` changed, section 13).  In the previous version, besides the fixes and options
of the version before (`README.md`, "Changes to the release"), the reference constraint that the patch adds to
`maniZL` (`Constrain reference species`) was extended to several reference species.  The combination
c = sum_j w_j Y_j (the `Reference species` and `Reference species weights` of the release) is pinned to the start profile
in place of the equation of the first reference species, and the other reference species keep their own equations.
The patch before that applied the constraint only with a single reference species.  The extension was needed for the
methane reference (section 7).  With one reference species of weight 1, as in all hydrogen computations, the constraint
is the same expression as before.


## 11. The Zel'dovich number from the one-dimensional S-curve; drafts of the paper's figures

The paper estimates beta = 5-10 (beta_L = 10-20 for the diluted hydrogen) from an assumed
range of activation energies and calls this the weakest quantitative link of the analysis.  The S-curve
of the one-dimensional manifold gives an estimate for the diluted hydrogen from the
mechanism itself (`tools/beta_layer.py`, `results/beta_L_estimates.json`), at the last burning
solution of the 201-point S-curve before extinction (chi_ZZ^st = 1201.25 1/s; extinguished
at 1201.88).  Two estimates follow.

* From the temperature deficit.  In the reaction layer, T = T_st - (Delta T / beta) h, and at the
  extinction turning point of the gamma = 0 layer, h_E(0) = 2.3423.  With T_st = 1665.2 K
  (complete combustion at Zst), Delta T = 1365.2 K, and T(Zst) = 1145.2 K,
  beta = Delta T h_E(0) / (T_st - T_E) = 6.15, beta_L = 12.3, and the activation
  temperature is E_a/R = beta T_st^2 / Delta T = 1.25e4 K.
* From the widths.  The full width at half maximum of the inner reaction rate
  Da (h^2 - xi^2) exp(-h) at the turning point is 3.875 in xi = beta_L (Z - Zst), that of
  the heat release of the same 1-D manifold solution is 0.369 in Z, and that of the H2 consumption is 0.260,
  so beta_L = 10.5 and 14.9.

These are estimates to within the O(1/beta) error of one-step theory, and at beta ~ 6, that
error is not small (`model_checks` in the table).

* The deficit is 31% of T_st (h_E(0)/beta = 0.38).  Read through the full Arrhenius factor
  exp(-T_a/T) instead of the linearized form exp(-h), the same deficit gives beta_L = 8.46.
* Along the burning branch, with Da/Da_E = chi_E/chi and h(0) from the burning branch of the
  inner problem, the deficit estimate should not depend on chi, but it does.

  | chi_ZZ^st [1/s] | 1000 | 1100 | 1150 | 1200 | 1201.25 |
  |---|---|---|---|---|---|
  | T(Zst) [K] | 1229.8 | 1202.7 | 1185.0 | 1150.6 | 1145.2 |
  | h(0) | 1.631 | 1.829 | 1.971 | 2.282 | 2.342 |
  | beta_L (deficit) | 10.23 | 10.80 | 11.21 | 12.11 | 12.30 |
  | beta_L (width, heat release / H2) | 9.62 / 14.09 | 9.86 / 14.35 | 10.04 / 14.52 | 10.43 / 14.86 | 10.51 / 14.93 |

* The widths depend on how the rate is normalized.  Per volume, per mass, and per mass and chi,
  they give 10.51, 11.52, and 9.79 for the heat release and 14.93, 15.69, and 14.43 for the H2
  consumption.  The two rates differ by 42%, where one-step chemistry has a single rate.

The range used for beta_L is the spread of all of these, 8.5-15.7, that is, beta = 4.2-7.8 and
E_a/R = 8.6e3-1.6e4 K, against the paper's beta = 5-10 and 1e4-2e4 K.  The three
estimates at the turning point alone span 10.5-14.9.  So the extraction narrows the
paper's range and moves the range down, but it does not remove the uncertainty, which is now that of
one-step theory at beta ~ 6 rather than of the assumed activation energy.  The central value
12.3 is kept.  With it, eps_Pi = 0.065 R for the diluted hydrogen (6.5e-4 to 0.19 over
R = 0.01-3, section 3a).  Over the range of beta_L, the eps_Pi of a computation changes by a factor
0.76-1.6, while the slopes of section 3a, which are against R, do not change.  The peak of mdot_L in
the premixed limit is predicted at 1 - 1/beta = 0.84 (0.76-0.87 over the range), against
0.70 from `maniL` (section 6).

For the Zst = 0.055 hydrogen, of the same chemistry, carrying over the activation
temperature gives beta = 4.43 and beta_L = 42 (29-54).  This places the computations and is not an estimate from the extinction of this flame, which does not fit the near-equilibrium layer at all.
At beta = 4.43, the gamma = 0.9 turning point of the paper (h_E(0) = 19.40) puts the
extinction deficit at Zst at (Delta T/beta) h_E(0) = 9532 K, against 1216 K computed
(T(Zst) = 1262 K at chi_ZZ^st = 513.48 1/s, the last burning solution of the family).
Matching the computed deficit would need beta = 35.  For this flame, this answers the
question the paper leaves open (which regime governs extinction at gamma ~ 0.9), and the answer is that the
near-equilibrium regime does not.  The gamma = 0 widths of this flame would give 30-42, but that layer does not
apply at gamma = 0.89.  Methane is left at the paper's estimate.

A smaller point.  The Zst of the diluted hydrogen in the computations, 0.4945 (gamma = 0.011), uses
s_O = W_O2/(2 W_H2) = 7.94 without rounding and Y_O2 = 0.2329 in air.  The paper takes s_O = 8 and gets
0.4926 (gamma = 0.015), and zeta is 0.49994 either way.  The value lambda_m of the middle-branch 1-D manifold solution
of the diluted hydrogen at chi_ZZ^st = 500 1/s is now that of the solution computed at that chi (0.509098,
`tools/members_at.py`), and section 3a measures P1 from the R = 0 solution, so the uncertainty of lambda_m (+-2.6% on
the smallest extent before) no longer enters.

These numbers, with `results/P1_edges_vs_R_finest_grids.json` and
`results/paper_chevron_data_H2-diluted_R1.json` (`tools/chevron_data.py`), went into four of the
paper's figures (drafted here first; the drafts are now the figures in `../figures`), listed below.

* the regime map with the `maniZL` computations, and the compact version of the map (the published cases of
  Mueller et al. and Novoselov et al. use the same mixture, so they move with the computations from
  beta_L = 14 to the estimated 12.3, with the bars of that estimate);
* the Scholtissek map with the estimated band;
* the 2/5 test with the displacement of the lower edge from R = 0 on the finest grids (open marks where it does not converge);
* the chevron with the computed edges for the tanh model.

Each was the TikZ source of the figure (in the paper's `figures/` folder) patched with the data, in
`Manifold_Asymptotics_Balance`, `_Balance_compact`, `_Regime`, `_Power_law`, and `_Chevron`.  These
drafts were checked independently, including the inner problem, the values of the 1-D manifold solutions, the
numbers in the drafts against the tables, and the model checks above.


## 12. Grid convergence

`results/P1_grid_convergence.*` (each edge on each grid, the Richardson extrapolations, and the local slopes; the
figure shows the displacement against R on each grid (top) and the local log-slopes (bottom), gray where the edge
crosses a knot of the reference), `results/P1_reference_knots.json`.

**Grids.**  Each Lambda grid is `clustered_grid(n, center, d_min, d_max, width)` (`tools/gridfam.py`), whose
points depend only on d_min/d_max, so the grid with 2(n + 1) - 1 points contains all points of the n-point grid
and halves each interval.  The computations of the previous version sit on the coarsest grid of each family.

| system | Z points | Lambda points (spacing at the lower edge at R = 1) | solver |
|---|---|---|---|
| Zst = 0.055 hydrogen | 41 (83 for the check below) | 91 (0.0062), 183 (0.0031), 367 (0.0016) | `PDRs`; on 183 and 367 points started from `Python` |
| diluted hydrogen | 41 (83) | 91 (0.0092), 183 (0.0047), 367 (0.0023) | the same |
| methane | 25 (51) | 61 (0.0052), 123 (0.0026), 247 (0.0013) | `Python` (`PDRs` on 61) |

A case on a finer grid starts from the same case on the next coarser one, interpolated (monotone cubic in Lambda)
with the reference of the finer grid (`tools/regrid_start.py`).  For hydrogen, `Python`, which now evaluates the complete
residual of the hydrogen cases of `PDRs` as well (`tools/ptc.py --ref H2O --keep-bcs`), takes that start to the steady solution, and
`PDRs` converges from there, in 0-2 KINSOL iterations for 49 of the 50 cases computed this way (21 for the 50th,
Zst = 0.055, R = 1, tanh s = +1), and the `PDRs` solution is the result.  The a = 0 cases of Zst = 0.055 at
R = 0.3-10 and the diluted hydrogen at R = 0.03 on 183 points, computed before `Python` took over, were converged by `PDRs`
alone from the interpolated start (11, 6, 5, 5, and 30 KINSOL iterations).  The cases at
R = 0 are continued from R = 0.03 on the same grid (an interpolated R = 0 start carries a discontinuity at the sink that the
pseudo-transient does not get past).

**Measuring the edge.**  The edges are the zeros of mdot_L/rho on the Zst column (linear in Z between the columns
on either side of Zst).  The previous version located the zero between two Lambda nodes by linear interpolation, and
the lower edge is now located by a cubic through the four nodes around it (mdot_L is smooth there, because the edge is a
source of the Lambda-advection).  Both are kept in the tables.  On the coarsest grids, the two differ by up to
3.6e-4 (Zst = 0.055, R = 10; median 2.4e-5) and 1.1e-3 (methane, R = 10; median 1.1e-4), comparable to the smaller
extents, and on the finest grids, by at most 2.6e-5 and 7.9e-5.

**Two measures of P1.**  lambda_m - Lambda_m(R) is the extent past lambda_m, the progress-variable value of the
steady middle-branch 1-D manifold solution (for methane, the 1-D manifold solutions of `Python`, `tools/flamelet1d.py`,
so that the extent compares one solver with itself).  Lambda_m(0) - Lambda_m(R) is the displacement caused by chi_LL,
against the R = 0 solution of the same grid.  They differ by lambda_m - Lambda_m(0), which is 2.5e-7, 7.0e-5, and 1.5e-4
on the finest grids of Zst = 0.055, the diluted hydrogen, and methane.  The reference is interpolated between solutions
of the family at other chi_ZZ, so the row at lambda_m is not quite the 1-D manifold solution at the chi_ZZ of the
computations, and the R = 0 edge sits that far from lambda_m, closest where the family has a solution at that chi_ZZ
(Zst = 0.055) and farthest where the neighboring solutions are most distant in chi_ZZ (3.4e-3 for methane on 51 Z
points, below).  The displacement removes this offset.

**Extents on each grid** (cubic edges).  p is the observed order, from the three grids, and the extrapolated value is
the Richardson extrapolation, e_3 + (e_3 - e_2)/(2^p - 1), with the GCI 1.25 |e_3 - e_2|/(2^p - 1).  Where the three
values are not monotone, the finest is given with the largest change between grids, more conservative than the change
between the two finest grids used in sections 3a and 7b.

**Zst = 0.055**

| R | 91 pts | 183 pts | 367 pts | p | extrapolated (GCI) | displacement from R = 0, extrapolated (GCI) |
|---|---|---|---|---|---|---|
| 0 | 3.36e-6 | 8.88e-7 | 2.55e-7 | 1.97 | 3.72e-8 (2.72e-7) | - |
| 0.03 | 6.75e-5 | 6.18e-5 | 6.09e-5 | 2.67 | 6.08e-5 (2.08e-7) | 6.07e-5 (2.90e-8; p 3.62) |
| 0.1 | 2.16e-4 | 2.00e-4 | 1.97e-4 | 2.29 | 1.96e-4 (1.04e-6) | 1.96e-4 (7.84e-7; p 2.36) |
| 0.3 | 6.47e-4 | 5.94e-4 | 5.76e-4 | 1.59 | 5.67e-4 (1.10e-5) | 5.67e-4 (1.08e-5; p 1.57) |
| 1 | 2.23e-3 | 2.04e-3 | 1.96e-3 | 1.35 | 1.92e-3 (6.06e-5) | 1.92e-3 (6.06e-5; p 1.34) |
| 3 | 7.15e-3 | 7.64e-3 | 7.52e-3 | - | 7.52e-3 (+-4.93e-4, not monotone) | 7.52e-3 (+-4.96e-4, not monotone) |
| 10 | 1.28e-2 | 1.23e-2 | 1.16e-2 | - | 1.16e-2 (+-6.71e-4, not monotone) | 1.16e-2 (+-6.70e-4, not monotone) |

**Diluted hydrogen**

| R | 91 pts | 183 pts | 367 pts | p | extrapolated (GCI) | displacement from R = 0, extrapolated (GCI) |
|---|---|---|---|---|---|---|
| 0 | 9.91e-5 | 7.73e-5 | 7.00e-5 | 1.59 | 6.64e-5 (4.48e-6) | - |
| 0.01 | 7.06e-4 | 6.70e-4 | - | - | 6.70e-4 (+-3.68e-5, fewer than three grids) | 5.92e-4 (+-1.49e-5, fewer than three grids) |
| 0.03 | 1.86e-3 | 1.81e-3 | 1.79e-3 | 1.13 | 1.78e-3 (2.19e-5) | 1.70e-3 (2.29e-5; p 0.80) |
| 0.1 | 5.40e-3 | 5.36e-3 | 5.34e-3 | 0.88 | 5.31e-3 (3.29e-5) | 5.27e-3 (+-1.91e-5, monotone, order below 0.5) |
| 0.3 | 1.32e-2 | 1.32e-2 | 1.32e-2 | 0.55 | 1.31e-2 (3.95e-5) | 1.31e-2 (+-7.45e-6, not monotone) |
| 1 | 2.78e-2 | 2.77e-2 | 2.77e-2 | 0.61 | 2.76e-2 (6.39e-5) | 2.76e-2 (+-1.98e-5, not monotone) |
| 3 | 4.15e-2 | 4.11e-2 | 4.08e-2 | 0.68 | 4.04e-2 (5.23e-4) | 4.03e-2 (5.45e-4; p 0.65) |

**Methane** (`Python`)

| R | 61 pts | 123 pts | 247 pts | p | extrapolated (GCI) | displacement from R = 0, extrapolated (GCI) |
|---|---|---|---|---|---|---|
| 0 | 9.29e-5 | 1.54e-4 | 1.46e-4 | - | 1.46e-4 (+-6.08e-5, not monotone) | - |
| 0.01 | 1.20e-4 | 1.83e-4 | 1.75e-4 | - | 1.75e-4 (+-6.29e-5, not monotone) | 2.89e-5 (+-2.14e-6, not monotone) |
| 0.03 | 1.75e-4 | 2.42e-4 | 2.33e-4 | - | 2.33e-4 (+-6.74e-5, not monotone) | 8.73e-5 (+-6.60e-6, not monotone) |
| 0.1 | 3.67e-4 | 4.52e-4 | 4.38e-4 | - | 4.38e-4 (+-8.53e-5, not monotone) | 2.93e-4 (+-2.46e-5, not monotone) |
| 0.3 | 9.21e-4 | 1.07e-3 | 1.05e-3 | - | 1.05e-3 (+-1.54e-4, not monotone) | 8.99e-4 (+-9.36e-5, not monotone) |
| 1 | 2.53e-3 | 2.76e-3 | 3.18e-3 | - | 3.18e-3 (+-4.16e-4, not monotone) | 3.03e-3 (+-4.24e-4, not monotone) |
| 3 | 4.73e-3 | 4.49e-3 | 4.39e-3 | 1.24 | 4.32e-3 (9.12e-5) | 4.20e-3 (5.15e-5; p 1.69) |
| 10 | 8.22e-3 | 6.82e-3 | 5.72e-3 | 0.33 | 5.72e-3 (+-1.39e-3, monotone, order below 0.5) | 5.57e-3 (+-1.46e-3, monotone, order below 0.5) |
| 30 | (merged) | (merged) | (merged) | - | (merged) | - |

* **Hydrogen converges at first to second order** (p = 1.3-2.7 at Zst = 0.055 up to R = 1; 0.55-1.1 for the diluted
  hydrogen, whose extents change by less than 1% between grids at R >= 0.1, so the order there is ill-defined but
  the value is not).  At Zst = 0.055 and R = 3, the two finer grids agree to 1.6% while the 91-point value is 7% off
  the other way; at R = 10, the values change by 4-5% per refinement.
* **Methane converges to 1.3-2.4% between 123 and 247 points for R <= 0.3** (the 61-point grid is 6-8% off in the
  displacement), but not at R = 1 and 10 (at R = 3, the total converges, p = 1.7, but not the explicit and w_c
  parts, section 7b), because there the lower edge crosses the progress-variable value of the solution at 21.57 1/s,
  Lambda = 0.7782, where the explicit term chi_LL/2 c_LL/c_L changes abruptly on the columns beside Zst by +29.5 R 1/s
  (`results/P1_reference_knots.json`).  On 247 points, the edge is at 0.7793, 0.7781, and 0.7768 at R = 1, 3, and 10, so the edge
  moves by 1.2e-3 from R = 1 to 3 and by only 1.3e-3 more from R = 3 to 10, held near the knot.  At Zst = 0.055, the same
  happens between R = 3 and 10 at the solution at 412.9 1/s (Lambda = 0.4278, a step of -17 R 1/s; section 3a).  The
  diluted hydrogen has a grid column 5e-4 from Zst, where c is linear in Lambda, and no such steps.  The steps come from interpolating the reference between the solutions with a monotone cubic,
  which is C1, and a family with solutions closer in Lambda (or a C2 interpolant that stays monotone) would make the steps
  smaller.  This was not tried.
* **The upper (sink) edge converges slowly and not to lambda_u.**  At R = 0, the edge is +0.0115, +0.0088, and +0.0072 from
  lambda_u on the three grids at Zst = 0.055 (p = 0.7, extrapolated +0.005), -0.011, -0.021, and -0.026 for the
  diluted hydrogen (p = 1.0, about -0.031), and +0.0127, +0.0140, and +0.0148 for methane (p = 0.8, about +0.016).
  At R = 0, there is no diffusion in Lambda except that of the upwind scheme, which halves with each grid, so these
  limits belong to the sink itself, where states advected from both sides meet (section 8).  The 1-D manifold solution is
  the R -> 0 limit only at the source edge.
* **`Python` and `PDRs` on the same grid** (methane, 25 x 61, the a = 0 cases of the previous version solved
  by `PDRs` against the solutions of `Python` here).  Their extents, each against lambda_m of the same solver (0.78255
  for `PDRs` and 0.78251 for `Python`), differ by 1.0e-5 to 3.1e-5 for R = 0.03-3 and 7e-5 at R = 10.  On the 25 x 123
  solution of `Python` at R = 1, the initial scaled residual of `PDRs` is 0.015, the size from which `PDRs` converged the
  61-point cases in 1-3 KINSOL iterations (0.002-0.05).  The Newton step itself, with the 3 GB band Jacobian, ran out of
  memory twice on the 8 GB machine while other computations were going (`runs/zl_grid/ch4/L123/pdrs_ll_R1*`).

**Z.**  Each Z interval was halved (hydrogen 41 -> 83 interior points, methane 25 -> 51), on the base Lambda grid of
each system (91 and 61 points), with the family of 1-D manifold solutions, their progress-variable values, and the
reference rebuilt on the finer Z grid (`runs/nlr_h2z055_Z83`, `nlr_h2dil_Z83`, `nlr_ch4n_Z51`; `tools/zref.py`).  The refined hydrogen families were built with each continuation step kept as a solution (1031 and 2407
upper-branch solutions), and their references use the solutions at the same chi_ZZ as the original families
(`tools/zref_fam.py`), so that the knots of the reference are comparable.

* **Methane.**  The 1-D manifold solutions themselves change with the Z grid (chi_E of `Python` 26.69 -> 28.13 1/s,
  lambda_m at 22.1 1/s 0.7825 -> 0.7726), and with the solutions around 22.1 1/s farther away on the 51-point family
  (18.8 and 23.2 1/s), the R = 0 edge is 3.4e-3 below lambda_m (1.5e-4 on 25 points, section 7b).  The displacement is
  4.5e-5, 1.5e-4, 4.4e-4, 1.3e-3, 3.4e-3, and 1.9e-2 at R = 0.03, 0.1, 0.3, 1, 3, and 10 (8.2e-5, 2.7e-4, 8.3e-4,
  2.4e-3, 4.6e-3, and 8.1e-3 on 25 x 61).  The explicit term carries -27% of it on 51 points and +34% on 25, because
  Zst falls at a different place between the columns, and without it, the two grids agree to 4-6% for R <= 0.3
  (5.7e-5, 1.9e-4, and 5.7e-4 against 5.4e-5, 1.8e-4, and 5.5e-4) and to 14% at R = 1.
* **Hydrogen**, 83 x 91 against 41 x 91 points.  At Zst = 0.055, the displacement changes by +6.2%, +2.9%, and -10.2%
  at R = 0.3, 1, and 3.  On the 83-point grid (columns 0.0547 and 0.0568 beside Zst), the explicit term carries almost
  none of it (2e-8 to 2e-7), and the rest agrees with that of the 41-point grid to 1.0% and 2.1% at R = 0.3 and 1.  At
  R = 3, it differs by 15%, where on 41 points the edge lies next to a knot of the reference (section 3a; the solutions
  of the refined family, and so the knots of the reference, sit at other progress-variable values).  For the diluted
  hydrogen, the displacement changes by +3.3% and +5.8% at R = 0.3 and 1, with no explicit term on either grid, so for
  this system the Z grid, not the Lambda grid, sets the error of the displacements (the local slope between R = 0.3
  and 1 goes from 0.62 to 0.64).  For both, the R = 0 lower edge stays at lambda_m (4e-6 and 6e-5 below it), and the
  upper edges move by at most 0.001.

## 13. Cost of the computations

`results/solver_cost_time_memory.*` list each solve of this version with the wall time, CPU time, peak memory, and
iteration counts (`solver_cost_time_memory.csv`; `solver_cost_time_memory.json` also holds the wall times of the
computations of previous versions and the linear-solver benchmark).  The computations use one core each of a 2-core,
8 GB cloud VM, two at a time.  The unknowns are the species and T at each interior node, 10 per node for hydrogen and
37 for methane.

**Linear solver of `Python`.**  The pseudo-transient continuation of `Python` (`tools/ptc.py`) factorizes I/dt - J
whenever dt changes, and with SuperLU, this dominated the cost.  The table compares the solvers on one methane Jacobian
of the 25 x 61 grid (56,425 unknowns, 3.1 million nonzeros; `runs/zl_grid/bench/`).

| solver | factorization | peak memory |
|---|---|---|
| SuperLU, COLAMD ordering (the previous version) | 42.5 s | 2.73 GB |
| SuperLU, natural (banded) ordering | 42.6 s | 3.41 GB |
| MKL PARDISO (`pypardiso`), METIS ordering, 1 thread | 5.2 s | 0.85 GB |
| the same, 2 threads | 2.7 s | 0.81 GB |

PARDISO is now the default (`--solver superlu` restores the previous behavior).  The finite-difference Jacobian
(333 residual evaluations from a 3 x 3 coloring of the nodes) now recomputes the reaction rates only at the nodes
of the color being perturbed, which leaves the entries of the Jacobian unchanged (to finite-difference noise) and takes it from
20 s to 6.5 s on that grid.  Together, these changes take the 61-point methane case of the sweep of the previous version (R = 1 from the
R = 0.3 solution) from 19.1 min to 2.1 min, at 1.1 GB instead of 2.7 GB, and the 25 x 247 grid (228,475 unknowns), out
of reach before (25 x 121 needed 3.1-3.4 GB in pseudo-time alone), now takes 3.7-9.3 min at 3.2-3.4 GB.

**`PDRs`.**  `PDRs` uses KINSOL with the band solver of SUNDIALS, with the Jacobian by differences over
2(NZ + 2)(ns + 1) - 1 columns (859 residual evaluations for hydrogen on 41 Z points and 1,997 for methane on 25) and a
band LU of half-bandwidth (NZ + 2)(ns + 1) - 1.  The memory of the band LU grows in proportion to the number of Lambda
points (377, 754, and 1,508 MB for hydrogen on 91, 183, and 367), and so, roughly, does the time.  A solve of one Newton
iteration takes 30-55 s, 64-153 s, and 125-245 s on the three grids (the spread is mostly due to the other computation
sharing the machine).  From a start that `Python` has converged, KINSOL needs 0-2 iterations in 49 of the 50 hydrogen
cases of this version that went through it (0 when the solution of `Python` already meets the tolerance of `PDRs`).  The
one exception, Zst = 0.055 at R = 1 with tanh s = +1 on 183 points, where the time step of `Python` collapsed from the
regridded start, took 21 iterations (3.3 min) from that start.  From a start interpolated onto a finer grid, KINSOL
needs many more iterations at small R, where the upwind switches make the residual non-smooth, for example 30 iterations
and 28 min for the diluted hydrogen at R = 0.03 on 183 points (the a = 0 cases of Zst = 0.055 at R = 0.3-10, computed
the same way, needed 5-11), against 4-5 min (the diluted hydrogen at R = 0.1 on 183 points and at R = 0.03 on 367)
through `Python`.  The other hydrogen cases on the finer grids were therefore computed in the same way as the methane
cases, first with `Python` and then with `PDRs` (0-2 KINSOL iterations for 49 of these 50), and the `PDRs` solution is
the result.  The slowest `Python` computations are the continuations from R = 0.03 to R = 0 (12 and 25 min for the
diluted hydrogen on 183 and 367 points), because with no diffusion in Lambda, the pseudo-transient continuation has to
carry the sink edge across the grid by advection alone.

| system | grid (Z x Lambda) | unknowns | solver | solves | wall time per solve, median (max) | peak memory, median (max) |
|---|---|---|---|---|---|---|
| Zst = 0.055 H2 | 41 x 91 | 37,310 | `PDRs` | 2 | 52 s (55 s) | 0.37 GB (0.37) |
| Zst = 0.055 H2 | 41 x 91 | 37,310 | `Python` | 2 | 54 s (58 s) | 0.34 GB (0.34) |
| Zst = 0.055 H2 | 41 x 183 | 75,030 | `PDRs` | 39 | 103 s (10.8 min) | 0.74 GB (0.74) |
| Zst = 0.055 H2 | 41 x 183 | 75,030 | `Python` | 11 | 32 s (11.1 min) | 0.69 GB (0.73) |
| Zst = 0.055 H2 | 41 x 367 | 150,470 | `PDRs` | 7 | 3.7 min (4.1 min) | 1.47 GB (1.47) |
| Zst = 0.055 H2 | 41 x 367 | 150,470 | `Python` | 7 | 108 s (10.9 min) | 0.96 GB (0.98) |
| Zst = 0.055 H2 | 83 x 91 | 75,530 | `PDRs` | 4 | 3.3 min (3.9 min) | 1.45 GB (1.45) |
| Zst = 0.055 H2 | 83 x 91 | 75,530 | `Python` | 4 | 34 s (41 s) | 0.56 GB (0.56) |
| diluted H2 | 41 x 91 | 37,310 | `PDRs` | 2 | 37 s (43 s) | 0.37 GB (0.37) |
| diluted H2 | 41 x 91 | 37,310 | `Python` | 2 | 2.9 min (5.4 min) | 0.33 GB (0.34) |
| diluted H2 | 41 x 183 | 75,030 | `PDRs` | 47 | 70 s (28.1 min) | 0.74 GB (0.74) |
| diluted H2 | 41 x 183 | 75,030 | `Python` | 15 | 25 s (12.0 min) | 0.68 GB (0.72) |
| diluted H2 | 41 x 367 | 150,470 | `PDRs` | 6 | 82 s (2.5 min) | 0.75 GB (1.47) |
| diluted H2 | 41 x 367 | 150,470 | `Python` | 6 | 94 s (25.0 min) | 0.95 GB (0.99) |
| diluted H2 | 83 x 91 | 75,530 | `PDRs` | 3 | 2.8 min (4.4 min) | 1.45 GB (1.45) |
| diluted H2 | 83 x 91 | 75,530 | `Python` | 3 | 20 s (41 s) | 0.55 GB (0.55) |
| methane | 25 x 61 | 56,425 | `Python` | 72 | 95 s (5.2 min) | 0.92 GB (1.02) |
| methane | 25 x 123 | 113,775 | `Python` | 32 | 4.4 min (9.0 min) | 1.73 GB (2.36) |
| methane | 25 x 247 | 228,475 | `Python` | 9 | 5.5 min (9.3 min) | 3.31 GB (3.44) |
| methane | 51 x 61 | 115,107 | `Python` | 22 | 2.6 min (15.4 min) | 1.81 GB (1.89) |

The converged solves of this version took 14.3 hours of wall time together, one core each (295 solves, 185 of them by `Python`), on a machine running two at a time.

`../figures/PDRs_solver_cost.png` shows the wall time per solve against the number of unknowns (left), the peak memory
(middle), and where the time of `Python` goes on the three methane grids (right; a = 0 cases).

## Figures

The figures are typeset by pdflatex through the PGF backend of Matplotlib, with the font of the paper (Computer Modern)
and its sizes (10 pt labels and ticks, 9 pt legends), at the text width of the paper (6.5 in), and with the pgfplots
look of the figures of the paper (inward ticks on all sides, light grid, framed legends, the xcolor colors of
`main.tex`).  They have no panel letters, and the panels are named by position (left, middle, and right; top, middle,
and bottom row).  Axis labels read "Name symbol [unit]" with units in brackets, including [1/s], descriptive sub- and
superscripts are upright (chi_ZZ^st, chi_LL^ref, (mdot_L/rho)_max), and solver names are typeset with `\texttt`
(`\texttt{maniL}`).  All text, the slope guides, and the reference lines (Zst, zero, chi_E, and the progress-variable
values of the 1-D manifold solutions) are black, and only the grid is gray (gray!20, as in the paper).  The field
plots show the normalized heat release rate omega_dot/omega_dot_max [-], with omega_dot =
-sum_k h_k mdot_k [W/m^3] (h_k the specific enthalpy including formation, mdot_k the
mass production rate, from Cantera) and omega_dot_max the maximum over (Z, Lambda) for
the solution in that panel.  `tools/figstyle.py` holds the style.

The following figures are new or redrawn in this version.

* `P1_edges_vs_R_finest_grids` shows the three systems on their finest grids (41 x 367, 41 x 367, and 25 x 247).  The
  right-hand panels show the displacement of the lower edge from the R = 0 position on the same grid,
  Lambda_m(0) - Lambda_m (filled), the extent past lambda_m, lambda_m - Lambda_m (open, dotted), and the displacement of
  the upper edge from R = 0, with guides of slope 1 and slope 2/5, labeled along their lines.  The edges are located by
  a cubic through four nodes (section 12).
* `P1_grid_convergence` shows, in the top row, Lambda_m(0) - Lambda_m against R on each Lambda grid (light to dark
  from coarse to fine), on the halved Z grid (orange triangles), and Richardson-extrapolated (black squares, with the GCI
  where the observed order is above 0.5), with guides of slope 1 and slope 2/5, and in the bottom row, the local
  log-slope between neighboring R on each grid, with lines at slope 1 and slope 2/5, labeled in each panel.  The gray
  bands are the R intervals over which the lower edge on the finest grid crosses the progress-variable value of a
  solution of the family that defines the reference (a knot, where the explicit term of mdot_L is discontinuous; none
  for the diluted hydrogen).
* `branch_end_CH4_vs_R` shows, on the left, chi_ext/chi_E against R (logarithmic above R = 0.003 and linear below, so
  that R = 0 is on the axis) for the methane scans on 25 x 61, 25 x 123, and 51 x 61 points (each against the chi_E of
  the same grid; the open symbols, dotted, give the end on the column Z = 0.0563 alone), the 25 x 25 `PDRs` scans of the
  previous version, and the Zst = 0.055 hydrogen on 41 x 91 and 41 x 183.  The middle panel shows the edges of the
  methane window at Zst at 0.99 x 26.684 1/s against lambda_m and lambda_u of the 1-D manifold solutions of `Python`
  there, and the right panel shows the burning margin m* along four of the 25 x 61 scans.
* `branch_end_scans_all_systems` is drawn as before, with the hydrogen scans on 41 x 183 points and methane on 25 x 61
  (`Python`).
* `P2_fields_*` and `P2_edge_shift_*` (hydrogen on 41 x 183, methane on 25 x 123) are the alignment figures of
  sections 4, 5, 7d, and 7e on the finer grids, and `P5bc_edge_shift_at_Zst_all_systems` is drawn with those cases.  The
  figures of the previous version on 41 x 91 and 25 x 25 points are not kept (their tables of edge slopes, species
  inclinations, and P5 are kept, as `*_41x91` and `*_25x25`).  In the methane edge figure, the top panel of the third column
  (constant a, R = 10) is empty, because there is no lower edge at Zst (section 7d), and the red points of the panel
  below it are the upper edge of the band below the window.
* `solver_cost_time_memory` shows, on the left, the wall time per solve against the number of unknowns (filled for
  this version and open for the computations of previous versions, from their logs), in the middle, the peak memory, and
  on the right, the time of `Python` split into Jacobians, factorizations, residuals, and solves on the three methane
  grids.

The notation of the figures (also suggested for their captions) is as follows.

* chi_E is the extinction value of chi_ZZ^st of the one-dimensional manifold (`maniZ`), at the turning point of the
  S-curve, with an italic E as Da_E in the paper (`results/S-curves_1D_manifolds.*`).  It is the chi_q of previous
  versions of these notes, and the keys of the JSON tables and of the logs keep that name (`chi_q`, `chi_ext_over_chiq`,
  `chi_over_chiq`).  chi_ext(R) is the end of the burning branch of the two-dimensional manifold (sections 3b and 7c).
* lambda_m and lambda_u are the progress-variable values (lambda = c(Zst)/c_eq(Zst)) of the middle- and upper-branch
  steady 1-D manifold solutions at the chi_ZZ^st of the solution shown, Lambda_m and Lambda_u are the lower and upper
  edges of the burning window at Zst, and Lambda_m(0) is the lower edge of the R = 0 solution on the same grid.
* The alignment figures (`P2_fields_*`, `P2_edge_shift_*`, and `P5bc_edge_shift_at_Zst_all_systems`) show the edges
  mdot_L = 0 of the `maniZL` solution, the layer inclination dLambda/dZ|_layer = chi_ZL/chi_ZZ of Eq. (tilt) of the
  paper, integrated from the a = 0 edges at Zst, and the zero of
  (mdot_L/rho)_{a=0} + chi_ZL (d2Y_ref/dZ dLambda)/(dY_ref/dLambda), the direct
  cross-diffusion term of the pinned reference (evaluated on the aligned solution) added to
  the source term of the a = 0 solution (sections 4 and 5).
* In `nonlinear_reference_construction`, Y_ref^1D is the reference interpolated in lambda through the steady 1-D
  manifold solutions (`tools/nlr.py`).  The 2% blend is Y_ref = 0.98 Y_ref^1D + 0.02 [Y_ref,u + Lambda (Y_ref,eq - Y_ref,u)],
  and the slope floor raises the Lambda-slopes of Y_ref^1D to 0.02 Y_ref,eq from the first interval below that up to
  Lambda = 1 and rescales those increments so that each column ends at equilibrium (section 1).  The floor is applied
  before the rescaling, so the final slopes can be below 0.02 Y_ref,eq, down to about 0.001 Y_ref,eq near Lambda = 1 on
  some columns away from Zst (0.0012 at Z = 0.71 for Zst = 0.055 and 0.0015 at Z = 0.044 for the diluted hydrogen), but
  they stay positive, and at Zst, they are 0.99 Y_ref,eq or more.
* In `P4_maniL_peak_vs_chiLL`, "linear in Lambda" is the fully linearized profile (all scalars linear in Lambda), the
  limit Da_Lambda = omega_dot_c/chi_LL -> 0 of previous versions of the paper.  The right-hand panel marks 1 - 2/beta,
  the peak location that the paper gives at Zst, where both reactants are depleted, for beta = 6.15 (line) and
  the range 4.2-7.8 of section 11 (band).
* The slope guides (`P1_edges_vs_R_finest_grids`, `branch_end_scans_all_systems`, `P1_grid_convergence`, and the 2/5
  draft of the paper) are lines of slope 1 and slope 2/5 drawn from the first point of the data, offset to run close to
  it (for methane in `P1_grid_convergence`, twice as far below, because the slope-1 guide would otherwise run between the
  series of the two Z grids), and labeled "slope 1" and "slope 2/5" along the lines, turned to their angle on the page
  and placed clear of the data.  The axes keep the limits they had with the guides named in a legend.
* An open circle in `P1_edges_vs_R_finest_grids` is a lower edge after the window has merged with a second band with mdot_L > 0 below
  it (methane, R = 30), and it is left out of the lines and slopes.
