# `PDRs` computations for the manifold-asymptotics paper

This folder holds a patched build of `PDRs` Release 1.0 (Mueller 2020), the
scripts used to run it, and the computations that test the paper's predictions.
The findings are in `RESULTS.md`.  The original `PDRs-Release-1_0` folder was not
modified.

```
README.md                        this file (what is here, building PDRs, reproducing the results, the changes to PDRs)
RESULTS.md                       what was tested, what came out, caveats
results/                         tables (JSON, CSV) of RESULTS.md, named by test, quantity, system, and grid (see
                                 "Result files" below); their figures are in the paper's ../figures folder
tools/                           mechanism converter, drivers of the computations, nonlinear-reference builder, Python
                                 (the maniZL equations solved in Python), analysis, figures
run_archives/                    the run directories as .tar.xz archives, numbered in the order they were made
                                 (run_archives/README.md lists what each holds); each archive unpacks into the
                                 same runs/
PDRs/                            the patched PDRs Release 1.0, with PDRs-Release-1_0-patched.tar.gz (the full source
                                 tree, with the release and the changes listed below), patches/pdrs_release_1_0.diff (the same
                                 changes as a unified diff against the release), build_pdrs.sh (builds SUNDIALS 4.1.0
                                 and PDRs with gfortran), mechs/ (ucsd_h2.* from UCSD_H2_reduced.yaml, gri30.* and
                                 gri30n.* = GRI-Mech 3.0 without nitrogen chemistry, in PDRs format, with the YAML
                                 sources)
```

## Result files

The names in `results/` give the test of the paper (P1, P2, P4, P5), the quantity, the system, and the grid
(interior points, Z x Lambda).  The figures (PDF and 1200 dpi PNG) are in the paper's `../figures` folder, named as the papers use them.  `RESULTS.md` refers to each figure by the name of its data in `results/`, as listed below.

| data in `results/` | figure in `../figures/` |
|---|---|
| `S-curves_1D_manifolds` | `PDRs_S_curves` |
| `nonlinear_reference_construction` (no data file) | `PDRs_reference_construction` |
| `solver_cost_time_memory` | `PDRs_solver_cost` |
| `linear_reference_fields_H2-diluted_chi1000` (data in `linear_reference_sweep_H2-diluted_chi1000`) | `PDRs_linear_reference` |
| `P1_edges_vs_R_finest_grids` | `PDRs_P1_edges` |
| `P1_grid_convergence` | `PDRs_P1_grids` |
| `branch_end_scans_all_systems` | `PDRs_branch_ends` |
| `branch_end_CH4_vs_R` (data in `branch_end_by_grid` and `branch_end_CH4_by_Z_column`) | `PDRs_branch_end_CH4` |
| `P2_fields_const_a_<system>`, `P2_fields_tanh_<system>` (41 x 183, 25 x 123) | `PDRs_fields_const_<system>`, `PDRs_fields_tanh_<system>` |
| `P2_edge_shift_<system>` (data in `P2_edge_slopes_<system>`) | `PDRs_edges_<system>` |
| `P5bc_edge_shift_at_Zst_all_systems` | `PDRs_P5_edge_shift` |
| `P4_maniL_peak_vs_chiLL` | `PDRs_P4_maniL` |

with `<system>` = `H2-diluted_41x183` -> `H2_dil`, `H2-Zst0.055_41x183` -> `H2_055`, `CH4_25x123` -> `CH4`.

| prefix | what | RESULTS.md |
|---|---|---|
| `P1_` | the burning window at Zst against R below the extinction limit, with the edges on the finest grids, the grid convergence, the grid-converged tables, and the knots of the reference | 3a, 7b, 8, 12 |
| `branch_end_` | P1 at the limit, the end of the burning branch chi_ext(R) (scans in chi_ZZ for each system, by grid, methane against R and by Z column, and the scan of the diluted hydrogen in R) | 3b, 7c |
| `P2_` | alignment, with the fields and their mdot_L = 0 edges (`P2_fields_const_a_*`, `P2_fields_tanh_*`), the edge shifts along Z (`P2_edge_shift_*`, `P2_edge_slopes_*`), the chevron and the direct cross-diffusion term (`P2_chevron_*`, `P2_direct_term_budget_*`), the inclination of the species fields (`P2_species_shear_*`), and `P2_P5_sign_counts` | 4, 7d |
| `P5_`, `P5bc_` | what alignment changes in T, OH, and H (`P5_T_OH_H_response_*`); the shift of the window edges at Zst (`P5bc_edge_shift_at_Zst_*`) | 5, 7e |
| `P4_` | the peak of mdot_L against chi_LL from `maniL` | 6 |
| `linear_reference_` | the release (linear) reference for the diluted hydrogen at 1000 1/s | 2 |
| `S-curves_1D_manifolds`, `nonlinear_reference_construction`, `beta_L_estimates` | the 1-D manifolds (`maniZ`), the construction of the nonlinear reference, beta_L from the S-curves | 1, 11 |
| `python_vs_PDRs_CH4_check` | `Python` against `PDRs` on the same methane solutions (25 x 61) and the preliminary 25 x 121 check | 7a |
| `solver_cost_time_memory` | wall time, CPU time, peak memory, and iterations of each solve | 13 |
| `paper_chevron_data_H2-diluted_R1` | the data of the paper's chevron figure (`../figures/Manifold_Asymptotics_Chevron`) | 11 |

The systems are `H2-Zst0.055` (H2/N2 50/50, Zst = 0.055), `H2-diluted` (H2/N2 3/97, Zst = 0.49), and `CH4` (methane/air, Zst = 0.055), and the `_all_systems` files hold all three.  The grids are `41x183` (hydrogen) and `25x123` (methane) for the alignment cases of this version, `41x91` and `25x25` for the tables of the alignment cases of the previous version (the coarser grids the text compares with), and `finest_grids`, which stands for 41 x 367 and 25 x 247.

## Building

`cd PDRs && ./build_pdrs.sh [prefix]` downloads SUNDIALS 4.1.0, builds it with the Fortran 77
interfaces, unpacks the patched tree, and builds `PDRs/PDRs-Release-1_0-patched/bin/pdrs`.
The build requires gfortran, a C compiler, cmake, and curl (on Windows, a Linux environment such as WSL; only Linux was tested).  The patch also applies to a clean release (`cd PDRs-Release-1_0 && patch -p1 < /path/to/pdrs/PDRs/patches/pdrs_release_1_0.diff`).  Built from this tree on the machine used for the computations, with gfortran 13.3, the binary is byte-identical to the one that produced them.

## Reproducing the results

```
for f in run_archives/*.tar.xz; do tar -xf $f; done   # creates runs/ (GNU tar, or the tar built into Windows 10+)
python3 tools/make_figures.py       # all tables in results/ and all figures in ../figures/PDRs_* (about 30 min)
python3 tools/paper_copies.py       # the figures alone, from results/ and runs/ (about 3 min)
```

The tools find `PDRs`, the mechanisms, the run directories, and the output folder through
`tools/paths.py`; override with `PDRS_BIN`, `PDRS_MECHS`, `PDRS_RUNS`, `PDRS_OUT`.
Python needs NumPy, SciPy, Matplotlib, and Cantera 3, and for `Python` (`maniZL` in Python, `tools/ptc.py`) MKL
PARDISO through `pypardiso` (`pip install pypardiso`; `--solver superlu` runs without it, 8-16 times slower and with
three times the memory); the figures are typeset with LaTeX
(pdflatex, through matplotlib's PGF backend, so that the fonts and notation match the
paper), so a TeX installation with amsmath is needed as well.  `tools/systems.py` lists the
systems (Zst = 0.055 hydrogen `z055`, diluted hydrogen `h2dil`, and methane, `ch4` on 25 x 25
and `ch4f` on 25 x 61 points with `PDRs`, `ch4c` with `Python`) and where their computations are, with the nested grids
of this version as references `g91`, `g183`, `g367` (hydrogen) and `g61`, `g123`, `g247` (methane), e.g.
`fig_p1b.py OUT z055:g367 ch4c:g247`; `tools/figstyle.py` holds the figure style.

The tools below recompute the solutions instead of re-plotting them, apart from `tools/plot_case.py` (last row), which draws one solution for a quick look.  The times are for one core of a 2-core cloud VM, with two computations at a time.  The grids, in interior points (Z x Lambda), are 41 x 91, 183, and 367 for the hydrogen computations with the nonlinear reference, 25 x 25, 61, 123, and 247 for methane, 83 x 91 and 51 x 61 for the Z check, and 41 x 49 for the computations with the release reference.  `RESULTS.md` section 13 and `results/solver_cost_time_memory.*` give the cost of each solve.

| what | how | time |
|---|---|---|
| S-curves and the nonlinear-reference families | `tools/scurve2.py`, `tools/build_family_*.py` (run inside `runs/nlr_*`) | minutes (about 20 min for methane) |
| turning point of the S-curve of the methane 1-D manifold with the full GRI-Mech 3.0 on 199 points (28.61 1/s in `RESULTS.md` section 1), by Newton probes from the upper branch | `tools/scurve_ch4_fold.py CHI START.Y STEP TOL` (run inside `runs/scurve_ch4b`) | 15-45 s per probe |
| steady 1-D manifold solutions added to a family at a chosen chi_ZZ (426 1/s for Zst = 0.055 and 1000 1/s for the diluted hydrogen, in `runs/nlr_*/family_extra/`) | `tools/add_members.py FAM_DIR CHI[,CHI ...]` | seconds per solution |
| reduced methane mechanism | `tools/make_gri30_nonox.py` then `tools/mech2pdrs.py` | seconds |
| nonlinear-reference start profile | `tools/floor_start.py` (cold from a family, or warm from a solution with `--base`) | seconds |
| a continuation chain (R sweep, alignment cases) | `tools/chain.py runs/chain_*.json` (stops if a solution has lost the burning window) | 1-4 min per hydrogen case |
| the first computations with the nonlinear reference at Zst = 0.055 (the 2% blended reference, 41 x 91 points), with the start profile and the R sweep | `tools/pipeline_h2z055.py` (through `tools/nlr_start.py` and `tools/chain.py`; writes `runs/zl_nlr_z055`, archived as `runs/zl_nlr_z055_eps02`) | 0.5-2 min per case (22 min for R = 0.03) |
| the alignment cases of those computations, each continued from its a = 0 solution (`runs/zl_nlr_z055_eps02/align`) | `tools/run_align.py CONFIG.json ROOT` (CONFIG lists `defaults` and `cases`, each case with a `name`, a `start_file`, and options of `zl_tools.run_case`; the file used for the archived cases was not kept, and their `in.input` and `summary.json` hold the settings) | 1-2 min per case |
| re-solving converged cases with a new reference | `tools/rebase.py` | 1-4 min per hydrogen case |
| end of the burning branch at fixed R (or, with `R=CHI`, at fixed chi_ZZ) | `tools/fold_scan.py SYSTEM floor R START_CASE [--from SCAN_DIR]` | 10-20 solves of 1-4 min |
| relaxing the fast intermediates of a start profile (methane) | `tools/relax_start.py` | seconds |
| `Python`, the `maniZL` residual in Python, with pseudo-transient continuation toward a steady solution (PARDISO; `--ref H2O --keep-bcs` for the hydrogen cases) | `tools/zlres.py`, `tools/ptc.py START OUT --mech MECH --chizz X --chill Y [--cross a --model constant\|tanh] [--resume U.npy] [--solver pardiso\|superlu]` | for methane, 1-5 min per case on 25 x 61 (0.9-1.1 GB), 2-9 min on 25 x 123 (1.8 GB), and 4-9 min on 25 x 247 (3.4-3.5 GB); for hydrogen, 0.4-11 min on 41 x 183 and 41 x 367 (0.5-1.0 GB), and up to 25 min for a continuation to R = 0 |
| the methane R sweep and alignment cases in `Python`, then `PDRs` on each (the result) | `tools/ch4_sweep.py chain\|polish [--grid L25\|L61]`, `tools/ch4_pdrs.py` | 1-3 KINSOL iterations of `PDRs`, 3-8 min per case on 25 x 25, 13-17 min on 25 x 61 |
| a methane solution moved onto another Lambda grid | `tools/regrid_start.py` | seconds |
| the nested Lambda grids of this version, and a case moved onto another Z grid | `tools/gridfam.py`, `tools/regrid2d_start.py` | seconds |
| hydrogen on a finer grid, with `Python` and then `PDRs` (the result) | `tools/h2_grid.py SYSTEM N CASE [CASE ...] [--from CASE] --via-copy` | `Python` 0.4-25 min, then `PDRs` 0-2 KINSOL iterations (0.5-4 min) |
| methane with `Python` on any grid, for the a = 0 sweep, R = 0, the alignment cases, and the extinction scans | `tools/ch4_grid.py sweep\|zero\|align\|fold N ... [--gdir DIR] [--from R0 X0] [--steps ...]` | 1-9 min per solve |
| 1-D manifold solutions from `Python`, with their progress-variable values at chi_ZZ and chi_E through the turning point in lambda | `tools/flamelet1d.py` | 1-2 min |
| steady 1-D manifold solutions at the chi_ZZ of the computations (their progress-variable values) | `tools/members_at.py FAM_DIR CHI` | seconds |
| Z-refined families and the a = 0 cases on them | `tools/zref.py prep\|run SYSTEM ...`, `tools/zref_fam.py`, `tools/fam_from_dirs.py` | about 30 min for the families; the cases as above |
| wall time, CPU time, and peak memory of a computation | `tools/meter.py OUT.json [--timeout S] -- COMMAND` (used by `zl_tools.run_case`) | - |
| linear-solver benchmark (SuperLU against PARDISO on one methane Jacobian) | `tools/bench_mkjac.py`, `tools/bench_lu.py`, `tools/bench_lu2.py` | minutes |
| end of the methane burning branch at fixed R | `tools/ch4_fold.py R` | 5-25 min per solve |
| steady methane 1-D manifold solutions at chi_ZZ = 22.1 1/s (lambda_m and lambda_u) | `tools/ch4_members_chizz.py` (run inside `runs/nlr_ch4n`) | seconds |
| methane window at Zst on 25 x 121 points (`Python`) against 25 x 61 (previous version) | `tools/ch4_gridcheck.py` (part of `make_figures.py`) | 1 min |
| grid convergence, branch ends, knots of the reference, cost (part of `make_figures.py`) | `tools/grid_study.py`, `tools/p1_tables.py`, `tools/fold_grid.py`, `tools/fig_fold_r0.py`, `tools/fold_columns.py`, `tools/knots.py`, `tools/perf.py`, `tools/p2p5_counts.py` | minutes |
| `maniL` (P4) | `tools/run_maniL_p4.py` | seconds |
| computations with the release (linear) reference | `tools/lr_base.py` then `tools/chain.py` with `runs/zl/chain_LR_chi1000.json` | 6 min, then 20-60 s per case |
| mdot_L of a start state, offline (Cantera) | `tools/mdot_kernel.py`, `tools/refcheck.py` | seconds |
| beta_L from the 1-D S-curve at extinction, with the model checks (RESULTS.md section 11) | `tools/beta_layer.py` | 20 s |
| contour maps of one solution for a quick look (T, mdot_L/rho with its zero contour, heat release, and OH) | `tools/plot_case.py CASE_DIR [OUT.png]` | seconds |

Paths inside the archived `in.input`, `summary.json`, and chain `*.json` files are
those of the machine the computations were made on.  The analysis reads each case's own
`out/` folder, so it does not depend on them; to re-run a chain, edit the `start` and `root` entries of the chain file.

## Changes to the release

Portability changes, needed to build without Intel compilers or MKL and without CEQ, are listed below.

* `src/Makefile.in` for gfortran (`-fallow-argument-mismatch -fallow-invalid-boz`).
* `src/library/vml_shim.f90` provides `VDERFCINV` (the only MKL routine `PDRs` uses), an inverse complementary error function (rational start and two Halley steps).
* `src/library/gnu_compat.f90` provides `iargc` for gfortran.
* `src/ceq/ceq_system.f90` is a stand-in for the `ceq_system` module of CEQ, with the calls that `PDRs` makes (`ceq_sys_init`, `ceq_state`), which compute adiabatic, isobaric equilibrium by Gordon-McBride element-potential minimization (NASA RP-1311).  Adiabatic
  flame temperatures agree with Cantera to < 0.001 K.
* `src/chemistry/mech.f90` used an integer as a logical, which gfortran rejects.

The solver options below are all off by default, so the release behavior is unchanged unless an input file asks for them.

| input key | default | what it does |
|---|---|---|
| `Initial transient` | `.true.` | `.false.` calls KINSOL first and falls back to the pseudo-transient only on failure (continuation from a converged start profile) |
| `Constrain reference species` | `.false.` | In `maniZL`, the residual of the reference variable c = sum_j w_j Y_j is identically zero (the equation for c defines mdotL), which makes the KINSOL Jacobian singular.  This option replaces the rows of the first reference species by `c - c(start profile)` (with one reference species, `Y_ref - Y_ref(start profile)`); the other reference species keep their own equations |
| `Reset reference species` | `.false.` | In `maniZL`, resets the reference species to the linear reference after reading a start profile |
| `Maximum steady attempts` | unlimited | caps the transient/KINSOL retry loop (exit code 3 when exhausted) |
| `KINSOL maximum iterations` | 10000 | |
| `KINSOL global strategy` | 1 | 0 = plain Newton, 1 = line search |
| `Scaling floor` | 1e-60 | floor on species maxima in the KINSOL scalings, now computed from the state handed to KINSOL (a species absent from the initial guess gave an infinite scaling and an unattainable tolerance; this is what stalled GRI-Mech 3.0) |
| `Cross dissipation model` | `constant` | `tanh` sets a = s tanh[2(Zst - Z) / delta_Z] (Novoselov et al. 2021, Eq. 48), with `Scalar dissipation rate CROSS` = s |
| `Alignment width` | Zst(1-Zst) | delta_Z of the tanh model |
| `Transient time` | 10/max(chi) | pseudo-time of each CVODE stretch before a KINSOL attempt |
| `Upwind smoothing` | 0 | In `maniZL`, blends the backward and forward Lambda differences smoothly across mdotL = 0 (experimental and not used for the reported solutions) |

The bugs below were fixed in the release, and these fixes change the behavior even with the defaults.

* `FKINSETIIN("MAX_NITERS", ...)` passed a default integer where the SUNDIALS
  Fortran interface reads a C `long`, so KINSOL's iteration limit was whatever
  the neighboring memory made it (in practice unlimited).  Now passed as
  `int(..., 8)`.
* In `maniZL`, `upwindsign` was missing from the OpenMP `PRIVATE` list in
  `maniZL_computerhs`, so with more than one thread the upwind direction of one
  grid point could be taken from another.
* In `maniZL`, the start-profile file name was held in a 128-character string, so a
  longer path was silently truncated and the open failed unnoticed (`iostat` was
  not checked); `PDRs` then stopped with an end-of-file error in the read.  Now
  8192 characters, and a failed open stops with a message.
* In `maniL`, `End time` was tested for with that key but read with the key
  `End_time`, so a user-set end time was not read.

## Nonlinear reference

The paper's analysis uses the nonlinear reference of Novoselov et al. (2021), in which each steady nonpremixed 1-D manifold solution lies at a single value of Lambda.  The release implements the
linear reference only, but `maniZL` does not change the reference species from the initial guess (the equation for the reference is the definition of mdotL), so any reference can be
imposed through the start profile.  `tools/nlr.py` builds the reference from `PDRs` itself.  Steady 1-D manifold solutions are computed with `maniZ` on the 2-D Z grid along the upper branch to the extinction turning point and back down the middle branch (Newton from a guess reflected through the turning point).  Each solution is placed at the progress-variable value `lambda = c(Zst) / c_eq(Zst)`, with c the reference variable (Y_H2O for hydrogen), and the reference is interpolated in lambda between the solutions (monotone cubic, PCHIP) and to the mixing line and equilibrium at the ends.  Solutions that are not monotone in lambda at some Z are dropped.

The regularization (`tools/floor_start.py`, `nlr.reference_states(..., floor=0.02, local=True)`) deals with the division of mdotL by dY_ref/dLambda, which the family leaves nearly zero near Lambda = 1, where all upper-branch solutions share the Burke-Schumann outer state.  On each Z column, from the first Lambda-interval whose slope is below 0.02 Y_eq(Z) up to Lambda = 1, the slopes are raised to that floor and the increments rescaled so that the column still ends at equilibrium.  Below that interval, the reference is the family itself.  At Zst, Y_ref(Zst, Lambda) = Lambda Y_eq(Zst) still holds, and the region of the burning window is not changed.  (The previous version blended 2% of the linear reference into Y_ref, which carried the equilibrium cusp at Zst into the reference, and a first floor version rescaled whole columns, which left small steps in Y_ref across Z where the floor switches on.  Both are compared in `RESULTS.md`.)

For the diluted hydrogen, the middle-branch solutions with chi < 100 1/s (lambda below 0.47) are dropped (`--chi-cut 100`).  Near the ignition end, these unstable solutions are thin, tent-shaped profiles, and blending them with the mixing line puts
chi_ZZ/2 Y_ref,ZZ / Y_ref,L of order -2e5 1/s under the whole lower part of the
manifold.

For methane, the mechanism is GRI-Mech 3.0 without nitrogen chemistry (`tools/make_gri30_nonox.py`, 36 species, 219 reactions; `PDRs/mechs/gri30n.*`) on the 25-point Z grid.  H2O cannot serve as the reference here.  On the rich side of the methane 1-D manifold solutions (Z >= 0.078), H2O exceeds the equilibrium value (equilibrium holds more of the hydrogen as H2 and of the carbon as CO), so no reference built on H2O can rise monotonically to equilibrium, and the regularization has to squeeze whole columns (mdotL ~ 5e6 1/s next to Lambda = 1, where Newton stalled).  The methane start profiles use c = Y_CO2 + Y_CO + Y_H2O + Y_H2 instead (`Reference species : CO2 CO H2O H2` in `PDRs`, with weights 1), which the solutions approach monotonically everywhere but on the last rich column, and which peaks near Zst like H2O.
`maniZL` was extended for several reference species (see the options table).  The combination c is pinned to the start profile, and the change of c by the floor is shared
among the four species in proportion.  KINSOL does not converge from these profiles (scaled residual 377-737, dominated by C1/C2 radicals out of balance between the 1-D manifold solutions), so each methane case is first brought near the solution with `Python`, the `maniZL` residual in Python, in pseudo-time (`tools/zlres.py`, `tools/ptc.py`), and `PDRs` converges the case from there (`RESULTS.md`, section 7a).  The progress-variable values of the steady 1-D manifold solutions at the chi_ZZ of the computations, in this reference, are in `runs/nlr_ch4n/members_chizz.json`.
