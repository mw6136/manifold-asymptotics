"""Regenerate all tables in results/ and all figures (PDF + 1200 dpi PNG) of the papers' PDRs_* set from the run
directories.

    for f in run_archives/*.tar.xz; do tar -xf $f; done     # once, in the pdrs folder: creates runs/
    python3 tools/make_figures.py                            # about 30 min

The scripts write short working names; the last steps give the files their published names (result_names.py),
remove the working outputs that are not published, and move the figures to the paper's figures folder
(../figures next to the pdrs folder, or PDRS_FIGURES) under the names the papers use.  The figures are drawn in the
papers' style (FIG_PAPER=1: no panel letters).  tools/paper_copies.py redraws the figures alone (about 3 min).

Needs numpy, scipy, matplotlib (with a LaTeX installation: the figures are typeset by pdflatex
through the PGF backend, to match the paper) and Cantera (heat release, maniL linear limit).
"""
import os, subprocess, sys
from paths import OUT

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.environ.get("PDRS_FIGURES", os.path.join(HERE, "..", "..", "figures"))
os.environ["FIG_PAPER"] = "1"               # the figures as the papers show them (figstyle.py)
SYSTEMS = ["z055", "h2dil", "ch4"]   # the computations of the previous version: hydrogen 41 x 91, methane 25 x 25 (sections 4, 7d)
STEPS = [
    (["fig_scurves.py", OUT + "/scurves"], OUT + "/scurves.json"),         # S-curves (maniZ)
    (["fig_p4.py", OUT + "/p4_maniL"], OUT + "/p4_maniL.json"),             # P4 (maniL)
    (["lr_fields.py", OUT + "/lr_fields_chi1000"], None),                   # release (linear) reference
    (["lr_tables.py", OUT], None),
    (["fig_reference.py", OUT + "/reference_artifact"], None),              # eps-blend artifact vs slope floor
]
for s in SYSTEMS:
    STEPS += [
        (["chevron.py", s, "floor"], None),                                  # P2 along the layer
        (["budget.py", s, "floor"], None),                                   # why the edges move; P5b/c shifts
        (["align_table.py", s, "floor"], None),                              # P5 sensitivities
        (["shear.py", s, "floor"], None),                                    # P2 on the species fields
        (["fig_align.py", s, "floor"], None),
    ]
STEPS += [
    (["chevron.py", "z055", "eps02"], None),                                 # previous reference, for comparison
    (["budget.py", "z055", "eps02"], None),
    (["ch4_gridcheck.py", OUT + "/ch4_grid_check.json"], None),              # methane: 121-point check (python)
    (["tables_csv.py", OUT, "z055", "h2dil", "z055_eps02", "ch4"], None),   # CSV copies of the previous version's tables
    (["beta_layer.py", OUT + "/beta_L.json"], None),                 # beta_L from the 1-D S-curves
]
# this version: the nested grids (hydrogen 41 x 91/183/367 and 83 x 91, methane 25 x 61/123/247 and 51 x 61; systems.py
# references g91 ... g247), R = 0, the extinction scans on the finer grids, the cost of the computations
for s, ref in (("z055", "g183"), ("h2dil", "g183"), ("ch4c", "g123")):
    STEPS += [(["chevron.py", s, ref], None), (["budget.py", s, ref], None), (["align_table.py", s, ref], None),
              (["shear.py", s, ref], None), (["fig_align.py", s, ref], None)]
STEPS += [
    (["grid_study.py", OUT + "/grid_convergence"], None),                   # P1: all grids, Richardson, local slopes
    (["p1_tables.py", OUT + "/grid_convergence.json", OUT + "/p1_tables.json"], None),
    (["fold_grid.py", OUT + "/fold_grid"], None),                          # branch ends of each scan (and fold_scan
                                                                            # records of the copy's methane scans)
    (["fig_fold_r0.py", OUT + "/fold_grid.json", OUT + "/fold_r0"], None),   # the methane branch end as R -> 0
    (["fold_columns.py", OUT + "/fold_columns.json"], None),               # ... column by column, both Z grids
    (["knots.py", OUT + "/knots.json"], None),                             # knots of the reference near the window
    (["fig_p1b.py", OUT + "/p1_window", "z055:g367", "h2dil:g367", "ch4c:g247"], None),   # P1 on the finest grids
    (["fig_fold_scan.py", OUT + "/fold_scan", "z055:g183", "h2dil:g183", "ch4c:g61"], None),   # extinction scans
    (["fig_p5.py", OUT + "/p5_shift", "z055:g183", "h2dil:g183", "ch4c:g123"], None),   # P5b/P5c
    (["tables_csv.py", OUT, "z055_g183", "h2dil_g183", "ch4c_g123"], None),
    (["p2p5_counts.py", OUT, "z055_g183", "h2dil_g183", "ch4c_g123"], OUT + "/p2p5_counts.json"),
    (["chevron_data.py", OUT + "/chevron_h2dil_R1.json", "h2dil", "1", "g183"], None),   # data of the chevron draft
    (["perf.py", OUT + "/perf"], None),                                    # cost of each solve
]

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for args, capture in STEPS:
        print("==>", " ".join(args), flush=True)
        r = subprocess.run([sys.executable, os.path.join(HERE, args[0])] + args[1:], cwd=OUT,
                           stdout=subprocess.PIPE, text=True)
        if capture:
            with open(capture, "w") as fh:
                fh.write(r.stdout)
        else:
            sys.stdout.write(r.stdout)
        if r.returncode:
            sys.exit("%s failed (exit %d)" % (args[0], r.returncode))
    import result_names
    result_names.apply(OUT)                  # the published names of results/ (README.md lists them)
    result_names.to_figures(OUT, FIGDIR)     # the figures, to the paper's figures folder
