"""Names of the files in results/: the scripts write short working names; this maps them to the published names
(test, quantity, system, grid), and lists the working outputs that are not published (superseded by the finer grids).

  python3 result_names.py OUT_DIR        renames the files of OUT_DIR in place and removes the unpublished ones

Systems: H2-Zst0.055 (H2/N2 50/50, Zst = 0.055), H2-diluted (H2/N2 3/97, Zst = 0.49), CH4 (methane/air);
grids: Z x Lambda interior points.
"""
import sys
from pathlib import Path

SYS = {"z055_g183": "H2-Zst0.055_41x183", "h2dil_g183": "H2-diluted_41x183", "ch4c_g123": "CH4_25x123",
       "z055": "H2-Zst0.055_41x91", "h2dil": "H2-diluted_41x91", "ch4": "CH4_25x25"}

RENAME = {
    # P1 below the limit, the grids
    "p1_window": "P1_edges_vs_R_finest_grids",
    "grid_convergence": "P1_grid_convergence",
    "p1_tables": "P1_grid_converged_tables",
    "knots": "P1_reference_knots",
    "beta_L": "beta_L_estimates",
    "ch4_grid_check": "python_vs_PDRs_CH4_check",
    # P1 at the limit: the end of the burning branch
    "fold_scan": "branch_end_scans_all_systems",
    "fold_scan_R": "branch_end_scan_in_R_H2-diluted",
    "fold_grid": "branch_end_by_grid",
    "fold_r0": "branch_end_CH4_vs_R",
    "fold_columns": "branch_end_CH4_by_Z_column",
    # P2 and P5, all systems
    "p5_shift": "P5bc_edge_shift_at_Zst_all_systems",
    "p2p5_counts": "P2_P5_sign_counts",
    "chevron_h2dil_R1": "paper_chevron_data_H2-diluted_R1",
    # P4, the linear reference, the S-curves, the reference, the cost
    "p4_maniL": "P4_maniL_peak_vs_chiLL",
    "lr_alignment_sensitivity": "linear_reference_alignment_sensitivity_H2-diluted",
    "lr_fields_chi1000": "linear_reference_fields_H2-diluted_chi1000",
    "lr_sweep_chi1000": "linear_reference_sweep_H2-diluted_chi1000",
    "reference_artifact": "nonlinear_reference_construction",
    "scurves": "S-curves_1D_manifolds",
    "perf": "solver_cost_time_memory",
}
# P2 and P5 per system: the alignment cases on the finer grids, and the tables of the coarser grids they replaced
for old, new in SYS.items():
    RENAME["p2_slopes_" + old] = "P2_edge_slopes_" + new
    RENAME["shear_" + old] = "P2_species_shear_" + new
    RENAME["align_" + old] = "P5_T_OH_H_response_" + new
    RENAME["p5_shift_" + old] = "P5bc_edge_shift_at_Zst_" + new
for old in ("z055_g183", "h2dil_g183", "ch4c_g123"):
    new = SYS[old]
    RENAME[old + "_align_fields_const"] = "P2_fields_const_a_" + new
    RENAME[old + "_align_fields_tanh"] = "P2_fields_tanh_" + new
    RENAME[old + "_edges"] = "P2_edge_shift_" + new
    RENAME["chevron_" + old] = "P2_chevron_" + new
    RENAME["budget_" + old] = "P2_direct_term_budget_" + new

# superseded by the finer grids (figures, budgets and chevrons of the 41 x 91 and 25 x 25 alignment cases) or by a
# later reference (eps02); their tables of slopes, species inclinations, and P5 stay, under the names above
DROP = ["z055_align_fields_const", "z055_align_fields_tanh", "z055_edges", "h2dil_align_fields_const",
        "h2dil_align_fields_tanh", "h2dil_edges", "ch4_align_fields_const", "ch4_align_fields_tanh", "ch4_edges",
        "budget_z055", "budget_h2dil", "budget_ch4", "budget_z055_eps02", "chevron_z055", "chevron_h2dil",
        "chevron_ch4", "chevron_z055_eps02", "p2_slopes_z055_eps02", "p5_shift_z055_eps02", "p1_window_ch4_grids"]


def new_name(path_name):
    """published file name of a working file name (None: not published); unknown names are kept"""
    stem, dot, ext = path_name.partition(".")
    if stem in DROP:
        return None
    return RENAME.get(stem, stem) + dot + ext


def apply(out):
    out = Path(out)
    for f in sorted(out.iterdir()):
        if not f.is_file():
            continue
        n = new_name(f.name)
        if n is None:
            f.unlink()
        elif n != f.name:
            f.replace(out / n)


# The figures of results/ live in the paper's figures folder (../figures next to the pdrs folder), under the names
# the papers use; results/ keeps their data.  Published stem in results/ -> name in figures/.
PAPER_FIGURES = {
    "S-curves_1D_manifolds": "PDRs_S_curves",
    "nonlinear_reference_construction": "PDRs_reference_construction",
    "solver_cost_time_memory": "PDRs_solver_cost",
    "linear_reference_fields_H2-diluted_chi1000": "PDRs_linear_reference",
    "P1_edges_vs_R_finest_grids": "PDRs_P1_edges",
    "P1_grid_convergence": "PDRs_P1_grids",
    "branch_end_scans_all_systems": "PDRs_branch_ends",
    "branch_end_CH4_vs_R": "PDRs_branch_end_CH4",
    "P2_fields_const_a_H2-diluted_41x183": "PDRs_fields_const_H2_dil",
    "P2_fields_tanh_H2-diluted_41x183": "PDRs_fields_tanh_H2_dil",
    "P2_fields_const_a_H2-Zst0.055_41x183": "PDRs_fields_const_H2_055",
    "P2_fields_tanh_H2-Zst0.055_41x183": "PDRs_fields_tanh_H2_055",
    "P2_fields_const_a_CH4_25x123": "PDRs_fields_const_CH4",
    "P2_fields_tanh_CH4_25x123": "PDRs_fields_tanh_CH4",
    "P2_edge_shift_H2-diluted_41x183": "PDRs_edges_H2_dil",
    "P2_edge_shift_H2-Zst0.055_41x183": "PDRs_edges_H2_055",
    "P2_edge_shift_CH4_25x123": "PDRs_edges_CH4",
    "P5bc_edge_shift_at_Zst_all_systems": "PDRs_P5_edge_shift",
    "P4_maniL_peak_vs_chiLL": "PDRs_P4_maniL",
}


def to_figures(out, figdir):
    """move the figures (PDF and PNG) of results/ to the paper's figures folder under their paper names"""
    out, figdir = Path(out), Path(figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    for f in sorted(out.iterdir()):
        if f.suffix not in (".pdf", ".png"):
            continue
        stem = f.name.rsplit(".", 1)[0]
        if stem in PAPER_FIGURES:
            f.replace(figdir / (PAPER_FIGURES[stem] + f.suffix))
        else:
            f.unlink()                      # each figure of results/ is one of the papers'


def find(out, old_name):
    """the file of a working name in a folder holding either the working or the published names"""
    out = Path(out)
    if (out / old_name).exists():
        return out / old_name
    n = new_name(old_name)
    return out / n if n else out / old_name


if __name__ == "__main__":
    apply(sys.argv[1])
