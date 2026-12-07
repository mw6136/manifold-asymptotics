r"""Redraw the PDRs figures of the papers (main.tex, cnf-template.tex, cnf-supplement.tex), figures/PDRs_<name>.pdf
and .png, from results/ and the run directories without recomputing the tables: the figures tools/make_figures.py
also writes, drawn by the scripts of this folder with FIG_PAPER=1 (no panel letters, the papers' notation;
figstyle.py).

  python3 tools/paper_copies.py [--figures ../figures] [--no-png]   (from the pdrs folder; about 3 min)

The scripts read the outputs of other scripts under their working names, so results/ is first copied to a temporary folder
under those names (result_names.py gives the map); the run directories are read from runs/ as usual
(make_figures.py: unpack run_archives/ first).
"""
import argparse, os, shutil, subprocess, sys, tempfile
from pathlib import Path
from paths import OUT, RUNS
import result_names as RN

HERE = Path(__file__).resolve().parent

# paper name: (script and arguments with {st} for the staging folder, working output stem)
JOBS = {
    "PDRs_S_curves": (["fig_scurves.py", "{st}/out/scurves"], "out/scurves"),
    "PDRs_P4_maniL": (["fig_p4.py", "{st}/out/p4_maniL"], "out/p4_maniL"),
    "PDRs_linear_reference": (["lr_fields.py", "{st}/out/lr_fields_chi1000"], "out/lr_fields_chi1000"),
    "PDRs_reference_construction": (["fig_reference.py", "{st}/out/reference_artifact"], "out/reference_artifact"),
    "PDRs_P1_edges": (["fig_p1b.py", "{st}/out/p1_window", "z055:g367", "h2dil:g367", "ch4c:g247"], "out/p1_window"),
    "PDRs_P1_grids": (["grid_study.py", "{st}/out/grid_convergence"], "out/grid_convergence"),
    "PDRs_branch_ends": (["fig_fold_scan.py", "{st}/out/fold_scan", "z055:g183", "h2dil:g183", "ch4c:g61"],
                         "out/fold_scan"),
    "PDRs_branch_end_CH4": (["fig_fold_r0.py", "{st}/fold_grid.json", "{st}/out/fold_r0"], "out/fold_r0"),
    "PDRs_P5_edge_shift": (["fig_p5.py", "{st}/out/p5_shift", "z055:g183", "h2dil:g183", "ch4c:g123"],
                           "out/p5_shift"),
    "PDRs_solver_cost": (["perf.py", "{st}/out/perf"], "out/perf"),
}
# fig_align.py writes the field and edge figures of one system into the staging folder itself
ALIGN = {"h2dil": ("g183", "H2_dil"), "z055": ("g183", "H2_055"), "ch4c": ("g123", "CH4")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--figures", default=str(HERE.parent.parent / "figures"),
                    help="the papers' figure folder (default: ../figures next to the pdrs folder)")
    ap.add_argument("--no-png", action="store_true", help="the PDFs only, without the 1200 dpi PNGs")
    a = ap.parse_args()
    dest = Path(a.figures)
    dest.mkdir(parents=True, exist_ok=True)
    inv = {new: old for old, new in RN.RENAME.items()}
    st = Path(tempfile.mkdtemp(prefix="pdrs_paper_"))
    try:
        for f in Path(OUT).iterdir():                     # results/ under the working names
            if f.is_file():
                stem, ext = f.name.rsplit(".", 1)
                shutil.copy(f, st / (inv.get(stem, stem) + "." + ext))
        (st / "out").mkdir()
        if (st / "ch4_grid_check.json").exists():          # fig_p1b.py reads it next to its output
            shutil.copy(st / "ch4_grid_check.json", st / "out")
        env = dict(os.environ, FIG_PAPER="1", PDRS_OUT=str(st), PDRS_RUNS=RUNS)
        runs = [(name, [x.format(st=st) for x in args], stem) for name, (args, stem) in JOBS.items()]
        for system, (ref, short) in ALIGN.items():
            tag = "%s_%s" % (system, ref)
            runs.append((None, ["fig_align.py", system, ref], None))
            for kind, stem in (("const", tag + "_align_fields_const"), ("tanh", tag + "_align_fields_tanh")):
                JOBS["PDRs_fields_%s_%s" % (kind, short)] = (None, stem)
            JOBS["PDRs_edges_%s" % short] = (None, tag + "_edges")
        for name, args, _ in runs:
            print("==>", " ".join(args), flush=True)
            r = subprocess.run([sys.executable, str(HERE / args[0])] + args[1:], cwd=str(st), env=env,
                               stdout=subprocess.DEVNULL)
            if r.returncode:
                sys.exit("%s failed (exit %d)" % (args[0], r.returncode))
        for name, (_, stem) in JOBS.items():
            for ext in ("pdf",) if a.no_png else ("pdf", "png"):
                shutil.copy(st / (stem + "." + ext), dest / (name + "." + ext))
            print("  " + name)
        print("wrote %d figures to %s" % (len(JOBS), dest))
    finally:
        shutil.rmtree(st, ignore_errors=True)


if __name__ == "__main__":
    main()
