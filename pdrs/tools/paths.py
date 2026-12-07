"""Where the tools find PDRs, the mechanisms, the run directories and the output folder.
Each can be overridden with an environment variable:

  PDRS_BIN    the pdrs executable          (default: ../PDRs/PDRs-Release-1_0-patched/bin/pdrs, built by
                                            ../PDRs/build_pdrs.sh)
  PDRS_MECHS  PDRs-format mechanisms        (default: ../PDRs/mechs)
  PDRS_RUNS   run directories               (default: ../runs, unpacked from ../run_archives/*.tar.xz)
  PDRS_OUT    figures and tables            (default: ../results)
"""
import os

_pkg = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDRS = os.environ.get("PDRS_BIN", os.path.join(_pkg, "PDRs", "PDRs-Release-1_0-patched", "bin", "pdrs"))
MECHS = os.environ.get("PDRS_MECHS", os.path.join(_pkg, "PDRs", "mechs"))
RUNS = os.environ.get("PDRS_RUNS", os.path.join(_pkg, "runs"))
OUT = os.environ.get("PDRS_OUT", os.path.join(_pkg, "results"))
