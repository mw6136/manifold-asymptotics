"""P5/P5b/P5c at Zst: shift of the burning-window edges, change of their slope near Zst, and the
largest change of T, OH and H caused by alignment (p2p5.compare), for each aligned case.

  python3 align_table.py SYSTEM REF      ->  out/align_<tag>.json
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import p2p5
import systems as SY


def run(system, ref):
    Y = SY.SYSTEMS[system]
    f = lambda x, n=4: "   -   " if x is None else ("%+.*f" % (n, x))
    rows = []
    for R in SY.SYSTEMS[system]["align_R"]:
        for c in ["const_p05", "const_m05", "tanh_p1", "tanh_m1"]:
            d = SY.case(system, ref, "R%s_%s" % (R, c))
            if not Path(d, "summary.json").exists():
                continue
            r = p2p5.compare(SY.case(system, ref, "ll_R%s" % R), d, hw=Y["hw"], guess=SY.guess(system, ref))
            r["label"] = "R=%s %s" % (R, c)
            rows.append(r)
            print("%-16s shift lo %s up %s | tilt lo meas %s pred %s | tilt up meas %s pred %s | dT %5.1f K (%.3f) dOH %.3f dH %.3f" % (
                r["label"], f(r["shift_lower"]), f(r["shift_upper"]), f(r["tilt_meas_lower"], 2), f(r["tilt_pred_lower"], 2),
                f(r["tilt_meas_upper"], 2), f(r["tilt_pred_upper"], 2), r["dT_max_K"], r["dT_rel_max"], r["dOH_rel_max"],
                r["dH_rel_max"]))
    json.dump(rows, open(OUT + "/align_%s.json" % SY.tag(system, ref), "w"), indent=1)
    return rows


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "z055", sys.argv[2] if len(sys.argv) > 2 else "floor")
