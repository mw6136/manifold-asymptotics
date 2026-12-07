"""Tables for the linear-reference (release) maniZL computations, diluted hydrogen (3% H2 by mass in N2,
Zst = 0.49), chi_ZZ = 1000 1/s:

lr_sweep_chi1000.json         per chi_LL: fraction of the manifold with mdot_L > 0, the range of
                              mdot_L/rho along Lambda at Zst (the negative strip of the linear
                              reference), peak heat release and where it is, peak temperature
lr_alignment_sensitivity.json per alignment case (R = 10): largest change of T and of the O, H, OH
                              mass fractions relative to the a = 0 solution (P5)
"""
from paths import RUNS
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A

ROOT = Path(RUNS + "/zl")
SWEEP = [("B0_chi1000_ll1", 0.001), ("LR_chi1000/ll3", 0.003), ("LR_chi1000/ll10", 0.01), ("LR_chi1000/ll30", 0.03),
         ("LR_chi1000/ll100", 0.1), ("LR_chi1000/ll300", 0.3), ("LR_chi1000/ll1000", 1.0),
         ("LR_chi1000/ll3000", 3.0), ("LR_chi1000/ll10000", 10.0)]
ALIGN = [("LR_chi1000/nov_const_p05", "a=+0.5"), ("LR_chi1000/nov_const_m05", "a=-0.5"),
         ("LR_chi1000/nov_tanh_p1", "tanh s=+1"), ("LR_chi1000/nov_tanh_m1", "tanh s=-1")]


def sweep_row(d, R):
    f = A.load(ROOT / d)
    m = f["mdot"][1:-1, 1:-1]
    col = f["mdot"][1:-1, int(np.argmin(np.abs(f["Z"] - A.zst(f))))]   # grid column nearest Zst
    q, _, _ = A.heat_release(f)
    k = np.unravel_index(np.argmax(q), q.shape)
    return dict(R=R, frac_pos=float((m > 0).mean()), mdot_zst_min=float(col.min()), mdot_zst_max=float(col.max()),
                q_max=float(q.max()), q_max_Z=float(f["Z"][k[1]]), q_max_L=float(f["L"][k[0]]),
                Tmax=float(f["T"].max()))


def align_row(base, d, label):
    fb, fc = A.load(ROOT / base), A.load(ROOT / d)
    r = dict(case=label, dT_max_K=float(np.abs(fc["T"] - fb["T"]).max()))
    r["dT_rel"] = r["dT_max_K"] / float(fb["T"].max())
    for s in ("OH", "H", "O"):
        r["d%s_rel" % s] = float(np.abs(fc["Y"][s] - fb["Y"][s]).max() / fb["Y"][s].max())
    return r


def main(out):
    rows = [sweep_row(d, R) for d, R in SWEEP if (ROOT / d / "summary.json").exists()]
    json.dump(rows, open(Path(out) / "lr_sweep_chi1000.json", "w"), indent=1)
    al = [align_row("LR_chi1000/ll10000", d, lab) for d, lab in ALIGN]
    json.dump(al, open(Path(out) / "lr_alignment_sensitivity.json", "w"), indent=1)
    return rows, al


if __name__ == "__main__":
    rows, al = main(sys.argv[1] if len(sys.argv) > 1 else "out")
    for r in rows:
        print("R=%-6g frac(mdot>0)=%.3f mdot_L/rho at Zst in [%.3g, %.3g]  Tmax=%.1f K" % (
            r["R"], r["frac_pos"], r["mdot_zst_min"], r["mdot_zst_max"], r["Tmax"]))
    for r in al:
        print("%-10s dT=%.2f K  dOH=%.3f dH=%.3f dO=%.3f" % (r["case"], r["dT_max_K"], r["dOH_rel"], r["dH_rel"], r["dO_rel"]))
