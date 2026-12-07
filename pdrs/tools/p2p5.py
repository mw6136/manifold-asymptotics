"""P2 (inclination/chevron) and P5/P5b/P5c (alignment effects) measurements.

For each alignment case relative to its a = 0 base:
  * edge shift at Zst: Lambda of the lower/upper mdot_L zero crossing at Zst minus the base value
    (P5b: ~0 for gamma = 0; P5c: odd in a for gamma != 0)
  * edge slope near Zst: d Lambda_edge/dZ fitted over |Z - Zst| <= hw, minus the base slope,
    against the predicted chi_ZL/chi_ZZ on the edge (P2, Eq. tilt)
  * sensitivity: max |T - T_base| / max T_base and max |Y_OH - Y_OH,base| / max Y_OH,base (P5)
"""
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A
import analyze_nlr as N
from paths import RUNS


def _rel(path):
    """a case folder relative to the run directories (runs/), so that the tables hold no machine-specific paths"""
    try:
        return str(Path(path).resolve().relative_to(Path(RUNS).resolve()))
    except ValueError:
        return str(path)


def edge_curve(f, z, guess_lo, guess_hi):
    lo, hi, _ = N.main_window(f, z, guess_lo, guess_hi)
    return lo, hi


def edges_near(f, zst, hw, guess_lo, guess_hi):
    Z = f["Z"]
    zs = [z for z in Z[1:-1] if abs(z - zst) <= hw]
    rows = [(z,) + edge_curve(f, z, guess_lo, guess_hi) for z in zs]
    return rows


def fit_slope(rows, zst, which):
    pts = [(z, r[which]) for r in rows for z in [r[0]] if r[which] is not None]
    if len(pts) < 3:
        return None
    z, y = np.array(pts).T
    return float(np.polyfit(z - zst, y, 1)[0])


def compare(base_dir, case_dir, hw=0.04, guess=(None, None)):
    fb, fc = A.load(base_dir), A.load(case_dir)
    zst = A.zst(fb)
    lo_b, hi_b, _ = N.main_window(fb, zst, *guess)
    lo_c, hi_c, _ = N.main_window(fc, zst, lo_b, hi_b)
    rb = edges_near(fb, zst, hw, lo_b, hi_b)
    rc = edges_near(fc, zst, hw, lo_b, hi_b)
    out = dict(case=_rel(case_dir), base=_rel(base_dir), zst=zst,
               cross=fc["summary"]["cross"], model=fc["summary"]["model"],
               R=fc["summary"]["chill"] / fc["summary"]["chizz"],
               lower_base=lo_b, upper_base=hi_b, lower=lo_c, upper=hi_c,
               shift_lower=None if (lo_b is None or lo_c is None) else lo_c - lo_b,
               shift_upper=None if (hi_b is None or hi_c is None) else hi_c - hi_b)
    for k, name in [(1, "lower"), (2, "upper")]:
        sb, sc = fit_slope(rb, zst, k), fit_slope(rc, zst, k)
        out["slope_%s_base" % name] = sb
        out["slope_%s" % name] = sc
        L0 = out[name] if out[name] is not None else out["%s_base" % name]
        out["tilt_pred_%s" % name] = None if L0 is None else N.predicted_tilt(fc, zst, L0)
        out["tilt_meas_%s" % name] = None if (sb is None or sc is None) else sc - sb
    Tb, Tc = fb["T"], fc["T"]
    ohb, ohc = fb["Y"]["OH"], fc["Y"]["OH"]
    hb, hc = fb["Y"]["H"], fc["Y"]["H"]
    out["dT_rel_max"] = float(np.abs(Tc - Tb).max() / Tb.max())
    out["dT_max_K"] = float(np.abs(Tc - Tb).max())
    out["dOH_rel_max"] = float(np.abs(ohc - ohb).max() / ohb.max())
    out["dH_rel_max"] = float(np.abs(hc - hb).max() / hb.max())
    return out


if __name__ == "__main__":
    print(json.dumps(compare(sys.argv[1], sys.argv[2]), indent=1))
