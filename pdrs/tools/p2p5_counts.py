"""The counts and ranges quoted in RESULTS.md sections 4, 5, 7d and 7e, from the tables of one run set (tag), e.g. z055
(41 x 91, the previous version) or z055_g183 (41 x 183):

  P2   p2_slopes_<tag>.csv: slopes of the edge displacements (measured, direct cross term, chi_ZL/chi_ZZ)
  P2   shear_<tag>.json:    fits of the species inclination
  P5   align_<tag>.json:    largest change of T, OH, H
  P5b  budget_<tag>.json:   shift of the edges at Zst

  python3 p2p5_counts.py DIR TAG [TAG ...]       -> JSON on stdout
"""
import sys, json, csv
from pathlib import Path


def sgn(x):
    return (x > 0) - (x < 0)


def counts(d, tag):
    out = {"tag": tag}
    rows = list(csv.DictReader(open(d / ("p2_slopes_%s.csv" % tag))))
    f = lambda r, k: float(r[k]) if r[k] not in ("", "None") else None
    for edge in ("upper", "lower"):
        sel = [r for r in rows if r["edge"] == edge and f(r, "slope_measured") is not None and f(r, "slope_paper_tilt") is not None]
        against = [r for r in sel if sgn(f(r, "slope_measured")) != sgn(f(r, "slope_paper_tilt"))]
        withp = [r for r in sel if sgn(f(r, "slope_measured")) == sgn(f(r, "slope_paper_tilt"))]
        share = [f(r, "slope_direct_cross_term") / f(r, "slope_measured") for r in sel
                 if f(r, "slope_direct_cross_term") is not None and f(r, "slope_measured")]
        same_sign_direct = [r for r in sel if f(r, "slope_direct_cross_term") is not None
                            and sgn(f(r, "slope_direct_cross_term")) == sgn(f(r, "slope_measured"))]
        ratio = [f(r, "slope_measured") / f(r, "slope_paper_tilt") for r in withp if f(r, "slope_paper_tilt")]
        tanh = [r for r in sel if r["case"].startswith("tanh")]
        tanh_with = [r for r in tanh if sgn(f(r, "slope_measured")) == sgn(f(r, "slope_paper_tilt"))]
        out[edge] = dict(n=len(sel), against=len(against), with_prediction=len(withp),
                         direct_share_min=min(share) if share else None, direct_share_max=max(share) if share else None,
                         direct_same_sign=len(same_sign_direct),
                         ratio_with_min=min(ratio) if ratio else None, ratio_with_max=max(ratio) if ratio else None,
                         tanh_n=len(tanh), tanh_with=len(tanh_with),
                         by_side={s: dict(n=len([r for r in sel if r["side"] == s]),
                                          with_prediction=len([r for r in withp if r["side"] == s]))
                                  for s in ("lean", "rich")})
    p = d / ("shear_%s.json" % tag)
    if p.exists():
        sh = json.loads(p.read_text())
        res = {}
        for side in ("lean", "rich"):
            fits = [r for r in sh if r["side"] == side and r["scalar"] in ("OH", "H") and r.get("pred")]
            good = [r for r in fits if sgn(r["shear"]) == sgn(r["pred"])]
            frac = [r["shear"] / r["pred"] for r in good]
            res[side] = dict(n=len(fits), predicted_sign=len(good), frac_min=min(frac) if frac else None,
                             frac_max=max(frac) if frac else None)
        tt = [abs(r["shear"]) for r in sh if r["scalar"] == "T"]
        res["T_max_abs_shear"] = max(tt) if tt else None
        out["shear"] = res
    p = d / ("align_%s.json" % tag)
    if p.exists():
        al = json.loads(p.read_text())
        dT = [r["dT_rel_max"] for r in al]
        dOH = [r["dOH_rel_max"] for r in al]
        dH = [r["dH_rel_max"] for r in al]
        out["p5"] = dict(n=len(al), dT=(min(dT), max(dT)), dOH=(min(dOH), max(dOH)), dH=(min(dH), max(dH)),
                         rad_over_T=(min(min(a, b) / t for a, b, t in zip(dOH, dH, dT)),
                                     max(max(a, b) / t for a, b, t in zip(dOH, dH, dT))))
    p = d / ("budget_%s.json" % tag)
    if p.exists():
        bu = {r["case"]: r for r in json.loads(p.read_text())}
        shifts = {}
        for case, r in bu.items():
            shifts[case] = {e: (r.get(e) or {}).get("d_zst_meas") for e in ("lower", "upper")}
        out["p5b"] = shifts
    return out


if __name__ == "__main__":
    d = Path(sys.argv[1])
    print(json.dumps([counts(d, t) for t in sys.argv[2:]], indent=1))
