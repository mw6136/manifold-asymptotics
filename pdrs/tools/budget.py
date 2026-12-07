"""Why the two edges of the burning window respond differently to alignment.

maniZL writes mdot_L/rho = [w_ref + chi_ZZ/2 d2Y/dZ2 + chi_ZL d2Y/dZdL + chi_LL/2 d2Y/dL2] / (dY/dL)
for the reference species Y = Y_H2O, which is pinned to the same start profile in a case and
its a = 0 base.  The change of mdot_L caused by alignment therefore splits into

  direct:    chi_ZL d2Y_ref/dZdL / (dY_ref/dL)      (computable from the reference alone)
  chemistry: change of w_ref/(rho dY_ref/dL)          (response of the other species and T)

This script moves the base edges with the direct part only (edges of mdot_base + direct) and
compares them with the measured edges of the aligned solution and with the inclination of
the paper, Eq. (tilt).
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A
import chevron as C


def direct_term(f, ref=None):
    """chi_ZL d2c/dZdL / (dc/dL) of the reference variable c (H2O, or {species: weight})"""
    ref = ref or {"H2O": 1.0}
    Y = sum(w * f["Y"][s] for s, w in ref.items())
    Z, L = f["Z"], f["L"]
    d = np.zeros_like(Y)
    dZ = Z[2:] - Z[:-2]
    dL = L[2:] - L[:-2]
    cross = ((Y[2:, 2:] - Y[2:, :-2]) - (Y[:-2, 2:] - Y[:-2, :-2])) / (dL[:, None] * dZ[None, :])
    dYdL = (Y[2:, 1:-1] - Y[:-2, 1:-1]) / dL[:, None]
    d[1:-1, 1:-1] = f["chizl"][1:-1, 1:-1] * cross / dYdL
    return d


def analyze(base_dir, case_dir, guess=(0.48, 0.655), zmin=0.0, zmax=0.25, sides=None, skip=0.02, ref=None):
    """Edges of the aligned solution, of its a = 0 base, and of the base mdot_L plus the direct
    cross term; slopes of the displacements on the lean and rich side, and shifts at Zst."""
    sides = sides or dict(lean=(-0.04, 0.0), rich=(0.0, 0.06))
    fb, fc = A.load(base_dir), A.load(case_dir)
    ref = ref or {"H2O": 1.0}
    cb = sum(w * fb["Y"][s] for s, w in ref.items())
    cc = sum(w * fc["Y"][s] for s, w in ref.items())
    same_ref = float(np.abs(cb - cc).max())
    same_chill = float(np.abs(fb["chill"] - fc["chill"]).max() / max(np.abs(fb["chill"]).max(), 1e-30))
    est = dict(fb)
    est["mdot"] = fb["mdot"] + direct_term(fc, ref)
    zst = A.zst(fb)
    out = dict(case=Path(case_dir).name, ref_max_diff=same_ref, chill_rel_diff=same_chill, zst=zst)
    for name, sign, g in (("lower", 1, guess[0]), ("upper", -1, guess[1])):
        gb = C.at_zst(fb, g, sign)
        res = dict()
        if gb is not None:
            gc, ge = C.at_zst(fc, gb, sign), C.at_zst(est, gb, sign)
            res["d_zst_meas"] = None if gc is None else gc - gb
            res["d_zst_direct"] = None if ge is None else ge - gb
        zb, lb = C.track(fb, gb if gb is not None else g, sign, zmin, zmax, skip=skip)
        zc, lc = C.track(fc, gb if gb is not None else g, sign, zmin, zmax, skip=skip)
        ze, le = C.track(est, gb if gb is not None else g, sign, zmin, zmax, skip=skip)
        rows = []
        for z in zb:
            if z in zc and z in ze:
                rows.append((z, lb[list(zb).index(z)], lc[list(zc).index(z)], le[list(ze).index(z)]))
        if len(rows) < 3:
            out[name] = res or None
            continue
        z, b, c, e = np.array(rows).T
        res.update(Z=z.tolist(), base=b.tolist(), case=c.tolist(), direct=e.tolist())
        for side, (d0, d1) in sides.items():
            m = (z - zst > d0) & (z - zst <= d1) if side == "rich" else (z - zst >= d0) & (z - zst < d1)
            if m.sum() >= 3:
                sl = lambda y: float(np.polyfit(z[m] - zst, y[m], 1)[0])
                res[side] = dict(n=int(m.sum()), slope_meas=sl(c - b), slope_direct=sl(e - b))
        out[name] = res
    return out


def run(system, ref):
    import systems as SY
    S = SY.SYSTEMS[system]
    tag = SY.tag(system, ref)
    chev = {r["case"]: r for r in json.load(open(OUT + "/chevron_%s.json" % tag))}
    rows = []
    for R in SY.SYSTEMS[system]["align_R"]:
        for c in C.CASES:
            r = analyze(SY.case(system, ref, "ll_R%s" % R), SY.case(system, ref, "R%s_%s" % (R, c)),
                        guess=SY.guess(system, ref), zmin=S["zwin"][0], zmax=S["zwin"][1], sides=S["sides"],
                        skip=S.get("skip", 0.02), ref=S["ref"])
            r["case"] = "R%s_%s" % (R, c)
            rows.append(r)
            ch = chev.get(r["case"])
            for e in ("lower", "upper"):
                q = r[e]
                if not q:
                    print("R=%-3s %-10s %-5s  -" % (R, c, e))
                    continue
                for side in ("lean", "rich"):
                    if side not in q:
                        continue
                    if ch and ch.get(e):
                        # the paper's inclination on the same columns as the measurement
                        zq = np.array(q["Z"])
                        d0, d1 = S["sides"][side]
                        m = (zq - ch["zst"] > d0) & (zq - ch["zst"] <= d1) if side == "rich" else \
                            (zq - ch["zst"] >= d0) & (zq - ch["zst"] < d1)
                        dp = np.interp(zq[m], ch[e]["Z"], ch[e]["d_pred"])
                        q[side]["slope_paper"] = float(np.polyfit(zq[m] - ch["zst"], dp, 1)[0])
                    t = q[side]
                    print("R=%-3s %-10s %-5s %-4s slope: measured %+6.2f | direct cross term %+6.2f | paper tilt %s"
                          % (R, c, e, side, t["slope_meas"], t["slope_direct"],
                             "%+6.2f" % t["slope_paper"] if "slope_paper" in t else "  -"))
                if q.get("d_zst_meas") is not None:
                    print("R=%-3s %-10s %-5s shift at Zst: measured %+.4f | direct cross term %s" % (
                        R, c, e, q["d_zst_meas"], "-" if q.get("d_zst_direct") is None else "%+.4f" % q["d_zst_direct"]))
    json.dump(rows, open(OUT + "/budget_%s.json" % tag, "w"), indent=1)
    with open(OUT + "/p2_slopes_%s.csv" % tag, "w") as fh:
        fh.write("R,case,edge,side,slope_measured,slope_direct_cross_term,slope_paper_tilt\n")
        for r in rows:
            for e in ("lower", "upper"):
                q = r[e] or {}
                for side in ("lean", "rich"):
                    if side in q:
                        t = q[side]
                        fh.write("%s,%s,%s,%s,%.4f,%.4f,%s\n" % (r["case"].split("_")[0][1:], r["case"].split("_", 1)[1], e,
                                 side, t["slope_meas"], t["slope_direct"],
                                 "%.4f" % t["slope_paper"] if "slope_paper" in t else ""))
    return rows


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "z055", sys.argv[2] if len(sys.argv) > 2 else "floor")
