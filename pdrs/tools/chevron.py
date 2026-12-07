"""P2 (inclination / chevron) measured along the whole reaction layer, not only at Zst.

For each alignment case and its a = 0 base, the lower and upper edges of the burning
window (mdot_L = 0 crossings) are tracked column by column outward from Zst, each column
seeded by the previous one.  The measured displacement

    dL_meas(Z) = L_edge,case(Z) - L_edge,base(Z)

is compared with the paper's inclination, Eq. (tilt), dL/dZ = chi_ZL/chi_ZZ, integrated
from Zst along the base edge and offset by the measured displacement at Zst:

    dL_pred(Z) = dL_meas(Zst) + int_Zst^Z (chi_ZL/chi_ZZ)(Z', L_edge,base(Z')) dZ'

so the comparison isolates the change of shape (inclination), not the shift at Zst (P5b/c).
"""
from paths import OUT
import sys, json
from pathlib import Path
import numpy as np
import zl_analysis as A


def crossings(L, m, sign):
    out = []
    for q in range(1, len(L) - 2):
        a, b = m[q], m[q + 1]
        if a * b < 0 and (np.sign(b - a) == sign):
            out.append(float(L[q] - a * (L[q + 1] - L[q]) / (b - a)))
    return out


def track(f, guess, sign, zmin, zmax, jump=0.06, skip=0.02):
    """Edge Lambda at each column with zmin <= Z <= zmax, tracked outward from Zst; the window
    may be closed on columns within `skip` of Zst."""
    Z, L, m = f["Z"], f["L"], f["mdot"]
    zst = A.zst(f)
    cols = [p for p in range(1, len(Z) - 1) if zmin <= Z[p] <= zmax]
    p0 = min(cols, key=lambda p: abs(Z[p] - zst))
    edge = {}
    for direction in (-1, 1):
        g = guess
        p = p0
        found = False
        while p in cols:
            c = crossings(L, m[:, p], sign)
            x = min(c, key=lambda v: abs(v - g)) if c else None
            if x is None or abs(x - g) > jump:
                if found or abs(Z[p] - zst) > skip:   # allow the window to be closed near Zst only
                    break
                p += direction
                continue
            edge[p] = x
            g = x
            found = True
            p += direction
    ps = sorted(edge)
    return np.array([Z[p] for p in ps]), np.array([edge[p] for p in ps])


def at_zst(f, guess, sign):
    m = A.column(f["mdot"], f["Z"], A.zst(f))
    c = crossings(f["L"], m, sign)
    return min(c, key=lambda v: abs(v - guess)) if c else None


def ratio_on(f, Zs, Ls):
    """chi_ZL/chi_ZZ at (Z_p, L) for grid columns Z_p."""
    out = []
    for z, l in zip(Zs, Ls):
        p = int(np.argmin(np.abs(f["Z"] - z)))
        zz, zl = f["chizz"][:, p], f["chizl"][:, p]
        r = np.where(zz > 0, zl / np.where(zz > 0, zz, 1.0), 0.0)
        out.append(float(np.interp(l, f["L"], r)))
    return np.array(out)


def compare(base_dir, case_dir, guess=(0.48, 0.655), zmin=0.0, zmax=0.25, sides=None, skip=0.02):
    """sides: {"lean": (dz0, dz1), "rich": (dz0, dz1)}, the Z - Zst ranges of the slope fits."""
    sides = sides or dict(lean=(-0.04, 0.0), rich=(0.0, 0.06))
    fb, fc = A.load(base_dir), A.load(case_dir)
    zst = A.zst(fb)
    res = dict(case=Path(case_dir).name, R=fc["summary"]["chill"] / fc["summary"]["chizz"],
               cross=fc["summary"]["cross"], model=fc["summary"]["model"], zst=zst)
    for name, sign, g in (("lower", 1, guess[0]), ("upper", -1, guess[1])):
        gb = at_zst(fb, g, sign)
        gc = at_zst(fc, gb, sign)
        zb, lb = track(fb, gb, sign, zmin, zmax, skip=skip)
        zc, lc = track(fc, gb if gc is None else gc, sign, zmin, zmax, skip=skip)
        common = sorted(set(np.round(zb, 12)) & set(np.round(zc, 12)))
        zz = np.array(common)
        if len(zz) < 3:
            res[name] = None
            continue
        Lb = np.array([lb[np.argmin(np.abs(zb - z))] for z in zz])
        Lc = np.array([lc[np.argmin(np.abs(zc - z))] for z in zz])
        d_meas = Lc - Lb
        d0 = (gc - gb) if gc is not None else float(np.interp(zst, zz, d_meas))
        r = ratio_on(fc, zz, Lb)
        # trapezoidal integral of the ratio from Zst (ratio at Zst taken as the interpolated value)
        r_st = float(np.interp(zst, zz, r))
        pred = np.zeros_like(zz)
        for k, z in enumerate(zz):
            if z >= zst:
                zs = np.concatenate([[zst], zz[(zz > zst) & (zz <= z)]])
                rs = np.concatenate([[r_st], r[(zz > zst) & (zz <= z)]])
            else:
                zs = np.concatenate([zz[(zz >= z) & (zz < zst)], [zst]])
                rs = np.concatenate([r[(zz >= z) & (zz < zst)], [r_st]])
            pred[k] = d0 + (np.trapezoid(rs, zs) * (1 if z >= zst else -1))
        lean = (zz < zst) & (zz >= zst + sides["lean"][0])
        rich = (zz > zst) & (zz <= zst + sides["rich"][1])
        def slope(mask, y):
            return float(np.polyfit(zz[mask] - zst, y[mask], 1)[0]) if mask.sum() >= 3 else None
        res[name] = dict(Z=zz.tolist(), base=Lb.tolist(), case=Lc.tolist(), d_meas=d_meas.tolist(),
                         d_pred=pred.tolist(), ratio=r.tolist(), d_zst=d0, base_zst=gb, case_zst=gc,
                         slope_lean_meas=slope(lean, d_meas), slope_lean_pred=slope(lean, pred),
                         slope_rich_meas=slope(rich, d_meas), slope_rich_pred=slope(rich, pred))
    return res


CASES = ["const_p05", "const_m05", "tanh_p1", "tanh_m1"]


def run(system, ref):
    import systems as SY
    S = SY.SYSTEMS[system]
    rows = []
    for R in SY.SYSTEMS[system]["align_R"]:
        for c in CASES:
            r = compare(SY.case(system, ref, "ll_R%s" % R), SY.case(system, ref, "R%s_%s" % (R, c)),
                        guess=SY.guess(system, ref), zmin=S["zwin"][0], zmax=S["zwin"][1], sides=S["sides"],
                        skip=S.get("skip", 0.02))
            r["case"] = "R%s_%s" % (R, c)
            rows.append(r)
            f = lambda x: "   -  " if x is None else "%+6.2f" % x
            for e in ("lower", "upper"):
                q = r[e]
                if q is None:
                    print("R=%-3s %-10s %-5s no edge" % (R, c, e))
                    continue
                print("R=%-3s %-10s %-5s dZst %+.4f | lean slope meas %s pred %s | rich slope meas %s pred %s" % (
                    R, c, e, q["d_zst"], f(q["slope_lean_meas"]), f(q["slope_lean_pred"]),
                    f(q["slope_rich_meas"]), f(q["slope_rich_pred"])))
    Path(OUT).mkdir(exist_ok=True)
    json.dump(rows, open(OUT + "/chevron_%s.json" % SY.tag(system, ref), "w"), indent=1)
    return rows


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "z055", sys.argv[2] if len(sys.argv) > 2 else "floor")
