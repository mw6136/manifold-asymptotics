"""Nonlinear reference for maniZL built from the PDRs S-curve.

The reference species (H2O) is tabulated as Y_ref(Z, Lambda) from steady 1-D
manifold solutions (maniZ) computed on the same Z grid as the 2-D manifold: upper
branch by continuation in chi_st up to the extinction turning point, middle branch
by Newton (KINSOL without pseudo-transient) from a guess reflected through the
turning point and continued back down in chi_st.  Each solution is placed at the
progress-variable value
    lambda = Y_H2O(Zst) / Y_H2O,eq(Zst),
so steady 1-D solutions are lines of constant Lambda and H2O at Zst is linear in
Lambda.  Between the solutions the states are interpolated linearly in lambda;
above the last upper-branch solution they are interpolated to equilibrium
(Lambda = 1), below the last middle-branch solution to the mixing line (Lambda = 0).
"""
import sys, json, shutil
from pathlib import Path
import numpy as np
import pdrs_driver as D
import zl_tools as T

W = 20


def write_flamelet_start(path, Z, chi, Tz, Y, species):
    hdr = "".join("%20s" % h for h in ["Z", "Chi[1/s]", "T[K]"] + ["Y-" + s for s in species])
    lines = [hdr]
    for p in range(len(Z)):
        vals = [Z[p], chi[p] if np.ndim(chi) else chi, Tz[p]] + [max(Y[s][p], 1e-99) for s in species]
        lines.append("".join("%20.12E" % v for v in vals))
    Path(path).write_text("\n".join(lines) + "\n")


def read_flamelet(path, species):
    d = D.read_Y(path)
    return d["Z"], d["T[K]"], {s: d["Y-" + s] for s in species}


class Family:
    def __init__(self, root, mech, fuel, fuel_species, Zgrid, species, zst, ref=None):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.mech, self.fuel, self.fsp = mech, fuel, fuel_species
        self.Z, self.species, self.zst = Zgrid, species, zst
        # reference variable c = sum_j w_j Y_j (PDRs "Reference species" with "Reference species weights")
        self.ref = dict(ref or {"H2O": 1.0})
        names, Yu, Tu, Ye, Te = T.bc_rows(mech, fuel, Zgrid)
        self.Yeq_ref_st = np.interp(zst, Zgrid, sum(w * Ye[:, names.index(s)] for s, w in self.ref.items()))
        self.members = []          # dicts: chi, branch, lam, Tmax, file

    def cref(self, Y):
        return sum(w * Y[s] for s, w in self.ref.items())

    def lam_of(self, Y):
        return float(np.interp(self.zst, self.Z, self.cref(Y)) / self.Yeq_ref_st)

    def solve(self, tag, chi, start, transient=False, attempts=1, timeout=1800, maxit=None, strategy=None):
        d = self.root / tag
        d.mkdir(exist_ok=True)
        if maxit is None:
            maxit = 40 if attempts == 1 else 500
        if strategy is None:
            strategy = 1
        extra = ["Scaling floor : 1e-12", "Maximum steady attempts : %d" % attempts,
                 "Initial transient : %s" % (".true." if transient else ".false."),
                 "KINSOL maximum iterations : %d" % maxit, "KINSOL global strategy : %d" % strategy]
        D.write_input(d / "in.input", "Z", self.mech, self.fuel, self.fsp, chi, out="out",
                      nz=len(self.Z) - 2, start=str(Path(start).resolve()), extra=extra)
        if (d / "out").exists():
            shutil.rmtree(d / "out")
        code, dt = D.run("in.input", d, timeout=timeout, threads=1)
        f = D.newest(d / "out")
        if f is None or code != 0:
            return None
        Zf, Tz, Y = read_flamelet(f, self.species)
        if not np.all(np.isfinite(Tz)) or not all(np.all(np.isfinite(Y[s])) for s in self.species):
            return None
        return dict(chi=chi, file=str(f.resolve()), lam=self.lam_of(Y), Tmax=float(Tz.max()), seconds=dt,
                    T=Tz, Y=Y)

    def add(self, m, branch):
        m = dict(m)
        m["branch"] = branch
        self.members.append(m)
        print("  %-6s chi=%10.4f lam=%.5f Tmax=%7.1f (%.1fs)" % (branch, m["chi"], m["lam"], m["Tmax"], m["seconds"]),
              flush=True)


def guess_file(path, fam, T0, Y0, chi):
    write_flamelet_start(path, fam.Z, np.full(len(fam.Z), chi), T0, Y0, fam.species)
    return path


def build_family(fam, seed_file, chis_upper, fold_tol=0.05, lam_stop=0.03, dlam_target=0.03, max_mid=80,
                 fold_step=10.0):
    """Upper branch through chis_upper, bisection to the turning point, then the middle branch."""
    # seed: interpolate a converged 1-D manifold solution onto the grid
    Zs, Ts, Ys = read_flamelet(seed_file, fam.species)
    T0 = np.interp(fam.Z, Zs, Ts)
    Y0 = {s: np.interp(fam.Z, Zs, Ys[s]) for s in fam.species}
    start = guess_file(fam.root / "seed.prof", fam, T0, Y0, chis_upper[0])
    m = fam.solve("up_%g" % chis_upper[0], chis_upper[0], start, transient=True, attempts=4)
    fam.add(m, "upper")
    upper = [m]
    # chis_upper must stay below the turning point; Newton with line search from the previous solution
    step = fold_step
    for chi in chis_upper[1:]:
        m = fam.solve("up_%g" % chi, chi, upper[-1]["file"], attempts=1, strategy=0, maxit=30)
        if m is None:
            m = fam.solve("up_%g" % chi, chi, upper[-1]["file"], attempts=1, strategy=1, maxit=25)
        if m is None or not (upper[-1]["lam"] - 0.1 < m["lam"] < upper[-1]["lam"]):
            # Newton failed or switched branch: treat as past the turning point, approach it from here
            step = 0.5 * (chi - upper[-1]["chi"])
            print("  (no upper-branch solution reached at chi=%g; approaching the fold)" % chi, flush=True)
            break
        fam.add(m, "upper")
        upper.append(m)
    # approach the turning point with plain-Newton probes (cheap when they fail), halving the step
    while step > fold_tol:
        c = upper[-1]["chi"] + step
        m = fam.solve("up_%.7g" % c, c, upper[-1]["file"], attempts=1, strategy=0, maxit=15)
        if m is not None and upper[-1]["lam"] - 0.08 < m["lam"] < upper[-1]["lam"]:
            fam.add(m, "upper")
            upper.append(m)
        else:
            step *= 0.5
    chi_fold = upper[-1]["chi"] + step
    print("fold: chi_q in [%.6f, %.6f]" % (upper[-1]["chi"], upper[-1]["chi"] + 2 * step), flush=True)
    # middle branch: reflect the upper branch through the turning point, Newton at fixed chi
    a, b = upper[-1], upper[-2]
    mid = []
    for k in range(2, min(6, len(upper))):
        b = upper[-k]
        Tg = 2 * a["T"] - b["T"]
        Yg = {s: np.clip(2 * a["Y"][s] - b["Y"][s], 0.0, None) for s in fam.species}
        g = guess_file(fam.root / ("mid_guess_%d.prof" % k), fam, Tg, Yg, b["chi"])
        m = fam.solve("mid_%.6g" % b["chi"], b["chi"], g, attempts=1, strategy=0, maxit=20)
        if m is None:
            m = fam.solve("mid_%.6g" % b["chi"], b["chi"], g, attempts=1, strategy=1, maxit=20)
        if m is not None and m["lam"] < a["lam"] - 1e-4:
            fam.add(m, "middle")
            mid.append(m)
            break
    if not mid:
        raise RuntimeError("could not reach the middle branch")
    # continue down the middle branch with a secant predictor in chi, steps sized for dlam_target
    prev = a
    cur = mid[-1]
    for it in range(max_mid):
        if cur["lam"] < lam_stop:
            break
        dlam_dchi = (cur["lam"] - prev["lam"]) / (cur["chi"] - prev["chi"]) if cur["chi"] != prev["chi"] else None
        if dlam_dchi is None or dlam_dchi <= 0:
            dchi = -0.02 * cur["chi"]
        else:
            dchi = -min(dlam_target / dlam_dchi, 0.5 * cur["chi"])
        ok = False
        for shrink in range(6):
            chi = cur["chi"] + dchi
            w = (chi - cur["chi"]) / (cur["chi"] - prev["chi"]) if cur["chi"] != prev["chi"] else 0.0
            Tg = cur["T"] + w * (cur["T"] - prev["T"])
            Yg = {s: np.clip(cur["Y"][s] + w * (cur["Y"][s] - prev["Y"][s]), 0.0, None) for s in fam.species}
            g = guess_file(fam.root / "mid_pred.prof", fam, Tg, Yg, chi)
            m = fam.solve("mid_%.6g" % chi, chi, g, attempts=1, strategy=0, maxit=20)
            if m is None:
                m = fam.solve("mid_%.6g" % chi, chi, g, attempts=1, strategy=1, maxit=20)
            if m is not None and m["lam"] < cur["lam"] and m["lam"] > cur["lam"] - 4 * dlam_target:
                ok = True
                break
            dchi *= 0.4
        if not ok:
            print("middle branch stopped at chi=%g lam=%.4f" % (cur["chi"], cur["lam"]), flush=True)
            break
        fam.add(m, "middle")
        prev, cur = cur, m
        mid.append(m)
    return upper, mid, chi_fold


def pdrs_bc_rows(path, species):
    """Unburned (Lambda=0) and equilibrium (Lambda=1) rows from a maniZL output on the same Z grid."""
    f = T.read_fields(path)
    Yu = {s_: f["Y"][s_][0].copy() for s_ in species}
    Ye = {s_: f["Y"][s_][-1].copy() for s_ in species}
    return f["Z"], f["T"][0].copy(), Yu, f["T"][-1].copy(), Ye


def reference_states(fam, Lgrid, eps=0.02, bc_file=None, floor=None, local=False):
    """T, Y on (Lgrid x Z) by linear interpolation in lambda through the family,
    the mixing line (Lambda = 0) and equilibrium (Lambda = 1).

    The reference variable is c = sum_j w_j Y_j over fam.ref (H2O alone by default).  Solutions of the
    family are kept in decreasing lambda while c decreases at each interior Z.  c is then regularized
    so that dc/dLambda > 0 throughout: floor=f, local=True (reported computations): slope floor f c_eq(Z) from
    the first interval where the family falls below it up to Lambda = 1, rescaled there;
    floor=f, local=False: the same with whole columns rescaled; floor=None: the eps blend
        c = (1 - eps) c_family + eps (c_u + Lambda (c_eq - c_u)),
    which carries the cusp of c_eq at Zst into the reference.  The progress variable
    c(Zst) = lambda c_eq(Zst) is unchanged by the floor.  Several reference species share the change of c in proportion."""
    if bc_file is None:
        names, Yu_, Tu, Ye_, Te = T.bc_rows(fam.mech, fam.fuel, fam.Z)
        Yu = {s_: Yu_[:, names.index(s_)] for s_ in fam.species}
        Ye = {s_: Ye_[:, names.index(s_)] for s_ in fam.species}
    else:
        Zb, Tu, Yu, Te, Ye = pdrs_bc_rows(bc_file, fam.species)
        assert np.allclose(Zb, fam.Z)
    ref = getattr(fam, "ref", {"H2O": 1.0})
    cref = lambda Y: sum(w * Y[s_] for s_, w in ref.items())
    kept, prev = [], None
    for m in sorted(fam.members, key=lambda m: -m["lam"]):
        h = cref(m["Y"])
        if prev is None or np.all(prev[1:-1] - h[1:-1] > 0):
            kept.append(m)
            prev = h
        else:
            print("reference: dropping members from lambda = %.4f (chi = %g, %s) down: reference not monotone"
                  % (m["lam"], m["chi"], m["branch"]))
            break
    fam.kept = kept
    pts = [(0.0, Tu, Yu)] + [(m["lam"], m["T"], m["Y"]) for m in kept] + [(1.0, Te, Ye)]
    pts.sort(key=lambda x: x[0])
    lam = np.array([p[0] for p in pts])
    if np.any(np.diff(lam) <= 0):
        raise ValueError("labels not strictly increasing")
    # monotone cubic (PCHIP) interpolation in lambda at each Z: C1 in Lambda, so the
    # discrete d2/dLambda2 of the reference stays bounded (piecewise-linear interpolation
    # puts spikes of order 1/dLambda at the lambda of each solution of the family, which the chi_LL term then feeds
    # into mdot_L); PCHIP also preserves the monotonicity of the reference species
    from scipy.interpolate import PchipInterpolator
    def interp(vals):
        return PchipInterpolator(lam, np.array(vals), axis=0)(Lgrid)
    Tf = interp([p[1] for p in pts])
    Yf = {s_: np.clip(interp([p[2][s_] for p in pts]), 0.0, None) for s_ in fam.species}
    c0 = cref(Yf)
    cu, ce = cref(Yu), cref(Ye)
    if floor is not None and local:
        # local slope floor on c: on each column, find the first Lambda-interval whose family slope is
        # below floor*c_eq(Z); from there to Lambda = 1 raise the slopes to the floor and rescale
        # those increments so the column still ends at c_eq.  Below that interval c is the family of 1-D
        # solutions itself, so neither lambda at Zst nor the burning window region is touched, and no
        # column-to-column rescaling enters c_ZZ there.  Columns on which equilibrium lies below the
        # family (H2O on the rich side of methane) fall back to the global rescale.
        y = c0
        dL = np.diff(Lgrid)
        g = np.diff(y, axis=0) / dL[:, None]
        ynew = y.copy()
        fam.floor_rows = {}
        for p in range(1, y.shape[1] - 1):
            gmin = floor * ce[p]
            rows = np.where(g[:, p] < gmin)[0]
            if len(rows) == 0:
                continue
            k0 = int(rows.min())
            target = ce[p] - y[k0, p]
            inc = np.maximum(g[k0:, p], gmin) * dL[k0:]
            if target > 0:
                ynew[k0 + 1:, p] = y[k0, p] + np.cumsum(inc * target / inc.sum())
                fam.floor_rows[p] = k0
            else:
                gg = np.maximum(g[:, p], gmin) * dL
                ynew[1:, p] = cu[p] + (ce[p] - cu[p]) * np.cumsum(gg) / gg.sum()
                fam.floor_rows[p] = 0
        c1 = ynew
    elif floor is not None:
        # slope floor with whole columns rescaled (first version; leaves small steps in c across Z
        # where the floor switches on: use local=True)
        dL = np.diff(Lgrid)[:, None]
        g = np.maximum(np.diff(c0, axis=0) / dL, floor * ce[None, :])
        cum = np.vstack([np.zeros((1, c0.shape[1])), np.cumsum(g * dL, axis=0)])
        tot = np.where(cum[-1] > 0, cum[-1], 1.0)
        c1 = cu[None, :] + (ce - cu)[None, :] * cum / tot[None, :]
    else:
        c1 = (1 - eps) * c0 + eps * (cu[None, :] + Lgrid[:, None] * (ce - cu)[None, :])
    # each reference species takes the change of c in proportion (one species: Y_ref = c / w)
    ratio = np.where(c0 > 0, c1 / np.where(c0 > 0, c0, 1.0), 1.0)
    for s_ in ref:
        if len(ref) == 1:
            Yf[s_] = c1 / ref[s_]
        else:
            Yf[s_] = Yf[s_] * ratio
            # rows where the family value is zero (mixing line): distribute the reference evenly
            z0 = c0 <= 0
            Yf[s_][z0] = c1[z0] / (ref[s_] * len(ref))
    return Tf, Yf, lam
