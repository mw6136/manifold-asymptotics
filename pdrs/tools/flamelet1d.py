"""Steady 1-D manifold solutions with python (the maniZL residual in Python) (zlres.py): the one-dimensional limit
of the two-dimensional copy, so that the progress-variable values and the extinction limit compared with the
two-dimensional computations of the copy come from the same chemistry and discretization (maniZ of PDRs gives them
for the PDRs computations).

The equations are the Z-terms of zlres.Problem.rhs at chi_LL = chi_ZL = 0 and mdot_L = 0 on one row:

  species  0 = w_j/rho + chi(Z)/2 D2Z(Y_j)
  T        0 = -sum_j h_j w_j/(rho cpm) + chi(Z)/2 D2Z(T) + chi/2 sum_j cp_j D1Z(Y_j) D1Z(T)/cpm
               + chi/2 D1Z(T) D1Z(cpm)/cpm

with chi(Z) = chi_st g(Z)/g(Zst), the streams of the Problem at Z = 0 and 1.  The S-curve is followed in the
progress variable lambda = c(Zst)/c_eq(Zst) (c = sum_r w_r Y_r, linear in Z between the columns, as
nlr.Family.lam_of): at fixed lambda the unknowns are the state and chi_st, so the curve can be followed through its
turning point, and chi_E is
the largest chi_st along it.

  python3 flamelet1d.py PROFILE.prof SOLUTION_1D.Y --mech YAML --fuel CH4:1 --ref CO2,CO,H2O,H2 \
        --lam 0.70:0.95:0.0025 [--chi 22.1] OUT.json

PROFILE.prof: any maniZL start profile on the Z grid wanted (its streams and Z grid are used); SOLUTION_1D.Y: a
1-D manifold solution of PDRs on that Z grid to start from.  OUT.json: chi_st(lambda) on both sides of the start, the
turning point (chi_E, lambda_f by a parabola through the three largest chi_st), and the progress-variable values at
--chi (lambda_m, lambda_u).
"""
from paths import OUT
import sys, json, time, argparse
import numpy as np
import zlres
import zl_tools as T


class Flamelet:
    def __init__(self, prof, mech, fuel, ref=("CO2", "CO", "H2O", "H2")):
        # a 2-D Problem only for its streams, Z metrics, chemistry and chi(Z) shape (chi_st = 1 here)
        self.P = P = zlres.Problem(prof, mech, fuel, 1.0, 0.0, ref=ref)
        self.ns, self.nv, self.NZ = P.ns, P.nv, P.NZ
        self.Z = P.Z
        self.g = P.chizz[1, 1:-1].copy()                 # chi(Z)/chi_st at the interior columns
        self.yo, self.yf = P.Y0[:, 1, 0].copy(), P.Y0[:, 1, -1].copy()
        self.To, self.Tf = P.T0[1, 0], P.T0[1, -1]
        self.ref = P.ref
        self.w = P.wref
        # c_eq of lambda: the Lambda = 1 row of the profile itself (the equilibrium that the reference and the
        # progress-variable values of the family were built with, zl_tools.bc_rows), not the row zlres re-equilibrates,
        # so that lambda is on the same scale as the Lambda coordinate of the two-dimensional computations (the two
        # differ by ~4e-5 at Zst)
        f = T.read_fields(prof)
        ceq = sum(wk * f["Y"][P.species[i]][-1] for wk, i in zip(self.w, self.ref))
        self.zst = P.zst
        self.ceq_st = float(np.interp(self.zst, self.Z, ceq))
        self.cpo = float((self.yo * P.cp_species(np.array([self.To]))[:, 0]).sum())
        self.cpf = float((self.yf * P.cp_species(np.array([self.Tf]))[:, 0]).sum())

    def unpack(self, x):
        a = x[: self.NZ * self.nv].reshape(self.NZ, self.nv)
        return a[:, :-1].T, a[:, -1]                  # (ns, NZ), (NZ,)

    def pack(self, Y, Tz):
        return np.concatenate([Y, Tz[None]], axis=0).T.ravel()

    def lam(self, x):
        Y, _ = self.unpack(x)
        c = np.concatenate([[float(self.w @ self.yo[self.ref])], self.w @ Y[self.ref], [float(self.w @ self.yf[self.ref])]])
        return float(np.interp(self.zst, self.Z, c)) / self.ceq_st

    def chem(self, x):
        Y, Tz = self.unpack(x)
        src, srcT, cpj, _ = self.P.chemistry(Y[:, None, :], Tz[None, :])
        return src[:, 0], srcT[0], cpj[:, 0]

    def residual(self, x, chi, chem=None):
        P = self.P
        Y, Tz = self.unpack(x)
        src, srcT, cpj = self.chem(x) if chem is None else chem
        Yf = np.concatenate([self.yo[:, None], Y, self.yf[:, None]], axis=1)
        Tf = np.concatenate([[self.To], Tz, [self.Tf]])
        A = np.concatenate([Yf, Tf[None]], axis=0)
        cm, c0, cp = A[:, :-2], A[:, 1:-1], A[:, 2:]
        d2, d1 = P.d2z, P.d1z
        D2 = d2[0] * cm + d2[1] * c0 + d2[2] * cp
        D1 = d1[0] * cm + d1[1] * c0 + d1[2] * cp
        czz = chi * self.g
        r = np.empty_like(c0)
        r[:-1] = src
        r[-1] = srcT
        r += czz / 2 * D2
        denom = (Y * cpj).sum(0)
        dTz = D1[-1]
        r[-1] += (cpj * D1[:-1]).sum(0) / denom * czz / 2 * dTz
        cpm = np.concatenate([[self.cpo], denom, [self.cpf]])
        dcz = d1[0] * cpm[:-2] + d1[1] * cpm[1:-1] + d1[2] * cpm[2:]
        r[-1] += czz / 2 / denom * dTz * dcz
        return r.T.ravel()

    def jacobian(self, x, chi, s):
        """dense d residual / dx by forward differences, the rates recomputed only at the perturbed node"""
        base = self.chem(x)
        r0 = self.residual(x, chi, base)
        n = x.size
        J = np.empty((n, n))
        for k in range(n):
            p = k // self.nv
            h = 1e-7 * max(abs(x[k]), s[k] * 1e-3)
            xp = x.copy()
            xp[k] += h
            Y, Tz = self.unpack(xp)
            a, b, c, _ = self.P.chemistry(Y[:, p:p + 1, None], Tz[p:p + 1, None])
            src, srcT, cpj = base[0].copy(), base[1].copy(), base[2].copy()
            src[:, p], srcT[p], cpj[:, p] = a[:, 0, 0], b[0, 0], c[:, 0, 0]
            J[:, k] = (self.residual(xp, chi, (src, srcT, cpj)) - r0) / h
        return J, r0

    def scales(self, x):
        Y, Tz = self.unpack(x)
        ys = np.maximum(np.abs(Y).max(1), 1e-10)
        return np.tile(np.concatenate([ys, [np.abs(Tz).max()]]), self.NZ)

    def solve(self, x0, chi=None, lam=None, chi0=None, tol=1e-10, maxit=40):
        """Newton at fixed chi (lam None) or at fixed lambda (chi unknown, from chi0).  Returns (x, chi, ok, its)."""
        x = x0.copy()
        free = lam is not None
        c = chi0 if free else chi
        s = self.scales(x0)
        for it in range(maxit):
            Jx, r = self.jacobian(x, c, s)
            n = x.size + (1 if free else 0)
            if free:
                F = np.concatenate([r, [self.lam(x) - lam]])
                J = np.zeros((n, n))
                J[: x.size, : x.size] = Jx
                for k in range(x.size):           # lambda depends on the reference species at two columns
                    h = 1e-7 * max(abs(x[k]), s[k] * 1e-3)
                    if k % self.nv in self.ref:
                        xp = x.copy()
                        xp[k] += h
                        J[-1, k] = (self.lam(xp) - self.lam(x)) / h
                h = 1e-7 * c
                J[: x.size, -1] = (self.residual(x, c + h) - r) / h
            else:
                F, J = r, Jx
            cs = np.concatenate([s, [c]]) if free else s
            Js = J * cs[None, :]
            rs = 1.0 / np.maximum(np.abs(Js).max(1), 1e-300)
            d = np.linalg.solve(Js * rs[:, None], -F * rs) * cs
            lamb = 1.0
            Yn = (x + d[: x.size]).reshape(self.NZ, self.nv)
            if Yn[:, :-1].min() < -1e-8 or Yn[:, -1].min() < 250:
                lamb = 0.5
            x = x + lamb * d[: x.size]
            if free:
                c = c + lamb * d[-1]
            step = np.max(np.abs(lamb * d[: x.size]) / s)
            if step < tol and lamb == 1.0:
                return x, c, True, it + 1
        return x, c, False, maxit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("profile")
    ap.add_argument("flamelet")
    ap.add_argument("out")
    ap.add_argument("--mech", required=True)
    ap.add_argument("--fuel", default="CH4:1")
    ap.add_argument("--ref", default="CO2,CO,H2O,H2")
    ap.add_argument("--lam", default="0.70:0.95:0.0025", help="lo:hi:step of the labels")
    ap.add_argument("--chi", type=float, nargs="*", default=[22.1])
    ap.add_argument("--chi0", type=float, required=True, help="chi_st of the start flamelet")
    a = ap.parse_args()
    fuel = [(x.split(":")[0], float(x.split(":")[1])) for x in a.fuel.split(",")]
    t0 = time.time()
    F = Flamelet(a.profile, a.mech, fuel, ref=tuple(a.ref.split(",")))
    import nlr
    Zs, Ts, Ys = nlr.read_flamelet(a.flamelet, F.P.species)
    Y0 = np.array([np.interp(F.Z[1:-1], Zs, Ys[s]) for s in F.P.species])
    T0 = np.interp(F.Z[1:-1], Zs, Ts)
    x0 = F.pack(Y0, T0)
    # converge the 1-D manifold solution of PDRs in the copy at its own chi (the version of that solution in the copy)
    x, c, ok, its = F.solve(x0, chi=a.chi0)
    lam0 = F.lam(x)
    print("start: PDRs flamelet label %.6f -> copy %.6f at chi %.4f (%s, %d its)" % (F.lam(x0), lam0, a.chi0, ok, its),
          flush=True)
    lo, hi, st = [float(v) for v in a.lam.split(":")]
    curve = [dict(lam=lam0, chi=a.chi0, Tmax=float(F.unpack(x)[1].max()))]
    for direction in (+1, -1):
        xp, cp, lp = x.copy(), a.chi0, lam0
        prev = None
        target = (np.floor(lam0 / st) + (1 if direction > 0 else 0)) * st
        while lo - 1e-12 <= target <= hi + 1e-12:
            # secant predictor in lambda
            if prev is not None:
                wgt = (target - lp) / (lp - prev[2])
                xg = xp + wgt * (xp - prev[0])
                cg = cp + wgt * (cp - prev[1])
            else:
                xg, cg = xp, cp
            xn, cn, ok, its = F.solve(xg, lam=target, chi0=cg)
            if not ok:
                print("  lambda %.5f: no convergence, stop this direction" % target, flush=True)
                break
            prev = (xp, cp, lp)
            xp, cp, lp = xn, cn, target
            curve.append(dict(lam=target, chi=float(cn), Tmax=float(F.unpack(xn)[1].max())))
            print("  lambda %.5f  chi %.6f  Tmax %.1f  (%d its)" % (target, cn, curve[-1]["Tmax"], its), flush=True)
            target += direction * st
    curve.sort(key=lambda r: r["lam"])
    lamv = np.array([r["lam"] for r in curve])
    chiv = np.array([r["chi"] for r in curve])
    k = int(np.argmax(chiv))
    if 0 < k < len(chiv) - 1:
        kk = slice(k - 1, k + 2)
        p = np.polyfit(lamv[kk] - lamv[k], chiv[kk], 2)
        lam_f = lamv[k] - p[1] / (2 * p[0])
        chi_E = float(np.polyval(p, lam_f - lamv[k]))
    else:                                   # the turning point is not inside the range of lambda
        lam_f, chi_E = float("nan"), float("nan")
    res = dict(curve=curve, chi_E=chi_E, lam_fold=float(lam_f), seconds=round(time.time() - t0, 1), labels={})
    for chi in a.chi:
        # middle branch: lam < lam_f; upper: lam > lam_f; interpolate chi(lam) monotone on each side
        out = {}
        lf = lam_f if np.isfinite(lam_f) else np.inf
        for name, sel in (("middle", lamv < lf), ("upper", lamv > lf)):
            lv, cv = lamv[sel], chiv[sel]
            o = np.argsort(cv)
            if len(cv) > 1 and cv.min() <= chi <= cv.max():
                from scipy.interpolate import PchipInterpolator
                # chi is monotone in lam on each side: invert with PCHIP of lam(chi)
                out[name] = float(PchipInterpolator(cv[o], lv[o])(chi))
        res["labels"]["%g" % chi] = out
    print("chi_E %.6f at lambda %.5f; labels %s; %.0f s" % (chi_E, lam_f, res["labels"], res["seconds"]), flush=True)
    json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
