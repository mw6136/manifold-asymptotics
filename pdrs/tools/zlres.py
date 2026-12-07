"""The maniZL residual of PDRs, reproduced in Python (numpy + Cantera), for driving a start profile toward
the steady solution before PDRs takes over.

maniZL_computerhs and FKFUN_ZL of src/core/maniZL.f90, term by term:

  species  dY_j/dt = w_j/rho - mdotL D1U(Y_j) + chi_ZZ/2 D2Z(Y_j) + chi_LL/2 D2L(Y_j) + chi_ZL DZL(Y_j)
  T        dT/dt   = -sum_j h_j w_j/rho / sum_j Y_j cp_j - mdotL D1U(T) + (the same three diffusion terms of T)
                     + sum_j cp_j/cpm [chi_ZZ/2 D1Z(Y_j) D1Z(T) + chi_LL/2 D1L(Y_j) D1L(T)
                                       + chi_ZL/2 (D1Z(Y_j) D1L(T) + D1L(Y_j) D1Z(T))]
                     + 1/cpm [chi_ZZ/2 D1Z(T) D1Z(cp) + chi_ZL/2 D1Z(T) D1L(cp) + chi_LL/2 D1L(T) D1L(cp)
                              + chi_ZL/2 D1L(T) D1Z(cp)]          (cp = sum_j Y_j cp_j of the neighbors)
  mdotL    = [sum_r w_r src_r + chi_ZZ/2 D2Z(c) + chi_ZL DZL(c) + chi_LL/2 D2L(c)] / D1U(c), c = sum_r w_r Y_r,
             D1U backward where the numerator is >= 0, forward otherwise

with PDRs' raw (unnormalized) mass fractions in the molar mass, density (R = 8.314472) and concentrations, its
molar masses (atomic weights of constants.f90) and Cantera's rates of the same mechanism with the activation
energies rescaled to PDRs' gas constant (pdrs_solution).  The net rates of the fast radicals are differences of
large gross rates, so the 1e-4 relative difference of the molar masses alone changes them by about 2 %; with these
corrections the copy reproduces KINSOL's initial norm to about 1e-4.  The steady residual (FKFUN_ZL, "Constrain reference species") replaces the
row of the first reference species by (c - c_initial)/w_1 max(chi_ZZ NZ^2, chi_LL NL^2, 1).  KINSOL's norm is
||fscale * F||_2 with PDRs' fscale ("Scaling floor").  Boundary rows as maniZL_initialize with "Enforce new
boundary conditions" (pure streams, mixing line, adiabatic equilibrium; Cantera in place of CEQ).
"""
import sys
import numpy as np
import cantera as ct
from scipy.special import erfcinv
import scipy.sparse as sps
import zl_tools as T

R_PDRS = 8.314472          # J/(mol K), src/library/constants.f90
W_ELEM = {"AR": 0.039948, "C": 0.01201, "H": 0.001008, "N": 0.01401, "O": 0.01600}   # kg/mol, constants.f90


def pdrs_solution(mech_yaml):
    """Cantera Solution of the mechanism with each activation energy scaled by R(Cantera)/R(PDRs), so that
    E/(R T) is the same as in PDRs (R_kJ = 0.008314472 kJ/(mol K)); a file named *_Rpdrs.yaml is taken as already
    scaled."""
    import re
    if str(mech_yaml).endswith("_Rpdrs.yaml"):
        return ct.Solution(str(mech_yaml))
    fac = ct.gas_constant / 1000.0 / R_PDRS
    text = re.sub(r"Ea: *([-+0-9.eE]+)", lambda m: "Ea: %.12g" % (float(m.group(1)) * fac),
                  open(mech_yaml).read())
    return ct.Solution(yaml=text)


def pdrs_molar_masses(gas):
    """Species molar masses [kg/mol] as PDRs computes them (species_computemolarmass, wElem of constants.f90)."""
    return np.array([sum(W_ELEM[e.upper()] * gas.n_atoms(s, e) for e in gas.element_names)
                     for s in gas.species_names])


def _g(x):
    return np.exp(-2.0 * erfcinv(2.0 * x) ** 2)


class Problem:
    def __init__(self, start, mech_yaml, fuel, chizz, chill, cross=0.0, model="constant", width=None,
                 ref=("CO2", "CO", "H2O", "H2"), weights=None, oxid=T.AIR, T0=300.0, P=101325.0,
                 enforce_bcs=True, floor=1e-6):
        f = T.read_fields(start)
        self.gas = gas = pdrs_solution(mech_yaml)
        self.species = f["species"]
        assert self.species == gas.species_names, "start profile species order differs from the mechanism"
        self.ns = ns = len(self.species)
        self.nv = ns + 1
        self.Z, self.L = f["Z"], f["L"]
        self.NZ, self.NL = len(self.Z) - 2, len(self.L) - 2
        self.P = P
        self.W = pdrs_molar_masses(gas)                               # kg/mol, as PDRs
        self.Wc = gas.molecular_weights / 1000.0                      # Cantera's
        self.yfac = (self.Wc / self.W)[:, None]                       # Cantera sees C_j = rho Y_j / W_j(PDRs)
        Y = np.array([f["Y"][s] for s in self.species])               # (ns, nl2, nz2)
        Tf = f["T"].copy()
        # boundary conditions
        gas.TPY = T0, P, ",".join("%s:%r" % c for c in oxid)
        yo, ho = gas.Y.copy(), gas.enthalpy_mass
        gas.TPY = T0, P, ",".join("%s:%r" % c for c in fuel)
        yf, hf = gas.Y.copy(), gas.enthalpy_mass
        # stoichiometric mixture fraction (maniZL_computestoicmixfrac)
        fuel_sp = fuel[0][0]
        k = gas.species_index(fuel_sp)
        nC, nH, nO = (gas.n_atoms(fuel_sp, e) if e in gas.element_names else 0 for e in ("C", "H", "O"))
        afr = nC + nH / 4.0 - nO / 2.0
        iO2 = gas.species_index("O2")
        nu = afr * gas.molecular_weights[iO2] / gas.molecular_weights[k]
        self.zst = yo[iO2] / (nu * yf[k] + yo[iO2] - yf[iO2])
        if enforce_bcs:
            # as maniZL_computefuelox / computeunburned / computeequilibrium, with PDRs' molar masses: the unburned
            # T from the mass enthalpy (R = 8.314472, W of PDRs) linear in Z; equilibrium mole fractions at the
            # unburned enthalpy (Cantera, the same NASA-7 data as CEQ) converted to mass fractions with W of PDRs
            Wp = self.W
            def hmass(y, t):
                gas.TP = t, P
                return float((y * gas.standard_enthalpies_RT * R_PDRS * t / Wp).sum())
            def cpmass(y, t):
                gas.TP = t, P
                return float((y * gas.standard_cp_R * R_PDRS / Wp).sum())
            ho_p, hf_p = hmass(yo, T0), hmass(yf, T0)
            Y[:, :, 0], Tf[:, 0] = yo[:, None], T0
            Y[:, :, -1], Tf[:, -1] = yf[:, None], T0
            for p, z in enumerate(self.Z):
                y = z * yf + (1 - z) * yo
                h = z * hf_p + (1 - z) * ho_p
                t = T0
                for _ in range(50):
                    dt = (hmass(y, t) - h) / cpmass(y, t)
                    t -= dt
                    if abs(dt) < 1e-12:
                        break
                Y[:, 0, p], Tf[0, p] = y, t
                if 0 < p < len(self.Z) - 1:
                    x0 = (y / Wp) / (y / Wp).sum()
                    gas.TPX = t, P, x0
                    gas.equilibrate("HP")
                    xe = gas.X
                    Y[:, -1, p] = xe * Wp / (xe * Wp).sum()
                    Tf[-1, p] = gas.T
        self.Y0, self.T0 = Y, Tf                                       # full fields incl. boundaries
        # dissipation rates (maniZL_compute*dissrate)
        Zg, Lg = np.meshgrid(self.Z, self.L)                           # (nl2, nz2)
        inside_z = (Zg > 0) & (Zg < 1)
        inside_l = (Lg > 0) & (Lg < 1)
        gz = np.where(inside_z, _g(np.clip(Zg, 1e-300, 1 - 1e-16)), 0.0)
        self.chizz = np.where(inside_z, chizz * gz / _g(self.zst), 0.0)
        zs = self.zst
        zm = Zg * (1 - zs) / ((1 - Zg) * zs + Zg * (1 - zs))
        fl = np.where(inside_l, _g(np.clip(Lg, 1e-300, 1 - 1e-16)), 0.0)
        fz = np.where(inside_z, _g(np.clip(zm, 1e-300, 1 - 1e-16)), 0.0)
        self.chill = np.where(inside_l & inside_z, chill * fl * fz, 0.0)
        if model == "tanh":
            width = zs * (1 - zs) if width is None else width
            align = cross * np.tanh(2.0 * (zs - Zg) / width)
        else:
            align = cross
        self.chizl = align * np.sqrt(self.chizz * self.chill)
        # metrics (maniZL_computemetrics), for interior points, as (NZ,) / (NL,) arrays per offset
        z, l = self.Z, self.L
        dzm, dzp, dzt = z[1:-1] - z[:-2], z[2:] - z[1:-1], z[2:] - z[:-2]
        dlm, dlp, dlt = l[1:-1] - l[:-2], l[2:] - l[1:-1], l[2:] - l[:-2]
        den = dzp * dzm * dzt
        self.d1z = np.array([-dzp ** 2, dzp ** 2 - dzm ** 2, dzm ** 2]) / den
        self.d2z = np.array([2 / (dzm * dzt), -2 / (dzm * dzp), 2 / (dzp * dzt)])
        den = dlp * dlm * dlt
        self.d1l = np.array([-dlp ** 2, dlp ** 2 - dlm ** 2, dlm ** 2]) / den
        self.d2l = np.array([2 / (dlm * dlt), -2 / (dlm * dlp), 2 / (dlp * dlt)])
        self.dlb = 1.0 / dlm                                           # backward: (y_q - y_{q-1}) / dlm
        self.dlf = 1.0 / dlp                                           # forward:  (y_{q+1} - y_q) / dlp
        self.dzl = 1.0 / np.outer(dlt, dzt)                            # (NL, NZ)
        # reference
        self.ref = [gas.species_index(s) for s in ref]
        self.wref = np.ones(len(ref)) if weights is None else np.asarray(weights, float)
        # interior state vector, PDRs ordering: ((q-1) NZ + (p-1)) (ns+1) + s
        self.u0 = self.pack(Y[:, 1:-1, 1:-1], Tf[1:-1, 1:-1])
        self.c_init = self.cref(self.u0)
        # thermo for each T (NASA-7 through Cantera's species thermo)
        self.cpR = None
        # KINSOL scalings at the start state (maniZL_solve), floored
        self.set_scaling(self.u0, floor)

    # ------------------------------------------------------------------ packing
    def pack(self, Yi, Ti):
        """(ns, NL, NZ), (NL, NZ) -> u"""
        a = np.concatenate([Yi, Ti[None]], axis=0)                     # (nv, NL, NZ)
        return np.ascontiguousarray(np.transpose(a, (1, 2, 0))).ravel()

    def unpack(self, u):
        a = u.reshape(self.NL, self.NZ, self.nv).transpose(2, 0, 1)
        return a[:-1], a[-1]

    def full(self, u):
        Yi, Ti = self.unpack(u)
        Y = self.Y0.copy()
        Tf = self.T0.copy()
        Y[:, 1:-1, 1:-1] = Yi
        Tf[1:-1, 1:-1] = Ti
        return Y, Tf

    def cref(self, u):
        Yi, _ = self.unpack(u)
        return np.tensordot(self.wref, Yi[self.ref], axes=1)

    def set_scaling(self, u, floor):
        Y, Tf = self.full(u)
        ymax = np.maximum(Y.reshape(self.ns, -1).max(1), floor)
        tmax = Tf.max()
        cz = self.chizz[1:-1, 1:-1] * self.NZ ** 2
        cl = self.chill[1:-1, 1:-1] * self.NL ** 2
        fs = np.empty((self.nv, self.NL, self.NZ))
        fs[:-1] = 1.0 / np.maximum(cz[None] * ymax[:, None, None], cl[None] * ymax[:, None, None])
        fs[-1] = 1.0 / np.maximum(cz * tmax, cl * tmax)
        self.fscale = np.ascontiguousarray(fs.transpose(1, 2, 0)).ravel()
        self.cscale = np.maximum(np.maximum(cz, cl), 1.0) / self.wref[0]

    # ------------------------------------------------------------------ chemistry
    def chemistry(self, Yi, Ti):
        """w_j/rho [1/s], dT/dt from chemistry, rho, and the species cp_j [J/kg/K], h_j [J/kg] at the nodes."""
        gas, ns = self.gas, self.ns
        n = Ti.size
        Yn = Yi.reshape(ns, n)
        Tn = Ti.ravel()
        mm = 1.0 / (Yn / self.W[:, None]).sum(0)
        rho = self.P * mm / (R_PDRS * Tn)
        src = np.empty((ns, n))
        cp = np.empty((ns, n))
        h = np.empty((ns, n))
        Wp = self.W
        Ye = Yn * self.yfac
        for i in range(n):
            gas.TD = Tn[i], rho[i]
            gas.set_unnormalized_mass_fractions(Ye[:, i])
            src[:, i] = gas.net_production_rates * 1000.0 * Wp / rho[i]
            cp[:, i] = gas.standard_cp_R * (R_PDRS / Wp)
            h[:, i] = gas.standard_enthalpies_RT * (R_PDRS * Tn[i] / Wp)
        srcT = -(h * src).sum(0) / (Yn * cp).sum(0)
        sh = Ti.shape
        return src.reshape((ns,) + sh), srcT.reshape(sh), cp.reshape((ns,) + sh), h.reshape((ns,) + sh)

    def cp_species(self, Tarr):
        gas = self.gas
        out = np.empty((self.ns,) + Tarr.shape)
        it = np.nditer(Tarr, flags=["multi_index"])
        for t in it:
            gas.TP = float(t), self.P
            out[(slice(None),) + it.multi_index] = gas.standard_cp_R * (R_PDRS / self.W)
        return out

    # ------------------------------------------------------------------ residual
    def rhs(self, u, chem=None, cp_bc=None):
        """maniZL_computerhs: the transient right-hand side at the interior nodes, as a vector like u."""
        Y, Tf = self.full(u)
        A = np.concatenate([Y, Tf[None]], axis=0)                       # (nv, nl2, nz2)
        Yi, Ti = Y[:, 1:-1, 1:-1], Tf[1:-1, 1:-1]
        src, srcT, cpj, _ = self.chemistry(Yi, Ti) if chem is None else chem
        czz = self.chizz[1:-1, 1:-1]
        cll = self.chill[1:-1, 1:-1]
        czl = self.chizl[1:-1, 1:-1]
        a = lambda dq, dp: A[:, 1 + dq:A.shape[1] - 1 + dq, 1 + dp:A.shape[2] - 1 + dp]
        c0, czm, czp, clm, clp = a(0, 0), a(0, -1), a(0, 1), a(-1, 0), a(1, 0)
        d2z = self.d2z[:, None, :]
        d2l = self.d2l[:, :, None]
        D2Z = d2z[0] * czm + d2z[1] * c0 + d2z[2] * czp
        D2L = d2l[0] * clm + d2l[1] * c0 + d2l[2] * clp
        DZL = self.dzl * (a(1, 1) - a(1, -1) - a(-1, 1) + a(-1, -1))
        d1z = self.d1z[:, None, :]
        d1l = self.d1l[:, :, None]
        D1Z = d1z[0] * czm + d1z[1] * c0 + d1z[2] * czp
        D1L = d1l[0] * clm + d1l[1] * c0 + d1l[2] * clp
        DB = self.dlb[:, None] * (c0 - clm)
        DF = self.dlf[:, None] * (clp - c0)
        # mdotL from the reference
        w = self.wref
        srcc = np.tensordot(w, src[self.ref], axes=1)
        def comb(X):
            return np.tensordot(w, X[self.ref], axes=1)
        num = srcc + czz / 2 * comb(D2Z) + czl * comb(DZL) + cll / 2 * comb(D2L)
        up = num >= 0
        dref = np.where(up, comb(DB), comb(DF))
        mdot = num / dref
        adv = np.where(up[None], DB, DF)
        r = np.empty_like(c0)
        r[:-1] = src
        r[-1] = srcT
        r -= mdot[None] * adv
        r += czz[None] / 2 * D2Z + cll[None] / 2 * D2L + czl[None] * DZL
        # enthalpy fluxes and heat-capacity gradients in the T equation
        denom = (Yi * cpj).sum(0)
        dTz, dTl = D1Z[-1], D1L[-1]
        r[-1] += (cpj * D1Z[:-1]).sum(0) / denom * czz / 2 * dTz
        r[-1] += (cpj * D1L[:-1]).sum(0) / denom * cll / 2 * dTl
        r[-1] += (cpj * (D1Z[:-1] * dTl + D1L[:-1] * dTz)).sum(0) / denom * czl / 2
        cpm = self.mix_cp(Y, Tf, cpj)                                    # (nl2, nz2) with interior from cpj
        b = lambda dq, dp: cpm[1 + dq:cpm.shape[0] - 1 + dq, 1 + dp:cpm.shape[1] - 1 + dp]
        dcz = self.d1z[0][None] * b(0, -1) + self.d1z[1][None] * b(0, 0) + self.d1z[2][None] * b(0, 1)
        dcl = self.d1l[0][:, None] * b(-1, 0) + self.d1l[1][:, None] * b(0, 0) + self.d1l[2][:, None] * b(1, 0)
        r[-1] += czz / 2 / denom * dTz * dcz
        r[-1] += czl / 2 / denom * dTz * dcl
        r[-1] += cll / 2 / denom * dTl * dcl
        r[-1] += czl / 2 / denom * dTl * dcz
        self.last_mdot = mdot
        return np.ascontiguousarray(r.transpose(1, 2, 0)).ravel()

    def mix_cp(self, Y, Tf, cpj_int):
        """sum_j Y_j cp_j(T) on the full grid (interior from cpj_int, boundary rows/columns computed once)."""
        if not hasattr(self, "_cp_bc"):
            mask = np.ones(Tf.shape, bool)
            mask[1:-1, 1:-1] = False
            cps = self.cp_species(np.where(mask, Tf, 300.0))
            self._cp_bc = np.where(mask, (Y * cps).sum(0), 0.0)
        out = self._cp_bc.copy()
        out[1:-1, 1:-1] = (Y[:, 1:-1, 1:-1] * cpj_int).sum(0)
        return out

    def steady(self, u, r=None):
        """FKFUN_ZL: the steady residual with the constraint row of the first reference species."""
        r = self.rhs(u) if r is None else r.copy()
        rr = r.reshape(self.NL, self.NZ, self.nv)
        rr[:, :, self.ref[0]] = (self.cref(u) - self.c_init) * self.cscale
        return r

    def fnorm(self, u, F=None):
        F = self.steady(u) if F is None else F
        return float(np.linalg.norm(self.fscale * F))

    # ------------------------------------------------------------------ Jacobian
    def _chem_partial(self, base, up, sel):
        """chemistry() of state up, recomputed only at the nodes sel (bool (NL, NZ)); elsewhere taken from base
        (the chemistry of the unperturbed state): a perturbation of one color changes the rates at its own nodes
        only, so the finite-difference Jacobian needs 1/9 of the rate evaluations (results identical)."""
        Yi, Ti = self.unpack(up)
        s0, t0, c0, h0 = base
        src, srcT, cp, h = s0.copy(), t0.copy(), c0.copy(), h0.copy()
        a, b, c, d = self.chemistry(Yi[:, sel][:, :, None], Ti[sel][:, None])
        src[:, sel], srcT[sel], cp[:, sel], h[:, sel] = a[:, :, 0], b[:, 0], c[:, :, 0], d[:, :, 0]
        return src, srcT, cp, h

    def jacobian(self, u, f0=None, func=None):
        """d func / du by finite differences with a 3 x 3 coloring of the nodes (nodes of one color are 3 apart
        in Z and Lambda, so their 3 x 3 stencils do not overlap); entries that are zero are dropped.  For the transient
        right-hand side (func = None) the rates are recomputed only at the perturbed nodes (_chem_partial)."""
        partial = func is None
        func = self.rhs if func is None else func
        f0 = func(u) if f0 is None else f0
        NL, NZ, nv = self.NL, self.NZ, self.nv
        n = u.size
        rows, cols, vals = [], [], []
        qq, pp = np.meshgrid(np.arange(NL), np.arange(NZ), indexing="ij")
        node = (qq * NZ + pp)
        eps = np.sqrt(np.finfo(float).eps)
        yscale = 1.0 / np.maximum(np.abs(u), self.uabs_floor())
        if partial:
            Yb, Tb = self.unpack(u)
            base = self.chemistry(Yb, Tb)
            # the reference rhs through the same code path, so that unperturbed rows cancel to the last bit (rhs(u) and
            # rhs(u, chem=...) differ in the last bit, which a tiny increment would turn into spurious entries)
            f0 = self.rhs(u, chem=base)
        for cq in range(3):
            for cp in range(3):
                sel = (qq % 3 == cq) & (pp % 3 == cp)
                nodes = node[sel]
                for v in range(nv):
                    idx = nodes * nv + v
                    du = eps * np.maximum(np.abs(u[idx]), 1.0 / yscale[idx])
                    up = u.copy()
                    up[idx] += du
                    if partial:
                        df = self.rhs(up, chem=self._chem_partial(base, up, sel)) - f0
                    else:
                        df = (func(up) - f0)
                    # scatter: rows of each perturbed node's 3 x 3 neighborhood
                    for k, nd in enumerate(nodes):
                        q0, p0 = divmod(int(nd), NZ)
                        qs = slice(max(q0 - 1, 0), min(q0 + 2, NL))
                        ps = slice(max(p0 - 1, 0), min(p0 + 2, NZ))
                        nb = node[qs, ps].ravel()
                        rr = (nb[:, None] * nv + np.arange(nv)[None]).ravel()
                        d = df[rr] / du[k]
                        nz = d != 0.0
                        rows.append(rr[nz])
                        cols.append(np.full(nz.sum(), idx[k]))
                        vals.append(d[nz])
        J = sps.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        return J

    def uabs_floor(self):
        """typical magnitude per unknown (KINSOL-like increments): species max over the field, T max."""
        if not hasattr(self, "_ufloor"):
            Y, Tf = self.full(self.u0)
            ymax = np.maximum(Y.reshape(self.ns, -1).max(1), 1e-10)
            v = np.concatenate([ymax * 1e-3, [Tf.max() * 1e-3]])
            self._ufloor = np.tile(v, self.NL * self.NZ)
        return self._ufloor

    # ------------------------------------------------------------------ output
    def write(self, u, path):
        Y, Tf = self.full(u)
        T.write_start(path, self.Z, self.L, Tf, {s: Y[i] for i, s in enumerate(self.species)}, self.species)
