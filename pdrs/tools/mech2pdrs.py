#!/usr/bin/env python3
r"""Convert a Cantera mechanism (YAML or CTI) into the three files PDRs reads.

    python mech2pdrs.py gri30.yaml                 # writes gri30.mech,
                                                   #   gri30.chthermo, gri30.chtrans
    python mech2pdrs.py UCSD_H2_reduced.yaml --name ucsd_h2 --outdir mechs

PDRs (Mueller, Combust. Flame 214 (2020) 287) reads

  Mechanism file   FlameMaster syntax, as parsed by src/chemistry/mech.f90:
                     "12f: A + B -> C + D { a = ... n = ... E = ... }"
                   'f' in the label marks a reversible reaction whose reverse
                   rate PDRs computes from equilibrium; no 'f' means
                   irreversible.  Stoichiometric coefficients are written out
                   as repeated species (at most four per side, third body
                   included).  Third bodies are named M1, M2, ... and defined
                   by "let M1 = 2.4 [H2] + ... + 1.0 [OTHER]." lines.  Fall-off:
                   a, n, E are the low-pressure limit k0 and ai, ni, Ei the
                   high-pressure limit (PDRs uses Pr = k0 [M] / ki); Troe
                   parameters as fca = 1 - alpha, fcta = T***, fcb = alpha,
                   fctb = T*, fcc = 1, fctc = T** (PDRs evaluates
                   F_cent = (1-fcb) exp(-T/fcta) + fcb exp(-T/fctb)
                   + fcc exp(-fctc/T)); Lindemann as fcc = 1, fctc = 0 so that
                   F_cent = 1.  Units: A in cm, mol, s; E in kJ/mol.
  Thermodata file  CHEMKIN NASA-7 blocks, switch temperature 1000 K (species
                   with another switch are re-fitted, see refit_1000), elements
                   among AR, C, H, N, O, and no closing END line (PDRs reads
                   each non-comment line that does not start with two blanks
                   as a species header).  The file defines the species list.
  Transdata file   CHEMKIN transport lines (A16, I4, 5F10.3); PDRs reads only
                   eps/k and sigma, which it uses for output properties.

The script refuses mechanisms that PDRs cannot represent (other elements,
more than four species on a side,
PLOG/Chebyshev/chemically activated reactions, explicit reverse rates,
non-integer or reaction orders), rather than writing a file that would be
read wrongly.  Requires Cantera (pip install cantera).
"""

import argparse
import datetime
import sys
from pathlib import Path

import cantera as ct

ELEMENTS = ("AR", "C", "H", "N", "O")
KB = 1.380649e-23            # J/K
CAL = 4.184


class ConversionError(Exception):
    pass


def num(x):
    """Number in the form mech.f90 can parse: exponent with explicit sign."""
    return "%.6E" % x


def eff(x):
    """Third-body efficiency as a plain decimal (no '+' in the number)."""
    s = ("%.6f" % x).rstrip("0").rstrip(".")
    return s if s else "0"


def side(stoich, third=None):
    names = []
    for sp, nu in stoich.items():
        if abs(nu - round(nu)) > 1e-12 or nu < 1:
            raise ConversionError("non-integer stoichiometric coefficient %s %s" % (nu, sp))
        names += [sp] * int(round(nu))
    if third:
        names.append(third)
    if len(names) > 4:
        raise ConversionError("more than four species on one side: %s" % " + ".join(names))
    return " + ".join(names)


def order(stoich):
    return sum(stoich.values())


def arrhenius(rate, m):
    """(A [cm, mol, s], n, E [kJ/mol]) of a Cantera ArrheniusRate whose rate
    constant has overall reaction order m (concentrations to the power m)."""
    A = rate.pre_exponential_factor * 1.0e3 ** (m - 1)    # (m3/kmol)^(m-1) -> (cm3/mol)^(m-1)
    return A, rate.temperature_exponent, rate.activation_energy * 1.0e-6   # J/kmol -> kJ/mol


def element_check(gas):
    for e in gas.element_names:
        if e.upper() not in ELEMENTS:
            raise ConversionError("element %s: PDRs knows only %s" % (e, ", ".join(ELEMENTS)))


def _nasa(c, T):
    """cp/R, h/RT, s/R of NASA-7 coefficients c (7) at T (array)."""
    import numpy as np
    T = np.asarray(T, float)
    cp = c[0] + T*(c[1] + T*(c[2] + T*(c[3] + T*c[4])))
    h = c[0] + T*(c[1]/2 + T*(c[2]/3 + T*(c[3]/4 + T*c[4]/5))) + c[5]/T
    s = c[0]*np.log(T) + T*(c[1] + T*(c[2]/2 + T*(c[3]/3 + T*c[4]/4))) + c[6]
    return cp, h, s


def refit_1000(coeffs, tmin, tmax):
    """Re-express a two-range NASA-7 fit with switch temperature coeffs[0]
    as one switching at 1000 K, the only switch PDRs knows.  cp/R is fitted
    by least squares on each new range with cp and dcp/dT continuous at
    1000 K; h and s are matched to the original at 298.15 K and kept
    continuous at 1000 K.  Returns (high, low, max errors)."""
    import numpy as np
    tsw, high, low = coeffs[0], np.array(coeffs[1:8]), np.array(coeffs[8:15])

    def orig(T):
        T = np.atleast_1d(np.asarray(T, float))
        cp, h, s = _nasa(low, T)
        cph, hh, sh = _nasa(high, T)
        up = T > tsw
        return np.where(up, cph, cp), np.where(up, hh, h), np.where(up, sh, s)

    Tl = np.linspace(tmin, 1000.0, 701)
    Th = np.linspace(1000.0, tmax, 2001)
    V = lambda T: np.vander(T, 5, increasing=True)           # 1, T, ..., T^4
    Al, Ah = V(Tl), V(Th)
    yl, yh = orig(Tl)[0], orig(Th)[0]
    # weights: equalize the two ranges, scale columns for conditioning
    sc = np.array([1.0, 1e-3, 1e-6, 1e-9, 1e-12])
    A = np.zeros((len(Tl) + len(Th), 10))
    A[:len(Tl), :5] = Al / sc
    A[len(Tl):, 5:] = Ah / sc
    y = np.concatenate([yl, yh])
    T0 = 1000.0
    C = np.zeros((2, 10))
    C[0, :5] = V(np.array([T0]))[0] / sc
    C[0, 5:] = -V(np.array([T0]))[0] / sc
    d = np.array([0.0, 1.0, 2*T0, 3*T0**2, 4*T0**3])
    C[1, :5], C[1, 5:] = d / sc, -d / sc
    K = np.block([[A.T @ A, C.T], [C, np.zeros((2, 2))]])
    rhs = np.concatenate([A.T @ y, np.zeros(2)])
    sol = np.linalg.solve(K, rhs)[:10]
    lo5, hi5 = sol[:5] / sc, sol[5:] / sc
    # integration constants: match h, s at 298.15 K, continuity at 1000 K
    def consts(c5, Tref, href, sref):
        c = np.concatenate([c5, [0.0, 0.0]])
        _, h, s = _nasa(c, np.array([Tref]))
        return np.concatenate([c5, [(href - h[0])*Tref, sref - s[0]]])
    _, h298, s298 = orig(298.15)
    lo = consts(lo5, 298.15, h298[0], s298[0])
    _, h1, s1 = _nasa(lo, np.array([T0]))
    hi = consts(hi5, T0, h1[0], s1[0])
    T = np.linspace(tmin, tmax, 4701)
    cpo, ho, so = orig(T)
    cpn = np.where(T > T0, _nasa(hi, T)[0], _nasa(lo, T)[0])
    hn = np.where(T > T0, _nasa(hi, T)[1], _nasa(lo, T)[1])
    sn = np.where(T > T0, _nasa(hi, T)[2], _nasa(lo, T)[2])
    errs = (np.max(np.abs(cpn - cpo)), np.max(np.abs(hn - ho)), np.max(np.abs(sn - so)))
    return list(hi), list(lo), errs


REFITS = []


def thermo_lines(gas):
    out = ["THERMO",
           "   300.000  1000.000  5000.000",
           "! Converted by mech2pdrs.py for PDRs; no closing END line (PDRs reads to EOF)"]
    del REFITS[:]
    for sp in gas.species():
        th = sp.thermo
        if type(th).__name__ != "NasaPoly2":
            raise ConversionError("species %s: thermo is %s, not NASA-7" % (sp.name, type(th).__name__))
        c = list(th.coeffs)
        if abs(c[0] - 1000.0) > 1e-6:
            # PDRs switches all species at 1000 K: re-fit (see refit_1000)
            high, low, errs = refit_1000(c, th.min_temp, th.max_temp)
            REFITS.append((sp.name, c[0], errs))
            c = [1000.0] + high + low
        if len(sp.name) > 18:
            raise ConversionError("species name longer than 18 characters: %s" % sp.name)
        comp = [(e.upper(), int(round(n))) for e, n in sp.composition.items() if n]
        if len(comp) > 4:
            raise ConversionError("species %s has more than four elements" % sp.name)
        elem = "".join("%-2s%3d" % (e, n) for e, n in comp) + " " * 5 * (4 - len(comp))
        head = "%-18s%-6s%s%s%10.3f%10.3f%8.2f%6s%1d" % (
            sp.name, "", elem, "G", th.min_temp, th.max_temp, c[0], "", 1)
        if REFITS and REFITS[-1][0] == sp.name:
            n_, t_, e_ = REFITS[-1]
            out.append("! %s: original switch temperature %g K, re-fitted to 1000 K; max |d cp/R| %.1e,"
                       " |d h/RT| %.1e, |d s/R| %.1e" % (n_, t_, e_[0], e_[1], e_[2]))
        out.append(head)
        high, low = c[1:8], c[8:15]
        vals = list(high) + list(low)
        out.append("".join("%15.8E" % v for v in vals[0:5]) + "    2")
        out.append("".join("%15.8E" % v for v in vals[5:10]) + "    3")
        out.append("".join("%15.8E" % v for v in vals[10:14]) + " " * 15 + "    4")
    return out


def transport_lines(gas):
    out = ["!SpecName        geom   eps/k[K] sigma[A] dipole[D] polar[A3]  Zrot"]
    geom = {"atom": 0, "linear": 1, "nonlinear": 2}
    for sp in gas.species():
        tr = sp.transport
        if tr is None:
            raise ConversionError("species %s has no transport data" % sp.name)
        eps = tr.well_depth / KB
        sig = tr.diameter * 1e10
        dip = tr.dipole / 3.335640952e-30        # C m -> Debye
        pol = tr.polarizability * 1e30           # m3 -> A3
        if eps >= 1000.0 or sig >= 1000.0:
            raise ConversionError("species %s: eps/k or sigma does not fit PDRs' fixed columns"
                                  % sp.name)
        out.append("%-16s%4d%10.3f%10.3f%10.3f%10.3f%10.3f" % (
            sp.name, geom[tr.geometry], eps, sig, dip, pol, tr.rotational_relaxation))
    return out


def mech_lines(gas, source, description):
    thirds = {}           # frozen efficiency set -> name

    def third_name(tb):
        effs = dict(tb.efficiencies)
        key = (tb.default_efficiency, tuple(sorted(effs.items())))
        if key not in thirds:
            if len(effs) > 20:
                raise ConversionError("more than 20 third-body efficiencies (PDRs limit)")
            thirds[key] = "M%d" % (len(thirds) + 1)
        return thirds[key]

    rxn_lines = []
    for i, r in enumerate(gas.reactions(), 1):
        rtype = r.reaction_type
        label = "%d%s" % (i, "f" if r.reversible else "")
        if getattr(r, "orders", None):
            raise ConversionError("reaction %d (%s): explicit reaction orders" % (i, r.equation))
        if rtype in ("Arrhenius", "elementary"):
            m = order(r.reactants)
            A, n, E = arrhenius(r.rate, m)
            eq = "%s -> %s" % (side(r.reactants), side(r.products))
            body = "a = %s n = %s E = %s" % (num(A), num(n), num(E))
        elif rtype in ("three-body-Arrhenius", "three-body"):
            m = order(r.reactants) + 1
            A, n, E = arrhenius(r.rate, m)
            if r.third_body.name != "M":
                # a single explicit collider (e.g. H + O2 + O2): write it out
                c = r.third_body.name
                rs, ps = dict(r.reactants), dict(r.products)
                rs[c] = rs.get(c, 0) + 1
                ps[c] = ps.get(c, 0) + 1
                eq = "%s -> %s" % (side(rs), side(ps))
            else:
                M = third_name(r.third_body)
                eq = "%s -> %s" % (side(r.reactants, M), side(r.products, M))
            body = "a = %s n = %s E = %s" % (num(A), num(n), num(E))
        elif rtype in ("falloff-Troe", "falloff-Lindemann"):
            if r.third_body.name != "M":
                raise ConversionError("reaction %d: fall-off with a specific collider (%s)"
                                      % (i, r.third_body.name))
            M = third_name(r.third_body)
            m = order(r.reactants)
            A0, n0, E0 = arrhenius(r.rate.low_rate, m + 1)
            Ai, ni, Ei = arrhenius(r.rate.high_rate, m)
            eq = "%s -> %s" % (side(r.reactants, M), side(r.products, M))
            body = "ai = %s ni = %s Ei = %s a = %s n = %s E = %s" % (
                num(Ai), num(ni), num(Ei), num(A0), num(n0), num(E0))
            if rtype == "falloff-Troe":
                fc = list(r.rate.falloff_coeffs)
                alpha, T3, T1 = fc[0], fc[1], fc[2]
                body += " fca = %s fcta = %s fcb = %s fctb = %s" % (
                    num(1.0 - alpha), num(T3), num(alpha), num(T1))
                if len(fc) > 3 and fc[3] != 0.0:
                    body += " fcc = %s fctc = %s" % (num(1.0), num(fc[3]))
            else:
                body += " fcc = %s fctc = %s" % (num(1.0), num(0.0))
        else:
            raise ConversionError("reaction %d (%s): type %s is not supported by PDRs"
                                  % (i, r.equation, rtype))
        rxn_lines.append("%-6s %-44s { %s }   # %s%s" % (
            label + ":", eq, body, r.equation, "  DUPLICATE" if r.duplicate else ""))

    out = ["# %s" % line for line in description.splitlines()]
    out += ["#",
            "# FlameMaster-format mechanism for PDRs, converted from %s by mech2pdrs.py" % source,
            "# on %s.  Labels with 'f' are reversible (reverse rate from equilibrium)."
            % datetime.date.today().isoformat(),
            "# Units: A [cm, mol, s], E [kJ/mol].  Fall-off: a/n/E = k0, ai/ni/Ei = k_inf.",
            "#",
            "let allowed atoms be %s." % ", ".join(e.lower() for e in gas.element_names),
            ""]
    out += rxn_lines
    out += ["", "# Third-body efficiencies"]
    for (default, effs), name in thirds.items():
        # plain decimals: PDRs splits this line at '+', so no exponent signs
        terms = ["%s [%s]" % (eff(v), s) for s, v in effs] + ["%s [OTHER]" % eff(default)]
        out.append("let %s = %s." % (name, " + ".join(terms)))
    return out


def convert(src, name=None, outdir=None, phase=""):
    src = Path(src)
    gas = ct.Solution(str(src), phase) if phase else ct.Solution(str(src))
    element_check(gas)
    name = name or src.stem
    outdir = Path(outdir or src.parent)
    outdir.mkdir(parents=True, exist_ok=True)
    desc = getattr(gas, "input_header", {}).get("description", "") or name
    files = {
        outdir / (name + ".mech"): mech_lines(gas, src.name, desc),
        outdir / (name + ".chthermo"): thermo_lines(gas),
        outdir / (name + ".chtrans"): transport_lines(gas),
    }
    for path, lines in files.items():
        path.write_text("\n".join(lines) + "\n", encoding="ascii")
    return gas, list(files)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("mechanism", help="Cantera input file (.yaml or .cti)")
    ap.add_argument("--name", help="base name of the output files (default: input stem)")
    ap.add_argument("--outdir", help="output folder (default: next to the input)")
    ap.add_argument("--phase", default="", help="phase name, if the file has several")
    args = ap.parse_args(argv)
    try:
        gas, files = convert(args.mechanism, args.name, args.outdir, args.phase)
    except ConversionError as exc:
        sys.exit("mech2pdrs.py: %s" % exc)
    print("%d species, %d reactions" % (gas.n_species, gas.n_reactions))
    for n_, t_, e_ in REFITS:
        print("re-fitted %s (switch %g K -> 1000 K): max |d cp/R| %.1e, |d h/RT| %.1e, |d s/R| %.1e"
              % (n_, t_, e_[0], e_[1], e_[2]))
    for f in files:
        print("wrote", f)


if __name__ == "__main__":
    main()
