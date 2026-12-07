"""Helpers for PDRs two-dimensional (maniZL) computations.

* read_fields / write_start: PDRs .Y output <-> arrays, and start-profile files
  in the fixed es20.12 layout that maniZL_readfile expects (the start profile
  also defines the Z and Lambda grids).
* linear_guess: PDRs' own initial guess (linear in Lambda between the unburned
  mixing line and adiabatic equilibrium) on any grid, from Cantera.
* regrid: bilinear interpolation of a solution onto a new grid.
* run_case: write the input file, run bin/pdrs, store fields.npz/summary.json.
"""
from paths import PDRS, MECHS
import json, os, shutil, subprocess, sys, time
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator

YAML = {"ucsd_h2": MECHS + "/ucsd_h2.yaml", "gri30": MECHS + "/gri30.yaml", "gri30n": MECHS + "/gri30_nonox.yaml"}
AIR = [("O2", 0.2328821), ("N2", 0.7671179)]
W = 20


# ----------------------------------------------------------------------------- I/O

_FEXP = __import__("re").compile(r"(?<=[0-9.])([+-][0-9]{3})(?![0-9])")


def loadtxt_fortran(path, skiprows=1):
    """np.loadtxt for PDRs output: Fortran ES20.12 writes three-digit exponents without the
    letter E (3.474290739602-114), which numpy cannot parse."""
    import io
    with open(path) as fh:
        lines = fh.read().splitlines()[skiprows:]
    text = "\n".join(_FEXP.sub(r"E\1", l) for l in lines)
    return np.loadtxt(io.StringIO(text))

def read_fields(path):
    """Read a maniZL .Y file into arrays indexed [q, p] (Lambda row, Z column)."""
    path = Path(path)
    with path.open() as f:
        hdr = f.readline()
    names = [hdr[i:i + W].strip() for i in range(0, len(hdr.rstrip("\n")), W)]
    d = loadtxt_fortran(path, skiprows=1)
    Z = np.unique(d[:, 0])
    L = np.unique(d[:, 1])
    nz2, nl2 = len(Z), len(L)
    assert nz2 * nl2 == d.shape[0], (nz2, nl2, d.shape)
    cols = {n: d[:, i].reshape(nl2, nz2) for i, n in enumerate(names)}
    species = [n[2:] for n in names if n.startswith("Y-")]
    return dict(Z=cols["Z"][0].copy(), L=cols["L"][:, 0].copy(), T=cols["T[K]"],
                Y={s: cols["Y-" + s] for s in species}, species=species,
                chizz=cols["Chi_ZZ[1/s]"], chizl=cols["Chi_ZL[1/s]"], chill=cols["Chi_LL[1/s]"],
                mdot=cols["mdotL/rho[1/s]"], rho=cols["density"], file=str(path))


def write_start(path, Z, L, T, Y, species):
    """Write a maniZL start profile; Z (nz2,), L (nl2,), T and Y[s] shaped (nl2, nz2)."""
    nz2, nl2 = len(Z), len(L)
    f = lambda x: "%20.12E" % x
    hdr = "".join("%20s" % h for h in ["Z", "L", "Chi_ZZ[1/s]", "Chi_ZL[1/s]", "Chi_LL[1/s]", "T[K]"]
                  + ["Y-" + s for s in species] + ["diffusivity", "viscosity", "density", "mdotL/rho[1/s]"])
    out = [hdr]
    for q in range(nl2):
        for p in range(nz2):
            vals = [Z[p], L[q], 0.0, 0.0, 0.0, T[q, p]] + [max(Y[s][q, p], 1e-99) for s in species] + [0.0] * 4
            out.append("".join(f(v) for v in vals))
        out.append("")
    Path(path).write_text("\n".join(out) + "\n")


# ----------------------------------------------------------------------------- grids
def clustered_grid(n_interior, center, d_min, d_max, width):
    """Points 0..1 with spacing ~d_min near `center` growing to ~d_max over `width`."""
    xs = np.linspace(0.0, 1.0, 20001)
    dens = 1.0 / d_max + (1.0 / d_min - 1.0 / d_max) * np.exp(-((xs - center) / width) ** 2)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(xs))])
    cum /= cum[-1]
    g = np.interp(np.linspace(0.0, 1.0, n_interior + 2), cum, xs)
    g[0], g[-1] = 0.0, 1.0
    return g


def uniform_grid(n_interior):
    return np.linspace(0.0, 1.0, n_interior + 2)


# ----------------------------------------------------------------------------- guesses
def stream_states(mech, fuel, oxid=AIR, T=300.0, p=101325.0):
    import cantera as ct
    gas = ct.Solution(YAML[mech])
    def Yvec(comp):
        gas.TPY = T, p, ",".join("%s:%r" % c for c in comp)
        return gas.Y.copy(), gas.enthalpy_mass
    Yf, hf = Yvec(fuel)
    Yo, ho = Yvec(oxid)
    return gas, Yf, hf, Yo, ho


def bc_rows(mech, fuel, Z, oxid=AIR, T=300.0, p=101325.0):
    """Unburned (mixing line) and adiabatic-equilibrium states at each Z (Cantera)."""
    gas, Yf, hf, Yo, ho = stream_states(mech, fuel, oxid, T, p)
    nz2, ns = len(Z), gas.n_species
    Yu, Tu, Ye, Te = np.zeros((nz2, ns)), np.zeros(nz2), np.zeros((nz2, ns)), np.zeros(nz2)
    for i, z in enumerate(Z):
        y = z * Yf + (1 - z) * Yo
        h = z * hf + (1 - z) * ho
        gas.HPY = h, p, y
        Yu[i], Tu[i] = gas.Y, gas.T
        if 0 < z < 1:
            gas.equilibrate("HP")
        Ye[i], Te[i] = gas.Y, gas.T
    return gas.species_names, Yu, Tu, Ye, Te


def linear_guess(mech, fuel, Z, L, species, oxid=AIR):
    names, Yu, Tu, Ye, Te = bc_rows(mech, fuel, Z, oxid)
    lam = L[:, None]
    T = Tu[None, :] + lam * (Te - Tu)[None, :]
    Y = {}
    for s in species:
        k = names.index(s)
        Y[s] = Yu[None, :, k] + lam * (Ye[:, k] - Yu[:, k])[None, :]
    return T, Y


def regrid(fields, Znew, Lnew):
    pts = np.array(np.meshgrid(Lnew, Znew, indexing="ij")).reshape(2, -1).T
    def interp(a):
        return RegularGridInterpolator((fields["L"], fields["Z"]), a)(pts).reshape(len(Lnew), len(Znew))
    return interp(fields["T"]), {s: np.clip(interp(fields["Y"][s]), 0.0, None) for s in fields["species"]}


# ----------------------------------------------------------------------------- running
def input_text(mech, fuel, fuel_species, chizz, chill, cross, nz, nl, start, oxid=AIR, T=300.0,
               p=101325.0, model="constant", width=None, transient=False, enforce=False, reset_ref=False,
               rtol=1e-6, atol=1e-12, attempts=3, maxit=100, strategy=1, ttrans=None, ref=(("H2O", 1.0),),
               scaling_floor=1e-12):
    def comp(key, c):
        return ["%s : %s %.10g" % (key, c[0][0], c[0][1])] + ["      %s %.10g" % tuple(x) for x in c[1:]]
    L = ["Mechanism file : %s/%s.mech" % (MECHS, mech), "Thermodata file : %s/%s.chthermo" % (MECHS, mech),
         "Transdata file : %s/%s.chtrans" % (MECHS, mech), "Manifold type : ZetaLambda",
         "Reference species : " + " ".join(r[0] for r in ref),
         "Reference species weights : " + " ".join("%.10g" % r[1] for r in ref), "Pressure : %.10g" % p,
         "Oxidizer temperature : %.10g" % T]
    L += comp("Oxidizer composition", oxid)
    L += ["Fuel temperature : %.10g" % T] + comp("Fuel composition", fuel) + ["Fuel species : %s" % fuel_species]
    L += ["Scalar dissipation rate Z : %.10g" % chizz, "Scalar dissipation rate L : %.10g" % chill,
          "Scalar dissipation rate CROSS : %.10g" % cross, "Cross dissipation model : %s" % model]
    if width is not None:
        L += ["Alignment width : %.10g" % width]
    L += ["Number of grid points Z : %d" % nz, "Number of grid points L : %d" % nl,
          "Start profile : %s" % start,
          "Enforce new boundary conditions : %s" % (".true." if enforce else ".false."),
          "Reset reference species : %s" % (".true." if reset_ref else ".false."),
          "Use steady : .true.", "Initial transient : %s" % (".true." if transient else ".false."),
          "Constrain reference species : .true.", "Maximum steady attempts : %d" % attempts,
          "Scaling floor : %g" % scaling_floor, "KINSOL maximum iterations : %d" % maxit,
          "KINSOL global strategy : %d" % strategy,
          "Relative tolerance : %g" % rtol, "Absolute tolerance : %g" % atol,
          "Output directory : out", "Verbose mode : .true."]
    if ttrans is not None:
        L += ["Transient time : %g" % ttrans]
    return "\n".join(L) + "\n"


def run_case(case_dir, start, chizz, chill, cross=0.0, model="constant", width=None, mech="ucsd_h2",
             fuel=(("H2", 0.03), ("N2", 0.97)), fuel_species="H2", transient=False, enforce=False,
             reset_ref=False, timeout=7200, threads=1, rtol=1e-6, atol=1e-12, attempts=3, meta=None,
             maxit=100, strategy=1, ttrans=None, ref=(("H2O", 1.0),), scaling_floor=1e-12, meter=True):
    d = Path(case_dir)
    d.mkdir(parents=True, exist_ok=True)
    with open(start) as fh:
        lines = [l for l in fh.read().split("\n")[1:]]
    blocks = [b for b in "\n".join(lines).split("\n\n") if b.strip()]
    nl2 = len(blocks)
    nz2 = len([l for l in blocks[0].split("\n") if l.strip()])
    txt = input_text(mech, list(fuel), fuel_species, chizz, chill, cross, nz2 - 2, nl2 - 2, os.path.abspath(start),
                     model=model, width=width, transient=transient, enforce=enforce, reset_ref=reset_ref,
                     rtol=rtol, atol=atol, attempts=attempts, maxit=maxit, strategy=strategy, ttrans=ttrans,
                     ref=[tuple(r) for r in ref], scaling_floor=scaling_floor)
    (d / "in.input").write_text(txt)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), GFORTRAN_UNBUFFERED_PRECONNECTED="y")
    t0 = time.time()
    meter_json = (d / "perf_meter.json").resolve()          # absolute: meter.py runs in the case directory
    with open(d / "run.log", "w") as fh:
        try:
            # line-buffer the C (SUNDIALS) output so run.log can be followed while it runs; meter.py records the
            # wall/CPU time and peak memory of PDRs and enforces the timeout itself (so PDRs is killed with it)
            cmd = (["stdbuf", "-oL"] if shutil.which("stdbuf") else []) + [PDRS, "in.input"]
            if meter:
                cmd = [sys.executable, str(Path(__file__).with_name("meter.py")), str(meter_json), "--timeout",
                       str(timeout), "--"] + cmd
                r = subprocess.run(cmd, cwd=d, stdout=fh, stderr=subprocess.STDOUT, env=env, timeout=timeout + 120)
                code = r.returncode if r.returncode != 124 else "timeout"
            else:
                r = subprocess.run(cmd, cwd=d, stdout=fh, stderr=subprocess.STDOUT, env=env, timeout=timeout)
                code = r.returncode
        except subprocess.TimeoutExpired:
            code = "timeout"
    dt = time.time() - t0
    outs = sorted((d / "out").glob("*.Y"), key=lambda x: x.stat().st_mtime) if (d / "out").exists() else []
    summ = dict(case=str(d), start=str(start), chizz=chizz, chill=chill, cross=cross, model=model, width=width,
                mech=mech, fuel=list(fuel), code=code, seconds=round(dt, 1), file=str(outs[-1].resolve()) if outs else None,
                nz=nz2 - 2, nl=nl2 - 2)
    if meta:
        summ.update(meta)
    log = (d / "run.log").read_text(errors="ignore")
    summ["kinsol_ok"] = "returned flag            0" in log or "returned flag            1" in log
    if meter and meter_json.exists():
        m = json.loads(meter_json.read_text())
        fn = [float(l.split("fnorm =")[1]) for l in log.splitlines() if "fnorm =" in l]
        summ["perf"] = dict(wall_s=m["wall_s"], cpu_s=round(m["user_s"] + m["sys_s"], 1), peak_rss_MB=m["peak_rss_MB"],
                            kinsol_fnorm=fn, kinsol_its=max(len(fn) - 1, 0), threads=threads,
                            kinsol_attempts=log.count("KINSOL attempt"), transient=("CVODE" in log or "transient" in log.lower()))
    (d / "summary.json").write_text(json.dumps(summ, indent=1))
    return summ


def read_flamelet(path):
    """Read a maniZ (1-D manifold) .Y file."""
    path = Path(path)
    hdr = path.open().readline().split()
    d = loadtxt_fortran(path, skiprows=1)
    return {h: d[:, i] for i, h in enumerate(hdr)}


def flamelet_guess(fl_path, mech, fuel, Z, L, species, oxid=AIR, ref="H2O"):
    """Initial guess that contains the steady 1-D manifold solution: piecewise linear in
    Lambda through unburned (L=0), the 1-D solution (L = L_fl(Z), its reference-species
    level) and equilibrium (L=1).  The reference species is linear in L."""
    names, Yu, Tu, Ye, Te = bc_rows(mech, fuel, Z, oxid)
    fl = read_flamelet(fl_path)
    Tf = np.interp(Z, fl["Z"], fl["T[K]"])
    Yf = {s: np.interp(Z, fl["Z"], fl["Y-" + s]) for s in species}
    k = names.index(ref)
    den = Ye[:, k] - Yu[:, k]
    Lfl = np.where(den > 1e-12, (Yf[ref] - Yu[:, k]) / np.where(den > 1e-12, den, 1.0), 0.5)
    Lfl = np.clip(Lfl, 1e-3, 1 - 1e-3)
    lam = L[:, None]
    lo = lam <= Lfl[None, :]
    w_lo = lam / Lfl[None, :]
    w_hi = (lam - Lfl[None, :]) / (1 - Lfl[None, :])
    def pw(u, f, e):
        return np.where(lo, u[None, :] + w_lo * (f - u)[None, :], f[None, :] + w_hi * (e - f)[None, :])
    T = pw(Tu, Tf, Te)
    Y = {s: pw(Yu[:, names.index(s)], Yf[s], Ye[:, names.index(s)]) for s in species}
    return T, Y, Lfl
