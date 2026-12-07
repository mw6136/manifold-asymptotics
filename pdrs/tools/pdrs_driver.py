"""Small driver for PDRs computations: write inputs, run, read the .Y output."""
from paths import PDRS, MECHS
import os, subprocess, time
from pathlib import Path
import numpy as np


AIR = [("O2", 0.2328821), ("N2", 0.7671179)]


_FEXP = __import__("re").compile(r"(?<=[0-9.])([+-][0-9]{3})(?![0-9])")


def loadtxt_fortran(path, skiprows=1):
    """np.loadtxt for PDRs output: Fortran ES20.12 writes three-digit exponents without the
    letter E (3.474290739602-114), which numpy cannot parse."""
    import io
    with open(path) as fh:
        lines = fh.read().splitlines()[skiprows:]
    text = "\n".join(_FEXP.sub(r"E\1", l) for l in lines)
    return np.loadtxt(io.StringIO(text))

def mech_lines(mech):
    return ["Mechanism file : %s/%s.mech" % (MECHS, mech),
            "Thermodata file : %s/%s.chthermo" % (MECHS, mech),
            "Transdata file : %s/%s.chtrans" % (MECHS, mech)]

def comp_lines(key, comp):
    out = ["%s : %s %.10g" % (key, comp[0][0], comp[0][1])]
    out += ["      %s %.10g" % (s, v) for s, v in comp[1:]]
    return out

def write_input(path, kind, mech, fuel, fuel_species, chi, out="out", oxid=AIR, T=300.0, p=101325.0,
                nz=199, nl=None, grid="uniform", beta_z=4, chill=None, cross=0.0, start=None,
                rtol=1e-6, atol=1e-12, extra=()):
    L = mech_lines(mech)
    L += ["Manifold type : %s" % {"Z": "Zeta", "L": "Lambda", "ZL": "ZetaLambda"}[kind],
          "Pressure : %.10g" % p, "Oxidizer temperature : %.10g" % T]
    L += comp_lines("Oxidizer composition", oxid)
    L += ["Fuel temperature : %.10g" % T]
    L += comp_lines("Fuel composition", fuel)
    L += ["Fuel species : %s" % fuel_species]
    if kind == "Z":
        L += ["Scalar dissipation rate : %.10g" % chi, "Grid type : %s" % grid,
              "Number of grid points : %d" % nz]
    else:
        L += ["Reference species : H2O" if "H2O" else "", "Reference species weights : 1.0",
              "Scalar dissipation rate Z : %.10g" % chi, "Scalar dissipation rate L : %.10g" % chill,
              "Scalar dissipation rate CROSS : %.10g" % cross, "Grid type : %s" % grid,
              "Number of grid points Z : %d" % nz, "Number of grid points L : %d" % nl]
    if grid == "stretched":
        L += ["Beta Z : %d" % beta_z]
    if start:
        L += ["Start profile : %s" % start, "Enforce new boundary conditions : .false."]
    L += ["Use steady : .true.", "Relative tolerance : %g" % rtol, "Absolute tolerance : %g" % atol,
          "Output directory : %s" % out, "Verbose mode : .true."]
    L += list(extra)
    Path(path).write_text("\n".join(l for l in L if l) + "\n")

def run(inp, cwd, timeout=3600, threads=2, log="run.log"):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    t = time.time()
    with open(Path(cwd) / log, "w") as f:
        try:
            r = subprocess.run([PDRS, inp], cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=env, timeout=timeout)
            code = r.returncode
        except subprocess.TimeoutExpired:
            code = "timeout"
    return code, time.time() - t

def read_Y(path):
    path = Path(path)
    line = path.open().readline().rstrip("\r\n")
    hdr = [line[i:i + 20].strip() for i in range(0, len(line), 20)]   # fixed width 20 (names may contain blanks)
    hdr = [h for h in hdr if h]
    d = loadtxt_fortran(path, skiprows=1)
    return {h: d[:, i] for i, h in enumerate(hdr)}

def newest(outdir):
    files = sorted(Path(outdir).glob("*.Y"), key=lambda p: p.stat().st_mtime)
    return files[-1] if files else None
