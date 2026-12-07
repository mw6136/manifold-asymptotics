"""Write a maniZL start profile carrying the nonlinear (S-curve) reference.

usage: python3 nlr_start.py family_dir out.prof L_spec
  family_dir : directory with family.json (written by a build script using nlr.py)
  L_spec     : "uniform:N" or "cluster:N:center:dmin:dmax:width"
"""
import sys, json
from pathlib import Path
import numpy as np
import nlr, zl_tools as T


def load_family(fam_dir, mech, fuel, fsp, species):
    info = json.loads((Path(fam_dir) / "family.json").read_text())
    Z = np.array(info["Z"])
    fam = nlr.Family(Path(fam_dir) / "family", mech, fuel, fsp, Z, species, info["zst"])
    for m in info["members"]:
        Zf, Tz, Y = nlr.read_flamelet(m["file"], species)
        assert np.allclose(Zf, Z)
        mm = dict(m)
        mm.update(T=Tz, Y=Y)
        fam.members.append(mm)
    return fam, info


def lambda_grid(spec):
    p = spec.split(":")
    if p[0] == "uniform":
        return T.uniform_grid(int(p[1]))
    n, c, dmin, dmax, w = int(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[5])
    return T.clustered_grid(n, c, dmin, dmax, w)


def write(fam, out, Lg, eps=0.02, bc_file=None, floor=None):
    Tf, Yf, lam = nlr.reference_states(fam, Lg, eps=eps, bc_file=bc_file, floor=floor)
    # the reference species must increase with Lambda at each Z
    d = np.diff(Yf["H2O"][:, 1:-1], axis=0)
    if d.min() <= 0:
        q, p = np.unravel_index(np.argmin(d), d.shape)
        raise ValueError("reference not monotone in Lambda: min dY=%g at L=%.4f, Z=%.4f" % (d.min(), Lg[q], fam.Z[p + 1]))
    T.write_start(out, fam.Z, Lg, Tf, Yf, fam.species)
    return Tf, Yf, lam


if __name__ == "__main__":
    fam_dir, out, spec = sys.argv[1], sys.argv[2], sys.argv[3]
    eps = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    bc_file = sys.argv[5] if len(sys.argv) > 5 and sys.argv[5] != "-" else None
    floor = float(sys.argv[6]) if len(sys.argv) > 6 else None
    cfg = json.loads((Path(fam_dir) / "family_cfg.json").read_text())
    fam, info = load_family(fam_dir, cfg["mech"], [tuple(x) for x in cfg["fuel"]], cfg["fuel_species"], cfg["species"])
    Lg = lambda_grid(spec)
    Tf, Yf, lam = write(fam, out, Lg, eps, bc_file, floor)
    print("wrote %s: %d x %d, %d family labels in [%.4f, %.4f]" % (out, len(Lg), len(fam.Z), len(lam), lam[1], lam[-2]))
