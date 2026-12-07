"""mdot_L/rho of the family start state (R -> 0) for nonlinear references built from
filtered families: drop middle-branch solutions with chi < chi_cut (they carry thin,
tent-shaped H2O profiles whose Lambda-blend with the mixing line gives huge Y_ref,ZZ)."""
import sys, json
from pathlib import Path
import numpy as np
from scipy.special import erfcinv
import nlr, nlr_start as NS, zl_tools as T, mdot_kernel as K


def g(z):
    return np.exp(-2 * erfcinv(2 * np.clip(z, 1e-12, 1 - 1e-12)) ** 2)


def build(fam_dir, Lg, chi_cut, floor=0.02, bc=None, local=True):
    cfg = json.loads((Path(fam_dir) / "family_cfg.json").read_text())
    fam, info = NS.load_family(fam_dir, cfg["mech"], [tuple(x) for x in cfg["fuel"]], cfg["fuel_species"], cfg["species"])
    fam.members = [m for m in fam.members if m["branch"] == "upper" or m["chi"] >= chi_cut]
    Tf, Yf, lam = nlr.reference_states(fam, Lg, eps=0.0, bc_file=bc, floor=floor, local=local)
    return dict(Z=fam.Z, L=Lg, T=Tf, Y=Yf, species=fam.species), fam, cfg


def check(fam_dir, Lg, chi_st, zst, chi_cuts, bc=None, zband=0.1):
    out = {}
    for cut in chi_cuts:
        s, fam, cfg = build(fam_dir, Lg, cut, bc=bc)
        Z = s["Z"]
        chi = dict(chizz=np.tile(chi_st * g(Z) / g(zst), (len(Lg), 1)), chill=np.zeros((len(Lg), len(Z))),
                   chizl=np.zeros((len(Lg), len(Z))))
        m, terms, yl = K.kernel(s, chi, cfg["mech"])
        p = int(np.argmin(np.abs(Z - zst)))
        col = m[:, p]
        idx = [float(Lg[i]) for i in np.where(np.diff(np.sign(col[1:-1])) != 0)[0] + 1]
        near = (np.abs(Z - zst) <= zband)
        big = float(np.nanmax(np.abs(m[1:-1][:, near])))
        lowL = Lg < min(mm["lam"] for mm in fam.members)
        out[cut] = dict(lam_min=float(min(mm["lam"] for mm in fam.members)), crossings_at_zst=idx, max_abs_mdot_near_zst=big,
                        max_abs_below_family=float(np.nanmax(np.abs(m[1:-1][lowL[1:-1]][:, near]))) if lowL[1:-1].any() else None)
        print("chi_cut %-6g lam_min %.3f  max|mdot| near Zst %.3g (below family %.3g)  crossings at Zst %s" % (
            cut, out[cut]["lam_min"], big, out[cut]["max_abs_below_family"] or 0, np.round(idx, 3)), flush=True)
    return out


if __name__ == "__main__":
    fam_dir, spec, chi_st = sys.argv[1], sys.argv[2], float(sys.argv[3])
    cuts = [float(x) for x in sys.argv[4].split(",")]
    bc = sys.argv[5] if len(sys.argv) > 5 else None
    info = json.loads((Path(fam_dir) / "family.json").read_text())
    check(fam_dir, NS.lambda_grid(spec), chi_st, info["zst"], cuts, bc=bc)
