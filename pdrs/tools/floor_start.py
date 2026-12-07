"""maniZL start profile with the slope-floor nonlinear reference (no cusp at Zst).

The reference species is rebuilt from the family of 1-D manifold solutions with each Lambda-slope raised to
at least floor * Y_eq(Z) (nlr.reference_states(..., floor=...)).  The floor only acts where the
family itself is nearly flat in Lambda (the outer region near Lambda = 1); at and near Zst the
family slope is ~Y_eq(Zst), so the reference there is the family itself and the progress variable
Y_ref(Zst, Lambda) = Lambda * Y_eq(Zst) holds without change.  The 2% eps-blend used before added
0.02 * Lambda * Y_eq(Z) at all Z, which carries the kink of Y_eq at Zst into Y_ref.

usage:
  python3 floor_start.py FAM_DIR OUT.prof --grid SPEC [--floor F] [--bc FILE.Y]
        cold start: each scalar from the family (as nlr_start.py)
  python3 floor_start.py FAM_DIR OUT.prof --base SOLUTION.Y [--floor F] [--chi-cut C]
        warm start: the converged solution with only its reference species replaced
        (grid and boundary rows taken from SOLUTION.Y)
"""
from paths import OUT
import sys, json, argparse
from pathlib import Path
import numpy as np
import nlr, zl_tools as T
import nlr_start as NS

ap = argparse.ArgumentParser()
ap.add_argument("fam_dir")
ap.add_argument("out")
ap.add_argument("--grid")
ap.add_argument("--base")
ap.add_argument("--bc")
ap.add_argument("--floor", type=float, default=0.02)
ap.add_argument("--ref", default="H2O:1",
                help="reference variable c = sum w_j Y_j as 'SPECIES:w,SPECIES:w' (PDRs Reference species and "
                     "weights); the flamelets are relabelled with it")
ap.add_argument("--global-rescale", action="store_true",
                help="rescale whole columns (first version of the floor); default: rescale only from the first "
                     "floor-active Lambda-interval up to Lambda = 1")
ap.add_argument("--chi-cut", type=float, default=0.0,
                help="drop middle-branch members with chi below this (1/s): near the ignition end the unstable "
                     "flamelets are thin, tent-shaped profiles, and blending them with the mixing line puts a huge "
                     "Y_ref,ZZ (hence mdot_L ~ 1e5 1/s) under the whole lower part of the manifold")
a = ap.parse_args()

cfg = json.loads((Path(a.fam_dir) / "family_cfg.json").read_text())
fam, info = NS.load_family(a.fam_dir, cfg["mech"], [tuple(x) for x in cfg["fuel"]], cfg["fuel_species"], cfg["species"])
ref = {kv.split(":")[0]: float(kv.split(":")[1]) for kv in a.ref.split(",")}
if ref != {"H2O": 1.0}:
    import zl_tools as _T
    names, Yu_, Tu_, Ye_, Te_ = _T.bc_rows(fam.mech, fam.fuel, fam.Z)
    fam.ref = ref
    fam.Yeq_ref_st = float(np.interp(fam.zst, fam.Z, sum(w * Ye_[:, names.index(s_)] for s_, w in ref.items())))
    for m in fam.members:
        m["lam"] = fam.lam_of(m["Y"])
    print("reference %s: labels %s" % (a.ref, " ".join("%.4f" % m["lam"] for m in sorted(fam.members, key=lambda m: -m["lam"]))))
if a.chi_cut > 0:
    n0 = len(fam.members)
    fam.members = [m for m in fam.members if m["branch"] == "upper" or m["chi"] >= a.chi_cut]
    print("chi cut %g 1/s: %d of %d members kept, lowest label %.4f" % (a.chi_cut, len(fam.members), n0,
                                                                       min(m["lam"] for m in fam.members)))
if a.base:
    f = T.read_fields(a.base)
    assert np.allclose(f["Z"], fam.Z), "base solution is on another Z grid"
    Lg = f["L"]
    Tf, Yf, lam = nlr.reference_states(fam, Lg, eps=0.0, bc_file=a.base, floor=a.floor, local=not a.global_rescale)
    Y = dict(f["Y"])
    Y["H2O"] = Yf["H2O"]
    Tout, species = f["T"], f["species"]
else:
    Lg = NS.lambda_grid(a.grid)
    Tf, Yf, lam = nlr.reference_states(fam, Lg, eps=0.0, bc_file=a.bc, floor=a.floor, local=not a.global_rescale)
    Y, Tout, species = Yf, Tf, fam.species
cref = sum(w * Y[s_] for s_, w in getattr(fam, "ref", {"H2O": 1.0}).items())
d = np.diff(cref[:, 1:-1], axis=0)
if d.min() <= 0:
    q, p = np.unravel_index(np.argmin(d), d.shape)
    raise SystemExit("reference not monotone in Lambda: min dY=%g at L=%.4f, Z=%.4f" % (d.min(), Lg[q], fam.Z[p + 1]))
# where the floor is active (diagnostic): fraction of interior cells whose family slope was raised
T.write_start(a.out, fam.Z, Lg, Tout, Y, species)
print("wrote %s: %d x %d, floor %g, %d family labels in [%.4f, %.4f]" % (a.out, len(Lg), len(fam.Z), a.floor, len(lam),
                                                                        lam[1], lam[-2]))
