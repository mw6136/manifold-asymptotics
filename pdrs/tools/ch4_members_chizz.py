"""The steady methane 1-D manifold solutions at the chi_ZZ^st of the two-dimensional computations (22.1 1/s), on the
25-point Z grid of the family: the middle-branch one by Newton from the chi-interpolation of the neighboring
middle-branch solutions (21.569 and 24.6753 1/s), the upper-branch one from the solution at 22 1/s.  Their
progress-variable values in the reference variable of the computations (c = Y_CO2 + Y_CO + Y_H2O + Y_H2) replace the
interpolation between the solutions of the family, which is
uncertain by ~1e-3 on the middle branch (linear 0.7829, monotone-cubic 0.7826, quadratic 0.7818).

  cd runs/nlr_ch4n && python3 ../../tools/ch4_members_chizz.py        ->  members_chizz.json
"""
from paths import RUNS
import sys, json
from pathlib import Path
import numpy as np
import nlr

CHI = 22.1
REF4 = {"CO2": 1.0, "CO": 1.0, "H2O": 1.0, "H2": 1.0}
here = Path.cwd()                      # run inside runs/nlr_ch4n, like the family builder
cfg = json.loads((here / "family_cfg.json").read_text())
fj = json.loads((here / "family.json").read_text())
species = cfg["species"]
Zg = np.array(fj["Z"])
fam = nlr.Family(here / "family", cfg["mech"], [tuple(f) for f in cfg["fuel"]], cfg["fuel_species"], Zg, species,
                 fj["zst"], ref=REF4)
fam_h2o = nlr.Family(here / "family", cfg["mech"], [tuple(f) for f in cfg["fuel"]], cfg["fuel_species"], Zg, species,
                     fj["zst"])


def local(p):
    i = p.find("/runs/")
    return Path(RUNS) / p[i + 6:] if i >= 0 else Path(p)


mem = {(m["branch"], m["chi"]): m for m in fj["members"]}
out = []
# middle branch: secant predictor in chi between the neighboring solutions, Newton at chi = 22.1
a, b = mem[("middle", 21.569)], mem[("middle", 24.6753)]
Za, Ta, Ya = nlr.read_flamelet(local(a["file"]), species)
Zb, Tb, Yb = nlr.read_flamelet(local(b["file"]), species)
w = (CHI - a["chi"]) / (b["chi"] - a["chi"])
Tg = (1 - w) * Ta + w * Tb
Yg = {s: np.clip((1 - w) * Ya[s] + w * Yb[s], 0.0, None) for s in species}
g = nlr.guess_file(here / "family" / "mid_guess_chizz.prof", fam, Tg, Yg, CHI)
m = fam.solve("mid_%g" % CHI, CHI, g, attempts=1, strategy=0, maxit=20)
if m is None:
    m = fam.solve("mid_%g" % CHI, CHI, g, attempts=1, strategy=1, maxit=30)
assert m is not None, "middle branch at chi = %g did not converge" % CHI
lam_a, lam_b = fam.lam_of(Ya), fam.lam_of(Yb)
assert lam_a < m["lam"] < lam_b, "not on the middle branch: %.5f outside (%.5f, %.5f)" % (m["lam"], lam_a, lam_b)
out.append(dict(branch="middle", chi=CHI, lam_ref4=m["lam"], lam_h2o=fam_h2o.lam_of(m["Y"]), Tmax=m["Tmax"],
                file=m["file"]))
# upper branch from the solution at 22 1/s
u = mem[("upper", 22.0)]
m = fam.solve("up_%g" % CHI, CHI, local(u["file"]), attempts=1, strategy=0, maxit=20)
if m is None:
    m = fam.solve("up_%g" % CHI, CHI, local(u["file"]), attempts=1, strategy=1, maxit=30)
assert m is not None, "upper branch at chi = %g did not converge" % CHI
out.append(dict(branch="upper", chi=CHI, lam_ref4=m["lam"], lam_h2o=fam_h2o.lam_of(m["Y"]), Tmax=m["Tmax"],
                file=m["file"]))
for r in out:
    print("%-6s chi = %g  label (CO2+CO+H2O+H2) %.5f  (H2O %.5f)  Tmax %.1f K" % (
        r["branch"], r["chi"], r["lam_ref4"], r["lam_h2o"], r["Tmax"]))
(here / "members_chizz.json").write_text(json.dumps(out, indent=1))
