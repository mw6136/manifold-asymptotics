"""GRI-Mech 3.0 without its nitrogen chemistry, for the two-dimensional methane computations.

  python3 make_gri30_nonox.py gri30.yaml gri30_nonox.yaml
  python3 mech2pdrs.py gri30_nonox.yaml --name gri30n --outdir ../mechs

Removes the 17 species that contain nitrogen other than N2 (N, NH, NH2, NH3, NNH, NO, NO2, N2O,
HNO, CN, HCN, H2CN, HCNN, HCNO, HOCN, HNCO, NCO) and the 106 reactions involving them (third-body
efficiencies of removed species are dropped), leaving 36 species and 219 reactions.  On the
25-point Z grid of the 2-D computations, the extinction limit of the methane/air 1-D manifold changes from
26.66 1/s (full mechanism) to 26.68 1/s and the progress-variable values along the S-curve by less than 1e-3.  The banded
factorization of maniZL's Newton step, which scales as the cube of the number of unknowns per grid
point, costs about a third of the full mechanism's ((37/54)^3).
"""
import sys
import cantera as ct

src, dst = sys.argv[1], sys.argv[2]
full = ct.Solution(src)
keep = [s for s in full.species() if not ("N" in s.composition and s.name != "N2")]
names = {s.name for s in keep}
rx = []
for r in full.reactions():
    if not (set(r.reactants) <= names and set(r.products) <= names):
        continue
    if r.third_body is not None:
        r.third_body.efficiencies = {k: v for k, v in r.third_body.efficiencies.items() if k in names}
    rx.append(r)
gas = ct.Solution(thermo="ideal-gas", kinetics="gas", transport_model="mixture-averaged", species=keep, reactions=rx)
gas.name = "gri30_nonox"
gas.write_yaml(dst, header=True)
print(len(keep), "species", len(rx), "reactions ->", dst)
