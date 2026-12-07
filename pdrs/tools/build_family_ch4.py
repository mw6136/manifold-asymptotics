"""Methane/air family of 1-D manifold solutions (GRI-Mech 3.0 without its nitrogen chemistry, 36 species and
219 reactions) on the coarse Z grid of the 2-D nonlinear-reference computations."""
from paths import RUNS
import sys, json, glob
import numpy as np, nlr, zl_tools as T
species = ['H2', 'H', 'O', 'O2', 'OH', 'H2O', 'HO2', 'H2O2', 'C', 'CH', 'CH2', 'CH2(S)', 'CH3', 'CH4', 'CO', 'CO2', 'HCO', 'CH2O', 'CH2OH', 'CH3O', 'CH3OH', 'C2H', 'C2H2', 'C2H3', 'C2H4', 'C2H5', 'C2H6', 'HCCO', 'CH2CO', 'HCCOH', 'N2', 'AR', 'C3H7', 'C3H8', 'CH2CHO', 'CH3CHO']
fuel = [('CH4', 1.0)]
Zg = T.clustered_grid(25, 0.06, 0.005, 0.12, 0.06)
zst = 0.2328821 / (2 * 31.998 / 16.043 * 1.0 + 0.2328821)
fam = nlr.Family('family', 'gri30n', fuel, 'CH4', Zg, species, zst)
seed = glob.glob(RUNS + '/scurve_ch4b/chi_2/out/*.Y')[0]
chis = [2, 3, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 23.5, 25, 26, 27, 27.6, 28.0]
up, mid, chiq = nlr.build_family(fam, seed, chis, fold_tol=0.005, lam_stop=0.05, dlam_target=0.03, fold_step=0.3)
for m in fam.members:
    m.pop('T', None); m.pop('Y', None)
json.dump(dict(chi_fold=chiq, zst=zst, Z=list(Zg), members=fam.members), open('family.json', 'w'), indent=1)
json.dump(dict(mech='gri30n', fuel=fuel, fuel_species='CH4', species=species), open('family_cfg.json', 'w'), indent=1)
print('members', len(fam.members), 'chi_fold', chiq)
