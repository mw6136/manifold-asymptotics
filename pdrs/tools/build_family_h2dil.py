from paths import RUNS
import sys, json, pickle
import numpy as np, nlr, zl_tools as T
species = ['H2','H','O2','OH','O','H2O','HO2','H2O2','N2']
fuel = [('H2',0.03),('N2',0.97)]
Zg = T.clustered_grid(41, 0.47, 0.015, 0.05, 0.25)
zst = 0.2328821/(0.5*31.998/2.016*0.03+0.2328821)
fam = nlr.Family('family', 'ucsd_h2', fuel, 'H2', Zg, species, zst)
seed = RUNS + '/scurve_h2/chi_1/out/H2_CHIZ1.0E+00_P1.0E+05_TO0300_TF0300.Y'
chis = [1,3,10,30,100,200,300,400,500,600,700,800,900,1000,1050,1100,1150,1175,1190]
up, mid, chiq = nlr.build_family(fam, seed, chis, fold_tol=0.01, lam_stop=0.02, dlam_target=0.025, fold_step=4.0)
for m in fam.members:
    m.pop('T', None); m.pop('Y', None)
json.dump(dict(chi_fold=chiq, zst=zst, Z=list(Zg), members=fam.members), open('family.json','w'), indent=1)
print('members', len(fam.members), 'chi_fold', chiq)
