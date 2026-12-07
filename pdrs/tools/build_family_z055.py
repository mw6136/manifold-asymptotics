from paths import RUNS
import sys, json
import numpy as np, nlr, zl_tools as T
species = ['H2','H','O2','OH','O','H2O','HO2','H2O2','N2']
fuel = [('H2',0.5),('N2',0.5)]
Zg = T.clustered_grid(41, 0.065, 0.004, 0.07, 0.08)
zst = 0.2328821/(0.5*31.998/2.016*0.5+0.2328821)
fam = nlr.Family('family', 'ucsd_h2', fuel, 'H2', Zg, species, zst)
seed = [str(p) for p in __import__('pathlib').Path(RUNS + '/scurve_h2z055/chi_1/out').glob('*.Y')][0]
chis = [1,3,10,30,60,100,150,200,250,300,350,400,450,500,550,600,650,700,800,900,1000,1200,1500,2000]
up, mid, chiq = nlr.build_family(fam, seed, chis, fold_tol=0.01, lam_stop=0.02, dlam_target=0.025, fold_step=4.0)
for m in fam.members:
    m.pop('T', None); m.pop('Y', None)
json.dump(dict(chi_fold=chiq, zst=zst, Z=list(Zg), members=fam.members), open('family.json','w'), indent=1)
json.dump(dict(mech='ucsd_h2', fuel=[list(x) for x in fuel], fuel_species='H2', species=species), open('family_cfg.json','w'), indent=1)
print('members', len(fam.members), 'chi_fold', chiq, 'zst', zst)
