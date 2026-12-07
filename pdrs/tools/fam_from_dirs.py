"""family.json of a family of 1-D manifold solutions from its run directories (when build.py was stopped before
writing it): each family/up_<chi>/ and family/mid_<chi>/ whose PDRs solve converged, with its progress-variable value
in the reference of the family, and the bracket of the turning point from build.log.

  cd FAM_DIR && python3 ../fam_from_dirs.py ORIGINAL_FAM_DIR
"""
import sys, json, re
from pathlib import Path
import numpy as np
import nlr

orig = Path(sys.argv[1])
cfg = json.loads((orig / "family_cfg.json").read_text())
here = Path.cwd()
src = (here / "build.py").read_text()
import zl_tools as T
Zg = eval(re.search(r"Zg = (T\.clustered_grid\([^)]*\))", src).group(1))
zst = json.loads((orig / "family.json").read_text())["zst"]
fam = nlr.Family(here / "family", cfg["mech"], [tuple(f) for f in cfg["fuel"]], cfg["fuel_species"], Zg, cfg["species"], zst)
members = []
for d in sorted((here / "family").iterdir()):
    m = re.match(r"(up|mid)_([0-9.eE+-]+)$", d.name)
    if not m or not (d / "run.log").exists():
        continue
    log = (d / "run.log").read_text(errors="ignore")
    ys = sorted((d / "out").glob("*.Y")) if (d / "out").exists() else []
    if not ys or not ("returned flag            0" in log or "returned flag            1" in log):
        continue
    Zf, Tz, Y = nlr.read_flamelet(ys[-1], cfg["species"])
    members.append(dict(chi=float(m.group(2)), branch="upper" if m.group(1) == "up" else "middle", lam=fam.lam_of(Y),
                        Tmax=float(Tz.max()), file=str(ys[-1].resolve())))
fold = re.findall(r"fold: chi_q in \[([0-9.]+), ([0-9.]+)\]", (here / "build.log").read_text())
chi_fold = 0.5 * (float(fold[-1][0]) + float(fold[-1][1])) if fold else max(m["chi"] for m in members if m["branch"] == "upper")
json.dump(dict(chi_fold=chi_fold, zst=zst, Z=list(Zg), members=members), open("family.json", "w"), indent=1)
json.dump(cfg, open("family_cfg.json", "w"), indent=1)
print("members %d (upper %d, middle %d), chi_fold %.4f" % (len(members), sum(m["branch"] == "upper" for m in members),
                                                         sum(m["branch"] == "middle" for m in members), chi_fold))
