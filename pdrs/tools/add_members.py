"""Add steady 1-D manifold solutions at given chi on the upper and middle branches to a family
(Newton from the bracketing solutions), so that the 2-D reference passes through them."""
import sys, json
from pathlib import Path
import numpy as np
import nlr, nlr_start as NS

fam_dir, chis = sys.argv[1], [float(x) for x in sys.argv[2].split(",")]
cfg = json.loads((Path(fam_dir) / "family_cfg.json").read_text())
fam, info = NS.load_family(fam_dir, cfg["mech"], [tuple(x) for x in cfg["fuel"]], cfg["fuel_species"], cfg["species"])
fam.root = Path(fam_dir) / "family_extra"
fam.root.mkdir(exist_ok=True)
new = []
for chi in chis:
    for br in ["upper", "middle"]:
        ms = sorted([m for m in fam.members if m["branch"] == br], key=lambda m: m["chi"])
        if any(abs(m["chi"] - chi) < 1e-9 for m in ms):
            print("%s chi=%g already a member" % (br, chi)); continue
        lo = [m for m in ms if m["chi"] < chi]
        hi = [m for m in ms if m["chi"] > chi]
        if not lo or not hi:
            print("%s chi=%g not bracketed" % (br, chi)); continue
        a, b = lo[-1], hi[0]
        w = (chi - a["chi"]) / (b["chi"] - a["chi"])
        Tg = (1 - w) * a["T"] + w * b["T"]
        Yg = {s: (1 - w) * a["Y"][s] + w * b["Y"][s] for s in fam.species}
        g = nlr.guess_file(fam.root / ("guess_%s_%g.prof" % (br, chi)), fam, Tg, Yg, chi)
        m = fam.solve("%s_%g" % (br, chi), chi, g, attempts=1, strategy=0, maxit=20)
        if m is None:
            m = fam.solve("%s_%g" % (br, chi), chi, g, attempts=1, strategy=1, maxit=30)
        if m is None or not (min(a["lam"], b["lam"]) - 0.01 < m["lam"] < max(a["lam"], b["lam"]) + 0.01):
            print("%s chi=%g FAILED (%s)" % (br, chi, None if m is None else m["lam"])); continue
        print("%s chi=%g lam=%.5f Tmax=%.1f (bracket %.5f, %.5f)" % (br, chi, m["lam"], m["Tmax"], a["lam"], b["lam"]), flush=True)
        new.append(dict(chi=chi, file=m["file"], lam=m["lam"], Tmax=m["Tmax"], branch=br))
info["members"] += new
(Path(fam_dir) / "family.json").write_text(json.dumps(info, indent=1))
print("added", len(new))
