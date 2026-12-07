"""Solutions of a Z-refined hydrogen family chosen like those of the original family.  build.py of the refined family
kept each continuation step of the upper branch (1031 and 2407 solutions against 18 and 24 in the originals), so a
reference interpolated between all of them (monotone cubic in Lambda, a knot at the progress-variable value of each
solution) would have far more knots on the upper branch than the original reference.  This keeps, for each
upper-branch solution of the original family, the refined solution at the same chi (above 0.95 chi_fold: at the same
distance from the refined turning point), all middle-branch solutions, and, where the original family has a
middle-branch solution at the chi of the computations (Zst = 0.055: 426 1/s), the refined 1-D manifold solution at
that chi (members_at.py).  The full list stays in family_all.json.

  python3 zref_fam.py SYSTEM          (z055 | h2dil)
"""
from paths import RUNS
import sys, json, subprocess
from pathlib import Path

RUNS = Path(RUNS)
PAIRS = {"z055": ("nlr_h2z055", "nlr_h2z055_Z83", 426.0), "h2dil": ("nlr_h2dil", "nlr_h2dil_Z83", 500.0)}


def main(system):
    a, b, chi = PAIRS[system]
    fa = json.loads((RUNS / a / "family.json").read_text())
    pb, pall, pm = RUNS / b / "family.json", RUNS / b / "family_all.json", RUNS / b / "members_at.json"
    if not pall.exists():
        pall.write_text(pb.read_text())
    fb = json.loads(pall.read_text())
    # the 1-D manifold solutions at the chi of the computations, from the full family (members_at.py reads family.json)
    if not pm.exists() or not any(r["branch"] == "middle" and r["chi"] == chi for r in json.loads(pm.read_text())):
        pb.write_text(pall.read_text())
        r = subprocess.run([sys.executable, str(RUNS / "members_at.py"), str(RUNS / b), "%g" % chi], capture_output=True,
                           text=True)
        print(r.stdout.strip() or r.stderr[-2000:])
    at = json.loads(pm.read_text())
    upa = sorted(m["chi"] for m in fa["members"] if m["branch"] == "upper")
    upb = [m for m in fb["members"] if m["branch"] == "upper"]
    keep = []
    for c in upa:
        t = c if c < 0.95 * fa["chi_fold"] else fb["chi_fold"] - (fa["chi_fold"] - c)
        m = min(upb, key=lambda m: abs(m["chi"] - t))
        if m not in keep:
            keep.append(m)
    mid = [m for m in fb["members"] if m["branch"] == "middle"]
    if any(m["branch"] == "middle" and abs(m["chi"] - chi) < 1e-9 for m in fa["members"]):
        r = next(r for r in at if r["branch"] == "middle" and r["chi"] == chi)
        mid.append(dict(chi=chi, branch="middle", lam=r["lam"], Tmax=r["Tmax"], file=r["file"]))
    out = dict(fb)
    out["members"] = sorted(keep, key=lambda m: m["chi"]) + sorted(mid, key=lambda m: m["chi"])
    out["subsampled"] = "zref_fam.py: upper members at the chi of %s's, all middle members (family_all.json: all)" % a
    pb.write_text(json.dumps(out, indent=1))
    print("%s: upper %d of %d (chi %s), middle %d" % (b, len(keep), len(upb), " ".join("%g" % m["chi"] for m in keep),
                                                       len(mid)))


if __name__ == "__main__":
    main(sys.argv[1])
