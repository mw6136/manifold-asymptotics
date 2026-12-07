"""Steady 1-D manifold solutions of a family at the chi_ZZ^st of the two-dimensional computations (PDRs maniZ, the Z
grid of the family), so that the progress-variable value lambda_m of the middle branch is not interpolated between
solutions at other chi (members_chizz.py did this for methane).  Middle branch: Newton from the chi-interpolation of
the two middle-branch solutions around chi; upper branch: from the nearest upper-branch solution (skipped when the
family has a solution at chi).

  python3 members_at.py FAM_DIR CHI [--ref SPECIES:w,...]      ->  FAM_DIR/members_at.json (appended)
"""
from paths import RUNS
import sys, json
from pathlib import Path
import numpy as np
import nlr


def local(p):
    i = p.find("/runs/")
    return Path(RUNS) / p[i + 6:] if i >= 0 else Path(p)


def main():
    fam_dir, chi = Path(sys.argv[1]).resolve(), float(sys.argv[2])
    ref = None
    if "--ref" in sys.argv:
        ref = {kv.split(":")[0]: float(kv.split(":")[1]) for kv in sys.argv[sys.argv.index("--ref") + 1].split(",")}
    cfg = json.loads((fam_dir / "family_cfg.json").read_text())
    fj = json.loads((fam_dir / "family.json").read_text())
    species = cfg["species"]
    fam = nlr.Family(fam_dir / "family", cfg["mech"], [tuple(f) for f in cfg["fuel"]], cfg["fuel_species"],
                     np.array(fj["Z"]), species, fj["zst"], ref=ref)
    out_p = fam_dir / "members_at.json"
    out = json.loads(out_p.read_text()) if out_p.exists() else []
    have = {(r["branch"], r["chi"]) for r in out} | {(m["branch"], m["chi"]) for m in fj["members"]}
    for branch in ("middle", "upper"):
        if (branch, chi) in have:
            print("%s at %g: already a member" % (branch, chi))
            continue
        mem = sorted([m for m in fj["members"] if m["branch"] == branch], key=lambda m: m["chi"])
        if branch == "middle":
            a = max((m for m in mem if m["chi"] < chi), key=lambda m: m["chi"])
            b = min((m for m in mem if m["chi"] > chi), key=lambda m: m["chi"])
            Za, Ta, Ya = nlr.read_flamelet(local(a["file"]), species)
            Zb, Tb, Yb = nlr.read_flamelet(local(b["file"]), species)
            w = (chi - a["chi"]) / (b["chi"] - a["chi"])
            g = nlr.guess_file(fam.root / ("mid_guess_at%g.prof" % chi), fam, (1 - w) * Ta + w * Tb,
                               {s: np.clip((1 - w) * Ya[s] + w * Yb[s], 0.0, None) for s in species}, chi)
            lims = (fam.lam_of(Ya), fam.lam_of(Yb))
        else:
            a = min(mem, key=lambda m: abs(m["chi"] - chi))
            g = local(a["file"])
            lims = None
        m = fam.solve("%s_at%g" % ("mid" if branch == "middle" else "up", chi), chi, g, attempts=1, strategy=0, maxit=20)
        if m is None:
            m = fam.solve("%s_at%g" % ("mid" if branch == "middle" else "up", chi), chi, g, attempts=1, strategy=1,
                          maxit=30)
        assert m is not None, "%s branch at chi = %g did not converge" % (branch, chi)
        if lims:
            assert min(lims) < m["lam"] < max(lims), "not on the middle branch: %.5f outside %s" % (m["lam"], lims)
        r = dict(branch=branch, chi=chi, lam=m["lam"], Tmax=m["Tmax"], file=m["file"], ref=fam.ref)
        if lims:
            r["lam_linear_interp"] = float(np.interp(chi, [a["chi"], b["chi"]], [fam.lam_of(Ya), fam.lam_of(Yb)]))
        out.append(r)
        print("%-6s chi = %g  label %.6f  Tmax %.1f K%s" % (branch, chi, m["lam"], m["Tmax"],
              ("  (linear interpolation between members: %.6f)" % r["lam_linear_interp"]) if lims else ""))
    out_p.write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
