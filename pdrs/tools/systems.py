"""The hydrogen and methane systems, the two nonlinear-reference variants, and where their computations live.

reference variants
  floor   : slope floor 0.02, rescaled locally from the first floor-active Lambda-interval up to Lambda = 1
            (floor_start.py, nlr.reference_states(local=True)); below that the reference is the family of
            1-D manifold solutions itself: no cusp at Zst, no column-to-column steps  -- the reported computations
  floorv1 : the same floor with whole columns rescaled: no cusp at Zst, but small steps in Y_ref across Z
            where the floor switches on (rich side, Z ~ 0.1 for Zst = 0.055)  -- intermediate computations
  eps02   : 2% blend with Lambda*Y_eq (nlr.reference_states eps=0.02), kink of Y_eq at Zst -- previous computations,
            Zst = 0.055 only
"""
from paths import RUNS
from pathlib import Path

RUNS = Path(RUNS)

SYSTEMS = {
    "z055": dict(title=r"H$_2$/N$_2$ 50/50 by mass, $Z_{\mathrm{st}}=0.055$", zst=0.055436, gamma=0.889,
                 fuel=[["H2", 0.5], ["N2", 0.5]], chizz=426.0, chi_q=513.483, lam_fold=0.5658,
                 lam_1d=(0.437508, 0.679745), guess=(0.44, 0.68), guess_eps02=(0.48, 0.655), zwin=(0.0, 0.25),
                 Lwin=(0.3, 0.85),
                 sides=dict(lean=(-0.04, 0.0), rich=(0.0, 0.06)), fam="nlr_h2z055",
                 chi_steps=[470.0, 500.0, 0.99, 1.0, 1.01, 1.03, 1.1]),
    # lam_1d: progress-variable values of the steady 1-D manifold solutions at the chi_ZZ of the computations (z055:
# solutions of the family at 426 1/s; h2dil: the upper-branch solution of the family at 500 1/s and the middle-branch
# solution at 500 1/s of members_at.json, 0.509098, where the linear interpolation between the solutions at 383 and
# 576 1/s gave 0.509160)
# chi_ZZ = 500 1/s (0.42 chi_q): the two-dimensional burning branch of this system ends at 0.75 chi_q for
    # R = 1 and at 0.79-0.81 chi_q for R = 0.1-0.3 (fold_scan.py), so the computations are made at 500 1/s, where
    # R = 1 and 3 still burn (R = 10 does not)
    "h2dil": dict(title=r"H$_2$/N$_2$ 3/97 by mass, $Z_{\mathrm{st}}=0.49$", zst=0.494481, gamma=0.011,
                  fuel=[["H2", 0.03], ["N2", 0.97]], chizz=500.0, chi_q=1201.07, lam_fold=0.6582,
                  lam_1d=(0.509098, 0.817071), guess=(0.49, 0.80), zwin=(0.15, 0.85), Lwin=(0.35, 0.95),
                  sides=dict(lean=(-0.15, 0.0), rich=(0.0, 0.15)), fam="nlr_h2dil",
                  chi_steps=[1100.0, 1170.0, 0.99, 1.0, 1.01, 1.03, 1.1]),
    # GRI-Mech 3.0 without its nitrogen chemistry (gri30n, 36 species) on a 25 x 25 grid; reference variable
    # Y_CO2 + Y_CO + Y_H2O + Y_H2 (H2O alone exceeds its equilibrium value on the rich side of the methane 1-D
    # manifold solutions).  The progress-variable values are those of this reference (nlr_ch4n/labels_ref.json); those
    # of the family itself (family.json) are with H2O.  lam_fold: the progress-variable value of the last upper-branch
    # solution before the turning point, as for hydrogen (0.8668 with H2O).  lam_1d: the progress-variable values of
    # the steady 1-D manifold solutions at chi_ZZ = 22.1 (nlr_ch4n/members_chizz.json; 0.82137 and 0.88952 with H2O);
    # interpolating between the solutions of the family instead is uncertain by ~1e-3 on the middle branch.  ch4
    # holds all cases on 25 x 25 (the alignment computations and their a = 0 bases); ch4f the
    # a = 0 cases on 25 x 61, with Lambda refined 2-6 times around the window.
    "ch4": dict(title=r"CH$_4$/air, $Z_{\mathrm{st}}=0.055$", zst=0.0551603, gamma=0.890, mech="gri30n",
                ref={"CO2": 1.0, "CO": 1.0, "H2O": 1.0, "H2": 1.0},
                fuel=[["CH4", 1.0]], chizz=22.1, chi_q=26.6836, lam_fold=0.8415, lam_1d=(0.7825464, 0.8782437),
                guess=(0.78, 0.88), zwin=(0.0, 0.25), Lwin=(0.55, 1.0),
                sides=dict(lean=(-0.04, 0.0), rich=(0.0, 0.06)), fam="nlr_ch4n", chi_steps=[]),
}
# windows for the fits of the species inclination (shear.py) and the half-width of the slope fits at Zst
# (align_table.py)
SYSTEMS["z055"].update(shear_sides=dict(lean=(-0.035, -0.004), rich=(0.004, 0.05)), shear_L=(0.40, 0.75), hw=0.03)
SYSTEMS["h2dil"].update(shear_sides=dict(lean=(-0.12, -0.01), rich=(0.01, 0.12)), shear_L=(0.50, 0.82), hw=0.10)
SYSTEMS["ch4"].update(shear_sides=dict(lean=(-0.035, -0.004), rich=(0.004, 0.05)), shear_L=(0.76, 0.92), hw=0.03)
SYSTEMS["ch4"]["grid"] = "25 x 25"
SYSTEMS["z055"]["short"] = r"H$_2$/N$_2$ 50/50, $Z_{\mathrm{st}}=0.055$"
SYSTEMS["h2dil"]["short"] = r"H$_2$/N$_2$ 3/97, $Z_{\mathrm{st}}=0.49$"
SYSTEMS["ch4"]["short"] = r"CH$_4$/air, $Z_{\mathrm{st}}=0.055$"
SYSTEMS["ch4f"] = dict(SYSTEMS["ch4"], grid="25 x 61")
# ch4c: the methane computations of python (zlres.py) on the finer grids (runs/zl_grid/ch4/L<N>, ref "g<N>"), with
# the progress-variable values of the 1-D manifold solutions of the copy at 22.1 1/s (flamelet1d.py: 0.782513,
# 0.878259; chi_E = 26.692 1/s)
SYSTEMS["ch4c"] = dict(SYSTEMS["ch4"], grid="25 x 123 (\\texttt{Python})", lam_1d=(0.7825126, 0.8782594), chi_q_copy=26.6916,
                       chi_q=26.6916,     # the copy's own chi_E on 25 Z points (flamelet1d.py)
                       short=r"CH$_4$/air, $Z_{\mathrm{st}}=0.055$")
GRIDSYS = {"ch4c": "ch4"}            # directory of a system under runs/zl_grid
# R of the alignment computations: the diluted hydrogen has no burning branch at R = 10 at chi_ZZ = 500 1/s
SYSTEMS["h2dil"]["align_R"] = ["1", "3"]
for _k, _s in SYSTEMS.items():
    _s.setdefault("align_R", ["1", "10"])
    _s.setdefault("mech", "ucsd_h2")
    _s.setdefault("ref", {"H2O": 1.0})


def ref_field(f, system):
    """The reference variable c = sum_j w_j Y_j of a solution (H2O for hydrogen)."""
    return sum(w * f["Y"][s] for s, w in SYSTEMS[system]["ref"].items())
REFS = {"floor": RUNS / "zl_nlr_floorL", "floorv1": RUNS / "zl_nlr_floor", "eps02": RUNS / "zl_nlr_z055_eps02"}


def labels(system, chi):
    """Progress-variable values (lambda_m, lambda_u) of the steady middle- and upper-branch 1-D manifold solutions of the
    family of the system at chi_ZZ^st = chi (linear interpolation between the solutions; None past the turning point)."""
    import json
    import numpy as np
    d = json.loads((RUNS / SYSTEMS[system]["fam"] / "family.json").read_text())
    if chi > d["chi_fold"]:
        return None
    lab = member_labels(system)
    br = lambda b: sorted((m["chi"], lab[(m["branch"], m["chi"])]) for m in d["members"] + extra_members(system)
                          if (m["branch"] == "upper") == (b == "upper"))
    up, mid = br("upper"), br("middle")
    return (float(np.interp(chi, [c for c, _ in mid], [l for _, l in mid])),
            float(np.interp(chi, [c for c, _ in up], [l for _, l in up])))


def extra_members(system):
    """Steady 1-D manifold solutions computed after the family at the chi_ZZ of the computations (members_chizz.json,
    methane; members_at.json, members_at.py), as solutions of the family: [{branch, chi, lam (reference of the system),
    file}]."""
    import json
    out = []
    p = RUNS / SYSTEMS[system]["fam"] / "members_chizz.json"
    if p.exists():
        out += [dict(branch=r["branch"], chi=r["chi"], lam=r["lam_ref4"], file=r["file"]) for r in json.loads(p.read_text())]
    p = RUNS / SYSTEMS[system]["fam"] / "members_at.json"
    if p.exists():
        out += [dict(branch=r["branch"], chi=r["chi"], lam=r["lam"], file=r["file"]) for r in json.loads(p.read_text())]
    return out


def member_labels(system):
    """{(branch, chi): lambda} of the steady 1-D manifold solutions of the family in the reference variable of the
    system: the values of the family itself (H2O) unless the reference is another (labels_ref.json, written with
    lam_of of nlr for that reference), and those of extra_members."""
    import json
    fam = RUNS / SYSTEMS[system]["fam"]
    if SYSTEMS[system]["ref"] != {"H2O": 1.0}:
        out = {(r["branch"], r["chi"]): r["lam_ref4"] for r in json.loads((fam / "labels_ref.json").read_text())}
    else:
        out = {(m["branch"], m["chi"]): m["lam"] for m in json.loads((fam / "family.json").read_text())["members"]}
    out.update({(m["branch"], m["chi"]): m["lam"] for m in extra_members(system)})
    return out


def chi_steps(system):
    """Absolute chi_ZZ^st of the continuation steps (entries <= 2 are multiples of chi_q)."""
    s = SYSTEMS[system]
    return [c * s["chi_q"] if c <= 2.0 else c for c in s["chi_steps"]]


# the finer-grid computations of this version (gridfam.py, h2_grid.py, ch4_grid.py): ref "g<N>" is the floor reference on
# the N-point Lambda grid of the nested family, in runs/zl_grid/<system>/L<N>/ (methane: python)
GRIDREFS = {"g91": "L91", "g183": "L183", "g367": "L367", "g61": "L61", "g123": "L123", "g247": "L247"}


def case(system, ref, name):
    """Run directory of case `name` ('ll_R1', 'R1_const_p05', ...) at the system's chi_ZZ."""
    if ref in GRIDREFS:
        return RUNS / "zl_grid" / GRIDSYS.get(system, system) / GRIDREFS[ref] / name
    if ref == "eps02":
        assert system == "z055", "the eps02 reference was run for Zst = 0.055 only"
        return REFS["eps02"] / ("chi426" if name.startswith("ll_") else "align") / name
    return REFS[ref] / system / name


def fold_root(system, ref):
    if ref in GRIDREFS:
        return RUNS / "zl_grid" / GRIDSYS.get(system, system) / GRIDREFS[ref] / "fold"
    return REFS["eps02"] / "fold" if ref == "eps02" else REFS[ref] / system / "fold"


def tag(system, ref):
    """File-name tag of a system/reference pair: z055, h2dil (floor) or z055_eps02."""
    return system if ref == "floor" else "%s_%s" % (system, ref)


def guess(system, ref):
    """Seed values for the lower/upper burning-window edges at Zst."""
    s = SYSTEMS[system]
    return s.get("guess_" + ref, s["guess"])
