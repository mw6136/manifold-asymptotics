"""Where the methane burning branch ends, column by column: for the copy's scans on 25 x 61 (R = 0, 0.1), 25 x 123
(R = 0, 0.03) and 51 x 61 points (R = 0, 0.1), the chi_ZZ at which the burning margin of each Z column near Zst
(the largest mdot_L/rho in Lambda = 0.70-0.95) crosses zero, against the one-dimensional limit of the same Z grid,
beside the end of the window at Zst (interpolated in Z between the two columns around it) and the columns still
burning at the largest chi_ZZ solved.

  python3 fold_columns.py OUT_JSON
"""
from paths import RUNS
import sys, json
from pathlib import Path
import fold_grid as FG

RUNS = Path(RUNS)
CASES = [("25 x 61", "zl_grid/ch4/R0_L61", 0.0), ("25 x 61", "zl_grid/ch4/L61", 0.1),
         ("25 x 123", "zl_grid/ch4/L123", 0.0), ("25 x 123", "zl_grid/ch4/L123", 0.03),
         ("51 x 61", "zl_grid/ch4/Z51_L61", 0.0), ("51 x 61", "zl_grid/ch4/Z51_L61", 0.1)]


def main(out):
    chiE25 = FG.copy_scurve()[0]
    chiE51 = json.loads((RUNS / "zl_grid/ch4/Z51_L61/flamelet1d.json").read_text())["chi_E"]
    res = {}
    for grid, sub, R in CASES:
        gd = RUNS / sub
        sd = gd / "fold" / ("R%g" % R)
        if not (sd / "scan.json").exists():
            continue
        ce = chiE51 if grid.startswith("51") else chiE25
        rows = []
        base = gd / ("fold_R%g" % R) / "base"
        if (base / "summary.json").exists():
            b = json.loads((base / "summary.json").read_text())
            rows.append(dict(chi=b["chizz"], columns=FG.column_margins(base, 0.040, 0.070)))
        for r in json.loads((sd / "scan.json").read_text()):
            cd = gd / ("fold_R%g" % R) / ("x%.4f" % r["x"])
            if r["ok"] and (cd / "summary.json").exists():
                rows.append(dict(chi=r["chi"], mstar=r.get("mstar"), columns=FG.column_margins(cd, 0.040, 0.070)))
        ends = FG.column_ends(rows)
        fin = json.loads((sd / "result.json").read_text()) if (sd / "result.json").exists() else None
        last = max(rows, key=lambda r: r["chi"])
        e = dict(grid=grid, R=R, chi_E=ce, zst_window_end=(fin["chi_ext"] / ce) if fin else None,
                 column_ends={z: v / ce for z, v in sorted(ends.items())},
                 largest_chi_solved=last["chi"] / ce,
                 burning_at_largest={z: m for z, m in sorted(last["columns"].items()) if m > 0})
        res["%s, R = %g" % (grid, R)] = e
        print("%-8s R=%-5g window at Zst ends at %s | columns end at %s | still burning at %.4f: %s" % (
            grid, R, ("%.4f" % e["zst_window_end"]) if e["zst_window_end"] else "-",
            {z: round(v, 4) for z, v in e["column_ends"].items()}, e["largest_chi_solved"],
            {z: round(m) for z, m in e["burning_at_largest"].items()}))
    Path(out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
