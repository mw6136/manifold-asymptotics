"""CSV versions of the main result tables (written next to the JSON files in the output folder).

  python3 tables_csv.py OUT_DIR TAG [TAG ...]      (TAG: z055, h2dil, z055_eps02, ...)
"""
import sys, json, csv
from pathlib import Path


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def main(out, tags):
    out = Path(out)
    if (out / "p4_maniL.json").exists():
        p4 = json.loads((out / "p4_maniL.json").read_text())
        write(out / "p4_maniL.csv", ["chi_LL", "Lambda_peak", "mdot_L_over_rho_peak"],
              [[r["chi"], r["L_peak"], r["mdot_peak"]] for r in p4[0]] + [["linear_limit", p4[1]["L_peak"], p4[1]["peak"]]])
    if (out / "lr_sweep_chi1000.json").exists():
        lr = json.loads((out / "lr_sweep_chi1000.json").read_text())
        write(out / "lr_sweep_chi1000.csv", list(lr[0].keys()), [list(r.values()) for r in lr])
    for tag in tags:
        p = out / ("align_%s.json" % tag)
        if p.exists():
            al = json.loads(p.read_text())
            keys = ["label", "R", "shift_lower", "shift_upper", "dT_max_K", "dT_rel_max", "dOH_rel_max", "dH_rel_max"]
            write(out / ("align_%s.csv" % tag), keys, [[r[k] for k in keys] for r in al])
        p = out / ("shear_%s.json" % tag)
        if p.exists():
            sh = json.loads(p.read_text())
            keys = ["R", "case", "side", "scalar", "shear", "pred", "shift", "misfit_before", "misfit_after"]
            write(out / ("shear_%s.csv" % tag), keys, [[r[k] for k in keys] for r in sh])
        p = out / ("budget_%s.json" % tag)
        if p.exists():
            rows = []
            for r in json.loads(p.read_text()):
                for e in ("lower", "upper"):
                    q = r.get(e) or {}
                    rows.append([r["case"], e, q.get("d_zst_meas"), q.get("d_zst_direct")])
            write(out / ("p5_shift_%s.csv" % tag), ["case", "edge", "shift_at_Zst_measured", "shift_at_Zst_direct_cross_term"], rows)
    for name in ("p1_window", "fold_scan"):
        p = out / (name + ".json")
        if not p.exists():
            continue
        d = json.loads(p.read_text())
        rows, rrows = [], []
        for tag, v in d.items():
            if isinstance(v, list):          # fold_scan: scans in R at fixed chi_ZZ
                for q in v:
                    rrows.append([tag.replace("_Rscan", ""), q["chi"], q["R_ext"], q["R_lo"], q["R_hi"]])
                continue
            if name == "p1_window":
                for k, R in enumerate(v["R"]):
                    rows.append([tag, R, v["lower"][k], v["upper"][k], v["label_lower"], v["label_upper"],
                                 v["d_lower_past_label"][k]])
            else:
                for k, R in enumerate(v["R"]):
                    rows.append([tag, R, v["chi_ext_over_chiq"][k], v["lo"][k], v["hi"][k]])
        header = ["system", "R", "lower_edge_at_Zst", "upper_edge_at_Zst", "label_middle_flamelet", "label_upper_flamelet",
                  "lower_edge_past_label"] if name == "p1_window" else \
            ["system", "R", "chi_ext_over_chi_q", "bracket_lo", "bracket_hi"]
        if rrows:
            write(out / (name + "_R.csv"), ["system", "chi_ZZ", "R_ext", "bracket_lo", "bracket_hi"], rrows)
        write(out / (name + ".csv"), header, rows)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out", sys.argv[2:] or ["z055", "h2dil"])
