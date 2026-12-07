"""Markdown tables of section 3a / 7b / 12 from the grid study (grid_study.py OUT_STEM -> OUT_STEM.json): the
displacement of the lower edge of the window at Zst from its R = 0 position on each grid, the grid-converged value,
the local log-slopes, the extent past lambda_m, and the share of the explicit term chi_LL/2 c_LL/c_L.

  python3 p1_tables.py GRID_CONVERGENCE.json OUT.json
"""
from paths import OUT
import sys, json, math
from pathlib import Path


def e2(x):
    m, e = ("%.2e" % x).split("e")
    return "%se%d" % (m, int(e))


def best(entry):
    """(value, uncertainty, converged?) of a Richardson record"""
    if entry.get("e_inf") is not None and (entry.get("p") or 0) > 0.5:
        return entry["e_inf"], entry["gci"], True
    if entry.get("e_inf") is not None:          # monotone, but too low an order to extrapolate: the finest value
        return entry["e_best"], entry.get("unc"), False
    if entry.get("e_best") is not None:
        return entry["e_best"], entry.get("unc"), False
    return None, None, False


def series_rows(s, Rs, key="disp"):
    grids = [str(g) for g in s["grids"]]
    out = []
    for R in Rs:
        r = s["rows"].get(R)
        if not r:
            continue
        vals = [(r["grids"].get(g) or {}).get(key) for g in grids]
        expl = [(r["grids"].get(g) or {}).get("disp_explicit") for g in grids]
        merged = any((r["grids"].get(g) or {}).get("merged") for g in grids)
        rec = r.get(key) or {}
        v, u, conv = best(rec)
        # not monotone over the three grids, or only two grids: the finest value, with the change between the two
        # finest grids as its uncertainty when that is within 3% (labeled "two finest grids")
        two = [x for x in vals if x is not None][-2:]
        note = None
        if not conv and len(two) == 2 and abs(two[1] - two[0]) <= 0.03 * abs(two[1]):
            v, u, conv = two[1], abs(two[1] - two[0]), True
            note = "two finest grids" if all(x is not None for x in vals) else "two grids"
        ext = [(r["grids"].get(g) or {}).get("extent") for g in grids]
        low = [(r["grids"].get(g) or {}).get("lower") for g in grids]
        out.append(dict(R=R, vals=vals, explicit=expl, best=v, unc=u, converged=conv, status=rec.get("status"),
                        p=rec.get("p"), merged=merged, extent=ext, lower=low, note=note))
    # local log-slopes between neighboring R of the best values, with the range from the uncertainties
    for a, b in zip(out[:-1], out[1:]):
        if a["best"] and b["best"] and a["best"] > 0 and b["best"] > 0 and not b["merged"]:
            lr = math.log(float(b["R"]) / float(a["R"]))
            sl = math.log(b["best"] / a["best"]) / lr
            ua, ub = a["unc"] or 0.0, b["unc"] or 0.0
            lo = math.log(max(b["best"] - ub, 1e-30) / (a["best"] + ua)) / lr
            hi = math.log((b["best"] + ub) / max(a["best"] - ua, 1e-30)) / lr
            b["slope"] = (sl, lo, hi)
    return out


def table(s, rows, label_name):
    grids = [str(g) for g in s["grids"]]
    head = ("| R | displacement Lambda_m(0) - Lambda_m(R): %s points | grid-converged | local log-slope | "
            "%s - Lambda_m (%s points) |" % (" \\| ".join(grids), label_name, grids[-1]))
    lines = [head, "|---|---|---|---|---|"]
    for r in rows:
        if r["merged"]:
            lines.append("| %s | (merged with a second band) | - | - | %s |" % (r["R"], e2(r["extent"][-1])))
            continue
        cells = " \\| ".join("-" if v is None else e2(v) for v in r["vals"])
        if r["best"] is None:
            b = "-"
        elif r["converged"]:
            b = "%s +- %s" % (e2(r["best"]), e2(r["unc"])) + (" (%s)" % r["note"] if r.get("note") else "")
        else:
            b = "%s +- %s (not converged)" % (e2(r["best"]), e2(r["unc"])) if r["unc"] is not None else e2(r["best"])
        sl = r.get("slope")
        sls = "-" if not sl else ("%.2f (%.2f-%.2f)" % sl if abs(sl[2] - sl[1]) > 0.02 else "%.2f" % sl[0])
        ext = r["extent"][-1]
        lines.append("| %s | %s | %s | %s | %s |" % (r["R"], cells, b, sls, "-" if ext is None else e2(ext)))
    return "\n".join(lines)


def main(src, out):
    gs = json.loads(Path(src).read_text())
    res = {}
    spec = {"z055": (["0.01", "0.03", "0.1", "0.3", "1", "3", "10"], "lambda_m"),
            "h2dil": (["0.01", "0.03", "0.1", "0.3", "1", "3"], "lambda_m"),
            "ch4": (["0.01", "0.03", "0.1", "0.3", "1", "3", "10", "30"], "lambda_m")}
    for key, (Rs, lab) in spec.items():
        if key not in gs:
            continue
        s = gs[key]
        rows = series_rows(s, Rs)
        res[key] = dict(rows=rows, md=table(s, rows, lab))
        # the part that is not the explicit term (the response of the species and T: "chemistry")
        ch = []
        for r in rows:
            v = [None if (d is None or x is None) else d - x for d, x in zip(r["vals"], r["explicit"])]
            ch.append(dict(R=r["R"], chem=v, explicit_share=[None if (d is None or x is None or d == 0) else x / d
                                                               for d, x in zip(r["vals"], r["explicit"])]))
        res[key]["chem"] = ch
        print("==", key)
        print(res[key]["md"])
        for c in ch:
            print("  R %-5s chemistry %s  explicit share %s" % (c["R"], " ".join("-" if v is None else e2(v) for v in c["chem"]),
                                                              " ".join("-" if v is None else "%+.0f%%" % (100 * v) for v in c["explicit_share"])))
    for key in ("ch4_z51", "z055_z83", "h2dil_z83"):
        if key not in gs:
            continue
        s = gs[key]
        rows = []
        for R, r in sorted(s["rows"].items(), key=lambda kv: float(kv[0])):
            e = r["grids"].get(str(s["grids"][0])) or {}
            if e.get("disp") is None:
                continue
            rows.append(dict(R=R, disp=e["disp"], explicit=e.get("disp_explicit"), extent=e.get("extent"),
                             lower=e.get("lower"), upper=e.get("upper")))
        res[key] = dict(rows=rows, label_lower=s["label_lower"])
        print("==", key, " ".join("R %s %s (chem %s)" % (r["R"], e2(r["disp"]), e2(r["disp"] - (r["explicit"] or 0)))
                                  for r in rows))
    Path(out).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
