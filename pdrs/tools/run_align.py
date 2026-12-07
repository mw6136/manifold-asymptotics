"""Alignment cases, each continued from its a = 0 base solution (same reference)."""
import sys, json
from pathlib import Path
import zl_tools as T
cfg = json.loads(Path(sys.argv[1]).read_text()); root = Path(sys.argv[2]); root.mkdir(parents=True, exist_ok=True)
for c in cfg["cases"]:
    c = dict(c); name = c.pop("name"); start = c.pop("start_file")
    if (root / name / "summary.json").exists() and json.loads((root / name / "summary.json").read_text()).get("kinsol_ok"):
        continue
    kw = dict(cfg["defaults"]); kw.update(c)
    kw["fuel"] = [tuple(x) for x in kw["fuel"]]
    s = T.run_case(root / name, start, **kw)
    print("%s: code=%s kinsol_ok=%s %.0fs" % (name, s["code"], s["kinsol_ok"], s["seconds"]), flush=True)
