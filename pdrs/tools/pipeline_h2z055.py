"""After the Zst = 0.055 family of 1-D manifold solutions is built: write the nonlinear-reference
start profile and run the chi_LL sweep and the alignment cases (P1, P2, P5c)."""
from paths import RUNS
import sys, json, time, subprocess
from pathlib import Path

R = Path(RUNS)
HERE = Path(__file__).resolve().parent      # nlr_start.py and chain.py sit next to this script

fam_dir = R / "nlr_h2z055"
while not (fam_dir / "family.json").exists():
    time.sleep(20)
info = json.loads((fam_dir / "family.json").read_text())
chiq = info["chi_fold"]
up = sorted([m for m in info["members"] if m["branch"] == "upper"], key=lambda m: m["chi"])
lam_fold = max(m["lam"] for m in up if m["chi"] >= 0.9999 * chiq) if any(m["chi"] >= 0.9999 * chiq for m in up) else up[-1]["lam"]
chizz = float("%.3g" % (0.83 * chiq))
print("chi_q = %g, lambda_fold = %.4f, chi_ZZ^st = %g" % (chiq, lam_fold, chizz), flush=True)

start = fam_dir / "start_nlr_cl_warm.prof"     # previous solution with the updated reference (see notes)
if not start.exists():
    start = fam_dir / "start_nlr_cl.prof"
    spec = "cluster:91:%.3f:0.004:0.03:0.15" % (lam_fold - 0.02)
    subprocess.run([sys.executable, str(HERE / "nlr_start.py"), str(fam_dir), str(start), spec, "0.02"], check=True)

root = R / "zl_nlr_z055"
root.mkdir(exist_ok=True)
d = dict(transient=False, enforce=False, reset_ref=False, attempts=3, rtol=1e-4, atol=1e-9, timeout=4 * 3600, maxit=30,
         fuel=[["H2", 0.5], ["N2", 0.5]])
c = [dict(name="ll_R0.001", chizz=chizz, chill=0.001 * chizz, enforce=True, transient=False, attempts=8, ttrans=7e-4)]
for Rr in [0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]:
    c.append(dict(name="ll_R%g" % Rr, chizz=chizz, chill=Rr * chizz))
for Rr in [1.0, 10.0]:
    base = "ll_R%g" % Rr
    for nm, cross, model in [("const_p05", 0.5, "constant"), ("const_m05", -0.5, "constant"),
                             ("tanh_p1", 1.0, "tanh"), ("tanh_m1", -1.0, "tanh")]:
        c.append({"name": "R%g_%s" % (Rr, nm), "chizz": chizz, "chill": Rr * chizz, "cross": cross, "model": model,
                  "from": base})
cfg = dict(start=str(start), root=str(root / ("chi%g" % chizz)), defaults=d, cases=c)
(root / "chain.json").write_text(json.dumps(cfg, indent=1))
subprocess.run([sys.executable, str(HERE / "chain.py"), str(root / "chain.json")], check=False)
print("done", flush=True)
