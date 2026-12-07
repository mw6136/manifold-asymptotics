"""P4: maniL (1-D in Lambda, linear reference) at Z = Zst for the diluted hydrogen,
sweeping chi_LL^ref; record the mdot_L(Lambda) profile, its peak location and value."""
from paths import MECHS
import sys, json, os, subprocess, time
from pathlib import Path
import numpy as np
import pdrs_driver as D

zst = 0.2328821 / (0.5 * 31.998 / 2.016 * 0.03 + 0.2328821)
res = []
start = None
for chi in [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6]:
    d = Path("chi_%g" % chi); d.mkdir(exist_ok=True)
    L = ["Mechanism file : %s/ucsd_h2.mech" % D.MECHS, "Thermodata file : %s/ucsd_h2.chthermo" % D.MECHS,
         "Transdata file : %s/ucsd_h2.chtrans" % D.MECHS, "Manifold type : Lambda", "Reference species : H2O",
         "Reference species weights : 1.0", "Pressure : 101325", "Oxidizer temperature : 300",
         "Oxidizer composition : O2 0.2328821", "      N2 0.7671179", "Fuel temperature : 300",
         "Fuel composition : H2 0.03", "      N2 0.97", "Fuel species : H2", "Mixture fraction : %.10g" % zst,
         "Scalar dissipation rate : %g" % chi, "Number of grid points : 199", "Use steady : .true.",
         "Relative tolerance : 1e-6", "Absolute tolerance : 1e-12", "Output directory : out", "Verbose mode : .true.",
         "Maximum steady attempts : 6"]
    if start:
        L += ["Start profile : %s" % start, "Enforce new boundary conditions : .false."]
    (d / "in.input").write_text("\n".join(L) + "\n")
    code, dt = D.run("in.input", d, timeout=3600, threads=1)
    f = D.newest(d / "out")
    if f is None:
        print("chi=%g failed (%s)" % (chi, code), flush=True); continue
    Y = D.read_Y(f)
    keys = list(Y.keys())
    md = [k for k in keys if k.lower().startswith("mdotl")]
    Lam = Y["L"] if "L" in Y else Y[keys[0]]
    m = Y[md[0]] if md else None
    k = int(np.argmax(m[1:-1])) + 1
    res.append(dict(chi=chi, L_peak=float(Lam[k]), mdot_peak=float(m[k]), Tmax=float(Y["T[K]"].max()), file=str(f.resolve()),
                    seconds=dt))
    print("chi_LL=%-8g peak mdotL/rho = %.4g 1/s at Lambda = %.3f  (%.0f s)" % (chi, m[k], Lam[k], dt), flush=True)
    start = str(f.resolve())
json.dump(res, open("p4.json", "w"), indent=1)
