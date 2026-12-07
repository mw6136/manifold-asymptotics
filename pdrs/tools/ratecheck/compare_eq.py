import subprocess, sys, time
import numpy as np
import cantera as ct
yaml, base, fuel = sys.argv[1], sys.argv[2], sys.argv[3]
fuelcomp = sys.argv[4] if len(sys.argv) > 4 else fuel + ":1"
gas = ct.Solution(yaml)
cases = []
for P in (ct.one_atm, 5 * ct.one_atm):
    for Z in np.concatenate([np.linspace(0.005, 0.2, 24), np.linspace(0.25, 0.95, 8)]):
        gas.TPY = 300, P, "O2:0.2328821, N2:0.7671179"
        Yo = gas.Y.copy()
        gas.TPX = 300, P, fuelcomp
        Yf = gas.Y.copy()
        ho, hf = None, None
        gas.TPY = 300, P, Yo; ho = gas.enthalpy_mass
        gas.TPY = 300, P, Yf; hf = gas.enthalpy_mass
        Y = Z * Yf + (1 - Z) * Yo
        gas.HPY = Z * hf + (1 - Z) * ho, P, Y
        T0 = gas.T
        X0 = gas.X.copy()
        gas.equilibrate("HP")
        cases.append((T0, P, X0, gas.T, gas.X.copy(), Z))
with open("eqstates.txt", "w") as f:
    f.write("%d\n" % len(cases))
    for T0, P, X0, *_ in cases:
        f.write(" ".join("%.17e" % v for v in [T0, P] + list(X0)) + "\n")
with open("check.input", "w") as f:
    f.write("Mechanism file : %s.mech\nThermodata file : %s.chthermo\nTransdata file : %s.chtrans\n" % (base, base, base))
t = time.time()
out = subprocess.run(["./eqcheck", "check.input"], capture_output=True, text=True)
dt = time.time() - t
print(out.stdout.strip(), out.stderr.strip()[-400:])
res = np.loadtxt("pdrs_eq.txt", ndmin=2)
print("%d HP equilibria in %.2f s; info codes: %s" % (len(cases), dt, sorted(set(res[:, 0].astype(int)))))
dT = [abs(r[1] - c[3]) for r, c in zip(res, cases)]
dX = [np.max(np.abs(r[2:] - c[4])) for r, c in zip(res, cases)]
i = int(np.argmax(dT))
print("max |T_eq - T_cantera| = %.3f K (Z = %.3f, T = %.1f K)" % (dT[i], cases[i][5], cases[i][3]))
print("max |X_eq - X_cantera| = %.2e" % max(dX))
for r, c in list(zip(res, cases))[::8]:
    print("  Z=%.3f  T_ceq=%.2f  T_cantera=%.2f" % (c[5], r[1], c[3]))
