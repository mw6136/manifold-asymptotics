"""Compare PDRs chemistry (converted mechanism) with Cantera at many states."""
import subprocess, sys
import numpy as np
import cantera as ct

yaml, base = sys.argv[1], sys.argv[2]           # Cantera file, PDRs base path (no extension)
fuel = sys.argv[3] if len(sys.argv) > 3 else "CH4"
gas = ct.Solution(yaml)
rng = np.random.default_rng(1)
states = []
for P in (ct.one_atm, 10 * ct.one_atm):
    for phi in (0.3, 0.7, 1.0, 1.5, 3.0):
        gas.set_equivalence_ratio(phi, fuel, "O2:1, N2:3.76")
        for T in (600, 900, 1200, 1600, 2000, 2400):
            gas.TP = T, P
            gas.equilibrate("TP")
            Y = gas.Y.copy()
            # partially burned / radical-rich variants
            for mix in (0.0, 0.3, 0.8):
                gas.set_equivalence_ratio(phi, fuel, "O2:1, N2:3.76")
                Y0 = gas.Y.copy()
                Yr = (1 - mix) * Y + mix * Y0
                Yr = Yr + 1e-4 * rng.random(gas.n_species) * (gas.molecular_weights / gas.molecular_weights.max())
                gas.TPY = T, P, Yr / Yr.sum()
                states.append((T, gas.concentrations / 1e3, gas.net_production_rates / 1e3))
with open("states.txt", "w") as f:
    f.write("%d\n" % len(states))
    for T, C, _ in states:
        f.write(" ".join("%.17e" % v for v in [T] + list(C)) + "\n")
with open("check.input", "w") as f:
    f.write("Mechanism file : %s.mech\nThermodata file : %s.chthermo\nTransdata file : %s.chtrans\n" % (base, base, base))
out = subprocess.run(["./ratecheck", "check.input"], capture_output=True, text=True)
print(out.stdout.strip(), out.stderr.strip()[-500:])
wp = np.loadtxt("pdrs_rates.txt", ndmin=2)
wc = np.array([s[2] for s in states])
scale = np.abs(wc).max(axis=1, keepdims=True)
err = np.abs(wp - wc) / scale
print("states: %d, species: %d" % wc.shape)
print("max |w_pdrs - w_cantera| / max|w_cantera| over all states and species: %.2e" % err.max())
i, j = np.unravel_index(err.argmax(), err.shape)
print("  worst: state %d (T = %.0f K), species %s: pdrs %.6e, cantera %.6e" %
      (i, states[i][0], gas.species_names[j], wp[i, j], wc[i, j]))
sig = np.abs(wc) > 1e-3 * scale
rel = np.abs(wp - wc)[sig] / np.abs(wc)[sig]
print("species with |w| > 1e-3 of the largest: median rel. error %.1e, 99th pct %.1e, max %.1e"
      % (np.median(rel), np.percentile(rel, 99), rel.max()))
# per-species worst relative error among significant entries
names = np.array(gas.species_names)
worst = {}
for (a, b) in zip(*np.nonzero(sig)):
    r = abs(wp[a, b] - wc[a, b]) / abs(wc[a, b])
    worst[names[b]] = max(worst.get(names[b], 0), r)
print("worst species:", sorted(worst.items(), key=lambda kv: -kv[1])[:6])
# thermo
th = np.loadtxt("pdrs_thermo.txt", ndmin=2)
errs = []
for row in th[: gas.n_species * 60]:
    pass
k = 0
mx = [0, 0, 0]
for T, C, _ in states:
    for j, sp in enumerate(gas.species()):
        Tt, h, cp, s = th[k]; k += 1
        hc = sp.thermo.h(T) / (ct.gas_constant * T)
        cpc = sp.thermo.cp(T) / ct.gas_constant
        sc = sp.thermo.s(T) / ct.gas_constant
        mx = [max(mx[0], abs(h - hc)), max(mx[1], abs(cp - cpc)), max(mx[2], abs(s - sc))]
print("thermo: max |d h/RT| %.1e, |d cp/R| %.1e, |d s/R| %.1e" % tuple(mx))
