"""Save the transient Jacobian of a converged methane solution (for a linear-solver benchmark)."""
import sys, time, glob
import numpy as np, scipy.sparse as sps
import zlres, zl_tools as T
sol, out, chill = sys.argv[1], sys.argv[2], float(sys.argv[3])
start = sys.argv[4]
P = zlres.Problem(start, T.YAML["gri30n"], [("CH4", 1.0)], 22.1, chill)
g = T.read_fields(sol)
Yg = np.array([g["Y"][s] for s in P.species])
u = P.pack(Yg[:, 1:-1, 1:-1], g["T"][1:-1, 1:-1])
F = P.rhs(u)
t = time.time()
J = P.jacobian(u, F)
print("n", u.size, "nnz", J.nnz, "jac s", time.time() - t)
sps.save_npz(out, J.tocsc())
np.save(out.replace(".npz", "_u.npy"), u)
