import sys, time, resource
import numpy as np, scipy.sparse as sps
import pypardiso
J = sps.load_npz(sys.argv[1]).tocsc()
mode = sys.argv[2]; dt = float(sys.argv[3])
n = J.shape[0]
A = (sps.identity(n, format="csr") / dt - J.tocsr()).tocsr() if dt > 0 else (-J).tocsr()
A.sort_indices()
b = np.random.default_rng(0).standard_normal(n)
s = pypardiso.PyPardisoSolver()
if mode == "defaults":
    pass
else:
    s.set_iparm(1, 1)
    s.set_iparm(2, int(mode))     # 0 min degree, 2 METIS, 3 parallel METIS
    s.set_iparm(8, 2); s.set_iparm(10, 13); s.set_iparm(11, 1); s.set_iparm(13, 1)
t = time.time(); s.factorize(A); tf = time.time() - t
t = time.time(); x = s._call_pardiso(A, b) if False else None
s.set_phase(33); x = s._call_pardiso(A, b); ts = time.time() - t
r = np.linalg.norm(A @ x - b) / np.linalg.norm(b)
print("%-9s dt %-6g factor %5.1f s solve %4.2f s relres %.1e maxrss %.2f GB factor-mem %.2f GB perturbed pivots %d" % (
    mode, dt, tf, ts, r, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, s.iparm[16] / 1e6, s.iparm[13]), flush=True)
