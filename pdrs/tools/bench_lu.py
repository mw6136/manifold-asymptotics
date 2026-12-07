import sys, time, resource
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spl
J = sps.load_npz(sys.argv[1]).tocsc()
meth = sys.argv[2]
dt = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
n = J.shape[0]
A = (sps.identity(n, format="csc") / dt - J).tocsc()
b = np.random.default_rng(0).standard_normal(n)
t = time.time()
if meth.startswith("slu"):
    spec = meth.split(":")[1]
    thr = float(meth.split(":")[2]) if meth.count(":") > 1 else 1.0
    lu = spl.splu(A, permc_spec=spec, diag_pivot_thresh=thr)
    tf = time.time() - t
    x = lu.solve(b); ts = time.time() - t - tf
    extra = "L+U nnz %.3g" % (lu.L.nnz + lu.U.nnz)
elif meth == "pardiso":
    import pypardiso
    s = pypardiso.PyPardisoSolver()
    s.set_iparm(1, 2)   # METIS
    Ac = A.tocsr()
    s.factorize(Ac)
    tf = time.time() - t
    x = s.solve(Ac, b); ts = time.time() - t - tf
    extra = "peak pardiso mem %s kB, factor mem %s kB" % (s.iparm[14], s.iparm[16])  # iparm(15), iparm(17) (1-based)
r = np.linalg.norm(A @ x - b) / np.linalg.norm(b)
print("%-22s factor %6.1f s  solve %5.2f s  relres %.2e  maxrss %.2f GB  %s" % (
    meth, tf, ts, r, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, extra), flush=True)
