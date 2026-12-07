"""Pseudo-transient continuation of a maniZL start profile with python (the maniZL residual in Python) (zlres.py),
then a steady Newton solve, to give PDRs a start inside the basin of its own Newton solver.

  python3 ptc.py START.prof OUT_PREFIX --mech YAML --fuel CH4:1 --chizz 22.1 --chill 22.1 [--cross 0 --model constant]
                 [--dt0 1e-7] [--minutes 100] [--resume OUT_PREFIX_u.npy] [--floor 1e-6]

Implicit Euler in pseudo-time on the transient equations of maniZL (the right-hand side of FCVFUN_ZL, which keeps the
reference variable c fixed at each node), Newton with a sparse Jacobian (finite differences with a 3 x 3 coloring)
and SuperLU; the step grows when Newton converges quickly and is cut on failure.  When the scaled steady norm
(KINSOL's, with the constraint rows of FKFUN_ZL) is small enough, plain Newton on the steady residual finishes.
Writes OUT_PREFIX_u.npy (checkpoints), OUT_PREFIX.prof (a PDRs start profile) and OUT_PREFIX.log; the run's
performance (wall time, time in Jacobians, factorizations and residuals, their counts, peak memory) goes into
OUT_PREFIX_state.json ("perf").  Linear systems: MKL PARDISO (pypardiso, METIS ordering; --solver pardiso, the
default when it is installed) or SuperLU (COLAMD; --solver superlu, the previous computations).
"""
import sys, time, argparse, json, resource
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
import zlres


class Factor:
    """LU of a sparse matrix: PARDISO (pypardiso) or SuperLU; .solve(b), .free()."""
    def __init__(self, A, solver):
        self.solver = solver
        if solver == "pardiso":
            import pypardiso
            self.A = A.tocsr()
            self.A.sort_indices()
            self.s = pypardiso.PyPardisoSolver(size_limit_storage=0)   # hash, not a copy, of the factorized matrix
            self.s.factorize(self.A)
        else:
            self.lu = spl.splu(A.tocsc(), permc_spec="COLAMD")

    def solve(self, b):
        if self.solver == "pardiso":
            self.s.set_phase(33)
            return self.s._call_pardiso(self.A, np.ascontiguousarray(b, dtype=float))
        return self.lu.solve(b)

    def free(self):
        if self.solver == "pardiso":
            self.s.free_memory(everything=True)
            self.s = self.A = None
        else:
            self.lu = None


def have_pardiso():
    try:
        import pypardiso  # noqa: F401
        return True
    except Exception:
        return False


def weights(P, u, rtol=1e-4, atol_y=1e-12, atol_t=1e-6):
    a = np.tile(np.concatenate([np.full(P.ns, atol_y), [atol_t]]), P.NL * P.NZ)
    return 1.0 / (rtol * np.abs(u) + a)


def wrms(x, w):
    return float(np.sqrt(np.mean((x * w) ** 2)))


def constraint_matrix(P):
    """rows of the first reference species: d[(c - c_init) * cscale]/du; and the mask that removes those rows from J"""
    nv, n_nodes = P.nv, P.NL * P.NZ
    nodes = np.arange(n_nodes)
    rows = np.repeat(nodes * nv + P.ref[0], len(P.ref))
    cols = (nodes[:, None] * nv + np.array(P.ref)[None, :]).ravel()
    cs = P.cscale.ravel()
    vals = (cs[:, None] * P.wref[None, :]).ravel()
    C = sps.csc_matrix((vals, (rows, cols)), shape=(P.u0.size, P.u0.size))
    mask = np.ones(P.u0.size)
    mask[nodes * nv + P.ref[0]] = 0.0
    return C, sps.diags(mask)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("start")
    ap.add_argument("out")
    ap.add_argument("--mech", required=True)
    ap.add_argument("--fuel", default="CH4:1")
    ap.add_argument("--chizz", type=float, required=True)
    ap.add_argument("--chill", type=float, required=True)
    ap.add_argument("--cross", type=float, default=0.0)
    ap.add_argument("--model", default="constant")
    ap.add_argument("--dt0", type=float, default=1e-7)
    ap.add_argument("--dtmax", type=float, default=10.0)
    ap.add_argument("--minutes", type=float, default=100.0)
    ap.add_argument("--resume")
    ap.add_argument("--resume-profile", help="start from the interior state of a .Y/.prof file (same grid)")
    ap.add_argument("--floor", type=float, default=1e-6)
    ap.add_argument("--steady-below", type=float, default=2.0,
                    help="try steady Newton when the scaled norm is below (0: never; the pseudo-transient alone, "
                         "which needs half the memory, until --target)")
    ap.add_argument("--target", type=float, default=1e-5)
    ap.add_argument("--solver", choices=["pardiso", "superlu"], default="pardiso" if have_pardiso() else "superlu")
    ap.add_argument("--ref", default="CO2,CO,H2O,H2", help="reference species (weights 1), e.g. H2O for hydrogen")
    ap.add_argument("--keep-bcs", action="store_true",
                    help="keep the boundary rows of the start profile (PDRs 'Enforce new boundary conditions : .false.', "
                         "the hydrogen runs) instead of recomputing them")
    a = ap.parse_args()
    fuel = [(x.split(":")[0], float(x.split(":")[1])) for x in a.fuel.split(",")]
    t_setup = time.time()
    P = zlres.Problem(a.start, a.mech, fuel, a.chizz, a.chill, cross=a.cross, model=a.model, floor=a.floor,
                      ref=tuple(a.ref.split(",")), enforce_bcs=not a.keep_bcs)
    perf = dict(solver=a.solver, n=int(P.u0.size), nz=int(P.NZ), nl=int(P.NL), setup_s=0.0, jacobians=0, jac_s=0.0,
                factorizations=0, factor_s=0.0, solves=0, solve_s=0.0, rhs_evals=0, rhs_s=0.0, steps=0,
                failed_steps=0, steady_newton_its=0)
    _rhs = P.rhs

    def counted_rhs(*args, **kw):
        t0 = time.time()
        r = _rhs(*args, **kw)
        perf["rhs_evals"] += 1
        perf["rhs_s"] += time.time() - t0
        return r
    P.rhs = counted_rhs

    def jac(uu, FF):
        t0 = time.time()
        n0, s0 = perf["rhs_evals"], perf["rhs_s"]
        out = P.jacobian(uu, FF)
        perf["jacobians"] += 1
        perf["jac_s"] += time.time() - t0
        perf["rhs_evals"], perf["rhs_s"] = n0, s0            # residuals inside Jacobians counted with them
        return out

    def factor(A):
        t0 = time.time()
        f = Factor(A, a.solver)
        perf["factorizations"] += 1
        perf["factor_s"] += time.time() - t0
        return f

    def lsolve(f, b):
        t0 = time.time()
        x = f.solve(b)
        perf["solves"] += 1
        perf["solve_s"] += time.time() - t0
        return x
    log = open(a.out + ".log", "a")
    def say(msg):
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()
    u = P.u0.copy() if not a.resume else np.load(a.resume)
    if a.resume_profile:
        import zl_tools as T
        g = T.read_fields(a.resume_profile)
        assert np.allclose(g["Z"], P.Z) and np.allclose(g["L"], P.L), "grid differs"
        Yg = np.array([g["Y"][s] for s in P.species])
        u = P.pack(Yg[:, 1:-1, 1:-1], g["T"][1:-1, 1:-1])
    state = dict(tau=0.0, dt=a.dt0, steps=0)
    if a.resume and a.resume.endswith("_u.npy"):
        try:
            state.update(json.load(open(a.resume.replace("_u.npy", "_state.json"))))
        except FileNotFoundError:
            pass
    t_start = time.time()
    perf["setup_s"] = round(t_start - t_setup, 1)
    n = u.size
    I = sps.identity(n, format="csc")
    C, Dmask = constraint_matrix(P)
    w = weights(P, P.u0)
    F = P.rhs(u)
    fn = P.fnorm(u, P.steady(u, F))
    say("start: scaled steady norm %.6g (n = %d unknowns), dt %.3g" % (fn, n, state["dt"]))
    J = None
    lu, lu_dt = None, None
    since_jac = 0
    dt = state["dt"]

    def checkpoint(tag=""):
        np.save(a.out + "_u.npy", u)
        perf["wall_s"] = round(time.time() - t_setup, 1)
        perf["peak_rss_MB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)
        json.dump(dict(tau=state["tau"], dt=dt, steps=state["steps"], fnorm=fn, perf=perf),
                  open(a.out + "_state.json", "w"))
        P.write(u, a.out + ".prof")

    while True:
        if (time.time() - t_start) / 60.0 > a.minutes:
            say("time limit: stopping at tau %.4g s, scaled norm %.4g" % (state["tau"], fn))
            break
        # ---- steady Newton when close (full Newton: Jacobian and LU at each iterate, backtracking line search)
        if fn < a.steady_below:
            t0 = time.time()
            if lu is not None:
                lu.free()
            J, lu = None, None                  # rebuilt after this block; free them (memory on fine grids)
            us = u.copy()
            Fs = P.steady(us)
            f_cur = np.linalg.norm(P.fscale * Fs)
            ok = False
            for it in range(10):
                Fr = P.rhs(us)
                Js = (Dmask @ jac(us, Fr) + C).tocsc()
                fs_ = factor(Js)
                Js = None
                du = lsolve(fs_, -Fs)
                fs_.free()
                perf["steady_newton_its"] += 1
                lam, acc = 1.0, False
                while lam >= 1.0 / 16:
                    trial = us + lam * du
                    try:
                        Ft = P.steady(trial)
                        ft = np.linalg.norm(P.fscale * Ft)
                    except Exception:
                        Ft, ft = None, np.inf
                    if np.isfinite(ft) and ft < (1.0 - 1e-4 * lam) * f_cur:
                        acc = True
                        break
                    lam /= 2.0
                if not acc:
                    say("  steady Newton it %d: no decrease (norm %.4g)" % (it + 1, f_cur))
                    break
                us, Fs, f_cur = trial, Ft, ft
                say("  steady Newton it %d: scaled norm %.4g (step %.3g, %.0f s)" % (it + 1, f_cur, lam, time.time() - t0))
                if f_cur < a.target:
                    ok = True
                    break
                if lam < 0.3:
                    # damped (a step of 1/4 or less): not yet in Newton's basin; the pseudo-transient is cheaper
                    # from here (with SuperLU, the previous computations went on down to 1/16)
                    break
            say("  steady Newton %s in %.0f s" % ("converged" if ok else "stopped", time.time() - t0))
            if f_cur < fn:
                u = us
                F = P.rhs(u)
                fn = f_cur
                checkpoint()
            if ok:
                break
            a.steady_below = fn * 0.2
            J, lu = None, None
        # ---- one implicit Euler step
        if J is None or since_jac >= 8:
            t0 = time.time()
            if lu is not None:
                lu.free()
            J, lu = None, None
            J = jac(u, F)
            since_jac = 0
            say("  Jacobian (%.0f s)" % (time.time() - t0))
        if lu is None or lu_dt != dt:
            t0 = time.time()
            if lu is not None:
                lu.free()
            lu = None                           # one factorization in memory at a time
            lu = factor(I / dt - J)
            lu_dt = dt
        un = u.copy()
        x = u.copy()
        Fx = F
        conv = False
        for it in range(6):
            G = (x - un) / dt - Fx
            dx = lsolve(lu, -G)
            # keep T in range and Y from going far negative
            lam = 1.0
            Yi = (x + dx).reshape(P.NL * P.NZ, P.nv)
            if np.any(Yi[:, -1] < 250) or np.any(Yi[:, -1] > 4000) or Yi[:, :-1].min() < -1e-6:
                lam = 0.25
            x = x + lam * dx
            try:
                Fx = P.rhs(x)
            except Exception as e:          # e.g. a non-physical iterate (negative density): reject the step
                say("  residual failed (%s)" % str(e).strip().splitlines()[-1][:80])
                Fx = np.full_like(x, np.nan)
                break
            if lam == 1.0 and wrms(dx, w) < 1.0:
                conv = True
                break
        if conv and np.all(np.isfinite(Fx)):
            u, F = x, Fx
            state["tau"] += dt
            state["steps"] += 1
            perf["steps"] += 1
            since_jac += 1
            fn_new = P.fnorm(u, P.steady(u, F))
            say("step %4d  tau %.4e  dt %.3e  newton %d  scaled norm %.5g  (%.0f s)" % (
                state["steps"], state["tau"], dt, it + 1, fn_new, time.time() - t_start))
            fn = fn_new
            if fn < a.target:                   # only reached with --steady-below 0 (pseudo-time alone)
                say("converged in pseudo-time: scaled steady norm %.4g" % fn)
                break
            if it <= 2:
                dt = min(dt * 2.0, a.dtmax)
            elif it == 3:
                dt = min(dt * 1.25, a.dtmax)
            elif it >= 5:
                dt = dt / 1.5
                J = None
            if state["steps"] % 5 == 0:
                checkpoint()
        else:
            dt = dt / 4.0
            J = None
            perf["failed_steps"] += 1
            say("  step failed (newton %d): dt -> %.3e" % (it + 1, dt))
            if dt < 1e-12:
                say("dt underflow")
                break
    state["dt"] = dt
    if lu is not None:
        lu.free()
    checkpoint()
    say("done: tau %.4g s, scaled steady norm %.5g, %.1f min" % (state["tau"], fn, (time.time() - t_start) / 60))
    say("perf: " + json.dumps({k: (round(v, 1) if isinstance(v, float) else v) for k, v in perf.items()}))


if __name__ == "__main__":
    main()
