"""Driver for the double-double solver: set-up (grid, d/dtheta, phase row), seeds from the f64 solutions, Newton.

Double-double vectors are (hi, lo) pairs of float64 arrays. Layout of z (M = half-grid points, K nodes):
    p1, c0 | node_0 (p, m, a, c) | ... | node_{K-1} | m_h, a_h | Delta              length 4M(K+1) + 1

    from hpkernel.driver import make_solver, seed_from_f64, newton_solve
"""
import functools
import json
import operator
import os
import sys
import time

import mpmath as mp
import numpy as np

from multidouble import dd_add, dd_axpy, dd_dot, dd_from_mp, dd_norm, dd_scale, gcr, qd_axpy, two_sum  # noqa: F401
from multidouble import two_prod as _two_prod  # noqa: F401

from . import _hpkernel
from ._hpkernel import Solver

# The double-double helpers above (numpy, elementwise) are multidouble's Python package (github.com/nmoinvaz/multidouble,
# python/; hp/pyproject.toml pins it), the same float64 expressions as before; re-exported here under their old names
# for the scripts that import them from this module.

# The f64 solver's directory (for seed_from_f64): $DSS_SOLVER_DIR, else ../../../solver from this file when the package
# runs from the source tree, else the cloud checkout.
_TREE_SOLVER = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "solver"))
SOLVER_DIR = os.environ.get("DSS_SOLVER_DIR") or (
    _TREE_SOLVER if os.path.isdir(_TREE_SOLVER) else "/home/claude/dss-residual-kernel/solver")
NODES_OLD = [0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6, 0.7]
# the kernel's dense n x n paths (jacobian, newton, lm_steps, mode_det, ...) stop at this M; above it only
# Solver.newton_mixed runs, in block storage (python.rs dense_m_max, notes/HIGH_M.md); HP_DENSE_M_MAX raises it in both
DENSE_M_MAX = int(os.environ.get("HP_DENSE_M_MAX", "128"))


# ------------------------------------------------------------------ grid
def dmat_odd(M, dps=40):
    """Folded d/dtheta for odd fields on the half grid of N = 2M points, in double-double (hi, lo), row-major. Entry
    (i, j) depends on i - j only, so each diagonal is formed once, its two cotangent terms added in the order of the
    entry-by-entry sum (hp/odd_dmat_check.py compares the two bit for bit)."""
    return tuple(np.lib.stride_tricks.sliding_window_view(p, M)[:, ::-1].copy() for p in _odd_diagonals(M, dps))


@functools.lru_cache(maxsize=16)
def _odd_diagonals(M, dps):
    with mp.workdps(dps):
        N = 2 * M
        out = []
        for offset in range(1 - M, M):  # i - j
            v = mp.mpf(0)
            for k, sgn in ((offset, 1), (offset - M, -1)):
                if k:
                    v += sgn * mp.mpf(0.5) * (-1) ** k * mp.cot(k * mp.pi / N)
            out.append(v)
        return dd_from_mp(out)


def phase_weights(M, dps=40):
    return tuple(p.copy() for p in _phase_weights(M, dps))


@functools.lru_cache(maxsize=16)
def _phase_weights(M, dps):
    with mp.workdps(dps):
        return dd_from_mp([mp.sin(mp.pi * j / M) for j in range(M)])


_PLOW = {}


def plow_odd(M, kf, dps=40):
    """Projector onto the odd harmonics k <= kf of an odd field on the half grid (double-double, row-major)."""
    key = (M, kf, dps)
    if key not in _PLOW:
        with mp.workdps(dps):
            N = 2 * M
            th = [2 * mp.pi * j / N for j in range(M)]
            # Equal index offsets can give different rounded angles. Only reuse exact differences.
            angles = {}
            ids = [angles.setdefault(abs(x - y), len(angles)) for x in th for y in th]
            out = []
            for angle in angles:
                v = mp.mpf(0)
                for k in range(1, kf + 1, 2):
                    v += 4 * mp.cos(k * angle) / N
                out.append(v)
            indices = np.asarray(ids, dtype=np.intp).reshape(M, M)
            _PLOW[key] = tuple(a[indices] for a in dd_from_mp(out))
    return _PLOW[key]


def make_solver(D, M, nodes=None, kt=36, kc=40, ks=120, segs=None, threads=0, kfreeze=None, match_node=None,
                horizon_alpha=0, octo_tangents=None, exact_recip=0, recip_planted=0):
    """kfreeze: pin the p1 harmonics k > kfreeze to zero and drop the matching of p's harmonics k > kfreeze at the
    horizon block (see model.rs Ctx::freeze). horizon_alpha: Solver.set_horizon_alpha (0, the default, as before; 1
    the horizon series in alpha = a - 1; 2 its control). octo_tangents: Solver.set_octo_tangents, the octo-double
    Jacobian's columns per evaluation (None keeps the solver's default, 2; 1 the one-tangent Jacobian).
    exact_recip, recip_planted: Solver.set_exact_recip (0, the default, the horizon series' 1/k in double-double as
    before; 1 that 1/k rounded once to each lane's precision, #1043; recip_planted k > 0 its planted change at k)."""
    nodes = list(NODES_OLD if nodes is None else nodes)
    with mp.workdps(40):
        nh, nl = dd_from_mp([mp.mpf(D) - 2])
    dh, dl = dmat_odd(M)
    ph, pl = phase_weights(M)
    a = b = None
    if kfreeze:
        a, b = plow_odd(M, kfreeze)
    s = Solver(M, float(nh[0]), float(nl[0]), dh, dl, ph, pl, nodes, segs or [], kt, kc, ks, threads, a, b, match_node)
    if horizon_alpha:
        s.set_horizon_alpha(horizon_alpha)
    if octo_tangents is not None:
        s.set_octo_tangents(octo_tangents)
    if exact_recip or recip_planted:
        if not hasattr(s, "set_exact_recip"):
            raise RuntimeError("exact_recip: this hpkernel has no Solver.set_exact_recip (built before #1043); "
                               "rebuild hp with hp/build.sh")
        s.set_exact_recip(int(exact_recip), int(recip_planted))
    return s


# ------------------------------------------------------------------ seeds
def resample(F, M):
    """Full-grid samples F (any N0) -> half-grid samples of the N = 2M grid (trigonometric interpolation)."""
    N0 = len(F)
    c = np.fft.rfft(F) / N0
    th = 2 * np.pi * np.arange(M) / (2 * M)
    k = np.arange(len(c))
    w = np.where((k == 0) | ((N0 % 2 == 0) & (k == N0 // 2)), 1.0, 2.0)
    return (w * c[None, :] * np.exp(1j * k[None, :] * th[:, None])).real.sum(1)


def seed_from_f64(path, M, kc=23, nodes=None, kmax=None, kmax_all=None):
    """z (hi, lo = 0) from a converged f64 multiple-shooting solution (spec_long layout, x_K = 0.7 nodes).
    kmax: drop centre-data harmonics above kmax (they are noise in the f64 solutions)."""
    if SOLVER_DIR not in sys.path:
        sys.path.insert(0, SOLVER_DIR)
    from spec_long import make_long
    from spec_c import freeze_steps
    import re
    D = float(re.findall(r"D([0-9.]+)\.npy", path)[0])
    zo = np.load(path)
    nodes = NODES_OLD if nodes is None else nodes
    S = freeze_steps(make_long(kc, D - 2, nodes=nodes, Ks=60), zo[-1])
    parts, _ = S.split(zo[None, :])
    parts = [p[0] for p in parts]
    F = [S.phys(np.atleast_2d(c), p)[0] for c, p in zip(parts, S.parities())]

    def rs(f, cut=None):
        if cut is not None:
            c = np.fft.rfft(f)
            c[cut + 1:] = 0
            f = np.fft.irfft(c, n=len(f))
        return resample(f, M)
    z = [rs(F[0], kmax), rs(F[1], kmax)] + [rs(f, kmax_all) for f in F[2:]] + [np.array([zo[-1]])]
    zh = np.concatenate(z)
    return D, zh, np.zeros_like(zh)


# ------------------------------------------------------------------ Newton
def block_norms(s, Fh, Fl):
    M = s.m
    L = s.size
    F = Fh + Fl
    nb = (L - 1) // (4 * M)
    return [float(np.abs(F[b * 4 * M:(b + 1) * 4 * M]).max()) for b in range(nb)] + [abs(float(F[-1]))]


def rnorm(Fh, Fl):
    """2-norm of a double-double vector (to ~1e-16 relative, enough for step control)"""
    return float(np.sqrt(np.sum((Fh + Fl) ** 2)))


# ------------------------------------------------------------------ mixed-precision steps at large D
# The Jacobian variants of newton_step / newton_solve / deflated_newton (notes/LARGE_D_MIXED.md):
#   dd     the exact double-double Jacobian and LU (Solver.newton)
#   f64    the f64 Jacobian, its f64 LU, the solve in double-double (Solver.newton_mixed; notes/MIXED_PRECISION.md)
#   f64h   f64 with the horizon block's columns in double-double (newton_mixed(horizon_dd=HORIZON_DD))
#   f64g   f64, then the correction loop: GMRES on J M^-1 with M the f64 LU and exact products J v (Solver.jvp)
#   f64hg  f64h, then the loop
JACS = ("dd", "f64", "f64h", "f64g", "f64hg")
# Solver.jacobian_f64 / newton_mixed horizon_dd flags of the horizon fix (model.rs HDD_BLOCK: the horizon block's
# columns from the double-double lanes, rounded to f64; the cheapest variant that steers at D = 50-60, largeD_horizon.py)
HORIZON_DD = 4
# defaults of the correction loop (gmres_refine): 3-6 products per step away from the floor, up to ~30 near it at
# D >= 40, where 12 sent the deflated Newton to exact steps (dd_finish) too often (notes/LARGE_D_MIXED.md section 5)
GMRES = dict(max_products=30, step_tol=1e-10, confirm=1)


def gmres_refine(s, zh, zl, bh, bl, max_products=30, step_tol=1e-10, confirm=1, cut=True, verbose=False, ref=None):
    """Solve J x = b (b = bh + bl, double-double) for the exact Jacobian J at z: GMRES on J M^-1 (right
    preconditioning; Saad and Schultz, SIAM J. Sci. Stat. Comput. 7 (1986) 856, doi:10.1137/0907058) in its GCR form
    (Eisenstat, Elman and Schultz, SIAM J. Numer. Anal. 20 (1983) 345, doi:10.1137/0720023), M the LU stored
    in s (the mixed step's f64 LU), the products J u exact in double-double (Solver.jvp; cut: its series stopped at
    double-double resolution). Each iteration takes the preconditioned residual u = M^-1 r as the new direction, w = J u
    (one product), orthogonalizes w against the earlier w's (twice), applying the same coefficients to u, and updates
    x += c u, r -= c w with c = w.r. The u, w, x and r are double-double and updated with the same coefficients, so r
    stays the residual b - J x to double-double rounding without recomputing it (only the coefficients are f64).
    In exact arithmetic the iterates are GMRES's.
    Stopping is on the change of x, not on the residual (an error along a weak direction of J barely shows in the
    residual; notes/MIXED_PRECISION.md section 8): the loop ends after `confirm` iterations in a row with
    |c u| <= step_tol |x|, or after max_products products. The first iteration's u is M^-1 b, the plain mixed step.
    ref (optional, a double-double vector): the exact solution, for the checks: info["errors"] gets |x - ref| / |ref|
    after each iteration.
    Returns (xh, xl, info): info = dict(products, changes, converged, t_prod, t_solve, errors).
    The loop is multidouble's gcr with coef="f64" (this function's own loop, moved there; bitwise the same)."""
    return gcr(lambda uh, ul: s.jvp(zh, zl, uh, ul, cut=cut)[:2], s.lu_solve, bh, bl, max_products=max_products,
               step_tol=step_tol, confirm=confirm, ref=ref, verbose=verbose, coef="f64")


def newton_step(s, zh, zl, jac="dd", mixed=None, gmres=None, verbose=False):
    """One Newton step dz = -J^-1 F(z) with the Jacobian variant jac (JACS above). The LU stored in s is the step's
    factorization (the double-double one for dd, else the f64 LU of the f64 Jacobian, with the horizon block in
    double-double for f64h / f64hg), which chord, lu_solve, lu_solve_t and weak_subspace then use. mixed: further
    options of Solver.newton_mixed; gmres: options of gmres_refine (GMRES above, for f64g / f64hg).
    Returns dh, dl, Fh, Fl, pmin, pmax, info: info = dict(t_call, t_res, t_jac, t_fill, t_lu, t_solve, t_prod, products)
    in seconds. t_call is the kernel call's wall clock; t_res, t_lu and t_solve are Solver.step_timing's residual,
    factorization and solve; t_jac is the Jacobian, t_call less those three; t_fill is step_timing's second entry, the
    Jacobian in dense storage but only the staircase blocks' copy in block storage (#1040, hp/step_timing_check.py)."""
    if jac not in JACS:
        raise ValueError(f"jac must be one of {JACS}, not {jac!r}")
    t0 = time.perf_counter()
    if jac == "dd":
        dh, dl, Fh, Fl, pmin, pmax = s.newton(zh, zl)
    else:
        kw = dict(mixed or {})
        if jac in ("f64h", "f64hg"):
            kw["horizon_dd"] = HORIZON_DD
        dh, dl, Fh, Fl, pmin, pmax = s.newton_mixed(zh, zl, **kw)
    t_call = time.perf_counter() - t0
    st = getattr(s, "step_timing", None)       # (absent in builds before notes/LARGE_D_MIXED.md)
    tr, tj, tf, ts = st() if st else (float("nan"),) * 4
    # the Jacobian from the wall clock: multishoot forms the block columns before the staircase LU, outside every entry
    info = dict(t_call=t_call, t_res=tr, t_jac=t_call - tr - tf - ts, t_fill=tj, t_lu=tf, t_solve=ts, t_prod=0.0,
                products=0)
    if jac in ("f64g", "f64hg"):
        g = dict(GMRES, **(gmres or {}))
        dh, dl, gi = gmres_refine(s, zh, zl, -np.asarray(Fh), -np.asarray(Fl), verbose=verbose, **g)
        info.update(t_prod=gi["t_prod"], t_solve=ts + gi["t_solve"], products=gi["products"],
                    gmres_converged=gi["converged"], changes=[float(f"{c:.2e}") for c in gi["changes"]])
    return dh, dl, Fh, Fl, pmin, pmax, info


def exact_last_step(s, zh, zl, tol):
    """At a point a mixed-precision Newton reached |F| < tol: one exact Newton step (Solver.newton), taken if |F| stays
    below tol. It is quadratic where the mixed steps converge linearly, so it removes the remainder they leave along
    the weakly determined directions (which carry Delta's sensitivity at large D and which an f64 LU does not resolve),
    and it leaves the exact LU stored for the sensitivities. Returns (zh, zl, record fields)."""
    dh, dl, Fh, Fl, pmin, pmax = s.newton(zh, zl)
    tr, tj, tf, ts = s.step_timing()
    th, tl = dd_add(zh, zl, dh, dl)
    Th, Tl = s.residual(th, tl)
    n1 = dd_norm(Th, Tl)
    out = dict(exact_last=True, t_jac_last=tj, F_last=n1)
    if n1 < tol:
        zh, zl = th, tl
        out["dDelta_est"] = delta_correction(s, Th, Tl)
    else:
        out["dDelta_est"] = delta_correction(s, Fh, Fl)
        out["exact_last_rejected"] = True
    return zh, zl, out


def stalled(F_before, F_after, window, factor):
    """the stall rule of newton_solve: F_before, max |F| before each accepted step of the solve so far (the last one
    included); F_after, max |F| after the last. True when the last `window` accepted steps together did not bring max |F|
    to at most `factor` times its value before the first of them (a nan counts as not brought down)."""
    return bool(window) and len(F_before) >= window and not F_after <= factor * F_before[-window]


def newton_solve(s, zh, zl, tol=1e-28, it_max=12, chord=0, verbose=True, ls=True, max_halvings=10, jac="dd", mixed=None,
                 gmres=None, dd_finish=True, dd_last=False, stall=0, stall_factor=0.5, prior=None, armijo=1e-4,
                 engine="auto", _it0=0):
    """Newton with exact Jacobians and backtracking on |F|_2 (Armijo, factor 1/2, a decrease of armijo lam relative);
    optional chord steps with the stored LU after full Newton steps. Returns zh, zl, history.
    engine: "auto" runs the loop (no chord steps, the line search on) on multisolver's Armijo rule (Solver.newton_loop,
    _newton_loop below) where the build has it and s is a bare Solver (not a wrapper such as PinnedSolver), and this
    loop otherwise; "py" this loop; "rust" newton_loop or an error. For jac "dd", "f64" and "f64h" it takes the same steps, records and bits as the loop here; for "f64g" and
    "f64hg" its correction loop is multisolver's gcr, the same algorithm as gmres_refine's but with its dot products
    and norms summed in a fixed order where gmres_refine's are BLAS's, so the steps agree to the loop's tolerance, not
    bit for bit (hp/loop_check.py).
    _it0: the number of the first iteration (records and log lines), for _newton_loop's last step.
    stall (0, the default: off): the solve ends with a record failed="stall" after an accepted step when the last
    `stall` accepted steps together did not bring max |F| below stall_factor times its value before the first of them
    (stalled). The line search accepts any decrease of 1e-4 lam relative, so without it a solve that sits at one |F|
    takes steps until it_max (#343, D 3.04315, M 320: |F| 2.7e-2, 1.35e-2, 1.35e-2, 1.41e-2 at lam 1/2, 1/2, 1/4).
    prior: the history of earlier calls of the same solve, whose accepted steps (records with lam) count toward the
    window (lowD_dd.solve_point takes one iteration per call). The rule needs the line search (ls).
    jac="f64": mixed precision, each step with the f64 Jacobian (s.newton_mixed(zh, zl, **mixed), mixed a dict of its
    options or None; the residual stays double-double, so the solution is the same; notes/MIXED_PRECISION.md). A step
    along which the line search finds no decrease is then retried once with the exact Jacobian (s.newton), and once
    |F| < tol the step computed at that point is still taken if |F| stays below tol: the linear convergence leaves an
    error of about that step's size in the near-null directions, which |F| does not see.
    jac="f64h", "f64g", "f64hg": the large-D variants of newton_step (notes/LARGE_D_MIXED.md), with the same two
    rules; gmres: options of gmres_refine. Their history records carry the step's time split (t_call, t_res, t_jac,
    t_fill, t_lu, t_solve, t_prod; newton_step) and the products. With dd_finish (their default) the remaining steps
    are exact once a mixed step is cut below lam = 1/4, needs the exact retry, or its correction loop ends without
    converging (as in deflated_newton). dd_last: see deflated_newton."""
    if jac not in JACS:
        raise ValueError(f"jac must be one of {JACS}, not {jac!r}")
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    gcr = jac in ("f64g", "f64hg")
    loop_ok = not chord and ls and not (gcr and set(gmres or {}) - _GCR_KEYS)
    if engine == "rust" and not loop_ok:
        raise ValueError("engine 'rust' runs without chord steps, with the line search, and with no gmres option but "
                         f"{sorted(_GCR_KEYS)}")
    if engine != "py" and loop_ok:
        # a wrapper (PinnedSolver, ...) forwards newton_loop to the solver it wraps, whose loop solves the wrapped
        # equations, not the wrapper's: only a bare Solver runs it
        bare = isinstance(s, Solver)
        if bare and hasattr(s, "newton_loop") and (jac == "dd" or _loop_mixed(s)) and (not gcr or _loop_gcr(s)):
            return _newton_loop(s, zh, zl, tol, it_max, verbose, max_halvings, stall, stall_factor, prior, armijo, jac,
                                mixed, dd_finish, dd_last, gmres)
        if engine == "rust" and not bare:
            raise ValueError(f"engine 'rust' runs on a bare Solver only, not a {type(s).__name__}")
        if engine == "rust":
            raise RuntimeError("this hpkernel has no Solver.newton_loop; rebuild hp with hp/build.sh")
        if bare and "newton_loop" not in _NOTICED:
            _NOTICED.add("newton_loop")
            print("  note: this hpkernel has no Solver.newton_loop; newton_solve runs its Python loop", flush=True)
    hist = []
    t0 = time.time()

    def search(zh, zl, dh, dl, n0):
        lam = 1.0
        accepted = not ls
        F1 = None
        for h in range(max_halvings + 1):
            th, tl = dd_add(zh, zl, dh * lam, dl * lam)
            if not ls:
                break
            Th, Tl = s.residual(th, tl)
            n1 = rnorm(Th, Tl)
            if np.isfinite(n1) and n1 <= (1 - armijo * lam) * n0:
                accepted = True
                F1 = dd_norm(Th, Tl)  # max |F| at the accepted point (the stall rule)
                break
            lam *= 0.5
        return accepted, lam, th, tl, F1

    cur = jac
    for it in range(_it0, _it0 + it_max):
        # (jac "dd": s.newton; "f64": s.newton_mixed(**mixed), as before; info: the step's seconds by part)
        dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, cur, mixed, gmres)
        if cur != jac:
            info = dict(info, jac=cur)
        n0 = rnorm(Fh, Fl)
        nF = dd_norm(Fh, Fl)
        if nF < tol:
            zh, zl, rec = _converged(s, zh, zl, it, nF, dh, dl, pmin, pmax, info, cur, tol, dd_last, t0, verbose)
            hist.append(rec)
            break
        accepted, lam, th, tl, F1 = search(zh, zl, dh, dl, n0)
        if not accepted and cur != "dd":
            if s.m <= DENSE_M_MAX:
                if verbose:
                    print(f"  newton {it}: |F| {nF:.2e}: no decrease along the f64-Jacobian step; retrying with the exact "
                          f"Jacobian", flush=True)
                dh, dl, Fh, Fl, pmin, pmax = s.newton(zh, zl)
                info["retry_dd"] = True
            else:
                # no dense exact Jacobian above DENSE_M_MAX: retry with the f64 tangents on a double-double base
                # trajectory (the more accurate f64 Jacobian, 'dd4'), in block storage
                if verbose:
                    print(f"  newton {it}: |F| {nF:.2e}: no decrease along the f64-Jacobian step; retrying with the dd4 "
                          f"Jacobian (M > {DENSE_M_MAX}: no exact dense Jacobian)", flush=True)
                # jac_mutate is the f64 step's: the retry's Jacobian is formed without it, as the exact one is
                dh, dl, Fh, Fl, pmin, pmax = s.newton_mixed(zh, zl, **dict(mixed or {}, tangents=4, dd_base=True,
                                                                         jac_mutate=0))
            accepted, lam, th, tl, F1 = search(zh, zl, dh, dl, n0)
        if not accepted:
            hist.append(dict(it=it, F=nF, failed="line search", Delta=float(zh[-1]), t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  newton {it}: |F| {nF:.2e}: no decrease along the Newton step, giving up", flush=True)
            break
        zh, zl = th, tl
        rec = dict(it=it, F=nF, dz=dd_norm(dh, dl), lam=lam, dDelta=float(dh[-1] + dl[-1]) * lam, Delta=float(zh[-1]),
                   piv=(pmin, pmax), t=round(time.time() - t0, 1))
        rec.update(info)
        hist.append(rec)
        if (dd_finish and cur in ("f64h", "f64g", "f64hg") and s.m <= DENSE_M_MAX
                and (lam < 0.25 or info.get("retry_dd") or (info.get("products") and not info.get("gmres_converged", True)))):
            cur = "dd"
            rec["switch_dd"] = True
        if verbose:
            print(f"  newton {it}: |F| {nF:.2e} |dz| {rec['dz']:.2e} lam {lam:.3g} dDelta {rec['dDelta']:+.2e} "
                  f"Delta {zh[-1]:.15f} piv {pmin:.1e}..{pmax:.1e}  t {rec['t']}s", flush=True)
        Fb = [h["F"] for h in list(prior or []) + hist if "lam" in h]
        # (below tol the next iteration converges: no stall)
        if ls and not F1 < tol and stalled(Fb, F1, stall, stall_factor):
            hist.append(dict(it=it, F=F1, failed="stall", F_from=Fb[-stall], steps=stall, Delta=float(zh[-1]),
                             t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  newton {it}: |F| {Fb[-stall]:.2e} -> {F1:.2e} over {stall} accepted steps, not below "
                      f"{stall_factor:g} of it: a stall, giving up", flush=True)
            break
        if lam == 1.0:
            for c in range(chord):
                ch, cl, Fh2, Fl2 = s.chord(zh, zl)
                zh, zl = dd_add(zh, zl, ch, cl)
                if verbose:
                    print(f"    chord {c}: |F| {dd_norm(Fh2, Fl2):.2e} |dz| {dd_norm(ch, cl):.2e}", flush=True)
        if rec["dz"] * lam < 1e-31:
            break
    return zh, zl, hist


_NOTICED = set()  # the fallbacks already reported


def _converged(s, zh, zl, it, nF, dh, dl, pmin, pmax, info, cur, tol, dd_last, t0, verbose):
    """newton_solve's record of an iteration that starts below tol (nF, max |F| there), whose step dh, dl was formed
    there with cur's Jacobian; after mixed steps, dd_last's exact step, or else that step where |F| stays below tol.
    Returns (zh, zl, record)."""
    rec = dict(it=it, F=nF, dz=dd_norm(dh, dl), Delta=float(zh[-1]), piv=(pmin, pmax), t=round(time.time() - t0, 1))
    rec.update(info)
    polish = ""
    if dd_last and cur not in ("dd", "f64") and s.m <= DENSE_M_MAX:
        zh, zl, extra = exact_last_step(s, zh, zl, tol)
        rec.update(extra)
        polish = f"; one exact step, |F| {extra['F_last']:.2e}"
    elif cur != "dd":
        # Linear convergence leaves an error of about this step's size in the weakly determined (near-null)
        # directions, which |F| does not see. The step is already computed: take it if |F| stays below tol.
        th, tl = dd_add(zh, zl, dh, dl)
        Th, Tl = s.residual(th, tl)
        n1 = dd_norm(Th, Tl)
        if n1 < tol:
            zh, zl = th, tl
            rec.update(polished=True, F_polished=n1)
            polish = f"; last step taken, |F| {n1:.2e}"
    if verbose:
        print(f"  newton {it}: |F| {nF:.2e} converged (last |dz| {dd_norm(dh, dl):.1e}) Delta {zh[-1]:.15f}{polish}",
              flush=True)
    return zh, zl, rec


def _loop_mixed(s):
    """whether the build's newton_loop runs mixed steps (its mixed option); a notice once where it does not"""
    ok = "mixed=" in (getattr(s.newton_loop, "__text_signature__", None) or "")
    if not ok and "newton_loop mixed" not in _NOTICED:
        _NOTICED.add("newton_loop mixed")
        print("  note: this hpkernel's Solver.newton_loop has no mixed steps; newton_solve runs its Python loop for "
              "jac f64 and f64h", flush=True)
    return ok


# the options of gmres_refine that Solver.newton_loop's gcr takes, and jvp_mutate, which only it takes (model.rs
# JVP_MUT_* for its products: the control of hp/loop_check.py)
_GCR_KEYS = {"max_products", "step_tol", "confirm", "cut", "jvp_mutate"}


def _loop_gcr(s):
    """whether the build's newton_loop refines the mixed steps (its gcr option); a notice once where it does not"""
    ok = "gcr=" in (getattr(s.newton_loop, "__text_signature__", None) or "")
    if not ok and "newton_loop gcr" not in _NOTICED:
        _NOTICED.add("newton_loop gcr")
        print("  note: this hpkernel's Solver.newton_loop has no correction loop; newton_solve runs its Python loop for "
              "jac f64g and f64hg", flush=True)
    return ok


def _retry_note(m, it, F):
    """the log line of a mixed step that no trial passed, before its retry, at M = m"""
    if m <= DENSE_M_MAX:
        return f"  newton {it}: |F| {F:.2e}: no decrease along the f64-Jacobian step; retrying with the exact Jacobian"
    return (f"  newton {it}: |F| {F:.2e}: no decrease along the f64-Jacobian step; retrying with the dd4 Jacobian "
            f"(M > {DENSE_M_MAX}: no exact dense Jacobian)")


def _loop_g(g, merit):
    """newton_loop's observer's last tuple, (products, converged, changes, t_prod), with the merit after them when the
    call passed a basis; a kernel and a driver that disagree on its length stop here, not in an unpacking"""
    if len(g) != 4 + merit:
        raise RuntimeError(f"Solver.newton_loop's observer got {len(g)} values in its last tuple, where this driver "
                           f"expects {4 + merit} ({'with' if merit else 'without'} a basis): the kernel and driver.py "
                           f"disagree; rebuild hp with hp/build.sh")
    return g


def _newton_loop(s, zh, zl, tol, it_max, verbose, max_halvings, stall, stall_factor, prior, armijo, jac="dd",
                 mixed=None, dd_finish=True, dd_last=False, gmres=None):
    """newton_solve's loop on Solver.newton_loop (multisolver's Armijo rule, and for jac "f64g" and "f64hg" its gcr on
    the mixed steps): the observer keeps the Python loop's records, log lines, stall rule, switch to exact steps
    (dd_finish) and stop on a step below 1e-31, and the converged point's step is newton_step's with the Jacobian in
    use, as there"""
    hist = []
    t0 = time.time()
    last = [t0]  # when the previous step was observed
    cur = jac
    # read before the loop: newton_loop holds the solver while the observer runs
    m = s.m

    def observe(it, F, F1, lam, dz, dzh, dzl, Delta, piv, tm, fresh, g):
        nonlocal cur
        pmin, pmax = piv
        tr, tj, tf, ts = tm
        products, converged, changes, t_prod = _loop_g(g, False)
        now = time.time()
        wall, last[0] = now - last[0], now
        rec = dict(it=it, F=F, dz=dz, lam=lam, dDelta=float(dzh + dzl) * lam, Delta=Delta, piv=(pmin, pmax),
                   t=round(now - t0, 1))
        # the loop's residual at a step's start is the last trial's, so t_res is the trials'; in block storage
        # step_timing's second entry is only the fill, so the Jacobian is the step's wall time less the other parts
        rec.update(t_call=wall, t_res=tr, t_jac=wall - tr - tf - ts - t_prod, t_fill=tj, t_lu=tf, t_solve=ts,
                   t_prod=t_prod, products=products)
        if products:
            rec.update(gmres_converged=converged, changes=[float(f"{c:.2e}") for c in changes])
        if cur != jac:
            rec["jac"] = cur
        # a mixed step on fresh factors took the retry's LU
        retried = cur != "dd" and fresh
        if retried and m <= DENSE_M_MAX:
            rec["retry_dd"] = True
        hist.append(rec)
        word = True
        if (dd_finish and cur in ("f64h", "f64g", "f64hg") and m <= DENSE_M_MAX
                and (lam < 0.25 or rec.get("retry_dd") or (products and not converged))):
            cur = "dd"
            rec["switch_dd"] = True
            word = "dd"
        if verbose:
            if retried:
                print(_retry_note(m, it, F), flush=True)
            print(f"  newton {it}: |F| {F:.2e} |dz| {dz:.2e} lam {lam:.3g} dDelta {rec['dDelta']:+.2e} "
                  f"Delta {Delta:.15f} piv {pmin:.1e}..{pmax:.1e}  t {rec['t']}s", flush=True)
        Fb = [h["F"] for h in list(prior or []) + hist if "lam" in h]
        if not F1 < tol and stalled(Fb, F1, stall, stall_factor):
            hist.append(dict(it=it, F=F1, failed="stall", F_from=Fb[-stall], steps=stall, Delta=Delta,
                             t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  newton {it}: |F| {Fb[-stall]:.2e} -> {F1:.2e} over {stall} accepted steps, not below "
                      f"{stall_factor:g} of it: a stall, giving up", flush=True)
            return False
        if dz * lam < 1e-31:
            return False
        return word

    kw = {}
    if jac != "dd":
        kw = dict(mixed or {}, mixed=True, retry_dd4=m > DENSE_M_MAX)
        if jac in ("f64h", "f64hg"):
            kw["horizon_dd"] = HORIZON_DD
        if jac in ("f64g", "f64hg"):
            g = dict(GMRES, **(gmres or {}))
            kw.update(gcr=(g["max_products"], g["step_tol"], g["confirm"]), cut=g.get("cut", True),
                      jvp_mutate=g.get("jvp_mutate", 0))
    zh, zl, stop, steps, fend = s.newton_loop(zh, zl, tol, it_max, max_halvings, armijo, observe, **kw)
    if stop == "tol":
        dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, cur, mixed, gmres)
        if cur != jac:
            info = dict(info, jac=cur)
        zh, zl, rec = _converged(s, zh, zl, steps, dd_norm(Fh, Fl), dh, dl, pmin, pmax, info, cur, tol, dd_last, t0,
                                 verbose)
        hist.append(rec)
    elif stop == "no_decrease":
        hist.append(dict(it=steps, F=fend, failed="line search", Delta=float(zh[-1]), t=round(time.time() - t0, 1)))
        if verbose:
            # a mixed step fails only after its retry
            if cur != "dd":
                print(_retry_note(m, steps, fend), flush=True)
            print(f"  newton {steps}: |F| {fend:.2e}: no decrease along the Newton step, giving up", flush=True)
    elif stop == "not_finite":
        # the Python loop forms the step at a residual that is not finite before its line search refuses it, or the
        # factorization raises: that iteration is taken there, for the same LU, record or error. Accepted trials are
        # finite, so this is the first step's start, where cur is jac.
        zh, zl, h = newton_solve(s, zh, zl, tol=tol, it_max=1, verbose=verbose, max_halvings=max_halvings,
                                 armijo=armijo, engine="py", _it0=steps, jac=jac, mixed=mixed, gmres=gmres,
                                 dd_finish=dd_finish, dd_last=dd_last)
        hist += h
    return zh, zl, hist


_RS_BITS = 256  # fixed-point bits of resample_z's cosine table, against f64's 53
_RS_MUT = 0  # the controls of resample_check.py: 1 table entries off, 2 Nyquist weight, 3 top harmonic dropped, 4 parities swapped


@functools.lru_cache(maxsize=None)
def _resample_kernel(M_old, M_new, odd, mut=0):
    """rows[n][m] = sum over the harmonics k of the block's parity (odd or even k) of w_k round(2^_RS_BITS cos(2 pi k d / N)),
    d = n M_old - m M_new, N = 2 M_old M_new, w_k the weights of the trigonometric sum (1 at k = 0 and M_old, else 2); and
    eh, the bound of the error of an entry in the same unit (one per table entry, which is rounded from a cos at 64 more bits)."""
    N = 2 * M_old * M_new
    ks = [(k, 1 if k == 0 or (k == M_old and mut != 2) else 2) for k in range(int(odd != (mut == 4)), min(M_old, M_new) + 1, 2)]
    if mut == 3:
        ks = ks[:-1]
    tab = {}

    def cint(q):
        q = min(q % N, N - q % N)
        if q not in tab:
            tab[q] = int(mp.nint(mp.ldexp(mp.cospi(mp.mpf(2 * q) / N), _RS_BITS))) + ((1 << _RS_BITS - 48) if mut == 1 and q % 3 == 0 else 0)
        return tab[q]

    Hd, rows = {}, []
    with mp.workprec(_RS_BITS + 64):
        for n in range(M_new):
            row = []
            for m in range(M_old):
                d = (n * M_old - m * M_new) % N
                d = min(d, N - d)
                if d not in Hd:
                    Hd[d] = sum(w * cint(k * d) for k, w in ks)
                row.append(Hd[d])
            rows.append(row)
    return rows, sum(w for _, w in ks)


def _resample_sums(f, M_old, M_new, odd):
    """One field block, f the M_old samples (f64) of a function with f(tau + pi) = +-f(tau) (odd: -): integers A_n and D with
    the resampled value y_n = A_n / D, and e, the bound of |A_n - D y_n|. y_n = (1/M_old) sum_m f_m sum_k w_k cos(k (tau_n -
    tau_m)), over the k of the block's parity: the full-circle trigonometric interpolation of numpy's rfft path with the
    two halves of the circle folded together. The f_m are exact dyadic rationals, so the sums are exact integers."""
    rows, eh = _resample_kernel(M_old, M_new, odd, _RS_MUT)
    ratios = [float(v).as_integer_ratio() for v in f]
    e = [d.bit_length() - 1 for _, d in ratios]
    s = max(e)
    fi = [a << (s - x) for (a, _), x in zip(ratios, e)]
    return [sum(map(operator.mul, fi, row)) for row in rows], M_old << (s + _RS_BITS), eh * sum(map(abs, fi))


def resample_z(zh, M_old, M_new, K, method="exact"):
    """Change the tau grid: every field block resampled (trigonometric interpolation of the f64 values zh, lo parts
    dropped). "exact": each value is the exact interpolation of zh, rounded once to f64, from integer arithmetic and a
    cosine table of mpmath (no FFT, no libm), so the same bits on every platform; "numpy": numpy's rfft and exp, whose
    last bits depend on the platform."""
    if method == "numpy":
        return resample_z_numpy(zh, M_old, M_new, K)
    if method != "exact":
        raise ValueError(f"resample_z: method must be 'exact' or 'numpy', not {method!r}")
    zh = np.asarray(zh, dtype=np.float64)
    if not np.isfinite(zh).all():
        raise ValueError("resample_z: the state is not finite")
    M_old, M_new = int(M_old), int(M_new)
    parity = ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]
    out = []
    for j in range(4 * (K + 1)):
        A, D, _ = _resample_sums(zh[j * M_old:(j + 1) * M_old], M_old, M_new, parity[j] == "odd")
        out.append(np.array([a / D for a in A]))
    zn = np.concatenate(out + [zh[-1:]])
    return zn, np.zeros_like(zn)


def resample_z_numpy(zh, M_old, M_new, K):
    """Change the tau grid: every field block resampled (trigonometric interpolation, f64; lo parts dropped)."""
    nf = 4 * (K + 1)
    parity = ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]
    out = []
    for j in range(nf):
        f = zh[j * M_old:(j + 1) * M_old]
        full = np.r_[f, -f] if parity[j] == "odd" else np.r_[f, f]
        c = np.fft.rfft(full) / (2 * M_old)
        if M_new < M_old:
            c = c[:M_new + 1]
        th = 2 * np.pi * np.arange(M_new) / (2 * M_new)
        k = np.arange(len(c))
        w = np.where((k == 0) | (k == M_old), 1.0, 2.0)
        out.append((w * c[None, :] * np.exp(1j * k[None, :] * th[:, None])).real.sum(1))
    zn = np.concatenate(out + [zh[-1:]])
    return zn, np.zeros_like(zn)


def save(path, zh, zl, meta):
    np.savez(path, zh=zh, zl=zl, meta=json.dumps(meta))


def load(path):
    d = np.load(path)
    return d["zh"], d["zl"], json.loads(str(d["meta"]))


def renode(s, zh, zl, nodes_old, nodes_new, M, h=0.004, beyond="horizon"):
    """Solution vector for a new node set: each new node state from the old solution (Taylor integration from
    the nearest old node below, the centre series below the first old node, or the horizon series beyond the last
    old node). Centre and horizon data and Delta are kept. s: a Solver for the old layout (provides the integrator
    and both series). beyond="integrate": a node beyond the last old node by Taylor integration outward from it
    instead (the old path; it can pass the horizon series' nearest singularity, D 3.075, M 256: NaN at 0.975)."""
    K0 = len(nodes_old)
    st = lambda i: (zh[2 * M + 4 * M * i: 2 * M + 4 * M * (i + 1)], zl[2 * M + 4 * M * i: 2 * M + 4 * M * (i + 1)])
    ch = cl = hh = None
    out_h, out_l = [zh[:2 * M]], [zl[:2 * M]]
    for x in nodes_new:
        if x in nodes_old:
            a, b = st(nodes_old.index(x))
        elif x < nodes_old[0]:
            # the centre series in its scaled variable x / sigma, as the horizon's below (D 3.0155, kc 100: the
            # unscaled coefficients overflow to inf)
            if ch is None:
                ch, cl = s.series(zh, zl, 0, True)
                ch = (ch + cl).reshape(-1, 4, M)
                csig = s.series_scale(0)
            v = np.zeros((4, M))
            for k in range(ch.shape[0] - 1, -1, -1):
                v = v * (x / csig) + ch[k]
            a, b = v.ravel(), np.zeros(4 * M)
        elif x > nodes_old[-1] and beyond == "horizon":
            # the horizon series at u = 1 - x, in its scaled variable u / sigma (the unscaled coefficients of a high
            # order overflow f64 where the series' radius is small)
            if hh is None:
                hh, hl = s.series(zh, zl, 1, True)
                hh = (hh + hl).reshape(-1, 4, M)
                sig = s.series_scale(1)
            t = (1.0 - x) / sig
            v = np.zeros((4, M))
            for k in range(hh.shape[0] - 1, -1, -1):
                v = v * t + hh[k]
            a, b = v.ravel(), np.zeros(4 * M)
        else:
            i = max(j for j in range(K0) if nodes_old[j] <= x)
            sh, sl = st(i)
            nst = max(2, int(np.ceil((x - nodes_old[i]) / h)))
            xs = list(np.linspace(nodes_old[i], x, nst + 1))
            xs[-1] = x
            a, b = s.integrate(zh, zl, sh, sl, xs)
        out_h.append(np.asarray(a)); out_l.append(np.asarray(b))
    K = len(nodes_old)
    tail = slice(2 * M + 4 * M * K, None)
    zn_h = np.concatenate(out_h + [zh[tail]])
    zn_l = np.concatenate(out_l + [zl[tail]])
    return zn_h, zn_l


def _predictor(name, engine):
    """hpkernel's lagrange or hermite (multisolver's predict) for a predictor's engine, or None for the Python form:
    "auto" takes it where the build has it, "py" never, "rust" or an error"""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine == "py":
        return None
    f = getattr(_hpkernel, name, None)
    if f is None:
        if engine == "rust":
            raise RuntimeError(f"engine 'rust' needs hpkernel.{name} (hp/build.sh)")
        if name not in _NOTICED:
            _NOTICED.add(name)
            print(f"  note: this hpkernel has no {name}; the predictor runs in Python", flush=True)
    return f


def _f64(z):
    """an f64 state as one contiguous part"""
    return [np.ascontiguousarray(np.asarray(z, dtype=float))]


def predict(hist, D, engine="auto"):
    """Lagrange extrapolation of z (f64) from the last up to 4 (D, z) pairs.
    engine: "auto" multisolver's predict::lagrange (hpkernel.lagrange) where the build has it, "py" the sum here, "rust"
    lagrange or an error. lagrange forms the weights from the exact differences of the D values and sums in
    double-double, rounded once to f64 at the end; the sum here rounds each weight and term to f64, so the two differ by
    a few ulps of sum_i |w_i z_i| (hp/predict_check.py)."""
    pts = hist[-4:]
    f = _predictor("lagrange", engine)
    if f is not None:
        return np.asarray(f([float(p[0]) for p in pts], [_f64(p[1]) for p in pts], float(D))[0])
    Ds = [p[0] for p in pts]
    out = np.zeros_like(pts[-1][1])
    for i, (Di, zi) in enumerate(pts):
        w = 1.0
        for j, Dj in enumerate(Ds):
            if j != i:
                w *= (D - Dj) / (Di - Dj)
        out = out + w * zi
    return out


def tangent(s_of_D, s, D, zh, zl, h=1e-7, engine="auto", refine=0):
    """dz/dD at a converged point: -J^-1 dF/dD with the LU stored in s (from the last Newton call at z) and dF/dD by
    central differences in D (the step points of s are reused).
    engine: "auto" multisolver's predict::tangent_with (Solver.tangent) for a Solver whose build has it, "py" the
    difference here, "rust" Solver.tangent or an error. Solver.tangent takes dF/dD at s's own D from the residual's
    jet in D, exact where the difference here is off by h^2 times the third derivative, and solves with the same LU,
    refine times refined by exact products J v (hp/predict_check.py)."""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine != "py" and isinstance(s, Solver) and hasattr(s, "tangent"):
        th, tl = s.tangent(np.ascontiguousarray(zh), np.ascontiguousarray(zl), refine=refine)
        return np.asarray(th) + np.asarray(tl)
    if engine == "rust":
        raise RuntimeError("engine 'rust' needs a Solver whose build has Solver.tangent (hp/build.sh)")
    segs = s.get_segs()
    sp, sm = s_of_D(D + h), s_of_D(D - h)
    sp.set_segs(segs)
    sm.set_segs(segs)
    Fp, Fm = sp.residual(zh, zl), sm.residual(zh, zl)
    dF = ((Fp[0] - Fm[0]) + (Fp[1] - Fm[1])) / (2 * h)
    th, tl = s.lu_solve(-dF, np.zeros_like(dF))
    return th + tl


def hermite(D0, z0, t0, D1, z1, t1, D, engine="auto"):
    """cubic Hermite through (D0, z0, z0') and (D1, z1, z1'), evaluated at D (extrapolation).
    engine: as predict's, with multisolver's predict::hermite (hpkernel.hermite), its weights from the exact
    differences of the D values and its sum in double-double, rounded once to f64."""
    f = _predictor("hermite", engine)
    if f is not None:
        return np.asarray(f(float(D0), _f64(z0), _f64(t0), float(D1), _f64(z1), _f64(t1), float(D))[0])
    h = D1 - D0
    u = (D - D0) / h
    h00 = 2 * u ** 3 - 3 * u ** 2 + 1
    h10 = u ** 3 - 2 * u ** 2 + u
    h01 = -2 * u ** 3 + 3 * u ** 2
    h11 = u ** 3 - u ** 2
    return h00 * z0 + h10 * h * t0 + h01 * z1 + h11 * h * t1


LM_MUS = (0.0, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0)
# Solver.lm_loop's first damping, the smallest nonzero one of the loop here (G + mu^2 diag(G) at mu 1e-8): its first
# step is then the Gauss-Newton step the loop here takes at mu 0 where that decreases |F|. multisolver's own 1e-3 falls
# by at most 1/3 per step and left max |F| at 1e-17 after 20 steps from Delta + 1e-6 at D 4, M 48 (hp/lm_check.py)
LM_TAU = LM_MUS[1] ** 2


def lm_solve(s, zh, zl, tol=1e-27, it_max=20, mus=LM_MUS, verbose=True, newton_after=1e-12, engine="auto",
             mutate=0):
    """Levenberg-Marquardt (Marquardt scaling) in double-double: each iteration tries every mu and keeps the
    step with the smallest |F|_2; once |F| < newton_after it hands over to newton_solve. If Newton raises there (a
    Jacobian it cannot factor, such as a singular one at the root, or a failed evaluation), LM goes on from its last
    accepted state and does not hand over again; the iteration's history record gets handover_failed. Returns zh, zl,
    history.
    engine: "auto" runs the LM steps on multisolver's Levenberg-Marquardt (Solver.lm_loop, _lm_loop below) for a Solver
    with the default mus where the build has it, and this loop otherwise; "py" this loop; "rust" lm_loop or an error.
    multisolver's method adapts a single mu by the gain ratio (Nielsen's rule), from LM_TAU, where this loop tries every
    mu each step and keeps the best, so the LM steps differ and the two meet at the handover's Newton: the end is the
    same to Newton's tolerance, not bit for bit (hp/lm_check.py). The handover and the records stay here.
    mutate: Solver.lm_loop's control (1: the Jacobian's Delta column zeroed), for the rust engine only."""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    # a wrapper of the Solver (a pinned offset, say) changes the residual that lm_loop would not see
    loop_ok = isinstance(s, Solver) and tuple(mus) == LM_MUS
    if engine == "rust" and not loop_ok:
        raise ValueError("engine 'rust' runs on a Solver itself, with the default mus")
    if mutate and engine != "rust":
        raise ValueError("mutate is lm_loop's control: engine 'rust' only")
    if engine != "py" and loop_ok:
        if hasattr(s, "lm_loop"):
            return _lm_loop(s, zh, zl, tol, it_max, verbose, newton_after, mutate)
        if engine == "rust":
            raise RuntimeError("this hpkernel has no Solver.lm_loop; rebuild hp with hp/build.sh")
        if "lm_loop" not in _NOTICED:
            _NOTICED.add("lm_loop")
            print("  note: this hpkernel has no Solver.lm_loop; lm_solve runs its Python loop", flush=True)
    hist = []
    t0 = time.time()
    handover = True
    for it in range(it_max):
        steps, Fh, Fl = s.lm_steps(zh, zl, list(mus))
        n0 = rnorm(Fh, Fl)
        best = None
        for mu, (dh, dl) in zip(mus, steps):
            th, tl = dd_add(zh, zl, np.asarray(dh), np.asarray(dl))
            Th, Tl = s.residual(th, tl)
            n1 = rnorm(Th, Tl)
            if np.isfinite(n1) and (best is None or n1 < best[0]):
                best = (n1, mu, th, tl, dd_norm(np.asarray(dh), np.asarray(dl)))
        hist.append(dict(it=it, F=dd_norm(Fh, Fl), lm=True, t=round(time.time() - t0, 1)))
        if best is None or best[0] >= n0:
            if verbose:
                print(f"  lm {it}: |F|_2 {n0:.2e}: no mu decreases it", flush=True)
            break
        n1, mu, zh, zl, dz = best
        if verbose:
            print(f"  lm {it}: |F|_2 {n0:.2e} -> {n1:.2e} (mu {mu:g}, |dz| {dz:.1e}) Delta {zh[-1]:.15f} t {time.time() - t0:.0f}s",
                  flush=True)
        if handover and n1 < newton_after:
            try:
                zh2, zl2, h2 = newton_solve(s, zh, zl, tol=tol, it_max=8, verbose=verbose)
            except ValueError as e:
                handover = False
                hist[-1]["handover_failed"] = str(e)
                if verbose:
                    print(f"  lm {it}: Newton failed ({e}); LM goes on without it", flush=True)
                continue
            return zh2, zl2, hist + h2
    return zh, zl, hist


def _lm_loop(s, zh, zl, tol, it_max, verbose, newton_after, mutate=0):
    """lm_solve's iteration on Solver.lm_loop: LM steps until max |F| <= newton_after, then newton_solve from there
    as lm_solve hands over; if Newton raises, LM goes on from its last state to tol, without handing over again. One
    record per LM step (max |F| before it, lm, mu), and one more for an LM run that stops short of its tolerance with
    steps left (no mu lowers |F|), as lm_solve's; the log lines follow each LM run."""
    hist = []
    t0 = time.time()
    handover = newton_after > 0
    left = it_max
    while left > 0:
        zh, zl, conv, fn, mus, _ = s.lm_loop(zh, zl, newton_after if handover else tol, left, tau=LM_TAU,
                                              mutate=mutate)
        zh, zl = np.asarray(zh), np.asarray(zl)
        for k, mu in enumerate(mus):
            hist.append(dict(it=len(hist), F=fn[k], lm=True, mu=mu, t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  lm {len(hist) - 1}: |F| {fn[k]:.2e} -> {fn[k + 1]:.2e} (mu {mu:.1e}) t {time.time() - t0:.0f}s",
                      flush=True)
        stuck = not conv and len(mus) < left
        left -= len(mus)
        if stuck:
            hist.append(dict(it=len(hist), F=fn[-1], lm=True, t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  lm {len(hist) - 1}: |F| {fn[-1]:.2e}: no mu decreases it", flush=True)
        if not conv or not handover:
            break
        try:
            zh2, zl2, h2 = newton_solve(s, zh, zl, tol=tol, it_max=8, verbose=verbose)
        except ValueError as e:
            handover = False
            if hist:
                hist[-1]["handover_failed"] = str(e)
            if verbose:
                print(f"  lm: Newton failed ({e}); LM goes on without it", flush=True)
            continue
        return zh2, zl2, hist + h2
    return zh, zl, hist


def _rust_seed(seed):
    """seed + 1 for Solver.weak_subspace (multisolver's start needs a seed above 0, as a u64), or None for a seed it
    cannot take (None, a Generator, a negative or too large integer), which numpy's default_rng takes"""
    if isinstance(seed, (int, np.integer)) and 0 <= seed < 2**64 - 1:
        return int(seed) + 1
    return None


def _weak_rust(s, w, iters, seed, engine, lu):
    """(basis, sigma) of Solver.weak_subspace (multisolver's subspace::weak_subspace on the stored LU, lu "dd" or "qd")
    for the engine of weak_subspace and its kin, or None for their Python iteration: "auto" takes it for a Solver whose
    build has it and that has such an LU stored (a double-double LU in block storage goes to the Python iteration,
    which solves with it; so does a seed the binding cannot take, _rust_seed); "rust" takes it or raises"""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine == "py":
        return None
    # a wrapper of the Solver (a pinned offset, say) keeps the Python iteration, which calls its own solves
    if isinstance(s, Solver) and hasattr(s, "weak_subspace"):
        rs = _rust_seed(seed)
        if rs is None:
            if engine == "rust":
                raise ValueError(f"engine 'rust' takes an integer seed from 0 to 2^64 - 2, not {seed!r}")
            return None
        try:
            B, sig = s.weak_subspace(w, iters, seed=rs, lu=lu)
        except ValueError:
            if engine == "rust":
                raise
            return None
        return np.asarray(B), np.asarray(sig)
    if engine == "rust":
        raise RuntimeError("engine 'rust' needs a Solver whose build has Solver.weak_subspace (hp/build.sh)")
    if isinstance(s, Solver) and "weak_subspace" not in _NOTICED:
        _NOTICED.add("weak_subspace")
        print("  note: this hpkernel has no Solver.weak_subspace; the weak directions come from the Python iteration",
              flush=True)
    return None


def weak_subspace(s, w, iters=8, seed=0, engine="auto"):
    """Orthonormal basis (L, w) of the w weakest right singular directions of the Jacobian whose LU is stored in s
    (inverse subspace iteration on (J^T J)^-1, f64 directions).
    engine (_weak_rust): "auto" takes them from multisolver's subspace::weak_subspace (Solver.weak_subspace) where it
    can, else from the iteration here; "py" the iteration here; "rust" Solver.weak_subspace or an error. The two start
    from different vectors (numpy's generator here, multisolver's xorshift), orthonormalize differently (QR here,
    Gram-Schmidt twice there) and multisolver keeps each product's transpose solve in double-double where the
    iteration here rounds it to f64, so they agree to the iteration's convergence, not bit for bit
    (hp/subspace_check.py). multisolver's basis is its Rayleigh-Ritz vectors, weakest first."""
    r = _weak_rust(s, w, iters, seed, engine, "dd")
    if r is not None:
        return r[0]
    L = s.size
    V = np.linalg.qr(np.random.default_rng(seed).standard_normal((L, w)))[0]
    for _ in range(iters):
        V = np.linalg.qr(_normal_solve(s, V))[0]
    return V


def _normal_solve(s, V):
    """(J^T J)^-1 V column by column with the stored LU, hi parts only: y = J^-T v, then J^-1 y. All columns at once
    (Solver.lu_solve_many: 8 per lane vector, in parallel; bitwise the per-column solves) when the kernel has it."""
    L, w = V.shape
    if hasattr(s, "lu_solve_many"):
        Z = np.zeros((w, L))
        Y = np.asarray(s.lu_solve_many(np.ascontiguousarray(V.T), Z, transpose=True)[0])
        return np.asarray(s.lu_solve_many(np.ascontiguousarray(Y), Z)[0]).T.copy()
    zl = np.zeros(L)
    W = np.empty_like(V)
    for j in range(w):
        y = np.asarray(s.lu_solve_t(np.ascontiguousarray(V[:, j]), zl)[0])
        W[:, j] = np.asarray(s.lu_solve(np.ascontiguousarray(y), zl)[0])
    return W


def junk_subspace(s, w, delta_max=1e-9, iters=8, engine="auto", sigma_floor=0.0):
    """Rayleigh-Ritz on the w weakest right singular directions; keep those whose Delta component is below delta_max
    (the near-null centre directions, which the equations fix only to tol / sigma and Delta does not feel), and those
    whose singular value is below sigma_floor whatever their Delta component: below the LU's rounding a direction's
    vector is rounding too, and its Delta component says nothing.
    Returns (orthonormal basis, sigmas kept, sigmas dropped). engine: as weak_subspace's; multisolver's directions
    are already its Rayleigh-Ritz vectors, with their singular values."""
    L = s.size
    r = _weak_rust(s, w, iters, 0, engine, "dd")
    if r is not None:
        X, sig = r
        keep = (np.abs(X[-1, :]) < delta_max) | (sig < sigma_floor)
        return np.linalg.qr(X[:, keep])[0] if keep.any() else np.zeros((L, 0)), sig[keep], sig[~keep]
    V = weak_subspace(s, w, iters=iters, engine="py")
    W = _normal_solve(s, V)
    H = V.T @ W
    ev, U = np.linalg.eigh((H + H.T) / 2)
    X = V @ U
    X /= np.linalg.norm(X, axis=0)
    sig = 1 / np.sqrt(np.maximum(ev, 1e-300))
    keep = (np.abs(X[-1, :]) < delta_max) | (sig < sigma_floor)
    return np.linalg.qr(X[:, keep])[0] if keep.any() else np.zeros((L, 0)), sig[keep], sig[~keep]


def delta_correction(s, Fh, Fl):
    """Linearised Delta correction -y.F, y = J^-T e_Delta, with the LU stored by the last s.newton call. The dot
    product is multidouble's dd_dot (double-double, to about (L / 8 + 12) 2^-106 of sum |y_i F_i|), the result
    rounded to f64.
    Until 2026-10-25 it was an f64 dot product of the rounded vectors, whose error grows with sum |y_i F_i| (|y| reaches
    1e15 at large D); for a residual that cancels in y.F (a planted one, far from convergence) it lost the result (comms
    2026-10-25, T57). At T48's 319 saved states the two differ by at most 1.9e-22 (2e-4 of the correction;
    delta_correction_check.py)."""
    L = s.size
    e = np.zeros(L)
    e[-1] = 1.0
    yh, yl = s.lu_solve_t(e, np.zeros(L))
    hi, _ = dd_dot(np.asarray(yh), np.asarray(yl), np.asarray(Fh), np.asarray(Fl))
    return float(-hi)


def deflated_newton(s, zh, zl, tol=1e-27, it_max=20, w=24, verbose=True, max_halvings=12, junk_only=False,
                    delta_max=1e-9, delta_tol=1e-14, jac="dd", mixed=None, gmres=None, dd_finish=True, dd_last=False,
                    engine="auto", _mutate=None):
    """Newton in phases, all with backtracking on |F|_2:
    1. 'all': the step J^-1(-F) with its component in the w weakest right singular directions removed, so the
       well-determined part converges without its second-order error leaking into them;
    2. 'sel' (junk_only): only the weak directions without Delta content (|Delta component| < delta_max) are removed,
       so the selection directions converge while the near-null centre ("junk") directions stay on the predictor's
       smooth trend (the equations fix them only to tol / sigma, and Delta does not feel them);
    3. 'full': plain Newton, if the previous phase stalls above tol.
    A phase ends when |F| stops dropping by a factor 0.3 per step or a step finds no decrease.
    jac="f64": the steps and the stored LU (from which the weak directions are computed) come from the mixed-precision
    step s.newton_mixed(**mixed) (block storage above M = 128) instead of the exact Jacobian.
    jac="f64h", "f64g", "f64hg" (the large-D variants of newton_step, notes/LARGE_D_MIXED.md; gmres: options of
    gmres_refine): likewise the weak subspace comes from the step's stored f64 LU; at convergence the step already
    computed is taken if |F| stays below tol (as newton_solve does: the convergence is linear); and with the correction
    loop (f64g, f64hg) the linearised Delta correction is the Delta component of the refined step (equal to
    -dDelta/dF . F for the exact J), since the stored LU is not the Jacobian the step solves with. "dd" and "f64" keep
    the loop of wip/high-m 2b3b253 unchanged.
    dd_finish (f64h, f64g, f64hg): in the plain-Newton phase, once a mixed step is cut below lam = 1/4 by the line
    search or finds no decrease, or its correction loop ends without converging, the remaining steps are exact
    (dd). Near the double-double floor at large D the residual lies in the weakest directions, which an f64 LU does
    not resolve (notes/LARGE_D_MIXED.md section 4); the exact steps finish there, and leave the exact LU stored for
    the sensitivities. Not above M = DENSE_M_MAX (no dense exact Jacobian there).
    dd_last (f64h, f64g, f64hg; default off): once |F| < tol, one exact step instead of taking the mixed step
    (exact_last_step): at D ~ 60 the mixed iterations stop just below tol with a residual along the weakest directions,
    which leaves Delta off by 1e-16..1e-15 where the exact Newton's is 1e-18 (notes/LARGE_D_MIXED.md section 4); the
    exact step costs one double-double Jacobian per solve and also leaves the exact LU for the sensitivities.
    engine: "auto" runs each phase's steps (jac "dd") on multisolver's Armijo rule with the phase's directions removed
    from every correction (Solver.newton_loop with its basis, _deflated_loop below) where the build has it, and this
    loop otherwise; "py" this loop; "rust" newton_loop or an error. multisolver removes the directions from the
    double-double correction, where the loop here removes them from the correction rounded to f64, so the two agree to
    the solve's tolerance, not bit for bit (hp/deflated_check.py). The mixed variants (jac other than "dd") run here.
    _mutate: the control of deflated_check.py ("delta": the rust engine's bases also hold Delta's direction)."""
    if jac not in JACS:
        raise ValueError(f"jac must be one of {JACS}, not {jac!r}")
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    loop_ok = (isinstance(s, Solver) and jac == "dd"
               and "basis=" in (getattr(getattr(s, "newton_loop", None), "__text_signature__", None) or ""))
    if engine == "rust" and not loop_ok:
        raise ValueError("engine 'rust' runs jac 'dd' on a Solver whose newton_loop takes a basis (hp/build.sh)")
    if _mutate and engine != "rust":
        raise ValueError("_mutate is the rust engine's control")
    if engine != "py" and loop_ok:
        return _deflated_loop(s, zh, zl, tol, it_max, w, verbose, max_halvings, junk_only, delta_max, delta_tol,
                              _mutate)
    if engine == "auto" and jac == "dd" and isinstance(s, Solver) and "deflated_loop" not in _NOTICED:
        _NOTICED.add("deflated_loop")
        print("  note: this hpkernel's newton_loop takes no basis; deflated_newton runs its Python loop", flush=True)
    hist = []
    t0 = time.time()
    # with junk_only there is no plain-Newton fallback: it would let the junk directions move to whatever tol / sigma
    # allows, and they then wreck the centre series; a stalled step is reported as failed (the scan halves dD)
    phases = ["all", "sel"] if junk_only else ["all", "full"]
    ph = 0
    V = {}
    n_prev = None
    cur = jac      # the variant of the next step (dd_finish switches it to dd)

    def dcorr(Fh, Fl, dz_delta):
        # the linearised Delta correction -dDelta/dF . F: by the stored LU's transpose solve (as before), or with the
        # correction loop the Delta component of the refined step (the same quantity for the exact J)
        return float(dz_delta) if cur in ("f64g", "f64hg") else delta_correction(s, Fh, Fl)

    for it in range(it_max):
        # (dd: s.newton; f64: s.newton_mixed(**mixed), as in 2b3b253; info: the step's seconds by part)
        dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, cur, mixed, gmres)
        info = dict(info, jac=cur)
        dz_delta = float(dh[-1] + dl[-1])
        nF = dd_norm(Fh, Fl)
        n0 = rnorm(Fh, Fl)
        mode = phases[ph]
        if nF < tol:
            rec = dict(it=it, F=nF, Delta=float(zh[-1]), piv=(pmin, pmax), mode=mode, accepted=True,
                       dDelta_est=dcorr(Fh, Fl, dz_delta), t=round(time.time() - t0, 1))
            polish = ""
            rec.update(info)
            if dd_last and cur not in ("dd", "f64") and s.m <= DENSE_M_MAX:
                zh, zl, extra = exact_last_step(s, zh, zl, tol)
                rec.update(extra)
                polish = f"; one exact step, |F| {extra['F_last']:.2e}"
            elif cur not in ("dd", "f64"):
                th, tl = dd_add(zh, zl, dh, dl)
                Th, Tl = s.residual(th, tl)
                n1 = dd_norm(Th, Tl)
                if n1 < tol:
                    zh, zl = th, tl
                    rec.update(polished=True, F_polished=n1)
                    polish = f"; last step taken, |F| {n1:.2e}"
            hist.append(rec)
            if verbose:
                print(f"  dn {it}: |F| {nF:.2e} converged, Delta {zh[-1]:.15f}{polish}", flush=True)
            break
        if junk_only and mode == "sel" and n_prev is not None and n0 > 0.3 * n_prev:
            # stalled with the junk frozen: accept if Delta no longer moves (the floor is junk residual)
            dd = dcorr(Fh, Fl, dz_delta)
            hist.append(dict(it=it, F=nF, Delta=float(zh[-1]), piv=(pmin, pmax), mode=mode, dDelta_est=dd,
                             accepted=abs(dd) < delta_tol, t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  dn {it}: stalled at |F| {nF:.1e} with junk frozen; Delta correction {dd:+.1e} -> "
                      f"{'accepted' if abs(dd) < delta_tol else 'failed'}", flush=True)
            break
        if n_prev is not None and n0 > 0.3 * n_prev and ph < len(phases) - 1:
            ph += 1
            mode = phases[ph]
            if verbose:
                print(f"  dn: phase '{phases[ph - 1]}' stalled at |F| {nF:.1e}; phase '{mode}'", flush=True)
        if mode in ("all", "sel"):
            if mode not in V:
                if mode == "all":
                    V[mode] = weak_subspace(s, w)
                else:
                    V[mode], sk, sd = junk_subspace(s, w, delta_max)
                    if verbose:
                        print(f"  dn: {V[mode].shape[1]} junk directions frozen (sigma {sk.min() if len(sk) else 0:.0e}.."
                              f"{sk.max() if len(sk) else 0:.0e}), {len(sd)} weak ones with Delta content solved", flush=True)
            d = dh + dl
            d = d - V[mode] @ (V[mode].T @ d)
            dh, dl = d, np.zeros_like(d)
        lam, accepted = 1.0, False
        for _ in range(max_halvings + 1):
            th, tl = dd_add(zh, zl, dh * lam, dl * lam)
            Th, Tl = s.residual(th, tl)
            n1 = rnorm(Th, Tl)
            if np.isfinite(n1) and n1 <= (1 - 1e-4 * lam) * n0:
                accepted = True
                break
            lam *= 0.5
        if verbose:
            print(f"  dn {it} [{mode}]: |F| {nF:.2e} -> {dd_norm(Th, Tl) if accepted else float('nan'):.2e} lam {lam:.3g} "
                  f"Delta {th[-1]:.15f} t {time.time() - t0:.0f}s"
                  + (f" ({info['products']} products)" if info and info.get("products") else ""), flush=True)
        rec = dict(it=it, F=nF, mode=mode, lam=lam, Delta=float(th[-1]), piv=(pmin, pmax), t=round(time.time() - t0, 1))
        rec.update(info)
        hist.append(rec)
        if (dd_finish and cur in ("f64h", "f64g", "f64hg") and mode == "full" and s.m <= DENSE_M_MAX
                and (not accepted or lam < 0.25 or (info.get("products") and not info.get("gmres_converged", True)))):
            cur = "dd"
            rec["switch_dd"] = True
            if verbose:
                print(f"  dn {it}: the remaining steps exact (dd)", flush=True)
            if not accepted:
                continue
        if not accepted:
            if junk_only and mode == "sel":
                dd = dcorr(Fh, Fl, dz_delta)
                hist.append(dict(it=it, F=nF, Delta=float(zh[-1]), piv=(pmin, pmax), mode=mode, dDelta_est=dd,
                                 accepted=abs(dd) < delta_tol, t=round(time.time() - t0, 1)))
                if verbose:
                    print(f"  dn {it}: no decrease with junk frozen at |F| {nF:.1e}; Delta correction {dd:+.1e}", flush=True)
                break
            if ph == len(phases) - 1:
                break
            ph += 1
            n_prev = None
            continue
        zh, zl = th, tl
        n_prev = n0
    return zh, zl, hist

def _deflated_loop(s, zh, zl, tol, it_max, w, verbose, max_halvings, junk_only, delta_max, delta_tol, mutate=None):
    """deflated_newton's loop (jac "dd") on Solver.newton_loop: each phase's steps on multisolver's Armijo rule with
    the phase's directions as newton_loop's basis. Each run starts from a newton_step at its point, as an iteration of
    deflated_newton does (its convergence test, the junk stall's Delta correction, the phase's directions from that
    LU, which newton_loop then forms again for its first step); the observer keeps the records and log lines and ends
    the run where the phase stalls (|F|_2 above 0.3 of its value one step before), and the phases and the ends stay
    here. A run that finds no decrease counts its failed step as an iteration, as deflated_newton's does."""
    hist = []
    t0 = time.time()
    phases = ["all", "sel"] if junk_only else ["all", "full"]
    ph = 0
    V = {}
    it = 0
    n_prev = None
    while it < it_max:
        mode = phases[ph]
        dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, "dd")
        nF = dd_norm(Fh, Fl)
        n0 = rnorm(Fh, Fl)
        if nF < tol:
            rec = dict(it=it, F=nF, Delta=float(zh[-1]), piv=(pmin, pmax), mode=mode, accepted=True,
                       dDelta_est=delta_correction(s, Fh, Fl), t=round(time.time() - t0, 1))
            rec.update(info)
            hist.append(rec)
            if verbose:
                print(f"  dn {it}: |F| {nF:.2e} converged, Delta {zh[-1]:.15f}", flush=True)
            break
        if junk_only and mode == "sel" and n_prev is not None and n0 > 0.3 * n_prev:
            dd = delta_correction(s, Fh, Fl)
            hist.append(dict(it=it, F=nF, Delta=float(zh[-1]), piv=(pmin, pmax), mode=mode, dDelta_est=dd,
                             accepted=abs(dd) < delta_tol, t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  dn {it}: stalled at |F| {nF:.1e} with junk frozen; Delta correction {dd:+.1e} -> "
                      f"{'accepted' if abs(dd) < delta_tol else 'failed'}", flush=True)
            break
        if n_prev is not None and n0 > 0.3 * n_prev and ph < len(phases) - 1:
            ph += 1
            mode = phases[ph]
            if verbose:
                print(f"  dn: phase '{phases[ph - 1]}' stalled at |F| {nF:.1e}; phase '{mode}'", flush=True)
        # an empty basis in 'full' too: newton_loop passes the merit to the observer only with a basis, and
        # removing no directions changes no step
        basis = np.zeros((len(zh), 0))
        if mode in ("all", "sel"):
            if mode not in V:
                if mode == "all":
                    V[mode] = weak_subspace(s, w)
                else:
                    V[mode], sk, sd = junk_subspace(s, w, delta_max)
                    if verbose:
                        print(f"  dn: {V[mode].shape[1]} junk directions frozen (sigma {sk.min() if len(sk) else 0:.0e}.."
                              f"{sk.max() if len(sk) else 0:.0e}), {len(sd)} weak ones with Delta content solved", flush=True)
            basis = V[mode]
            if mutate == "delta":
                e = np.zeros((basis.shape[0], 1))
                e[-1, 0] = 1.0
                basis = np.linalg.qr(np.hstack([basis, e]))[0]
            basis = np.ascontiguousarray(basis)
        # the merit at the start of the step being observed, and whether the observer ended the run
        st = dict(start=n0, prev=n_prev, seen=time.time())
        stop_at = ph < len(phases) - 1 or (junk_only and mode == "sel")

        def observe(k, F, F1, lam, dz, dzh, dzl, Delta, piv, tm, fresh, g, it=it, mode=mode):
            tr, tj, tf, ts = tm
            products, converged, changes, t_prod, merit = _loop_g(g, True)
            now = time.time()
            wall, st["seen"] = now - st["seen"], now
            # the Jacobian is the step's wall time less the other parts (the fill alone in block storage)
            rec = dict(it=it + k, F=F, mode=mode, lam=lam, Delta=Delta, piv=piv, t=round(now - t0, 1),
                       t_call=wall, t_res=tr, t_jac=wall - tr - tf - ts - t_prod, t_fill=tj, t_lu=tf, t_solve=ts,
                       t_prod=t_prod, products=products)
            hist.append(rec)
            if verbose:
                print(f"  dn {it + k} [{mode}]: |F| {F:.2e} -> {F1:.2e} lam {lam:.3g} Delta {Delta:.15f} "
                      f"t {time.time() - t0:.0f}s", flush=True)
            st["prev"], st["start"] = st["start"], merit
            # deflated_newton tests convergence first, then the phase's stall, at the next iteration's start
            return F1 < tol or not (stop_at and merit > 0.3 * st["prev"])

        zh, zl, stop, steps, fend = s.newton_loop(zh, zl, tol, it_max - it, max_halvings, 1e-4, observe, basis=basis)
        zh, zl = np.asarray(zh), np.asarray(zl)
        it += steps
        n_prev = st["prev"] if steps else n_prev
        if stop in ("tol", "observer"):
            continue
        if stop == "max_iter":
            break
        # no decrease (or a residual that is not finite): deflated_newton's failed iteration
        hist.append(dict(it=it, F=fend, mode=mode, lam=0.5 ** max_halvings, Delta=float(zh[-1]), failed=stop,
                         t=round(time.time() - t0, 1)))
        it += 1
        if verbose:
            print(f"  dn {it - 1} [{mode}]: |F| {fend:.2e}: no decrease", flush=True)
        if junk_only and mode == "sel":
            Fh, Fl = s.residual(zh, zl)
            dd = delta_correction(s, Fh, Fl)
            hist.append(dict(it=it - 1, F=dd_norm(Fh, Fl), Delta=float(zh[-1]), mode=mode, dDelta_est=dd,
                             accepted=abs(dd) < delta_tol, t=round(time.time() - t0, 1)))
            if verbose:
                print(f"  dn {it - 1}: no decrease with junk frozen at |F| {fend:.1e}; Delta correction {dd:+.1e}",
                      flush=True)
            break
        if ph == len(phases) - 1:
            break
        ph += 1
        n_prev = None
    return zh, zl, hist


# ------------------------------------------------------------------ the quad-double solver (notes/QUAD_DOUBLE.md 12)
# A quad-double state is a 4-tuple of float64 arrays (z0, z1, z2, z3), its value z0 + z1 + z2 + z3 (multidouble's QD);
# qd_axpy (y + a x on such states) is multidouble's Python package's.
# Solver.residual_q, jacobian_q and newton_q compute in quad-double (hp/src/qsolve.rs; M = 32 and 48 only).
def qparts(zh, zl, z2=None, z3=None):
    """a four-part state from (hi, lo) and optional lower parts (zero if absent), each array contiguous float64"""
    c = lambda v: np.ascontiguousarray(np.asarray(v, dtype=float))
    z = np.zeros(len(zh))
    return (c(zh), c(zl), c(z if z2 is None else z2), c(z if z3 is None else z3))


def save_q(path, z, meta):
    """save a four-part state: save()'s format with the lower parts as z2, z3 (load() reads its first two)"""
    np.savez(path, zh=z[0], zl=z[1], z2=z[2], z3=z[3], meta=json.dumps(meta))


def load_q(path):
    """(z, meta) with z four parts; a state saved by save() has zero lower parts"""
    d = np.load(path)
    return qparts(d["zh"], d["zl"], d["z2"] if "z2" in d else None, d["z3"] if "z3" in d else None), json.loads(str(d["meta"]))


def qd_combine(ws, zs):
    """sum_i w_i z_i in quad-double (w_i f64, z_i four-part states): the Lagrange predictor of four-part states"""
    acc = qparts(np.zeros(len(zs[0][0])), np.zeros(len(zs[0][0])))
    for w, z in zip(ws, zs):
        acc = qd_axpy(float(w), *z, *acc)
    return acc


def predict_q(hist, D, n=4, engine="auto"):
    """Lagrange extrapolation to D through the last n (D_i, z_i) pairs of four-part states, in quad-double.
    engine: as predict's, with multisolver's predict::lagrange in quad-double (hpkernel.lagrange), its weights formed
    in quad-double from the exact differences of the D values where the weights here are f64's, so the two differ by
    about 1e-16 of sum_i |w_i z_i| (hp/predict_check.py)."""
    pts = hist[-n:]
    f = _predictor("lagrange", engine)
    if f is not None:
        zs = [[np.ascontiguousarray(np.asarray(v, dtype=float)) for v in p[1]] for p in pts]
        return tuple(np.asarray(v) for v in f([float(p[0]) for p in pts], zs, float(D)))
    Ds = [p[0] for p in pts]
    ws = []
    for i, Di in enumerate(Ds):
        w = 1.0
        for j, Dj in enumerate(Ds):
            if j != i:
                w *= (D - Dj) / (Di - Dj)
        ws.append(w)
    return qd_combine(ws, [p[1] for p in pts])


def qmax(F):
    """max |F| of a quad-double residual (four parts, or (hi, lo)), to f64 accuracy"""
    return float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())


def weak_subspace_q(s, w, iters=8, seed=0, engine="auto"):
    """Orthonormal basis (L, w) of the w weakest right singular directions of the quad-double Jacobian whose LU the
    last Solver.newton_q stored: inverse subspace iteration on (J^T J)^-1, the solves in quad-double (qlu_solve, the
    transpose first), the directions in f64 (as weak_subspace for the double-double LU). engine: as weak_subspace's,
    multisolver's subspace::weak_subspace on the quad-double LU."""
    r = _weak_rust(s, w, iters, seed, engine, "qd")
    if r is not None:
        return r[0]
    L = s.size
    V = np.linalg.qr(np.random.default_rng(seed).standard_normal((L, w)))[0]
    zero = np.zeros(L)
    for _ in range(iters):
        W = np.empty_like(V)
        for j in range(w):
            y = s.qlu_solve(np.ascontiguousarray(V[:, j]), zero, zero, zero, transpose=True)
            x = s.qlu_solve(*(np.ascontiguousarray(np.asarray(p)) for p in y))
            W[:, j] = np.asarray(x[0]) + np.asarray(x[1])
        V = np.linalg.qr(W)[0]
    return V


def junk_subspace_q(s, w, delta_max=1e-2, iters=8, engine="auto"):
    """Rayleigh-Ritz on the w weakest right singular directions of the quad-double Jacobian (weak_subspace_q): the
    directions whose Delta component is below delta_max ("junk": p1's high harmonics, which the equations fix only to
    tol / sigma), orthonormal, with their singular values and those of the weak directions kept out (as junk_subspace
    for the double-double LU). engine: as weak_subspace_q's; multisolver's directions are already its Rayleigh-Ritz
    vectors, and a direction whose Rayleigh-Ritz eigenvalue is not positive has a singular value that is not finite."""
    L = s.size
    r = _weak_rust(s, w, iters, 0, engine, "qd")
    if r is not None:
        X, sig = r
        weak = np.isfinite(sig)
        keep = weak & (np.abs(X[-1, :]) < delta_max)
        return (np.linalg.qr(X[:, keep])[0] if keep.any() else np.zeros((L, 0))), sig[keep], sig[weak & ~keep]
    V = weak_subspace_q(s, w, iters=iters, engine="py")
    zero = np.zeros(L)
    W = np.empty_like(V)
    for j in range(V.shape[1]):
        y = s.qlu_solve(np.ascontiguousarray(V[:, j]), zero, zero, zero, transpose=True)
        x = s.qlu_solve(*(np.ascontiguousarray(np.asarray(p)) for p in y))
        W[:, j] = np.asarray(x[0]) + np.asarray(x[1])
    H = V.T @ W
    ev, U = np.linalg.eigh((H + H.T) / 2)
    X = V @ U
    X /= np.linalg.norm(X, axis=0)
    sig = 1 / np.sqrt(np.maximum(ev, 1e-300))
    weak = ev > 0                                  # the rest of the w are not weak (Rayleigh-Ritz leftovers)
    keep = weak & (np.abs(X[-1, :]) < delta_max)
    return (np.linalg.qr(X[:, keep])[0] if keep.any() else np.zeros((L, 0))), sig[keep], sig[weak & ~keep]


def newton_qd(s, z, tol=1e-50, it_max=12, max_halvings=8, verbose=True, mutate=0, w=0, junk=False, delta_max=1e-2,
              tol_dz=1e-45, ls="dz", V=None, engine="auto"):
    """Newton in quad-double (Solver.newton_q: the exact Jacobian in quad-double, its quad-double LU) from the
    four-part state z. A trial z + lam dz (lam = 1, 1/2, ..., 2^-max_halvings) is accepted when the Newton correction
    there, with its own Jacobian, is smaller than dz (max norms), or when its max |F| <= tol. At large D a full step
    raises max |F| by orders of magnitude (its quadratic term, in the strong directions, which the next step removes)
    while the Jacobian's weak direction turns between iterates, so neither a decrease of max |F| nor the natural
    monotonicity test with the old Jacobian (Deuflhard, Numer. Math. 22 (1974) 289, doi:10.1007/BF01406969)
    accepts it; the next correction
    with the new Jacobian does (notes/QUAD_DOUBLE.md, section 12). Stops when max |F| <= tol (converged), when no
    trial is accepted (stalled), or after it_max steps. A trial whose Jacobian is not finite or singular is rejected. mutate: Ctx::mutate for every call (the controls; 0 none).
    w > 0: deflated first, as deflated_newton's phase 'all': the step and the corrections it is judged by have their
    components along the w weakest right singular directions (weak_subspace_q, from the first Jacobian) removed, so
    the well-determined part converges without the nearly singular directions throwing the iterate (the layouts with
    the last node at 0.8-0.85, notes/QUAD_DOUBLE.md 12.3); when that phase stalls, or |F| stops falling by a factor
    0.3 per step, plain Newton ('full') finishes from where it got.
    junk (with w > 0): as deflated_newton's junk_only: only the weak directions without Delta content (|Delta
    component| < delta_max, junk_subspace_q) are removed, for the whole iteration, so the weak directions that carry
    Delta are solved while p1's near-null harmonics stay where the start put them; it ends converged when max |F| <=
    tol or the projected correction is below tol_dz (the residual left is the junk's).
    V: an orthonormal (L, k) basis of directions to freeze for the whole iteration (as junk, computed by the caller: p1's
    harmonics as band fields, say), instead of junk_subspace_q.
    ls: how a trial is accepted. "dz" (default): the next correction, with its own Jacobian, is smaller than dz (above).
    "F": backtracking on the residual's 2-norm as the double-double solver's newton_solve does, |F(z + lam dz)|_2 <=
    (1 - 1e-4 lam) |F(z)|_2, which creeps where the quadratic model fails (the pinned system near D 73, 12.3) but
    costs only a residual per trial; the Jacobian at the accepted point is then computed once.
    engine: "auto" runs the steps on multisolver's ladder (Solver.newton_ladder, _newton_qd_ladder below) where the
    build has it and s is a bare Solver (not a wrapper such as PinnedQ or ElimQ), and this loop otherwise; "py" this
    loop; "rust" newton_ladder or an error. With ls "dz" and no directions removed it takes the same steps to the same
    bits as this loop (hp/newton_qd_check.py); the phases with directions removed and ls "F" agree to the solve's
    tolerance (multisolver removes them in quad-double, this loop in f64, and multisolver's Armijo rule measures the
    2-norm its own way).
    Returns (z, hist, converged); hist has one record per step (F, |dz|, lam, pivots, times, mode)."""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine != "py":
        # a wrapper forwards newton_ladder to the solver it wraps, whose ladder solves the wrapped equations
        bare = isinstance(s, Solver)
        if bare and _ladder_own(s):
            return _newton_qd_ladder(s, z, tol, it_max, max_halvings, verbose, mutate, w, junk, delta_max, tol_dz, ls, V)
        if engine == "rust" and not bare:
            raise ValueError(f"engine 'rust' runs on a bare Solver only, not a {type(s).__name__}")
        if engine == "rust":
            raise RuntimeError("this hpkernel has no Solver.newton_ladder with the own rule; rebuild hp with hp/build.sh")
        if bare and "newton_ladder" not in _NOTICED:
            _NOTICED.add("newton_ladder")
            print("  note: this hpkernel has no Solver.newton_ladder with the own rule; newton_qd runs its Python loop",
                  flush=True)
    st = s.newton_q(*z, mutate=mutate)
    hist = []
    L = len(z[0])
    zero = np.zeros(L)
    given = V
    mode, V, n_prev = ("sel" if given is not None else ("sel" if junk else "all") if w else "full"), given, None

    def proj(d):
        """the four-part step with its components along V removed"""
        if V is None:
            return d
        c = V @ (V.T @ (np.asarray(d[0]) + np.asarray(d[1]) + np.asarray(d[2]) + np.asarray(d[3])))
        return qd_axpy(-1.0, np.ascontiguousarray(c), zero, zero, zero, *d)

    for it in range(it_max + 1):
        nf = qmax(st[4:6])
        if nf <= tol:
            if verbose:
                print(f"  qn {it}: |F| {nf:.2e} converged, Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}", flush=True)
            hist.append(dict(it=it, F=nf, dz=float(np.abs(st[0]).max()), mode=mode))
            return z, hist, True
        if it == it_max:
            break
        if mode == "all" and n_prev is not None and nf > 0.3 * n_prev:
            mode, V = "full", None
            if verbose:
                print(f"  qn: phase 'all' stalled at |F| {nf:.1e}; phase 'full'", flush=True)
        if mode == "all" and V is None:
            V = weak_subspace_q(s, w)
        if mode == "sel" and V is None:
            V, sk, sd = junk_subspace_q(s, w, delta_max)
            if verbose:
                print(f"  qn: {V.shape[1]} junk directions frozen (sigma {sk.min() if len(sk) else 0:.0e}..{sk.max() if len(sk) else 0:.0e}), "
                      f"{len(sd)} weak ones with Delta content solved (sigma {sd.min() if len(sd) else 0:.0e}..{sd.max() if len(sd) else 0:.0e})", flush=True)
        d = proj(st[:4])
        nd = float(np.abs(d[0]).max())
        if mode == "sel" and nd < tol_dz:
            if verbose:
                print(f"  qn {it}: projected correction {nd:.1e} below {tol_dz:.0e} with the junk frozen: converged at |F| {nf:.2e}, "
                      f"Delta {z[0][-1]:.17f} {z[1][-1]:+.4e}", flush=True)
            hist.append(dict(it=it, F=nf, dz=nd, mode=mode, junk_floor=True))
            return z, hist, True
        t0 = time.time()
        rec = dict(it=it, F=nf, dz=nd, dDelta=float(d[0][-1] + d[1][-1]), piv=[st[6], st[7]], mode=mode)
        lam = 1.0
        n2 = float(np.linalg.norm(np.asarray(st[4]) + np.asarray(st[5])))
        for _ in range(max_halvings + 1):
            zt = qd_axpy(lam, *d, *z)
            if ls == "F":
                Ft = s.residual_q(*zt)
                nt = float(np.linalg.norm(np.asarray(Ft[0]) + np.asarray(Ft[1])))
                if np.isfinite(nt) and nt <= (1 - 1e-4 * lam) * n2:
                    try:
                        stt = s.newton_q(*zt, mutate=mutate)
                        if np.isfinite(stt[0]).all() and np.isfinite(stt[4]).all():
                            break
                    except ValueError:
                        pass
                lam *= 0.5
                continue
            try:
                stt = s.newton_q(*zt, mutate=mutate)
                good = np.isfinite(stt[0]).all() and np.isfinite(stt[4]).all()
            except ValueError:          # a non-finite or singular Jacobian at the trial point
                good = False
            if good and (float(np.abs(proj(stt[:4])[0]).max()) < nd or qmax(stt[4:6]) <= tol):
                break
            lam *= 0.5
        else:
            rec.update(lam=0.0, seconds=round(time.time() - t0, 2))
            hist.append(rec)
            if mode == "all":
                mode, V, n_prev = "full", None, None
                if verbose:
                    print(f"  qn {it}: |F| {nf:.2e}, |dz| {nd:.1e}: no deflated step accepted; phase 'full'", flush=True)
                continue
            if verbose:
                print(f"  qn {it}: |F| {nf:.2e}, |dz| {nd:.1e}: no trial step accepted, stopping", flush=True)
            return z, hist, False
        z, st, n_prev = zt, stt, nf
        rec.update(lam=lam, F_new=qmax(st[4:6]), dz_new=float(np.abs(st[0]).max()), seconds=round(time.time() - t0, 2),
                   t=[round(v, 3) for v in s.step_timing()])
        hist.append(rec)
        if verbose:
            print(f"  qn {it} [{mode}]: |F| {nf:.2e} -> {rec['F_new']:.2e}, |dz| {nd:.1e} -> {rec['dz_new']:.1e}, "
                  f"lam {lam:g}, dDelta {rec['dDelta']:+.2e}, piv {st[6]:.1e}..{st[7]:.1e}, {rec['seconds']} s", flush=True)
    return z, hist, False


def _ladder_own(s, offset=False):
    """whether s's build has Solver.newton_ladder with the trial's own correction rule and a basis to remove (and, with
    offset, a pinned offset)"""
    sig = getattr(getattr(type(s), "newton_ladder", None), "__text_signature__", None) or ""
    return "basis_stages" in sig and (not offset or "offset" in sig)


def _newton_qd_ladder(s, z, tol, it_max, max_halvings, verbose, mutate, w, junk, delta_max, tol_dz, ls, V, parts=4,
                      offset=None):
    """newton_qd's steps on multisolver's ladder (Solver.newton_ladder), one quad-double stage per phase: damping
    "own" (ls "dz": the trial's own correction rule) or "armijo" (ls "F", its rule 1e-4 lam on the residual's 2-norm).
    'sel' (V given, or junk with w > 0): one stage with V or junk_subspace_q's directions removed, ending converged
    at a correction below tol_dz. 'all' (w > 0): a stage with weak_subspace_q's directions removed, ended by a step
    that leaves max |F| above 0.3 times its value before it or by a refused step, then 'full'. Each phase has it_max
    steps, where the Python loop counts one it_max over both. The records are the Python loop's, without pivots and
    times; dDelta is the step's change of Delta over lam, and the last record of a stage that refuses every trial has
    lam 0. parts 8 (octo_corrector.newton_od's plain path): one octo-double stage, the residual F - offset (PinnedO's
    offset, 2 or 8 part arrays), with V's directions removed in octo-double when V is given (newton_od's junk_w)."""
    z = [np.ascontiguousarray(np.asarray(p, dtype=float)) for p in z]
    qd = (parts, parts, {4: "qd", 8: "od"}[parts], it_max, False)
    kw = dict(tol_dz=0.0, max_halvings=max_halvings, damping="own" if ls == "dz" else "armijo", mutate=mutate)
    if offset is not None:
        kw["offset"] = [np.ascontiguousarray(np.asarray(p, dtype=float)) for p in offset]
    if parts != 4 and V is None and w:
        raise ValueError("_newton_qd_ladder: an octo-double stage removes given directions (V) only")
    if V is not None or (w and junk):
        if V is None:
            s.newton_q(*z, mutate=mutate)
            V, sk, sd = junk_subspace_q(s, w, delta_max)
            if verbose:
                print(f"  qn: {V.shape[1]} junk directions frozen, {len(sd)} weak ones with Delta content solved",
                      flush=True)
        modes, stages = ["sel"], [qd]
        kw.update(basis=np.ascontiguousarray(V), basis_stages=[0], tol_dz=tol_dz)
    elif w:
        s.newton_q(*z, mutate=mutate)
        modes, stages = ["all", "full"], [qd, qd]
        kw.update(basis=np.ascontiguousarray(weak_subspace_q(s, w)), basis_stages=[0], stall=[(0, 0.3)])
    else:
        modes, stages = ["full"], [qd]
    t0 = time.time()
    zs, conv, _, recs, steps = s.newton_ladder(z, stages, tol, **kw)
    hist, ph, pl = [], float(z[0][-1]), float(z[1][-1])   # Delta's two leading parts before the step
    for k, r in enumerate(recs):
        for (_, j, F, Fn, lam, dz, fresh, dh, dl) in (x for x in steps if x[0] == k):
            dbar = r[5]
            rec = dict(it=len(hist), F=F, dz=dz, dDelta=((dh - ph) + (dl - pl)) / lam, mode=modes[k], lam=lam,
                       F_new=Fn, dz_new=dbar[j] if j < len(dbar) else float("nan"), engine="rust")
            ph, pl = dh, dl
            hist.append(rec)
            if verbose:
                print(f"  qn {rec['it']} [{rec['mode']}]: |F| {F:.2e} -> {Fn:.2e}, |dz| {dz:.1e} -> "
                      f"{rec['dz_new']:.1e}, lam {lam:g}, dDelta {rec['dDelta']:+.2e} (multisolver)", flush=True)
        stop, F_end, last = r[1][0], r[2][-1], k == len(recs) - 1
        if stop == "observer" and not last and verbose:
            print(f"  qn: phase '{modes[k]}' stalled at |F| {F_end:.1e}; phase '{modes[k + 1]}'", flush=True)
        if stop in ("refused", "not_finite", "no_decrease"):
            hist.append(dict(it=len(hist), F=F_end, dz=float("nan"), mode=modes[k], lam=0.0, stop=stop, engine="rust"))
            if verbose:
                print(f"  qn: |F| {F_end:.2e}: no trial step accepted in phase '{modes[k]}' ({stop})"
                      f"{'; phase ' + repr(modes[k + 1]) if not last else ', stopping'}", flush=True)
    # the ladder tests the correction only before a step; newton_od's loop also at the iterate after the last one
    capped = (parts == 8 and not conv and modes == ["sel"] and recs[-1][1][0] == "max_iter" and bool(hist)
              and hist[-1].get("dz_new", float("inf")) < tol_dz)
    if conv or capped:
        conv = True
        stop, F_end = recs[-1][1][0], recs[-1][2][-1]
        dz = hist[-1]["dz_new"] if hist else float("nan")
        rec = dict(it=len(hist), F=F_end, dz=dz, mode=modes[len(recs) - 1], engine="rust")
        if stop == "tol_dz" or capped:
            rec["junk_floor"] = True
        hist.append(rec)
        if verbose:
            print(f"  qn {rec['it']}: |F| {F_end:.2e} converged ({stop}), Delta {zs[0][-1]:.17f} {zs[1][-1]:+.4e}, "
                  f"{round(time.time() - t0, 1)} s", flush=True)
    return tuple(zs), hist, conv


def tangent_q(s, s_of_D, D, z, h=1e-10, engine="auto"):
    """dz/dD = -J^-1 dF/dD at a converged four-part state z: dF/dD by the central difference of Solver.residual_q at
    the f64 values D +- h with s's Taylor steps (s_of_D(D) a solver at D), divided by their exact difference, and J^-1
    by Solver.qlu_solve with the LU of a Solver.newton_q at z (made here). For a predictor: the difference's truncation
    (h^2 times the third D-derivative) and the f64 rounding of the division (1e-16 relative) are both far below the
    predictor's own error.
    engine: "auto" Solver.tangent_q (multisolver's predict::tangent_with in quad-double, dF/dD at s's own D from the
    residual's quad-double jet in D, exact) for a Solver whose build has it, "py" the difference here, "rust"
    tangent_q or an error; both solve with the LU of the newton_q made here."""
    if engine not in ("auto", "py", "rust"):
        raise ValueError(f"engine must be 'auto', 'py' or 'rust', not {engine!r}")
    if engine != "py" and isinstance(s, Solver) and hasattr(s, "tangent_q"):
        s.newton_q(*z)
        return tuple(np.ascontiguousarray(np.asarray(v)) for v in s.tangent_q(*(np.ascontiguousarray(v) for v in z)))
    if engine == "rust":
        raise RuntimeError("engine 'rust' needs a Solver whose build has Solver.tangent_q (hp/build.sh)")
    Dp, Dm = D + h, D - h
    fs = []
    for Dx in (Dp, Dm):
        sx = s_of_D(Dx)
        sx.set_segs(s.get_segs())
        fs.append(sx.residual_q(*z))
    g = tuple(np.ascontiguousarray(v / (Dp - Dm)) for v in qd_axpy(-1.0, *fs[1], *fs[0]))
    s.newton_q(*z)
    t = s.qlu_solve(*g)
    return tuple(np.ascontiguousarray(-np.asarray(v)) for v in t)
