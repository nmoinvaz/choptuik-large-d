"""The driver's side of the doubled complex system (#1236): the complex state, the Taylor series in D and the predictor.

The doubled state is a real vector of length 8M(K+1) + 2 (Solver.complex_len): the centre block 4M = [2M re | 2M im], each
of the K node blocks 8M = [4M re | 4M im], the right block 4M = [2M re | 2M im], then (Re Delta, Im Delta). D is the
complex dimension n + 2 with n = n_re + i n_im: n_re is the Solver's, n_im is passed to every call.

Double-double values are (hi, lo) pairs of float64 arrays. The series in D is taken along the real direction (n_dir 0, the
variable h in D + h) or the imaginary one (n_dir 1, D + i h): its coefficients are the real vectors of the doubled state, and
the step a of `predict` is a real number in either case. F is holomorphic in D, so the imaginary coefficients are i^k times
the real ones (`rotate`); complexd_check.py uses that as the planted truth.

Taylor coefficients: z_k solves J z_k = -F_k, F_k the order-k coefficient of the residual on the series so far
(Solver.residual_jet_c), J the doubled Jacobian at z_0 (Solver.factor_c). No iterative refinement: the doubled Jacobian is
formed and factored in double-double, so the solve is not the f64 LU of the real driver's `coefficients`.
"""
import time

import numpy as np
from multidouble import dd_add, dd_horner, dd_norm


def blocks(s, m):
    """(start, stop) of each [re | im] pair block of the doubled state of an M = m solver, then the (Delta_re, Delta_im) slot"""
    n = s.complex_len()
    k = (n - 2) // (8 * m) - 1
    sizes = [4 * m] + [8 * m] * k + [4 * m]
    out, o = [], 0
    for sz in sizes:
        out.append((o, o + sz))
        o += sz
    assert o + 2 == n, (o, n)
    return out, o


def rotate(zh, zl, s, m, times=1):
    """i^times z: each [re | im] block (a, b) -> (-b, a) per multiplication by i; exact (a sign change and a swap)"""
    bl, tail = blocks(s, m)
    h, lo = np.array(zh, dtype=float), np.array(zl, dtype=float)
    for _ in range(times % 4):
        nh, nl = h.copy(), lo.copy()
        for a, b in bl:
            half = (b - a) // 2
            nh[a:a + half], nh[a + half:b] = -h[a + half:b], h[a:a + half]
            nl[a:a + half], nl[a + half:b] = -lo[a + half:b], lo[a:a + half]
        nh[tail], nh[tail + 1] = -h[tail + 1], h[tail]
        nl[tail], nl[tail + 1] = -lo[tail + 1], lo[tail]
        h, lo = nh, nl
    return h, lo


def conj(s, zh, zl, m):
    """the complex conjugate of the doubled state: the imaginary half of every [re | im] block and Delta_im change sign"""
    bl, tail = blocks(s, m)
    h, lo = np.array(zh, dtype=float), np.array(zl, dtype=float)
    for a, b in bl:
        half = (b - a) // 2
        h[a + half:b] *= -1
        lo[a + half:b] *= -1
    h[tail + 1] *= -1
    lo[tail + 1] *= -1
    return h, lo


def lift(s, zh, zl):
    """the doubled state of a real one (imaginary entries +0, Delta_im +0)"""
    h, lo = s.lift_state(np.ascontiguousarray(zh), np.ascontiguousarray(zl))
    return np.asarray(h), np.asarray(lo)


def order(s, m):
    """(rows, cols): the real unknowns and equations of the doubled system first, then the imaginary ones, each in
    its own order. The residual's rows are 8M per interval, [4M re | 4M im], then the two phase rows (re, im)."""
    n = s.complex_len()
    bl, tail = blocks(s, m)
    cre = [i for a, b in bl for i in range(a, a + (b - a) // 2)] + [tail]
    cim = [i for a, b in bl for i in range(a + (b - a) // 2, b)] + [tail + 1]
    rre = [r for r in range(n - 2) if r % (8 * m) < 4 * m] + [n - 2]
    rim = [r for r in range(n - 2) if r % (8 * m) >= 4 * m] + [n - 1]
    return rre + rim, cre + cim


def factor_ordered(s, zh, zl, n_im, m, mutate=0):
    """`factor_c` of the matrix with the real unknowns first: as the real driver's LU, whose rounding it then follows
    (the pivot ties of the interleaved layout fall as the real matrix's do); returns the ordering `lu_solve_ordered` takes"""
    o = order(s, m)
    s.factor_c(zh, zl, n_im[0], n_im[1], mutate, o)
    return o


def lu_solve_ordered(s, rh, rl, o):
    """the solve of a `factor_ordered` factor: x with J x = r"""
    rows, cols = o
    yh, yl = s.lu_solve(np.ascontiguousarray(np.asarray(rh)[rows]), np.ascontiguousarray(np.asarray(rl)[rows]))
    xh, xl = np.zeros(len(rows)), np.zeros(len(rows))
    xh[cols], xl[cols] = np.asarray(yh), np.asarray(yl)
    return xh, xl


def coefficients_c(s, zh, zl, n_im, N, n_dir=0, mutate=0, ordering=None):
    """z_1..z_N of the series in D at the doubled state (zh, zl), the stored LU of `factor_c` taken at it (of
    `factor_ordered`, with its ordering given):
    (Zh, Zl, norms), Zh[0] = zh; norms the double-double 2-norms of z_0..z_N"""
    nh, nl = n_im
    Zh, Zl, norms = [np.asarray(zh)], [np.asarray(zl)], [float(dd_norm(zh, zl))]
    for k in range(1, N + 1):
        Hs, Ls = s.residual_jet_c(Zh, Zl, k + 1, nh, nl, n_dir, mutate)
        if ordering is None:
            xh, xl = s.lu_solve(-np.asarray(Hs[k]), -np.asarray(Ls[k]))
        else:
            xh, xl = lu_solve_ordered(s, -np.asarray(Hs[k]), -np.asarray(Ls[k]), ordering)
        Zh.append(np.asarray(xh))
        Zl.append(np.asarray(xl))
        norms.append(float(dd_norm(xh, xl)))
    return Zh, Zl, norms


def predict(Zh, Zl, a):
    """z_0 + sum_k z_k a^k in double-double (a float64, a power of two for exact powers)"""
    return dd_horner(list(Zh), list(Zl), a)


def newton_c(s, zh, zl, n_im, tol=1e-28, max_it=12, mutate=0):
    """Newton's method on the doubled system, each step the dense double-double solve (Solver.newton_c). Returns
    (zh, zl, history), history a list of (|F|, |dz|/|z|) before each step; stops when |dz| / |z| < tol or at max_it."""
    nh, nl = n_im
    zh, zl = np.array(zh, dtype=float), np.array(zl, dtype=float)
    hist = []
    for _ in range(max_it):
        dh, dl, fh, fl = s.newton_c(zh, zl, nh, nl, mutate)
        rel = float(dd_norm(dh, dl) / dd_norm(zh, zl))
        hist.append((float(dd_norm(fh, fl)), rel))
        zh, zl = dd_add(zh, zl, dh, dl)
        if rel < tol:
            break
    return zh, zl, hist


def factor_dd(s, zh, zl, n_im, control=0, log=None):
    """the double-double staircase LU of the doubled Jacobian at (zh, zl), stored for `Solver.lu_solve` (the blocks of
    `block_dd_c`, factored by `factor_dd_c`): (seconds of the blocks, of the fill, of the factorization, pivot range)"""
    nh, nl = n_im
    nb = len(s.stair_map_c(nh, nl))
    bh, bl = [], []
    t0 = time.time()
    for b in range(nb):
        h, l = s.block_dd_c(zh, zl, b, nh, nl)
        bh.append(np.asarray(h))
        bl.append(np.asarray(l))
        if log:
            log(f"    block {b}/{nb - 1} done at {time.time() - t0:.0f} s")
    t_blocks = time.time() - t0
    fill, fact, _, pmin, pmax = s.factor_dd_c(bh, bl, nh, nl, control)
    return t_blocks, fill, fact, (pmin, pmax)


def newton_dd_c(s, zh, zl, n_im, tol=1e-26, max_it=8, log=None):
    """Newton's method on the doubled system, each step the double-double staircase solve (`factor_dd`). Returns (zh,
    zl, history), history a list of (|F| before the step, |dz|/|z|, seconds of the step); stops when |dz| / |z| < tol, or
    when a step cuts |dz| by less than 10x (the floor), or at max_it."""
    nh, nl = n_im
    zh, zl = np.array(zh, dtype=float), np.array(zl, dtype=float)
    hist = []
    for _ in range(max_it):
        t0 = time.time()
        fh, fl = s.residual_c(zh, zl, nh, nl)
        factor_dd(s, zh, zl, n_im, log=log)
        dh, dl = s.lu_solve(-np.asarray(fh), -np.asarray(fl))
        rel = float(dd_norm(dh, dl) / dd_norm(zh, zl))
        hist.append((float(dd_norm(fh, fl)), rel, time.time() - t0))
        zh, zl = dd_add(zh, zl, np.asarray(dh), np.asarray(dl))
        if rel < tol or (len(hist) > 1 and rel > hist[-2][1] / 10):
            break
    return zh, zl, hist
