#!/usr/bin/env python3
"""log_colloc.py: an echoing solution at low D by collocation in a logarithmic radius, from the center to past the light cone (#1326).

The equations are conv_v.py's, with u = x^2/n, n = D - 2, e = 1/n, e1 = e/(1 - e), delta = u d/du, y = xi Y, sigma = u Z:
    (1 + 2 delta + w d_theta) Y = c (Z + e [(1 + 2 delta) Z + u E Z]),    (2 + 2 delta + w d_theta) Z = c [2 Y_u + E Y],
    E + 2 e1 (1 + delta) E = Q/2 + e1 u E (Q/2 - E),   Q = Y^2 + e u Z^2,    2 c_u = c E,    c(0) = 1.
With E = F/(1 - e1 u F) the third is linear: (1 + 2 e1 (1 + delta) + e1 u Q/2) F = Q/2.  It and the fourth hold on each line of theta alone, so F
and c are eliminated there and the unknowns are Y, Z, the light cone h(theta) and w.
Radius: U, equal to u/h(theta) at and past the light cone, s = ln(1 + U/u0), Chebyshev points of 0 <= s <= S with U(S) = uend past the light cone U = 1.  Both equations are taken at every
point: at the center they are regular, and at uend all characteristics leave.  Angle: Galerkin on the odd harmonics to M, products on G points.
All arithmetic is in double-double (multidouble's Python package): the linear system has singular values far below 1e-16.

    log_colloc.py solve STATE[,STATE...] D M:N:UEND:U0[:BEND] ... [--out=PREFIX] [--it=8] [--tol=1e-9] [--show] [--fine] [--rank=N] [--full] [--mutate=kinetic]
    log_colloc.py walk OUT D,D,... STATE.npz|RUN.jsonl,... M N [--aim=1e-8] [--dN=12] [--order=6] [--uend=1.3] [--bend=1] [--center=0.054]
    log_colloc.py rows CSV SOLUTION:MACHINE:OUT_points.jsonl ...           makes hp/data/points_log_s4.csv and points_log_s6_s11.csv
    log_colloc.py rows [--mutate=one]                  a planted record without its step in M must get no error; the control takes the one step there is, and must fail
    log_colloc.py against solutions_all_D.csv SOLUTION:RUN.jsonl ... [--mutate=shift]    each D's last solve minus the stored value of the series; 1e-6 added must fail
    log_colloc.py steps OUT_points.jsonl RUN.jsonl ... point records from single solves
    log_colloc.py check STATE_AT_D12 [--mutate=jac]
    log_colloc.py floor [--mutate=cut|step]            the stop rule on planted step sequences (a floor stops, the quadratic regime and a large stalled step do not); each control must fail
    log_colloc.py warn [--mutate=nowarn]               the line "WARNING cone" (ratio above 1) on planted and stored records; with the control it must fail
STATE is a file of ladder/ or an npz of this program; several npz are extrapolated in ln(D - 3).  Each M:N:UEND:U0:BEND (harmonics, degree in the
radius, outer end, scale of the logarithm, see Log) starts from the one before.  A solve stops with a message when the rank of the shift is too small
(--rank=20 must stop) or double-double too short.  --fine forms the residual in quad-double, for solutions whose steps stall by rounding.
--keep=1e-20 cuts the start there instead of at `rough`'s level: with --exact solution 11 at D 24 from its states at D 25 to 29 must then fail."""
import concurrent.futures
import functools
import json
import os
import re
import resource
import sys
import time

import mpmath as mp
import multidouble as md
import numpy as np
import scipy.linalg


CUT = "0.4"                                                                                    # where the element that holds the light cone starts


class DD:
    """an array of double-doubles h + l"""
    __array_priority__ = 100

    def __init__(s, h, l=None):
        s.h = np.ascontiguousarray(h, float); s.l = np.zeros_like(s.h) if l is None else np.ascontiguousarray(l, float)
    shape = property(lambda s: s.h.shape)
    p = property(lambda s: [s.h, s.l])
    T = property(lambda s: DD(s.h.T, s.l.T))

    def _op(k, flip=False):
        def f(a, b):
            b = b if isinstance(b, DD) else DD(b); a, b = (b, a) if flip else (a, b); sh = np.broadcast_shapes(a.shape, b.shape)
            q = [np.ascontiguousarray(np.broadcast_to(x, sh)).ravel() for x in (a.h, a.l, b.h, b.l)]; r = md.dd_op(k, *q); return DD(r[0].reshape(sh), r[1].reshape(sh))
        return f
    __add__ = __radd__ = _op(0); __mul__ = __rmul__ = _op(1); __truediv__ = _op(2); __rtruediv__ = _op(2, True); __sub__ = _op(3); __rsub__ = _op(3, True)
    def __neg__(s): return DD(-s.h, -s.l)
    def __getitem__(s, i): return DD(s.h[i], s.l[i])
    def __setitem__(s, i, v): v = v if isinstance(v, DD) else DD(v); s.h[i], s.l[i] = v.h, v.l
    def __matmul__(a, b): return DD(*md.dd_matmul(a.h, a.l, b.h, b.l))
    def reshape(s, *n): return DD(s.h.reshape(*n), s.l.reshape(*n))
    def transpose(s, *n): return DD(s.h.transpose(*n), s.l.transpose(*n))
    def copy(s): return DD(s.h.copy(), s.l.copy())
    def max(s): return float(np.abs(s.h).max())


def dd(v):
    """nested mpmath numbers"""
    a = np.array(v, dtype=object); h, l = md.dd_from_mp(list(a.ravel())); return DD(np.reshape(h, a.shape), np.reshape(l, a.shape))


def qmm(a, b):
    """a @ b in quad-double on the last two axes, on one thread, by multidouble's qd_matmul where the package has it (faster up to 512 terms a sum)"""
    if hasattr(md, "qd_matmul"):
        if len(a.shape) > 2: r = [qmm(a[i], b[i]).p for i in range(len(a.h))]; return QD(*(np.stack(v) for v in zip(*r)))
        r = [QD(*md.qd_matmul(*a[:, i:i + 512].p, *b[i:i + 512].p)) for i in range(0, a.shape[1], 512)]; return sum(r[1:], r[0])
    r = a[..., :1] * b[..., :1, :]
    for j in range(1, a.shape[-1]): r = r + a[..., j:j + 1] * b[..., j:j + 1, :]
    return r


class QD:
    """an array of quad-doubles, the sum of its four parts"""
    __array_priority__ = 101

    def __init__(s, *p): p = [np.ascontiguousarray(q, float) for q in p]; s.p = p + [np.zeros_like(p[0]) for _ in range(4 - len(p))]
    h = property(lambda s: s.p[0])
    shape = property(lambda s: s.p[0].shape)
    T = property(lambda s: QD(*(q.T for q in s.p)))

    def _op(k, flip=False):
        def f(a, b):
            b = quad(b); a, b = (b, a) if flip else (a, b); sh = np.broadcast_shapes(a.shape, b.shape); r = md.qd_op(k, *(np.ascontiguousarray(np.broadcast_to(x, sh)).ravel() for x in a.p + b.p)); return QD(*(q.reshape(sh) for q in r))
        return f
    __add__ = __radd__ = _op(0); __mul__ = __rmul__ = _op(1); __truediv__ = _op(2); __rtruediv__ = _op(2, True); __sub__ = _op(3); __rsub__ = _op(3, True)
    def __neg__(s): return QD(*(-q for q in s.p))
    def __getitem__(s, i): return QD(*(q[i] for q in s.p))
    def reshape(s, *n): return QD(*(q.reshape(*n) for q in s.p))
    def transpose(s, *n): return QD(*(q.transpose(*n) for q in s.p))
    def low(s): return DD(s.p[0], s.p[1])
    def max(s): return float(np.abs(s.p[0]).max())

    def __setitem__(s, i, v):
        for q, w in zip(s.p, quad(v).p): q[i] = w

    def __matmul__(a, b):
        b = quad(b); k = b.shape[1]; step = 512 if hasattr(md, "qd_matmul") else max(1, min(512, -(-k // POOL._max_workers))); r = list(POOL.map(lambda i: qmm(a, b[:, i:i + step]), range(0, k, step))); return QD(*(np.hstack([q.p[i] for q in r]) for i in range(4)))


def quad(v): return v if isinstance(v, QD) else QD(v.h, v.l) if isinstance(v, DD) else QD(v)


def low(v): return v.low() if isinstance(v, QD) else v


def qd(v):
    """nested mpmath numbers"""
    a = np.array(v, dtype=object); return QD(*(np.reshape(q, a.shape) for q in md.qd_from_mp(list(a.ravel()))))


def apply(f, a):
    """f of mpmath on every element"""
    parts, make = (a.p, md.qd_from_mp) if isinstance(a, QD) else ((a.h, a.l), md.dd_from_mp)
    with mp.workdps(75 if len(parts) == 4 else mp.mp.dps): r = make([f(mp.fsum(map(mp.mpf, q))) for q in zip(*(v.ravel() for v in parts))])
    return type(a)(*(np.reshape(q, a.shape) for q in r))


def ln(a): return apply(mp.log, a)


def exp(a): return apply(mp.exp, a)


POOL = concurrent.futures.ThreadPoolExecutor(int(os.environ.get("RAYON_NUM_THREADS", 4)))


class F64(DD):
    """an array of doubles with the same interface, for corrections that are small already"""
    p, l = property(lambda s: [s.h]), property(lambda s: np.zeros_like(s.h))
    T = property(lambda s: F64(s.h.T))

    def __init__(s, h): s.h = np.ascontiguousarray(h, float)
    def _op(f): return lambda a, b: F64(f(a.h, getattr(b, "h", b)))
    __add__ = __radd__ = _op(np.add); __mul__ = __rmul__ = _op(np.multiply); __sub__ = _op(np.subtract); __matmul__ = _op(np.matmul)
    def __neg__(s): return F64(-s.h)
    def __getitem__(s, i): return F64(s.h[i])
    def __setitem__(s, i, v): s.h[i] = getattr(v, "h", v)
    def reshape(s, *n): return F64(s.h.reshape(*n))
    def transpose(s, *n): return F64(s.h.transpose(*n))


def bmm(a, b):
    """a[i] @ b[i], on threads"""
    if isinstance(a, F64): return a @ b
    if isinstance(a, QD) or isinstance(b, QD): a, b = quad(a), quad(b); r = list(POOL.map(lambda i: qmm(a[i:i + 8], b[i:i + 8]), range(0, a.shape[0], 8))); return QD(*(np.concatenate([q.p[j] for q in r]) for j in range(4)))
    r = list(POOL.map(lambda i: md.dd_matmul(a.h[i], a.l[i], b.h[i], b.l[i]), range(a.shape[0]))); return DD(np.stack([q[0] for q in r]), np.stack([q[1] for q in r]))


def wide(a, b, cut=1024):
    """a @ b with b cut into blocks of columns, on threads"""
    if isinstance(a, F64): return a @ b
    if isinstance(a, QD) or isinstance(b, QD): return quad(a) @ b
    n = b.shape[1]; r = list(POOL.map(lambda i: md.dd_matmul(a.h, a.l, np.ascontiguousarray(b.h[:, i:i + cut]), np.ascontiguousarray(b.l[:, i:i + cut])), range(0, n, cut))); return DD(np.hstack([q[0] for q in r]), np.hstack([q[1] for q in r]))


class Weak(ArithmeticError): pass


FLOOR_STEP, FLOOR_CUT = 1e-12, 10.0                                                            # a step of at most this size that cuts max|F| by less than FLOOR_CUT is at the floor


def weakest(C):
    """the smallest singular value of the double-double matrix C, its rows scaled to a largest entry near 1, as log_chain.py's `sharpen` estimates it: |V| / |C^-1 V|, here for eight random vectors V, which
    is about n^1/2 times that value for n rows.  A float64 singular value stops at 1e-16 of the largest; this follows it to about 1e-30"""
    r = 2.0 ** -np.round(np.log2(np.abs(C.h).max(1))); V = np.random.default_rng(1).normal(size=(8, len(r))); return np.linalg.norm(V) / np.linalg.norm([md.dd_solve(C.h * r[:, None], C.l * r[:, None], v, 0 * v)[0] for v in V])


def floor_reached(step, before, after, mutate=None):
    """the stop rule for Newton-type runs (AGENTS.md): max|dz| at most 1e-12 and max|F| cut by less than 10.  A larger step that stalls is not at a floor, and in the quadratic regime the cut is far above 10"""
    return (mutate == "step" or step <= FLOOR_STEP) and (mutate == "cut" or not after < before / FLOOR_CUT)


def floor_check(mutate=None):
    """planted sequences of (step, max|F| after it) from max|F| 1: one that falls and then stalls at 1e-13 must stop at its first stalled step; the quadratic one, with c|F| above 0.1 until the steps pass
    1e-12, and a stall at steps of 1e-6 must not stop.  --mutate=cut drops the cut test and --mutate=step the step test: each must fail"""
    runs = dict(floor=([(1e-2, 1e-4), (1e-5, 1e-9), (2e-9, 1e-14), (3e-13, 5e-15), (3e-13, 4e-15), (3e-13, 4e-15)], 3), quadratic=([(1e-1, 1e-2), (1e-2, 1e-4), (1e-4, 1e-8), (1e-8, 1e-16), (1e-16, 1e-32)], None),
                large_stall=([(1e-2, 1e-4), (1e-6, 8e-5), (1e-6, 7e-5), (1e-6, 7e-5), (1e-6, 6.5e-5)], None)); ok = True
    for name, (seq, want) in runs.items():
        before, got = 1.0, None
        for i, (st, after) in enumerate(seq):
            if floor_reached(st, before, after, mutate): got = i; break
            before = after
        good = got == want; ok &= good; print(f"{'ok  ' if good else 'FAIL'} {name}: stops at step {got}, expected {want}")
    return ok


class Factors:
    """J^-1 in double-double.  J has about one direction for each harmonic part with a singular value far below the rest, some below 1e-16.  So the
    float64 factors are those of J + U V^T, U and V random with m columns, which has none; refinement solves it to double-double for U and each
    right side f, and J^-1 f comes from the small system 1 - V^T (J + U V^T)^-1 U in double-double (Woodbury).  m = 0: double-double LU of J instead"""

    def __init__(s, J, m):
        t = time.time(); s.J, s.m = J, m; A = J.dense(); n = len(A); cut = [slice(k, k + 512) for k in range(0, n, 512)]; s.r = 2.0 ** -np.round(np.log2(np.max([np.abs(A[:, k]).max(1) for k in cut], 0))); s.info = "double-double LU"
        if not m: A = J @ DD(np.eye(n)); s.lu = DD(A.h * s.r[:, None], A.l * s.r[:, None]); return
        g = np.random.default_rng(0); s.U, s.V = g.normal(size=(n, m)) / n ** 0.5, DD(g.normal(size=(m, n)) / n ** 0.5); A *= s.r[:, None]
        for k in cut: A[:, k] += s.U @ s.V.h[:, k]
        s.lu = scipy.linalg.lu_factor(A, overwrite_a=True, check_finite=False); t1 = time.time()
        s.X, k, now = s.refine(DD(s.U)); s.C = DD(np.eye(m)) - s.V @ s.X; sv = np.linalg.svd(s.C.h, compute_uv=False); s.least = weakest(s.C); s.info = f"LU {t1 - t:.1f} s, {k} passes to {now:.0e} in {time.time() - t1:.1f} s, small system {sv[0]:.0e} to {sv[-1]:.0e}"
        if not sv[-1] > 1e6 * now * sv[0]: raise Weak(f"the small system reaches {sv[-1] / sv[0]:.0e} with an error of {now:.0e}: too little precision")

    def refine(s, B):
        """(J + U V^T)^-1 B, the passes used and the last relative change"""
        solve = lambda b: scipy.linalg.lu_solve(s.lu, b, check_finite=False); X = DD(solve(B.h)); U = DD(s.U); sz = np.abs(X.h).max(0); last = np.inf
        for k in range(12):
            R = s.J @ X; R = B - DD(R.h * s.r[:, None], R.l * s.r[:, None]) - U @ (s.V @ X); d = solve(R.h); now = (np.abs(d).max(0) / sz).max(); X = X + d
            if now < 1e-29 or not now < 0.1 * last: break
            last = now
        if not now < 1e-22: raise Weak(f"refinement stalls at {now:.0e} after {k + 1} passes: a rank of {s.m} does not cover the weak directions")
        return X, k + 1, now

    def solve(s, f):
        b = DD(f.h * s.r, f.l * s.r)
        if not s.m: return DD(*md.dd_solve(s.lu.h, s.lu.l, b.h, b.l)[:2])
        x = s.refine(b[:, None])[0]; q = (s.V @ x)[:, 0]; t = DD(*md.dd_solve(s.C.h, s.C.l, q.h, q.l)[:2]); return (x + s.X @ t[:, None])[:, 0]


class Tangent:
    """the Jacobian: matrices on the lines of theta, w d_theta, and the dense rows and columns of the light cone and w"""

    def __init__(s, sys, T, w): s.s, s.T, s.w = sys, T, w; k = sys.nf; s.cols = DD(np.zeros((k, sys.L + 1))); s.rows = DD(np.zeros((sys.L + 1, k))); s.end = DD(np.zeros((sys.L + 1, sys.L + 1)))

    def __matmul__(s, X):
        q = s.s; k, m, nf = 2 * q.K, q.N + 1, q.nf; c = X.shape[1]; P = X[:nf]; y = P.reshape(2, k, m, c); both = DD(y.h.transpose(1, 0, 2, 3), y.l.transpose(1, 0, 2, 3)).reshape(k, 2 * m * c)
        r = wide(q.P, bmm(s.T, wide(q.B, both).reshape(q.G, 2 * m, c)).reshape(q.G, 2 * m * c)) + wide(q.Dt, both) * s.w; r = r.reshape(k, 2, m, c); r = DD(r.h.transpose(1, 0, 2, 3), r.l.transpose(1, 0, 2, 3)).reshape(nf, c)
        r = r + wide(s.cols, X[nf:]); e = wide(s.rows, P) + s.end @ X[nf:]; return DD(np.vstack([r.h, e.h]), np.vstack([r.l, e.l]))

    def dense(s):
        """in float64, by columns, with no second matrix of its size: on the harmonics, products of two are sums of the even ones"""
        q = s.s; K, m, nf = q.K, q.N + 1, q.nf; n = nf + q.L + 1; Jt = np.empty((n, n)); h = nf // 2; D = s.w.h * q.Dt.h; I = np.eye(m); i = np.arange(K)      # Jt[column, row]
        for a in (0, 1):
            for b in (0, 1):
                T = s.T.h[:, a * m:(a + 1) * m, b * m:(b + 1) * m].transpose(0, 2, 1).reshape(q.G, m * m); c, S = ((F.h @ T).reshape(2 * K, m, m) for F in (q.FC, q.FS))
                for j in range(K):
                    p, d = i + j + 1, i - j; cp, cd, sp, sd = c[p], c[np.abs(d)], S[p], S[np.abs(d)] * np.sign(d)[:, None, None]
                    for v, blocks in enumerate(((cd + cp, -(sp + sd)), (sd - sp, cd - cp))):                                       # the column's cos and sin part
                        for u, r in enumerate(blocks):
                            if a == b: r = r + D[2 * i + u, 2 * j + v][:, None, None] * I
                            at = Jt[b * h + (2 * j + v) * m:b * h + (2 * j + v + 1) * m, a * h:(a + 1) * h].reshape(m, 2 * K, m); at[:, u::2] = r.transpose(1, 0, 2)
        Jt[nf:, :nf], Jt[:nf, nf:], Jt[nf:, nf:] = s.cols.h.T, s.rows.h.T, s.end.h.T; return Jt.T


def binv(a):
    """inverses of the matrices a[i]: Newton's iteration from the float64 ones"""
    x = DD(np.linalg.inv(a.h)); I = np.eye(a.shape[1])
    for _ in range(3): x = x + bmm(x, I - bmm(a, x))
    return x


@functools.cache
def cheb(N):
    """points 0..1 (increasing), the derivative and the integral from 0 there, as lists of mpmath numbers.  Always with 80 digits: the first caller's numbers serve every later one, and
    with --exact an error of 1e-50 here moved the period of solution 9 at D 20 by 1.3e-5"""
    with mp.workdps(max(80, mp.mp.dps)): return cheb_tables(N)


def cheb_tables(N):
    pi = +mp.pi; x = [mp.cos(pi * (N - k) / N) for k in range(N + 1)]; c = [(2 if k in (0, N) else 1) * (-1) ** k for k in range(N + 1)]
    dx = lambda i, j: 2 * mp.sin(pi * (2 * N - i - j) / (2 * N)) * mp.sin(pi * (i - j) / (2 * N)); D = [[mp.mpf(0)] * (N + 1) for _ in x]
    for i in range(N + 1):
        for j in range(N + 1):
            if i != j: D[i][j] = mp.mpf(c[i]) / c[j] / dx(i, j)
        D[i][i] = -mp.fsum(D[i])
    co = [mp.cos(pi * k / N) for k in range(2 * N)]; T = lambda m, j: co[m * (N - j) % (2 * N)]
    def Pm(m, j):                                                             # the integral of T_m from -1 to x_j
        if m == 0: return x[j] + 1
        if m == 1: return (x[j] ** 2 - 1) / 2
        return (T(m + 1, j) / (m + 1) - T(m - 1, j) / (m - 1)) / 2 - (-1) ** (m + 1) * (mp.mpf(1) / (m + 1) - mp.mpf(1) / (m - 1)) / 2
    h = lambda k: mp.mpf(1) / 2 if k in (0, N) else mp.mpf(1); A = [[2 * h(m) * h(j) * T(m, j) / N for j in range(N + 1)] for m in range(N + 1)]      # coefficients from values
    P = [[Pm(m, j) for m in range(N + 1)] for j in range(N + 1)]; I = [[mp.fsum(P[i][m] * A[m][j] for m in range(N + 1)) / 2 for j in range(N + 1)] for i in range(N + 1)]
    return [(q + 1) / 2 for q in x], [[2 * q for q in r] for r in D], I, A


def split(text):
    """the degrees of the pieces: 8x16+72 is eight pieces of degree 16 and one of 72; what follows an @ is for log_chain.py"""
    return [int(q.split("x")[-1]) for q in re.sub("@[0-9.]+", "", str(text)).split("+") for _ in range(int(q.split("x")[0]) if "x" in q else 1)]


def lay(degrees, breaks):
    """Chebyshev points in 0..1 on pieces that share their end points, and for each piece (first point, start, end, coefficients from values)"""
    x, parts = [mp.mpf(0)], []
    for k, a, b in zip(degrees, breaks, breaks[1:]): q = cheb(k); parts.append((len(x) - 1, a, b, q[3])); x += [a + (b - a) * v for v in q[0][1:]]
    return x, parts


def shape(bend, U):
    """beta, U beta', beta2, U beta2' at U, mpmath or arrays"""
    b = (float if isinstance(U, (float, np.ndarray)) else mp.mpf)(bend.lstrip("mn")); b = dd([b]) if isinstance(U, DD) else qd([b]) if isinstance(U, QD) else b; k = 1 + U
    if bend[0] == "n": d = 1 + U / b; t = (1 - U) / d; v = U / k; return 1 - t * t, 2 * U * t * (1 + 1 / b) / (d * d), 8 * v * v * (U - 1) / k, 8 * v * v * ((3 * U - 2) - 3 * v * (U - 1)) / k
    q = (1 + b) * U / (U + b) if bend != "0" else 1 + 0 * U; dq = q * b / (U + b) if bend != "0" else 0 * U
    return (q, dq, 0 * U, 0 * U) if bend[0] != "m" else (q, dq, 4 * U * (U - 1) / (k * k), 4 * U * ((2 * U - 1) - 2 * U * (U - 1) / k) / (k * k))


class Log:
    """the radius U has u = U H, H = h0 + beta (h - h0) + beta2 gam h, h(theta) the light cone's u and h0 the exponential of the mean of ln h.  beta goes
    from 0 at the center, where U is a constant times u (a line that bends with the cone would cost harmonics there), to 1 at the cone U = 1, and beta2
    is 0 at both and U - 1 near the cone.  With rho = d ln U/d ln u and tau = d_theta ln u, both at fixed U: delta = rho U d_U, and d_theta at fixed u is
    d_theta - tau delta.  ln h (even harmonics) is an unknown, with the cone's own equation w x_h' = x_h - c, x_h^2 = n h.
    bend: a number b has beta = (1 + b) U/(U + b), gam = 0; "mb" the same beta, and gam(theta), a fixed function made from the start (gamma), lets the
    slower characteristics part from the cone at the same rate at every theta, so that they all leave at uend; "nb" beta = 1 - ((1 - U)/(1 + U/b))^2."""

    def __init__(s, D, M, N, uend, u0="0.05", bend="0", G=None, mutate=None, cut=None, dense=True, num=None, points=None):
        num = s.num = num or dd; s.arr = QD if num is qd else DD
        s.degrees = str(N); d = s.deg = split(N); N = sum(d); mp.mp.dps = 50 if num is dd else 75; s.D, s.M, s.N, s.uend, s.u0, s.bend, s.mutate = str(D), M, N, str(uend), str(u0), str(bend), mutate; n = mp.mpf(s.D) - 2; u0 = mp.mpf(s.u0); s.K = (M + 1) // 2; s.G = G = G or 2 * M; s.n = float(n)
        s.e = num([1 / n]); s.e1 = num([1 / (n - 1)]); s.nd = num([n]); S = mp.log1p(mp.mpf(s.uend) / u0); s.cut = str(cut or CUT); b = mp.log1p(mp.mpf(s.cut) / u0) / S; q = len(d) - 1; x, s.parts = lay(d, [b * i / q for i in range(q)] + [b, mp.mpf(1)] if q else [mp.mpf(0), mp.mpf(1)]); u = points or [u0 * mp.expm1(S * q) for q in x]; s.S = float(S)
        s.radii = u0, S, u; s.u = num(u); s.A = [num(v[3]) for v in s.parts]
        assert not dense or len(d) == 1, "pieces are for log_chain.py"
        if dense:                                                                                                                     # d/dU, U d/dU, half the integral over U
            _, Dx, I, _ = cheb(N); s.Du = num([[q / S / (u[i] + u0) for q in Dx[i]] for i in range(N + 1)]); s.del_ = num([[u[i] * q / S / (u[i] + u0) for q in Dx[i]] for i in range(N + 1)])
            s.Int = num([[I[i][j] * S * (u[j] + u0) / 2 for j in range(N + 1)] for i in range(N + 1)])
        q = [shape(s.bend, v) for v in u]; s.beta, s.dbeta, s.beta2, s.dbeta2 = (num([v[k] for v in q]) for k in range(4))
        v = mp.log1p(1 / u0) / S; o, a, b, A = s.parts[-1]; X = 2 * (v - a) / (b - a) - 1; assert X > -1; r = [mp.mpf(0)] * (N + 1); r[o:] = [mp.fsum(mp.chebyt(m, X) * A[m][j] for m in range(d[-1] + 1)) for j in range(d[-1] + 1)]; s.at1 = num([r])       # the value at U = 1
        co = [mp.cos(mp.pi * k / G) for k in range(2 * G)]; si = [mp.sin(mp.pi * k / G) for k in range(2 * G)]
        def basis(mu): return num([[f(m * g) for m in mu for f in (lambda q: co[q % (2 * G)], lambda q: -si[q % (2 * G)])] for g in range(G)]), \
            num([[f(m * g) for m in mu for f in (lambda q, m=m: -m * si[q % (2 * G)], lambda q, m=m: -m * co[q % (2 * G)])] for g in range(G)])
        s.B, s.Bt = basis([2 * k + 1 for k in range(s.K)]); s.P = s.B.T * num([mp.mpf(2) / G])                                          # f = sum re cos - im sin
        C, Ct = basis([2 * k for k in range(s.K + 1)]); i = np.r_[0, 2:2 * s.K + 2]; s.C, s.Ct = C[:, i], Ct[:, i]; s.PC = s.C.T * num([mp.mpf(2) / G]); s.PC[0] = s.PC[0] * 0.5
        s.L = len(i); s.nf = 4 * s.K * (N + 1); s.size = s.nf + s.L; s.Dt = s.P @ s.Bt
        s.FC, s.FS = (num([[f[2 * k * g % (2 * G)] / G for g in range(G)] for k in range(2 * s.K)]) for f in (co, si))                 # half the cos and sin parts at the even harmonics to 2M
        s.bends([0.0])

    def bends(s, gam):
        """gam by its harmonics"""
        s.gam = np.zeros(s.L); i = min(s.L, len(gam)); s.gam[:i] = gam[:i]; g = s.arr(s.gam[:, None]); ga, s.gt = s.C @ g, s.Ct @ g; s.a0, s.a1, s.b0, s.b1 = 1 - s.beta, s.beta + s.beta2 * ga, -s.dbeta, s.dbeta + s.dbeta2 * ga

    def join(s, x): pass

    def ddU(s, f): return f @ s.Du.T
    def delta(s, f): return f @ s.del_.T
    def integ(s, f): return f @ s.Int.T
    def inner(s, f): return bmm(s.Li, f[:, :, None])[:, :, 0]

    def lsolve(s, f):
        """F from its linear equation; past double-double, that solution corrected with the equation's own residual"""
        if s.arr is DD: return s.inner(f)
        F = quad(s.inner(low(f))); co, r2 = s.ops
        for _ in range(2): F = F + s.inner(low(f - co * F - r2 * s.delta(F)))
        return F

    def factors(s, J, rank, exact=None): return Factors(J, rank)
    def sides(s, Y, Z, y, z): return [(slice(None), s.delta(Y), s.delta(Z), s.ddU(Y) * 2)]                                                    # points, U dY/dU, U dZ/dU, 2 dY/dU there
    def mix(s, rows, y=None, z=None): return rows[0]
    def trim(s, x): return x

    def fields(s, y, z, l):
        """y, z: [harmonic part, point], l the harmonics of ln h -> values on the lines, and what the tangent needs"""
        Y, Z, lam = s.B @ y, s.B @ z, s.C @ l[:, None]; h = exp(lam); h0 = exp(l[:1]); H = h0 * s.a0 + h * s.a1; rho = 1 / (1 + (h0 * s.b0 + h * s.b1) / H); u = H * s.u; Q = Y * Y + s.e * u * Z * Z; I = np.eye(s.N + 1); e1 = s.e1
        L = (I * (1 + 2 * e1))[None] + (rho * e1 * 2)[:, :, None] * s.del_ + (u * Q * e1 * 0.5)[:, :, None] * I
        s.Li = Li = binv(low(L)); s.ops = u * Q * e1 * 0.5 + (1 + 2 * e1), rho * e1 * 2; F = s.lsolve(Q * 0.5); A = 1 - e1 * u * F; E = F / A; g = s.integ(E * H / rho); return Y, Z, Q, Li, A, F, E, exp(g), h, u, g, h0, H, rho

    def res(s, x, tangent=False):
        y, z, l, w = s.unpack(x); Y, Z, Q, Li, A, F, E, c, h, u, g, h0, H, rho = s.fields(y, z, l); e, e1, N = s.e, s.e1, s.N; I = np.eye(N + 1); q = -1 if s.mutate == "kinetic" else 1; k, m, nf = 2 * s.K, N + 1, s.nf
        l1t = s.Ct @ l[:, None]; lt = h * (s.a1 * l1t + s.beta2 * s.gt) / H; Bty, Btz = s.Bt @ y, s.Bt @ z; sides = []
        for i, dY0, dZ0, YU in s.sides(Y, Z, y, z): Zi, rh = Z[:, i], rho[:, i]; sides.append((i, dY0, dZ0, YU, Zi + e * (Zi + rh * dZ0 * (2 * q) + u[:, i] * E[:, i] * Zi), YU * rh / H[:, i] + E[:, i] * Y[:, i], Bty[:, i] - lt[:, i] * rh * dY0, Btz[:, i] - lt[:, i] * rh * dZ0))
        xh = exp((s.C @ l[:, None] + ln(s.nd)) * 0.5); c1 = exp(g @ s.at1.T)
        R = *s.mix([(s.P @ (Y[:, i] + rho[:, i] * dY0 * 2 + w * yt - c[:, i] * W), s.P @ (Z[:, i] * 2 + rho[:, i] * dZ0 * 2 + w * zt - c[:, i] * V)) for i, dY0, dZ0, YU, W, V, yt, zt in sides], y, z), s.PC @ (c1 / xh - 1 + w * l1t * 0.5); f = s.arr(np.zeros(s.size + 1))
        f[:nf // 2], f[nf // 2:nf], f[nf:-1], f[-1:] = R[0].reshape(-1), R[1].reshape(-1), R[2].reshape(-1), y[1, :1]
        if not tangent: return f
        J = s.lines(w, Y, Z, Li, A, E, c, u, H, rho, sides, lt, c1 / xh, q); iA, ch = 1 / (A * A), c1 / xh
        def put(r, rows): a, b = s.mix([(s.P @ v1, s.P @ v2) for v1, v2 in rows]); J.cols[:o, r], J.cols[o:, r] = a.reshape(-1), b.reshape(-1)
        o, dF0 = nf // 2, s.delta(F); eta = 1 / rho                                                                                # the columns of ln h
        for r in range(s.L):
            v, vt = s.C[:, r:r + 1], s.Ct[:, r:r + 1]; dh = h * v; d0 = h0 * (1.0 if r == 0 else 0.0); dH = s.a0 * d0 + s.a1 * dh; du = s.u * dH; deta = (s.b0 * d0 + s.b1 * dh - (eta - 1) * dH) / H; drho = -(rho * rho * deta)
            dt = (s.a1 * (dh * l1t + h * vt) + dh * s.beta2 * s.gt - lt * dH) / H; dE = s.lsolve((e * du * Z * Z * A - e1 * du * Q * F) * 0.5 - 2 * e1 * drho * dF0) * iA + e1 * du * E * E
            dg = s.integ(dE * H * eta + E * (dH * eta + H * deta)); c1r, dHr = (2 - w * lt) * drho - w * rho * dt, drho - rho * dH / H; rest = c * e * (du * E * Z + u * Z * dE), c * Y * dE; ce = c * e * drho * (2 * q); cH = c / H * dHr
            put(r, [(c1r[:, i] * dY0 - c[:, i] * W * dg[:, i] - ce[:, i] * dZ0 - rest[0][:, i], c1r[:, i] * dZ0 - c[:, i] * V * dg[:, i] - cH[:, i] * YU - rest[1][:, i]) for i, dY0, dZ0, YU, W, V, _, _ in sides])
            J.end[:s.L, r] = (s.PC @ (ch * ((dg @ s.at1.T) - v * 0.5) + w * vt * 0.5)).reshape(-1)
        put(s.L, [v[6:] for v in sides]); J.end[:s.L, s.L] = (s.PC @ (l1t * 0.5)).reshape(-1)
        return f, J

    def lines(s, w, Y, Z, Li, A, E, c, u, H, rho, sides, lt, ch, q):
        """the tangent on the lines of theta"""
        e, N, k, m = s.e, s.N, 2 * s.K, s.N + 1; I = np.eye(m); W, V = sides[0][4:6]
        J = Tangent(s, DD(np.zeros((s.G, 2 * m, 2 * m))), w); iA = 1 / (A * A); cEY, cEZ, cW, cV = c * Y, c * e * u * Z, c * W, c * V; at1 = DD(*(np.broadcast_to(v, (s.G, 1, m)).copy() for v in (s.at1.h, s.at1.l)))
        hI = s.Int[None] * (H / rho)[:, None, :]; pc = DD(np.zeros((s.L, s.G * m)))
        for b, src in enumerate((Li * (A * Y)[:, None, :], Li * (A * e * u * Z)[:, None, :])):
            dE = src * iA[:, :, None]; dg = bmm(hI, dE); T = [-(cW[:, :, None] * dg) - cEZ[:, :, None] * dE, -(cV[:, :, None] * dg) - cEY[:, :, None] * dE]      # d (R1, R2) / d (Y or Z) on a line, without w d_theta
            T[b] = T[b] + I * (b + 1) + ((2 - w * lt) * rho)[:, :, None] * s.del_
            if b == 0: T[1] = T[1] - (c * rho / H * 2)[:, :, None] * s.Du - (c * E)[:, :, None] * I
            else: T[0] = T[0] - c[:, :, None] * (I * (1 + e) + rho[:, :, None] * s.del_ * e * (2 * q)) - (c * e * u * E)[:, :, None] * I
            for a in (0, 1): J.T[:, a * m:(a + 1) * m, b * m:(b + 1) * m] = T[a]
            t = ch * bmm(at1, dg)[:, 0]; t = (s.PC[:, :, None] * t[None]); t = DD(t.h.transpose(1, 0, 2), t.l.transpose(1, 0, 2)).reshape(s.G, s.L * m); t = (s.B.T @ t).reshape(k, s.L, m)
            J.rows[:s.L, b * k * m:(b + 1) * k * m] = DD(t.h.transpose(1, 0, 2), t.l.transpose(1, 0, 2)).reshape(s.L, k * m)
        J.rows.h[s.L, m] = 1; return J

    def unpack(s, x): k = s.nf // 2; return x[:k].reshape(2 * s.K, s.N + 1), x[k:2 * k].reshape(2 * s.K, s.N + 1), x[2 * k:-1], x[-1:]

    def pack(s, y, z, l, w):
        x = s.arr(np.zeros(s.size + 1)); k = s.nf // 2; x[:k], x[k:2 * k], x[2 * k:-1], x[-1:] = y.reshape(-1), z.reshape(-1), l, w; return x

    keep = 1e-29

    def clean(s, x):
        """a start without the rough part of its high Chebyshev coefficients: on each piece the polynomial up to the last coefficient above `keep` of the largest.  The product
        of that part and the start's error comes back through the weak directions, up to 1e40 times larger, and so does what a cut above that part takes away.  `rough` sets
        keep; 0 is no cut, for a start that is smooth already"""
        r = QD(*(v.copy() for v in x.p)); y = r[:s.nf].reshape(4 * s.K, s.N + 1); mp.mp.dps = 75; top = y.max()
        for o, k, *_ in s.parts_k():
            A = cheb(k)[3]; i = slice(o, o + k + 1); C = np.abs((y[:, i] @ qd(A).T).h).max(0); c = int(np.r_[0, np.nonzero(C > s.keep * top)[0]].max())
            if c < k: co = [mp.cos(mp.pi * j / k) for j in range(2 * k)]; y[:, i] = y[:, i] @ qd([[mp.fsum(co[j * (k - r) % (2 * k)] * A[j][m] for j in range(c + 1)) for m in range(k + 1)] for r in range(k + 1)]).T
        r[:s.nf] = y.reshape(-1); return r

    def parts_k(s): return [(o, k) for (o, *_), k in zip(s.parts, s.deg)]

    def newton(s, x, it=8, tol=1e-12, show=True, near=5.0, rank=None, fine=None, exact=False):
        """a step with the factors of an earlier state counts only if it is a tenth of the last one; else the factors are made anew.  fine: the same grid in
        quad-double; the state is then kept, and the residual formed, in quad-double.  exact: the tangent too, and the weak directions are solved with it (log_chain.py).
        Those directions differ a little from state to state, so a first step may grow by the next factors, and steps with old factors can be 100 times below the true error"""
        x = s.trim(x)
        if fine:
            s.join(x); fine.bends(s.gam); fine.k = [quad(v) for v in getattr(s, "k", [])]; x = fine.clean(quad(x)) if exact and fine.keep else quad(x); res = fine.res if exact else lambda v: low(fine.res(v))
        else: res = s.res
        rank = 2 * s.K + 30 if rank is None else rank; F = None; fine or s.join(x); st = least = np.inf; s.count = s.made = 0; s.info = ""; s.at_floor = None
        while s.count < it:
            t = time.time(); d = None; before = None
            if F and lam == 1 and st < 0.01:
                before = res(x); d = F.solve(-before); d = d if d.max() < 0.1 * st else None
            old = d is not None
            if not old and exact and least < tol: break                                                                                  # as far down as these factors go
            if not old: F = None; f, J = s.res(low(x), True); f, Jq = fine.res(x, True) if exact else (res(x) if fine else f, None); F = s.factors(J, rank, Jq); d = F.solve(-f); s.made += 1; s.info = F.info; before = f
            st = d.max(); lam = min(1.0, 0.1 / abs(d.h[-1]), near / st); x = x + (d if lam == 1 else d * lam); s.count += 1
            if show: print(f"  it {s.count}: step {st:.2e}  dw {d.h[-1]:+.2e}  damping {lam:.2g}  Delta {s.period(x):.13f}  {time.time() - t:.1f} s  {'old factors' if old else F.info}", flush=True)
            least = min(least, st)
            if st <= FLOOR_STEP and lam == 1:
                a, b = before.max(), res(x).max()
                if floor_reached(st, a, b): s.at_floor = (st, a, b); print(f"  Newton floor reached at step {s.count}: step {st:.1e}, max|F| {a:.1e} to {b:.1e}, a cut of {a / b:.1f}", flush=True); break
            if exact and st < tol and res(x).max() > 1e3 * fine.floor(x): continue                                                       # a small step alone proves nothing: down to what rounding leaves
            if st < tol or not np.isfinite(st) or st > 100 * (max(least, 1e-3) if exact else least): break
        s.step = st; s.whole = x; s.used = F; s.weakest = getattr(F, "least", None); s.end = (res(x).max(), (fine or s).floor(x)); return low(x)

    def floor(s, x):
        """what rounding leaves of the residual: eight units in the last place of the largest sum U dY/dU"""
        rows = [s.del_] if hasattr(s, "del_") else [p[2] for p in s.loc]; return max(np.abs(v.h).sum(1).max() for v in rows) * x.max() * 8 * (2.0 ** -106 if s.arr is DD else 2.0 ** -212)

    def period(s, x): return 2 * np.pi / x.h[-1]

    def save(s, path, x): np.savez(path, D=s.D, M=s.M, N=s.N, uend=s.uend, u0=s.u0, bend=s.bend, gam=s.gam, degrees=s.degrees, cut=s.cut, h=x.h, l=x.l, **(dict(rest=np.stack(s.whole.p[2:])) if isinstance(getattr(s, "whole", None), QD) else {}))


def parts(q):
    """a decimal string as a double-double"""
    v = mp.mpf(q); h = float(v); return h, float(v - h)


def series(path):
    """a state of ladder/: a, w, Y, Z as [power, harmonic part], for f = sum re cos - im sin (the file has half of it)"""
    mp.mp.dps = 40
    with open(path) as f: h = f.readline().split(); v = np.array([parts(q) for q in f.read().split()])
    M, J, a = int(h[0]), int(h[1]), h[2]; K = (M + 1) // 2; b = v[1:].reshape(J + 1, 2, 2 * K, 2)
    return a, DD(v[:1, 0], v[:1, 1]), DD(2 * b[:, 0, :, 0], 2 * b[:, 0, :, 1]), DD(2 * b[:, 1, :, 0], 2 * b[:, 1, :, 1])


def cone(G, w, n, lnc, u):
    """ln h on G lines: w x' = x - c(x, theta) taken backward until periodic (float64, Newton's own equation makes it exact); lnc: [line, u]"""
    from scipy.interpolate import RectBivariateSpline
    t = np.arange(3 * G + 1) * np.pi / G - np.pi; f = RectBivariateSpline(t, np.log(u), np.vstack([lnc, lnc, lnc, lnc[:1]])); k = 8; dt = -np.pi / (k * G); l = 0.5 * np.log(n * u[-1] * 0.5)
    g = lambda t, l: (1 - np.exp(min(f(t, 2 * l - np.log(n))[0, 0], 50) - l)) / w
    for p in range(30):
        l0 = l; tr = [l]
        for i in range(k * G): t = np.pi + i * dt; a = g(t, l); b = g(t + dt / 2, l + dt / 2 * a); d = g(t + dt / 2, l + dt / 2 * b); l += dt / 6 * (a + 2 * b + 2 * d + g(t + dt, l + dt * d)); tr.append(l)
        if abs(l - l0) < 1e-13: break
    return 2 * np.array(tr[::-1][:-1:k]) - np.log(n)


def load(path, make=Log):
    """a stored state and its grid; with a grid in quad-double all four parts of the state, where the file has them"""
    q = np.load(path); t = make(str(q["D"]), int(q["M"]), str(q["degrees"]) if "degrees" in q else int(q["N"]), str(q["uend"]), str(q["u0"]), str(q["bend"]) if "bend" in q else "0", cut=str(q["cut"]) if "cut" in q else None); t.bends(q["gam"] if "gam" in q else [0.0]); return t, DD(q["h"], q["l"]) if t.arr is DD else QD(q["h"], q["l"], *(q["rest"] if "rest" in q else ()))


def gamma(t, x, bend):
    """gam for the state x on t: g = 1 + gam has w g' = (a - mean a) g and mean 1, a = (1 - u E) c/x at the cone, the local rate at which the slower
    characteristics part from it"""
    y, z, l, w = t.unpack(x); q = t.fields(y, z, l); E, c, u = q[6].h, q[7].h, q[9].h; H, cc = (v @ t.at1.h[0] for v in (u * E, c))
    h = np.exp(t.C.h @ l.h); a = (1 - H) * cc / np.sqrt(t.n * h); G = t.G; f = np.fft.rfft(a) / w.h[0]; k = 2 * np.arange(len(f)); f[1:] = f[1:] / (1j * k[1:]); f[0] = 0; g = np.exp(np.fft.irfft(f, G)); g /= g.mean(); return t.PC.h @ (g - 1 - shape(bend, 1.0)[1] * (1 - np.exp(l.h[0]) / h))


def start(s, path):
    """a state file on this grid, in the grid's own numbers.  In double-double each value carries a rounding of its own, near 1e-32, which is not smooth in U.  Times the
    start's error that comes back up to 1e34 times larger (solution 10).  So --exact takes its starts on the grid in quad-double: what is left is then smooth"""
    num, arr, fit = s.num, s.arr, 1e-16 if s.arr is DD else 1e-33
    if path.endswith(".npz"):
        t, xt = load(path, lambda *a, **k: type(s)(*a, num=num, **k)); yy, zz, ll, w = t.unpack(xt); k = min(2 * s.K, 2 * t.K); mp.mp.dps = 50 if arr is DD else 75; l = arr(np.zeros(s.L)); i = min(s.L, t.L); l[:i] = ll[:i]
        if t.bend == s.bend: s.bends(t.gam * getattr(s, "more", 1.0))
        elif s.bend[0] in "mn": s.bends(gamma(t, xt, s.bend))
        h = exp(s.C @ l[:, None]); h0 = exp(l[:1]); u = s.u * (h0 * s.a0 + h * s.a1); ga = s.C[:, :i] @ arr(t.gam[:i, None]); U = u * (1 / h0)                              # U of the old state for each point, by Newton's iteration
        for n in range(60):
            b, db, b2, db2 = shape(t.bend, U); H = h0 + b * (h - h0) + b2 * ga * h; d = (u / H - U) / (1 + (db * (h - h0) + db2 * ga * h) / H); U = U + arr(np.clip(d.h, -0.6 * U.h, 1.5 * U.h + 1e-300), *(q * (np.abs(d.h) < 0.6 * U.h) for q in d.p[1:]))
            if n > 3 and np.abs(d.h / np.maximum(U.h, 1e-300)).max() < fit: break
        q = ln(1 + U * num([1 / mp.mpf(t.u0)])) * num([1 / mp.log1p(mp.mpf(t.uend) / mp.mpf(t.u0))]); out = []
        for f in (yy, zz):
            F = s.B[:, :k] @ f[:k]; r = arr(np.zeros(q.shape))
            for n, (o, a, b, _) in enumerate(t.parts):
                X = (q - num([a])) * num([2 / (b - a)]) - 1; X[X.h > 1.1] = 1.1; here = (q.h > float(a)) if n else q.h > -1; N = len(t.A[n].h) - 1; C = F[:, o:o + N + 1] @ t.A[n].T; two = X * 2; p = v = arr(np.zeros(X.shape))      # Clenshaw's sum
                for m in range(N, 0, -1): p, v = two * p - v + C[:, m:m + 1], p
                g = X * p - v + C[:, :1]; r[here] = g[here]
            out.append(s.P @ r)
        return s.pack(out[0], out[1], l, w)
    a, w, Y, Z = series(path); k = min(2 * s.K, Y.shape[1]); B = s.B[:, :k]; aa = float(a)
    uu = np.geomspace(1e-3, 200, 600); lnc = np.log(center_c(s, Y.h[:, :k], Z.h[:, :k], aa, uu)); lam = cone(s.G, w.h[0], s.n, lnc, uu)
    l = s.PC @ arr(lam)[:, None]; h = exp(s.C @ l); h0 = exp(l[0])
    for again in range(1 + (s.bend[0] in "mn")):
        u = (h0 * s.a0 + h * s.a1) * s.u; v = u / (u + num([mp.mpf(a)])); out = []
        for F in (Y, Z):
            q = arr(np.zeros(v.shape)); C = (F if arr is DD else quad(F))[:, :k] @ B.T                                                                          # [power, line]
            for j in range(F.shape[0] - 1, -1, -1): q = q * v + C[j][:, None]
            out.append(s.P @ q)
        x = s.pack(out[0], out[1], l[:, 0], w)
        if s.bend[0] in "mn" and not again: s.bends(gamma(s, x, s.bend))
    return x


def center_c(s, Y, Z, a, u):
    """c on the lines at the points u, float64: the trapezoid rule on three grids of ln u, extrapolated to zero spacing (Romberg)"""
    a, b, c = (trapezoid_c(s, Y, Z, a, u, n) for n in (3000, 6000, 12000)); b, c = (4 * b - a) / 3, (4 * c - b) / 3; return (16 * c - b) / 15


def trapezoid_c(s, Y, Z, a, u, n):
    """the two radial equations by the trapezoid rule on n intervals of ln u"""
    from scipy.interpolate import CubicSpline
    t = np.linspace(np.log(u[0] * 1e-6), np.log(u[-1]), n + 1); x = np.exp(t); v = x / (x + a); B = s.B.h[:, :Y.shape[1]]; pv = np.polynomial.polynomial.polyval
    Q = (B @ pv(v, Y)) ** 2 + s.e.h[0] * x * (B @ pv(v, Z)) ** 2; e1 = s.e1.h[0]; H = np.zeros_like(Q); H[:, 0] = x[0] * Q[:, 0] / 2 / (1 + 2 * e1); dt = t[1] - t[0]        # b = 1 + e1 H, 1/b = 1 - e1 K, 2 e1 dK/dt + (1 + e1 u Q/2) K = u Q/2
    K = H[:, 0]; g = np.zeros_like(Q); g[:, 0] = H[:, 0] / 2; f = x * Q / 2
    for i in range(1, len(x)):
        p, q = (1 + e1 * f[:, i - 1]) / (2 * e1), (1 + e1 * f[:, i]) / (2 * e1); K = (K * (1 - dt / 2 * p) + dt / 2 * (f[:, i - 1] + f[:, i]) / (2 * e1)) / (1 + dt / 2 * q); H[:, i] = K / (1 - e1 * K); g[:, i] = g[:, i - 1] + dt / 4 * (H[:, i - 1] + H[:, i])
    return np.exp(CubicSpline(t, g, axis=1)(np.log(u)))


def tails(s, x):
    """the last coefficients in the radius and the last harmonics, over the largest"""
    y, z, l, w = s.unpack(x); r = []
    for f in (y, z): C = [np.abs((f[:, o:o + len(A.h)] @ A.T).h).max(0) for (o, *_), A in zip(s.parts, s.A)]; h = np.abs(f.h).max(1); r.append((max(v[-3:].max() for v in C) / max(v.max() for v in C), h[-2:].max() / h.max()))
    return max(q[0] for q in r), max(q[1] for q in r)


def ends(f, k):
    """the largest of the last three Chebyshev coefficients of functions given at k + 1 points cos(pi i/k), [.., point], in quad-double"""
    import multidouble as md
    mp.mp.dps = 75; half = lambda j: mp.mpf(1) / (1 + (j in (0, k))); T = md.qd_from_mp([2 * half(i) * half(j) * mp.cos(mp.pi * i * j / k) / k for i in range(k - 2, k + 1) for j in range(k + 1)])
    return float((quad(f).reshape(-1, k + 1) @ QD(*(np.reshape(v, (3, k + 1)) for v in T)).T).max())


def ratio(s, x):
    """what the points at the cone leave out, by the last coefficients of both fields there, the weakest singular value of the last factors and the first over the second"""
    o, k = s.parts[-1][0], s.N + 1 - s.parts[-1][0]; e = max(ends(f[:, o:], k - 1) for f in (x[:s.nf].reshape(2, 2 * s.K, s.N + 1)[i] for i in (0, 1))); w = getattr(s, "weakest", None); return dict(cone_tail=e, weakest=w, tail_ratio=e / w if w else None)


def cone_warning(r, mutate=None):
    """the line printed when the cone's last coefficients are larger than the weakest singular value (tail_ratio above 1, the same warning for every arithmetic option: plain, --fine, --exact); None
    when the ratio is below 1 or the solve made none (--full).  --mutate=nowarn removes it"""
    q = r.get("tail_ratio")
    if mutate == "nowarn" or q is None or q == "" or not float(q) > 1: return None
    return f"WARNING cone: the last coefficients at the cone are {float(q):.1e} times the weakest singular value ({float(r['cone_tail']):.0e} against {float(r['weakest']):.0e}); the solution may be wrong in its 7th digit or off the solution"


def warn_check(mutate):
    """planted ratios 3 and 1e-3 and the stored rows of hp/data/points_log_s6_s11.csv and points_log_s4.csv: those with a ratio above 1 must warn, the others not"""
    import csv; here = os.path.dirname(os.path.abspath(__file__)); rows_ = [dict(tail_ratio=3.0, cone_tail=3e-10, weakest=1e-10), dict(tail_ratio=1e-3, cone_tail=1e-13, weakest=1e-10), dict(tail_ratio=None, cone_tail=1e-13, weakest=None)]; want = [True, False, False]
    for f in ("points_log_s4.csv", "points_log_s6_s11.csv"):
        for v in csv.DictReader(open(os.path.join(here, "..", "..", "hp", "data", f))):
            if v["tail_ratio"]: rows_.append(v); want.append(float(v["tail_ratio"]) > 1)
    got = [cone_warning(v, mutate) is not None for v in rows_]; bad = sum(g != w for g, w in zip(got, want)); ok = bad == 0 and sum(want) > 5
    print(f"{'ok  ' if ok else 'FAIL'} the cone warning on {len(rows_)} records, {sum(want)} with a ratio above 1: {bad} differ"); return ok


def check(path, mutate, bend="n1"):
    """the Jacobian against central differences at M 9, N 10; --mutate=jac spoils one entry"""
    s = Log("12", 9, 10, "1.3", "0.08", bend); x = start(s, path); s.bends(np.r_[0.02, 0.3, -0.2, 0.1, np.zeros(s.L - 4)] if bend[0] in "mn" else [0.0]); s.join(x); J = s.res(x, True)[1]; v = np.random.default_rng(0).normal(size=s.size + 1); eps = 1e-9
    if mutate == "jac": J.T.h[1, 7, 5] += 1e-6
    d = (s.res(x + DD(v) * eps) - s.res(x - DD(v) * eps)) * (0.5 / eps) - (J @ DD(v[:, None]))[:, 0]; ok = d.max() < 1e-9 and np.abs(J.dense() - (J @ DD(np.eye(s.size + 1))).h).max() < 1e-11
    print(f"{'ok  ' if ok else 'FAIL'} Jacobian against central differences: largest difference {d.max():.1e}"); return ok


def var(D): return mp.log(mp.mpf(str(D)) - 3)


def weights(X, x): return [mp.fprod((x - b) / (a - b) for j, b in enumerate(X) if j != i) for i, a in enumerate(X)]


def scale(q):
    """the mean radius of the light cone in a stored state: the exponential of the mean of ln h"""
    return float(np.exp(q["h"][4 * ((int(q["M"]) + 1) // 2) * (int(q["N"]) + 1)]))


def period(path): q = np.load(path); return float(2 * np.pi / q["h"][-1])


def predict(s, paths):
    """the polynomial in ln(D - 3) through the states of the paths, taken to this D point by point of the grid, u0 times the cone's radius held fixed.  Each point is followed
    through D by s = ln(1 + U/u0) at the center, and by U at the last cut and at uend, with a quadratic in s between: smooth, and it keeps a state's own last cut, where its
    derivative jumps a little, out of the piece that holds the cone"""
    mp.mp.dps = 50 if s.arr is DD else 75; Q = [np.load(p) for p in paths]; w = weights([var(q["D"]) for q in Q], var(s.D)); r = s.arr(np.zeros(s.size + 1)); u = float(s.u0) * float(np.exp(sum(float(a) * np.log(scale(q)) for a, q in zip(w, Q))))
    gam = 0; u0, S, U = s.radii; c, e = mp.mpf(s.cut if len(s.deg) > 1 else "0.5"), mp.mpf(s.uend); sc = mp.log1p(c / u0)
    for a, p, q in zip(w, paths, Q):
        name = f"{u / scale(q):.6g}"; v = mp.mpf(name); f, g = mp.log1p(c / v) / sc, mp.log1p(e / v) / S; b = (g - f) / (S - sc); at = [v * mp.expm1(l * (f + b * (l - sc))) for l in (mp.log1p(x / u0) for x in U)]
        t = type(s)(str(q["D"]), s.M, s.degrees, s.uend, name, s.bend, cut=s.cut, points=at, num=s.num); t.more = getattr(s, "more", 1.0); r = r + start(t, p) * s.num([a]); gam = gam + float(a) * t.gam
    s.bends(gam); return r


CENTER = 0.054                                                                                # u0 times the cone's radius: the scale in u of the inner end of the logarithm


def near_scale(D, M, ue, path):
    """the mean radius of the light cone in the start"""
    if isinstance(path, list): return float(np.exp(sum(float(a) * np.log(scale(np.load(p))) for a, p in zip(weights([var(np.load(p)["D"]) for p in path], var(D)), path))))
    if path.endswith(".npz"): return scale(np.load(path))
    s = Log(D, int(M), 16, ue, "0.05", "0"); return float(np.exp(s.unpack(start(s, path))[2].h[0]))


def leave(s, x):
    """(2 - w tau) - 2 c/x_r, the rate at which the slower characteristics leave through U: its least value over theta at uend (must be positive, or data
    would be needed there), and 1 - (the largest u E on the cone), the local rate at which they part from the cone"""
    y, z, l, w = s.unpack(x); Y, Z, Q, Li, A, F, E, c, h, u, g, h0, H, rho = (v.h if isinstance(v, DD) else v for v in s.fields(y, z, l)); lt = h * (s.a1.h * (s.Ct.h @ l.h[:, None]) + s.beta2.h * s.gt.h) / H; j = s.N
    v = 2 - w.h[0] * lt[:, j] - 2 * c[:, j] / np.sqrt(u[:, j] * float(s.n)); q = (u * E) @ s.at1.h[0]; return float(v.min()), float(1 - q.max()), float(1 - q.mean())


def exponent(D, M, path, make):
    """p of the irregular solutions |U - 1|^p at the light cone, (D/2 - 2 + g)/(1 - g) with g the mean of (c/x) u E there"""
    s = make(D, int(M), "2x24+40" if make is not Log else 64, "1.3", "0.05", "n1"); x = start(s, path); s.join(x); y, z, l, w = s.unpack(x); q = s.fields(y, z, l); uE, c = (v @ s.at1.h[0] for v in (q[9].h * q[6].h, q[7].h))
    g = float((c / np.sqrt(s.n * np.exp(s.C.h @ l.h)) * uE).mean()); return g, (float(D) / 2 - 2 + g) / (1 - g)


def rough(path):
    """where `clean` cuts this start: a state with all four parts is smooth, and a prediction from such states down to about 1e-40; double-double states are rough from 1e-20 down"""
    p = path if isinstance(path, list) else [path]; return 1e-20 if any(v.endswith(".npz") and "rest" not in np.load(v) for v in p) else 1e-36 if isinstance(path, list) else 0


def one(D, spec, path, out, kw, last=None):
    """one solve at M:N:UEND:U0:BEND from a state or the prediction from several; prints and logs it.  Returns (its record, its path) or None"""
    M, N, ue, u0, bend, cut = (spec.split(":") + ["n1", None][spec.count(":") - 3:])[:6]; t = time.time(); u0 = f"{CENTER / near_scale(D, M, ue, path):.3g}" if u0 == "auto" else u0; s = kw.get("make", Log)(D, int(M), N, ue, u0, bend, mutate=kw.get("mutate"), cut=cut); fine = kw.get("make", Log)(D, int(M), N, ue, u0, bend, mutate=kw.get("mutate"), cut=cut, num=qd) if "fine" in kw else None; g = fine if "exact" in kw else s
    g.more = float(kw.get("gam", 1)); x = predict(g, path) if isinstance(path, list) else start(g, path); d0 = s.period(x); s.bends(g.gam)
    if fine: fine.keep = float(kw["keep"]) if "keep" in kw else rough(path)
    try: x = s.newton(x, int(kw.get("it", 8)), float(kw.get("tol", 1e-14 if "exact" in kw else 1e-9)), show="show" in kw, fine=fine, exact="exact" in kw, rank=0 if "full" in kw else int(kw["rank"]) if "rank" in kw else None)
    except Weak as e: print(f"D {D} {spec}: STOPPED, {e}", flush=True); return None
    tl = tails(s, x); q = exp(s.C @ s.unpack(x)[2][:, None]).h; ok = s.step < 1e-6; d = s.period(x); sec = time.time() - t; big = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1 if sys.platform == "darwin" else 1 / 1024) / 1e9
    rec = dict(D=D, M=s.M, N=s.N, degrees=s.degrees, cut=s.cut, uend=ue, u0=u0, bend=bend, Delta=f"{d:.13f}", moved=d - d0, change=None if last is None else d - last, newton_step=s.step, residual=s.end[0], floor=s.end[1], steps=s.count, factorings=s.made, cone=[round(float(q.min()), 5), round(float(q.max()), 5), round(float(q.mean()), 5)],
               scale=float(np.exp(s.unpack(x)[2].h[0])), leave=leave(s, x), tail_N=float(tl[0]), tail_M=float(tl[1]), seconds=round(sec, 1), GB=round(big, 2), unknowns=s.size + 1, ok=ok, fine=bool(fine), info=s.info, utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
    rec.update(ratio(s, s.whole)); rec.update(dict(gam=g.more) if g.more != 1 else {})
    print(f"D {D} M {M} N {N} uend {ue} u0 {u0} bend {bend}: Delta {d:.13f}{'' if ok else ' NOT SOLVED'}  start off by {d0 - d:+.1e}  {'' if last is None else f'change {d - last:+.1e}'}  {s.count} steps ({s.made} LU), last {s.step:.0e}, residual {s.end[0]:.0e} (floor {s.end[1]:.0e})  tails N {tl[0]:.0e} M {tl[1]:.0e}  "
          f"cone {q.min():.3f} to {q.max():.3f}  {sec:.0f} s, {big:.1f} GB  {s.info}, at the cone the last coefficients are {rec['cone_tail']:.0e}{'' if rec['tail_ratio'] is None else f", {rec['tail_ratio']:.1e} of that value"}", flush=True)
    w = cone_warning(rec)
    if w: print(w, flush=True)
    elif rec["tail_ratio"] is None: print("cone ratio not made: these factors have no small system", flush=True)
    path = f"{out}_D{D}_M{M}_N{N}_{ue}_{u0}_{bend}{'' if g.more == 1 else f'_gam{g.more}'}.npz"; rec["state"] = os.path.basename(path)
    if out:
        with open(f"{out}.jsonl", "a") as f: f.write(json.dumps(rec) + "\n")
    if not ok: return None
    if out: s.save(path, x)
    return rec, path


def solve(D, specs, first, out, kw):
    """one solve for each spec, each from the last one's state"""
    last = None
    for spec in specs:
        r = one(D, spec, first, out, kw, last)
        if r is None: return 1
        last = float(r[0]["Delta"])
        if out: first = r[1]
    return 0


def best(paths):
    """the paths, with a run's record OUT.jsonl replaced by its solved state of most harmonics, then most points, at each D, without states whose top harmonics are above 1e-6"""
    r = []
    for p in paths:
        if not p.endswith(".jsonl"): r.append(p); continue
        top = {}
        for q in map(json.loads, open(p)):
            if q["ok"] and q["tail_M"] < 1e-6 and (float(q["D"]) not in top or (q["M"], q["N"]) >= top[float(q["D"])][0]): top[float(q["D"])] = (q["M"], q["N"]), os.path.join(os.path.dirname(p), q["state"])
        r += [v[1] for v in top.values()]
    return r


def walk(out, Ds, known, M, N, kw):
    """down in D: each start is the polynomial through the nearest solved states, then 8 more harmonics and dN more points until both changes are below aim"""
    ue, bend, center, order, dN, aim = kw.get("uend", "1.3"), kw.get("bend", "n1"), float(kw.get("center", CENTER)), int(kw.get("order", 6)), int(kw.get("dN", 12)), float(kw.get("aim", 1e-8)); have = []; share = [float(v) for v in kw.get("share", "1").split("+")]; deg = kw.get("layout") or (lambda N, *_: "+".join(str(round(N * v / sum(share))) for v in share))
    for p in best(known): q = np.load(p); have.append((float(q["D"]), p, scale(q)))
    todo = [(D, True) for D in Ds]; failed = 0
    while todo:
        D, full = todo[0]; x = var(D); near = sorted(have, key=lambda v: abs(var(v[0]) - x))[:order]; X = [var(v[0]) for v in near]
        W = [float(a) for a in weights(X, x)]; u0 = f"{center / np.exp(sum(np.log(v[2]) * a for v, a in zip(near, W))):.3g}"; run = lambda M, N, path, last=None: one(D, f"{M}:{deg(N, u0, ue)}:{ue}:{u0}:{bend}:{kw.get('cut', CUT)}", path, out, kw, last)
        if "grid" in kw: M, N, dN = kw["grid"](sum(a * period(v[1]) for v, a in zip(near, W)), u0, ue)
        had = max(int(np.load(v[1])["M"]) for v in near); M = max(M, had); t = time.time(); short = max(M - 16, had); r = run(short, max(N - 16, 48) if short < M - 4 else N, [v[1] for v in near]); d0 = None if r is None else -r[0]["moved"]       # the long way from the start on a coarser grid, but never without harmonics that a state has
        if r and full and short < M - 4: r = run(M, N, r[1], float(r[0]["Delta"]))
        elif r: M = short
        if r is None:                                                         # halfway back, without the steps in M and N
            failed += 1; mid = mp.nstr(3 + mp.exp((X[0] + x) / 2), 5)
            if failed > int(kw.get("halve", 6)): print(f"walk ends at D {D}", flush=True); return 1
            todo.insert(0, (mid, False)); print(f"to D {mid} first", flush=True); continue
        todo.pop(0)
        if not full: have.append((float(D), r[1], r[0]["scale"])); continue
        off = d0; sm = sn = None
        for k in range(int(kw.get("tries", 6))):
            if sm is None or abs(sm) > aim:
                new = run(M + 8, N, r[1], float(r[0]["Delta"])); 
                if new is None: return 1
                sm = float(new[0]["Delta"]) - float(r[0]["Delta"]); M += 8; r = new
            if sn is None or abs(sn) > aim:
                new = run(M, N + dN, r[1], float(r[0]["Delta"]))
                if new is None: return 1
                sn = float(new[0]["Delta"]) - float(r[0]["Delta"]); N += dN; r = new
            if abs(sm) <= aim and abs(sn) <= aim: break
        row = dict(D=D, Delta=r[0]["Delta"], M=M, N=r[0]["N"], degrees=r[0]["degrees"], M_step=sm, N_step=sn, start_off=off, residual=r[0]["residual"], floor=r[0]["floor"], seconds_last=r[0]["seconds"], seconds_all=round(time.time() - t, 1), GB=r[0]["GB"], cone=r[0]["cone"], tail_M=r[0]["tail_M"], tail_N=r[0]["tail_N"], u0=u0, bend=bend, uend=ue, state=r[0]["state"], utc=r[0]["utc"], **{k: r[0][k] for k in RATIO})
        print("POINT", json.dumps(row), flush=True)
        with open(f"{out}_points.jsonl", "a") as f: f.write(json.dumps(row) + "\n")
        have.append((float(D), r[1], r[0]["scale"]))
        if sm is not None: M, N = (M - 8 if abs(sm) < 0.1 * aim else M), (N - dN if abs(sn) < 0.1 * aim else N)                             # --tries=0: no steps in M and N
    return 0


RATIO = "cone_tail", "weakest", "tail_ratio"
HEAD = ["solution", "D", "Delta", "error", "M", "N", "M_step", "N_step", "start_off", "uend", "u0", "shape", "cone_min", "cone_max", "seconds", "seconds_all", "GB", "machine", "utc", "residual", "floor", "returns", "back_off", "back_error", "map_step", "table_step", *RATIO, "missing"]


def lacks(k, r):
    """what a point still needs before it counts: a real step in M and one in the points, both under 1e-6, the residual after the last step, and from solution 8 up a solver that gives a
    known vector back within 1e-3 and a solve that returns from a start 1e-5 off.  Without both steps it has no error, whatever the other one says"""
    M, N = r.get("M_step"), r.get("N_step"); out = [n for n, v in (("M step", M), ("N step", N)) if v is None or not abs(v) < 1e-6]
    if not r.get("residual"): out.append("residual")
    if k > 7 and not (r.get("returns") or 1) < 1e-3: out.append("returns")
    if not abs(r.get("start_off") or 0) >= 1e-5 and not (abs(r.get("back_off") or 0) >= 1e-5 and abs(r["back_error"]) < 1e-9): out.append("start 1e-5 off")
    return out


def error(r):
    """the largest of three times the step in M that led to the row, the step in points and, where they were measured, the change with another map (gam times 1.01) and,
    for a row solved before the tables had 80 digits, that of one step with these tables"""
    return max(3 * abs(r["M_step"]), abs(r["N_step"]), abs(r.get("map_step") or 0), abs(r.get("table_step") or 0)) if None not in (r.get("M_step"), r.get("N_step")) else None


def last_digit(text): return 10.0 ** -len(text.split(".")[1])


def rows(out, files):
    """the table of the solved points: SOLUTION:MACHINE:FILE_points.jsonl..., the last solve of each D; error is that of `error`, at least the last digit the table keeps, and empty without both steps; missing says what a first solve lacks"""
    got = {}; g = lambda r, k, f="": "" if r.get(k) is None else f"{r[k]:{f}}"
    for f in files:
        k, m, f = f.split(":"); k = int(k)
        for r in map(json.loads, open(f)):
            e = error(r); c = r.get("cone") or ["", ""]
            if e is not None: e = max(e, last_digit(r["Delta"][:14]))
            got[k, float(r["D"])] = [k, r["D"], r["Delta"][:14], "" if e is None else f"{e:.1e}", r["M"], r["N"], g(r, "M_step", "+.1e"), g(r, "N_step", "+.1e"), g(r, "start_off", "+.1e"), g(r, "uend"), g(r, "u0"), g(r, "bend"), *c[:2], g(r, "seconds_last"), g(r, "seconds_all"), g(r, "GB"), m, g(r, "utc"), g(r, "residual", ".1e"), g(r, "floor", ".0e"), g(r, "returns", ".1e"), g(r, "back_off", "+.1e"), g(r, "back_error", "+.1e"), g(r, "map_step", "+.1e"), g(r, "table_step", "+.1e"), *(g(r, k, ".0e") for k in RATIO), " + ".join(lacks(k, r))]
    with open(out, "w") as h: h.write("\n".join(",".join(map(str, v)) for v in [HEAD] + [got[k] for k in sorted(got, key=lambda k: (k[0], -k[1]))]) + "\n")
    print(len(got), "points,", sum(not v[-1] for v in got.values()), "of them complete"); return 0


def rows_check(mutate):
    """solution 6 at D 12 as it was stored: the step in points alone, 1.5e-8, while the period was 3.0e-8 off.  Such a record gets no error and is named a first solve.
    Steps that round to zero (solution 8 at D 12.6) must not give an error of zero"""
    global error, last_digit; keep = last_digit; r = dict(D="12", Delta="4.8391788740539", M=65, N=160, M_step=None, N_step=-1.5e-8, start_off=1e-4, residual=1e-30, floor=1e-58); real = error
    if mutate == "one": error = lambda r: max(abs(r[k]) for k in ("M_step", "N_step") if r[k] is not None)
    if mutate == "zero": last_digit = lambda text: 0.0
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        with open(f"{d}/p.jsonl", "w") as h: h.writelines(json.dumps(v) + "\n" for v in (r, dict(r, D="13", M_step=1e-10), dict(r, D="11", M_step=0.0, N_step=0.0)))
        rows(f"{d}/t.csv", [f"6:planted:{d}/p.jsonl"]); full, lone, same = [dict(zip(HEAD, v.split(","))) for v in open(f"{d}/t.csv").read().split("\n")[1:4]]
    error = real; last_digit = keep; ok = same["error"] == "1.0e-12" and lone["error"] == "" and lone["missing"] == "M step" and full["error"] == "1.5e-08" and full["missing"] == ""
    print(f"{'ok  ' if ok else 'FAIL'} a point without its step in M: error '{lone['error']}', missing '{lone['missing']}'; the same with it: error '{full['error']}', missing '{full['missing']}'; steps of zero: error '{same['error']}'"); return ok


def against(table, files, mutate=None):
    """the last solve of each D, SOLUTION:RUN.jsonl..., against the best row of the table of all solutions, which has the series' value; exit 1 when one differs by more than its own steps and that row's error allow"""
    import csv
    main = {(int(r["solution"]), float(r["D"])): r for r in csv.DictReader(open(table)) if r["best"] == "1"}; last = {}; bad = 0
    for f in files:
        k, f = f.split(":")
        for r in map(json.loads, open(f)):
            if r.get("ok", True): last[int(k), float(r["D"])] = r
    for (k, D), r in sorted(last.items(), key=lambda v: (v[0][0], -v[0][1])):
        q = main.get((k, D)); e = error(r)
        if q is None or q["method"] != "series": print(f"{k} at D {r['D']}: {r['Delta']}  M {r['M']}  no series row"); continue
        d, room = float(r["Delta"]) - float(q["Delta"]) + 1e-6 * (mutate == "shift"), float(q["error"] or "nan") + (e or 0); out = not abs(d) <= room; bad += out
        print(f"{k} at D {r['D']}: {r['Delta']}  M {r['M']}  minus the series {d:+.1e}, its error {q['error'] or 'none'} at M {q['M']}{'' if e is None else f', ours {e:.1e}'}{'  OUTSIDE' if out else ''}")
    return bad > 0


def steps(out, files):
    """POINT records from single solves (OUT.jsonl of `solve`): the last solve of each D against one at another M with the same points, and one at the same M with other points"""
    got = {}
    for f in files:
        for r in map(json.loads, open(f)):
            if r["ok"]: got.setdefault(float(r["D"]), []).append(r)
    with open(out, "w") as h:
        for D, v in sorted(got.items(), reverse=True):
            r = v[-1]; at = lambda M, d: next((float(q["Delta"]) for q in reversed(v) if (q["M"], q["degrees"]) == (M, d)), None); near = lambda q: -abs(q["M"] - r["M"]); lay = r["degrees"]
            M = next((float(r["Delta"]) - at(q["M"], lay) if q["degrees"] == lay else at(r["M"], q["degrees"]) - float(q["Delta"]) for q in sorted((q for q in v if q["M"] != r["M"] and at(r["M"], q["degrees"])), key=lambda q: (q["degrees"] == lay, near(q)), reverse=True)), None)
            N = next((float(r["Delta"]) - float(q["Delta"]) for q in reversed(v) if q["M"] == r["M"] and q["degrees"] != lay), None); p = {k: r[k] for k in ("D", "Delta", "M", "N", "degrees", "GB", "cone", "tail_M", "tail_N", "u0", "bend", "uend", "state", "utc")}
            h.write(json.dumps(dict(p, M_step=M, N_step=N, start_off=None, residual=r.get("residual"), floor=r.get("floor"), **{k: r.get(k) for k in RATIO}, seconds_last=r["seconds"], seconds_all=round(sum(q["seconds"] for q in v), 1))) + "\n")
            print(f"D {r['D']}: {r['Delta']}  M {r['M']} {lay}  step in M {'none' if M is None else f'{M:+.1e}'}, in points {'none' if N is None else f'{N:+.1e}'}")
    return 0


if __name__ == "__main__":
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[2:] if v.startswith("--")); a = [v for v in sys.argv[2:] if not v.startswith("--")]
    if sys.argv[1] == "floor": sys.exit(0 if floor_check(kw.get("mutate")) else 1)
    if sys.argv[1] == "warn": sys.exit(0 if warn_check(kw.get("mutate")) else 1)
    if sys.argv[1] == "check": sys.exit(0 if check(a[0], kw.get("mutate"), kw.get("bend", "n1")) else 1)
    if sys.argv[1] == "rows": sys.exit(rows(a[0], a[1:]) if a else not rows_check(kw.get("mutate")))
    if sys.argv[1] == "against": sys.exit(against(a[0], a[1:], kw.get("mutate")))
    if sys.argv[1] == "steps": sys.exit(steps(a[0], a[1:]))
    if sys.argv[1] == "walk": sys.exit(walk(a[0], a[1].split(","), a[2].split(","), int(a[3]), int(a[4]), kw))
    first = a[0].split(","); sys.exit(solve(a[1], a[2:], first if len(first) > 1 else first[0], kw.get("out"), kw))
