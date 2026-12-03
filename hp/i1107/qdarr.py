"""Quad-double arrays for the #1107 mixed solver (negn_qd.py): tuples (a0, a1, a2, a3) of numpy arrays of one shape,
the value a0 + a1 + a2 + a3 with the parts in decreasing size, with the operations of ddarr.py under the same names.

The arithmetic is the quad-double of Y. Hida, X. S. Li and D. H. Bailey, Algorithms for quad-double precision floating
point arithmetic, Proc. 15th IEEE Symposium on Computer Arithmetic (2001) 155, doi:10.1109/ARITH.2001.930115: error-free
two_sum (Knuth) and two_prod (Dekker's split), their sloppy product, and a long division with five quotient digits. The
renormalization is a sweep of two_sum, repeated where a cancellation left the parts out of order, so that it runs
elementwise on arrays. Relative error about 1e-62 for products and quotients, and 1e-62 of the larger operand for sums
(`negn_qd.py arith` checks it against mpmath at 90 digits).
"""
import mpmath as mp
import numpy as np

_SPLIT = 134217729.0  # 2^27 + 1
TRUNC = False  # control (negn_qd.py arith --mutate trunc): every result rounded to double-double


def _ts(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def _tp(a, b):
    p = a * b
    t = _SPLIT * a
    ah = t - (t - a)
    al = a - ah
    t = _SPLIT * b
    bh = t - (t - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def _sweep(c0, c1, c2, c3, c4):
    s, e3 = _ts(c3, c4)
    s, e2 = _ts(c2, s)
    s, e1 = _ts(c1, s)
    s0, e0 = _ts(c0, s)
    t, f2 = _ts(e2, e3)
    t, f1 = _ts(e1, t)
    s1, f0 = _ts(e0, t)
    u, g1 = _ts(f1, f2)
    s2, g0 = _ts(f0, u)
    return s0, s1, s2, g0 + g1


def _renorm(c0, c1, c2, c3, c4, passes=2):
    r = _sweep(c0, c1, c2, c3, c4)
    if passes > 1:  # a second sweep only where a cancellation left the parts out of order (rare)
        s0, s1, s2, s3 = (np.abs(x) for x in r)
        if np.any((s1 > 2.0 ** -50 * s0) | (s2 > 2.0 ** -50 * s1) | (s3 > 2.0 ** -50 * s2)):
            r = _sweep(*r, 0.0 * r[0])
    if TRUNC:
        h, l_ = _ts(r[0], r[1] + (r[2] + r[3]))
        z = 0.0 * h
        return h, l_, z, z
    return r


def _three_sum(a, b, c):
    t1, t2 = _ts(a, b)
    a, t3 = _ts(c, t1)
    b, c = _ts(t2, t3)
    return a, b, c


def qd(x):
    """f64 array or scalar -> qd tuple"""
    x = np.asarray(x, float)
    z = np.zeros(x.shape)
    return (x, z, z.copy(), z.copy())


dd = qd  # the name ddarr's callers use for an exact f64 value


def from_dd(a):
    """a dd pair -> qd tuple (exact)"""
    h = np.asarray(a[0], float)
    z = np.zeros(h.shape)
    return (h, np.asarray(a[1], float) + z, z, z.copy())


def to_dd(a):
    """qd -> the nearest dd pair (to about 1 ulp of double-double)"""
    h, l_ = _ts(a[0], a[1] + (a[2] + a[3]))
    return (h, l_)


def from_mp(v):
    """mpmath number or nested list -> qd tuple (90-digit conversion)"""
    with mp.workdps(90):
        arr = np.array(v, dtype=object)
        parts = []
        r = np.vectorize(lambda t: mp.mpf(t), otypes=[object])(arr)
        for _ in range(4):
            p = np.vectorize(lambda t: float(t), otypes=[float])(r)
            parts.append(np.asarray(p, float))
            r = np.vectorize(lambda t, q: t - mp.mpf(float(q)), otypes=[object])(r, p)
    return tuple(parts)


def to_mp(a):
    with mp.workdps(90):
        return [sum(mp.mpf(float(x)) for x in t) for t in zip(*(np.ravel(p) for p in a))]


def val(a):
    return a[0] + a[1]


def add(a, b):
    s0, t0 = _ts(a[0], b[0])
    s1, t1 = _ts(a[1], b[1])
    s2, t2 = _ts(a[2], b[2])
    s3, t3 = _ts(a[3], b[3])
    c1, r1 = _ts(s1, t0)
    c2, r2 = _ts(s2, t1)
    c2, r3 = _ts(c2, r1)
    c3 = s3 + (t2 + (r2 + r3))
    return _renorm(s0, c1, c2, c3, t3)


def neg(a):
    return tuple(-x for x in a)


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    p0, q0 = _tp(a[0], b[0])
    p1, q1 = _tp(a[0], b[1])
    p2, q2 = _tp(a[1], b[0])
    p3, q3 = _tp(a[0], b[2])
    p4, q4 = _tp(a[1], b[1])
    p5, q5 = _tp(a[2], b[0])
    p1, p2, q0 = _three_sum(p1, p2, q0)
    p2, q1, q2 = _three_sum(p2, q1, q2)
    p3, p4, p5 = _three_sum(p3, p4, p5)
    s0, t0 = _ts(p2, p3)
    s1, t1 = _ts(q1, p4)
    s2 = q2 + p5
    s1, t0 = _ts(s1, t0)
    s2 = s2 + (t0 + t1)
    s1 = s1 + (a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0] + q0 + q3 + q4 + q5)
    return _renorm(p0, p1, s0, s1, s2, passes=1)


def div(a, b):
    q = []
    r = a
    for i in range(5):
        qi = r[0] / b[0]
        q.append(qi)
        if i < 4:
            r = sub(r, mul(b, qd(qi)))
    return _renorm(*q)


def scale(a, s):
    """a times an exact f64 scalar or array s"""
    return mul(a, qd(s))


def tsum(a, axis=0):
    """sum over an axis by a pairwise tree of add"""
    a = tuple(np.moveaxis(p, axis, 0) for p in a)
    if a[0].shape[0] == 0:
        return qd(np.zeros(a[0].shape[1:]))
    while a[0].shape[0] > 1:
        m = a[0].shape[0] // 2
        s = add(tuple(p[:m] for p in a), tuple(p[m:2 * m] for p in a))
        if a[0].shape[0] % 2:
            s = tuple(np.concatenate([x, p[2 * m:]]) for x, p in zip(s, a))
        a = s
    return tuple(p[0] for p in a)


def take(a, idx):
    return tuple(p[idx] for p in a)


def put(a, idx, v):
    for p, x in zip(a, v):
        p[idx] = x


def zeros(shape):
    return tuple(np.zeros(shape) for _ in range(4))


def conv(X, Y, k, lo, hi, step=1):
    """sum_(i = lo, lo+step, ..., <= hi) X[i] Y[k - i] for series stored as (orders, N) qd arrays"""
    idx = np.arange(lo, hi + 1, step)
    if len(idx) == 0:
        return zeros(X[0].shape[1:])
    return tsum(mul(take(X, idx), take(Y, k - idx)))


def matvec(A, v):
    """A (n, m) times v (m,) or (m, k)"""
    if v[0].ndim == 1:
        return tsum(mul(A, tuple(p[None, :] for p in v)), axis=1)
    return tsum(mul(tuple(p[:, :, None] for p in A), tuple(p[None, :, :] for p in v)), axis=1)


def solve(A, b):
    """A x = b by Gaussian elimination with partial pivoting; b (n,) or (n, k)"""
    A = [p.copy() for p in A]
    vec = np.asarray(b[0]).ndim == 1
    b = [np.array(p, float)[:, None].copy() if vec else np.array(p, float).copy() for p in b]
    N = A[0].shape[0]
    for k in range(N):
        piv = k + int(np.argmax(np.abs(A[0][k:, k])))
        if piv != k:
            for p in A + b:
                p[[k, piv]] = p[[piv, k]]
        if k == N - 1:
            break
        Ak = tuple(p[k] for p in A)
        lk = div(tuple(p[k + 1:, k] for p in A), tuple(np.full(N - k - 1, p[k, k]) for p in A))
        upd = mul(tuple(p[:, None] for p in lk), tuple(p[None, k:] for p in Ak))
        new = sub(tuple(p[k + 1:, k:] for p in A), upd)
        for p, x in zip(A, new):
            p[k + 1:, k:] = x
        bk = tuple(p[k] for p in b)
        new = sub(tuple(p[k + 1:] for p in b), mul(tuple(p[:, None] for p in lk), tuple(p[None, :] for p in bk)))
        for p, x in zip(b, new):
            p[k + 1:] = x
    x = zeros(b[0].shape)
    for k in range(N - 1, -1, -1):
        s = tuple(p[k] for p in b)
        if k < N - 1:
            s = sub(s, tsum(mul(tuple(p[k, k + 1:, None] for p in A), tuple(p[k + 1:] for p in x))))
        put(x, k, div(s, tuple(np.full(s[0].shape, p[k, k]) for p in A)))
    return tuple(p[:, 0] for p in x) if vec else x


def inv(A):
    return solve(A, qd(np.eye(A[0].shape[0])))


def horner(S, t):
    """sum_k S[k] t^k for a qd series S (orders, N) at t (an f64 or a qd scalar)"""
    t = qd(t) if not isinstance(t, tuple) else t
    K = S[0].shape[0]
    acc = take(S, K - 1)
    for k in range(K - 2, -1, -1):
        acc = add(mul(acc, t), take(S, k))
    return acc


def diag(v):
    N = v[0].shape[0]
    out = zeros((N, N))
    for p, x in zip(out, v):
        p[np.arange(N), np.arange(N)] = x
    return out
