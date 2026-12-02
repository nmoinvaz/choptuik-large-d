"""Double-double arrays for the #1107 solver: (hi, lo) pairs of numpy arrays of any shape, on multidouble's elementwise
kernels (which take 1-D arrays; every call here flattens and restores the shape).

A value is a tuple (h, l). Scalars are 0-d pairs and broadcast. Sums of many terms use a pairwise tree of dd_add.
"""
import mpmath as mp
import multidouble as md
import numpy as np


def dd(x):
    """f64 array or scalar -> dd pair"""
    x = np.asarray(x, float)
    return (x, np.zeros(x.shape))


def from_mp(v):
    """mpmath number or nested list -> dd pair"""
    a = np.vectorize(lambda t: float(t), otypes=[float])
    with mp.workdps(50):
        arr = np.array(v, dtype=object)
        h = a(arr)
        l_ = np.vectorize(lambda t, hh: float(mp.mpf(t) - mp.mpf(hh)), otypes=[float])(arr, h)
    return (np.asarray(h, float), np.asarray(l_, float))


def to_mp(a):
    h, l_ = a
    return [mp.mpf(float(x)) + mp.mpf(float(y)) for x, y in zip(np.ravel(h), np.ravel(l_))]


def val(a):
    return a[0] + a[1]


def _bc(a, b):
    """broadcast two dd pairs to a common shape, as contiguous 1-D arrays"""
    ah, al, bh, bl = a[0], a[1], b[0], b[1]
    sh = ah.shape
    if sh == bh.shape and sh == al.shape and sh == bl.shape:
        return ah.ravel(), al.ravel(), bh.ravel(), bl.ravel(), sh
    if bh.ndim == 0 and bl.ndim == 0 and sh == al.shape:
        n = ah.size
        return ah.ravel(), al.ravel(), np.full(n, float(bh)), np.full(n, float(bl)), sh
    if ah.ndim == 0 and al.ndim == 0 and bh.shape == bl.shape:
        n = bh.size
        return np.full(n, float(ah)), np.full(n, float(al)), bh.ravel(), bl.ravel(), bh.shape
    sh = np.broadcast_shapes(ah.shape, al.shape, bh.shape, bl.shape)
    f = lambda x: np.broadcast_to(x, sh).ravel()  # noqa: E731
    return f(ah), f(al), f(bh), f(bl), sh


def _op(fn, a, b):
    ah, al, bh, bl, sh = _bc(a, b)
    h, l_ = fn(ah, al, bh, bl)
    return (h.reshape(sh), l_.reshape(sh))


def add(a, b):
    return _op(md.dd_add, a, b)


def sub(a, b):
    return _op(md.dd_add, a, neg(b))


def mul(a, b):
    return _op(md.mul, a, b)


def div(a, b):
    return _op(md.div, a, b)


def neg(a):
    return (-a[0], -a[1])


def scale(a, s):
    """a times an exact f64 scalar or array s (small integers, powers of two)"""
    return mul(a, dd(s))


def tsum(a, axis=0):
    """sum over an axis by a pairwise tree of dd_add"""
    h, l_ = a
    h = np.moveaxis(h, axis, 0)
    l_ = np.moveaxis(l_, axis, 0)
    if h.shape[0] == 0:
        return (np.zeros(h.shape[1:]), np.zeros(h.shape[1:]))
    while h.shape[0] > 1:
        m = h.shape[0] // 2
        sh, sl = add((h[:m], l_[:m]), (h[m:2 * m], l_[m:2 * m]))
        if h.shape[0] % 2:
            sh = np.concatenate([sh, h[2 * m:]])
            sl = np.concatenate([sl, l_[2 * m:]])
        h, l_ = sh, sl
    return (h[0], l_[0])


def take(a, idx):
    return (a[0][idx], a[1][idx])


def put(a, idx, v):
    a[0][idx] = v[0]
    a[1][idx] = v[1]


def zeros(shape):
    return (np.zeros(shape), np.zeros(shape))


def conv(X, Y, k, lo, hi, step=1):
    """sum_(i = lo, lo+step, ..., <= hi) X[i] Y[k - i] for series stored as (orders, N) dd arrays"""
    idx = np.arange(lo, hi + 1, step)
    if len(idx) == 0:
        return zeros(X[0].shape[1:])
    return tsum(mul(take(X, idx), take(Y, k - idx)))


def matvec(A, v):
    h, l_ = md.dd_matvec(A[0], A[1], np.ascontiguousarray(v[0], float), np.ascontiguousarray(v[1], float))
    return (np.asarray(h), np.asarray(l_))


def solve(A, b):
    h, l_ = md.dd_solve(np.ascontiguousarray(A[0], float), np.ascontiguousarray(A[1], float),
                        np.ascontiguousarray(b[0], float), np.ascontiguousarray(b[1], float))
    return (np.asarray(h), np.asarray(l_))


def horner(S, t):
    """sum_k S[k] t^k for a dd series S (orders, N) at a dd scalar t"""
    K = S[0].shape[0]
    acc = take(S, K - 1)
    for k in range(K - 2, -1, -1):
        acc = add(mul(acc, t), take(S, k))
    return acc


def diag(v):
    N = v[0].shape[0]
    h = np.zeros((N, N))
    l_ = np.zeros((N, N))
    h[np.arange(N), np.arange(N)] = v[0]
    l_[np.arange(N), np.arange(N)] = v[1]
    return (h, l_)
