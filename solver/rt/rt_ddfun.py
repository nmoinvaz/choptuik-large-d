"""exp, log, sqrt, sin, cos and tan of rt_dd.DD arrays, in double-double."""
from fractions import Fraction

import mpmath
import numpy as np

from rt_dd import DD


def _split(x, parts=2):
    """The doubles of an mpmath number, largest first."""
    out = []
    for _ in range(parts):
        out.append(float(x))
        x = x - out[-1]
    return out


with mpmath.workdps(60):
    PI = DD(*_split(+mpmath.pi))
    HALF_PI = _split(mpmath.pi / 2, 3)
    LN2 = _split(mpmath.ln(2), 3)
    _INV = [DD(*_split(mpmath.mpf(1) / mpmath.factorial(n))) for n in range(31)]


def _reduce(x, c):
    """x - q c with q the nearest integer, c in three parts."""
    q = np.rint(x.h / c[0])
    for p in c:
        x = x - DD(q) * p
    return q, x


def _horner(x, coeffs):
    out = coeffs[-1] * x
    for c in coeffs[-2:0:-1]:
        out = (out + c) * x
    return out + coeffs[0]


def _where(cond, a, b):
    return DD(np.where(cond, a.h, b.h), np.where(cond, a.l, b.l))


def sincos(x):
    q, r = _reduce(x, HALF_PI)
    r2 = r * r
    s = r * _horner(r2, [(-1) ** n * _INV[2 * n + 1] for n in range(14)])
    c = _horner(r2, [(-1) ** n * _INV[2 * n] for n in range(15)])
    q = q.astype(np.int64) % 4
    swap = q % 2 == 1
    sn, cs = _where(swap, c, s), _where(swap, s, c)
    return _where(q >= 2, -sn, sn), _where((q == 1) | (q == 2), -cs, cs)


def sin(x):
    return sincos(x)[0]


def cos(x):
    return sincos(x)[1]


def tan(x):
    s, c = sincos(x)
    return s / c


def exp(x):
    q, r = _reduce(x, LN2)
    r = r.scale2(1.0 / 16)
    p = r * _horner(r, _INV[1:16])                   # e^r - 1
    for _ in range(4):
        p = p * (p + 2.0)
    y = p + 1.0
    q = q.astype(np.int64)
    return DD(np.ldexp(y.h, q), np.ldexp(y.l, q))


def log(x):
    y = DD(np.log(x.h))
    return y + (x * exp(-y) - 1.0)


def sqrt(x):
    y = np.sqrt(x.h)
    d = x - DD(y) * DD(y)
    return DD(y) + d / np.where(y == 0, 1.0, 2 * y)
