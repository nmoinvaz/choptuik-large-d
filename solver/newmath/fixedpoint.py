"""fixedpoint.py: exact fixed-point arithmetic on two-index series (power j, harmonic mu), for front_slope_cert.py.

A series is a complex array f[j, mu + H] with 0 <= j <= JT and |mu| <= HT, stored as two arrays of Python integers (real and imaginary parts times 2^P).
Sums, rational multiples and products are exact except for one floor per entry (error below 2^-P a part). The error of every operation is returned as a float norm
bound in the norm of the weight r, ||f|| = sum |f_(j,mu)|, where the coefficients are those of the series in x = u / r. Products use Kronecker substitution with FLINT's fmpz_poly."""
import numpy as np
from flint import fmpz, fmpz_poly

P = 200
ONE = 1 << P
JT, HT = 150, 100
NJ, NM = JT + 1, 2 * HT + 1


def zeros():
    return np.zeros((NJ, NM), dtype=object) + 0, np.zeros((NJ, NM), dtype=object) + 0


def from_float(z, mu0=None):
    """a float64 complex array z[j, k] with the harmonic of column k equal to k - (z.shape[1] // 2), as a series; the entries beyond the box are returned as the norm dropped"""
    re, im = zeros()
    h = z.shape[1] // 2
    nj, nh = min(NJ, z.shape[0]), min(HT, h)
    sl = (slice(0, nj), slice(HT - nh, HT + nh + 1))
    src = (slice(0, nj), slice(h - nh, h + nh + 1))
    for part, out in ((z.real, re), (z.imag, im)):
        block = np.ldexp(np.ascontiguousarray(part[src]), P)
        out[sl] = np.array([int(v) for v in block.ravel()], dtype=object).reshape(block.shape)
    dropped = float(np.abs(z).sum() - np.abs(z[src]).sum()) * (1 + 1e-12) + 1e-300
    return (re, im), dropped


def to_float(s):
    re, im = s
    f = lambda a: np.array([float(v) for v in a.ravel()]).reshape(a.shape) * 2.0 ** -P
    return f(re) + 1j * f(im)


def norm(s, scale=1.0):
    """an upper bound of sum |f_(j,mu)| (times scale)"""
    z = to_float(s)
    return float(np.abs(z).sum()) * (1 + 1e-12) * scale + 1e-30


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def neg(a):
    return -a[0], -a[1]


def rat(a, num, den):
    """a * num / den, floor per entry (num, den Python integers or arrays of them)"""
    return (a[0] * num) // den, (a[1] * num) // den


def cmul_const(a, cr, ci, den):
    """a * (cr + i ci) / den with cr, ci, den arrays (or integers) broadcast over the entries"""
    return (a[0] * cr - a[1] * ci) // den, (a[0] * ci + a[1] * cr) // den


def _poly(x, S):
    flat = np.zeros((NJ, S), dtype=object) + 0
    flat[:, :NM] = x
    return fmpz_poly([fmpz(int(v)) for v in flat.ravel()])


def _unpoly(p, S, rows):
    c = [int(v) for v in p.coeffs()]
    c += [0] * (rows * S - len(c))
    return np.array(c[:rows * S], dtype=object).reshape(rows, S)


def mul(a, b):
    """the product of two series, truncated to the box; returns (series, norm of what was dropped, 2^-P slack in norm)"""
    S = 2 * NM
    ar, ai, br, bi = _poly(a[0], S), _poly(a[1], S), _poly(b[0], S), _poly(b[1], S)
    x, y, w = ar * br, ai * bi, (ar + ai) * (br + bi)
    rows = 2 * NJ
    re = _unpoly(x - y, S, rows)
    im = _unpoly(w - x - y, S, rows)
    re, im = re // ONE, im // ONE
    keep_j = slice(0, NJ)
    keep_m = slice(HT, HT + NM)
    out = (re[keep_j, keep_m].copy(), im[keep_j, keep_m].copy())
    rd, idd = re.copy(), im.copy()
    rd[keep_j, keep_m] = 0
    idd[keep_j, keep_m] = 0
    dropped = float(np.abs(to_float((rd, idd))).sum()) * (1 + 1e-12) + 1e-30
    return out, dropped, NJ * NM * 2.0 ** (1 - P)
