#!/usr/bin/env python3
"""detla: deterministic replacements for the platform-dependent numerical calls of the certificates (#1159, step 2).

The certificates take float64 choices from LAPACK, BLAS and libm (a QR basis, an inverse, a Perron vector, a pivot order,
an angle) and call python-flint's `sin`, `cos` and `exp` on balls. Their enclosures are rigorous for any choice, but the
numbers differ between platforms: LAPACK and BLAS by library, and FLINT's `sin`, `cos` and complex `exp` of a ball of radius
1e-5 or more between arm64 and x86-64 (audit_1159.sh and flint_probe.py; python-flint 0.9.0, FLINT 3.6.0). What agrees on
every platform tested (Linux and Windows x86-64, macOS arm64) is FLINT's `sin`, `cos`, `exp`, `atan`, `log` of an *exact*
argument (800 blocks of 500 arguments at 128 to 1024 bits) and its integer-based `+ - * /`, `sqrt`, `union`. Everything here is
built from those, in fixed precision, so the results are the same bits on every platform that runs the same FLINT.

Provided (only what the certified paths call; see the step-2 criteria on the issue for the sites):
    sin(x), cos(x), sincos(x), exp(x)    arb ball -> arb ball
    cexp(z)                              acb ball -> acb ball
    log(x), pow_pos(x, y)                a positive arb ball; x ** y for a positive ball x and a ball exponent y
    rgamma(a), gamma(a)                  acb ball a with Re > 1/4 at its midpoint
    hypgeom_u(a, c, z)                   Tricomi U: acb ball a, exact real c, positive real ball z
    qr_mid, norms_mid, argsort_stable    float64 arrays
    perron_mid                           the Perron pair of a positive matrix
    acos_mid, cos_mid, log_mid           float -> float
    inv_mid, solve_mid, matmul_mid       float64 or complex128 arrays

Rounding rules. The array helpers convert each float64 or complex128 entry to a ball exactly, compute in `WORKPREC` = 212 bits,
and return the midpoint of each result rounded to the nearest float64 (`float()`, ties to even). `matmul_mid` is exactly
that: each entry is the correctly rounded value of the exact dot product (the 106-bit products and their sums are exact at 212
bits for up to 2**50 terms). `norms_mid` is the nearest float64 to the exact 2-norm up to the 212-bit square root.

Ball functions. Let x = [m +- r], `m` its exact midpoint and `rho` an exact upper bound of r (python-flint's `rad()` of a ball
is exact), and write x = m + delta with |delta| <= rho. Only exact-argument evaluations enter, at the caller's precision.
  sin(m + delta) = sin m cos delta + cos m sin delta,  cos(m + delta) = cos m cos delta - sin m sin delta.
  For rho <= pi/2: cos is even and decreasing on [0, pi], so cos delta lies in [cos rho, 1]; sin is odd and increasing on
  [-pi/2, pi/2], so sin delta lies in [-sin rho, sin rho]. (We use rho < 1.5 < pi/2; above that, [-1, 1] for both results.)
  The two enclosures multiply by the exact numbers sin m, cos m: the result is a valid ball. As a derivative statement: on
  the ball sup|sin'| = sup|cos| <= |cos m| cos rho + |sin m| sin rho <= 1, and the enclosure width is 2 |cos m| sin rho +
  |sin m| (1 - cos rho), which is within O(rho**2) of the width 2 rho sup|f'| of the mean-value enclosure. The box [cos rho, 1] x
  [-sin rho, sin rho] contains the arc of the unit circle that (cos delta, sin delta) traces, so the product treats the two as
  independent: that costs |sin m| (1 - cos rho) <= rho**2/2 in sin and the same in cos. Worst case against arb's own radius:
  cos near its maximum, m = rho/2, where the box gives rho**2/2 + 2 m rho against the true (m + rho)**2/2, a ratio of 4/3.
  exp(m + delta) = exp m exp delta and exp is increasing, so exp delta lies in [exp(-rho), exp rho]; sup exp' = exp(m + rho).
  Complex: exp(a + i b) = exp(a) (cos b + i sin b) on the rectangle a in A, b in B. a and b vary independently, so the real
  part exp(a) cos b and the imaginary part exp(a) sin b are the products of the independent ranges: the enclosure by `exp`
  of A and `sincos` of B is the interval product, exact for the rectangle up to the O(rho**2) of sincos; |exp'(z)| = exp(a).

  log: x = m (1 + u) with |u| <= q = rho / m < 1/2, log x = log m + log(1 + u), and |log(1 + u)| <= q / (1 - q) (log(1 - q) >=
  -q / (1 - q), log(1 + q) <= q), so the enclosure is log m + [-q / (1 - q), q / (1 - q)] with q rounded up. For a positive
  ball x, x ** y = exp(y log x): `pow_pos` is `exp` (real y) or `cexp` (complex y) of the product of the balls y and log x.

  rgamma, gamma, hypgeom_u: FLINT's value at the exact midpoint m of the parameter (the platforms agree on every exact argument
  tested, flint_probe.py) plus a box that bounds the change over the parameter ball. f is entire in the parameter, so with
  |f| <= M on the disc |a' - m| <= R = 1/4, g(w) = (f(m + w) - f(m)) / w is analytic with |g| <= 2 M / R on |w| = R, hence on
  |w| <= R, and |f(m + delta) - f(m)| <= rho 2 M / R for |delta| <= rho <= R. The M of 1 / Gamma comes from the product of DLMF
  5.8.3 and 1 / Gamma(x) <= 1 / 0.885; the M of U(a, c, z) from the integral of DLMF 13.4.4 (the derivations are in
  `_bounds_U` and `rgamma`). The z ball of U adds eps sup |dU/dz|. Both M have the factor S = sqrt((1 + yb^2 / al^2) cosh(pi yb)),
  which is about e^(pi yb / 2) |a| / al: the box is 10^2 to 4 10^2 times the true change at Im a = -1.4849 (D8).

Self-test (`python3 detla.py --selftest`, exit 0 if every check passes and every mutation fails; `--record` rewrites
`data/detla_vectors.json`, the hex bits of every helper on fixed inputs, which the self-test compares on each platform).
"""
import ast
import json
import os
import random
import sys
from fractions import Fraction

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

__all__ = ["sin", "cos", "sincos", "exp", "cexp", "log", "pow_pos", "rgamma", "gamma", "hypgeom_u", "qr_mid", "norms_mid",
           "argsort_stable", "perron_mid", "acos_mid", "cos_mid", "log_mid", "inv_mid", "solve_mid", "matmul_mid", "pow_mid"]

WORKPREC = 212
HERE = os.path.dirname(os.path.abspath(__file__))
VECTORS = os.path.join(HERE, "data", "detla_vectors.json")
PERRON_GAP = os.path.join(HERE, "data", "detla_perron_gap.json")        # the planted matrix of perron_mid (a small eigenvalue gap)


def _perron_gap_matrix():
    return np.array([[float.fromhex(x) for x in row] for row in json.load(open(PERRON_GAP))["a"]])
_MUT = None                    # a mutation switch for the self-test controls (never set outside it)


class NumericalDependence(ValueError):
    """a column of a matrix vanishes (norm below 1e-150) after the projections on the earlier ones; a column that is dependent
    only up to rounding leaves a residual of 1e-16 or 1e-64 and passes, as in LAPACK. A ValueError: Lohner.step turns it into
    a rejected step, which it counts by cause"""


class _Prec:
    """run a block at WORKPREC and restore the caller's precision"""
    def __enter__(self):
        self.p = ctx.prec
        ctx.prec = WORKPREC

    def __exit__(self, *a):
        ctx.prec = self.p


# ---------------------------------------------------------------------------------------------------------------------
# balls

def _mid_rho(x):
    return arb(x.mid()), arb(x.rad())


def sincos(x):
    """(sin x, cos x) of an arb ball x, from exact-argument evaluations only (module docstring)"""
    m, rho = _mid_rho(x)
    s0, c0 = m.sin(), m.cos()
    if rho == 0:
        return s0, c0
    if not rho < arb("1.5"):
        return arb(0, 1), arb(0, 1)
    cr, sr = rho.cos(), rho.sin()
    lo = (sr if _MUT == "wrong_cos" else cr)                 # the lower end of cos delta
    cosd = lo.union(arb(1))
    sind = arb(0) if _MUT == "no_sin" else arb(0, sr.upper())
    return s0 * cosd + c0 * sind, c0 * cosd - s0 * sind


def sin(x):
    return sincos(x)[0]


def cos(x):
    return sincos(x)[1]


def exp(x):
    """exp x of an arb ball, from exact-argument evaluations only"""
    m, rho = _mid_rho(x)
    e0 = m.exp()
    if rho == 0:
        return e0
    return e0 * (-rho).exp().union(rho.exp())


def cexp(z):
    """exp z of an acb ball z = a + i b: exp(a) (cos b + i sin b)"""
    s, c = sincos(z.imag)
    e = exp(z.real)
    return acb(e * c, e * s)


def log(x):
    """log x of a positive arb ball x = m + delta, |delta| <= rho: log m + [-q/(1 - q), q/(1 - q)] with q = rho / m < 1/2, since
    |log(1 + u)| <= q / (1 - q) for |u| <= q (log(1 - q) >= -q / (1 - q) and log(1 + q) <= q)"""
    m, rho = _mid_rho(x)
    if not m > 0:
        raise ValueError("detla.log: a ball that does not lie in x > 0")
    l0 = m.log()
    if rho == 0:
        return l0
    q = (rho / m).upper()
    if not q < arb("0.5"):
        raise ValueError("detla.log: the ball is wider than half its midpoint")
    t = arb(0) if _MUT == "no_log" else (q / (1 - q)).upper()
    return l0 + arb(0, t)


def pow_pos(x, y):
    """x ** y = exp(y log x) for a positive ball x (arb, or acb with an exact zero imaginary part) and a ball exponent y (arb, acb,
    int or float): an arb for a real y, an acb for a complex one. Only exact-argument log, sin, cos and exp are called."""
    if isinstance(x, acb):
        if x.imag != 0 or x.imag.rad() != 0:
            raise ValueError("detla.pow_pos: the base must be a real ball")
        x = x.real
    if not isinstance(x, arb):
        x = arb(x)
    L = log(x)
    if isinstance(y, acb):
        return cexp(acb(y.real * L, y.imag * L))
    return exp((y if isinstance(y, arb) else arb(y)) * L)


# ---------------------------------------------------------------------------------------------------------------------
# 1 / Gamma, Gamma and U of a ball parameter: the value at the midpoint and a first-order Cauchy bound

_R = arb(1) / 4                # radius of the disc about the midpoint on which the bound is taken (exact)
_GMIN = arb(885) / 1000        # Gamma(x) >= 0.885 for x > 0 (the minimum is 0.8856031944 at x = 1.4616, DLMF 5.4)


def _exact_real(v, what):
    """an arb with radius 0 from an exact real (arb, int, float, or acb with an exact zero imaginary part)"""
    if isinstance(v, acb):
        if v.imag != 0 or v.imag.rad() != 0:
            raise ValueError(f"detla: {what} must be real")
        v = v.real
    v = v if isinstance(v, arb) else arb(v)
    if v.rad() != 0:
        raise ValueError(f"detla: {what} must be an exact number")
    return v


def _consts(a):
    """for an acb ball a: its exact midpoint m, an upper bound rho of the distance of its points from m, and for the disc
    |a' - m| <= R the bounds al <= Re a' <= ah (al > 0) and S >= Gamma(x) / |Gamma(a')|, x = Re a' (DLMF 5.8.3)"""
    m = acb(a.real.mid(), a.imag.mid())
    rho = (a.real.rad() ** 2 + a.imag.rad() ** 2).sqrt().upper()
    if not rho <= _R:
        raise ValueError("detla: the parameter ball is wider than 1/4")
    al = (m.real - _R).lower()
    if not al > 0:
        raise ValueError("detla: the real part of the parameter ball's midpoint is not above 1/4")
    ah = (m.real + _R).upper()
    yb = (abs(m.imag) + _R).upper()
    e = exp(arb.pi() * yb)
    ch = arb(1) if _MUT == "no_cosh" else ((e + 1 / e) / 2).upper()
    S = ((1 + (yb / al) ** 2) * ch).sqrt().upper()
    if _MUT == "m1e4":
        S = S / 10000
    return m, rho, al, ah, S


def _cauchy(rho, M):
    """an upper bound of |f(m + delta) - f(m)| for |delta| <= rho <= R, f analytic with |f| <= M on |a' - m| <= R: g(w) =
    (f(m + w) - f(m)) / w is analytic there and |g| <= 2 M / R on |w| = R, hence on |w| <= R (maximum principle)"""
    if _MUT == "no_delta":
        return arb(0)
    return (rho * (2 * M / _R)).upper()


def _box(t):
    return acb(arb(0, t), arb(0, t))


def _bounds_rgamma(a):
    m, rho, al, ah, S = _consts(a)
    return m, rho, (S / _GMIN).upper()


def rgamma(a):
    """1 / Gamma(a) of an acb ball a (Re m > 1/4 at the midpoint m, radius <= 1/4): rgamma(m) at the exact midpoint m plus the box of radius
    rho 2 M / R, M = S / 0.885 >= |rgamma| on |a' - m| <= R. 1 / Gamma(x + i y) = (1 / Gamma(x)) prod (1 + y^2 / (x + k)^2)^(1/2)
    (DLMF 5.8.3), the product is at most (1 + y^2 / x^2) sinh(pi y) / (pi y) <= (1 + y^2 / x^2) cosh(pi y), and 1 / Gamma(x) <=
    1 / 0.885, so |rgamma| <= sqrt((1 + yb^2 / al^2) cosh(pi yb)) / 0.885 with the disc's al = Re m - R, yb = |Im m| + R."""
    m, rho, M = _bounds_rgamma(a)
    r0 = m.rgamma()
    return r0 if rho == 0 else r0 + _box(_cauchy(rho, M))


def gamma(a):
    """Gamma(a) of an acb ball a: FLINT's gamma at an exact a, else 1 / rgamma(a) (ValueError if that ball contains 0)"""
    a = a if isinstance(a, acb) else acb(a)
    if a.real.rad() == 0 and a.imag.rad() == 0:
        return a.gamma()
    r = rgamma(a)
    if r.contains(acb(0)):
        raise ValueError("detla.gamma: the ball of 1 / Gamma contains 0")
    return 1 / r


def _bounds_U(a, c, z):
    """m, rho of the parameter a, the exact c, the exact midpoint zm and radius eps of the real ball z > 0, and the bounds M >=
    |U(a', c, zm)| on |a' - m| <= R and Mz >= |dU/dz (a', c, z')| for z' in z, from the integral representation DLMF 13.4.4
    (Re a' = x > 0, z' > 0): |U| <= (1 / |Gamma(a')|) int e^(-z t) t^(x-1) (1 + t)^(c-x-1) dt, and (1 + t)^(c-x-1) <= e^(k t) with
    k = max(0, c - 1 - al), so |U| <= (Gamma(x) / |Gamma(a')|) (z - k)^(-x) <= S zk^(-x), zk = (lower end of z) - k > 0, x in
    [al, ah]; dU/dz = -(1 / Gamma(a')) int t e^(-z t) t^(a'-1) (1 + t)^(c-a'-1) dt, whose modulus is at most
    (Gamma(x + 1) / |Gamma(a')|) zk^(-x-1) = x (Gamma(x) / |Gamma(a')|) zk^(-x-1) <= ah S zk^(-x-1)"""
    c = _exact_real(c, "c")
    if isinstance(z, acb) and (z.imag != 0 or z.imag.rad() != 0):
        raise ValueError("detla.hypgeom_u: z must be a real ball")
    zr = z.real if isinstance(z, acb) else (z if isinstance(z, arb) else arb(z))
    m, rho, al, ah, S = _consts(a)
    k = (c - 1 - al).upper()
    k = k if k > 0 else arb(0)
    zk = (zr.lower() - k).lower()
    if not zk > 0:
        raise ValueError("detla.hypgeom_u: z is not above max(0, c - 1 - Re a + 1/4)")

    def up(x):
        return (S * x).upper()
    p0, p1 = pow_pos(zk, -al).upper(), pow_pos(zk, -ah).upper()
    q0, q1 = pow_pos(zk, -al - 1).upper(), pow_pos(zk, -ah - 1).upper()
    M = up(p0 if p0 > p1 else p1)
    Mz = (ah * up(q0 if q0 > q1 else q1)).upper()
    return m, rho, c, zr.mid(), zr.rad(), M, Mz


def hypgeom_u(a, c, z):
    """U(a, c, z) of an acb ball a (Re m > 1/4 at the midpoint m, radius <= 1/4), an exact real c and a positive real ball z = [zm +- eps] (arb or
    acb with an exact zero imaginary part) with zk > 0: FLINT's U at the exact midpoints plus the boxes of radius rho 2 M / R
    (the parameter) and eps Mz (the argument), U(a, c, z) - U(a, c, zm) being bounded by eps sup |dU/dz| on the segment"""
    m, rho, c, zm, eps, M, Mz = _bounds_U(a, c, z)
    u0 = acb(zm).hypgeom_u(m, c)
    t = arb(0)
    if rho != 0:
        t = (t + _cauchy(rho, M)).upper()
    if eps != 0 and _MUT != "no_ez":
        t = (t + eps * Mz).upper()
    return u0 if t == 0 else u0 + _box(t)


# ---------------------------------------------------------------------------------------------------------------------
# arrays

def _to_ball(v):
    return acb(complex(v)) if np.iscomplexobj(v) else arb(float(v))


def _mat(a, cplx):
    a = np.asarray(a)
    rows = [[acb(complex(v)) if cplx else arb(float(v)) for v in row] for row in a]
    return (acb_mat if cplx else arb_mat)(rows)


def _c(z):
    """the midpoint of a ball as an exact ball: Gram-Schmidt would amplify its radius"""
    return z if _MUT == "no_recenter" else acb(z.real.mid(), z.imag.mid())


def _cr(x):
    """the same for an arb"""
    return x if _MUT == "no_recenter" else arb(x.mid())


def _flt(z, cplx):
    return complex(float(z.real.mid()), float(z.imag.mid())) if cplx else float(z.mid())


def _unmat(M, cplx):
    out = np.array([[_flt(M[i, j], cplx) for j in range(M.ncols())] for i in range(M.nrows())])
    return out


def qr_mid(a):
    """(Q, R), reduced, of a 2-D float64 or complex128 array with at least as many rows as columns: Gram-Schmidt with one
    reorthogonalization at 212 bits, R with a positive real diagonal. Every intermediate is re-centered to its midpoint, so
    the radius of a ball cannot grow from column to column (without it the relative radius of the norms grows about tenfold
    per column and the function fails near n = 24 on a well-conditioned matrix); the result is the nearest float64 to the
    212-bit midpoint computation, not an enclosure. Raises NumericalDependence (a ValueError) if a column vanishes
    (norm below 1e-150) after the projections on the earlier ones, and ValueError if the array is not tall or square."""
    a = np.asarray(a)
    if a.ndim != 2 or a.shape[0] < a.shape[1]:
        raise ValueError("qr_mid: a tall or square 2-D array")
    m, n = a.shape
    cplx = np.iscomplexobj(a)
    with _Prec():
        cols = [[acb(complex(a[i, j])) for i in range(m)] for j in range(n)]
        Q, R = [], [[acb(0)] * n for _ in range(n)]
        for j in range(n):
            v = list(cols[j])
            for _ in range(2):
                for i, q in enumerate(Q):
                    h = _c(sum((q[k].conjugate() * v[k] for k in range(m)), acb(0)))
                    R[i][j] = _c(R[i][j] + h)
                    v = [_c(v[k] - h * q[k]) for k in range(m)]
            nrm = _cr(sum((x.real * x.real + x.imag * x.imag for x in v), arb(0)).sqrt())
            if not nrm > arb("1e-150"):
                raise NumericalDependence("qr_mid: a column vanishes after the projections on the earlier ones")
            R[j][j] = acb(nrm)
            Q.append([_c(x / nrm) for x in v])
        Qn = np.array([[_flt(Q[j][i], True) for j in range(n)] for i in range(m)])
        Rn = np.array([[_flt(R[i][j], True) for j in range(n)] for i in range(n)])
    return (Qn, Rn) if cplx else (Qn.real.copy(), Rn.real.copy())


def norms_mid(a):
    """the 2-norm of each column of a 2-D float64 or complex128 array, nearest float64 to the exact value"""
    a = np.asarray(a)
    if a.ndim != 2:
        raise ValueError("norms_mid: a 2-D array")
    out = []
    with _Prec():
        for j in range(a.shape[1]):
            s = arb(0)
            for i in range(a.shape[0]):
                v = complex(a[i, j])
                s += arb(v.real) * arb(v.real) + arb(v.imag) * arb(v.imag)
            out.append(float(s.sqrt().mid()))
    return np.array(out)


def argsort_stable(a):
    """the indices that sort a 1-D float64 array ascending, ties by index (a stable sort); NaN is refused"""
    a = np.asarray(a)
    if a.ndim != 1 or np.isnan(a).any():
        raise ValueError("argsort_stable: a 1-D array without NaN")
    return np.array(sorted(range(len(a)), key=lambda i: (float(a[i]), i)), dtype=np.intp)


def _mid_mat(M):
    """the midpoints of an arb_mat as an exact arb_mat"""
    return arb_mat([[arb(M[i, j].mid()) for j in range(M.ncols())] for i in range(M.nrows())])


def perron_mid(a):
    """(lambda, v) for a real square matrix with finite positive entries: the dominant eigenvalue and its positive unit 2-norm
    eigenvector. The vector of the matrix power A^(2^k), by k squarings in arb_mat at 212 bits with the midpoints of every product
    kept and the matrix divided by its largest entry after each squaring, from k = 150 on until the relative change of every
    component is below 1e-45; at most 400 squarings (the power 2^400). Power iteration needs of order 1 / (1 - ratio) steps and
    failed on a 19 x 19 matrix of the M = 5 covering with ratio 0.99955 (2.3e5 steps, data/detla_perron_gap.json); squaring needs
    19 squarings for it. The minimum of 150 is what makes the stop test honest: while the vector is unconverged the change per
    squaring is about 2^k times the gap of the matrix, so a gap above 1e-90 cannot look converged at k = 150 (without a minimum a
    gap below 1e-45 passed the test at k = 1 and returned the wrong vector). The change is tested relative to the component, so
    a strongly graded matrix is not taken for converged either. All arithmetic is arb at fixed precision, no numpy product;
    arb_mat products are not exactly rounded, so the bits rest on FLINT's choice of algorithm, which depends on the sizes and the
    precision, not on the platform (the stored vectors reproduce on x86-64 Linux, Windows and arm64, and flint_probe.py --matmul
    compares the products). The roundoff floor is about n 2^-212 / (1 - ratio^2), so the stop bound 1e-45 is an accuracy only
    for gaps above about 1e-18; the float64 result is the nearest float64 to the eigenvector down to gaps of about 1e-47, and
    below that one ulp of product noise changes it. A gap below 1e-90 can pass the test at k = 150 and return an unconverged
    vector. Raises ValueError if the matrix is not real, square, finite and positive, if the vector has not converged within 400
    squarings, and if the result does not fit in float64 (lambda infinite, a component 0)."""
    a = np.asarray(a)
    if (a.ndim != 2 or a.shape[0] != a.shape[1] or a.size == 0 or np.iscomplexobj(a) or not np.isfinite(a).all()
            or not (a > 0).all()):
        raise ValueError("perron_mid: a real square matrix with finite positive entries")
    n = a.shape[0]
    kmin = 1 if _MUT == "no_kmin" else 150
    kmax = 400
    with _Prec():
        L = arb_mat([[arb(float(a[i, j])) for j in range(n)] for i in range(n)])
        ones = arb_mat([[arb(1)] for _ in range(n)])
        P, prev = L, None
        for k in range(kmax):
            if k:
                P = P * L if _MUT == "power" else P * P
            mx = max(P[i, j].mid() for i in range(n) for j in range(n))
            P = _mid_mat(arb_mat([[P[i, j] / mx for j in range(n)] for i in range(n)]))
            w = P * ones
            nrm = sum((w[i, 0] * w[i, 0] for i in range(n)), arb(0)).sqrt()
            v = [(w[i, 0] / nrm).mid() for i in range(n)]
            if k >= kmin and prev is not None and max(float((abs(v[i] - prev[i]) / v[i]).mid()) for i in range(n)) < 1e-45:
                break
            prev = v
        else:
            raise ValueError("perron_mid: no convergence")
        vm = arb_mat([[v[i]] for i in range(n)])
        Lv = L * vm
        lam = sum((v[i] * Lv[i, 0] for i in range(n)), arb(0))
        lf, vf = float(lam.mid()), np.array([float(x) for x in v])
    if not (np.isfinite(lf) and (vf > 0).all()):
        raise ValueError("perron_mid: the result does not fit in float64")
    return lf, vf


def acos_mid(x):
    """acos of a float64, nearest float64 to the exact value; ValueError outside [-1, 1] and for NaN, as math.acos"""
    x = float(x)
    if not -1.0 <= x <= 1.0:
        raise ValueError("math domain error")
    with _Prec():
        return float(arb(x).acos().mid())


def _round_f64(b):
    """the float64 nearest to every value of the ball b, which is the nearest to the exact value that b encloses; ValueError when
    the ends of b round to different floats (b straddles the midpoint of two floats)"""
    lo, hi = float(b.lower()), float(b.upper())
    if not (np.isfinite(lo) and lo == hi):
        raise ValueError("the ball does not round to one float64")
    return float(np.nextafter(lo, np.inf)) if _MUT == "f_ulp" else lo


def cos_mid(x):
    """cos of a float64, nearest float64 to the exact value; ValueError for NaN and inf, as math.cos. libm's cos is correctly
    rounded on some platforms and not on others."""
    x = float(x)
    if not np.isfinite(x):
        raise ValueError("math domain error")
    with _Prec():
        return _round_f64(arb(x).cos())


def log_mid(x):
    """log of a float64 x > 0, nearest float64 to the exact value; ValueError for x <= 0, NaN and inf, as math.log"""
    x = float(x)
    if not (np.isfinite(x) and x > 0.0):
        raise ValueError("math domain error")
    with _Prec():
        return _round_f64(arb(x).log())


def pow_mid(x, y):
    """x ** y of two float64, x > 0, nearest float64 to the exact value: exp(y log x) at 212 bits, the log of an exact argument
    and detla's exp of the ball that follows. libm pow, which a float ** calls, differs between platforms in the last bit for
    about 1 double in 1000. ValueError for x <= 0, NaN, inf and a result out of range."""
    x, y = float(x), float(y)
    if not (np.isfinite(x) and np.isfinite(y) and x > 0.0):
        raise ValueError("pow_mid: x > 0 and finite, y finite")
    with _Prec():
        v = float(exp(arb(y) * arb(x).log()).mid())
    if not np.isfinite(v) or v == 0.0:
        raise ValueError("pow_mid: the result is out of range")
    return float(np.nextafter(v, np.inf)) if _MUT == "pow_ulp" else v


def inv_mid(a):
    """the inverse of a square float64 or complex128 array, entries nearest float64 to the exact inverse; ZeroDivisionError if
    the matrix is singular at 212 bits"""
    a = np.asarray(a)
    cplx = np.iscomplexobj(a)
    with _Prec():
        return _unmat(_mat(a, cplx).inv(), cplx)


def solve_mid(a, b):
    """x with a x = b for a square float64 or complex128 array a and an array b (1-D or 2-D)"""
    a, b = np.asarray(a), np.asarray(b)
    cplx = np.iscomplexobj(a) or np.iscomplexobj(b)
    one = b.ndim == 1
    b2 = b.reshape(-1, 1) if one else b
    with _Prec():
        x = _unmat(_mat(a, cplx).solve(_mat(b2, cplx)), cplx)
    return x.reshape(-1) if one else x


def matmul_mid(a, b):
    """a @ b for float64 or complex128 arrays (1-D or 2-D), each entry the correctly rounded exact dot product"""
    a, b = np.asarray(a), np.asarray(b)
    cplx = np.iscomplexobj(a) or np.iscomplexobj(b)
    a2 = a.reshape(1, -1) if a.ndim == 1 else a
    b2 = b.reshape(-1, 1) if b.ndim == 1 else b
    with _Prec():
        P = _mat(a2, cplx) * _mat(b2, cplx)
        out = _unmat(P, cplx)
    if a.ndim == 1 and b.ndim == 1:
        return out[0, 0]
    if a.ndim == 1:
        return out.reshape(-1)
    if b.ndim == 1:
        return out.reshape(-1)
    return out


# ---------------------------------------------------------------------------------------------------------------------
# self-test

def _raises(f, exc):
    try:
        f()
    except exc:
        return True
    return False


def _hexf(x):
    x = complex(x)
    return x.real.hex() if x.imag == 0 else (x.real.hex(), x.imag.hex())


def _vector_inputs():
    """fixed inputs, built by exact operations only (no libm): the arrays and balls on which the helpers' hex bits are stored"""
    rng = random.Random(20261203)
    def fl(k=1):
        return [rng.choice((-1, 1)) * (1 + rng.random()) * 2.0 ** rng.randint(-12, 3) for _ in range(k)]
    A = np.array([fl(6) for _ in range(6)])
    Ac = np.array([[complex(*fl(2)) for _ in range(5)] for _ in range(6)])
    P = np.array([[abs(v) + 1e-3 for v in fl(6)] for _ in range(6)])
    balls = []
    for c in (fl(1)[0] * 4, 0.3, 1.7, 12.25, -0.5, 0.001):
        for rr in (0.0, 1e-30, 1e-5, 1e-3, 1e-1):
            balls.append((float(c), rr))
    return A, Ac, P, balls


def _vectors():
    A, Ac, P, balls = _vector_inputs_cached()
    out = {}
    ctx.prec = 256
    for nm, f in (("sin", sin), ("cos", cos), ("exp", exp)):
        out[nm] = [[str(m), str(e)] for m, e in (v.mid().man_exp() for v in (f(arb(arb(c).mid(), arb(r))) for c, r in balls))]
        out[nm + "_rad"] = [[str(m), str(e)] for m, e in (v.rad().mid().man_exp() if v.rad() != 0 else (0, 0)
                                                           for v in (f(arb(arb(c).mid(), arb(r))) for c, r in balls))]
    z = [cexp(acb(arb(arb(c).mid(), arb(r)), arb(arb("0.456").mid(), arb(r)))) for c, r in balls]
    out["cexp"] = [[str(w.real.mid().man_exp()[0]), str(w.real.mid().man_exp()[1]), str(w.imag.mid().man_exp()[0]),
                    str(w.imag.mid().man_exp()[1])] for w in z]
    pb = [(c, k) for c in (0.3, 1.7, 12.25, 0.001, 100.3) for k in (0.0, 1e-30, 1e-5, 1e-3, 1e-1)]
    lg = [log(arb(arb(c).mid(), arb(c) * arb(k))) for c, k in pb]
    out["log"] = [[str(w.mid().man_exp()[0]), str(w.mid().man_exp()[1]), str(w.rad().mid().man_exp()[0] if w.rad() != 0 else 0)] for w in lg]
    pw = [pow_pos(arb(arb(c).mid(), arb(c) * arb(k)), acb(arb(arb("0.5").mid(), arb(k)), arb(arb("-1.484888354").mid(), arb(k))))
          for c, k in pb]
    out["pow_pos"] = [[str(w.real.mid().man_exp()[0]), str(w.real.mid().man_exp()[1]), str(w.imag.mid().man_exp()[0]),
                       str(w.imag.mid().man_exp()[1])] for w in pw]
    gm = [(acb(arb("0.5").mid(), arb(y).mid()), k) for y in ("0.3", "-1.484888354", "3.5") for k in (0.0, 1e-30, 1e-5, 1e-3, 1e-1)]
    gb = [acb(arb(m.real, arb(k)), arb(m.imag, arb(k))) for m, k in gm]
    def _cx(w):
        return [str(w.real.mid().man_exp()[0]), str(w.real.mid().man_exp()[1]), str(w.imag.mid().man_exp()[0]), str(w.imag.mid().man_exp()[1]),
                str(w.real.rad().mid().man_exp()[0] if w.real.rad() != 0 else 0), str(w.imag.rad().mid().man_exp()[0] if w.imag.rad() != 0 else 0)]
    out["rgamma"] = [_cx(rgamma(a)) for a in gb]
    out["gamma"] = [_cx(gamma(a)) for a, (_, k) in zip(gb, gm) if k <= 1e-3]
    out["hypgeom_u"] = [_cx(hypgeom_u(a, arb(3) / 2, arb(arb(zm).mid(), arb(zm) * arb(ez))))
                        for a, (_, k) in zip(gb, gm) for zm in ("5.5", "12.5", "50") for ez in ("0", "1e-30", "1e-3") if (k, ez) in ((0.0, "0"), (1e-5, "1e-30"), (1e-3, "1e-3"), (1e-30, "0"))]
    Q, R = qr_mid(A); out["qr"] = [[_hexf(v) for v in Q.reshape(-1)], [_hexf(v) for v in R.reshape(-1)]]
    Q, R = qr_mid(Ac); out["qr_c"] = [[_hexf(v) for v in Q.reshape(-1)], [_hexf(v) for v in R.reshape(-1)]]
    out["norms"] = [_hexf(v) for v in norms_mid(Ac)]
    out["argsort"] = [int(i) for i in argsort_stable(np.array([1.0, 0.5, 0.5, -2.0, 0.5, 3.0, -2.0]))]
    lam, v = perron_mid(P); out["perron"] = [_hexf(lam)] + [_hexf(x) for x in v]
    lam, v = perron_mid(_perron_gap_matrix()); out["perron_gap"] = [_hexf(lam)] + [_hexf(x) for x in v]
    out["acos"] = [_hexf(acos_mid(x)) for x in (0.3, -0.5, 0.999, 0.001, 0.92)]
    out["fcos"] = [_hexf(cos_mid(x)) for x in (0.3, 0.0, 1.0, 1e-8, 5.0, 100.0, -0.7)]
    out["flog"] = [_hexf(log_mid(x)) for x in (2.8937e29, 1.0, 0.5, 1e-300, 7.0, 73.89)]
    out["pow"] = [_hexf(pow_mid(x, y)) for x, y in ((0.1, 2.0), (2.0, 0.5), (1e-40, 1.0 / 24), (7.5e3, -0.3), (0.9, 117.0),
                                                    (12345.678, 1.0 / 23), (3.0, 40.0))]
    out["inv"] = [_hexf(x) for x in inv_mid(A).reshape(-1)]
    out["solve"] = [_hexf(x) for x in solve_mid(A, A[:, 0] + A[:, 1])]
    out["matmul"] = [_hexf(x) for x in matmul_mid(A, A.T).reshape(-1)] + [_hexf(x) for x in matmul_mid(Ac.T, Ac).reshape(-1)]
    return out


_VI = None


def _vector_inputs_cached():
    global _VI
    if _VI is None:
        _VI = _vector_inputs()
    return _VI


def _mpf(x):
    import mpmath as mp
    m, e = x.mid().man_exp()
    return mp.mpf(int(m)) * mp.mpf(2) ** int(e)


def _inside(ball, val):
    r = _mpf(ball.rad())
    return _mpf(ball) - r <= val <= _mpf(ball) + r


def _count_outside(n_per, mutation=None):
    """points of random balls that fall outside the ball returned by sin, cos, exp (against mpmath at 1200 bits)"""
    import mpmath as mp
    global _MUT
    _MUT = mutation
    mp.mp.prec = 1200
    rng = random.Random(7)
    bad = tot = 0
    try:
        for prec in (256, 320):
            ctx.prec = prec
            for c in ("-3.7", "-0.5", "0.001", "0.3", "0.9", "1.7", "3.14", "12.25", "100.3"):
                for rs in ("1e-77", "1e-30", "1e-10", "1e-5", "1e-3", "1e-1"):
                    x = arb(arb(c).mid(), arb(rs))
                    s_d, c_d = sincos(x)
                    e_d = exp(x)
                    for _ in range(n_per):
                        t = _mpf(x) + (2 * mp.mpf(rng.random()) - 1) * _mpf(arb(rs))
                        for ball, val in ((s_d, mp.sin(t)), (c_d, mp.cos(t)), (e_d, mp.exp(t))):
                            tot += 1
                            bad += not _inside(ball, val)
    finally:
        _MUT = None
    return bad, tot


def _log_bound_holds(mutation=None):
    """|log(1 + u)| <= q / (1 - q) for |u| <= q < 1/2 at 10**4 points; mutation 'wrong_log' tests the bound q instead"""
    import mpmath as mp
    mp.mp.prec = 300
    rng = random.Random(4)
    for _ in range(10000):
        q = mp.mpf(rng.random()) * mp.mpf("0.499")
        u = (2 * mp.mpf(rng.random()) - 1) * q if rng.random() < 0.7 else (-q if rng.random() < 0.5 else q)
        bound = q if mutation == "wrong_log" else q / (1 - q)
        if abs(mp.log(1 + u)) > bound:
            return False
    return True


def _count_outside_pow(n_per, mutation=None):
    """points of random balls that fall outside log x, x ** y (y real) and x ** y (y complex), against mpmath at 1200 bits"""
    import mpmath as mp
    global _MUT
    _MUT = mutation
    mp.mp.prec = 1200
    rng = random.Random(11)
    bad = tot = 0
    try:
        for prec in (256, 320):
            ctx.prec = prec
            for c in ("0.001", "0.2", "0.5", "2", "12.5", "100.3"):
                for k in ("1e-77", "1e-30", "1e-10", "1e-5", "1e-3", "1e-2", "1e-1"):
                    x = arb(arb(c).mid(), arb(c) * arb(k))
                    yr = arb(arb("-6.25").mid(), arb(k))
                    yc = acb(arb(arb("0.5").mid(), arb(k)), arb(arb("-1.484888354").mid(), arb(k)))
                    l_d, pr_d, pc_d = log(x), pow_pos(x, yr), pow_pos(x, yc)
                    for _ in range(n_per):
                        t = _mpf(x) + (2 * mp.mpf(rng.random()) - 1) * _mpf(x.rad())
                        e = [(2 * mp.mpf(rng.random()) - 1) * _mpf(arb(k)) for _ in range(3)]
                        lt = mp.log(t)
                        vr = mp.exp((_mpf(yr) + e[0]) * lt)
                        vc = mp.exp(mp.mpc(_mpf(yc.real) + e[1], _mpf(yc.imag) + e[2]) * lt)
                        for ball, val in ((l_d, lt), (pr_d, vr), (pc_d.real, vc.real), (pc_d.imag, vc.imag)):
                            tot += 1
                            bad += not _inside(ball, val)
    finally:
        _MUT = None
    return bad, tot


_GU = {}


def _gu_cases():
    """the cases of D8, with the true values (mpmath at 400 bits) at the corners and at random points of each ball. A case is
    (a ball, c, z ball, [(a point, z point, 1/Gamma(a point), U(a point, c, z point))]); the mutation-free values are computed once"""
    import mpmath as mp
    if "cases" in _GU:
        return _GU["cases"]
    mp.mp.prec = 400
    ctx.prec = 256
    rng = random.Random(23)
    cases = []
    ys = ("0", "0.3", "-1.484888354", "3.5", "10")
    rhos = ("1e-77", "1e-30", "1e-12", "1e-8", "1e-4", "0.0625", "0.125")
    zs = (("5.5", 0), ("12.5", 1), ("50", 2), ("0.6", 3))
    cs = (arb(3) / 2, arb(1) / 2, arb(5) / 2)
    i = 0
    for x in ("0.5", "1"):
        for y in ys:
            for rs in rhos:
                rho = arb(rs)
                ri = rho if (i % 3) else rho * arb("0.3")
                a = acb(arb(arb(x).mid(), rho), arb(arb(y).mid(), ri))
                zm, kz = zs[i % len(zs)]
                c = cs[i % len(cs)]
                if c > arb(1) and zm == "0.6" and x == "0.5":
                    c = arb(3) / 2                              # zk = 0.6 - 1/4 > 0
                if zm == "0.6" and c == arb(5) / 2:
                    c = arb(1) / 2
                eps = (arb(0), arb("1e-77") * arb(zm), arb("1e-12") * arb(zm), arb("1e-4") * arb(zm))[(i // 2) % 4]
                z = arb(arb(zm).mid(), eps)
                pts = []
                for k in range(16):
                    if k < 4:
                        ur, ui, uz = (1 if k & 1 else -1), (1 if k & 2 else -1), (1 if k in (1, 2) else -1)
                    else:
                        ur, ui, uz = (2 * rng.random() - 1, 2 * rng.random() - 1, 2 * rng.random() - 1)
                    ap = mp.mpc(_mpf(a.real) + ur * _mpf(a.real.rad()), _mpf(a.imag) + ui * _mpf(a.imag.rad()))
                    zp = _mpf(z) + uz * _mpf(z.rad())
                    pts.append((ap, zp, mp.rgamma(ap), mp.hyperu(ap, _mpf(c), zp)))
                cases.append((a, c, z, pts))
                i += 1
    _GU["cases"] = cases
    return cases


def _inside_c(ball, val):
    return _inside(ball.real, val.real) and _inside(ball.imag, val.imag)


def _count_outside_gu(mutation=None):
    """points whose true 1 / Gamma, Gamma or U lies outside the ball of rgamma, gamma or hypgeom_u (mpmath at 400 bits)"""
    global _MUT
    cases = _gu_cases()
    _MUT = mutation
    ctx.prec = 256
    bad = {"rgamma": 0, "gamma": 0, "U": 0}
    tot = {"rgamma": 0, "gamma": 0, "U": 0}
    try:
        for a, c, z, pts in cases:
            r, u = rgamma(a), hypgeom_u(a, c, z)
            try:
                g = gamma(a)
            except ValueError:
                g = None
            for ap, zp, rg, uv in pts:
                tot["rgamma"] += 1
                bad["rgamma"] += not _inside_c(r, rg)
                tot["U"] += 1
                bad["U"] += not _inside_c(u, uv)
                if g is not None:
                    tot["gamma"] += 1
                    bad["gamma"] += not _inside_c(g, 1 / rg)
    finally:
        _MUT = None
    return bad, tot


def _check_bounds_gu(mutation=None):
    """on 24 points of each circle |a' - m| = R and its centre, for the centres and z of D8: |1 / Gamma(a')| <= M, Gamma(x) /
    |Gamma(a')| <= S, |U(a', c, zm)| <= M and |dU/dz (a', c, z')| <= Mz, with dU/dz = -a' U(a' + 1, c + 1, z'). Returns whether
    every bound holds and the smallest ratio bound / value of each (the slack)"""
    import mpmath as mp
    global _MUT
    mp.mp.prec = 300
    ctx.prec = 256
    _MUT = mutation
    ok = True
    slack = {"rgamma": mp.inf, "S": mp.inf, "U": mp.inf, "dU": mp.inf}
    try:
        for x in ("0.5", "1"):
            for y in ("0", "0.3", "-1.484888354", "3.5", "10"):
                m = acb(arb(x).mid(), arb(y).mid())
                mm = mp.mpc(_mpf(m.real), _mpf(m.imag))
                _, _, Mg = _bounds_rgamma(m)
                S = _consts(m)[4]
                for zs, c in (("5.5", arb(3) / 2), ("12.5", arb(1) / 2), ("50", arb(5) / 2), ("0.6", arb(3) / 2)):
                    if zs == "0.6" and x == "0.5" and False:
                        continue
                    z = arb(zs).mid()
                    _, _, cc, zm, eps, MU, Mz = _bounds_U(m, c, z)
                    for k in range(25):
                        ap = mm if k == 24 else mm + mp.mpf(1) / 4 * mp.expjpi(mp.mpf(k) / 12)
                        rg = abs(mp.rgamma(ap))
                        sr = mp.gamma(ap.real) * rg
                        uu = abs(mp.hyperu(ap, _mpf(c), _mpf(zm)))
                        du = abs(ap * mp.hyperu(ap + 1, _mpf(c) + 1, _mpf(zm)))
                        for key, bound, val in (("rgamma", _mpf(Mg), rg), ("S", _mpf(S), sr), ("U", _mpf(MU), uu), ("dU", _mpf(Mz), du)):
                            ok &= bool(val <= bound)
                            slack[key] = min(slack[key], bound / val)
    finally:
        _MUT = None
    return ok, slack


def _tightness_gu():
    """the ratio of the radius of ours to the true largest change of 1 / Gamma and U over the ball, at the centre 1/2 - 1.4849 i
    (the value in the certificates), rho = 1e-12 and 1e-8"""
    import mpmath as mp
    mp.mp.prec = 300
    ctx.prec = 256
    m = acb(arb("0.5").mid(), arb("-1.484888354").mid())
    mm = mp.mpc(_mpf(m.real), _mpf(m.imag))
    z = arb("12.5").mid()
    out = []
    for rs in ("1e-12", "1e-8"):
        rho = arb(rs)
        a = acb(arb(m.real, rho), arb(m.imag, rho))
        r, u = rgamma(a), hypgeom_u(a, arb(3) / 2, z)
        dr = max(abs(mp.rgamma(mm + _mpf(rho) * (ur + 1j * ui)) - mp.rgamma(mm)) for ur in (-1, 1) for ui in (-1, 1))
        du = max(abs(mp.hyperu(mm + _mpf(rho) * (ur + 1j * ui), 1.5, _mpf(z)) - mp.hyperu(mm, 1.5, _mpf(z))) for ur in (-1, 1) for ui in (-1, 1))
        out.append((float(_mpf(r.real.rad()) / dr), float(_mpf(u.real.rad()) / du)))
    return out


def _tightness(mutation=None):
    """the largest radius ratio ours/arb's over balls of radius 1e-30 to 1e-1, and over the arc's xi on 600 (t0, h) pairs"""
    global _MUT
    _MUT = mutation
    try:
        ctx.prec = 256
        worst = 0.0
        for c in ("-3.7", "-0.5", "0.001", "0.3", "0.9", "1.7", "3.14", "12.25", "100.3"):
            for rs in ("1e-30", "1e-10", "1e-5", "1e-3", "1e-1"):
                x = arb(arb(c).mid(), arb(rs))
                s_d, c_d = sincos(x)
                for d, a in ((s_d, x.sin()), (c_d, x.cos()), (exp(x), x.exp())):
                    if a.rad() != 0:
                        worst = max(worst, float(d.rad() / a.rad()))
        I = acb(0, 1)
        phi0 = arb(3) * arb.pi() / 8
        r1 = arb("0.2")
        q = 2.0 ** -30
        arc = 0.0
        for k in range(0, 200):
            t0 = round(k / 200 / q) * q
            for h in (1.65e-3, 4.78e-3, 2.65e-2):
                hs = round(h / q) * q
                T = acb(t0) + acb(arb(hs / 2, hs / 2))
                z = I * phi0 * (1 - T)
                xa, xd = acb(r1) * z.exp(), acb(r1) * cexp(z)
                arc = max(arc, float(max(xd.real.rad(), xd.imag.rad()) / max(xa.real.rad(), xa.imag.rad())))
        return worst, arc
    finally:
        _MUT = None


def _bounds_hold(mutation=None):
    """the intermediate bounds of the derivation at 10**4 points: cos delta in [cos rho, 1], |sin delta| <= sin rho, exp delta
    in [exp(-rho), exp(rho)]; True if all hold"""
    import mpmath as mp
    mp.mp.prec = 300
    rng = random.Random(3)
    for _ in range(10000):
        rho = mp.mpf(rng.random()) * mp.mpf("1.45")
        d = (2 * mp.mpf(rng.random()) - 1) * rho
        lo = mp.sin(rho) if mutation == "wrong_cos" else mp.cos(rho)
        if not (lo <= mp.cos(d) <= 1 and abs(mp.sin(d)) <= mp.sin(rho) and mp.exp(-rho) <= mp.exp(d) <= mp.exp(rho)):
            return False
    return True


def selftest():
    global _MUT
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    # D1: the derivation's bounds, and the control
    check("D1 the bounds of the derivation hold at 10^4 points", _bounds_hold())
    check("D1 control: with cos rho replaced by sin rho in the lower end the bound check fails", not _bounds_hold("wrong_cos"))
    # D2: soundness
    bad, tot = _count_outside(100)
    check(f"D2 soundness: {bad} of {tot} points outside the ball of sin, cos, exp ({tot // 3} per function)", bad == 0 and tot // 3 >= 10000)
    bad_m, tot_m = _count_outside(100, "no_sin")
    check(f"D2 control: dropping the sin delta term puts {bad_m} of {tot_m} points outside", bad_m > 0)
    # D3: tightness
    worst, arc = _tightness()
    check(f"D3 tightness: worst ratio {worst:.3f} (bound 1.4) and {arc:.4f} on the arc's xi (bound 1.05)", worst <= 1.4 and arc <= 1.05)
    w2, a2 = _tightness("wrong_cos")
    check(f"D3 control: the bound cos delta in [sin rho, 1] gives ratio {w2:.1e} and {a2:.1e}", w2 > 1.4 and a2 > 1.05)
    # D4: determinism and the stored vectors
    v1, v2 = _vectors(), _vectors()
    check("D4 two evaluations of every helper agree", v1 == v2)
    if os.path.exists(VECTORS):
        stored = json.load(open(VECTORS))
        same = stored == json.loads(json.dumps(v1))
        check("D4 the stored vectors (data/detla_vectors.json) are reproduced bit for bit", same)
        mutated = json.loads(json.dumps(v1))
        h = mutated["inv"][0]
        mutated["inv"][0] = float.hex(float.fromhex(h) * (1 + 2.0 ** -52))
        check("D4 control: one ulp changed in one stored vector no longer matches", stored != mutated)
        s0 = json.loads(json.dumps(v1))
        s0["sin"][0][0] = str(int(s0["sin"][0][0]) + 1)
        check("D4 control: one unit changed in the mantissa of sin m no longer matches", stored != s0)
    else:
        check("D4 the stored vectors exist (run --record on the reference platform)", False)
    # D5: agreement with numpy where numpy is right
    rng = np.random.default_rng(5)
    A = rng.normal(size=(8, 8)); Ac = rng.normal(size=(8, 6)) + 1j * rng.normal(size=(8, 6))
    Q, R = qr_mid(Ac)
    check("D5 qr_mid: |QR - A| and |Q^H Q - I| below 1e-14, R diagonal positive",
          abs(Q @ R - Ac).max() < 1e-14 and abs(Q.conj().T @ Q - np.eye(6)).max() < 1e-14 and (np.diag(R).real > 0).all())
    Pm = np.abs(rng.normal(size=(9, 9))) + 1e-12
    lam, v = perron_mid(Pm)
    w0, V0 = np.linalg.eig(Pm); i0 = int(np.argmax(w0.real)); u0 = np.abs(V0[:, i0].real); u0 = u0 / np.linalg.norm(u0)
    check("D5 perron_mid against eig to 1e-14, positive unit vector", abs(lam - w0.real.max()) < 1e-13 and abs(v - u0).max() < 1e-14
          and (v > 0).all() and abs(np.linalg.norm(v) - 1) < 1e-15)
    Pg = _perron_gap_matrix()
    _mp2 = __import__("mpmath")
    _mp2.mp.dps = 60
    Ev, ER = _mp2.eig(_mp2.matrix(Pg.tolist()))
    i1 = max(range(len(Ev)), key=lambda i: Ev[i].real)
    vref = [abs(ER[r, i1]) for r in range(Pg.shape[0])]
    nr = _mp2.sqrt(sum(x * x for x in vref))
    vref = np.array([float(x / nr) for x in vref])
    lam_g, v_g = perron_mid(Pg)
    gap_ratio = float(abs(Ev[sorted(range(len(Ev)), key=lambda i: -abs(Ev[i]))[1]]) / abs(Ev[i1]))
    check(f"D5 perron_mid on the planted 19 x 19 matrix of row 17 disc 9 (eigenvalue ratio {gap_ratio:.5f}, power iteration needs 2.3e5 steps): "
          "converges, positive unit vector, equal to mpmath's eigenvector (60 digits, QR algorithm) to 1e-15 and its eigenvalue to 1e-14",
          gap_ratio > 0.9995 and (v_g > 0).all() and abs(np.linalg.norm(v_g) - 1) < 1e-15 and abs(v_g - vref).max() < 1e-15
          and abs(lam_g - float(Ev[i1].real)) < 1e-14)
    _MUT = "power"
    try:
        perron_mid(Pg)
        few = "returned a vector"
    except ValueError as e:
        few = str(e)
    finally:
        _MUT = None
    check("D5 control: power iteration (400 steps instead of squarings) on the planted matrix raises 'no convergence', the original failure",
          few == "perron_mid: no convergence")
    T2 = np.array([[1.0, 4e-50], [1e-50, 1.0]])                      # a gap below the stop bound: one squaring moves the vector by less than 1e-45
    v2 = perron_mid(T2)[1]
    t2 = np.array([2.0, 1.0]) / np.sqrt(5.0)
    _MUT = "no_kmin"
    try:
        v2_bad = perron_mid(T2)[1]
    finally:
        _MUT = None
    check("D5 perron_mid on [[1, 4e-50], [1e-50, 1]] (gap 1e-50) returns (2, 1)/sqrt 5 to 1e-15", abs(v2 - t2).max() < 1e-15)
    check("D5 control: without the minimum of 150 squarings the same matrix returns (0.7071, 0.7071), an unconverged vector",
          abs(v2_bad - t2).max() > 0.1)
    T4 = np.array([[1, 3, 1e-50, 1e-50], [2, 1, 1e-50, 1e-50], [1e-50, 1e-50, 1, 1.5], [1e-50, 1e-50, 4, 1]])
    _mp2.mp.dps = 120                                                # the two blocks are split by 1e-50 only
    E4, R4 = _mp2.eig(_mp2.matrix(T4.tolist()))
    j4 = max(range(4), key=lambda r: E4[r].real)
    u4 = [abs(R4[r, j4]) for r in range(4)]
    n4 = _mp2.sqrt(sum(x * x for x in u4))
    u4 = np.array([float(x / n4) for x in u4])
    check("D5 perron_mid on two blocks with the same dominant eigenvalue, coupled by 1e-50, equals mpmath's eigenvector to 1e-15",
          abs(perron_mid(T4)[1] - u4).max() < 1e-15)
    _mp2.mp.dps = 60
    dg = np.array([2.0 ** -300, 1.0])                                # D T2 D^-1: entries over 90 decades and a gap of 1e-50
    Tg = (dg[:, None] * T2) / dg[None, :]
    tgg = dg * t2 / np.linalg.norm(dg * t2)
    check("D5 perron_mid on the graded 2 x 2, D = diag(2^-300, 1), gap 1e-50, equals D (2, 1)/sqrt 5 to 1e-14 componentwise",
          bool((abs(perron_mid(Tg)[1] / tgg - 1) < 1e-14).all()))
    import inspect
    src_pm = inspect.getsource(perron_mid)
    rel = "float((abs(v[i] - prev[i]) / v[i]).mid())"
    assert rel in src_pm, "the relative stop test is not where the control expects it"
    ns_abs = dict(globals())                                         # perron_mid with the absolute stop test: the control of N1
    exec(src_pm.replace(rel, "float(abs(v[i] - prev[i]).mid())").replace("def perron_mid(", "def _perron_abs_stop("), ns_abs)
    v_abs = ns_abs["_perron_abs_stop"](Tg)[1]
    check("D5 control: with the absolute stop test (and the minimum of 150 squarings) the graded 2 x 2 returns an unconverged vector, "
          f"off by {float(abs(v_abs / tgg - 1).max()):.3g} relative",
          bool((abs(v_abs / tgg - 1) > 1e-6).any()))
    Bg = np.array([[1.0, 2.0, 3.0], [2.0, 1.0, 0.5], [1.0, 1.0, 1.0]])
    ub = perron_mid(Bg)[1]
    ok_g = True
    for e in (160, 500):
        d = np.array([2.0 ** -e, 1.0, 2.0 ** e])
        G = (d[:, None] * Bg) / d[None, :]                            # D B D^-1: exact in float64, the same eigenvalues
        tg = d * ub / np.linalg.norm(d * ub)
        ok_g &= bool((abs(perron_mid(G)[1] / tg - 1) < 1e-14).all())
    check("D5 perron_mid on D B D^-1 with D = diag(2^-e, 1, 2^e), e = 160 and 500 (entries over 96 and 300 decades) equals D u to 1e-14 componentwise",
          ok_g)
    bads = []
    for bad in (np.array([[1.0, np.inf], [1.0, 1.0]]), np.zeros((0, 0)), 1e308 * np.ones((3, 3)), np.array([[1.0, 0.0], [1.0, 1.0]]),
                np.array([[1.0, 1.0]])):
        try:
            perron_mid(bad)
            bads.append(bad.shape)
        except ValueError:
            pass
    check("D5 perron_mid raises ValueError for an infinite entry, an empty matrix, a result above float64 (1e308), a zero entry and a non-square matrix",
          not bads)
    check("D5 inv_mid and solve_mid by the residual", abs(inv_mid(A) @ A - np.eye(8)).max() < 1e-12
          and abs(A @ solve_mid(A, A[:, 0] + A[:, 1]) - (A[:, 0] + A[:, 1])).max() < 1e-12)
    ex = []
    for j in range(Ac.shape[1]):
        s = sum(Fraction(Ac[i, j].real) ** 2 + Fraction(Ac[i, j].imag) ** 2 for i in range(Ac.shape[0]))
        import mpmath as mp
        mp.mp.prec = 400
        ex.append(float(mp.sqrt(mp.mpf(s.numerator) / mp.mpf(s.denominator))))
    check("D5 norms_mid is the correctly rounded exact norm", list(norms_mid(Ac)) == ex)
    x = np.array([1.0, 0.5, 0.5, -2.0, 0.5, 3.0, -2.0, 0.5])
    check("D5 argsort_stable equals a stable sort, ties by index", list(argsort_stable(x)) == list(np.argsort(x, kind="stable")))
    B = rng.normal(size=(8, 8))
    got = matmul_mid(A, B)
    want = np.array([[float(sum(Fraction(A[i, k]) * Fraction(B[k, j]) for k in range(8))) for j in range(8)] for i in range(8)])
    check("D5 matmul_mid is the correctly rounded exact product", (got == want).all())
    check("D5 acos_mid is the nearest float64 to acos", all(acos_mid(t) == float(__import__("mpmath").acos(__import__("mpmath").mpf(t)))
                                                            for t in (0.3, -0.5, 0.999, 0.001)))
    bad = []
    for t in (float("nan"), 1.0 + 1e-7, -1.0 - 1e-7, float("inf")):
        try:
            acos_mid(t)
            bad.append(t)
        except ValueError:
            pass
    check("D5 acos_mid raises ValueError for NaN, inf and values outside [-1, 1], as math.acos; the end points are exact",
          not bad and acos_mid(1.0) == 0.0 and acos_mid(-1.0) == float(__import__("mpmath").pi))
    import mpmath as _mp
    _mp.mp.prec = 400
    rngc = np.random.default_rng(11)
    cpts = [float(t) for t in rngc.uniform(-50.0, 50.0, 3000)] + [0.3, 0.0, 1.0, 1e-8, 1e5, -2.5]
    lpts = [float(np.exp(t)) for t in rngc.uniform(-690.0, 690.0, 3000)] + [1.0, 0.5, 2.8937e29, 73.89, 1e-300]
    wantc = [float(_mp.cos(_mp.mpf(t))) for t in cpts]
    wantl = [float(_mp.log(_mp.mpf(t))) for t in lpts]
    check("D5 cos_mid and log_mid are the nearest float64 to cos and log at 3000 points each (cos on [-50, 50], log over 1e-300 to "
          "1e300) and at the constants the certificates use", [cos_mid(t) for t in cpts] == wantc and [log_mid(t) for t in lpts] == wantl)
    _MUT = "f_ulp"
    try:
        wrong = sum(cos_mid(t) != w for t, w in zip(cpts[:200], wantc)) + sum(log_mid(t) != w for t, w in zip(lpts[:200], wantl))
    finally:
        _MUT = None
    check("D5 control: one ulp added to the result is found at every one of 400 points", wrong == 400)
    bad = []
    for fn, v in ((cos_mid, float("nan")), (cos_mid, float("inf")), (log_mid, 0.0), (log_mid, -1.0), (log_mid, float("nan")),
                  (log_mid, float("inf"))):
        try:
            fn(v)
            bad.append((fn.__name__, v))
        except ValueError:
            pass
    check("D5 cos_mid raises ValueError for NaN and inf, log_mid for x <= 0, NaN and inf", not bad)
    rngp = np.random.default_rng(9)
    pts = [(float(np.exp(rngp.uniform(-69.0, 69.0))), float(rngp.uniform(-3.0, 3.0))) for _ in range(4000)]
    pts += [(float(rngp.uniform(0.01, 100.0)), t) for t in (2.0, 0.5, 1.0 / 24, 1.0 / 23, 3.0) for _ in range(400)]
    want = [float(_mp.power(_mp.mpf(a), _mp.mpf(b))) for a, b in pts]
    check("D5 pow_mid is the nearest float64 to x ** y at 6000 points (x log-uniform over 1e-30 to 1e30, y in [-3, 3], and the "
          "exponents 2, 1/2, 1/24, 1/23, 3 that the code uses)", [pow_mid(a, b) for a, b in pts] == want)
    _MUT = "pow_ulp"
    try:
        wrong = sum(pow_mid(a, b) != w for (a, b), w in zip(pts[:200], want))
    finally:
        _MUT = None
    check("D5 control: one ulp added to the result is found at every one of 200 points", wrong == 200)
    bad = []
    for a, b in ((0.0, 1.0), (-1.0, 0.5), (float("nan"), 1.0), (float("inf"), 1.0), (2.0, float("nan")), (2.0, 5000.0)):
        try:
            pow_mid(a, b)
            bad.append((a, b))
        except ValueError:
            pass
    check("D5 pow_mid raises ValueError for x <= 0, NaN, inf and a result out of range", not bad)
    check("D5 control: a planted wrong sign (R -> -R) breaks the positive-diagonal check", not (np.diag(-R).real > 0).all())
    # the sizes of the Lohner bases are 16, 28 and 40: without re-centering the radii grow about tenfold per column
    big = [rng.normal(size=(40, 40)), np.eye(40) + 0.1 * rng.normal(size=(40, 40)), rng.normal(size=(20, 20)) + 1j * rng.normal(size=(20, 20))]
    okb = True
    for Bm in big:
        Qb, Rb = qr_mid(Bm)
        okb &= abs(Qb @ Rb - Bm).max() < 1e-14 and abs(Qb.conj().T @ Qb - np.eye(Bm.shape[1])).max() < 1e-14 and (np.diag(Rb).real > 0).all()
    check("D5 qr_mid at n = 40 (real, two kinds) and n = 20 (complex): residual and orthogonality below 1e-14", okb)
    _MUT = "no_recenter"
    try:
        qr_mid(big[0])
        raised = False
    except NumericalDependence:
        raised = True
    finally:
        _MUT = None
    check("D5 control: without re-centering the n = 40 case raises (the failure of the earlier version)", raised)
    dep = np.array(rng.normal(size=(6, 6)))
    dep[:, 3] = 0.0                                    # a column that vanishes after the projections (norm below 1e-150)
    try:
        qr_mid(dep)
        got = None
    except Exception as e:
        got = e
    check("D5 a vanishing column raises NumericalDependence, a ValueError (Lohner.step rejects the step and counts the cause)",
          isinstance(got, NumericalDependence) and isinstance(got, ValueError))
    swapped = list(np.argsort(x, kind="stable"))
    t = [k for k in range(len(x) - 1) if x[swapped[k]] == x[swapped[k + 1]]][0]
    swapped[t], swapped[t + 1] = swapped[t + 1], swapped[t]
    check("D5 control: a swapped tie is not the stable order", swapped != list(argsort_stable(x)))
    # D7: log and pow_pos
    check("D7 the bound |log(1 + u)| <= q / (1 - q) of detla.log holds at 10^4 points", _log_bound_holds())
    check("D7 control: the bound q (without the factor 1 / (1 - q)) fails", not _log_bound_holds("wrong_log"))
    bad, tot = _count_outside_pow(40)
    check(f"D7 soundness: {bad} of {tot} points outside the ball of log, x ** y (y real), x ** y (y complex), x from 0.001 to 100.3, "
          f"radius 1e-77 to 0.1 x", bad == 0 and tot >= 10000)
    bad_m, tot_m = _count_outside_pow(40, "no_log")
    check(f"D7 control: dropping the q / (1 - q) term puts {bad_m} of {tot_m} points outside", bad_m > 0)
    ctx.prec = 256
    xx = arb(arb("0.2").mid(), arb("1e-3"))
    ok_err = all(raised for raised in (_raises(lambda: log(arb(arb("0.2").mid(), arb("0.15"))), ValueError),
                                       _raises(lambda: log(arb(arb("-0.2").mid(), arb("1e-3"))), ValueError),
                                       _raises(lambda: pow_pos(acb(arb("0.2"), arb("1e-3")), arb(2)), ValueError)))
    check("D7 log raises ValueError for a ball wider than half its midpoint and for a negative ball; pow_pos for a complex base", ok_err)
    check("D7 pow_pos of an exact base and exponent equals exp(y log x)", pow_pos(arb("0.2").mid(), arb(3)).contains(arb("0.008"))
          and pow_pos(arb(2), arb("0.5")).contains(arb(2).sqrt()) and pow_pos(xx, 0) .contains(arb(1)))
    # D8: 1 / Gamma, Gamma and U of a ball parameter
    bad, tot = _count_outside_gu()
    n = len(_gu_cases())
    check(f"D8 soundness: {bad['rgamma']} of {tot['rgamma']} points outside the ball of rgamma, {bad['gamma']} of {tot['gamma']} outside gamma, "
          f"{bad['U']} of {tot['U']} outside hypgeom_u ({n} balls: Re a 1/2 and 1, Im a 0 to 10, radius 1e-77 to 1/8, z 0.6 to 50 with radius "
          f"0 to 1e-4 z, c 1/2, 3/2, 5/2; corners and random points, mpmath at 400 bits)",
          not any(bad.values()) and tot["U"] >= 1000 and tot["gamma"] >= 500)
    check(f"D8 gamma is defined for {tot['gamma'] // 16} of the {n} balls (the others have a ball of 1 / Gamma that contains 0: ValueError)", tot["gamma"] // 16 >= 50)
    for mut, key, what in (("no_delta", "rgamma", "the parameter term rho 2 M / R of rgamma"), ("no_delta", "U", "the parameter term of hypgeom_u"),
                           ("no_ez", "U", "the argument term eps Mz of hypgeom_u"), ("m1e4", "rgamma", "M of rgamma (M / 10^4)"),
                           ("m1e4", "U", "M and Mz of hypgeom_u (M / 10^4)")):
        bm, tm = _count_outside_gu(mut)
        check(f"D8 control: dropping {what} puts {bm[key]} of {tm[key]} points outside", bm[key] > 0)
    ok_b, slack = _check_bounds_gu()
    check(f"D8 the bounds hold on the circles |a' - m| = R and at m: |1 / Gamma| <= M (slack {float(slack['rgamma']):.1f}), Gamma(x) / |Gamma| <= S "
          f"({float(slack['S']):.2f}), |U| <= M ({float(slack['U']):.1f}), |dU/dz| <= Mz ({float(slack['dU']):.1f}); slack = smallest bound / value",
          ok_b)
    for mut in ("m1e4", "no_cosh"):
        check(f"D8 control: {'M / 10^4' if mut == 'm1e4' else 'S without the cosh factor'} violates a bound on the circles", not _check_bounds_gu(mut)[0])
    tg = _tightness_gu()
    check("D8 tightness at a = 1/2 - 1.4849 i, z = 12.5: radius of ours / largest true change of 1/Gamma and U = "
          + ", ".join(f"{r:.0f} and {u:.0f} (rho {rs})" for (r, u), rs in zip(tg, ("1e-12", "1e-8"))) + " (bound 1000)",
          all(r <= 1000 and u <= 1000 for r, u in tg))
    ctx.prec = 256
    A0 = acb(arb("0.5").mid(), arb("-1.484888354").mid())
    wide = acb(arb(A0.real, arb("0.2")), arb(A0.imag, arb("0.2")))
    errs = (_raises(lambda: rgamma(wide), ValueError),
            _raises(lambda: rgamma(acb(arb("0.2"), arb("0.5").mid())), ValueError),
            _raises(lambda: hypgeom_u(A0, arb(3) / 2, arb("0.2").mid()), ValueError),
            _raises(lambda: hypgeom_u(A0, arb(3) / 2, acb(arb("12.5"), arb("1e-3"))), ValueError),
            _raises(lambda: hypgeom_u(A0, arb(3) / 2 + arb(0, "1e-5"), arb("12.5")), ValueError),
            _raises(lambda: gamma(acb(arb(arb("0.5").mid(), arb("0.15")), A0.imag)), ValueError))
    check("D8 rgamma raises ValueError for a ball wider than 1/4 and for a midpoint with Re <= 1/4; hypgeom_u for z at or below c - 1 - Re a + 1/4, a "
          "non-real z and an inexact c; gamma for a ball of 1 / Gamma that contains 0", all(errs))
    check("D8 gamma and rgamma of an exact parameter are FLINT's; U at exact arguments equals FLINT's", gamma(A0).str() == A0.gamma().str()
          and rgamma(A0).str() == A0.rgamma().str() and hypgeom_u(A0, arb(3) / 2, arb("12.5").mid()).str() == acb(arb("12.5").mid()).hypgeom_u(A0, arb(3) / 2).str())
    # D6: scope
    src = open(os.path.abspath(__file__), encoding="utf-8").read()

    def static_problems(text):
        tree = ast.parse(text)
        mods = set()
        for n in ast.walk(tree):
            if isinstance(n, ast.Import):
                mods |= {a.name for a in n.names}
            elif isinstance(n, ast.ImportFrom):
                mods.add(n.module)
        helpers = ast.parse(text[:text.index("# self-test")])
        attrs = {n.attr for n in ast.walk(helpers) if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name)
                 and n.value.id == "np" and n.attr in ("linalg", "sin", "cos", "exp", "log", "sqrt", "dot", "matmul", "einsum", "arccos")}
        return (mods & {"scipy", "math", "cmath", "numpy.linalg"}) | {"np." + a for a in attrs}

    check("D6 no import of scipy, math, cmath or numpy.linalg, and no numpy.linalg or transcendental in the helpers",
          not static_problems(src))
    check("D6 __all__ is the provided list", set(__all__) == {"sin", "cos", "sincos", "exp", "cexp", "log", "pow_pos", "rgamma", "gamma", "hypgeom_u", "qr_mid", "norms_mid",
                                                              "argsort_stable", "perron_mid", "acos_mid", "cos_mid", "log_mid", "inv_mid",
                                                              "solve_mid", "matmul_mid", "pow_mid"} and all(callable(globals()[n]) for n in __all__))
    check("D6 control: an added import of numpy.linalg is found", "numpy.linalg" in static_problems(src + "\nimport numpy.linalg\n"))
    marker = "# self-test"
    check("D6 control: an added np.linalg call in the helpers is found",
          "np.linalg" in static_problems(src.replace(marker, "_x = np.linalg.inv\n\n" + marker, 1)))
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def record():
    json.dump(json.loads(json.dumps(_vectors())), open(VECTORS, "w", newline="\n"), indent=1, sort_keys=True)
    print("wrote", VECTORS)
    return 0


if __name__ == "__main__":
    if "--record" in sys.argv:
        sys.exit(record())
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    print(__doc__)
