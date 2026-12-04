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
    qr_mid, norms_mid, argsort_stable    float64 arrays
    perron_mid                           the Perron pair of a positive matrix
    acos_mid                             float -> float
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

__all__ = ["sin", "cos", "sincos", "exp", "cexp", "log", "pow_pos", "qr_mid", "norms_mid",
           "argsort_stable", "perron_mid", "acos_mid", "inv_mid", "solve_mid", "matmul_mid", "pow_mid"]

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
    Q, R = qr_mid(A); out["qr"] = [[_hexf(v) for v in Q.reshape(-1)], [_hexf(v) for v in R.reshape(-1)]]
    Q, R = qr_mid(Ac); out["qr_c"] = [[_hexf(v) for v in Q.reshape(-1)], [_hexf(v) for v in R.reshape(-1)]]
    out["norms"] = [_hexf(v) for v in norms_mid(Ac)]
    out["argsort"] = [int(i) for i in argsort_stable(np.array([1.0, 0.5, 0.5, -2.0, 0.5, 3.0, -2.0]))]
    lam, v = perron_mid(P); out["perron"] = [_hexf(lam)] + [_hexf(x) for x in v]
    lam, v = perron_mid(_perron_gap_matrix()); out["perron_gap"] = [_hexf(lam)] + [_hexf(x) for x in v]
    out["acos"] = [_hexf(acos_mid(x)) for x in (0.3, -0.5, 0.999, 0.001, 0.92)]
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
    check("D6 __all__ is the provided list", set(__all__) == {"sin", "cos", "sincos", "exp", "cexp", "log", "pow_pos", "qr_mid", "norms_mid",
                                                              "argsort_stable", "perron_mid", "acos_mid", "inv_mid", "solve_mid",
                                                              "matmul_mid", "pow_mid"} and all(callable(globals()[n]) for n in __all__))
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
