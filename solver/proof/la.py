"""The linear-algebra and ball-function switch of the certificates (#1159, step 3).

`MODE` is "flint" (the default: every call goes to detla, the same bits on every platform that runs the same FLINT) or
"numpy" (the old path, kept as the control: each function here runs the expression that its call site had before). It is
set by the environment variable DETLA_LA, or by `--la=flint` / `--la=numpy` anywhere on the command line, which this module
removes from sys.argv when it is imported, so that the scripts' own option parsers never see it. The command line wins.

    python3 certify_M2.py box 1 ... --la=numpy      the old linear algebra, ball functions and libm pow of the step size in
                                                    numerics_run (platform-dependent)
    python3 certify_M2.py box 1 ...                 the platform-independent numbers (flint)

Numpy mode is not the code before #1159 at the float powers that d446e818 rewrote (products, math.sqrt, `Fraction(0.9) ** k`
in place of a libm pow): they are not behind this switch and apply in both modes. They equal the old value wherever libm pow
was correctly rounded, which is not always: x ** 2 differs from x * x for 1 double in 1200 on Linux, and on macOS 0.9 ** 112
differs from the exact power by one ulp. In the runs compared (the design tables of M = 1, 3, 5; the M = 1 box, its Krawczyk
step and row 11 in numpy mode before and after) no output changed.

Two knobs exist for the controls of the issue and for nothing else: DETLA_LA_OFF=cexp,sin (a list of the function names below)
sends those functions to the old path even in flint mode (the control that removing detla from a call site brings the
platform difference back), DETLA_LA_PERTURB_QR=N flips the last bit of Q[0, 0] of the N-th `qr` call (the control that one
ulp of one Q entry changes the output), and DETLA_LA_PERTURB_BALL=N moves the midpoint of every result of the old ball method
in numpy mode by 2^-(prec-8) of itself for N = 1, by 2^-N for N > 1, and moves the float results of fcos and flog by one ulp (a planted
platform switch of FLINT's and libm's transcendentals: a run in numpy mode changes, a run in flint mode does not). A family whose
output prints few digits needs N > 1 to show it.

Functions: qr, norms, argsort, perron_vector, spectral_radius, acos, inv, solve, matmul, fpow (float64 arrays and floats) and
sin, cos, exp, cexp, log, pow_pos, pow_arb, gamma, hypgeom_u (arb and acb balls), fcos and flog (floats). The reasons and the bounds are in detla.py.

The conditioning guard (#1167). `inv(a)` and `solve(a, b)` take the 1-norm condition number of the float64 matrix `a` and refuse
(raise IllConditioned, a ValueError) when cond * U exceeds `rtol`, the relative accuracy the caller asks of the result. U = 2**-53
is the relative error of one stored entry, and the answer of a float64 matrix is no better than cond times that, whatever the
arithmetic behind it: the flint branch rounds the exact inverse of the matrix it was given, but the matrix is what was stored.
`rtol` is strict by default (RTOL = 1e-8: eight of the sixteen digits). A caller that needs less says so and says why: a
Krawczyk preconditioner needs an approximate inverse (|I - Y J| < 1) and the printed numbers of a plan need three digits. With
noise="mark" the result is returned as a `Noisy` array, which carries `cond` and `rtol` through arithmetic, and is recorded in
MARKS. The guard only reads: a call that passes returns the same bits as before. The arb certificates do not go through it.
cond is estimated from the inverse (the 1-norm of a times that of its inverse, each column summed exactly), so an estimate costs
one inverse per matrix: inv has it, solve computes it once per matrix (the last 16 matrices are remembered). DETLA_LA_COND_LOG=file
appends one line per guarded call and refuses nothing, for the audit that every call site passes (the controls of #1167 only).
"""
import math
import os
import sys
import warnings
from collections import namedtuple

import numpy as np
from flint import acb, arb, ctx

import detla

MODE = os.environ.get("DETLA_LA", "flint")
for _a in list(sys.argv[1:]):
    if _a.startswith("--la="):
        MODE = _a[5:]
        sys.argv.remove(_a)
if MODE not in ("flint", "numpy"):
    raise SystemExit(f"la: --la / DETLA_LA must be flint or numpy, not {MODE!r}")


def set_mode(mode):
    """for tests: switch the mode of the running process"""
    global MODE
    if mode not in ("flint", "numpy"):
        raise ValueError(mode)
    MODE = mode


OFF = {x for x in os.environ.get("DETLA_LA_OFF", "").split(",") if x}
PERTURB_QR = int(os.environ.get("DETLA_LA_PERTURB_QR", "0"))
PERTURB_BALL = int(os.environ.get("DETLA_LA_PERTURB_BALL", "0"))
_NQR = 0


def _flint(name=None):
    return MODE == "flint" and name not in OFF


def qr(a):
    global _NQR
    if not _flint("qr"):
        return np.linalg.qr(a)
    Q, R = detla.qr_mid(a)
    _NQR += 1
    if PERTURB_QR and _NQR == PERTURB_QR:
        Q = Q.copy()
        Q.reshape(-1).view(np.uint64)[0] ^= 1                  # float64 and complex128: the real part
    return Q, R


def norms(a):
    return detla.norms_mid(a) if _flint("norms") else np.linalg.norm(a, axis=0)


def argsort(a):
    return detla.argsort_stable(a) if _flint("argsort") else np.argsort(a)


def perron_vector(a):
    """the absolute value of the real part of the eigenvector of the dominant eigenvalue of a positive matrix (unit 2-norm)"""
    if _flint("perron"):
        return detla.perron_mid(a)[1]
    ev, evec = np.linalg.eig(a)
    i = int(np.argmax(ev.real))
    return np.abs(evec[:, i].real)


def spectral_radius(a):
    """the dominant eigenvalue of a positive matrix: the largest |eigenvalue| in numpy mode (the old expression)"""
    if _flint("perron"):
        return detla.perron_mid(a)[0]
    return float(max(abs(np.linalg.eigvals(a))))


def acos(x):
    return detla.acos_mid(x) if _flint("acos") else math.acos(x)


def fcos(x):
    """cos of a float: libm in numpy mode (the old expression), the correctly rounded value in flint mode"""
    return detla.cos_mid(x) if _flint("fcos") else _bump_f(math.cos(x))


def flog(x):
    """log of a float x > 0: libm in numpy mode (the old expression), the correctly rounded value in flint mode"""
    return detla.log_mid(x) if _flint("flog") else _bump_f(math.log(x))


def fpow(x, y):
    """x ** y of two floats, x > 0: libm pow in numpy mode (the old expression), the correctly rounded value in flint mode"""
    return detla.pow_mid(x, y) if _flint("fpow") else x ** y


U = 2.0 ** -53                     # the relative error of a stored float64 entry, which the condition number multiplies
RTOL = 1e-8                        # the default `rtol`: strict
COND_LOG = os.environ.get("DETLA_LA_COND_LOG", "")
MARKS = []                         # (function, cond, rtol, caller) of every call that noise="mark" let through
_CONDS = {}


class IllConditioned(ValueError):
    """cond(a) * U exceeds the relative accuracy that the caller asked of inv or solve: the result is noise at that level"""


class Noisy(np.ndarray):
    """a result of inv or solve that the guard marked (noise="mark"). `cond` and `rtol` follow it through arithmetic, which keeps the class"""
    def __array_finalize__(self, obj):
        self.cond = getattr(obj, "cond", None)
        self.rtol = getattr(obj, "rtol", None)


def _cabs(z):
    """|z| of a Python complex without the overflow or underflow of the squares (1e200 + 0j has |z| = 1e200, not inf; 1e-200 + 0j not 0):
    scaled by the larger part, and only division, multiplication, addition and sqrt, which round the same on every platform (the libm
    hypot may not)"""
    x, y = abs(z.real), abs(z.imag)
    m = max(x, y)
    if m == 0.0 or m == math.inf or m != m:
        return m
    x, y = x / m, y / m
    return m * math.sqrt(x * x + y * y)


def _norm1_parts(a):
    """(f, k) with the 1-norm of a 2-D float64 or complex128 array (the largest column sum of |entries|) equal to f * 2**k, each sum exact
    (fsum): the same bits on every platform. The entries are scaled by the power of 2 of the largest part first, so that no sum
    overflows: the 1-norm of 2**1023 [[1, 1], [1, -1]] is 2**1024, which a float cannot hold, and its inverse has entries 2**-1024.
    (NaN, 0) for a matrix with a NaN, (inf, 0) with an infinity"""
    a = np.asarray(a)
    if not np.isfinite(a).all():
        return (math.nan if np.isnan(a).any() else math.inf), 0
    cols, cplx = a.T.tolist(), np.iscomplexobj(a)
    m = max((max(abs(z.real), abs(z.imag)) if cplx else abs(z) for c in cols for z in c), default=0.0)
    if m == 0.0:
        return 0.0, 0
    k = math.frexp(m)[1]
    if cplx:
        return max(math.fsum(_cabs(complex(math.ldexp(z.real, -k), math.ldexp(z.imag, -k))) for z in c) for c in cols), k
    return max(math.fsum(abs(math.ldexp(x, -k)) for x in c) for c in cols), k


def norm1(a):
    """the 1-norm of a 2-D float64 or complex128 array (the largest column sum of |entries|), each sum exact (fsum): the same bits on
    every platform; inf if it does not fit in a float"""
    f, k = _norm1_parts(a)
    try:
        return math.ldexp(f, k)
    except OverflowError:
        return math.inf


def cond1(a, inverse=None):
    """the 1-norm condition number of a square float64 or complex128 array a: norm1(a) * norm1(a^-1), the inverse as la.inv gives it
    (computed here if not given). NaN if a holds a NaN; ZeroDivisionError or LinAlgError, as inv, if a is singular"""
    a = np.asarray(a)
    key = (a.shape, a.dtype.str, a.tobytes(), MODE)
    if inverse is None and key in _CONDS:
        return _CONDS[key]
    X = inverse if inverse is not None else (detla.inv_mid(a) if _flint("inv") else np.linalg.inv(a))
    (fa, ka), (fx, kx) = _norm1_parts(a), _norm1_parts(X)       # the scales are added after the product: neither norm need fit in a float
    try:
        c = math.ldexp(fa * fx, ka + kx)
    except OverflowError:
        c = math.inf
    _CONDS[key] = c
    while len(_CONDS) > 16:
        _CONDS.pop(next(iter(_CONDS)))
    return c


def _guard(name, a, inverse, out, rtol, noise):
    """out of inv or solve, unchanged if cond(a) * U <= rtol; else IllConditioned, or the same values as a Noisy array (noise="mark")"""
    a = np.asarray(a)
    if a.ndim != 2 or a.shape[0] != a.shape[1]:
        return out
    c = cond1(a, inverse)
    where = ""
    if COND_LOG or noise == "mark":
        f = sys._getframe(2)
        where = f"{os.path.basename(f.f_code.co_filename)}:{f.f_code.co_name}:{f.f_lineno}"
    if COND_LOG:
        with open(COND_LOG, "a", encoding="utf-8") as fh:
            fh.write("\t".join([name, str(a.shape[0]), repr(c), repr(rtol), MODE, where]) + "\n")
        return out
    if c * U <= rtol:                                      # False for NaN: a matrix with a NaN is refused
        return out
    msg = (f"la.{name}: the 1-norm condition number of this {a.shape[0]} x {a.shape[0]} matrix is {c:.3e}, so its {name} is good to about "
           f"{c * U:.1e} relative and {rtol:.1e} was asked (pass rtol= to ask for less)")
    if noise == "raise":
        raise IllConditioned(msg)
    MARKS.append((name, c, rtol, where))
    warnings.warn(msg, RuntimeWarning, stacklevel=3)
    res = np.asarray(out).view(Noisy)
    res.cond, res.rtol = c, rtol
    return res


def _check_noise(noise):
    if noise not in ("raise", "mark"):
        raise ValueError(f"la: noise must be 'raise' or 'mark', not {noise!r}")


def inv(a, rtol=RTOL, noise="raise"):
    """the inverse of a square float64 or complex128 array; IllConditioned if cond * 2**-53 > rtol (see the module docstring)"""
    _check_noise(noise)
    x = detla.inv_mid(a) if _flint("inv") else np.linalg.inv(a)
    return _guard("inv", a, x, x, rtol, noise)


def solve(a, b, rtol=RTOL, noise="raise"):
    """x with a x = b; IllConditioned if cond(a) * 2**-53 > rtol (see the module docstring)"""
    _check_noise(noise)
    x = detla.solve_mid(a, b) if _flint("solve") else np.linalg.solve(a, b)
    return _guard("solve", a, None, x, rtol, noise)


def matmul(a, b):
    return detla.matmul_mid(a, b) if _flint("matmul") else a @ b


def _bump(r):
    """the result of an old ball method, with the midpoint moved if DETLA_LA_PERTURB_BALL is set (the radius is kept)"""
    if not PERTURB_BALL:
        return r
    if isinstance(r, acb):
        return acb(_bump(r.real), _bump(r.imag))
    return arb((r.mid() * (1 + arb(2) ** (8 - ctx.prec if PERTURB_BALL == 1 else -PERTURB_BALL))).mid(), r.rad())


def _bump_f(v):
    """a float result of libm, one ulp up if DETLA_LA_PERTURB_BALL is set"""
    return math.nextafter(v, math.inf) if PERTURB_BALL else v


def sin(x):
    return detla.sin(x) if _flint("sin") else _bump(x.sin())


def cos(x):
    return detla.cos(x) if _flint("cos") else _bump(x.cos())


def exp(x):
    """exp of an arb ball (detla.exp), or of an acb ball (cexp)"""
    if isinstance(x, acb):
        return cexp(x)
    return detla.exp(x) if _flint("exp") else _bump(x.exp())


def cexp(z):
    return detla.cexp(z) if _flint("cexp") else _bump(z.exp())


def log(x):
    """log of a positive arb ball"""
    return detla.log(x) if _flint("log") else _bump(x.log())


def pow_pos(x, y):
    """x ** y of a positive real ball x (arb, acb with a zero imaginary part, int, float) and a ball or float exponent y, as an
    acb; `acb(x) ** y` in numpy mode (the old expression)"""
    return acb(detla.pow_pos(x, y)) if _flint("pow") else _bump(acb(x) ** y)


def pow_arb(x, y):
    """x ** y of a positive arb ball x and a real ball exponent y, as an arb; `x ** y` in numpy mode (the old expression)"""
    return detla.pow_pos(x, y) if _flint("pow") else _bump(x ** y)


def gamma(a):
    """Gamma of an acb ball (the real part of its midpoint above 1/4 in flint mode)"""
    return detla.gamma(a) if _flint("gamma") else _bump(a.gamma())


def hypgeom_u(a, c, z, c_exact=None):
    """U(a, c, z) of an acb ball a, a ball c and a positive real ball z, as `z.hypgeom_u(a, c)` (acb z) in numpy mode. Flint mode
    needs c exact: `c_exact` is the exact value that the ball c encloses by construction (1 + a2 - b2 = 3/2 for b - a = 1/2),
    which replaces c after a check that c contains it"""
    if not _flint("hypgeom_u"):
        return _bump((z if isinstance(z, acb) else acb(z)).hypgeom_u(a, c))
    if c_exact is not None:
        if not acb(c).contains(acb(c_exact)):
            raise ValueError("la.hypgeom_u: the ball c does not contain c_exact")
        c = c_exact
    return detla.hypgeom_u(a, c, z)


def _raises_value(f):
    try:
        f()
    except ValueError:
        return True
    return False


# ---------------------------------------------------------------------------------------------------------------------
# the double-double path of fits and diagnostics (#1167, part 4)

UDD = 2.0 ** -106                 # the unit roundoff of double-double, which the guard of this path measures cond against
MD_VERSION = (6, 7)               # multidouble 6.7.0: dd_inv, dd_lstsq and dd_eigh (requirements-dd.txt pins the commit of its tag)
_MD = None


def multidouble():
    """multidouble's Python package (the Rust crate's double-double routines on numpy arrays), imported on first use. ImportError
    with the pin if it is missing or older than 6.7.0: the arb path of the certificates never needs it"""
    global _MD
    if _MD is None:
        try:
            import multidouble as md
            from importlib.metadata import version
            got = tuple(int(x) for x in version("multidouble").split(".")[:2])
        except Exception as e:                               # missing, or a version string that is not numeric
            raise ImportError("la: the double-double path needs multidouble 6.7.0 (Python package, built with Rust): pip install -r "
                              "requirements-dd.txt") from e
        if got < MD_VERSION:
            raise ImportError(f"la: multidouble {'.'.join(map(str, got))} is older than 6.7.0 (dd_inv, dd_lstsq, dd_eigh): pip install -r "
                              "requirements-dd.txt")
        _MD = md
    return _MD


def _once(pair):
    """a double-double array (hi, lo) rounded once to float64"""
    return pair[0] + pair[1]


def _dd_check(name, c, desc, out, rtol, noise, why=""):
    """out of a double-double function, unchanged if c * UDD <= rtol and `why` is empty; else IllConditioned, or the values as a Noisy
    array (noise="mark"). c is the 1-norm condition number of the matrix (the ratio |A| / gap for eigh, its bound on the vectors)"""
    if not why and c * UDD <= rtol:                          # False for NaN
        return out
    where = ""
    if noise == "mark":
        f = sys._getframe(2)
        where = f"{os.path.basename(f.f_code.co_filename)}:{f.f_code.co_name}:{f.f_lineno}"
    msg = (f"la.{name}: {why or 'cond'} {desc}: the condition number is {c:.3e}, so the result is good to about {c * UDD:.1e} relative in "
           f"double-double (unit roundoff 2**-106) and {rtol:.1e} was asked (pass rtol= to ask for less)")
    if noise == "raise":
        raise IllConditioned(msg)
    MARKS.append((name, c, rtol, where))
    warnings.warn(msg, RuntimeWarning, stacklevel=3)
    res = np.asarray(out).view(Noisy)
    res.cond, res.rtol = c, rtol
    return res


def _dd_cond(a, x_pair):
    """the 1-norm condition number of a square float64 matrix from its double-double inverse, norm1(a) norm1(a^-1)"""
    return cond1(a, _once(x_pair))


def dd_inv(a, rtol=RTOL, noise="raise", max_steps=10):
    """the inverse of a square float64 matrix, each entry the double-double inverse (multidouble's dd_inv: LU with refinement in
    quad-double residuals, the same bits on every machine) rounded once to float64. IllConditioned if cond * 2**-106 > rtol or the
    refinement did not converge. The matrix is taken as given (its float64 entries are exact)."""
    _check_noise(noise)
    a = np.asarray(a, dtype=np.float64)
    r = multidouble().dd_inv(a, max_steps=max_steps)
    x = _once(r.x)
    n = a.shape[0]
    return _dd_check("dd_inv", _dd_cond(a, r.x), f"of this {n} x {n} matrix", x, rtol, noise, "" if r.converged else "no convergence of the refinement:")


def dd_solve(a, b, rtol=RTOL, noise="raise"):
    """x with a x = b for a square float64 matrix and a vector or matrix b: the double-double LU with partial pivoting (multidouble's
    DDLu), rounded once to float64. IllConditioned if cond * 2**-106 > rtol (cond from the LU's inverse)"""
    _check_noise(noise)
    md = multidouble()
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    lu = md.DDLu(a, np.zeros_like(a))
    x = _once(lu.solve(b, np.zeros_like(b)))
    n = a.shape[0]
    return _dd_check("dd_solve", _dd_cond(a, md.dd_inv(a, max_steps=0).x), f"of this {n} x {n} matrix", x, rtol, noise)


Lstsq = namedtuple("Lstsq", ["x", "resid", "cov", "cond", "steps"])
Lstsq.__doc__ = """lstsq's result: x, resid (b - A x), cov ((A^T A)^-1 or None), cond (the 1-norm condition number of R, the factor of A = Q [R; 0],
within a factor n of cond_2(A)), each float64 rounded once from double-double, and the refinement steps"""
Eigh = namedtuple("Eigh", ["w", "v", "bound"])
Eigh.__doc__ = "eigh's result: the eigenvalues ascending, the eigenvectors as columns and the bound n |A| / gap"


def lstsq(a, b, cov=True, rtol=RTOL, noise="raise", max_steps=10):
    """the x minimizing |b - A x|_2 for an (m, n) float64 matrix of rank n (m >= n) and a vector b, with (A^T A)^-1 if cov: multidouble's
    dd_lstsq (Householder QR in double-double and Bjorck's refinement with quad-double residuals, the same bits on every machine),
    each result rounded once to float64. Replaces np.linalg.lstsq, np.polyfit and the SVD route to (A^T A)^-1: the accuracy does not
    fall with cond(A)^2 and the normal equations are never formed. IllConditioned if cond * 2**-106 > rtol (cond the 1-norm
    condition number of R) or a refinement did not converge. Returns a Lstsq (x, resid, cov, cond, steps)."""
    _check_noise(noise)
    md = multidouble()
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    try:
        r = md.dd_lstsq(a, b, cov=bool(cov), max_steps=max_steps)
    except ValueError as e:
        if "depends on the columns before it" not in str(e):
            raise
        raise IllConditioned(f"la.lstsq: this {a.shape[0]} x {a.shape[1]} matrix has no unique least-squares solution: {e}") from e
    n = a.shape[1]
    Rinv = md.dd_inv(r.r, max_steps=0).x
    c = cond1(_once(r.r), _once(Rinv))
    out = Lstsq(_once(r.x), _once(r.resid), _once(r.cov) if r.cov is not None else None, c, r.steps)
    why = "" if r.converged else "no convergence of the refinement:"
    chk = _dd_check("lstsq", c, f"of this {a.shape[0]} x {n} matrix", out.x, rtol, noise, why)
    return out._replace(x=chk) if isinstance(chk, Noisy) else out          # noise="mark": the solution carries the mark


def fpow_columns(u, exps):
    """[u ** p for p in exps] for a float64 array u > 0, each entry the correctly rounded power (fpow): libm's pow, which `u ** p` calls,
    differs between platforms in the last bit for about 1 double in 1000, and a fit on such columns differs in the digits that cond(A)
    amplifies. A list of arrays, to stack as the columns of a design matrix"""
    return [np.array([fpow(float(x), float(p)) for x in np.ravel(u)]).reshape(np.shape(u)) for p in exps]


def polyfit(x, y, deg, rtol=RTOL, noise="raise"):
    """the coefficients, highest power first, of the least-squares polynomial of degree deg through the float64 points (x, y): np.polyfit
    through lstsq on the Vandermonde matrix np.vander (built by products, the same bits on every machine). Returns a float64 array"""
    x, y = np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
    return lstsq(np.vander(x, deg + 1), y, cov=False, rtol=rtol, noise=noise).x


def eigh(a, rtol=RTOL, noise="raise", max_sweeps=60):
    """the eigenvalues (ascending) and eigenvectors (columns, the entry of largest magnitude positive) of a symmetric float64 matrix, whose
    lower triangle is read: multidouble's dd_eigh (cyclic Jacobi in double-double, the same bits on every machine), rounded once to
    float64. The eigenvectors are good to about n 2**-106 |A| / gap (gap the smallest distance between two eigenvalues) and each
    eigenvalue to the square of that times |A|, so small eigenvalues of an ill-conditioned matrix keep their relative accuracy.
    IllConditioned if that bound exceeds rtol (a repeated eigenvalue has gap 0: pass rtol=inf for its eigenvalues) or the sweeps did not
    converge. Returns an Eigh (w, v, bound), the bound being n |A| / gap."""
    _check_noise(noise)
    a = np.asarray(a, dtype=np.float64)
    r = multidouble().dd_eigh(a, max_sweeps=max_sweeps)
    w, v = _once(r.w), _once(r.v)
    n = a.shape[0]
    scale = float(np.abs(w).max()) if n else 0.0
    with np.errstate(over="ignore"):                         # a gap of two eigenvalues of opposite sign near the top of the range is inf: a gap that large
        # the gap from the double-double eigenvalues: 1 + 1e-20 and 1 - 1e-20 round to the same float64 but are 2e-20 apart (hi parts, then lo parts)
        gap = float((np.diff(r.w[0]) + np.diff(r.w[1])).min()) if n > 1 else math.inf
    bound = 0.0 if n < 2 else (math.inf if gap <= 0.0 else n * (scale / gap))      # the ratio first: n * scale overflows where the bound is 4
    chk = _dd_check("eigh", bound, f"of this {n} x {n} matrix (|A| / gap)", w, rtol, noise, "" if r.converged else "no convergence of the Jacobi sweeps:")
    return Eigh(chk, v, bound)


def selftest():
    """python3 la.py --selftest: the numpy branch is the old expression, the flint branch is detla, the knobs act"""
    import subprocess
    from flint import acb, arb
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    rng = np.random.default_rng(2)
    A = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    P = np.abs(rng.normal(size=(6, 6))) + 1e-3
    z = acb(arb("0.3"), arb("1.7"))
    x = arb(arb("0.9").mid(), arb("1e-3"))
    old = MODE
    try:
        set_mode("numpy")
        q, r = qr(A)
        q0, r0 = np.linalg.qr(A)
        check("numpy mode: qr, norms, argsort, inv, matmul are the old numpy calls",
              (q == q0).all() and (norms(A) == np.linalg.norm(A, axis=0)).all() and (argsort(A[:, 0].real) == np.argsort(A[:, 0].real)).all()
              and (inv(A) == np.linalg.inv(A)).all() and (matmul(A, A) == A @ A).all() and acos(0.3) == math.acos(0.3))
        ev, evec = np.linalg.eig(P)
        check("numpy mode: perron_vector is |Re evec| of the dominant eigenvalue", (perron_vector(P) == np.abs(evec[:, int(np.argmax(ev.real))].real)).all())
        check("numpy mode: spectral_radius is the largest |eigenvalue|", spectral_radius(P) == float(max(abs(np.linalg.eigvals(P)))))
        check("numpy mode: sin, cos, exp, cexp are the ball methods", sin(x).str() == x.sin().str() and cexp(z).str() == z.exp().str())
        check("numpy mode: fpow is the float ** (the old expression)", fpow(0.1, 1.0 / 24) == 0.1 ** (1.0 / 24) and fpow(2.0, 0.5) == 2.0 ** 0.5)
        check("numpy mode: fcos and flog are libm's math.cos and math.log", fcos(0.3) == math.cos(0.3) and flog(2.8937e29) == math.log(2.8937e29))
        xp = arb(arb("0.7").mid(), arb("1e-9"))
        yc = acb(arb("0.5"), arb("-1.484888354"))
        check("numpy mode: log is the ball method and pow_pos is acb(x) ** y",
              log(xp).str() == xp.log().str() and pow_pos(xp, yc).str() == (acb(xp) ** yc).str()
              and pow_pos(2, -z - acb(0.5)).str() == (acb(2) ** (-z - acb(0.5))).str())
        yr = arb("0.37") - arb("1e-9") + arb(0, "1e-9")
        check("numpy mode: pow_arb is the ball power x ** y of arb balls", pow_arb(xp, yr).str() == (xp ** yr).str())
        ag = acb(arb("0.5"), arb("-1.484888354")) + acb(arb(0, "1e-9"), arb(0, "1e-9"))
        cg = 1 + (1 - ag) - (1 - (ag + acb(0.5)))                       # a ball around 3/2, wide because it ignores the correlation
        zg = acb(arb(arb("12.5").mid(), arb("1e-9")))
        check("numpy mode: gamma and hypgeom_u are the ball methods (c_exact is ignored)",
              gamma(ag).str() == ag.gamma().str() and hypgeom_u(ag, cg, zg, c_exact=arb(3) / 2).str() == zg.hypgeom_u(ag, cg).str())
        set_mode("flint")
        gf, uf = gamma(ag), hypgeom_u(ag, cg, zg, c_exact=arb(3) / 2)
        check("flint mode: gamma and hypgeom_u are detla's, overlap the ball methods, and c_exact replaces the wide ball c",
              gf.str() == detla.gamma(ag).str() and uf.str() == detla.hypgeom_u(ag, arb(3) / 2, zg).str() and gf.overlaps(ag.gamma())
              and uf.overlaps(zg.hypgeom_u(ag, cg)) and uf.real.rad() < 1e-3 * zg.hypgeom_u(ag, cg).real.rad() + 1e-6
              and _raises_value(lambda: hypgeom_u(ag, cg, zg, c_exact=arb(2))))
        set_mode("flint")
        check("flint mode: log and pow_pos are detla's, an acb with the value of a real power, and enclose the ball methods' values",
              log(xp).str() == detla.log(xp).str() and pow_pos(xp, yc).str() == acb(detla.pow_pos(xp, yc)).str()
              and log(xp).overlaps(xp.log()) and pow_pos(xp, yc).overlaps(acb(xp) ** yc)
              and pow_pos(2, -z - acb(0.5)).overlaps(acb(2) ** (-z - acb(0.5))))
        pf = pow_arb(xp, yr)
        check("flint mode: pow_arb is detla's pow_pos, an arb, and encloses the ball power's value",
              isinstance(pf, arb) and pf.str() == detla.pow_pos(xp, yr).str() and pf.overlaps(xp ** yr) and pf.rad() > 0
              and pow_arb(xp, arb(0)).str() == arb(1).str())
        check("flint mode: fcos and flog are detla's cos_mid and log_mid", fcos(0.3) == detla.cos_mid(0.3) and flog(2.8937e29) == detla.log_mid(2.8937e29))
        q, r = qr(A)
        qd, rd = detla.qr_mid(A)
        check("flint mode: the functions are detla's", (q == qd).all() and (norms(A) == detla.norms_mid(A)).all()
              and cexp(z).str() == detla.cexp(z).str() and acos(0.3) == detla.acos_mid(0.3)
              and fpow(0.1, 1.0 / 24) == detla.pow_mid(0.1, 1.0 / 24))
        check("flint mode: spectral_radius is detla's Perron value and agrees with numpy's to 1e-13",
              spectral_radius(P) == detla.perron_mid(P)[0] and abs(spectral_radius(P) / float(max(abs(np.linalg.eigvals(P)))) - 1) < 1e-13)
        check("flint mode differs from numpy mode where detla differs (qr: a different but valid Q)", not (q == q0).all()
              and abs(q @ r - A).max() < 1e-14)
    finally:
        set_mode(old)
    here = os.path.dirname(os.path.abspath(__file__))

    def child(extra_env, code):
        env = dict(os.environ, **extra_env)
        env.pop("DETLA_LA", None) if "DETLA_LA" not in extra_env else None
        return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=here, env=env).stdout.strip()

    set_mode("flint")
    big = rng.normal(size=(40, 40))
    qb, rb = qr(big)
    check("flint mode: la.qr of a 40 x 40 matrix (the size of the M = 5 Lohner basis) is orthogonal and reproduces it",
          abs(qb.T @ qb - np.eye(40)).max() < 1e-14 and abs(qb @ rb - big).max() < 1e-14)
    set_mode(old)
    check("--la=numpy on the command line selects numpy mode and is removed from argv",
          child({}, "import sys; sys.argv += ['--la=numpy', 'x']; import la; print(la.MODE, sys.argv[1:])") == "numpy ['x']")
    check("the command line wins over DETLA_LA", child({"DETLA_LA": "numpy"}, "import sys; sys.argv += ['--la=flint']; import la; print(la.MODE)") == "flint")
    check("DETLA_LA=numpy alone selects numpy mode", child({"DETLA_LA": "numpy"}, "import la; print(la.MODE)") == "numpy")
    check("an unknown mode is refused", "must be flint or numpy" in subprocess.run([sys.executable, "-c", "import sys; sys.argv += ['--la=gpu']; import la"],
          capture_output=True, text=True, cwd=here).stderr)
    offp = child({"DETLA_LA_OFF": "pow"}, "import la; from flint import acb, arb; x = arb(arb('0.7').mid(), arb('1e-9')); y = acb(arb('0.5'), arb('-1.484888354')); print(la.pow_pos(x, y).str() == (acb(x) ** y).str())")
    check("DETLA_LA_OFF=pow sends pow_pos to acb(x) ** y", offp == "True")
    offa = child({"DETLA_LA_OFF": "pow"}, "import la; from flint import arb; x = arb('0.7'); y = arb('0.37'); print(la.pow_arb(x, y).str(60) == (x ** y).str(60))")
    ona = child({}, "import la; from flint import arb; x = arb('0.7'); y = arb('0.37'); print(la.pow_arb(x, y).str(60) == (x ** y).str(60))")
    check("DETLA_LA_OFF=pow sends pow_arb to x ** y (and the default, flint mode, does not give the same string for this ball)",
          offa == "True" and ona == "False")
    off = child({"DETLA_LA_OFF": "cexp"}, "import la; from flint import acb, arb; z = acb(arb('0.3'), arb('1.7')); print(la.cexp(z).str() == z.exp().str())")
    on = child({}, "import la; from flint import acb, arb; z = acb(arb('0.3'), arb('1.7')); print(la.cexp(z).str() == z.exp().str())")
    check("DETLA_LA_OFF=cexp sends cexp to the ball method (and the default does not, for this ball)", off == "True" and on in ("True", "False"))
    pert = child({"DETLA_LA_PERTURB_QR": "1"}, "import la, numpy as np; A = np.eye(3) + 0.1; Q, R = la.qr(A); print(Q[0, 0].hex())")
    plain = child({}, "import la, numpy as np; A = np.eye(3) + 0.1; Q, R = la.qr(A); print(Q[0, 0].hex())")
    check("DETLA_LA_PERTURB_QR=1 changes Q[0, 0] by one ulp", pert != plain and abs(float.fromhex(pert) - float.fromhex(plain)) < 1e-15)
    ok &= guard_tests(check)
    ok &= handler_tests(check)
    ok &= dd_tests(check)
    calls = ("import la; from flint import acb, arb, ctx; ctx.prec = 256; x = arb(arb('0.7').mid(), arb('1e-30')); z = acb(arb('0.3'), arb('1.7')); "
             "a = acb(arb('0.5'), arb('-1.484888354')); c = arb(3) / 2; zz = arb(arb('12.5').mid(), arb('1e-30')); "
             "m = lambda v: acb(v).real.mid().str(90, radius=False) + acb(v).imag.mid().str(90, radius=False); "
             "print([m(la.sin(x)), m(la.cos(x)), m(la.exp(x)), m(la.exp(z)), m(la.cexp(z)), m(la.log(x)), m(la.pow_pos(x, a)), m(la.pow_arb(x, arb('0.37'))), m(la.gamma(a)), "
             "m(la.hypgeom_u(a, c, zz, c_exact=c)), la.fcos(0.3).hex(), la.flog(2.8937e29).hex()])")
    for mode, n in (("flint", "1"), ("numpy", "1"), ("flint", "40"), ("numpy", "40")):
        base = child({"DETLA_LA": mode}, calls)
        bump = child({"DETLA_LA": mode, "DETLA_LA_PERTURB_BALL": n}, calls)
        if mode == "flint":
            check(f"DETLA_LA_PERTURB_BALL={n} changes no result in flint mode (all twelve calls)", base == bump and base.startswith("["))
        else:
            check(f"DETLA_LA_PERTURB_BALL={n} changes every result in numpy mode (all twelve calls: the planted platform switch)",
                  base.startswith("[") and all(u != v for u, v in zip(eval(base), eval(bump))) and len(eval(base)) == 12)
    # N > 1 sets the size: the shift of a ball midpoint is 2^-N of it
    sz = child({"DETLA_LA": "numpy", "DETLA_LA_PERTURB_BALL": "40"},
               "import la; from flint import arb, ctx; ctx.prec = 256; x = arb('0.7'); print(float(((la.exp(x) - x.exp()) / x.exp()).mid()))")
    check("DETLA_LA_PERTURB_BALL=40 shifts a midpoint by 2^-40 of itself", abs(float(sz) / 2.0 ** -40 - 1) < 1e-9)
    # the two stored constants that were libm values: kappa1 / (Z cos kappa) of b5_bounds and log C7 of b7_ift
    import json
    with open(os.path.join(here, "b5_bounds_k0.3_Z0.0085.json")) as fh:
        bb = json.load(fh)[0]
    with open(os.path.join(here, "b7_ift.json")) as fh:
        ift = json.load(fh)
    set_mode("flint")
    n0, ln7 = 0.6 / (0.0085 * fcos(0.3)), flog(ift["C7"])
    check("flint mode: 0.6 / (0.0085 fcos 0.3) is the stored ln_n0_domain and n0exp of b5_bounds, flog(C7) is the stored lnC7 of b7_ift",
          n0 == bb["ln_n0_domain"] == bb["n0exp"] and ln7 == ift["lnC7"])
    check("control: one ulp off the stored constant is not equal to it (the stored check can fail)",
          n0 != math.nextafter(bb["ln_n0_domain"], math.inf) and ln7 != math.nextafter(ift["lnC7"], math.inf))
    set_mode(old)
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def handler_tests(check):
    """a caller that guards its la.inv or la.solve with try/except must catch the refusal too (#1170, review): a nearly singular matrix
    then takes the caller's failure path (b5_bounds, b8m_lc: the float64 candidate is dropped and the arb check goes on) and does not
    abort it. Every such `try` under solver/proof names IllConditioned or a base class, found by walking the sources; b8m_lc's
    contraction_check, on a matrix whose I - A / lam is singular to rounding, returns; the walk with the name removed finds the handler"""
    import ast
    from flint import arb
    here = os.path.dirname(os.path.abspath(__file__))
    good = True

    def calls_la(nodes):
        return any(isinstance(m, ast.Call) and isinstance(m.func, ast.Attribute) and m.func.attr in ("inv", "solve")
                   and isinstance(m.func.value, ast.Name) and m.func.value.id == "la" for n in nodes for m in ast.walk(n))

    def names(t):
        if t is None:
            return {"BaseException"}
        if isinstance(t, ast.Tuple):
            return set().union(*(names(e) for e in t.elts))
        return {t.attr if isinstance(t, ast.Attribute) else getattr(t, "id", "?")}

    def tries(src, fname):
        """[(file:line, caught names)] of every try with handlers whose body calls la.inv or la.solve"""
        return [(f"{fname}:{n.lineno}", set().union(*(names(h.type) for h in n.handlers))) for n in ast.walk(ast.parse(src))
                if isinstance(n, ast.Try) and n.handlers and calls_la(n.body)]

    def catches(caught):
        return bool(caught & {"IllConditioned", "ValueError", "Exception", "BaseException"})

    found = []
    for d, _, fs in os.walk(here):
        for f in fs:
            if f.endswith(".py") and "__pycache__" not in d and f not in ("la.py", "detla.py"):
                found += tries(open(os.path.join(d, f), encoding="utf-8").read(), f)
    miss = [w for w, c in found if not catches(c)]
    good &= bool(found) and not miss
    check(f"every try around la.inv or la.solve ({len(found)}: " + ", ".join(w for w, _ in found) + ") catches IllConditioned" + (f" (not: {miss})" if miss else ""),
          bool(found) and not miss)
    src = open(os.path.join(here, "b8m_lc.py"), encoding="utf-8").read()
    wo = src.replace(", la.IllConditioned", "")
    c = bool(wo != src and [w for w, cc in tries(wo, "b8m_lc.py") if not catches(cc)])
    good &= c
    check("control: b8m_lc.py without the name in its handler is found by the walk", c)
    import b8m_lc
    rows = [("a",), ("b",)]
    M = {r: {c_: arb(1) for c_ in rows} for r in rows}
    M[rows[1]][rows[1]] = arb(1) + arb("1e-12")
    A = np.array([[float(M[c_][r]) for c_ in rows] for r in rows])
    lam = spectral_radius(A)
    B = np.eye(2) - A / lam
    c = other_error(solve, B, np.ones(2)) is IllConditioned
    good &= c
    check("b8m_lc.contraction_check: the matrix I - A / lam (A of spectral radius 2) is refused by la.solve ...", c)
    try:
        rho, theta, v = b8m_lc.contraction_check(rows, rows, M)
        c = abs(rho - 2.0) < 1e-6 and v == {"a": 1.0, "b": 1.0} and theta > 0
    except Exception as e:                                   # the point: nothing escapes
        c = False
        print("   contraction_check raised", type(e).__name__, e)
    good &= c
    check("... and contraction_check goes on with its fallback weights v = 1 (rho 2, theta finite)", c)
    keep = b8m_lc.la.solve

    def boom(*args, **kw):
        raise RuntimeError("an exception the handler does not name")
    b8m_lc.la.solve = boom
    try:
        c = other_error(b8m_lc.contraction_check, rows, rows, M) is RuntimeError
    finally:
        b8m_lc.la.solve = keep
    good &= c
    check("control: an exception that the handler does not name escapes contraction_check, so the check above can fail", c)
    return good


def hilbert(n):
    return np.array([[1.0 / (i + j + 1) for j in range(n)] for i in range(n)])


def guard_tests(check):
    """the conditioning guard (#1167) in both modes: a Hilbert matrix is refused and a well-conditioned one passes with the bits of
    the unguarded call, rtol and noise="mark" act, and the guard blinded (U = 0) lets the Hilbert matrix through, which the test
    for the refusal must catch"""
    global U
    import subprocess
    import tempfile
    good = True

    def sub(name, cond):
        nonlocal good
        good &= bool(cond)
        check(name, cond)

    def refused(f, *args, **kw):
        try:
            f(*args, **kw)
        except IllConditioned:
            return True
        return False

    rng = np.random.default_rng(7)
    H, W = hilbert(10), rng.normal(size=(8, 8)) + 8 * np.eye(8)
    b = rng.normal(size=10)
    old = MODE
    try:
        for mode in ("flint", "numpy"):
            set_mode(mode)
            raw_inv = detla.inv_mid if mode == "flint" else np.linalg.inv
            raw_solve = detla.solve_mid if mode == "flint" else np.linalg.solve
            sub(f"guard, {mode} mode: the Hilbert matrix of order 10 (cond 3.5e13) is refused by inv and by solve",
                refused(inv, H) and refused(solve, H, b) and 1e13 < cond1(H) < 1e14)
            sub(f"guard, {mode} mode: a well-conditioned matrix passes, with the bits of the unguarded call",
                cond1(W) < 100 and (inv(W) == raw_inv(W)).all() and (solve(W, b[:8]) == raw_solve(W, b[:8])).all()
                and type(inv(W)) is np.ndarray)
            sub(f"guard, {mode} mode: rtol asks for less (Hilbert 10 passes at rtol 1e-2) and for more (the well-conditioned matrix fails at rtol 1e-16)",
                (inv(H, rtol=1e-2) == raw_inv(H)).all() and refused(inv, W, rtol=1e-16) and not refused(inv, W, rtol=1e-12))
        set_mode("numpy")
        sub("guard: a matrix with a NaN is refused (numpy mode returns NaN without an error)",
            refused(inv, np.array([[1.0, np.nan], [0.0, 1.0]])))
        set_mode("flint")
        sub("guard: cond1 of the identity is 1 and of diag(1, 1e-6) is 1e6; norm1 is the largest column sum, summed exactly",
            cond1(np.eye(5)) == 1.0 and abs(cond1(np.diag([1.0, 1e-6])) / 1e6 - 1) < 1e-9 and norm1(np.array([[1.0, -2.0], [3.0, 4.0]])) == 6.0
            and norm1(np.array([[1e16], [1.0], [1.0]])) == 1e16 + 2.0 and norm1(np.array([[3 + 4j]])) == 5.0)
        big, small = np.array([[1e200 + 0j]]), np.array([[1e-200 + 0j]])
        naive = lambda z: math.sqrt(z.real * z.real + z.imag * z.imag)
        sub("guard: complex magnitudes do not overflow or underflow: |1e200| and |1e-200| and |(3 + 4j) 1e200| and |(3 + 4j) 1e-200| are exact "
            "to a rounding, cond1 of a 1 x 1 complex matrix of either scale is 1 and inv passes it; the naive sum of squares fails there",
            norm1(big) == 1e200 and norm1(small) == 1e-200 and abs(norm1(np.array([[3e200 + 4e200j]])) / 5e200 - 1) < 4e-16
            and abs(norm1(np.array([[3e-200 + 4e-200j]])) / 5e-200 - 1) < 4e-16 and abs(cond1(big) - 1) < 1e-14 and abs(cond1(small) - 1) < 1e-14
            and (inv(big) == detla.inv_mid(big)).all() and (inv(small) == detla.inv_mid(small)).all()
            and naive(complex(big[0, 0])) == math.inf and naive(complex(small[0, 0])) == 0.0)
        s = 2.0 ** 1023
        H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
        sub("guard: a matrix near the top of the float range (2**1023 [[1, 1], [1, -1]], cond 2, inverse entries 2**-1024) has cond1 2 and passes "
            "inv with the bits of the unguarded call, as its unscaled counterpart does; the plain 1-norm of it overflows",
            norm1(s * H2) == math.inf and abs(cond1(s * H2) - 2) < 1e-12 and abs(cond1(H2) - 2) < 1e-12
            and (inv(s * H2) == detla.inv_mid(s * H2)).all() and inv(s * H2)[0, 0] == 2.0 ** -1024 and (inv(H2) == detla.inv_mid(H2)).all()
            and abs(cond1(H2 / s) - 2) < 1e-12 and inv(H2 / s)[0, 0] == 2.0 ** 1022)
        MARKS.clear()
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            m = inv(H, noise="mark")
            m2 = m * 2.0 + 1.0
        sub("guard: noise='mark' returns the inverse as a Noisy array with its cond, which arithmetic keeps, records the call and warns",
            isinstance(m, Noisy) and (np.asarray(m) == detla.inv_mid(H)).all() and m.cond > 1e13 and isinstance(m2, Noisy) and m2.cond == m.cond
            and len(MARKS) == 1 and MARKS[0][0] == "inv" and "guard_tests" in MARKS[0][3] and len(w) == 1 and "condition number" in str(w[0].message))
        MARKS.clear()
        sub("guard: a noise mode other than raise and mark is a ValueError, and a matrix that is not square is the arithmetic's own error",
            other_error(inv, W, noise="shrug") is ValueError and other_error(inv, np.ones((2, 3))) not in (None, IllConditioned))
        U = 0.0                                              # the control: a blind guard lets the Hilbert matrix through
        blind = not refused(inv, H) and not refused(solve, H, b)
        U = 2.0 ** -53
        sub("control: with U = 0 the guard is blind and the refusal of the Hilbert matrix is not seen (the test above can fail)",
            blind and refused(inv, H))
    finally:
        U = 2.0 ** -53
        set_mode(old)
    with tempfile.TemporaryDirectory() as tmp:
        log = os.path.join(tmp, "cond.log")
        here = os.path.dirname(os.path.abspath(__file__))
        code = "import la, numpy as np; H = la.hilbert(10); X = la.inv(H); Y = la.inv(np.eye(3)); print(type(X).__name__)"
        r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=here, env=dict(os.environ, DETLA_LA_COND_LOG=log))
        lines = open(log, encoding="utf-8").read().splitlines() if os.path.exists(log) else []
        sub("DETLA_LA_COND_LOG records the condition number of each call and refuses nothing",
            r.stdout.strip() == "ndarray" and len(lines) == 2 and lines[0].split("\t")[:2] == ["inv", "10"] and float(lines[0].split("\t")[2]) > 1e13
            and float(lines[1].split("\t")[2]) == 1.0)
    return good


def dd_tests(check):
    """the double-double path against mpmath at 60 digits on planted ill-conditioned problems (Hilbert matrices of order 11 and 12, the
    1-norm condition 1e15 and 4e16; Vandermonde least squares at the 2-norm condition 2e14, 1e16 and 4e17), the old float64 path as the
    control that is off by many orders of magnitude, the guard, and the bits (hex) the cross-platform job hashes. Without multidouble
    the tests are skipped with a notice, unless LA_REQUIRE_DD is set (the CI sets it): then a missing package fails"""
    try:
        multidouble()
        import mpmath as mp
    except ImportError as e:
        if os.environ.get("LA_REQUIRE_DD"):
            check(f"the double-double path is installed (LA_REQUIRE_DD is set): {e}", False)
            return False
        print(f"skip  the double-double tests: {e}")
        return True
    global UDD
    good = True

    def sub(name, cond):
        nonlocal good
        good &= bool(cond)
        check(name, cond)

    mp.mp.dps = 60
    mpm = lambda a: mp.matrix([[mp.mpf(float(x)) for x in row] for row in np.atleast_2d(a)])
    norm1_mp = lambda M: max(sum(abs(M[i, j]) for i in range(M.rows)) for j in range(M.cols))
    rel = lambda x, ref: float(max(abs(mp.mpf(float(a)) - b) for a, b in zip(x, ref)) / max(abs(b) for b in ref))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                          # np.polyfit's RankWarning: the control is meant to be ill-conditioned
        for n in (11, 12):
            H = hilbert(n)
            Hm = mpm(H)
            cond = float(norm1_mp(Hm) * norm1_mp(Hm ** -1))
            ref = mp.lu_solve(Hm, mp.matrix([1] * n))
            Xm, X = Hm ** -1, dd_inv(H)
            e_dd = rel(dd_solve(H, np.ones(n)), ref)
            e_inv = float(max(abs(mp.mpf(float(X[i, j])) - Xm[i, j]) / abs(Xm[i, j]) for i in range(n) for j in range(n)))
            e_np = rel(np.linalg.solve(H, np.ones(n)), ref)
            sub(f"dd_solve of the Hilbert matrix of order {n} (float64 entries, cond_1 {cond:.1e}): {e_dd:.0e} from mpmath, and every entry of "
                f"dd_inv to {e_inv:.0e}; np.linalg.solve {e_np:.0e}", 1e15 < cond < 1e18 and e_dd < 4e-16 and e_inv < 4e-16 and e_np > 1e4 * e_dd)
        t = np.linspace(0.0, 1.0, 40)
        y = np.exp(t)
        for n in (20, 22, 24):
            A = np.vander(t, n, increasing=True)
            Am = mpm(A)
            cond2 = float(mp.svd_r(Am, compute_uv=False)[0] / mp.svd_r(Am, compute_uv=False)[n - 1])
            ref, _ = mp.qr_solve(Am, mp.matrix([mp.mpf(float(v)) for v in y]))
            f = lstsq(A, y)
            e_dd, e_np = rel(f.x, ref), rel(np.linalg.lstsq(A, y, rcond=None)[0], ref)
            e_pf = rel(polyfit(t, y, n - 1)[::-1], ref)
            e_npf = rel(np.polyfit(t, y, n - 1)[::-1], ref)
            sub(f"lstsq and polyfit, Vandermonde 40 x {n} (cond_2 {cond2:.1e}): {e_dd:.0e} and {e_pf:.0e} from mpmath; np.linalg.lstsq {e_np:.0e}, np.polyfit {e_npf:.0e}",
                1e14 < cond2 < 1e18 and e_dd < 1e-15 and e_pf < 1e-15 and e_np > 1e3 * e_dd and e_npf > 1e3 * e_dd)
        A = np.vander(t, 20, increasing=True)
        f = lstsq(A, y)
        Am = mpm(A)
        covm = (Am.T * Am) ** -1
        resm = mp.qr_solve(Am, mp.matrix([mp.mpf(float(v)) for v in y]))[1]
        sub("lstsq's (A^T A)^-1 of the 40 x 20 Vandermonde matrix (cond(A^T A) 5e28, past float64's 1e16 and the SVD route's reach) has the diagonal "
            "to 1e-14 of mpmath's, and its residual b - A x has the norm of mpmath's to 1e-10",
            max(abs(float(f.cov[i, i]) / float(covm[i, i]) - 1) for i in range(20)) < 1e-14
            and abs(float(np.linalg.norm(f.resid)) / float(resm) - 1) < 1e-10)
    H = hilbert(8)
    w_ref = mp.eigsy(mpm(H), eigvals_only=True)
    r = eigh(H, rtol=1.0)
    w_np = np.linalg.eigvalsh(H)
    e_dd = max(float(abs(mp.mpf(float(a)) - b) / b) for a, b in zip(r.w, w_ref))
    e_np = max(float(abs(mp.mpf(float(a)) - b) / b) for a, b in zip(w_np, w_ref))
    sub(f"eigh of the Hilbert matrix of order 8: every eigenvalue to {e_dd:.0e} relative from mpmath (the smallest is 1e-10), and the eigenvectors "
        f"orthonormal; np.linalg.eigvalsh {e_np:.0e}", e_dd < 4e-16 and e_np > 1e-8 and abs(r.v.T @ r.v - np.eye(8)).max() < 1e-15
        and abs(r.v @ np.diag(r.w) @ r.v.T - H).max() < 1e-15)
    sub("eigh's bound n |A| / gap is formed without overflow at the ends of the float range: diag(5e307, 1e308) has the bound 4 (n * scale "
        "would be inf), diag(-1e308, 1e308) has a gap of inf and the bound 0, diag(1e-300, 2e-300) the bound 4; all pass",
        eigh(np.diag([5e307, 1e308])).bound == 4.0 and eigh(np.diag([-1e308, 1e308])).bound == 0.0 and eigh(np.diag([1e-300, 2e-300])).bound == 4.0)
    close = eigh(np.array([[1.0, 1e-20], [1e-20, 1.0]]))
    sub("eigh takes the gap from the double-double eigenvalues: [[1, 1e-20], [1e-20, 1]] has the eigenvalues 1 +- 1e-20, both 1.0 in float64, a gap of 2e-20 "
        "and the bound 1e20 (1e-12 of double-double's accuracy), which passes; a truly repeated eigenvalue (the identity) is still refused",
        (close.w == 1.0).all() and 0.9e20 < close.bound < 1.1e20 and other_error(eigh, np.eye(2)) is IllConditioned)
    sub("the guard refuses what double-double cannot keep: the diagonal matrix of 1 and 1e-26 (cond 1e26, cond * 2**-106 = 1e-6) at the default "
        "rtol and passes it at rtol 1e-5; the dependent columns of lstsq (cond 5e31, no convergence) are refused even at rtol inf",
        other_error(dd_inv, np.diag([1.0, 1e-26])) is IllConditioned and np.allclose(dd_inv(np.diag([1.0, 1e-26]), rtol=1e-5), np.diag([1.0, 1e26]), rtol=4e-16, atol=0)
        and other_error(lstsq, np.ones((5, 2)), np.arange(5.0), rtol=math.inf) is IllConditioned)
    UDD = 0.0                                                   # the control: a blind guard lets cond 1e26 through
    try:
        blind = other_error(dd_inv, np.diag([1.0, 1e-26])) is None
    finally:
        UDD = 2.0 ** -106
    sub("control: with the unit roundoff set to 0 the guard is blind to cond 1e26 and the refusal above is not seen (it can fail)", blind)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        MARKS.clear()
        m = dd_inv(np.diag([1.0, 1e-26]), noise="mark")
    sub("noise='mark' returns the inverse as a Noisy array with its cond, records the call and warns", isinstance(m, Noisy) and m.cond > 1e25
        and len(MARKS) == 1 and MARKS[0][0] == "dd_inv" and len(w) == 1)
    MARKS.clear()
    sub("eigh refuses a repeated eigenvalue (gap 0, the eigenvectors are not determined) and accepts it at rtol inf",
        other_error(eigh, np.eye(3)) is IllConditioned and (eigh(np.eye(3), rtol=math.inf).w == 1.0).all())
    return good


def other_error(f, *args, **kw):
    """the class of the exception that a call raises, or None if it does not raise (IllConditioned is its own class)"""
    try:
        f(*args, **kw)
    except Exception as e:                                   # any: the point is what the guard did not turn into IllConditioned
        return type(e)
    return None


if __name__ == "__main__" and "--selftest" in sys.argv:
    sys.exit(selftest())
