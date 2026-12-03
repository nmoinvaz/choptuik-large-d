#!/usr/bin/env python3
"""Audit of the platform-dependent float calls on a certificate's path (#1159, step 1).

The certificates take a few float64 choices from LAPACK, BLAS and libm (QR bases, inverses, solves, norms, transcendentals).
They do not affect validity but they change the numbers, and they differ by platform. This tool finds every such call.

    python3 detla_audit.py [--log=PREFIX] [--perturb=NAME:N] [--drop=NAME] -- script.py args...
        runs script.py as __main__ under wrappers on numpy (np.linalg, reductions, ufuncs, np.dot ...), scipy.linalg, math and
        cmath, and writes
          PREFIX.log.tsv         one record per call: seq, site (file:line:function), function, input hash, output hash
          PREFIX.sites.tsv       per site and function: calls, distinct outputs
          PREFIX.monitor.tsv     the same sites found by the interpreter's call monitoring (sys.monitoring), a second means
          PREFIX.unwrapped.tsv   monitoring sites the wrappers did not see (ndarray methods, names imported before the install)
          PREFIX.static.tsv      `@` and `**` with a non-integer exponent, in functions that ran
    python3 detla_audit.py compare A.log.tsv B.log.tsv
        a SOURCE is a call (matched by site, function and occurrence) whose input hashes are equal and whose output hashes
        differ; a call with other inputs is downstream of one. Prints the sources in call order and the first differing record.
    python3 detla_audit.py inventory [--ran=A_box.sites.tsv,...] entry.py ...
        static inventory of every call to the wrapped numpy/scipy/math/cmath functions, `.dot`, `@` and `**` with a
        non-integer exponent in the entry scripts and in the solver/proof modules they import (transitively), with the sites
        the given logged runs exercised marked "ran"; prints TSV: file, line, function, kind, snippet, ran
    python3 detla_audit.py selftest
        the controls of the tool itself: a perturbed run differs, a dropped wrapper is reported unwrapped, a run against
        itself has no source, a planted source is found.

    --perturb=qr:3   flips the last bit of the first entry of the 3rd np.linalg.qr output (the run's output must then change)
    --drop=numpy.linalg.inv   does not wrap that function (the monitoring pass must then report its sites as unwrapped)
    --wrap=validated_int:qr_pivot,certify_M2_lohner:LohnerM2.step
        also logs those repository functions and methods (module:name or module:Class.name), hashing flint balls, matrices
        and the state of a Lohner object (c, Q, q, var, w2) exactly, by mantissa and exponent: the first call whose input
        state is equal and whose output state differs is where an unlogged platform dependence enters
    --trace=certify_M2_lohner:LohnerM2.step:484
        for the N-th call (from 0) of that wrapped function, logs every repository function called inside it, with the exact
        hash of its arguments on entry and of its return value, to PREFIX.trace.tsv (depth, function, file:line, in, out,
        ctx.prec/ctx.cap on entry, the same on return) in the order the calls return. Two platforms' traces agree until the innermost function whose arguments are equal
        and whose return value differs: that function contains the platform dependence.
    --dump=numpy.argsort,numpy.linalg.norm   writes PREFIX.dump.tsv: for every call of those functions the call's record
        number, function and its arguments as raw bits (float64 arrays as hex words, so that NaN signs and -0.0 show)
    --standin=certify_M_sys:LegM.xi,certify_M_sys:LegM.__init__,lemma6_usys_M:UArc.xi,lemma6_usys_M:URay.__init__
        repository-level stand-ins: those methods with detla.cexp (a ball exp that is the same on every platform) in place of
        arb's own, which differs between arm64 and x86-64 for wide balls
    --standin=numpy.linalg.qr,numpy.argsort,numpy.linalg.eig,math.acos
        replaces those functions, for the whole run, by deterministic versions on FLINT at 212 bits (below), so that a logged
        run on another platform can show whether the sources listed are all there are. Audit only: the stand-ins cover just
        the uses on the certificates' path (qr of a 2-D array, argsort of a 1-D array, the dominant eigenpair of a positive
        matrix, acos of a float) and raise on anything else.

Calls whose caller is outside the repository (numpy's own internals) are not logged. Only calls from files of this
repository are. Operators other than `@` and `**` are IEEE-exact on float64 and are not logged.
"""
import ast
import cmath
import collections
import hashlib
import math
import os
import runpy
import struct
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))

# ufuncs and math functions whose results IEEE 754 fixes, so no platform differs
EXACT_UFUNCS = {"add", "subtract", "multiply", "divide", "true_divide", "negative", "positive", "absolute", "fabs", "square",
                "reciprocal", "sqrt", "floor", "ceil", "rint", "trunc", "copysign", "sign", "maximum", "minimum", "fmax", "fmin",
                "greater", "greater_equal", "less", "less_equal", "equal", "not_equal", "logical_and", "logical_or",
                "logical_not", "logical_xor", "isnan", "isinf", "isfinite", "signbit", "ldexp", "frexp", "conjugate", "real",
                "imag", "floor_divide", "remainder", "mod", "fmod", "bitwise_and", "bitwise_or", "invert", "left_shift",
                "right_shift", "heaviside", "spacing", "nextafter"}
EXACT_MATH = {"sqrt", "floor", "ceil", "fabs", "copysign", "isnan", "isinf", "isfinite", "fmod", "fsum", "ldexp", "frexp",
              "trunc", "isclose", "comb", "perm", "factorial", "gcd", "lcm", "isqrt", "modf", "remainder", "nextafter", "ulp"}
LIBM_UFUNCS = ["sin", "cos", "tan", "arcsin", "arccos", "arctan", "arctan2", "sinh", "cosh", "tanh", "arcsinh", "arccosh",
               "arctanh", "exp", "exp2", "expm1", "log", "log2", "log10", "log1p", "power", "float_power", "hypot", "cbrt",
               "logaddexp", "logaddexp2", "deg2rad", "rad2deg", "degrees", "radians"]
NP_FUNCS = ["dot", "matmul", "vdot", "inner", "outer", "einsum", "tensordot", "trace", "sum", "prod", "mean", "std", "var",
            "cumsum", "cumprod", "average", "median", "argsort", "sort", "lexsort", "convolve", "correlate", "polyval",
            "polyfit", "roots", "interp", "trapezoid", "trapz", "cross", "kron", "linspace", "logspace", "geomspace", "nansum",
            "nanmean", "cov", "corrcoef", "diff", "gradient", "unwrap", "angle", "abs"]
NP_LINALG = ["qr", "inv", "solve", "norm", "eig", "eigvals", "eigh", "eigvalsh", "svd", "det", "slogdet", "lstsq", "pinv",
             "cholesky", "matrix_rank", "cond", "matrix_power", "multi_dot", "tensorsolve", "tensorinv", "vector_norm",
             "matrix_norm", "vecdot", "matmul", "outer", "cross", "diagonal", "trace", "svdvals"]
SCIPY_LINALG = ["qr", "lu", "lu_factor", "lu_solve", "solve", "inv", "eig", "eigh", "svd", "expm", "schur", "cholesky",
                "solve_triangular", "norm", "det", "lstsq", "pinv", "qz", "hessenberg"]
MATH_NAMES = [n for n in dir(math) if not n.startswith("_") and callable(getattr(math, n)) and n not in EXACT_MATH]
CMATH_NAMES = [n for n in dir(cmath) if not n.startswith("_") and callable(getattr(cmath, n))
               and n not in {"isnan", "isinf", "isfinite", "isclose", "phase", "polar", "rect"}]
METHODS = {"dot", "sum", "prod", "mean", "std", "var", "cumsum", "cumprod", "trace", "argsort", "sort", "round", "clip",
           "__matmul__", "__rmatmul__", "__pow__", "__rpow__", "conj"}
METHODS -= {"clip", "conj", "round"}


def hv(x, d=0):
    """bytes that identify x up to the bit, for arrays, numpy scalars, floats, complex, ints, strings and tuples of them"""
    if isinstance(x, np.ndarray):
        if x.dtype == object:
            return b"obj"
        return b"A" + x.dtype.str.encode() + repr(x.shape).encode() + np.ascontiguousarray(x).tobytes()
    if isinstance(x, np.generic):
        return b"G" + x.dtype.str.encode() + x.tobytes()
    if isinstance(x, float):
        return b"f" + struct.pack("<d", x)
    if isinstance(x, complex):
        return b"c" + struct.pack("<dd", x.real, x.imag)
    if isinstance(x, (bool, int, str, bytes, type(None))):
        return repr(x).encode()
    if isinstance(x, (tuple, list)) and d < 4:
        return b"(" + b",".join(hv(v, d + 1) for v in x) + b")"
    if isinstance(x, dict) and d < 3:
        return b"{" + b",".join(repr(k).encode() + b":" + hv(v, d + 1) for k, v in sorted(x.items(), key=repr)) + b"}"
    fb = _flint_bytes(x)
    if fb is not None:
        return fb
    gb = _generic_bytes(x, d)
    if gb is not None:
        return gb
    return b"O" + type(x).__name__.encode()      # arb, acb and other objects: not a float choice


def digest(args, kwargs):
    h = hashlib.sha256()
    for a in args:
        h.update(hv(a)); h.update(b"|")
    for k in sorted(kwargs):
        h.update(k.encode() + b"=" + hv(kwargs[k]) + b"|")
    return h.hexdigest()[:12]


def digest_out(r):
    return hashlib.sha256(hv(r)).hexdigest()[:12]


class Log:
    def __init__(self):
        self.records = []                      # (seq, site, fn, in, out)
        self.names = {}                        # id(wrapper) -> name
        self.counts = collections.Counter()
        self.perturb = None                    # (name, n)
        self.seen = collections.Counter()
        self.sites = set()
        self.mon = collections.Counter()       # (file, line, func, kind, callable name) -> hits
        self.executed = set()                  # (file, firstlineno) of functions that ran
        self.busy = False
        self.traces = []                       # the traced call's rows
        self.dump = ()                         # names whose arguments are written out raw
        self.dumped = []                       # (record number, name, bits of the arguments)


LOG = Log()


def bits(x, d=0):
    """the argument as raw bits: float64 arrays as hex words, floats as hex, ints and strings as repr"""
    if isinstance(x, np.ndarray) and x.dtype != object:
        a = np.ascontiguousarray(x)
        w = a.view(np.uint64).reshape(-1) if a.dtype in (np.float64, np.complex128) else a.reshape(-1)
        return f"{a.dtype.str}{list(a.shape)}:" + ",".join(f"{int(v):x}" for v in w)
    if isinstance(x, float):
        return "f:" + struct.pack(">d", x).hex()
    if isinstance(x, (tuple, list)) and d < 2:
        return "(" + ";".join(bits(v, d + 1) for v in x) + ")"
    return repr(x)[:60]


STATE_ATTRS = ("c", "Q", "q", "var", "w2")


def _generic_bytes(x, d):
    """a repository object (not a flint ball, not a number): its public non-callable attributes, two levels deep"""
    cls = type(x)
    mod = getattr(cls, "__module__", "") or ""
    mf = getattr(sys.modules.get(mod), "__file__", None) or ""
    if d > 2 or not in_repo(mf) or not hasattr(x, "__dict__"):
        return None
    items = [(k, v) for k, v in sorted(vars(x).items()) if not k.startswith("_") and not callable(v)]
    return b"G" + cls.__name__.encode() + b"{" + b",".join(k.encode() + b"=" + hv(v, d + 1) for k, v in items) + b"}"


def _flint_bytes(x):
    """exact bytes of a flint ball, complex ball, matrix of them, or a Lohner object's state; None if x is none of these"""
    import flint
    if isinstance(x, flint.arb):
        m, e = x.mid().man_exp()
        r, re_ = x.rad().mid().man_exp() if x.rad() != 0 else (0, 0)
        return f"a{int(m)}e{int(e)}r{int(r)}e{int(re_)}".encode()
    if isinstance(x, flint.acb):
        return b"c(" + _flint_bytes(x.real) + b"," + _flint_bytes(x.imag) + b")"
    if isinstance(x, (flint.arb_mat, flint.acb_mat)):
        return b"M" + b",".join(_flint_bytes(x[i, j]) for i in range(x.nrows()) for j in range(x.ncols()))
    if isinstance(x, (flint.arb_poly, flint.acb_poly)):
        return b"P" + b",".join(_flint_bytes(c) for c in x.coeffs())
    if isinstance(x, (flint.arb_series, flint.acb_series)):
        return b"R" + b",".join(_flint_bytes(c) for c in x.coeffs()) + repr(x.prec).encode()
    if hasattr(x, "Q") and hasattr(x, "q"):
        return b"S" + b"|".join(hv([getattr(x, a, None)]) for a in STATE_ATTRS if hasattr(x, a))
    return None


def site_of(frame):
    f = frame.f_code.co_filename
    return f"{rel(f)}:{frame.f_lineno}:{frame.f_code.co_name}"


ROOTS = [REPO] + [r for r in os.environ.get("DETLA_ROOT", "").split(os.pathsep) if r]     # DETLA_ROOT: the selftest's directory


def rel(path):
    """the path relative to the repository, with forward slashes on every platform (so that logs compare across them)"""
    return os.path.relpath(path, REPO).replace(os.sep, "/")


def in_repo(path):
    if path.startswith("<"):
        return False
    path = os.path.abspath(path)
    return (any(path.startswith(r + os.sep) for r in ROOTS) and "site-packages" not in path
            and path != os.path.abspath(__file__))


def flip(r):
    """the same output with the last mantissa bit of the first float of the first array flipped"""
    def one(a):
        a = np.array(a, copy=True, order="C")
        a.reshape(-1).view(np.uint64)[0] ^= 1          # float64 and complex128 (the real part)
        return a
    if isinstance(r, tuple):
        return type(r)(one(r[0]), *r[1:]) if hasattr(r, "_fields") else (one(r[0]),) + tuple(r[1:])
    return one(r)


TRACE = {}                     # name -> N: trace inside the N-th call of that wrapped function
CALLS = collections.Counter()


def traced(orig, args, kwargs):
    """run orig under a profile hook that records every repository function called in it"""
    from flint import ctx as _ctx
    stack, rows = [], []

    def prof(frame, event, arg):
        co = frame.f_code
        if not in_repo(co.co_filename):
            return
        if event == "call":
            n = co.co_argcount + co.co_kwonlyargcount
            names = co.co_varnames[:n]
            stack.append((len(rows), co.co_name, f"{rel(co.co_filename)}:{co.co_firstlineno}",
                          hashlib.sha256(hv([frame.f_locals.get(k) for k in names])).hexdigest()[:12],
                          f"{_ctx.prec}/{_ctx.cap}"))
        elif event == "return" and stack:
            _, nm, loc, hin, pc = stack.pop()
            rows.append((len(stack), nm, loc, hin, hashlib.sha256(hv(arg)).hexdigest()[:12], pc, f"{_ctx.prec}/{_ctx.cap}"))

    sys.setprofile(prof)
    try:
        r = orig(*args, **kwargs)
    finally:
        sys.setprofile(None)
    LOG.traces.append(rows)
    return r


def logged_call(orig, name, caller, args, kwargs):
    repo_fn = ":" in name                                  # a wrapped repository function: its inner calls are logged too
    if (LOG.busy and not repo_fn) or not in_repo(caller.f_code.co_filename):
        return orig(*args, **kwargs)
    was_busy = LOG.busy
    LOG.busy = not repo_fn or was_busy
    try:
        hin = digest(args, kwargs)
        if name in LOG.dump:
            LOG.dumped.append((len(LOG.records), name, bits(list(args))))
        if repo_fn:
            CALLS[name] += 1
        if repo_fn and name in TRACE and CALLS[name] - 1 == TRACE[name]:
            r = traced(orig, args, kwargs)
        else:
            r = orig(*args, **kwargs)
        if LOG.perturb and LOG.perturb[0] == name.split(".")[-1]:
            LOG.seen[name] += 1
            if LOG.seen[name] == LOG.perturb[1]:
                r = flip(r)
        site = site_of(caller)
        if repo_fn and args and hasattr(args[0], "Q") and hasattr(args[0], "q"):
            hout = hashlib.sha256(hv(r) + b"|" + hv(args[0])).hexdigest()[:12]      # the object's state after the call
        else:
            hout = digest_out(r)
        LOG.records.append((len(LOG.records), site, name, hin, hout))
    finally:
        LOG.busy = was_busy
    return r


def make_wrapper(orig, name):
    def wrapper(*args, **kwargs):
        return logged_call(orig, name, sys._getframe(1), args, kwargs)
    wrapper.__name__ = getattr(orig, "__name__", name)
    wrapper._detla_name = name
    wrapper._detla_orig = orig
    return wrapper


class WrappedUfunc:
    """a ufunc that logs its calls; its methods (reduce, accumulate, at, outer) are the original's"""
    def __init__(self, orig, name):
        self._orig = orig
        self._detla_name = name

    def __call__(self, *a, **k):
        return logged_call(self._orig, self._detla_name, sys._getframe(1), a, k)

    def __getattr__(self, n):
        return getattr(self._orig, n)


# ---- stand-ins: deterministic, on FLINT at 212 bits, rounded to float64 by float() (nearest) -------------------------

PREC = 212


def _flint():
    import flint
    return flint


def standin_argsort(a, *args, **kwargs):
    a = np.asarray(a)
    if a.ndim != 1 or args or kwargs.get("axis", -1) not in (-1, 0) or np.isnan(a).any():
        raise NotImplementedError("stand-in argsort: 1-D arrays without NaN only")
    return np.array(sorted(range(len(a)), key=lambda i: (a[i], i)), dtype=np.intp)       # stable: ties by index


def standin_acos(x):
    fl = _flint()
    with fl.ctx.workprec(PREC):
        return float(fl.arb(x).acos())


def standin_qr(a, mode="reduced"):
    """Q, R of a 2-D array by Gram-Schmidt with one reorthogonalization, in acb at 212 bits; R has a positive diagonal"""
    fl = _flint()
    a = np.asarray(a)
    if a.ndim != 2 or mode != "reduced" or a.shape[0] < a.shape[1]:
        raise NotImplementedError("stand-in qr: reduced mode of a tall or square 2-D array only")
    m, n = a.shape
    cplx = np.iscomplexobj(a)
    with fl.ctx.workprec(PREC):
        cols = [[fl.acb(complex(a[i, j])) for i in range(m)] for j in range(n)]
        Q, R = [], [[fl.acb(0)] * n for _ in range(n)]
        for j in range(n):
            v = list(cols[j])
            for _ in range(2):
                for i, q in enumerate(Q):
                    h = sum((q[k].conjugate() * v[k] for k in range(m)), fl.acb(0))
                    R[i][j] = R[i][j] + h
                    v = [v[k] - h * q[k] for k in range(m)]
            nrm = sum((x.real * x.real + x.imag * x.imag for x in v), fl.arb(0)).sqrt()
            if not nrm > fl.arb("1e-150"):
                raise ValueError("stand-in qr: a column is numerically dependent on the earlier ones")
            R[j][j] = fl.acb(nrm)
            Q.append([x / nrm for x in v])
        def out(z):
            return complex(z.real.mid()) if False else complex(float(z.real), float(z.imag))
        Qn = np.array([[out(Q[j][i]) for j in range(n)] for i in range(m)])
        Rn = np.array([[out(R[i][j]) for j in range(n)] for i in range(n)])
    return (Qn, Rn) if cplx else (Qn.real.copy(), Rn.real.copy())


def standin_eig(a):
    """the dominant eigenpair of a matrix with positive entries (Perron): power iteration in arb at 212 bits until the
    unit-norm vector moves by less than 1e-45. Returns (values, vectors) with the pair in column 0 and zeros elsewhere, which
    is all the callers read (argmax of the real parts, then that column)."""
    fl = _flint()
    a = np.asarray(a)
    if a.ndim != 2 or a.shape[0] != a.shape[1] or not (a > 0).all() or np.iscomplexobj(a):
        raise NotImplementedError("stand-in eig: a real square matrix with positive entries only")
    n = a.shape[0]
    with fl.ctx.workprec(PREC):
        L = fl.arb_mat([[fl.arb(float(a[i, j])) for j in range(n)] for i in range(n)])
        v = fl.arb_mat([[fl.arb(1)] for _ in range(n)])
        for it in range(200000):
            w = L * v
            nrm = sum((w[i, 0] * w[i, 0] for i in range(n)), fl.arb(0)).sqrt()
            w = fl.arb_mat([[fl.arb((w[i, 0] / nrm).mid())] for i in range(n)])      # midpoints: the radii would grow
            d = max(float(abs(w[i, 0] - v[i, 0]).mid()) for i in range(n))
            v = w
            if d < 1e-45:
                break
        else:
            raise ValueError("stand-in eig: no convergence")
        Lv = L * v
        lam = sum((v[i, 0] * Lv[i, 0] for i in range(n)), fl.arb(0))
        vals = np.zeros(n); vecs = np.zeros((n, n))
        vals[0] = float(lam)
        for i in range(n):
            vecs[i, 0] = float(v[i, 0])
    return vals, vecs


def standin_legm_init(self, kind, r0, r1, phi0):
    """certify_M_sys.LegM.__init__ with detla.cexp for u = exp(i phi0): a ball exp that is the same on every platform"""
    import detla
    from flint import acb, arb
    self.kind, self.r0, self.r1, self.phi0 = kind, arb(r0), arb(r1), arb(phi0)
    self.u = detla.cexp(acb(0, 1) * self.phi0) if kind == "ray" else acb(1)


def standin_legm_xi(self, t):
    """certify_M_sys.LegM.xi with detla.cexp: the arc's r1 exp(i phi0 (1 - t)) for a ball t, identical on every platform"""
    import detla
    from flint import acb
    if self.kind in ("ray", "real"):
        return (acb(self.r0) + acb(self.r1 - self.r0) * t) * self.u
    return acb(self.r1) * detla.cexp(acb(0, 1) * self.phi0 * (1 - t))


def standin_uarc_xi(self, t):
    """lemma6_usys_M.UArc.xi with detla.cexp"""
    import detla
    from flint import acb
    return acb(self.rho) * detla.cexp(acb(0, 1) * (self.pa + self.dp * t))


def standin_uray_init(self, ra, rb, phi=None):
    """lemma6_usys_M.URay.__init__ with detla.cexp for e = exp(i phi)"""
    import importlib
    import detla
    from flint import acb, arb
    UM = importlib.import_module("lemma6_usys_M")
    self.ra, self.rb = arb(ra), arb(rb)
    self.e = detla.cexp(acb(0, 1) * (-UM.PHI_U if phi is None else arb(phi)))


STANDINS_REPO = {"certify_M_sys:LegM.xi": standin_legm_xi, "certify_M_sys:LegM.__init__": standin_legm_init,
                 "lemma6_usys_M:UArc.xi": standin_uarc_xi, "lemma6_usys_M:URay.__init__": standin_uray_init}


STANDINS = {"numpy.argsort": standin_argsort, "math.acos": standin_acos, "numpy.linalg.qr": standin_qr,
            "numpy.linalg.eig": standin_eig}


def wrap_repo(specs):
    """wrap repository functions and methods named module:name or module:Class.name (the audit's --wrap)"""
    import importlib
    done = []
    for spec in specs:
        mod, _, attr = spec.partition(":")
        m = importlib.import_module(mod)
        owner, _, last = attr.rpartition(".")
        obj = getattr(m, owner) if owner else m
        o = getattr(obj, last)
        setattr(obj, last, make_wrapper(o, spec))
        done.append(spec)
    return done


def install(drop=(), standin=()):
    done = []

    def put(mod, attr, name):
        if name in drop or not hasattr(mod, attr):
            return
        o = STANDINS[name] if name in standin else getattr(mod, attr)
        if isinstance(o, np.ufunc):
            w = WrappedUfunc(o, name)
        elif callable(o):
            w = make_wrapper(o, name)
        else:
            return
        setattr(mod, attr, w)
        done.append(name)

    for n in LIBM_UFUNCS:
        put(np, n, f"numpy.{n}")
    for n in NP_FUNCS:
        put(np, n, f"numpy.{n}")
    for n in NP_LINALG:
        put(np.linalg, n, f"numpy.linalg.{n}")
    for n in MATH_NAMES:
        put(math, n, f"math.{n}")
    for n in CMATH_NAMES:
        put(cmath, n, f"cmath.{n}")
    try:
        import scipy.linalg as sl
        for n in SCIPY_LINALG:
            put(sl, n, f"scipy.linalg.{n}")
    except ImportError:
        pass
    return done


# ---- the second means: the interpreter's call monitoring ------------------------------------------------------------

def classify(c, arg0):
    """(kind, name) of a callable from solver code that can carry a platform difference, else None"""
    if hasattr(c, "_detla_name"):
        return ("wrapped", c._detla_name)
    if isinstance(c, np.ufunc):
        return None if c.__name__ in EXACT_UFUNCS else ("ufunc", c.__name__)
    n = getattr(c, "__name__", "")
    obj = getattr(c, "__self__", None)
    cls = getattr(c, "__objclass__", None)
    if isinstance(obj, (np.ndarray, np.generic)) or (cls is not None and issubclass(cls, (np.ndarray, np.generic))):
        return ("method", n) if n in METHODS else None
    mod = getattr(c, "__module__", "") or ""
    if mod in ("math", "cmath"):
        return None if (mod == "math" and n in EXACT_MATH) else ("libm", f"{mod}.{n}")
    if mod.startswith("numpy") or mod.startswith("scipy"):
        sensitive = (mod.startswith("numpy.linalg") or mod.startswith("numpy.fft") or mod.startswith("scipy")
                     or n in NP_FUNCS or n in LIBM_UFUNCS or n in NP_LINALG)
        return ("numpy", f"{mod}.{n}") if sensitive else None
    return None


def start_monitor():
    mon = sys.monitoring
    tool = mon.PROFILER_ID
    mon.use_tool_id(tool, "detla_audit")
    cache = {}

    def lineno(code, off):
        k = (code, off)
        if k not in cache:
            pos = list(code.co_positions())
            cache[k] = pos[off // 2][0] if off // 2 < len(pos) else 0
        return cache[k]

    def on_call(code, off, callable_, arg0):
        if not in_repo(code.co_filename):
            return mon.DISABLE
        cl = classify(callable_, arg0)
        if cl is None:
            return mon.DISABLE if type(callable_).__name__ in ("function", "type", "method", "builtin_function_or_method",
                                                              "method_descriptor") else None
        LOG.mon[(rel(code.co_filename), lineno(code, off), code.co_name, cl[0], cl[1])] += 1
        return None

    def on_start(code, off):
        if in_repo(code.co_filename):
            LOG.executed.add((code.co_filename, code.co_firstlineno))
        return mon.DISABLE

    mon.register_callback(tool, mon.events.CALL, on_call)
    mon.register_callback(tool, mon.events.PY_START, on_start)
    mon.set_events(tool, mon.events.CALL | mon.events.PY_START)
    return tool


def stop_monitor(tool):
    sys.monitoring.set_events(tool, 0)
    sys.monitoring.free_tool_id(tool)


# ---- the static scan -------------------------------------------------------------------------------------------------

def static_scan():
    rows = []
    trees = {}
    for path, first in sorted(LOG.executed):
        if path not in trees:
            try:
                trees[path] = ast.parse(open(path, encoding="utf-8").read())
            except (OSError, SyntaxError):
                trees[path] = None
        tree = trees[path]
        if tree is None:
            continue
        for fn in ast.walk(tree):
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)) and fn.lineno == first:
                for nd in ast.walk(fn):
                    kind = None
                    if isinstance(nd, ast.BinOp) and isinstance(nd.op, ast.MatMult):
                        kind = "@"
                    elif isinstance(nd, ast.BinOp) and isinstance(nd.op, ast.Pow):
                        e = nd.right
                        if not (isinstance(e, ast.Constant) and isinstance(e.value, int)) and not (
                                isinstance(e, ast.UnaryOp) and isinstance(e.operand, ast.Constant) and isinstance(e.operand.value, int)):
                            kind = "**"
                    elif isinstance(nd, ast.Call) and isinstance(nd.func, ast.Name) and nd.func.id == "pow":
                        kind = "pow()"
                    if kind:
                        rows.append((rel(path), nd.lineno, getattr(fn, "name", "<lambda>"), kind,
                                     ast.unparse(nd)[:80]))
    return sorted(set(rows))


# ---- running and reporting -----------------------------------------------------------------------------------------

def write_reports(prefix):
    with open(prefix + ".log.tsv", "w", newline="\n") as f:
        for r in LOG.records:
            f.write("\t".join(map(str, r)) + "\n")
    if LOG.traces:
        with open(prefix + ".trace.tsv", "w", newline="\n") as f:
            for i, r in enumerate(LOG.traces[0]):
                f.write("\t".join(map(str, (i,) + r)) + "\n")
    if LOG.dump:
        with open(prefix + ".dump.tsv", "w", newline="\n") as f:
            for r in LOG.dumped:
                f.write("\t".join(map(str, r)) + "\n")
    agg = collections.defaultdict(lambda: [0, set()])
    for _, site, fn, _, out in LOG.records:
        a = agg[(site, fn)]
        a[0] += 1
        a[1].add(out)
    with open(prefix + ".sites.tsv", "w", newline="\n") as f:
        for (site, fn), (n, outs) in sorted(agg.items()):
            f.write(f"{site}\t{fn}\t{n}\t{len(outs)}\n")
    with open(prefix + ".monitor.tsv", "w", newline="\n") as f:
        for (fl, ln, func, kind, name), n in sorted(LOG.mon.items()):
            f.write(f"{fl}:{ln}:{func}\t{kind}\t{name}\t{n}\n")
    covered = {(s.rsplit(":", 2)[0], int(s.rsplit(":", 2)[1]), fn.split(".")[-1]) for (s, fn) in agg}
    unw = [(k, n) for k, n in sorted(LOG.mon.items())
           if k[3] != "wrapped" and (k[3] == "method" or (k[0], k[1], k[4].split(".")[-1]) not in covered)]
    with open(prefix + ".unwrapped.tsv", "w", newline="\n") as f:
        for (fl, ln, func, kind, name), n in unw:
            f.write(f"{fl}:{ln}:{func}\t{kind}\t{name}\t{n}\n")
    st = static_scan()
    with open(prefix + ".static.tsv", "w", newline="\n") as f:
        for r in st:
            f.write("\t".join(map(str, r)) + "\n")
    return len(LOG.records), len(agg), len(LOG.mon), len(unw), len(st)


def run(argv):
    prefix, drop, perturb, standin, dump, wrap = "detla_audit", [], None, [], [], []
    i = 0
    while i < len(argv) and argv[i] != "--":
        a = argv[i]
        if a.startswith("--log="):
            prefix = a[6:]
        elif a.startswith("--drop="):
            drop.append(a[7:])
        elif a.startswith("--trace="):
            spec, _, n = a[8:].rpartition(":")
            TRACE[spec] = int(n)
        elif a.startswith("--wrap="):
            wrap = [x for x in a[7:].split(",") if x]
        elif a.startswith("--dump="):
            dump = [x for x in a[7:].split(",") if x]
        elif a.startswith("--standin="):
            standin = [x for x in a[10:].split(",") if x]
            for x in standin:
                if x not in STANDINS and x not in STANDINS_REPO:
                    raise SystemExit(f"no stand-in for {x}; have {sorted(STANDINS) + sorted(STANDINS_REPO)}")
        elif a.startswith("--perturb="):
            n, k = a[10:].split(":")
            perturb = (n, int(k))
        else:
            raise SystemExit(f"unknown option {a}")
        i += 1
    script = argv[i + 1:]
    if not script:
        raise SystemExit(__doc__)
    LOG.perturb = perturb
    LOG.dump = tuple(dump)
    sys.path.insert(0, os.path.dirname(os.path.abspath(script[0])))
    wrapped = install(drop, [x for x in standin if x not in STANDINS_REPO])
    import importlib
    for x in standin:                                      # repository-level stand-ins: replace a method of a class
        if x in STANDINS_REPO:
            mod, _, attr = x.partition(":")
            owner, _, last = attr.rpartition(".")
            setattr(getattr(importlib.import_module(mod), owner), last, STANDINS_REPO[x])
    wrapped += wrap_repo(wrap)
    tool = start_monitor()
    sys.argv = script
    rc = 0
    try:
        runpy.run_path(os.path.abspath(script[0]), run_name="__main__")
    except SystemExit as e:
        rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
    finally:
        stop_monitor(tool)
        n, ns, nm, nu, nst = write_reports(prefix)
        print(f"detla_audit: {len(wrapped)} functions wrapped; {n} calls at {ns} (site, function) pairs; monitoring found "
              f"{nm} sites, {nu} not wrapped; static scan {nst} operator sites; files {prefix}.*.tsv", file=sys.stderr)
    return rc


RECEIVERS = {"np", "numpy", "math", "cmath", "sl", "scipy", "linalg", "la", "spl"}


def inventory(entries, ran=()):
    names = set(LIBM_UFUNCS) | set(NP_FUNCS) | set(NP_LINALG) | set(SCIPY_LINALG) | set(MATH_NAMES) | set(CMATH_NAMES)
    ran_sites = set()
    for path in ran:
        for line in open(path):
            site = line.split("\t")[0]
            f, ln, _ = site.rsplit(":", 2)
            ran_sites.add((f, int(ln)))
    files, todo = {}, [os.path.abspath(e) for e in entries]
    while todo:
        f = todo.pop()
        if f in files or not os.path.exists(f):
            continue
        tree = ast.parse(open(f, encoding="utf-8").read())
        files[f] = tree
        for nd in ast.walk(tree):
            mods = []
            if isinstance(nd, ast.Import):
                mods = [a.name for a in nd.names]
            elif isinstance(nd, ast.ImportFrom) and nd.module and nd.level == 0:
                mods = [nd.module]
            for m in mods:
                cand = os.path.join(HERE, m.split(".")[0] + ".py")
                if os.path.exists(cand):
                    todo.append(cand)
    rows = []
    for f, tree in sorted(files.items()):
        relf = rel(f)
        for fn in [t for t in ast.walk(tree) if isinstance(t, (ast.FunctionDef, ast.AsyncFunctionDef))] + [tree]:
            fname = getattr(fn, "name", "<module>")
            body = fn.body if fname != "<module>" else [t for t in tree.body if not isinstance(t, (ast.FunctionDef, ast.ClassDef))]
            for top in body:
                for nd in ast.walk(top):
                    if isinstance(nd, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and nd is not top:
                        continue
                    kind = None
                    if isinstance(nd, ast.Call) and isinstance(nd.func, ast.Attribute):
                        v, a = nd.func.value, nd.func.attr
                        base = v.value.id if isinstance(v, ast.Attribute) and isinstance(v.value, ast.Name) else (v.id if isinstance(v, ast.Name) else None)
                        if base in RECEIVERS and a in names:
                            kind = (f"{base}." + (v.attr + "." if isinstance(v, ast.Attribute) else "") + a)
                        elif a == "dot" and base not in RECEIVERS:
                            kind = ".dot"
                    elif isinstance(nd, ast.BinOp) and isinstance(nd.op, ast.MatMult):
                        kind = "@"
                    elif isinstance(nd, ast.BinOp) and isinstance(nd.op, ast.Pow):
                        e = nd.right
                        if not (isinstance(e, ast.Constant) and isinstance(e.value, int)):
                            kind = "**"
                    elif isinstance(nd, ast.Call) and isinstance(nd.func, ast.Name) and nd.func.id == "pow":
                        kind = "pow()"
                    if kind:
                        rows.append((relf, nd.lineno, fname, kind, ast.unparse(nd)[:70], (relf, nd.lineno) in ran_sites))
    return sorted(set(rows))


def read_log(path):
    return [tuple(l.rstrip("\r\n").split("\t")) for l in open(path, newline="")]


def compare(a_path, b_path, out=sys.stdout):
    """sources: calls matched by (site, function, occurrence) with equal inputs and different outputs"""
    A, B = read_log(a_path), read_log(b_path)
    occ = lambda rows: {(r[1], r[2], k): r for k, r in _number(rows)}    # noqa: E731
    oa, ob = occ(A), occ(B)
    common = sorted((k for k in oa if k in ob), key=lambda k: int(oa[k][0]))
    sources = [(k, oa[k], ob[k]) for k in common if oa[k][3] == ob[k][3] and oa[k][4] != ob[k][4]]
    downstream = sum(1 for k in common if oa[k][3] != ob[k][3])
    equal = sum(1 for k in common if oa[k][3] == ob[k][3] and oa[k][4] == ob[k][4])
    first = next((i for i, (x, y) in enumerate(zip(A, B)) if x[1:] != y[1:]), None)
    print(f"{len(A)} and {len(B)} records, {len(common)} matched: {equal} equal, {len(sources)} sources, "
          f"{downstream} with other inputs (downstream); only in one: {len(oa) - len(common)} / {len(ob) - len(common)}", file=out)
    if first is None and len(A) == len(B):
        print("the logs agree at every record", file=out)
    elif first is not None:
        x, y = A[first], B[first]
        print(f"first differing record: seq {first}, {x[1]} {x[2]}: inputs {'equal' if x[3] == y[3] else 'differ'}, "
              f"outputs {'equal' if x[4] == y[4] else 'differ'}", file=out)
    by = collections.OrderedDict()
    for k, ra, rb in sources:
        by.setdefault((k[0], k[1]), []).append(int(ra[0]))
    for (site, fn), seqs in by.items():
        print(f"SOURCE {site}  {fn}  {len(seqs)} calls, first at seq {seqs[0]}", file=out)
    return sources


def _number(rows):
    c = collections.Counter()
    for r in rows:
        k = c[(r[1], r[2])]
        c[(r[1], r[2])] += 1
        yield k, r


def selftest():
    import subprocess
    import tempfile
    tmp = tempfile.mkdtemp(prefix="detla_selftest_")
    prog = os.path.join(tmp, "prog.py")
    with open(prog, "w") as f:
        f.write("import json, sys\nimport numpy as np\n"
                "A = np.array([[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 2.0]])\n"
                "Q, R = np.linalg.qr(A)\nY = np.linalg.inv(A)\n"
                "x = np.linalg.solve(A, np.array([1.0, 2.0, 3.0]))\ns = float(np.sum(np.sin(x))) + float(A.dot(x).sum())\n"
                "json.dump([Q.tolist(), Y.tolist(), x.tolist(), s], open(sys.argv[1], 'w'))\n")
    me = os.path.abspath(__file__)

    def go(tag, *opts, env=None):
        out = os.path.join(tmp, tag + ".json")
        e = dict(os.environ, DETLA_ROOT=tmp, **(env or {}))
        r = subprocess.run([sys.executable, me, f"--log={os.path.join(tmp, tag)}", *opts, "--", prog, out], env=e,
                           capture_output=True, text=True)
        return r, out

    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    r0, o0 = go("a")
    r1, o1 = go("b")
    check("the program runs under the logger", r0.returncode == 0 and os.path.exists(o0))
    check("two runs agree: no source", not compare(os.path.join(tmp, "a.log.tsv"), os.path.join(tmp, "b.log.tsv"), open(os.devnull, "w")))
    rp, op = go("p", "--perturb=qr:1")
    check("the perturbed run changes the output (the check can fail)", open(o0).read() != open(op).read())
    srcq = compare(os.path.join(tmp, "a.log.tsv"), os.path.join(tmp, "p.log.tsv"), open(os.devnull, "w"))
    check("a planted difference in one QR is found as the only source", [s[0][1] for s in srcq] == ["numpy.linalg.qr"])
    rpi, opi = go("pi", "--perturb=inv:1")
    srcs = compare(os.path.join(tmp, "a.log.tsv"), os.path.join(tmp, "pi.log.tsv"), open(os.devnull, "w"))
    check("a planted difference in one inverse is found as the only source", [s[0][1] for s in srcs] == ["numpy.linalg.inv"])
    rs1, os1 = go("s1", "--standin=numpy.linalg.qr")
    rs2, os2 = go("s2", "--standin=numpy.linalg.qr")
    check("a run with the qr stand-in works and is reproducible", rs1.returncode == 0 and rs2.returncode == 0
          and open(os.path.join(tmp, "s1.log.tsv")).read() == open(os.path.join(tmp, "s2.log.tsv")).read())
    srcs = compare(os.path.join(tmp, "a.log.tsv"), os.path.join(tmp, "s1.log.tsv"), open(os.devnull, "w"))
    check("the stand-in's QR is a different function from numpy's (it is a source against the plain run)",
          [x[0][1] for x in srcs] == ["numpy.linalg.qr"])
    rbad = subprocess.run([sys.executable, me, "--standin=numpy.linalg.cholesky", "--", prog, "x"], capture_output=True, text=True)
    check("an unknown stand-in is refused", rbad.returncode != 0)
    with open(os.path.join(tmp, "helper.py"), "w") as f:
        f.write("import numpy as np\nfrom flint import arb\ndef f(a, b):\n    return a * 2.0 + float(b.mid())\n")
    with open(os.path.join(tmp, "prog2.py"), "w") as f:
        f.write("import helper, sys\nfrom flint import arb\nhelper.f(1.5, arb('0.1'))\nhelper.f(1.5, arb('0.2'))\n")
    outs = []
    for tag, b in (("w1", "0.1"), ("w2", "0.1")):
        r = subprocess.run([sys.executable, me, f"--log={os.path.join(tmp, tag)}", "--wrap=helper:f", "--", os.path.join(tmp, "prog2.py")],
                           env=dict(os.environ, DETLA_ROOT=tmp, PYTHONPATH=tmp), capture_output=True, text=True)
        outs.append(r)
    wl = open(os.path.join(tmp, "w1.log.tsv")).read().split("\n")
    check("--wrap logs the wrapped function, two runs agree", all(o.returncode == 0 for o in outs) and any("helper:f" in l for l in wl)
          and open(os.path.join(tmp, "w1.log.tsv")).read() == open(os.path.join(tmp, "w2.log.tsv")).read())
    recs = [l.split("\t") for l in wl if "helper:f" in l]
    check("flint balls are hashed by value: arb('0.1') and arb('0.2') give different input hashes", len(recs) == 2 and recs[0][3] != recs[1][3])
    with open(os.path.join(tmp, "helper2.py"), "w") as f:
        f.write("def inner(x):\n    return x * 2.0\n\ndef outer(x):\n    return inner(x) + 1.0\n")
    with open(os.path.join(tmp, "prog3.py"), "w") as f:
        f.write("import helper2\nhelper2.outer(1.0)\nhelper2.outer(2.0)\n")
    rt = subprocess.run([sys.executable, me, f"--log={os.path.join(tmp, 't1')}", "--wrap=helper2:outer", "--trace=helper2:outer:1",
                         "--", os.path.join(tmp, "prog3.py")], env=dict(os.environ, DETLA_ROOT=tmp, PYTHONPATH=tmp),
                        capture_output=True, text=True)
    trace = [l.split("\t") for l in open(os.path.join(tmp, "t1.trace.tsv")).read().splitlines()] if rt.returncode == 0 else []
    check("--trace logs the repository calls inside the chosen call, innermost first",
          [(r[1], r[2]) for r in trace] == [("1", "inner"), ("0", "outer")])
    rd, od = go("d", "--drop=numpy.linalg.inv")
    unw = open(os.path.join(tmp, "d.unwrapped.tsv")).read()
    check("a dropped wrapper is reported unwrapped by the monitoring", "numpy.linalg.inv" in unw)
    check("the full run reports no unwrapped linalg site", "numpy.linalg" not in open(os.path.join(tmp, "a.unwrapped.tsv")).read())
    check("ndarray methods are found by the monitoring only", "dot" in open(os.path.join(tmp, "a.unwrapped.tsv")).read())
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "compare":
        srcs = compare(sys.argv[2], sys.argv[3])
        sys.exit(0 if not srcs else 4)
    if len(sys.argv) > 1 and sys.argv[1] == "inventory":
        args = [a for a in sys.argv[2:] if not a.startswith("--ran=")]
        ran = [x for a in sys.argv[2:] if a.startswith("--ran=") for x in a[6:].split(",")]
        for r in inventory(args, ran):
            print("\t".join(("ran" if x is True else "-" if x is False else str(x)) for x in r))
        sys.exit(0)
    if len(sys.argv) > 1 and sys.argv[1] == "selftest":
        sys.exit(selftest())
    sys.exit(run(sys.argv[1:]))
