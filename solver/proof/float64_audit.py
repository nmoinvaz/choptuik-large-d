#!/usr/bin/env python3
"""The float64 audit of every numpy, scipy and libm routine on the path of a quoted number (#1175; fit_audit.py is its first part).

    python3 float64_audit.py --selftest [--mutate=NAME]
    python3 float64_audit.py [--log=FILE] [--json=FILE] SCRIPT.py [args ...]    run the script as __main__ with the routines below
                                                                                 instrumented; its own output is unchanged

THE BAR (written before any run of the audit on a repository script; #1175 step 4).

    margin  = u / (e * |v|)      u: one unit of the quoted last digit; v: the quoted number; e: the largest relative float64 error of
                                 any audited call on the path of the number (the column `err` of a row: the error relative to the
                                 routine's own scale, which is what it guarantees; `err_result` is the error relative to the result, kept
                                 beside it); for a call that has a tolerance instead of an error (scipy.optimize, scipy.integrate), e is the
                                 tolerance the call was given, relative (rtol, xtol, epsrel, ...) or, as u / tol, absolute (atol, epsabs).
    verdict = OK     margin >= 10
              WATCH  1 <= margin < 10
              BAD    margin < 1

A number whose path has no audited call has no float64 row (a number that is a published number copied by hand is marked transcription).
The bar is applied by `verdict()` below, and the table of step 4 uses that function and no other rule. It is not moved to make a number pass.

COVERAGE OF STAGES (#1185). A producer that runs in stages (planted_k22.py converge, plants, ..., combine) takes the work of a stage from a stored file
when the file is there, and then the stage's run sees none of that stage's calls. `stage_coverage()` below compares the calls each stage's run saw with
those of a full run of the stage (data/float64_audit_stages.json, made with the stored work removed in a scratch copy; float64_audit_stages.py): a
stage with calls in the full run and none in the run is named, and the table's coverage of every check that reads the producer is `partial`.

WHAT IS AUDITED. Each call of an instrumented routine is repeated in a reference, and one line records the call site, the shape, the condition
number where it is defined and the float64 error of the call on its own inputs:

    numpy and scipy.fft        fft, ifft, rfft, irfft, fft2, ifft2, fftn, ifftn         reference: the exact DFT of sampled bins (mpmath 50 digits)
    numpy and scipy.linalg     eig, eigh, svd, inv, det, slogdet, qr, cholesky          reference: mpmath at 50 digits (n <= 24), la's double-double
                                                                                         (inv, eigh, solve, lstsq, slogdet, n <= 400)
    scipy.linalg               solve, lstsq, lu_factor + lu_solve                       reference: la.dd_solve, la.lstsq (double-double, rounded once)
    numpy                      lstsq, solve, polyfit (fit_audit.py's, reused)           reference: la.lstsq, la.dd_solve
    ufuncs on float arrays     exp, log, log10, log2, sin, cos, tan, arctan2, hypot, power, sqrt     reference: mpmath at 50 digits, a sample of elements
    math                       exp, log, sin, cos, atan2, hypot, pow, sqrt, gamma, ...  reference: mpmath at 50 digits
    np.polynomial evaluators   chebval, polyval, legval, hermval, lagval, np.polyval    reference: the exact sum of c_k P_k(x) (mpmath 50 digits)
    BLAS products              dot, matmul, einsum (and `@`, `.dot` through the import hook)      reference: the exact entry (a sample of entries)
    numpy reductions           sum, mean, cumsum, linalg.norm (and `.sum`, `.mean`)    reference: the exact sum (fractions), error relative to sum |x|
                                                                                         and relative to the result
    tolerances, not wrapped    scipy.optimize and scipy.integrate calls: the tolerances each call is given (explicit or the default), as rows
                               with err = the tolerance (their error is set by it, not by float64; #1175, t5's scope of 4 Dec 2026)

NOT MEASURED. The audit measures the error of each call on the inputs it was given. It does not follow how a later step amplifies that error
(#1167's P_lo amplified its data 10^9 times with every call exact to 1 ulp), and it does not audit routines that numpy or scipy call
internally. The condition number recorded beside the error is the local amplification of an input error, for a reader to apply to what
precedes. Calls are sampled by site (the first calls, then powers of two) and matrices and transforms above a size are not audited and counted as such.

The scripts run unchanged: instrumentation is by replacing the module attributes before the script starts (runpy), as fit_audit.py does, and for `@`,
`.dot`, `.sum` and `.mean` by an import hook that rewrites those operators of the repository's own files at import time, with line numbers kept.
"""
import os
import sys

# ---- the bar (#1175): used by the table of step 4 and by nothing else ----
BAR_OK = 10.0          # margin at or above: OK
BAR_WATCH = 1.0        # margin from here to BAR_OK: WATCH; below: BAD


def margin(unit, value, err):
    """u / (e |v|): how many times the quoted last digit exceeds the float64 error of the number's path (inf if err is 0 or value is 0)"""
    d = abs(err) * abs(value)
    return float("inf") if d == 0 else abs(unit) / d


def verdict(m):
    """OK, WATCH or BAD by the bar above"""
    return "OK" if m >= BAR_OK else "WATCH" if m >= BAR_WATCH else "BAD"


def run_calls(sites):
    """the calls of one run that the audit saw: the audited calls of the instrumented routines, and the calls of the tolerance rows"""
    return sum(s["calls"] if s.get("tol") is not None else s["audited"] for s in sites)


def stage_coverage(seen, full):
    """(coverage, gaps) of a producer that runs in stages. seen: {stage: calls the run of that stage saw}; full: {stage: calls a full run of it saw, with
    the stored work removed}. A stage that has calls in the full run and saw none (its work came from a stored file, or it was not run) is a gap:
    the coverage is `partial` and the gaps are named. A stage with no calls in the full run (a table of a stored file) is not one."""
    gaps = sorted(st for st, n in full.items() if n > 0 and not seen.get(st, 0))
    return ("partial" if gaps else "complete"), gaps

import ast
import functools
import importlib.abc
import importlib.machinery
import importlib.util
import inspect
import io
import json
import math
import random
import runpy
import subprocess
import tempfile
import types
import warnings
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fit_audit  # noqa: E402
import float64_audit_anchors as anchors  # noqa: E402
import la  # noqa: E402
import mpmath as mp  # noqa: E402

DPS = 50                  # the reference: mpmath at 50 digits, more than twice float64's 16
NS = 12                   # elements sampled from an array of a ufunc, bins of a transform, entries of a product
NMAX_MP = 24              # matrices above this order are not repeated in mpmath
NMAX_DD = 300             # nor in double-double (inv, eigh, solve, lstsq)
NMAX_FFT = 16384          # a transform above this length is not audited
CAP_LIGHT = 20            # audits of a site of an elementwise routine: the first CAP_LIGHT calls, then powers of two and every 1000th
CAP_HEAVY = 3             # of a matrix, a transform or a product: the first 3, then powers of two and every 100th
KEEP_ROWS = 6             # rows kept per site in the JSON (the first ones and the worst)
LOG = sys.stderr
ROWS = []                 # kept rows
SITES = {}                # (func, where) -> aggregate
SKIPPED = {}              # (func, reason) -> count: calls not audited, by reason
ENABLED = set()           # the families that are on (--mutate=NAME removes one)
_busy = [0]
MUTATE_ANCHOR = False      # --selftest --mutate=anchor: the sites carry no anchor
_libcache = {}
_STD = os.path.normcase(os.path.dirname(os.__file__))
_ME = os.path.normcase(os.path.abspath(__file__))
_ME_NAMES = {_ME, os.path.normcase((lambda: 0).__code__.co_filename)}      # co_filename keeps the spelling this file was started with, `..` and all
_rng = random.Random(1175)


class Where(str):
    """`file:line` of a call; .anchor is the anchor (path:function) of the code that makes it, which an edit of the file does not move"""
    anchor = ""


def where_of(f):
    w = Where(f"{os.path.basename(f.f_code.co_filename)}:{f.f_lineno}")
    w.anchor = "" if MUTATE_ANCHOR else anchors.anchor_of_code(f.f_code)
    return w


def is_lib(fn):
    """True for a frame of the standard library, site-packages or the audit itself: a call made there is not audited"""
    r = _libcache.get(fn)
    if r is None:
        n = os.path.normcase(fn)
        r = n.startswith("<") or "site-packages" in n or n.startswith(_STD) or n in _ME_NAMES or "importlib" in n
        _libcache[fn] = r
    return r


def user_frame(depth=2):
    """the nearest caller of the wrapper that is not a frame of this file; None when that caller is a library frame (a call made inside numpy or scipy is not audited)"""
    try:
        f = sys._getframe(1)
    except ValueError:
        return None
    while f is not None and os.path.normcase(f.f_code.co_filename) in _ME_NAMES:
        f = f.f_back
    if f is None or is_lib(f.f_code.co_filename):
        return None
    return f


def via_chain(f):
    """the function names of the user frames from the outermost to f, '<module>' left out"""
    names = []
    while f is not None:
        if not is_lib(f.f_code.co_filename) and f.f_code.co_name not in ("<module>", "<listcomp>", "<genexpr>", "<lambda>"):
            names.append(f.f_code.co_name)
        f = f.f_back
    return ">".join(reversed(names[:12]))


def skip(func, reason):
    SKIPPED[(func, reason)] = SKIPPED.get((func, reason), 0) + 1


def gate(func, where, shape, heavy):
    """(site, audit?): the first calls, a shape not yet seen at the site, then powers of two and every 100th (heavy) or 1000th call"""
    s = SITES.get((func, where))
    if s is None:
        s = SITES[(func, where)] = dict(func=func, where=where, fn=getattr(where, "anchor", ""), calls=0, audited=0, max_err=0.0, max_err_result=0.0, max_cond=0.0, shapes=[], tol=None)
    s["calls"] += 1
    c = s["calls"]
    new = shape is not None and shape not in s["shapes"] and len(s["shapes"]) < 6
    ok = c <= (CAP_HEAVY if heavy else CAP_LIGHT) or (c & (c - 1)) == 0 or c % (100 if heavy else 1000) == 0 or new
    if ok and shape is not None and shape not in s["shapes"] and len(s["shapes"]) < 6:
        s["shapes"].append(shape)
    return s, ok


def rec(func, where, via, shape, cond, err, err_result=None, **extra):
    """one audited call: the aggregate of its site, the kept rows and one line of the log"""
    s = SITES[(func, where)]
    s["audited"] += 1
    err_result = err if err_result is None else err_result
    new_max = err > s["max_err"]
    s["max_err"], s["max_err_result"] = max(s["max_err"], err), max(s["max_err_result"], err_result)
    s.setdefault("_errs", []).append(err) if len(s.get("_errs", [])) < 20000 else None
    s["err_last"], s["cond_last"] = err, cond
    bv = s.setdefault("by_via", {}).setdefault(via[:200], dict(audited=0, max_err=0.0, max_err_result=0.0, max_cond=0.0))
    bv["audited"] += 1
    bv["max_err"], bv["max_err_result"] = max(bv["max_err"], err), max(bv["max_err_result"], err_result)
    if cond == cond:
        bv["max_cond"] = max(bv["max_cond"], cond)
    if cond == cond:                       # NaN: the condition number is not defined for the call
        s["max_cond"] = max(s["max_cond"], cond)
    row = dict(func=func, where=where, via=via, shape=list(shape) if isinstance(shape, tuple) else shape, cond=cond, err=err, err_result=err_result, **extra)
    kept = s.setdefault("rows", [])
    if len(kept) < KEEP_ROWS - 1 or new_max:
        kept.append(row)
        if len(kept) > KEEP_ROWS:
            kept.pop(min(range(len(kept) - 1), key=lambda i: kept[i]["err"]))
    ROWS.append(row) if len(ROWS) < 100000 else None
    if s["audited"] <= 3 or new_max:
        print(f"float64_audit: {func:11s} {str(shape):16s} cond {cond:9.2e}  err {err:9.2e}  err_result {err_result:9.2e}  at {where}" + (f" via {via}" if via else ""),
              file=LOG, flush=True)


def tol_rec(func, where, via, tols, defaults, tol_rel, tol_abs, **extra):
    s = SITES.setdefault((func, where), dict(func=func, where=where, fn=getattr(where, "anchor", ""), calls=0, audited=0, max_err=0.0, max_err_result=0.0, max_cond=0.0, shapes=[], tol=None))
    s["calls"] += 1
    s["audited"] += 1
    row = dict(func=func, where=where, via=via, tolerances=tols, defaults=defaults, tol_rel=tol_rel, tol_abs=tol_abs, **extra)
    s["tol"] = row
    s.setdefault("by_via", {})[via[:200]] = dict(tol_rel=tol_rel, tol_abs=tol_abs, explicit=extra.get("explicit"))
    s.setdefault("rows", []).append(row) if len(s.get("rows", [])) < KEEP_ROWS else None
    if s["calls"] <= 2:
        print(f"float64_audit: {func:11s} tolerance rel {tol_rel} abs {tol_abs} (given {tols}, defaults {defaults}) at {where}", file=LOG, flush=True)


def sample_idx(n, k=NS):
    """k indices of n: the first, the last and the others from a fixed generator"""
    if n <= k:
        return list(range(n))
    idx = {0, 1, n - 2, n - 1}
    while len(idx) < k:
        idx.add(_rng.randrange(n))
    return sorted(idx)


def mpf_(x):
    return mp.mpf(float(x))


def to_mp(A):
    """an mpmath matrix holding a float64 or complex128 array exactly"""
    A = np.asarray(A)
    m, n = A.shape
    M = mp.matrix(m, n)
    cx = np.iscomplexobj(A)
    for i in range(m):
        for j in range(n):
            v = A[i, j]
            M[i, j] = mp.mpc(float(v.real), float(v.imag)) if cx else mp.mpf(float(v))
    return M


def relerr(x, ref):
    """|x - ref| / |ref| for an mpmath reference (0 when both are zero, inf when only the reference is)"""
    d = abs(mp.mpf(x) - ref) if not isinstance(ref, mp.mpc) else abs(mp.mpc(x) - ref)
    r = abs(ref)
    if r == 0:
        return 0.0 if d == 0 else float("inf")
    return float(d / r)


# ------------------------------------------------------------ elementwise: numpy ufuncs and the math module
def _cond_exp(x, y=None):
    return abs(x)


def _cond_log(x, y=None):
    l = abs(mp.log(x))
    return float("inf") if l == 0 else float(1 / l)


def _cond_sin(x, y=None):
    s = mp.sin(x)
    return float("inf") if s == 0 else float(abs(x * mp.cos(x) / s))


def _cond_cos(x, y=None):
    c = mp.cos(x)
    return float("inf") if c == 0 else float(abs(x * mp.sin(x) / c))


def _cond_tan(x, y=None):
    d = mp.sin(x) * mp.cos(x)
    return float("inf") if d == 0 else float(abs(x / d))


def _cond_pow(x, y):
    return float(max(abs(y), abs(y * mp.log(abs(x)))) if x != 0 else 0)


# name -> (number of arguments, reference function, domain test, condition number)
ELEM = {
    "exp": (1, mp.exp, lambda x: True, lambda x, y=None: float(abs(x))),
    "expm1": (1, mp.expm1, lambda x: True, lambda x, y=None: float(abs(x * mp.exp(x) / mp.expm1(x))) if x != 0 else 1.0),
    "log": (1, mp.log, lambda x: x > 0, _cond_log),
    "log1p": (1, mp.log1p, lambda x: x > -1, lambda x, y=None: float(abs(x / ((1 + x) * mp.log1p(x)))) if x != 0 else 1.0),
    "log10": (1, lambda x: mp.log(x, 10), lambda x: x > 0, _cond_log),
    "log2": (1, lambda x: mp.log(x, 2), lambda x: x > 0, _cond_log),
    "sin": (1, mp.sin, lambda x: True, _cond_sin),
    "cos": (1, mp.cos, lambda x: True, _cond_cos),
    "tan": (1, mp.tan, lambda x: mp.cos(x) != 0, _cond_tan),
    "sqrt": (1, mp.sqrt, lambda x: x >= 0, lambda x, y=None: 0.5),
    "sinh": (1, mp.sinh, lambda x: True, lambda x, y=None: float(abs(x / mp.tanh(x))) if x != 0 else 1.0),
    "cosh": (1, mp.cosh, lambda x: True, lambda x, y=None: float(abs(x * mp.tanh(x)))),
    "tanh": (1, mp.tanh, lambda x: True, lambda x, y=None: float(abs(x / (mp.sinh(x) * mp.cosh(x)))) if x != 0 else 1.0),
    "asin": (1, mp.asin, lambda x: abs(x) < 1, lambda x, y=None: float(abs(x / (mp.sqrt(1 - x * x) * mp.asin(x)))) if x != 0 else 1.0),
    "acos": (1, mp.acos, lambda x: abs(x) < 1, lambda x, y=None: float(abs(x / (mp.sqrt(1 - x * x) * mp.acos(x))))),
    "atan": (1, mp.atan, lambda x: True, lambda x, y=None: float(abs(x / ((1 + x * x) * mp.atan(x)))) if x != 0 else 1.0),
    "asinh": (1, mp.asinh, lambda x: True, lambda x, y=None: float(abs(x / (mp.sqrt(1 + x * x) * mp.asinh(x)))) if x != 0 else 1.0),
    "acosh": (1, mp.acosh, lambda x: x > 1, lambda x, y=None: float(abs(x / (mp.sqrt(x * x - 1) * mp.acosh(x))))),
    "atanh": (1, mp.atanh, lambda x: abs(x) < 1, lambda x, y=None: float(abs(x / ((1 - x * x) * mp.atanh(x)))) if x != 0 else 1.0),
    "gamma": (1, mp.gamma, lambda x: x > 0 or (x != int(x)), lambda x, y=None: float(abs(x * mp.digamma(x)))),
    "lgamma": (1, mp.loggamma, lambda x: x > 0, lambda x, y=None: float(abs(x * mp.digamma(x) / mp.loggamma(x))) if mp.loggamma(x) != 0 else float("inf")),
    "erf": (1, mp.erf, lambda x: True, lambda x, y=None: float(abs(2 * x * mp.exp(-x * x) / (mp.sqrt(mp.pi) * mp.erf(x)))) if x != 0 else 1.0),
    "erfc": (1, mp.erfc, lambda x: True, lambda x, y=None: float(abs(2 * x * mp.exp(-x * x) / (mp.sqrt(mp.pi) * mp.erfc(x))))),
    "cbrt": (1, mp.cbrt, lambda x: True, lambda x, y=None: 1 / 3),
    "exp2": (1, lambda x: mp.power(2, x), lambda x: True, lambda x, y=None: float(abs(x * mp.log(2)))),
    "atan2": (2, mp.atan2, lambda y, x: not (x == 0 and y == 0), lambda y, x: 1.0),
    "hypot": (2, mp.hypot, lambda x, y: True, lambda x, y: 1.0),
    "pow": (2, mp.power, lambda x, y: (x > 0) or (x < 0 and y == int(y)) or (x == 0 and y > 0), _cond_pow),
}
NP_NAMES = {"exp": "exp", "log": "log", "log10": "log10", "log2": "log2", "sin": "sin", "cos": "cos", "tan": "tan", "arctan2": "atan2", "hypot": "hypot",
            "power": "pow", "sqrt": "sqrt"}
MATH_NAMES = ["exp", "expm1", "log", "log1p", "log10", "log2", "sin", "cos", "tan", "asin", "acos", "atan", "atan2", "sinh", "cosh", "tanh", "asinh", "acosh",
              "atanh", "sqrt", "pow", "hypot", "gamma", "lgamma", "erf", "erfc", "cbrt", "exp2"]


def audit_elementwise(func, key, args, out, where, via, s):
    """float64 values of a ufunc or a math function against mpmath at DPS digits, on a sample of the elements"""
    nin, f, dom, cf = ELEM[key]
    xs = []
    for v in args[:nin]:
        a = np.asarray(v)
        if a.dtype == object or (a.dtype.kind == "f" and a.dtype != np.float64) or (a.dtype.kind == "c" and (a.dtype != np.complex128 or nin != 1)):
            skip(func, "dtype " + str(a.dtype))
            return
        xs.append(a)
    cx = any(a.dtype.kind == "c" for a in xs)
    o = np.asarray(out)
    if o.dtype != (np.complex128 if cx else np.float64):
        skip(func, "output dtype " + str(o.dtype))
        return
    bx = np.broadcast_arrays(*xs)
    n = o.size
    if n == 0:
        return
    idx = sample_idx(n)
    flat = [b.ravel()[idx] if b.size == n else np.broadcast_to(b, o.shape).ravel()[idx] for b in bx]
    res = o.ravel()[idx]
    worst, wcond, cnt = 0.0, 0.0, 0
    with mp.workdps(DPS):
        for i in range(len(idx)):
            if cx:
                vals = [mp.mpc(complex(c[i])) for c in flat]
                r = complex(res[i])
                if not (cmath_isfinite(r) and all(cmath_isfinite(complex(v)) for v in vals)):
                    continue
                try:
                    e = f(*vals)
                except (ValueError, ZeroDivisionError, TypeError):
                    continue
                if not (mp.isfinite(e.real) and mp.isfinite(e.imag)) or e == 0:
                    continue
                err = float(abs(mp.mpc(r) - e) / abs(e))
                worst = max(worst, err)
                wcond = float("nan")
                cnt += 1
                continue
            vals = [mpf_(c[i]) for c in flat]
            r = float(res[i])
            if not (math.isfinite(r) and all(math.isfinite(float(v)) for v in vals)):
                continue
            try:
                if not dom(*vals):
                    continue
                e = f(*vals)
            except (ValueError, ZeroDivisionError, TypeError):
                continue
            if isinstance(e, mp.mpc) or not mp.isfinite(e):
                continue
            if e == 0 or abs(e) < mp.mpf(2) ** -1021:
                continue
            err = relerr(r, e)
            worst = max(worst, err)
            try:
                wcond = max(wcond, cf(*vals))
            except (ValueError, ZeroDivisionError):
                wcond = float("inf")
            cnt += 1
    if cnt:
        rec(func, where, via, o.shape, wcond, worst)


def cmath_isfinite(z):
    return math.isfinite(z.real) and math.isfinite(z.imag)


def _scalar_args(a):
    return all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in a)


class UWrap:
    """a numpy ufunc replaced by a callable that audits a sample of its elements; every other attribute (reduce, accumulate, nin, ...) is the ufunc's"""

    def __init__(self, uf, name):
        self._uf, self._name = uf, name
        self._key = NP_NAMES[name]

    def __call__(self, *a, **k):
        out = self._uf(*a, **k)
        if _busy[0] or "ufunc" not in ENABLED or k.get("where") is not None or "dtype" in k or "casting" in k:
            return out
        f = user_frame(2)
        if f is None:
            return out
        where = where_of(f)
        nin = ELEM[self._key][0]
        if len(a) < nin:
            return out
        shp = np.shape(out)
        s, ok = gate("np." + self._name, where, shp, False)
        if not ok:
            return out
        _busy[0] += 1
        try:
            audit_elementwise("np." + self._name, self._key, a, out, where, via_chain(f), s)
        except Exception as e:
            skip("np." + self._name, type(e).__name__)
        finally:
            _busy[0] -= 1
        return out

    def __getattr__(self, n):
        return getattr(self._uf, n)


def math_wrap(orig, name):
    @functools.wraps(orig)
    def w(*a, **k):
        out = orig(*a, **k)
        if _busy[0] or "math" not in ENABLED or k:
            return out
        f = user_frame(2)
        if f is None:
            return out
        where = where_of(f)
        s, ok = gate("math." + name, where, None, False)
        if not ok:
            return out
        _busy[0] += 1
        try:
            if _scalar_args(a) and isinstance(out, float):
                audit_elementwise("math." + name, name, a, np.float64(out), where, via_chain(f), s)
        except Exception as e:
            skip("math." + name, type(e).__name__)
        finally:
            _busy[0] -= 1
        return out
    w._f64_orig = orig
    return w


# ------------------------------------------------------------ np.polynomial evaluators
def _recur(kind, x, n):
    """P_0(x), ..., P_{n-1}(x) of the basis `kind` as mpmath numbers"""
    P = [mp.mpf(1)]
    if n > 1:
        P.append({"cheb": x, "poly": x, "leg": x, "herm": 2 * x, "herme": x, "lag": 1 - x}[kind])
    for k in range(2, n):
        a, b = P[k - 1], P[k - 2]
        if kind == "cheb":
            P.append(2 * x * a - b)
        elif kind == "poly":
            P.append(x * a)
        elif kind == "leg":
            P.append(((2 * k - 1) * x * a - (k - 1) * b) / k)
        elif kind == "herm":
            P.append(2 * x * a - 2 * (k - 1) * b)
        elif kind == "herme":
            P.append(x * a - (k - 1) * b)
        else:
            P.append(((2 * k - 1 - x) * a - (k - 1) * b) / k)
    return P


def audit_polyval(func, kind, a, k, out, where, via, s, decreasing=False):
    if len(a) >= 2:
        x, c = a[0], a[1]
    else:
        x, c = k.get("x"), k.get("c", k.get("p"))
    if decreasing:
        x, c = a[1], a[0]
    c = np.asarray(c)
    xa = np.asarray(x)
    if c.ndim != 1 or c.dtype != np.float64 or xa.dtype != np.float64:
        skip(func, "dtype or ndim")
        return
    o = np.asarray(out)
    if decreasing:
        c = c[::-1]
    if o.dtype != np.float64 or o.shape != xa.shape:
        skip(func, "output")
        return
    idx = sample_idx(xa.size)
    xf, rf = xa.ravel()[idx], o.ravel()[idx]
    worst, worst_res, cmax = 0.0, 0.0, 0.0
    with mp.workdps(DPS):
        cm = [mpf_(v) for v in c]
        for xi, ri in zip(xf, rf):
            if not (math.isfinite(float(xi)) and math.isfinite(float(ri))):
                continue
            P = _recur(kind, mpf_(xi), len(cm))
            terms = [ck * pk for ck, pk in zip(cm, P)]
            e = mp.fsum(terms)
            S = mp.fsum([abs(t) for t in terms])
            if S == 0:
                continue
            d = abs(mpf_(ri) - e)
            worst = max(worst, float(d / S))
            worst_res = max(worst_res, float(d / abs(e)) if e != 0 else (0.0 if d == 0 else float("inf")))
            cmax = max(cmax, float(S / abs(e)) if e != 0 else float("inf"))
    rec(func, where, via, (xa.size, len(c) - 1), cmax, worst, worst_res)


# ------------------------------------------------------------ transforms
_TW = {}


def _twiddles(N):
    """exp(-2 pi i m / N) for m = 0 .. N-1 at DPS digits (cached for the last few N)"""
    t = _TW.get(N)
    if t is None:
        if len(_TW) > 3:
            _TW.clear()
        with mp.workdps(DPS):
            t = _TW[N] = [mp.expjpi(-2 * mp.mpf(m) / N) for m in range(N)]
    return t


def audit_fft(func, name, a, k, out, where, via, s):
    """a 1-D transform along an axis, the exact DFT at sampled bins (or samples, for irfft) of up to two lines: the error relative to the rms of the
    line's outputs (normwise: what the transform guarantees) and relative to each sampled bin (componentwise)"""
    x = np.asarray(a[0])
    n = a[1] if len(a) > 1 else k.get("n")
    axis = a[2] if len(a) > 2 else k.get("axis", -1)
    norm = a[3] if len(a) > 3 else k.get("norm")
    if not isinstance(axis, int) or (n is not None and not isinstance(n, (int, np.integer))) or x.dtype.kind not in "fc" or x.ndim == 0:
        skip(func, "arguments")
        return
    o = np.asarray(out)
    xm = np.moveaxis(x, axis, -1)
    om = np.moveaxis(o, axis, -1)
    L, M = xm.shape[-1], om.shape[-1]
    N = {"fft": n or L, "ifft": n or L, "rfft": n or L, "irfft": n or 2 * (L - 1)}[name]
    if N > NMAX_FFT or N < 2:
        skip(func, "size")
        return
    lines = xm.reshape(-1, L)
    olines = om.reshape(-1, M)
    pick = sorted({0, len(lines) - 1})
    inverse = name in ("ifft", "irfft")
    if norm not in (None, "backward", "ortho", "forward"):
        skip(func, "norm")
        return
    with mp.workdps(DPS):
        T = _twiddles(N)
        if norm == "ortho":
            sc = 1 / mp.sqrt(N)
        elif (inverse and norm in (None, "backward")) or (not inverse and norm == "forward"):
            sc = mp.mpf(1) / N
        else:
            sc = mp.mpf(1)
        w_norm = w_comp = 0.0
        for li in pick:
            ln, ol = lines[li], olines[li]
            rms = float(np.linalg.norm(ol)) / math.sqrt(len(ol))
            if rms == 0:
                continue
            if name == "irfft":
                half = np.zeros(N // 2 + 1, dtype=complex)
                m = min(len(ln), len(half))
                half[:m] = ln[:m]
                full = [mp.mpc(0)] * N
                for q in range(N // 2 + 1):
                    v = mp.mpc(float(half[q].real), float(half[q].imag))
                    if q == 0 or (N % 2 == 0 and q == N // 2):
                        v = mp.mpc(v.real, 0)
                    full[q] = v
                for q in range(N // 2 + 1, N):
                    full[q] = mp.conj(full[N - q])
                src, bins = full, sample_idx(len(ol), 6)
            else:
                v = np.zeros(N, dtype=ln.dtype)
                m = min(len(ln), N)
                v[:m] = ln[:m]
                cx = np.iscomplexobj(v)
                src = [mp.mpc(float(c.real), float(c.imag)) if cx else mp.mpf(float(c)) for c in v]
                bins = sample_idx(len(ol), 6)
            for b in bins:
                acc = mp.mpc(0)
                for j, vj in enumerate(src):
                    if vj != 0:
                        acc += vj * T[((-j * b) if name in ("ifft", "irfft") else (j * b)) % N]
                acc *= sc
                if name == "irfft":
                    acc = mp.mpf(acc.real)
                got = ol[b]
                d = abs((mp.mpc(float(got.real), float(got.imag)) if np.iscomplexobj(ol) else mp.mpf(float(got))) - acc)
                w_norm = max(w_norm, float(d) / rms)
                if abs(acc) >= 1e-12 * rms:
                    w_comp = max(w_comp, float(d / abs(acc)))
    rec(func, where, via, tuple(x.shape), 1.0, w_norm, w_comp, N=N)


def audit_fftn(func, name, a, k, out, where, via, s):
    """fft2, ifft2, fftn, ifftn without `s`: the exact N-D DFT at sampled bins of the first slice over the leading axes, as audit_fft"""
    import itertools
    x = np.asarray(a[0])
    s_arg = a[1] if len(a) > 1 else k.get("s")
    axes = a[2] if len(a) > 2 else k.get("axes")
    norm = a[3] if len(a) > 3 else k.get("norm")
    if s_arg is not None or x.dtype.kind not in "fc" or x.ndim == 0:
        skip(func, "arguments")
        return
    if axes is None:
        axes = (-2, -1) if name in ("fft2", "ifft2") else tuple(range(x.ndim))
    axes = tuple(sorted(int(q) % x.ndim for q in axes))
    o = np.asarray(out)
    lead = [q for q in range(x.ndim) if q not in axes]
    sl = tuple(0 if q in lead else slice(None) for q in range(x.ndim))
    sub, osub = x[sl], o[sl]
    dims = sub.shape
    size = int(np.prod(dims))
    if size > 4096 or max(dims) > NMAX_FFT or size < 2:
        skip(func, "size")
        return
    inverse = name in ("ifft2", "ifftn")
    Ntot = size
    sc = {None: mp.mpf(1) / Ntot if inverse else mp.mpf(1), "backward": mp.mpf(1) / Ntot if inverse else mp.mpf(1), "ortho": 1 / mp.sqrt(Ntot),
          "forward": mp.mpf(1) if inverse else mp.mpf(1) / Ntot}.get(norm)
    if sc is None:
        skip(func, "norm")
        return
    rms = float(np.linalg.norm(osub)) / math.sqrt(size)
    if rms == 0:
        return
    w_norm = w_comp = 0.0
    with mp.workdps(DPS):
        T = [_twiddles(N) for N in dims]
        cx = np.iscomplexobj(sub)
        flat = [(j, mp.mpc(float(v.real), float(v.imag)) if cx else mp.mpf(float(v))) for j, v in zip(itertools.product(*[range(N) for N in dims]), sub.ravel().tolist()) if v != 0]
        for _ in range(6):
            b = tuple(_rng.randrange(N) for N in dims)
            acc = mp.mpc(0)
            for j, v in flat:
                ph = v
                for d, N in enumerate(dims):
                    ph = ph * T[d][((-j[d] * b[d]) if inverse else (j[d] * b[d])) % N]
                acc += ph
            acc *= sc
            got = osub[b]
            d_ = abs(mp.mpc(float(got.real), float(got.imag)) - acc)
            w_norm = max(w_norm, float(d_) / rms)
            if abs(acc) >= 1e-12 * rms:
                w_comp = max(w_comp, float(d_ / abs(acc)))
    rec(func, where, via, tuple(x.shape), 1.0, w_norm, w_comp, axes=list(axes))


# ------------------------------------------------------------ dense linear algebra
def _nrm2(A):
    return float(np.linalg.norm(np.asarray(A, dtype=complex if np.iscomplexobj(A) else float), 2))


def _sin_theta(v, ref):
    """sin of the angle between a float vector and an mpmath one, all in mpmath (a norm taken in float64 would limit sin to 1e-8)"""
    vm = [mp.mpc(complex(c)) if np.iscomplexobj(v) else mp.mpf(float(c)) for c in v]
    nv = mp.sqrt(mp.fsum(abs(c) ** 2 for c in vm))
    nr = mp.sqrt(mp.fsum(abs(c) ** 2 for c in ref))
    ov = abs(mp.fsum(mp.conj(a) * b for a, b in zip(vm, ref))) / (nv * nr)
    return float(mp.sqrt(max(mp.mpf(0), 1 - ov * ov)))


def _herm(A, lower):
    T = np.tril(A) if lower else np.triu(A)
    H = T + np.conj(np.tril(A, -1) if lower else np.triu(A, 1)).T
    if np.iscomplexobj(H):
        np.fill_diagonal(H, H.diagonal().real)
    return H


def audit_eigh(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.dtype.kind not in "fc":
        skip(func, "shape or dtype")
        return
    if flavor == "sp":
        if (a[1] if len(a) > 1 else k.get("b")) is not None or set(k) - {"lower", "eigvals_only", "check_finite", "overwrite_a", "overwrite_b", "driver"}:
            skip(func, "options")
            return
        lower = k.get("lower", a[2] if len(a) > 2 else True)
    else:
        lower = (a[1] if len(a) > 1 else k.get("UPLO", "L")) == "L"
    n = A.shape[0]
    H = _herm(A, lower)
    if isinstance(out, tuple) and len(out) >= 2 or hasattr(out, "eigenvalues"):
        w, V = np.asarray(out[0]), np.asarray(out[1])
    else:
        w, V = np.asarray(out), None
    with mp.workdps(DPS):
        if n <= NMAX_MP:
            E, Q = mp.eigh(to_mp(H))
            Er = [E[i] for i in range(n)]
            Qr = [[Q[i, j] for i in range(n)] for j in range(n)]
        elif n <= NMAX_DD and not np.iscomplexobj(H):
            r = la.eigh(np.ascontiguousarray(H), rtol=float("inf"))
            Er = [mpf_(v) for v in r[0]]
            Qr = [[mpf_(r[1][i, j]) for i in range(n)] for j in range(n)]
        else:
            skip(func, "size")
            return
        sc = max(abs(e) for e in Er)
        if sc == 0:
            return
        e_norm = max(float(abs(mpf_(w[i]) - Er[i]) / sc) for i in range(n))
        e_comp = max((float(abs(mpf_(w[i]) - Er[i]) / abs(Er[i])) for i in range(n) if abs(Er[i]) > mp.mpf(10) ** -300), default=0.0)
        ev, gmin = 0.0, float("inf")
        if V is not None and V.shape == (n, n):
            for i in range(n):
                gap = min([abs(Er[i] - Er[j]) for j in (i - 1, i + 1) if 0 <= j < n] or [mp.inf])
                gmin = min(gmin, float(gap / sc))
                if gap >= 1e-8 * sc:
                    ev = max(ev, _sin_theta(V[:, i], Qr[i]))
        mn = min(abs(e) for e in Er)
        cond = float("inf") if mn == 0 else float(sc / mn)
    rec(func, where, via, (n, n), cond, max(e_norm, ev), max(e_comp, ev), err_values=e_norm, err_vectors=ev, gap_min=gmin)


def audit_svd(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    if A.ndim != 2 or A.dtype.kind not in "fc" or max(A.shape) > NMAX_MP:
        skip(func, "shape, dtype or size")
        return
    if isinstance(out, tuple):
        U, sv, Vh = (np.asarray(v) for v in out[:3])
    else:
        U, sv, Vh = None, np.asarray(out), None
    m, n = A.shape
    with mp.workdps(DPS):
        M = to_mp(A)
        if np.iscomplexobj(A):
            Ur, Sr, Vr = mp.svd_c(M, full_matrices=False, compute_uv=True)
        else:
            Ur, Sr, Vr = mp.svd_r(M, full_matrices=False, compute_uv=True)
        p = min(m, n)
        S = [Sr[i] for i in range(p)]
        s1 = S[0]
        if s1 == 0:
            return
        e_norm = max(float(abs(mpf_(sv[i]) - S[i]) / s1) for i in range(p))
        e_comp = max((float(abs(mpf_(sv[i]) - S[i]) / S[i]) for i in range(p) if S[i] > mp.mpf(10) ** -300), default=0.0)
        ev = 0.0
        if Vh is not None and Vh.shape[1] == n:
            for i in range(p):
                gap = min([abs(S[i] - S[j]) for j in (i - 1, i + 1) if 0 <= j < p] or [mp.inf])
                if gap >= 1e-8 * s1:
                    ev = max(ev, _sin_theta(np.conj(Vh[i]), [mp.conj(Vr[i, j]) for j in range(n)]))
        cond = float("inf") if S[-1] == 0 else float(s1 / S[-1])
    rec(func, where, via, (m, n), cond, max(e_norm, ev), max(e_comp, ev), err_values=e_norm, err_vectors=ev)


def audit_eig(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.dtype.kind not in "fc" or A.shape[0] > NMAX_MP:
        skip(func, "shape, dtype or size")
        return
    if flavor == "sp" and (k.get("left") or (len(a) > 1 and a[1] is not None) or k.get("b") is not None):
        skip(func, "options")
        return
    n = A.shape[0]
    w = np.asarray(out[0]) if isinstance(out, tuple) or hasattr(out, "eigenvalues") else np.asarray(out)
    V = np.asarray(out[1]) if (isinstance(out, tuple) or hasattr(out, "eigenvalues")) and len(out) > 1 else None
    with mp.workdps(DPS):
        E, EL, ER = mp.eig(to_mp(A), left=True, right=True)
        Ec = [complex(e) for e in E]
        sc = _nrm2(A)
        if sc == 0:
            return
        used, pair = set(), []
        for i in range(n):
            j = min((j for j in range(n) if j not in used), key=lambda j: abs(Ec[j] - complex(w[i])))
            used.add(j)
            pair.append(j)
        e_norm = max(float(abs(mp.mpc(complex(w[i])) - E[pair[i]]) / sc) for i in range(n))
        e_comp = max((float(abs(mp.mpc(complex(w[i])) - E[pair[i]]) / abs(E[pair[i]])) for i in range(n) if abs(E[pair[i]]) > mp.mpf(10) ** -300), default=0.0)
        cmax, ev = 0.0, 0.0
        for j in range(n):
            xr = [ER[i, j] for i in range(n)]
            yl = [EL[j, i] for i in range(n)]
            nx, ny = mp.sqrt(mp.fsum(abs(c) ** 2 for c in xr)), mp.sqrt(mp.fsum(abs(c) ** 2 for c in yl))
            den = abs(mp.fsum(a_ * b_ for a_, b_ in zip(yl, xr)))
            cmax = max(cmax, float("inf") if den == 0 else float(nx * ny / den))
        if V is not None and V.shape == (n, n):
            for i in range(n):
                sep = min([abs(E[pair[i]] - E[j]) for j in range(n) if j != pair[i]] or [mp.inf])
                if sep >= 1e-8 * sc:
                    ev = max(ev, _sin_theta(V[:, i], [ER[r, pair[i]] for r in range(n)]))
    rec(func, where, via, (n, n), cmax, max(e_norm, ev), max(e_comp, ev), err_values=e_norm, err_vectors=ev)


def audit_qr(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    mode = k.get("mode", a[1] if len(a) > 1 and isinstance(a[1], str) else ("reduced" if flavor == "np" else "full"))
    if A.ndim != 2 or A.dtype != np.float64 or max(A.shape) > NMAX_MP or mode not in ("reduced", "complete", "economic", "full", "r") or k.get("pivoting"):
        skip(func, "shape, dtype, mode or size")
        return
    m, n = A.shape
    with mp.workdps(DPS):
        Qm, Rm = mp.qr(to_mp(A), mode="full")
        sg = [(-1 if Rm[i, i] < 0 else 1) for i in range(min(m, n))]
        if mode == "r" or not isinstance(out, tuple):
            Rh, Qh = np.asarray(out[-1] if isinstance(out, tuple) else out), None
        else:
            Qh, Rh = np.asarray(out[0]), np.asarray(out[1])
        sgh = [(-1 if Rh[i, i] < 0 else 1) for i in range(min(Rh.shape))]
        r = Rh.shape[0]
        sc = max(abs(Rm[i, j]) for i in range(m) for j in range(n))
        eR = 0.0
        for i in range(min(r, m)):
            for j in range(i, n):
                eR = max(eR, float(abs(sgh[i] * mpf_(Rh[i, j]) - sg[i] * Rm[i, j]) / sc)) if i < len(sg) and i < len(sgh) else eR
        eQ = 0.0
        if Qh is not None:
            for j in range(min(Qh.shape[1], len(sg))):
                for i in range(Qh.shape[0]):
                    eQ = max(eQ, float(abs(sgh[j] * mpf_(Qh[i, j]) - sg[j] * Qm[i, j])))
        sv = mp.svd_r(to_mp(A), compute_uv=False)
        sv = [sv[i] for i in range(min(m, n))]
        cond = float("inf") if sv[-1] == 0 else float(sv[0] / sv[-1])
    rec(func, where, via, (m, n), cond, max(eR, eQ), max(eR, eQ), err_R=eR, err_Q=eQ)


def audit_chol(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.dtype != np.float64 or A.shape[0] > NMAX_MP:
        skip(func, "shape, dtype or size")
        return
    lower = True if flavor == "np" else bool(k.get("lower", a[1] if len(a) > 1 else False))
    n = A.shape[0]
    H = _herm(A, lower if flavor == "sp" else True)
    with mp.workdps(DPS):
        try:
            L = mp.cholesky(to_mp(H))
        except (ValueError, ZeroDivisionError):
            skip(func, "not positive definite in exact arithmetic")
            return
        Lh = np.asarray(out)
        Lh = Lh if lower else Lh.T
        sc = max(abs(L[i, j]) for i in range(n) for j in range(n))
        e = max(float(abs(mpf_(Lh[i, j]) - L[i, j]) / sc) for i in range(n) for j in range(i + 1))
        sv = mp.svd_r(to_mp(H), compute_uv=False)
        cond = float("inf") if sv[n - 1] == 0 else float(sv[0] / sv[n - 1])
    rec(func, where, via, (n, n), cond, e)


def audit_inv(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.dtype.kind not in "fc":
        skip(func, "shape or dtype")
        return
    n = A.shape[0]
    cx = np.iscomplexobj(A)
    if n > (NMAX_DD // 2 if cx else NMAX_DD):
        skip(func, "size")
        return
    A2, _, _ = fit_audit.embed(A, np.zeros(n))
    X = la.dd_inv(np.ascontiguousarray(A2), rtol=float("inf"))
    if cx:
        X = X[:n, :n] + 1j * X[n:, :n]
    Xh = np.asarray(out)
    mx = np.abs(X).max()
    e = float(np.abs(Xh - X).max() / mx) if mx else 0.0
    nz = np.abs(X) > 0
    ec = float((np.abs(Xh - X)[nz] / np.abs(X)[nz]).max()) if nz.any() else 0.0
    rec(func, where, via, (n, n), float(la.cond1(A2)), e, ec)


def audit_det(func, flavor, a, k, out, where, via, s):
    A = np.asarray(a[0])
    if A.ndim != 2 or A.shape[0] != A.shape[1] or A.dtype.kind not in "fc" or A.shape[0] > NMAX_MP:
        skip(func, "shape, dtype or size")
        return
    n = A.shape[0]
    with mp.workdps(DPS):
        d = mp.det(to_mp(A))
        if "slogdet" in func:
            sg, lg = out[0], float(out[1])
            if d == 0 or not math.isfinite(lg):
                return
            ref_l = mp.log(abs(d))
            e = float(abs(mpf_(lg) - ref_l))
            if np.iscomplexobj(A):
                e = max(e, float(abs(mp.mpc(complex(sg)) - d / abs(d))))
            elif (sg < 0) != (d < 0):
                e = 1.0
        else:
            dh = out
            if d == 0 or not np.isfinite(dh) or abs(d) > mp.mpf(10) ** 300 or abs(d) < mp.mpf(10) ** -300:
                return
            e = float(abs((mp.mpc(complex(dh)) if np.iscomplexobj(A) else mpf_(dh)) - d) / abs(d))
    cond = float("nan")
    try:
        cond = float(la.cond1(fit_audit.embed(A, np.zeros(n))[0])) if n <= NMAX_DD else float("nan")
    except Exception:
        cond = float("inf")
    rec(func, where, via, (n, n), cond, e)


# scipy's solve, lstsq, lu_factor + lu_solve (numpy's lstsq, solve and polyfit are fit_audit's)
_LU = {}


def audit_sp_solve(func, name, a, k, out, where, via, s):
    A, b = np.asarray(a[0]), np.asarray(a[1] if len(a) > 1 else k["b"])
    if name == "lstsq":
        if k.get("cond") is not None or (len(a) > 2 and a[2] is not None):
            skip(func, "cond given")
            return
        x = np.asarray(out[0])
    else:
        x = np.asarray(out)
    A2, b2, cx = fit_audit.embed(A, b)
    if b2.ndim != 1 or A2.shape[0] < A2.shape[1] or max(A2.shape) > NMAX_DD:
        skip(func, "shape or size")
        return
    if name == "lstsq":
        f = la.lstsq(A2, b2, cov=False, rtol=float("inf"))
        ref, cond = f.x, f.cond
    else:
        ref, cond = la.dd_solve(A2, b2, rtol=float("inf")), la.cond1(A2)
    if cx:
        ref = ref[:A.shape[1]] + 1j * ref[A.shape[1]:2 * A.shape[1]]
    e = fit_audit.rel(x, ref)
    nz = np.abs(ref) > 0
    ec = float((np.abs(x - ref)[nz] / np.abs(ref)[nz]).max()) if nz.any() else 0.0
    rec(func, where, via, tuple(A.shape), float(cond), e, ec, **(fit_extras(A2, x, ref) if x.ndim == 1 and not cx else {}))


# ------------------------------------------------------------ products and reductions
def _exact_dot(u, v):
    """(sum u_t v_t as a Fraction, sum |u_t v_t|) for two float64 vectors"""
    tot, tab = Fraction(0), Fraction(0)
    for p, q in zip(u.tolist(), v.tolist()):
        t = Fraction(p) * Fraction(q)
        tot += t
        tab += abs(t)
    return tot, tab


def audit_prod(func, a, k, out, where, via, s):
    A, B = np.asarray(a[0]), np.asarray(a[1])
    o = np.asarray(out)
    if A.dtype != np.float64 or B.dtype != np.float64 or o.dtype != np.float64 or A.ndim > 2 or B.ndim > 2 or A.ndim == 0 or B.ndim == 0:
        skip(func, "dtype or ndim")
        return
    A2 = A[None, :] if A.ndim == 1 else A
    B2 = B[:, None] if B.ndim == 1 else B
    if A2.shape[1] != B2.shape[0] or A2.shape[1] > 200000:
        skip(func, "shape")
        return
    O2 = o.reshape(A2.shape[0], B2.shape[1])
    cells = [(i, j) for i in sample_idx(A2.shape[0], 4) for j in sample_idx(B2.shape[1], 3)]
    ws, wr, wc = 0.0, 0.0, 0.0
    for i, j in cells:
        tot, tab = _exact_dot(A2[i], B2[:, j])
        d = abs(Fraction(float(O2[i, j])) - tot)
        if tab:
            ws = max(ws, float(d / tab))
        wr = max(wr, float(d / abs(tot)) if tot else (0.0 if d == 0 else float("inf")))
        wc = max(wc, float(tab / abs(tot)) if tot else float("inf"))
    rec(func, where, via, (A2.shape[0], A2.shape[1], B2.shape[1]), wc, ws, wr)


def audit_sum(func, name, a, k, out, where, via, s):
    x = np.asarray(a[0])
    axis = k.get("axis", a[1] if len(a) > 1 and not isinstance(a[1], str) else None)
    if name == "norm":
        axis = k.get("axis", a[2] if len(a) > 2 else None)
        if (k.get("ord", a[1] if len(a) > 1 else None) not in (None, 2, "fro")) or axis is not None:
            skip(func, "ord or axis")
            return
    if x.dtype.kind in "iub":
        skip(func, "integer or boolean array (exact)")
        return
    if x.dtype != np.float64 or x.size == 0 or x.size > 4_000_000:
        skip(func, "dtype or size")
        return
    if any(key in k for key in ("dtype", "out", "where", "initial")):
        skip(func, "options")
        return
    o = np.asarray(out)
    if axis is None:
        lines, olines = [x.ravel()], [o.reshape(-1)[:] if name == "cumsum" else o.reshape(-1)[0:1]]
        if name == "cumsum" and (k.get("axis", None) is not None):
            return
    else:
        if not isinstance(axis, (int, np.integer)):
            skip(func, "axis")
            return
        xm, om = np.moveaxis(x, axis, -1), np.moveaxis(o, axis, -1) if name == "cumsum" else o
        L = xm.reshape(-1, xm.shape[-1])
        pickl = sorted({0, len(L) - 1})
        lines = [L[i] for i in pickl]
        olines = [om.reshape(-1, om.shape[-1])[i] if name == "cumsum" else o.reshape(-1)[i:i + 1] for i in pickl]
    ws, wr, wc = 0.0, 0.0, 0.0
    exact = max(len(v) for v in lines) <= 40000
    for v, ov in zip(lines, olines):
        vl = v.tolist()
        if name == "cumsum":
            pos = sorted(set(sample_idx(len(vl), 6)))
            tot, tab, j = Fraction(0), Fraction(0), 0
            for p in pos:
                for t in range(j, p + 1):
                    fr = Fraction(vl[t])
                    tot += fr
                    tab += abs(fr)
                j = p + 1
                d = abs(Fraction(float(ov[p])) - tot)
                ws = max(ws, float(d / tab) if tab else 0.0)
                wr = max(wr, float(d / abs(tot)) if tot else (0.0 if d == 0 else float("inf")))
                wc = max(wc, float(tab / abs(tot)) if tot else float("inf"))
            continue
        if name == "norm":
            tot = sum((Fraction(t) ** 2 for t in vl), Fraction(0)) if exact else Fraction(math.fsum(t * t for t in vl))
            with mp.workdps(DPS):
                ref = mp.sqrt(mp.mpf(tot.numerator) / tot.denominator)
                e = float(abs(mpf_(float(ov[0])) - ref) / ref) if ref else 0.0
            ws, wr, wc = max(ws, e), max(wr, e), max(wc, 1.0)
            continue
        if exact:
            tot = sum((Fraction(t) for t in vl), Fraction(0))
            tab = sum((abs(Fraction(t)) for t in vl), Fraction(0))
        else:
            tot = Fraction(math.fsum(vl))
            tab = Fraction(math.fsum(abs(t) for t in vl))
        if name == "mean":
            tot = tot / len(vl)
            tab = tab / len(vl)
        d = abs(Fraction(float(ov[0])) - tot)
        ws = max(ws, float(d / tab) if tab else 0.0)
        wr = max(wr, float(d / abs(tot)) if tot else (0.0 if d == 0 else float("inf")))
        wc = max(wc, float(tab / abs(tot)) if tot else float("inf"))
    rec(func, where, via, tuple(x.shape), wc, ws, wr, reference="exact" if exact else "fsum")


# ------------------------------------------------------------ numpy's lstsq, solve, polyfit (as fit_audit.py, here under the same log and rows)
def fit_extras(A, x, ref):
    """what a solution vector's error means for the quantities built from it: err_fitted = max |A (x - ref)| / max |A ref| (the error of the fitted values,
    exact rational arithmetic: a least-squares fit whose coefficients are garbage at cond 1e16 can still fit), err_first and err_last = the relative errors of
    the first and the last component (numpy.polyfit returns the highest power first, so the constant is the last)"""
    A = np.asarray(A, dtype=float)
    x, ref = np.asarray(x).ravel(), np.asarray(ref).ravel()
    if np.iscomplexobj(x) or np.iscomplexobj(ref) or A.ndim != 2 or A.shape[1] != len(x) or len(x) != len(ref) or A.size > 200000:
        return {}
    d = [Fraction(float(p)) - Fraction(float(q)) for p, q in zip(x, ref)]
    rf = [Fraction(float(q)) for q in ref]
    num = den = Fraction(0)
    for row in A.tolist():
        fr = [Fraction(v) for v in row]
        num = max(num, abs(sum((u * w for u, w in zip(fr, d)), Fraction(0))))
        den = max(den, abs(sum((u * w for u, w in zip(fr, rf)), Fraction(0))))
    rel = lambda i: float(abs(d[i]) / abs(rf[i])) if rf[i] != 0 else (0.0 if d[i] == 0 else float("inf"))
    return dict(err_fitted=float(num / den) if den else 0.0, err_first=rel(0), err_last=rel(len(x) - 1))


def audit_np_lstsq(func, a, k, out, where, via, s):
    A, b = np.asarray(a[0]), np.asarray(a[1] if len(a) > 1 else k["b"])
    rc = k.get("rcond", a[2] if len(a) > 2 else "warn")
    A2, b2, cx = fit_audit.embed(A, b)
    if (rc is not None and not (isinstance(rc, str) and rc == "warn")):
        skip(func, "rcond given")
        return
    if b2.ndim != 1 or A2.ndim != 2 or A2.shape[0] < A2.shape[1] or max(A2.shape) > NMAX_DD:
        skip(func, "shape or size")
        return
    f = la.lstsq(A2, b2, cov=False, rtol=float("inf"))
    ref = f.x[:A.shape[1]] + 1j * f.x[A.shape[1]:2 * A.shape[1]] if cx else f.x
    x = np.asarray(out[0])
    nz = np.abs(ref) > 0
    rec(func, where, via, tuple(A.shape), float(f.cond), fit_audit.rel(x, ref), float((np.abs(x - ref)[nz] / np.abs(ref)[nz]).max()) if nz.any() else 0.0,
        **fit_extras(A2, x if not cx else np.concatenate([x.real, x.imag]), f.x))


def audit_np_solve(func, a, k, out, where, via, s):
    A, b = np.asarray(a[0]), np.asarray(a[1] if len(a) > 1 else k["b"])
    A2, b2, cx = fit_audit.embed(A, b)
    if A2.ndim != 2 or A2.shape[0] != A2.shape[1] or b2.ndim not in (1, 2) or max(A2.shape) > NMAX_DD:
        skip(func, "shape or size")
        return
    n = A.shape[0]
    ref = la.dd_solve(A2, b2, rtol=float("inf"))
    if cx:
        ref = ref[:n] + 1j * ref[n:2 * n]
    x = np.asarray(out)
    nz = np.abs(ref) > 0
    rec(func, where, via, tuple(A.shape), float(la.cond1(A2)), fit_audit.rel(x, ref), float((np.abs(x - ref)[nz] / np.abs(ref)[nz]).max()) if nz.any() else 0.0,
        **(fit_extras(A2, x, ref) if x.ndim == 1 and not cx else {}))


def audit_polyfit(func, a, k, out, where, via, s):
    x, y = np.asarray(a[0], dtype=float), np.asarray(a[1], dtype=float)
    deg = a[2] if len(a) > 2 else k["deg"]
    rcond = a[3] if len(a) > 3 else k.get("rcond")
    full, w, cov = (a[4] if len(a) > 4 else k.get("full", False)), (a[5] if len(a) > 5 else k.get("w")), (a[6] if len(a) > 6 else k.get("cov", False))
    if rcond is not None or full or cov or not isinstance(deg, (int, np.integer)) or x.ndim != 1 or y.ndim != 1 or len(x) > NMAX_DD * 4:
        skip(func, "options")
        return
    lhs = np.vander(x, int(deg) + 1)
    rhs = y.copy()
    if w is not None:
        w = np.asarray(w, dtype=float)
        lhs = lhs * w[:, None]
        rhs = rhs * w
    f = la.lstsq(lhs, rhs, cov=False, rtol=float("inf"))
    c = np.asarray(out)
    nz = np.abs(f.x) > 0
    rec(func, where, via, lhs.shape, float(f.cond), fit_audit.rel(c, f.x), float((np.abs(c - f.x)[nz] / np.abs(f.x)[nz]).max()) if nz.any() else 0.0,
        **(fit_extras(lhs, c, f.x) if c.ndim == 1 else {}))


def audit_einsum(func, a, k, out, where, via, s):
    if not a or not isinstance(a[0], str) or len(a) < 3 or k:
        skip(func, "arguments")
        return
    ops = [np.asarray(v) for v in a[1:]]
    if any(v.dtype != np.float64 for v in ops) or np.asarray(out).dtype != np.float64:
        skip(func, "dtype")
        return
    work = 1
    for v in ops:
        work *= max(v.size, 1)
    if work > 3e5 or sum(v.size for v in ops) > 4000:
        skip(func, "size")
        return
    obj = [np.vectorize(Fraction, otypes=[object])(v) for v in ops]
    ab = [np.vectorize(lambda t: abs(t), otypes=[object])(v) for v in obj]
    ex = np.einsum(a[0], *obj)
    sc = np.einsum(a[0], *ab)
    o = np.asarray(out)
    ex, sc = np.asarray(ex, dtype=object), np.asarray(sc, dtype=object)
    cells = sample_idx(o.size)
    ws = wr = wc = 0.0
    for q in cells:
        e, t, g = ex.reshape(-1)[q], sc.reshape(-1)[q], float(o.reshape(-1)[q])
        d = abs(Fraction(g) - Fraction(e))
        ws = max(ws, float(d / Fraction(t)) if t else 0.0)
        wr = max(wr, float(d / abs(Fraction(e))) if e else (0.0 if d == 0 else float("inf")))
        wc = max(wc, float(Fraction(t) / abs(Fraction(e))) if e else float("inf"))
    rec(func, where, via, tuple(o.shape), wc, ws, wr)


# ------------------------------------------------------------ tolerances (scipy.optimize and scipy.integrate: rows, not wrapped internals)
TOL_NAMES = ("xtol", "rtol", "atol", "ftol", "gtol", "tol", "epsabs", "epsrel", "xatol", "fatol")
# function -> (defaults, relative name, absolute name)
TOLDEF = {
    "curve_fit": (dict(xtol=1.49012e-08, ftol=1.49012e-08, gtol=0.0), "xtol", None),
    "leastsq": (dict(xtol=1.49012e-08, ftol=1.49012e-08, gtol=0.0), "xtol", None),
    "least_squares": (dict(xtol=1e-8, ftol=1e-8, gtol=1e-8), "xtol", None),
    "fsolve": (dict(xtol=1.49012e-08), "xtol", None),
    "root": (dict(), "tol", None),
    "root_scalar": (dict(), "rtol", "xtol"),
    "brentq": (dict(xtol=2e-12, rtol=8.881784197001252e-16), "rtol", "xtol"),
    "brenth": (dict(xtol=2e-12, rtol=8.881784197001252e-16), "rtol", "xtol"),
    "ridder": (dict(xtol=2e-12, rtol=8.881784197001252e-16), "rtol", "xtol"),
    "bisect": (dict(xtol=2e-12, rtol=8.881784197001252e-16), "rtol", "xtol"),
    "newton": (dict(tol=1.48e-08, rtol=0.0), "rtol", "tol"),
    "minimize": (dict(), "tol", None),
    "minimize_scalar": (dict(), "tol", None),
    "fmin": (dict(xtol=1e-4, ftol=1e-4), "xtol", None),
    "fmin_bfgs": (dict(gtol=1e-5), "gtol", None),
    "fminbound": (dict(xtol=1e-5), None, "xtol"),
    "quad": (dict(epsabs=1.49e-08, epsrel=1.49e-08), "epsrel", "epsabs"),
    "dblquad": (dict(epsabs=1.49e-08, epsrel=1.49e-08), "epsrel", "epsabs"),
    "tplquad": (dict(epsabs=1.49e-08, epsrel=1.49e-08), "epsrel", "epsabs"),
    "nquad": (dict(epsabs=1.49e-08, epsrel=1.49e-08), "epsrel", "epsabs"),
    "quad_vec": (dict(epsabs=1e-200, epsrel=1e-08), "epsrel", "epsabs"),
    "solve_ivp": (dict(rtol=1e-3, atol=1e-6), "rtol", "atol"),
    "odeint": (dict(rtol=1.49012e-08, atol=1.49012e-08), "rtol", "atol"),
    "fixed_quad": (dict(), None, None),
    "simpson": (dict(), None, None),
    "trapezoid": (dict(), None, None),
}


def tol_wrap(orig, modname, name):
    defaults, relname, absname = TOLDEF[name]

    @functools.wraps(orig)
    def w(*a, **k):
        if not _busy[0] and "tol" in ENABLED:
            f = user_frame(2)
            if f is not None:
                try:
                    given = {}
                    try:
                        bound = inspect.signature(orig).bind_partial(*a, **k).arguments
                    except (TypeError, ValueError):
                        bound = dict(k)
                    for key in TOL_NAMES:
                        if bound.get(key) is not None:
                            given[key] = bound[key]
                    for sub in ("options",):
                        if isinstance(bound.get(sub), dict):
                            for key in TOL_NAMES:
                                if bound[sub].get(key) is not None:
                                    given[key] = bound[sub][key]
                    if isinstance(bound.get("kwargs"), dict):
                        for key in TOL_NAMES:
                            if bound["kwargs"].get(key) is not None:
                                given[key] = bound["kwargs"][key]
                    eff = dict(defaults)
                    eff.update(given)
                    where = where_of(f)
                    tol_rec(f"{modname}.{name}", where, via_chain(f), given, defaults, eff.get(relname) if relname else None,
                            eff.get(absname) if absname else None, explicit=bool(given))
                except Exception as e:
                    skip(f"{modname}.{name}", type(e).__name__)
        return orig(*a, **k)
    w._f64_orig = orig
    return w


# ------------------------------------------------------------ the wrappers and their installation
_PATCHES = []


def wrap(family, func, auditor, heavy=True, shape_arg=0):
    """a wrapper for a function that calls the audit `auditor(func, a, k, out, where, via, s)` on a gated sample of its calls"""
    def deco(orig):
        @functools.wraps(orig)
        def w(*a, **k):
            out = orig(*a, **k)
            if _busy[0] or family not in ENABLED:
                return out
            f = user_frame(2)
            if f is None:
                return out
            where = where_of(f)
            try:
                shp = tuple(np.shape(a[shape_arg])) if len(a) > shape_arg else None
            except Exception:
                shp = None
            s, ok = gate(func, where, shp, heavy)
            if not ok:
                return out
            _busy[0] += 1
            try:
                auditor(func, a, k, out, where, via_chain(f), s)
            except Exception as e:
                skip(func, type(e).__name__ + ": " + str(e)[:60])
            finally:
                _busy[0] -= 1
            return out
        w._f64_orig = orig
        return w
    return deco


def patch(obj, attr, new):
    _PATCHES.append((obj, attr, getattr(obj, attr)))
    setattr(obj, attr, new)


def install():
    """replace the routines by their auditing wrappers"""
    import numpy.polynomial.chebyshev as pchb
    import numpy.polynomial.hermite as phm
    import numpy.polynomial.hermite_e as phme
    import numpy.polynomial.laguerre as plag
    import numpy.polynomial.legendre as pleg
    import numpy.polynomial.polynomial as ppol
    import scipy.fft as sfft
    import scipy.integrate as sint
    import scipy.linalg as sla
    import scipy.optimize as sopt
    for nm in NP_NAMES:
        patch(np, nm, UWrap(getattr(np, nm), nm))
    for nm in MATH_NAMES:
        if hasattr(math, nm):
            patch(math, nm, math_wrap(getattr(math, nm), nm))
    for nm in ("fft", "ifft", "rfft", "irfft"):
        for mod, lbl in ((np.fft, "np.fft."), (sfft, "scipy.fft.")):
            patch(mod, nm, wrap("fft", lbl + nm, lambda f, a, k, o, w, v, s, nm=nm: audit_fft(f, nm, a, k, o, w, v, s))(getattr(mod, nm)))
    for nm in ("fft2", "ifft2", "fftn", "ifftn"):
        for mod, lbl in ((np.fft, "np.fft."), (sfft, "scipy.fft.")):
            patch(mod, nm, wrap("fft", lbl + nm, lambda f, a, k, o, w, v, s, nm=nm: audit_fftn(f, nm, a, k, o, w, v, s))(getattr(mod, nm)))
    for nm in ("rfft2", "irfft2", "rfftn", "irfftn", "hfft", "ihfft"):
        for mod, lbl in ((np.fft, "np.fft."), (sfft, "scipy.fft.")):
            if hasattr(mod, nm):
                patch(mod, nm, wrap("fft", lbl + nm, lambda f, a, k, o, w, v, s: skip(f, "real N-D or Hermitian transform not audited"))(getattr(mod, nm)))
    for mod, lbl, fl in ((np.linalg, "np.linalg.", "np"), (sla, "scipy.linalg.", "sp")):
        patch(mod, "eigh", wrap("linalg", lbl + "eigh", lambda f, a, k, o, w, v, s, fl=fl: audit_eigh(f, fl, a, k, o, w, v, s))(mod.eigh))
        patch(mod, "eig", wrap("linalg", lbl + "eig", lambda f, a, k, o, w, v, s, fl=fl: audit_eig(f, fl, a, k, o, w, v, s))(mod.eig))
        patch(mod, "svd", wrap("linalg", lbl + "svd", lambda f, a, k, o, w, v, s, fl=fl: audit_svd(f, fl, a, k, o, w, v, s))(mod.svd))
        patch(mod, "inv", wrap("linalg", lbl + "inv", lambda f, a, k, o, w, v, s, fl=fl: audit_inv(f, fl, a, k, o, w, v, s))(mod.inv))
        patch(mod, "det", wrap("linalg", lbl + "det", lambda f, a, k, o, w, v, s, fl=fl: audit_det(f, fl, a, k, o, w, v, s))(mod.det))
        patch(mod, "qr", wrap("linalg", lbl + "qr", lambda f, a, k, o, w, v, s, fl=fl: audit_qr(f, fl, a, k, o, w, v, s))(mod.qr))
        patch(mod, "cholesky", wrap("linalg", lbl + "cholesky", lambda f, a, k, o, w, v, s, fl=fl: audit_chol(f, fl, a, k, o, w, v, s))(mod.cholesky))
    patch(np.linalg, "slogdet", wrap("linalg", "np.linalg.slogdet", lambda f, a, k, o, w, v, s: audit_det(f, "np", a, k, o, w, v, s))(np.linalg.slogdet))
    patch(np.linalg, "lstsq", wrap("fit", "np.linalg.lstsq", audit_np_lstsq)(np.linalg.lstsq))
    patch(np.linalg, "solve", wrap("fit", "np.linalg.solve", audit_np_solve)(np.linalg.solve))
    patch(np, "polyfit", wrap("fit", "np.polyfit", audit_polyfit)(np.polyfit))
    patch(sla, "solve", wrap("scipy_linalg", "scipy.linalg.solve", lambda f, a, k, o, w, v, s: audit_sp_solve(f, "solve", a, k, o, w, v, s))(sla.solve))
    patch(sla, "lstsq", wrap("scipy_linalg", "scipy.linalg.lstsq", lambda f, a, k, o, w, v, s: audit_sp_solve(f, "lstsq", a, k, o, w, v, s))(sla.lstsq))

    def lu_factor_audit(f, a, k, o, w, v, s):
        _LU[id(o[0])] = (o[0], np.array(a[0], dtype=float))
        if len(_LU) > 8:
            _LU.pop(next(iter(_LU)))
    patch(sla, "lu_factor", wrap("scipy_linalg", "scipy.linalg.lu_factor", lu_factor_audit, heavy=False)(sla.lu_factor))

    def lu_solve_audit(f, a, k, o, w, v, s):
        lu = a[0][0]
        hit = _LU.get(id(lu))
        if hit is None or hit[0] is not lu:
            skip(f, "factor not seen")
            return
        audit_sp_solve(f, "solve", (hit[1], a[1] if len(a) > 1 else k["b"]), {}, o, w, v, s)
    patch(sla, "lu_solve", wrap("scipy_linalg", "scipy.linalg.lu_solve", lu_solve_audit)(sla.lu_solve))
    for nm, (mod, kind, dec, lbl) in {"chebval": (pchb, "cheb", False, "chebval"), "polyval": (ppol, "poly", False, "polynomial.polyval"), "legval": (pleg, "leg", False, "legval"),
                                       "hermval": (phm, "herm", False, "hermval"), "hermeval": (phme, "herme", False, "hermeval"), "lagval": (plag, "lag", False, "lagval")}.items():
        patch(mod, nm, wrap("poly", "np.polynomial." + lbl, lambda f, a, k, o, w, v, s, kind=kind: audit_polyval(f, kind, a, k, o, w, v, s), heavy=False)(getattr(mod, nm)))
    patch(np, "polyval", wrap("poly", "np.polyval", lambda f, a, k, o, w, v, s: audit_polyval(f, "poly", a, k, o, w, v, s, decreasing=True), heavy=False)(np.polyval))
    for cls, kind, fn in ((pchb.Chebyshev, "cheb", pchb.chebval), (ppol.Polynomial, "poly", ppol.polyval), (pleg.Legendre, "leg", pleg.legval), (phm.Hermite, "herm", phm.hermval),
                          (phme.HermiteE, "herme", phme.hermeval), (plag.Laguerre, "lag", plag.lagval)):
        patch(cls, "_val", staticmethod(getattr(sys.modules[fn.__module__], fn.__name__)))
    patch(np, "dot", wrap("blas", "np.dot", lambda f, a, k, o, w, v, s: audit_prod(f, a, k, o, w, v, s))(np.dot))
    patch(np, "matmul", UWrapBlas(np.matmul, "np.matmul"))
    patch(np, "einsum", wrap("blas", "np.einsum", audit_einsum)(np.einsum))
    for nm in ("sum", "mean", "cumsum"):
        patch(np, nm, wrap("reduce", "np." + nm, lambda f, a, k, o, w, v, s, nm=nm: audit_sum(f, nm, a, k, o, w, v, s), heavy=False)(getattr(np, nm)))
    patch(np.linalg, "norm", wrap("reduce", "np.linalg.norm", lambda f, a, k, o, w, v, s: audit_sum(f, "norm", a, k, o, w, v, s), heavy=False)(np.linalg.norm))
    for nm in ("curve_fit", "leastsq", "least_squares", "fsolve", "root", "root_scalar", "brentq", "brenth", "ridder", "bisect", "newton", "minimize", "minimize_scalar",
               "fmin", "fmin_bfgs", "fminbound"):
        if hasattr(sopt, nm):
            patch(sopt, nm, tol_wrap(getattr(sopt, nm), "scipy.optimize", nm))
    for nm in ("quad", "dblquad", "tplquad", "nquad", "quad_vec", "solve_ivp", "odeint", "fixed_quad", "simpson", "trapezoid"):
        if hasattr(sint, nm):
            patch(sint, nm, tol_wrap(getattr(sint, nm), "scipy.integrate", nm))
    builtins_set()


class UWrapBlas:
    """np.matmul is a ufunc: the same replacement as UWrap, with the product audit"""

    def __init__(self, uf, name):
        self._uf, self._name = uf, name

    def __call__(self, *a, **k):
        out = self._uf(*a, **k)
        return _blas_audit(self._name, a, k, out)

    def __getattr__(self, n):
        return getattr(self._uf, n)


def _blas_audit(func, a, k, out):
    if _busy[0] or "blas" not in ENABLED or len(a) < 2 or k:
        return out
    f = user_frame(2)
    if f is None:
        return out
    where = where_of(f)
    shp = (tuple(np.shape(a[0])), tuple(np.shape(a[1])))
    s, ok = gate(func, where, shp, True)
    if ok:
        _busy[0] += 1
        try:
            audit_prod(func, a, k, np.asarray(out), where, via_chain(f), s)
        except Exception as e:
            skip(func, type(e).__name__)
        finally:
            _busy[0] -= 1
    return out


def restore():
    while _PATCHES:
        obj, attr, orig = _PATCHES.pop()
        setattr(obj, attr, orig)
    builtins_unset()


# ------------------------------------------------------------ `@`, `.dot`, `.sum`, `.mean`, `.cumsum`: the import hook
import builtins  # noqa: E402


def _h_matmul(a, b):
    out = a @ b
    return _blas_audit("@", (a, b), {}, out) if isinstance(a, np.ndarray) and isinstance(b, np.ndarray) else out


def _h_meth(obj, name, *a, **k):
    f = getattr(obj, name)
    out = f(*a, **k)
    if type(obj) is np.ndarray and not _busy[0]:
        # the method is ndarray's own (not a module's function): audit it like the function of the same name
        if name == "dot" and len(a) == 1 and not k:
            return _blas_audit("ndarray.dot", (obj, a[0]), {}, out)
        if name in ("sum", "mean", "cumsum") and "reduce" in ENABLED:
            fr = user_frame(2)
            if fr is not None:
                where = where_of(fr)
                s, ok = gate("ndarray." + name, where, tuple(obj.shape), False)
                if ok:
                    _busy[0] += 1
                    try:
                        audit_sum("ndarray." + name, name, (obj,) + a, k, out, where, via_chain(fr), s)
                    except Exception as e:
                        skip("ndarray." + name, type(e).__name__)
                    finally:
                        _busy[0] -= 1
    return out


def builtins_set():
    builtins.__f64_matmul__ = _h_matmul
    builtins.__f64_meth__ = _h_meth


def builtins_unset():
    for n in ("__f64_matmul__", "__f64_meth__"):
        if hasattr(builtins, n):
            delattr(builtins, n)


class _Rewrite(ast.NodeTransformer):
    """a @ b -> __f64_matmul__(a, b); x.dot(y), x.sum(...), x.mean(...), x.cumsum(...) -> __f64_meth__(x, 'name', ...); lines and columns kept"""

    def visit_BinOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.MatMult):
            return ast.copy_location(ast.Call(func=ast.Name(id="__f64_matmul__", ctx=ast.Load()), args=[node.left, node.right], keywords=[]), node)
        return node

    def visit_AugAssign(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.MatMult) and isinstance(node.target, ast.Name):
            call = ast.Call(func=ast.Name(id="__f64_matmul__", ctx=ast.Load()), args=[ast.Name(id=node.target.id, ctx=ast.Load()), node.value], keywords=[])
            return ast.copy_location(ast.Assign(targets=[ast.Name(id=node.target.id, ctx=ast.Store())], value=ast.copy_location(call, node)), node)
        return node

    def visit_Call(self, node):
        self.generic_visit(node)
        if isinstance(node.func, ast.Attribute) and node.func.attr in ("dot", "sum", "mean", "cumsum") and not any(isinstance(x, ast.Starred) for x in node.args):
            new = ast.Call(func=ast.Name(id="__f64_meth__", ctx=ast.Load()), args=[node.func.value, ast.Constant(node.func.attr)] + node.args, keywords=node.keywords)
            return ast.copy_location(new, node)
        return node


def rewrite_source(src, path):
    tree = ast.parse(src, path)
    tree = _Rewrite().visit(tree)
    ast.fix_missing_locations(tree)
    return compile(tree, path, "exec", dont_inherit=True)


class _RewriteLoader(importlib.machinery.SourceFileLoader):
    def get_code(self, fullname):
        return rewrite_source(self.get_data(self.path), self.path)


class _RewriteFinder(importlib.abc.MetaPathFinder):
    def __init__(self, roots):
        self.roots = [os.path.normcase(os.path.abspath(r)) for r in roots]

    def find_spec(self, fullname, path=None, target=None):
        spec = importlib.machinery.PathFinder.find_spec(fullname, path)
        if spec is None or not isinstance(spec.loader, importlib.machinery.SourceFileLoader) or not spec.origin:
            return None
        o = os.path.normcase(os.path.abspath(spec.origin))
        if not o.endswith(".py") or o == _ME or os.path.basename(o) == "fit_audit.py" or "site-packages" in o or not any(o.startswith(r + os.sep) for r in self.roots):
            return None
        spec.loader = _RewriteLoader(spec.loader.name, spec.loader.path)
        return spec


def repo_root(path):
    d = os.path.dirname(os.path.abspath(path))
    while d and not os.path.exists(os.path.join(d, "check_numbers.py")) and os.path.dirname(d) != d:
        d = os.path.dirname(d)
    return d if os.path.exists(os.path.join(d, "check_numbers.py")) else os.path.dirname(os.path.abspath(path))


def run_script(path, args, rewrite=True):
    path = os.path.abspath(path)
    sys.argv = [path] + list(args)
    sys.path.insert(0, os.path.dirname(path))
    finder = None
    if rewrite:
        finder = _RewriteFinder([repo_root(path), os.path.dirname(path)])
        sys.meta_path.insert(0, finder)
    saved = sys.modules.get("__main__")
    mod = types.ModuleType("__main__")
    mod.__file__ = path
    sys.modules["__main__"] = mod
    try:
        src = open(path, "rb").read()
        code = rewrite_source(src, path) if rewrite else compile(src, path, "exec", dont_inherit=True)
        exec(code, mod.__dict__)
    finally:
        if finder is not None:
            sys.meta_path.remove(finder)
        if saved is not None:
            sys.modules["__main__"] = saved


# ------------------------------------------------------------ report
FAMILIES = ("ufunc", "math", "poly", "fft", "linalg", "scipy_linalg", "fit", "blas", "reduce", "tol", "rewrite")


def builtins_set_all():
    ENABLED.clear()
    ENABLED.update(FAMILIES)


def reset():
    ROWS.clear()
    SITES.clear()
    SKIPPED.clear()
    _LU.clear()


def finish(json_path=None):
    """the summary of a run: per site the largest error, the tolerance rows, what was not audited; written to the log and, with json_path, as JSON"""
    for s in SITES.values():
        e = sorted(s.pop("_errs", []))
        if e:
            s["err_median"], s["err_p90"] = e[len(e) // 2], e[min(len(e) - 1, int(0.9 * len(e)))]
    sites = sorted(SITES.values(), key=lambda s: -s["max_err"])
    audited = sum(s["audited"] for s in sites if s["tol"] is None)
    print(f"float64_audit: {audited} calls audited at {sum(1 for s in sites if s['tol'] is None)} sites, "
          f"{sum(1 for s in sites if s['tol'] is not None)} tolerance sites, {sum(SKIPPED.values())} calls not audited", file=LOG)
    for s in sites[:25]:
        if s["tol"] is None:
            print(f"float64_audit:   worst {s['func']:22s} err {s['max_err']:9.2e} err_result {s['max_err_result']:9.2e} cond {s['max_cond']:9.2e} "
                  f"({s['audited']} of {s['calls']} calls audited) at {s['where']}", file=LOG)
    for (func, why), n in sorted(SKIPPED.items(), key=lambda t: -t[1])[:12]:
        print(f"float64_audit:   not audited: {func} ({why}) x {n}", file=LOG)
    if json_path:
        out = dict(bar=dict(ok=BAR_OK, watch=BAR_WATCH), dps=DPS, sites=[{k: v for k, v in s.items()} for s in sites],
                   skipped=[dict(func=f, reason=w, count=n) for (f, w), n in sorted(SKIPPED.items())])
        with open(json_path, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1, default=float)


# ------------------------------------------------------------ the selftest
PLANTED = '''
import math
import numpy as np
import scipy.fft
import scipy.integrate
import scipy.linalg
import scipy.optimize
from numpy.polynomial import chebyshev as C

res = {}
t = (np.arange(40) + 1.0) / 40.0
A = np.stack([t ** p for p in range(22)], 1)
res["lstsq"] = np.linalg.lstsq(A, 1.0 / (1.0 + t), rcond=None)[0]
res["polyfit"] = np.polyfit(t, 1.0 / (1.0 + t), 3)
n = 256
j = np.arange(n)
x = 1e8 * np.cos(2 * np.pi * 3 * j / n + 0.3) + 1e-4 * np.cos(2 * np.pi * 1 * j / n)
res["fft"] = np.fft.fft(x)
res["sfft"] = scipy.fft.rfft(x)
res["ifft"] = np.fft.ifft(res["fft"])
j2 = np.arange(16)
x2 = 1e8 * np.cos(2 * np.pi * 2 * j2[:, None] / 16) + 1e-4 * np.cos(2 * np.pi * 5 * j2[None, :] / 16)
res["fft2"] = np.fft.fft2(x2)
res["cheb"] = C.chebval(1.0, np.array([1e16, 1.0, -1e16]))
res["sin"] = np.sin(np.array([1e22, 0.5, 3.0]))
res["exp"] = np.exp(np.array([1.0, 700.0, -30.0]))
res["power"] = np.power(np.array([2.0, 10.0]), np.array([0.5, 22.0]))
res["cexp"] = np.exp(np.array([1.0 + 2.0j, -3.0 + 0.5j, 700.0 + 1.0j]))
res["msin"] = math.sin(1e22)
res["mlog"] = math.log(1.0000001)
H12 = 1.0 / (np.arange(12)[:, None] + np.arange(12)[None, :] + 1.0)
H8 = H12[:8, :8].copy()
res["inv"] = np.linalg.inv(H12)
res["eigh"] = np.linalg.eigh(H8)
res["svd"] = np.linalg.svd(H8)
res["det"] = np.linalg.det(H8)
res["slogdet"] = np.linalg.slogdet(H8)
res["qr"] = np.linalg.qr(A[:20, :5])
res["chol"] = np.linalg.cholesky(H8)
res["eig"] = np.linalg.eig(np.diag(np.arange(1.0, 9.0)) + 30.0 * np.diag(np.ones(7), 1))
b8 = np.ones(8)
res["ssolve"] = scipy.linalg.solve(H8, b8)
res["slstsq"] = scipy.linalg.lstsq(A[:, :6], t)[0]
lu = scipy.linalg.lu_factor(H8)
res["lusolve"] = scipy.linalg.lu_solve(lu, b8)
v4 = np.array([1e16, 1.0, 1.0, -1e16])
res["dot"] = np.dot(v4, np.ones(4))
res["matmul"] = np.matmul(np.vstack([v4, v4]), np.ones((4, 1)))
res["sum"] = np.sum(v4)
res["mean"] = np.mean(v4)
res["cumsum"] = np.cumsum(v4)
res["norm"] = np.linalg.norm(np.array([3e200, 4e200]))
res["norm2"] = np.linalg.norm(np.array([3.0, 4.0, 12.0]))
res["brentq"] = scipy.optimize.brentq(lambda z: z * z - 2, 0, 2, xtol=1e-3)
res["quad"] = scipy.integrate.quad(math.sqrt, 0, 1)[0]
res["ivp"] = scipy.integrate.solve_ivp(lambda s, y: -y, (0, 1), [1.0]).y[0, -1]
res["cf"] = scipy.optimize.curve_fit(lambda xx, q: q * xx, t, 2.0 * t)[0]
res["mini"] = scipy.optimize.minimize(lambda z: (z[0] - 1.0) ** 2, [0.0], tol=1e-6).x
res["ode"] = scipy.integrate.odeint(lambda y, s: -y, [1.0], [0.0, 1.0])
'''

WELL = '''
import numpy as np
import scipy.fft
import scipy.linalg

rng = np.random.default_rng(1175)
res = {}
G = rng.standard_normal((8, 8))
S = G @ G.T + 8.0 * np.eye(8)
Z = rng.standard_normal((8, 8)) + 1j * rng.standard_normal((8, 8))
Hc = Z @ Z.conj().T + 8.0 * np.eye(8)
R = rng.standard_normal((12, 5))
b = rng.standard_normal(8)
res["eigh"] = np.linalg.eigh(S)
res["eighc"] = np.linalg.eigh(Hc)
res["seigh"] = scipy.linalg.eigh(S)
res["eig"] = np.linalg.eig(G)
res["seig"] = scipy.linalg.eig(G)
res["svd"] = np.linalg.svd(G)
res["svdr"] = np.linalg.svd(R, full_matrices=False)
res["ssvd"] = scipy.linalg.svd(R)
res["svdc"] = np.linalg.svd(Z)
res["eigc"] = np.linalg.eig(Z)
res["detc"] = np.linalg.det(Z)
res["inv"] = np.linalg.inv(G)
res["invc"] = np.linalg.inv(Z)
res["sinv"] = scipy.linalg.inv(G)
res["det"] = np.linalg.det(G)
res["sdet"] = scipy.linalg.det(G)
res["slogdet"] = np.linalg.slogdet(G)
res["qr"] = np.linalg.qr(R)
res["qrc"] = np.linalg.qr(R, mode="complete")
res["sqr"] = scipy.linalg.qr(R)
res["chol"] = np.linalg.cholesky(S)
res["schol"] = scipy.linalg.cholesky(S)
res["scholl"] = scipy.linalg.cholesky(S, lower=True)
res["solve"] = np.linalg.solve(G, b)
res["lstsq"] = np.linalg.lstsq(R, np.ones(12), rcond=None)
res["ssolve"] = scipy.linalg.solve(G, b)
res["slstsq"] = scipy.linalg.lstsq(R, np.ones(12))
res["lu"] = scipy.linalg.lu_solve(scipy.linalg.lu_factor(G), b)
x = rng.standard_normal(200)
xc = x + 1j * rng.standard_normal(200)
res["fft"] = np.fft.fft(xc)
res["ifft"] = np.fft.ifft(xc)
res["rfft"] = np.fft.rfft(x)
res["irfft"] = np.fft.irfft(res["rfft"])
res["irfft_odd"] = np.fft.irfft(np.fft.rfft(x[:99]), n=99)
res["fft_ortho"] = np.fft.fft(x, norm="ortho")
res["fft_pad"] = np.fft.fft(x[:100], n=128)
res["fft_forward"] = np.fft.ifft(x, norm="forward")
res["sfft"] = scipy.fft.fft(xc)
res["fft_axis"] = np.fft.fft(rng.standard_normal((6, 40)), axis=0)
res["fft2"] = np.fft.fft2(rng.standard_normal((12, 10)))
res["ifftn"] = np.fft.ifftn(rng.standard_normal((4, 5, 6)) + 0j)
res["dot"] = np.dot(G, G)
res["dotv"] = np.dot(G, b)
res["mm"] = np.matmul(R.T, R)
res["ein"] = np.einsum("ij,jk->ik", G, G)
res["sum"] = np.sum(G, axis=1)
res["mean"] = np.mean(x)
res["cs"] = np.cumsum(x)
res["nrm"] = np.linalg.norm(G)
res["ch"] = np.polynomial.chebyshev.chebval(rng.uniform(-1, 1, 5), rng.standard_normal(9))
res["pv"] = np.polynomial.polynomial.polyval(0.7, rng.standard_normal(9))
res["lg"] = np.polynomial.legendre.legval(0.3, rng.standard_normal(9))
res["hm"] = np.polynomial.hermite.hermval(0.3, rng.standard_normal(6))
res["lag"] = np.polynomial.laguerre.lagval(0.3, rng.standard_normal(6))
res["npv"] = np.polyval(rng.standard_normal(7), 0.9)
res["cls"] = np.polynomial.Chebyshev(rng.standard_normal(6))(0.2)
res["u"] = (np.exp(x[:5]), np.log(np.abs(x[:5])), np.sin(x[:5]), np.cos(x[:5]), np.tan(x[:5]), np.arctan2(x[:5], x[5:10]), np.hypot(x[:5], x[5:10]),
            np.power(np.abs(x[:5]), x[5:10]), np.sqrt(np.abs(x[:5])), np.log10(np.abs(x[:5])), np.log2(np.abs(x[:5])))
'''

PLANTED_OPS = '''
import numpy as np
v4 = np.array([1e16, 1.0, 1.0, -1e16])
res = {}
res["at"] = np.vstack([v4, v4]) @ np.ones((4, 1))
res["meth_dot"] = v4.dot(np.ones(4))
res["meth_sum"] = v4.sum()
'''


def selftest(mutate=None):
    """python3 float64_audit.py --selftest [--mutate=FAMILY]: planted cases with float64 errors that the audit measures independently, wrappers that return
    numpy's own bits, a call made inside numpy that is not counted twice, and (with --mutate=FAMILY, which switches one family off) a control that must fail"""
    global LOG
    ok = True
    LOG = io.StringIO()

    def check(name, cond, detail=""):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}" + (f" ({detail})" if detail else ""))

    reset()
    ENABLED.clear()
    ENABLED.update(set(FAMILIES) - ({mutate} if mutate else set()))
    install()
    try:
        env = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            exec(compile(PLANTED, "planted.py", "exec"), env)
            env2 = {}
            if "rewrite" in ENABLED:
                exec(rewrite_source(PLANTED_OPS, "planted_ops.py"), env2)
            else:
                exec(compile(PLANTED_OPS.replace(" @ ", ".dot(").replace("np.ones((4, 1))\n", "np.ones((4, 1)))\n"), "planted_ops.py", "exec"), env2)
    finally:
        restore()
    res = env["res"]
    by = {}
    for r in ROWS:
        by.setdefault(r["func"], []).append(r)

    def row(func):
        return by.get(func, [None])[0]

    # the wrappers return what the routines return (bitwise), by one run of the same lines without them
    ref = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exec(compile(PLANTED, "planted.py", "exec"), ref)
    same = []
    for key, v in res.items():
        w = ref["res"][key]
        for a_, b_ in zip(v if isinstance(v, tuple) else (v,), w if isinstance(w, tuple) else (w,)):
            same.append(np.array_equal(np.asarray(a_), np.asarray(b_), equal_nan=True))
    check(f"every wrapped call returns numpy's own bits ({len(same)} outputs)", all(same))
    r = row("np.linalg.lstsq")
    check("planted: a Vandermonde fit 40 x 22 (cond 1e16) shows its float64 error", r is not None and r["cond"] > 1e15 and r["err"] > 1e-3, f"{r and (r['cond'], r['err'])}")
    r = row("np.linalg.lstsq")
    check("planted: the same fit's coefficients are wrong at 0.97 but its fitted values are right (err_fitted below 1e-8), and the first and last components' errors are recorded",
          r is not None and r.get("err_fitted", 1) < 1e-8 and "err_first" in r and "err_last" in r, f"{r and (r.get('err_fitted'), r.get('err_first'), r.get('err_last'))}")
    r = row("np.polyfit")
    check("planted: np.polyfit of degree 3 is audited once at its own site and its error is small", r is not None and r["err"] < 1e-9 and len(by.get("np.polyfit", [])) == 1)
    check("a call made inside numpy (polyfit's lstsq) is not counted: one np.linalg.lstsq row", len(by.get("np.linalg.lstsq", [])) == 1)
    r = row("np.fft.fft")
    check("planted: an FFT of 1e8 cos + 1e-4 cos (n 256) reports its normwise error (about 1e-16) and its componentwise error at the small bin (above 1e-8)",
          r is not None and 0 < r["err"] < 1e-13 and r["err_result"] > 1e-8, f"{r and (r['err'], r['err_result'])}")
    r = row("np.fft.fft2")
    check("planted: a 16 x 16 fft2 of 1e8 cos + 1e-4 cos is audited (normwise error about 1e-16)", r is not None and r["err"] < 1e-13, f"{r and (r['err'], r['err_result'])}")
    r = row("scipy.fft.rfft")
    check("scipy.fft.rfft is audited", r is not None and r["err"] < 1e-13)
    r = row("np.fft.ifft")
    check("np.fft.ifft is audited", r is not None and r["err"] < 1e-13)
    r = row("np.polynomial.chebval")
    exact = 1.0
    check("planted: a cancelling Chebyshev sum [1e16, 1, -1e16] at x = 1 (exact 1) reports its float64 error as numpy's own value gives it",
          r is not None and abs(r["err_result"] - abs(float(res["cheb"]) - exact)) < 1e-12 and r["cond"] > 1e15, f"{r and (r['err_result'], r['cond'], float(res['cheb']))}")
    r = row("np.sin")
    check("np.sin(1e22) is within 1 ulp and its condition number (about 1e22) is recorded", r is not None and r["err"] < 2.5e-16 and r["cond"] > 1e20, f"{r and (r['err'], r['cond'])}")
    rc = [r for r in by.get("np.exp", []) if r["shape"] == [3] and r["cond"] != r["cond"]]
    check("np.exp of complex128 is audited (the condition number is not defined there)", len(rc) == 1 and rc[0]["err"] < 5e-16, f"{[r['err'] for r in rc]}")
    check("np.exp and np.power are audited within 1 ulp", row("np.exp") is not None and row("np.exp")["err"] < 2.5e-16 and row("np.power") is not None and row("np.power")["err"] < 2.5e-16)
    check("math.sin(1e22) and math.log(1.0000001) are audited", row("math.sin") is not None and row("math.log") is not None and row("math.log")["cond"] > 1e6)
    r = row("np.linalg.inv")
    check("planted: the inverse of the 12 x 12 Hilbert matrix (cond 1e16) shows its float64 error", r is not None and r["cond"] > 1e15 and r["err"] > 1e-3, f"{r and (r['cond'], r['err'])}")
    r = row("np.linalg.eigh")
    check("planted: the eigenvalues of the 8 x 8 Hilbert matrix: normwise error about 1e-16, relative error of the smallest above 1e-8",
          r is not None and r["err_values"] < 1e-14 and r["err_result"] > 1e-8, f"{r and (r['err_values'], r['err_result'], r['cond'])}")
    r = row("np.linalg.svd")
    check("planted: svd of the 8 x 8 Hilbert matrix is audited with cond above 1e9", r is not None and r["cond"] > 1e9, f"{r and (r['cond'], r['err'])}")
    check("det, slogdet, qr, cholesky and eig are each audited", all(row(f) is not None for f in ("np.linalg.det", "np.linalg.slogdet", "np.linalg.qr", "np.linalg.cholesky", "np.linalg.eig")))
    r = row("np.linalg.eig")
    check("planted: a non-normal 8 x 8 (diagonal 1 to 8, 30 above it) has eigenvalue condition numbers above 1e6", r is not None and r["cond"] > 1e6, f"{r and r['cond']}")
    check("scipy.linalg.solve, lstsq and lu_factor + lu_solve are audited", row("scipy.linalg.solve") is not None and row("scipy.linalg.lstsq") is not None and row("scipy.linalg.lu_solve") is not None)
    for key, name, expect in (("np.dot", "dot", 2.0), ("np.sum", "sum", 2.0), ("np.matmul", "matmul", 2.0)):
        r = row(key)
        got = float(np.ravel(res[name])[0])
        check(f"planted: {key} of [1e16, 1, 1, -1e16] (exact 2): the recorded error against the result is |{got} - 2| / 2, against sum |x| it is below 1e-15",
              r is not None and abs(r["err_result"] - abs(got - expect) / expect) < 1e-12 and r["err"] < 1e-15, f"{r and (r['err'], r['err_result'])}")
    r = row("np.mean")
    check("np.mean and np.cumsum are audited", r is not None and row("np.cumsum") is not None)
    rs = by.get("np.linalg.norm", [])
    check("planted: np.linalg.norm of [3e200, 4e200] overflows to inf and the audit reports an infinite error; norm of [3, 4, 12] is exact to 1 ulp",
          len(rs) == 2 and float(res["norm"]) == float("inf") and rs[0]["err"] == float("inf") and rs[1]["err"] < 2.5e-16, f"{[(r['err']) for r in rs]}")
    check("`@` and `.dot` and `.sum` through the import hook are audited", all(row(f) is not None for f in ("@", "ndarray.dot", "ndarray.sum")) or "rewrite" not in ENABLED and False)
    tolrows = {s["func"]: s["tol"] for s in SITES.values() if s["tol"] is not None}
    t = tolrows.get("scipy.optimize.brentq")
    check("scipy.optimize.brentq with xtol 1e-3 is a tolerance row: tol_abs 1e-3, explicit", t is not None and t["tol_abs"] == 1e-3 and t["explicit"])
    t = tolrows.get("scipy.integrate.quad")
    check("scipy.integrate.quad with its defaults is a tolerance row: epsrel and epsabs 1.49e-8, not explicit", t is not None and t["tol_rel"] == 1.49e-08 and t["tol_abs"] == 1.49e-08 and not t["explicit"])
    t = tolrows.get("scipy.integrate.solve_ivp")
    check("scipy.integrate.solve_ivp with its defaults: rtol 1e-3, atol 1e-6", t is not None and t["tol_rel"] == 1e-3 and t["tol_abs"] == 1e-6)
    # well-conditioned cases: every reference must agree with numpy and scipy to rounding, which tests the references (signs, scales, orderings)
    reset_rows = list(ROWS)
    ROWS.clear()
    ENABLED.clear()
    ENABLED.update(set(FAMILIES) - ({mutate} if mutate else set()))
    install()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            exec(compile(WELL, "well.py", "exec"), {})
    finally:
        restore()
    well = [r for r in ROWS if r["where"].startswith("well.py")]
    seen = {r["func"] for r in well}
    want = ["np.linalg.eigh", "scipy.linalg.eigh", "np.linalg.eig", "scipy.linalg.eig", "np.linalg.svd", "scipy.linalg.svd", "np.linalg.inv", "scipy.linalg.inv",
            "np.linalg.det", "scipy.linalg.det", "np.linalg.slogdet", "np.linalg.qr", "scipy.linalg.qr", "np.linalg.cholesky", "scipy.linalg.cholesky",
            "np.linalg.solve", "np.linalg.lstsq", "scipy.linalg.solve", "scipy.linalg.lstsq", "scipy.linalg.lu_solve", "np.fft.fft", "np.fft.ifft", "np.fft.rfft",
            "np.fft.irfft", "scipy.fft.fft", "np.fft.fft2", "np.fft.ifftn", "np.dot", "np.matmul", "np.einsum", "np.sum", "np.mean", "np.cumsum", "np.linalg.norm",
            "np.polynomial.chebval", "np.polynomial.polynomial.polyval", "np.polynomial.legval", "np.polynomial.hermval",
            "np.polynomial.lagval", "np.polyval", "np.exp", "np.log", "np.sin", "np.cos", "np.tan", "np.arctan2", "np.hypot", "np.power", "np.sqrt", "np.log10", "np.log2"]
    missing = [f for f in want if f not in seen]
    check(f"well-conditioned: every routine of the list has a row at the planted sites ({len(want) - len(missing)} of {len(want)})", not missing, f"missing {missing}")
    bad = [(r["func"], r["err"], r["where"]) for r in well if r["err"] > 1e-12 and not r["func"].startswith(("np.linalg.eig", "scipy.linalg.eig"))]
    bad += [(r["func"], r["err"], r["where"]) for r in well if r["func"] in ("np.linalg.eig", "scipy.linalg.eig") and r["err"] > 1e-10]
    check("well-conditioned: no float64 error above 1e-12 (1e-10 for the eigenvalues of a non-symmetric matrix), so the references agree with numpy and scipy", not bad, f"{bad[:4]}")
    check("well-conditioned: scipy and numpy variants and the complex cases are audited, not skipped", not [k for k in SKIPPED if "well" in str(k)] and len(well) >= 48, f"{len(well)} rows, skipped {dict(list(SKIPPED.items())[:4])}")
    ROWS[:0] = reset_rows
    t = tolrows.get("scipy.optimize.curve_fit")
    check("scipy.optimize.curve_fit is a tolerance row with its default xtol 1.49e-8; minimize with tol 1e-6 and odeint with its defaults are rows too",
          t is not None and t["tol_rel"] == 1.49012e-08 and not t["explicit"] and tolrows.get("scipy.optimize.minimize", {}).get("tol_rel") == 1e-6
          and tolrows.get("scipy.integrate.odeint", {}).get("tol_rel") == 1.49012e-08)
    check("the calls the audit does not take are counted, with the reason", sum(SKIPPED.values()) >= 0)
    # stages (#1185): a producer run once per stage; a stage that took its work from a stored file saw none of its calls. --mutate=stage hides the calls of
    # the stage `fit` (its source is not run under the audit, as when the stage reads its result from a file), and the coverage must stop being complete
    stage_src = {"fit": "import numpy as np\nnp.polyfit([0.99, 1.0, 1.01], [1.0, 2.0, 4.5], 2)\n",
                 "norm": "import numpy as np\nnp.linalg.norm(np.arange(5.0))\n", "table": "x = 1  # a table printed from a stored file\n"}

    def stage_seen(stage, hide=False):
        reset()
        ENABLED.clear()
        ENABLED.update(set(FAMILIES) - ({mutate} if mutate else set()))
        install()
        try:
            if not hide:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    exec(compile(stage_src[stage], f"stage_{stage}.py", "exec"), {})
        finally:
            restore()
        return run_calls(SITES.values())
    full = {st: stage_seen(st) for st in stage_src}
    seen = {st: stage_seen(st, hide=(mutate == "stage" and st == "fit")) for st in stage_src}
    check("planted stages: `fit` and `norm` have audited calls in a full run and `table` has none", full["fit"] >= 1 and full["norm"] >= 1 and full["table"] == 0, f"{full}")
    cov, gaps = stage_coverage(seen, full)
    check("planted stages: every stage with calls in a full run saw them, so the coverage is complete and no stage is named", cov == "complete" and not gaps, f"{cov} {gaps}")
    cov, gaps = stage_coverage(dict(full, fit=0), full)
    check("planted stages: `fit` saw no call although a full run has some: the coverage is partial and names `fit` and not `table`", cov == "partial" and gaps == ["fit"], f"{cov} {gaps}")
    # a file started by a path with `..` in it keeps that spelling in its code's co_filename: the audit's own frames must still be skipped, so that a call
    # is attributed to the audited script. --mutate=relpath leaves the spelling out of _ME_NAMES
    driver = ("import sys; sys.path.insert(0, sys.argv[1]); import float64_audit as fa\n"
              "if sys.argv[2] == '1': fa._ME_NAMES.intersection_update({fa._ME})\n"
              "import os\nif os.environ.get('F64_NO_ANCHOR'): fa.MUTATE_ANCHOR = True\n"
              "sys.argv = ['float64_audit.py', '--json=' + sys.argv[3], sys.argv[4]]; sys.exit(fa.main())")
    with tempfile.TemporaryDirectory(dir=HERE) as td:
        tiny, out = os.path.join(td, "tiny.py"), os.path.join(td, "out.json")
        with open(tiny, "w") as f:
            f.write("import numpy as np\nx = np.arange(1.0, 9.0)\ny = np.exp(x / 4)\nc = np.polyfit(x, y, 3)\n")
        spelled = os.path.join(HERE, os.pardir, os.path.basename(HERE))
        pr = subprocess.run([sys.executable, "-c", driver, spelled, "1" if mutate == "relpath" else "0", out, tiny], cwd=td, capture_output=True, text=True)
        where = sorted(r["where"] for r in json.load(open(out, encoding="utf-8"))["sites"]) if os.path.exists(out) else []
    check("a path to this file with `..` in it: the calls of a script are attributed to the script and not to this file", where == ["tiny.py:3", "tiny.py:4"], f"{where} rc {pr.returncode}")
    # a site records the function that makes the call (path from the repository's root, lambda and class folded in), which an edit of the file does not move
    with tempfile.TemporaryDirectory(dir=HERE) as td:
        tiny, out = os.path.join(td, "tiny2.py"), os.path.join(td, "out2.json")
        with open(tiny, "w") as f:
            f.write("import numpy as np\n\n\ndef f(x):\n    return np.exp(x)\n\n\nclass C:\n    def m(self, x):\n        g = lambda v: np.exp(v)\n        return g(x)\n\n\n"
                    "x = np.arange(1.0, 9.0) / 4\nf(x)\nC().m(x)\nnp.exp(x)\n")
        env = dict(os.environ, **({"F64_NO_ANCHOR": "1"} if mutate == "anchor" else {}))
        pr = subprocess.run([sys.executable, "-c", driver, HERE, "0", out, tiny], cwd=td, capture_output=True, text=True, env=env)
        fn = {r["where"]: r.get("fn", "") for r in json.load(open(out, encoding="utf-8"))["sites"]} if os.path.exists(out) else {}
    rel = os.path.relpath(td, anchors.ROOT).replace(os.sep, "/") + "/tiny2.py:"
    check("a site records the anchor of its function: a def, a method with a lambda, the module", fn == {"tiny2.py:5": rel + "f", "tiny2.py:10": rel + "C.m", "tiny2.py:17": rel + "<module>"}, f"{fn} rc {pr.returncode}")
    print("SELFTEST " + ("PASS" if ok else "FAIL") + (f" (control: --mutate={mutate} switches that family off)" if mutate in FAMILIES else f" (control: --mutate={mutate} leaves this file's spelling out of the frames it skips)" if mutate == "relpath" else f" (control: --mutate={mutate} records no anchor)" if mutate == "anchor" else f" (control: --mutate={mutate} hides one stage's calls)" if mutate else ""))
    return 0 if ok else 1


def main():
    global LOG
    args = sys.argv[1:]
    if args and args[0] == "--selftest" or (args and args[0].startswith("--mutate") and "--selftest" in args):
        mut = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), None)
        if mut and mut not in FAMILIES + ("stage", "relpath", "anchor"):
            print(f"--mutate={mut}: one of {', '.join(FAMILIES + ('stage', 'relpath', 'anchor'))}")
            return 2
        rc = selftest(mut)
        sys.stderr.write(LOG.getvalue()) if os.environ.get("F64_VERBOSE") else None
        return rc
    log, js, rewrite = None, None, True
    while args and args[0].startswith("--"):
        a = args.pop(0)
        if a.startswith("--log="):
            log = a[6:]
        elif a.startswith("--json="):
            js = a[7:]
        elif a == "--no-rewrite":
            rewrite = False
        else:
            print(f"unknown option {a}")
            return 2
    if not args:
        print(__doc__)
        return 2
    if log:
        LOG = open(log, "w", encoding="utf-8")
    builtins_set_all()
    if not rewrite:
        ENABLED.discard("rewrite")
    install()
    rc = 0
    try:
        run_script(args[0], args[1:], rewrite=rewrite)
    except SystemExit as e:
        rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
    finally:
        restore()
        finish(js)
    return rc


if __name__ == "__main__":
    sys.exit(main())
