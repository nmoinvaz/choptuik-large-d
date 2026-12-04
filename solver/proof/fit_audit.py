#!/usr/bin/env python3
"""The float64 least squares and linear solves that a script makes, measured against la's double-double path (#1167, part 4).

    python3 fit_audit.py --selftest
    python3 fit_audit.py [--log=FILE] SCRIPT.py [args ...]       run the script as __main__ with numpy.linalg.lstsq, np.polyfit and
                                                                 numpy.linalg.solve instrumented; its own output is unchanged

Each call is repeated through la.lstsq or la.dd_solve (multidouble 6.7.0, double-double rounded once), and one line is written (to the
log, default stderr): the call, the shape, the 1-norm condition number from the double-double factorization, and the largest relative
difference between numpy's solution and the double-double one, |x_np - x_dd|_max / |x_dd|_max: the float64 error of that fit, which
cond * 2**-53 bounds. A fit whose quoted digits all lie above that difference is unaffected by a move to la.lstsq. The audit is the
dynamic counterpart of check_la_sites.py (which finds the calls in the sources). It does not run in CI.
"""
import os
import runpy
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import la  # noqa: E402

LOG = sys.stderr
ROWS = []


def note(kind, shape, cond, err, where):
    ROWS.append((kind, shape, cond, err, where))
    print(f"fit_audit: {kind:9s} {str(shape):12s} cond {cond:9.2e}  float64 vs double-double {err:9.2e}  at {where}", file=LOG, flush=True)


def caller():
    f = sys._getframe(2)
    while f and os.path.basename(f.f_code.co_filename) in ("_polynomial_impl.py", "polynomial.py", "fit_audit.py"):
        f = f.f_back
    return f"{os.path.basename(f.f_code.co_filename)}:{f.f_lineno}" if f else "?"


def rel(x, ref):
    x, ref = np.ravel(x), np.ravel(ref)
    return float(np.abs(x - ref).max() / max(np.abs(ref).max(), 1e-300))


_lstsq, _solve, _polyfit = np.linalg.lstsq, np.linalg.solve, np.polyfit
_DEFAULT_RCOND = [False]            # inside an np.polyfit call whose caller gave no rcond: the rcond that polyfit passes to lstsq is numpy's own


def lstsq(a, b, *args, **kw):
    """numpy's lstsq with the caller's arguments as they are (an omitted rcond is numpy's own default, which differs between numpy 1.x and
    2.x). A call with an rcond of its own cuts singular values by choice, which is not rounding error: it is not audited"""
    out = _lstsq(a, b, *args, **kw)
    a2, b2 = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    own = [r for r in list(args[:1]) + [kw.get("rcond")] if r is not None and not (isinstance(r, str) and r == "warn")]
    own = [] if _DEFAULT_RCOND[0] else own
    try:
        if own:
            print(f"fit_audit: lstsq {a2.shape} not audited (rcond {own[0]!r} of the caller cuts singular values) at {caller()}", file=LOG)
        elif b2.ndim == 1 and a2.ndim == 2 and a2.shape[0] >= a2.shape[1]:
            f = la.lstsq(a2, b2, cov=False, rtol=float("inf"))
            note("lstsq", a2.shape, f.cond, rel(out[0], f.x), caller())
        else:
            print(f"fit_audit: lstsq {a2.shape} not audited (b of {b2.ndim} dimensions, or fewer rows than columns) at {caller()}", file=LOG)
    except Exception as e:                                   # a call the dd path does not take (rank deficient, 2-D b): not audited
        print(f"fit_audit: lstsq {a2.shape} not audited ({type(e).__name__}) at {caller()}", file=LOG)
    return out


def polyfit(x, y, deg, rcond=None, full=False, w=None, cov=False):
    """numpy's polyfit, with the caller's arguments: its call of lstsq passes an rcond of numpy's own (len(x) eps, positionally), which the
    audit must not take for a cutoff the caller chose; a rcond that the caller gave to polyfit is one"""
    _DEFAULT_RCOND[0] = rcond is None
    try:
        return _polyfit(x, y, deg, rcond=rcond, full=full, w=w, cov=cov)
    finally:
        _DEFAULT_RCOND[0] = False


def solve(a, b):
    out = _solve(a, b)
    a2, b2 = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    try:
        x = la.dd_solve(a2, b2, rtol=float("inf"))
        note("solve", a2.shape, la.cond1(a2), rel(out, x), caller())
    except Exception as e:
        print(f"fit_audit: solve {a2.shape} not audited ({type(e).__name__}) at {caller()}", file=LOG)
    return out


def install():
    """numpy's lstsq, solve and polyfit replaced by the wrappers (and the lstsq that polyfit calls, a name of numpy's polynomial module)"""
    np.linalg.lstsq, np.linalg.solve, np.polyfit = lstsq, solve, polyfit
    try:
        import numpy.lib._polynomial_impl as pi
    except ImportError:
        import numpy.lib.polynomial as pi                   # numpy before 2.0
    pi.lstsq = lstsq


def restore():
    np.linalg.lstsq, np.linalg.solve, np.polyfit = _lstsq, _solve, _polyfit
    try:
        import numpy.lib._polynomial_impl as pi
    except ImportError:
        import numpy.lib.polynomial as pi
    pi.lstsq = _lstsq


def selftest():
    """python3 fit_audit.py --selftest: the wrapper returns what numpy returns for the caller's own arguments, a call with an rcond of its own is not
    audited, a planted ill-conditioned fit (Vandermonde 40 x 22, cond 1e16) shows the float64 error that the audit exists to measure, and a
    well-conditioned one shows none. Needs multidouble 6.7.0 (requirements-dd.txt)"""
    import io
    global LOG
    ok = True

    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"{'ok  ' if cond else 'FAIL'} {name}")

    LOG = io.StringIO()
    ROWS.clear()
    a, b = np.diag([1.0, 0.01]), np.array([1.0, 0.01])
    cut = lstsq(a, b, rcond=0.1)[0]
    check("a caller's rcond is passed on, so a deliberate rank cut returns numpy's [1, 0], and the call is not audited",
          (cut == _lstsq(a, b, rcond=0.1)[0]).all() and cut[1] == 0.0 and not ROWS and "not audited" in LOG.getvalue())
    plain = lstsq(a, b)[0]
    check("without an rcond the call is numpy's own default (the same solution as numpy's, whichever numpy), and it is audited",
          (plain == _lstsq(a, b)[0]).all() and len(ROWS) == 1 and ROWS[0][3] == 0.0)
    t = (np.arange(40) + 1.0) / 40.0
    ROWS.clear()
    A = np.stack(la.fpow_columns(t, range(22)), 1)
    lstsq(A, 1.0 / (1.0 + t))
    check(f"a planted Vandermonde fit 40 x 22 (cond {ROWS[0][2]:.0e}) shows a float64 error of {ROWS[0][3]:.0e}", ROWS[0][2] > 1e15 and ROWS[0][3] > 1e-3)
    ROWS.clear()
    lstsq(np.stack(la.fpow_columns(t, range(4)), 1), 1.0 / (1.0 + t))
    check(f"and a Vandermonde fit 40 x 4 (cond {ROWS[0][2]:.0e}) shows {ROWS[0][3]:.0e}", ROWS[0][2] < 1e4 and ROWS[0][3] < 1e-12)
    ROWS.clear()
    LOG = io.StringIO()
    A = np.stack(la.fpow_columns(t, range(22)), 1)
    install()
    warnings.simplefilter("ignore")                         # np.polyfit's RankWarning on the planted ill-conditioned fit: the point of it
    try:
        np.polyfit(t, 1.0 / (1.0 + t), 21)
        check(f"np.polyfit with its default rcond is audited (a Vandermonde fit of degree 21, float64 error {ROWS[0][3] if ROWS else float('nan'):.0e})",
              len(ROWS) == 1 and ROWS[0][3] > 1e-3)
        ROWS.clear()
        np.polyfit(t, 1.0 / (1.0 + t), 3, rcond=0.1)
        check("np.polyfit with an rcond of the caller's is not audited", not ROWS and "not audited" in LOG.getvalue())
    finally:
        restore()
    ROWS.clear()
    LOG = io.StringIO()
    lstsq(np.eye(2), np.eye(2))
    lstsq(np.ones((2, 3)), np.ones(2))
    check("a shape the double-double comparison does not take (b of two dimensions, fewer rows than columns) is reported as not audited, and the result is numpy's",
          not ROWS and LOG.getvalue().count("not audited") == 2)
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def main():
    global LOG
    args = sys.argv[1:]
    if args == ["--selftest"]:
        return selftest()
    if args and args[0].startswith("--log="):
        LOG = open(args[0][6:], "w", encoding="utf-8")
        args = args[1:]
    if not args:
        print(__doc__)
        return 2
    install()
    script = args[0]
    sys.argv = args
    sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
    runpy.run_path(script, run_name="__main__")
    if ROWS:
        worst = max(ROWS, key=lambda r: r[3])
        print(f"fit_audit: {len(ROWS)} calls audited, worst float64 error {worst[3]:.2e} (cond {worst[2]:.2e}) at {worst[4]}", file=LOG)
    return 0


if __name__ == "__main__":
    sys.exit(main())
