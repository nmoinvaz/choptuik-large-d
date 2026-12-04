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
