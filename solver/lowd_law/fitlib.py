"""Weighted least squares with one nonlinear parameter, leave-one-out scores, two backends (PROTOCOL.md).

backend "dd": multidouble double-double through solver/proof/la.lstsq (AGENTS.md: every quoted fit), rounded once to float64.
backend "f64": float64 QR on column-scaled designs, refusing cond > COND_MAX; for the bulk planted runs.

A model is `design(theta, x)` -> (n, p) matrix; the linear coefficients come from the weighted problem, theta (D_c, p or q) from a
grid scan and a bounded Brent refinement of chi2(theta).  Leave-one-out: "hat" = exact for fixed theta (e_i = r_i / (1 - h_ii));
"refit" = every row left out and theta re-optimized (in a bracket around the full-data theta).
"""
import os
import sys
import warnings

import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "proof"))
_argv = sys.argv
sys.argv = [sys.argv[0]]
try:
    import la  # noqa: E402  (the project's own double-double least squares)
finally:
    sys.argv = _argv

COND_MAX = 1e9


class Refused(Exception):
    pass


def _solve(Aw, yw, backend):
    """column-scaled weighted LSQ: returns coef, cov, resid_w, hat diagonal, cond"""
    s = np.linalg.norm(Aw, axis=0)
    s[s == 0] = 1.0
    As = Aw / s
    if backend == "dd":
        r = la.lstsq(As, yw, cov=True, rtol=1e-3, noise="mark")
        coef_s, cov_s = np.asarray(r.x), np.asarray(r.cov)
        cond = float(getattr(r, "cond", np.nan))
        resid = np.asarray(r.resid)
        hat = np.einsum("ij,jk,ik->i", As, cov_s, As)
    else:
        Q, R = np.linalg.qr(As)
        cond = np.linalg.cond(R)
        if cond > COND_MAX:
            raise Refused(f"cond {cond:.2e}")
        coef_s = np.linalg.solve(R, Q.T @ yw)
        Ri = np.linalg.inv(R)
        cov_s = Ri @ Ri.T
        resid = yw - As @ coef_s
        hat = np.sum(Q * Q, axis=1)
    coef = coef_s / s
    cov = cov_s / np.outer(s, s)
    return coef, cov, resid, hat, cond


class Fit:
    __slots__ = ("coef", "cov", "chi2", "theta", "loo_hat", "cond", "n", "p", "resid_w", "hat", "yhat")


def fit_fixed(design, theta, x, y, sig, backend="f64"):
    A = design(theta, x)
    Aw = A / sig[:, None]
    coef, cov, resid, hat, cond = _solve(Aw, y / sig, backend)
    f = Fit()
    f.coef, f.cov, f.theta, f.cond = coef, cov, theta, cond
    f.resid_w, f.hat = resid, hat
    f.chi2 = float(np.sum(resid ** 2))
    f.n, f.p = len(y), A.shape[1]
    f.yhat = A @ coef
    if backend == "dd":
        # exact leave-one-out by deleting each row and re-solving in double-double (1 - h loses digits on near-interpolating fits)
        yw = y / sig
        e2 = []
        for i in range(len(y)):
            m = np.ones(len(y), bool)
            m[i] = False
            ci = _solve(Aw[m], yw[m], backend)[0]
            e2.append((yw[i] - Aw[i] @ ci) ** 2)
        f.loo_hat = float(np.mean(e2))
    else:
        # float64: a row with 1 - h_ii below 1e-8 is (nearly) interpolated by the model; its leave-one-out error is not computable here
        om = 1.0 - hat
        f.loo_hat = float("inf") if np.any(om < 1e-8) else float(np.mean((resid / om) ** 2))
    return f


def _chi2(design, theta, x, y, sig, backend):
    try:
        return fit_fixed(design, theta, x, y, sig, backend).chi2
    except (Refused, np.linalg.LinAlgError, ValueError, la.IllConditioned):
        return np.inf


def fit_profile(design, bounds, x, y, sig, backend="f64", ngrid=33, bracket=None, xatol=1e-12):
    """minimize chi2 over theta in bounds (grid scan then bounded Brent) and return the Fit at the optimum"""
    lo, hi = bounds
    if bracket is None:
        grid = np.linspace(lo, hi, ngrid)
        vals = np.array([_chi2(design, t, x, y, sig, "f64") for t in grid])
        if not np.isfinite(vals).any():
            raise Refused("no finite chi2 on the theta grid")
        j = int(np.argmin(vals))
        a, b = grid[max(j - 1, 0)], grid[min(j + 1, ngrid - 1)]
    else:
        a, b = bracket
    res = minimize_scalar(lambda t: _chi2(design, t, x, y, sig, "f64"), bounds=(a, b), method="bounded", options=dict(xatol=xatol))
    return fit_fixed(design, float(res.x), x, y, sig, backend)


def loo_refit(design, bounds, x, y, sig, full, backend="f64", rel_bracket=0.25):
    """true leave-one-out: each row removed, theta re-optimized in a bracket around full.theta, prediction at the removed row"""
    n = len(y)
    span = bounds[1] - bounds[0]
    e2 = []
    for i in range(n):
        m = np.ones(n, bool)
        m[i] = False
        br = (max(bounds[0], full.theta - rel_bracket * span), min(bounds[1], full.theta + rel_bracket * span))
        fi = fit_profile(design, bounds, x[m], y[m], sig[m], backend, bracket=br)
        pred = design(fi.theta, x[i:i + 1]) @ fi.coef
        e2.append(((y[i] - pred[0]) / sig[i]) ** 2)
    return float(np.mean(e2))


def zscore(f, k):
    return float(f.coef[k] / np.sqrt(f.cov[k, k]))
