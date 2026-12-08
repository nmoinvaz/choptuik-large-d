"""#1206 Amendment 10: the forms P, P-inf and R(m) on the rows of final_a7.py's reader, fitted by the refit's own basis.

Rows are final_a7.py's (the seven EXCLUDED direct rows are fit rows, H_d by the registered list). A fit is the weighted least squares of
the rows `use` against y, at `bits` (256), by the normal equations in python-flint solved on midpoints, as formula_cut_refit.System.
    P     Delta(x) = sum_{k<=K} c_k T_k(x), x = 2 zeta - 1
    Pinf  P with one more row at D = inf (zeta = 0, x = -1, T_k = (-1)^k)
    R(m)  Delta(x) = sum_{k<=K-m} p_k T_k(x) / (1 + sum_{1<=j<=m} q_j T_j(x)): K + 1 coefficients in all, by Sanathanan-Koerner iteration
          (step n: weighted linear least squares of (P - y Q) / (sigma Q_{n-1}); stop at max|dtheta| / max|theta| < 1e-40 or 30 steps)
"""
import os
import sys

import numpy as np
from flint import arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scan_lib as S  # noqa: E402

R = S.R
RAD_MAX = R.RAD_MAX
SK_TOL, SK_MAX = 1e-40, 30
DINF, SIGMA_INF = "1.643893745125357513722869", 5.9e-24
NS = -18.2


def load(commit, tilted):
    """the rows of final_a7.py at the data commit: every direct row is a fit row, H_d is the registered list"""
    rows = R.load_rows(commit, tilted)
    n = 0
    for r in rows:
        if r.role == "excl":
            r.role = "fit"
            n += 1
    assert n == len(R.EXCLUDED) == 7, n
    R.EXCLUDED = ()
    return rows


def extra_rows(Ds):
    """Row objects for D strings (no value), to take the basis at"""
    return [R.Row(float(s), s, arb(0), 1.0, "extra") for s in Ds]


def tables(rows, K, bits, ns=NS):
    """T[i] = [T_0..T_K](x_i) at `bits`"""
    return R.basis(rows, ns, K, bits)


def tinf(K, bits):
    ctx.prec = bits
    return [arb(1 if k % 2 == 0 else -1) for k in range(K + 1)]


def _solve(N, g, bits):
    """the midpoint solution of N c = g, as formula_cut_refit.System.solve (ball solve, precond, then approx)"""
    ctx.prec = bits
    n = N.nrows()
    Nm = arb_mat([[arb(N[i, j].mid()) for j in range(n)] for i in range(n)])
    gm = arb_mat([[arb(g[i, 0].mid())] for i in range(n)])
    cert = True
    rad = lambda m: max(float(m[i, 0].rad()) for i in range(n))  # noqa: E731
    try:
        c = Nm.solve(gm)
        if rad(c) > RAD_MAX:
            c = Nm.solve(gm, algorithm="precond")
    except ZeroDivisionError:
        cert = False
        c = Nm.solve(gm, algorithm="approx")
    if cert and rad(c) > RAD_MAX:
        raise ValueError(f"ball solve at {bits} bits has radius {rad(c):.3g}")
    return [arb(c[i, 0].mid()) for i in range(n)], Nm, cert


def wls(A, b, bits):
    """A: list of rows (arb), b: list of arb, both already divided by the row's sigma; returns (theta, N, certified)"""
    ctx.prec = bits
    M = arb_mat(A)
    Mt = M.transpose()
    N = Mt * M
    g = Mt * arb_mat([[x] for x in b])
    return _solve(N, g, bits)


class Data:
    """rows' y, sigma and basis at one K and bits; the D = inf row is the last entry when `inf` is set"""

    def __init__(self, rows, y, K, bits, inf=None, Tpre=None):
        ctx.prec = bits
        self.K, self.bits = K, bits
        T = Tpre if Tpre is not None else tables(rows, K, bits)
        self.T = [t[:K + 1] for t in T]
        self.y = list(y)
        self.sig = [r.sigma for r in rows]
        self.role = [r.role for r in rows]
        if inf is not None:                       # (value, sigma) of the row at zeta = 0
            self.T.append(tinf(K, bits))
            self.y.append(arb(inf[0]) if not isinstance(inf[0], arb) else inf[0])
            self.sig.append(inf[1])
            self.role.append("fit")
        self.n = len(self.y)
        self.W0 = [[t / arb(s) for t in Ti] for Ti, s in zip(self.T, self.sig)]   # T / sigma
        self.ys = [yi / arb(s) for yi, s in zip(self.y, self.sig)]

    def idx(self, roles):
        return [i for i, r in enumerate(self.role) if r in roles]


# ---- polynomial forms -------------------------------------------------------------------------------------------------------------

def fit_poly(d, use):
    """c (K+1 arb), N, certified"""
    ctx.prec = d.bits
    A = [d.W0[i] for i in use]
    b = [d.ys[i] for i in use]
    return wls(A, b, d.bits)


def poly_at(c, Trow, bits):
    ctx.prec = bits
    return sum((ck * t for ck, t in zip(c, Trow)), arb(0))


# ---- rational form ----------------------------------------------------------------------------------------------------------------

def rat_eval(theta, K, m, Trow, bits):
    """P(x) / Q(x) at the point with basis Trow (T_0..T_K), theta = p_0..p_{K-m}, q_1..q_m"""
    ctx.prec = bits
    P = sum((theta[k] * Trow[k] for k in range(K - m + 1)), arb(0))
    Q = 1 + sum((theta[K - m + j] * Trow[j] for j in range(1, m + 1)), arb(0))
    return P / Q


def sk_fit(d, use, m, theta0=None, maxit=SK_MAX, tol=SK_TOL):
    """Sanathanan-Koerner on the rows `use`: (theta, info); info has steps, rel (last relative change), converged, N (the last step's normal
    matrix, the Gauss-Newton one at the limit) and the certified flag of the last solve"""
    K, bits = d.K, d.bits
    ctx.prec = bits
    nP = K - m + 1
    theta = list(theta0) if theta0 is not None else None
    rel, cert = None, True
    for step in range(1, maxit + 1):
        if theta is None:
            invQ = [arb(1)] * len(use)
        else:
            invQ = []
            for i in use:
                Q = 1 + sum((theta[nP + j - 1] * d.T[i][j] for j in range(1, m + 1)), arb(0))
                invQ.append(1 / Q)
        A, b = [], []
        for iq, i in zip(invQ, use):
            w = d.W0[i]
            row = [w[k] * iq for k in range(nP)] + [-d.y[i] * w[j] * iq for j in range(1, m + 1)]
            A.append(row)
            b.append(d.ys[i] * iq)
        new, N, cert = wls(A, b, bits)
        if theta is not None:
            dm = max(float(abs(a - c)) for a, c in zip(new, theta))
            sm = max(float(abs(a)) for a in new)
            rel = dm / sm
        theta = new
        if rel is not None and rel < tol:
            return theta, dict(steps=step, rel=rel, converged=True, N=N, cert=cert)
    return theta, dict(steps=maxit, rel=rel, converged=False, N=N, cert=cert)


def rat_pred_var(theta, K, m, d, use_N, idx, bits):
    """v_i = a_i^T N^-1 a_i for the rows idx, a_i the Gauss-Newton row (dR/dtheta) / sigma_i at the limit"""
    ctx.prec = bits
    nP = K - m + 1
    Ni = use_N.inv()
    out = []
    for i in idx:
        Trow = d.T[i]
        Q = 1 + sum((theta[nP + j - 1] * Trow[j] for j in range(1, m + 1)), arb(0))
        Rv = rat_eval(theta, K, m, Trow, bits)
        s = arb(d.sig[i])
        a = [Trow[k] / (Q * s) for k in range(nP)] + [-Rv * Trow[j] / (Q * s) for j in range(1, m + 1)]
        out.append(float(sum((a[p] * Ni[p, q].mid() * a[q] for p in range(len(a)) for q in range(len(a))), arb(0))))
    return np.array(out)


def poly_pred_var(N, d, idx, bits):
    ctx.prec = bits
    Ni = N.inv()
    out = []
    for i in idx:
        w = d.W0[i]
        out.append(float(sum((w[p] * Ni[p, q].mid() * w[q] for p in range(len(w)) for q in range(len(w))), arb(0))))
    return np.array(out)


class Form:
    """a named form at K: fit(d, use) -> model; model.at(Trow) -> arb"""

    def __init__(self, name, K):
        self.name, self.K = name, K
        self.m = int(name[1:]) if name.startswith("R") else 0
        self.inf = name == "Pinf"

    def fit(self, d, use, start=None):
        if self.m == 0:
            c, N, cert = fit_poly(d, use)
            return Model(self, d.bits, c, dict(N=N, cert=cert, converged=True, steps=1, rel=0.0))
        theta, info = sk_fit(d, use, self.m, theta0=None if start is None else start.theta)
        return Model(self, d.bits, theta, info)


class Model:
    def __init__(self, form, bits, theta, info):
        self.form, self.bits, self.theta, self.info = form, bits, theta, info

    def at(self, Trow):
        if self.form.m == 0:
            return poly_at(self.theta, Trow, self.bits)
        return rat_eval(self.theta, self.form.K, self.form.m, Trow, self.bits)

    def pred_var(self, d, idx):
        if self.form.m == 0:
            return poly_pred_var(self.info["N"], d, idx, self.bits)
        return rat_pred_var(self.theta, self.form.K, self.form.m, d, self.info["N"], idx, self.bits)

    def delta_inf(self):
        return self.at(tinf(self.form.K, self.bits))

    def sd_at(self, Trow):
        """the fit's own standard deviation at a point, sqrt(a^T N^-1 a), a = dmodel/dtheta (N is weighted by 1/sigma^2)"""
        ctx.prec = self.bits
        K, m = self.form.K, self.form.m
        if m == 0:
            a = list(Trow[:K + 1])
        else:
            nP = K - m + 1
            Q = 1 + sum((self.theta[nP + j - 1] * Trow[j] for j in range(1, m + 1)), arb(0))
            Rv = rat_eval(self.theta, K, m, Trow, self.bits)
            a = [Trow[k] / Q for k in range(nP)] + [-Rv * Trow[j] / Q for j in range(1, m + 1)]
        Ni = self.info["N"].inv()
        return float(abs(sum((a[p] * Ni[p, q].mid() * a[q] for p in range(len(a)) for q in range(len(a))), arb(0))).sqrt())
