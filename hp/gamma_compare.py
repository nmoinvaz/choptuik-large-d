#!/usr/bin/env python3
"""Compare the double-double gamma(D) (gamma_dd.py output) with the f64 points (solver/rational_fit.gamma_data,
interpolated to the same D by a local polynomial through the 6 nearest points) and with the README rational formula,
and fit lam = 1/gamma in 1/n for the D = infinity limit (free lam_inf, and lam_inf = 2 fixed).

    python3 gamma_compare.py GAMMA_DD.jsonl [more.jsonl ...]
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SOLVER = os.path.join(HERE, "..", "solver")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(SOLVER, "proof"))
from gamma_formula import gamma_formula  # noqa: E402     not gamma_dd: no hpkernel is needed here
import la  # noqa: E402     the double-double least squares (multidouble 6.7.0, requirements-dd.txt), and the correctly rounded powers


def f64_points():
    cwd = os.getcwd()
    sys.path.insert(0, SOLVER)
    os.chdir(os.path.join(SOLVER, "data"))
    try:
        from rational_fit import gamma_data
        D, g, s = gamma_data()
    finally:
        os.chdir(cwd)
    o = np.argsort(D)
    return D[o], g[o], s[o]


def interp(Dp, gp, D, k=6, deg=4):
    i = np.argsort(np.abs(Dp - D))[:k]
    if not (Dp[i].min() <= D <= Dp[i].max()):
        return None
    c = la.polyfit(Dp[i] - D, gp[i], deg)
    return c[-1]


def load_rows(files):
    """{D rounded to 1e-6: row} of the gamma_dd.py jsonl files (a D in several files keeps the last row read)."""
    rows = {}
    for f in files:
        for l in open(f):
            r = json.loads(l)
            if r.get("lam"):
                rows[round(r["D"], 6)] = r
    return rows


def good_points(rows):
    """One point per 0.5 in D (the seed clusters near D = 60-61 would otherwise dominate), states with |F| > 1e-20
    left out. Returns {D: row}."""
    good = {}
    for d in sorted(rows):
        if rows[d]["F"] <= 1e-20 and all(abs(d - e) >= 0.5 for e in good):
            good[d] = rows[d]
    return good


def fit_lam(D, lam, lo, k, extra=()):
    """The fits of main() for the points D >= lo: a free fit (lam_inf + k powers of 1/n, columns (n0/n)^p, n0 the
    smallest n of the fit) and the fit with lam_inf = 2 fixed and k + 1 powers (the same number of parameters).
    Returns a dict: n0, N, c and err (the free fit's coefficients and the standard error of c[0], s * sqrt((A'A)^-1_00)
    with s the larger of the rms residual over the degrees of freedom and the 3e-11 scatter of four states at
    D = 61.02), rms, c2 and rms2 (the fixed fit), resid and resid2 (the residuals of both fits).
    extra: exponents q of further columns (n0/n)^q in both fits, after the integer powers. The dict then also has
    ce and ce_err (their coefficients in the free fit and the standard errors with the same s), ce_res (the same
    with s the rms residual alone, no floor), ce2, ce2_err and ce2_res (the same for the fixed fit)."""
    n = D - 2
    m = D >= lo
    n0 = n[m].min()
    u = n0 / n[m]
    X = la.fpow_columns(u, extra)
    A = np.stack([np.ones(m.sum())] + la.fpow_columns(u, range(1, k + 1)) + X, 1)
    # la.lstsq: Householder QR and refinement in double-double (multidouble), rounded once to float64: the solution, the residual and
    # (A'A)^-1 are accurate for cond(A'A) up to 1e30 (here 2e17 at 8 powers, D >= 30, past f64's 1e16), and the same bits on every machine
    f = la.lstsq(A, lam[m], cov=True)
    c, r, Ai = f.x, f.resid, f.cov
    s_res = np.sqrt((r ** 2).sum() / max(m.sum() - k - 1 - len(extra), 1))
    s_ = max(s_res, 3e-11)
    err = s_ * np.sqrt(Ai[0, 0])
    B = np.stack(la.fpow_columns(u, range(1, k + 2)) + X, 1)
    f2 = la.lstsq(B, lam[m] - 2, cov=bool(extra))
    c2, r2 = f2.x, f2.resid
    out = dict(n0=n0, N=int(m.sum()), c=c, err=err, rms=np.sqrt((r ** 2).mean()), c2=c2,
               rms2=np.sqrt((r2 ** 2).mean()), resid=r, resid2=r2)
    if extra:
        sd = np.sqrt(np.diag(Ai)[k + 1:])
        sd2 = np.sqrt(np.diag(f2.cov)[k + 1:])
        s2_res = np.sqrt((r2 ** 2).sum() / max(m.sum() - k - 1 - len(extra), 1))
        out.update(ce=c[k + 1:], ce_err=s_ * sd, ce_res=s_res * sd, ce2=c2[k + 1:],
                   ce2_err=max(s2_res, 3e-11) * sd2, ce2_res=s2_res * sd2)
    return out


def main():
    rows = load_rows(sys.argv[1:])
    Dp, gp, sp = f64_points()
    print(f"{'D':>9s} {'gamma (double-double)':>22s} {'- f64 interp':>13s} {'- formula':>11s}  M  kfreeze  M48 dlam")
    for d in sorted(rows):
        r = rows[d]
        gi = interp(Dp, gp, d)
        m48 = r.get("M48", {}).get("lam_diff")
        print(f"{d:9.4f} {r['gamma']:22.16f} {('%13.2e' % (r['gamma'] - gi)) if gi is not None else '            -'} "
              f"{r['gamma'] - gamma_formula(d):11.2e}  {r['M']}  {str(r['kfreeze']):>4s}  {('%.1e' % m48) if m48 is not None else '-'}")
    # fits of lam(n), n = D - 2, in powers of 1/n (columns scaled by n0 = smallest n in the fit, for conditioning);
    # states with |F| > 1e-20 are left out. Free fits (lam_inf + k powers) against fits with lam_inf = 2 fixed and
    # k + 1 powers (the same number of parameters): equal residuals mean the data cannot tell lam_inf from 2.
    good = good_points(rows)
    if len(good) >= 6:
        D = np.array(sorted(good))
        lam = np.array([good[d]["lam"] for d in D])
        for lo in (16, 20, 24, 30):
            m = D >= lo
            for k in range(4, 9):
                if k + 5 > m.sum():
                    break
                f = fit_lam(D, lam, lo, k)
                print(f"D >= {lo:2d} ({m.sum():2d} points), {k} powers of 1/n: lam_inf - 2 = {f['c'][0] - 2:+.2e} +- "
                      f"{f['err']:.1e} (rms residual {f['rms']:.1e}; with lam_inf = 2 fixed and {k + 1} powers: "
                      f"{f['rms2']:.1e}, a1 = {f['c2'][0] * f['n0']:.5f})")


if __name__ == "__main__":
    main()
