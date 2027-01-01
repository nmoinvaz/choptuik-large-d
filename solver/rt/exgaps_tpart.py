"""The change-of-T part of K2 for the last shooting group, as a formula in the constants of the tube, and its size. Float64, with
the tail of each sum bounded by a closed form: the constants below are computed, not enclosed; L itself is not enclosed anywhere.

    python3 exgaps_tpart.py [--b 1130] [--mutate=NAME]

The last group's equation is F0(x, T) = J Phi_tau(x) - x0 with tau = tau_bar + (T - T_bar), so its derivatives are
    D F0 (h, dT) = J [ D_x Phi_tau(x) h + dT f(Phi_tau(x)) ],       f(y) = d_s((1 - s) y) + N(y).
With L the bound of |D_x Phi| from X = l1_eta* to sup norms on E_(eta_m), eta_m = eta* + the growth of the ellipse over the group,
the difference DF0(z) - DF0(zbar) has, beside the Schwarz term 2L/rho, exactly two terms that the move of T makes:
    dT [ D_x Phi_t(xbar) h ] -> Df(Phi) D_x Phi h      and      dT' [ f(Phi(x)) - f(Phi(xbar)) ] -> Df(Phi) D_x Phi dx,
each at most c_T L |dT| |h|, where c_T is the norm of y -> Df(Phi) y from sup on E_(eta_m) to l1_eta*. The third term,
dT dT' d/dt f(Phi_t(xbar)), is the second time derivative of the stored orbit and does not multiply L.
    c_T = c_D + b c_conv,   c_D = |D1 T_0| + 2 sum_(n>=1) e^(-eta_m n) |D1 T_n|_(eta*),   D1 f = d_s((1 - s) f),
    c_conv = 1 + 2 sum_(n>=1) cosh(eta* n) e^(-eta_m n),
with b the sup norm over E_(eta_m) of DN(Phi) (the majorant's growth rate per unit time). The two sums use Bernstein's bound |c_n| <= 2 M
e^(-eta_m n) of a function with |f| <= M on E_(eta_m). Printed: the constants by the growth of the ellipse, the checks below, and
K2 = 2 L / rho + 2 c_T L against the largest K2 that 4 S^2 K2 eps <= 1 allows, for 140 and 280 groups.

Checks (each can fail): (A) the coefficients of D1 T_n against finite differences of the function on the ellipse; (B) c_D against random
functions analytic on E_(eta_m), |D1 f|_(eta*) <= c_D sup|f| and the same for c_conv, and c_D not below the single-term value nor above
the Cauchy-estimate constant 1 + (1 + s_max)/d1 + conversion; (C) the distance of the two ellipses is at least d1 = h sinh(eta*)(eta_m -
eta*) on sampled pairs; (D) the tail of the sums by the closed-form majorant. Mutations (each must exit 1): sign (D1 with +f), nox (D1
without its factor x), bern (Bernstein's factor 2 left out), dist (d1 twice as large).
"""
import argparse
import csv
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cone_tail import rate_below  # noqa: E402

SA, SB = -0.25, 1.05
SC, H = (SA + SB) / 2, (SB - SA) / 2
AA = (1 - SC) / H
ETA_STAR = 0.215
T_HALF = 1.3044723718250892
MUT = None
bad = []


def d1_coef(n, sign=1.0):
    """Chebyshev coefficients (in x = (s - s_c)/h) of d_s((1 - s) T_n)."""
    v = np.zeros(n + 1)
    v[n] = 1.0
    d = C.chebder(v)
    xd = C.chebmulx(d)
    if MUT == "nox":
        xd = 0 * xd
    out = np.zeros(n + 2)
    out[:len(d)] += AA * d
    out[:len(xd)] -= xd
    out[:n + 1] += -sign * v
    return out


def d1_norms(N, eta):
    """l1_eta norm of D1 T_n times e^(-eta n), n = 0..N (scaled so that large n does not overflow)."""
    sg = -1.0 if MUT == "sign" else 1.0
    k = np.arange(N + 3)
    return np.array([np.abs(d1_coef(n, sg)) @ (0.5 * np.exp(eta * (k[:n + 2] - n)) * (1 + np.exp(-2 * eta * k[:n + 2])))
                     for n in range(N + 1)])


def tail_majorant(n, eta_star):
    """Upper bound of e^(-eta* n) |D1 T_n|_(eta*) for all n: (1 + e^(-2 eta* n)) / 2 + 2 n (a + cosh eta*) e^(-eta*) / (1 - e^(-2 eta*))."""
    return 0.5 * (1 + np.exp(-2 * eta_star * n)) + 2 * n * (AA + np.cosh(eta_star)) * np.exp(-eta_star) / (1 - np.exp(-2 * eta_star))


def c_D(eta_star, eta_m, N=None):
    """The constant c_D, with the terms above N replaced by their majorant sum (closed form)."""
    dl = eta_m - eta_star
    N = N or int(min(max(4000, 8 / dl), 9000))
    nm = d1_norms(N, eta_star)
    bern = 1.0 if MUT == "bern" else 2.0
    n = np.arange(1, N + 1)
    head = nm[0] + bern * np.sum(np.exp(-dl * n) * nm[1:])
    a1 = np.cosh(eta_star) + 0.0
    k = 2 * (AA + np.cosh(eta_star)) * np.exp(-eta_star) / (1 - np.exp(-2 * eta_star))
    m = np.arange(N + 1, N + 1 + int(60 / dl))
    tail = bern * np.sum(np.exp(-dl * m) * tail_majorant(m.astype(float), eta_star))
    tail_closed = bern * (np.exp(-dl * (N + 1)) * (1 + k * (N + 1) + k / (np.exp(dl) - 1)) / (1 - np.exp(-dl)) + a1 * 0)
    if not tail_closed >= tail * (1 - 1e-9):
        bad.append(f"D: closed tail {tail_closed:.3e} below the sum {tail:.3e}")
    return head + tail_closed, nm


def c_conv(eta_star, eta_m):
    bern = 1.0 if MUT == "bern" else 2.0
    return 1 + bern * (1 / np.expm1(eta_m - eta_star) + 1 / np.expm1(eta_m + eta_star))


def d1_dist(eta_star, eta_m):
    return H * np.sinh(eta_star) * (eta_m - eta_star) * (2.0 if MUT == "dist" else 1.0)


def smax(eta):
    th = np.linspace(0, np.pi, 4001)
    return np.abs(SC + H * np.cosh(eta + 1j * th)).max()


def check_A():
    """Coefficients of D1 T_n against a central difference of (1 - s) T_n(x(s)) on real and complex points."""
    worst = 0.0
    for n in (0, 1, 2, 5, 17, 60):
        cf = d1_coef(n, -1.0 if MUT == "sign" else 1.0)
        for s0 in (-0.2, 0.3 + 0.1j, 0.9 - 0.05j, 1.2):
            f = lambda s: (1 - s) * C.chebval((s - SC) / H, np.eye(n + 1)[n])
            e = 1e-5
            fd = (f(s0 + e) - f(s0 - e)) / (2 * e)
            worst = max(worst, abs(fd - C.chebval((s0 - SC) / H, cf)) / max(1.0, abs(fd)))
    print(f"A. coefficients of D1 T_n against central differences: largest relative difference {worst:.1e}")
    if not worst < 1e-5:
        bad.append(f"A: {worst:.1e}")


def ellipse_sup(coef, eta, m=6000):
    th = np.pi * (np.arange(m) + 0.5) / m
    return np.abs(C.chebval(np.cosh(eta + 1j * th), coef)).max()


def check_B(eta_m):
    rng = np.random.default_rng(5)
    cd, nm = c_D(ETA_STAR, eta_m)
    cc = c_conv(ETA_STAR, eta_m)
    w = np.cosh(ETA_STAR * np.arange(3000))
    single = max(nm[n] * np.exp(-(eta_m - ETA_STAR) * n) for n in range(0, len(nm)))
    mid = (ETA_STAR + eta_m) / 2
    m1 = 1 + smax(ETA_STAR)
    cauchy = (1 + m1 / (H * np.sinh(mid) * (eta_m - mid))) * c_conv(ETA_STAR, mid)
    worst_d, worst_c = 0.0, 0.0
    for trial in range(40):
        nn = int(rng.integers(5, 2000))
        nu = rng.uniform(0.0, 0.01) * (trial % 2)
        c = rng.normal(size=nn + 1) * np.exp(-(eta_m + nu) * np.arange(nn + 1))
        if trial % 3 == 0:
            c = np.zeros(nn + 1)
            c[nn] = np.exp(-eta_m * nn)
        sup = ellipse_sup(c, eta_m, 12000)
        out = np.zeros(len(c) + 1)
        for k in np.nonzero(c)[0]:
            cf = d1_coef(int(k), -1.0 if MUT == "sign" else 1.0)
            out[:len(cf)] += c[k] * cf
        nrm = np.abs(out) @ w[:len(out)]
        l1 = np.abs(c) @ w[:len(c)]
        worst_d = max(worst_d, nrm / sup / cd)
        worst_c = max(worst_c, l1 / sup / cc)
    print(f"B. eta_m = {eta_m:.5f}: c_D {cd:.4e}, c_conv {cc:.4e}; single-term value {single:.4e}; Cauchy route (mid ellipse) {cauchy:.4e}")
    print(f"   random functions: |D1 f|_(eta*) / (c_D sup) at most {worst_d:.3f}, |f|_(eta*) / (c_conv sup) at most {worst_c:.3f}")
    bern = 1.0 if MUT == "bern" else 2.0
    tight = max(np.exp(eta_m * n) * 1.0 / np.cosh(eta_m * n) for n in (50, 200, 1000, 4000))
    print(f"   Bernstein factor: T_n alone has |c_n| e^(eta_m n) / sup = {tight:.4f}, the bound uses {bern}")
    if tight > bern:
        bad.append("B: the Bernstein factor is below the value of T_n alone")
    if not worst_d <= 1 or not worst_c <= 1:
        bad.append("B: a function is above its bound")
    if not single <= cd:
        bad.append("B: c_D below the value of one term")
    if not cd <= cauchy:
        bad.append("B: c_D above the Cauchy-estimate route")
    return cd, cc, cauchy


def check_C(eta_m):
    d1 = d1_dist(ETA_STAR, eta_m)
    th = np.linspace(0, 2 * np.pi, 1441)
    p = SC + H * np.cosh(ETA_STAR + 1j * th)
    q = SC + H * np.cosh(eta_m + 1j * th)
    dmin = np.abs(p[:, None] - q[None, :]).min()
    print(f"C. distance of the ellipses eta* and eta_m on 1441 x 1441 points: {dmin:.4e}, d1 = {d1:.4e} (ratio {dmin / d1:.2f})")
    if not dmin >= d1:
        bad.append(f"C: distance {dmin:.3e} below d1 {d1:.3e}")


def growth(groups, eta0=ETA_STAR):
    tau = T_HALF / groups
    e1 = eta0 + 0.003
    r = float(rate_below(eta0, e1))
    return tau * r * (1 - 1e-12), r


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--b", type=float, default=0.0, help="sup norm of DN along the group; default ln L / tau")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    ball = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "exist2_ball.csv"))):
        if r["solution"] == "2":
            ball[int(r["groups"])] = (float(r["rho"]), float(r["L"]), float(r["K2"]))
    SE = {140: (2.6e5, 3.4e-24), 280: (5.1e5, 3.0e-25)}
    check_A()
    rows = []
    for G in (140, 280):
        dl, rate = growth(G)
        eta_m = ETA_STAR + dl
        rho, L, K2 = ball[G]
        check_C(eta_m)
        cd, cc, cauchy = check_B(eta_m)
        b = a.b or np.log(L) / (T_HALF / G)
        cT = cd + b * cc
        S, eps = SE[G]
        Kmax = 1 / (4 * S * S * eps)
        Kall = 1 / (4 * S * S * 1.0)
        rows.append((G, rate, dl, cd, cc, b, cT, rho, L, K2, 2 * cT * L, K2 + 2 * cT * L, S, eps))
    print()
    print("| groups | rate | growth of eta | c_D | c_conv | b | c_T | 2 L / rho | 2 c_T L | K2 total | K2 allowed | eps allowed at K2 total | eps stored |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for G, rate, dl, cd, cc, b, cT, rho, L, K2, tt, tot, S, eps in rows:
        print(f"| {G} | {rate:.4f} | {dl:.3e} | {cd:.3e} | {cc:.3e} | {b:.3e} | {cT:.3e} | {K2:.2e} | {tt:.2e} | {tot:.2e} | "
              f"{1 / (4 * S * S * eps):.2e} | {1 / (4 * S * S * tot):.2e} | {eps:.1e} |")
    for G, rate, dl, cd, cc, b, cT, rho, L, K2, tt, tot, S, eps in rows:
        if not 4 * S * S * tot * eps <= 1:
            print(f"   with the T part, 4 S^2 K2 eps = {4 * S * S * tot * eps:.2f} at {G} groups: the closing test fails on the stored defect")
    print("FAIL" if bad else "PASS")
    for b_ in bad:
        print("  ", b_)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
