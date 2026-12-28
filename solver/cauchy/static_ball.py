#!/usr/bin/env python3
"""static_ball.py: the static ball with a scalar field linear in time and a regular center, in D = n + 2 dimensions (#1326, notes/STATIC_BALL.md).

Metric ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2 (polar-areal), phi = omega t, so Phi = phi_r = 0 and Pi = (a/alpha) phi_t = omega a/alpha.
R_ab = 2 n d_a phi d_b phi gives R_tt = 2 n omega^2, R_rr = 0, R_thth = 0. With s = r Pi(0), psi = Pi/Pi(0) (so psi = a alpha(0)/alpha) and
c = alpha/a = 1/psi in the gauge alpha(0) = 1:
    s a_s / a = s^2 psi^2 + (n - 1)(1 - a^2)/2 ,    s psi_s / psi = -(n - 1)(a^2 - 1) ,      a(0) = psi(0) = 1.
One free number, Pi(0) = r_c^-1. Far out it tends to the static cone (a^2 = n/(n-1), s psi = 1/sqrt 2) with the deviation s^mu,
mu^2 + n mu + 2 n = 0, which is notes/EVEN_SPACING.md's relation at Lambda = 0.

usage: static_ball.py derive [--mutate=ricci|rate]   the Ricci tensor of the metric (n = 2, 3 from the Christoffel symbols; n symbolic from the
                                                     warped-product formulas those match), the first-order system from the three equations,
                                                     the cone as its fixed point, mu from the linearization
       static_ball.py ball [--mutate=exponent] [--csv=OUT]   integrate for n = 1.5 ... 11 (D 3.5 to 13), show the approach to the cone and fit the deviation
Exit 1 when a check fails. derive needs sympy (run it under ulimit -v); ball needs scipy and numpy (and solver/proof/la.py for the fits)."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def say(ok, text):
    global bad
    bad += not ok
    if not QUIET:
        print("ok  " if ok else "FAIL", text)


QUIET = False


def derive():
    import sympy as sp
    D = sp.diff
    n, w, r = sp.symbols("n omega r", positive=True)
    a, al = sp.symbols("a alpha", positive=True)

    def ricci_formulas(nu, lam, nn):
        """R_tt, R_rr, R_thth/gamma for -e^2nu dt^2 + e^2lam dr^2 + r^2 dOmega_nn, from the warped-product formulas"""
        d1, d2 = D(nu, r), D(nu, r, 2)
        rtt = sp.exp(2 * (nu - lam)) * (d2 + d1 ** 2 - d1 * D(lam, r) + nn * d1 / r)
        rrr = -d2 - d1 ** 2 + d1 * D(lam, r) + nn * D(lam, r) / r
        rth = (nn - 1) - sp.exp(-2 * lam) * ((nn - 1) + r * (d1 - D(lam, r)) * (1 if mutate != "ricci" else 2))
        return rtt, rrr, rth

    for nn in (2, 3):
        A, B = sp.Function("A")(r), sp.Function("B")(r)
        th = sp.symbols(f"t1:{nn + 1}")
        t = sp.symbols("t")
        X = (t, r) + th
        g = sp.zeros(nn + 2)
        g[0, 0], g[1, 1] = -A, B
        wgt = r ** 2
        for i in range(nn):
            g[i + 2, i + 2] = wgt
            wgt *= sp.sin(th[i]) ** 2
        gi = g.inv()
        N = range(nn + 2)
        G = [[[sum(gi[i, d] * (D(g[d, j], X[k]) + D(g[d, k], X[j]) - D(g[j, k], X[d])) for d in N) / 2 for k in N] for j in N] for i in N]
        ric = lambda i, j: sum(D(G[k][i][j], X[k]) - D(G[k][i][k], X[j]) + sum(G[k][k][d] * G[d][i][j] - G[k][j][d] * G[d][i][k] for d in N) for k in N)  # noqa: E731
        nu, lam = sp.log(A) / 2, sp.log(B) / 2
        ft, fr, fth = ricci_formulas(nu, lam, nn)
        ok = sp.simplify(ric(0, 0) - ft) == 0 and sp.simplify(ric(1, 1) - fr) == 0 and sp.simplify(ric(2, 2) / r ** 2 * 0 + ric(2, 2) - fth) == 0
        say(ok, f"n = {nn}: R_tt, R_rr and R_thth of the metric from its Christoffel symbols equal the warped-product formulas")

    # the first-order system for symbolic n: unknown functions a(r), alpha(r), derivatives from the system
    Pi = w * a / al
    lam_p = (2 * r * Pi ** 2 - (n - 1) * (a ** 2 - 1) / r) / 2                      # a'/a
    nu_p = lam_p + (n - 1) * (a ** 2 - 1) / r * (1 if mutate != "rate" else sp.Rational(3, 2))   # alpha'/alpha
    nu_pp = D(nu_p, a) * a * lam_p + D(nu_p, al) * al * nu_p + D(nu_p, r)
    lam_pp = D(lam_p, a) * a * lam_p + D(lam_p, al) * al * nu_p + D(lam_p, r)
    # replace derivatives in the formulas: use exp(2(nu - lam)) = al^2/a^2, nu' and lam' as above, nu'' as above
    d1, d2, l1 = nu_p, nu_pp, lam_p
    rtt = al ** 2 / a ** 2 * (d2 + d1 ** 2 - d1 * l1 + n * d1 / r)
    rrr = -d2 - d1 ** 2 + d1 * l1 + n * l1 / r
    rth = (n - 1) - (n - 1) / a ** 2 - r * (d1 - l1) / a ** 2
    say(sp.simplify(rrr) == 0, "R_rr = 0 holds on the first-order system (n symbolic)")
    say(sp.simplify(rth) == 0, "R_thth = 0 holds on the first-order system (n symbolic)")
    say(sp.simplify(rtt - 2 * n * w ** 2) == 0, "R_tt = 2 n omega^2 holds on the first-order system (n symbolic)")
    P = w * a / al
    say(sp.simplify(sp.diff(lam_p, r) * 0 + (d1 + l1) - 2 * r * P ** 2) == 0, "alpha'/alpha + a'/a = 2 r Pi^2 (the sum that R_tt - 2 n omega^2 + R_rr gives)")
    s, psi = sp.symbols("s psi", positive=True)
    # in s = r Pi(0), psi = a alpha(0)/alpha: ln-derivatives
    xs = (s ** 2 * psi ** 2 + (n - 1) * (1 - a ** 2) / 2, 1 - (n - 1) * (a ** 2 - 1))   # (s a_s / a, 1 + s psi_s / psi) -> (d ln a, d ln (s psi)) / d ln s
    fx = sp.simplify(xs[0].subs({a: sp.sqrt(n / (n - 1)), psi: 1 / (sp.sqrt(2) * s)})), sp.simplify(xs[1].subs(a, sp.sqrt(n / (n - 1))))
    say(fx == (0, 0), "the cone a^2 = n/(n-1), s psi = 1/sqrt 2 is a fixed point of the system in ln s")
    x, y = sp.symbols("x y")
    ex = (sp.exp(2 * y) / 2 - (n * sp.exp(2 * x) - n + 1) / 2, n * (1 - sp.exp(2 * x)))
    ex = (ex[0], ex[1] * (1 if mutate != "rate" else 2))
    Jm = sp.Matrix([[D(ex[0], x), D(ex[0], y)], [D(ex[1], x), D(ex[1], y)]]).subs({x: 0, y: 0})
    mu = sp.symbols("mu")
    cp = sp.expand((Jm - mu * sp.eye(2)).det())
    say(sp.simplify(cp - (mu ** 2 + n * mu + 2 * n)) == 0,
        "linearization about the cone in (x, y) = (ln a/a*, ln(s psi sqrt 2)): mu^2 + n mu + 2 n = 0, the relation of EVEN_SPACING.md at Lambda = 0")


def ball_solution(n, s_end=1e5, s0=1e-3, rtol=1e-13):
    """a(s), psi(s) on a grid in ln s from s0 to s_end: the dense solution as arrays"""
    import numpy as np
    from scipy.integrate import solve_ivp

    def rhs(rho, v):
        a, psi = v
        s = math.exp(rho)
        return [a * (s * s * psi * psi + (n - 1) * (1 - a * a) / 2), -psi * (n - 1) * (a * a - 1)]
    k = 1 / (n + 1)
    v0 = [1 + k * s0 ** 2, 1 - (n - 1) * k * s0 ** 2]
    rho = np.linspace(math.log(s0), math.log(s_end), 4001)
    sol = solve_ivp(rhs, (rho[0], rho[-1]), v0, method="DOP853", t_eval=rho, rtol=rtol, atol=1e-15)
    assert sol.success
    return np.exp(rho), sol.y[0], sol.y[1]


def profile(n, s):
    """a(s), psi(s) at the points s (an array) by interpolation of the dense solution in ln s (cubic spline on 4001 points: 1e-9)"""
    import numpy as np
    from scipy.interpolate import CubicSpline
    S, A, P = ball_solution(n)
    return CubicSpline(np.log(S), A)(np.log(s)), CubicSpline(np.log(S), P)(np.log(s))


def fit_deviation(n, S, A, tol=1e-3):
    """fit x = ln(a / a_cone) where |x| < tol by the two modes s^mu (complex pair for n < 8, s^-4 and s^-4 ln s at n = 8, two real roots above);
    returns (relative rms, the first s of the fit)"""
    import numpy as np
    import la
    x_all = np.log(A / math.sqrt(n / (n - 1)))
    first = int(np.nonzero(np.abs(x_all) >= tol)[0].max()) + 1
    sel = np.arange(len(S)) >= first
    s, x = S[sel], x_all[sel]
    d = n * n / 4 - 2 * n
    shift = 0.3 if mutate == "exponent" else 0.0
    if d < 0:
        k = math.sqrt(-d)
        cols = [s ** (-n / 2 + shift) * np.cos(k * np.log(s)), s ** (-n / 2 + shift) * np.sin(k * np.log(s))]
    elif d == 0:
        cols = [s ** (-n / 2 + shift), s ** (-n / 2 + shift) * np.log(s)]
    else:
        q = math.sqrt(d)
        cols = [s ** (-n / 2 + q + shift), s ** (-n / 2 - q + shift)]
    M = np.array(cols).T
    scale = np.abs(M).max(0)
    f = la.lstsq(M / scale, x)
    res = x - (M / scale) @ f.x
    return float(np.sqrt(np.mean(res ** 2)) / np.sqrt(np.mean(x ** 2))), float(s[0])


def ball(quiet=False):
    import numpy as np
    rows = []
    out = (lambda *a, **k: None) if quiet else print
    out("   n      D   h(s)=1-1/a^2 at s=1   s psi at s=3   |a^2/a*^2-1| at s=10   fit rms/rms (|x|<1e-3)  mu")
    for n in (1.5, 2.0, 3.0, 4.5, 5.5, 6.5, 7.5, 8.0, 8.5, 9.5, 11.0):
        S, A, P = ball_solution(n)
        i1, i3, i10 = (int(np.argmin(abs(S - v))) for v in (1.0, 3.0, 10.0))
        h1 = 1 - 1 / A[i1] ** 2
        e10 = abs(A[i10] ** 2 / (n / (n - 1)) - 1)
        rel, s_first = fit_deviation(n, S, A)
        d = n * n / 4 - 2 * n
        mu = f"{-n / 2:+.3f} +- {math.sqrt(-d):.3f} i" if d < 0 else f"{-n / 2 + math.sqrt(d):+.3f}, {-n / 2 - math.sqrt(d):+.3f}"
        out(f"{n:5.1f} {n + 2:6.1f} {h1:14.6f} {S[i3] * P[i3]:18.6f} {e10:20.2e} {rel:22.2e}  {mu}")
        rows.append(dict(n=n, h_s1=h1, spsi_s3=S[i3] * P[i3], dev_s10=e10, fit_rel_rms=rel))
        far = max(20 * S[-1] ** (-(n / 2 - math.sqrt(max(n * n / 4 - 2 * n, 0.0)))), 1e-9)
        say(abs(S[-1] * P[-1] / (1 / math.sqrt(2)) - 1) < far and abs(A[-1] ** 2 / (n / (n - 1)) - 1) < far,
            f"n = {n}: at s = {S[-1]:.0f} a^2 = n/(n-1) and s psi = 1/sqrt 2 to within 20 s^mu (the slowest mode) = {far:.1e}")
        say(rel < 5e-3, f"n = {n}: the deviation is the two modes s^mu to {rel:.1e} (rms over |x| < 1e-3, s from {s_first:.1f})")
    return rows


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
    if cmd == "derive":
        derive()
    elif cmd == "ball":
        ball()
    else:
        sys.exit(__doc__)
    print("PASS" if not bad else f"{bad} FAILED")
    sys.exit(bad > 0)
