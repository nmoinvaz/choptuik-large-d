#!/usr/bin/env python3
"""Checks for proof/LADDER_ENDLESS.md: the complex scalar field with one rotating phase at D = infinity.

Phi = (-t)^(-i omega) f(S), c^2 = C(S), S = omega^2 s/t^2, Phi_s = Phi_ll, c_s = |Phi_l|^2 c, dl = c dt.  x = 2 A^2 is
|Phi_l|^2 at the center for t = -1, xi = x/omega^2.  The solution is smooth when D(xi, omega) = 0.

    derive              the equations (1.1), (1.2), (4.1), (5.1) in sympy
    amplitude           D at xi = 0 against its closed form, and D* = -conj D
    zeros [--n=8]       the stored zeros data/ladder_endless_zeros.csv by one Newton step
    region              the upper bound of |D| at four complex xi
    transport           the formula for D at xi = 2.1
    slow                slow solutions of (4.1), away from the tip and near it
    flux                the crossings of the counting step as whole numbers
    counts              the scores of the forecasts of counts at omega 10 and 16
    ratio               the ratio p of Lemma 10 on its way from the tip to S = 0+
    outward             solutions 1, 2, 3, 5 and 10 along real S out to 10^6
    height              the height V of section 3 from its definition, and Lemma 3, on a grid
    geometry [c1 .. c6] the constants C1 to C6 of section 3 in ball arithmetic (python-flint), about 5 minutes
    tip-forecast        forecast of the tip test from the limit problem: data/ladder_endless_tip_forecast.csv
    tip-converge        the solved values at four tolerances and three starts, no forecast read: ..._tip_converge.csv
    tip                 the tip test against the forecast: ..._tip.csv
    derived-converge    the forecast's own convergence in its start
    fresh-forecast      forecasts of two points not looked at before: ..._tip_fresh_forecast.csv
    fresh               their runs, one each: ..._tip_fresh.csv
Each check exits 1 when it fails.  --mutate=COMMAND breaks that check's input (c1 to c6 for geometry);
--mutate=circles (height) changes the phase, so that Lemma 3 must fail; --mutate=s (tip,
fresh) drops the terms odd in i omega from the limit problem.
"""

import bisect
import cmath
import csv
import math
import os
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import exp1

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = OPT.get("mutate")
DATA = OPT.get("data", f"{HERE}/data")
A_TIP = 8.0  # the point tau = -8, below the tip


def write(name, head, rows):
    with open(f"{DATA}/{name}", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def read(name):
    return list(csv.DictReader(open(f"{DATA}/{name}")))


# ---- the tip problem: a = a0 e^al, b = b0 e^be, C = C0 e^ga over the leading flow, p = (ln a)', q = (ln b)', ' = d/dtau


def star(al, be, ga, p, q, g0, p0, eta, rho, rho_t, eta_t):
    """the system (*) of the note; rho = i omega eta"""
    g, eg = g0 * np.exp(al + be - ga), np.exp(ga)
    gt = g * (4 * eta + p + q - g - g0)
    pt = eg * p + 0.5 * gt - eta_t - rho_t - (p - 0.5 * g + eta + rho) * (p - g + g0 + rho)
    qt = eg * q + 0.5 * gt - eta_t + rho_t - (q - 0.5 * g + eta - rho) * (q - g + g0 - rho)
    return [p - p0, q - p0, g - g0, pt, qt]


def leg(fun, y, t0, args=(), rtol=1e-11):
    """from tau = t0 > 0 down to A_TIP, then around the tip to -A_TIP on the lower side"""
    o = dict(method="BDF", rtol=rtol, atol=rtol * 1e-3)
    y = solve_ivp(lambda L, y: np.exp(L) * np.array(fun(L + 0j, y, *args)), (np.log(t0), np.log(A_TIP)), y, **o).y[:, -1]
    turn = lambda ph, y: 1j * A_TIP * np.exp(1j * ph) * np.array(fun(np.log(A_TIP) + 1j * ph, y, *args))
    return solve_ivp(turn, (0, -np.pi), y, **o).y[:, -1]


def h(z):
    return z * np.exp(z) * exp1(z) if abs(z) < 300 else 1 - 1 / z + 2 / z**2 - 6 / z**3


def limit_problem(L, y):
    """x = infinity: eta = 0, tau = K E1(2N)"""
    al, be, ga, p, q, N = y
    g0 = h(2 * N) / (2 * np.exp(L))
    rho = -1j * np.sqrt(h(2 * N) / (4 * N)) * np.exp(-L / 2) * (0 if MUT == "s" else 1)
    return star(al, be, ga, p, q, g0, -g0 / (2 * N), 0, rho, -rho * g0, 0) + [-g0]


def derived(N_end, t0=3e5, odd=1.5):
    """a/a0 at -A_TIP for a leading flow with N = N_end there; N_end = None is the echo-free tip.  At tau = t0 the part of
    al odd in omega is 3 rho/2; odd = 0 leaves it out, as the first forecasts did (with t0 = 3e4)"""
    if N_end is None:
        f = lambda L, y: star(*y, 0.5 * np.exp(-L), 0, 0, 0, 0, 0)
        return np.exp(leg(f, np.array([-1 / (4 * t0), -1 / (4 * t0), 1 / (2 * t0), 1 / (4 * t0**2), 1 / (4 * t0**2)], complex), t0)[0])
    lnK = np.log(A_TIP / abs(exp1(2 * N_end)))
    N0 = brentq(lambda n: lnK + np.log(h(2 * n) / (2 * n)) - 2 * n - np.log(t0), 1e-9, 1000)
    p0 = -h(2 * N0) / (4 * N0 * t0)
    r0 = -1j * odd * np.sqrt(-p0 + 0j)
    y0 = [r0 - 1 / (4 * t0), -r0 - 1 / (4 * t0), 1 / (2 * t0), p0 - r0 * h(2 * N0) / (2 * t0), p0 + r0 * h(2 * N0) / (2 * t0), N0]
    y = leg(limit_problem, np.array(y0, complex), t0)
    return np.exp(y[0])


def full_problem(L, y, w, xi, e):
    al, be, ga, p, q, N = y
    z = exp1(N) - e
    C0, sg, x = np.exp(xi - N), 0.5 * xi * np.exp(xi) * z, w * w * xi
    eta, g0 = 2 * sg / (x * C0), 8 * sg * sg * (N / xi) / (x * C0 * C0)
    rho, eta_t = 1j * w * eta, eta * (2 * eta - g0)
    return star(al, be, ga, p, q, g0, rho * rho, eta, rho, 1j * w * eta_t, eta_t) + [-2 * N * np.exp(2 * N) * z * z / w**2]


def solved(w, xi, rtol, start=0.02):
    """a/a0 at -A_TIP from the full equations, started near the center, and N there"""
    e, N0 = exp1(xi), xi * (1 + start)
    f = lambda N: 0.5 * np.exp(-2 * N) / (N * (exp1(N) - e) ** 2)
    o = dict(limit=800, epsrel=1e-12)
    t0 = w * w * (quad(f, N0, N0 + 1, **o)[0] + quad(f, N0 + 1, N0 + 60, **o)[0])
    y = leg(full_problem, np.array([0, 0, 0, 0, 0, N0], complex), t0, (w, xi, e), rtol)
    return np.exp(y[0]), y[5]


def N_at_tip(w, xi):
    e, N = exp1(xi), complex(xi + np.log(w * np.sqrt(xi) / 6), 1.5)
    f = lambda N: 0.5 * np.exp(-2 * N) / (N * (exp1(N) - e) ** 2)
    for _ in range(50):
        v = w * w * (quad(lambda t: f(N + t).real, 0, 40, limit=400)[0] + 1j * quad(lambda t: f(N + t).imag, 0, 40, limit=400)[0])
        N += (d := (v + A_TIP) / (w * w * f(N)))
        if abs(d) < 1e-10:
            return N


RTOL, START = 1e-12, 0.01  # of the solved values, fixed by tip-converge before the fresh point
ERR = {5: 0.0008, 10: 0.0008, 20: 0.0006, 40: 0.0003}  # the forecast's errors, set before the first run
FIRST_OLD = {(10, 160): (0.1268, 0.0023), (10, 320): (0.1265, 0.0023), (40, 160): (0.06207, 0.0002), (40, 320): (0.06196, 0.0002)}


def old_law(xi, w):
    """limit + c/omega, least squares on the converged values at omega 10 to 80; the error is one standard deviation"""
    t = {int(r["omega"]): float(r["start_0.005"]) for r in read("ladder_endless_tip_converge.csv") if int(r["xi"]) == xi}
    ws = np.array([10.0, 20, 40, 80])
    y, M, v = np.array([t[int(u)] for u in ws]), np.c_[ws**0, 1 / ws], np.array([1, 1 / w])
    fit = np.linalg.solve(M.T @ M, M.T @ y)
    s2 = np.sum((M @ fit - y) ** 2) / 2
    return float(v @ fit), float(np.sqrt(s2 + s2 * v @ np.linalg.solve(M.T @ M, v)))


def forecast_row(xi, w, F, old, **k):
    N = N_at_tip(w, xi)
    z = derived(N, **k) - F
    counts = "no old law" if not old else "yes" if abs(abs(z) - old[0]) > ERR[xi] + old[1] else "no"
    old = (f"{old[0]:.5f}", f"{old[1]:.5f}") if old else ("", "")
    return [xi, w, f"{N.real:.3f}", f"{N.imag:.3f}", f"{abs(z):.5f}", f"{z.real:.5f}", f"{z.imag:.5f}", ERR[xi], *old, counts]


F_HEAD = ["xi", "omega", "re_N", "im_N", "difference", "re", "im", "error", "old_law", "old_error", "counts"]


def tip_forecast():
    F = derived(None)
    rows = [forecast_row(xi, w, F, FIRST_OLD.get((xi, w)), t0=3e4, odd=0) for xi in (10, 20, 40) for w in (160, 320)]
    for r in rows:
        print(*r)
    write("ladder_endless_tip_forecast.csv", F_HEAD, rows)
    return 0


def tip_converge():
    """|a - a_free| at -A_TIP for four tolerances and three starting points, no forecast read; exit 1 when the last two
    tolerances differ by more than a tenth of ERR"""
    F, bad, rows = derived(None), 0, []
    for xi in (10, 20, 40):
        for w in (10, 20, 40, 80, 160, 320):
            v = [abs(solved(w, xi, r)[0] - F) for r in (1e-9, 1e-10, 1e-11, 1e-12)]
            u = [abs(solved(w, xi, 1e-12, s)[0] - F) for s in (0.01, 0.005)]
            step, ok = abs(v[3] - v[2]), abs(v[3] - v[2]) <= ERR[xi] / 10
            bad += not ok
            rows.append([xi, w, *(f"{a:.6f}" for a in v + u), f"{step:.1e}", f"{abs(u[1] - u[0]):.1e}", f"{ERR[xi] / 10:.0e}", "OK" if ok else "BAD"])
            print(*rows[-1], flush=True)
    head = ["xi", "omega", "rtol_1e-9", "rtol_1e-10", "rtol_1e-11", "rtol_1e-12", "start_0.01", "start_0.005", "tol_step", "start_step", "allowed", "verdict"]
    write("ladder_endless_tip_converge.csv", head, rows)
    return bad > 0


def tip():
    """the first run (rtol 1e-9) and the converged one against the same forecast; the verdict is for the converged one"""
    F, bad, rows = derived(None), 0, []
    for r in read("ladder_endless_tip_forecast.csv"):
        xi, w = int(r["xi"]), int(r["omega"])
        a9, a = solved(w, xi, 1e-9)[0], solved(w, xi, RTOL, START)[0]
        want, err = float(r["difference"]) if MUT is None else abs(derived(N_at_tip(w, xi)) - F), float(r["error"])
        v9, v = ("OK" if abs(abs(z - F) - want) < err else "BAD" for z in (a9, a))
        bad += v == "BAD"
        old, oerr = old_law(xi, w)
        oldv = "OK" if abs(abs(a - F) - old) < oerr else "BAD"
        rows.append([xi, w, f"{want:.5f}", err, f"{abs(a9 - F):.5f}", v9, f"{abs(a - F):.5f}", v, f"{old:.5f}", f"{oerr:.5f}", oldv])
        print(*rows[-1], flush=True)
    if MUT is None:
        head = ["xi", "omega", "forecast", "error", "first_run", "first_verdict", "converged", "verdict", "old_law_refit", "old_error", "old_verdict"]
        write("ladder_endless_tip.csv", head, rows)
    return bad > 0


FRESH = [(10, 640), (5, 320)]
SIZE_ERR, DIST_ERR = 0.0008, (0.0008, 0.002)


def fresh_forecast():
    """the first row as it was committed before its run (t0 = 3e4, odd = 0), the second with the repaired start"""
    F = derived(None)
    rows = [forecast_row(10, 640, F, old_law(10, 640), t0=3e4, odd=0) + [DIST_ERR[0]], forecast_row(5, 320, F, None) + [DIST_ERR[1]]]
    for r in rows:
        print(*r)
    write("ladder_endless_tip_fresh_forecast.csv", F_HEAD + ["distance_error"], rows)
    return 0


def derived_converge():
    """the forecast's own convergence in its start t0, against half the smallest error bar of the size"""
    F, bad = derived(None), 0
    for xi, w in FRESH:
        N = N_at_tip(w, xi)
        v = [derived(N, 3e4, 0) if MUT == "derived-converge" else derived(N), derived(N, 3e6)]
        bad += abs(v[1] - v[0]) > SIZE_ERR / 2
        print(xi, w, "a start 10 times farther moves the difference", np.round(v[0] - F, 6), "by", f"{abs(v[1] - v[0]):.1e}")
    return bad > 0


def fresh():
    """one run per point at RTOL and START, scored on the size and on the distance in the complex plane"""
    F, bad, rows = derived(None), 0, []
    for r in read("ladder_endless_tip_fresh_forecast.csv"):
        xi, w, err, derr = int(r["xi"]), int(r["omega"]), float(r["error"]), float(r["distance_error"])
        d = solved(w, xi, RTOL, START)[0] - F
        want = complex(float(r["re"]), float(r["im"])) if MUT is None else derived(N_at_tip(w, xi)) - F
        size, dist = ("OK" if q else "BAD" for q in (abs(abs(d) - abs(want)) < err, abs(d - want) < derr))
        bad += size == "BAD"
        rows.append([xi, w, f"{abs(want):.5f}", err, f"{abs(d):.5f}", size, f"{d.real:.5f}", f"{d.imag:.5f}", f"{abs(d - want):.5f}", derr, dist, r["old_law"], r["old_error"]])
        print(*rows[-1], flush=True)
    if MUT is None:
        write("ladder_endless_tip_fresh.csv", ["xi", "omega", "forecast", "error", "solved", "size", "re", "im", "distance", "distance_error", "distance_verdict", "old_law", "old_error"], rows)
    return bad > 0


# ---- the equations and the function D


def derive():
    """(1.1) from the field equations, (1.2), (4.1) and the tip equation (5.1), in sympy"""
    import sympy as sp

    I, S, w, T = sp.I, *sp.symbols("S omega T", positive=True)
    f, g, C, a, b = sp.symbols("f g C a b", positive=True)
    k = -1 if MUT == "derive" else 1
    d = {f: I * w * (a - f) / (2 * S), g: -I * w * (b - g) / (2 * S), C: 2 * a * b, S: 1}
    d[a] = w**2 * C * (a - f) / (4 * S**2) + a**2 * b / C - (1 + k * I * w) * a / (2 * S)
    d[b] = w**2 * C * (b - g) / (4 * S**2) + a * b**2 / C - (1 - k * I * w) * b / (2 * S)
    D = lambda e: sum(sp.diff(e, h) * d[h] for h in d)
    # Phi = T^(-i w) f(S), its partner T^(i w) g(S), S = w^2 s/T^2, c^2 = C; Phi_l = -Phi_T/c
    dT = lambda e: sp.diff(e, T) - D(e) * 2 * S / T
    c, ds = sp.sqrt(C), lambda e: D(e) * w**2 / T**2
    p, q = T ** (-I * w) * f, T ** (I * w) * g
    pl, ql = -dT(p) / c, -dT(q) / c
    eqs = [ds(p) + dT(pl) / c, ds(q) + dT(ql) / c, ds(c) - pl * ql * c]
    u, v, N = a / f, b / g, f * g
    eqs += [D(u) - (w**2 * C / 4 / S**2 * (u - 1) + N * u**2 * v / C - (u + I * w * u**2) / 2 / S), D(N) - I * w * N * (u - v) / 2 / S]
    # (4.1) in the time tau of the slow flow N0' = -2 N0/C0, C0' = 2 N0
    N0, C0, nu, ga, x, y = sp.symbols("N0 C0 nu gamma x y", positive=True)
    r0 = 2 * S / (w * C0)
    G0, lam, Q = N0 * r0**2, w**2 * C0 / (4 * S**2), N0 * r0**2 * x * y * sp.exp(nu - ga)
    n, cc = N0 * sp.exp(nu), C0 * sp.exp(ga)
    eqs += [(w**2 * cc / 4 / S**2 * (x - 1) + n * x**2 * y / cc - (x + I * w * x**2) / 2 / S) / lam - (sp.exp(ga) * (x - 1) + x * (Q - r0 / w - I * r0 * x))]
    eqs += [(I * w * (x - y) / 2 / S + 2 / C0) / lam - (I * r0 * (x - y) + 2 * r0**2), (2 * n * x * y / cc - 2 * N0 / C0) / lam - 2 * Q + 2 * G0]
    eqs += [(sp.diff(r0, S) + sp.diff(r0, C0) * 2 * N0) / lam - 2 * r0 * (r0 / w - G0)]
    t, U = sp.symbols("tau u", positive=True)
    Q = U**2 * sp.exp(-ga) / (4 * t)
    z, fz = t * sp.exp(2 * ga), U - 1
    zt = sp.exp(2 * ga) * (1 + 2 * t * (2 * Q - 1 / (2 * t)))
    eqs += [(sp.exp(ga) * (U - 1) + U * Q) / zt - (fz / (1 + fz) ** 2 + (1 + fz) / (4 * z))]
    res = [sp.simplify(sp.expand(e)) for e in eqs]
    cs = [sp.Integer(1)]
    for n in range(1, 9):
        cs.append(sum(cs[i] * cs[j] * (4 * (n - 1 - i - j) + 1) * cs[n - 1 - i - j] for i in range(n) for j in range(n - i)))
    q = sp.symbols("q", positive=True)
    ser = sum(c_ * q**n for n, c_ in enumerate(cs))
    left = sp.expand(ser - 1 - q * ser**2 * (ser + 4 * q * sp.diff(ser, q)))
    ok = all(r == 0 for r in res) and all(left.coeff(q, n) == 0 for n in range(9)) and all(cs[n] >= (4 * n - 3) * cs[n - 1] for n in range(1, 9))
    print("residuals", res, "series", cs, "OK" if ok else "BAD")
    return not ok


def series(xi, w, J):
    """power series of a and b in S about the center, from (1.1)"""
    iw, w2, O = acb(0, w), w * w, acb(0)
    a, b, d, e, C, K = [acb(1)], [xi], [O], [O], [acb(1)], [2 * xi]
    ab, aK, bK = [xi], [2 * xi], [2 * xi * xi]
    dot = lambda p, q, n, k=0: sum((y * z for y, z in zip(p[k : n + 1], q[n - k :: -1])), O)
    for j in range(1, J + 1):
        C.append(2 * ab[j - 1] / j)
        r, q = (4 * (j - 1) + 2 * (1 + iw)) * a[j - 1], (4 * (j - 1) + 2 * (1 - iw)) * b[j - 1]
        if j > 1:
            r, q = r - 2 * aK[j - 2], q - 2 * bK[j - 2]
        d.append(r / w2 - dot(C, d, j, 1))
        e.append(q / w2 - dot(C, e, j, 1))
        a.append(d[j] * (1 + iw / (2 * j)))
        b.append(e[j] * (1 - iw / (2 * j)))
        ab.append(dot(a, b, j))
        K.append(2 * ab[j] - dot(C, K, j, 1))
        aK.append(dot(a, K, j))
        bK.append(dot(b, K, j))
    return a, b


def D_of(xi, w, J, prec, K=10):
    """(D, D*) from the growth of the coefficients: 2 pi i (w^2/4)^t a_j/Gamma(t), t = j + 1/2 - x/2 + i w, extrapolated in j
    with the powers j^-k and j^(-2iw - k - 1), k < K"""
    from flint import acb_mat

    global acb, arb
    from flint import acb, arb, ctx

    ctx.prec = prec
    w = arb(w)
    xi = acb(arb(str(mp.re(xi))), arb(str(mp.im(xi)))) if not isinstance(xi, acb) else xi
    x, n, out = xi * w * w, 2 * K, []
    js = sorted({int(J * (0.35 + 0.65 * i / (n - 1))) for i in range(n)})
    for y, s in zip(series(xi, w, J), (acb(0, w), acb(0, -w))):
        M, r = acb_mat(n, n), acb_mat(n, 1)
        for i, j in enumerate(js):
            q, h, t = arb(J) / j, (-2 * s * arb(j).log()).exp(), j + arb("0.5") - x / 2 + s
            for k in range(K):
                M[i, k], M[i, K + k] = q**k, h * q ** (k + 1)
            r[i, 0] = y[j] * (t * (w * w / 4).log() - t.lgamma()).exp() * acb(0, 2) * acb.pi()
        out.append(M.solve(r)[0, 0])
    return out[0], (None if xi.is_zero() else out[1] / xi)


def lnD(xi, w, J=None, prec=None):
    x = float(abs(xi)) * w * w
    D = D_of(xi, str(w), J or int(300 + 9 * x + 30 * w), prec or int(600 + 9 * x))[0].log()
    return mp.mpc(float(D.real.mid()), float(D.imag.mid()))


def amplitude():
    """A1 against the closed form, and D* = -conj D for real xi"""
    from flint import acb, arb

    bad, sign = 0, 1 if MUT == "amplitude" else -1
    for w in ("2", "4"):
        D = D_of(mp.mpf(0), w, 300, 300)[0]
        v = arb(w)
        c = 2 * arb.pi() * (acb(0, v) * (v * v / 4).log()).exp() * acb(0, v / 2).rgamma() * acb(arb("0.5"), v / 2).rgamma()
        E, F = D_of(mp.mpf("0.5"), w, 400, 400)
        r = [float(abs(D / c - 1)), float(abs(F - sign * E.conjugate()) / abs(E))]
        ok = max(r) < 1e-12
        bad += not ok
        print(w, "D(0) over its closed form - 1:", f"{r[0]:.1e}", " D* + conj D:", f"{r[1]:.1e}", "OK" if ok else "BAD")
    return bad > 0


def zeros():
    """the stored zeros, by one Newton step of a second program; --n=30 for all (long)"""
    bad = 0
    for r in read("ladder_endless_zeros.csv")[: int(OPT.get("n", 8))]:
        w, x = mp.mpf(r["omega"]) + (mp.mpf("1e-4") if MUT == "zeros" else 0), mp.mpf(r["x"])
        h, o = mp.mpf("1e-9"), dict(J=int(300 + 20 * x), prec=int(400 + 12 * x))
        val = lambda w, x: (lambda D: mp.mpc(str(D.real.mid()).strip("[]").split()[0], str(D.imag.mid()).strip("[]").split()[0]))(D_of(x / w**2, mp.nstr(w, 40), **o)[0])
        D0 = val(w, x)
        Dw, Dx = (val(w + h, x) - D0) / h, (val(w, x + h) - D0) / h
        det = Dw.real * Dx.imag - Dw.imag * Dx.real
        dw, dx = (-D0.real * Dx.imag + D0.imag * Dx.real) / det, (-Dw.real * D0.imag + Dw.imag * D0.real) / det
        # index of the zero as a map of the (xi, omega) plane; det is d(D)/d(omega, x)
        ok = max(abs(dw), abs(dx)) < 1e-6 and -det > 0
        bad += not ok
        print(r["n"], r["omega"], r["x"], f"step {float(dw):.1e} {float(dx):.1e}", "index", "+1" if -det > 0 else "-1", "OK" if ok else "BAD", flush=True)
    return bad > 0


def Q_minus(xi):
    """Q_- and P on the lower half plane: S at the tip has the argument -pi"""
    e = mp.e1(xi)
    q = -xi / 2 - xi / 2 * (mp.log(mp.exp(xi) / 2 * e) - 1j * mp.pi) + mp.quad(lambda t: mp.log(1 - mp.e1(xi + t) / e), [0, 1, 3, 8, 40]) / 2
    p = -xi / 2 - mp.quad(lambda t: xi * mp.log(mp.exp(xi) / 2 * (mp.e1(xi * t) - e)), [0, 0.01, 0.5, 1]) / 2
    return q, p


def region():
    """A3: ln|D| - w^2 V over w must not grow; V is Re P at the first two points and Re Q_- at the others"""
    bad = 0
    for e, kind in ((2 + 0.6j, 1), (1 + 0.6j, 1), (0.1 + 0.6j, 0), (0.2 + 0.4j, 0)):
        for g in (0.05 - 0.05j, 0.2 - 0.2j, 0.3 - 0.6j, 0.5 - 0.5j):
            xi = mp.findroot(lambda N: mp.e1(N) - e, mp.mpc(g), verify=False)
            if abs(mp.e1(xi) - e) < 1e-12 and -2 < xi.imag < 0:
                break
        V = Q_minus(xi)[1 - kind if MUT == "region" else kind].real
        v = [float((lnD(xi, w).real - w * w * V) / w) for w in (4, 6, 8, 10)]
        ok = max(v[2:]) < 1.05 * max(v[:2])
        bad += not ok
        print("e", e, "xi", mp.nstr(xi, 6), "V", mp.nstr(V, 5), "(ln|D| - w^2 V)/w at 4, 6, 8, 10:", np.round(v, 3), "OK" if ok else "BAD", flush=True)
    return bad > 0


def transport():
    """Lemma 10 at xi = 2.1: what is left of ln D after w^2 Q_- + i w ln S_T grows like ln w, its argument settles"""
    xi, rows = mp.mpf("2.1"), []
    q = Q_minus(xi)[0] - (1j * mp.pi * xi if MUT == "transport" else 0)
    for w in (3, 4, 5, 6, 8, 10):
        z = lnD(xi, w) - w * w * q - 1j * w * (mp.log(mp.exp(xi) / 2 * mp.e1(xi)) - 1j * mp.pi)
        rows.append([w, float(z.real), float(z.imag / 2 / mp.pi) % 1])
        print(w, "left: real part", round(rows[-1][1], 5), " argument in turns", round(rows[-1][2], 5), flush=True)
    s = [(b[1] - a[1]) / math.log(b[0] / a[0]) for a, b in zip(rows, rows[1:])]
    t = [abs((b[2] - a[2] + 0.5) % 1 - 0.5) for a, b in zip(rows, rows[1:])]
    ok = max(s) < 3.5 and t[-1] < 0.02 and all(b < 1.05 * a for a, b in zip(t, t[1:]))
    print("slope in ln omega", np.round(s, 3), "steps of the argument", np.round(t, 4), "OK" if ok else "BAD")
    return not ok


def slow():
    """Lemmas 5 and 8: (4.1) from the pole along S < 0 toward the tip, and around a half circle to S > 0"""
    k = -1 if MUT == "slow" else 1

    def follow(xi, w, path):
        def rate(S, y, dS):
            u, v, nu, ga, n0 = y
            C0 = np.exp(xi - np.exp(n0))
            r, lam = 2 * S / (w * C0), w * w * C0 / (4 * S * S)
            G = np.exp(n0) * r * r
            q, eta = G * u * v * np.exp(nu - ga), r / w
            U, V = np.exp(ga) * (u - 1) + u * (q - eta - 1j * r * u), np.exp(ga) * (v - 1) + v * (q - eta + 1j * r * v)
            return dS * np.array([lam * U, lam * V, lam * (1j * r * (u - v) + 2 * r * r), 2 * lam * (q - G), -2 / C0])

        S0, N = path[0], xi + 0j
        for _ in range(50):
            N += (exp1(N) - exp1(xi) - 2 * np.exp(-xi) * S0) * N * np.exp(N)
        y = np.array([1 + 2j * S0 / w, 1 - 2j * S0 / w, 0, 0, np.log(N)])
        for a, b in zip(path, path[1:]):
            y = solve_ivp(lambda t, y: rate(a + (b - a) * t, y, b - a), (0, 1), y, method="BDF", rtol=1e-9, atol=1e-13).y[:, -1]
            u, v, nu, ga, n0 = y
            r = 2 * b / (w * np.exp(xi - np.exp(n0)))
            yield 1 / abs(4 * np.exp(n0) * r * r), abs(u - 1 - k * 1j * r), abs(nu), abs(ga)

    bad = 0
    for xi in (2.1, 0.8):
        ST, half = 0.5 * np.exp(xi) * exp1(xi), []
        for w in (20, 40, 80, 160):
            near = list(follow(xi, w, [-0.02 * ST] + [-(1 - d) * ST for d in (0.5, 0.2, 0.1, 0.05, 0.03)]))
            m = max(4 * t * max(q) for t, *q in near if t > 1)
            half.append([w * w * q for q in list(follow(xi, w, [-0.02 * ST] + [-0.5 * ST * np.exp(1j * p) for p in np.linspace(0, np.pi, 9)]))[-1][2:]])
            bad += m > 20
            print(xi, w, "near the tip, largest |tau| (|U|, |nu|, |gamma|):", round(m / 4, 2), " after the half circle, w^2 (|nu|, |gamma|):", np.round(half[-1], 6))
        bad += np.max(np.abs(np.array(half[-1]) / half[1] - 1)) > 0.01
    print("BAD" if bad else "OK")
    return bad > 0


def turns(args):
    """winding of D along omega = w0..w1 (even in ln omega), x = x0..x1 or an arc, in turns

    Steps above 1 radian are halved.  Then every step is halved, and that must not change the result: a lost turn on an edge
    that two faces share cancels in the balance of flux().
    """
    w0, w1, x0, x1, arc = args
    at = lambda t: (w0 * (w1 / w0) ** t, x0 * mp.exp(1j * arc * t) if arc else x0 + (x1 - x0) * t)
    val = lambda t: (lambda w, x: lnD(x / w**2, w, 600, 420).imag)(*at(t))
    wrap = lambda d: float((d + mp.pi) % (2 * mp.pi) - mp.pi)
    P, last = [(t, val(t)) for t in (k / 32 for k in range(33))], None
    while True:
        i = 0
        while i < len(P) - 1:
            if abs(wrap(P[i + 1][1] - P[i][1])) > 1:
                t = (P[i][0] + P[i + 1][0]) / 2
                P.insert(i + 1, (t, val(t)))
            else:
                i += 1
        out = sum(wrap(b[1] - a[1]) for a, b in zip(P, P[1:])) / 2 / math.pi
        if last is not None and abs(out - last) < 1e-9:
            return out
        last = out
        P = sorted(P + [(t, val(t)) for t in ((a[0] + b[0]) / 2 for a, b in zip(P, P[1:]))], key=lambda p: p[0])


def ratio():
    """p = dv/du of Lemma 10 from |tau| = 30 near the tip to 0+, along the circle about e: p_tau = 4 i r0 p + G0 (1 - p^2)"""
    from scipy.special import exp1 as E

    bad, sign = 0, -1 if MUT == "ratio" else 1
    for xi in (2.1, 2.0, 2.1 - 0.05j):
        e, ends = complex(E(complex(xi))), []
        turn = lambda c: abs(e) * np.exp(1j * (np.angle(e) + c))  # t - e
        for w in (20, 80, 320, 1280, 5120):
            c0 = -np.pi + 1e-7
            t = e + turn(c0)
            N = -np.log(t) - np.log(1 - np.log(abs(t)))
            for _ in range(60):
                d = (E(N) - t) * N * np.exp(N)
                N += d * min(1, 0.5 * abs(N) / (abs(d) + 1e-300))
            slow = lambda c, y: [-y[0] * np.exp(y[0]) * 1j * turn(c), w * w * np.exp(-y[0]) * 1j / 2 / turn(c)]
            s = solve_ivp(slow, (c0, 0), [N, w * w * E(2 * N) / 2 / turn(c0) ** 2], rtol=1e-10, atol=1e-14, dense_output=True).sol
            start = brentq(lambda c: abs(s(c)[1]) - 30, c0, -1e-3)
            f = lambda c, y: -2 * w * sign * y + s(c)[0] * np.exp(s(c)[0]) * 1j * turn(c) / 2 * (1 - y**2)
            p = solve_ivp(f, (start, 0), [1 + 0j], method="BDF", rtol=1e-7, atol=1e-10).y[0]
            ends.append((abs(p).max(), w * abs(p[-1])))
        a = np.array(ends)
        ok = a[:, 0].max() < 2 and np.ptp(a[:, 1]) < 0.01 * a[0, 1]
        bad += not ok
        print("xi", xi, "omega 20 to 5120: largest |p|", a[:, 0].round(4), "omega |p| at 0+", a[:, 1].round(4), "OK" if ok else "BAD")
    return bad > 0


def outward():
    """solutions 1, 2, 3, 5 and 10 along real S out to 10^6: y_- from its series at S < 0, below S = 0 on a path on which
    Re psi falls, then (1.2) for real xi.  The control moves x by 10^-3, so that D is not 0."""
    global acb, arb
    from flint import acb, arb

    def rate(S, y, w):
        u, v, n, c = y
        k, q = w * w * np.exp(c) / (4 * S * S), np.exp(n - c) * u * v
        du, dv = k * (u - 1) + q * u - (u + 1j * w * u * u) / (2 * S), k * (v - 1) + q * v - (v - 1j * w * v * v) / (2 * S)
        return np.array([du, dv, 1j * w * (u - v) / (2 * S), 2 * q])

    def go(f, a, b, y, **k):
        with np.errstate(over="ignore", invalid="ignore"):  # trial steps that are then refused
            return solve_ivp(f, (a, b), y, method="DOP853", rtol=1e-12, atol=1e-14, **k)

    bad, zs, J, turn = 0, read("ladder_endless_zeros.csv"), 14, 0.9
    for n in (1, 2, 3, 5, 10):
        w, x = float(zs[n - 1]["omega"]), float(zs[n - 1]["x"]) + (1e-3 if MUT == "outward" else 0)
        xi, iw = x / w**2, 1j * w
        ST, S0 = 0.5 * np.exp(xi) * exp1(xi), w * w * np.exp(xi) / 24
        r, R = min(0.02 * ST, 0.02), 0.3 * ST
        a, b = (np.array([complex(z) for z in p]) for p in series(acb(xi), arb(w), J))
        j = np.arange(1, J + 1)
        f, g = np.r_[1, a[1:] * iw / (2 * j + iw)], np.r_[xi, -b[1:] * iw / (2 * j - iw)]
        C = np.r_[1, 2 * np.convolve(a, b)[:J] / j]
        A, B, F, G, C = (np.polyval(p[::-1], -r) for p in (a, b, f, g, C))
        y, N = np.array([A / F, B / G, np.log(F * G), np.log(C)]), [np.log(xi + 0j)]
        slow = lambda S, m: -2 * np.exp(np.exp(m[0]) - xi)  # d ln N0/dS
        y = go(lambda s, y: rate(-s, y, w) * -1, r, R, y).y[:, -1]
        y = go(lambda t, y: rate(-R * np.exp(1j * t), y, w) * -R * 1j * np.exp(1j * t), 0, turn, y).y[:, -1]
        N = go(lambda s, m: -slow(-s, m), 0, R, N).y[:, -1]
        N = go(lambda t, m: slow(0, m) * -R * 1j * np.exp(1j * t), 0, turn, N).y[:, -1]
        SA = -R * np.exp(1j * turn)
        L, at = np.log(S0 / SA), lambda t: SA * (S0 / SA) ** t
        dpsi = go(lambda t, z: [slow(0, z) * at(t) * L, np.exp(xi - np.exp(z[0])) / (4 * at(t)) * L], 0, 1, [N[0], 0j]).y[1, -1]

        def straight(t, Y):  # straight in psi
            dS = 4 * Y[0] ** 2 / np.exp(xi - np.exp(Y[1])) * dpsi
            return np.concatenate([[dS, slow(0, Y[1:]) * dS], rate(Y[0], Y[2:], w) * dS])

        y = go(straight, 0, 1, np.concatenate([[SA], N, y])).y[2:, -1]
        miss = abs(y[0] - np.conj(y[1]))
        blow = lambda L, y: 30 - y[3].real
        blow.terminal = True
        y[1:] = np.conj(y[0]), y[2].real, y[3].real

        def real(L, y):
            d = rate(np.exp(L), np.array([y[0], np.conj(y[0]), y[2].real, y[3].real]), w) * np.exp(L)
            return np.array([d[0], np.conj(d[0]), d[2].real, d[3].real])

        s = go(real, np.log(S0), np.log(1e6), y, events=blow)
        end, C = np.exp(s.t[-1]), np.exp(s.y[3, -1].real)
        ok = end > 9e5 and C < 1.2 * np.exp(xi) and miss < 1e-5
        bad += not ok
        print(f"solution {n}: |u - conj v| = {miss:.1e} at S = {S0:.2f}, reaches S = {end:.3g} with C = {C:.4g}, e^xi = {np.exp(xi):.4g}", "OK" if ok else "BAD", flush=True)
    return bad > 0


def height():
    """V - Re P from its definition, without C1 to C6: the lowest pass of Re psi from the S > 0 side of the pole to the
    edge of Delta, on a polar grid about e, against max(0, Re H(e)); and the extremes of Re psi on each circle (Lemma 3)"""
    from heapq import heappop, heappush

    from scipy.special import exp1 as E

    n, m, far, bad = 700, 2400, 100.0, 0
    for e in (0.0426 + 0j, 0.04 + 0.7j, 0.1 + 0.6j, 0.2 + 0.4j, 0.313 + 0.6j, 0.45 + 0.5j, 0.72 + 0.6j, 0.8 + 1.1j, 1.5 + 1j):
        rho, chi = np.geomspace(3e-3, far, n), np.angle(e) + np.linspace(-np.pi, np.pi, 2 * m + 1)
        i0, T, N = np.argmin(abs(chi)), e + rho[:, None] * np.exp(1j * chi), np.empty((n, 2 * m + 1), complex)

        def invert(t, N):
            t = np.where(t.real > 0, t - 2j * np.pi * np.round(t.imag / 2 / np.pi), t)
            for _ in range(12):
                d = (E(N) - t) * N * np.exp(N)
                N = N + d * np.minimum(1, 0.4 * abs(N) / (abs(d) + 1e-300))
                N = np.minimum(N.real, 40) + 1j * N.imag
            return N

        N[:, i0] = invert(T[:, i0], np.exp(-T[:, i0] - np.euler_gamma))
        for i in range(i0 + 1, 2 * m + 1):
            N[:, i] = invert(T[:, i], N[:, i - 1])
        for i in range(i0 - 1, -1, -1):
            N[:, i] = invert(T[:, i], N[:, i + 1])
        nn, c = np.exp(-N * (3 if MUT == "circles" else 1)), np.exp(1j * chi[i0])
        f, tail = (1 - nn[:, i0]) / (2 * rho * c), np.zeros(n, complex)
        tail[:-1] = np.cumsum(((f[1:] + f[:-1]) / 2 * np.diff(np.log(rho)))[::-1])[::-1]
        g = 1j * nn * np.exp(-1j * chi) / (2 * rho[:, None])
        s = np.concatenate([np.zeros((n, 1)), np.cumsum((g[:, 1:] + g[:, :-1]) / 2 * np.diff(chi), axis=1)], axis=1)
        P = (s - s[:, i0 : i0 + 1] + (tail - 1 / (2 * rho * c))[:, None]).real  # Re psi - Re psi(oo)
        inside = (T.real > 0) | (abs(T - e) < DISC if e.real < 1 else False)
        assert np.isfinite(P[inside]).all()
        rises = np.diff(P[rho < (DISC if e.real < 1 else e.real)], axis=1) > 0
        shape = [(int((~r[:-1] & r[1:]).sum()), int((r[:-1] & ~r[1:]).sum())) for r in rises]
        circles = all(v == (1, 0) or (v == (1, 1) and p < abs(e)) for v, p in zip(shape, rho))
        best, q, found = np.full(P.shape, np.inf), [(P[0, i0], 0, i0)], None
        best[0, i0] = P[0, i0]
        while found is None:
            l, a, b = heappop(q)
            for x, y in ((a + 1, b), (a - 1, b), (a, b + 1), (a, b - 1)):
                if x == n or l >= -1 / (2 * far):
                    found = 0.0, "infinity"
                elif y < 0 or y > 2 * m or not inside[max(x, 0), y]:
                    found = -l, f"t = {T[a, b]:.3f}"
                elif x >= 0 and max(l, P[x, y]) < best[x, y]:
                    best[x, y] = max(l, P[x, y])
                    heappush(q, (best[x, y], x, y))
        p = np.exp(0.6j)
        ReH = quad(lambda u: (p * np.exp(u - np.exp(u) * p) / (E(np.exp(u) * p) - e) / 2).real, -30, np.log(45), limit=400)[0]
        ok = abs(found[0] - (0 if MUT == "height" else max(0, ReH))) < 1 / (2 * far) + 0.001 and circles
        bad += not ok
        print(f"e {e:.4g}: V - Re P = {found[0]:.5f}, edge first at {found[1]}, Re H = {ReH:.5f}, circles {circles}", "OK" if ok else "BAD", flush=True)
    return bad > 0


def counts():
    """the scores of the count forecasts: the mean number of zeros with Im e above a mark, from the forecast's own list

    The lists are ladder_endless_gain_forecast.csv and ladder_endless_gain_forecast2.csv.
    """
    bad = 0
    for r in read("ladder_endless_counts.csv"):
        a, b = float(r["mark_from"]), float(r["mark_to"])
        im = [float(z["im_e"]) for z in read(r["forecast_file"]) if z["omega"] == r["omega"]][MUT == "counts" :]
        f = np.mean([sum(y > m for y in im) for m in np.linspace(a, b, 601)])
        v = "HIT" if abs(f - float(r["counted"])) <= float(r["error"]) else "MISS"
        ok = abs(f - float(r["forecast"])) < 0.02 and v == r["verdict"]
        bad += not ok
        print("omega", r["omega"], "marks", a, "to", b, f"forecast {f:.2f} +- {r['error']}, counted {r['counted']}: {v}", "" if ok else "NOT AS STORED")
    return bad > 0


def flux():
    """zeros in the sector -20 deg < arg x < 0, |x| < 40, at w = 0.3 and 5.9, against the stored real zeros and the leaving ones"""
    from multiprocessing import Pool

    X, r, lo_, hi_ = 40.0, mp.mpf(40) * mp.exp(-1j * mp.pi / 9), 0.3, 5.9
    jobs = {"axis lo": (lo_, lo_, 0, X, 0), "axis hi": (hi_, hi_, 0, X, 0), "ray lo": (lo_, lo_, 0, r, 0), "ray hi": (hi_, hi_, 0, r, 0)}
    jobs |= {"arc lo": (lo_, lo_, X, 0, -math.pi / 9), "arc hi": (hi_, hi_, X, 0, -math.pi / 9)}
    jobs |= {"end 0": (lo_, hi_, 0, 0, 0), "end ray": (lo_, hi_, r, r, 0), "end axis": (lo_, hi_, X, X, 0)}
    with Pool(2) as pool:
        t = dict(zip(jobs, pool.map(turns, jobs.values(), chunksize=1)))
    N = {k: t["ray " + k] - t["arc " + k] - t["axis " + k] for k in ("lo", "hi")}
    L = t["ray lo"] + t["end ray"] - t["ray hi"] - t["end 0"]
    A = t["arc hi"] + t["end axis"] - t["arc lo"] - t["end ray"]  # its outward side is on the other hand
    R = [z for z in read("ladder_endless_zeros.csv") if lo_ < float(z["omega"]) < hi_ and float(z["x"]) < X]
    R = len(R) - (MUT == "flux")
    ok = all(abs(v - round(v)) < 1e-6 for v in (L, A, *N.values())) and R - round(L) - round(A) == round(N["hi"]) - round(N["lo"])
    print({k: round(v, 4) for k, v in t.items()})
    print(f"in through x > 0: {R} stored zeros; out through the ray {L:.6f}, the arc {A:.6f}; N(5.9) = {N['hi']:.6f}, N(0.3) = {N['lo']:.6f}", "OK" if ok else "BAD")
    return not ok


# ---- the geometry of section 3 in ball arithmetic: N = E1^-1(t), n = exp(-N), H(e) = (1/2) int exp(-N) dN/(E1(N) - e)

lo, hi = (lambda x: float(x.lower())), (lambda x: float(x.upper()))
CUT = ["0.05", "0.2", "0.6", "1", "2", "3", "4", "5", "6", "7"]
DISC, YMAX = 1.95, 1.19
CELLS, RK, BAD = [], [], []


def report(name, ok, text):
    BAD.append(not ok)
    print(f"{name}: {'OK' if ok else 'BAD'}  {text}", flush=True)


def E1(N):
    return N.expint(acb(1))


def ball(z, r):
    return z + acb(arb(0, r), arb(0, r))


def integral(f, a, b):
    return acb.integral(f, acb(a), acb(b), rel_tol=arb("1e-7"), abs_tol=arb("1e-7"))


def H(e, k=1):
    """int exp(-N) dN/(E1(N) - e)^k / 2 at a point with Im e >= 0, |e| < 5; N on the ray of angle 0.6, where t passes below e"""
    f = lambda s, _: PH * (-(s * PH)).exp() / (E1(s * PH) - e) ** k
    r = sum((integral(f, a, b) for a, b in zip(CUT, CUT[1:])), acb(0))
    r += integral(lambda v, _: f((-v).exp(), _) * (-v).exp(), -arb("0.05").log(), 14)
    r = ball(r, hi((-arb(14)).exp() / (13 - abs(e)) ** k))  # |t| >= 13 beyond
    N0, m = 7 * PH, abs(e)
    small = (-N0.real).exp() / 7  # |t| in the tail
    r += (-N0).exp() / (-e) ** k
    return ball(r, hi((-N0.real).exp() / PH.real * ((m - small) ** -k - m**-k))) / 2


def cells():
    """the same ray in short pieces: a disc that holds t, and the weight int |exp(-N) dN|"""
    s, c = 1e-6, PH.real
    while s < 7:
        b = s * 1.035
        t = E1(arb((s + b) / 2) * PH)
        w = hi((-(arb(s) * c)).exp() * (arb(b) - arb(s))) * 1.000001
        r = (b - s) / 2 * math.exp(-0.825 * s) / s * 1.000001 + 1e-9  # |dt/ds| = |exp(-N)/N|
        CELLS.append((complex(float(t.real.mid()), float(t.imag.mid())), r, w))
        s = b
    CELLS.extend([(0j, 0.0005, 0.0038), (13 - 0.6j, 0, 1.1e-6)])


def slope(e, rho, k=1):
    """bound of the derivative of H(., k) on the disc of radius rho about e"""
    d = [(abs(c - e) - r - rho, w) for c, r, w in CELLS]
    return math.inf if min(d)[0] <= 0 else k * sum(w / x ** (k + 1) for x, w in d) / 2 * 1.000001


def H_disc(x, y, rho, k=1):
    v, r = H(acb(x, y), k), slope(complex(x, y), rho, k) * rho
    return lo(v.real) - r, hi(v.real) + r, lo(v.imag) - r


def segment(a, b, test, h=0.04):
    """test(range of H on a disc) > 0 on discs that cover the segment, halved where it fails"""
    L, n, least = abs(b - a), 0, 1e9
    k = math.ceil(L / h)
    todo = [(i / k, (i + 1) / k) for i in range(k)]
    while todo:
        u, v = todo.pop()
        c, n = a + (b - a) * (u + v) / 2, n + 1
        m = test(*H_disc(c.real, c.imag, (v - u) / 2 * L * 1.0000001))
        if m > 0:
            least = min(least, m)
        elif v - u < 1e-4 or n > 4000:
            return False, n, m
        else:
            todo += [(u, (u + v) / 2), ((u + v) / 2, v)]
    return True, n, least


def tips(r):
    """(3.1): Re H(e - 2 pi i k), k not 0, for Re e = r and 0 < Im e <= YMAX"""
    Y2 = (2 * math.pi - YMAX) ** 2
    return (math.log(2) - r * Y2 / (Y2 + r * r)) / (2 * Y2) * 1.0001


def N_edge(y):
    """N(iy), 0 < y <= pi, as a ball: Runge-Kutta from y = pi, then Newton steps in ball arithmetic"""
    if not RK:
        N, v, f = complex(-0.3725074, 0), math.pi, lambda N: -1j * N * cmath.exp(N)
        RK.append((v, N))
        while v > 1e-5:
            d = -min(0.002, v * 0.004)
            k1 = f(N)
            k2 = f(N + d / 2 * k1)
            k3 = f(N + d / 2 * k2)
            N, v = N + d * (k1 + 2 * k2 + 2 * k3 + f(N + d * k3)) / 6, v + d
            RK.append((v, N))
    z = RK[min(bisect.bisect_left(RK, -y, key=lambda p: -p[0]), len(RK) - 1)][1]
    m = acb(z.real, z.imag)
    for _ in range(4):
        st = (E1(m) - acb(0, y)) * m * m.exp()
        m = acb((m + st).real.mid(), (m + st).imag.mid())
    return ball(m, hi(abs(st)) * 4 + 1e-15)


def c1():
    lim, w, w2, low, n, a = 1.6 if MUT == "c1" else 1.67, 0, 0, 0, 0, 1e-3
    while a < math.pi:
        b = min(math.pi, a * 1.01 if a < 0.4 else a + 0.004)
        N = N_edge((a + b) / 2)
        N = ball(N, (b - a) / 2 * hi(abs(N * N.exp())) * 1.2 + 1e-12)
        al = -N.imag
        u = hi(-al.sin() / (N * N.exp()).real)  # -q/q'
        w, low, n = max(w, u), min(low, lo(N.real)), n + 1
        if hi((al / 2).tan()) >= 1 / 1.67:
            w2 = max(w2, u)
        a = b
    report("C1 -q/q' < 1.67 on [0.001, pi]", w < lim, f"largest {w:.4f}, {n} pieces; Re N >= {low:.4f}")
    report("C1 -q/q' < 1 where q >= 1/1.67", w2 < 1 and low > -0.375, f"largest {w2:.4f}")


def c2():
    """F = |t|^2 Re[E1(2N)/t^2], binned in |t| over 90 to 270 degrees; then the integral along the cut by parts"""
    todo = [(-3 + 0.25 * i, -2.75 + 0.25 * i, -4.75 + 0.25 * j, -4.5 + 0.25 * j) for i in range(28) for j in range(19)]
    n, least, ok, F = 0, 9, True, [9.0] * 40  # F[k] is a lower bound for |t| in [k, k + 1]/20
    while todo and ok:
        a, b, c, d = todo.pop()
        x, y, r, n = (a + b) / 2, (c + d) / 2, math.hypot(b - a, d - c) / 2, n + 1
        four, N = [(a, x, c, y), (x, b, c, y), (a, x, y, d), (x, b, y, d)], acb(x, y)
        near = lo(abs(N)) - r
        if near <= 0.05:
            if max(abs(a), abs(b), abs(c), abs(d)) >= 0.08:  # inside, Re t > 1
                todo += four
            continue
        t = ball(E1(N), math.exp(-a) / near * r)  # |dt| = |exp(-N)/N| |dN|
        t0, t1 = lo(abs(t)), hi(abs(t))
        if t0 > DISC or lo(t.real) > 0:
            continue
        q = (ball(E1(2 * N), math.exp(-2 * a) / near * r) / t**2).real
        v = lo(q) if q.is_finite() else -9
        if t1 < 0.1 and v > 0:
            least = min(least, v)
        elif r > 0.003 or t0 < 0.095:
            ok = r > 1e-4
            todo += four
        else:
            for k in range(max(2, int(t0 * 20)), min(39, int(t1 * 20)) + 1):
                F[k] = min(F[k], v * (t0 if v > 0 else t1) ** 2)
    m = 9
    for k in range(2, 39):  # the worst |e| is DISC - |t|; |t| < 0.1 counts 0
        u, v = k / 20, (k + 1) / 20
        w = lambda j, z: j / 20 + DISC - z
        s = sum(max(F[j], 0) * (w(j, u) ** -2 - w(j + 1, u) ** -2) / 2 + min(F[j], 0) / 20 * w(j, v) ** -3 for j in range(2, k))
        s += min(F[k], 0) / 20 * w(k, v) ** -3
        m = min(m, F[k] + (0 if MUT == "c2" else 2 * DISC**2 * s))
    report("C2 the level behind the tip", ok and m > 0, f"{n} boxes, ratio >= {least:.4f} for |t| < 0.1, weighted sum >= {m:.4f}")


def corner(x, y, up):
    """Re psi(infinity) - Re psi at the point where |t - e| = DISC meets Re t = 0, on N = s N(corner)"""
    s = math.sqrt(DISC**2 - x * x)
    z = min(y + s, math.pi) if up else y - s
    N, e = N_edge(abs(z)), acb(x, y)
    N = N if up else N.conjugate()
    f = lambda s, _: N * (-(N * s)).exp() / (E1(N * s) - e)
    r = integral(f, "0.05", "0.3") + integral(f, "0.3", 1) + integral(lambda v, _: f((-v).exp(), _) * (-v).exp(), -arb("0.05").log(), 14)
    return hi(((-N).exp() / (acb(0, z) - e) + r).real / 2) + 1e-6


def c3():
    """each corner height moves by at most 0.5 |de|: 1.46/(2*1.67^2) from the integral, 1.46*1.17/(2*1.95^2) from its end"""
    todo = [(0.05 * i, 0.05 * i + 0.05, 0.05 * j, min(YMAX, 0.05 * j + 0.05)) for i in range(20) for j in range(24)]
    n, least, ok = 0, 9, True
    while todo and ok:
        a, b, c, d = todo.pop()
        x, y, r, n = (a + b) / 2, (c + d) / 2, math.hypot(b - a, d - c) / 2, n + 1
        A = max(corner(x, y, 1), corner(x, y, 0)) + 0.5 * r + (0.15 if MUT == "c3" else 0)
        if A < 0 or (b < 0.0501 and d < 0.8001 and A < 0.15):
            least = min(least, max(-A, 0.15 - A if b < 0.0501 and d < 0.8001 else -A))
        elif slope(complex(x, y), r) < 1e3 and (m := H_disc(x, y, r)[0] - A) > 0:
            least = min(least, m)
        else:
            ok = r > 2e-3
            todo += [(a, x, c, y), (x, b, c, y), (a, x, y, d), (x, b, y, d)]
    report("C3 corners below max(0, Re H)", ok, f"{n} boxes, least margin {least:.4f}")


def contour(name, test, sides):
    for s in sides:
        ok, n, w = segment(*s, test)
        report(f"{name} on {s}", ok, f"{n} discs, margin {w:.4f}")


def c4():
    a, b, top = 0.32 if MUT == "c4" else 0.72, 3.9, 1j * YMAX
    contour("C4 Re H < 0", lambda l, h, i: -h, [(a + 0j, a + top), (a + top, b + top), (b + top, b + 0j), (a + 0j, b + 0j)])


def c5():
    d = tips(0) * (4 if MUT == "c5" else 1)
    contour(f"C5 Re H > {d:.4f}", lambda l, h, i: l - d, [(0.313 + 0.4j, 0.313 + 0.8j), (0.05 + 0.4j, 0.313 + 0.4j), (0.05 + 0.8j, 0.313 + 0.8j)])
    contour("C5 Re H > 0.15", lambda l, h, i: l - 0.15, [(0.05 + 0j, 0.05 + 0.8j), (0.03 + 0.8j, 0.05 + 0.8j), (0.03 + 0j, 0.03 + 0.8j), (0.03 + 0j, 0.05 + 0j)])


def c6():
    ok, n, w = True, 0, 9
    for a, b in ((0.313 + 0.4j, 0.72 + 0.4j), (0.72 + 0.4j, 0.72 + 0.8j), (0.72 + 0.8j, 0.313 + 0.8j), (0.313 + 0.8j, 0.313 + 0.4j)):
        k = math.ceil(abs(b - a) / 0.01)
        for i in range(k):
            c = a + (b - a) * (i + 0.5) / k
            w, n = min(w, -H_disc(c.real, c.imag, abs(b - a) / k / 2 * 1.0000001, 2)[1]), n + 1
    report("C6 Re H falls with r on the strip", w > 0, f"{n} discs, slope at least {w:.3f}")
    g, im, W, R = 0.01, 9, [0, 0], 0.411
    r = g * math.sqrt(2) / 2 * 1.0001
    for i in range(42):
        for j in range(93):
            x, y = 0.30 + g * (i + 0.5), 0.035 + g * (j + 0.5)
            near = [k for k in (0, 1) if math.hypot(x - 0.72, y - 0.45 - 0.1 * k) < R + r]
            strip = 0.40 - g < y < 0.80 + g and x > 0.313 - g
            if near or strip:
                a, b, c = H_disc(x, y, r)
                if strip and a <= 0 <= b:
                    im = min(im, c)
                for k in near:
                    W[k] += max(0, b) * g * g
    d, ell = tips(0.30), 0.2
    loss = (sum(W) + d * math.pi * R**2 + d * 0.407 * ell) / ell**2 * (4 if MUT == "c6" else 1)
    c = (im - loss) / 2 / math.pi
    report("C6 gain over loss", c > 0.05, f"Im H at the balance >= {im:.4f}, loss <= {loss:.4f} ({W[0]:.5f}, {W[1]:.5f}, delta {d:.5f}), c >= {c:.4f}")


def geometry():
    global acb, arb, PH
    from flint import acb, arb, ctx

    ctx.prec = 80
    PH = acb(0, arb("0.6")).exp()
    cells()
    for name in [a for a in sys.argv[2:] if not a.startswith("--")] or ([MUT] if MUT else ["c1", "c2", "c3", "c4", "c5", "c6"]):
        globals()[name]()
    return any(BAD)


if __name__ == "__main__":
    cmd = [a for a in sys.argv[1:] if not a.startswith("--")]
    todo = {"tip-forecast": tip_forecast, "tip-converge": tip_converge, "tip": tip, "fresh-forecast": fresh_forecast, "fresh": fresh, "derived-converge": derived_converge, "geometry": geometry, "derive": derive, "amplitude": amplitude, "zeros": zeros, "region": region, "transport": transport, "slow": slow, "flux": flux, "counts": counts, "height": height, "ratio": ratio, "outward": outward}
    if not cmd or cmd[0] not in todo:
        sys.exit(__doc__)
    sys.exit(int(bool(todo[cmd[0]]())))
