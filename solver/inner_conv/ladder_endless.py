#!/usr/bin/env python3
"""Checks for proof/LADDER_ENDLESS.md: the complex scalar field with one rotating phase at D = infinity.

Phi = (-t)^(-i omega) f(s/t^2), c = c(s/t^2), Phi_s = Phi_ll, c_s = |Phi_l|^2 c, dl = c dt.  x = 2 A^2 is |Phi_l|^2 at the
center for t = -1, xi = x/omega^2.  The solution is smooth when its power series in s converges, that is G(x, omega) = 0.

    tip-forecast        forecast of the tip test from the limit problem: data/ladder_endless_tip_forecast.csv
    tip-converge        the solved values at four tolerances and three starts, no forecast read: ..._tip_converge.csv
    tip                 the tip test against the forecast: ..._tip.csv
    derived-converge    the forecast's own convergence in its start
    fresh-forecast      forecasts of two points not looked at before: ..._tip_fresh_forecast.csv
    fresh               their runs, one each: ..._tip_fresh.csv
    geometry [c1 .. c6] the constants C1 to C6 of section 3 in ball arithmetic (python-flint), about 5 minutes
Each check exits 1 when it fails.  --mutate=c1 to --mutate=c6 break the constant of that name.  --mutate=s (tip, fresh) drops the terms odd in i omega from the limit problem.
"""

import bisect
import cmath
import csv
import math
import os
import sys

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
    """the forecast's own convergence in its start t0"""
    F, bad = derived(None), 0
    for xi, w in FRESH:
        N = N_at_tip(w, xi)
        v = [derived(N, t0) - F for t0 in (3e4, 3e5, 3e6)]
        bad += abs(v[2] - v[1]) > 1e-4
        print(xi, w, *np.round(v, 6), "without the odd start", np.round(derived(N, 3e4, 0) - F, 6))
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
    todo = {"tip-forecast": tip_forecast, "tip-converge": tip_converge, "tip": tip, "fresh-forecast": fresh_forecast, "fresh": fresh, "derived-converge": derived_converge, "geometry": geometry}
    if not cmd or cmd[0] not in todo:
        sys.exit(__doc__)
    sys.exit(int(bool(todo[cmd[0]]())))
