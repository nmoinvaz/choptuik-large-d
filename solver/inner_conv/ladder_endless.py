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
Each check exits 1 when it fails.  --mutate=s (tip, fresh) drops the terms odd in i omega from the limit problem.
"""

import csv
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


if __name__ == "__main__":
    cmd = [a for a in sys.argv[1:] if not a.startswith("--")]
    todo = {"tip-forecast": tip_forecast, "tip-converge": tip_converge, "tip": tip, "fresh-forecast": fresh_forecast, "fresh": fresh, "derived-converge": derived_converge}
    if not cmd or cmd[0] not in todo:
        sys.exit(__doc__)
    sys.exit(int(bool(todo[cmd[0]]())))
