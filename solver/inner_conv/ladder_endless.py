#!/usr/bin/env python3
"""Checks for proof/LADDER_ENDLESS.md: the complex scalar field with one rotating phase at D = infinity.

Phi = (-t)^(-i omega) f(s/t^2), c = c(s/t^2), Phi_s = Phi_ll, c_s = |Phi_l|^2 c, dl = c dt.  x = 2 A^2 is |Phi_l|^2 at the
center for t = -1, xi = x/omega^2.  The solution is smooth when its power series in s converges, that is G(x, omega) = 0.

    tip-forecast        forecast of the tip test, from the derived limit problem: data/ladder_endless_tip_forecast.csv
    tip [--mutate=s]    the tip test against the forecast: data/ladder_endless_tip.csv; exit 1 when a point misses.
                        --mutate=s drops the terms odd in i omega from the limit problem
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


def derived(N_end, t0=3e4):
    """a/a0 at -A_TIP for a leading flow with N = N_end there; N_end = None is the echo-free tip"""
    if N_end is None:
        f = lambda L, y: star(*y, 0.5 * np.exp(-L), 0, 0, 0, 0, 0)
        return np.exp(leg(f, np.array([-1 / (4 * t0), -1 / (4 * t0), 1 / (2 * t0), 1 / (4 * t0**2), 1 / (4 * t0**2)], complex), t0)[0])
    lnK = np.log(A_TIP / abs(exp1(2 * N_end)))
    N0 = brentq(lambda n: lnK + np.log(h(2 * n) / (2 * n)) - 2 * n - np.log(t0), 0.05, 1000)
    p0 = -h(2 * N0) / (4 * N0 * t0)
    y = leg(limit_problem, np.array([-1 / (4 * t0), -1 / (4 * t0), 1 / (2 * t0), p0, p0, N0], complex), t0)
    return np.exp(y[0])


def full_problem(L, y, w, xi, e):
    al, be, ga, p, q, N = y
    z = exp1(N) - e
    C0, sg, x = np.exp(xi - N), 0.5 * xi * np.exp(xi) * z, w * w * xi
    eta, g0 = 2 * sg / (x * C0), 8 * sg * sg * (N / xi) / (x * C0 * C0)
    rho, eta_t = 1j * w * eta, eta * (2 * eta - g0)
    return star(al, be, ga, p, q, g0, rho * rho, eta, rho, 1j * w * eta_t, eta_t) + [-2 * N * np.exp(2 * N) * z * z / w**2]


def solved(w, xi, rtol):
    """a/a0 at -A_TIP from the full equations, started near the center, and N there"""
    e, N0 = exp1(xi), xi * 1.02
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


OLD = {10: {160: (0.1268, 0.0023), 320: (0.1265, 0.0023)}, 40: {160: (0.06207, 0.0002), 320: (0.06196, 0.0002)}}
ERR = {10: 0.0008, 20: 0.0006, 40: 0.0003}


def tip_forecast():
    F, rows = derived(None), []
    for xi in (10, 20, 40):
        for w in (160, 320):
            N = N_at_tip(w, xi)
            d, old = abs(derived(N) - F), OLD.get(xi, {}).get(w)
            counts = "no old law" if not old else "yes" if abs(d - old[0]) > ERR[xi] + old[1] else "no"
            rows.append([xi, w, f"{N.real:.3f}", f"{N.imag:.3f}", f"{d:.5f}", ERR[xi], *(old or ("", "")), counts])
            print(*rows[-1])
    write("ladder_endless_tip_forecast.csv", ["xi", "omega", "re_N", "im_N", "difference", "error", "old_law", "old_error", "counts"], rows)
    return 0


def tip():
    """solved at two tolerances of the integrator; the verdict is for the tighter one"""
    F, bad, rows = derived(None), 0, []
    for r in read("ladder_endless_tip_forecast.csv"):
        xi, w = int(r["xi"]), int(r["omega"])
        (a9, _), (a, N) = solved(w, xi, 1e-9), solved(w, xi, 1e-11)
        want, err = float(r["difference"]) if MUT is None else abs(derived(N) - F), float(r["error"])
        v9, v = ("OK" if abs(abs(z - F) - want) < err else "BAD" for z in (a9, a))
        bad += v == "BAD"
        rows.append([xi, w, f"{N.real:.3f}", f"{want:.5f}", err, r["old_law"], f"{abs(a9 - F):.5f}", v9, f"{abs(a - F):.5f}", v])
        print(*rows[-1], flush=True)
    if MUT is None:
        head = ["xi", "omega", "re_N", "forecast", "error", "old_law", "solved_rtol_1e-9", "verdict_1e-9", "solved_rtol_1e-11", "verdict"]
        write("ladder_endless_tip.csv", head, rows)
    return bad > 0


if __name__ == "__main__":
    cmd = [a for a in sys.argv[1:] if not a.startswith("--")]
    todo = {"tip-forecast": tip_forecast, "tip": tip}
    if not cmd or cmd[0] not in todo:
        sys.exit(__doc__)
    sys.exit(todo[cmd[0]]())
