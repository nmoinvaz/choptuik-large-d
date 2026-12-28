#!/usr/bin/env python3
"""cone_law_d3.py [--n=8,2.5,2,1.5,1.2,1.05,1.02] [--csv=FILE] [--mutate=off]: echo-free solutions and their growing rates from D = 10 down to D = 3 (notes/CONNECTION_LAWS.md, 3).

n = D - 2, Q = r^2/n, N = n/(2(1 - Q)).  Solutions and disturbances are integrated from the center to the light cone and halfway around it in complex x^2: what is not smooth at the cone
leaves an imaginary part on the far side.  A solution is a zero of Im E in N; a rate is a zero of Im delta c that is a zero of Im o too (rhs of cone_law_rates.py).
Below D = 3.5 only solutions with N > 1.8 are looked for: at smaller N the part that is not smooth falls too slowly toward the cone for a small circle to hold no other branch point.
Compared with: the two solutions known at D = 4 (r^2/2 = 1/3 and 0.577, gr-qc/0207096), the stored rates of no_echo_pairs.csv at D = 10 and 4.5, and at D = 3 the published list N = q,
rates m/(2q) = m (1 - Q), m = 2 to q - 1 and 2q - 1, with the shift of t at m = 2q (gr-qc/0205107).
--mutate=off: rates of the solution next to the smooth one (N + 0.02).  Exit 1 when a bar is missed."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
from cone_law import KW, MUT, say
import cone_law_rates as c


def around(n, N, lam, tol=1e-12):
    """(E, c, e, o, ...) beyond the cone, and the place of the cone"""
    from scipy.integrate import solve_ivp
    gap = min(0.12, 0.1 * (n - 1)); r = math.sqrt(n - n * n / (2 * N)); f = c.rhs(n, r / math.sqrt(2 * n), complex(lam)); y = c.start(n, r, lam, 0.02)
    near = lambda L, y: (y[1]**2).real - math.exp(L) * (1 + gap); near.terminal = True
    s = solve_ivp(f, (math.log(0.02), 6), y, rtol=tol, atol=1e-15, method="DOP853", events=near); L, y = s.t[-1], s.y[:, -1]; u = math.exp(L); R = -((y[1]**2).real - u) / ((2 * y[1] * f(L, y)[1]).real / u - 1)
    p = lambda t: u + R - R * np.exp(-1j * math.pi * t); dp = lambda t: 1j * math.pi * R * np.exp(-1j * math.pi * t)
    return solve_ivp(lambda t, y: f(np.log(p(t)), y) * dp(t) / p(t), (0, 1), y, rtol=tol, atol=1e-15, method="DOP853").y[:, -1], u + R


def zeros(g, xs):
    from scipy.optimize import brentq
    v = [g(x) for x in xs]; return [brentq(g, a, b, xtol=1e-11) for a, b, p, q in zip(xs, xs[1:], v, v[1:]) if p * q < 0]


def solutions(n, top): return zeros(lambda N: around(n, N, 0.3)[0][0].imag, np.arange(n / 2 + 0.12 if n >= 1.5 else 1.8, top, 0.09))


def rates(n, N, top):
    """growing rates over 1 - Q, the shift of t left out"""
    al = n / (2 * N); at = lambda l, i: around(n, N, l * al)[0][i].imag; out = []
    for z in zeros(lambda l: at(l, 4), np.arange(1.03, top, 0.043)):
        if abs(at(z, 3)) < 1e-5 * abs(at(z + 0.03, 3)) and abs(z * al - 1) > 1e-4: out.append(z)
    return out


def main():
    bad, rows, known = 0, [], {}; ns = [float(a) for a in KW.get("n", "8,2.5,2,1.5,1.2,1.05,1.02").split(",")]
    for r in csv.DictReader(open(os.path.join(HERE, "no_echo_pairs.csv"))):
        if r["kind"] == "real" and r["D"] != "inf" and float(r["change_K"]) < 1e-6 and float(r["Re_lambda"]) > 1e-3 and abs(float(r["Re_lambda"]) - 1) > 1e-6:
            n = float(r["D"]) - 2; known.setdefault((n, int(r["j"])), [float(r["r"]), []])[1].append(float(r["Re_lambda"]) / (1 - float(r["r"])**2 / n))
    for n in ns:
        m = solutions(n, n / 2 + 3.75 + min(n - 1, 1) / 4)[:4 if n >= 1.5 else 3]; print(f"     n {n:g}: solutions at N = {', '.join(f'{x:.5f}' for x in m)}")
        if n >= 1.5: bad += say(abs(m[0] - (n + 1) / 2) < 1e-6, f"  the first is the flat homogeneous one, N = (n + 1)/2"); m = m[1:]
        for j, N in enumerate(m, 1):
            Q = 1 - n / (2 * N); l = rates(n, N + (0.02 if MUT == "off" else 0), min(2 * j + 1.6, 2 * N + 0.5)); rows += [[f"{n:g}", j, f"{N:.8f}", f"{Q:.8f}", f"{2 * N / n:.6f}", i + 1, f"{x:.6f}"] for i, x in enumerate(l)]
            print(f"     number {j}: Q {Q:.5f}, shift of t at {2 * N / n:.4f}, other rates over 1 - Q: {', '.join(f'{x:.4f}' for x in l)}")
            if (n, j) in known: r, v = known[n, j]; v = sorted(v); bad += say(abs(r * r / n - Q) < 1e-7 and len(v) == len(l) and max(abs(a - b) for a, b in zip(v, l)) < 1e-5, f"  stored in no_echo_pairs.csv: the same {len(v)} rates to 1e-5")
            if n == 2 and j == 1: bad += say(abs(Q - 0.577) < 1e-3 and len(l) == 1, f"  D = 4: Q {Q:.4f} and one growing mode, published 0.577 and one")
            if n == 1.02:
                want = list(range(2, j + 1)) + [2 * j + 1]; bad += say(abs(N - j - 1) < 0.02 and len(l) == len(want) and max(abs(a - b) for a, b in zip(l, want)) < 0.05, f"  forecast for D near 3: N = {j + 1} within 0.02, rates {want} within 0.05")
    got = {(r[0], r[1], r[5]): float(r[6]) for r in rows}
    if {"1.05", "1.02"} <= {r[0] for r in rows}:
        off = max((abs(got["1.02", j, i + 1] - (got["1.05", j, i + 1] - got["1.02", j, i + 1]) * 2 / 3 - w) for j in (1, 2, 3) for i, w in enumerate(list(range(2, j + 1)) + [2 * j + 1]) if ("1.05", j, i + 1) in got and ("1.02", j, i + 1) in got), default=9)
        bad += say(off < 0.02, f"n 1.05 and 1.02 taken on along a line to n = 1 (added after the run): all six rates within {off:.4f} of the published whole numbers (bar 0.02)")
    if "csv" in KW: c.write(KW["csv"], ["n", "number", "N", "Q", "shift", "index", "rate_over_1_minus_Q"], rows)
    print("PASS" if not bad else f"{bad} FAILED"); return bool(bad)


if __name__ == "__main__": sys.exit(main())
