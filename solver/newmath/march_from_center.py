#!/usr/bin/env python3
"""march_from_center.py: the equations solved outward from the center values of solution_harmonics.csv, compared with its cone values (notes/ANC_README.md, #1326).

    march_from_center.py [K ...] [--points=M] [--mutate=center|sign|cone|radius|equation] [--period-off=X] [--data=FILE]   solutions 1 to 6; exits 1 on a miss

Python and numpy alone: about a minute for all six. It runs from solver/newmath or beside the data file in paper/family/anc.
    --mutate=center  the center function 0.01 % too large; sign: one sine coefficient of it turned; cone, radius: that function 0.01 % too large; equation:
    the factor 2 of the equation along the cone left out
    --period-off=X   the period moved by the relative amount X; 1e-3 exits 1 for all six, 1e-5 for 5 and 6 only, 1e-6 for none

Inside the cone the surfaces r = X(l, s) T with dX/ds = X - l gbar/2 are timelike for l < 1, and l = 1 is the cone. With h = d(r phi)/dr, w = h - phi,
a = r phi / T, e = ln g, b = r gbar / T (phi, g, gbar as in the paper; the field equations in these coordinates are Christodoulou's [1]):
    dh/dr = 2 (dh/ds - (g - gbar) w/(2 X T)) / ((1 - l) gbar T),   da/dr = h,   de/dr = 2 w^2/r,   db/dr = g
On the cone h also follows from the cone values alone, by the wave equation along it:
    dh/ds = (g - gbar)(h - cone)/(2 radius),   gbar = 2 (radius - d radius/ds),   g = gbar/(1 - mu),   d mu/d ln r = 2 p^2 (1 - mu) - mu,   p = d cone/d ln r
The march runs in l from the center to 0.998 and 0.999, carries X and phi to l = 1 by their slopes, and takes the two together (the miss is quadratic in
1 - l). s runs over half a period, Fourier in theta = 2 pi s / period, with a smooth low-pass on h after each step.
[1] D. Christodoulou, The problem of a self-gravitating scalar field, Commun. Math. Phys. 105, 337 (1986)."""
import csv
import math
import os
import sys
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(_v, "1")
import numpy as np

HERE = Path(__file__).resolve().parent
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]; MUT = KW.get("mutate", "")
POINTS = {1: 128, 2: 128, 3: 128, 4: 128, 5: 192, 6: 192}   # points in half a period
LIMIT = {"radius": 5e-5, "field": 3e-5, "derivative": 3e-3}                     # largest miss that passes


def read(k):
    """the period of solution k and its three functions as (n, cos, sin) arrays"""
    P, F = 0.0, {}
    beside = HERE / "solution_harmonics.csv"
    data = KW.get("data", beside if beside.parent.name == "anc" else HERE.parent.parent / "paper/family/anc/solution_harmonics.csv")
    for q in csv.DictReader(line for line in open(data, newline="") if not line.startswith("#")):
        if int(q["solution"]) == k: P = float(q["period"]) * (1 + float(KW.get("period-off", 0))); F.setdefault(q["function"], []).append((int(q["n"]), float(q["cos_part"]), float(q["sin_part"])))
    F = {name: np.array(rows).T for name, rows in F.items()}
    if MUT in ("center", "cone", "radius"): F[MUT][1:] *= 1.0001
    if MUT == "sign": F["center"][2, 1] *= -1
    return P, F


def value(F, th):
    n, a, b = F; x = np.outer(th, n)
    return np.cos(x) @ a + np.sin(x) @ b


def operators(M, odd):
    """d/dtheta and a low-pass on M points of [0, pi), for functions that change sign after pi (odd) or repeat"""
    n = 2 * np.fft.fftfreq(M, 1 / M) + odd; e = np.exp(1j * odd * np.pi * np.arange(M) / M)
    back = lambda gain: (e[:, None] * np.fft.ifft(gain[:, None] * np.fft.fft(np.diag(e.conj()), axis=0), axis=0)).real
    return back(1j * np.where(abs(n) < M, n, 0)), back(np.exp(-36 * (np.abs(n) / M)**16))


def march(P, F, M, marks=(0.998, 0.999), keep=False, l0=1e-5):
    """from the center values alone: theta, the surfaces (l, X, dX/dl, h, dh/dx) of every step if keep, and at each mark (X, phi) carried to l = 1"""
    om = 2 * np.pi / P; th = np.pi * np.arange(M) / M; (Do, low), (De, _) = operators(M, 1), operators(M, 0)

    def rhs(l, X, h, a, e, b):
        g, gb, w = np.exp(e), b / X, h - a / X
        Xl = np.linalg.solve(om * De - np.diag(1 - l * (g - gb) / (2 * X)), -gb / 2)
        hx = 2 * (om * (Do @ h) - (g - gb) * w / (2 * X)) / ((1 - l) * gb)
        return np.array([Xl, hx * Xl, h * Xl, 2 * w * w / X * Xl, g * Xl])
    h0 = value(F["center"], th); h1 = 2 * om * (Do @ h0); X = np.full(M, l0 / 2); l = l0
    v = np.array([X, h0 + h1 * X, h0 * X + h1 * X**2 / 2, h1**2 * X**2 / 4, X + h1**2 * X**3 / 12])
    steps, ends = [(0.0, 0 * X, None, h0, h1)], []
    for mark in marks:
        while l < mark - 1e-12:
            k1 = rhs(l, *v)
            if keep: steps.append((l, v[0], k1[0], v[1], k1[1] / k1[0]))
            speed = np.abs(2 * om * k1[0] / ((1 - l) * v[4] / v[0])).max() * M
            dl = min(1.5 / speed, 0.01, 0.5 * l, mark - l)
            k2 = rhs(l + dl / 2, *(v + dl / 2 * k1)); k3 = rhs(l + dl / 2, *(v + dl / 2 * k2)); k4 = rhs(l + dl, *(v + dl * k3))
            v = v + dl / 6 * (k1 + 2 * k2 + 2 * k3 + k4); v[1] = low @ v[1]; l += dl
            if not np.isfinite(v).all() or np.abs(v[1]).max() > 1e3: sys.exit("FAIL the march from the center values blows up")
        k1 = rhs(l, *v); Xl = k1[0]; X, h, phi = v[0], v[1], v[2] / v[0]
        if keep and mark == marks[-1]: steps.append((l, X, Xl, h, k1[1] / Xl))
        ends.append((X + (1 - l) * Xl, phi + (1 - l) * (h - phi) / X * Xl, h + (1 - l) * k1[1]))
    return th, steps, ends


def cone_derivative(P, F, th, slope=False):
    """h = d(r phi)/dr on the cone from the radius and the field there alone, by the equation along the cone (the docstring)"""
    om = 2 * np.pi / P; (Do, _), (De, _) = operators(len(th), 1), operators(len(th), 0)
    R, C = value(F["radius"], th), value(F["cone"], th); dC = om * (Do @ C)
    gb = 2 * (R - om * (De @ R)); dlnr = -gb / (2 * R); p = dC / dlnr
    mu = np.linalg.solve(om * De + np.diag((1 + 2 * p**2) * dlnr), 2 * p**2 * dlnr)     # mu = 2m/r
    g = gb / (1 - mu)
    rate = (g - gb) / ((1 if MUT == "equation" else 2) * R)                             # dh/ds = rate (h - cone)
    h = C + np.linalg.solve(om * Do - np.diag(rate), -dC)
    if not slope: return h
    w = h - C                                                                          # and dh/dr there, by its own equation
    return h, np.linalg.solve(om * Do - np.diag((g - gb) / R - 1), (2 * g * w**2 - 3 * (g - gb)) * w / (2 * R**2))


def check(k):
    P, F = read(k); M = int(KW.get("points", POINTS[k])); th, _, ends = march(P, F, M)
    X, phi, h = ((4 * b - a) / 3 for a, b in zip(*ends))
    R, C, H = value(F["radius"], th), value(F["cone"], th), cone_derivative(P, F, th)
    miss = {"radius": np.abs(X - R).max() / R.max(), "field": np.abs(phi - C).max() / np.abs(C).max(), "derivative": np.abs(h - H).max() / np.abs(H).max()}
    ok = all(miss[n] < LIMIT[n] for n in LIMIT)
    print(f"{'ok  ' if ok else 'FAIL'} solution {k}, {M} points: from the center values alone the cone radius is off by {miss['radius']:.1e}, the field on the cone by {miss['field']:.1e}, d(r phi)/dr there by {miss['derivative']:.1e} (relative)")
    return ok


if __name__ == "__main__":
    ok = [check(int(k)) for k in ARGS or "123456"]; sys.exit(not all(ok))
