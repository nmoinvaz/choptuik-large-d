#!/usr/bin/env python3
"""Is the gain of the loop one? C of notes/REST_LENGTH.md at many D and solutions, without and with the core's wave passing the later reversals (#1326).

Run from the repository's root as `python3 solver/newmath/rest_gain.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  one  DIR K D PATH [--mutate=mass|quarter|period]   C of one state, both readings, one json line on stdout. PATH is relative to DIR
  all  DIR [--procs=3] [--only=K:D]                  `one` over every state of STATES that is on disk, rest_gain.csv
  check DIR [--mutate=mass|quarter|period|plant]     D 4 solution 4 against the values of rest_length.py, the planted case and the controls

A: the steady self-similar core of the center's rate, read along ln(r/T) = 0.6 and 1.0 (rest_length.py `table`, for any D from the center's path of the state).
S: the solved leftover field along curves of depth 0.3, 0.4, 0.5 (rest_length.py `solved`). DIR is the directory of the second raw repository."""
import csv
import json
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
CSV = os.path.join(HERE, "rest_gain.csv")
FIELDS = ["D", "solution", "reading", "factor", "size", "turns", "spread", "h", "state"]

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import rest_length as rl  # noqa: E402
sys.argv = argv
rw, pc = rl.rw, rl.pc

S4LOW, LOW4, QUIET, HID, W2 = ("I1326-s4low-win2/walk/", "I1326-low4-mm5/s4walk/", "I1326-quiet-mm5/", "I1335-hidring-macm3/states/rt/", "I1335-waves2-surface/s3states/")
STATES = [(4, 3.5, S4LOW + "M160/3.5.rts"), (4, 3.7, S4LOW + "M160/3.7.rts"), (4, 3.9, LOW4 + "fine128b/3.9.rts"), (4, 4.0, QUIET + "s4_D4_M192.rts"),
          (4, 4.1, LOW4 + "fine128b/4.1.rts"), (4, 4.3, LOW4 + "fine128b/4.3.rts"), (4, 4.5, LOW4 + "fine128b/4.5.rts"), (4, 4.7, LOW4 + "M128/4.7.rts"),
          (4, 5.0, LOW4 + "M128/5.rts"),
          (3, 3.5, HID + "s3_3.5.rts"), (3, 3.9, HID + "s3_3.9.rts"), (3, 4.0, QUIET + "s3_D4_M128.rts"), (3, 4.1, W2 + "s3_D4.1.rts"), (3, 4.5, W2 + "s3_D4.5.rts"),
          (3, 4.7, W2 + "s3_D4.7.rts"), (3, 5.0, W2 + "s3_D5.rts"),
          (2, 4.0, QUIET + "s2_D4_M96.rts"), (1, 4.0, QUIET + "s1_D4_M48.rts")]


def turns(v):
    return float(np.angle(v) / 2 / math.pi)


def pars(R):
    """mass (the control replaces m^2 by 2), and the index shift of phi (the control: a quarter of the turn of pi/w0)"""
    return (2.0 if MUT == "mass" else None), (0.25 if MUT == "quarter" else 0)


def path_of(R):
    """the center's rest as rest_length.center gives it: half period, size, field f, ln(time left) L, rate F"""
    f, L, F = R.path
    return dict(h=R.h * (1.05 if MUT == "period" else 1), A=float(f[-1]), f=f, L=L, F=F)


def steady(R, z):
    """left over right side for the steady core of the center's rate, at ln(r/T) = z, any D"""
    from scipy.interpolate import RectBivariateSpline
    n, s, h, D = R.n, R.s, path_of(R)["h"], R.D
    c = path_of(R)
    key = round(D, 6)
    if key not in TAILS:
        a, b = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231)
        TAILS[key] = RectBivariateSpline(a, b, np.array([rw.phi_tail(n, np.full(b.size, v), b) for v in a]))
    share, x = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1]), np.linspace(0.04, 0.7, 160)
    L, f, F = (np.interp(x, share, c[u]) for u in "LfF")
    rn = math.sqrt(n)
    X, T = rn * (L + z), rn * f + h * rn / 2 * s
    i = (X < 0) & (X * X > 1.02 * T * T + 1)
    y, y1 = TAILS[key].ev(np.clip(F[i], 1.1, 7.9), z), TAILS[key].ev(np.clip(F[i], 1.1, 7.9), z, dy=1)
    E = np.exp(rn * X[i] / 2)
    mass, q = pars(R)
    return rl.flux(D, h, X[i], T[i], y * E, (y1 / rn + y * rn / 2) * E, mass, q)[-1] / rl.target(D, h), c


TAILS = {}


def solved(R):
    mass, q = pars(R)
    h, out = R.h * (1.05 if MUT == "period" else 1), []
    fac = 1 / rl.target(R.D, h)
    for depth in (0.3, 0.4, 0.5):
        near, t, got = [min(R.nodes, key=lambda v, p=p: abs(v - depth - p)) for p in (-0.02, 0, 0.02)], np.linspace(-2 * np.pi, 4 * np.pi, 6001), []
        for x in near:
            X, T, y, g = R.line(x, t)
            a, b = R.dist(X, T)
            i = (a > 1) & (b > 1) & (X < 0) & (X * X > T * T) & (np.gradient(g) > 0)
            got.append((X[i], T[i], R.left(y[i], a[i], b[i]) * np.exp(math.sqrt(R.n) * X[i] / 2)))
        T = np.linspace(max(g[1].min() for g in got) + 0.05, min(g[1].max() for g in got) - 0.05, 500)
        X, P = (np.array([np.interp(T, g[1], g[i]) for g in got]) for i in (0, 2))
        out.append(rl.flux(R.D, h, X[1], T, P[1], (P[2] - P[0]) / (X[2] - X[0]), mass, q)[-1] * fac)
    return out


def one(directory, k, D, path):
    R = rw.Rest(directory, (k, D), path)
    rows = []
    A = [steady(R, z)[0] for z in (0.6, 1.0)]
    S = solved(R)
    for name, v in (("A", A), ("S", S)):
        m = complex(np.mean(v))
        rows.append(dict(D=D, solution=k, reading=name, factor=0, size=abs(m), turns=turns(m), spread=float(max(map(abs, v)) / min(map(abs, v)) - 1), h=R.h, state=path))
    return rows


def main():
    if ARGS[0] == "one":
        directory, k, D, path = ARGS[1], int(ARGS[2]), float(ARGS[3]), ARGS[4]
        for r in one(directory, k, D, path):
            print(json.dumps(r))
        return 0
    raise SystemExit("unknown command")


if __name__ == "__main__":
    sys.exit(main())
