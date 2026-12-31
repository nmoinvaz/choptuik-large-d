#!/usr/bin/env python3
"""A second program for the most a light ray turns inside the light cone of the echoing solution (LIGHT_TURNS_COLLAPSE.md section 3).

    python3 turns_collapse_check.py BGDIR ECHO_B.csv ... [--out=turns_collapse_check.csv] [--mutate=at]

ECHO_B.csv are the files that `turns_collapse.py echo` writes (raw folder I1335-raymax-dh370, r3/echo_B_*.csv): each has the aim and the
phase of its best ray.  This program follows that ray, x from 0.995 to exactly 1, and raises the turn over aim and phase from there.
It shares the stored fields with the first program and nothing else.  With s the radial cosine, c = sqrt(1 - s^2), tau = -ln(-t),
    x' = x + alpha s / a,   phi' = alpha c / x,   s' = c^2 [ alpha/(a x) - alpha_x/a - s (a_tau + x a_x)/a ].
The fields are summed as Chebyshev polynomials in x^2 times harmonics of tau, and the step is adaptive (DOP853).
Exit 1 when a turn differs by more than 0.5 % from the first program's.  --mutate=at leaves out the time derivative of a and must fail."""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
assert MUT in (None, "at"), MUT


def state(path):
    """the coefficients of a, alpha, their x-derivatives' and the frequency"""
    z = np.load(path)
    F, om, m, N = z["F"], float(z["om"]), z["F"].shape[1], z["F"].shape[2]
    Vi = np.linalg.inv(C.chebvander(np.cos(np.pi * np.arange(m) / (m - 1)), m - 1))

    def coef(G):
        c = Vi @ (np.fft.rfft(G, axis=1) / N)
        c[:, 1:] *= 2
        c[:, -1] /= 2
        big = np.abs(c) > 1e-11
        return c * big, np.max(np.nonzero(big.any(1))) + 1, np.max(np.nonzero(big.any(0))) + 1

    (A, k1, j1), (L, k2, j2) = coef(F[2]), coef(F[2] * F[3])
    K, J = max(k1, k2), max(j1, j2)
    A, L = A[:K, :J], L[:K, :J]
    d = lambda c: np.vstack([C.chebder(c, axis=0), np.zeros((1, J))])
    return dict(A=A, L=L, dA=d(A), dL=d(L), om=om, T=np.pi / om, K=K, ks=1j * om * np.arange(J))


def rhs(b, t, y):
    x, _, s = y
    x = min(x, 1.0)
    B, E = C.chebvander(np.array([1 - 2 * x * x]), b["K"] - 1)[0], np.exp(b["ks"] * t)
    ev = lambda c, e: float((B @ c @ e).real)
    a, al, ax, alx = ev(b["A"], E), ev(b["L"], E), -4 * x * ev(b["dA"], E), -4 * x * ev(b["dL"], E)
    at = 0.0 if MUT == "at" else ev(b["A"], E * b["ks"]) + x * ax
    c2 = max(1 - s * s, 0.0)
    return [x + al * s / a, al * np.sqrt(c2) / x, c2 * (al / (a * x) - alx / a - s * at / a)]


def turn(b, v, rtol):
    """turn over pi and the half echoes inside, for ln(aim) and tau"""
    out = lambda t, y: y[0] - 1
    out.terminal, out.direction = True, 1
    r = solve_ivp(lambda t, y: rhs(b, t, y), (v[1], v[1] + 40 * b["T"]), [0.995, 0.0, -np.cos(np.exp(v[0]))], method="DOP853", rtol=rtol, atol=1e-11,
                  events=out)
    return r.y[1, -1] / np.pi, (r.t[-1] - v[1]) / b["T"]


def one(job):
    folder, row = job
    b = state(os.path.join(folder, row["state"] + ".npz"))
    v = [np.log(float(row["aim_rad"])), float(row["phase"]) * 2 * b["T"]]
    w = b["T"] / 400
    r = minimize(lambda q: -turn(b, q, 1e-7)[0], v, method="Nelder-Mead",
                 options=dict(initial_simplex=[v, [v[0] + 0.004, v[1]], [v[0], v[1] + w]], xatol=1e-6, fatol=1e-6, maxfev=60))
    best, life = turn(b, r.x, 1e-10)
    ref = float(row["level_7"])
    return [row["D"], row["state"], f"{ref:.4f}", f"{best:.4f}", f"{100 * (best / ref - 1):+.3f}", f"{np.exp(r.x[0]):.6f}", f"{life:.2f}"]


if __name__ == "__main__":
    if len(ARGS) < 2:
        sys.exit(__doc__)
    jobs = [(ARGS[0], r) for f in ARGS[1:] for r in csv.DictReader(open(f)) if r["kind"] == "bound"]
    with ProcessPoolExecutor(min(8, len(jobs))) as ex:
        rows = sorted(ex.map(one, jobs), key=lambda r: float(r[0]))
    bad = [r for r in rows if abs(float(r[4])) > 0.5]
    for r in rows:
        print(f"{'FAIL' if r in bad else 'ok  '} D {r[0]}: {r[3]} pi against {r[2]} pi ({r[4]} %), inside for {r[6]} half echoes")
    if "out" in KW and not MUT:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow("D,state,most_turning_over_pi_first,most_turning_over_pi,gap_percent,aim_rad,half_echoes_inside".split(","))
            w.writerows(rows)
    sys.exit(1 if bad else 0)
