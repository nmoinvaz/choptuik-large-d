#!/usr/bin/env python3
"""arms_fit.py: the two numbers that the scaling law leaves open at D = infinity, drawn as the tip of two arms on a hinge (#1326).

limit_next.py reads a_k and beta off the solved solutions: Re L = a_k, Im L = 2 pi (k + beta(omega)).  In the plane where a_k is the distance from the center and
beta the angle in turns, solution k is the point z_k = a_k e^(2 pi i beta(omega_k)).  Two arms of fixed length that turn at steady rates in ln omega,

    z = A_1 e^(2 pi i r_1 s) + A_2 e^(2 pi i r_2 s),    s = ln(omega/omega_1),

are fitted to the points: six real numbers, the rates r and the complex A.  They are fitted, not derived, and the arms are not the near and the far term of the
misfit.  The fit keeps the lengths bounded: to the squared misses it adds RIDGE times the number of points times |A|^2.
Two parabolas in s, one for a_k and one for beta, have six numbers too.  Fitted to the same misses in the plane they do nearly as well, so the arms are a way to
draw the points and no evidence for a mechanism.

    arms_fit.py fit [--tries=60]                        writes data/arms_fit.csv, from random starts (fixed seed)
    arms_fit.py --check [--mutate=rate|length|points|line]   the fit from the stored rates comes back to them, no start of another seed does better, and the
                                                        stored numbers give the misses; two parabolas miss by at most a quarter more; exit 1 on a miss"""
import csv
import math
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"; OUT = HERE + "data/arms_fit.csv"; RIDGE = 1e-3
_argv, sys.argv = sys.argv, ["limit_next.py"]; sys.path.insert(0, HERE); import limit_next as LN; sys.argv = _argv  # noqa: E402


def points():
    """the solutions in order, ln(omega/omega_1) and z"""
    k = sorted(LN.LEFT); w = np.array([LN.STATES[n][0] for n in k]); v = np.array([LN.LEFT[n] for n in k])
    return np.array(k), np.log(w / w[0]), v.real * np.exp(1j * (v.imag - 2 * math.pi * np.array(k)))


def arms(rate, s, z):
    """the best complex lengths for given rates, and the misses"""
    M = np.exp(2j * math.pi * np.outer(s, rate)); A = np.linalg.solve(M.conj().T @ M + RIDGE * len(s) * np.eye(len(rate)), M.conj().T @ z)
    return A, M @ A - z


def fit(start, s, z):
    def rest(rate): A, e = arms(rate, s, z); return np.r_[e.real, e.imag, math.sqrt(RIDGE * len(s)) * abs(A)]
    return least_squares(rest, start, bounds=(-4, 4), xtol=1e-14, ftol=1e-14, gtol=1e-14)


def best(s, z, tries, seed):
    r = np.random.default_rng(seed); return min((fit(r.uniform(-1.5, 1.5, 2), s, z) for _ in range(tries)), key=lambda q: q.cost)


def stored(): return [(float(r["turns_per_ln_omega"]), float(r["length"]) * np.exp(2j * math.pi * float(r["turn_at_solution_1"]))) for r in csv.DictReader(open(OUT, newline=""))]


def tips(s, which=(0, 1)): return sum(A * np.exp(2j * math.pi * r * np.asarray(s)) for r, A in (stored()[i] for i in which))


def parabolas(s, z, degree=2):
    """the misses of two polynomials in s, for a_k and beta, fitted at once to the distances in the plane"""
    n = degree + 1; curve = lambda c: np.polyval(c[:n], s) * np.exp(2j * math.pi * np.polyval(c[n:], s)); start = np.r_[np.polyfit(s, abs(z), degree), np.polyfit(s, np.unwrap(np.angle(z)) / 2 / math.pi, degree)]
    return curve(least_squares(lambda c: np.r_[(curve(c) - z).real, (curve(c) - z).imag], start, x_scale="jac", xtol=1e-14, ftol=1e-14, gtol=1e-14).x) - z


if __name__ == "__main__":
    KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); k, s, z = points()
    if "fit" in sys.argv[1:]:
        q = best(s, z, int(KW.get("tries", 60)), 2); A, e = arms(q.x, s, z); rows = sorted(zip(q.x, A), key=lambda p: abs(p[1]))
        with open(OUT, "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(["arm", "turns_per_ln_omega", "length", "turn_at_solution_1"]); w.writerows([n, f"{r:.8f}", f"{abs(a):.8f}", f"{np.angle(a) / 2 / math.pi:.8f}"] for n, (r, a) in zip(("inner", "outer"), rows))
        print(open(OUT).read())
    elif "--check" in sys.argv[1:]:
        mut = KW.get("mutate", ""); S = stored(); bad = 0
        if mut == "rate": S[1] = (S[1][0] * 1.01, S[1][1])
        if mut == "length": S[0] = (S[0][0], S[0][1] * 1.02)
        if mut == "points": z = z * np.exp(0.02j * k)
        q = fit([r for r, _ in S], s, z); A, e = arms(q.x, s, z); other = best(s, z, 20, 7); m = abs(sum(a * np.exp(2j * math.pi * r * s) for r, a in S) - z); two = abs(parabolas(s, z, 1 if mut == "line" else 2)); rms = lambda v: math.sqrt(np.mean(v ** 2))
        for ok, t in ((max(abs(q.x - [r for r, _ in S])) < 1e-6 and max(abs(A - [a for _, a in S])) < 1e-5, f"the fit from the stored rates gives rates {np.round(q.x, 4)} and lengths {np.round(abs(A), 3)}"),
                      (other.cost > q.cost * (1 - 1e-7), f"20 starts of another seed: no smaller sum (best {other.cost / q.cost:.6f} of it)"), (abs(math.sqrt(np.mean(m ** 2)) - math.sqrt(np.mean(abs(e) ** 2))) < 1e-5, f"{len(k)} solutions: rms miss {math.sqrt(np.mean(m ** 2)):.3f}, largest {m.max():.3f} at solution {k[m.argmax()]}"),
                      (rms(m) < rms(two) < 1.25 * rms(m), f"two {'straight lines' if mut == 'line' else 'parabolas'} in ln omega for a_k and beta: rms miss {rms(two):.3f}, largest {two.max():.3f} at solution {k[two.argmax()]}")):
            print(("ok   " if ok else "FAIL ") + t); bad += not ok
        sys.exit(bool(bad))
    else: sys.exit(__doc__)
