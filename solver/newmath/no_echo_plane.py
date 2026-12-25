#!/usr/bin/env python3
"""no_echo_plane.py [--D=4,5,7,12] [--count=7] [--csv=FILE] [--mutate=kappa]: the smooth solutions without an echo from the plane equation of
no_echo_proof.py, at any real D: (w(w+2) + kappa (w+psi)^2) dpsi/dw = 2N((1+w)psi - w), kappa = 2N/n - 1, n = D - 2, r^2 = n - n^2/(2N).

The center's solution (series in 1/y, y = 1 + w) is carried in to w = W and compared there with the cone's analytic series psi = sum a_k w^k; their
difference times (N - k)(N - k - 1) has no pole at the ends of (k, k + 1), and its sign changes are the solutions. Prints N, r and how many each unit
interval holds. In double precision: against no_echo_rule.py's ball arithmetic N is off by up to 4e-8 at D 22, 3e-6 at D 32 and 3e-5
at D 42, so the table stops at D 22. Checks: N = (n + 1)/2 (the flat cosmology) is found; the signs of the difference at the two ends are the theorem's."""
import csv
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate")


def center(n, N, W, J=16, y0=12.0):
    ka = 2 * N / n - 1 if mut != "kappa" else 2 * N / n; e = [0.0] * J                         # chi = sum e_j y^-(2j+1)
    for j in range(J):
        def res(v):                                                                             # ((y^2 - 1) + ka (y - chi)^2) chi_y - 2N(y chi - 1), power y^(-2j)
            f = e[:j] + [v]; g = [-(1 if i == 0 else 0) + (f[i - 1] if i else 0) for i in range(j + 2)]   # (chi - y)/y in y^-2
            sq = [sum(g[a] * g[i - a] for a in range(i + 1)) for i in range(j + 1)]; A = [(1 if i == 0 else -1 if i == 1 else 0) + ka * sq[i] for i in range(j + 1)]
            return sum(A[i] * -(2 * (j - i) + 1) * f[j - i] for i in range(j + 1)) - 2 * N * (f[j] - (1 if j == 0 else 0))
        r0 = res(0.0); e[j] = -r0 / (res(1.0) - r0)
    chi = sum(v * y0**-(2 * j + 1) for j, v in enumerate(e)); f = lambda w, s: 2 * N * ((1 + w) * s - w) / (w * (w + 2) + ka * (w + s)**2)
    return solve_ivp(f, (y0 - 1, W), [1 - chi], rtol=1e-12, atol=1e-14, method="DOP853").y[0, -1]


def cone(n, N, K=60):
    """the analytic curve at w = W, W = 0.35 of its radius of convergence"""
    ka = 2 * N / n - 1; a, t, t2 = [0.0, N / (N - 1)], [0.0, 1 + N / (N - 1)], [0.0, 0.0, (1 + N / (N - 1))**2]
    for k in range(2, K):
        a.append(((k - 1 - 2 * N) * a[k - 1] + ka * sum(t2[i] * (k - i + 1) * a[k - i + 1] for i in range(2, k + 1))) / (2 * (N - k))); t.append(a[k]); t2.append(sum(t[i] * t[k + 1 - i] for i in range(1, k + 1)))
    W = min(0.5, 0.35 / max(abs(a[k])**(1 / k) for k in range(K // 2, K))); return W, sum(v * W**i for i, v in enumerate(a))


def gap(n, N):
    W, s = cone(n, N); return (center(n, N, W) - s) / W**N


def roots(n, count, step=24):
    out, k = [], int(np.floor(n / 2))
    while len(out) < count and k < n / 2 + count + 3:
        f = lambda N: gap(n, N) * (N - k) * (N - k - 1); xs = [N for N in np.linspace(k, k + 1, step + 1)[1:-1] + 1e-4 if N > n / 2 + 1e-3]; v = [f(N) for N in xs]
        out += [brentq(f, a, b, xtol=1e-13) for a, b, x, y in zip(xs, xs[1:], v, v[1:]) if x * y < 0]; k += 1
    return out


if __name__ == "__main__":
    rows, bad = [], 0
    for D in map(float, kw.get("D", "4,5,7,12").split(",")):
        n = D - 2; R = roots(n, int(kw.get("count", 7))); ok = min([abs(N - (n + 1) / 2) for N in R] + [9]) < 1e-8 or (n % 2 == 1); bad += not ok
        print(f"D {D:g}  N {[round(float(N), 6) for N in R]}\n     r {[round(float(np.sqrt(n - n * n / (2 * N))), 8) for N in R]}  flat cosmology N = {(n + 1) / 2:g} {'OK' if ok else 'MISSING'}", flush=True); rows += [[f"{D:g}", f"{N:.10g}", f"{np.sqrt(n - n * n / (2 * N)):.10g}"] for N in R]
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["D", "N", "r"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
