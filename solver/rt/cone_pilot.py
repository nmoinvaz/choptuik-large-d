"""Time of the hardest block of a proof on the light-ray road: the propagator of one substep of the linearized flow on
polynomials of degree n_c, with the entrywise bounds that a proof needs (Hernanz's section 5.5), for an orbit of
cone_orbit.py at D = 4. It measures the cost and the sizes of the bounds. It proves nothing: the inputs are float64 values.

On a window of length w = T / windows the operator B = DN is taken at `times` Chebyshev times and turned into a polynomial in
the time. On each of `substeps` substeps the fundamental matrix of v' = (L + B(t)) v is expanded to the order where the
terms fall below 1e-18 (V_(m+1) = h / (m+1) (L V_m + sum_j B_j V_(m-j))). Each product A V also costs |A| |V|, the bound of its
rounding error, and the substep's errors are carried by the exponential series of h (|L| + |B|).

    python3 cone_pilot.py ORBIT.npz --nc 550 [--windows 70] [--substeps 8] [--window 0] [--do 1] [--csv OUT.csv] [--label 2]

`data/exist2_pilot.csv` holds the rows of solution 1 at n_c 400 and solution 2 at n_c 500.

Checked: the product of a window's substeps against cone_linear.py's Runge-Kutta window (--do 8), exit 1 when they differ
by more than 1e-7; --mutate=order cuts the expansion at order 6 and must then exit 1. --save writes the ratio, column by
column, of the error bound to gamma |V| (gamma = 2^-53 times the size), which cone_linear.py --ratio takes.
"""
import argparse
import csv
import os
import resource
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_linear import Tangent, fail


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--nc", type=int, default=400)
    ap.add_argument("--windows", type=int, default=70)
    ap.add_argument("--substeps", type=int, default=8)
    ap.add_argument("--window", type=int, default=0)
    ap.add_argument("--times", type=int, default=12)
    ap.add_argument("--do", type=int, default=1)
    ap.add_argument("--label", default="")
    ap.add_argument("--csv")
    ap.add_argument("--save")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    cpu = time.process_time
    tg = Tangent(a.orbit, 0.22, a.nc)
    N, w = tg.b.N, tg.T / a.windows
    t0 = a.window * w
    c0 = cpu()
    x = np.cos(np.pi * (np.arange(a.times) + 0.5) / a.times)
    DN = [tg.DN(tg.data(t0 + w * (1 + v) / 2)) for v in x]
    V = np.linalg.inv(np.polynomial.chebyshev.chebvander(x, a.times - 1))
    C = np.array([np.polynomial.chebyshev.cheb2poly(row) for row in np.eye(a.times)[:, :]], dtype=object)
    P = np.zeros((a.times, a.times))
    for i, row in enumerate(C):
        P[i, :len(row)] = np.array(row, float)
    co = P.T @ V                                                            # monomials in the window's variable on [-1, 1]
    B = [sum(co[j, i] * DN[i] for i in range(a.times)) for j in range(a.times)]
    del DN
    L = np.zeros((2 * N, 2 * N))
    L[:N, :N] = L[N:, N:] = tg.b.L
    c1 = cpu()
    nb = [np.abs(b).sum(0).max() for b in B]
    print(f"n_c {a.nc}: matrices of size {2 * N}; B at {a.times} times and its polynomial: {c1 - c0:.1f} s of CPU; norms of its terms "
          + " ".join(f"{v:.0e}" for v in nb))
    h = w / a.substeps
    U, prods, errs = np.eye(2 * N), 0, []
    for sub in range(a.do):
        mid = -1 + (2 * sub + 0.0) / a.substeps                              # start of the substep in the window's variable
        sh = 2.0 / a.substeps                                               # its length there
        from math import comb
        Bs = []
        for j in range(a.times):
            M = sum(comb(i, j) * mid ** (i - j) * B[i] for i in range(j, a.times)) * sh ** j
            if j and np.abs(M).sum(0).max() * h < 1e-18:
                break
            Bs.append(M)
        Bs[0] = Bs[0] + L
        aB = [np.abs(M) for M in Bs]
        terms, S = [np.eye(2 * N)], np.eye(2 * N)
        err = np.zeros((2 * N, 2 * N))
        m = 0
        while True:
            T = Bs[0] @ terms[m]
            E = aB[0] @ np.abs(terms[m])
            prods += 2
            for j in range(1, min(m, len(Bs) - 1) + 1):
                T += Bs[j] @ terms[m - j]
                E += aB[j] @ np.abs(terms[m - j])
                prods += 2
            T *= h / (m + 1)
            err += E * (h / (m + 1) * 2 * N * 2.0 ** -53)
            S += T
            terms.append(T)
            m += 1
            if np.abs(T).sum(0).max() < 1e-18 or (a.mutate == "order" and m == 6):
                break
        G = h * sum(aB)
        X, Y, k = np.eye(2 * N) + 0, err, 1                                   # exp(G) err by its series
        while np.abs(Y).max() > 1e-6 * np.abs(err).max() and k < 60:
            Y = G @ Y / k
            X = X + 0
            err = err + Y
            k += 1
            prods += 1
        errs.append((err.sum(0) / np.abs(S).sum(0)).max())
        U = S @ U
        if sub == 0:
            rat = err.sum(0) / (np.abs(S).sum(0) * 2 * N * 2.0 ** -53)
            print("error bound over gamma |V|, columns q (W) of degree: " + "  ".join(
                f"{k}: {rat[k]:.1e} ({rat[N + k]:.1e})" for k in range(0, N, 50)))
            if a.save:
                np.savez(a.save, ratio=rat, nc=a.nc)
            c2 = cpu()
            one = c2 - c1
            order = m
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2 ** 30 if sys.platform == "darwin" else 2 ** 20)
    per = prods / a.do
    total = (one + (c1 - c0) / a.substeps) * a.substeps * a.windows / 3600
    print(f"one substep: order {order}, {per:.0f} matrix products, {one:.1f} s of CPU ({2 * (2 * N) ** 3 * per / one / 1e9:.0f} Gflop/s), "
          f"relative error bound of its columns {max(errs):.1e}; peak memory {rss:.2f} GB")
    print(f"all {a.windows} windows of {a.substeps} substeps: {total:.1f} CPU hours")
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="") as f:
            wr = csv.writer(f, lineterminator="\n")
            if new:
                wr.writerow("solution,n_c,windows,substeps,order,products,cpu_s_substep,cpu_s_B,GB,cpu_h_all,rel_error,machine".split(","))
            wr.writerow([a.label, a.nc, a.windows, a.substeps, order, f"{per:.0f}", f"{one:.2f}", f"{c1 - c0:.2f}", f"{rss:.2f}",
                         f"{total:.2f}", f"{max(errs):.2e}", os.uname().machine])
    if a.do == a.substeps:
        R = tg.window(t0, t0 + w, 8)
        e = np.abs(U - R)[:, :N // 2].sum(0).max() / np.abs(R).sum(0).max()
        print(f"against the Runge-Kutta window, columns of degree < {N // 2}: {e:.1e}")
        if not e < 1e-7:
            fail("the two windows differ")
    print("PASS")


if __name__ == "__main__":
    main()
