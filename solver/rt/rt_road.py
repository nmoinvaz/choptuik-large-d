"""The constants of Reiterer and Trubowitz's existence proof (arXiv:1203.3766, its section on parameter values) that depend
on the solution, for any stored solution at D = 4, in float64: numerical evidence, not a proof.

    python3 rt_road.py STATE.rts [STATE.rts ...] [--csv OUT.csv] [--N 80] [--scan] [--mutate=weight|parity]

`data/exist2_series_road.csv` is the --scan of solutions 1 and 2.

Norm: sum of |Re| + |Im| of the coefficients of e^(i m t / 2) T_n(xi), n in Z, with the weights (65/64)^m (5/4)^n, and the sum
over the four fields omega_1, omega_2^-, omega_3^-, omega_4^-.
  norm   of the fields (theirs for solution 1: 3693/256 = 14.43)
  L1     their bound of the quadratic term with one factor fixed, the largest of six columns (theirs: 10.5)
  K2     18 / mu, their bound of the inverse of the principal part (theirs: 107)
  K3     80 mu / 9 + 2 L1, and the size of the box that bounds the columns outside it. Their estimate there is K3 M3 with M3 = 18
         max(2 / m_q, 1 / (mu n_q)) = 0.027 at (1350, 4050). The box of the same bound is scaled by K3 in both directions,
         and the matrix by K3^2: m = 250 K3 / 22.5, n = 750 K3 / 22.5 times the ratio of the two mu.
--scan repeats it for other weights of n and prints the box of the best one (the same estimate with 18 and 80/9 as functions of
the weight), since a smaller ellipse makes L1 smaller and the inverse of the principal part larger.
The state of solution 1 must give their norm within 1 % and an L1 of at most 10.5 and at least 9.5, else the program exits 1.
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_rts import Start

MU1 = 722873400 * 2.0 ** -32


def coefficients(st, N, mutate=None):
    """a[i][m, n]: coefficients of the four fields, m the Fourier index in half units (row), n >= 0."""
    th = np.pi * np.arange(N + 1) / N
    xi = np.cos(th)
    Y = {round(x, 15): st.y(x) for x in np.unique(np.round(np.abs(xi), 15))}
    F = np.zeros((4, st.M, N + 1))
    for j, x in enumerate(xi):
        y = Y[round(abs(x), 15)]
        F[0, :, j] = y[0] * (1 if x >= 0 else -1)
        for i, (p, m) in enumerate(((1, 2), (3, 4), (5, 6))):
            F[i + 1, :, j] = y[m] if x >= 0 else (1 if mutate == "parity" else -1) * y[p]
    c = (2.0 / N) * np.cos(np.outer(np.arange(N + 1), th))
    c[:, 0] *= 0.5
    c[:, -1] *= 0.5
    c[0] *= 0.5
    c[-1] *= 0.5
    out, t0 = [], 0.0
    for i in (3, 0, 1, 2):
        g = F[i] * (st.ph[:, None] if i == 3 else 1)
        G = np.fft.fft(g, axis=0) / st.M @ c.T
        k = np.fft.fftfreq(st.M, 1.0 / st.M) + (0.5 if i == 3 else 0.0)
        if i == 3:                                  # their origin of t: the coefficient (1, 0) of omega_4 is imaginary
            t0 = (np.pi / 2 - np.angle(G[0, 0])) / 0.5
        out.append((np.abs(k) * 2, G * np.exp(1j * k * t0)[:, None]))
    return out[1:] + out[:1]


def norm(k, G, w1, w2):
    G = np.where(np.abs(G) < 1e-11, 0, G)
    return float(((np.abs(G.real) + np.abs(G.imag)) * w1 ** k[:, None] * w2 ** np.arange(G.shape[1])).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state", nargs="+")
    ap.add_argument("--N", type=int, default=80)
    ap.add_argument("--csv")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    w1, w2 = 65 / 64, 5 / 4
    if a.mutate == "weight":
        w2 = 1.3
    rows, bad = [], []

    def constants(v, mu, w2):
        nr = lambda f: norm(v[3][0] if f[1] else v[0][0], f[0], w1, w2)
        P = lambda G: G * (-1.0) ** np.arange(G.shape[1])
        v1, v2, v3, v4 = (g for _, g in v)
        e = lambda G: (G, False)
        o = lambda G: (G, True)
        cols = [(e(P(v2) + v2 - P(v3) - v3), e(v1 - v2 + P(v2)), e(-v1 + v2 - P(v2)), 0.25),
                (e(v1 + P(v3) - v3), e(2 * v2 + 2 * P(v2)), e(-v2 - P(v2)), o(P(v4) + v4), 0.5),
                (e(-v1 + P(v2) - v2), e(v1), o(P(v4) - v4), 0.5), (e(v1), 0.5), (e(v2 + P(v2)), 0.5),
                (o(v4 - P(v4)), o(P(v4) + v4), e(P(v2) + v2), 0.5), (o(v4 + P(v4)), o(P(v4) - v4), e(P(v2) - v2), 0.5)]
        L1 = max(c[-1] * sum(nr(f) for f in c[:-1]) for c in cols)
        K1, inv = 4 / w2 / (1 - w2 ** -2), 2 * (1 + 1 / w2) / (1 - 1 / w2)
        K3 = mu * K1 + 2 * L1
        r = inv * K3 / (18 * 22.5)
        return sum(norm(k, G, w1, w2) for k, G in v), L1, inv / mu, K3, 250 * r, 750 * r * MU1 / mu

    for path in a.state:
        st = Start(path)
        v = coefficients(st, a.N, a.mutate)
        for w in ([w2] if not a.scan else [w2, 1.04, 1.06, 1.08, 1.1, 1.12, 1.15, 1.2]):
            nf, L1, K2, K3, m, n = constants(v, st.mu, w)
            size = 654375 * (m / 250) * (n / 750)
            print(f"{os.path.basename(path)}: weight {w}  mu {st.mu:.10f}  norm {nf:.3f}  L1 {L1:.3f}  K2 {K2:.1f}  K3 {K3:.2f}  box "
                  f"{m:.0f} x {n:.0f}  unknowns {size:.3g}")
            rows.append([os.path.basename(path), repr(st.mu), w, f"{nf:.4f}", f"{L1:.4f}", f"{K2:.2f}", f"{K3:.3f}", f"{m:.0f}",
                         f"{n:.0f}", f"{size:.4g}"])
            if abs(st.mu - MU1) < 1e-8 and w == w2:
                if abs(nf / (3693 / 256) - 1) > 0.01 or not 9.5 <= L1 <= 10.5:
                    bad.append(f"solution 1: norm {nf:.3f} against 14.43, L1 {L1:.3f} against 10.5")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow("state,mu,weight_n,norm,L1,K2,K3,box_m,box_n,unknowns".split(","))
            w.writerows(rows)
    if bad:
        print("FAIL:", "; ".join(bad))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
