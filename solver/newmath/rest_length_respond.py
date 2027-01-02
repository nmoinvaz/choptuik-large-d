#!/usr/bin/env python3
"""Responses of a solution's half period h and field A at the center to a push (r/R)^p, by a second program (#1326).

It repeats `respond` of rest_length.py (branch wip/i1326-rest-length) for the review in notes/REST_LENGTH_REVIEW.md.  The
equations are those of notes/CENTER_FLIP.md section 1.  The scheme is another one: Chebyshev
points in x = r/R itself on domains that widen from the center out, the averages over the ball by Gauss quadrature on
graded panels, fixed steps of the classical Runge-Kutta method for the field and for its tangent together.  Shared with the first program: the stored state and its
reader (center_flow.Solution), which give the first guess only.

    rest_length_respond.py DIR K D [--points=20] [--inner=0.015] [--ratio=2.2] [--pieces=24] [--steps=300]
"""

import os
import sys

ARGS = sys.argv[1:]
OPT = dict(a[2:].split("=", 1) for a in ARGS if a.startswith("--"))
V = [a for a in ARGS if not a.startswith("--")]
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, OPT.get("code", HERE))

import numpy as np  # noqa: E402
from scipy.special import roots_jacobi  # noqa: E402

SHARP = (4, 6, 8, 11, 15, 20, 27, 36, 48, 64, 85)


class Scheme:
    """domains between `edges` in x = r/R with m Chebyshev points each; a shared point takes its slope from the outer
    domain, since everything moves inward relative to the light cone"""

    def __init__(self, n, m, edges):
        self.n, self.m, self.edges = n, m, np.asarray(edges, float)
        t = -np.cos(np.pi * np.arange(m) / (m - 1))
        self.t, self.w = t, (-1.0) ** np.arange(m)
        self.w[[0, -1]] /= 2
        d = t[:, None] - t[None, :] + np.eye(m)
        D = (self.w[None, :] / self.w[:, None]) / d
        np.fill_diagonal(D, 0)
        np.fill_diagonal(D, -D.sum(1))
        B = D.copy()
        B[0], B[0, 0] = 0, 1
        I = np.linalg.inv(B)
        I[:, 0] = 0
        K = len(edges) - 1
        self.N = N = K * (m - 1) + 1
        self.x, self.D, self.integral = np.zeros(N), np.zeros((N, N)), np.zeros((N, N))
        for i in range(K):
            part, half = slice(i * (m - 1), i * (m - 1) + m), (edges[i + 1] - edges[i]) / 2
            self.x[part] = edges[i] + half * (t + 1)
            self.D[part] = 0
            self.D[part, part] = D / half
            self.integral[part.start + 1 : part.stop] = self.integral[part.start]
            self.integral[part.start + 1 : part.stop, part] += I[1:] * half
        # phi_x(x) = int_0^1 H'(x q) (n/2) q^(n/2) dq,  Gbar(x) = (n-1) int_0^1 G(x q) q^(n-2) dq
        self.P = self.average(n / 2, 16) @ self.D * (n / 2)
        self.M = self.average(n - 2, 16) * (n - 1)

    def at(self, x):
        """the matrix of the values at x"""
        x = np.asarray(x, float)
        i = np.clip(np.searchsorted(self.edges, x, side="right") - 1, 0, len(self.edges) - 2)
        lo, hi = self.edges[i], self.edges[i + 1]
        d = ((2 * x - lo - hi) / (hi - lo))[:, None] - self.t[None, :]
        hit = np.abs(d) < 1e-14
        d[hit] = 1
        L = self.w / d
        L /= L.sum(1)[:, None]
        rows = hit.any(1)
        L[rows] = hit[rows]
        out = np.zeros((len(x), self.N))
        for j, k in enumerate(i):
            out[j, k * (self.m - 1) : k * (self.m - 1) + self.m] = L[j]
        return out

    def average(self, power, m):
        """int_0^1 f(x q) q^power dq on panels that halve toward q = 0, since the core can be a hundredth of the ball"""
        edge = 2.0**-9
        q, w = roots_jacobi(m, 0, power)
        q, w = edge * (q + 1) / 2, w / 2 ** (power + 1) * edge ** (power + 1)
        g, u = np.polynomial.legendre.leggauss(m)
        for i in range(9):
            lo, hi = 2.0 ** (-i - 1), 2.0**-i
            x = (lo + hi) / 2 + (hi - lo) / 2 * g
            q, w = np.r_[q, x], np.r_[w, u * (hi - lo) / 2 * x**power]
        return sum(wi * self.at(self.x * qi) for qi, wi in zip(q, w))

    def rhs(self, H, Z=None):
        """dH/ds with the past light cone at x = 1 and s = -ln R, and the same for the tangent Z"""
        n, p, slope = self.n, self.P @ H, self.D @ H
        E = self.integral @ (2 * self.x * p * p)
        G = np.exp(E)
        B = self.M @ G
        g = (n - 1) * G - n / 2 * B
        f = 2 * p / (n * B[-1]) * g + (B / B[-1] - self.x) * slope
        if Z is None:
            return f
        dp, ds = self.P @ Z, self.D @ Z
        dG = G[:, None] * (self.integral @ (4 * (self.x * p)[:, None] * dp))
        dB = self.M @ dG
        last = dB[-1] / B[-1]
        dg = (n - 1) * dG - n / 2 * dB
        df = 2 / (n * B[-1]) * (dp * g[:, None] + p[:, None] * dg - (p * g)[:, None] * last)
        df += (dB / B[-1] - (B / B[-1])[:, None] * last) * slope[:, None] + (B / B[-1] - self.x)[:, None] * ds
        return f, df

    def evolve(self, H, s, steps):
        Z, e = np.eye(self.N), s / steps
        for _ in range(steps):
            a, A = self.rhs(H, Z)
            b, B = self.rhs(H + e / 2 * a, Z + e / 2 * A)
            c, C = self.rhs(H + e / 2 * b, Z + e / 2 * B)
            d, D = self.rhs(H + e * c, Z + e * C)
            H, Z = H + e / 6 * (a + 2 * b + 2 * c + d), Z + e / 6 * (A + 2 * B + 2 * C + D)
        return H, Z


def main():
    import center_flip as cf

    directory, k, D = V[0], int(V[1]), float(V[2])
    m, S, steps = int(OPT.get("points", 20)), int(OPT.get("pieces", 24)), int(OPT.get("steps", 300))
    inner, ratio = float(OPT.get("inner", 0.015)), float(OPT.get("ratio", 2.2))
    K = int(np.ceil(np.log(1 / inner) / np.log(ratio)))
    o = cf.solution(directory, (k, D), pieces=max(8, 6 * k - 6))
    q = Scheme(D - 2, m, np.r_[0, np.geomspace(inner, 1, K + 1)])
    N = q.N
    h, H = o.h, []
    for j in range(S):
        f, v = o.at(o.reversal + j * h / S)
        H.append(f.g.at(v, q.x) * o.sign)
    last = None
    for turn in range(5):
        T = N * S
        A, b = np.zeros((T + 1, T + 1)), np.zeros(T + 1)
        for j in range(S):
            to, sign = (slice((j + 1) * N, (j + 2) * N), 1) if j < S - 1 else (slice(0, N), -1)
            E, Z = q.evolve(H[j], h / S, steps)
            A[to, j * N : (j + 1) * N] += Z
            A[to, to] -= sign * np.eye(N)
            A[to, T] = q.rhs(E) / S
            b[to] = sign * H[(j + 1) % S] - E
        A[T, :N], b[T] = q.P[0], -q.P[0] @ H[0]
        R = np.zeros((T + 1, len(SHARP) + 1))
        R[:N, 1:] = q.x[:, None] ** np.array(SHARP)[None, :]
        R[:, 0] = b
        x = np.linalg.solve(A, R)
        sign, size, left = np.sign(H[0][0]), abs(H[0][0]) * np.sqrt(2), abs(b[:T]).max()
        print(f"solution {k} D {D:g} points {m} x {K + 1} pieces {S} steps {steps} iterate {turn}: h {h:.9f} A {size:.9f} misfit {left:.1e}"
              f" next step in h {x[T, 0]:+.1e}")  # fmt: skip
        for p, u, v in zip(SHARP, x[T, 1:], x[0, 1:] * sign * np.sqrt(2)):
            print(f"{p} {u:.6e} {v:.6e}")
        print("", flush=True)
        if abs(x[T, 0]) < 1e-8 or (last is not None and abs(x[T, 0]) > abs(last)):
            break
        H = [v + x[j * N : (j + 1) * N, 0] for j, v in enumerate(H)]
        h, last = h + x[T, 0], x[T, 0]


if __name__ == "__main__":
    main()
