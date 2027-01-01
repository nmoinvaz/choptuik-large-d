#!/usr/bin/env python3
"""The matrices of polar_period, in 66 digits, written as double-double.

The fields are polynomials of degree M in a variable q on [0, 1], held at the Chebyshev-Lobatto points, which include
both ends. y = z^2 is q itself, or with --map B the analytic map

    y = B q / (1 + B - q),    q = (1 + B) y / (B + y),

which packs points toward the center; its pole is outside [0, 1], so smooth in q is smooth in y. With --map -B it is
the entire map y = B ((1 + 1/B)^q - 1), which spaces the points evenly in log y from y = B up. q = 0 is the center
and q = 1 the light cone, where nothing enters: no boundary condition is set anywhere and only functions smooth at the
cone exist. Everything follows from the derivative matrix:

    D   d/dy
    I   F = int_0^y p dy,        collocated as  dF/dy = p,  F(0) = 0
    K   G = (1/z) int_0^z p dx,  collocated as  G + 2 y dG/dy = p
    e1  the value at y = 1
    and the Radau IIA tableau with the eigenvectors of its inverse.

Two controls let the fields be non-smooth on the cone. --enrich P replaces the highest polynomial by (1 - q)^P.
--beyond Y,M2 adds a second polynomial on 1 <= y <= Y that shares only the value at the cone with the first.

    python3 ops.py --M 96 --stages 5 [--map=-1e-5] [--enrich 1.5] OUT
"""
import argparse

import numpy as np
from gmpy2 import mpfr, get_context, const_pi, sin, cos, exp, log

get_context().precision = 220
ONE, TWO = mpfr(1), mpfr(2)


def dd(x):
    hi = float(x)
    return "%.17g %.17g" % (hi, float(x - mpfr(hi)))


def solve_left(A, B):
    """X with A X = B (Gauss with partial pivoting); B is a list of rows"""
    n, m = len(A), len(B[0])
    T = [list(A[i]) + list(B[i]) for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(T[r][c]))
        T[c], T[p] = T[p], T[c]
        for r in range(c + 1, n):
            f = T[r][c] / T[c][c]
            if f:
                row, top = T[r], T[c]
                for k in range(c, n + m):
                    row[k] -= f * top[k]
    X = [None] * n
    for i in range(n - 1, -1, -1):
        X[i] = [(T[i][n + r] - sum(T[i][k] * X[k][r] for k in range(i + 1, n))) / T[i][i] for r in range(m)]
    return X


def solve(A, B):
    """X with X A = B"""
    return [list(r) for r in zip(*solve_left([list(r) for r in zip(*A)], [list(r) for r in zip(*B)]))]


def derivative(M, enrich):
    """nodes q and d/dq"""
    pi = const_pi()
    q = [sin(pi * j / (2 * M)) ** 2 for j in range(M + 1)]
    N = M + 1
    if enrich is None:
        w = [(-1) ** j * (mpfr("0.5") if j in (0, M) else ONE) for j in range(N)]
        D = [[mpfr(0)] * N for _ in range(N)]
        for i in range(N):
            for j in range(N):
                if i != j:
                    D[i][j] = w[j] / w[i] / (q[i] - q[j])
            D[i][i] = -sum(D[i][j] for j in range(N) if j != i)
        return q, D
    p = mpfr(str(enrich))
    V, VD = [], []
    for s in q:
        x = 2 * s - 1
        T, dT = [ONE, x], [mpfr(0), TWO]
        for k in range(2, M):
            T.append(2 * x * T[-1] - T[-2])
            dT.append(4 * T[-2] + 2 * x * dT[-1] - dT[-2])
        V.append(T[:M] + [(1 - s) ** p if s < 1 else mpfr(0)])
        VD.append(dT[:M] + [-p * (1 - s) ** (p - 1) if s < 1 else mpfr(0)])
    return q, solve(V, VD)


def matrices(M, B, enrich, beyond=None):
    q, Dq = derivative(M, enrich)
    N = M + 1
    if B < 0:
        L = log(1 - 1 / B)
        y = [-B * (exp(L * s) - 1) for s in q]
        dq = [1 / (L * (v - B)) for v in y]  # dq/dy
    elif B:
        y = [B * s / (1 + B - s) for s in q]
        dq = [(1 + B - s) ** 2 / (B * (1 + B)) for s in q]  # dq/dy
    else:
        y, dq = q, [ONE] * N
    y[M] = ONE
    D = [[dq[i] * Dq[i][j] for j in range(N)] for i in range(N)]
    cone = M
    if beyond:
        # a second polynomial on 1 <= y <= Y that only shares the value at the cone: the derivative may jump there
        Y, M2 = mpfr(beyond[0]), int(beyond[1])
        q2, D2 = derivative(M2, None)
        N = M + M2 + 1
        inner = D
        D = [[mpfr(0)] * N for _ in range(N)]
        for i in range(M + 1):
            D[i][: M + 1] = inner[i]
        for i in range(M2 + 1):
            share = mpfr("0.5") if i == 0 else ONE
            if i == 0:
                D[cone] = [share * v for v in D[cone]]
            for j in range(M2 + 1):
                D[cone + i][cone + j] += share * D2[i][j] / (Y - 1)
        y = y + [1 + (Y - 1) * v for v in q2[1:]]
    unit = lambda i: [ONE if j == i else mpfr(0) for j in range(N)]
    A = [unit(0)] + D[1:]
    rhs = [[mpfr(0)] * N] + [unit(i) for i in range(1, N)]
    I = solve_left(A, rhs)
    A = [[2 * y[i] * D[i][j] + (1 if i == j else 0) for j in range(N)] for i in range(N)]
    K = solve_left(A, [unit(i) for i in range(N)])
    return y, D, I, K, unit(cone)


def radau(s):
    """Radau IIA: the right end is a node"""
    # nodes: roots of P_s - P_{s-1} on [-1, 1]
    def P(x):
        p0, p1 = ONE, x
        for j in range(2, s + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        return p1, p0

    roots = []
    grid = [cos(const_pi() * k / 400) for k in range(400, -1, -1)]
    f = [P(x)[0] - P(x)[1] for x in grid]
    for i in range(399):
        if f[i] == 0 or f[i] * f[i + 1] < 0:
            a, b, fa = grid[i], grid[i + 1], f[i]
            for _ in range(215):
                m = (a + b) / 2
                fm = P(m)[0] - P(m)[1]
                if fm * fa > 0:
                    a, fa = m, fm
                else:
                    b = m
            roots.append((a + 1) / 2)
    roots = [r for r in roots if r < 1 - mpfr("1e-20")] + [ONE]
    assert len(roots) == s, len(roots)
    c = roots
    # sum_j a_ij c_j^(k-1) = c_i^k / k
    V = [[cj ** k for k in range(s)] for cj in c]
    R = [[ci ** (k + 1) / (k + 1) for k in range(s)] for ci in c]
    return c, solve(V, R)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--M", type=int, required=True)
    ap.add_argument("--stages", type=int, default=5)
    ap.add_argument("--map", type=str, default="0", help="B of the map: positive rational, negative logarithmic, 0 none")
    ap.add_argument("--enrich", type=str, default=None)
    ap.add_argument("--beyond", type=str, default=None, help="Y,M2: a second piece on 1 <= y <= Y, continuous at the cone")
    a = ap.parse_args()
    y, D, I, K, e1 = matrices(a.M, mpfr(a.map), a.enrich, a.beyond and a.beyond.split(","))
    c, A = radau(a.stages)
    Ad = np.array([[float(v) for v in r] for r in A])
    lam, T = np.linalg.eig(np.linalg.inv(Ad))
    Ti = np.linalg.inv(T)
    with open(a.out, "w") as f:
        f.write("ops 2\n%d %d %.17g\n" % (len(y), a.stages, float(a.map)))
        for row in [y, *D, *I, *K, e1, *A]:
            f.write("\n".join(dd(v) for v in row) + "\n")
        for v in list(lam) + list(T.ravel()) + list(Ti.ravel()):
            f.write("%.17g %.17g\n" % (v.real, v.imag))


main()
