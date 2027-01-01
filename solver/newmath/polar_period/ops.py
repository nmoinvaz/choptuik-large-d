#!/usr/bin/env python3
"""The matrices of polar.cpp, in 60 digits, written as double-double.

The fields are polynomials of degree M in y = z^2 on [0, Z^2], held at the Chebyshev-Lobatto points, which include the
center y = 0 and y = Z^2. With Z = 1 the domain ends on the light cone, where nothing enters, so no boundary condition
is set anywhere and only functions smooth at the cone exist.

    D   d/dy
    I   int_0^y p dy
    K   (1/z) int_0^z p(x^2) dx = int_0^1 p(y t^2) dt
    e1  the value at y = 1
    and the Radau IIA tableau with the eigenvectors of its inverse.

--enrich P replaces the highest polynomial by (1 - y)^P, which is not smooth on the cone (a control: Z = 1 only).

    python3 ops.py --M 96 --stages 5 [--Z 1] [--enrich 1.5] OUT
"""
import argparse

import numpy as np
from gmpy2 import mpfr, get_context, const_pi, sin, cos, sqrt

get_context().precision = 220
ONE, TWO = mpfr(1), mpfr(2)


def dd(x):
    hi = float(x)
    return "%.17g %.17g" % (hi, float(x - mpfr(hi)))


def gauss01(n):
    """Gauss-Legendre points and weights on [0, 1]"""
    x, w = [], []
    pi = const_pi()
    for k in range(1, n + 1):
        r = cos(pi * (4 * k - 1) / (4 * n + 2))
        for _ in range(100):
            p0, p1 = ONE, r
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * r * p1 - (j - 1) * p0) / j
            dp = n * (r * p1 - p0) / (r * r - 1)
            step = p1 / dp
            r -= step
            if abs(step) < mpfr("1e-55"):
                break
        x.append((1 - r) / 2)
        w.append(1 / ((1 - r * r) * dp * dp))
    return x, w


def lobatto(M, top):
    pi = const_pi()
    return [top * sin(pi * j / (2 * M)) ** 2 for j in range(M + 1)]


def bary_weights(M):
    return [(-1) ** j * (mpfr("0.5") if j in (0, M) else ONE) for j in range(M + 1)]


def lagrange(y, w, s):
    """values of all Lagrange polynomials at s"""
    for k, yk in enumerate(y):
        if abs(s - yk) < mpfr("1e-50"):
            return [ONE if i == k else mpfr(0) for i in range(len(y))]
    c = [wk / (s - yk) for wk, yk in zip(w, y)]
    t = sum(c)
    return [ci / t for ci in c]


def matrices(M, Z):
    top = Z * Z
    y = lobatto(M, top)
    w = bary_weights(M)
    N = M + 1
    D = [[mpfr(0)] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            if i != j:
                D[i][j] = w[j] / w[i] / (y[i] - y[j])
        D[i][i] = -sum(D[i][j] for j in range(N) if j != i)
    tq, wq = gauss01(M // 2 + 2)
    sq, vq = gauss01(M + 2)
    Im, K = [], []
    for j in range(N):
        row = [mpfr(0)] * N
        for t, om in zip(tq, wq):
            for k, l in enumerate(lagrange(y, w, y[j] * t)):
                row[k] += om * l
        Im.append([y[j] * v for v in row])
        row = [mpfr(0)] * N
        for t, om in zip(sq, vq):
            for k, l in enumerate(lagrange(y, w, y[j] * t * t)):
                row[k] += om * l
        K.append(row)
    e1 = lagrange(y, w, ONE)
    return y, D, Im, K, e1


def solve(A, B):
    """X with X A = B, all mpfr (Gauss with partial pivoting on the transposes)"""
    n = len(A)
    M = [[A[j][i] for j in range(n)] + [B[r][i] for r in range(len(B))] for i in range(n)]
    m = len(B)
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                for k in range(c, n + m):
                    M[r][k] -= f * M[c][k]
    X = [[mpfr(0)] * n for _ in range(m)]
    for r in range(m):
        for i in range(n - 1, -1, -1):
            s = M[i][n + r] - sum(M[i][k] * X[r][k] for k in range(i + 1, n))
            X[r][i] = s / M[i][i]
    return X


def enriched(M, p):
    """the same operators on the span of T_0 ... T_{M-1} in 2y - 1 and (1 - y)^p"""
    y = lobatto(M, ONE)
    N = M + 1
    p = mpfr(str(p))
    V, VD, VI, VK, V1 = [], [], [], [], []
    sq, vq = gauss01(M + 2)
    tq, wq = gauss01(M // 2 + 2)

    def cheb(s):
        x = 2 * s - 1
        T, dT = [ONE, x], [mpfr(0), TWO]
        for k in range(2, M):
            T.append(2 * x * T[-1] - T[-2])
            dT.append(4 * T[-2] + 2 * x * dT[-1] - dT[-2])
        return T[:M], dT[:M]

    def extra(s):
        return (1 - s) ** p if s < 1 else mpfr(0)

    # int_0^1 (1 - y t^2)^p dt = sum_k (-p)_k (1/2)_k / (3/2)_k y^k / k!, at y = 1 by Gauss's formula
    from gmpy2 import gamma

    def kextra(s):
        if s == 1:
            return gamma(mpfr("1.5")) * gamma(1 + p) / gamma(mpfr("1.5") + p)
        if s > mpfr("0.9"):
            # integrate in t with points crowded at t = 1
            tot = mpfr(0)
            for a, om in zip(sq, vq):
                t = 1 - (1 - a) ** 4
                tot += om * 4 * (1 - a) ** 3 * (1 - s * t * t) ** p
            return tot
        term, tot, k = ONE, ONE, 0
        while abs(term) > mpfr("1e-45"):
            term *= (-p + k) * (mpfr("0.5") + k) / (mpfr("1.5") + k) * s / (k + 1)
            tot += term
            k += 1
        return tot

    for yj in y:
        T, dT = cheb(yj)
        V.append(T + [extra(yj)])
        VD.append(dT + [-p * (1 - yj) ** (p - 1) if yj < 1 else mpfr(0)])
        row = [mpfr(0)] * M
        for t, om in zip(tq, wq):
            for k, v in enumerate(cheb(yj * t)[0]):
                row[k] += om * v
        VI.append([yj * v for v in row] + [(1 - (1 - yj) ** (p + 1)) / (p + 1)])
        row = [mpfr(0)] * M
        for t, om in zip(sq, vq):
            for k, v in enumerate(cheb(yj * t * t)[0]):
                row[k] += om * v
        VK.append(row + [kextra(yj)])
    e1 = [ONE if j == N - 1 else mpfr(0) for j in range(N)]
    return y, solve(V, VD), solve(V, VI), solve(V, VK), e1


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
    ap.add_argument("--Z", type=str, default="1")
    ap.add_argument("--enrich", type=str, default=None)
    a = ap.parse_args()
    Z = mpfr(a.Z)
    if a.enrich:
        assert Z == 1
        y, D, I, K, e1 = enriched(a.M, a.enrich)
    else:
        y, D, I, K, e1 = matrices(a.M, Z)
    c, A = radau(a.stages)
    Ad = np.array([[float(v) for v in r] for r in A])
    lam, T = np.linalg.eig(np.linalg.inv(Ad))
    Ti = np.linalg.inv(T)
    with open(a.out, "w") as f:
        f.write("ops 1\n%d %d\n" % (a.M + 1, a.stages))
        for row in [y, *D, *I, *K, e1, *A]:
            f.write("\n".join(dd(v) for v in row) + "\n")
        for v in list(lam) + list(T.ravel()) + list(Ti.ravel()):
            f.write("%.17g %.17g\n" % (v.real, v.imag))


main()
