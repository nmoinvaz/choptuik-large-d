#!/usr/bin/env python3
"""nk_box_xsum_check.py --xsum=small: nk_box.py's bound of the rounding of X'(e) = sum T_k(s) X_k in float64 (Xsum, Xround) against the exact rational sum.

X_k are random complex 40 x 40 matrices with column sums of the sizes the second solution's box has (|X'| 6.5e10, falling by about 80 a degree), at the 27 nodes, K = 9.
The bound must hold at every node; the exact sum takes the exact T_k, so the rounding of t_k is in the error. --mutate=tight divides it by 100 and must exit 1."""
import sys
from fractions import Fraction

import numpy as np

import nk_box
from nk_box import Xround, Xsum, ball, cheb, kw, node

assert kw.get("xsum") == "small" and nk_box.SMALL
K, N, n = 9, 27, 40
size = [6.5e10, 3.1e9, 3.9e7, 5e5, 6e3, 80.0, 1.0, 0.012, 1.5e-4]
r = np.random.default_rng(361)
X = np.stack([(r.standard_normal((n, n)) + 1j * r.standard_normal((n, n))) for _ in range(K)])
X = np.stack([x * (v / np.abs(x).sum(0).max()) for x, v in zip(X, size)])
nX = np.array([np.abs(x).sum(0).max() for x in X]) * (1 + 1e-9)
exactX = [[[(Fraction(float(x.real)), Fraction(float(x.imag))) for x in row] for row in Xk] for Xk in X]
bound = Xround(nX) * (0.01 if kw.get("mutate") == "tight" else 1.0)
worst = 0.0
for i in range(N):
    s = node(i, N)
    got = Xsum(X, [float(v.mid()) for v in cheb(ball(s), K)])
    T = cheb(s, K)
    err = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            re = sum(t * exactX[k][a][b][0] for k, t in enumerate(T))
            im = sum(t * exactX[k][a][b][1] for k, t in enumerate(T))
            err[a, b] = abs(complex(float(Fraction(float(got[a, b].real)) - re), float(Fraction(float(got[a, b].imag)) - im)))
    worst = max(worst, err.sum(0).max())
print(f"{'PASS' if worst <= bound else 'FAIL'}: the largest column sum of the error over {N} nodes is {worst:.2e}, the bound {bound:.2e}; the default allowance is {20 * K * 2.3e-16 * nX.sum():.2e}")
sys.exit(0 if worst <= bound else 1)
