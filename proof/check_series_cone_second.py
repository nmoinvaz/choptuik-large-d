#!/usr/bin/env python3
"""check_series_cone_second.py: the series at the light cone by a second route (proof/A_series_cone.md, sections 2 and 5.1).

The recursion of section 2.2 is not used. Truncated power series in u = 1 - x go into (E1) to (E4), and each next
coefficient is found from the residual itself, whose dependence on it is measured by inserting trial values. Checked for
m_0 = 0.25 + 0.08 cos(theta), omega = 1.5, at n = 2 and n = 3.5, in float64:
  - the operator on p_k acts on a constant as (k + 1)(1 - gamma) - n/2, for k <= 5;
  - the constraint (M) vanishes at every order up to 8, though only its order 0 is used;
  - at n = 2 the root test at order 10 equals the row of series_cone_test.csv.
Shared with check_series_cone.py: the equations, the test function, and nothing else.

    python3 proof/check_series_cone_second.py                      exit 0
    python3 proof/check_series_cone_second.py --mutate=order0      a_0 off its periodic solution by 1e-3: exit 1
    python3 proof/check_series_cone_second.py --mutate=e3          (n/2) replaced by (n/3) in (E3): exit 1
"""
import csv
import os
import sys

import numpy as np

MUT = next((v.split("=")[1] for v in sys.argv[1:] if v.startswith("--mutate=")), "")
W, N, K = 1.5, 63, 10
TH = 2 * np.pi * np.arange(N) / N
FREQ = np.fft.fftfreq(N, 1 / N)
ZERO, ONE = np.zeros(N), np.ones(N)


def sup(f):
    """the largest value on the 127 samples of theta that check_series_cone.py uses"""
    h = np.fft.fft(f) / N
    t = 2 * np.pi * np.arange(127) / 127
    return np.abs((np.exp(1j * np.outer(t, FREQ)) @ h).real).max()


def dtau(f):
    return W * np.fft.ifft(1j * FREQ * np.fft.fft(f)).real


def mul(A, B):
    return [sum(A[i] * B[j - i] for i in range(j + 1)) for j in range(len(A))]


def add(*terms):
    return [sum(c * F[j] for c, F in terms) for j in range(len(terms[0][1]))]


def times_x(A):
    return [A[0]] + [A[j] - A[j - 1] for j in range(1, len(A))]


def d_dx(A):
    return [-(j + 1) * A[j + 1] for j in range(len(A) - 1)] + [ZERO]


def residuals(p, m, a, c, n):
    """(E1), (E2), (E3), (E4) and 2x times the constraint, as series in u"""
    size = len(a)
    one, x = [ONE] + [ZERO] * (size - 1), [ONE, -ONE] + [ZERO] * (size - 2)
    a2, pp, mm, pm = mul(a, a), mul(p, p), mul(m, m), add((1, p), (1, m))
    G = [(n - 1) * z for z in mul(c, add((1, a2), (-1, one)))]
    px, mx, ax, cx = map(d_dx, (p, m, a, c))
    half = n / 3 if MUT == "e3" else n / 2
    e1 = add((1, times_x(cx)), (-1, G))
    e2 = add((2, times_x(ax)), (-1, mul(a, add((1, pp), (1, mm)))), (1 - n, a), (n - 1, mul(a, a2)))
    e3 = add((1, mul(mul(x, add((1, x), (-1, c))), px)), (1, times_x([dtau(z) for z in p])), (-1, mul(G, p)),
             (1, mul(c, p)), (-half, mul(c, pm)))
    e4 = add((1, mul(mul(x, add((1, x), (1, c))), mx)), (1, times_x([dtau(z) for z in m])), (1, mul(G, m)),
             (-1, mul(c, m)), (n / 2, mul(c, pm)))
    con = add((2, times_x([dtau(z) for z in a])), (2, times_x(times_x(ax))), (-1, mul(mul(a, c), add((1, pp), (-1, mm)))))
    return e1, e2, e3, e4, con


def series(n):
    """(p, m, a, c, gamma, defect of the operator on p_k by order)"""
    p, m, a, c = ([ZERO.copy() for _ in range(K + 2)] for _ in range(4))
    m[0], c[0] = 0.25 + 0.08 * np.cos(TH), ONE.copy()
    D = np.array([dtau(e) for e in np.eye(N)]).T
    a[0] = np.linalg.solve(D - np.diag(2 * m[0] ** 2 + n - 1), (1 - n) * ONE) ** -0.5
    if MUT == "order0":
        a[0] = a[0] * (1 + 1e-3 * np.cos(TH))
    gamma, defect = (n - 1) * (a[0] ** 2 - 1), []

    def residual(which, k):
        return residuals(*(F[:k + 2] for F in (p, m, a, c)), n)[which][k]

    def next_coefficient(F, which, k):
        F[k + 1] = ZERO
        r0 = residual(which, k)
        F[k + 1] = ONE
        F[k + 1] = -r0 / (residual(which, k) - r0)

    for k in range(K + 1):
        next_coefficient(c, 0, k)
        r0, L = residual(2, k), np.empty((N, N))
        for q in range(N):
            p[k] = np.eye(N)[q]
            L[:, q] = residual(2, k) - r0
        defect.append(np.abs(L @ ONE - ((k + 1) * (1 - gamma) - n / 2)).max())
        p[k] = np.linalg.solve(L, -r0)
        next_coefficient(a, 1, k)
        next_coefficient(m, 3, k)
    return p, m, a, c, gamma, defect


def main():
    ok = True
    table = os.path.join(os.path.dirname(os.path.abspath(__file__)), "series_cone_test.csv")
    for n in (2.0, 3.5):
        p, m, a, c, gamma, defect = series(n)
        size = [max(sup(F[k]) for F in (p, m, a, c)) for k in range(K + 1)]
        con = [np.abs(z).max() / ((k + 2) * max(size[:k + 1])) for k, z in enumerate(residuals(p, m, a, c, n)[4][:9])]
        root = size[10] ** -0.1
        checks = [("operator on p_k, k <= 5", max(defect[:6]), 1e-7), ("constraint, orders 0 to 8", max(con), 1e-7)]
        if n == 2.0:
            row = next(r for r in csv.DictReader(open(table)) if r["k"] == "10")
            want = float(row["radius_220"])
            checks.append((f"root test at order 10, {root:.6f} against {want:.6f}", abs(root - want), 1e-6))
        for name, value, bar in checks:
            good = bool(value <= bar)
            ok &= good
            print(f"n = {n:g}: {name}: {value:.1e} (bar {bar:.0e}) {'ok' if good else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
