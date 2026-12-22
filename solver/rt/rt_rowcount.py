"""Is a row missing from the RT collocation? Its unknowns and rows block by block, and the exact rank of its Jacobian
(issue #1023, notes/RT_FORMULATION.md 14.2).

    python3 solver/rt/rt_rowcount.py [--grids 8x11,16x21] [--horizon 0,3] [--mutate=norow|nophase]

The rank is computed in the field of p elements, p a prime with p = 1 mod lcm(2 N, 2 Nt, 4), where the Chebyshev points
cos(pi j / N) and the Fourier matrices of rt_mp.py exist exactly. The rows are rt_mp.RTmp.residual_m's own code,
evaluated on python-flint's nmod numbers, at a random state; the Jacobian's columns are exact central differences. A
determinant that is nonzero mod p is nonzero over the algebraic numbers, so full rank there proves full rank at almost
every state: no row is missing and none repeats another. A deficiency found mod p is a statement for this p and state
only, so it is repeated at a second prime.
--mutate=norow sets the row at xi = -1 (order 0 at the horizon) of omega_4 at one t to a copy of its neighbour's in t, and
--mutate=nophase the phase row to a copy of a field row. Each must read a deficiency of 1 (exit 1).
"""
import argparse
import math
import os
import sys

import numpy as np
from flint import nmod

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rt_mp

FIELDS = ("omega_1 (odd)", "omega_2", "omega_3", "omega_4")
ROWS = ("(1 + P) Omega_1^+ / xi, xi > 0", "Omega_2^+ / xi", "Omega_3^+ / xi", "Omega_4^+ / xi")


def is_prime(n):
    if n in (2, 3, 5, 7, 11, 13):
        return True
    if n % 2 == 0:
        return False
    d, r = n - 1, 0
    while d % 2 == 0:
        d, r = d // 2, r + 1
    for a in (2, 3, 5, 7, 11, 13):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def field(m, skip=0):
    """a prime p = 1 mod m below 2^31 and an element of order m"""
    p = (2 ** 31 - 1) // m * m + 1
    while True:
        p -= m
        if is_prime(p):
            if skip == 0:
                break
            skip -= 1
    q = [f for f in range(2, m + 1) if m % f == 0 and is_prime(f)]
    g = 2
    while any(pow(g, (p - 1) // f, p) == 1 for f in q):
        g += 1
    return p, pow(g, (p - 1) // m, p)


class RTp(rt_mp.RTmp):
    """rt_mp.RTmp with its matrices built in F_p; the residual is inherited."""

    def __init__(self, D, Nt, N, horizon=0, skip=0):
        super(rt_mp.RTmp, self).__init__(float(D), Nt, N, horizon=horizon)
        m = math.lcm(2 * N, 2 * Nt, 4)
        self.p, w = field(m, skip)
        F = lambda v: nmod(int(v), self.p)
        half = 1 / F(2)
        ex = lambda num, den: F(pow(w, (m // den * num) % m, self.p))        # e^(2 pi i num / den)
        iu = ex(1, 4)
        cos = lambda num, den: (ex(num, den) + ex(-num, den)) * half
        sin = lambda num, den: (ex(num, den) - ex(-num, den)) * half / iu
        self.F, self.Dm, self.cm, self.tm_m = F, F(D), F(1), F(1)
        x = [cos(j, 2 * N) for j in range(N + 1)]
        c = [F(2 if j in (0, N) else 1) * F((-1) ** j) for j in range(N + 1)]
        Dx = np.empty((N + 1, N + 1), dtype=object)
        for i in range(N + 1):
            for j in range(N + 1):
                if i != j:
                    Dx[i, j] = c[i] / c[j] / (x[i] - x[j])
            Dx[i, i] = -sum((Dx[i, j] for j in range(N + 1) if j != i), F(0))
        self.xm, self.DxT = np.array(x, dtype=object), Dx.T.copy()
        Dp, Da = np.empty((Nt, Nt), dtype=object), np.empty((Nt, Nt), dtype=object)
        for a in range(Nt):
            for b in range(Nt):
                sp, sa = F(0), F(0)
                for k in range(-Nt // 2, Nt // 2):
                    if k != -Nt // 2:
                        sp += -F(k) * sin(k * (a - b), Nt)
                    sa += -(F(2 * k + 1) * half) * sin((2 * k + 1) * (a - b), 2 * Nt)
                Dp[a, b], Da[a, b] = sp / F(Nt), sa / F(Nt)
        self.Dper, self.Dant = Dp, Da
        cw = [half if j in (0, N) else F(1) for j in range(N + 1)]
        self.phase_wm = np.array([[cos(a, 2 * Nt) * cw[j] for j in range(N + 1)] for a in range(Nt)], dtype=object)
        if self.K:
            rows = [np.array([F(0)] * N + [F(1)], dtype=object)]
            for n in range(1, self.K + 1):
                rows.append(self.DxT.dot(rows[-1]) / F(n))
            self.TRmT = np.array(rows, dtype=object).T.copy()
            self.tscale_m = [F(1)] * (self.K + 1)

    def rows_at(self, z):
        old, rt_mp.arb = rt_mp.arb, self.F
        try:
            return self.residual_m(z)
        finally:
            rt_mp.arb = old


def rank(J, p):
    """the rank of an int64 matrix mod p < 2^31, by elimination"""
    A = J.copy() % p
    r = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        k = r + nz[0]
        A[[r, k]] = A[[k, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        f = A[r + 1:, c].copy()
        hit = np.nonzero(f)[0]
        A[r + 1 + hit] = (A[r + 1 + hit] - f[hit, None] * A[r] % p) % p
        r += 1
        if r == A.shape[0]:
            break
    return r


def run(D, Nt, N, K, mutate, skip=0):
    rt = RTp(D, Nt, N, horizon=K, skip=skip)
    p, L = rt.p, rt.L
    rng = np.random.default_rng(1023)
    z = np.array([rt.F(v) for v in rng.integers(1, p, size=L)], dtype=object)
    J = np.empty((L, L), dtype=np.int64)
    half = 1 / rt.F(2)
    for j in range(L):
        u, w = z.copy(), z.copy()
        u[j], w[j] = u[j] + 1, w[j] - 1
        J[:, j] = [int(v) for v in (rt.rows_at(u) - rt.rows_at(w)) * half]
    row4 = rt.n1 + 2 * rt.nf
    if mutate == "norow":
        J[row4 + N] = J[row4 + (N + 1) + N]
    if mutate == "nophase":
        J[L - 1] = J[row4 + 3]
    return p, L, rank(J, p), rt


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grids", default="8x11,16x21")
    ap.add_argument("--horizon", default="0,3")
    ap.add_argument("--D", type=int, default=40)
    ap.add_argument("--mutate", choices=["norow", "nophase"])
    a = ap.parse_args()
    ok = True
    for g in a.grids.split(","):
        Nt, N = (int(v) for v in g.split("x"))
        for K in (int(v) for v in a.horizon.split(",")):
            p, L, r, rt = run(a.D, Nt, N, K, a.mutate)
            h = (N + 1) // 2
            print(f"{Nt} x {N}, K = {K}, D {a.D}, p = {p}:")
            for f, e, n in zip(FIELDS, ROWS, (h, N + 1, N + 1, N + 1)):
                tail = "" if n == h or not K else f" ({N + 1 - K} at points, {K} Taylor)"
                print(f"  per t: {f}: {n} unknowns; {e}: {n} rows{tail}")
            print("  once: mu, 1 unknown; the phase row, 1 row")
            print(f"  L = {L} unknowns, {L} rows, exact rank {r}, deficiency {L - r}", flush=True)
            if r < L:
                p2, _, r2, _ = run(a.D, Nt, N, K, a.mutate, skip=1)
                print(f"  at p = {p2}: deficiency {L - r2}")
            ok &= r == L
    print("no row is missing by count" if ok else "ROWS ARE MISSING OR REPEATED")
    print(f"exit {0 if ok else 1}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
