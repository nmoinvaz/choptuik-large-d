#!/usr/bin/env python3
"""The linear pass of the cone route (proof/EXISTENCE_CONE.md, B11), all columns at once in float64.

On one window [0, w] the linearized flow  v' = (L0 + B(tau)) v  acts on the coordinates d_m of v = sum_m d_m e_m,
e_m = T_m / cosh(m eta_a), degree <= n_c, in each of q and W. B(tau) is a matrix polynomial of order J about the window middle
(Chebyshev interpolation at J + 1 times of the window). The window is cut in NS substeps and the fundamental matrix of each is
a Taylor recurrence of order KT:  (j + 1) Phi_{j+1} = L0 Phi_j + sum_i B_i Phi_{j-i}.

Only float64 products of numpy (scipy-openblas, conventional dgemm, one chain of fused multiply-adds per entry) are used, so
|fl(AB) - AB| <= gamma_p |A||B| entrywise with gamma_p = p u / (1 - p u), u = 2^-53, p the inner dimension. `bound_prod`
returns the product and an entrywise bound of its rounding error. `blas_check` compares dgemm with the exact product of the
same doubles (fmpz) and reports the worst error in units of u |A||B|; `--mutate=nogamma` drops gamma_p from the bound and the
check then exits 1.

From solver/proof:
  python3 cone_cert_linear.py blas [--n=200 --mutate=nogamma]
  python3 cone_cert_linear.py test --npz=JAC.npz --state=STATE.pkl [--nc=80 --J=20 --KT=36 --NS=8]
"""
import os
import pickle
import sys
import time

import numpy as np
from flint import fmpq, fmpz, fmpz_mat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rt"))
from cone_cert_window import arg, fail  # noqa: E402

U53 = 2.0 ** -53
MUT = arg("mutate", None)


def gamma(p):
    return p * U53 / (1.0 - p * U53)


def bound_prod(A, B, absA=None, absB=None):
    """fl(A B) and an entrywise bound of |fl(A B) - A B| (conventional algorithm), times 1 + 1e-12."""
    if absA is None:
        absA = np.abs(A)
    if absB is None:
        absB = np.abs(B)
    g = 0.0 if MUT == "nogamma" else gamma(A.shape[1])
    return A @ B, (g * (absA @ absB)) * (1.0 + 1e-12)


def to_ints(M):
    """M = I 2^-L exactly, I a matrix of Python ints."""
    L = max(max(-int(np.frexp(x)[1]) + 53 for x in row if x != 0) if np.any(row) else 0 for row in M)
    L = max(L, 0)
    return [[int(np.ldexp(x, L)) for x in row] for row in M], L


def blas_check(n=200, seed=1):
    """worst |fl(AB) - AB| over the entries, in units of u (|A||B|), against the exact product of the same doubles."""
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, n)) * np.exp(rng.standard_normal((n, n)))
    B = rng.standard_normal((n, n)) * np.exp(rng.standard_normal((n, n)))
    C, bnd = bound_prod(A, B)
    IA, LA = to_ints(A)
    IB, LB = to_ints(B)
    P = fmpz_mat(IA) * fmpz_mat(IB)
    den = fmpz(2) ** (LA + LB)
    err = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            err[i, j] = float(abs(fmpq(P[i, j], den) - fmpq(*float(C[i, j]).as_integer_ratio())))
    unit = U53 * (np.abs(A) @ np.abs(B))
    worst = float((err / unit).max())
    ok = bool(np.all(err <= bnd))
    print(f"blas_check n={n}: worst error {worst:.2f} u|A||B|, allowed {gamma(n) / U53:.1f} u|A||B|, bound holds {ok}")
    return ok


class Basis:
    """Coordinates d_m of v = sum_m d_m T_m / cosh(m eta) in q and W (degree nc), with the nodal cone of float64 solves."""

    def __init__(self, D, nc, sa, sb, eta=0.22):
        import cone_core as cc
        self.cone = cc.Cone(D, nc, sa, sb)
        self.nc, self.m1 = nc, nc + 1
        xs = (self.cone.s - 0.5 * (sa + sb)) / (0.5 * (sb - sa))
        self.xs = xs
        V = np.polynomial.chebyshev.chebvander(xs, nc)
        Vi = np.linalg.inv(V)
        w = np.cosh(np.arange(self.m1) * eta)
        Z = np.zeros((self.m1, self.m1))
        self.to = np.block([[w[:, None] * Vi, Z], [Z, w[:, None] * Vi]])
        self.fro = np.block([[V / w[None, :], Z], [Z, V / w[None, :]]])
        self.L0 = self.to @ self.cone.Lg2 @ self.fro
        self.w = np.r_[w, w]

    def nodal(self, cq, cW):
        c = np.polynomial.chebyshev.chebval
        return np.r_[c(self.xs, cq), c(self.xs, cW)]

    def B(self, x):
        """B at the nodal state x as a matrix in the d coordinates."""
        return self.to @ self.cone.DN(x)[1] @ self.fro


def interp_matrix_poly(Bs, u):
    """Bs[k] = B(u_k) at the Chebyshev points u; the power coefficients b_j of the interpolant in u."""
    J = len(u) - 1
    V = np.polynomial.chebyshev.chebvander(u, J)
    ca = np.linalg.solve(V, Bs.reshape(J + 1, -1))
    c2p = np.zeros((J + 1, J + 1))
    for j in range(J + 1):
        r = np.polynomial.chebyshev.cheb2poly(np.eye(J + 1)[j])
        c2p[j, : len(r)] = r
    return (c2p.T @ ca).reshape(Bs.shape)


def shift_poly(b, c):
    """power coefficients of sum_j b_j (t + c)^j in t."""
    from math import comb
    J = b.shape[0] - 1
    out = np.zeros_like(b)
    for i in range(J + 1):
        for j in range(i, J + 1):
            out[i] += comb(j, i) * c ** (j - i) * b[j]
    return out


def substep(L0, Bs, delta, KT):
    """Phi(delta) from the Taylor recurrence; Bs[i] are the power coefficients of B in t, t = 0 at the substep start."""
    N = L0.shape[0]
    J = Bs.shape[0] - 1
    Ps = [np.eye(N)]
    Bd = [Bs[i] * delta ** (i + 1) for i in range(J + 1)]
    Ld = L0 * delta
    for j in range(KT):
        acc = Ld @ Ps[j]
        for i in range(min(j, J) + 1):
            acc += Bd[i] @ Ps[j - i]
        Ps.append(acc / (j + 1))
    return sum(Ps), Ps


def window_prop(bas, orbit, tau0, w, J=20, KT=36, NS=8):
    """The propagator over [tau0, tau0 + w] from orbit(tau) -> nodal state."""
    u = np.cos((2 * np.arange(J + 1) + 1) * np.pi / (2 * (J + 1)))
    Bs = np.array([bas.B(orbit(tau0 + w / 2 * (1 + uk))) for uk in u])
    b = interp_matrix_poly(Bs, u)
    b = b * (2.0 / w) ** np.arange(J + 1)[:, None, None]
    delta = w / NS
    U = np.eye(b.shape[1])
    for k in range(NS):
        bs = shift_poly(b, k * delta - w / 2)
        Phi, _ = substep(bas.L0, bs, delta, KT)
        U = Phi @ U
    return U


def cmd_test(npz, statef, nc, J, KT, NS):
    import cone_core as cc
    z = np.load(npz)
    D, sa, sb, T = float(z["D"]), float(z["sa"]), float(z["sb"]), float(z["T"])
    with open(statef, "rb") as f:
        st = pickle.load(f)
    from cone_cert_orbit import unpack
    bas = Basis(D, nc, sa, sb)
    q0 = np.array([float(x) for x in unpack(st["X"][0][0])][: nc + 1])
    W0 = np.array([float(x) for x in unpack(st["X"][0][1])][: nc + 1])
    x0 = bas.nodal(q0, W0)
    w = T / 70
    cache = {}

    def orbit(tau):
        key = round(tau, 15)
        if key not in cache:
            cache[key] = bas.cone.flow(x0, tau, 0.0005)
        return cache[key]

    t0 = time.time()
    U1 = window_prop(bas, orbit, 0.0, w, J, KT, NS)
    U2 = window_prop(bas, orbit, w, w, J, KT, NS)
    print(f"two windows {time.time() - t0:.1f} s")
    Uref = np.load(npz)["Us"][0]
    Ucmp = bas.to @ Uref @ bas.fro
    U = U2 @ U1
    d = np.abs(U - Ucmp)
    print(f"max |U - U_rk4| {d.max():.3e}, max |U_rk4| {np.abs(Ucmp).max():.3e}, relative to the column sums "
          f"{(d.sum(axis=0) / np.abs(Ucmp).sum(axis=0)).max():.3e}")


def main():
    cmd = sys.argv[1]
    if cmd == "blas":
        if not blas_check(int(arg("n", "200"))):
            fail("blas", "the rounding bound does not hold against the exact product")
        print("OK")
    elif cmd == "test":
        cmd_test(arg("npz", ""), arg("state", ""), int(arg("nc", "80")), int(arg("J", "20")), int(arg("KT", "36")),
                 int(arg("NS", "8")))


if __name__ == "__main__":
    main()
