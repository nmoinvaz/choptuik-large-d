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


CH = np.polynomial.chebyshev


def mult_matrix(f, m):
    """The m x m matrix of f * (.) on Chebyshev coefficients (f any length): M_ij = (f_|i-j| + f_{i+j}) / 2 + f_0 / 2 on i = j > 0."""
    fp = np.zeros(2 * m)
    fp[: min(len(f), 2 * m)] = f[: 2 * m]
    i = np.arange(m)
    M = 0.5 * (fp[np.abs(i[:, None] - i[None, :])] + fp[i[:, None] + i[None, :]])
    M[i[1:], i[1:]] += 0.5 * fp[0]
    M[0, 1:] *= 0.5
    return M


def cmul(a, b):
    return CH.chebmul(a, b)


class Tangent:
    """The linearization B of the cone vector field at one state, in coordinates d_m (weights wt_m = cosh(m eta)), float64.

    ops: dict of the A_p matrices in the Chebyshev basis (float64) for the exponents of the equations, `s` the matrix of the
    multiplication by s, `div` the division by s (None at k = 2). Functions are Chebyshev coefficient vectors."""

    def __init__(self, k, m, sc, h, eta=0.22):
        self.k, self.m, self.sc, self.h = k, m, sc, h
        self.wt = np.cosh(np.arange(m) * eta)
        self.sv = np.array([sc, h])
        self.I = np.eye(m)

    def wmat(self, X):
        return (self.wt[:, None] * X) / self.wt[None, :]

    def set_ops(self, A):
        self.Ac = A
        self.A = {key: self.wmat(v) for key, v in A.items()}

    def Mu(self, f):
        return self.wmat(mult_matrix(f, self.m))

    def build(self, F):
        """F: q, W, P (Psi), ch, chi, beta, Z, Mh. Returns B as (2m x 2m)."""
        k, m, I = self.k, self.m, self.I
        A = self.A
        s = self.sv
        q, W, Ps, ch, chi, beta, Z, Mh = (np.asarray(F[x], dtype=float) for x in ("q", "W", "P", "ch", "chi", "beta", "Z", "Mh"))
        one = np.array([1.0])
        c = cmul(s, ch)
        c1 = CH.chebadd(one, c)
        kap = CH.chebsub(W, 2 * ch)
        skap = cmul(s, kap)
        sPs = cmul(s, Ps)
        sbeta = cmul(s, beta)
        sZ = cmul(s, Z)
        sMh = cmul(s, Mh)
        winv = np.asarray(F["w"], dtype=float)
        Ps2 = cmul(Ps, Ps)
        Ac = self.Ac
        chihat = Ac["0"] @ self.padc(cmul(kap, chi))
        cb = cmul(ch, beta)
        betahat = Ac["k-1"] @ ((k - 1) * chihat - k * self.padc(cb))
        betap = (k - 1) * (chihat - betahat) - k * self.padc(cb)
        cp = CH.chebsub(CH.chebsub(cmul(W, c1), (2 / k) * cmul(s, Ps2)), cmul(ch, c1))
        G = CH.chebsub(cmul(beta, Ps), cmul(c1, Z))
        Mu = self.Mu
        Z0 = np.zeros((m, m))
        dq = np.hstack([I, Z0])
        dW = np.hstack([Z0, I])
        Int = self.wmat(mult_matrix(s, m)) @ A["0"]
        dPs = A["1"] @ dq
        dch = np.linalg.solve(I - A["1"] @ Mu(skap), A["1"] @ (Mu(c1) @ dW - (4 / k) * Mu(sPs) @ dPs))
        dchi = Mu(chi) @ Int @ (dW - 2 * dch)
        dbeta = np.linalg.solve(I + k * A["k-2"] @ Mu(c), A["k-2"] @ ((k - 1) * dchi - k * Mu(sbeta) @ dch))
        y = Mu(Ps) @ dbeta + Mu(beta) @ dPs - Mu(sZ) @ dch
        dZ = np.linalg.solve(I + (k / 2) * A["h"] @ Mu(c), (k / 2) * A["h"] @ y)
        dF = Mu(cmul(cmul(2 * Ps, beta), winv)) @ dPs + Mu(cmul(Ps2, winv)) @ dbeta \
            - Mu(cmul(cmul(Ps2, beta), cmul(winv, winv))) @ dchi
        dM = np.linalg.solve(I + (k - 1) * A["k"] @ Mu(c), A["k"] @ ((2 / k) * dF - (k - 1) * Mu(sMh) @ dch))
        dchihat = A["0"] @ (Mu(kap) @ dchi + Mu(chi) @ (dW - 2 * dch))
        dbetahat = A["k-1"] @ ((k - 1) * dchihat - k * Mu(ch) @ dbeta - k * Mu(beta) @ dch)
        dbetap = (k - 1) * (dchihat - dbetahat) - k * Mu(ch) @ dbeta - k * Mu(beta) @ dch
        dcp = Mu(c1) @ (dW - dch) + Mu(cmul(CH.chebsub(W, ch), s)) @ dch - (4 / k) * Mu(sPs) @ dPs
        dG = y - Mu(c1) @ dZ
        qm2 = CH.chebsub(q, 2 * Ps)
        inner = Mu(Ps) @ dbetap + Mu(betap) @ dPs + Mu(qm2) @ dbetahat + Mu(betahat) @ (dq - 2 * dPs) \
            - Mu(Z) @ dcp - Mu(cp) @ dZ - (k / 2) * (Mu(ch) @ dG + Mu(G) @ dch)
        dNq = (k / 2) * inner
        if abs(k - 2) > 1e-14:
            dNq = dNq + (k / 2 - 1) * (self.div @ ((dq - 2 * dPs) - (k / 2) * dG))
        dNW = -2 * Mu(Ps) @ dZ - 2 * Mu(Z) @ dPs + k * (k - 1) * (Mu(Mh) @ dchi + Mu(chi) @ dM)
        self.dbg = dict(Psi=dPs, chat=dch, chi=dchi, beta=dbeta, Z=dZ, M=dM, Nq=dNq, NW=dNW)
        return np.vstack([dNq, dNW])

    def padc(self, f):
        out = np.zeros(self.m)
        n = min(len(f), self.m)
        out[:n] = np.asarray(f)[:n]
        return out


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


def sample_orbit(cone, x0, times, h):
    """Nodal states at the given times by Lawson-RK4 from x0 at time 0, one pass over the sorted times."""
    out, t, x = {}, 0.0, x0
    for tt in sorted(times):
        if tt > t:
            x = cone.flow(x, tt - t, h)
            t = tt
        out[tt] = x
    return out


def group_props(bas, x0, w, T_unused, J, KT, NS, h):
    u = np.cos((2 * np.arange(J + 1) + 1) * np.pi / (2 * (J + 1)))
    times = [t0 + w / 2 * (1 + uk) for t0 in (0.0, w) for uk in u]
    st = sample_orbit(bas.cone, x0, times, h)
    return [window_prop(bas, lambda tau: st[tau], t0, w, J, KT, NS) for t0 in (0.0, w)]


def run_group_dev(args):
    bas, x0, w, J, KT, NS, h = args
    U1, U2 = group_props(bas, x0, w, None, J, KT, NS, h)
    return U2 @ U1


def cmd_test(npz, statef, nc, J, KT, NS, procs):
    import multiprocessing as mp
    z = np.load(npz)
    D, sa, sb, T = float(z["D"]), float(z["sa"]), float(z["sb"]), float(z["T"])
    with open(statef, "rb") as f:
        st = pickle.load(f)
    from cone_cert_orbit import unpack
    bas = Basis(D, nc, sa, sb)
    jobs = []
    for i in range(35):
        q0 = np.array([float(x) for x in unpack(st["X"][i][0])][: nc + 1])
        W0 = np.array([float(x) for x in unpack(st["X"][i][1])][: nc + 1])
        jobs.append((bas, bas.nodal(q0, W0), float(st["T"]) / 70, J, KT, NS, 0.0002))
    t0 = time.time()
    with mp.get_context("fork").Pool(procs) as pool:
        Ug = pool.map(run_group_dev, jobs)
    print(f"35 groups {time.time() - t0:.0f} s")
    Uref = [bas.to @ u @ bas.fro for u in z["Us"]]
    print("max group difference to the RK4 monodromies", max(np.abs(a - b).max() for a, b in zip(Ug, Uref)))
    m1 = bas.m1
    U = np.eye(2 * m1)
    for g in Ug:
        U = g @ U
    Jm = np.diag(np.r_[-np.ones(m1), np.ones(m1)])
    ev = np.linalg.eigvals(Jm @ U)
    ev = ev[np.argsort(-abs(ev))]
    print("top eigenvalues of J U:", ev[:4])
    np.savez(os.path.join(os.path.dirname(npz), f"dev_groups_nc{nc}.npz"), Ug=np.array(Ug))


def main():
    cmd = sys.argv[1]
    if cmd == "blas":
        if not blas_check(int(arg("n", "200"))):
            fail("blas", "the rounding bound does not hold against the exact product")
        print("OK")
    elif cmd == "test":
        cmd_test(arg("npz", ""), arg("state", ""), int(arg("nc", "80")), int(arg("J", "20")), int(arg("KT", "36")),
                 int(arg("NS", "8")), int(arg("procs", "3")))


if __name__ == "__main__":
    main()
