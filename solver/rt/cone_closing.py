"""Closing quantities of the multiple-shooting Newton-Kantorovich argument (Hernanz, Prop. 17 and Eqs. (40)-(47)) measured on
a cone-data orbit (cone_orbit.py), in float64 and on polynomials of degree <= n. Numerical evidence, not a proof.

Unknowns X_0..X_{G-1} and T, the map F of cone_orbit.py with the phase row psi(h) = h_comp(s0) (the component and the node
of the largest velocity at sigma = 0). Chebyshev basis T_m((s - s_c)/h) on the orbit's interval, norm of a pair
sum_m (|q_m| + |W_m|) cosh(m eta) (eta = 0.215), the space of the blocks the maximum of their norms and |tau|.

  mult        eigenvalues of J U (half-period monodromy); the largest is Hernanz's mu_1
  Z1(k1)      ||I - A M||, M = [[J U - I, v], [psi, 0]] and A = (M on degrees <= k1)^-1 + (-I) above (Eq. (43)), columns in
              the normalized basis T_m / cosh(m eta), degrees <= --kmax (float64 cannot resolve more: see below)
  S           ||L^-1|| of the full block matrix L = DF(zbar) in the same norm, on degrees <= n
  K2          ||DF(zbar + d) - DF(zbar)|| / ||d|| over probes d (a lower estimate, a measured Lipschitz ratio)
  eps         max|F(zbar)| over the node values (float64: its floor is about 1e-13)
The noise of float64 weighted by cosh(m eta) is 1e-16 cosh(m eta): about 1e-5 at m = 120 and 1 at m = 150, so degrees above
--kmax are not used. Condition 4 S^2 K2 eps <= 1 gives eps_needed = 1 / (4 S^2 K2).

    python3 cone_closing.py ORBIT.npz --h 0.01 --kmax 110 --csv OUT.csv [--mutate=NAME]

Mutations (each must exit 1 with a FAIL line): jump (one coefficient of the orbit moved by 1e-6: fails through eps),
quad (the W equation's nonlinear term scaled by 1.01: fails through eps), small (k1 = 1: fails through Z1, not eps).
"""
import argparse
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_core
from cone_core import Cone
from cone_orbit import jmat

ETA = 0.215


def cheb_coef_matrix(n):
    j = np.arange(n + 1)
    th = np.pi * j / n
    w = np.ones(n + 1)
    w[0] = w[-1] = 0.5
    Cm = (2.0 / n) * np.cos(np.outer(j, th)) * w[None, :]
    Cm[0] *= 0.5
    Cm[-1] *= 0.5
    return Cm


class Sys:
    """Nodal pieces of the shooting system at an orbit."""

    def __init__(self, C, X, T, G, h):
        self.C, self.X, self.T, self.G, self.h = C, X, T, G, h
        n1 = C.n1
        m = 2 * n1
        self.n1, self.m = n1, m
        self.ends = np.zeros_like(X)
        self.Us = np.zeros((G, m, m))
        for j in range(G):
            e, U = C.flow_tan(X[j], T / G, h)
            self.ends[j], self.Us[j] = e, U
        J = jmat(n1)
        self.J = J
        R = np.zeros((G, m))
        R[:-1] = self.ends[:-1] - X[1:]
        R[-1] = J @ self.ends[-1] - X[0]
        self.R = R
        self.eps = np.abs(R).max()
        self.fend = C.rhs(self.ends[-1])
        self.v = J @ self.fend
        f0 = C.rhs(X[0])
        i = int(np.argmax(np.abs(f0)))
        self.pcomp, self.pnode = i // n1, i % n1
        psi = np.zeros(m)
        psi[self.pcomp * n1 + self.pnode] = 1.0
        self.psi = psi
        Ut = np.eye(m)
        for j in range(G):
            Ut = self.Us[j] @ Ut
        self.Ut = Ut
        self.JU = J @ Ut

    def L(self):
        """Dense DF(zbar), Eq. (40): rows F_1..F_{G-1}, F_0 (last block row), phase row; columns X_0..X_{G-1}, T. Only the
        last group's time depends on T."""
        G, m = self.G, self.m
        N = G * m + 1
        A = np.zeros((N, N))
        for j in range(G - 1):
            A[j * m:(j + 1) * m, j * m:(j + 1) * m] = self.Us[j]
            A[j * m:(j + 1) * m, (j + 1) * m:(j + 2) * m] = -np.eye(m)
        A[(G - 1) * m:G * m, (G - 1) * m:G * m] = self.J @ self.Us[G - 1]
        A[(G - 1) * m:G * m, 0:m] = -np.eye(m)
        A[(G - 1) * m:G * m, -1] = self.v
        A[-1, 0:m] = self.psi
        return A


def norm_basis(n, eta):
    """Matrices Pn (nodal -> normalized coefficients c_m cosh(m eta)) and its inverse, one component."""
    Cm = cheb_coef_matrix(n)
    w = np.cosh(eta * np.arange(n + 1))
    return w[:, None] * Cm, np.linalg.inv(Cm) / w[None, :], w


def op_norm_blocks(M, G, m):
    """||M|| from (max of ell1 block norms, |tau|) to the same, M in normalized coordinates (G blocks of m, one tau)."""
    A = np.abs(M)
    N = G * m + 1
    out = np.zeros(G + 1)
    # column sums within an input block, max over the columns of that block, per output block row
    for i in range(G + 1):
        r0, r1 = (i * m, (i + 1) * m) if i < G else (G * m, N)
        s = 0.0
        for j in range(G + 1):
            c0, c1 = (j * m, (j + 1) * m) if j < G else (G * m, N)
            blk = A[r0:r1, c0:c1]
            s += blk.sum(axis=0).max()
        out[i] = s
    return out.max()


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--h", type=float, default=0.01)
    ap.add_argument("--kmax", type=int, default=110)
    ap.add_argument("--k1", default="20,30,40,50,60,70,80,90,100")
    ap.add_argument("--eta", type=float, default=ETA)
    ap.add_argument("--csv")
    ap.add_argument("--skip_S", action="store_true")
    ap.add_argument("--probes", type=int, default=2)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    mut = a.mutate
    d = np.load(a.orbit)
    D, n = float(d["D"]), int(d["n"])
    C = Cone(D, n, float(d["sa"]), float(d["sb"]))
    X, T = d["X"].copy(), float(d["T"])
    G = X.shape[0]
    n1 = C.n1
    if mut == "jump":
        X[3, 5] += 1e-6
    if mut == "quad":
        orig = C.N

        def N2(q, W, jac=False):
            nq, nw = orig(q, W, jac)
            return nq, nw * 1.01

        C.N = N2
    t0 = time.time()
    S = Sys(C, X, T, G, a.h)
    print(f"D {D}  n {n}  G {G}  T {T:.15f}  eps {S.eps:.3e}  phase row: comp {S.pcomp} node {S.pnode}  "
          f"({time.time() - t0:.0f} s)")
    ev = np.linalg.eigvals(S.JU)
    ev = ev[np.argsort(-np.abs(ev))]
    print("largest multipliers of J U:", " ".join(f"{abs(e):.4f}" for e in ev[:4]), "  smallest |.| above 1e-3:",
          f"{np.abs(ev)[np.abs(ev) > 1e-3].min():.3e}")
    # ---- Z1(k1)
    nm = min(a.kmax, n)
    Pn, Pi, w = norm_basis(n, a.eta)
    P2 = np.kron(np.eye(2), Pn)
    P2i = np.kron(np.eye(2), Pi)
    JUh = P2 @ S.JU @ P2i                     # in normalized coordinates
    vh = P2 @ S.v
    psih = S.psi @ P2i
    idx = np.r_[np.arange(nm + 1), n1 + np.arange(nm + 1)]
    Mh = np.zeros((2 * n1 + 1, 2 * n1 + 1))
    Mh[:2 * n1, :2 * n1] = JUh - np.eye(2 * n1)
    Mh[:2 * n1, -1] = vh
    Mh[-1, :2 * n1] = psih
    sel = np.r_[idx, 2 * n1]                  # degrees <= nm and tau
    Msel = Mh[np.ix_(sel, sel)]
    kl = [int(x) for x in a.k1.split(",")]
    if mut == "small":
        kl = [1]
    rows = []
    for k1 in kl:
        k1 = min(k1, nm)
        low = np.r_[np.arange(k1 + 1), nm + 1 + np.arange(k1 + 1), 2 * (nm + 1)]
        Afin = np.linalg.inv(Msel[np.ix_(low, low)])
        Am = -np.eye(len(sel))
        Am[np.ix_(low, low)] = Afin
        Zm = np.eye(len(sel)) - Am @ Msel
        cols = np.abs(Zm).sum(axis=0)
        z1 = cols.max()
        zlow = cols[low[:-1]].max()
        mask = np.ones(len(sel), bool)
        mask[low] = False
        zhi = cols[mask].max() if mask.any() else 0.0
        cond = np.linalg.cond(Msel[np.ix_(low, low)])
        rows.append((k1, z1, zlow, zhi, cond, np.abs(Afin).sum(axis=0).max()))
        print(f"  k1 {k1:4d}  Z1 {z1:.4e}  (columns <= k1: {zlow:.3e}, > k1: {zhi:.3e})  cond M_fin {cond:.2e}  "
              f"||A_fin|| {rows[-1][5]:.3e}")
    # ---- damping of degree m over the half period (normalized columns of J U, output degrees <= nm)
    damp = []
    for mm in range(0, nm + 1, 10):
        for comp in (0, 1):
            c = comp * n1 + mm
            col = np.r_[JUh[idx, c]]
            damp.append((mm, comp, np.abs(col).sum()))
    print("  ||J U e_m|| (normalized, output degrees <= kmax): " +
          " ".join(f"{m_}{'qW'[c_]}:{v_:.1e}" for m_, c_, v_ in damp if c_ == 1))
    # ---- S and K2
    Sn = None
    k2 = None
    if not a.skip_S:
        t1 = time.time()
        L = S.L()
        PG = np.kron(np.eye(G), P2)
        PGi = np.kron(np.eye(G), P2i)
        Pfull = np.zeros_like(L)
        Pfull[:-1, :-1] = PG
        Pfull[-1, -1] = 1.0
        Pfi = np.zeros_like(L)
        Pfi[:-1, :-1] = PGi
        Pfi[-1, -1] = 1.0
        Lh = Pfull @ L @ Pfi
        Si = np.linalg.inv(Lh)
        Sn = op_norm_blocks(Si, G, S.m)
        print(f"  ||S|| (block max norm, degrees <= {n}) {Sn:.4e}   ({time.time() - t1:.0f} s)")
        # K2 probes: d = smooth random pair of size 1e-5 in the norm, and the dominant direction of S
        rng = np.random.default_rng(7)
        ests = []
        for pr in range(a.probes):
            dX = np.zeros_like(X)
            for j in range(G):
                coef = rng.standard_normal((2, n1)) * np.exp(-a.eta * np.arange(n1))[None, :] * 0 + \
                    rng.standard_normal((2, n1)) / w[None, :]
                coef[:, 80:] = 0.0
                dX[j] = (np.r_[(np.linalg.inv(cheb_coef_matrix(n)) @ coef[0]),
                               (np.linalg.inv(cheb_coef_matrix(n)) @ coef[1])])
            nrm = max(np.abs(P2 @ dX[j]).sum() for j in range(G))
            dX *= 1e-4 / nrm
            S2 = Sys(C, X + dX, T, G, a.h)
            dL = (Pfull @ (S2.L() - L) @ Pfi)
            ests.append(op_norm_blocks(dL, G, S.m) / 1e-4)
            print(f"  K2 probe {pr}: ||DF(z+d) - DF(z)|| / ||d|| = {ests[-1]:.4e}")
        k2 = max(ests)
    out = dict(D=D, n=n, G=G, T=T, eps=S.eps, mu1=abs(ev[0]), S=Sn, K2=k2)
    if Sn and k2:
        out["eps_needed"] = 1.0 / (4 * Sn ** 2 * k2)
        print(f"  4 S^2 K2 eps = {4 * Sn ** 2 * k2 * S.eps:.3e}   eps needed {out['eps_needed']:.3e}")
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a") as f:
            if new:
                f.write("D,n,G,T,eps,mu1,S,K2,k1,Z1,Z1_low,Z1_high,cond_Mfin\n")
            for k1, z1, zl, zh, cond, _ in rows:
                f.write(f"{D!r},{n},{G},{T!r},{S.eps:.3e},{abs(ev[0]):.6f},{'' if Sn is None else format(Sn, '.4e')},"
                        f"{'' if k2 is None else format(k2, '.4e')},{k1},{z1:.4e},{zl:.4e},{zh:.4e},{cond:.3e}\n")
    # ---- checks: the table's own consistency
    z = {r[0]: r[1] for r in rows}
    bad = []
    if S.eps > 1e-9:
        bad.append(f"orbit residual {S.eps:.2e} above 1e-9")
    ks = sorted(z)
    if len(ks) > 1 and not (z[ks[-1]] < z[ks[0]]):
        bad.append("Z1 does not decrease with k1")
    if z[ks[-1]] >= 1:
        bad.append(f"Z1 = {z[ks[-1]]:.2e} >= 1 at k1 {ks[-1]}")
    if bad:
        fail("; ".join(bad))
    print("PASS: table written; Z1 < 1 at the largest k1")


if __name__ == "__main__":
    main()
