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
The noise of float64 weighted by cosh(m eta) is about 1e-13 cosh(m eta) in a monodromy entry (1e-13 cosh(m eta) / 1e-4 in the
K2 differences): it is 1e-9 at m = 55 and above 1e-3 near m = 100, which spoiled Z1 and K2 measured to degree 120 (Z1 stayed
0.05 and K2 read 1e3); degrees above --kmax are not used, and the columns above kmax are bounded by the measured decay of
||J U e_m||. Condition 4 S^2 K2 eps <= 1 gives eps_needed = 1 / (4 S^2 K2).

    python3 cone_closing.py ORBIT.npz --h 0.003 --kmax 55 --csv OUT.csv [--lift N] [--mutate=NAME]

`data/exist2_closing.csv` holds the rows of solutions 1 and 2 at D = 4, degree 80, on [-1/4, 21/20] (orbits of cone_rts.py).

Mutations (each must exit 1 with a FAIL line): jump (one coefficient of the orbit moved by 1e-6: fails through eps),
quad (the W equation's nonlinear term scaled by 1.01: fails through eps), small (k1 = 1: fails through Z1, not eps).
"""
import argparse
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la
import cone_core
from cone_core import Cone
from cone_orbit import jmat, resample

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


def lift_residual(C, X, T, G, h, N, eta, floor):
    """Residual of the degree-n candidate evaluated at degree N (exact embedding): per-degree maxima and the eta-norm."""
    CN = Cone(C.D, N, C.sa, C.sb)
    J = jmat(CN.n1)
    XN = np.array([resample(C, CN, X[j]) for j in range(G)])
    R = np.zeros_like(XN)
    for j in range(G):
        e = CN.flow(XN[j], T / G, h)
        R[j] = (J @ e - XN[0]) if j == G - 1 else (e - XN[j + 1])
    Cm = cheb_coef_matrix(N)
    n1 = CN.n1
    cq = np.array([Cm @ R[j, :n1] for j in range(G)])
    cw = np.array([Cm @ R[j, n1:] for j in range(G)])
    w = np.cosh(eta * np.arange(n1))
    cl = lambda c: np.where(np.abs(c) > floor, np.abs(c), 0.0)
    nrm = max((cl(cq[j]) * w).sum() + (cl(cw[j]) * w).sum() for j in range(G))
    return nrm, np.abs(cq).max(0), np.abs(cw).max(0), np.abs(R).max()


def decay_rates(X, n):
    """Rate r of the orbit's Chebyshev coefficients, max over blocks ~ exp(-r m), by a least-squares line over the degrees
    where that maximum lies in (1e-12, 1e-4); the maxima by degree for q and W."""
    n1 = n + 1
    Cm = cheb_coef_matrix(n)
    cq = np.abs(np.array([Cm @ x[:n1] for x in X])).max(0)
    cw = np.abs(np.array([Cm @ x[n1:] for x in X])).max(0)
    out = []
    for c in (cq, cw):
        m = np.arange(n1)
        sel = (c > 1e-12) & (c < 1e-4)
        out.append(-la.polyfit(m[sel] - m[sel].mean(), np.log(c[sel]), 1)[0] if sel.sum() > 5 else float("nan"))
    return out[0], out[1], cq, cw


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--h", type=float, default=0.01)
    ap.add_argument("--kmax", type=int, default=55)
    ap.add_argument("--k1", default="20,30,40,50")
    ap.add_argument("--eta", type=float, default=ETA)
    ap.add_argument("--csv")
    ap.add_argument("--skip_S", action="store_true")
    ap.add_argument("--lift_only", action="store_true", help="stop after the orbit residual, decay rates and the lifted residual")
    ap.add_argument("--lift", type=int, default=0, help="also evaluate the residual at this degree (truncation error Y)")
    ap.add_argument("--floor", type=float, default=1e-13, help="coefficients below this are float64 noise and dropped from the lifted eta-norm")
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
    if a.lift:
        t1 = time.time()
        nrm, dq, dw, nodal = lift_residual(C, X, T, G, a.h, a.lift, a.eta, a.floor)
        print(f"  lifted to degree {a.lift}: eta-norm of F (coefficients above {a.floor:g}) {nrm:.4e}  nodal max {nodal:.3e}  ({time.time() - t1:.0f} s)")
        print("  residual coefficient maxima by degree (q, W): " + " ".join(
            f"{m_}:{max(dq[m_], dw[m_]):.1e}" for m_ in range(0, a.lift + 1, 10)))
    rq, rw, cq, cw = decay_rates(X, n)
    print(f"  orbit coefficient decay rate (per degree): q {rq:.4f}  W {rw:.4f};  maxima at 10,20,30,40,50: " +
          " ".join(f"{max(cq[m_], cw[m_]):.1e}" for m_ in (10, 20, 30, 40, 50) if m_ <= n))
    if a.lift_only:
        if a.csv:
            new = not os.path.exists(a.csv)
            with open(a.csv, "a") as f:
                if new:
                    f.write("D,n,G,T,eps,lift_N,Y_eta,rate_q,rate_W,mu1,S,K2,k1,Z1,Z1_low,Z1_high,cond_Mfin\n")
                f.write(f"{D!r},{n},{G},{T!r},{S.eps:.3e},{a.lift},{nrm:.4e},{rq:.4f},{rw:.4f},{abs(ev[0]):.6f},,,,,,,\n")
        print("PASS: lift table row written")
        return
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
        # DF depends on X_j only through U_j, so DF(z + d) - DF(z) is block diagonal for a perturbation d of one block
        # (the T column's change is of the same order and is not counted): K2 = sup ||U_j(x_j + d) - U_j(x_j)|| / ||d||
        t = 1e-4
        k2m = {}
        for j in sorted({0, G // 3, 2 * G // 3, G - 1}):
            for mm in sorted({0, 5, 10, 20, 30, 40, 50, 60, 80, 100, n}):
                if mm > nm:
                    continue
                for comp in (0, 1):
                    e = np.zeros(2 * n1)
                    e[comp * n1 + mm] = 1.0
                    dx = t * (P2i @ e)
                    nrm_d = np.abs(P2 @ dx).sum()
                    _, U2 = C.flow_tan(X[j] + dx, T / G, a.h)
                    dU = P2 @ (U2 - S.Us[j]) @ P2i
                    k2m[(mm, comp)] = max(k2m.get((mm, comp), 0.0), np.abs(dU).sum(axis=0).max() / nrm_d)
        print("  K2 by probe degree (q, W): " + " ".join(f"{m_}:{k2m[(m_, 0)]:.1e}/{k2m[(m_, 1)]:.1e}" for m_ in
                                                         sorted({m for m, _ in k2m})))
        k2 = max(k2m.values())
        print(f"  K2 (largest over probes) {k2:.4e}")
    out = dict(D=D, n=n, G=G, T=T, eps=S.eps, lift=(a.lift, nrm) if a.lift else None, mu1=abs(ev[0]), S=Sn, K2=k2)
    if Sn and k2:
        out["eps_needed"] = 1.0 / (4 * Sn ** 2 * k2)
        print(f"  4 S^2 K2 eps = {4 * Sn ** 2 * k2 * S.eps:.3e}   eps needed {out['eps_needed']:.3e}")
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a") as f:
            if new:
                f.write("D,n,G,T,eps,lift_N,Y_eta,rate_q,rate_W,mu1,S,K2,k1,Z1,Z1_low,Z1_high,cond_Mfin\n")
            for k1, z1, zl, zh, cond, _ in rows:
                f.write(f"{D!r},{n},{G},{T!r},{S.eps:.3e},{a.lift or ''},{'' if not a.lift else format(nrm, '.4e')},{rq:.4f},{rw:.4f},{abs(ev[0]):.6f},{'' if Sn is None else format(Sn, '.4e')},"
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
