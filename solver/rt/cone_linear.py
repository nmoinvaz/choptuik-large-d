"""The half-echo map of the linearized light-ray flow as a matrix on polynomials of high degree, and how large the error
bounds of a proof in double precision would be. The method is that of Hernanz's sections 5.5 and 5.6 (solution 1, technical
report, 22 December 2026); here it runs for any orbit of cone_orbit.py at D = 4, in float64. The bounds use his formulas,
but the sizes that enter them are computed values and not enclosures: numerical evidence, not a proof.

Basis e_m = T_m / cosh(m eta_a), m <= n_c, on the orbit's interval; products of coefficient functions are exact up to the
degree n_c, the operators A_k are triangular matrices (the inverses of s d/ds + k + 1). The map is the product of the
propagators V_a of `windows` windows, each by Lawson-Runge-Kutta steps of order 4.

Printed, for columns m <= k1 in the basis of eta_star:
  M            largest multipliers, the norm of the map J U, the norm of the approximate inverse A_fin
  rounding     |A_fin| D, D = sum_a |P(n, a+1)| E_a |P(a, 0)|, E_a = gamma |V| of the 8 substeps of a window: what the
               rounding of matrix products in double precision (u = 2^-53) adds to Z1; --bits sets another precision
  composed     the same with A_fin multiplied into P(n, a+1) before absolute values are taken, so that the growing modes cancel
               --ratio FILE takes the entrywise bounds of one real substep (cone_pilot.py --save) in place of gamma |V|
  outside      |A_fin| times the part that the cut at degree n_c discards, carried to the end by the comparison flow
               (cone_majorant.py) from its profile at the time it is made
  rows         the rows of degree above k1
  tail         the columns m > k1, by the comparison flow
  S            with --S: the norm of the inverse of the shooting operator of `groups` groups as his Eqs. (45) to (47) bound
               it: sum over the groups b and the degrees m <= k1 of (1 + e^(-2 m eta_star)) |G(c, b) e_m|, the largest over c
Z1 is the largest column sum; the reduction to degree k1 works when Z1 < 1.

    python3 cone_linear.py ORBIT.npz --nc 400 --k1 300 [--eta_star 0.215] [--eta_a 0.22] [--windows 70] [--steps 4]
                           [--bits 53] [--csv OUT.csv] [--label 1] [--save P.npz] [--mutate=NAME]
`data/exist2_linear.csv` holds the rows of solutions 1 and 2 with --cut 1e-11, `data/exist2_linear_bounds.csv` those with --ratio.

    python3 cone_linear.py --selftest ORBIT.npz       (DN and the map against cone_core.py at degree 40; exit 1 on a miss)

Mutations for --selftest (each must exit 1): ak (A_1 in place of A_2), semi (transport without its factor e^-t), sign (one term
of the map with the other sign).
"""
import argparse
import csv
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_closing import cheb_coef_matrix
from cone_core import Cone
from cone_majorant import Ellipse, Majorant, schedule

MUT = None


def ratio(a, b, eta):
    """cosh(a eta) / cosh(b eta) without overflow."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.exp((a - b) * eta) * (1 + np.exp(-2 * a * eta)) / (1 + np.exp(-2 * b * eta))


class Basis:
    def __init__(self, sa, sb, eta, nc):
        self.sc, self.h, self.eta, self.nc = (sa + sb) / 2, (sb - sa) / 2, eta, nc
        self.N = N = nc + 1
        m = np.arange(N)
        self.R = ratio(m[:, None], m[None, :], eta)
        # x d/dx T_m and d/dx T_m in Chebyshev coefficients
        Dx = np.zeros((N, N))
        for j in range(1, N):
            Dx[np.arange(j - 1, -1, -2), j] = 2 * j
        Dx[0] /= 2
        X = np.zeros((N + 1, N))
        X[1, 0] = 1
        X[np.arange(1, N) + 1, np.arange(1, N)] = 0.5
        X[np.arange(1, N) - 1, np.arange(1, N)] += 0.5
        xD = (X[:, :N] @ Dx)[:N] if N > 1 else Dx
        sd = xD + self.sc / self.h * Dx
        self.A = {k: sla.solve_triangular(self.w(sd + (k + 1) * np.eye(N)), np.eye(N)) for k in (0, 1, 2)}
        self.L = self.w((Dx / self.h) - sd - np.eye(N))                   # d/ds((1 - s) f) = f' - s f' - f
        self.S = self.mult(np.array([self.sc, self.h]))
        self._E = {}

    def w(self, M):
        return M * self.R

    def mult(self, f):
        """The matrix of multiplication by sum f_j T_j, cut at degree nc."""
        N = self.N
        c = np.zeros(2 * N + len(f))
        c[:len(f)] = f
        M = 0.5 * (sla.toeplitz(c[:N]) + sla.hankel(c[:N], c[N - 1:2 * N - 1]) + c[0] * np.eye(N))
        M[0] = 0.5 * c[:N]
        M[:, 0] = c[:N]
        return self.w(M)

    def E(self, t):
        if t not in self._E:
            self._E[t] = sla.expm(t * self.L) * (np.exp(t) if MUT == "semi" else 1.0)
        return self._E[t]


class Tangent:
    """DN along the orbit in the basis (Hernanz's Appendix A, D = 4)."""

    def __init__(self, orbit, eta_a, nc, cut=1e-13):
        d = np.load(orbit)
        self.X, self.T, self.G = d["X"], float(d["T"]), d["X"].shape[0]
        self.C = Cone(float(d["D"]), int(d["n"]), float(d["sa"]), float(d["sb"]))
        assert abs(self.C.D - 4) < 1e-12
        self.b = Basis(self.C.sa, self.C.sb, eta_a, nc)
        self.Cm = cheb_coef_matrix(self.C.n)
        self.cut = cut

    def data(self, t):
        j = min(int(t / (self.T / self.G) + 1e-9), self.G - 1)
        r = t - j * self.T / self.G
        return self.X[j] if abs(r) < 1e-12 else self.C.flow(self.X[j], r, 0.003)

    def DN(self, x):
        C, b, n1 = self.C, self.b, self.C.n1
        f = {k: v.v for k, v in C.cone_funcs(x[:n1], x[n1:]).items()}
        W, q, Psi, ch, c, chi, be, Z, Mh, a = (f[k] for k in ("W", "q", "Psi", "chat", "c", "chi", "beta", "Z", "M", "a"))
        s, c1, kap = C.s, 1 + c, W - 2 * ch
        chih = C.A0 @ (kap * chi)
        bh = C.A1 @ (chih - 2 * be * ch)
        bp = chih - bh - 2 * be * ch
        cp = W * c1 - s * Psi ** 2 - ch * c1

        def m(v):
            co = self.Cm @ v
            co[np.abs(co) < self.cut * max(np.abs(co).max(), 1.0)] = 0.0
            return b.mult(co)
        N = b.N
        A0, A1, A2 = b.A[0], b.A[1], b.A[1] if MUT == "ak" else b.A[2]
        dq = np.hstack([np.eye(N), np.zeros((N, N))])
        dW = np.hstack([np.zeros((N, N)), np.eye(N)])
        dPsi = np.hstack([A1, np.zeros((N, N))])
        mPsi, mZ, mch, mbe, mc1, mchi = m(Psi), m(Z), m(ch), m(be), m(c1), m(chi)
        dch = mchi @ (A1 @ (m(c1 / chi) @ dW - m(2 * s * Psi / chi) @ dPsi))
        dchi = mchi @ (b.S @ (A0 @ (dW - 2 * dch)))
        db = m(a ** -2) @ (A0 @ (m(a ** 2) @ dchi - m(2 * s * be * a ** 2) @ dch))
        y = mPsi @ db + mbe @ dPsi - m(s * Z) @ dch
        dZ = m(1 / a) @ (A0 @ (m(a) @ y))
        dF = m(2 * Psi * be / chi) @ dPsi + m(Psi ** 2 / chi) @ db - m(Psi ** 2 * be / chi ** 2) @ dchi
        dM = m(1 / a) @ (A2 @ (m(a) @ dF - m(a * s * Mh) @ dch))
        dchih = A0 @ (m(kap) @ dchi + mchi @ (dW - 2 * dch))
        two = 2 * (mch @ db + mbe @ dch)
        dbh = A1 @ (dchih - two)
        dbp = dchih - dbh - two
        dcp = mc1 @ (dW - dch) + m(s * (W - ch)) @ dch - m(2 * s * Psi) @ dPsi
        sg = -1.0 if MUT == "sign" else 1.0
        nq = (mPsi @ dbp + m(bp) @ dPsi + m(q - 2 * Psi) @ dbh + m(bh) @ (dq - 2 * dPsi) - mZ @ dcp - sg * m(cp) @ dZ
              - m(be * Psi - c1 * Z) @ dch - mch @ (y - mc1 @ dZ))
        nw = -2 * (mPsi @ dZ + mZ @ dPsi) + 2 * (m(Mh) @ dchi + mchi @ dM)
        return np.vstack([nq, nw])

    def window(self, t0, t1, steps):
        """Propagator from t0 to t1 and the largest entrywise |.| of its step matrices' product bound."""
        b, N = self.b, self.b.N
        dt = (t1 - t0) / steps
        Eh = b.E(dt / 2)

        def Ef(M):
            return np.vstack([Eh @ M[:N], Eh @ M[N:]])
        U = np.eye(2 * N)
        J0 = self.DN(self.data(t0))
        for i in range(steps):
            t = t0 + i * dt
            J1, J2 = self.DN(self.data(t + dt / 2)), self.DN(self.data(t + dt))
            k1 = J0 @ U
            U2 = Ef(U + dt / 2 * k1)
            EU = Ef(U)
            k2 = J1 @ U2
            k3 = J1 @ (EU + dt / 2 * k2)
            k4 = J2 @ Ef(EU + dt * k3)
            U = Ef(EU + dt / 6 * (Ef(k1) + 2 * (k2 + k3))) + dt / 6 * k4
            J0 = J2
        return U


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def selftest(orbit):
    n = 40
    t = Tangent(orbit, 0.22, n, cut=0)
    C0 = t.C
    C = Cone(4.0, n, C0.sa, C0.sb)
    from cone_orbit import resample
    bad = []
    V = np.polynomial.chebyshev.chebvander((C.s - t.b.sc) / t.b.h, n) / np.cosh(0.22 * np.arange(n + 1))
    Vi = np.linalg.inv(V)
    V2, V2i = sla.block_diag(V, V), sla.block_diag(Vi, Vi)
    lo = np.r_[np.arange(16), n + 1 + np.arange(16)]                        # columns that the cut at degree 40 does not touch
    x = np.r_[np.sin(C.s), 0.3 * np.cos(C.s)]                                # smooth data: the products stay below degree 40
    t.C, t.Cm = C, cheb_coef_matrix(n)
    J = V2i @ C.DN(x)[1] @ V2
    K = t.DN(x)
    e = np.abs(J - K)[np.ix_(lo, lo)].max() / np.abs(J[np.ix_(lo, lo)]).max()
    print(f"DN against cone_core.py, degrees < 16: {e:.1e}")
    if not e < 1e-9:
        bad.append("DN")
    E = Vi @ C.E(0.3) @ V
    e = np.abs(E - t.b.E(0.3))[:16, :16].max() / np.abs(E[:16, :16]).max()
    print(f"transport: {e:.1e}")
    if not e < 1e-9:
        bad.append("transport")
    t = Tangent(orbit, 0.22, 90)
    C = t.C
    U1 = C.flow_tan(t.X[3], t.T / t.G, 0.003)[1]
    V = np.polynomial.chebyshev.chebvander((C.s - t.b.sc) / t.b.h, C.n) / np.cosh(0.22 * np.arange(C.n + 1))
    V2 = sla.block_diag(V, V)
    U2 = t.window(3 * t.T / t.G, 4 * t.T / t.G, 8)
    lo = np.r_[np.arange(16), C.n1 + np.arange(16)]
    l2 = np.r_[np.arange(16), 91 + np.arange(16)]
    J = (np.linalg.solve(V2, U1 @ V2[:, lo]))[lo]
    e = np.abs(J - U2[np.ix_(l2, l2)]).max() / np.abs(J).max()
    print(f"flow over one group: {e:.1e}")
    if not e < 1e-6:
        bad.append("flow")
    del resample
    if bad:
        fail(", ".join(bad))
    print("PASS")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--nc", type=int, default=400)
    ap.add_argument("--k1", default="300")
    ap.add_argument("--eta_star", type=float, default=0.215)
    ap.add_argument("--eta_a", type=float, default=0.22)
    ap.add_argument("--windows", type=int, default=70)
    ap.add_argument("--steps", type=int, default=4)
    ap.add_argument("--bits", type=int, default=53)
    ap.add_argument("--label", default="")
    ap.add_argument("--csv")
    ap.add_argument("--ratio")
    ap.add_argument("--cut", type=float, default=1e-13, help="coefficients of the orbit's functions below this are its rounding noise and set to 0")
    ap.add_argument("--S", action="store_true")
    ap.add_argument("--groups", type=int, default=35)
    ap.add_argument("--save")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    if a.selftest:
        return selftest(a.orbit)
    t0 = time.time()
    tg = Tangent(a.orbit, a.eta_a, a.nc, a.cut)
    b, N, T, nw = tg.b, tg.b.N, tg.T, a.windows
    V = []
    for w in range(nw):
        V.append(tg.window(w * T / nw, (w + 1) * T / nw, a.steps))
        if w in (0, 9):
            print(f"  window {w + 1} of {nw}: {time.time() - t0:.0f} s", flush=True)
    J = np.r_[-np.ones(N), np.ones(N)]
    F = [np.eye(2 * N)]                                                     # P(a, 0)
    for v in V:
        F.append(v @ F[-1])
    print(f"  {nw} windows of degree {a.nc}: {time.time() - t0:.0f} s", flush=True)
    m = np.arange(N)
    rs = ratio(m, m, 0) * np.cosh(0) * np.exp(m * (a.eta_star - a.eta_a)) * (1 + np.exp(-2 * m * a.eta_star)) / (1 + np.exp(-2 * m * a.eta_a))
    rs = np.r_[rs, rs]                                                       # w_star / w_a
    JU = J[:, None] * F[-1]
    Mst = JU * rs[:, None] / rs[None, :]
    ev = np.linalg.eigvals(Mst)
    ev = ev[np.argsort(-np.abs(ev))]
    print("largest multipliers: " + " ".join(f"{abs(e):.5f}" for e in ev[:6]), f"  norm of J U (eta_star) {np.abs(Mst).sum(0).max():.3e}")
    # the time column and the phase row
    C = tg.C
    xe = tg.data(T - 1e-13)
    xe = C.flow(tg.X[-1], T / tg.G, 0.003)
    vel = C.rhs(np.r_[-xe[:C.n1], xe[C.n1:]])
    f0 = C.rhs(tg.X[0])
    i = int(np.argmax(np.abs(f0)))
    comp, node = i // C.n1, i % C.n1
    n = C.n
    vc = np.zeros(2 * N)
    for k in (0, 1):
        co = tg.Cm @ vel[k * C.n1:(k + 1) * C.n1]
        co[np.abs(co) < 1e-12 * np.abs(co).max()] = 0
        vc[k * N:k * N + min(n + 1, N)] = (co * np.cosh(a.eta_star * np.arange(n + 1)))[:N]
    x0 = (C.s[node] - b.sc) / b.h
    psi = np.zeros(2 * N)
    psi[comp * N:(comp + 1) * N] = np.cos(m * np.arccos(x0)) / np.cosh(a.eta_star * m)
    # the cut at degree nc: what the coefficient functions push above it from column j, as entries above nc
    maj = Majorant(a.orbit, a.eta_a, nw)
    E = maj.E
    big = Tangent(a.orbit, a.eta_a, a.nc + 60, a.cut)
    Nb = big.b.N
    hi = np.r_[np.arange(N, Nb), Nb + np.arange(N, Nb)]
    lo = np.r_[np.arange(N), Nb + np.arange(N)]
    gam = 2 * N * 2.0 ** -a.bits
    if a.ratio:
        r_ = np.load(a.ratio)
        nr = int(r_["nc"]) + 1
        col = np.interp(np.arange(N), np.arange(nr), np.maximum.accumulate(r_["ratio"][:nr]))
        cow = np.interp(np.arange(N), np.arange(nr), np.maximum.accumulate(r_["ratio"][nr:]))
        rat = np.r_[col, cow]
    else:
        rat = np.ones(2 * N)
    D = np.zeros((2 * N, 2 * N))
    cutv = np.zeros(2 * N)                                                   # the part outside the polynomials, by column
    # growth of edge data of degree > nc from the time of each window to the end, on the fixed ellipse
    P0 = maj.edge([a.nc + 1], a.eta_a, a.eta_a)
    gr = []
    marks = [0, nw // 4, nw // 2, 3 * nw // 4, nw - max(nw // 10, 1)]
    for w in marks:
        st = max(int((nw - w) * 8), 8)
        gr.append(np.log(maj.run(P0, w * T / nw, T, st, False, E.g1)[0].max()))
    back = np.eye(2 * N)
    kl = [int(v) for v in a.k1.split(",")]
    As, comp_ = {}, {}
    for k1 in kl:
        idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
        Mf = np.zeros((2 * k1 + 3, 2 * k1 + 3))
        Mf[:-1, :-1] = Mst[np.ix_(idx, idx)] - np.eye(2 * k1 + 2)
        Mf[:-1, -1], Mf[-1, :-1] = vc[idx], psi[idx]
        As[k1] = (idx, np.linalg.inv(Mf))
        comp_[k1] = np.zeros((2 * k1 + 3, 2 * k1 + 2))
    gw = nw // a.groups
    Ub = {}
    for w in range(nw - 1, -1, -1):
        Va = np.abs(V[w])
        if (w + 1) % gw == 0:
            Ub[(w + 1) // gw] = back.copy() if a.S else None
        for k1, (idx, A) in As.items():
            L = np.abs(A[:, :-1] @ ((J * rs)[idx, None] * back[idx]))
            comp_[k1] += (8 * gam * L) @ (Va @ (rat[:, None] * np.abs(F[w][:, idx]) / rs[None, idx]))
        D += np.abs(back) @ ((8 * gam) * (Va @ (rat[:, None] * np.abs(F[w]))))
        if w % 5 == 2 or w == nw - 1:
            dn = big.DN(big.data((w + 0.5) * T / nw))[np.ix_(hi, lo)]
            push = np.abs(dn).sum(axis=0)
        cutv += np.exp(np.interp(w, marks, gr)) * (T / nw) * (push @ np.abs(F[w]))
        back = back @ V[w]
    Ds = D * rs[:, None] / rs[None, :]
    cs = cutv / rs
    kap = 2 * np.exp(-m * (a.eta_a - a.eta_star)) * 0.5 * (1 + np.exp(-2 * m * a.eta_star))
    kap[0] = 1.0
    print(f"  relative rounding bound of the columns m <= 300: median "
          f"{np.median((Ds.sum(0) / np.abs(Mst).sum(0))[:min(301, N)]):.1e}, largest {(Ds.sum(0) / np.abs(Mst).sum(0))[:min(301, N)].max():.1e};"
          f"  outside part at m = 250, 300, 350, 400: " + " ".join(f"{cs[k]:.1e}" for k in (250, 300, 350, 400) if k <= a.nc))
    print("  ln growth of edge data of degree n_c on the fixed ellipse, from windows " + str(marks) + ": " + " ".join(f"{g:.1f}" for g in gr))
    eta0 = schedule(a.eta_a, T, E.sc, E.h)[1][0]
    g10 = Ellipse(C.sa, C.sb, eta0).g1
    rows = []
    for k1 in kl:
        idx, A = As[k1]
        AA = np.abs(A)
        cmp_ = comp_[k1].sum(0).max()
        Sn = np.nan
        if a.S and k1 == kl[0]:
            km = np.r_[1.0, 1 + np.exp(-2 * a.eta_star * np.arange(1, k1 + 1))]
            km = np.r_[km, km]
            g = a.groups
            lam = np.zeros(g)
            Us = {b_: np.eye(2 * N)[:, idx] for b_ in range(1, g)}
            comps = {b_: A[:-1, :-1] @ ((J * rs)[idx, None] * Ub[b_][np.ix_(idx, idx)] / rs[None, idx]) for b_ in range(1, g)}
            comps[0] = A[:-1, :-1]
            for c_ in range(g):
                left = (rs[:, None] * F[c_ * gw][:, idx]) / rs[None, idx]
                for b_ in range(g):
                    K = left @ comps[b_]
                    if 1 <= b_ <= c_:
                        if b_ < c_:
                            for w in range((c_ - 1) * gw, c_ * gw):
                                Us[b_] = V[w] @ Us[b_]
                        K = K - rs[:, None] * Us[b_] / rs[None, idx]
                    lam[c_] += np.abs(K).sum(0) @ km
            Sn = lam.max()
            print(f"S as the proof bounds it, degrees <= {k1}: {Sn:.3e} (smallest over the nodes {lam.min():.2e})", flush=True)
        rnd = (AA[:, :-1] @ Ds[np.ix_(idx, idx)]).sum(0)
        out = (AA[:, :-1] @ np.r_[kap[:k1 + 1], kap[:k1 + 1]]).sum() * cs[idx]
        rest = np.ones(2 * N, bool)
        rest[idx] = False
        row = np.abs(Mst[np.ix_(rest, idx)]).sum(0) + Ds[np.ix_(rest, idx)].sum(0)
        edge = maj.edge([k1 + 1], a.eta_star, eta0)
        chi_ = maj.run(edge, 0, T, 560, True, g10)[0].max()
        ksum = 2 * np.exp(-(k1 + 1) * (a.eta_a - a.eta_star)) / (1 - np.exp(-(a.eta_a - a.eta_star)))
        tail = chi_ * ((AA[:, :-1] @ np.r_[kap[:k1 + 1], kap[:k1 + 1]]).sum() + 2 * ksum) + AA[:, -1].sum() * 2 * np.exp(-(k1 + 1) * a.eta_star)
        z = max((rnd + out + row).max(), tail)
        zc = max((comp_[k1].sum(0) + out + row).max(), tail)
        print(f"k1 {k1}: ||A_fin|| {AA.sum(0).max():.2e}  sum |A| kappa {(AA[:, :-1] @ np.r_[kap[:k1 + 1], kap[:k1 + 1]]).sum():.2e}  "
              f"rounding {rnd.max():.2e}  composed {cmp_:.2e}  outside {out.max():.2e}  rows {row.max():.2e}  tail {tail:.2e}  Z1 {z:.2e}"
              f"  (composed {zc:.2e})")
        rows.append([a.label, tg.C.n, a.nc, k1, a.eta_star, a.eta_a, nw, a.steps, a.bits, f"{abs(ev[0]):.4f}", f"{abs(ev[1]):.4f}",
                     f"{abs(ev[2]):.4f}", f"{np.abs(Mst).sum(0).max():.3e}", f"{AA.sum(0).max():.3e}", f"{rnd.max():.3e}", f"{out.max():.3e}",
                     f"{row.max():.3e}", f"{tail:.3e}", f"{z:.3e}", f"{cmp_:.3e}", f"{zc:.3e}", "" if np.isnan(Sn) else f"{Sn:.3e}"])
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new:
                w.writerow("solution,n,n_c,k1,eta_star,eta_a,windows,steps,bits,mu1,mu2,mu3,norm_JU,norm_A,rounding,outside,rows,"
                           "tail,Z1,rounding_composed,Z1_composed,S".split(","))
            w.writerows(rows)
    if a.save:
        np.savez(a.save, M=Mst, Ds=Ds, vc=vc, psi=psi, cs=cs)
    print(f"  {time.time() - t0:.0f} s in all")


if __name__ == "__main__":
    main()
