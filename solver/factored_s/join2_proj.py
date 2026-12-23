"""The two-series join with Theorem A(M)'s truncation (#1128): odd fields keep harmonics |mu| <= M, even fields |nu| <= M + 1,
and every product is projected onto its result's harmonics.

Unknowns z = (p1, c0, m_h, Delta): p1 and m_h odd (M + 1 coefficients each: cos, sin of 1, 3, ..., M), c0 even (M + 2: 1, then
cos, sin of 2, ..., M + 1), 3M + 5 in all. Rows: p, m, c of the horizon series less the centre series at x_l, and the phase
(the sin coefficient of p1's harmonic 1). Products are formed on 2M + 4 half-period points, which is exact, then projected.

The projected form S, with [.] the projection onto the result's harmonics, y = p - m and s = p + m:
    q  = [p p] + [m m] - [y [c s]]/x
    (omega d - (n-1)) B - [q B] = -(n-1),   [B (1 + W)] = 1,   G = (n-1) [c W]
    Ay = [G y],   As = (n-1) [c [W s]],   Gp = (As + Ay)/2,   Gm = (As - Ay)/2
    E1 = x c_x - G
    E3 = x^2 p_x - x [c p_x] + omega x d p - Gp + [c p] - (n/2) [c s]
    E4 = x^2 m_x + x [c m_x] + omega x d m + Gm - [c m] + (n/2) [c s]
Unprojected it is form S. At large n it is the inner model of notes/FIRST_ORDER.md section 1 to O(1/n) (command limit).

    python3 join2_proj.py limit [--M=3,5] [--mutate=q|W|As|G]                  # exit 0; each mutation exits 1
    python3 join2_proj.py series [--M=3,5] [--D=50] [--mutate=q|W|As|G|alias|centre|horizon]
    python3 join2_proj.py jac [--M=3] [--D=50] [--mutate=jac]
    python3 join2_proj.py full --state=STATE.npz [--Ms=9,13,17] [--D=] [--mutate=alias]
    python3 join2_proj.py grid --from=GRIDPOINT.json [--mutate=exact]           # exit 0; the mutation exits 1
    python3 join2_proj.py solve --from=POINT.json --M=3 --D=120 --out=PREFIX [--set=grid] [--walk=1|--plain=1] [--weak=K] [--cap=0.3]
    python3 join2_proj.py ladder --from=A.json [--from2=B.json ... --from5=E.json] [--points=3] --Ds=D1,D2,... --out=PREFIX
    python3 join2_proj.py csv --csv=join2_proj.csv FILE.json ...
    python3 join2_proj.py fit --csv=join2_proj.csv [--set=grid] [--grid=join2_band.csv,join2_m5.csv] [--mutate=target]

STATE.npz and GRIDPOINT.json are in the raw-data repository:
I1098-mac-a/ladder_records/D300/release_ls_h31_D300.0000.npz and I1128-band-sprite/m3a_D50_M3_xl0.7.json.

The grid join of join2_mp.py is this join on the harmonics its M samples hold (no sin M, no even harmonic M + 1) with every
product formed on those M points (command grid: its stored point solves that to its own residual, and not with exact
products). --set=grid solves on the grid's harmonics with exact products, which separates the two differences.

solve and ladder run Newton on the weak directions first (reduced), then plain Newton at 420 bits. --plain=1 is plain
Newton alone, --walk=1 the residual walk F(z) = mu F(z0) of join2_m5.py before it.
A converged point is then perturbed by --perturb (1e-6; 0 skips it) in the scaled variables and solved again.
"""
import csv
import json
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gmpy2
import mpmath as mp
import numpy as np
from gmpy2 import mpfr

import join2_band as jb
import join2_mp as jm


def zeros(*shape):
    return np.full(shape, mpfr(0), dtype=object)


class Space:
    """the harmonics of one parity on the half period: values on N points (S), projection back (A), d/dtheta (D)"""

    def __init__(self, ks, N, drop=0):
        pi = gmpy2.const_pi()
        self.basis = [(k, f) for k in ks for f in (("c",) if k == 0 else ("c", "s"))]
        self.basis = self.basis[:len(self.basis) - drop]
        self.dim = len(self.basis)
        self.S, self.A = zeros(N, self.dim), zeros(self.dim, N)
        self.D = zeros(self.dim, self.dim)
        for j, (k, f) in enumerate(self.basis):
            for i in range(N):
                v = gmpy2.cos(k * i * pi / N) if f == "c" else gmpy2.sin(k * i * pi / N)
                self.S[i, j] = v
                self.A[j, i] = v * (1 if k == 0 or k == N else 2) / N
            if f == "s":
                self.D[j - 1, j] = mpfr(k)
                self.D[j, j - 1] = mpfr(-k)

    def index(self, k, f):
        return self.basis.index((k, f))


class Spaces:
    """kind "theorem": Theorem A(M)'s harmonics. "grid": those M samples hold, so no sin M and no even harmonic M + 1"""

    def __init__(self, M, N=None, kind="theorem"):
        self.M, self.kind = M, kind
        # a binary product reaches harmonic 2M + 2 and is projected onto M + 1 or less: exact for 2 N > 3M + 3
        self.N = (3 * M + 3) // 2 + 1 if N is None else N
        cut = dict(theorem=0, grid=1)[kind]
        self.o = Space(range(1, M + 1, 2), self.N, cut)
        self.e = Space(range(0, M + 2, 2), self.N, 2 * cut)
        self.one = zeros(self.e.dim)
        self.one[0] = mpfr(1)


class Ser:
    """a series' coefficients with tangents, and its values on the product grid"""

    def __init__(self, K, sp, nt):
        self.sp = sp
        self.v, self.t = zeros(K, sp.dim), zeros(K, sp.dim, nt)
        self.g, self.gt = zeros(K, sp.S.shape[0]), zeros(K, sp.S.shape[0], nt)

    def set(self, k, a):
        self.v[k], self.t[k] = a
        self.g[k], self.gt[k] = self.sp.S.dot(a[0]), self.sp.S.dot(a[1])

    def get(self, k):
        return (self.v[k], self.t[k])


def conv(A, B, k, to, lo=0, hi=None, w=None):
    """[sum_{j=lo}^{hi} w_j A_j B_{k-j}] on the harmonics of `to`, as (value, tangent)"""
    hi = k if hi is None else hi
    if hi < lo:
        return (zeros(to.dim), zeros(to.dim, A.t.shape[2]))
    Av, At = A.g[lo:hi + 1], A.gt[lo:hi + 1]
    Bv, Bt = B.g[k - hi:k - lo + 1][::-1], B.gt[k - hi:k - lo + 1][::-1]
    if w is not None:
        wv = np.array([mpfr(w(j)) for j in range(lo, hi + 1)], dtype=object)
        Av, At = Av * wv[:, None], At * wv[:, None, None]
    g = np.einsum("jm,jm->m", Av, Bv)
    gt = np.einsum("jm,jmt->mt", Av, Bt) + np.einsum("jmt,jm->mt", At, Bv)
    return (to.A.dot(g), to.A.dot(gt))


def mult(f, x_space, to):
    """the matrix of a -> [f a] for a field f given on the grid, a on x_space, the result on `to`"""
    return to.A.dot(x_space.S * f[:, None])


def dmult(ft, av, x_space, to):
    """[df a] per tangent column, for the grid tangents ft (N, nt) and the coefficients av"""
    return to.A.dot(ft * x_space.S.dot(av)[:, None])


padd, psub, pscl = jm.padd, jm.psub, jm.pscl


# ---------------------------------------------------------------- horizon series

def horizon(sp, n, a, ks, om, Q0, mut=""):
    """U, V, c (and X = B - 1, W, G) series in t = (1 - x^2)/(1 + a x^2) to order ks, with tangents"""
    o, e = sp.o, sp.e
    nt = Q0[1].shape[1]
    a = mpfr(a)
    K = ks + 3
    h = [1 / (1 + a), (a - 1) / (1 + a), -a / (1 + a)]
    ee = [1 / (1 + a), -2 / (1 + a), 1 / (1 + a)]
    zl = zeros(K)
    zl[0] = mpfr(1)
    for j in range(1, K):
        zl[j] = (-a) ** j - (-a) ** (j - 1)
    if mut == "horizon":
        zl[1] = zl[1] * (1 + mpfr(10) ** -30)
    U, V, cU, WU, dU, dV = (Ser(K, o, nt) for _ in range(6))
    X, W, G, c, q, hc1, hce, VV = (Ser(K, e, nt) for _ in range(8))
    c.set(0, (sp.one, zeros(e.dim, nt)))
    nm1 = mpfr(n - 1)
    Qn = Q0

    def zsum(S, k):
        """sum_{j=1}^{k} zl_j S_{k-j}"""
        w = zl[1:k + 1]
        return (np.einsum("j,jm->m", w, S.v[:k][::-1]), np.einsum("j,jmt->mt", w, S.t[:k][::-1]))

    def omd(sps, x):
        """omega d x, as a pair"""
        v = sps.D.dot(x[0])
        t = om.v * sps.D.dot(x[1])
        t[:, om.io] = t[:, om.io] + v
        return (om.v * v, t)

    for k in range(ks + 1):
        U.set(k, pscl(Qn, mpfr(1) / 2))
        V.set(k, pscl(Qn, -mpfr(1) / 2))
        cU.set(k, conv(c, U, k, o))
        VV.set(k, conv(V, V, k, e))
        zVV = VV.get(k) if k == 0 else padd(VV.get(k), zsum(VV, k))
        q.set(k, psub(pscl(padd(conv(U, U, k, e), zVV), mpfr(1) / 2), conv(V, cU, k, e)))
        # X_k: (omega d - (n-1) - [q_0 .]) X_k = q_k + [sum_{j>=1} q_j X_{k-j}]
        rhs = padd(q.get(k), conv(q, X, k, e, 1, k))
        if k == 0:
            Ai = jm.solve_mat(om.v * e.D - nm1 * np.eye(e.dim, dtype=object) - mult(q.g[0], e, e),
                              np.eye(e.dim, dtype=object) + zeros(e.dim, e.dim))
        xv = Ai.dot(rhs[0])
        d = -dmult(q.gt[0], xv, e, e)
        d[:, om.io] = d[:, om.io] + e.D.dot(xv)
        X.set(k, (xv, Ai.dot(rhs[1] - d)))
        # W_k: (1 + [X_0 .]) W_k = -X_k - [sum_{j>=1} X_j W_{k-j}]
        rhs = pscl(padd(X.get(k), conv(X, W, k, e, 1, k)), -1)
        if k == 0:
            Bi = jm.solve_mat(np.eye(e.dim, dtype=object) + mult(X.g[0], e, e),
                              np.eye(e.dim, dtype=object) + zeros(e.dim, e.dim))
        wv = Bi.dot(rhs[0])
        W.set(k, (wv, Bi.dot(rhs[1] - dmult(X.gt[0], wv, e, e))))
        G.set(k, pscl(conv(c, W, k, e), nm1))
        # c_{k+1}: h_0 (k+1) c_{k+1} = -G_k/2 - sum_{i=1}^{min(k,2)} h_i (k-i+1) c_{k-i+1}
        s = pscl(G.get(k), -mpfr(1) / 2)
        for i in range(1, min(k, 2) + 1):
            s = psub(s, pscl(c.get(k - i + 1), h[i] * (k - i + 1)))
        c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))
        # hc1 = h (c - 1), hce = h c - e at order k + 1
        j = k + 1
        t1 = pscl(c.get(j), h[0])
        t2 = pscl(c.get(j), h[0])
        for i in (1, 2):
            if j - i >= 0:
                t2 = padd(t2, pscl(c.get(j - i), h[i]))
                if j - i >= 1:
                    t1 = padd(t1, pscl(c.get(j - i), h[i]))
        hc1.set(j, t1)
        hce.set(j, (t2[0] - (ee[j] if j < 3 else 0) * sp.one, t2[1]))
        # the two equations' sum at order k with the provisional U_k, V_k
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        t1 = pscl(padd(conv(hc1, dU, k, o, 1, k), conv(hce, dV, k, o, 1, k)), 2)
        zV = V.get(k) if k == 0 else padd(V.get(k), zsum(V, k))
        WU.set(k, conv(W, U, k, o))
        r = padd(padd(t1, omd(o, padd(U.get(k), zV))), zV)
        r = psub(r, padd(conv(G, V, k, o), pscl(padd(conv(c, WU, k, o), cU.get(k)), nm1)))
        # P_k: (omega d + [(2k c_1/(1+a) - G_0) .] + k - (n/2 - 1)) P_k = -r
        c1, G0 = c.get(1), G.get(0)
        dk = psub(pscl(c1, 2 * k / (1 + a)), G0)
        Lm = om.v * o.D + mult(e.S.dot(dk[0]), o, o) + (k - (mpfr(n) / 2 - 1)) * (np.eye(o.dim, dtype=object) + zeros(o.dim, o.dim))
        Li = jm.solve_mat(Lm, np.eye(o.dim, dtype=object) + zeros(o.dim, o.dim))
        Pv = Li.dot(-r[0])
        # L dP = -dr - (dL) P
        d = dmult(e.S.dot(dk[1]), Pv, o, o)
        d[:, om.io] = d[:, om.io] + o.D.dot(Pv)
        P = (Pv, Li.dot(-r[1] - d))
        U.set(k, padd(U.get(k), pscl(P, mpfr(1) / 2)))
        V.set(k, padd(V.get(k), pscl(P, mpfr(1) / 2)))
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        cU.set(k, conv(c, U, k, o))
        VV.set(k, conv(V, V, k, e))
        WU.set(k, conv(W, U, k, o))
        # Q_{k+1} from the sum's difference partner with U_{k+1} = V_{k+1} = 0
        none = (zeros(o.dim), zeros(o.dim, nt))
        dU.set(k, none)
        dV.set(k, none)
        s = none
        for i in range(0, min(k, 2) + 1):
            m = k - i
            s = padd(s, pscl(psub(dU.get(m), conv(c, dV, m, o)), h[i]))
        A0 = psub(padd(pscl(s, -2), omd(o, U.get(k))), conv(G, V, k, o))
        Qn = pscl(A0, 1 / (2 * h[0] * (k + 1)))
    return U, V, c, X, W, G


# ---------------------------------------------------------------- centre series

def centre(sp, n, K, om, p1, c0, mut=""):
    """p = p1 x + ..., m = -p1 x + ..., c = c0 + ...: (p, m, c, B) series in x"""
    o, e = sp.o, sp.e
    nt = p1[1].shape[1]
    nm1 = mpfr(n - 1)
    nh = mpfr(n) / 2
    pp, mm, ss, yy, cs, Ws = (Ser(K + 2, o, nt) for _ in range(6))
    cc, bb, ia, W, G, q = (Ser(K + 2, e, nt) for _ in range(6))
    unit = (sp.one, zeros(e.dim, nt))
    bb.set(0, unit)
    ia.set(0, unit)
    cc.set(0, c0)
    pp.set(1, p1)
    mm.set(1, pscl(p1, -1))
    yy.set(1, pscl(p1, 2))
    I_o = np.eye(o.dim, dtype=object) + zeros(o.dim, o.dim)
    Am = om.v * e.D - nm1 * (np.eye(e.dim, dtype=object) + zeros(e.dim, e.dim))
    Ai = jm.solve_mat(Am, np.eye(e.dim, dtype=object) + zeros(e.dim, e.dim))
    dAi = -Ai.dot(e.D).dot(Ai)
    C0 = mult(cc.g[0], o, o)
    C0i = jm.solve_mat(C0, I_o)
    sg = -1 if mut == "centre" else 1

    def omd(x):
        v = o.D.dot(x[0])
        t = om.v * o.D.dot(x[1])
        t[:, om.io] = t[:, om.io] + v
        return (om.v * v, t)

    def c0inv(x):
        """[c_0 .]^-1 x with tangents"""
        v = C0i.dot(x[0])
        return (v, C0i.dot(x[1] - dmult(cc.gt[0], v, o, o)))

    for k in range(2, K + 1):
        dp, dm = omd(pp.get(k - 1)), omd(mm.get(k - 1))
        s1p = conv(cc, pp, k, o, 1, k - 1, lambda j: k - j)
        s1m = conv(cc, mm, k, o, 1, k - 1, lambda j: k - j)
        cp, cm = conv(cc, pp, k, o), conv(cc, mm, k, o)  # p_k, m_k still zero
        csk = padd(cp, cm)
        Ws.set(k, conv(W, ss, k, o))  # final: W_0 = 0 and s_0 = s_1 = 0
        As = pscl(conv(cc, Ws, k, o), nm1)
        Ay = conv(G, yy, k, o)
        Gp, Gm = pscl(padd(As, Ay), mpfr(1) / 2), pscl(psub(As, Ay), mpfr(1) / 2)
        r3 = padd(psub(padd(dp, psub(pscl(pp.get(k - 1), k - 1), s1p)), Gp), psub(cp, pscl(csk, nh)))
        r4 = padd(padd(dm, padd(pscl(mm.get(k - 1), k - 1), s1m)), padd(Gm, psub(pscl(csk, nh), cm)))
        mu11, mu12, mu21, mu22 = 1 - k - nh, -nh, nh, k - 1 + nh
        det = -(k - 1) * (k - 1 + mpfr(n))
        pp.set(k, c0inv(pscl(psub(pscl(r4, mu12), pscl(r3, mu22)), sg / det)))
        mm.set(k, c0inv(pscl(psub(pscl(r3, mu21), pscl(r4, mu11)), 1 / det)))
        ss.set(k, padd(pp.get(k), mm.get(k)))
        yy.set(k, psub(pp.get(k), mm.get(k)))
        cs.set(k, conv(cc, ss, k, o))
        q.set(k, psub(padd(conv(pp, pp, k, e), conv(mm, mm, k, e)), conv(yy, cs, k + 1, e, 1, k - 1)))
        s = conv(q, bb, k, e, 1, k)
        bt = Ai.dot(s[1])
        bt[:, om.io] = bt[:, om.io] + dAi.dot(s[0])
        bb.set(k, (Ai.dot(s[0]), bt))
        ia.set(k, pscl(conv(bb, ia, k, e, 1, k), -1))
        W.set(k, ia.get(k))
        cc.set(k, pscl(conv(cc, W, k, e, 0, k - 1), nm1 / k))
        G.set(k, pscl(cc.get(k), k))
    return pp, mm, cc, bb


def series_at(S, x, ks, deriv=False):
    """sum_{k<=ks} S_k x^k (deriv: its x derivative) as a pair"""
    pw = np.empty(ks + 1, dtype=object)
    pw[0] = mpfr(1)
    for k in range(1, ks + 1):
        pw[k] = pw[k - 1] * x
    if deriv:
        pw = np.array([mpfr(0)] + [k * pw[k - 1] for k in range(1, ks + 1)], dtype=object)
    return (np.einsum("j,jm->m", pw, S.v[:ks + 1]), np.einsum("j,jmt->mt", pw, S.t[:ks + 1]))


# ---------------------------------------------------------------- the join

class Join:
    """the projected two-series join at one D: rows(z) gives F and the exact Jacobian"""

    def __init__(self, D, M, xl="0.7", ks=None, K=300, a=0, N=None, kind="theorem"):
        self.D, self.M, self.n = D, M, mpfr(D) - 2
        self.sp = Spaces(M, N, kind)
        self.xl, self.K, self.a = mpfr(xl), K, mpfr(a)
        self.ks = jb.order_ks(D) if ks is None else ks
        self.tp = 2 * gmpy2.const_pi()
        self.tl = (1 - self.xl ** 2) / (1 + self.a * self.xl ** 2)
        no, ne = self.sp.o.dim, self.sp.e.dim
        self.no, self.ne = no, ne
        self.n_z = 2 * no + ne + 1  # as many rows as unknowns
        self.phase = self.sp.o.index(1, "s")
        self.mut = ""
        self.last = {}

    def split(self, z):
        no, ne = self.no, self.ne
        return z[:no], z[no:no + ne], z[no + ne:2 * no + ne], z[2 * no + ne]

    def series(self, z, jac):
        no, ne = self.no, self.ne
        p1, c0, mh, Dl = self.split(z)
        om_v = self.tp / Dl
        ntH, ntC = (no + 1, no + ne + 1) if jac else (1, 1)
        ioH, ioC = (no, no + ne) if jac else (0, 0)
        Q0t, p1t, c0t = zeros(no, ntH), zeros(no, ntC), zeros(ne, ntC)
        if jac:
            for i in range(no):
                Q0t[i, i] = mpfr(2)
                p1t[i, i] = mpfr(1)
            for i in range(ne):
                c0t[i, no + i] = mpfr(1)
        H = horizon(self.sp, self.n, self.a, self.ks, jm.Om(om_v, ioH), (2 * mh, Q0t), mut=self.mut)
        C = centre(self.sp, self.n, self.K, jm.Om(om_v, ioC), (p1, p1t), (c0, c0t), mut=self.mut)
        return H, C, om_v

    def rows(self, z, jac=True):
        no, ne, xl = self.no, self.ne, self.xl
        H, C, om_v = self.series(z, jac)
        U, V, c = H[:3]
        Uh, Vh, ch = (series_at(S, self.tl, self.ks) for S in (U, V, c))
        ph = pscl(padd(Uh, pscl(Vh, xl)), mpfr(1) / 2)
        mhh = pscl(psub(Uh, pscl(Vh, xl)), mpfr(1) / 2)
        pc, mc, cc_ = (series_at(S, xl, self.K) for S in C[:3])
        self.last = dict(tail=[float(max(abs(x) for x in S.v[self.ks]) * self.tl ** self.ks) for S in (U, V, c)],
                         tailc=[float(max(abs(x) for x in S.v[self.K]) * xl ** self.K) for S in C[:3]])
        Fv = np.concatenate([ph[0] - pc[0], mhh[0] - mc[0], ch[0] - cc_[0], [self.split(z)[0][self.phase]]])
        if not jac:
            return Fv, None
        J = zeros(len(Fv), self.n_z)
        dwdD = -om_v / self.split(z)[3]
        r0 = 0
        for h, cn in ((ph, pc), (mhh, mc), (ch, cc_)):
            r1 = r0 + len(h[0])
            J[r0:r1, 0:no + ne] = -cn[1][:, 0:no + ne]
            J[r0:r1, no + ne:2 * no + ne] = h[1][:, 0:no]
            J[r0:r1, 2 * no + ne] = (h[1][:, no] - cn[1][:, no + ne]) * dwdD
            r0 = r1
        J[r0, self.phase] = mpfr(1)
        if self.mut == "jac":
            J[:, -1] = -J[:, -1]
        return Fv, J


def scale_vectors(n, no, ne):
    """as join2_mp.scale_vectors: unknowns sqrt(n) p1, n (c0 - 1), sqrt(n) m_h, Delta; rows sqrt(n) (p, m), n c, 1"""
    sn = gmpy2.sqrt(mpfr(n))
    R = np.array([sn] * (2 * no) + [mpfr(n)] * ne + [mpfr(1)], dtype=object)
    C = np.array([1 / sn] * no + [1 / mpfr(n)] * ne + [1 / sn] * no + [mpfr(1)], dtype=object)
    return R, C


def to_scaled(z, n, no, ne):
    _, C = scale_vectors(n, no, ne)
    u = z + zeros(len(z))
    u[no] = u[no] - 1
    return u / C


def from_scaled(y, n, no, ne):
    _, C = scale_vectors(n, no, ne)
    z = y * C
    z[no] = z[no] + 1
    return z


# ---------------------------------------------------------------- the projected equations at a point

def eq_proj(sp, p, m, c, px, mx, cx, x, om, n, mut=""):
    """(E1, E3, E4, q, G, B) of the projected form S at one x, coefficients in and out; mut leaves one product unprojected"""
    o, e = sp.o, sp.e
    fine = Spaces(sp.M, 8 * sp.M + 16)
    fo, fe = fine.o.S, fine.e.S
    s, y = p + m, p - m
    n = mpfr(n)

    def oo(a, b):
        return conv_grid(sp, a, o, b, o, e)

    def eo(a, b):
        return conv_grid(sp, a, e, b, o, o)

    def ee(a, b):
        return conv_grid(sp, a, e, b, e, e)

    if mut == "q":  # c p and c m not projected before y multiplies them
        q = oo(p, p) + oo(m, m) - fine.e.A.dot(fo.dot(y) * fe.dot(c) * fo.dot(s)) / x
    else:
        q = oo(p, p) + oo(m, m) - oo(y, eo(c, s)) / x
    I = np.eye(e.dim, dtype=object) + zeros(e.dim, e.dim)
    B = jm.solve_mat(om * e.D - (n - 1) * I - mult(e.S.dot(q), e, e), (-(n - 1) * sp.one)[:, None])[:, 0]
    if mut == "W":  # 1/B - 1 formed pointwise
        w = 1 / fe.dot(B) - 1
        G = (n - 1) * fine.e.A.dot(fe.dot(c) * w)
    else:
        W = jm.solve_mat(mult(e.S.dot(B), e, e), sp.one[:, None])[:, 0] - sp.one
        G = (n - 1) * ee(c, W)
    if mut == "G":  # c W not projected before y multiplies it
        Ay = (n - 1) * fine.o.A.dot(fe.dot(c) * fe.dot(W) * fo.dot(y))
    else:
        Ay = eo(G, y)
    if mut == "As":  # W s not projected before c multiplies it
        As = (n - 1) * fine.o.A.dot(fe.dot(c) * fe.dot(W) * fo.dot(s))
    elif mut == "W":
        As = (n - 1) * eo(c, fine.o.A.dot(w * fo.dot(s)))
    else:
        As = (n - 1) * eo(c, eo(W, s))
    Gp, Gm = (As + Ay) / 2, (As - Ay) / 2
    cs = eo(c, s)
    E1 = x * cx - G
    E3 = x * x * px - x * eo(c, px) + om * x * o.D.dot(p) - Gp + eo(c, p) - n / 2 * cs
    E4 = x * x * mx + x * eo(c, mx) + om * x * o.D.dot(m) + Gm - eo(c, m) + n / 2 * cs
    return E1, E3, E4, q, G, B


def conv_grid(sp, f, fs, g, gs, to):
    """[f g] of two fields given by coefficients on fs and gs"""
    return to.A.dot(fs.S.dot(f) * gs.S.dot(g))



# ---------------------------------------------------------------- step 1: the limit of the projected equations

class Inner:
    """the inner model of notes/FIRST_ORDER.md section 1 with every product projected, by its own sampling in mpmath: fields are
    {(k, 'c' or 's'): coefficient}; no code shared with Space, conv or eq_proj"""

    L = 96

    def __init__(self, M):
        self.odd = [(k, f) for k in range(1, M + 1, 2) for f in "cs"]
        self.even = [(0, "c")] + [(k, f) for k in range(2, M + 2, 2) for f in "cs"]
        self.th = [2 * mp.pi * i / self.L for i in range(self.L)]
        self.tab = {(k, f): [(mp.cos if f == "c" else mp.sin)(k * t) for t in self.th] for k, f in self.odd + self.even}

    def val(self, a):
        return [mp.fsum(c * self.tab[b][i] for b, c in a.items()) for i in range(self.L)]

    def proj(self, v, to):
        return {b: mp.fsum(x * y for x, y in zip(v, self.tab[b])) * (1 if b[0] == 0 else 2) / self.L for b in to}

    def mul(self, a, b, to):
        return self.proj([x * y for x, y in zip(self.val(a), self.val(b))], to)

    def d(self, a):
        return {(k, f): (k * a[(k, "s")] if f == "c" else -k * a[(k, "c")]) if k else mp.mpf(0) for k, f in a}

    @staticmethod
    def comb(*terms):
        out = {}
        for c, a in terms:
            for b, v in a.items():
                out[b] = out.get(b, 0) + c * v
        return out

    def onshell(self, y, sg, c, xi, om, eps):
        """y', sigma', c' solving the model at one point to O(eps^2), and E, Psi"""
        o, e, comb, mul = self.odd, self.even, self.comb, self.mul
        E = comb((mp.mpf(1) / 2, mul(y, y, e)))
        cE = mul(c, E, e)
        y0 = comb((1 / xi ** 2, mul(c, sg, o)), (-om / xi, self.d(y)))
        s0 = comb((1 / xi, mul(c, y0, o)), (1 / xi ** 2, mul(cE, y, o)), (-1 / xi ** 2, mul(c, y, o)), (-om / xi, self.d(sg)))
        br = comb((1, sg), (-xi, s0), (-1, mul(E, sg, o)))
        y1 = comb((1, y0), (-eps / xi ** 2, mul(c, br, o)))
        Ps = comb((mp.mpf(1) / 2, mul(sg, sg, e)), (-xi, mul(y, y1, e)))
        G = comb((1, cE), (eps, mul(c, Ps, e)))
        s1 = comb((1 / xi, mul(c, y1, o)), (1 / xi ** 2, mul(G, y, o)), (-1 / xi ** 2, mul(c, y, o)), (-om / xi, self.d(sg)))
        return y1, s1, comb((1 / xi, G)), E, cE, G


def limit(o):
    jm.setprec(300)
    mut = o.get("mutate", "")
    ok = True
    for M in [int(x) for x in o.get("M", "3,5").split(",")]:
        sp, inn = Spaces(M), Inner(M)
        rng = np.random.RandomState(1128 + M)

        def rand(basis):
            return {b: mp.mpf(int(rng.randint(-10 ** 9, 10 ** 9))) / 10 ** 9 / (1 + b[0]) for b in basis}

        y, sg, c = rand(inn.odd), rand(inn.odd), rand(inn.even)
        c[(0, "c")] += 1
        xi, om = mp.mpf("0.37"), mp.mpf("3.9")

        def vec(a, space):
            return np.array([jm.to_fr(a[b]) for b in space.basis], dtype=object)

        res = {}
        ns = [10 ** 6, 10 ** 8, 10 ** 10]
        for n in ns:
            y1, s1, c1, E, cE, G = inn.onshell(y, sg, c, xi, om, mp.mpf(1) / n)
            sn = mp.sqrt(n)
            comb = inn.comb
            h = mp.mpf(1) / 2
            p = comb((h, y), (h / sn, sg))
            m = comb((-h, y), (h / sn, sg))
            px = comb((h / sn, y1), (h / n, s1))
            mx = comb((-h / sn, y1), (h / n, s1))
            fr = jm.to_fr
            E1, E3, E4, q, Gf, B = eq_proj(sp, vec(p, sp.o), vec(m, sp.o), vec(c, sp.e), vec(px, sp.o), vec(mx, sp.o),
                                           vec(comb((1 / sn, c1)), sp.e), fr(sn * xi), fr(om), n, mut)
            q_in = comb((1, E), (h / n, inn.mul(sg, sg, inn.even)),
                        (-1 / (n * xi), inn.mul(y, inn.mul(c, sg, inn.odd), inn.even)))
            res[n] = dict(y_eq=max(abs(v) for v in (E3 - E4) / fr(sn)), sigma_eq=max(abs(v) for v in E3 + E4),
                          c_eq=max(abs(v) for v in E1), q=max(abs(v) for v in q - vec(q_in, sp.e)),
                          G=max(abs(v) for v in Gf - vec(G, sp.e)))
        print("M %d, products projected, mutate %s: |form S - inner model| at n = 1e6, 1e8, 1e10" % (M, mut or "none"))
        for key in ("q", "y_eq", "sigma_eq", "c_eq", "G"):
            r = [res[n][key] for n in ns]
            if key == "q":
                good = max(r) < mpfr("1e-70")
                note = "identity at every n"
            else:
                rat = [float(r[i + 1] / r[i]) for i in range(2)]
                good = all(0.3e-4 < x < 3e-4 for x in rat)
                note = "ratios %.3e %.3e (n^-2: 1e-4)" % tuple(rat)
            ok &= good
            print("  %-8s %.3e %.3e %.3e  %s  %s" % (key, r[0], r[1], r[2], note, "ok" if good else "FAIL"))
    print("limit:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


# ---------------------------------------------------------------- checks of the built join

def synth_z(sp, n, Dl="1.62"):
    """a smooth z near the solution's size: for the checks, not a solution"""
    no, ne = sp.o.dim, sp.e.dim
    n = mpfr(n)
    sn = gmpy2.sqrt(n)
    rng = np.random.RandomState(1128)

    def small(basis, lead):
        return np.array([mpfr(int(rng.randint(-1000, 1000))) / 1000 * lead / mpfr(8) ** k for k, _ in basis], dtype=object)

    p1 = small(sp.o.basis, mpfr("0.3") / sn)
    p1[sp.o.index(1, "c")] = mpfr("2.7") / sn
    p1[sp.o.index(1, "s")] = mpfr(0)
    c0 = small(sp.e.basis, mpfr("0.3") / n)
    c0[0] = 1 - mpfr("3.7") / n
    mh = small(sp.o.basis, mpfr("0.5") / sn)
    return np.concatenate([p1, c0, mh, [mpfr(Dl)]])


def series_check(o):
    """the recurrences' series against the projected equations at one x inside each series' disc"""
    jm.setprec(420)
    mut = o.get("mutate", "")
    D = float(o.get("D", 50))
    ok = True
    for M in [int(x) for x in o.get("M", "3,5").split(",")]:
        Jn = Join(D, M, ks=200, K=300, N=M + 1 if mut == "alias" else None)
        Jn.mut = mut if mut in ("centre", "horizon") else ""
        sp = Spaces(M)
        z = synth_z(sp, D - 2)
        (U, V, c, X, W, G), (pp, mm, cc, bb), om = Jn.series(z, False)
        eq_mut = mut if mut in ("q", "W", "As", "G") else ""
        worst = {}
        # centre
        x = mpfr("0.4")
        v = lambda S, d=False: series_at(S, x, Jn.K, d)[0]
        E1, E3, E4, q, Gf, B = eq_proj(sp, v(pp), v(mm), v(cc), v(pp, True), v(mm, True), v(cc, True), x, om, Jn.n, eq_mut)
        worst["centre"] = max(jm.maxabs(E1), jm.maxabs(E3), jm.maxabs(E4), jm.maxabs(B - v(bb)))
        # horizon
        x = mpfr("0.85")
        t = (1 - x * x) / (1 + Jn.a * x * x)
        tx = -2 * x * (1 + Jn.a) / (1 + Jn.a * x * x) ** 2
        h = lambda S, d=False: series_at(S, t, Jn.ks, d)[0]
        p, m = (h(U) + x * h(V)) / 2, (h(U) - x * h(V)) / 2
        px = (h(U, True) * tx + h(V) + x * h(V, True) * tx) / 2
        mx = (h(U, True) * tx - h(V) - x * h(V, True) * tx) / 2
        E1, E3, E4, q, Gf, B = eq_proj(sp, p, m, h(c), px, mx, h(c, True) * tx, x, om, Jn.n, eq_mut)
        worst["horizon"] = max(jm.maxabs(E1), jm.maxabs(E3), jm.maxabs(E4), jm.maxabs(B - sp.one - h(X)),
                               jm.maxabs(Gf - h(G)))
        good = all(w < mpfr("1e-60") for w in worst.values())
        ok &= good
        print("series D %g M %d mutate %s: max residual of the projected equations, centre x 0.4 %.3e, horizon x 0.85 %.3e  %s"
              % (D, M, mut or "none", worst["centre"], worst["horizon"], "ok" if good else "FAIL"))
    print("series:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def jac_check(o):
    jm.setprec(420)
    mut = o.get("mutate", "")
    D = float(o.get("D", 50))
    ok = True
    for M in [int(x) for x in o.get("M", "3").split(",")]:
        Jn = Join(D, M, K=220, kind=o.get("set", "theorem"))
        Jn.mut = mut
        z = synth_z(Jn.sp, D - 2)
        F, J = Jn.rows(z)
        eps = mpfr(2) ** -150
        worst = mpfr(0)
        for j in range(Jn.n_z):
            zp, zm = z + zeros(Jn.n_z), z + zeros(Jn.n_z)
            zp[j] += eps
            zm[j] -= eps
            col = (Jn.rows(zp, jac=False)[0] - Jn.rows(zm, jac=False)[0]) / (2 * eps)
            size = max(jm.maxabs(col), mpfr("1e-30"))
            worst = max(worst, jm.maxabs(J[:, j] - col) / size)
        good = worst < mpfr("1e-60")
        ok &= good
        print("jac D %g M %d mutate %s: worst column of %d, relative to central differences %.3e  %s"
              % (D, M, mut or "none", Jn.n_z, worst, "ok" if good else "FAIL"))
    print("jac:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def field(space, a, t):
    """the value at theta = t of the coefficients a on `space`"""
    return sum((x * (gmpy2.cos if f == "c" else gmpy2.sin)(k * t) for x, (k, f) in zip(a, space.basis)), mpfr(0))


def coeffs(vals, space):
    """coefficients of the values at i pi/M0 (M0 = len) on the harmonics of `space` those samples hold (its Nyquist sine is 0)"""
    M0 = len(vals)
    pi = gmpy2.const_pi()
    top = max(k for k, _ in space.basis)
    odd = space.basis[0][0] % 2 == 1
    ks = range(1, M0 + 1, 2) if odd else range(0, M0 + 1, 2)
    basis = [(k, f) for k in ks for f in (("c",) if k == 0 or k == M0 else ("c", "s"))]
    S = np.array([[(gmpy2.cos if f == "c" else gmpy2.sin)(k * i * pi / M0) for k, f in basis] for i in range(M0)], dtype=object)
    a = jm.solve_mat(S, np.array(vals, dtype=object)[:, None])[:, 0]
    all_c = dict(zip(basis, a))
    return np.array([all_c.get(b, mpfr(0)) for b in space.basis], dtype=object), {
        k: float(max(abs(v) for (kk, _), v in all_c.items() if kk == k)) for k in ks if k > top}


def full_check(o):
    """a stored state's harmonics <= M through the projected join and through the unprojected grid join on 33 samples: the two
    F differ by the products' harmonics above M, so by the size of what the state holds above M"""
    jm.setprec(420)
    mut = o.get("mutate", "")
    mt, z, _ = jm.load_state(o["state"])
    D = float(o.get("D", mt["D"]))
    M0 = int(mt["M"])
    Mg = int(o.get("Mg", 33))
    ok = True
    for M in [int(x) for x in o.get("Ms", "9,13,17").split(",")]:
        Jn = Join(D, M, K=220, N=M + 1 if mut == "alias" else None)
        sp = Spaces(M)
        parts, dropped = [], []
        for blk, space in ((z[:M0], sp.o), (z[M0:2 * M0], sp.e), (z[2 * M0:3 * M0], sp.o)):
            a, rest = coeffs(blk, space)
            parts.append(a)
            dropped.append(max(rest.values(), default=0.0))
        zp = np.concatenate(parts + [z[-1:]])
        F, _ = Jn.rows(zp, jac=False)
        pi = gmpy2.const_pi()
        half = lambda a, space: np.array([field(space, a, i * pi / Mg) for i in range(Mg)], dtype=object)
        zg = np.concatenate([half(parts[0], sp.o), half(parts[1], sp.e), half(parts[2], sp.o), z[-1:]])
        Jg = jm.Join(D, Mg, ks=Jn.ks, K=Jn.K, a=0)
        Fg, _ = Jg.rows(zg, jac=False)
        no, ne = sp.o.dim, sp.e.dim
        diff = []
        for b, (space, a, g) in enumerate(((sp.o, F[:no], Fg[:Mg]), (sp.o, F[no:2 * no], Fg[Mg:2 * Mg]),
                                           (sp.e, F[2 * no:2 * no + ne], Fg[2 * Mg:3 * Mg]))):
            diff.append(float(jm.maxabs(coeffs(g, space)[0] - a)))
        drop = max(dropped)
        good = max(diff) < 0.2 * drop
        ok &= good
        print("full D %g M %d against %d samples, mutate %s: |F_proj - F_grid| p %.3e m %.3e c %.3e; state above M %.3e, ratio %.3f (bar 0.2)  %s"
              % (D, M, Mg, mut or "none", diff[0], diff[1], diff[2], drop, max(diff) / drop, "ok" if good else "FAIL"))
    print("full:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


# ---------------------------------------------------------------- solving

ZERO = {3: ("3.88177304249", "9.88625104871", "2.7264759"), 5: ("3.81918674582", "10.4023895719", "2.7185792")}
LOG = None


def log(msg):
    print(msg, flush=True)
    if LOG:
        LOG.write(msg + "\n")
        LOG.flush()


def load_point(path, M=None, kind="theorem"):
    """(scaled z, its D, M) from a projected record or a grid join's (samples -> coefficients), on the harmonics of `kind`;
    harmonics the record lacks are zero, ones `kind` lacks are dropped"""
    d = json.load(open(path))
    z = np.array([mpfr(x) for x in d["z"]], dtype=object)
    m = int(d["M"])
    M = m if M is None else M
    was = Spaces(m, kind=d.get("set", "theorem") if d.get("projected") else "theorem")
    now = Spaces(M, kind=kind)
    if not d.get("projected"):
        z = np.concatenate([coeffs(z[:m], was.o)[0], coeffs(z[m:2 * m], was.e)[0], coeffs(z[2 * m:3 * m], was.o)[0], z[-1:]])
    blocks, i = [], 0
    for a, b in ((was.o, now.o), (was.e, now.e), (was.o, now.o)):
        have = dict(zip(a.basis, z[i:i + a.dim]))
        blocks.append(np.array([have.get(h, mpfr(0)) for h in b.basis], dtype=object))
        i += a.dim
    z = np.concatenate(blocks + [z[-1:]])
    return to_scaled(z, mpfr(float(d["D"])) - 2, now.o.dim, now.e.dim), float(d["D"]), M


def newton(Jn, z, tol, it_max=30):
    z, steps, rec = jm.newton(Jn, z, tol, it_max=it_max, log=log)
    F, _ = Jn.rows(z, jac=False)
    return z, jm.maxabs(F), rec


def reduced(Jn, z, weak, it_max, first=3, cap=0.3):
    """damped Newton on the weak directions of the scaled J, with the strong equations solved at every trial point
    (a Lyapunov-Schmidt reduction). weak = 0 takes the singular values below 1e-3 of the largest. No step on the weak
    directions is longer than cap. A step is accepted
    when the next simplified correction is shorter (Deuflhard's natural monotonicity test). A few plain Newton steps and a first
    strong correction come before."""
    n = Jn.n
    R, C = scale_vectors(n, Jn.no, Jn.ne)
    L = len(z)

    def ev(y, jac=False):
        F, J = Jn.rows(from_scaled(y, n, Jn.no, Jn.ne), jac=jac)
        return R * F, J * R[:, None] * C[None, :] if jac else None

    def norm(v):
        return gmpy2.sqrt(sum(x * x for x in v))

    def correct(y, Vs, Us, A, tol):
        """chord steps in the strong directions until the strong rows are below tol"""
        last = None
        for i in range(12):
            F, _ = ev(y)
            r = Us.T.dot(F)
            size = jm.maxabs(r)
            if size < tol:
                return y, F, i, True
            if last is not None and size > last / 3:
                _, J = ev(y, jac=True)
                A = Us.T.dot(J).dot(Vs)
            last = size
            y = y - Vs.dot(jm.solve_mat(A, r[:, None])[:, 0])
        return y, F, 12, False

    z, _, _ = jm.newton(Jn, z, mpfr("1e-50"), it_max=first, log=log)
    y = to_scaled(z, n, Jn.no, Jn.ne)
    lam = mpfr("0.5")
    for it in range(it_max):
        F, J = ev(y, jac=True)
        S, Vt, U = jm.svd(J)
        V = np.array([[mpfr(str(Vt[i, j])) for i in range(L)] for j in range(L)], dtype=object)
        U = np.array([[mpfr(str(U[i, j])) for j in range(L)] for i in range(L)], dtype=object)
        k = weak or sum(1 for i in range(L) if S[i] < S[0] / 1000)
        Vs, Vw, Us, Uw = V[:, :L - k], V[:, L - k:], U[:, :L - k], U[:, L - k:]
        if it == 0:
            y, _, evals, ok = correct(y, Vs, Us, Us.T.dot(J).dot(Vs), mpfr("1e-24"))
            log("  reduced: strong rows solved %s after %d evaluations" % (ok, evals))
            F, J = ev(y, jac=True)
        Ass, Asw = Us.T.dot(J).dot(Vs), Us.T.dot(J).dot(Vw)
        Sg = Uw.T.dot(J).dot(Vw) - Uw.T.dot(J).dot(Vs).dot(jm.solve_mat(Ass, Asw))
        g = Uw.T.dot(F)
        d = -jm.solve_mat(Sg, g[:, None])[:, 0]
        nd = norm(d)
        tol = min(mpfr("1e-24"), max(jm.maxabs(g) * mpfr("1e-6"), mpfr("1e-55")))
        lam = min(mpfr(1), 2 * lam, mpfr(cap) / nd)
        while lam > mpfr("1e-6"):
            dw = d * lam
            yt = y + Vw.dot(dw) - Vs.dot(jm.solve_mat(Ass, Asw.dot(dw)[:, None])[:, 0])
            yt, Ft, evals, ok = correct(yt, Vs, Us, Ass, tol)
            theta = norm(jm.solve_mat(Sg, Uw.T.dot(Ft)[:, None])[:, 0]) / nd
            if ok and theta < 1 - lam / 4:
                break
            lam /= 2
        log("  reduced %d: weak %d |g| %.3e |d| %.3e lam %.2e theta %.3f corrections %d Delta %s sigma %s  %s" % (
            it, k, float(jm.maxabs(g)), float(nd), float(lam), float(theta), evals, mp.nstr(jm.to_mp(yt[-1]), 20),
            " ".join("%.1e" % float(S[i]) for i in range(L - k, L)), time.strftime("%H:%M:%S", time.gmtime())))
        if not lam > mpfr("1e-6"):
            break
        y = yt
        if nd * lam < mpfr("1e-30") and theta < 0.5:
            break
    return from_scaled(y, n, Jn.no, Jn.ne)


def walk(Jn, z0, tol, out):
    """z(mu) with F(z) = mu F(z0), mu from 1 to 0: chord corrections, a new Jacobian only when they slow down"""
    F0, J = Jn.rows(z0)
    z, mu, step = z0, mpfr(1), mpfr("0.1")
    small = jm.maxabs(F0) * mpfr("1e-6")
    while mu > 0:
        step = min(step, mu)
        zt = z - jm.solve_mat(J, F0[:, None])[:, 0] * step
        target = (mu - step) * F0
        Ft, _ = Jn.rows(zt, jac=False)
        size, fresh, evals, done = jm.maxabs(Ft - target), False, 1, False
        while evals < 16:
            if size < small:
                done = True
                break
            z2 = zt - jm.solve_mat(J, (Ft - target)[:, None])[:, 0]
            F2, _ = Jn.rows(z2, jac=False)
            s2, evals = jm.maxabs(F2 - target), evals + 1
            if s2 < size / 4:
                zt, Ft, size, fresh = z2, F2, s2, False
                continue
            if fresh and not s2 < size:
                break
            if s2 < size:
                zt, Ft, size = z2, F2, s2
            if fresh and not s2 < size * mpfr("0.6"):
                break
            _, J = Jn.rows(zt)
            fresh = True
        if not done:
            step /= 2
            log("  walk: halved, step %.3e at mu %.4e, residual %.2e" % (step, mu, size))
            if step < mpfr("1e-6"):
                return z, mu
            _, J = Jn.rows(z)
            continue
        z, mu = zt, mu - step
        log("  walk: mu %.6e Delta %s after %d residuals  %s" % (mu, mp.nstr(jm.to_mp(z[-1]), 20), evals,
                                                                time.strftime("%H:%M:%S", time.gmtime())))
        if evals <= 5:
            step *= 2
    return z, mu


def solve_one(D, M, y0, Dl0, out, o, route):
    t0 = time.time()
    xl = o.get("xl", "0.7")
    bits = int(o.get("bits", 420))
    jm.setprec(bits)
    kind = o.get("set", "theorem")
    Jn = Join(D, M, xl=xl, ks=int(o["ks"]) if "ks" in o else None, K=int(o.get("K", 300)), kind=kind)
    n = Jn.n
    z = from_scaled(y0, n, Jn.no, Jn.ne)
    z[-1] = Dl0
    tol = mpfr("1e-90") if bits >= 400 else mpfr(2) ** -(bits - 60)
    log("solve D %g M %d xl %s ks %d K %d bits %d route %s  %s" % (
        D, M, xl, Jn.ks, Jn.K, bits, route, time.strftime("%H:%M:%S", time.gmtime())))
    reached = None
    if o.get("walk"):
        jm.setprec(200)
        Jw = Join(D, M, xl=xl, ks=Jn.ks, K=min(Jn.K, 180), kind=kind)
        z, reached = walk(Jw, z + zeros(len(z)), tol, out)
        log("  walk ends at mu %.3e" % reached)
        jm.setprec(bits)
    elif not o.get("plain"):
        jm.setprec(220)
        Jr = Join(D, M, xl=xl, ks=Jn.ks, K=min(Jn.K, 180), kind=kind)
        z = reduced(Jr, z + zeros(len(z)), int(o.get("weak", 0)), int(o.get("reduced", 60)), cap=o.get("cap", "0.3"))
        jm.setprec(bits)
    z, mf, rec = newton(Jn, z, tol, it_max=int(o.get("steps", 30)))
    conv_ok = bool(mf < mpfr("1e-60"))
    A = gmpy2.sqrt(z[Jn.sp.o.index(1, "c")] ** 2 + z[Jn.sp.o.index(1, "s")] ** 2) * gmpy2.sqrt(n)
    r = dict(projected=True, set=kind, D=D, M=M, xl=xl, ks=Jn.ks, K=Jn.K, bits=bits, route=route, converged=conv_ok, max_F=float(mf),
             Delta=mp.nstr(jm.to_mp(z[-1]), 40), A=mp.nstr(jm.to_mp(A), 20), z=[mp.nstr(jm.to_mp(x), 80) for x in z],
             tail=max(Jn.last["tail"]), tailc=max(Jn.last["tailc"]), newton=rec, mu_reached=None if reached is None else float(reached))
    if conv_ok:
        F, J = Jn.rows(z)
        R, C = scale_vectors(n, Jn.no, Jn.ne)
        S, _, _ = jm.svd(J * R[:, None] * C[None, :])
        r["sigma_min"] = mp.nstr(S[len(S) - 1], 12)
        r["sigma"] = [mp.nstr(S[i], 6) for i in range(len(S))]
        y = to_scaled(z, n, Jn.no, Jn.ne)
        eps = mpfr(o.get("perturb", "1e-6"))
        if eps > 0:
            r["seconds"] = time.time() - t0
            json.dump(r, open(out + ".json", "w"), indent=1)
            u = np.array([mpfr(float(v)) for v in np.random.RandomState(1128).uniform(-1, 1, len(z))], dtype=object)
            zq, _, _ = newton(Jn, from_scaled(y + eps * u, n, Jn.no, Jn.ne), tol, it_max=16)
            dist = jm.maxabs(to_scaled(zq, n, Jn.no, Jn.ne) - y)
            r["perturbed_eps"] = float(eps)
            r["perturbed_dist"] = float(dist)
            r["perturbed_returned"] = bool(dist < mpfr("1e-40"))
    r["seconds"] = time.time() - t0
    json.dump(r, open(out + ".json", "w"), indent=1)
    log("  D %g M %d: converged %s max|F| %.3e Delta %s A %s sigma_min %s returned %s (%.0f s)" % (
        D, M, conv_ok, mf, r["Delta"][:32], r["A"][:12], r.get("sigma_min"), r.get("perturbed_returned"), r["seconds"]))
    return r, to_scaled(z, n, Jn.no, Jn.ne), z[-1]


def solve(o):
    global LOG
    jm.setprec(int(o.get("bits", 420)))
    y, D0, M = load_point(o["from"], int(o["M"]) if "M" in o else None, o.get("set", "theorem"))
    D = float(o.get("D", D0))
    LOG = open(o["out"] + ".log", "a")
    r, _, _ = solve_one(D, M, y, y[-1], o["out"], o, ("walk" if o.get("walk") else "newton" if o.get("plain") else "reduced") + " from " + os.path.basename(o["from"]))
    return 0 if r["converged"] else 1


def predict(pts, x):
    """the polynomial through the points (x_i, y_i), at x"""
    y = None
    for i, (xi, yi) in enumerate(pts):
        w = mpfr(1)
        for j, (xj, _) in enumerate(pts):
            if j != i:
                w *= (x - xj) / (xi - xj)
        y = yi * w if y is None else y + yi * w
    return y


def ladder(o):
    """each D from the latest --points points, a polynomial in 1/n in the scaled variables; stops at the first failure"""
    global LOG
    jm.setprec(int(o.get("bits", 420)))
    pts = []
    for key in ("from5", "from4", "from3", "from2", "from"):
        if key in o:
            y, D0, M = load_point(o[key], int(o["M"]) if "M" in o else None, o.get("set", "theorem"))
            pts.append((1 / (mpfr(D0) - 2), y))
    for D in [float(x) for x in o["Ds"].split(",")]:
        x = 1 / (mpfr(D) - 2)
        y = predict(pts[-int(o.get("points", 3)):], x)
        out = "%s_M%d_D%g" % (o["out"], M, D)
        LOG = open(out + ".log", "a")
        r, ys, _ = solve_one(D, M, y, y[-1], out, o, "ladder")
        if not r["converged"]:
            return 1
        pts.append((x, ys))
    return 0


def grid_check(o):
    """a grid join's converged point as the zero of the grid harmonics with products on the M samples themselves"""
    jm.setprec(420)
    mut = o.get("mutate", "")
    y, D, M = load_point(o["from"], kind="grid")
    d, res = json.load(open(o["from"])), {}
    for N, name in ((M, "M samples"), (None, "exact")):
        Jn = Join(D, M, xl=d["xl"], ks=d["ks"], K=d["K"], N=N, kind="grid")
        F, _ = Jn.rows(from_scaled(y, Jn.n, Jn.no, Jn.ne), jac=False)
        res[name] = jm.maxabs(F)
    stored = mpfr(d["max_F"] if "max_F" in d else d["F"])
    got = res["exact" if mut == "exact" else "M samples"]
    ok = got < max(1000 * stored, mpfr("1e-60"))
    print("grid D %g M %d mutate %s: stored max|F| %.3e, products on the M samples %.3e, exact products %.3e  %s" % (
        D, M, mut or "none", stored, res["M samples"], res["exact"], "ok" if ok else "FAIL"))
    print("grid:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


# ---------------------------------------------------------------- tables

def rows_of(files):
    out = []
    for f in files:
        r = json.load(open(f))
        M, D = r["M"], r["D"]
        om, s0, A0 = (mp.mpf(v) for v in ZERO[M])
        n = mp.mpf(D) - 2
        E = ((1 - mp.mpf(r["xl"]) ** 2) / mp.mpf(r["xl"]) ** 2) ** (n / 2)
        sig = mp.mpf(r["sigma_min"]) if r.get("sigma_min") else None
        out.append(dict(file=os.path.basename(f), harmonics=r.get("set", "theorem"), D=D, M=M, xl=r["xl"], ks=r["ks"], K=r["K"], converged=int(r["converged"]),
                        max_F="%.3e" % r["max_F"], Delta=r["Delta"][:30],
                        n_Delta_minus_L0=mp.nstr(n * (mp.mpf(r["Delta"]) - 2 * mp.pi / om), 8), A=r["A"][:14],
                        tail_horizon="%.1e" % r["tail"], tail_centre="%.1e" % r["tailc"],
                        sigma_min=r.get("sigma_min", ""), sigma_over_E=mp.nstr(sig / E, 8) if sig else "",
                        p_local="", perturbed_returned=int(r["perturbed_returned"]) if "perturbed_returned" in r else ""))
    out.sort(key=lambda r: (r["harmonics"] != "theorem", r["M"], r["D"]))
    last = {}
    for r in out:
        if r["sigma_over_E"] and r["converged"]:
            q = last.get((r["M"], r["harmonics"]))
            if q and r["D"] > q["D"]:
                r["p_local"] = "%.3f" % float(-mp.log(mp.mpf(r["sigma_over_E"]) / mp.mpf(q["sigma_over_E"]))
                                              / mp.log((mp.mpf(r["D"]) - 2) / (q["D"] - 2)))
            last[r["M"], r["harmonics"]] = r
    return out


def csv_cmd(o, files):
    mp.mp.dps = 60
    rows = rows_of(files)
    with open(o["csv"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("%d rows to %s" % (len(rows), o["csv"]))
    return 0


def poly_fit(ns, vs, order):
    """least squares of v = sum_{j<=order} a_j n^-j in 60 digits"""
    A = mp.matrix([[mp.mpf(n) ** -j for j in range(order + 1)] for n in ns])
    b = mp.matrix(vs)
    return mp.lu_solve(A.T * A, A.T * b)


WINDOWS = ((50, 120), (120, 500), (200, 1000))


def powers(pts):
    """p of sigma_min/E = a n^-p over each window of D that holds three of the points (D, sigma_min) or more"""
    E = (mp.mpf("0.51") / mp.mpf("0.49")) ** (mp.mpf(1) / 2)
    out = []
    two = [(float(a[0]), float(b[0]), -(mp.log(b[1] / a[1]) - (b[0] - a[0]) * mp.log(E)) / mp.log((b[0] - 2) / (a[0] - 2)))
           for a, b in zip(pts, pts[1:])]
    for lo, hi in WINDOWS:
        sel = [(mp.log(D - 2), mp.log(sig) - (D - 2) * mp.log(E)) for D, sig in pts if lo <= D <= hi]
        if len(sel) >= 3:
            A = mp.matrix([[1, x] for x, _ in sel])
            a = mp.lu_solve(A.T * A, A.T * mp.matrix([y for _, y in sel]))
            top = max(float(mp.exp(x)) + 2 for x, _ in sel)
            out.append("D %d to %d (%d points, to D %g): p %.3f" % (lo, hi, len(sel), top, -a[1]))
    if two:
        out.append("between neighbors: p %.2f (D %g to %g) to %.2f (D %g to %g), from %.2f to %.2f" % (
            two[0][2], two[0][0], two[0][1], two[-1][2], two[-1][0], two[-1][1],
            min(float(v[2]) for v in two), max(float(v[2]) for v in two)))
    return "; ".join(out)


def grid_rows(files, M):
    """the grid join's stored points at x_l = 0.7, by D"""
    out = {}
    for f in files:
        for r in csv.DictReader(open(f)):
            if (int(r["M"]) == M and r.get("xl", "0.7") == "0.7" and r.get("kind", "solve") == "solve"
                    and r.get("converged", "1") == "1"):
                out[float(r["D"])] = r
    return out


def grid_powers(files, M):
    """the same powers from the grid join's stored tables"""
    pts = []
    for D, r in sorted(grid_rows(files, M).items()):
        sig = r.get("sigma_min_hp") or r.get("sigma_min")
        if sig and not (D == 1000 and "sigma_min_hp" in r):  # saturated in double-double (notes/FACTORED_FORM_S.md 12.3)
            pts.append((mp.mpf(r["D"]), mp.mpf(sig)))
    return powers(pts)


def grid_limit(files, M, L0, s0):
    """the grid join's own L and s from D 300, against the zero's"""
    pts = [(mp.mpf(r["D"]) - 2, mp.mpf(r.get("Delta_M") or r["Delta"]))
           for D, r in sorted(grid_rows(files, M).items()) if D >= 300]
    for order in (2, 3):
        if len(pts) >= order + 2:
            a = poly_fit([p[0] for p in pts], [p[1] for p in pts], order)
            print("  grid join D >= 300 order %d (%2d points): L %s  L - L0 %s  s %s (%s%%)" % (
                order, len(pts), mp.nstr(a[0], 7), mp.nstr(a[0] - L0, 4), mp.nstr(a[1], 5), mp.nstr(100 * (a[1] / s0 - 1), 3)))


def fit(o):
    """Delta = L + s/n + ... and A = A0 + a/n + ... per M, over several windows and orders; pass: L within 1e-4 of 2 pi/omega*,
    s within 1% of the zero's slope, on every window from D 200 with orders 2 to 4"""
    mp.mp.dps = 60
    rows = list(csv.DictReader(open(o["csv"])))
    ok = True
    kind = o.get("set", "theorem")
    rows = [r for r in rows if r["harmonics"] == kind]
    for M in sorted({int(r["M"]) for r in rows}):
        om, s0, A0 = (mp.mpf(v) for v in ZERO[M])
        L0 = 2 * mp.pi / om
        if o.get("mutate") == "target":
            L0 += mp.mpf("2e-4")
        pts = sorted((mp.mpf(r["D"]) - 2, mp.mpf(r["Delta"]), mp.mpf(r["A"])) for r in rows
                     if int(r["M"]) == M and r["converged"] == "1")
        print("harmonics %s, M %d: %d converged points, D %s to %s; zero L = %s, s = %s, A* = %s" % (
            kind, M, len(pts), mp.nstr(pts[0][0] + 2, 6), mp.nstr(pts[-1][0] + 2, 6), mp.nstr(L0, 10), mp.nstr(s0, 8), mp.nstr(A0, 8)))
        fits = []
        for dmin in (50, 120, 200, 300):
            sel = [p for p in pts if p[0] + 2 >= dmin]
            for order in (2, 3, 4):
                if len(sel) < order + 2:
                    continue
                a = poly_fit([p[0] for p in sel], [p[1] for p in sel], order)
                b = poly_fit([p[0] for p in sel], [p[2] for p in sel], order)
                good = abs(a[0] - L0) < mp.mpf("1e-4") and abs(a[1] / s0 - 1) < mp.mpf("0.01")
                if dmin >= 200:
                    fits.append(good)
                print("  D >= %3d order %d (%2d points): L - L0 %s  s %s (%s%%)  A %s (A - A* %s)  %s" % (
                    dmin, order, len(sel), mp.nstr(a[0] - L0, 4), mp.nstr(a[1], 8), mp.nstr(100 * (a[1] / s0 - 1), 3),
                    mp.nstr(b[0], 9), mp.nstr(b[0] - A0, 3), "within" if good else "outside"))
        sig = [(mp.mpf(r["D"]), mp.mpf(r["sigma_min"])) for r in rows
               if int(r["M"]) == M and r["converged"] == "1" and r["sigma_min"]]
        print("  sigma_min/E ~ n^-p, this join: %s" % powers(sorted(sig)))
        if "grid" in o:
            print("  sigma_min/E ~ n^-p, grid join: %s" % grid_powers(o["grid"].split(","), M))
            grid_limit(o["grid"].split(","), M, L0, s0)
        good = bool(fits) and all(fits)
        ok &= good
        print("  M %d: %s" % (M, "PASS" if good else "FAIL"))
    return 0 if ok else 1


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    cmd = argv[0]
    o, files = {}, []
    for a in argv[1:]:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            o[k] = v or "1"
        else:
            files.append(a)
    if cmd == "csv":
        return csv_cmd(o, files)
    run = dict(limit=limit, series=series_check, jac=jac_check, full=full_check, grid=grid_check, solve=solve, ladder=ladder, fit=fit)[cmd]
    return run(o)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
