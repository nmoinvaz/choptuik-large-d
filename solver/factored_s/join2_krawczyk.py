"""Krawczyk certificate of the M-truncated two-series join of form S at one D (#89, first step).

What is solved. The M = 3 collocation system of form S in x at the samples theta_i = i pi/M (hp's form: fields p, m odd in
theta, c, B even, B = 1/a^2 slaved), with omega = 2 pi/Delta:
    E5  (omega De - (n-1) - q) B = -(n-1),  q = ((x - c) p^2 + (x + c) m^2)/x,   G = (n-1) c (1/B - 1)
    E1  x c_x = G
    E3  x (x - c) p_x + omega x Do p - G p + c p - (n/2) c (p + m) = 0
    E4  x (x + c) m_x + omega x Do m + G m - c m + (n/2) c (p + m) = 0
Two regular singular points: x = 0 (the centre, exponents 1 and 1 - n of p, m; free data p1, c0) and x = 1 (the horizon,
x = c; free data m_h = m(1), M numbers). The unknowns are z = (p1 (M), c0 (M), m_h (M), Delta), 3M + 1 numbers. The rows are
F_h - F_c at x_l in p, m, c (3M) and hp's phase row sum_i sin(theta_i) p1_i. F_c is the centre series in x, F_h the
horizon series in t = 1 - x^2 (Moebius a = 0) with the band E A_1 (every order up to ks). Both recurrences are those of
join2_mp.py, here in python-flint arb ball arithmetic with the parameters as balls and forward-mode tangents (the rows'
Jacobian over the box). Nothing here says anything about the full equations: the truncation in the harmonics is not
controlled, and the object certified is "the M = 3 truncated system".

What the arithmetic proves, and what it does not (notes/FACTORED_FORM_S.md section 13):
  * proved by ball arithmetic: the finite sums to order ks (horizon) and K (centre) of F and of J over the box, the
    divisors of every order up to the cut (arb inversions that succeed), the Krawczyk inclusion;
  * proved by hand, evaluated here: that no divisor vanishes at any order (real-part inequalities, `divisors`);
  * NOT proved, named: the tail hypothesis TH (--tail): beyond the cut every coefficient (value and tangent, every sample)
    is at most B lam^(k - cut) with B the largest of the last 20 computed orders and lam the --lam argument, and
    lam t_l < 1, lam x_l < 1. The result is conditional on TH. `check_tail` prints the observed ratios and the plain
    absolute-value majorant's, so TH's margin is on record.

    python3 join2_krawczyk.py --check [--mutate=NAME]       the checks (each mutation must fail: exit 1)
    python3 join2_krawczyk.py --divisors --state=Z.json     the divisor inequalities
    python3 join2_krawczyk.py --pilot --state=Z.json        F at zero radius
    python3 join2_krawczyk.py --certify --state=Z.json --r=1e-30 [--xl=0.7] [--csv=join2_krawczyk.csv] [--out=LOG.json]

Mutations: centre (a sign in the centre recurrence), horizon (a coefficient of the horizon series), divisor (a wrong
divisor), tail (the tail dropped), box (a box centred 1e-3 away), prec (half the working precision).
"""
import json
import math
import sys
import time

import numpy as np
from flint import arb, arb_mat, ctx

BITS = 1000


def setprec(bits):
    global BITS
    BITS = bits
    ctx.prec = bits


def zeros(*shape):
    return np.full(shape, arb(0), dtype=object)


def ab(x):
    """upper bound of |x| as a float-free arb (a point)"""
    return abs(x).upper()


def pmax(vec):
    """largest upper bound of |x_i| as an arb point"""
    r = arb(0)
    for x in vec.flat:
        u = abs(x).upper()
        if u > r:
            r = u
    return r


# ---------------------------------------------------------------- d/dtheta matrices

def dmat(M, odd):
    """d/dtheta on the half grid theta_i = i pi/M of N = 2M points: odd = antiperiodic field, else period pi"""
    N = 2 * M
    Dm = zeros(M, M)
    pi = arb.pi()
    for i in range(M):
        for j in range(M):
            v = arb(0)
            for jj, sgn in ((j, 1), (j + M, -1 if odd else 1)):
                d = i - jj
                if d != 0 and abs(d) != M:  # cot(pi/2) = 0 exactly
                    ang = d * pi / N
                    v += sgn * arb(1) / 2 * (-1) ** abs(d) * ang.cos() / ang.sin()
            Dm[i, j] = v
    return Dm


def inv_mat(A):
    """enclosure of A^-1 (arb_mat); raises if a ball contains a singular matrix"""
    M = A.shape[0]
    X = arb_mat([[A[i, j] for j in range(M)] for i in range(M)]).inv()
    return np.array([[X[i, j] for j in range(M)] for i in range(M)], dtype=object)


def solve_vec(A, b):
    M = A.shape[0]
    X = arb_mat([[A[i, j] for j in range(M)] for i in range(M)]).solve(arb_mat([[b[i]] for i in range(M)]))
    return np.array([X[i, 0] for i in range(M)], dtype=object)


# ---------------------------------------------------------------- pairs (value (M,), tangent (M, nt))

def padd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def psub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def pscl(a, s):
    return (a[0] * s, a[1] * s)


def pdiv(a, b):
    v = a[0] / b[0]
    return (v, (a[1] - v[:, None] * b[1]) / b[0][:, None])


class Om:
    """omega as a parameter: value and the index of its tangent column"""

    def __init__(self, v, io):
        self.v, self.io = v, io

    def mv(self, Mat, a):
        v = Mat.dot(a[0])
        t = self.v * Mat.dot(a[1])
        t[:, self.io] = t[:, self.io] + v
        return (self.v * v, t)


def pzero(M, nt):
    return (zeros(M), zeros(M, nt))


class Ser:
    def __init__(self, K, M, nt):
        self.v = zeros(K, M)
        self.t = zeros(K, M, nt)

    def set(self, k, a):
        self.v[k], self.t[k] = a

    def get(self, k):
        return (self.v[k], self.t[k])


def conv(A, B, k, lo=0, hi=None):
    """sum_{j=lo}^{hi} A_j B_{k-j}, pointwise in theta, as a pair"""
    hi = k if hi is None else hi
    M, nt = A.v.shape[1], A.t.shape[2]
    if hi < lo:
        return pzero(M, nt)
    Av, At = A.v[lo:hi + 1], A.t[lo:hi + 1]
    Bv, Bt = B.v[k - hi:k - lo + 1][::-1], B.t[k - hi:k - lo + 1][::-1]
    return (np.einsum("jm,jm->m", Av, Bv), np.einsum("jm,jmt->mt", Av, Bt) + np.einsum("jmt,jm->mt", At, Bv))


def convc(cl, B, k, lo=0, hi=None):
    """sum_j cl_j B_{k-j} for a constant coefficient list cl (object array)"""
    hi = k if hi is None else hi
    Bv, Bt = B.v[k - hi:k - lo + 1][::-1], B.t[k - hi:k - lo + 1][::-1]
    return (np.einsum("j,jm->m", cl[lo:hi + 1], Bv), np.einsum("j,jmt->mt", cl[lo:hi + 1], Bt))


def _conv_w(A, B, k, lo, hi, wf):
    """sum_{j=lo}^{hi} wf(j) A_j B_{k-j}"""
    M, nt = A.v.shape[1], A.t.shape[2]
    w = np.array([arb(wf(j)) for j in range(lo, hi + 1)], dtype=object)
    Av, At = A.v[lo:hi + 1], A.t[lo:hi + 1]
    Bv, Bt = B.v[k - hi:k - lo + 1][::-1], B.t[k - hi:k - lo + 1][::-1]
    return (np.einsum("j,jm,jm->m", w, Av, Bv),
            np.einsum("j,jm,jmt->mt", w, Av, Bt) + np.einsum("j,jmt,jm->mt", w, At, Bv))


# ---------------------------------------------------------------- horizon series in t = 1 - x^2 (a = 0)

def horizon(n, M, ks, om, Q0, Do, De, mut="", divlog=None):
    """U, V, c series in t to order ks with tangents of Q0 (nt columns incl. omega's); p = (U + x V)/2, m = (U - x V)/2.
    The recurrence of join2_mp.horizon at a = 0. divlog collects the P_k divisor matrices' inverse norms."""
    nt = Q0[1].shape[1]
    a = arb(0)
    K = ks + 3
    h = [arb(1), arb(-1), arb(0)]
    e = [arb(1), arb(-2), arb(1)]
    zl = zeros(K)
    zl[0] = arb(1)
    zl[1] = arb(-1)
    if mut == "horizon":
        zl[1] = zl[1] * (1 + arb(10) ** -30)
    U, V, X, G, c, q, dU, dV, hc1, hce, cVV, cUV = (Ser(K + 1, M, nt) for _ in range(12))
    one = zeros(M) + 1
    c.set(0, (one, zeros(M, nt)))
    nm1 = n - 1
    Qn = Q0
    Ainv = None
    for k in range(0, ks + 1):
        U.set(k, pscl(Qn, arb(1) / 2))
        V.set(k, pscl(Qn, -arb(1) / 2))
        UU = conv(U, U, k)
        VV = conv(V, V, k)
        zVV = padd(pscl(VV, zl[0]), convc(zl, cVV, k, 1, k) if k >= 1 else pzero(M, nt))
        UV = conv(U, V, k)
        cUVk = padd(conv(c, cUV, k, 1, k) if k >= 1 else pzero(M, nt), UV)
        q.set(k, psub(pscl(padd(UU, zVV), arb(1) / 2), cUVk))
        rhs = padd(q.get(k), conv(q, X, k, 1, k)) if k >= 1 else q.get(0)
        q0 = q.get(0)
        if k == 0:
            Am = om.v * De - np.diag(nm1 + q0[0])
            Ainv = inv_mat(Am)
        xv = Ainv.dot(rhs[0])
        d = -q0[1] * xv[:, None]
        d[:, om.io] = d[:, om.io] + De.dot(xv)
        X.set(k, (xv, Ainv.dot(rhs[1] - d)))
        cX = conv(c, X, k)
        GX = conv(G, X, k, 0, k - 1) if k >= 1 else pzero(M, nt)
        X0 = X.get(0)
        G.set(k, pdiv(psub(pscl(cX, -nm1), GX), (X0[0] + 1, X0[1])))
        s = pscl(G.get(k), -arb(1) / 2)
        for i in range(1, min(k, 2) + 1):
            s = psub(s, pscl(c.get(k - i + 1), h[i] * (k - i + 1)))
        c.set(k + 1, pscl(s, 1 / (h[0] * (k + 1))))
        j = k + 1
        t1 = pscl(c.get(j), h[0])
        t2 = pscl(c.get(j), h[0])
        for i in (1, 2):
            if j - i >= 0:
                t2 = padd(t2, pscl(c.get(j - i), h[i]))
                if j - i >= 1:
                    t1 = padd(t1, pscl(c.get(j - i), h[i]))
        hc1.set(j, t1)
        hce.set(j, (t2[0] - (e[j] if j < 3 else 0), t2[1]))
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        t1 = pscl(padd(conv(hc1, dU, k, 1, k), conv(hce, dV, k, 1, k)), 2) if k >= 1 else pzero(M, nt)
        zV = convc(zl, V, k)
        UzV = padd(U.get(k), zV)
        r = padd(t1, om.mv(Do, UzV))
        r = psub(r, padd(conv(G, U, k), conv(G, V, k)))
        r = padd(r, zV)
        r = psub(r, pscl(conv(c, U, k), nm1))
        c1, G0 = c.get(1), G.get(0)
        dk = psub(pscl(c1, 2 * k), G0)
        dkv = dk[0] + (k - (n / 2 - 1))
        if mut == "divisor" and k == 30:
            dkv = dkv + 1
        Lm = om.v * Do + np.diag(dkv)
        Linv = inv_mat(Lm)
        if divlog is not None:
            divlog.append(Linv)
        Pv = Linv.dot(-r[0])
        d = dk[1] * Pv[:, None]
        d[:, om.io] = d[:, om.io] + Do.dot(Pv)
        P = (Pv, Linv.dot(-r[1] - d))
        U.set(k, padd(U.get(k), pscl(P, arb(1) / 2)))
        V.set(k, padd(V.get(k), pscl(P, arb(1) / 2)))
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        cVV.set(k, conv(V, V, k))
        cUV.set(k, conv(U, V, k))
        dU.set(k, pzero(M, nt))
        dV.set(k, pzero(M, nt))
        s = pzero(M, nt)
        for i in range(0, min(k, 2) + 1):
            m = k - i
            s = padd(s, pscl(psub(dU.get(m), conv(c, dV, m)), h[i]))
        A0 = psub(padd(pscl(s, -2), om.mv(Do, U.get(k))), conv(G, V, k))
        Qn = pscl(A0, 1 / (2 * h[0] * (k + 1)))
    return U, V, c, G, X


# ---------------------------------------------------------------- centre series in x

def centre(n, M, K, om, p1, c0, Do, De, mut=""):
    """F0 = form S's regular centre series: p = p1 x + ..., m = -p1 x + ..., c = c0 + ...; returns Ser p, m, c, B"""
    nt = p1[1].shape[1]
    nm1 = n - 1
    nh = n / 2
    pp, mm, cc, bb, ia, q, dmx = (Ser(K + 2, M, nt) for _ in range(7))
    one = zeros(M) + 1
    bb.set(0, (one, zeros(M, nt)))
    ia.set(0, (one, zeros(M, nt)))
    cc.set(0, c0)
    pp.set(1, p1)
    mm.set(1, pscl(p1, -1))
    Am = om.v * De - np.diag(zeros(M) + nm1)
    Ainv = inv_mat(Am)
    dAinv = -Ainv.dot(De).dot(Ainv)
    sg = -1 if mut == "centre" else 1
    for k in range(2, K + 1):
        dp = om.mv(Do, pp.get(k - 1))
        dm = om.mv(Do, mm.get(k - 1))
        s1p = _conv_w(cc, pp, k, 1, k - 1, lambda j: k - j)
        s1m = _conv_w(cc, mm, k, 1, k - 1, lambda j: k - j)
        xpx = psub(pscl(pp.get(k - 1), k - 1), s1p)
        xmx = padd(pscl(mm.get(k - 1), k - 1), s1m)
        xcxp = _conv_w(cc, pp, k, 1, k, lambda j: j)
        xcxm = _conv_w(cc, mm, k, 1, k, lambda j: j)
        cp = conv(cc, pp, k)
        cm = conv(cc, mm, k)
        cpm = padd(cp, cm)
        r3 = padd(psub(padd(dp, xpx), xcxp), psub(cp, pscl(cpm, nh)))
        r4 = padd(padd(dm, xmx), padd(xcxm, padd(pscl(cm, -1), pscl(cpm, nh))))
        mu11, mu12, mu21, mu22 = 1 - k - nh, -nh, nh, k - 1 + nh
        det = -(k - 1) * (k - 1 + nm1 + 1)
        c0p = cc.get(0)
        ppk = pdiv(pscl(psub(pscl(r4, mu12), pscl(r3, mu22)), sg / det), c0p)
        mmk = pdiv(pscl(psub(pscl(r3, mu21), pscl(r4, mu11)), 1 / det), c0p)
        pp.set(k, ppk)
        mm.set(k, mmk)
        dmx.set(k, psub(conv(pp, pp, k + 1, 1, k), conv(mm, mm, k + 1, 1, k)))
        q.set(k, psub(padd(conv(pp, pp, k), conv(mm, mm, k)), conv(cc, dmx, k, 0, k - 1)))
        s = conv(q, bb, k, 1, k)
        bv = Ainv.dot(s[0])
        bt = Ainv.dot(s[1])
        bt[:, om.io] = bt[:, om.io] + dAinv.dot(s[0])
        bb.set(k, (bv, bt))
        ia.set(k, pscl(conv(bb, ia, k, 1, k), -1))
        cc.set(k, pscl(conv(cc, ia, k, 0, k - 1), nm1 / k))
    return pp, mm, cc, bb


# ---------------------------------------------------------------- tail hypothesis TH

def tail_bound(S, x, cut, lam, win=20):
    """Sum_{k > cut} |S_k| x^k under TH: |S_{cut+j}| <= B lam^j, B the largest |.| over orders cut - win + 1 .. cut, per sample
    and per tangent column. Returns (value tails (M,), tangent tails (M, nt)) as arb points."""
    M, nt = S.v.shape[1], S.t.shape[2]
    lo = max(cut - win + 1, 0)
    fac = x ** cut * (lam * x) / (1 - lam * x)
    tv = zeros(M)
    tt = zeros(M, nt)
    for i in range(M):
        b = arb(0)
        for k in range(lo, cut + 1):
            u = abs(S.v[k, i]).upper()
            if u > b:
                b = u
        tv[i] = b * fac
        for j in range(nt):
            b = arb(0)
            for k in range(lo, cut + 1):
                u = abs(S.t[k, i, j]).upper()
                if u > b:
                    b = u
            tt[i, j] = b * fac
    return tv, tt


def sum_series(S, x, cut):
    """sum_{k<=cut} S_k x^k as a pair"""
    pw = np.empty(cut + 1, dtype=object)
    pw[0] = arb(1)
    for k in range(1, cut + 1):
        pw[k] = pw[k - 1] * x
    return (np.einsum("j,jm->m", pw, S.v[:cut + 1]), np.einsum("j,jmt->mt", pw, S.t[:cut + 1]))


def widen(pair, tv, tt):
    """add the tail as a ball: value +- tv, tangent +- tt"""
    v = np.array([pair[0][i] + arb(0, tv[i]) for i in range(len(tv))], dtype=object)
    t = np.array([[pair[1][i, j] + arb(0, tt[i, j]) for j in range(tt.shape[1])] for i in range(tt.shape[0])], dtype=object)
    return (v, t)


class Join:
    """The M-truncated two-series join at one D (exact, a decimal string) and x_l (a decimal string): rows(z) gives the
    enclosure of F and J for every parameter vector in the ball vector z"""

    def __init__(self, D, M=3, xl="0.7", ks=220, K=380, lam=1.5, lamc=1.0, tail=True):
        self.Ds, self.M = D, M
        self.D = arb(D)
        self.n = self.D - 2
        self.xl, self.ks, self.K = arb(xl), ks, K
        self.lam, self.lamc, self.tail = lam, lamc, tail
        self.Do, self.De = dmat(M, True), dmat(M, False)
        self.tp = 2 * arb.pi()
        self.sin = np.array([(i * arb.pi() / M).sin() for i in range(M)], dtype=object)
        self.tl = 1 - self.xl ** 2
        self.mut = ""
        self.last = {}

    def rows(self, z, jac=True, keep=False):
        M, n = self.M, self.n
        p1, c0, mh, Dl = z[:M], z[M:2 * M], z[2 * M:3 * M], z[3 * M]
        om_v = self.tp / Dl
        ntH, ntC = (M + 1, 2 * M + 1) if jac else (1, 1)
        ioH, ioC = (M, 2 * M) if jac else (0, 0)
        Q0v, Q0t = 2 * mh, zeros(M, ntH)
        p1t, c0t = zeros(M, ntC), zeros(M, ntC)
        if jac:
            for i in range(M):
                Q0t[i, i] = arb(2)
                p1t[i, i] = arb(1)
                c0t[i, M + i] = arb(1)
        divlog = [] if keep else None
        U, V, c, G, X = horizon(n, M, self.ks, Om(om_v, ioH), (Q0v, Q0t), self.Do, self.De, mut=self.mut, divlog=divlog)
        pp, mm, cc, bb = centre(n, M, self.K, Om(om_v, ioC), (p1, p1t), (c0, c0t), self.Do, self.De, mut=self.mut)
        xs = -self.xl if self.mut == "state" else self.xl
        Uh, Vh, ch = (sum_series(S, self.tl, self.ks) for S in (U, V, c))
        pc, mc, cc_ = (sum_series(S, self.xl, self.K) for S in (pp, mm, cc))
        lamh = 1e9 if self.mut == "tailh" else self.lam
        if self.tail and self.mut != "tail":
            Th = [tail_bound(S, self.tl, self.ks, arb(lamh)) for S in (U, V, c)]
            Tc = [tail_bound(S, self.xl, self.K, arb(self.lamc)) for S in (pp, mm, cc)]
            if not (self.lam * self.tl < 1 and self.lamc * self.xl < 1):
                raise ValueError("TH needs lam t_l < 1 and lam x_l < 1")
        else:
            zt = (zeros(M), zeros(M, ntH))
            Th = [zt] * 3
            zc_ = (zeros(M), zeros(M, ntC))
            Tc = [zc_] * 3
        Uh, Vh, ch = (widen(s, *t) for s, t in zip((Uh, Vh, ch), Th))
        pc, mc, cc_ = (widen(s, *t) for s, t in zip((pc, mc, cc_), Tc))
        ph = pscl(padd(Uh, pscl(Vh, xs)), arb(1) / 2)
        mhh = pscl(psub(Uh, pscl(Vh, xs)), arb(1) / 2)
        self.last = dict(U=U, V=V, c=c, G=G, X=X, pp=pp, mm=mm, cc=cc, bb=bb, divlog=divlog, Th=Th, Tc=Tc)
        Fv = np.concatenate([ph[0] - pc[0], mhh[0] - mc[0], ch[0] - cc_[0], [np.dot(self.sin, p1)]])
        if not jac:
            return Fv, None
        L = 3 * M + 1
        J = zeros(L, L)
        dwdD = -om_v / Dl
        for blk, (hh, cn) in enumerate(((ph, pc), (mhh, mc), (ch, cc_))):
            r0 = blk * M
            J[r0:r0 + M, 0:M] = -cn[1][:, 0:M]
            J[r0:r0 + M, M:2 * M] = -cn[1][:, M:2 * M]
            J[r0:r0 + M, 2 * M:3 * M] = hh[1][:, 0:M]
            J[r0:r0 + M, 3 * M] = (hh[1][:, M] - cn[1][:, 2 * M]) * dwdD
        J[3 * M, 0:M] = self.sin
        if self.mut == "jac":
            J[:, 3 * M] = -J[:, 3 * M]
        return Fv, J


def scale_vectors(n, M):
    """hp/form_s.py scale_s: y = sqrt(n) p1, n (c0 - 1), sqrt(n) m_h, Delta; rows sqrt(n) (p, m), n (c), 1 (phase):
    J_s = R J C with R = diag(row scales), C = diag(d z/d y)"""
    sn = n.sqrt()
    R = np.array([sn] * (2 * M) + [n] * M + [arb(1)], dtype=object)
    C = np.array([1 / sn] * M + [1 / n] * M + [1 / sn] * M + [arb(1)], dtype=object)
    return R, C


# ---------------------------------------------------------------- scaled system, Newton polish, divisors, Krawczyk

def mids(a):
    return np.array([x.mid() for x in a], dtype=object)


def scaled_FJ(Jn, z, how=None):
    """F_s = R F, J_s = R J C at the (ball) parameters z"""
    R, C = scale_vectors(Jn.n, Jn.M)
    F, J = Jn.rows(z)
    L = len(F)
    Fs = np.array([R[i] * F[i] for i in range(L)], dtype=object)
    Js = np.array([[R[i] * J[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
    return Fs, Js, R, C


def to_mat(A):
    return arb_mat([[A[i, j] for j in range(A.shape[1])] for i in range(A.shape[0])])


def newton_polish(Jn, z, steps=6, log=print):
    """Newton in the scaled variables on the midpoints (tails as balls, midpoints used); returns the exact midpoint vector"""
    z = mids(z)
    for it in range(steps):
        Fs, Js, R, C = scaled_FJ(Jn, z)
        f = max(abs(x.mid()) for x in Fs)
        dy = to_mat(mids_mat(Js)).solve(arb_mat([[x.mid()] for x in Fs]))
        dz = np.array([-C[j].mid() * dy[j, 0].mid() for j in range(len(z))], dtype=object)
        nd = max(abs(x) for x in dz)
        z = np.array([z[j] + dz[j] for j in range(len(z))], dtype=object)
        z = mids(z)
        log("  polish step %d: max|F_s| %s  max|dz| %s" % (it, f.str(3, radius=False), nd.str(3, radius=False)))
    return z


def mids_mat(A):
    return np.array([[x.mid() for x in r] for r in A], dtype=object)


def divisors(Jn, z, log=print):
    """The divisor inequalities at the parameter ball z (series to Jn.ks):
      X rows: M0 = omega De - (n-1) - diag q0: Re v.M0 v = -sum (n-1+q0_i) v_i^2 and q0 = (U0 - V0)^2/2 >= 0, so ||M0^-1|| <= 1/(n-1).
      P rows: L_k = omega Do + diag(k alpha_i - beta_i), alpha_i = 1 + 2 c_1i, beta_i = G_0i + n/2 - 1; Do is antisymmetric, so
      Re v.L_k v = sum (k alpha_i - beta_i) v_i^2: for k > beta_max/alpha_min every L_k is invertible with ||L_k^-1||_2 <= 1/(k alpha_min - beta_max);
      for the k below, the arb inverse of L_k is formed (it exists) and sigma_min(L_k) >= 1/||L_k^-1||_F is recorded.
    Returns dict of the recorded numbers."""
    Fv, _ = Jn.rows(z, jac=False, keep=True)
    L = Jn.last
    M = Jn.M
    c1 = L["c"].v[1]
    G0 = L["G"].v[0]
    alpha = [1 + 2 * c1[i] for i in range(M)]
    beta = [G0[i] + Jn.n / 2 - 1 for i in range(M)]
    amin = min(a.lower() for a in alpha)
    bmax = max(b.upper() for b in beta)
    kmin = bmax / amin
    smin, kat = None, None
    for k, Linv in enumerate(L["divlog"]):
        fro = arb(0)
        for x in Linv.flat:
            fro += x * x
        s = 1 / fro.sqrt().upper()
        if smin is None or s < smin:
            smin, kat = s, k
    X0 = L["X"].v[0]
    q0 = pmax(X0)
    out = dict(alpha_min=amin, beta_max=bmax, k_real_part=kmin, sigma_min_L=smin, k_at=kat, X0_max=q0,
               orders_checked=len(L["divlog"]) - 1, ks=Jn.ks)
    ok = kmin < Jn.ks and smin > 0 and q0 < 1
    log("divisors: alpha_min %s beta_max %s: Re part positive from k > %s; L_k inverted for k = 0..%d, smallest sigma_min >= %s at k = %d; "
        "|X_0| <= %s (1 + X_0 > 0: %s)" % (amin.str(6, radius=False), bmax.str(6, radius=False), kmin.str(6, radius=False), Jn.ks,
                                           smin.str(4, radius=False), kat, q0.str(3, radius=False), bool(q0 < 1)))
    out["ok"] = bool(ok)
    return out


def outward(x, digits=40):
    """(lo, hi) decimal strings of an arb x, lo rounded down and hi rounded up at `digits` significant digits of the larger |endpoint|"""
    from fractions import Fraction
    out = []
    for e, up in ((x.lower(), False), (x.upper(), True)):
        man, ex = e.man_exp()
        val = Fraction(int(man)) * (Fraction(2) ** int(ex))
        out.append(val)
    lo, hi = out
    mag = max(abs(lo), abs(hi))
    if mag == 0:
        return "0", "0"
    e10 = 0
    while mag >= 10:
        mag /= 10
        e10 += 1
    while mag < 1:
        mag *= 10
        e10 -= 1
    sc = Fraction(10) ** (digits - 1 - e10)
    flo = math.floor(lo * sc)
    fhi = math.ceil(hi * sc)

    def fmt(n):
        s = "%0*d" % (digits + 1, abs(n)) if n else "0"
        return ("-" if n < 0 else "") + s

    def dec(n):
        sgn = "-" if n < 0 else ""
        n = abs(n)
        s = str(n).rjust(digits - e10, "0")
        k = len(s) - (digits - 1 - e10)
        return sgn + s[:k] + "." + s[k:] if digits - 1 - e10 > 0 else sgn + s + "0" * (-(digits - 1 - e10))

    return dec(flo), dec(fhi)


def box_params(z0, C, r):
    """the ball vector z0 + C [-r, r]"""
    return np.array([z0[j] + arb(0, (C[j] * r).upper()) for j in range(len(z0))], dtype=object)


def abs_up(x):
    return abs(x).upper()


def scaled_F(Jn, z):
    R, C = scale_vectors(Jn.n, Jn.M)
    F, _ = Jn.rows(z, jac=False)
    return np.array([R[i] * F[i] for i in range(len(F))], dtype=object)


def krawczyk(JnF, JnJ, z0, r, log=print, iters=3):
    """Krawczyk test at the point z0 (exact balls of radius 0) over the scaled box |dy_j| <= r. F_s(z0) comes from JnF (a longer
    series: at a point no ball grows), J_s over the box from JnJ. With Y = (mid J_s(z0))^-1 the operator
    K(dy) = -Y F_s(z0) + (I - Y J_s(X)) dy maps the box into itself when |Y F_s(z0)|_i + sum_j |I - Y J_s(X)|_ij r < r for every i,
    which gives a zero in the box, unique there (J_s(X) invertible). Any zero in a box X' lies in K(X'), so the passes after the first
    shrink the box to the enclosure just found. Returns a dict: passed, ‖I - YJ‖_inf of the last pass, ‖YF‖_inf, Delta's enclosure."""
    L = len(z0)
    t0 = time.time()
    Fs0 = scaled_F(JnF, z0)
    _, Js0, R, C = scaled_FJ(JnJ, z0)
    log("  F_s(z0) from ks %d, K %d: max|.| %s;  J_s(z0) from ks %d, K %d  (%.0f s)" % (
        JnF.ks, JnF.K, max(abs_up(x) for x in Fs0).str(3, radius=False), JnJ.ks, JnJ.K, time.time() - t0))
    Y = to_mat(mids_mat(Js0)).inv()
    Ymid = arb_mat([[Y[i, j].mid() for j in range(L)] for i in range(L)])
    YF = Ymid * arb_mat([[x] for x in Fs0])
    ynorm = max(abs_up(YF[i, 0]) for i in range(L))
    normY = max(sum((abs_up(Ymid[i, j]) for j in range(L)), arb(0)) for i in range(L))
    res = dict(passed=False, r=r, YF=ynorm, normY=normY, hist=[])
    rr = arb(r)
    for it in range(iters):
        zb = box_params(z0, C, rr)
        _, Jb, _, _ = scaled_FJ(JnJ, zb)
        E = arb_mat([[1 if i == j else 0 for j in range(L)] for i in range(L)]) - Ymid * to_mat(Jb)
        rows = [sum((abs_up(E[i, j]) for j in range(L)), arb(0)) for i in range(L)]
        nE = max(rows)
        bounds = [abs_up(YF[i, 0]) + rows[i] * rr for i in range(L)]
        ok = all(b < rr for b in bounds)
        res["hist"].append(dict(r=rr, nE=nE, bmax=max(bounds), ok=bool(ok)))
        log("  pass %d: r %s  ‖I - YJ‖_inf %s  max bound %s  %s  (‖Y‖ %s, ‖YF‖ %s)" % (
            it, rr.str(3, radius=False), nE.str(3, radius=False), max(bounds).str(3, radius=False),
            "INSIDE" if ok else "NOT inside", normY.str(3, radius=False), ynorm.str(3, radius=False)))
        if not ok:
            break
        res.update(passed=True, nE=nE, bounds=bounds)
        rr = max(bounds) * 2
    if res["passed"]:
        b = res["bounds"]
        res["zbox"] = [z0[j] + arb(0, (C[j] * b[j]).upper()) for j in range(L)]
        res["Delta"] = res["zbox"][L - 1]
    res["seconds"] = time.time() - t0
    return res


# ---------------------------------------------------------------- checks

def eval_poly(S, x, cut):
    """value and x-derivative-free polynomial value of series S at x (arb), orders <= cut"""
    pw = np.empty(cut + 1, dtype=object)
    pw[0] = arb(1)
    for k in range(1, cut + 1):
        pw[k] = pw[k - 1] * x
    v = np.einsum("j,jm->m", pw, S.v[:cut + 1])
    kw = np.array([arb(0)] + [k * pw[k - 1] for k in range(1, cut + 1)], dtype=object)
    return v, np.einsum("j,jm->m", kw, S.v[:cut + 1])


def ode_rows(p, m, c, px, mx, cx, x, om, n, Do, De):
    """the rows E1, E3, E4 of the system in the header (B solved from E5 here): each row's largest |term sum| over its largest term.
    Written from the header's equations, not from the recurrences."""
    M = len(p)
    nm1 = n - 1
    q = np.array([((x - c[i]) * p[i] ** 2 + (x + c[i]) * m[i] ** 2) / x for i in range(M)], dtype=object)
    Am = om * De - np.diag(nm1 + q)
    B = solve_vec(Am, -nm1 * (zeros(M) + 1))
    G = np.array([nm1 * c[i] * (1 / B[i] - 1) for i in range(M)], dtype=object)
    pt, mt = Do.dot(p), Do.dot(m)
    res = []
    for i in range(M):
        t1 = [x * cx[i], -G[i]]
        t3 = [x * (x - c[i]) * px[i], om * x * pt[i], -G[i] * p[i], c[i] * p[i], -(n / 2) * c[i] * (p[i] + m[i])]
        t4 = [x * (x + c[i]) * mx[i], om * x * mt[i], G[i] * m[i], -c[i] * m[i], (n / 2) * c[i] * (p[i] + m[i])]
        for tl in (t1, t3, t4):
            tot = sum(tl, arb(0))
            sc = max(abs_up(t) for t in tl)
            res.append(abs_up(tot) / sc)
    return max(res)


def check_ode(Jn, z):
    """the series against the equations: horizon at x 0.8, 0.9 (series in t), centre at x 0.2, 0.45, 0.6"""
    Jn.rows(z, jac=False, keep=True)
    L = Jn.last
    M = Jn.M
    om = Jn.tp / z[3 * M]
    out = {}
    for x in (arb("0.8"), arb("0.9")):
        t = 1 - x * x
        u, ut = eval_poly(L["U"], t, Jn.ks)
        v, vt = eval_poly(L["V"], t, Jn.ks)
        c, ct = eval_poly(L["c"], t, Jn.ks)
        dt = -2 * x
        ux, vx, cx = ut * dt, vt * dt, ct * dt
        p, m = (u + x * v) / 2, (u - x * v) / 2
        px, mx = (ux + v + x * vx) / 2, (ux - v - x * vx) / 2
        out["h%s" % x.str(2, radius=False)] = ode_rows(p, m, c, px, mx, cx, x, om, Jn.n, Jn.Do, Jn.De)
    for x in (arb("0.2"), arb("0.45"), arb("0.6")):
        p, px = eval_poly(L["pp"], x, Jn.K)
        m, mx = eval_poly(L["mm"], x, Jn.K)
        c, cx = eval_poly(L["cc"], x, Jn.K)
        out["c%s" % x.str(2, radius=False)] = ode_rows(p, m, c, px, mx, cx, x, om, Jn.n, Jn.Do, Jn.De)
    return out


def check_tail(o, z, cuts_h=(100, 130, 160, 190, 220), cuts_c=(200, 260, 320, 380), extra=60):
    """TH against the orders it covers: the series is formed `extra` orders past the largest cut; at each cut the bound
    (tail_bound at that cut) must be at least the actual sum of |S_k| x^k over cut < k <= the end. Also the observed growth
    ratio (the largest over the last orders of (|S_{k+10}|/|S_k|)^(1/10)) against lam. Returns a list of rows and a pass flag."""
    ksb, Kb = max(cuts_h) + extra, max(cuts_c) + extra
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=ksb, K=Kb, lam=float(o.get("lam", 1.5)),
              lamc=float(o.get("lamc", 1.0)), tail=False)
    Jn.mut = ""
    Jn.rows(z, jac=True, keep=False)
    L = Jn.last
    rows, ok = [], True
    mutate_tail = o.get("mutate") == "tail"
    for nm, cuts, x, top, lam in (("U", cuts_h, Jn.tl, ksb, Jn.lam), ("V", cuts_h, Jn.tl, ksb, Jn.lam),
                                  ("c", cuts_h, Jn.tl, ksb, Jn.lam), ("pp", cuts_c, Jn.xl, Kb, Jn.lamc),
                                  ("cc", cuts_c, Jn.xl, Kb, Jn.lamc)):
        S = L[nm]
        for cut in cuts:
            tv, tt = tail_bound(S, x, cut, arb(lam))
            if mutate_tail:
                tv, tt = tv * 0, tt * 0
            for i in range(Jn.M):
                act = sum((abs_up(S.v[k, i]) * x ** k for k in range(cut + 1, top + 1)), arb(0))
                actt = max([sum((abs_up(S.t[k, i, j]) * x ** k for k in range(cut + 1, top + 1)), arb(0)) for j in range(S.t.shape[2])])
                tt_i = max(tt[i, j] for j in range(tt.shape[1]))
                good = bool(act <= tv[i]) and bool(actt <= tt_i)
                ok &= good
                if i == 0:
                    rows.append((nm, cut, float(tv[i].mid()), float(act.mid()), float((tv[i] / act).mid()) if act != 0 else math.inf, good))
    # observed growth
    gr = {}
    for nm, top in (("U", ksb), ("c", ksb), ("pp", Kb), ("cc", Kb)):
        S = L[nm]
        r = 0.0
        for k in range(top - 60, top - 10):
            a, b = abs_up(S.v[k, 0]), abs_up(S.v[k + 10, 0])
            if a > 0 and b > 0:
                r = max(r, float(((b / a).mid()) ** 0.1))
        gr[nm] = r
    return rows, gr, ok


def cross_mpfr(o, z, ks=60, K=100):
    """F and J against join2_mp.py (mpfr, 420 bits, an older and separately written arithmetic of the same recurrences):
    relative differences of every entry of F_s and J_s at z (tails off both sides)"""
    import gmpy2
    from gmpy2 import mpfr
    import join2_mp as jm
    jm.setprec(420)
    M = int(o.get("M", 3))
    Ja = Join(o.get("D", "50"), M, o.get("xl", "0.7"), ks=ks, K=K, tail=False)
    Fa, Ja_ = Ja.rows(z)
    Jm = jm.Join(float(o.get("D", "50")), M, xl=o.get("xl", "0.7"), ks=ks, K=K, a=0)
    zm = np.array([mpfr(x.str(120, radius=False)) for x in z], dtype=object)
    Fm, Jm_ = Jm.rows(zm)
    worst = 0.0
    scl = max(abs(float(x)) for x in Fm.flat)
    for i in range(len(Fm)):
        d = abs(float(Fa[i].mid() - arb(str(Fm[i]))))
        worst = max(worst, d / max(scl, 1e-30))
    wj = 0.0
    sj = max(abs(float(x)) for x in Jm_.flat)
    for i in range(Jm_.shape[0]):
        for j in range(Jm_.shape[1]):
            d = abs(float(Ja_[i, j].mid() - arb(str(Jm_[i, j]))))
            wj = max(wj, d / sj)
    return worst, wj


def check_fd(o, z, ks=100, K=160):
    """J against central differences of F (arb, step 1e-100 times |z_j| + 1e-3), tails off, every column"""
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=ks, K=K, tail=False)
    Jn.mut = o.get("mutate", "")
    F0, J0 = Jn.rows(z)
    L = len(z)
    worst = 0.0
    for j in range(L):
        h = arb("1e-100") * (abs(z[j]) + arb("1e-3"))
        zp, zm = z.copy(), z.copy()
        zp[j] = zp[j] + h
        zm[j] = zm[j] - h
        Fp, _ = Jn.rows(zp, jac=False)
        Fm, _ = Jn.rows(zm, jac=False)
        sc = max(abs_up(J0[i, j]) for i in range(L))
        for i in range(L):
            dq = (Fp[i] - Fm[i]) / (2 * h)
            worst = max(worst, float(abs_up(dq - J0[i, j]) / sc))
    return worst


def run_checks(o):
    """the checks; prints PASS/FAIL lines and returns True when every one passes (a mutation named in --mutate must make one fail)"""
    mut = o.get("mutate", "")
    z, _ = load_z(o["state"])
    ok = True

    def verdict(name, good, line):
        nonlocal ok
        ok &= bool(good)
        print("%s %s: %s" % ("PASS" if good else "FAIL", name, line), flush=True)

    t0 = time.time()
    a, b = cross_mpfr(o, z)
    mm = a  # the mutated Join is the arb one: build it with the mutation
    if mut:
        Ja = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=60, K=100, tail=False)
        Ja.mut = mut
        import join2_mp as jm
        from gmpy2 import mpfr
        Fa, Jam = Ja.rows(z)
        Jm = jm.Join(float(o.get("D", "50")), int(o.get("M", 3)), xl=o.get("xl", "0.7"), ks=60, K=100, a=0)
        zm = np.array([mpfr(x.str(120, radius=False)) for x in z], dtype=object)
        Fm, Jmm = Jm.rows(zm)
        sc = max(abs(float(x)) for x in Fm.flat)
        a = max(abs(float(Fa[i].mid() - arb(str(Fm[i])))) for i in range(len(Fm))) / max(sc, 1e-30)
        sj = max(abs(float(x)) for x in Jmm.flat)
        b = max(abs(float(Jam[i, j].mid() - arb(str(Jmm[i, j])))) for i in range(Jmm.shape[0]) for j in range(Jmm.shape[1])) / sj
    verdict("1 F_s and J_s against join2_mp.py (mpfr, 420 bits; ks 60, K 100; tails off)", max(a, b) < 1e-50,
            "largest relative difference F %.1e, J %.1e, bar 1e-50 (%.0f s)" % (a, b, time.time() - t0))
    t0 = time.time()
    Jn = make_join(o, mut)
    od = check_ode(Jn, z)
    verdict("2 the series against the equations E1, E3, E4 (own residual, B from E5)", max(od.values()) < 1e-60,
            ", ".join("%s %.1e" % kv for kv in od.items()) + ", bar 1e-60 (%.0f s)" % (time.time() - t0))
    t0 = time.time()
    fd = check_fd(dict(o), z)
    verdict("3 J against central differences of F (all 10 columns, step 1e-100; ks 100, K 160)", fd < 1e-60,
            "largest column error over the column's largest entry %.1e, bar 1e-60 (%.0f s)" % (fd, time.time() - t0))
    dv = divisors(Jn, z, log=lambda *a: print("   ", *a))
    verdict("4 divisors: no L_k, M0 or 1 + X_0 singular", dv["ok"] and dv["sigma_min_L"] > 1e-3,
            "smallest sigma_min(L_k) >= %s at k = %d, Re part positive from k > %s" % (
                dv["sigma_min_L"].str(3, radius=False), dv["k_at"], dv["k_real_part"].str(4, radius=False)))
    t0 = time.time()
    rows, gr, tok = check_tail(o, z)
    worst = min(r[4] for r in rows)
    for r in rows:
        if r[4] == worst:
            print("    closest to equality: %s cut %d: TH bound %.2e, actual %.2e (ratio %.2f)" % (r[0], r[1], r[2], r[3], r[4]))
    print("    observed growth ratios (last orders): " + ", ".join("%s %.3f" % kv for kv in gr.items()) + "; TH lam %s, lamc %s" % (
        o.get("lam", "1.5"), o.get("lamc", "1.0")))
    verdict("5 TH against the orders it covers (5 horizon cuts, 4 centre cuts, 60 orders past each)", tok,
            "smallest bound/actual %.2f, the worst observed ratio %.3f below lam (%.0f s)" % (worst, max(gr.values()), time.time() - t0))
    print("checks:", "PASS" if ok else "FAIL", "mutate=%s" % (mut or "none"))
    return ok


# ---------------------------------------------------------------- command line

def opts(argv):
    o = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            o[k] = v if v != "" else "1"
    return o


def load_z(path):
    d = json.load(open(path))
    return np.array([arb(x) for x in d["z"]], dtype=object), d


def save_z(path, z, extra=None):
    d = dict(extra or {})
    d["z"] = [x.str(300, radius=False) if x.rad() == 0 else x.mid().str(300, radius=False) for x in z]
    json.dump(d, open(path, "w"), indent=1)


def make_join(o, mut=""):
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=int(o.get("ks", 220)), K=int(o.get("K", 380)),
              lam=float(o.get("lam", 1.5)), lamc=float(o.get("lamc", 1.0)))
    Jn.mut = mut
    return Jn


def main(argv):
    o = opts(argv)
    setprec(int(o.get("bits", BITS)))
    mut = o.get("mutate", "")
    if "polish" in o:
        Jn = make_join(o, mut)
        z, d = load_z(o["state"])
        z = newton_polish(Jn, z, steps=int(o.get("steps", 6)))
        save_z(o["out"], z, dict(D=o.get("D", "50"), M=Jn.M, xl=o.get("xl", "0.7"), ks=Jn.ks, K=Jn.K, bits=BITS))
        return 0
    if "check" in o:
        return 0 if run_checks(o) else 1
    if "divisors" in o:
        Jn = make_join(o, mut)
        z, _ = load_z(o["state"])
        out = divisors(Jn, z)
        return 0 if out["ok"] else 1
    if "pilot" in o:
        Jn = make_join(o, mut)
        z, _ = load_z(o["state"])
        t0 = time.time()
        F, _ = Jn.rows(z, jac=False)
        print("pilot: max|F| %s, ball radius %s (%.0f s)" % (max(abs_up(x) for x in F).str(4, radius=False),
                                                         max(x.rad() for x in F).str(3, radius=False), time.time() - t0))
        return 0
    if "certify" in o:
        Jn = make_join(o, mut)
        z, d = load_z(o["state"])
        r = float(o["r"])
        if mut == "box":
            C = scale_vectors(Jn.n, Jn.M)[1]
            z = np.array([z[j] + C[j] * arb("1e-3") for j in range(len(z))], dtype=object)
        oF = dict(o, ks=o.get("ksF", "320"), K=o.get("KF", "520"))
        JnF = make_join(oF, mut)
        res = krawczyk(JnF, Jn, z, arb(o["r"]), iters=int(o.get("iters", 3)))
        print("passed:", res["passed"])
        if res["passed"]:
            lo, hi = outward(res["Delta"], 40)
            print("Delta in [%s, %s]" % (lo, hi))
        return 0 if res["passed"] else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
