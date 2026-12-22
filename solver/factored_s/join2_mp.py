"""Two-series join of form S at small M (#1128, step 1 of notes/SLAVING_REVIEW.md section 8): one centre series F0 to x_l and
the horizon element A0, no interior node, no pinned harmonic.

Unknowns z = (p1, c0, m_h, Delta), 3M + 1 numbers (p1 and m_h odd fields, c0 even, each M samples at theta_i = i pi/M on the
half period). Rows: F_h(m_h, Delta) - F_c(p1, c0, Delta) at x_l in p, m, c (3M, the horizon block of hp's residual with the
last node replaced by the centre series), and the phase row sum_i sin(theta_i) p1_i (hp's own, hpkernel/driver.py
phase_weights).

  - F_c is form_s.rs centre_series_s (the recurrence of interior_s.centre0, here in 130 digits): p = p1 x + ..., m = -p1 x +
    ..., c = c0 + ..., with B = 1/a^2 slaved order by order.
  - F_h is the Moebius horizon series of mobius_mp.py (t = (1 - z)/(1 + a z), a = 1) in U, V, c, formed to order ks, with
    p = (U + x V)/2, m = (U - x V)/2. The series is A0 alone: ks < N = n/2.
  - The Jacobian is exact: every series is formed with forward-mode tangents (one per parameter: m_h and omega for the
    horizon, p1, c0 and omega for the centre; Delta enters through omega = 2 pi/Delta), by the same recurrences, each
    product a convolution of values and tangents, each periodic solve a solve with the tangent right sides.

Arithmetic: gmpy2 mpfr at --bits (default 420, 126 digits), numpy object arrays. The recurrences are mobius_mp.HSeriesT.horizon
(re-ordered so that h(c - 1) and h c - e are formed once per order, not rebuilt: O(ks^2) in place of O(ks^3)) and
interior_s.centre0; --check compares each with its original (and with form S's rows).

With --a 0 and ks above N = n/2 the horizon series holds the band E A_1 (orders >= N), as hp's own horizon block does: that
is the control of notes/FACTORED_FORM_S.md section 11.6. With --a 1 and ks < N it is A0 alone.

    python3 join2_mp.py --check --state=STATE.npz [--mutate=centre|horizon|state|jac]     # exit 0; each mutation exits 1
    python3 join2_mp.py --solve --M=5 --D=1000 --state=STATE.npz [--a=1 --ks=170 --K=220 --bits=420] [--steps=N]
        [--pert=1e-3,1e-6] [--scan=1e-3,1e-2,1e-1] [--lm=1] [--out=PREFIX]
    --steps=0 reads J at the start; --lm=1 takes Levenberg-Marquardt steps in place of Newton's; --pert starts from the solution
    plus that size in the scaled variables, in one fixed random direction; --scan holds Delta at the solution's plus that and
    solves the other unknowns by minimum-norm Newton. PREFIX.log and PREFIX.json are the record; join2_table.py reads the json.
"""
import json
import sys
import time

import gmpy2
import mpmath as mp
import numpy as np
from gmpy2 import mpfr

BITS = 420
TWO_PI_DD = (6.283185307179586, 2.4492935982947064e-16)


def setprec(bits):
    global BITS
    BITS = bits
    gmpy2.get_context().precision = bits
    mp.mp.prec = bits + 20


# ---------------------------------------------------------------- constants

def zeros(*shape):
    return np.full(shape, mpfr(0), dtype=object)


def dmat(M, odd):
    """d/dtheta on the half grid theta_i = i pi/M of N = 2M points: odd = antiperiodic field (mobius_mp.dmat_odd_mp), else
    period pi (dmat_even_mp's twin, hp's form_s.dmat_even: the folded matrix of the full grid)"""
    N = 2 * M
    Dm = zeros(M, M)
    pi = gmpy2.const_pi()
    for i in range(M):
        for j in range(M):
            v = mpfr(0)
            for jj, sgn in ((j, 1), (j + M, -1 if odd else 1)):
                if jj != i:
                    d = i - jj
                    v += sgn * mpfr(1) / 2 * (-1) ** abs(d) / gmpy2.tan(d * pi / N)
            Dm[i, j] = v
    return Dm


def solve_mat(A, B):
    """A^-1 B by Gauss-Jordan with partial pivoting (mpfr object arrays; B is (M, r))"""
    M = A.shape[0]
    Ab = np.concatenate([A.copy(), B.copy()], axis=1)
    for c in range(M):
        piv = max(range(c, M), key=lambda r: abs(Ab[r, c]))
        if piv != c:
            Ab[[c, piv]] = Ab[[piv, c]]
        Ab[c] = Ab[c] / Ab[c, c]
        for r in range(M):
            if r != c and Ab[r, c] != 0:
                Ab[r] = Ab[r] - Ab[r, c] * Ab[c]
    return Ab[:, M:]


# ---------------------------------------------------------------- pairs (value (M,), tangent (M, nt))

def padd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def psub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def pscl(a, s):
    return (a[0] * s, a[1] * s)


def pmul(a, b):
    return (a[0] * b[0], a[0][:, None] * b[1] + a[1] * b[0][:, None])


def pdiv(a, b):
    v = a[0] / b[0]
    return (v, (a[1] - v[:, None] * b[1]) / b[0][:, None])


def pmv(Mat, a):
    return (Mat.dot(a[0]), Mat.dot(a[1]))


class Om:
    """omega as a parameter: value and the index of its tangent column"""

    def __init__(self, v, io):
        self.v, self.io = v, io

    def mv(self, Mat, a):
        """omega Mat a, as a pair"""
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


# ---------------------------------------------------------------- horizon element A0

def horizon(n, M, a, ks, om, Q0, Do, De, de_one=False, mut=""):
    """U, V, X, G, c series in t (Moebius a) to order ks: (U, V, c) as Ser, with tangents of Q0 (nt columns incl. omega's)"""
    nt = Q0[1].shape[1]
    a = mpfr(a)
    K = ks + 3
    h = [1 / (1 + a), (a - 1) / (1 + a), -a / (1 + a)]
    e = [1 / (1 + a), -2 / (1 + a), 1 / (1 + a)]
    zl = zeros(K)
    zl[0] = mpfr(1)
    for j in range(1, K):
        zl[j] = (-a) ** j - (-a) ** (j - 1)
    if mut == "horizon":
        zl[1] = zl[1] * (1 + mpfr(10) ** -30)
    U, V, X, G, c, q, dU, dV, hc1, hce, cVV, cUV = (Ser(K + 1, M, nt) for _ in range(12))
    one = zeros(M) + 1
    c.set(0, (one, zeros(M, nt)))
    nm1 = mpfr(n - 1)
    Qn = Q0
    Ainv = None
    for k in range(0, ks + 1):
        U.set(k, pscl(Qn, mpfr(1) / 2))
        V.set(k, pscl(Qn, -mpfr(1) / 2))
        UU = conv(U, U, k)
        VV = conv(V, V, k)
        # sum_j z_j (V V)_{k-j}: the cached products of lower orders and the current one
        zVV = padd(pscl(VV, zl[0]), convc(zl, cVV, k, 1, k) if k >= 1 else pzero(M, nt))
        UV = conv(U, V, k)
        cUVk = padd(conv(c, cUV, k, 1, k) if k >= 1 else pzero(M, nt), UV)  # c_0 = 1
        q.set(k, psub(pscl(padd(UU, zVV), mpfr(1) / 2), cUVk))
        # X_k: (omega De - (n-1) - q_0) X_k = q_k + sum_{j>=1} q_j X_{k-j}
        rhs = padd(q.get(k), conv(q, X, k, 1, k)) if k >= 1 else q.get(0)
        q0 = q.get(0)
        if k == 0 and de_one:
            rhs = psub(rhs, om.mv(De, (one, zeros(M, nt))))
        if k == 0:
            Am = om.v * De - np.diag(nm1 + q0[0])
            Ainv = solve_mat(Am, np.eye(M, dtype=object) * mpfr(1) + zeros(M, M))  # inverse
        xv = Ainv.dot(rhs[0])
        d = -q0[1] * xv[:, None]
        d[:, om.io] = d[:, om.io] + De.dot(xv)
        X.set(k, (xv, Ainv.dot(rhs[1] - d)))
        # G_k (1 + X_0) = -(n-1) [c X]_k - sum_{j<k} G_j X_{k-j}
        cX = conv(c, X, k)
        GX = conv(G, X, k, 0, k - 1) if k >= 1 else pzero(M, nt)
        X0 = X.get(0)
        G.set(k, pdiv(psub(pscl(cX, -nm1), GX), (X0[0] + 1, X0[1])))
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
        hce.set(j, (t2[0] - (e[j] if j < 3 else 0), t2[1]))
        # (A + B)_k with the provisional U_k, V_k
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
        # P_k: (omega Do + diag(k (1 + a + 2 c_1)/(1 + a) - G_0 - (n/2 - 1))) P_k = -r
        c1, G0 = c.get(1), G.get(0)
        dk = psub(pscl(c1, 2 * k / (1 + a)), G0)
        dkv = dk[0] + (k * (1 + a) / (1 + a) - (mpfr(n) / 2 - 1))
        Lm = om.v * Do + np.diag(dkv)
        Linv = solve_mat(Lm, np.diag(zeros(M) + 1))
        Pv = Linv.dot(-r[0])
        # L dP = -dr - (dL/dp) P
        d = dk[1] * Pv[:, None]
        d[:, om.io] = d[:, om.io] + Do.dot(Pv)
        P = (Pv, Linv.dot(-r[1] - d))
        U.set(k, padd(U.get(k), pscl(P, mpfr(1) / 2)))
        V.set(k, padd(V.get(k), pscl(P, mpfr(1) / 2)))
        if k >= 1:
            dU.set(k - 1, pscl(U.get(k), k))
            dV.set(k - 1, pscl(V.get(k), k))
        cVV.set(k, conv(V, V, k))
        cUV.set(k, conv(U, V, k))
        # Q_{k+1} from A_k with U_{k+1} = V_{k+1} = 0
        dU.set(k, pzero(M, nt))
        dV.set(k, pzero(M, nt))
        s = pzero(M, nt)
        for i in range(0, min(k, 2) + 1):
            m = k - i
            s = padd(s, pscl(psub(dU.get(m), conv(c, dV, m)), h[i]))
        A0 = psub(padd(pscl(s, -2), om.mv(Do, U.get(k))), conv(G, V, k))
        Qn = pscl(A0, 1 / (2 * h[0] * (k + 1)))
    return U, V, c


def sum_series(S, x, ks):
    """sum_{k<=ks} S_k x^k as a pair"""
    pw = np.empty(ks + 1, dtype=object)
    pw[0] = mpfr(1)
    for k in range(1, ks + 1):
        pw[k] = pw[k - 1] * x
    return (np.einsum("j,jm->m", pw, S.v[:ks + 1]), np.einsum("j,jmt->mt", pw, S.t[:ks + 1]))


# ---------------------------------------------------------------- centre series F0

def centre(n, M, K, om, p1, c0, Do, De, mut=""):
    """F0 = form S's regular centre series: p = p1 x + ..., m = -p1 x + ..., c = c0 + ...; p1 = (v, t), c0 = (v, t) pairs with
    nt columns; returns Ser for p, m, c, B"""
    nt = p1[1].shape[1]
    nm1 = mpfr(n - 1)
    nh = mpfr(n) / 2
    pp, mm, cc, bb, ia, q, dmx = (Ser(K + 2, M, nt) for _ in range(7))
    one = zeros(M) + 1
    bb.set(0, (one, zeros(M, nt)))
    ia.set(0, (one, zeros(M, nt)))
    cc.set(0, c0)
    pp.set(1, p1)
    mm.set(1, pscl(p1, -1))
    Am = om.v * De - np.diag(zeros(M) + nm1)
    Ainv = solve_mat(Am, np.diag(zeros(M) + 1))
    # d(Ainv)/d omega = -Ainv De Ainv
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
        det = -(k - 1) * (k - 1 + mpfr(n))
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


def _conv_w(A, B, k, lo, hi, wf):
    """sum_{j=lo}^{hi} wf(j) A_j B_{k-j}"""
    M, nt = A.v.shape[1], A.t.shape[2]
    w = np.array([mpfr(wf(j)) for j in range(lo, hi + 1)], dtype=object)
    Av, At = A.v[lo:hi + 1], A.t[lo:hi + 1]
    Bv, Bt = B.v[k - hi:k - lo + 1][::-1], B.t[k - hi:k - lo + 1][::-1]
    return (np.einsum("j,jm,jm->m", w, Av, Bv),
            np.einsum("j,jm,jmt->mt", w, Av, Bt) + np.einsum("j,jmt,jm->mt", w, At, Bv))


# ---------------------------------------------------------------- the join

def to_mp(x):
    """mpfr to an mpmath number (exact)"""
    man, ex = x.as_mantissa_exp()
    return mp.ldexp(mp.mpf(int(man)), int(ex))


def to_fr(x):
    """an mpmath number to mpfr (exact at BITS >= its precision)"""
    sign, man, ex, bc = x._mpf_
    if not man:
        return mpfr(0)
    v = mpfr(int(man)) * mpfr(2) ** int(ex)
    return -v if sign else v


class Join:
    """The M-truncated two-series join at one D: rows(z) gives F and the exact Jacobian"""

    def __init__(self, D, M, xl="0.7", ks=170, K=220, a=1, two_pi="exact"):
        self.D, self.M, self.n = D, M, mpfr(D) - 2
        self.xl, self.ks, self.K, self.a = mpfr(xl), ks, K, mpfr(a)
        self.Do, self.De = dmat(M, True), dmat(M, False)
        pi = gmpy2.const_pi()
        self.pi = pi
        # hp's omega = 2 pi/Delta carries 2 pi as multidouble's DD::TWO_PI (hi + lo, 9.5e-34 relative): "dd" forms that
        self.tp = 2 * pi if two_pi == "exact" else mpfr(TWO_PI_DD[0]) + mpfr(TWO_PI_DD[1])
        self.sin = np.array([gmpy2.sin(i * pi / M) for i in range(M)], dtype=object)
        self.tl = (1 - self.xl ** 2) / (1 + self.a * self.xl ** 2)
        self.mut = ""
        self.last = {}

    def rows(self, z, jac=True):
        """z = (p1 (M), c0 (M), m_h (M), Delta): (F (3M + 1), J (3M + 1, 3M + 1)); jac False: J is None and no tangents"""
        M, n = self.M, self.n
        p1, c0, mh, Dl = z[:M], z[M:2 * M], z[2 * M:3 * M], z[3 * M]
        om_v = self.tp / Dl
        ntH, ntC = (M + 1, 2 * M + 1) if jac else (1, 1)
        ioH, ioC = (M, 2 * M) if jac else (0, 0)
        Q0v, Q0t = 2 * mh, zeros(M, ntH)
        p1t, c0t = zeros(M, ntC), zeros(M, ntC)
        if jac:
            for i in range(M):
                Q0t[i, i] = mpfr(2)
                p1t[i, i] = mpfr(1)
                c0t[i, M + i] = mpfr(1)
        U, V, c = horizon(n, M, self.a, self.ks, Om(om_v, ioH), (Q0v, Q0t), self.Do, self.De, mut=self.mut)
        pp, mm, cc, bb = centre(n, M, self.K, Om(om_v, ioC), (p1, p1t), (c0, c0t), self.Do, self.De, mut=self.mut)
        xs = -self.xl if self.mut == "state" else self.xl
        Uh, Vh, ch = (sum_series(S, self.tl, self.ks) for S in (U, V, c))
        ph = pscl(padd(Uh, pscl(Vh, xs)), mpfr(1) / 2)
        mhh = pscl(psub(Uh, pscl(Vh, xs)), mpfr(1) / 2)
        pc, mc, cc_ = (sum_series(S, self.xl, self.K) for S in (pp, mm, cc))
        self.last = dict(tail=[max(abs(S.v[self.ks][i]) * self.tl ** self.ks for i in range(M)) for S in (U, V, c)],
                         tailc=[max(abs(S.v[self.K][i]) * self.xl ** self.K for i in range(M)) for S in (pp, mm, cc)])
        Fv = np.concatenate([ph[0] - pc[0], mhh[0] - mc[0], ch[0] - cc_[0], [np.dot(self.sin, p1)]])
        if not jac:
            return Fv, None
        L = 3 * M + 1
        J = zeros(L, L)
        dwdD = -om_v / Dl
        for blk, (h, cn) in enumerate(((ph, pc), (mhh, mc), (ch, cc_))):
            r0 = blk * M
            J[r0:r0 + M, 0:M] = -cn[1][:, 0:M]
            J[r0:r0 + M, M:2 * M] = -cn[1][:, M:2 * M]
            J[r0:r0 + M, 2 * M:3 * M] = h[1][:, 0:M]
            J[r0:r0 + M, 3 * M] = (h[1][:, M] - cn[1][:, 2 * M]) * dwdD
        J[3 * M, 0:M] = self.sin
        if self.mut == "jac":
            J[:, 3 * M] = -J[:, 3 * M]
        return Fv, J


def split(z, M):
    return z[:M], z[M:2 * M], z[2 * M:3 * M], z[3 * M]


def scale_vectors(n, M):
    """the scaled variables of hp/form_s.py scale_s: y = sqrt(n) p1, (c0 - 1) n, sqrt(n) m_h, Delta; rows sqrt(n) (p, m),
    n (c), 1 (phase): J_s = R J C with R = diag(row scales), C = diag(d z/d y)"""
    sn = gmpy2.sqrt(mpfr(n))
    R = np.array([sn] * (2 * M) + [mpfr(n)] * M + [mpfr(1)], dtype=object)
    C = np.array([1 / sn] * M + [1 / mpfr(n)] * M + [1 / sn] * M + [mpfr(1)], dtype=object)
    return R, C


def lu_solve(J, b):
    return solve_mat(J, b[:, None])[:, 0]


def svd(J, dps=None):
    """singular values (descending) and right singular vectors (columns) of an mpfr matrix, by mpmath at the working precision"""
    A = mp.matrix(J.shape[0], J.shape[1])
    for i in range(J.shape[0]):
        for j in range(J.shape[1]):
            A[i, j] = to_mp(J[i, j])
    U, S, Vt = mp.svd_r(A)
    return S, Vt, U


def maxabs(v):
    return max(abs(x) for x in v)


def lg(x):
    x = abs(x)
    return float(mp.log10(to_mp(x) if isinstance(x, type(mpfr(0))) else x)) if x > 0 else -999.0


# ---------------------------------------------------------------- states and harmonics

PARTS = ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7")


def load_state(path):
    """(meta, z) with z = (p1, c0, m_h, Delta) as mpfr arrays at the state's full precision (parts summed exactly where
    they fit) and the nodes' (p, m, c) in node"""
    d = np.load(path, allow_pickle=True)
    mt = json.loads(str(d["meta"]))
    parts = [d[k] for k in PARTS if k in d.files]
    M, K = int(mt["M"]), len(mt["nodes"])
    L = len(parts[0])
    full = np.array([mp_sum([p[i] for p in parts]) for i in range(L)], dtype=object)
    z = np.concatenate([full[:2 * M], full[2 * M + 3 * M * K:2 * M + 3 * M * K + M], full[L - 1:]])
    return mt, z, full


def mp_sum(vals):
    s = mpfr(0)
    for v in vals:
        s += mpfr(float(v))
    return s


def resample(f, M_to, odd):
    """values of a field on the half grid i pi/M0 (M0 = len f), kept at the harmonics k <= M_to of its parity (odd: k odd,
    even: k even), as values on the half grid i pi/M_to. float64 only: it makes a start, not a result."""
    f = np.array([float(x) for x in f])
    M0 = len(f)
    full = np.r_[f, -f] if odd else np.r_[f, f]
    c = np.fft.fft(full) / (2 * M0)
    th = np.arange(M_to) * np.pi / M_to
    out = np.zeros(M_to)
    for k in range(0, M0 + 1):
        if (k % 2 == 1) != odd or k > M_to:
            continue
        ck = c[k % (2 * M0)]
        if k == M0 and M0 == len(f):
            ck = c[M0]
        w = 1.0 if k == 0 else 2.0
        out += w * (ck * np.exp(1j * k * th)).real
    return out


def start_from_state(mt_z, M_to):
    z, M0 = mt_z
    p1 = resample(z[:M0], M_to, True)
    c0 = resample(z[M0:2 * M0], M_to, False)
    mh = resample(z[2 * M0:3 * M0], M_to, True)
    return np.array([mpfr(float(x)) for x in np.r_[p1, c0, mh]] + [z[3 * M0]], dtype=object)


def harmonics(M, odd):
    """the harmonics a field of M half-grid samples holds: (list of k with cos and sin, Nyquist k or None)"""
    ks = [k for k in range(0, M + 1) if (k % 2 == 1) == odd]
    ny = M if (M % 2 == 1) == odd else None
    return [k for k in ks if k != ny], ny


def fourier_blocks(v, M, odd):
    """cos and sin coefficients (a_k, b_k) of M half-grid samples (float64) at the harmonics of harmonics(M, odd):
    the basis is orthogonal on the grid; returns {k: (a_k, b_k)} and the matrix from the samples to the (a, b) list"""
    ks, ny = harmonics(M, odd)
    th = np.arange(M) * np.pi / M
    rows, names = [], []
    for k in ks:
        if k == 0:
            rows.append(np.ones(M) / M)
            names.append((0, "a"))
        else:
            rows.append(2 * np.cos(k * th) / M)
            names.append((k, "a"))
            rows.append(2 * np.sin(k * th) / M)
            names.append((k, "b"))
    if ny is not None:
        rows.append(np.cos(ny * th) / M)
        names.append((ny, "a"))
    return np.array(rows), names


# ---------------------------------------------------------------- checks

def eval_pair(S, x, K, deriv=False):
    pw = np.empty(K + 1, dtype=object)
    pw[0] = mpfr(1)
    for k in range(1, K + 1):
        pw[k] = pw[k - 1] * x
    v = np.einsum("j,jm->m", pw, S.v[:K + 1])
    if not deriv:
        return v
    kw = np.array([mpfr(0)] + [k * pw[k - 1] for k in range(1, K + 1)], dtype=object)
    return v, np.einsum("j,jm->m", kw, S.v[:K + 1])


def eq_residual(p, m, c, px, mx, cx, x, om, n, Do, De):
    """form S's rows E1, E3, E4 on the fields at x, with B from E5 solved here: the largest |row| over its largest term"""
    M = len(p)
    nm1 = n - 1
    q = ((x - c) * p * p + (x + c) * m * m) / x
    Am = om * De - np.diag(nm1 + q)
    B = solve_mat(Am, (-nm1 * (zeros(M) + 1))[:, None])[:, 0]
    G = nm1 * c * (1 / B - 1)
    pt, mt_ = Do.dot(p), Do.dot(m)
    t1 = [x * cx, -G]
    t3 = [x * (x - c) * px, om * x * pt, -G * p, c * p, -(n / 2) * c * (p + m)]
    t4 = [x * (x + c) * mx, om * x * mt_, G * m, -c * m, (n / 2) * c * (p + m)]
    res = []
    for tl in (t1, t3, t4):
        tot = sum(tl)
        sc = max(maxabs(t) for t in tl)
        res.append(maxabs(tot) / sc)
    return res


def series_equations(J, p1, c0, mh, Dl, pts_c, pts_h):
    """series' own residuals against form S's equations at interior points: (worst centre, worst horizon, per-point lists)"""
    M, n = J.M, J.n
    om = 2 * J.pi / Dl
    oc, oh = Om(om, 0), Om(om, 0)
    Q0 = (2 * mh, zeros(M, 1))
    z0 = lambda: zeros(M, 1)  # noqa: E731
    U, V, c = horizon(n, M, J.a, J.ks, oh, Q0, J.Do, J.De, mut=J.mut)
    pp, mm, cc, bb = centre(n, M, J.K, oc, (p1, z0()), (c0, z0()), J.Do, J.De, mut=J.mut)
    rc, rh = [], []
    for x in pts_c:
        x = mpfr(x)
        p, px = eval_pair(pp, x, J.K, True)
        m, mx = eval_pair(mm, x, J.K, True)
        c_, cx = eval_pair(cc, x, J.K, True)
        rc.append(max(eq_residual(p, m, c_, px, mx, cx, x, om, n, J.Do, J.De)))
    for x in pts_h:
        x = mpfr(x)
        t = (1 - x * x) / (1 + J.a * x * x)
        dt = -2 * x * (1 + J.a) / (1 + J.a * x * x) ** 2
        u, ut = eval_pair(U, t, J.ks, True)
        v, vt = eval_pair(V, t, J.ks, True)
        c_, ct = eval_pair(c, t, J.ks, True)
        ux, vx, cx = ut * dt, vt * dt, ct * dt
        p, m = (u + x * v) / 2, (u - x * v) / 2
        px, mx = (ux + v + x * vx) / 2, (ux - v - x * vx) / 2
        rh.append(max(eq_residual(p, m, c_, px, mx, cx, x, om, n, J.Do, J.De)))
    return rc, rh


def check(mut, state):
    """the three checks of the task; True when all pass"""
    ok = True
    mt, zs, full = load_state(state)
    M0 = int(mt["M"])
    Dst = mt.get("D_str", repr(mt["D"]))
    print("state %s D %s M %d" % (state, Dst, M0), flush=True)

    def verdict(name, good, line):
        nonlocal ok
        ok &= bool(good)
        print("%s %s: %s" % ("PASS" if good else "FAIL", name, line), flush=True)

    # 1a: the series satisfy the equations (the series' p, m, c against E1, E3, E4 with B solved here), M 8 at D 1000
    t0 = time.time()
    M = 8
    st = start_from_state((zs, M0), M)
    Jn = Join(Dst, M)
    Jn.mut = mut
    rc, rh = series_equations(Jn, st[:M], st[M:2 * M], st[2 * M:3 * M], st[3 * M], (0.2, 0.45, 0.6), (0.6, 0.7, 0.8, 0.9))
    bar_c, bar_h = mpfr("1e-55"), mpfr("1e-45")
    verdict("1a centre series' rows at x 0.2, 0.45, 0.6 (M %d, K %d)" % (M, Jn.K), max(rc) < bar_c,
            "%s, bar 1e-55 (%.0f s)" % (", ".join("1e%.1f" % lg(r) for r in rc), time.time() - t0))
    verdict("1a horizon series' rows at x 0.6, 0.7, 0.8, 0.9 (M %d, ks %d, a 1)" % (M, Jn.ks), max(rh) < bar_h,
            "%s, bar 1e-45" % ", ".join("1e%.1f" % lg(r) for r in rh))
    # 1b: against the independent implementations, M 4
    sys.path.insert(0, __file__.rsplit("/", 1)[0] + "/../inner_large_d")
    sys.path.insert(0, __file__.rsplit("/", 1)[0])
    import mobius_mp
    import interior_s
    M4, ks4, K4 = 4, 50, 60
    J4 = Join(Dst, M4, ks=ks4, K=K4)
    J4.mut = mut
    st4 = start_from_state((zs, M0), M4)
    om4 = 2 * J4.pi / st4[3 * M4]
    n = J4.n
    U, V, c = horizon(n, M4, J4.a, ks4, Om(om4, 0), (2 * st4[2 * M4:3 * M4], zeros(M4, 1)), J4.Do, J4.De, mut=mut)
    mp.mp.dps = 126
    o = mobius_mp.make(mp.mpf(Dst), M4, 1.0, backend="mp", ks=ks4)
    o.horizon(np.array([to_mp(2 * x) for x in st4[2 * M4:3 * M4]], dtype=object), to_mp(om4))
    err = max(abs(to_mp(S.v[k][i]) - o.series[nm][k][i]) / (abs(o.series[nm][k][i]) + mp.mpf(10) ** -30)
              for nm, S in (("U", U), ("V", V), ("c", c)) for k in range(ks4 + 1) for i in range(M4))
    verdict("1b horizon series against mobius_mp.py (M 4, ks 50)", err < mp.mpf("1e-100"),
            "largest relative difference %s, bar 1e-100" % mp.nstr(err, 3))
    pp, mm, cc, bb = centre(n, M4, K4, Om(om4, 0), (st4[:M4], zeros(M4, 1)), (st4[M4:2 * M4], zeros(M4, 1)), J4.Do,
                            J4.De, mut=mut)
    Dof = np.array([[float(x) for x in r] for r in J4.Do])
    Def = np.array([[float(x) for x in r] for r in J4.De])
    omf = float(om4)
    Ainv = np.linalg.inv(omf * Def - float(n - 1) * np.eye(M4))
    F0 = interior_s.centre0(np.array([float(x) for x in st4[:M4]]), np.array([float(x) for x in st4[M4:2 * M4]]), omf,
                            float(n), M4, K4, Dof, Ainv)
    worst = 0.0
    for nm, S in (("p", pp), ("m", mm), ("c", cc), ("B", bb)):
        for k in range(1, K4 + 1):
            ref = F0[nm][k]
            got = np.array([float(x) for x in S.v[k]])
            sc = max(np.abs(ref).max(), np.abs(got).max())
            # an order that vanishes by parity holds only the mpfr rounding (float64 holds exact zeros): skipped
            if sc < 1e-60 * max(np.abs(F0[nm][max(k - 2, 0):k]).max(), 1e-300):
                continue
            worst = max(worst, np.abs(got - ref).max() / sc)
    verdict("1b centre series against interior_s.centre0 in float64 (M 4, K 60)", worst < 1e-9,
            "largest per-order difference over the order's largest %.1e, bar 1e-9" % worst)
    # 2: the stored state at its own M 48: the join's rows vanish to the state's accuracy. hp's solves carry 2 pi as DD::TWO_PI;
    # the rows are formed with it (bar 1e-48, set from FACTORED_FORM_S section 5: 1e-51.7 with exact d/dtheta matrices) and with
    # exact 2 pi (control: must miss that bar, by the 2 pi gain, 1e-36)
    M = M0
    kf = int(mt["kfreeze"])
    odd_hi = [k for k in range(kf + 2, M, 2)]
    th = [i * mp.pi / M for i in range(M)]

    def harm_split(v, ks):
        vv = [to_mp(x) for x in v]
        part = [mp.mpf(0)] * M
        for k in ks:
            ck = mp.fsum(vv[i] * mp.expj(-k * th[i]) for i in range(M)) / M
            part = [part[i] + 2 * mp.re(ck * mp.expj(k * th[i])) for i in range(M)]
        return [vv[i] - part[i] for i in range(M)], max(abs(x) for x in part)

    res = {}
    for tp in ("dd", "exact"):
        t0 = time.time()
        J48 = Join(Dst, M0, two_pi=tp)
        J48.mut = mut
        F, _ = J48.rows(zs, jac=False)
        rp, held = harm_split(F[:M], odd_hi)
        rm = [to_mp(x) for x in F[M:2 * M]]
        rc_ = [to_mp(x) for x in F[2 * M:3 * M]]
        imposed = max(max(abs(x) for x in rp), max(abs(x) for x in rm), max(abs(x) for x in rc_))
        res[tp] = imposed
        line = ("2 pi %s: max |F| %.2e over p (harmonics <= %d), m, c; p %.2e m %.2e c %.2e; p's held harmonics %d..%d %.2e; "
                "series tails %.1e %.1e (horizon, centre) (%.0f s)" % (
                    tp, imposed, kf, max(abs(x) for x in rp), max(abs(x) for x in rm), max(abs(x) for x in rc_),
                    kf + 2, M - 1, held, max(J48.last["tail"]), max(J48.last["tailc"]), time.time() - t0))
        if tp == "dd":
            verdict("2 stored state, join rows, M %d, D %s, hp's 2 pi (state's F %.1e, bar 1e-48)" % (M, Dst, mt["F"]),
                    imposed < mp.mpf("1e-48"), line)
        else:
            verdict("2 control: exact 2 pi must miss the bar 1e-48 and stay below 1e-33",
                    mp.mpf("1e-48") < imposed < mp.mpf("1e-33"), line)
    # 3: the Jacobian against a central difference quotient, M 3, every column
    t0 = time.time()
    M3 = 3
    J3 = Join(Dst, M3)
    J3.mut = mut
    st3 = start_from_state((zs, M0), M3)
    F3, Jac = J3.rows(st3)
    h = mpfr(10) ** -35
    worst = mpfr(0)
    for j in range(3 * M3 + 1):
        zp, zm = st3.copy(), st3.copy()
        hj = h * (abs(st3[j]) + mpfr(10) ** -3)
        zp[j] = zp[j] + hj
        zm[j] = zm[j] - hj
        Fp, _ = J3.rows(zp, jac=False)
        Fm, _ = J3.rows(zm, jac=False)
        dq = (Fp - Fm) / (2 * hj)
        sc = max(maxabs(Jac[:, j]), mpfr(10) ** -30)
        worst = max(worst, maxabs(dq - Jac[:, j]) / sc)
    verdict("3 Jacobian against the central difference quotient (M %d, all %d columns)" % (M3, 3 * M3 + 1),
            worst < mpfr("1e-60"), "largest column error over the column's largest entry %.1e, bar 1e-60 (%.0f s)" % (
                float(worst), time.time() - t0))
    print("checks:", "PASS" if ok else "FAIL", "mutate=%s" % (mut or "none"))
    return ok


def ladder_delta(D):
    """Delta(D) of the ladder, hp/data/delta_all.csv, read as the stored decimal (a direct row: solved at the D string)"""
    import csv
    path = __file__.rsplit("/", 1)[0] + "/../../hp/data/delta_all.csv"
    for r in csv.DictReader(open(path)):
        if abs(float(r["D"]) - D) < 1e-9 and r["kind"] == "direct":
            return mpfr(r["Delta"]), r
    raise KeyError(D)


def to_scaled(z, n, M):
    R, C = scale_vectors(n, M)
    y = z.copy()
    y[:M] = z[:M] / C[:M]
    y[M:2 * M] = (z[M:2 * M] - 1) / C[M:2 * M]
    y[2 * M:3 * M] = z[2 * M:3 * M] / C[2 * M:3 * M]
    return y


def from_scaled(y, n, M):
    R, C = scale_vectors(n, M)
    z = y.copy()
    z[:M] = y[:M] * C[:M]
    z[M:2 * M] = 1 + y[M:2 * M] * C[M:2 * M]
    z[2 * M:3 * M] = y[2 * M:3 * M] * C[2 * M:3 * M]
    return z


def newton(Jn, z, tol, it_max=14, log=print):
    """full Newton with the step halved while max |F| does not fall (hp's rule); stops at tol, or at the floor of AGENTS.md (a step
    that cuts max |F| by less than 10 while max |dz| <= 1e-12 and no halving helps). Returns (z, steps, record)"""
    rec = []
    F, Jac = Jn.rows(z)
    f0 = maxabs(F)
    for it in range(it_max):
        t0 = time.time()
        dz = -solve_mat(Jac, F[:, None])[:, 0]
        nd = maxabs(dz)
        lam, acc = mpfr(1), False
        for _ in range(8):
            zt = z + lam * dz
            Ft, _ = Jn.rows(zt, jac=False)
            if maxabs(Ft) < f0:
                acc = True
                break
            lam /= 2
        rec.append(dict(step=it, F=float(f0), dz=float(nd), lam=float(lam), F_new=float(maxabs(Ft)), seconds=time.time() - t0))
        log("  step %d: max|F| %.3e  max|dz| %.3e  lam %g -> max|F| %.3e (%.0f s)" % (it, f0, nd, lam, maxabs(Ft), time.time() - t0))
        if not acc:
            log("  no step lowers max|F|: floor %.3e" % f0)
            break
        z = zt
        cut = f0 / maxabs(Ft)
        F, Jac = Jn.rows(z)
        f1 = maxabs(F)
        if f1 < tol:
            f0 = f1
            break
        if cut < 10 and nd <= 1e-12 and lam == 1:
            log("  floor: the step cut max|F| by %.1f only, with max|dz| %.1e" % (cut, nd))
            f0 = f1
            break
        f0 = f1
    return z, len(rec), rec


def newton_pinv(Jn, z, tol, it_max=8, cut=mpfr("1e-30"), log=print, hold=()):
    """Newton in the scaled variables with the pseudo-inverse of the scaled J (singular values below cut times the largest
    dropped): the minimum-norm step. Same halving rule as newton()."""
    M, n = Jn.M, Jn.n
    R, C = scale_vectors(n, M)
    L = 3 * M + 1
    rec = []
    F, Jac = Jn.rows(z)
    f0 = maxabs(F)
    for it in range(it_max):
        if f0 < tol:
            break
        t0 = time.time()
        Js = np.array([[R[i] * Jac[i, j] * C[j] if j not in hold else mpfr(0) for j in range(L)] for i in range(L)],
                      dtype=object)
        S, Vt, U = svd(Js)
        Fs = [to_mp(R[i] * F[i]) for i in range(L)]
        coef = [mp.fsum(U[i, k] * Fs[i] for i in range(L)) / S[k] if S[k] > to_mp(cut) * S[0] else mp.mpf(0)
                for k in range(L)]
        dy = [-mp.fsum(Vt[k, j] * coef[k] for k in range(L)) for j in range(L)]
        dz = np.array([to_fr(dy[j]) * C[j] for j in range(L)], dtype=object)
        nd = maxabs(dz)
        lam, acc = mpfr(1), False
        for _ in range(8):
            zt = z + lam * dz
            Ft, _ = Jn.rows(zt, jac=False)
            if maxabs(Ft) < f0:
                acc = True
                break
            lam /= 2
        rec.append(dict(step=it, F=float(f0), dz=float(nd), lam=float(lam), F_new=float(maxabs(Ft))))
        log("  pinv step %d: max|F| %.3e  max|dz| %.3e  lam %g -> max|F| %.3e (%.0f s)" % (
            it, f0, nd, lam, maxabs(Ft), time.time() - t0))
        if not acc:
            break
        z = zt
        F, Jac = Jn.rows(z)
        f0 = maxabs(F)
    return z, len(rec), rec


def newton_lm(Jn, z, tol, it_max=30, mu0=mpfr("1e-3"), log=print):
    """Levenberg-Marquardt steps in the scaled variables, dy = -V diag(s/(s^2 + mu^2)) U^T F: mu falls by 4 after a step that
    lowers max |F| and rises by 4 after one that does not (at most 8 tries per Jacobian), as a start where plain Newton's step is
    large in the weak directions"""
    M, n = Jn.M, Jn.n
    R, C = scale_vectors(n, M)
    L = 3 * M + 1
    rec = []
    mu = mu0
    F, Jac = Jn.rows(z)
    f0 = maxabs(F)
    for it in range(it_max):
        if f0 < tol:
            break
        t0 = time.time()
        Js = np.array([[R[i] * Jac[i, j] * C[j] for j in range(L)] for i in range(L)], dtype=object)
        S, Vt, U = svd(Js)
        Fs = [to_mp(R[i] * F[i]) for i in range(L)]
        cf = [mp.fsum(U[i, k] * Fs[i] for i in range(L)) for k in range(L)]
        acc = False
        for _ in range(8):
            m2 = to_mp(mu) ** 2
            dy = [-mp.fsum(Vt[k, j] * cf[k] * S[k] / (S[k] ** 2 + m2) for k in range(L)) for j in range(L)]
            dz = np.array([to_fr(dy[j]) * C[j] for j in range(L)], dtype=object)
            zt = z + dz
            Ft, _ = Jn.rows(zt, jac=False)
            if maxabs(Ft) < f0:
                acc = True
                break
            mu = mu * 4
        rec.append(dict(step=it, F=float(f0), dz=float(maxabs(dz)), mu=float(mu), F_new=float(maxabs(Ft)), acc=acc))
        log("  LM step %d: max|F| %.3e  max|dz| %.3e  mu %.1e -> max|F| %.3e (%.0f s)" % (
            it, f0, maxabs(dz), mu, maxabs(Ft), time.time() - t0))
        if not acc:
            break
        z, mu = zt, max(mu / 4, mpfr("1e-40"))
        F, Jac = Jn.rows(z)
        f0 = maxabs(F)
    return z, len(rec), rec


def harmonic_weights(vecs, M):
    """squared norm of the unit vectors' blocks p1, c0, m_h by harmonic k (summed over the vectors), and Delta's share"""
    out = {nm: {} for nm in ("p1", "c0", "m_h")}
    dsh = 0.0
    for v in vecs:
        for b, (nm, odd) in enumerate((("p1", True), ("c0", False), ("m_h", True))):
            blk = np.array([float(v[b * M + i]) for i in range(M)])
            B, names = fourier_blocks(blk, M, odd)
            co = B.dot(blk)
            for (k, ab), c in zip(names, co):
                # samples -> (a, b): k = 0 and the Nyquist k have one coefficient each; the grid's norm gives the weights
                wt = M if (k == 0 or (M % 2 == (1 if odd else 0) and k == M)) else M / 2.0
                out[nm][k] = out[nm].get(k, 0.0) + wt * float(c) ** 2
        dsh += float(v[3 * M]) ** 2
    return out, dsh


def conditioning(Js, M, cut=mpfr("1e-30")):
    """singular values of the scaled J, the number of null ones (below cut times the largest) and the null space's content"""
    S, Vt, U = svd(Js)
    L = Js.shape[0]
    nnull = sum(1 for x in S if x < to_mp(cut) * S[0])
    vm = [[Vt[L - 1 - q, j] for j in range(L)] for q in range(1)]
    vn = [[Vt[L - 1 - q, j] for j in range(L)] for q in range(nnull)]
    um = [[U[i, L - 1 - q] for i in range(L)] for q in range(nnull)]
    hw_min, dsh_min = harmonic_weights(vm, M)
    hw_null, dsh_null = harmonic_weights(vn, M) if nnull else ({}, 0.0)
    # the null space's left vectors by row block (p, m, c, phase) and the correlation of the p and m parts
    lw = [0.0, 0.0, 0.0, 0.0]
    corr = 0.0
    for u in um:
        for blk in range(3):
            lw[blk] += float(sum(u[blk * M + i] ** 2 for i in range(M)))
        lw[3] += float(u[3 * M] ** 2)
        corr += float(sum(u[i] * u[M + i] for i in range(M)))
    return dict(S=S, nnull=nnull, hw_min=hw_min, dsh_min=dsh_min, hw_null=hw_null, dsh_null=dsh_null, left_blocks=lw,
                left_pm_corr=corr, Vt=Vt, U=U)


def solve_cmd(o):
    M = int(o["M"])
    D = float(o["D"])
    state = o["state"]
    ks, K = int(o.get("ks", 170)), int(o.get("K", 220))
    out = o.get("out", "")
    logf = open(out + ".log", "w") if out else None

    def log(*a):
        t = " ".join(str(x) for x in a)
        print(t, flush=True)
        if logf:
            logf.write(t + "\n")
            logf.flush()

    mt, zs, full = load_state(state)
    M0 = int(mt["M"])
    t00 = time.time()
    log("M %d D %g ks %d K %d bits %d, start from %s (M %d): %s" % (M, D, ks, K, BITS, state, M0,
                                                                time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())))
    Jn = Join(D, M, ks=ks, K=K, a=o.get("a", "1"))
    log("horizon series in t = (1 - z)/(1 + a z) with a = %s, order %d; n/2 = %g" % (o.get("a", "1"), ks, (D - 2) / 2))
    n = Jn.n
    z0 = start_from_state((zs, M0), M)
    R, C = scale_vectors(n, M)
    F, Jac = Jn.rows(z0)
    log("start: max|F| %.3e (the state's low harmonics), Delta %s" % (maxabs(F), mp.nstr(to_mp(z0[3 * M]), 20)))
    if o.get("lm"):
        z, steps, rec = newton_lm(Jn, z0, mpfr(o.get("tol", "1e-70")), it_max=int(o.get("steps", 30)), log=log)
    else:
        z, steps, rec = newton(Jn, z0, mpfr(o.get("tol", "1e-70")), it_max=int(o.get("steps", 14)), log=log)
    F, Jac = Jn.rows(z)
    log("solution: max|F| %.3e after %d Newton steps; series tails %.1e %.1e (horizon, centre)" % (
        maxabs(F), steps, max(Jn.last["tail"]), max(Jn.last["tailc"])))
    Dl = z[3 * M]
    Dref, row = ladder_delta(D)
    dD = Dl - Dref
    log("Delta_M %s" % mp.nstr(to_mp(Dl), 40))
    log("ladder Delta(%g) %s (err %s, %s)" % (D, mp.nstr(to_mp(Dref), 40), row["err"], row["err_kind"]))
    log("Delta_M - Delta %.6e (relative %.3e)" % (float(dD), float(dD / Dref)))
    # conditioning
    mp.mp.dps = 120
    Js = np.array([[R[i] * Jac[i, j] * C[j] for j in range(3 * M + 1)] for i in range(3 * M + 1)], dtype=object)
    cd = conditioning(Js, M)
    S, nn = cd["S"], cd["nnull"]
    Su, _, _ = svd(Jac)
    sv = [float(x) for x in S]
    L = 3 * M + 1
    log("scaled J (3M+1 = %d): sigma_max %.4e, sigma_min %s, kappa %.3e" % (L, sv[0], mp.nstr(S[L - 1], 8), float(S[0] / S[L - 1])))
    log("unscaled J: sigma_max %.4e, sigma_min %s, kappa %.3e" % (float(Su[0]), mp.nstr(Su[L - 1], 8), float(Su[0] / Su[L - 1])))
    log("scaled singular values: " + " ".join("%.3e" % x for x in sv))
    log("singular values below 1e-30 sigma_max: %d (2M + 1 = %d are above); the weakest above them %s; the strongest below %s" % (
        nn, 2 * M + 1, mp.nstr(S[L - nn - 1], 6) if nn < L else "-", mp.nstr(S[L - nn], 6) if nn else "-"))
    log("weakest direction v (unit, scaled variables): Delta share %.3e" % cd["dsh_min"])
    for nm in ("p1", "c0", "m_h"):
        log("  %s squared norm by harmonic k: %s" % (nm, " ".join("%d:%.3e" % (k, x) for k, x in cd["hw_min"][nm].items())))
    if nn:
        log("null space (%d vectors), squared norms summed over the vectors, by harmonic k; Delta share %.3e (of %d)" % (
            nn, cd["dsh_null"], nn))
        for nm in ("p1", "c0", "m_h"):
            log("  %s: %s" % (nm, " ".join("%d:%.3e" % (k, x) for k, x in cd["hw_null"][nm].items())))
        log("null space's left vectors (rows): shares p %.3e, m %.3e, c %.3e, phase %.3e; sum of p_i m_i over the vectors %.3e" % (
            *cd["left_blocks"], cd["left_pm_corr"]))
    hv = dict(min=cd["hw_min"], delta_min=cd["dsh_min"], null=cd["hw_null"], delta_null=cd["dsh_null"],
              left=cd["left_blocks"], left_pm=cd["left_pm_corr"], nnull=nn)
    rec_out = dict(M=M, D=D, ks=ks, K=K, bits=BITS, steps=steps, newton=rec, F=float(maxabs(F)),
                   Delta_M=mp.nstr(to_mp(Dl), 60), Delta_ladder=mp.nstr(to_mp(Dref), 60),
                   dDelta=float(dD), sigma_scaled=[mp.nstr(x, 12) for x in S], sigma_unscaled=[mp.nstr(x, 12) for x in Su],
                   kappa_scaled=float(S[0] / S[len(S) - 1]), kappa_unscaled=float(Su[0] / Su[len(Su) - 1]),
                   weak=hv, nnull=nn, tails=[float(max(Jn.last["tail"])), float(max(Jn.last["tailc"]))],
                   z=[mp.nstr(to_mp(x), 70) for x in z])
    # perturbed starts, in the scaled variables
    ystar = to_scaled(z, n, M)
    rng = np.random.RandomState(1128)
    u = np.array([mpfr(float(x)) for x in rng.uniform(-1, 1, 3 * M + 1)], dtype=object)
    rec_out["perturbed"] = {}
    for eps in [e for e in o.get("pert", "1e-3,1e-6").split(",") if e]:
        zp = from_scaled(ystar + mpfr(eps) * u, n, M)
        Fp, _ = Jn.rows(zp, jac=False)
        log("perturbed start %s (scaled variables, fixed random direction): max|F| %.3e" % (eps, maxabs(Fp)))
        zq, st, rr = newton(Jn, zp, mpfr(o.get("tol", "1e-70")), log=log)
        dist = maxabs(to_scaled(zq, n, M) - ystar)
        Fq, _ = Jn.rows(zq, jac=False)
        ret = dist < mpfr("1e-60")
        dDq = zq[3 * M] - Dl
        log("  LU Newton: returns %s after %d steps, distance to its own solution %.3e (scaled variables), Delta moved by %.3e, "
            "max|F| %.3e" % (ret, st, dist, float(dDq), maxabs(Fq)))
        zr, st2, rr2 = newton_pinv(Jn, zp, mpfr(o.get("tol", "1e-70")), log=log)
        dist2 = maxabs(to_scaled(zr, n, M) - ystar)
        Fr, _ = Jn.rows(zr, jac=False)
        pert = maxabs(ystar - to_scaled(zp, n, M))
        log("  pinv Newton: distance %.3e after %d steps (the start was %.3e away), Delta moved by %.3e, max|F| %.3e" % (
            dist2, st2, pert, float(zr[3 * M] - Dl), maxabs(Fr)))
        rec_out["perturbed"][eps] = dict(lu=dict(steps=st, dist=float(dist), dDelta=float(dDq), F=float(maxabs(Fq)),
                                                 returned=bool(ret), newton=rr),
                                         pinv=dict(steps=st2, dist=float(dist2), dDelta=float(zr[3 * M] - Dl),
                                                   F=float(maxabs(Fr)), newton=rr2), start_dist=float(pert))
    # Delta held at a shifted value: the other 3M unknowns solve the 3M + 1 rows by minimum-norm Newton
    rec_out["delta_scan"] = {}
    for sh in [e for e in o.get("scan", "").split(",") if e]:
        zs_ = z.copy()
        zs_[3 * M] = zs_[3 * M] + mpfr(sh)
        Fs_, _ = Jn.rows(zs_, jac=False)
        zq, st, rr = newton_pinv(Jn, zs_, mpfr(o.get("tol", "1e-70")), log=log, hold=(3 * M,))
        Fq, _ = Jn.rows(zq, jac=False)
        log("Delta held at Delta_M + %s: max|F| %.3e -> %.3e after %d steps; the unknowns moved by %.3e (scaled)" % (
            sh, maxabs(Fs_), maxabs(Fq), st, float(maxabs(to_scaled(zq, n, M) - ystar))))
        rec_out["delta_scan"][sh] = dict(F0=float(maxabs(Fs_)), F=float(maxabs(Fq)), steps=st,
                                         moved=float(maxabs(to_scaled(zq, n, M) - ystar)), newton=rr)
    log("total %.0f s" % (time.time() - t00))
    if out:
        json.dump(rec_out, open(out + ".json", "w"), indent=1)


def opts(argv):
    o, pos = {}, []
    for a in argv:
        if a.startswith("--"):
            k, eq, v = a[2:].partition("=")
            o[k] = v if eq else "1"
        else:
            pos.append(a)
    return o, pos


def main():
    o, pos = opts(sys.argv[1:])
    setprec(int(o.get("bits", BITS)))
    if "check" in o:
        if "state" not in o:
            sys.exit("--check needs --state=STATE.npz: release_ls_h31_D1000.0000.npz of the raw-data repository's "
                     "I1098-mac-a/ladder_records/D1000/")
        sys.exit(0 if check(o.get("mutate", ""), o["state"]) else 1)
    if "solve" in o:
        solve_cmd(o)
        return
    sys.exit("usage: see the module docstring")


if __name__ == "__main__":
    main()
