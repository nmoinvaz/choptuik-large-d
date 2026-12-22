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

What the code proves, and what it trusts (notes/FACTORED_FORM_S.md section 13):
  * by ball arithmetic: the sums of both series to order ks (horizon, in t = 1 - x^2) and K (centre), for F at the point and for
    J over the box; the divisors of every order up to ks (`divisors`, arb inversions that succeed) and, by a real-part inequality
    written in the note, of every order beyond; the Krawczyk inclusion;
  * by the tail theorem (`th_tail`): the series beyond those orders, values and tangents, as an invariant ball of the strictly
    causal map T of the series' explicit equations (the box the theorem is applied over is the box of the test);
  * trusted: python-flint 0.9.0 (FLINT 3.6.0) ball arithmetic; that `horizon` and `centre` (recurrences of join2_mp.py) are the
    Taylor coefficients of the solution of the equations above. The theorem checks the second at every order <= ks and K, values
    and tangents (T(series) agrees with the series, every difference ball containing 0); it is not a proof of it.
The older assumption TH (tail="th", `tail_bound`, `--thcheck`) is kept for comparison and is not used by the certificate.

    python3 join2_krawczyk.py --polish --state=Z0.json --ks=320 --K=520 --steps=4 --out=Z.json   Newton on the midpoints
    python3 join2_krawczyk.py --check --state=Z.json [--mutate=NAME]     checks 1 to 5 (each mutation must fail: exit 1)
    python3 join2_krawczyk.py --divisors --state=Z.json                  the divisor inequalities
    python3 join2_krawczyk.py --certify --state=Z.json --r=1e-170 [--xl=0.7] [--bits=1500] [--csv=join2_krawczyk.csv]
    python3 join2_krawczyk.py --scan --state=Z.json                      the largest box radius that passes, against ks_J (TH tails)
    python3 join2_krawczyk.py --majorant --state=Z.json                  the plain induction's radius (float64, not a certificate)
    python3 join2_krawczyk.py --thcheck --state=Z.json                   evidence for TH

Mutations (--mutate=NAME on --check or --certify): centre (a sign in the centre recurrence), hsign (a sign in the horizon
recurrence), tsign (a sign in the operator T of the tail theorem), horizon (a coefficient of the horizon series times 1 + 1e-30), divisor (a wrong divisor at order 30), tail (the tail
dropped), jac (the sign of the Delta column of J), state (the sign of x_l in p and m), box (--certify: the start 1e-3 away).
Half the working precision: --bits=500 on --certify.
"""
import json
import math
import sys
import time

import numpy as np
from flint import arb, arb_mat, arb_poly, arb_series, ctx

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


def upmax(*xs):
    """an upper bound of every x as an arb point: max() keeps the first of two overlapping balls, which can be the smaller one"""
    m = xs[0].upper()
    for x in xs[1:]:
        u = x.upper()
        if u > m:
            m = u
    return m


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
        r = padd(r, pscl(conv(c, U, k), nm1)) if mut == "hsign" else psub(r, pscl(conv(c, U, k), nm1))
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


# ---------------------------------------------------------------- the tail theorem (replaces TH)
#
# A Banach algebra of truncated series: an element is a polynomial p, a bound e on the l1 norm sum |a_k| R^k of an error series
# supported on orders >= s, and (BE.d) the same for each parameter tangent. The operators T_h and T_c are the two series' equations
# written as x-dot = F(x, y) = 0 explicit (see notes/FACTORED_FORM_S.md 13.3). th_tail applies one to the computed series plus an error
# element of norm r and shows the image's orders > K0 have norm <= r. Orders beyond K0 are then bounded by the invariant ball
# (causality, 13.3), and the value of the series at the weight R is within r of the sum to order K0.

INF = 10 ** 9


class BCfg:
    mut = ""
    R = None
    R2 = None
    P = 0
    track = True
    nt = 0
    Rp = None
    R2p = None


bcfg = BCfg()


def b_setcfg(R, R2, P, track=True, nt=0):
    bcfg.R, bcfg.R2, bcfg.P, bcfg.track, bcfg.nt = arb(R), arb(R2), P, track, nt
    bcfg.Rp = [arb(1)]
    bcfg.R2p = [arb(1)]
    for k in range(1, 2 * P + 8):
        bcfg.Rp.append(bcfg.Rp[-1] * bcfg.R)
        bcfg.R2p.append(bcfg.R2p[-1] * bcfg.R2)
    ctx.cap = P + 1


class BD:
    """scalar with tangents: v (arb) and t (list of arb, one per parameter)"""
    __slots__ = ("v", "t")

    def __init__(self, v, t=None):
        self.v = v if isinstance(v, arb) else arb(v)
        self.t = t if t is not None else [arb(0)] * bcfg.nt

    def _c(o):
        return o if isinstance(o, BD) else BD(o)

    def __add__(a, b):
        b = BD._c(b)
        return BD(a.v + b.v, [x + y for x, y in zip(a.t, b.t)])
    __radd__ = __add__

    def __sub__(a, b):
        b = BD._c(b)
        return BD(a.v - b.v, [x - y for x, y in zip(a.t, b.t)])

    def __rsub__(a, b):
        return BD._c(b) - a

    def __neg__(a):
        return BD(-a.v, [-x for x in a.t])

    def __mul__(a, b):
        b = BD._c(b)
        return BD(a.v * b.v, [a.v * y + x * b.v for x, y in zip(a.t, b.t)])
    __rmul__ = __mul__

    def __truediv__(a, b):
        b = BD._c(b)
        q = a.v / b.v
        return BD(q, [(x - q * y) / b.v for x, y in zip(a.t, b.t)])

    def __rtruediv__(a, b):
        return BD._c(b) / a

    def __pow__(a, n):
        assert n == 2
        return a * a


def b_val(x):
    return x.v if isinstance(x, BD) else x


def b_nrm_list(c, start=0, Rp=None):
    Rp = bcfg.Rp if Rp is None else Rp
    s = arb(0)
    for k, x in enumerate(c):
        s += abs(x).upper() * Rp[start + k]
    return s


def b_nrm(p, Rp=None):
    return b_nrm_list(p.coeffs(), 0, Rp)


class BE:
    __slots__ = ("p", "e", "s", "d")

    def __init__(self, p, e=None, s=INF, d=None):
        self.p = p
        self.e = arb(0) if e is None else e
        self.s = s
        self.d = d


ZERO = None


def b_zero():
    return BE(arb_poly([0]))


def b_Dl(a):
    return a.d if a.d is not None else [b_zero() for _ in range(bcfg.nt)]


def b_trunc(p):
    c = p.coeffs()
    P = bcfg.P
    if len(c) <= P + 1:
        return p, arb(0)
    tn = b_nrm_list(c[P + 1:], P + 1) if bcfg.track else arb(0)
    return arb_poly(c[:P + 1]), tn


# ---- plain operations (tangents ignored)
def bp_add(a, b):
    return BE(a.p + b.p, a.e + b.e, min(a.s, b.s))


def bp_sub(a, b):
    return BE(a.p - b.p, a.e + b.e, min(a.s, b.s))


def bp_scal(a, s):
    sa = abs(arb(s)).upper() if bcfg.track else arb(0)
    return BE(a.p * s, a.e * sa, a.s)


def bp_mul(a, b):
    p, tn = b_trunc(a.p * b.p)
    if not bcfg.track:
        return BE(p)
    e = tn + b_nrm(a.p) * b.e + a.e * b_nrm(b.p) + a.e * b.e
    s = min(a.s if (a.e > 0) else INF, b.s if (b.e > 0) else INF, bcfg.P + 1 if tn > 0 else INF)
    return BE(p, e, s)


def bp_sh_up(a):
    p, tn = b_trunc(a.p.left_shift(1))
    if not bcfg.track:
        return BE(p)
    return BE(p, a.e * bcfg.R + tn, min(a.s + 1, bcfg.P + 1 if tn > 0 else INF))


def bp_sh_dn(a):
    c = a.p.coeffs()
    assert len(c) == 0 or c[0] == 0, "shift down of a series with a nonzero constant term"
    return BE(a.p.right_shift(1), a.e / bcfg.R, a.s - 1)


def bp_inv(a):
    c = a.p.coeffs()
    a0 = c[0]
    ser = arb_series(c)
    u = ser.inv()
    head = arb_poly(u.coeffs())
    if not bcfg.track:
        return BE(head)
    a0low = abs(a0).lower()
    rest = b_nrm_list(c[1:], 1)
    rest2 = b_nrm_list(c[1:], 1, bcfg.R2p)
    if not (a0low > rest and a0low > rest2):
        raise ValueError("inverse: Neumann condition fails (|a0| %s, rest %s, rest2 %s)" % (a0low.str(3), rest.str(3), rest2.str(3)))
    UR = 1 / (a0low - rest)
    UR2 = 1 / (a0low - rest2)
    tailU = (bcfg.R / bcfg.R2) ** (bcfg.P + 1) * UR2
    ex = arb(0)
    if a.e > 0:
        if not (UR * a.e < 1):
            raise ValueError("inverse: error element too large")
        ex = UR * UR * a.e / (1 - UR * a.e)
    return BE(head, tailU + ex, min(a.s, bcfg.P + 1))


def bp_integ(a, c0):
    p, tn = b_trunc(a.p.integral() + arb_poly([c0]))
    if not bcfg.track:
        return BE(p)
    e = a.e * bcfg.R / (a.s + 1) + tn if a.e > 0 else tn
    return BE(p, e, min(a.s + 1 if a.e > 0 else INF, bcfg.P + 1 if tn > 0 else INF))


# ---- operations with tangents
def _wd(r, dl):
    r.d = dl if bcfg.nt else None
    return r


def b_const(x):
    if isinstance(x, BD):
        return BE(arb_poly([x.v]), None, INF, [BE(arb_poly([t])) for t in x.t] if bcfg.nt else None)
    return BE(arb_poly([x]), None, INF, [b_zero() for _ in range(bcfg.nt)] if bcfg.nt else None)


def b_add(a, b):
    r = bp_add(a, b)
    if bcfg.nt:
        r.d = [bp_add(x, y) for x, y in zip(b_Dl(a), b_Dl(b))]
    return r


def b_sub(a, b):
    r = bp_sub(a, b)
    if bcfg.nt:
        r.d = [bp_sub(x, y) for x, y in zip(b_Dl(a), b_Dl(b))]
    return r


def b_scal(a, s):
    sv = b_val(s)
    r = bp_scal(a, sv)
    if bcfg.nt:
        if isinstance(s, BD):
            r.d = [bp_add(bp_scal(x, sv), bp_scal(a, st)) for x, st in zip(b_Dl(a), s.t)]
        else:
            r.d = [bp_scal(x, sv) for x in b_Dl(a)]
    return r


def b_mul(a, b):
    r = bp_mul(a, b)
    if bcfg.nt:
        r.d = [bp_add(bp_mul(x, b), bp_mul(a, y)) for x, y in zip(b_Dl(a), b_Dl(b))]
    return r


def b_sh_up(a):
    r = bp_sh_up(a)
    if bcfg.nt:
        r.d = [bp_sh_up(x) for x in b_Dl(a)]
    return r


def b_sh_dn(a):
    r = bp_sh_dn(a)
    if bcfg.nt:
        r.d = [bp_sh_dn(x) for x in b_Dl(a)]
    return r


def b_inv(a):
    u = bp_inv(a)
    r = u
    if bcfg.nt:
        uu = bp_mul(u, u)
        r.d = [bp_scal(bp_mul(uu, x), -1) for x in b_Dl(a)]
    return r


def b_integ(a, c0):
    r = bp_integ(a, b_val(c0))
    if bcfg.nt:
        r.d = [bp_integ(x, (c0.t[j] if isinstance(c0, BD) else arb(0))) for j, x in enumerate(b_Dl(a))]
    return r


def b_mat(Mat, vec):
    out = []
    n = len(vec)
    for i in range(n):
        acc = None
        for j in range(n):
            m = Mat[i][j]
            term = b_scal(vec[j], m)
            acc = term if acc is None else b_add(acc, term)
        out.append(acc)
    return out


def vadd(A, B): return [b_add(a, b) for a, b in zip(A, B)]
def vsub(A, B): return [b_sub(a, b) for a, b in zip(A, B)]
def vmul(A, B): return [b_mul(a, b) for a, b in zip(A, B)]
def vscal(A, s): return [b_scal(a, s) for a in A]


def b_dinv(Md):
    """inverse of a matrix of BD: BD matrix"""
    M = len(Md)
    nt = bcfg.nt
    A = arb_mat([[Md[i][j].v for j in range(M)] for i in range(M)])
    Ai = A.inv()
    out = [[BD(Ai[i, j]) for j in range(M)] for i in range(M)]
    for t in range(nt):
        dA = arb_mat([[Md[i][j].t[t] for j in range(M)] for i in range(M)])
        dAi = -(Ai * dA * Ai)
        for i in range(M):
            for j in range(M):
                out[i][j].t[t] = dAi[i, j]
    return out


class BHP:
    pass


def b_make_hp(n, mh, omega_v, M=3):
    """params: columns 0..M-1 = m_h, M = omega; mh: list of arb, omega_v: arb"""
    nt = bcfg.nt
    hp = BHP()
    hp.n, hp.M = n, M
    hp.nm1 = n - 1
    hp.N = n / 2
    Do = dmat(M, True)
    De = dmat(M, False)
    om = BD(omega_v, [arb(1) if j == M else arb(0) for j in range(nt)])
    hp.om = om
    hp.Q0 = [BD(2 * mh[i], [arb(2) if j == i else arb(0) for j in range(nt)]) for i in range(M)]
    hp.omDo = [[om * Do[i, j] for j in range(M)] for i in range(M)]
    hp.q0 = [hp.Q0[i] * hp.Q0[i] / 2 for i in range(M)]
    MX = [[om * De[i, j] - (hp.q0[i] + hp.nm1 if i == j else 0) for j in range(M)] for i in range(M)]
    hp.MXinv = b_dinv(MX)
    X0 = []
    for i in range(M):
        s = BD(0)
        for j in range(M):
            s = s + hp.MXinv[i][j] * hp.q0[j]
        X0.append(s)
    hp.X0 = X0
    hp.G0 = [-hp.nm1 * X0[i] / (1 + X0[i]) for i in range(M)]
    hp.alpha = [1 - hp.G0[i] for i in range(M)]
    hp.A0 = [[om * Do[i, j] - (hp.G0[i] + hp.N - 1 if i == j else 0) for j in range(M)] for i in range(M)]
    hp.APP = [[-hp.A0[i][j] / hp.alpha[i] for j in range(M)] for i in range(M)]
    hp.nAPP = upmax(*(sum((abs(hp.APP[i][j].v).upper() for j in range(M)), arb(0)) for i in range(M)))
    hp.dAPPn = [upmax(*(sum((abs(hp.APP[i][j].t[t]).upper() for j in range(M)), arb(0)) for i in range(M))) for t in range(nt)]
    hp.cache = {}
    return hp


def b_Mk_inv(hp, k):
    if k not in hp.cache:
        M, nt = hp.M, bcfg.nt
        A = arb_mat([[(k if i == j else 0) - hp.APP[i][j].v for j in range(M)] for i in range(M)])
        Ai = A.inv()
        dAi = []
        for t in range(nt):
            dA = arb_mat([[hp.APP[i][j].t[t] for j in range(M)] for i in range(M)])
            dAi.append(Ai * dA * Ai)
        hp.cache[k] = (Ai, dAi)
    return hp.cache[k]


def b_apply_Mk_inv(w, hp):
    M, nt = hp.M, bcfg.nt
    L = max(len(x.p.coeffs()) for x in w)
    cs = [x.p.coeffs() + [arb(0)] * (L - len(x.p.coeffs())) for x in w]
    dcs = [[x.d[t].p.coeffs() + [arb(0)] * (L - len(x.d[t].p.coeffs())) for t in range(nt)] for x in w] if nt else None
    out = [[] for _ in range(M)]
    dout = [[[] for _ in range(nt)] for _ in range(M)]
    for k in range(L):
        Ai, dAi = b_Mk_inv(hp, k)
        for i in range(M):
            out[i].append(sum((Ai[i, j] * cs[j][k] for j in range(M)), arb(0)))
            for t in range(nt):
                dout[i][t].append(sum((Ai[i, j] * dcs[j][t][k] + dAi[t][i, j] * cs[j][k] for j in range(M)), arb(0)))
    smin = min(x.s for x in w)
    res = []
    mk = None
    if bcfg.track and smin < INF:
        if not (smin > hp.nAPP):
            raise ValueError("M_k not safely invertible past the support start")
        mk = 1 / (smin - hp.nAPP)
    for i in range(M):
        e = arb(0)
        s = INF
        if mk is not None:
            for j in range(M):
                e += mk * w[j].e
            s = smin
        r = BE(arb_poly(out[i]), e, s)
        if nt:
            r.d = []
            for t in range(nt):
                et = arb(0)
                if mk is not None:
                    for j in range(M):
                        et += mk * w[j].d[t].e + mk * mk * hp.dAPPn[t] * w[j].e
                r.d.append(BE(arb_poly(dout[i][t]), et, s))
        res.append(r)
    return res


def b_T_h(y, hp):
    Q, P_, c, X = y
    M = hp.M
    one = b_const(arb(1))
    z = b_const(arb(1)); z = BE(arb_poly([1, -1])); z.d = [b_zero() for _ in range(bcfg.nt)] if bcfg.nt else None
    t = BE(arb_poly([0, 1])); t.d = [b_zero() for _ in range(bcfg.nt)] if bcfg.nt else None
    Pm = bcfg.P
    invz = BE(arb_poly([1] * (Pm + 1)), bcfg.R ** (Pm + 1) / (1 - bcfg.R) if bcfg.track else arb(0), Pm + 1)
    invz.d = [b_zero() for _ in range(bcfg.nt)] if bcfg.nt else None
    half = arb(1) / 2

    def parts(Q_, c_, X_, P_in):
        G = [b_scal(b_mul(b_mul(c_[i], X_[i]), b_inv(b_add(one, X_[i]))), -hp.nm1) for i in range(M)]
        U = vscal(vadd(P_in, Q_), half)
        V = vscal(vsub(P_in, Q_), half)
        cm1 = [b_sub(ci, one) for ci in c_]
        gt = [b_sh_dn(x) for x in cm1]
        d = [b_add(one, b_scal(g, 2)) for g in gt]
        invd = [b_inv(x) for x in d]
        zV = [b_mul(z, v) for v in V]
        UpzV = vadd(U, zV)
        S2 = vsub(vadd(b_mat(hp.omDo, UpzV), zV), vadd(vmul(G, P_in), vscal(vmul(c_, U), hp.nm1 * (-1 if bcfg.mut == "tsign" else 1))))
        a = [b_sub(b_add(one, c_[i]), b_mul(cm1[i], invd[i])) for i in range(M)]
        inva = [b_inv(x) for x in a]
        omDoU = b_mat(hp.omDo, U)
        term1 = [b_mul(b_sub(omDoU[i], b_mul(G[i], V[i])), invz) for i in range(M)]
        term2 = [b_mul(b_mul(b_mul(gt[i], S2[i]), invz), invd[i]) for i in range(M)]
        H = [b_mul(inva[i], b_sub(term1[i], term2[i])) for i in range(M)]
        return G, invd, H

    G1, invd1, H1 = parts(Q, c, X, P_)
    Qn = [b_integ(H1[i], hp.Q0[i]) for i in range(M)]
    cn = [b_integ(b_scal(b_mul(G1[i], invz), -half), arb(1)) for i in range(M)]
    Un = vscal(vadd(P_, Qn), half)
    Vn = vscal(vsub(P_, Qn), half)
    q = [b_sub(b_scal(b_add(b_mul(Un[i], Un[i]), b_mul(b_mul(z, Vn[i]), Vn[i])), half), b_mul(b_mul(cn[i], Un[i]), Vn[i])) for i in range(M)]
    v = [b_sub(b_add(q[i], b_mul(q[i], X[i])), b_scal(X[i], hp.q0[i])) for i in range(M)]
    Xn = b_mat(hp.MXinv, v)
    G3, invd3, H3 = parts(Qn, cn, Xn, P_)
    cm13 = [b_sub(ci, one) for ci in cn]
    tP = [b_sh_up(p) for p in P_]
    tQ = [b_sh_up(q_) for q_ in Qn]
    omDo_tP = b_mat(hp.omDo, tP)
    omDo_tQ = b_mat(hp.omDo, tQ)
    A0P = b_mat(hp.A0, P_)
    Grem = []
    for i in range(M):
        invzd = b_mul(invz, invd3[i])
        dif = b_sub(invzd, b_const(1 / hp.alpha[i]))
        A1mA0P = b_sub(b_sub(b_sub(b_scal(omDo_tP[i], -half), b_mul(b_sub(G3[i], b_const(hp.G0[i])), P_[i])),
                         b_scal(b_mul(cm13[i], P_[i]), hp.nm1 / 2)), b_scal(b_mul(t, P_[i]), half))
        R1 = b_sub(b_sub(b_scal(omDo_tQ[i], half), b_scal(b_mul(cn[i], Qn[i]), hp.nm1 / 2)), b_scal(b_mul(z, Qn[i]), half))
        term = b_sub(b_mul(b_mul(t, H3[i]), invd3[i]), b_mul(dif, A0P[i]))
        Grem.append(b_sub(term, b_mul(invzd, b_add(A1mA0P, R1))))
    Pn = b_apply_Mk_inv(Grem, hp)
    return Qn, Pn, cn, Xn


class BCP:
    pass


def b_make_cp(n, p1, c0, omega_v, M=3):
    """params: columns 0..M-1 = p1, M..2M-1 = c0, 2M = omega"""
    nt = bcfg.nt
    cp = BCP()
    cp.n, cp.M = n, M
    cp.nm1 = n - 1
    cp.N = n / 2
    Do = dmat(M, True)
    De = dmat(M, False)
    om = BD(omega_v, [arb(1) if j == 2 * M else arb(0) for j in range(nt)])
    cp.om = om
    cp.p1 = [BD(p1[i], [arb(1) if j == i else arb(0) for j in range(nt)]) for i in range(M)]
    cp.c0 = [BD(c0[i], [arb(1) if j == M + i else arb(0) for j in range(nt)]) for i in range(M)]
    cp.omDo = [[om * Do[i, j] for j in range(M)] for i in range(M)]
    B0 = [[om * De[i, j] - (cp.nm1 if i == j else 0) for j in range(M)] for i in range(M)]
    cp.B0inv = b_dinv(B0)
    return cp


def b_T_c(y, cp):
    p, m, c, X = y
    M, N, nm1 = cp.M, cp.N, cp.nm1
    one = b_const(arb(1))
    x = BE(arb_poly([0, 1])); x.d = [b_zero() for _ in range(bcfg.nt)] if bcfg.nt else None
    G = [b_scal(b_mul(b_mul(c[i], X[i]), b_inv(b_add(one, X[i]))), -nm1) for i in range(M)]
    pm = vadd(p, m)
    u = [b_inv(b_sub(x, c[i])) for i in range(M)]
    w = [b_inv(b_add(x, c[i])) for i in range(M)]
    xp = [b_sh_up(e) for e in p]
    xm = [b_sh_up(e) for e in m]
    omDo_xp = b_mat(cp.omDo, xp)
    omDo_xm = b_mat(cp.omDo, xm)
    cc0 = [b_sub(c[i], b_const(cp.c0[i])) for i in range(M)]
    remp, remm = [], []
    for i in range(M):
        NPM = b_scal(pm[i], N)
        DN = b_sub(b_add(b_sub(b_mul(G[i], p[i]), b_mul(cc0[i], p[i])), b_scal(b_mul(cc0[i], pm[i]), N)), omDo_xp[i])
        remp.append(b_add(b_mul(b_sub(b_scal(u[i], -cp.c0[i]), one), b_sub(p[i], NPM)), b_mul(DN, u[i])))
        Dm = b_sub(b_add(b_sub(b_scal(omDo_xm[i], -1), b_mul(G[i], m[i])), b_mul(cc0[i], m[i])), b_scal(b_mul(cc0[i], pm[i]), N))
        remm.append(b_add(b_mul(b_sub(b_scal(w[i], cp.c0[i]), one), b_sub(m[i], NPM)), b_mul(Dm, w[i])))
    pn, mn = b_apply_Ak_inv(remp, remm, cp)
    pmd = vsub(pn, mn)
    pms = vadd(pn, mn)
    q = []
    for i in range(M):
        prod = b_sh_dn(b_mul(c[i], b_mul(pmd[i], pms[i])))
        q.append(b_sub(b_add(b_mul(pn[i], pn[i]), b_mul(mn[i], mn[i])), prod))
    v = [b_add(q[i], b_mul(q[i], X[i])) for i in range(M)]
    Xn = b_mat(cp.B0inv, v)
    G3 = [b_scal(b_mul(b_mul(c[i], Xn[i]), b_inv(b_add(one, Xn[i]))), -nm1) for i in range(M)]
    cn = [b_integ(b_sh_dn(G3[i]), cp.c0[i]) for i in range(M)]
    return pn, mn, cn, Xn


def b_apply_Ak_inv(rp, rm, cp):
    M, N, n, nt = cp.M, cp.N, cp.n, bcfg.nt
    L = max(max(len(x.p.coeffs()) for x in rp), max(len(x.p.coeffs()) for x in rm), 2)

    def cf(x):
        c = x.p.coeffs()
        return c + [arb(0)] * (L - len(c))
    res_p, res_m = [], []
    smin = min(min(x.s for x in rp), min(x.s for x in rm))
    emax = upmax(*(x.e for x in rp + rm))
    emax_t = [upmax(*(x.d[t].e for x in rp + rm)) for t in range(nt)] if nt else []
    for i in range(M):
        def build(cp_, cm_, tangent=None):
            op, om_ = [], []
            for k in range(L):
                if k == 0:
                    op.append(arb(0)); om_.append(arb(0))
                elif k == 1:
                    v = cp.p1[i].v if tangent is None else cp.p1[i].t[tangent]
                    op.append(v); om_.append(-v)
                else:
                    det = (k - 1) * (k - 1 + n)
                    a = k - 1 + N
                    op.append((a * cp_[k] - N * cm_[k]) / det)
                    om_.append((a * cm_[k] - N * cp_[k]) / det)
            return op, om_
        op, om_ = build(cf(rp[i]), cf(rm[i]))
        e = arb(0)
        s = INF
        if bcfg.track and smin < INF:
            e = emax / (smin - 1)
            s = smin
        rpi, rmi = BE(arb_poly(op), e, s), BE(arb_poly(om_), e, s)
        if nt:
            rpi.d, rmi.d = [], []
            for t in range(nt):
                opt, omt = build(cf(rp[i].d[t]), cf(rm[i].d[t]), tangent=t)
                et = arb(0)
                if bcfg.track and smin < INF:
                    et = emax_t[t] / (smin - 1)
                rpi.d.append(BE(arb_poly(opt), et, s))
                rmi.d.append(BE(arb_poly(omt), et, s))
        res_p.append(rpi)
        res_m.append(rmi)
    return res_p, res_m


# ---------------------------------------------------------------- the tail theorem: driver

def _belem(fv, ft, K0, nt, rv, rt):
    p = arb_poly([fv(k) for k in range(K0 + 1)])
    d = [BE(arb_poly([ft(k, t) for k in range(K0 + 1)]), rt, K0 + 1) for t in range(nt)] if nt else None
    return BE(p, rv, K0 + 1, d)


def th_state_h(L, M, K0, nt, rv, rt):
    """(Q, P, c, X) as BE lists from the horizon series arrays of Join.last"""
    U, V, c, X = L["U"], L["V"], L["c"], L["X"]
    Q = [_belem(lambda k, i=i: U.v[k, i] - V.v[k, i], lambda k, t, i=i: U.t[k, i, t] - V.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    P = [_belem(lambda k, i=i: U.v[k, i] + V.v[k, i], lambda k, t, i=i: U.t[k, i, t] + V.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    cc = [_belem(lambda k, i=i: c.v[k, i], lambda k, t, i=i: c.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    XX = [_belem(lambda k, i=i: X.v[k, i], lambda k, t, i=i: X.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    return (Q, P, cc, XX)


def th_state_c(L, M, K0, nt, rv, rt):
    p, m, c, B = L["pp"], L["mm"], L["cc"], L["bb"]
    pp = [_belem(lambda k, i=i: p.v[k, i], lambda k, t, i=i: p.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    mm = [_belem(lambda k, i=i: m.v[k, i], lambda k, t, i=i: m.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    cc = [_belem(lambda k, i=i: c.v[k, i], lambda k, t, i=i: c.t[k, i, t], K0, nt, rv, rt) for i in range(M)]
    # X = B - 1: the order-0 coefficient is exactly 0
    XX = [_belem(lambda k, i=i: (arb(0) if k == 0 else B.v[k, i]), lambda k, t, i=i: (arb(0) if k == 0 else B.t[k, i, t]), K0, nt, rv, rt)
          for i in range(M)]
    return (pp, mm, cc, XX)


def th_selfmap(Tfun, par, state, K0, M, nt):
    """apply T to state (poly + error elements) and return (Yv, Yt, low): the largest tail norm + error over the outputs, for the
    values and for the tangents, and the largest |difference| / radius of the orders <= K0 against the input (0: every difference ball
    contains 0)"""
    out = Tfun(state, par)
    Yv = arb(0)
    Yt = arb(0)
    low = arb(0)
    for comp_out, comp_in in zip(out, state):
        for i in range(M):
            cs = comp_out[i].p.coeffs()
            Yv = upmax(Yv, b_nrm_list(cs[K0 + 1:], K0 + 1) + comp_out[i].e)
            ys = comp_in[i].p.coeffs()
            for k in range(min(len(ys), K0 + 1)):
                d = cs[k] - ys[k]
                if not d.contains(0):
                    low = max(low, abs(d).upper() / (cs[k].rad() + ys[k].rad() + arb("1e-2000")))
            for t in range(nt):
                ct = comp_out[i].d[t].p.coeffs()
                Yt = upmax(Yt, b_nrm_list(ct[K0 + 1:], K0 + 1) + comp_out[i].d[t].e)
                yt = comp_in[i].d[t].p.coeffs()
                for k in range(min(len(yt), K0 + 1)):
                    d = ct[k] - yt[k]
                    if not d.contains(0):
                        low = max(low, abs(d).upper() / (ct[k].rad() + yt[k].rad() + arb("1e-2000")))
    return Yv, Yt, low


th_verbose = False


def th_pmax(R, R2, digits):
    """the degree P at which (R/R2)^(P + 1) < 10^-digits: the truncation floor of every series inverse"""
    return int(math.ceil(digits * math.log(10) / float(math.log(float(arb(R2)) / float(arb(R)))))) + 2


def th_tail_auto(which, L, par_args, K0, M, nt, R, R2_first, digits, prec):
    """th_tail with the largest weight R2 <= R2_first (in steps of 0.05, down to R + 0.05) for which every series inverse passes its Neumann
    condition (the balls of a box widen the series, which lowers R2), and P chosen for that R2. Returns (result, R2, P)."""
    R2 = float(arb(R2_first))
    last = None
    while R2 > float(arb(R)) + 0.04:
        P = th_pmax(R, str(R2), digits)
        try:
            return th_tail(which, L, par_args, K0, M, nt, R, str(R2), P, prec=prec), R2, P
        except ValueError as ex:
            if "Neumann" not in str(ex):
                raise
            last = ex
            R2 -= 0.05
    raise ValueError("no weight R2 passes the Neumann conditions: %s" % last)


def th_tail(which, L, par_args, K0, M, nt, R, R2, Pmax, log=print, factor=10, prec=None):
    """The tail theorem for one series. L: Join.last; par_args: (n, [m_h or p1], [c0 or None], omega) balls. Finds r_v, r_t with
    T(state with errors (r_v, r_t)) landing within (r_v, r_t) on the orders > K0. Returns (r_v, r_t, info)."""
    old_prec = ctx.prec
    if prec is not None:
        ctx.prec = prec   # the polynomial arithmetic of the theorem needs fewer bits than the series it is applied to
    try:
        return _th_tail(which, L, par_args, K0, M, nt, R, R2, Pmax, factor)
    finally:
        ctx.prec = old_prec


def _th_tail(which, L, par_args, K0, M, nt, R, R2, Pmax, factor):
    b_setcfg(R, R2, Pmax, track=True, nt=nt)
    if which == "h":
        n, mh, _, om = par_args
        par = b_make_hp(n, mh, om, M)
        Tfun, mk = b_T_h, th_state_h
    else:
        n, p1, c0, om = par_args
        par = b_make_cp(n, p1, c0, om, M)
        Tfun, mk = b_T_c, th_state_c
    rv, rt = arb(0), arb(0)
    info = []
    for it in range(10):
        state = mk(L, M, K0, nt, rv, rt)
        Yv, Yt, low = th_selfmap(Tfun, par, state, K0, M, nt)
        info.append((rv, rt, Yv, Yt, low))
        if th_verbose: print("      it", it, "rv", rv.str(3, radius=False), "rt", rt.str(3, radius=False), "-> Yv", Yv.str(3, radius=False), "Yt", Yt.str(3, radius=False), flush=True)
        if low != 0:
            raise ValueError("tail theorem (%s): T(series) differs from the series on an order <= K0 (largest |difference|/radius %s)" % (which, low.str(3)))
        if it > 0 and Yv <= rv and (nt == 0 or Yt <= rt):
            return rv, rt, info
        rv = max(rv, Yv * factor if it == 0 else Yv * 2)
        rt = max(rt, Yt * factor if it == 0 else Yt * 2)
        if rv == 0:
            rv = arb("1e-1000")
        if nt and rt == 0:
            rt = arb("1e-1000")
    raise ValueError("tail theorem (%s) did not close: last (r_v %s, r_t %s) -> (%s, %s)" % (which, rv.str(3), rt.str(3), Yv.str(3), Yt.str(3)))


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

    def __init__(self, D, M=3, xl="0.7", ks=320, K=520, lam=1.5, lamc=1.0, tail="theorem", R2h="0.9", R2c="0.76", digits=160):
        self.Ds, self.M = D, M
        self.D = arb(D)
        self.n = self.D - 2
        self.xl_str = xl
        self.xl, self.ks, self.K = arb(xl), ks, K
        self.lam, self.lamc, self.tail = lam, lamc, tail
        self.R2h, self.R2c, self.digits = R2h, R2c, digits
        self.th_prec = max(600, int(digits * 3.33) + 250)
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
        if self.tail == "theorem" and self.mut != "tail":
            nH, nC = (ntH, ntC) if jac else (0, 0)
            bcfg.mut = self.mut
            Lh = dict(U=U, V=V, c=c, X=X, pp=pp, mm=mm, cc=cc, bb=bb)
            Rh, Rc = self.tl, self.xl
            (rvh, rth, ih), R2h, Ph = th_tail_auto("h", Lh, (n, list(mh), None, om_v), self.ks, M, nH, Rh, self.R2h, self.digits, self.th_prec)
            (rvc, rtc, ic), R2c, Pc = th_tail_auto("c", Lh, (n, list(p1), list(c0), om_v), self.K, M, nC, Rc, self.R2c, self.digits, self.th_prec)
            def zfac(info):
                a, b = info[0], info[-1]
                return (b[2] - a[2]) / b[0] if b[0] > 0 else arb(0)
            self.theorem = dict(rv_h=rvh, rt_h=rth, rv_c=rvc, rt_c=rtc, P_h=Ph, P_c=Pc, steps_h=len(ih), steps_c=len(ic), R2_h=R2h, R2_c=R2c,
                                Z_h=zfac(ih), Z_c=zfac(ic), Y_h=ih[0][2], Y_c=ic[0][2])
            Th = [(zeros(M) + rvh, zeros(M, ntH) + rth)] * 3
            Tc = [(zeros(M) + rvc, zeros(M, ntC) + rtc)] * 3
        elif self.tail == "th" and self.mut != "tail":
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
    kstar = [beta[i] / alpha[i] for i in range(M)]
    log("divisors: diagonal of L_k vanishes at k_i = beta_i/alpha_i = %s (distance to the nearest integer %s)" % (
        ", ".join(x.str(6, radius=False) for x in kstar), ", ".join(abs(x - x.mid().floor() - (1 if x - x.mid().floor() > arb("0.5") else 0)).str(2, radius=False) for x in kstar)))
    sig = []
    for k in range(20, min(36, len(L["divlog"]))):
        fro = arb(0)
        for x in L["divlog"][k].flat:
            fro += x * x
        sig.append("k %d: %s" % (k, (1 / fro.sqrt().upper()).str(3, radius=False)))
    log("divisors: sigma_min(L_k) >= 1/||L_k^-1||_F for k = 20..35: " + "; ".join(sig))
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


def o_xl(Jn):
    return Jn.xl_str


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
    JnY = Join(JnJ.Ds, JnJ.M, str(o_xl(JnJ)), ks=JnJ.ks, K=JnJ.K, tail=False)
    JnY.mut = JnJ.mut
    _, Js0, R, C = scaled_FJ(JnY, z0)
    log("  F_s(z0) from ks %d, K %d: max|.| %s;  J_s(z0) from ks %d, K %d  (%.0f s)" % (
        JnF.ks, JnF.K, max(abs_up(x) for x in Fs0).str(3, radius=False), JnJ.ks, JnJ.K, time.time() - t0))
    Y = to_mat(mids_mat(Js0)).inv()
    Ymid = arb_mat([[Y[i, j].mid() for j in range(L)] for i in range(L)])
    YF = Ymid * arb_mat([[x] for x in Fs0])
    ynorm = max(abs_up(YF[i, 0]) for i in range(L))
    normY = max(sum((abs_up(Ymid[i, j]) for j in range(L)), arb(0)) for i in range(L))
    res = dict(passed=False, r=r, YF=ynorm, normY=normY, hist=[])
    rr = arb(r)
    if not (ynorm < rr):
        res["hist"].append(dict(r=rr, nE=None, bmax=ynorm, ok=False))
        log("  |Y F_s(z0)| %s is not below r %s: the test fails before J is formed over the box" % (ynorm.str(3, radius=False), rr.str(3, radius=False)))
        res["seconds"] = time.time() - t0
        return res
    for it in range(iters):
        zb = box_params(z0, C, rr)
        _, Jb, _, _ = scaled_FJ(JnJ, zb)
        if getattr(JnJ, "theorem", None):
            th = JnJ.theorem
            log("  tail theorem over the box: horizon R2 %.2f P %d r_v %s r_t %s (contraction factor %s, %d steps); centre R2 %.2f P %d r_v %s r_t %s "
                "(factor %s, %d steps)" % (th["R2_h"], th["P_h"], th["rv_h"].str(3, radius=False), th["rt_h"].str(3, radius=False),
                                           th["Z_h"].str(3, radius=False), th["steps_h"], th["R2_c"], th["P_c"], th["rv_c"].str(3, radius=False),
                                           th["rt_c"].str(3, radius=False), th["Z_c"].str(3, radius=False), th["steps_c"]))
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
    old_bits = BITS
    setprec(int(o.get("tailbits", 3000)))   # the balls must be tight at the orders compared: the recurrence's balls grow ~4x an order
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=ksb, K=Kb, lam=float(o.get("lam", 1.5)),
              lamc=float(o.get("lamc", 1.0)), tail=False)
    Jn.mut = ""
    Jn.rows(z, jac=True, keep=False)
    setprec(old_bits)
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
    # observed growth over the last 40 orders: (m(k + 20)/m(k))^(1/20), m(k) the largest |.| over the samples and orders k, k + 1
    # (the fields have parity, so one order alone can hold zeros); values, and tangents (the largest over the columns)
    gr = {}
    for nm, top, lam in (("U", ksb, Jn.lam), ("V", ksb, Jn.lam), ("c", ksb, Jn.lam), ("pp", Kb, Jn.lamc), ("mm", Kb, Jn.lamc), ("cc", Kb, Jn.lamc)):
        S = L[nm]
        for kind in ("value", "tangent"):
            def m(k):
                best = arb(0)
                for kk in (k, k + 1):
                    for i in range(Jn.M):
                        if kind == "value":
                            u = abs_up(S.v[kk, i])
                            best = u if u > best else best
                        else:
                            for j in range(S.t.shape[2]):
                                u = abs_up(S.t[kk, i, j])
                                best = u if u > best else best
                return best
            a_, b_ = m(top - 40), m(top - 20)
            if a_ > 0 and b_ > 0:
                g = float(((b_ / a_).mid()) ** 0.05)
                gr["%s %s" % (nm, kind)] = g
                ok &= g < lam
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
    Jn = make_join(o, mut, tail=False)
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
    Jt = make_join(o, mut)
    try:
        Ft, _ = Jt.rows(z, jac=False)
        th = Jt.theorem
        has = hasattr(Jt, "theorem") and th["rv_h"] > 0
        radF = max(x.rad() for x in Ft)
        good = bool(has and radF >= th["rv_h"] * arb("1e-3"))
        line = ("values at the solution: horizon (ks %d, weight t_l = %s, R2 %.2f, P %d): r_v %s in %d steps, contraction factor %s; centre (K %d, "
                "weight x_l = %s, R2 %.2f, P %d): r_v %s in %d steps, factor %s; the ball radius of F is %s (%.0f s)" % (
                    Jt.ks, Jt.tl.str(4, radius=False), th["R2_h"], th["P_h"], th["rv_h"].str(3, radius=False), th["steps_h"], th["Z_h"].str(3, radius=False),
                    Jt.K, Jt.xl.str(4, radius=False), th["R2_c"], th["P_c"], th["rv_c"].str(3, radius=False),
                    th["steps_c"], th["Z_c"].str(3, radius=False), radF.str(3, radius=False), time.time() - t0))
    except (ValueError, AttributeError) as ex:
        good, line = False, "the tail theorem did not close: %s" % ex
    verdict("5 the tail theorem closes at the solution for both series (values), the series agreeing with T on every order <= K0",
            good, line)
    print("checks:", "PASS" if ok else "FAIL", "mutate=%s" % (mut or "none"))
    return ok


def run_thcheck(o):
    """evidence for the tail hypothesis TH (no longer used by the certificate): TH's bound against the orders it covers, at the solution and
    at points off it, and the observed growth ratios per order"""
    z, _ = load_z(o["state"])
    t0 = time.time()
    rows, gr, tok = check_tail(o, z)
    R_, C_ = scale_vectors(arb(o.get("D", "50")) - 2, int(o.get("M", 3)))
    vdir = [1, -1, 1, 1, -1, -1, 1, -1, 1, 1]
    for dl, req in [(x, True) for x in o.get("tailpts", "1e-60,1e-30").split(",") if x] + [(x, False) for x in o.get("tailinfo", "1e-6,1e-3").split(",") if x]:
        zp = np.array([z[j] + C_[j] * arb(dl) * vdir[j] for j in range(len(z))], dtype=object)
        r2, g2, t2 = check_tail(o, zp)
        print("TH at z0 + %s C v (%s): smallest bound/actual %.2f, largest observed growth %.3f %s" % (
            dl, "required" if req else "information only", min(r[4] for r in r2), max(g2.values()), "ok" if t2 else "FAILS"), flush=True)
        if req:
            tok &= t2
            rows += r2
    worst = min(r[4] for r in rows)
    print("TH at the solution and the required points: smallest bound/actual %.2f; observed growth per order at the solution: %s (%.0f s)" % (
        worst, ", ".join("%s %.3f" % kv for kv in gr.items()), time.time() - t0))
    print("thcheck:", "PASS" if tok else "FAIL")
    return tok





def majorant_ratio(o, z, K0=200, K1=420):
    """NOT a certificate: the plain absolute-value majorant of the horizon recurrence in float64, started at order K0 from the true
    sizes (|Q_k|, |P_k|, |c_k|, |X_k|, |G_k| in the sup norm over the samples) and run to K1; every sum is replaced by its triangle
    bound and every inverse by its norm bound. Its growth ratio per order is the radius that a plain induction on the recurrence
    can prove: 1/ratio. Returns (ratio at the end, radius, the largest orders' ratios)."""
    setprec(int(o.get("tailbits", 3000)))
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=K0 + 5, K=60, tail=False)
    Jn.rows(z, jac=False, keep=False)
    L = Jn.last
    M, n = Jn.M, float(Jn.n.mid())
    om = float((Jn.tp / z[3 * M]).mid())
    dO = float(max(sum((abs(Jn.Do[i, j]) for j in range(M)), arb(0)) for i in range(M)).mid())

    def nr(S, k):
        return max(float(abs(S.v[k, i]).mid()) for i in range(M))

    def nrs(f, k):
        return max(float(abs(f(k)[i]).mid()) for i in range(M))
    U, V, c, G, X = (L[nm] for nm in ("U", "V", "c", "G", "X"))
    xi = np.zeros(K1 + 3)
    pi = np.zeros(K1 + 3)
    ga = np.zeros(K1 + 3)
    ch = np.zeros(K1 + 3)
    gg = np.zeros(K1 + 3)
    qb = np.zeros(K1 + 3)
    for k in range(K0 + 1):
        xi[k] = max(float(abs(U.v[k, i] - V.v[k, i]).mid()) for i in range(M))
        pi[k] = max(float(abs(U.v[k, i] + V.v[k, i]).mid()) for i in range(M))
        ch[k], gg[k] = nr(X, k), nr(G, k)
    for k in range(K0 + 2):
        ga[k] = nr(c, k)
    ga[0] = 1.0
    amin = float(min((1 + 2 * c.v[1, i]).mid() for i in range(M)))
    bmax = float(max((G.v[0, i] + n / 2 - 1).mid() for i in range(M)))

    def ub(j):
        return (xi[j] + pi[j]) / 2

    def qk(k, prov):
        u = [ub(j) for j in range(k)] + [xi[k] / 2 if prov else ub(k)]
        UU = sum(u[j] * u[k - j] for j in range(k + 1))
        VVm = sum(u[j] * u[k - 1 - j] for j in range(k)) if k >= 1 else 0
        cUV = sum(ga[j] * sum(u[i] * u[k - j - i] for i in range(k - j + 1)) for j in range(k + 1))
        return (2 * UU + VVm) / 2 + cUV
    for j in range(K0 + 1):
        qb[j] = qk(j, False)
    muX, inv1X = 1 / (n - 1), 1 / (1 - ch[0])
    ratios = []
    for k in range(K0 + 1, K1 + 1):
        kk = k - 1
        sA = 2 * kk * xi[kk] + 2 * sum(ga[j] * (kk - j + 1) * ub(kk - j + 1) for j in range(1, kk + 1)) \
            + 2 * sum(ga[j] * (kk - j) * ub(kk - j) for j in range(1, kk)) + om * dO * ub(kk) + sum(gg[j] * ub(kk - j) for j in range(kk + 1))
        xi[k] = sA / (2 * k)
        qb[k] = qk(k, True)
        ch[k] = muX * (qb[k] + sum(qb[j] * ch[k - j] for j in range(1, k + 1)))
        gg[k] = inv1X * ((n - 1) * sum(ga[j] * ch[k - j] for j in range(k + 1)) + sum(gg[j] * ch[k - j] for j in range(k)))
        ga[k + 1] = (k * ga[k] + gg[k] / 2) / (k + 1)

        def hc1(j):
            return ga[j] + (ga[j - 1] if j >= 2 else 0)

        def hce(j):
            return ga[j] + ga[j - 1] + (abs([1, -2, 1][j]) if j < 3 else 0)

        def up(j):
            return xi[j] / 2 if j == k else ub(j)
        r = k * xi[k] + 2 * sum(hc1(j) * (k - j + 1) * up(k - j + 1) for j in range(2, k + 1)) \
            + 2 * sum(hce(j) * (k - j + 1) * up(k - j + 1) for j in range(2, k + 1)) + om * dO * (2 * up(k) + up(k - 1)) \
            + sum(gg[j] * 2 * up(k - j) for j in range(k + 1)) + (up(k) + up(k - 1)) + (n - 1) * sum(ga[j] * up(k - j) for j in range(k + 1))
        pi[k] = r / (k * amin - bmax - om * dO)
        ratios.append(xi[k] / xi[k - 1])
    setprec(BITS)
    return ratios[-1], 1 / ratios[-1], ratios[::max(1, len(ratios) // 6)]


def majorant_centre(o, z, K0=200, K1=320):
    """NOT a certificate: the plain absolute-value majorant of the centre recurrence in float64 (started at order K0 from the true
    sizes of p, m, c, B in the sup norm, every sum bounded by its triangle bound, the 2 x 2 matrix mu by its row sums). Returns the
    growth ratio per order at K1 and the radius 1/ratio that a plain induction can prove."""
    setprec(int(o.get("tailbits", 3000)))
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=20, K=K0 + 2, tail=False)
    Jn.rows(z, jac=False, keep=False)
    L = Jn.last
    M, n = Jn.M, float(Jn.n.mid())
    nh = n / 2
    om = float((Jn.tp / z[3 * M]).mid())
    dO = float(max(sum((abs(Jn.Do[i, j]) for j in range(M)), arb(0)) for i in range(M)).mid())
    pp, mm, cc, bb = L["pp"], L["mm"], L["cc"], L["bb"]
    N = K1 + 3
    pi, ga, be, ia, qb, dm = (np.zeros(N) for _ in range(6))

    def nr(S, k):
        return max(float(abs(S.v[k, i]).mid()) for i in range(M))
    for k in range(K0 + 1):
        pi[k] = max(nr(pp, k), nr(mm, k))
        ga[k] = nr(cc, k)
        be[k] = nr(bb, k)
    be[0], ia[0] = 1.0, 1.0
    for k in range(1, K0 + 1):
        ia[k] = sum(be[j] * ia[k - j] for j in range(1, k + 1))
    c0 = ga[0]
    for k in range(2, K0 + 1):
        dm[k] = 2 * sum(pi[j] * pi[k + 1 - j] for j in range(1, k + 1))
        qb[k] = 2 * sum(pi[j] * pi[k - j] for j in range(0, k + 1)) + sum(ga[j] * dm[k - j] for j in range(0, k))
    ratios = []
    for k in range(K0 + 1, K1 + 1):
        s1 = sum(ga[j] * (k - j) * pi[k - j] for j in range(1, k))
        sx = sum(ga[j] * j * pi[k - j] for j in range(1, k + 1))
        cp = sum(ga[j] * pi[k - j] for j in range(0, k))
        r = om * dO * pi[k - 1] + (k - 1) * pi[k - 1] + s1 + sx + cp + nh * 2 * cp
        pi[k] = 2 * max(1 + k + nh + nh, nh + k - 1 + nh) * r / ((k - 1) * (k - 1 + n) * c0)
        dm[k] = 2 * sum(pi[j] * pi[k + 1 - j] for j in range(1, k + 1))
        qb[k] = 2 * sum(pi[j] * pi[k - j] for j in range(0, k + 1)) + sum(ga[j] * dm[k - j] for j in range(0, k))
        be[k] = sum(qb[j] * be[k - j] for j in range(1, k + 1)) / (n - 1)
        ia[k] = sum(be[j] * ia[k - j] for j in range(1, k + 1))
        ga[k] = (n - 1) / k * sum(ga[j] * ia[k - 1 - j] for j in range(0, k))
        ratios.append(pi[k] / pi[k - 1])
    setprec(BITS)
    return ratios[-1], 1 / ratios[-1]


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
    return np.array([arb(x).mid() for x in d["z"]], dtype=object), d   # the midpoints: exact binary numbers, radius 0


def save_z(path, z, extra=None):
    d = dict(extra or {})
    d["z"] = [x.str(300, radius=False) if x.rad() == 0 else x.mid().str(300, radius=False) for x in z]
    json.dump(d, open(path, "w"), indent=1)


def make_join(o, mut="", tail="theorem"):
    Jn = Join(o.get("D", "50"), int(o.get("M", 3)), o.get("xl", "0.7"), ks=int(o.get("ks", 320)), K=int(o.get("K", 520)),
              lam=float(o.get("lam", 1.5)), lamc=float(o.get("lamc", 1.0)), tail=o.get("tail", tail) if o.get("tail", tail) != "0" else False,
              R2h=o.get("R2h", "0.9"), R2c=o.get("R2c", "0.76"), digits=int(o.get("digits", 160)))
    Jn.mut = mut
    return Jn


def main(argv):
    o = opts(argv)
    setprec(int(o.get("bits", BITS)))
    mut = o.get("mutate", "")
    if "polish" in o:
        Jn = make_join(o, mut, tail=False)
        z, d = load_z(o["state"])
        z = newton_polish(Jn, z, steps=int(o.get("steps", 6)))
        save_z(o["out"], z, dict(D=o.get("D", "50"), M=Jn.M, xl=o.get("xl", "0.7"), ks=Jn.ks, K=Jn.K, bits=BITS))
        return 0
    if "majorant" in o:
        z, _ = load_z(o["state"])
        ratioc, radc = majorant_centre(o, z)
        print("plain absolute-value majorant of the centre recurrence (not a certificate): growth ratio per order %.3f, radius %.3f; "
              "x_l = %s" % (ratioc, radc, o.get("xl", "0.7")))
        ratio, rad, hist = majorant_ratio(o, z)
        print("plain absolute-value majorant of the horizon recurrence (not a certificate): growth ratio per order %.3f, radius %.3f; "
              "t_l = %s; ratios along the run %s" % (ratio, rad, (1 - arb(o.get("xl", "0.7")) ** 2).str(4, radius=False),
                                                     ", ".join("%.2f" % x for x in hist)))
        return 0
    if "thcheck" in o:
        return 0 if run_thcheck(o) else 1
    if "check" in o:
        return 0 if run_checks(o) else 1
    if "divisors" in o:
        Jn = make_join(o, mut, tail=False)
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
    if "scan" in o:
        # the largest box radius for which the test passes, against the order ks_J of the series that J is formed from over the box
        z, _ = load_z(o["state"])
        oF = dict(o, ks=o.get("ksF", "320"), K=o.get("KF", "520"))
        JnF = make_join(oF, mut)
        rows = []
        for ksJ in [int(x) for x in o.get("ksJ", "220,180,140,100").split(",")]:
            oJ = dict(o, ks=str(ksJ), K=o.get("KJ", "380"))
            JnJ = make_join(oJ, mut)
            for e in [int(x) for x in o.get("exps", "140,120,100,80,60,40,30").split(",")]:
                res = krawczyk(JnF, JnJ, z, arb("1e-%d" % e), iters=1, log=lambda *a: None)
                nE = res["hist"][-1]["nE"].str(3, radius=False) if res["hist"] else "-"
                print("ks_J %d  r 1e-%d  ||I - YJ|| %s  max bound/r %s  %s" % (
                    ksJ, e, nE, (res["hist"][-1]["bmax"] / res["hist"][-1]["r"]).str(3, radius=False), "PASS" if res["passed"] else "fail"), flush=True)
                rows.append((ksJ, e, res["passed"]))
                if res["passed"]:
                    break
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
        import csv
        import os
        import flint

        def write_row(row):
            if "csv" in o:
                new_file = not os.path.exists(o["csv"])
                with open(o["csv"], "a", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=list(row))
                    if new_file:
                        w.writeheader()
                    w.writerow(row)
        base = dict(D=o.get("D", "50"), M=Jn.M, xl=o.get("xl", "0.7"), ks_F=JnF.ks, K_F=JnF.K, ks_J=Jn.ks, K_J=Jn.K, bits=BITS,
                    digits=Jn.digits, r=o["r"], mutate=mut, python_flint=flint.__version__)
        t_start = time.time()
        try:
            res = krawczyk(JnF, Jn, z, arb(o["r"]), iters=int(o.get("iters", 3)))
        except (ValueError, ZeroDivisionError) as ex:
            print("FAILED before the test could be formed: %s" % ex)
            write_row(dict(base, norm_Y="", YF="", norm_I_YJ="not formed", passed=False, Delta_lo="", Delta_hi="",
                           seconds="%.0f" % (time.time() - t_start), status="failed: " + str(ex)[:120].replace(",", ";")))
            return 1
        print("passed:", res["passed"])
        lo = hi = ""
        if res["passed"]:
            lo, hi = outward(res["Delta"], 60)
            print("Delta in [%s, %s]" % (lo, hi))
            print("box: every scaled unknown within %s of the point; the zero in it is unique" % res["hist"][0]["r"].str(3, radius=False))
        write_row(dict(base, norm_Y=res["normY"].str(4, radius=False), YF=res["YF"].str(4, radius=False),
                       norm_I_YJ=(res["hist"][-1]["nE"].str(4, radius=False) if res["hist"] and res["hist"][-1]["nE"] is not None else "not formed"),
                       passed=res["passed"], Delta_lo=lo, Delta_hi=hi, seconds="%.0f" % res["seconds"],
                       status="certified (trusted: 13.7)" if res["passed"] else "test not passed"))
        return 0 if res["passed"] else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
