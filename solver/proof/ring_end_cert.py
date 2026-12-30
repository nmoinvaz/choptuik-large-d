#!/usr/bin/env python3
"""Ball-arithmetic enclosures of the closed light rays of a stored RT-gauge sample (#1335, proof/RING_END_PROOF.md).

    ring_end_cert.py field SAMPLE.npz            exact sum against State.eval, and the ray equations against light_rays.field_y
    ring_end_cert.py ring SAMPLE.npz --z=x,y     Newton on the half-echo map, then the Krawczyk test

The field is the exact interpolant of the stored float64 node values (DCT in u = 1 - 2 x^2 at the Chebyshev-Lobatto nodes,
DFT in the phase t = tau / nu), summed in arb.  The rays are dz/dt = nu (x + y / R, R / x - a a_x / R), R = sqrt(y^2 + a^2),
by a Taylor method with remainder.  python-flint 0.9.0 (FLINT 3.6.0).
"""
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat, arb_series, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
NEWMATH = os.path.join(HERE, "..", "newmath")
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
PREC = int(KW.get("prec", 160))
ctx.prec = PREC


def _pow_arb(x, k):
    r = arb(1)
    for _ in range(k):
        r = r * x
    return r


class ExactField:
    """a(t, x) = sum_{j,m} (A_jm cos jt + B_jm sin jt) T_m(1 - 2 x^2) of a sample, all in arb, and nu = 1 / (2 om)"""

    def __init__(self, path):
        z = np.load(path)
        F, om = z["F"][2], float(z["om"])
        nq1, ncol = F.shape
        self.n, self.M = nq1 - 1, ncol // 2
        if not np.array_equal(F[:, : self.M], F[:, self.M:]):
            raise SystemExit("the sample's time columns are not a tiled half period")
        self.om, self.D = om, float(z["n"]) + 2
        ctx.prec = PREC + 64
        self.nu = arb(1) / (2 * arb(om))
        n, M = self.n, self.M
        pi = arb.pi()
        Fa = arb_mat(nq1, M, [arb(float(v)) for v in F[:, : M].ravel()])
        cheb = arb_mat(n + 1, nq1)
        for m in range(n + 1):
            for i in range(nq1):
                w = (arb(1) / 2 if i in (0, n) else arb(1)) * (arb(1) / 2 if m in (0, n) else arb(1))
                cheb[m, i] = w * (arb(2) / n) * (pi * (i * m) / n).cos()
        G = cheb * Fa
        J = M // 2 + 1
        ca, sa = arb_mat(M, J), arb_mat(M, J)
        for l in range(M):
            for j in range(J):
                w = arb(1) / M if j in (0, M // 2) else arb(2) / M
                ph = 2 * pi * ((j * l) % M) / M
                ca[l, j] = w * ph.cos()
                sa[l, j] = 0 if j in (0, M // 2) else w * ph.sin()
        self.A = G * ca                     # (m, j)
        self.B = G * sa
        self.J = J
        ctx.prec = PREC

    def coef_at(self, t):
        """c_m(t) for one arb t, a list over m"""
        co = [(j * t).cos() for j in range(self.J)]
        si = [(j * t).sin() for j in range(self.J)]
        return [sum((self.A[m, j] * co[j] + self.B[m, j] * si[j] for j in range(self.J)), arb(0)) for m in range(self.n + 1)]

    def eval(self, t, x):
        """a, a_x, a_xx at one point (arb t, arb x), from cos(m acos u): a product recurrence for T_m would amplify a ball's radius by 1.9^m"""
        u = 1 - 2 * x * x
        th = u.acos()
        w2 = 1 - u * u
        cm = self.coef_at(t)
        P0 = sum((cm[m] * (m * th).cos() for m in range(self.n + 1)), arb(0))
        Q1 = sum((m * cm[m] * (m * th).sin() for m in range(1, self.n + 1)), arb(0))
        Q2 = sum((m * m * cm[m] * (m * th).cos() for m in range(1, self.n + 1)), arb(0))
        P1 = Q1 / w2.sqrt()
        P2 = (u * P1 - Q2) / w2
        return P0, -4 * x * P1, -4 * P1 + 16 * x * x * P2

    def time_series(self, t0, N):
        """for each m, the first N Taylor coefficients in s of c_m(t0 + s); a list over m of lists of arb"""
        J = self.J
        ctx.prec = PREC
        co = [(j * t0).cos() for j in range(J)]
        si = [(j * t0).sin() for j in range(J)]
        W = arb_mat(N, 2 * J)
        fac = arb(1)
        for k in range(N):
            if k:
                fac = fac / k
            for j in range(J):
                jk = fac * _pow_arb(arb(j), k) if (j or k == 0) else arb(0)
                r = k % 4
                cc = (co[j], -si[j], -co[j], si[j])[r]
                ss = (si[j], co[j], -si[j], -co[j])[r]
                W[k, j] = jk * cc
                W[k, J + j] = jk * ss
        AB = arb_mat(2 * J, self.n + 1)
        for j in range(J):
            for m in range(self.n + 1):
                AB[j, m] = self.A[m, j]
                AB[J + j, m] = self.B[m, j]
        R = W * AB
        return [[R[k, m] for k in range(N)] for m in range(self.n + 1)]


def _fact(q):
    return (1, 1, 2, 6, 24)[q]


def _pw(s, n):
    r = s
    for _ in range(n - 1):
        r = r * s
    return r


class Jet:
    """a polynomial of degree <= K in NP parameters whose coefficients are arb series: {alpha: series}"""
    NP, K = 2, 1

    def __init__(self, c):
        self.c = c

    @staticmethod
    def set(NP, K):
        Jet.NP, Jet.K = NP, K

    @staticmethod
    def keys():
        res = []

        def rec(i, left, cur):
            if i == Jet.NP:
                if left == 0:
                    res.append(tuple(cur))
                return
            for e in range(left + 1):
                rec(i + 1, left - e, cur + [e])
        for deg in range(Jet.K + 1):
            rec(0, deg, [])
        return res

    @property
    def v(self):
        return self.c[(0,) * Jet.NP]

    def __add__(self, o):
        c = dict(self.c)
        if isinstance(o, Jet):
            for k, q in o.c.items():
                c[k] = c[k] + q if k in c else q
        else:
            z = (0,) * Jet.NP
            c[z] = c[z] + o
        return Jet(c)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -q for k, q in self.c.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet({k: q * o for k, q in self.c.items()})
        c = {}
        for ka, qa in self.c.items():
            for kb, qb in o.c.items():
                if sum(ka) + sum(kb) > Jet.K:
                    continue
                k = tuple(x + y for x, y in zip(ka, kb))
                t = qa * qb
                c[k] = c[k] + t if k in c else t
        return Jet(c)

    __rmul__ = __mul__

    def compose(self, g):
        """sum_q g[q] (self - self.v)^q, with g[q] the series of the Taylor coefficients of the function at self.v"""
        z = (0,) * Jet.NP
        d = Jet({k: q for k, q in self.c.items() if k != z})
        out = Jet({z: g[0]})
        pw = None
        for q in range(1, Jet.K + 1):
            pw = d if pw is None else pw * d
            out = out + pw * g[q]
        return out

    def inv(self):
        i1 = self.v.inv()
        return self.compose([_pw(i1, q + 1) * (-1) ** q for q in range(Jet.K + 1)])

    def sqrt(self):
        r = self.v.sqrt()
        ir = r.inv()
        g = [r, ir / 2, -(ir * ir * ir) / 8]
        return self.compose(g[: Jet.K + 1])


def field_derivs(cm, x, nder):
    """a, a_x, ... (nder + 1 series) at the series x, from the series cm[m] of the coefficients c_m"""
    u = 1 - 2 * x * x
    th = u.acos()
    iw = (1 - u * u).rsqrt()
    Q = [None] * 4
    for m in range(len(cm)):
        s_, c_ = (m * th).sin_cos()
        terms = (cm[m] * c_, (m * cm[m]) * s_, (m * m * cm[m]) * c_, (m ** 3 * cm[m]) * s_)
        for q in range(nder + 1):
            if m == 0 and q:
                continue
            Q[q] = terms[q] if Q[q] is None else Q[q] + terms[q]
    P = [Q[0]]
    if nder >= 1:
        P.append(Q[1] * iw)
    if nder >= 2:
        P.append((u * P[1] - Q[2]) * iw * iw)
    if nder >= 3:
        P.append((3 * u * P[2] + P[1] - Q[3] * iw) * iw * iw)
    up = -4 * x
    out = [P[0]]
    if nder >= 1:
        out.append(P[1] * up)
    if nder >= 2:
        out.append(P[2] * up * up - 4 * P[1])
    if nder >= 3:
        out.append(P[3] * up * up * up + 12 * P[2] * up)
    return out


class Rays:
    """Taylor integration of the jets of the ray flow over the phase t, dz/dt = nu F, with a priori enclosure and remainder"""

    def __init__(self, fld, order=24, nsteps=64, mutate=""):
        self.f, self.order, self.nsteps, self.mutate = fld, order, nsteps, mutate
        self.nu = fld.nu
        self.drop = mutate == "drop"
        self.sigma = -1 if mutate == "sign" else 1

    def rhs(self, cm, xj, yj):
        K = Jet.K
        A = field_derivs(cm, xj.v, K + 1)
        a = xj.compose([A[q] / _fact(q) for q in range(K + 1)])
        ax = xj.compose([A[q + 1] / _fact(q) for q in range(K + 1)])
        R = (yj * yj + a * a).sqrt()
        iR = R.inv()
        ix = xj.inv()
        fx = (xj + yj * iR) * self.nu
        fy = (R * ix - (a * ax) * iR * self.sigma) * self.nu
        return fx, fy

    def taylor(self, t0, init, N, tc=None):
        """c_0 .. c_N of every jet coefficient of the solution from `init` (arb, layout: component, then Jet.keys()) at t0"""
        old = ctx.cap
        tc = tc if tc is not None else self.f.time_series(t0, N + 1)
        keys = Jet.keys()
        nk = len(keys)
        comps = [{k: arb_series([init[c * nk + i]]) for i, k in enumerate(keys)} for c in range(2)]
        for L in range(1, N + 1):
            ctx.cap = L
            cm = [arb_series(c[:L]) for c in tc]
            f = self.rhs(cm, Jet(comps[0]), Jet(comps[1]))
            ctx.cap = L + 1
            comps = [{k: arb_series([init[c * nk + i]]) + f[c].c[k].integral() for i, k in enumerate(keys)} for c in range(2)]
        ctx.cap = old
        return [(comps[c][k].coeffs() + [arb(0)] * (N + 1))[: N + 1] for c in range(2) for k in keys]

    def f0(self, t0, state):
        """nu F (jets) at the values `state` and the time ball t0: a list in layout order"""
        old = ctx.cap
        ctx.cap = 1
        keys = Jet.keys()
        nk = len(keys)
        tc = self.f.time_series(t0, 1)
        cm = [arb_series(c[:1]) for c in tc]
        xj, yj = (Jet({k: arb_series([state[c * nk + i]]) for i, k in enumerate(keys)}) for c in range(2))
        f = self.rhs(cm, xj, yj)
        ctx.cap = old
        return [f[c].c[k].coeffs()[0] for c in range(2) for k in keys]

    def a_priori(self, t0, h, state):
        """a box B with state + [0, h] f(B) inside B, over the ball t0 + [0, h]"""
        tt = t0 + arb(0).union(h)
        f = self.f0(tt, state)
        B = [v.union(v + h * q) for v, q in zip(state, f)]
        for _ in range(60):
            B = [arb(b.mid(), b.rad() * arb("1.2") + arb(2) ** -(PREC - 20)) for b in B]
            f = self.f0(tt, B)
            im = [v + arb(0).union(h) * q for v, q in zip(state, f)]
            if all(b.contains(i) for b, i in zip(B, im)):
                return B
            B = [b.union(i) for b, i in zip(B, im)]
        raise RuntimeError("no a priori enclosure: step too long")

    def remainder(self, t0, h, B, N):
        """c_N h^N of the solution through the box B, for a time in the ball t0 + [0, h]"""
        co = self.taylor(t0 + arb(0).union(h), B, N)
        hN = h ** N
        return [c[N] * hN for c in co]

    def poly(self, co, h, N):
        out = []
        for c in co:
            v, hp = arb(0), arb(1)
            for k in range(N):
                v = v + c[k] * hp
                hp = hp * h
            out.append(v)
        return out


def identity():
    return arb_mat(2, 2, [1, 0, 0, 1])


def lohner_echo(R, z0, r, nsteps=None, verbose=False):
    """one half echo from the point z0, and the enclosure of its Jacobian over the box z0 + [-r, r]^2.  In steps of the Taylor method:
    the flow of z0 is m_n + Phi_c,n eps_n, with m_n a number, Phi_c,n a product of point step matrices and eps_n a box in their frame;
    the Jacobian over the box is Phi_c,n (I + E_n).  With S_n the step Jacobian over the enclosed set and S_c its midpoint,
    I + E_{n+1} = (I + G_n)(I + E_n) and eps_{n+1} = (I + G_n) eps_n + Phi_c,n+1^-1 d_n, G_n = Phi_c,n+1^-1 (S_n - S_c) Phi_c,n,
    d_n the Taylor polynomial and remainder at m_n less m_n+1.  This keeps the interval wrapping of the rotation out of the widths"""
    n = nsteps or R.nsteps
    N = R.order
    h = 2 * arb.pi() / n
    m = [arb(v) for v in z0]
    Phic, E, I = identity(), arb_mat(2, 2), identity()
    eps = arb_mat(2, 1)
    dz = arb(0, r)
    for i in range(n):
        t0 = i * h
        Phi = Phic * (I + E)
        zc = [m[c] + (Phic * eps)[c, 0] for c in range(2)]
        Zs = [zc[c] + Phi[c, 0] * dz + Phi[c, 1] * dz for c in range(2)]
        Jet.set(2, 1)
        state0 = [Zs[0], arb(1), arb(0), Zs[1], arb(0), arb(1)]
        B = R.a_priori(t0, h, state0)
        rem = [arb(0)] * 6 if R.drop else R.remainder(t0, h, B, N)
        co = R.taylor(t0, state0, N - 1)
        nxt = [a + b for a, b in zip(R.poly(co, h, N), rem)]
        S = arb_mat(2, 2, [nxt[1], nxt[2], nxt[4], nxt[5]])
        Jet.set(2, 0)
        cp = R.taylor(t0, m, N - 1)
        pm = [a + b for a, b in zip(R.poly(cp, h, N), (rem[0], rem[3]))]
        m1 = [v.mid() for v in pm]
        d = arb_mat(2, 1, [pm[0] - m1[0], pm[1] - m1[1]])
        Sc = arb_mat(2, 2, [S[a, b].mid() for a in range(2) for b in range(2)])
        Phic1 = Sc * Phic
        iP = Phic1.inv()
        G = iP * (S - Sc) * Phic
        eps = eps + G * eps + iP * d
        E = E + G + G * E
        Phic, m = Phic1, m1
        if verbose:
            print(i, "eps %.1e  E %.1e" % (max(float(abs(eps[a, 0]).upper()) for a in range(2)), max(float(E[a, b].rad()) for a in range(2) for b in range(2))), flush=True)
    zT = [m[c] + (Phic * eps)[c, 0] for c in range(2)]
    return zT, Phic * (I + E)


def krawczyk(R, z0, r, nsteps=None, verbose=False):
    zT, J = lohner_echo(R, z0, r, nsteps, verbose)
    F0 = [zT[0] - z0[0], zT[1] - z0[1]]
    Nm = J - identity()
    Cm = arb_mat(2, 2, [Nm[a, b].mid() for a in range(2) for b in range(2)]).inv()
    M = identity() - Cm * Nm
    dz = arb(0, r)
    K = [-(Cm[a, 0] * F0[0] + Cm[a, 1] * F0[1]) + M[a, 0] * dz + M[a, 1] * dz for a in range(2)]
    rho = max(abs(M[a, 0]).upper() + abs(M[a, 1]).upper() for a in range(2))
    inside = all(abs(K[a]) < arb(r) for a in range(2))
    return dict(F0=F0, J=J, C=Cm, K=K, rho=rho, closes=bool(inside and rho < 1), trace=J[0, 0] + J[1, 1], det=J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0])
