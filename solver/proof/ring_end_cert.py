#!/usr/bin/env python3
"""Ball-arithmetic enclosures of the closed light rays of a stored RT-gauge sample (#1335, proof/RING_END_PROOF.md).

    ring_end_cert.py field SAMPLE.npz            exact sum against State.eval, and the ray equations against light_rays.field_y
    ring_end_cert.py pilot SAMPLE.npz [--z=x,y]  one ray over one half echo, enclosed: width and time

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


def field_series(cm, x):
    """a, a_x, a_xx as series in s, from the series cm[m] of the coefficients c_m and the series x"""
    u = 1 - 2 * x * x
    th = u.acos()
    w2 = 1 - u * u
    P0 = Q1 = Q2 = None
    for m in range(len(cm)):
        s_, c_ = (m * th).sin_cos()
        t0 = cm[m] * c_
        P0 = t0 if P0 is None else P0 + t0
        if m:
            t1 = (m * cm[m]) * s_
            t2 = (m * m * cm[m]) * c_
            Q1 = t1 if Q1 is None else Q1 + t1
            Q2 = t2 if Q2 is None else Q2 + t2
    P1 = Q1 * w2.rsqrt()
    P2 = (u * P1 - Q2) * w2.inv()
    return P0, -4 * x * P1, -4 * P1 + 16 * x * x * P2


class Rays:
    """Taylor integration of z and its variational matrix over the phase t, dz/dt = nu F, with a priori enclosure and remainder"""

    def __init__(self, fld, order=24, nsteps=64, mutate=""):
        self.f, self.order, self.nsteps, self.mutate = fld, order, nsteps, mutate
        self.nu = fld.nu
        self.drop = mutate == "drop"
        self.sigma = -1 if mutate == "sign" else 1

    def rhs(self, cm, z, Phi):
        """series of nu F and nu J Phi; cm = series of c_m; z = [x, y]; Phi = [p11, p12, p21, p22]"""
        x, y = z
        a, ax, axx = field_series(cm, x)
        R = (y * y + a * a).sqrt()
        iR = R.inv()
        ix = x.inv()
        iR3 = iR * iR * iR
        aax = a * ax
        nu, sg = self.nu, self.sigma
        fx = nu * (x + y * iR)
        fy = nu * (R * ix - sg * aax * iR)
        J11 = 1 - y * aax * iR3
        J12 = a * a * iR3
        J21 = aax * iR * ix - R * ix * ix - sg * ((ax * ax + a * axx) * iR - aax * aax * iR3)
        J22 = y * iR * ix + sg * aax * y * iR3
        p11, p12, p21, p22 = Phi
        return [fx, fy], [nu * (J11 * p11 + J12 * p21), nu * (J11 * p12 + J12 * p22),
                          nu * (J21 * p11 + J22 * p21), nu * (J21 * p12 + J22 * p22)]

    def taylor(self, t0, init, N):
        """Taylor coefficients c_0 .. c_N of the solution from init = (x, y, p11, p12, p21, p22) at t0 (arb, may be balls)"""
        old = ctx.cap
        tc = self.f.time_series(t0, N + 1)
        comps = [arb_series([v]) for v in init]
        for L in range(1, N + 1):
            ctx.cap = L
            cm = [arb_series(c[:L]) for c in tc]
            fz, fp = self.rhs(cm, comps[:2], comps[2:])
            ctx.cap = L + 1
            comps = [arb_series([v]) + q.integral() for v, q in zip(init, fz + fp)]
        ctx.cap = old
        return [c.coeffs() + [arb(0)] * (N + 1 - len(c.coeffs())) for c in comps]

    def f0(self, t0, state):
        """nu F and nu J Phi at the values `state` (balls) and time t0 (ball): six arb"""
        old = ctx.cap
        ctx.cap = 1
        tc = self.f.time_series(t0, 1)
        cm = [arb_series(c[:1]) for c in tc]
        fz, fp = self.rhs(cm, [arb_series([v]) for v in state[:2]], [arb_series([v]) for v in state[2:]])
        ctx.cap = old
        return [q.coeffs()[0] for q in fz + fp]

    def a_priori(self, t0, h, state):
        """a box B with state + [0, h] f(B) inside B, for t in the ball t0 + [0, h]"""
        tt = t0 + arb(0).union(h)
        f = self.f0(tt, state)
        B = [v.union(v + h * q) for v, q in zip(state, f)]
        for _ in range(60):
            B = [arb(b.mid(), b.rad() * arb("1.2") + arb(2) ** -(PREC - 20)) for b in B]
            f = self.f0(tt, B)
            im = [v + arb(0).union(h) * q for v, q in zip(state, f)]
            if all(b.contains(i) for b, i in zip(B, im)):
                return B, im
            B = [b.union(i) for b, i in zip(B, im)]
        raise RuntimeError("no a priori enclosure: step too long")

    def step(self, t0, h, state):
        """state at t0 + h from state at t0 (six arb balls)"""
        N = self.order
        B, _ = self.a_priori(t0, h, state)
        co = self.taylor(t0, state, N - 1)
        out = []
        if self.drop:
            rem = [arb(0)] * 6
        else:
            rem = [c[N] for c in self.taylor(t0 + arb(0).union(h), B, N)]
        hp = [arb(1)]
        for k in range(N):
            hp.append(hp[-1] * h)
        for i in range(6):
            v = sum((co[i][k] * hp[k] for k in range(N)), arb(0)) + rem[i] * hp[N]
            out.append(v)
        return out

    def integrate(self, state, t_start=None, nsteps=None, verbose=False):
        n = nsteps or self.nsteps
        h = 2 * arb.pi() / n
        t = arb(0) if t_start is None else t_start
        for i in range(n):
            state = self.step(t + i * h, h, state)
            if verbose:
                print(i, [float(v.rad()) for v in state[:2]], flush=True)
        return state


def unit(z):
    return list(z) + [arb(1), arb(0), arb(0), arb(1)]
