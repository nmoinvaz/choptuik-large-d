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
from flint import acb, acb_mat, arb, arb_mat, arb_series, ctx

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

    def perturb(self, eps):
        """--mutate=field: one cosine coefficient changed"""
        self.A[4, 2] = self.A[4, 2] + eps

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


class FamilyField:
    """the cubic interpolant in D of the exact fields of four samples, expanded to second order in the offset delta from the ball Dc:
    a(t, x; Dc + delta) = sum_e delta^e a_e(t, x), and the same for nu.  `time_series` returns for every m a list over e of the Taylor
    coefficients in s of c_m,e(t0 + s)"""

    def __init__(self, paths, Dnames, Dc, orders=3):
        fs = [p if isinstance(p, ExactField) else ExactField(p) for p in paths]
        Ds = [arb(d) for d in Dnames]
        nk = len(fs)
        lam = []
        for k in range(nk):
            row = []
            for i in range(k + 1):
                den = arb(1)
                for j in range(k + 1):
                    if j != i:
                        den = den * (Ds[i] - Ds[j])
                row.append(1 / den)
            lam.append(row)
        zA, zB = arb_mat(fs[0].A.nrows(), fs[0].A.ncols()), arb_mat(fs[0].B.nrows(), fs[0].B.ncols())
        ddA = [sum((lam[k][i] * fs[i].A for i in range(k + 1)), zA) for k in range(nk)]
        ddB = [sum((lam[k][i] * fs[i].B for i in range(k + 1)), zB) for k in range(nk)]
        ddn = [sum((lam[k][i] * fs[i].nu for i in range(k + 1)), arb(0)) for k in range(nk)]
        q = [[arb(1)]]
        for k in range(1, nk):
            c = (Dc - Ds[k - 1])
            p = q[-1]
            q.append([(c * p[e] if e < len(p) else 0) + (p[e - 1] if e else 0) for e in range(len(p) + 1)])
        self.Ae = []
        for e in range(orders):
            part = ExactField.__new__(ExactField)
            part.n, part.J = fs[0].n, fs[0].J
            ks = [k for k in range(nk) if e < len(q[k])]
            part.A = sum((q[k][e] * ddA[k] for k in ks), zA)
            part.B = sum((q[k][e] * ddB[k] for k in ks), zB)
            self.Ae.append(part)
        self.nu = [sum((q[k][e] * ddn[k] for k in range(nk) if e < len(q[k])), arb(0)) for e in range(orders)]
        self.n = fs[0].n

    def time_series(self, t0, N):
        per = [p.time_series(t0, N) for p in self.Ae]
        return [[per[e][m] for e in range(len(per))] for m in range(self.n + 1)]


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

    def __truediv__(self, n):
        return Jet({k: q / n for k, q in self.c.items()})

    def compose(self, g):
        """sum_q g[q] (self - self.v)^q, with g[q] the series of the Taylor coefficients of the function at self.v"""
        z = (0,) * Jet.NP
        d = Jet({k: q for k, q in self.c.items() if k != z})
        out = g[0] if isinstance(g[0], Jet) else Jet({z: g[0]})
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
        i3 = ir * ir * ir
        g = [r, ir / 2, -i3 / 8, i3 * ir * ir / 16]
        return self.compose(g[: Jet.K + 1])


def field_derivs(cm, x, nder):
    """a, a_x, ... (nder + 1 series) at the series x, from the series cm[m] of the coefficients c_m"""
    u = 1 - 2 * x * x
    th = u.acos()
    iw = (1 - u * u).rsqrt()
    Q = [None] * 5
    for m in range(len(cm)):
        s_, c_ = (m * th).sin_cos()
        terms = (cm[m] * c_, (m * cm[m]) * s_, (m * m * cm[m]) * c_, (m ** 3 * cm[m]) * s_, (m ** 4 * cm[m]) * c_)
        for q in range(nder + 1):
            if m == 0 and q:
                continue
            Q[q] = terms[q] if Q[q] is None else Q[q] + terms[q]
    P = [Q[0]]
    if nder >= 1:
        P.append(Q[1] * iw)
    if nder >= 2:
        P.append((P[1] * u - Q[2]) * iw * iw)
    if nder >= 3:
        P.append((P[2] * (3 * u) + P[1] - Q[3] * iw) * iw * iw)
    if nder >= 4:
        i2 = iw * iw
        P.append((Q[4] - 4 * Q[2]) * i2 * i2 - 6 * Q[3] * u * iw * i2 * i2 + 9 * Q[1] * u * iw * i2 * i2 - 15 * Q[2] * u * u * i2 * i2 * i2
                 + 15 * Q[1] * u * u * u * iw * i2 * i2 * i2)
    up = -4 * x
    out = [P[0]]
    if nder >= 1:
        out.append(P[1] * up)
    if nder >= 2:
        out.append(P[2] * (up * up) - P[1] * 4)
    if nder >= 3:
        out.append(P[3] * (up * up * up) + P[2] * ((12 if KW.get("mutate") == "derivs" else -12) * up))
    if nder >= 4:
        out.append(P[4] * (up * up * up * up) - P[3] * (24 * up * up) + P[2] * 48)
    return out


class Rays:
    """Taylor integration of the jets of the ray flow over the phase t, dz/dt = nu F, with a priori enclosure and remainder"""

    def __init__(self, fld, order=24, nsteps=64, mutate=""):
        self.f, self.order, self.nsteps, self.mutate = fld, order, nsteps, mutate
        self.nu = fld.nu
        self.fam = hasattr(fld, "Ae")
        self.drop = mutate == "drop"
        self.sigma = -1 if mutate == "sign" else 1

    def cmodes(self, tc, L):
        """the series of c_m cut to L terms: plain series, or for a family jets in the parameter D (keys (0, 0, e))"""
        if not self.fam:
            return [arb_series(c[:L]) for c in tc]
        return [Jet({(0, 0, e): arb_series(c[e][:L]) for e in range(min(Jet.K, len(c) - 1) + 1)}) for c in tc]

    def nu_now(self):
        if not self.fam:
            return self.nu
        return Jet({(0, 0, e): arb_series([self.nu[e]]) for e in range(min(Jet.K, len(self.nu) - 1) + 1)})

    def rhs(self, cm, xj, yj):
        K = Jet.K
        nu = self.nu_now()
        A = field_derivs(cm, xj.v, K + 1)
        a = xj.compose([A[q] / _fact(q) for q in range(K + 1)])
        ax = xj.compose([A[q + 1] / _fact(q) for q in range(K + 1)])
        R = (yj * yj + a * a).sqrt()
        iR = R.inv()
        ix = xj.inv()
        fx = (xj + yj * iR) * nu
        fy = (R * ix - (a * ax) * iR * self.sigma) * nu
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
            cm = self.cmodes(tc, L)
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
        cm = self.cmodes(tc, 1)
        xj, yj = (Jet({k: arb_series([state[c * nk + i]]) for i, k in enumerate(keys)}) for c in range(2))
        f = self.rhs(cm, xj, yj)
        ctx.cap = old
        return [f[c].c[k].coeffs()[0] for c in range(2) for k in keys]

    def pert_consts(self, tt, xb, yb, delta):
        """bounds over the box xb x yb and the time ball tt, for fields within delta of this one in the norm
        max(|da|, |da_x|, |da_xx|, |da_xxx|) and |dnu| <= delta: the raw (nu-free) row-sum bounds of the partials of F = (x + y / R, R / x - a a_x / R):
        Fv = sup |F|, L = sup |D_z F|, c1 = sup (|F_a| + |F_ax|), c2 = sup sum_j |D_z F_j|_(a, ax, axx), L2 = sup |D_z^2 F|"""
        NP, old = 6, ctx.cap
        ctx.cap = 1
        Jet.set(NP, 2)
        zero = (0,) * NP

        def unit6(i):
            return tuple(1 if j == i else 0 for j in range(NP))

        def var(i, val):
            return Jet({zero: arb_series([val]), unit6(i): arb_series([arb(1)])})
        tc = self.f.time_series(tt, 1)
        cm = self.cmodes(tc, 1)
        xj, yj = var(0, xb), var(1, yb)
        al = [var(2 + k, arb(0, delta)) for k in range(4)]
        A = field_derivs(cm, xj.v, 3)
        a = xj.compose([al[0] + Jet({zero: A[0]}), al[1] + Jet({zero: A[1]}), (al[2] + Jet({zero: A[2]})) / 2])
        ax = xj.compose([al[1] + Jet({zero: A[1]}), al[2] + Jet({zero: A[2]}), (al[3] + Jet({zero: A[3]})) / 2])
        Rr = (yj * yj + a * a).sqrt()
        iR = Rr.inv()
        fx = xj + yj * iR
        fy = Rr * xj.inv() - (a * ax) * iR * self.sigma
        F = (fx, fy)

        def co(c, key):
            q = F[c].c.get(key)
            return arb(0) if q is None else q.coeffs()[0]

        def up(v):
            return abs(v).upper()

        def add_(k1, k2):
            return tuple(x + y for x, y in zip(k1, k2))
        res = dict(Fv=max(up(co(c, zero)) for c in range(2)),
                   L=max(up(sum((up(co(c, unit6(j))) for j in range(2)), arb(0))) for c in range(2)),
                   c1=max(up(up(co(c, unit6(2))) + up(co(c, unit6(3)))) for c in range(2)),
                   c2=max(up(sum((up(co(c, add_(unit6(j), unit6(2 + k)))) for j in range(2) for k in range(3)), arb(0))) for c in range(2)),
                   L2=max(up(sum((up(co(c, add_(unit6(j), unit6(k)))) * (2 if j == k else 1) for j in range(2) for k in range(2)), arb(0))) for c in range(2)))
        ctx.cap = old
        return res

    def a_priori(self, t0, h, state):
        """a box B with state + [0, h] f(B) inside B, over the ball t0 + [0, h]"""
        tt = t0 + arb(0).union(h)
        f = self.f0(tt, state)
        B = [v.union(v + h * q) for v, q in zip(state, f)]
        for _ in range(60):
            B = [arb(b.mid(), b.rad() * arb("1.2") + arb(2) ** -(PREC - 20)) for b in B]
            f = self.f0(tt, B)
            im = [v + arb(0).union(h) * q for v, q in zip(state, f)]
            if not all(i.is_finite() for i in im):
                raise RuntimeError("a priori enclosure left the field's domain: step too long for this flow")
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


def lohner_echo(R, z0, r, nsteps=None, verbose=False, pert=None):
    """one half echo from the point z0, and the enclosure of its Jacobian over the box z0 + [-r, r]^2.  In steps of the Taylor method:
    the flow of z0 is m_n + Phi_c,n eps_n, with m_n a number, Phi_c,n a product of point step matrices and eps_n a box in their frame;
    the Jacobian over the box is Phi_c,n (I + E_n).  With S_n the step Jacobian over the enclosed set and S_c its midpoint,
    I + E_{n+1} = (I + G_n)(I + E_n) and eps_{n+1} = (I + G_n) eps_n + Phi_c,n+1^-1 d_n, G_n = Phi_c,n+1^-1 (S_n - S_c) Phi_c,n,
    d_n the Taylor polynomial and remainder at m_n less m_n+1.  This keeps the interval wrapping of the rotation out of the widths.
    With pert = (delta, marg) the same for every field within delta of R's (section 8 of proof/RING_END_PROOF.md): the step adds
    pert_n to d and X_n to S, and marg is the width of the tube around the enclosed flow on which the constants are taken"""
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
        pn = Xn = arb(0)
        if pert:
            dl, marg = pert
            cs = R.pert_consts(t0 + arb(0).union(h), B[0] + arb(0, marg), B[3] + arb(0, marg), dl)
            nu = R.nu
            Lz, dlt = nu * cs["L"], arb(dl)
            c1 = (nu * cs["c1"] + cs["Fv"] + cs["c1"] * dlt) * dlt
            pn = c1 * ((Lz * h).exp() - 1) / Lz
            c2 = (nu * cs["c2"] + cs["L"] + cs["c2"] * dlt) * dlt
            Xn = h * (c2 + nu * cs["L2"] * pn) * ((Lz + c2) * h).exp()
            if not (arb(2) * pn * (Lz * h).exp()).upper() < marg:
                raise RuntimeError("the tube margin is too small for the perturbation at step %d" % i)
            S = S + arb_mat(2, 2, [arb(0, Xn.upper())] * 4)
        Jet.set(2, 0)
        cp = R.taylor(t0, m, N - 1)
        pm = [a + b for a, b in zip(R.poly(cp, h, N), (rem[0], rem[3]))]
        m1 = [v.mid() for v in pm]
        d = arb_mat(2, 1, [pm[0] - m1[0] + arb(0, pn.upper()), pm[1] - m1[1] + arb(0, pn.upper())])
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


def point_echo(R, z0, nsteps=None):
    """the half echo of the point z0 alone: an enclosure of P(z0) with no variational part"""
    n = nsteps or R.nsteps
    N = R.order
    h = 2 * arb.pi() / n
    Jet.set(2, 0)
    m = [arb(v) for v in z0]
    for i in range(n):
        t0 = i * h
        B = R.a_priori(t0, h, m)
        rem = [arb(0)] * 2 if R.drop else R.remainder(t0, h, B, N)
        co = R.taylor(t0, m, N - 1)
        m = [a + b for a, b in zip(R.poly(co, h, N), rem)]
    return m


def newton(R, z0, iters=4, log=print):
    """chord steps on P(z) - z with the midpoint Jacobian at z0; returns the last point as arb numbers"""
    z = [arb(v) for v in z0]
    _, J = lohner_echo(R, z, 0)
    Nm = arb_mat(2, 2, [J[a, b].mid() - (1 if a == b else 0) for a in range(2) for b in range(2)])
    iN = Nm.inv()
    for it in range(iters):
        zT = point_echo(R, z)
        F = [zT[0].mid() - z[0], zT[1].mid() - z[1]]
        step = iN * arb_mat(2, 1, F)
        z = [(z[c] - step[c, 0]).mid() for c in range(2)]
        log("chord %d: |F| %.2e" % (it, max(float(abs(f)) for f in F)))
    return z


def unit(i, n=3):
    return tuple(1 if j == i else 0 for j in range(n))


def addk(a, b):
    return tuple(x + y for x, y in zip(a, b))


def layout3(Zs, K):
    """the initial jets of (x, y) as a list in the layout of taylor: component, then Jet.keys()"""
    keys = Jet.keys()
    return [Zs[c] if k == (0, 0, 0) else (arb(1) if k == unit(c) else arb(0)) for c in range(2) for k in keys]


def lohner3(R, Rc, z0, r, rD, second, nsteps=None, verbose=False):
    """the half echo of the family at the point z0, and over the box z0 + [-r, r]^2 x [-rD, rD] in (x, y, D - D0), the enclosures of
    the Jacobian J (2 x 3, over (x, y, D)) and, with `second`, of the second derivatives Psi[c][j][k].  R is the field over the D ball,
    Rc the field at D0 itself.  The first derivatives are propagated as in lohner_echo with 3 x 3 matrices (last row 0 0 1);
    Psi_{n+1} = S_n Psi_n + Psi_step (Phi_n, Phi_n) with the interval matrices, so Psi has the naive interval wrapping"""
    n = nsteps or R.nsteps
    N = R.order
    h = 2 * arb.pi() / n
    K = 2 if second else 1
    keys2 = None
    m = [arb(v) for v in z0]
    I3 = arb_mat(3, 3, [1 if a == b else 0 for a in range(3) for b in range(3)])
    Phic, E, eps = I3, arb_mat(3, 3), arb_mat(3, 1)
    dw = [arb(0, r), arb(0, r), arb(0, rD)]
    Psi = [[[arb(0)] * 3 for _ in range(3)] for _ in range(2)]
    for i in range(n):
        t0 = i * h
        Phi = Phic * (I3 + E)
        pe = Phic * eps
        zc = [m[c] + pe[c, 0] for c in range(2)]
        Zs = [zc[c] + sum((Phi[c, j] * dw[j] for j in range(3)), arb(0)) for c in range(2)]
        Jet.set(3, K)
        keys = Jet.keys()
        state0 = layout3(Zs, K)
        B = R.a_priori(t0, h, state0)
        rem = [arb(0)] * len(state0) if R.drop else R.remainder(t0, h, B, N)
        co = R.taylor(t0, state0, N - 1)
        nxt = dict(zip([(c, k) for c in range(2) for k in keys], [a + b for a, b in zip(R.poly(co, h, N), rem)]))
        S = arb_mat(3, 3, [nxt[(c, unit(j))] if c < 2 else (1 if j == 2 else 0) for c in range(3) for j in range(3)])
        if second:
            Ps = [[[(nxt[(c, addk(unit(j), unit(k)))] * (2 if j == k else 1)) for k in range(3)] for j in range(3)] for c in range(2)]
        Jet.set(3, 0)
        cp = Rc.taylor(t0, m, N - 1)
        remp = [arb(0)] * 2 if Rc.drop else Rc.remainder(t0, h, Rc.a_priori(t0, h, m), N)
        pm = [a + b for a, b in zip(Rc.poly(cp, h, N), remp)]
        m1 = [v.mid() for v in pm]
        d = arb_mat(3, 1, [pm[0] - m1[0], pm[1] - m1[1], 0])
        Sc = arb_mat(3, 3, [S[a, b].mid() for a in range(3) for b in range(3)])
        Phic1 = Sc * Phic
        iP = Phic1.inv()
        G = iP * (S - Sc) * Phic
        if second:
            Psi = [[[sum((S[c, l] * Psi[l][j][k] for l in range(2)), arb(0)) +
                     sum((Ps[c][l][q] * Phi[l, j] * Phi[q, k] for l in range(3) for q in range(3)), arb(0))
                     for k in range(3)] for j in range(3)] for c in range(2)]
        eps = eps + G * eps + iP * d
        E = E + G + G * E
        Phic, m = Phic1, m1
        if verbose:
            print(i, "eps %.1e  E %.1e" % (max(float(abs(eps[a, 0]).upper()) for a in range(3)), max(float(E[a, b].rad()) for a in range(3) for b in range(3))), flush=True)
    pe = Phic * eps
    zT = [m[c] + pe[c, 0] for c in range(2)]
    return zT, Phic * (I3 + E), Psi


def krawczyk3(R, Rc, z0, r, rD, nsteps=None, verbose=False):
    """Krawczyk test for H(x, y, D) = (P - z, tr DP - 2) on the box z0 + [-r, r]^2 x D0 + [-rD, rD]"""
    zT, JA, _ = lohner3(Rc, Rc, z0, 0, 0, False, nsteps, verbose)
    H0 = arb_mat(3, 1, [zT[0] - z0[0], zT[1] - z0[1], JA[0, 0] + JA[1, 1] - 2])
    zB, JB, Psi = lohner3(R, Rc, z0, r, rD, True, nsteps, verbose)
    Hp = arb_mat(3, 3, [JB[a, b] - (1 if a == b else 0) for a in range(2) for b in range(3)] +
                 [Psi[0][0][k] + Psi[1][1][k] for k in range(3)])
    C = arb_mat(3, 3, [Hp[a, b].mid() for a in range(3) for b in range(3)]).inv()
    M = arb_mat(3, 3, [1 if a == b else 0 for a in range(3) for b in range(3)]) - C * Hp
    dw = [arb(0, r), arb(0, r), arb(0, rD)]
    rr = [r, r, rD]
    Kv = [-(C * H0)[a, 0] + sum((M[a, b] * dw[b] for b in range(3)), arb(0)) for a in range(3)]
    rho = max(sum((abs(M[a, b]).upper() * rr[b] / rr[a] for b in range(3)), arb(0)) for a in range(3))
    inside = all(abs(Kv[a]) < arb(rr[a]) for a in range(3))
    return dict(H0=H0, Hp=Hp, C=C, K=Kv, rho=rho, closes=bool(inside and rho < 1), JB=JB, Psi=Psi)


def krawczyk(R, z0, r, nsteps=None, verbose=False, pert=None):
    zT, J = lohner_echo(R, z0, r, nsteps, verbose, pert)
    F0 = [zT[0] - z0[0], zT[1] - z0[1]]
    Nm = J - identity()
    Cm = arb_mat(2, 2, [Nm[a, b].mid() for a in range(2) for b in range(2)]).inv()
    M = identity() - Cm * Nm
    dz = arb(0, r)
    K = [-(Cm[a, 0] * F0[0] + Cm[a, 1] * F0[1]) + M[a, 0] * dz + M[a, 1] * dz for a in range(2)]
    rho = max(abs(M[a, 0]).upper() + abs(M[a, 1]).upper() for a in range(2))
    inside = all(abs(K[a]) < arb(r) for a in range(2))
    return dict(F0=F0, J=J, C=Cm, K=K, rho=rho, closes=bool(inside and rho < 1), trace=J[0, 0] + J[1, 1], det=J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0])


def out(v, digits=12):
    """a ball as [lower, upper] with `digits` significant digits, rounded outward"""
    return [_round(v.lower(), digits, -1), _round(v.upper(), digits, 1)]


def _round(v, digits, sign):
    from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
    d = Decimal(v.str(60, radius=False)) + sign * Decimal(10) ** -50
    q = Decimal(1).scaleb(d.adjusted() - digits + 1)
    return str(d.quantize(q, rounding=ROUND_CEILING if sign > 0 else ROUND_FLOOR))


def csv_row(state, kind):
    import csv
    for row in csv.DictReader(open(os.path.join(NEWMATH, "ring_end_rings.csv"))):
        if row["state"] == state and row["kind"] == kind:
            return row
    raise SystemExit("no csv row for %s %s" % (state, kind))


SAMPLES = ("3.45751953125", "3.45986328125", "3.46220703125", "3.46455078125")


def finish(ok, what):
    print(("PASS: " if ok else "FAIL: ") + what)
    sys.exit(0 if ok else 1)


def cmd_family():
    """the saddle-node of the family: Newton (one Jacobian, chord) on H = (P - z, tr DP - 2) over (x, y, D), then the Krawczyk test on
    the box w + [-r, r]^2 x [-rD, rD], and the two nondegeneracy numbers a = l . P_D and b = l . Psi(v, v) / 2 of the fold"""
    import json
    folder = ARGS[1]
    mutate = KW.get("mutate", "")
    fs = [ExactField(os.path.join(folder, "D%s_nq160.npz" % d)) for d in SAMPLES]
    if mutate == "field":
        fs[1].perturb(1e-3)
    order, nsteps = int(KW.get("order", 32)), int(KW.get("nsteps", 64))
    r, rD = float(KW.get("r", "1e-10")), float(KW.get("rD", "1e-10"))
    w = [arb(v) if len(v) > 20 else arb(float(v)) for v in KW["w"].split(",")]
    t00 = time.time()

    def rays(D, ball=0.0):
        Dc = D + arb(0, ball) if ball else D
        return Rays(FamilyField(fs, SAMPLES, Dc), order=order, nsteps=nsteps, mutate=mutate)

    def Hvec(w):
        Rc = rays(w[2])
        zT, J, _ = lohner3(Rc, Rc, w[:2], 0, 0, False, nsteps)
        return arb_mat(3, 1, [zT[0].mid() - w[0], zT[1].mid() - w[1], J[0, 0].mid() + J[1, 1].mid() - 2])

    iters = int(KW.get("iters", 1))
    if iters:
        Rc, Rb = rays(w[2]), rays(w[2], 1e-12)
        _, JB, Psi = lohner3(Rb, Rc, w[:2], 1e-12, 1e-12, True, nsteps)
        Hp = arb_mat(3, 3, [JB[a, b].mid() - (1 if a == b else 0) for a in range(2) for b in range(3)] +
                     [Psi[0][0][k].mid() + Psi[1][1][k].mid() for k in range(3)])
        iH = Hp.inv()
        print("Jacobian of H at the start: %.0f s" % (time.time() - t00), flush=True)
        for it in range(iters):
            Hv = Hvec(w)
            st = iH * Hv
            w = [(w[k] - st[k, 0]).mid() for k in range(3)]
            print("chord %d  |H| %.2e  step %.2e  %.0f s  w = %s" % (it, max(float(abs(Hv[k, 0])) for k in range(3)),
                  max(float(abs(st[k, 0])) for k in range(3)), time.time() - t00, " ".join(v.str(22, radius=False) for v in w)), flush=True)
    try:
        res = krawczyk3(rays(w[2], rD), rays(w[2]), w[:2], r, rD, nsteps, bool(KW.get("verbose")))
    except (RuntimeError, ZeroDivisionError) as e:
        finish(False, "no enclosure: %s" % e)
    root = [w[k] + res["K"][k] for k in range(3)]
    JB, Psi = res["JB"], res["Psi"]
    p, q, rr_, ss = JB[0, 0] - 1, JB[0, 1], JB[1, 0], JB[1, 1] - 1
    v, ell = (q, -p), (rr_, -p)
    fa = ell[0] * JB[0, 2] + ell[1] * JB[1, 2]
    fb = sum((ell[c] * Psi[c][j][k] * v[j] * v[k] for c in range(2) for j in range(2) for k in range(2)), arb(0)) / 2
    rec = dict(mutate=mutate, order=order, nsteps=nsteps, prec=PREC, r=r, rD=rD, seconds=round(time.time() - t00),
               centre=[v.str(30, radius=False) for v in w], closes=res["closes"], rho_upper=float(res["rho"]),
               K_over_r=[float(abs(res["K"][k]).upper() / rr) for k, rr in enumerate((r, r, rD))],
               root_x=out(root[0]), root_y=out(root[1]), D_end=out(root[2], 14),
               trace_over_box=out(JB[0, 0] + JB[1, 1], 8), det_over_box=out(JB[0, 0] * JB[1, 1] - JB[0, 1] * JB[1, 0], 8),
               N_entries=[out(p, 6), out(q, 6), out(rr_, 6), out(ss, 6)], a=out(fa, 6), b=out(fb, 6),
               a_nonzero=bool(fa.lower() > 0 or fa.upper() < 0), b_nonzero=bool(fb.lower() > 0 or fb.upper() < 0),
               a_over_b_positive=bool((fa / fb).lower() > 0) if (fb.lower() > 0 or fb.upper() < 0) else None,
               python_flint=__import__("flint").__version__, flint_lib=".".join(str(int(__import__("flint").__FLINT_RELEASE__) // d % 100) for d in (10000, 100, 1)))
    print(json.dumps(rec, indent=1))
    if "json" in KW:
        json.dump(rec, open(KW["json"], "w"), indent=1)
    finish(res["closes"] and rec["a_nonzero"] and rec["b_nonzero"], "the test closes and a, b are not 0")


def cmd_derivs():
    """the derivatives a_x .. a_xxxx of field_derivs against central differences of the one below, in arb with h = 1e-15: exit 0 when
    they agree to 1e-18 relative at 24 points (t, x); `--mutate=derivs` flips the sign of the a_xxx term"""
    fld = ExactField(ARGS[1])
    R = Rays(fld, order=8, nsteps=64)
    h = arb(10) ** -15
    worst = [0.0] * 4
    for i in range(6):
        cm = R.cmodes(fld.time_series(arb(i) * 0.9, 1), 1)
        for xv in ("0.2", "0.31", "0.37", "0.45"):
            x = arb(xv)
            d0 = [v.coeffs()[0] for v in field_derivs(cm, arb_series([x]), 4)]
            dp = [v.coeffs()[0] for v in field_derivs(cm, arb_series([x + h]), 3)]
            dm = [v.coeffs()[0] for v in field_derivs(cm, arb_series([x - h]), 3)]
            for q in range(4):
                fd = (dp[q] - dm[q]) / (2 * h)
                worst[q] = max(worst[q], float(abs(fd - d0[q + 1]) / (1 + abs(d0[q + 1]))))
    print("relative disagreement of a_x .. a_xxxx with the central differences:", ["%.1e" % w for w in worst])
    finish(max(worst) < 1e-18, "the derivatives of the field agree with central differences")


def _mult(idx):
    """the factor between the coefficient of a monomial in a Jet and the partial derivative: the product of the factorials of the exponents"""
    f = 1
    for v in set(idx):
        for q in range(2, idx.count(v) + 1):
            f *= q
    return f


def lohner_third(R, z0, r, nsteps=None, verbose=False):
    """the half echo at z0 and, over the box z0 + [-r, r]^2, the enclosures of J, Psi[c][j][k] and T[c][j][k][l], the first three
    derivatives of P.  J is propagated as in lohner_echo; Psi and T from the interval derivatives of the step map by the chain
    rule, so they have the naive interval wrapping"""
    n = nsteps or R.nsteps
    N = R.order
    h = 2 * arb.pi() / n
    m = [arb(v) for v in z0]
    Phic, E, I = identity(), arb_mat(2, 2), identity()
    eps = arb_mat(2, 1)
    dz = arb(0, r)
    rg = range(2)
    Psi = [[[arb(0)] * 2 for _ in rg] for _ in rg]
    T = [[[[arb(0)] * 2 for _ in rg] for _ in rg] for _ in rg]
    for i in range(n):
        t0 = i * h
        Phi = Phic * (I + E)
        zc = [m[c] + (Phic * eps)[c, 0] for c in rg]
        Zs = [zc[c] + Phi[c, 0] * dz + Phi[c, 1] * dz for c in rg]
        Jet.set(2, 3)
        keys = Jet.keys()
        state0 = [Zs[c] if k == (0, 0) else (arb(1) if k == unit(c, 2) else arb(0)) for c in rg for k in keys]
        B = R.a_priori(t0, h, state0)
        rem = [arb(0)] * len(state0) if R.drop else R.remainder(t0, h, B, N)
        co = R.taylor(t0, state0, N - 1)
        nxt = dict(zip([(c, k) for c in rg for k in keys], [a + b for a, b in zip(R.poly(co, h, N), rem)]))
        S = arb_mat(2, 2, [nxt[(c, unit(j, 2))] for c in rg for j in rg])
        Ps = [[[nxt[(c, addk(unit(a, 2), unit(b, 2)))] * _mult((a, b)) for b in rg] for a in rg] for c in rg]
        Ts = [[[[nxt[(c, addk(addk(unit(a, 2), unit(b, 2)), unit(d, 2)))] * _mult((a, b, d)) for d in rg] for b in rg] for a in rg] for c in rg]
        Jet.set(2, 0)
        cp = R.taylor(t0, m, N - 1)
        pm = [a + b for a, b in zip(R.poly(cp, h, N), (rem[0], rem[len(keys)]))]
        m1 = [v.mid() for v in pm]
        d = arb_mat(2, 1, [pm[0] - m1[0], pm[1] - m1[1]])
        Sc = arb_mat(2, 2, [S[a, b].mid() for a in rg for b in rg])
        Phic1 = Sc * Phic
        iP = Phic1.inv()
        G = iP * (S - Sc) * Phic
        T = [[[[sum((S[c, a] * T[a][j][k][l] for a in rg), arb(0)) +
                sum((Ps[c][a][b] * (Phi[a, j] * Psi[b][k][l] + Phi[a, k] * Psi[b][j][l] + Phi[a, l] * Psi[b][j][k]) for a in rg for b in rg), arb(0)) +
                sum((Ts[c][a][b][e] * Phi[a, j] * Phi[b, k] * Phi[e, l] for a in rg for b in rg for e in rg), arb(0))
                for l in rg] for k in rg] for j in rg] for c in rg]
        Psi = [[[sum((S[c, a] * Psi[a][j][k] for a in rg), arb(0)) + sum((Ps[c][a][b] * Phi[a, j] * Phi[b, k] for a in rg for b in rg), arb(0))
                 for k in rg] for j in rg] for c in rg]
        eps = eps + G * eps + iP * d
        E = E + G + G * E
        Phic, m = Phic1, m1
        if verbose:
            print(i, "eps %.1e  E %.1e" % (max(float(abs(eps[a, 0]).upper()) for a in rg), max(float(E[a, b].rad()) for a in rg for b in rg)), flush=True)
    zT = [m[c] + (Phic * eps)[c, 0] for c in rg]
    return zT, Phic * (I + E), Psi, T


def birkhoff(J, Psi, T):
    """the first Birkhoff (twist) coefficient of the fixed point of a map with Jacobian J (an arb_mat with det 1 taken as exact),
    second derivatives Psi[c][j][k] and third T[c][j][k][l], all arb.  With w the coordinate of the eigenvector of mu = e^{i theta}:
    w -> mu w + g20/2 w^2 + g11 w w~ + g02/2 w~^2 + g21/2 w^2 w~ + ..., the normal form is w -> mu w (1 + e^{-i theta} c1 |w|^2)
    with c1 = g20 g11 (1 - 2 mu)/(2 (mu^2 - mu)) + |g11|^2/(1 - mu~) + |g02|^2/(2 (mu^2 - mu~)) + g21/2 (Kuznetsov, Elements of Applied
    Bifurcation Theory, 3rd ed., sect. 4.3 *(unverified: not read here)*).  Returns (theta/2 pi, Re, Im of e^{-i theta} c1): Re is the
    rate of decay, zero for a map that preserves an area; Im is the twist"""
    tr = J[0, 0] + J[1, 1]
    cth = tr / 2
    sth = (1 - cth * cth).sqrt()
    mu = acb(cth, sth)
    mub = acb(cth, -sth)
    v = [acb(J[0, 1]), mu - J[0, 0]]
    vb = [x.conjugate() for x in v]
    ell = [acb(J[1, 0]), mu - J[0, 0]]
    nrm = ell[0] * v[0] + ell[1] * v[1]
    ell = [x / nrm for x in ell]

    def q2(p, q):
        return sum((ell[c] * Psi[c][j][k] * p[j] * q[k] for c in range(2) for j in range(2) for k in range(2)), acb(0))

    def q3(p, q, s):
        return sum((ell[c] * T[c][j][k][l] * p[j] * q[k] * s[l] for c in range(2) for j in range(2) for k in range(2) for l in range(2)), acb(0))
    g20, g11, g02, g21 = q2(v, v), q2(v, vb), q2(vb, vb), q3(v, v, vb)
    c1 = (g20 * g11 * (1 - 2 * mu) / (2 * (mu * mu - mu)) + g11 * g11.conjugate() / (1 - mub)
          + g02 * g02.conjugate() / (2 * (mu * mu - mub)) + g21 / 2)
    d = mub * c1
    th = cth.acos()
    return th / (2 * arb.pi()), d.real, d.imag


def henon_tensors(alpha):
    """x' = x cos a - (y - x^2) sin a, y' = x sin a + (y - x^2) cos a at the origin: area preserving, J a rotation"""
    ca, sa = alpha.cos(), alpha.sin()
    J = arb_mat(2, 2, [ca, -sa, sa, ca])
    Psi = [[[arb(0)] * 2 for _ in range(2)] for _ in range(2)]
    Psi[0][0][0], Psi[1][0][0] = 2 * sa, -2 * ca
    T = [[[[arb(0)] * 2 for _ in range(2)] for _ in range(2)] for _ in range(2)]
    return J, Psi, T


def cmd_twist():
    """claim 5: the rotation number and the twist coefficient of the stable ring, over the box of claim 1; or, with --henon=ALPHA, the
    same formula on the planted Henon map, against the angle per step measured from an orbit"""
    import json
    if "henon" in KW:
        al = arb(KW["henon"])
        J, Psi, T = henon_tensors(al)
        if KW.get("mutate") == "T":
            T = [[[[-x for x in l] for l in k] for k in j] for j in T]
            T[0][0][0][0] = arb(0.3)
        rho, dre, dim = birkhoff(J, Psi, T)
        print("rho", rho.str(15), "Re", dre.str(12), "Im", dim.str(15))
        import math
        a = float(al)
        ca, sa = math.cos(a), math.sin(a)
        for amp in (0.01, 0.02, 0.04):
            x, y, tot, n = amp, 0.0, 0.0, int(KW.get("orbit", 2000000))
            pw = complex(x, y)
            for _ in range(n):
                x, y = x * ca - (y - x * x) * sa, x * sa + (y - x * x) * ca
                w = complex(x, y)
                q = w * pw.conjugate()
                tot += math.atan2(q.imag, q.real)
                pw = w
            twist = (tot / n - a) / (amp * amp / (4 * sa * sa)); near = near if amp > 0.01 else abs(twist - float(dim.mid())) < 0.01 * abs(twist)
            print("amplitude", amp, "orbit twist per |w|^2: %.5f" % twist)
        finish(dre.contains(arb(0)) and near, "area preserved, and the twist is the orbit's at the smallest amplitude to 1%")
    path, z0 = ARGS[1], [arb(v) for v in KW["z"].split(",")]
    r = float(KW.get("r", "2e-10"))
    fld = ExactField(path)
    R = Rays(fld, order=int(KW.get("order", 32)), nsteps=int(KW.get("nsteps", 64)))
    t = time.time()
    zT, J, Psi, T = lohner_third(R, z0, r, verbose=bool(KW.get("verbose")))
    F0 = [zT[0] - z0[0], zT[1] - z0[1]]
    Nm = J - identity()
    Cm = arb_mat(2, 2, [Nm[a, b].mid() for a in range(2) for b in range(2)]).inv()
    M = identity() - Cm * Nm
    dz = arb(0, r)
    K = [-(Cm[a, 0] * F0[0] + Cm[a, 1] * F0[1]) + M[a, 0] * dz + M[a, 1] * dz for a in range(2)]
    rho_k = max(abs(M[a, 0]).upper() + abs(M[a, 1]).upper() for a in range(2))
    closes = bool(all(abs(K[a]) < arb(r) for a in range(2)) and rho_k < 1)
    if KW.get("mutate") == "T":
        T = [[[[-x for x in l] for l in k] for k in j] for j in T]
    rho, dre, dim = birkhoff(J, Psi, T)
    rec = dict(sample=os.path.basename(path), order=R.order, nsteps=R.nsteps, prec=PREC, r=r, seconds=round(time.time() - t), closes=closes,
               rho_upper=float(rho_k), trace=out(J[0, 0] + J[1, 1], 8), det=out(J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0], 8),
               rotation_number=out(rho, 8), decay_re=out(dre, 6), twist_im=out(dim, 6),
               rotation_away_from_resonances=bool(all(not (k * rho).contains(arb(q)) for k in range(1, 5) for q in range(5))),
               twist_nonzero=bool(dim.lower() > 0 or dim.upper() < 0), area_preserved=bool(dre.contains(arb(0))), mutate=KW.get("mutate", ""),
               python_flint=__import__("flint").__version__, flint_lib=".".join(str(int(__import__("flint").__FLINT_RELEASE__) // d % 100) for d in (10000, 100, 1)))
    print(json.dumps(rec, indent=1))
    if "json" in KW:
        json.dump(rec, open(KW["json"], "w"), indent=1)
    finish(closes and rec["twist_nonzero"] and rec["rotation_away_from_resonances"] and rec["area_preserved"], "the test closes, the twist is not 0, no resonance to order 4, area preserved")


def cmd_exclude():
    """the Krawczyk exclusion test on the box z + [-r, r]^2 of the half-echo map at phase 0: exit 0 when K(box) misses the box, so the
    box holds no fixed point; exit 1 when it does not"""
    import json
    mutate = KW.get("mutate", "")
    fld = ExactField(ARGS[1])
    if mutate == "field":
        fld.perturb(1e-3)
    R = Rays(fld, order=int(KW.get("order", 24)), nsteps=int(KW.get("nsteps", 64)), mutate=mutate)
    z0 = [arb(v) if "." in v and len(v) > 20 else arb(float(v)) for v in KW["z"].split(",")]
    r = float(KW.get("r", "1e-5"))
    t = time.time()
    try:
        zT, J = lohner_echo(R, z0, r, verbose=bool(KW.get("verbose")))
    except (RuntimeError, ZeroDivisionError) as e:
        finish(False, "no enclosure: %s" % e)
    F0 = [zT[0] - z0[0], zT[1] - z0[1]]
    Nm = J - identity()
    Cm = arb_mat(2, 2, [Nm[a, b].mid() for a in range(2) for b in range(2)]).inv()
    M = identity() - Cm * Nm
    dz = arb(0, r)
    K = [-(Cm[a, 0] * F0[0] + Cm[a, 1] * F0[1]) + M[a, 0] * dz + M[a, 1] * dz for a in range(2)]
    miss = [bool(abs(K[c]).lower() > r) for c in range(2)]
    inside = [bool(abs(K[c]).upper() < r) for c in range(2)]
    rho = max(abs(M[a, 0]).upper() + abs(M[a, 1]).upper() for a in range(2))
    rec = dict(sample=os.path.basename(ARGS[1]), mutate=mutate, order=R.order, nsteps=R.nsteps, z=[v.str(20, radius=False) for v in z0], r=r,
               seconds=round(time.time() - t), P_minus_z=[out(F0[0], 6), out(F0[1], 6)], K_lower_abs=[float(abs(K[c]).lower()) for c in range(2)],
               rho_upper=float(rho), excluded=bool(any(miss)), K_inside_box=bool(all(inside) and rho < 1),
               python_flint=__import__("flint").__version__, flint_lib=".".join(str(int(__import__("flint").__FLINT_RELEASE__) // d % 100) for d in (10000, 100, 1)))
    print(json.dumps(rec, indent=1))
    if "json" in KW:
        json.dump(rec, open(KW["json"], "w"), indent=1)
    finish(rec["excluded"], "no ring in the box")


def cmd_ring():
    import json
    path, z0 = ARGS[1], [arb(v) if "." in v and len(v) > 20 else arb(float(v)) for v in KW["z"].split(",")]
    r = float(KW.get("r", "2e-10"))
    mutate = KW.get("mutate", "")
    fld = ExactField(path)
    if mutate == "field":
        fld.perturb(1e-3)
    R = Rays(fld, order=int(KW.get("order", 24)), nsteps=int(KW.get("nsteps", 64)), mutate=mutate)
    t = time.time()
    z = newton(R, z0, int(KW.get("iters", 4))) if int(KW.get("iters", 4)) else z0
    try:
        pert = (float(KW["delta"]), float(KW.get("marg", "1e-5"))) if "delta" in KW else None
        res = krawczyk(R, z, r, verbose=bool(KW.get("verbose")), pert=pert)
    except (RuntimeError, ZeroDivisionError) as e:
        finish(False, "no enclosure: %s" % e)
    root = [z[c] + res["K"][c] for c in range(2)]
    rec = dict(sample=os.path.basename(path), mutate=mutate, order=R.order, nsteps=R.nsteps, prec=PREC, r=r, seconds=round(time.time() - t),
               delta=KW.get("delta"), marg=KW.get("marg") if "delta" in KW else None,
               centre=[v.str(30, radius=False) for v in z], box_radius=r, closes=res["closes"], rho_upper=float(res["rho"]),
               K_over_r=[float(abs(res["K"][c]).upper() / r) for c in range(2)],
               root_x=out(root[0]), root_y=out(root[1]), trace=out(res["trace"], 8), det=out(res["det"], 8),
               trace_class=("stable: trace in (-2, 2)" if res["trace"].upper() < 2 and res["trace"].lower() > -2 else
                            "hyperbolic: trace above 2" if res["trace"].lower() > 2 else "undecided"),
               python_flint=__import__("flint").__version__, flint_lib=".".join(str(int(__import__("flint").__FLINT_RELEASE__) // d % 100) for d in (10000, 100, 1)))
    if "csv" in KW:
        row = csv_row(*KW["csv"].split(":"))
        cx, cy, ct = float(row["x"]), float(row["y"]), float(row["trace"])
        inside = lambda iv, c, h: float(iv[0]) >= c - h and float(iv[1]) <= c + h
        rec["csv"] = dict(row=KW["csv"], x_in_rounding=inside(rec["root_x"], cx, 5e-11), y_in_rounding=inside(rec["root_y"], cy, 5e-11),
                          trace_in=float(rec["trace"][0]) <= ct <= float(rec["trace"][1]))
    if "exact" in KW:
        ex = json.load(open(KW["exact"]))
        d = [abs(z[0] - arb(ex["x"])), abs(z[1] - arb(ex["y"]))]
        rec["exact"] = dict(x=ex["x"], y=ex["y"], dist_from_centre=[float(v.mid()) for v in d],
                            contained=root[0].contains(arb(ex["x"])) and root[1].contains(arb(ex["y"])))
    print(json.dumps(rec, indent=1))
    if "json" in KW:
        json.dump(rec, open(KW["json"], "w"), indent=1)
    ok = res["closes"] and all(rec.get("csv", {"x": True}).values()) and rec.get("exact", {"contained": True})["contained"]
    finish(ok, "one ring in the box")


def cmd_plant():
    """a static field a = 1 + k x^2 + m x^4 on the 161 x 192 grid, with k chosen so that x = 1/2 is a photon sphere:
    the rays have the fixed point x = 1/2, y = -x a / sqrt(1 - x^2) for all t.  m = -6 gives a hyperbolic ring, m = 3 an elliptic one"""
    from fractions import Fraction
    import json
    out_path, m = ARGS[1], int(KW.get("m", -6))
    s = Fraction(1, 4)
    k = (3 * m * s ** 2 - 4 * m * s ** 3 - 1) / (s * (2 * s - 1))
    n, nt = 160, 192
    u = np.cos(np.pi * np.arange(n + 1) / n)
    x2 = (1 - u) / 2
    F = np.zeros((3, n + 1, nt))
    F[2] = (1 + float(k) * x2 + m * x2 ** 2)[:, None]
    np.savez(out_path, F=F, om=2.9434639066820747, n=np.float64(1))
    a = 1 + k * s + m * s * s
    ctx.prec = 200
    y = -arb(1) / 2 * arb(a.numerator) / arb(a.denominator) / (arb(3) / 4).sqrt()
    json.dump(dict(m=m, k=str(k), x="0.5", y=y.str(40, radius=False)), open(out_path + ".exact.json", "w"))
    print("wrote", out_path, "k =", k, "y =", y.str(20, radius=False))


def cmd_dropcheck():
    """P(z0) with the remainder dropped at a low order against the enclosure at a high order: the first must miss the second"""
    path, z0 = ARGS[1], [arb(v) for v in KW["z"].split(",")]
    fld = ExactField(path)
    lo, hi = int(KW.get("lo", 16)), int(KW.get("hi", 36))
    t = time.time()
    full = point_echo(Rays(fld, order=hi, nsteps=int(KW.get("nsteps", 64))), z0)
    kept = point_echo(Rays(fld, order=lo, nsteps=int(KW.get("nsteps", 64))), z0)
    dropped = point_echo(Rays(fld, order=lo, nsteps=int(KW.get("nsteps", 64)), mutate="drop"), z0)
    for name, v in (("order %d" % hi, full), ("order %d with remainder" % lo, kept), ("order %d, remainder dropped" % lo, dropped)):
        print("%-34s x %s  y %s" % (name, v[0].str(18, radius=True), v[1].str(18, radius=True)))
    ok_kept = all(a.overlaps(b) for a, b in zip(full, kept))
    ok_drop = all(a.overlaps(b) for a, b in zip(full, dropped))
    print("with remainder overlaps the high order: %s; dropped overlaps it: %s; %.0f s" % (ok_kept, ok_drop, time.time() - t))
    finish(ok_kept and ok_drop, "both overlap the high order")


if __name__ == "__main__":
    {"ring": cmd_ring, "plant": cmd_plant, "dropcheck": cmd_dropcheck, "family": cmd_family, "exclude": cmd_exclude, "derivs": cmd_derivs, "twist": cmd_twist}[ARGS[0]]()
