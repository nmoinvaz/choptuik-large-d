#!/usr/bin/env python3
"""Enclosures for the cone route (proof/EXISTENCE_CONE.md, stage 3): the cone functions and N_k(x) of an exact
polynomial x = (q, W) at one time slice, in ball arithmetic (python-flint arb).

A function on the ellipse E_eta_a (foci sa, sb) is a ball polynomial in the Chebyshev basis of degree <= n plus a
remainder r >= 0 that bounds the sup norm of the unknown part on the closed ellipse. Products are formed with Laurent
polynomials in arb_poly; the part above degree n moves into the remainder with the weights cosh(m eta_a).
Operators A_p act exactly on polynomials (matrices from exact rationals) and by 1/(p+1) on the remainder (B1).
The cone functions are solved for as midpoint candidates and enclosed by the defect lemmas of proof/EXISTENCE_CONE.md
(B4(a)-(c), B6). Trusted code: python-flint 0.9.0 (arb, fmpq_mat). The sup-norm bounds are *certified* only for what
this file computes with balls; the lemmas are proved in the note.

Modes (from solver/proof):
  slice   [--D=4 --n=30 --prec=256 --npz=PATH --window=0]   N_k of the stored window-0 data, against float64 cone_core
  --mutate=coef   one coefficient of the equations changed by 1e-6 (the comparison against float64 must fire)
  --mutate=tail   the remainder of every product dropped (the tail check must fire)
  --mutate=nodefect   every Lemma 18 defect bound set to 0 (the check against the higher degree must fire)
Exit 0 on PASS, 1 with a FAIL line otherwise.
"""
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_mat, fmpq_poly
import flint

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "rt"))

MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]


def arg(name, default):
    for a in sys.argv[1:]:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return default


def fail(label, msg):
    print(f"FAIL {label}: {msg}")
    sys.exit(1)


def up(x):
    """Upper bound of |x| as an exact arb."""
    return abs(x).upper()


class Space:
    """Chebyshev space of degree n on [sa, sb] (fmpq), ellipse parameter eta_a (fmpq), D (fmpq)."""

    def __init__(self, D, n, sa, sb, eta_a=fmpq(11, 50)):
        self.D, self.n = fmpq(D), n
        self.k = self.D - 2
        self.sa, self.sb = fmpq(sa), fmpq(sb)
        self.sc, self.h = (self.sa + self.sb) / 2, (self.sb - self.sa) / 2
        self.eta = eta_a
        n1 = n + 1
        ea = arb(eta_a.p) / eta_a.q
        self.cosh = [(ea * m).cosh().upper() for m in range(2 * n + 4)]
        self.sbar = (arb(self.sc.p) / self.sc.q + (arb(self.h.p) / self.h.q) * ea.cosh()).upper()
        # B[j][m]: coefficient of s^j in T_m((s - sc)/h)
        x = fmpq_poly([-self.sc / self.h, 1 / self.h])
        T = [fmpq_poly([1]), x]
        for m in range(2, n1 + 1):
            T.append(2 * x * T[-1] - T[-2])
        B = fmpq_mat(n1, n1)
        for m in range(n1):
            for j in range(m + 1):
                B[j, m] = T[m][j]
        self.B = B
        self.P2C = B.inv()
        self._A = {}
        self._m = None
        self.Tm = T

    def A(self, p):
        """arb_mat of A_p in the Chebyshev basis, p an fmpq."""
        key = (p.p, p.q)
        if key not in self._A:
            n1 = self.n + 1
            Dg = fmpq_mat(n1, n1)
            for j in range(n1):
                Dg[j, j] = 1 / (j + p + 1)
            self._A[key] = arb_mat(self.P2C * Dg * self.B)
        return self._A[key]

    def divs_mat(self):
        """Chebyshev coefficients of p(s)/s for polynomials with p(0) = 0 (degree drops by one)."""
        if not hasattr(self, "_dv"):
            n1 = self.n + 1
            Sh = fmpq_mat(n1, n1)
            for j in range(1, n1):
                Sh[j - 1, j] = 1
            self._dv = arb_mat(self.P2C * Sh * self.B)
        return self._dv

    def at0(self, c):
        """The polynomial's value at s = 0."""
        x0 = -self.sc / self.h
        x0 = arb(x0.p) / x0.q
        t0, t1 = arb(1), x0
        v = c[0] * t0 + (c[1] * t1 if len(c) > 1 else 0)
        for m in range(2, len(c)):
            t0, t1 = t1, 2 * x0 * t1 - t0
            v += c[m] * t1
        return v

    def min_abs_s(self, N=1 << 12):
        """Lower bound of |s| on the boundary of E_eta_a."""
        if self._m is None:
            ea = arb(self.eta.p) / self.eta.q
            sc, h = arb(self.sc.p) / self.sc.q, arb(self.h.p) / self.h.q
            pi = arb.pi()
            ch, sh = ea.cosh(), ea.sinh()
            lo = None
            for i in range(N):
                th = arb((pi * (arb(2 * i + 1) / (2 * N))).mid(), (pi / (2 * N)).upper())
                re = sc + h * ch * th.cos()
                im = h * sh * th.sin()
                v = (re * re + im * im).lower()
                lo = v if lo is None or v < lo else lo
            self._m = lo.sqrt().lower() if lo > 0 else arb(0)
        return self._m


class F:
    """Ball polynomial (list of arb, length n + 1) + remainder bound r (exact arb >= 0), on one Space."""

    __slots__ = ("S", "c", "r", "_n", "_pn")

    def __init__(self, S, c, r=None):
        self.S = S
        n1 = S.n + 1
        c = list(c) + [arb(0)] * (n1 - len(c))
        self.c = c
        self.r = arb(0) if r is None else r
        self._n = self._pn = None

    @staticmethod
    def const(S, v):
        return F(S, [arb(v)])

    def norm(self):
        return (self.pnorm() + self.r).upper()

    def pnorm(self):
        if self._pn is None:
            S = self.S
            t = arb(0)
            for m, cm in enumerate(self.c):
                t += up(cm) * S.cosh[m]
            self._pn = t.upper()
        return self._pn

    def __add__(self, o):
        if not isinstance(o, F):
            o = F.const(self.S, o)
        return F(self.S, [a + b for a, b in zip(self.c, o.c)], (self.r + o.r).upper())

    __radd__ = __add__

    def __neg__(self):
        return F(self.S, [-a for a in self.c], self.r)

    def __sub__(self, o):
        return self + (-o if isinstance(o, F) else -arb(o))

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, a):
        a = arb(a) if not isinstance(a, arb) else a
        return F(self.S, [a * x for x in self.c], (up(a) * self.r).upper())

    def lin(self, M, nrm):
        """M @ c with the remainder times nrm (an upper bound of the operator's norm on the sup norm)."""
        n1 = self.S.n + 1
        v = M * arb_mat(n1, 1, self.c)
        return F(self.S, v.entries(), (nrm * self.r).upper())

    def op(self, p):
        """A_p, p fmpq."""
        pa = arb(p.p) / p.q
        return self.lin(self.S.A(p), (1 / (pa + 1)).upper())

    def times_s(self):
        S = self.S
        n = S.n
        sc, h = arb(S.sc.p) / S.sc.q, arb(S.h.p) / S.h.q
        c = self.c + [arb(0), arb(0)]
        d = []
        for m in range(n + 2):
            if m == 0:
                d.append(sc * c[0] + h * c[1] / 2)
            elif m == 1:
                d.append(sc * c[1] + h * c[0] + h * c[2] / 2)
            else:
                d.append(sc * c[m] + h * (c[m - 1] + c[m + 1]) / 2)
        tail = (up(d[n + 1]) * S.cosh[n + 1]).upper()
        if MUT == "tail":
            tail = arb(0)
        return F(S, d[: n + 1], (S.sbar * self.r + tail).upper())

    def __mul__(self, o):
        S = self.S
        if not isinstance(o, F):
            return self.scale(o)
        n = S.n

        def laurent(c):
            L = [arb(0)] * (2 * n + 1)
            L[n] = c[0]
            for m in range(1, n + 1):
                L[n + m] = c[m] / 2
                L[n - m] = c[m] / 2
            return arb_poly(L)

        P = laurent(self.c) * laurent(o.c)
        co = [P[j] for j in range(4 * n + 1)]
        d = [co[2 * n]] + [2 * co[2 * n + m] for m in range(1, n + 1)]
        tail = arb(0)
        for m in range(n + 1, 2 * n + 1):
            tail += up(2 * co[2 * n + m]) * S.cosh[m]
        a, b = self.norm(), o.norm()
        pa, pb = self.pnorm(), o.pnorm()
        r = (pa * o.r + self.r * pb + self.r * o.r + tail).upper()
        if MUT == "tail":
            r = (pa * o.r + self.r * pb + self.r * o.r).upper()
        return F(S, d, r)

    __rmul__ = __mul__

    def divs(self):
        """f/s for f whose true value at 0 is 0 (B6, maximum modulus on the boundary)."""
        S = self.S
        v0 = self.S.at0(self.c)
        c = list(self.c)
        c[0] = c[0] - v0
        n1 = S.n + 1
        out = S.divs_mat() * arb_mat(n1, 1, c)
        g = (self.r + up(v0)).upper()
        m = S.min_abs_s()
        return F(S, out.entries(), (g / m).upper())

    def mids(self):
        return [arb(x.mid()) for x in self.c]


def mulmat(S, f):
    """Matrix of g -> truncated Chebyshev product f g (f a list of arb)."""
    n1 = S.n + 1
    M = arb_mat(n1, n1)
    for j in range(n1):
        for i in range(n1):
            fi = f[i]
            if fi == 0:
                continue
            if i == 0:
                M[j, j] += fi
            else:
                if i + j <= S.n:
                    M[i + j, j] += fi / 2
                M[abs(i - j), j] += fi / 2
    return M


def mids_vec(S, v):
    return [arb(x.mid()) for x in v]


def solve_mid(M, rhs):
    n1 = M.nrows()
    x = M.solve(arb_mat(n1, 1, rhs))
    return [arb(e.mid()) for e in x.entries()]


def FP(S, c):
    return F(S, [arb(x.mid()) for x in c])


class Slice:
    """Cone functions and N_k of exact data q, W (lists of arb at midpoints)."""

    def __init__(self, S, q, W, chat0=None):
        self.S = S
        n1 = S.n + 1
        k = S.k
        kq = lambda z: arb(z.p) / z.q
        self.kq = kq
        pk = kq(k)
        sc = arb(S.sc.p) / S.sc.q
        h = arb(S.h.p) / S.h.q
        self.q = F(S, q)
        self.W = F(S, W)
        coef = (1 + (arb("1e-6") if MUT == "coef" else 0))
        # Psi = A_1 q (exact)
        Psi = self.q.op(fmpq(1))
        self.Psi = Psi
        s_poly = [sc, h] + [arb(0)] * (n1 - 2)
        Ms = mulmat(S, s_poly)
        A1 = S.A(fmpq(1))
        # candidate chat: Newton on chat = A1[W(1+s chat) - (2/k) s Psi^2 - s chat^2]
        Psi2 = Psi * Psi
        sPsi2 = Psi2.times_s()
        MW = mulmat(S, self.W.c)
        t0 = time.time()
        ch = [arb(0)] * n1 if chat0 is None else list(chat0)
        for it in range(40):
            chF = FP(S, ch)
            sch = chF.times_s()
            rhs = (self.W * (sch + 1) - sPsi2.scale(2 / pk) - sch * chF).lin(A1, arb(1) / 2)
            res = [rhs.c[i] - ch[i] for i in range(n1)]
            Mk = mulmat(S, [self.W.c[i] - 2 * ch[i] for i in range(n1)])
            J = arb_mat(n1, n1)
            for i in range(n1):
                J[i, i] = arb(1)
            J = J - A1 * Ms * Mk
            d = solve_mid(J, res)
            if os.environ.get("CONE_DEBUG"):
                print("  riccati it", it, "res", max(abs(float(x)) for x in res), "step", max(abs(float(x)) for x in d))
            ch = [ch[i] + d[i] for i in range(n1)]
            if max(abs(float(x)) for x in d) < 1e-60 and it > 2:
                break
        self.t_riccati = time.time() - t0
        chF = FP(S, ch)
        sch = chF.times_s()
        dRic = (self.W * (sch + 1) - sPsi2.scale(2 / pk) - sch * chF).lin(A1, arb(1) / 2) - chF
        kapt = self.W - chF.scale(2)
        Gk = (2 * kapt.op(fmpq(0)).times_s().norm()).exp().upper()
        AA = (dRic.norm() * (1 + S.sbar * kapt.norm() * Gk / 3)).upper()
        BB = (S.sbar * Gk / 3).upper()
        self.cond_riccati = (4 * AA * BB).upper()
        if os.environ.get("CONE_DEBUG"):
            print("  riccati: |d| %.3e (poly %.3e) |kap| %.3f G %.3e A %.3e B %.3e" % (float(dRic.norm()), float(dRic.pnorm()), float(kapt.norm()), float(Gk), float(AA), float(BB)))
        if not self.cond_riccati < 1:
            fail("riccati_cond", f"4AB = {self.cond_riccati}")
        e_c = (2 * AA).upper() if MUT != "nodefect" else arb(0)
        self.chat = F(S, ch, e_c)
        self.e_chat = e_c
        c = self.chat.times_s()
        self.c = c
        kap = self.W - self.chat.scale(2)
        self.kap = kap
        # chi = 1 + s A0[kap chi]
        A0 = S.A(fmpq(0))
        L = arb_mat(n1, n1)
        for i in range(n1):
            L[i, i] = arb(1)
        Mkt = mulmat(S, kapt.c)
        sA0 = None
        # s A0 as a matrix: times_s on columns
        sA0m = arb_mat(n1, n1)
        for j in range(n1):
            col = F(S, [arb(1) if i == j else arb(0) for i in range(n1)]).op(fmpq(0)).times_s()
            for i in range(n1):
                sA0m[i, j] = col.c[i]
        self.sA0m = sA0m
        L2 = L - sA0m * Mkt
        one = [arb(1)] + [arb(0)] * (n1 - 1)
        chi = solve_mid(L2, one)
        chiF = FP(S, chi)

        def sA0_of(f):
            return f.op(fmpq(0)).times_s()

        d_chi = sA0_of(kap * chiF) + 1 - chiF
        Gk2 = (2 * kap.op(fmpq(0)).times_s().norm()).exp().upper()
        e_chi = (d_chi.norm() * (1 + S.sbar * kap.norm() * Gk2)).upper()
        if MUT == "nodefect":
            e_chi = arb(0)
        self.chi = F(S, chi, e_chi)
        self.e_chi = e_chi
        Ga = (2 * self.chat.op(fmpq(0)).times_s().norm()).exp().upper()
        cnorm = self.c.norm()

        def volterra(j, ell, g, cF):
            """y = A_j[g - ell c y]: candidate by a solve at the midpoints and the defect bound of B4(c)."""
            Aj = S.A(j)
            Mc = mulmat(S, [x.mid() for x in c.c])
            Lm = arb_mat(n1, n1)
            for i in range(n1):
                Lm[i, i] = arb(1)
            lq = arb(ell.p) / ell.q
            Lm = Lm + Aj * Mc * lq
            rhs = (Aj * arb_mat(n1, 1, [x.mid() for x in g.c])).entries()
            y = solve_mid(Lm, rhs)
            yF = FP(S, y)
            d = (g - c * yF.scale(lq)).op(j) - yF
            pj = arb(j.p) / j.q
            bound = (d.norm() * (1 + lq * cnorm * (Ga ** lq) / (pj + 1))).upper()
            if MUT == "nodefect":
                bound = arb(0)
            return F(S, y, bound), bound

        kk = fmpq(k)
        km2, kh, kk1 = k - 2, k / 2 - 1, k - 1
        self.beta, self.e_beta = volterra(km2, kk, self.chi.scale(pk - 1), c)
        bP = self.beta * Psi
        self.Z, self.e_Z = volterra(kh, k / 2, bP.scale(pk / 2), c)
        # 1/chi: candidate by a Newton step on coefficients, then the defect
        Mchi = mulmat(S, [x.mid() for x in self.chi.c])
        w = solve_mid(Mchi, one)
        wF = FP(S, w)
        dw = (self.chi * wF - 1).norm()
        if not dw < 1:
            fail("inv_chi", f"defect {dw}")
        e_w = (wF.pnorm() * dw / (1 - dw)).upper() if MUT != "nodefect" else arb(0)
        ichi = F(S, w, e_w)
        self.ichi = ichi
        src = (Psi2 * self.beta * ichi).scale(2 / pk)
        self.Mh, self.e_M = volterra(kk, kk1, src, c)
        # derivative-free N
        chihat = (kap * self.chi).op(fmpq(0))
        betahat = (chihat.scale(pk - 1) - (self.chat * self.beta).scale(pk)).op(kk1)
        betap = (chihat - betahat).scale(pk - 1) - (self.chat * self.beta).scale(pk)
        cp = self.W * (self.c + 1) - (sPsi2.scale(2 / pk)) - self.chat * (self.c + 1)
        G = self.beta * Psi - (self.c + 1) * self.Z
        qm2P = self.q - Psi.scale(2)
        self.G = G
        Zp = G.scale(pk / 2).divs()
        Psip = qm2P.divs()
        coefN = arb(1) + (arb("1e-6") if MUT == "coef" else 0)
        Nq = (betap * Psi + betahat * qm2P - cp * self.Z - (self.chat * G).scale(pk / 2)).scale(pk / 2 * coefN) \
            + (Psip - Zp).scale(pk / 2 - 1)
        NW = -(self.Z * Psi).scale(2) + (self.chi * self.Mh).scale(pk * (pk - 1))
        self.Nq, self.NW = Nq, NW

    def report(self):
        return dict(e_chat=self.e_chat, e_chi=self.e_chi, e_beta=self.e_beta, e_Z=self.e_Z, e_M=self.e_M,
                    r_Nq=self.Nq.r, r_NW=self.NW.r, cond=self.cond_riccati)


def to_nodal(S, f, s_nodes):
    """Midpoint values of the polynomial part at float nodes."""
    xs = (np.asarray(s_nodes) - float(S.sc)) / float(S.h)
    c = np.array([float(x.mid()) for x in f.c])
    return np.polynomial.chebyshev.chebval(xs, c)


def from_nodal(S, vals, s_nodes):
    xs = (np.asarray(s_nodes) - float(S.sc)) / float(S.h)
    c = np.polynomial.chebyshev.chebfit(xs, vals, len(vals) - 1)
    return [arb(float(x)) for x in c]


def frac(x):
    from fractions import Fraction
    f = Fraction(str(x)) if not isinstance(x, float) else Fraction(x).limit_denominator(10000)
    return fmpq(f.numerator, f.denominator)


def data_from_file(npz, D, win, cut):
    """Chebyshev coefficients (arb) of window win's stored q, W, cut above degree `cut`."""
    import cone_core as cc
    z = np.load(npz)
    if float(frac(D)) != float(z["D"]):
        fail("state_of_another_D", f"{os.path.basename(npz)} has D {float(z['D'])} but --D {D}")
    fn = int(z["n"])
    sa, sb = frac(float(z["sa"])), frac(float(z["sb"]))
    X = z["X"][win]
    cone = cc.Cone(float(frac(D)), fn, float(sa), float(sb))
    S0 = Space(frac(D), fn, sa, sb)
    qd, Wd = from_nodal(S0, X[: fn + 1], cone.s), from_nodal(S0, X[fn + 1:], cone.s)
    qd = [x if m <= cut else arb(0) for m, x in enumerate(qd)]
    Wd = [x if m <= cut else arb(0) for m, x in enumerate(Wd)]
    return sa, sb, qd[: cut + 1], Wd[: cut + 1]


def run_slice(D, n, sa, sb, q, W):
    """Slice enclosure at degree n and the float64 reference comparison; returns (Slice, dq, dW, refmax)."""
    import cone_core as cc
    S = Space(frac(D), n, sa, sb)
    cone = cc.Cone(float(frac(D)), n, float(sa), float(sb))
    xs = (cone.s - float(S.sc)) / float(S.h)
    qn = np.polynomial.chebyshev.chebval(xs, [float(x) for x in q])
    Wn = np.polynomial.chebyshev.chebval(xs, [float(x) for x in W])
    ch0 = from_nodal(S, cone.cone_funcs(qn, Wn)["chat"].v, cone.s)
    t0 = time.time()
    sl = Slice(S, list(q) + [arb(0)] * (n + 1 - len(q)), list(W) + [arb(0)] * (n + 1 - len(W)), ch0)
    sl.time = time.time() - t0
    Nq_ref, NW_ref = cone.N(qn, Wn)
    dq = np.abs(to_nodal(S, sl.Nq, cone.s) - Nq_ref.v).max()
    dW = np.abs(to_nodal(S, sl.NW, cone.s) - NW_ref.v).max()
    return sl, dq, dW, max(np.abs(Nq_ref.v).max(), np.abs(NW_ref.v).max())


def coef_diff(S, f, g):
    """l1_eta_a norm of the coefficient difference of two polynomial parts (zero padded)."""
    m = max(len(f.c), len(g.c))
    a = f.c + [arb(0)] * (m - len(f.c))
    b = g.c + [arb(0)] * (m - len(g.c))
    t = arb(0)
    for i in range(m):
        t += up(a[i] - b[i]) * ((arb(S.eta.p) / S.eta.q) * i).cosh()
    return t.upper()


def main():
    D = arg("D", "4")
    n = int(arg("n", "80"))
    n2 = int(arg("n2", str(n + 40)))
    ctx.prec = int(arg("prec", "256"))
    npz = arg("npz", "")
    win = int(arg("window", "0"))
    cut = int(arg("cut", "12"))
    print(f"python-flint {flint.__version__}, FLINT {getattr(flint, '__FLINT_VERSION__', '?')}, prec {ctx.prec}")
    sa, sb, q, W = data_from_file(npz, D, win, cut)
    sl, dq, dW, refmax = run_slice(D, n, sa, sb, q, W)
    rep = sl.report()
    print(f"D {D} n {n} cut {cut} time {sl.time:.1f} s (riccati {sl.t_riccati:.1f} s)")
    for kx, v in rep.items():
        print(f"  {kx:6s} {float(v):.3e}")
    print(f"  polynomial part against float64 N on the nodes: q {dq:.3e}, W {dW:.3e}, relative to max|N| {refmax:.3e}")
    if dq > 1e-9 * refmax or dW > 1e-9 * refmax:
        fail("float64_comparison", f"polynomial part differs from cone_core.N by {max(dq, dW):.3e} (> 1e-9 max|N|)")
    sl2, *_ = run_slice(D, n2, sa, sb, q, W)
    for nm, a, b in (("chat", sl.chat, sl2.chat), ("chi", sl.chi, sl2.chi), ("beta", sl.beta, sl2.beta),
                     ("Z", sl.Z, sl2.Z), ("Mh", sl.Mh, sl2.Mh), ("Nq", sl.Nq, sl2.Nq), ("NW", sl.NW, sl2.NW)):
        dd = coef_diff(sl.S, a, b)
        lim = (a.r + b.r).upper()
        print(f"  {nm}: n {n} vs n {n2}: l1 distance of coefficients {float(dd):.3e}, remainders {float(a.r):.3e} + {float(b.r):.3e}")
        if not dd <= lim:
            fail("enclosure_vs_higher_degree", f"{nm}: the degree {n2} result lies outside the degree {n} enclosure ({float(dd):.3e} > {float(lim):.3e})")
    for nm, v in rep.items():
        if nm.startswith("r_") and not float(v) < 1:
            fail("tail", f"{nm} = {float(v):.3e} not below 1")
    print("PASS slice")


if __name__ == "__main__":
    main()
