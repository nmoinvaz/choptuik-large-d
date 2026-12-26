"""One of our own solutions (form A, an npz of hp: zh, zl, meta) as a state of the RT shooting solver (rt_shoot.py's file).

    python3 solver/rt/rt_shoot_map.py STATE.npz OUT.rts [--M=48] [--nodes=0.1,...,0.8] [--bits=64] [--kt=0]
                                      [--cut=N] [--dd=1] [--mutate=lam|n|w]      [--over=8] (exit 1 when a check fails)

gg_to_rt.py states the map. RT's null coordinates are u^s = -e^{-lam tau} w^s(tau, x), s = +-1, with the two light-ray
equations

    (x - c) w^-_x = lam w^- - w^-_tau, regular at the horizon x = 1;   (x + c) w^+_x = lam w^+ - w^+_tau, w^+ = w^- at x = 0.

gg_to_rt.py solves them by least squares on a Chebyshev grid. Here they are evolved in x as our own fields are: the state's
fields from its nodes by Taylor steps in x, the centre and horizon series from its end data, w^- from its own series at
x = 1 inward to 0, and w^+ from there outward to 1. Every step's series is kept, so the fields, w^+- and their derivatives
are known at any (tau, x) without a grid in x. Each RT point (t, xi) is then found by Newton's method on
t = 2 omega tau - ln((w^+ + w^-) / 2) / mu, xi = (w^+ - w^-) / (w^+ + w^-), omega = 2 pi / Delta.

--over: each line of xi is sampled on this many times the grid's points of t (default 8). 1 folds the theta truncation
of w^+- onto the harmonics kept, mostly in omega_3^+ (rt_map_constraint.py shows it). Before the state is made the line
xi = 0.5 is taken at --over and at twice it, and nothing is written when harmonics 0..10 move by more than 1e-8
(--over=1 is refused).
--cut: harmonics of t above N are set to zero; by default N is where their amplitude, the largest over the fields,
meets the floor our state's truncation leaves (three times the median of the upper half), and 0 cuts nothing. The end
series need it: a harmonic m has terms (m h / mu)^k / k! over an end interval h, up to e^34 at m = 48, h = 0.1, mu = 0.14.
The fields are found on the state's own number of points or M, whichever is larger, cut, and then put on the M points.
By default M is the smallest size of rtshoot (32, 48, 64, 96, 128) with three points for each harmonic kept.

--bits: 53 is numpy's float64, 64 the long double of x86 (the default there), more is MPFR (gmpy2, slow); past 53 the output
has two parts a value. --dd=1 is 106 bits in double-double (multidouble, requirements-dd.txt; one thread, about a
minute to tens of minutes), with the same steps as --bits=106; rt_map_dd_check.py compares its steps with MPFR's.
omega_3 needs second derivatives of w^+-, so rounding enters times about (M omega / c)^2: 1e-9 in float64 at D = 4,
M = 192. The state's D is meta["D_str"], or the double meta["D"].
The checks: the state's own matching at its nodes, w^+- against their equations at random x on the state's angles (the
same between the angles shows the state's truncation in M), and Delta from RT's formula
4 pi mu + 2 pi <omega_3^+ - omega_3^->(xi = 0) against the state's. The bars: 1e-11 for the equations on the grid and
the inversion, 1e-5 for Delta, whose difference is the state's truncation. The controls: lam scaled by 1 + 1e-6 (lam), n
in place of n - 1 in c's equation (n), and one step of w^- without its derivative in tau (w).
"""
import json
import os
import sys
import time
from fractions import Fraction
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


class Arith:
    """float64, 80-bit long double or MPFR arrays through one interface."""

    def __init__(self, bits, dd=False):
        self.bits, self.dd = bits, dd
        if dd:
            import rt_ddfun as f
            from rt_dd import DD
            assert bits == 106
            DD.FAST = True
            self.num = lambda v: v if isinstance(v, DD) else DD(float(v))

            def arr(v):
                if isinstance(v, DD):
                    return v.copy()
                if isinstance(v, list) and any(isinstance(a, DD) for a in v):
                    return np.stack(v)
                return DD(np.asarray(v, dtype=float))
            self.arr = arr
            self.pi = f.PI
            self.exp, self.log, self.sqrt, self.sin, self.cos, self.tan = f.exp, f.log, f.sqrt, f.sin, f.cos, f.tan
            self.eps = 2.0 ** -bits
            return
        if bits == 64:
            assert LONG, "long double has no more bits than float64 here"
            self.num = np.longdouble
            self.arr = lambda v: np.array(v, dtype=np.longdouble)
            self.pi = 4 * np.arctan(np.longdouble(1))
            self.exp, self.log, self.sqrt, self.sin, self.cos, self.tan = np.exp, np.log, np.sqrt, np.sin, np.cos, np.tan
            self.eps = 2.0 ** -64
            return
        if bits == 53:
            self.num = lambda v: np.float64(float(v))
            self.arr = lambda v: np.array(v, dtype=float)
            self.pi = np.pi
            self.exp, self.log, self.sqrt, self.sin, self.cos, self.tan = np.exp, np.log, np.sqrt, np.sin, np.cos, np.tan
            self.eps = 2.0 ** -53
        else:
            import gmpy2
            gmpy2.get_context().precision = bits
            f = lambda g: np.frompyfunc(g, 1, 1)
            self.num = gmpy2.mpfr
            self.arr = lambda v: f(gmpy2.mpfr)(np.asarray(v, dtype=object))
            self.pi = gmpy2.const_pi()
            self.exp, self.log, self.sqrt, self.sin, self.cos, self.tan = map(
                f, (gmpy2.exp, gmpy2.log, gmpy2.sqrt, gmpy2.sin, gmpy2.cos, gmpy2.tan))
            self.eps = 2.0 ** -bits

    def zeros(self, shape):
        if self.dd:
            return type(self.pi).zeros(shape)
        z = np.zeros(shape)
        return z if self.bits == 53 else self.arr(z)


LONG = np.finfo(np.longdouble).nmant == 63
f64 = lambda a: np.asarray(a, dtype=float)
amax = lambda a: float(np.abs(f64(a)).max())


def conv(a, b, k, j0=0, j1=None):
    """sum_{j = j0..j1} a_j b_{k - j}, j1 = k by default"""
    j1 = k if j1 is None else j1
    if j1 < j0:
        return 0.0 * a[0]
    return (a[j0:j1 + 1] * b[k - j1:k - j0 + 1][::-1]).sum(axis=0)


class Series:
    """Fields as sum_k f_k h^k, h = (x - x0) / s, on [lo, hi]."""

    def __init__(self, x0, s, lo, hi, f):
        self.x0, self.s, self.lo, self.hi, self.f = x0, s, float(lo), float(hi), f
        self.pieces = []


class Map:
    def __init__(self, path, bits=53, kt=0, mutate=None, log=print, dd=False):
        d = np.load(path, allow_pickle=True)
        meta = json.loads(str(d["meta"]))
        A = self.A = Arith(bits, dd)
        self.mut, self.log = mutate, log
        M = self.M = meta["M"]
        nodes = self.nodes = [float(v) for v in meta["nodes"]]
        Dx = Fraction(meta["D_str"]) if "D_str" in meta else Fraction(float(meta["D"]))
        self.D = float(Dx)
        self.Dlo = float(Dx - Fraction(self.D))
        self.kt = kt or (24 if bits == 53 else max(24, int(24 * bits / 53)))
        self.short = 2 * self.kt
        z = sum((A.arr(d[p]) for p in ("zl", "z2", "z3") if p in d.files), A.arr(d["zh"]))
        K = len(nodes)
        assert len(z) == 4 * M * (K + 1) + 1, "not a form A state on lines of constant x"
        self.n = A.num(self.D) - 2 + A.num(self.Dlo)
        self.n1 = self.n - (1 if mutate != "n" else 0)
        self.Delta = z[-1]
        self.om = 2 * A.pi / self.Delta
        th = self.th = A.pi * A.arr(np.arange(M)) / M
        diff = th[:, None] - th[None, :] + A.arr(np.eye(M))
        sg = np.where((np.add.outer(np.arange(M), np.arange(M)) % 2) == 0, 1, -1)
        off = 1 - np.eye(M, dtype=int)
        self.De, self.Do = (sg * off) / A.tan(diff), (sg * off) / A.sin(diff)
        node = [z[2 * M + 4 * M * i:2 * M + 4 * M * (i + 1)].reshape(4, M) for i in range(K)]
        cen = self.centre(z[:M], z[M:2 * M], nodes[0], meta["kc"])
        hor = self.horizon(z[-1 - 2 * M:-1 - M], z[-1 - M:-1], nodes[-1], meta["ks"])
        self.trim(cen), self.trim(hor)
        self.ends = cen.hi, hor.lo
        self.fields, gaps = [cen], []
        first, last = self.walk(self.at_grid(cen, cen.hi), cen.hi, nodes[0]), self.walk(self.at_grid(hor, hor.lo), hor.lo, nodes[-1])
        self.fields += first[0]
        gaps += [amax(first[1] - node[0]), amax(last[1] - node[-1])]
        for i in range(K - 1):
            els, y = self.walk(node[i], nodes[i], nodes[i + 1])
            self.fields += els
            gaps.append(amax(y - node[i + 1]))
        self.fields += last[0][::-1] + [hor]
        self.gap = max(gaps)
        if not self.gap < 1e-3:
            raise SystemExit(f"FAIL: the fields miss the state's own nodes by {self.gap:.1e}")
        self.rays(hor)

    # ------------------------------------------------------------ our fields p, m, a, c
    def trim(self, e):
        """Shorten an end series to where its largest term is below 1e3 times its value and its last two are below rounding.

        A harmonic m has the terms (m h / c)^k / k!, whose sum has size 1: far from the end they cancel to e^(m h / c)."""
        t = np.array([[amax(g[k]) for k in range(g.shape[0])] for g in e.f])
        k, f = np.arange(t.shape[1]), 1.0
        while True:
            v = t * f ** k
            size = np.maximum(v[:, 0], v[:, 1])
            if (v.max(axis=1) <= 1e3 * size).all() and (v[:, -2:].max(axis=1) <= self.A.eps * size).all():
                break
            f *= 0.9
            assert f > 1e-3, "no part of an end series holds"
        x = float(e.x0) + f * float(e.s)
        if f < 1:
            e.lo, e.hi = (e.lo, x) if e.s > 0 else (x, e.hi)

    def walk(self, y, x, xto):
        """Taylor steps from the fields y at x to xto, either way: the steps and the fields there."""
        out = []
        while x != xto:
            e = self.step(y, x, xto)
            out.append(e)
            x = e.hi if xto > x else e.lo
            y = self.at_grid(e, x)
        return out, y

    def centre(self, p1, c0, x1, kc):
        """Orders 0..kc in h = x / x1 about x = 0; p = p1 x + .., m = -p1 x + .., a = 1 + .., c = c0 + .."""
        A, M, n, n1 = self.A, self.M, self.n, self.n1
        s = A.num(x1)
        p, m, al, c, q2, al2, al3, g = (A.zeros((kc + 1, M)) for _ in range(8))
        p[1], m[1], c[0] = p1 * s, -p1 * s, c0
        a = A.zeros((kc + 1, M))
        a[0] = a[0] + 1
        r = n / 2
        kk = A.arr(np.arange(kc + 1))[:, None]
        for k in range(1, kc + 1):
            q2[k] = conv(p, p, k) + conv(m, m, k)
            al2[k] = conv(al, al, k)
            al3[k] = conv(al2, al, k)
            al[k] = (conv(a, q2, k) - n1 * (3 * al2[k] + al3[k])) / (2 * k + 2 * n1)
            a[k] = al[k]
            e = 2 * al[:k + 1] + al2[:k + 1]
            g[k] = n1 * (c[:k] * e[1:][::-1]).sum(axis=0)
            c[k] = g[k] / k
            if k == 1:
                continue
            cpm = r * conv(c, p + m, k, 1)
            kp = (-self.om * s * self.Do.dot(p[k - 1]) + conv(g, p, k) - conv(c, p, k, 1) + cpm
                  - s * (k - 1) * p[k - 1] + conv(c, kk * p, k, 1))
            km = (-self.om * s * self.Do.dot(m[k - 1]) - conv(g, m, k) + conv(c, m, k, 1) - cpm
                  - s * (k - 1) * m[k - 1] - conv(c, kk * m, k, 1))
            q = (k - 1) + r
            det = (r * r - q * q) * c0
            p[k], m[k] = (q * kp + r * km) / det, (-r * kp - q * km) / det
        return Series(A.num(0), s, 0.0, x1, np.stack([p, m, a, c]))

    def solver(self, D, om, kappa):
        """The solution f of om D f + kappa f = r: f64 factors, refined in the arithmetic of r."""
        import scipy.linalg as sl
        lu = sl.lu_factor(float(om) * f64(D) + np.diag(f64(kappa)))
        its = 1 if self.A.bits == 53 else int(np.ceil(self.A.bits / 30))

        def solve(r):
            if not np.isfinite(f64(r)).all():
                raise SystemExit("FAIL: a light-ray step's source is not finite")
            f = self.A.arr(sl.lu_solve(lu, f64(r)))
            for _ in range(its):
                f = f + self.A.arr(sl.lu_solve(lu, f64(r - om * D.dot(f) - kappa * f)))
            return f
        return solve

    def horizon(self, mh, ah, x1, ks):
        """Orders 0..ks in h = (1 - x) / (1 - x1) about x = 1, where c = 1 and p is regular-singular."""
        A, M, n, n1, om = self.A, self.M, self.n, self.n1, self.om
        s = A.num(x1) - 1
        p, m, a, c, a2, q2, g, w, v = (A.zeros((ks + 2, M)) for _ in range(9))
        m[0], a[0], c[0] = mh, ah, c[0] + 1
        r = n / 2
        kk = A.arr(np.arange(ks + 2))[:, None]
        for k in range(ks + 1):
            a2[k] = conv(a, a, k)
            g[k] = n1 * (conv(c, a2, k) - c[k])
            xx = (1 if k == 0 else 2 * s if k == 1 else s * s if k == 2 else 0)
            xc = c[k] + (s * c[k - 1] if k else 0)
            w[k], v[k] = xx - xc, xx + xc
            if k == 0:
                c[1] = s * g[0]
                a[1] = 0 * a[1]
                w1 = s - c[1]
            kappa = k * w1 / s - g[0] + 1 - r
            rhs = r * m[k] + conv(g, p, k, 1) - conv(c, p, k, 1) + r * conv(c, p + m, k, 1)
            if k:
                rhs = rhs - om * s * self.Do.dot(p[k - 1])
            if k >= 2:
                rhs = rhs - conv(w, kk * p, k + 1, 2, k) / s
            p[k] = self.solver(self.Do, om, kappa)(rhs)
            q2[k] = conv(p, p, k) + conv(m, m, k)
            hh = conv(a, q2, k) + n1 * (a[k] - conv(a, a2, k))
            a[k + 1] = (s * hh / 2 - s * k * a[k]) / (k + 1)
            c[k + 1] = (s * g[k] - s * k * c[k]) / (k + 1)
            rm = (-om * (self.Do.dot(m[k]) + (s * self.Do.dot(m[k - 1]) if k else 0)) - conv(g, m, k) + conv(c, m, k)
                  - r * conv(c, p + m, k))
            m[k + 1] = (s * rm - (conv(v, kk * m, k + 1, 1, k) if k else 0)) / (v[0] * (k + 1))
        return Series(A.num(1), s, x1, 1.0, np.stack([f[:ks + 1] for f in (p, m, a, c)]))

    def step(self, y, x0, xto):
        """One Taylor step of the fields from their values y at x0, at most to xto."""
        A, M, n, n1, K, om = self.A, self.M, self.n, self.n1, self.kt, self.om
        way = 1 if xto > x0 else -1
        s = A.num(0.1 * min(x0, 1 - x0) * way)
        x = A.num(x0)
        p, m, a, c, a2, q2, g, w, v = (A.zeros((K + 1, M)) for _ in range(9))
        p[0], m[0], a[0], c[0] = y
        r = n / 2
        kk = A.arr(np.arange(K + 1))[:, None]
        for k in range(K):
            a2[k] = conv(a, a, k)
            q2[k] = conv(p, p, k) + conv(m, m, k)
            g[k] = n1 * (conv(c, a2, k) - c[k])
            hh = conv(a, q2, k) + n1 * (a[k] - conv(a, a2, k))
            xx = (x * x if k == 0 else 2 * x * s if k == 1 else s * s if k == 2 else 0)
            xc = x * c[k] + (s * c[k - 1] if k else 0)
            w[k], v[k] = xx - xc, xx + xc
            cpm = r * conv(c, p + m, k)
            dp, dm = x * self.Do.dot(p[k]), x * self.Do.dot(m[k])
            if k:
                dp, dm = dp + s * self.Do.dot(p[k - 1]), dm + s * self.Do.dot(m[k - 1])
            rp = -om * dp + conv(g, p, k) - conv(c, p, k) + cpm
            rm = -om * dm - conv(g, m, k) + conv(c, m, k) - cpm
            p[k + 1] = (s * rp - conv(w, kk * p, k + 1, 1, k)) / (w[0] * (k + 1))
            m[k + 1] = (s * rm - conv(v, kk * m, k + 1, 1, k)) / (v[0] * (k + 1))
            a[k + 1] = (s * hh / 2 - s * k * a[k]) / (x * (k + 1))
            c[k + 1] = (s * g[k] - s * k * c[k]) / (x * (k + 1))
        f = np.stack([p, m, a, c])
        xe = x0 + float(s) * self.reach(f)
        xe = xto if way * (xe - xto) > -1e-3 * abs(xe - x0) else xe
        return Series(x, s, min(x0, xe), max(x0, xe), f)

    def reach(self, f):
        """The |h| to which a truncated series holds to the arithmetic's rounding, by its last two orders."""
        K = f.shape[1] - 1
        size = np.array([amax(g[0]) for g in f])
        out = np.inf
        for k in (K - 1, K):
            t = np.array([amax(g[k]) for g in f])
            out = min(out, ((0.1 * self.A.eps * size / np.maximum(t, 1e-300)) ** (1.0 / k)).min())
        return out

    def at_grid(self, e, x):
        h = (self.A.num(x) - e.x0) / e.s
        out = e.f[:, -1]
        for k in range(e.f.shape[1] - 2, -1, -1):
            out = out * h + e.f[:, k]
        return out

    # ------------------------------------------------------------ the light rays
    def c_about(self, x0, s, inward):
        """c's series about x0 in h = (x - x0) / s, from the element on the side of x0 the step enters."""
        x = float(x0)
        e = next(e for e in self.fields if (e.lo < x <= e.hi if inward else e.lo <= x < e.hi))
        end = e.lo if inward else e.hi
        if e.f.shape[1] > 2 * self.short:      # the end series: from a shorter one about the middle of a piece
            e = next((v for v in e.pieces if v.lo <= x <= v.hi), None) or self.piece(e, x)
            return self.shift(e.f, x0 - e.x0, s, e.s, self.kt), end
        return self.shift(e.f[3], x0 - e.x0, s, e.s, self.kt), end

    def shift(self, c, d, s, scale, order):
        """sum_k c_k h^k about a point d away, in units of s, to the given order: Horner in the polynomial d + s h."""
        d, q = d / scale, s / scale
        out = self.A.zeros((order + 1, self.M))
        for k in range(c.shape[0] - 1, -1, -1):
            nxt = d * out
            nxt[1:] = nxt[1:] + q * out[:-1]
            nxt[0] = nxt[0] + c[k]
            out = nxt
        return out

    def piece(self, e, x):
        """c's series to order `short` on a piece of e around x, a third as wide as the reach of its last two orders."""
        w = 0.02
        for _ in range(60):
            f = self.shift(e.f[3], self.A.num(x) - e.x0, self.A.num(w), e.s, self.short)
            r = self.reach(f[None])
            if r >= 3:
                break
            w *= max(0.1, min(0.5, r / 4))
        else:
            raise SystemExit(f"no piece of c's series at x = {x}")
        v = Series(self.A.num(x), self.A.num(w), x - w, x + w, f)
        e.pieces.append(v)
        return v

    def ray(self, y, x0, xto, sgn):
        """w^sgn from its values y at x0 to xto: the steps' series."""
        A, K = self.A, self.kt
        inward = xto < x0
        out, x = [], x0
        kk = A.arr(np.arange(K + 1))[:, None]
        first = True
        while x != xto:
            s = A.num(min(0.02, abs(xto - x)) * (-1 if inward else 1))
            c, end = self.c_about(A.num(x), s, inward)
            v = sgn * c
            v[0] = v[0] + A.num(x)
            v[1] = v[1] + s
            w = A.zeros((K + 1, self.M))
            w[0] = y
            for k in range(K):
                dw = self.De.dot(w[k])
                if first and self.mut == "w" and sgn < 0 and k == 0:
                    dw = 0 * dw
                r = s * (self.lam * w[k] - self.om * dw)
                w[k + 1] = (r - conv(v, kk * w, k + 1, 1, k)) / (v[0] * (k + 1))
            first = False
            f = w[None]
            h = float(s) * self.reach(f)
            stop = max(end, xto) if inward else min(end, xto)
            xe = x + h
            if (xe - stop) * (-1 if inward else 1) > -1e-3 * abs(h):
                xe = stop
            e = Series(A.num(x), s, min(x, xe), max(x, xe), f)
            out.append(e)
            if xe == x:
                raise SystemExit(f"the light rays stop at x = {x}: no step holds to rounding")
            y, x = self.at_grid(e, xe)[0], xe
        return out, y

    def rays(self, hor):
        A, M = self.A, self.M
        c, s, ks = hor.f[3], hor.s, hor.f.shape[1] - 1
        # x - c = sum_j v_j h^j, v_0 = 0
        v = -c
        v[0] = 0 * v[0]
        v[1] = v[1] + s
        rate = v[1] / s
        self.lam = rate.sum() / M
        if self.mut == "lam":
            self.lam = self.lam * (1 + 1e-6)
        self.mu = self.lam * self.Delta / (4 * A.pi)
        # w^-'s first order: e^u, u the periodic integral of (lam - rate) / omega; the mean and the Nyquist mode of u,
        # which the derivative does not see, are set to zero
        J = A.arr(np.ones((M, M)) + np.outer((-1.0) ** np.arange(M), (-1.0) ** np.arange(M))) / M
        u = self.solver(self.De + J, A.num(1), A.zeros(M))((rate.sum() / M - rate) / self.om)
        w = A.zeros((ks + 1, M))
        w[1] = A.exp(u)
        kk = A.arr(np.arange(ks + 1))[:, None]
        for k in range(2, ks + 1):
            r = -conv(v, kk * w, k + 1, 2, k) / s
            w[k] = self.solver(self.De, self.om, k * rate - self.lam)(r)
        e = Series(hor.x0, s, hor.lo, 1.0, w[None])
        inner, w0 = self.ray(self.at_grid(e, hor.lo)[0], hor.lo, 0.0, -1)
        self.wm = inner[::-1] + [e]
        self.wp, _ = self.ray(w0, 0.0, 1.0, 1)

    # ------------------------------------------------------------ values at points
    def weights(self, th, odd):
        """The trigonometric interpolant's weights at the angles th, of period pi (odd: antiperiodic)."""
        A, M = self.A, self.M
        d = th[:, None] - self.th[None, :]
        # to [-pi/2, pi/2], so that sin(M d) and sin(d) see the same small angle
        k = np.rint(f64(d) / np.pi).astype(int)
        d = d - k * A.pi
        sg = np.where(k % 2 == 0, 1, -1) if odd else 1
        hit = f64(d) == 0
        d = np.where(hit, A.num(1), d)
        w = A.sin(M * d) / (M * (A.sin(d) if odd else A.tan(d)))
        return np.where(hit, A.num(1), w) * sg

    def at(self, els, i, th, x, der, L):
        """d^der/dx^der of field i and its theta derivative at the points (th, x); L the weights."""
        A = self.A
        D = self.Do if (els is self.fields and i < 2) else self.De
        val, dth = A.zeros(len(x)), A.zeros(len(x))
        xf = f64(x)
        ix = np.array([next(j for j, e in enumerate(els) if v <= e.hi or j == len(els) - 1) for v in xf])
        for j in np.unique(ix):
            q = np.where(ix == j)[0]
            e = els[j]
            f = e.f[i]
            for r in range(der):
                f = A.arr(np.arange(1, f.shape[0]))[:, None] * f[1:] / e.s
            h = (x[q] - e.x0) / e.s
            F, G = L[q].dot(f.T), L[q].dot(D.dot(f.T))
            a, b = F[:, -1], G[:, -1]
            for k in range(f.shape[0] - 2, -1, -1):
                a, b = a * h + F[:, k], b * h + G[:, k]
            val[q], dth[q] = a, b
        return val, dth

    def coords(self, th, x, jac=False):
        """(t, xi) at (theta, x), and the entries of their Jacobian."""
        A = self.A
        L = self.weights(th, False)
        p, pt = self.at(self.wp, 0, th, x, 0, L)
        m, mt = self.at(self.wm, 0, th, x, 0, L)
        W = p + m
        t, xi = 2 * th - A.log(W / 2) / self.mu, (p - m) / W
        if not jac:
            return t, xi
        px, _ = self.at(self.wp, 0, th, x, 1, L)
        mx, _ = self.at(self.wm, 0, th, x, 1, L)
        g = 2 / (W * W)
        return t, xi, 2 - (pt + mt) / (W * self.mu), -(px + mx) / (W * self.mu), g * (m * pt - p * mt), g * (m * px - p * mx)

    def table(self):
        """t and xi in f64 on the theta grid and many x, for the first guesses."""
        X = []
        for els in (self.wm, self.wp):
            for e in els:
                X += list(e.lo + (e.hi - e.lo) * (np.arange(12) / 12.0))
        X = np.unique(np.r_[X, 1.0])
        P = np.array([[float(v) for v in self.at_grid(self.find(self.wp, x), x)[0]] for x in X]).T
        Q = np.array([[float(v) for v in self.at_grid(self.find(self.wm, x), x)[0]] for x in X]).T
        W = P + Q
        self.tab = X, 2 * f64(self.th)[:, None] - np.log(W / 2) / float(self.mu), (P - Q) / W

    @staticmethod
    def find(els, x):
        return next(e for j, e in enumerate(els) if x <= e.hi or j == len(els) - 1)

    def invert(self, t, xi):
        """(theta, x) with coords(theta, x) = (t, xi); xi one number."""
        A = self.A
        X, T, Z = self.tab
        M = self.M
        ends = xi in (0.0, 1.0)
        xc = np.array([np.interp(xi, Z[j], X) for j in range(M)]) if not ends else np.full(M, xi)
        tc = np.array([np.interp(xc[j], X, T[j]) for j in range(M)])
        # the line's points over three periods, and t brought into the middle one
        o = np.arange(-M, 2 * M)
        tt = tc[o % M] + 2 * np.pi * (o // M)
        q = np.floor((f64(t) - tc[0]) / (2 * np.pi))
        th = A.arr(np.interp(f64(t) - 2 * np.pi * q, tt, np.pi * o / M) + np.pi * q)
        x = A.arr(np.interp(f64(t) - 2 * np.pi * q, tt, xc[o % M]))
        if ends:
            x = A.arr(np.full(len(t), xi))
        best = np.inf
        for it in range(20):
            T1, X1, a11, a12, a21, a22 = self.coords(th, x, True)
            g1, g2 = T1 - t, X1 - A.num(xi)
            if ends:
                err = amax(g1)
                th = th - g1 / a11
            else:
                err = max(amax(g1), amax(g2))
                det = a11 * a22 - a12 * a21
                th, x = th - (g1 * a22 - g2 * a12) / det, x - (a11 * g2 - a21 * g1) / det
            if err < 64 * self.A.eps or (err > 0.5 * best and err < 1e-8):
                break
            best = min(best, err)
        self.inv = max(self.inv, err)
        return th, x

    def omegas(self, th, x, xi):
        """omega_1, omega_i^+ and omega_i^- (i = 2, 3, 4) at points of the line xi."""
        A, mu, om = self.A, self.mu, self.om
        L, Lo = self.weights(th, False), self.weights(th, True)
        F = self.fields
        wp, wpt = self.at(self.wp, 0, th, x, 0, L)
        wm, wmt = self.at(self.wm, 0, th, x, 0, L)
        wpx, wpxt = self.at(self.wp, 0, th, x, 1, L)
        wmx, wmxt = self.at(self.wm, 0, th, x, 1, L)
        wpxx, _ = self.at(self.wp, 0, th, x, 2, L)
        wmxx, _ = self.at(self.wm, 0, th, x, 2, L)
        a, at = self.at(F, 2, th, x, 0, L)
        ax, _ = self.at(F, 2, th, x, 1, L)
        c, _ = self.at(F, 3, th, x, 0, L)
        der = 1 if xi == 0 else 0
        p, _ = self.at(F, 0, th, x, der, Lo)
        m, _ = self.at(F, 1, th, x, der, Lo)
        if der == 0:
            p, m = p / x, m / x
        W = (wp + wm) / 2
        Ap, Am = -mu * W / (c * wmx), -mu * W / (c * wpx)
        zt = 1 + om * (-at / a - (wpt + wmt) / (2 * W) + (wpxt / wpx + wmxt / wmx) / 2)
        zx = -ax / a - (wpx + wmx) / (2 * W) + (wpxx / wpx + wmxx / wmx) / 2
        o3p, o3m = Ap * (zt + (x + c) * zx) - mu, Am * (zt + (x - c) * zx) + mu
        r2 = A.sqrt(A.arr([2]))[0]
        o4p, o4m = r2 * Ap * c * p, -r2 * Am * c * m
        if xi == 0:
            return None, o3p, o3m, o3p, o3m, o4p, o4m
        z = A.num(xi)
        o2p, o2m = mu / z - Ap * c / x, mu / z + Am * c / x
        H = z * mu * a * W / (x * A.sqrt(-wpx * wmx))
        return 2 * (H - mu) / z + o2p + o2m, o2p, o2m, o3p, o3m, o4p, o4m

    def project(self, f, odd, cut, M):
        """The rows f on M points of t, from their harmonics up to cut (odd: k + 1/2 <= cut + 1/2)."""
        A, N = self.A, f.shape[1]
        d = 2 * A.pi * (A.arr(np.arange(M))[:, None] / M - A.arr(np.arange(N))[None, :] / N)
        P = A.zeros((M, N))
        for k in range(cut + 1):
            w = 2 if odd or 0 < 2 * k < N else 1
            P = P + w * A.cos((A.num(k) + (A.num(0.5) if odd else 0)) * d) / N
        return f.dot(P.T)

    def spectrum(self, f, odd):
        """The largest amplitude over the rows of harmonic k (odd: k + 1/2), k = 0..N/2."""
        N = f.shape[1]
        G = np.abs(np.fft.fft(f64(f) * (np.exp(-1j * np.pi * np.arange(N) / N) if odd else 1), axis=1)).max(axis=0) / N
        return np.r_[G[:N // 2], 0.0 if odd else G[N // 2]]

    def settled(self, over, xi=0.5):
        """The largest move of harmonics 0..10 of the seven unknowns on the line xi from over points of t per grid
        angle to twice as many."""
        A = self.A
        self.inv = 0.0
        self.table()
        N = 2 * over * self.M
        o = self.omegas(*self.invert(2 * A.pi * A.arr(np.arange(N)) / N, xi), xi)
        move = 0.0
        for i, v in enumerate(o):
            v = f64(v) * (np.exp(-1j * np.pi * np.arange(N) / N) if i > 4 else 1)  # omega_4 is antiperiodic
            fine, coarse = np.fft.fft(v) / N, np.fft.fft(v[::2]) / (N // 2)
            k = np.arange(-10, 11)
            move = max(move, np.abs(fine[k] - coarse[k]).max())
        return float(move)

    def state(self, M, nodes, cut=None, over=8):
        """The unknowns of rt_shoot.py's state on M points of t, and the checks' numbers. Each line is sampled on over
        times the grid's points: omega_3 carries the theta truncation of w^+- far above the harmonics kept, which fewer
        points fold onto them."""
        A = self.A
        Mout, M = M, max(M or 0, self.M)
        self.inv = 0.0
        self.table()
        N = over * M
        tj = 2 * A.pi * A.arr(np.arange(N)) / N
        line = lambda xi, s: self.omegas(*self.invert(tj + s, xi), xi)
        s = A.num(0)
        for _ in range(4):
            o = line(0.0, s)
            d4 = o[5] - o[6]
            a, b = (d4 * A.cos(tj / 2)).sum(), (d4 * A.sin(tj / 2)).sum()
            ds = 2 * A.num(np.arctan2(float(-a), float(b))) if abs(float(a)) > 1e-8 * abs(float(b)) else -2 * a / b
            s = s + ds
            if abs(float(ds)) < 64 * A.eps:
                break
        o = line(0.0, s)
        out = [o[1] - o[2], o[3] - o[4], o[5] - o[6]]
        delta = 4 * A.pi * self.mu + 2 * A.pi * out[1].sum() / N
        for v in nodes:
            o = line(v, s)
            out.append(o[0])
            for i in (1, 3, 5):
                out += [o[i] + o[i + 1], o[i] - o[i + 1]]
        o = line(1.0, s)
        out += [o[1], o[2], o[4], o[6]]
        out = np.stack(out)
        odd = np.array([False, False, True] + [i > 4 for i in range(7)] * len(nodes) + [False, False, False, True])
        sp = np.maximum(self.spectrum(out[~odd], False), self.spectrum(out[odd], True))
        sp = sp[:M // 2 + 1]
        self.floor = float(np.median(sp[M // 4:]))
        if cut is None:
            cut = next((k for k in range(1, len(sp)) if sp[k] < 3 * self.floor), len(sp) - 1)
        elif cut == 0:
            cut = M // 2
        Mout = Mout or next((v for v in (32, 48, 64, 96, 128) if v >= 3 * cut), M)
        self.cut = min(cut, Mout // 2 - 1) if cut < M // 2 or Mout < M else M // 2
        if self.cut < M // 2 or Mout != N:
            new = A.zeros((len(out), Mout))
            for o in (False, True):
                new[odd == o] = self.project(out[odd == o], o, self.cut, Mout)
            out = new
        z = np.concatenate([out.ravel(), A.arr([self.mu])])
        hi = f64(z)
        parts = [hi] if A.bits == 53 else [hi, f64(z - A.arr(hi))]
        return Mout, parts, float(delta - self.Delta)

    def ray_check(self, grid, P=40, seed=1):
        """The largest residual of the two light-ray equations at random x, relative to lam w: on the angles of the state's
        grid, where only the evolution in x is tested, or at random angles, where the state's truncation in M shows."""
        rng = np.random.default_rng(seed)
        A = self.A
        th = self.th[rng.integers(0, self.M, P)] if grid else A.arr(rng.uniform(0, np.pi, P))
        x = A.arr(rng.uniform(0, 1, P))
        L = self.weights(th, False)
        c, _ = self.at(self.fields, 3, th, x, 0, L)
        out = []
        for els, s in ((self.wm, -1), (self.wp, 1)):
            w, wt = self.at(els, 0, th, x, 0, L)
            wx, _ = self.at(els, 0, th, x, 1, L)
            lhs = (x + s * c) * wx
            out.append(amax(lhs - self.lam * w + self.om * wt) / max(amax(self.lam * w), amax(lhs)))
        return max(out)


def main():
    from rt_shoot import NODES, write
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    unknown = set(kw) - {"M", "nodes", "bits", "kt", "cut", "mutate", "dd", "over"}
    if len(pos) != 2 or unknown or kw.get("mutate") not in (None, "lam", "n", "w"):
        sys.exit(f"unknown options {sorted(unknown)}\n{__doc__}" if unknown else __doc__)
    t0 = time.time()
    dd = bool(int(kw.get("dd", 0)))
    g = Map(pos[0], bits=106 if dd else int(kw.get("bits", 64 if LONG else 53)), kt=int(kw.get("kt", 0)),
            mutate=kw.get("mutate"), dd=dd)
    nodes = [float(v) for v in kw["nodes"].split(",")] if "nodes" in kw else NODES
    print(f"{pos[0]}: D {g.D!r} M {g.M} Delta {float(g.Delta)!r}; lam {float(g.lam):.16f} mu {float(g.mu):.16f}; "
          f"steps {len(g.fields)} fields, {len(g.wm)} w^-, {len(g.wp)} w^+; {time.time() - t0:.1f} s", flush=True)
    over = int(kw.get("over", 8))
    move = g.settled(over)
    if not move < 1e-8:
        sys.exit(f"  refused: harmonics 0..10 on the line xi = 0.5 move by {move:.1e} from {over} to {2 * over} "
                 "points of t per grid angle (raise --over); nothing written")
    print(f"  harmonics 0..10 on the line xi = 0.5 move by {move:.1e} from {over} to {2 * over} points of t "
          "per grid angle", flush=True)
    ray, off = g.ray_check(True), g.ray_check(False)
    M, parts, dd = g.state(int(kw["M"]) if "M" in kw else None, nodes, int(kw["cut"]) if "cut" in kw else None,
                              over)
    write(pos[1], g.D, M, nodes, parts)
    if g.Dlo:
        lines = open(pos[1]).read().split("\n")
        i = next(i for i, v in enumerate(lines) if v.startswith("D "))
        lines[i] = f"D {g.D!r} {g.Dlo!r}"
        open(pos[1], "w").write("\n".join(lines))
    ok = ray < 1e-11 and g.inv < 1e-11 and abs(dd) < 1e-5
    print(f"  matching of our nodes {g.gap:.1e}; light-ray equations {ray:.1e} on the grid, {off:.1e} between "
          f"its angles; inversion {g.inv:.1e}; "
          f"Delta by RT's formula minus ours {dd:+.1e}; {'ok' if ok else 'FAIL'}; {time.time() - t0:.1f} s", flush=True)
    print(f"  {pos[1]}: M {M}, harmonics to {g.cut} kept, floor of the rest {g.floor:.1e}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
