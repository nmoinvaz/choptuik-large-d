#!/usr/bin/env python3
"""Multiprecision lateral jets of the D = infinity inner problem's first-order perturbations (python-flint acb), for
growth_count.py at a zero where float64 cannot hold S (#1326).

The same equations, start series, ray, arc and jump as first_order_jet.JetModel (value component and one first-order
response per perturbation column, e^{lam tau} with the profile vector v), with a Taylor-series stepper in place of DOP853,
as solver/inner_stokes/inner_mp.py does for the background alone. The convolutions over harmonics are acb_mat products
(Toeplitz blocks of the background fields times the stacked coefficients of all perturbation columns), so one stepper
integrates the background and every column together.

Zero from a --zero=FILE.json (#1272's raw `zero` list: A, w/w0, B3, C3, ...; 60 digits), or --x=A,w/w0,... , or the stored
double zero of data/first_order_hier_M{M}_xi0.2.json. Common options: --prec=128 (bits) --p=100 (Taylor order) --xi1=0.2
--parity=odd|even --r0=R (start radius; default growth_count's) --mutate=reflect|coarse|conv.

    python3 growth_mp.py compare M [--lam=re,im]     D+ of the identity columns at xi1 against first_order_jet's double ones
    python3 growth_mp.py smeas M --lams="0,0;1,0" [--xdouble=1] [--round_start=1] --out=F.json
        S at those lam: sizes of A, J, S, its singular values, the double S's distance, one stage's rounding to float64
    python3 growth_mp.py stages REF.json [VARIANT.json ...]    the table of the digits' loss from smeas files
    python3 growth_mp.py check M [--procs=N]         the exact rates 0, 1 are zeros of det S (bar 1e-4), S(conj lam) symmetry
    python3 growth_mp.py count M [--box=a,b,h] [--n=8] [--dmax=0.8] [--procs=N] [--plant=x,y] [--cache=F.json] --out=F.json
    python3 growth_mp.py root M re,im [--real=1] [--h=0.02] --out=F.json      Muller's method on det S
    python3 growth_mp.py det M "re,im;re,im" [--dA=1e-15] --out=F.json         log |det S| and arg at points; A shifted by dA
    python3 growth_mp.py slope A0.json DA.json       d lam / dA of a root from two det files
    python3 growth_mp.py rows data/growth_count.csv F.json [...]   add the rows (the CSV's maker with growth_count.py table)

A lam costs 6 (real) or 12 (complex) lateral solves at M = 5: 100 s and 5 min at 128 bits. No 80-bit np.longdouble is used.
--mutate=conv drops [C S] from the perturbation's y equation; --mutate=reflect leaves out the reflection of lam (`check`
fails on it), --mutate=coarse takes 3 points a side (`count` ends NOT RESOLVED).

    from growth_mp import MPJets
"""
import math
import os
import sys
import time
from contextlib import nullcontext

from flint import acb, acb_mat, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MUTATE = set(a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate="))
ZERO = acb(0)
W0_STR = "1.64389375"
ARC_DT = 0.02


def W0():
    return 2 * arb.pi() / arb(W0_STR)


def DELTA():
    return arb.pi() / 8


def md(lst):
    return [t.mid() for t in lst]


class Space:
    """an ordered set of harmonics, inside -L..L"""

    def __init__(self, ks, L):
        self.ks, self.L, self.n = list(ks), L, len(ks)
        self.pos = {k: i for i, k in enumerate(self.ks)}


class Hist:
    """the coefficient history (list over order) of a background field, each a list of 2L+1 acb; Toeplitz blocks and flat
    copies on subspaces are made on demand"""

    def __init__(self, L):
        self.L, self.v, self.T, self.F = L, [], {}, {}

    def add(self, vec):
        self.v.append(vec)

    def flat(self, sp, i):
        key = id(sp)
        lst = self.F.setdefault(key, [])
        while len(lst) <= i:
            vec = self.v[len(lst)]
            lst.append([vec[k + self.L] for k in sp.ks])
        return lst[i]

    def toep(self, spin, spout, i):
        key = (id(spin), id(spout))
        lst = self.T.setdefault(key, [])
        L = self.L
        while len(lst) <= i:
            vec = self.v[len(lst)]
            rows = []
            for ko in spout.ks:
                row = []
                for kj in spin.ks:
                    d = ko - kj
                    row.append(vec[d + L] if -L <= d <= L else ZERO)
                rows.append(row)
            lst.append(rows)
        return lst[i]


def csum(terms, m, nout, K):
    """sum over terms of sum_{i=a}^{b} T[i] Y[m - i]: terms = (Hist, spin, spout, Yflats, a, b) with Yflats[j] a flat
    (row-major spin.n x K) list; returns the flat list (nout x K) of the sum, one acb_mat product"""
    left = [[] for _ in range(nout)]
    right = []
    nin_tot = 0
    for H, spin, spout, Y, a, b in terms:
        if b < a:
            continue
        for i in range(a, b + 1):
            Ti = H.toep(spin, spout, i)
            for r in range(nout):
                left[r].extend(Ti[r])
            right.extend(Y[m - i])
        nin_tot += spin.n * (b - a + 1)
    if nin_tot == 0:
        return [ZERO] * (nout * K)
    prod = acb_mat(nout, nin_tot, [x for row in left for x in row]) * acb_mat(nin_tot, K, right)
    return [t.mid() for t in prod.entries()]


class MPJets:
    """background + K perturbation columns. x = (A, w/w0, B3, C3, ...) as strings or numbers (the profile of
    first_order_jet.Fh_from); cols: list of (lam acb, vector v over `nus`); parity 'odd' or 'even'"""

    def __init__(self, M, x, nus, parity="odd"):
        self.M, self.nus, self.parity = M, list(nus), parity
        L = self.L = M + 2
        w0 = W0()
        self.w = acb(w0 * arb(x[1]))
        A = acb(x[0])
        h = {1: A / acb(0, 2), -1: -A / acb(0, 2)}
        for i, nu in enumerate(range(3, M + 1, 2)):
            B, C = acb(x[2 + 2 * i]), acb(x[3 + 2 * i])
            h[nu] = B / acb(0, 2) + C / 2
            h[-nu] = h[nu].conjugate()
        self.Fh = h
        odd = [k for k in range(-M, M + 1) if k % 2]
        eve = [k for k in range(-M - 1, M + 2) if k % 2 == 0]
        self.O, self.E = Space(odd, L), Space(eve, L)
        if parity == "odd":
            self.D1, self.C1 = self.O, self.E
        else:
            self.D1 = self.E
            self.C1 = Space([k for k in range(-L, L + 1) if k % 2], L)
        self.stats = {}
        self.round_start = False

    # ---- helpers on 2L+1 vectors
    def vec(self, sp, flat, col=0, K=1):
        v = [ZERO] * (2 * self.L + 1)
        for r, k in enumerate(sp.ks):
            v[k + self.L] = flat[r * K + col]
        return v

    def lam_table(self, sp, lams):
        """Lambda = i k w + lam per (row, column) of a flat list over sp"""
        K = len(lams)
        return [acb(0, k) * self.w + lams[c] for k in sp.ks for c in range(K)]

    # ---- start series at xi0
    def series(self, xi0, cols, J, stop=True):
        L, O, E, D1, C1 = self.L, self.O, self.E, self.D1, self.C1
        K = len(cols)
        lams = [c[0] for c in cols]
        q = xi0 * xi0
        w = self.w
        # background
        d0, g0, s0, e0, ce0 = Hist(L), Hist(L), Hist(L), Hist(L), Hist(L)
        zero15 = [ZERO] * (2 * L + 1)
        dv = zero15[:]
        for k in O.ks:
            dv[k + L] = 2 * self.Fh[k]
        d0.add(dv)
        gv = zero15[:]
        gv[L] = acb(1)
        g0.add(gv)
        e0.add(zero15[:])
        D0flat = [[dv[k + L] for k in O.ks]]
        # perturbations (flat lists, K columns)
        D1f, S1f, G1f, E1f = [], [], [], [None]
        d1 = [acb(2) * cols[c][1][self.nus.index(k)] if k in self.nus else ZERO for k in D1.ks for c in range(K)]
        D1f.append(d1)
        G1f.append([ZERO] * (C1.n * K))
        E1f_list = [[ZERO] * (C1.n * K)]
        S1h = []
        Lam0 = [acb(0, k) * w for k in O.ks]
        Lam1 = self.lam_table(D1, lams)
        D0f, S0f, G0f, E0f = D0flat, [], [[gv[k + L] for k in E.ks]], [[ZERO] * E.n]
        mags = [max(float(abs(x)) for x in D0f[0])]
        for j in range(J):
            # (a) s_j
            c0s = csum([(g0, O, O, S0f, 1, j)], j, O.n, 1)
            R0 = md([(2 * j + 1 + Lam0[r]) * D0f[j][r] - c0s[r] for r in range(O.n)])
            t1 = csum([(g0, D1, D1, S1h, 1, j), (s0, C1, D1, G1f, 0, j - 1)], j, D1.n, K)
            R1 = md([(2 * j + 1 + Lam1[f]) * D1f[j][f] - t1[f] for f in range(D1.n * K)])
            S0f.append(R0)
            s0.add(self.vec(O, R0))
            S1h.append(R1)
            # (b) E_{j+1}, G_{j+1}
            m = j + 1
            ee = csum([(d0, O, E, D0f, 0, j)], j, E.n, 1)
            e0f = md([q / 2 * x for x in ee])
            e0.add(self.vec(E, e0f))
            E0f.append(e0f)
            e1 = csum([(d0, D1, C1, D1f, 0, j)], j, C1.n, K)
            E1f_list.append(md([q * x for x in e1]))
            ce = csum([(g0, E, E, E0f, 0, j)], m, E.n, 1)
            ce0.add(self.vec(E, ce))
            g0f = md([x / (2 * m) for x in ce])
            g0.add(self.vec(E, g0f))
            G0f.append(g0f)
            t2 = csum([(g0, C1, C1, E1f_list, 0, j), (e0, C1, C1, G1f, 1, m)], m, C1.n, K)
            G1f.append(md([x / (2 * m) for x in t2]))
            # (c) d_{j+1}
            n0 = csum([(g0, O, O, D0f, 1, m)], m, O.n, 1)
            d0n = md([(q * ((2 * j + 2 + Lam0[r]) * S0f[j][r]) - (2 * j + 2) * n0[r]) / (2 * j + 2) for r in range(O.n)])
            n1 = csum([(g0, D1, D1, D1f, 1, m), (d0, C1, D1, G1f, 0, j)], m, D1.n, K)
            d1n = md([(q * ((2 * j + 2 + Lam1[f]) * S1h[j][f]) - (2 * j + 2) * n1[f]) / (2 * j + 2) for f in range(D1.n * K)])
            D0f.append(d0n)
            d0.add(self.vec(O, d0n))
            D1f.append(d1n)
            mags.append(max(float(abs(x)) for x in d0n))
            if stop and j > 10 and mags[-1] > 10 * min(mags):
                break
        jt = min(range(1, len(mags)), key=lambda t: mags[t])
        sumf = lambda H, n: [sum((H[j][f] for j in range(jt)), ZERO) for f in range(n)]
        Y0 = (sumf(D0f, O.n), sumf(S0f, O.n), sumf(G0f, E.n))
        Y0 = ([xi0 * x for x in Y0[0]], [q * x for x in Y0[1]], Y0[2])
        # the perturbation's c series needs its own hist: G1f[j] for j < jt
        Y1 = ([xi0 * x for x in sumf(D1f, D1.n * K)], [q * x for x in sumf(S1h, D1.n * K)], sumf(G1f, C1.n * K))
        self.stats["jt"], self.stats["terr"] = jt, mags[jt] / mags[0]
        return Y0, Y1

    # ---- local Taylor series at xc, to order p
    def taylor(self, xc, Y0, Y1, lams, p):
        L, O, E, D1, C1 = self.L, self.O, self.E, self.D1, self.C1
        K = len(lams)
        w, x2 = self.w, xc * xc
        Lam0 = [acb(0, k) * w for k in O.ks]
        Lam1 = self.lam_table(D1, lams)
        zero15 = [ZERO] * (2 * L + 1)
        d0, s0, c0, E0, cE0, qd0, qm0 = (Hist(L) for _ in range(7))
        d0f, s0f, c0f, E0f, cE0f, qm0f = [], [], [], [], [], []
        d0.add(self.vec(O, Y0[0])); s0.add(self.vec(O, Y0[1])); c0.add(self.vec(E, Y0[2]))
        d0f.append(Y0[0]); s0f.append(Y0[1]); c0f.append(Y0[2])
        d1f, s1f, c1f, E1f, cE1f, qm1f = [Y1[0]], [Y1[1]], [Y1[2]], [], [], []
        # order 0 of E, cE
        ee = csum([(d0, O, E, d0f, 0, 0)], 0, E.n, 1)
        E0.add(self.vec(E, [x / 2 for x in ee])); E0f.append([x / 2 for x in ee])
        ce = csum([(c0, E, E, E0f, 0, 0)], 0, E.n, 1)
        cE0.add(self.vec(E, ce)); cE0f.append(ce)
        E1f.append(csum([(d0, D1, C1, d1f, 0, 0)], 0, C1.n, K))
        cE1f.append(md([a + b for a, b in zip(csum([(c0, C1, C1, E1f, 0, 0)], 0, C1.n, K),
                                           csum([(E0, C1, C1, c1f, 0, 0)], 0, C1.n, K))]))
        sc = 1 if "conv" not in MUTATE else 0
        for n in range(p):
            nm1 = n - 1
            # y equation
            cs0 = csum([(c0, O, O, s0f, 0, n)], n, O.n, 1)
            cs1 = csum([(c0, D1, D1, s1f, 0, n), (s0, C1, D1, c1f, 0, n)], n, D1.n, K)
            if not sc:
                cs1 = [ZERO] * len(cs1)

            def adv(cs, cur, prev, Lam, nf):
                pm = prev if prev is not None else [ZERO] * nf
                return [((cs[f] - Lam[f] * (xc * cur[f] + pm[f]) - 2 * xc * n * cur[f] - (n - 1) * pm[f]) / (x2 * (n + 1))).mid()
                        for f in range(nf)]
            d0n = adv(cs0, d0f[n], d0f[nm1] if n else None, Lam0, O.n)
            d1n = adv(cs1, d1f[n], d1f[nm1] if n else None, Lam1, D1.n * K)
            d0f.append(d0n); d0.add(self.vec(O, d0n)); d1f.append(d1n)
            # c equation
            c0n = md([(cE0f[n][r] - n * c0f[n][r]) / (xc * (n + 1)) for r in range(E.n)])
            c1n = md([(cE1f[n][f] - n * c1f[n][f]) / (xc * (n + 1)) for f in range(C1.n * K)])
            c0f.append(c0n); c0.add(self.vec(E, c0n)); c1f.append(c1n)
            # xi D' - D
            qm0n = md([xc * (n + 1) * d0n[r] + n * d0f[n][r] - d0f[n][r] for r in range(O.n)])
            qm1n = md([xc * (n + 1) * d1n[f] + n * d1f[n][f] - d1f[n][f] for f in range(D1.n * K)])
            qm0f.append(qm0n); qm1f.append(qm1n)
            qm0v = self.vec(O, qm0n)
            qm0.add(qm0v)
            # r2 = [C (xi D' - D)] + [cE D]
            r20 = csum([(c0, O, O, qm0f, 0, n), (cE0, O, O, d0f, 0, n)], n, O.n, 1)
            # pert: C0 qm1 + cE0 D1 + C1 (qd0 - d0) + cE1 D0, with qd0 - d0 = qm0
            r21 = csum([(c0, D1, D1, qm1f, 0, n), (cE0, D1, D1, d1f, 0, n), (qm0, C1, D1, c1f, 0, n),
                        (d0, C1, D1, cE1f, 0, n)], n, D1.n, K)
            s0n = adv(r20, s0f[n], s0f[nm1] if n else None, Lam0, O.n)
            s1n = adv(r21, s1f[n], s1f[nm1] if n else None, Lam1, D1.n * K)
            s0f.append(s0n); s0.add(self.vec(O, s0n)); s1f.append(s1n)
            # E, cE at n + 1
            m = n + 1
            ee = csum([(d0, O, E, d0f, 0, m)], m, E.n, 1)
            e0f = md([x / 2 for x in ee])
            E0.add(self.vec(E, e0f)); E0f.append(e0f)
            ce = csum([(c0, E, E, E0f, 0, m)], m, E.n, 1)
            cE0.add(self.vec(E, ce)); cE0f.append(ce)
            E1f.append(csum([(d0, D1, C1, d1f, 0, m)], m, C1.n, K))
            cE1f.append(md([a + b for a, b in zip(csum([(c0, C1, C1, E1f, 0, m)], m, C1.n, K),
                                               csum([(E0, C1, C1, c1f, 0, m)], m, C1.n, K))]))
        return (d0f, s0f, c0f), (d1f, s1f, c1f)

    def advance(self, xa, xb, Y0, Y1, lams, p, tol):
        """Taylor steps from xa to xb (acb, straight): returns Y0, Y1, number of steps"""
        steps = 0
        x = xa
        K = len(lams)
        while True:
            rem = xb - x
            if float(abs(rem)) <= 1e-25 * float(abs(xb)):
                return Y0, Y1, steps
            (d0, s0, c0), (d1, s1, c1) = self.taylor(x, Y0, Y1, lams, p)
            fl = ((d0, s0, c0), (d1, s1, c1))
            lg = lambda v: max((float(abs(t).log()) if t != 0 else -1e9 for t in v), default=-1e9)
            la0 = max(lg(H[0]) for f0 in fl for H in f0)
            lap = max(lg(H[k]) for f0 in fl for H in f0 for k in (p, p - 1))
            hmax = 0.5 * math.exp(min(50.0, (math.log(tol) + la0 - lap) / p))
            ar = float(abs(rem))
            h = rem if ar <= hmax else rem * (hmax / ar)
            hp = [acb(1)]
            for _ in range(p):
                hp.append(hp[-1] * h)
            ev = lambda H: [sum((H[k][f] * hp[k] for k in range(1, p + 1)), H[0][f]).mid() for f in range(len(H[0]))]
            Y0 = (ev(d0), ev(s0), ev(c0))
            Y1 = (ev(d1), ev(s1), ev(c1))
            x = x + h
            steps += 1
            self._ymax = max(self._ymax, max(float(abs(t).log()) for t in Y1[0]), max(float(abs(t).log()) for t in Y0[0]))
            if os.environ.get('MPV'):
                print(f'  step {steps} x {complex(x):.4f} h {float(abs(h)):.2e} log10 a0 {la0/2.3026:.1f} ap {lap/2.3026:.1f}', flush=True)

    def jumps_D(self, cols, r1, p=40, margin=12, r0=None, prec_tol=None):
        """D+ at xi = r1 (real axis) of every column: the flat list over (harmonic of D1, column), and info"""
        lams = [c[0] for c in cols]
        K = len(cols)
        tol = prec_tol or 2.0 ** (-ctx.prec)
        phi = (arb.pi() / 2 + DELTA()) / 2
        sd = DELTA().sin()
        if r0 is None:
            r0 = (sd / (2 * ((self.M + 1) * self.w.real * (5 * arb.pi() / 8) + margin))).sqrt()
        r0 = acb(r0)
        u = acb(0, phi).exp()
        t0 = time.time()
        self._ymax = -1e9
        Y0, Y1 = self.series(r0 * u, cols, J=int(1.2 / (2 * float(r0.real) ** 2)) + 40)
        t1 = time.time()
        if self.round_start:
            rd = lambda H: [acb(complex(t)) for t in H]
            Y0, Y1 = tuple(rd(H) for H in Y0), tuple(rd(H) for H in Y1)
        self.stats['start_log10'] = max(float(abs(t).log()) for t in Y1[0]) / 2.302585
        r1a = acb(r1)
        Y0, Y1, n1 = self.advance(r0 * u, r1a * u, Y0, Y1, lams, p, tol)
        nseg = max(1, int(math.ceil(float(phi) / ARC_DT)))
        steps, t = n1, phi
        for kseg in range(nseg):
            tn = phi * (nseg - kseg - 1) / nseg
            xb = r1a * acb(0, tn).exp() if kseg < nseg - 1 else r1a
            Y0, Y1, nk = self.advance(r1a * acb(0, t).exp(), xb, Y0, Y1, lams, p, tol)
            steps, t = steps + nk, tn
        self.stats.update(steps=steps, sec_series=t1 - t0, sec_total=time.time() - t0, ymax_log10=self._ymax / 2.302585)
        self.Y0end, self.Y1end = Y0, Y1
        return Y1[0], self.stats

    def D_at(self, flat, col, K, k):
        """the harmonic k of D+ of a column (0 outside the space)"""
        if k not in self.D1.pos:
            return ZERO
        return flat[self.D1.pos[k] * K + col]


def opt(name, default=None):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


def identity_cols(nus, lam):
    n = len(nus)
    return [(lam, [acb(1) if i == j else ZERO for i in range(n)]) for j in range(n)]


class V:
    """a determinant kept as log |det| and arg: the argument principle only needs the angle between two values"""

    def __init__(self, z):
        self.lm, self.ph = float(abs(z).log()), float(z.arg())
        self.z = complex(z) if abs(self.lm) < 600 else None

    def __truediv__(self, o):
        return complex(math.cos(self.ph - o.ph), math.sin(self.ph - o.ph)) * math.exp(max(-700.0, min(700.0, self.lm - o.lm)))


def detx(Y, prec):
    """det of an acb_mat with exact entries, at the precision that leaves a ball clear of zero"""
    Y = acb_mat(Y.nrows(), Y.ncols(), [t.mid() for t in Y.entries()])
    for mult in (1, 2, 4, 8):
        ctx.prec = prec * mult
        d = Y.det()
        if d.rel_accuracy_bits() > 20 or mult == 8:
            ctx.prec = prec
            return d
    ctx.prec = prec


def conj_acb(z):
    return z.conjugate()


class GrowthMP:
    """growth_count.Growth with the lateral solves in multiprecision: S(lam) as an acb_mat, its determinant"""

    def __init__(self, x, M, xi1=0.2, parity="odd", prec=128, p=100, r0=None, xs=None, margin=12.0, mutate="", round_start=False):
        import growth_count as G
        self.g = G.Growth([float(v) for v in x], M, xi1, parity=parity, margin=margin, mutate=mutate)
        self.xs = [str(v) for v in (xs if xs is not None else x)]
        self.M, self.xi1, self.prec, self.p, self.r0, self.margin = M, xi1, prec, p, r0, margin
        self.parity, self.mutate, self.round_start = parity, mutate, round_start
        self.log, self.cache, self.plant, self.Acache = [], {}, None, {}

    def A(self, lam):
        """the matrix D+[e_j, lam] over (nus, j) at xi1 (nb x nb acb_mat), and the run's stats"""
        key = (float(lam.real), float(lam.imag))
        if key in self.Acache:
            return self.Acache[key]
        ctx.prec = self.prec
        g = self.g
        mj = MPJets(self.M, self.xs, g.nus, self.parity)
        mj.round_start = self.round_start
        cols = identity_cols(g.nus, lam)
        flat, st = mj.jumps_D(cols, repr(self.xi1), p=self.p, margin=self.margin, r0=self.r0)
        K = len(cols)
        out = [mj.D_at(flat, c, K, nu) for nu in g.nus for c in range(K)]
        self.mj = mj
        self.Acache[key] = (acb_mat(K, K, out), st)
        return self.Acache[key]

    def S(self, lam):
        """the demixed, scaled S(lam) (acb_mat) and its stats; lam a complex"""
        import numpy as np
        g = self.g
        ctx.prec = self.prec
        lamb = acb(lam.real, lam.imag)
        A1, st = self.A(lamb)
        if self.mutate == "reflect":
            A2 = A1
        elif lam.imag == 0:
            A2 = A1
        else:
            A2, st2 = self.A(acb(lam.real, -lam.imag))
            st["sec_total"] += st2["sec_total"]
        n = g.nb
        fl = g.flip
        J = acb_mat(n, n, [A1[i, j] - A2[fl[i], fl[j]].conjugate() for i in range(n) for j in range(n)])
        mix = acb_mat(n, n, [acb(float(m.real), float(m.imag)) for m in g.mix.ravel()])
        sc = g.scale(lam)
        Y = mix * J
        Y = acb_mat(n, n, [acb(float(sc[i].real), float(sc[i].imag)) * Y[i, j] for i in range(n) for j in range(n)])
        return Y, A1, J, st

    def factors(self, lams):
        out = []
        for lam in lams:
            lam = complex(lam)
            key = (round(lam.real, 12), round(lam.imag, 12))
            if key in self.cache:
                v = V.__new__(V)
                v.lm, v.ph = self.cache[key]
                v.z = None
            else:
                Y, A1, J, st = self.S(lam)
                v = V(detx(Y, self.prec))
                self.log.append((key, v.lm, v.ph, st.get("sec_total")))
            if self.plant is not None:
                pl = complex(*self.plant)
                f = (lam - pl) * (lam - pl.conjugate()) / (1 + abs(lam - pl) ** 2)
                v = V.__new__(V)
                v.lm, v.ph, v.z = self.cache_or_last(key, f)
            out.append((v, 1.0 + 0j, None, 0.0))
        return out

    def cache_or_last(self, key, f):
        lm, ph = self.cache[key] if key in self.cache else (self.log[-1][1], self.log[-1][2])
        return lm + math.log(abs(f)), ph + math.atan2(f.imag, f.real), None


def zero_json_x(path):
    import json
    with open(path) as fh:
        return json.load(fh)["zero"]


def getx(M):
    import growth_count as G
    if opt("zero"):
        return zero_json_x(opt("zero"))
    if opt("x"):
        return opt("x").split(",")
    return [repr(v) for v in G.zero_x(M)]


def smeas(M):
    """S at the given real or complex lam: sizes, conditioning, and S against the double-precision one"""
    import json
    import mpmath as mpm
    import numpy as np
    xs = getx(M)
    xd = [float(v) for v in xs] if not opt("xdouble") else [float(v) for v in xs]
    if opt("xdouble"):
        xs = [repr(float(v)) for v in xs]
    gm = GrowthMP(xd, M, float(opt("xi1", "0.2")), opt("parity", "odd"), int(opt("prec", "128")), int(opt("p", "100")),
                  r0=opt("r0"), xs=xs, round_start=bool(opt("round_start")))
    rec = []
    for ls in opt("lams", "0,1").split(";"):
        lam = complex(*(float(v) for v in ls.split(",")))
        t = time.time()
        Y, A1, J, st = gm.S(lam)
        n = gm.g.nb
        mpm.mp.dps = 40
        sz = lambda Mt: max(float(abs(Mt[i, j])) for i in range(n) for j in range(n))
        Ym = mpm.matrix(n, n)
        for i in range(n):
            for j in range(n):
                Ym[i, j] = mpm.mpc(mpm.mpf(Y[i, j].real.str(40, radius=False)), mpm.mpf(Y[i, j].imag.str(40, radius=False)))
        sv = mpm.svd_c(Ym, compute_uv=False)
        svf = sorted([float(v) for v in sv], reverse=True)
        det = detx(Y, gm.prec)
        colnorm = 1.0
        for j in range(n):
            colnorm *= math.sqrt(sum(float(abs(Y[i, j])) ** 2 for i in range(n)))
        Sd = gm.g.jumps([lam], [np.eye(n, dtype=complex)])[0]
        Yd = np.array([[complex(Y[i, j].real, Y[i, j].imag) for j in range(n)] for i in range(n)])
        e_dbl = np.abs(Sd - Yd).max() / np.abs(Yd).max()
        r = dict(M=M, lam=[lam.real, lam.imag], prec=gm.prec, p=gm.p, parity=gm.parity, xi1=gm.xi1, round_start=gm.round_start,
                 xdouble=bool(opt("xdouble")), terr=st["terr"], jt=st["jt"], steps=st["steps"], start_log10=st["start_log10"],
                 ymax_log10=st["ymax_log10"], maxA=sz(A1), maxJ=sz(J), maxY=sz(Y), sv_max=svf[0], sv_min=svf[-1],
                 cond=svf[0] / svf[-1], log10_det=float(abs(det).log()) / 2.302585,
                 log10_hadamard=math.log10(colnorm), det_cancel_digits=math.log10(colnorm) - float(abs(det).log()) / 2.302585,
                 sv_all=svf, err_double_S=float(e_dbl), cond_double=float(np.linalg.cond(Sd)),
                 sec=time.time() - t, Y=[[Y[i, j].real.str(45, radius=False), Y[i, j].imag.str(45, radius=False)]
                                          for i in range(n) for j in range(n)],
                 det=[det.real.str(45, radius=False), det.imag.str(45, radius=False)])
        print(f"M {M} lam {lam} prec {gm.prec} p {gm.p}: terr {r['terr']:.1e}, steps {r['steps']}, max|Y| on the path "
              f"1e{r['ymax_log10']:.1f}, max|A| {r['maxA']:.1e}, max|J| {r['maxJ']:.1e}, max|S| {r['maxY']:.1e}, cond S {r['cond']:.1e} "
              f"(double's {r['cond_double']:.1e}), det cancels {r['det_cancel_digits']:.1f} digits, double S off by {e_dbl:.1e} "
              f"[{r['sec']:.0f} s]", flush=True)
        rec.append(r)
    if opt("out"):
        with open(opt("out"), "w") as fh:
            json.dump(rec, fh)
    return 0


def make(M):
    import json
    xs = getx(M)
    if opt("dA"):
        import mpmath as mpm
        mpm.mp.dps = 70
        xs = [str(mpm.mpf(xs[0]) + mpm.mpf(opt("dA")))] + list(xs[1:])
    gm = GrowthMP([float(v) for v in xs], M, float(opt("xi1", "0.2")), opt("parity", "odd"), int(opt("prec", "192")),
                  int(opt("p", "120")), r0=opt("r0"), xs=xs, mutate=opt("mutate", ""))
    if opt("plant"):
        gm.plant = tuple(float(v) for v in opt("plant").split(","))
    for f in (opt("cache") or "").split(","):
        if f:
            with open(f) as fh:
                for r in json.load(fh)["evals"]:
                    gm.cache[(r[0], r[1])] = (r[2], r[3])
    return gm


def dump_evals(gm):
    return [[k[0], k[1], lm, ph, sec] for k, lm, ph, sec in gm.log]


def pool_factors(gm, procs):
    """gm.factors over a pool, the evaluations of the workers added to gm.log"""
    return None


def check(M):
    """the exact rates 0 and 1 are zeros of det S (to 1e-4 of its size between them), and S(conj lam) = R conj(S(lam)) R"""
    gm = make(M)
    t0 = time.time()
    procs = int(opt("procs", "1"))
    from multiprocessing import Pool
    tasks = [[0.0], [1.0], [0.5], [1.5], [0.5 + 0.5j, 0.5 - 0.5j]]
    with Pool(procs) if procs > 1 else nullcontext() as pool:
        res = list((pool.map if pool else map)(_Many(gm), tasks))
    flat = [(lam, f) for t, r in zip(tasks, res) for lam, f in zip(t, r)]
    for lam, f in flat:
        print(f"lam {lam}: log10 |det S| {f.lm / 2.302585:.2f}", flush=True)
    ref = min(f.lm for lam, f in flat[2:5])
    bad = 0
    for lam, f in flat[:2]:
        e = math.exp(min(f.lm - ref, 700))
        bad += e > 1e-4
        print(f"lam {lam}: |det S| / its size between the exact rates {e:.1e} ({'ok' if e <= 1e-4 else 'BAD'})")
    e = abs(flat[4][1].lm - flat[5][1].lm)
    bad += e > 1e-3
    print(f"lam 0.5 +- 0.5i: |det S(lam)| / |det S(conj lam)| differ by {math.expm1(e):.1e} ({'ok' if e <= 1e-3 else 'BAD'})")
    print(f"check M {M} xi1 {gm.xi1} prec {gm.prec} p {gm.p}: {'pass' if not bad else 'FAIL'} [{time.time() - t0:.0f} s]")
    return 1 if bad else 0


class _Many:
    def __init__(self, gm):
        self.gm = gm

    def __call__(self, lams):
        return [f[0] for f in self.gm.factors(lams)]


def count(M):
    import json
    import numpy as np
    import growth_count as G
    gm = make(M)
    xi1 = gm.xi1
    a, b, h = (float(v) for v in opt("box", "-0.5,8,1").split(","))
    n = int(opt("n", "12"))
    mutate = opt("mutate", "")
    if mutate == "coarse":
        n = 3
    H1 = h * gm.g.w
    per = [n, max(3, n // 2), n]
    path = np.concatenate([b + 1j * np.linspace(0, H1, per[1]), np.linspace(b, a, per[0])[1:] + 1j * H1,
                           a + 1j * np.linspace(H1, 0, per[2])[1:]])
    dmax = float(opt("dmax", "0.7"))
    procs = int(opt("procs", "1"))
    t0 = time.time()
    from multiprocessing import Pool
    with (Pool(procs) if procs > 1 else nullcontext()) as pool:
        tot, worst, pts, val = G.winding(_Wrap(gm), path, dmax, coarse=mutate == "coarse", batch=1, pool=pool)
    nz = [2 * t / (2 * np.pi) for t in tot]
    N = nz[0] + nz[1]
    ok = worst <= dmax and all(abs(v - round(v)) < 1e-3 for v in nz)
    rec = dict(M=M, parity=gm.parity, x=gm.xs, xi1=xi1, box=[a, b, H1], omega=gm.g.w, rtol=10.0 ** -(gm.prec * 0.30103),
               zeros=N, zeros_Sch=nz[0], zeros_SHH=nz[1], points=len(pts), max_step=worst, dmax=dmax, plant=gm.plant,
               mutate=mutate, ok=bool(ok), seconds=round(time.time() - t0, 1), prec=gm.prec, p=gm.p, r0=opt("r0"),
               path=[[complex(z).real, complex(z).imag, val[z][0].lm, val[z][0].ph] for z in map(complex, pts)],
               evals=[[round(complex(z).real, 12), round(complex(z).imag, 12), val[z][0].lm, val[z][0].ph] for z in map(complex, pts)])
    print(f"M {M} xi1 {xi1} {gm.parity} prec {gm.prec}: {a} < Re lam < {b}, |Im lam| < {H1:.4f} ({h} omega): {N:+.6f} zeros; "
          f"{len(pts)} points, largest step {worst:.2f} rad {'ok' if ok else 'NOT RESOLVED'} [{rec['seconds']} s]")
    if opt("out"):
        with open(opt("out"), "w") as fh:
            json.dump(rec, fh)
    return 0 if ok else 1


class _Wrap:
    """picklable factors for winding"""

    def __init__(self, gm):
        self.gm = gm

    def factors(self, lams):
        return [f for f in self.gm.factors(lams)]

    def __call__(self, lams):
        return self.factors(lams)


def root(M):
    import json
    gm = make(M)
    z0 = complex(*(float(v) for v in sys.argv[3].split(",")))
    h = float(opt("h", "0.02"))
    t0 = time.time()
    lm0 = [None]

    def f(zs):
        out = []
        for z in zs:
            v = gm.factors([z])[0][0]
            if lm0[0] is None:
                lm0[0] = v.lm
            out.append(complex(math.cos(v.ph), math.sin(v.ph)) * math.exp(max(-700.0, min(700.0, v.lm - lm0[0]))))
            print(f"  lam {z:.10f}: log10|det| {v.lm / 2.302585:.2f} [{time.time() - t0:.0f} s]", flush=True)
        return out
    zs = [z0 - h, z0 + h, z0] if opt("real") else [z0 - h, z0 + 1j * h, z0]
    fs = f(zs)
    f0 = max(abs(v) for v in fs)
    dz = 1.0
    for _ in range(int(opt("iters", "12"))):
        (a, b, c), (fa, fb, fc) = zs[-3:], (v / f0 for v in fs[-3:])
        d1, d2 = (fc - fb) / (c - b), (fb - fa) / (b - a)
        q2 = (d1 - d2) / (c - a)
        q1 = d1 + q2 * (c - b)
        r = (q1 * q1 - 4 * fc * q2) ** 0.5
        dz = -2 * fc / max(q1 + r, q1 - r, key=abs)
        dz *= min(1.0, 0.3 / max(abs(dz), 1e-300))
        zs.append(c + dz)
        fs += f([c + dz])
        if abs(dz) < float(opt("tol", "1e-9")) or fs[-1] == 0:
            break
    z = zs[-1]
    print(f"M {M} xi1 {gm.xi1} {gm.parity}: lam {z.real:.10f} {z.imag:+.10f}i, last step {abs(dz):.1e}, |det S| {abs(fs[-1]) / f0:.1e} "
          f"of its size at the start [{time.time() - t0:.0f} s]")
    if opt("out"):
        with open(opt("out"), "w") as fh:
            json.dump(dict(M=M, parity=gm.parity, xi1=gm.xi1, omega=gm.g.w, lam=[z.real, z.imag], last_step=abs(dz),
                           det_ratio=abs(fs[-1]) / f0, ok=bool(abs(dz) < 1e-6), prec=gm.prec, p=gm.p,
                           hist=[[w.real, w.imag] for w in zs]), fh)
    return 0 if abs(dz) < 1e-6 else 1


def detcmd(M):
    """log |det S| and arg det S at the points RE,IM;RE,IM (the sensitivity of a root: --dA=1e-12 shifts the profile's A)"""
    import json
    gm = make(M)
    out = []
    for ls in sys.argv[3].split(";"):
        lam = complex(*(float(v) for v in ls.split(",")))
        t = time.time()
        v = gm.factors([lam])[0][0]
        out.append(dict(lam=[lam.real, lam.imag], lm=v.lm, ph=v.ph, dA=opt("dA"), sec=time.time() - t))
        print(f"M {M} lam {lam}: log10 |det S| {v.lm / 2.302585:.4f}, arg {v.ph:.6f} dA {opt('dA')} [{time.time() - t:.0f} s]", flush=True)
    if opt("out"):
        with open(opt("out"), "w") as fh:
            json.dump(dict(M=M, parity=gm.parity, xi1=gm.xi1, prec=gm.prec, p=gm.p, evals=out), fh)
    return 0


def slope(a0, da, rho_res="5e-59"):
    """d lam / dA of a root from three `det` evaluations: A0's file (det at the root and at root + eta) and dA's file (det at
    the root, A shifted by dA): dlam = -(det(A + dA) - det(A)) / (det'(lam) dA), det' from the finite difference"""
    import cmath
    import json
    with open(a0) as fh:
        e0 = json.load(fh)["evals"]
    with open(da) as fh:
        e1 = json.load(fh)["evals"]
    f = lambda e: cmath.exp(complex(e["lm"], e["ph"]))
    d0, d1, dd = f(e0[0]), f(e0[1]), f(e1[0])
    eta = complex(*e0[1]["lam"]) - complex(*e0[0]["lam"])
    dA = float(e1[0]["dA"])
    dprime = (d1 - d0) / eta
    sl = -(dd - d0) / dprime / dA
    print(f"dlam/dA = {sl.real:.3e} {sl.imag:+.3e}i  (|.| {abs(sl):.3e}); with dA {dA:g}: dlam {abs(sl) * dA:.2e}; "
          f"A's error {rho_res} -> lam {abs(sl) * float(rho_res):.1e}; A rounded to float64 (ulp 4.4e-16) -> lam {abs(sl) * 4.4e-16:.1e}")
    return 0


def stages(files):
    """the table of #1326 item 2 from `smeas` --out files: the first is the reference, the others are its variants (x or the
    start data rounded to float64, fewer bits); the change of S entries against the reference, and each file's sizes"""
    import json
    import mpmath as mpm
    mpm.mp.dps = 50

    def load(f):
        with open(f) as fh:
            r = json.load(fh)[0]
        n = int(len(r["Y"]) ** 0.5)
        return r, [[mpm.mpc(mpm.mpf(r["Y"][i * n + j][0]), mpm.mpf(r["Y"][i * n + j][1])) for j in range(n)] for i in range(n)]
    ref, Yr = load(files[0])
    n = len(Yr)
    mx = max(abs(Yr[i][j]) for i in range(n) for j in range(n))
    print("file | M lam | bits | x as double | start as double | max|Y| on the path | max|A| | max|J| | max|S| | sigma_1 | sigma_5 | "
          "sigma_6 | dS/max|S| | dS entrywise | double S off by")
    for f in files:
        r, Y = load(f)
        d = max(abs(Y[i][j] - Yr[i][j]) for i in range(n) for j in range(n)) / mx
        de = max(abs(Y[i][j] - Yr[i][j]) / abs(Yr[i][j]) for i in range(n) for j in range(n))
        sv = r["sv_all"]
        print(f"{os.path.basename(f)} | {r['M']} {r['lam'][0]:g} | {r['prec']} | {r['xdouble']} | {r['round_start']} | "
              f"1e{r['ymax_log10']:.1f} | {r['maxA']:.1e} | {r['maxJ']:.1e} | {r['maxY']:.1e} | {sv[0]:.1e} | {sv[-2]:.1e} | "
              f"{sv[-1]:.1e} | {float(d):.1e} | {float(de):.1e} | {r['err_double_S']:.1e}")
    return 0


def rows(path, files):
    """add the rows of these --out files to data/growth_count.csv (a row of the same source is replaced), in the
    order growth_count.table sorts them:  python3 growth_mp.py rows data/growth_count.csv FILE.json [...]"""
    import csv
    import tempfile
    import growth_count as G
    with tempfile.TemporaryDirectory() as td:
        tmp = os.path.join(td, "new.csv")
        G.table(tmp, files)
        with open(tmp) as fh:
            new = list(csv.DictReader(fh))
    with open(path) as fh:
        old = list(csv.DictReader(fh))
    src = {r["source"] for r in new}
    allr = [r for r in old if r["source"] not in src] + new
    allr.sort(key=lambda r: (r["what"], int(r["M"]), r["parity"] == "even", float(r["xi1"]), r.get("plant", ""), r["source"]))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, G.COLS, restval="", lineterminator="\n")
        w.writeheader()
        w.writerows(allr)
    print(f"{path}: {len(allr)} rows ({len(new)} added or replaced)")
    return 0


def main():
    import numpy as np
    import growth_count as G
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "slope":
        return slope(sys.argv[2], sys.argv[3])
    if cmd == "stages":
        return stages(sys.argv[2:])
    if cmd == "rows":
        return rows(sys.argv[2], sys.argv[3:])
    if cmd == "det":
        return detcmd(int(sys.argv[2]))
    if cmd == "smeas":
        return smeas(int(sys.argv[2]))
    if cmd in ("check", "count", "root"):
        return {"check": check, "count": count, "root": root}[cmd](int(sys.argv[2]))
    if len(sys.argv) < 3 or sys.argv[1] not in ("compare",):
        sys.exit(__doc__)
    M = int(sys.argv[2])
    ctx.prec = int(opt("prec", "128"))
    x = [float(v) for v in opt("x").split(",")] if opt("x") else G.zero_x(M)
    parity = opt("parity", "odd")
    lam = complex(*(float(v) for v in opt("lam", "0.6,0.3").split(",")))
    g = G.Growth(x, M, 0.2, parity=parity)
    p = int(opt("p", "40"))
    mj = MPJets(M, [repr(v) for v in x], g.nus, parity)
    cols = identity_cols(g.nus, acb(lam.real, lam.imag))
    t = time.time()
    flat, st = mj.jumps_D(cols, "0.2", p=p)
    print(f"mp: {time.time() - t:.1f} s {st}", flush=True)
    K = len(cols)
    ref = g.lateral([lam] * K, [np.eye(g.nb)[:, c] for c in range(K)])
    mine = np.array([[complex(mj.D_at(flat, c, K, nu).real, mj.D_at(flat, c, K, nu).imag) for nu in g.nus] for c in range(K)])
    err = np.abs(mine - ref).max() / np.abs(ref).max()
    print(f"M {M} {parity} lam {lam}: max |mp - double| / max |double| = {err:.2e}, max|D| {np.abs(ref).max():.2e}")
    return 0 if err < 1e-6 else 1


if __name__ == "__main__":
    sys.exit(main())
