#!/usr/bin/env python3
"""Multiprecision lateral jets of the D = infinity inner problem's first-order perturbations (python-flint acb), for
growth_count.py at a zero where float64 cannot hold S (#1326).

The same equations, start series, ray, arc and jump as first_order_jet.JetModel (value component and one first-order
response per perturbation column, e^{lam tau} with the profile vector v), with a Taylor-series stepper in place of DOP853,
as solver/inner_stokes/inner_mp.py does for the background alone. The convolutions over harmonics are acb_mat products
(Toeplitz blocks of the background fields times the stacked coefficients of all perturbation columns), so one stepper
integrates the background and every column together.

    python3 growth_mp.py compare M [--x=A,w/w0,...] [--lam=re,im] [--prec=128] [--p=40]
        D+ of the identity columns at xi1, here against first_order_jet's (double) at the same x and lam
    python3 growth_mp.py table M --x=... [--lam=0,1] [--prec=256] ...
        the measure of #1326 item 2: S's entries, its singular values, and the amplification of each stage

--mutate=conv drops [C S] from the perturbation's y equation (compare must then fail, exit 1).

    from growth_mp import MPJets
"""
import math
import os
import sys
import time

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
        Y0, Y1 = self.series(r0 * u, cols, J=int(1.2 / (2 * float(r0.real) ** 2)) + 40)
        t1 = time.time()
        r1a = acb(r1)
        Y0, Y1, n1 = self.advance(r0 * u, r1a * u, Y0, Y1, lams, p, tol)
        nseg = max(1, int(math.ceil(float(phi) / ARC_DT)))
        steps, t = n1, phi
        for kseg in range(nseg):
            tn = phi * (nseg - kseg - 1) / nseg
            xb = r1a * acb(0, tn).exp() if kseg < nseg - 1 else r1a
            Y0, Y1, nk = self.advance(r1a * acb(0, t).exp(), xb, Y0, Y1, lams, p, tol)
            steps, t = steps + nk, tn
        self.stats.update(steps=steps, sec_series=t1 - t0, sec_total=time.time() - t0)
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


def main():
    import numpy as np
    import growth_count as G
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
