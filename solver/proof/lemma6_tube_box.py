#!/usr/bin/env python3
"""Lemma S's tube over a box of parameters, without the wrapping of the series recursion (#364).

Lemma S (lemma6_sector_M.py) gives a ball of radius rho = 4F/(1 - lip0) around the truncated series Y_N in the weighted
norm, F = max_j w_j |res_j|, res_j the residual of Y_N: sums of |coefficients| of the residual numerators from their first
nonzero order. Over a parameter box x +- b the ball arithmetic of that script wraps: the coefficients of the series are
balls of radius ~ b |d d_j / d x|, the residual is a sum of products of them that cancels below order N, and the radii do not
cancel (rho = 2e28 b, while at points of the box rho = 1.4e15 b to 2.0e15 b).

Here every series coefficient, polynomial in z and residual numerator is a Taylor model in the box variables delta_i, |delta_i|
<= b: a polynomial of total degree <= K in delta with ball coefficients (exact, so the cancellation is kept), and one remainder
radius for the rest (bounded with sums of absolute values, which is where wrapping can still enter, at order b^(K+1)). The
coefficients of the series and of the residual are polynomials in x (the recursion only divides by integers), so this is a
proved enclosure. The weighted residual over the box is then

    F(p) <= F0 + b F1 + b^2 F2 + F_rem,  F_d = the sum of |Taylor coefficients of degree d| in the same weighted sums,

and rho(p) <= rho_box := 4 F_box / (1 - lip0_box). The weights, exponents k_j, N and the vanishing orders are those of lemma S at
the box centre. Then the contraction over the box (Lipschitz matrix with the box balls and the ball of radius rho_box, in the
centre's weights) and F_box + lip rho_box < rho_box are checked, which is lemma S's statement on the box with the tube rho_box
(every parameter of the box has its fixed point in the ball: ||eta||_w <= rho_box, eta_j <= (rho_box / w_j) |z|^k_j).

    python3 lemma6_tube_box.py tube  --M=3 [--rp=0.110] [--k=12] [--box=1e-9] [--K=2] [--npts=24] [--json=f.json]
        the tube over the box, and lemma S's own rho at the corners and interior points of the box (exit 1 if one exceeds it)
    python3 lemma6_tube_box.py tube --M=1 --box=2e-6 --vs=b5_path_review_lemmaS.json     the M = 1 control: mine against the constants of B1_path_review.md
    python3 lemma6_tube_box.py check --M=3 [--box=1e-9]     the Taylor models against point runs: every residual coefficient at
                                                             sampled points lies in its model (exit 0/1)
    python3 lemma6_tube_box.py orders --M=3 [--box=1e-9]    which orders carry F, the box ball's wrapping and the real derivative
    python3 lemma6_tube_box.py tubes --M=3 --boxes=1e-12,1e-10,1e-9,1e-8,1e-7 [--json=f.json] [--csv=data/j1_tube_box_M3.csv]
        rho_box for several b (the stored table: --K=3, boxes 1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6)
    python3 lemma6_tube_box.py zero --M=3 [--box=1e-9]      is Theorem A(M)'s certified zero inside x +- b? (exit 1 if not: --box=3e-10)
    --mutate=jet    one derivative term dropped (d a / d B3, at M = 1 d a / d wf, times b_0 in every scalar product of the series recursion)
    --mutate=half   the first-degree sums halved
    --corners=0     the first-degree part as the sum of |d/dx_i| b (looser); default: the largest value over the corners of the box
    --mutate=series one coefficient of the top harmonic's series off by a relative 1e-6 (lemma S's mutation)
    Every mutation must make `tube` exit 1. No 80-bit longdouble: arb only.
"""
import csv
import itertools
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fixed_point as FP  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
import lemma6_sector as L6S  # noqa: E402
import lemma6_sector_M as L6  # noqa: E402
from flint import arb, acb, acb_poly, arb_poly, ctx  # noqa: E402

PREC = 320
MUT = None


def up(x):
    """exact upper bound of |x| (arb or acb) as an arb with zero radius"""
    return arb(abs(x).upper())


# ======================================================================================================================
# Taylor models in delta_1..delta_n, |delta_i| <= b: a dict monomial index -> coefficient, and a remainder radius
# ======================================================================================================================
class Ctx:
    K = 2
    n = 0
    b = arb(0)
    mons = []
    idx = {}
    deg = []
    pair = {}
    bpow = []
    units = []

    @classmethod
    def setup(cls, n, K, b):
        cls.n, cls.K, cls.b = n, K, arb(b)
        cls.mons = [m for d in range(K + 1) for m in sorted(t for t in itertools.product(range(d + 1), repeat=n) if sum(t) == d)]
        cls.idx = {m: i for i, m in enumerate(cls.mons)}
        cls.deg = [sum(m) for m in cls.mons]
        cls.pair = {}
        for i, a in enumerate(cls.mons):
            for j, c in enumerate(cls.mons):
                s = tuple(x + y for x, y in zip(a, c))
                if sum(s) <= K:
                    cls.pair[(i, j)] = cls.idx[s]
        cls.bpow = [cls.b ** d for d in range(2 * K + 2)]
        cls.units = [cls.idx[tuple(1 if t == i else 0 for t in range(n))] for i in range(n)] if K >= 1 else []


class TM:
    """sum_alpha c_alpha delta^alpha (|alpha| <= K) + a remainder of modulus <= r (a complex ball with a real radius)"""
    __slots__ = ("c", "r", "_abs")

    def __init__(self, c, r=None):
        self.c, self.r, self._abs = c, (arb(0) if r is None else r), None

    @staticmethod
    def const(v):
        return TM({0: acb(v)})

    def absdeg(self):
        if self._abs is None:
            a = [arb(0)] * (Ctx.K + 1)
            for i, v in self.c.items():
                a[Ctx.deg[i]] = a[Ctx.deg[i]] + up(v)
            self._abs = a
        return self._abs

    def boxabs(self):
        """upper bound of |polynomial part| over the box"""
        a = self.absdeg()
        s = arb(0)
        for d in range(Ctx.K + 1):
            s = s + Ctx.bpow[d] * a[d]
        return arb(s.upper())

    def __add__(self, o):
        c = dict(self.c)
        for i, v in o.c.items():
            c[i] = c[i] + v if i in c else v
        return TM(c, arb((self.r + o.r).upper()))

    def __sub__(self, o):
        c = dict(self.c)
        for i, v in o.c.items():
            c[i] = c[i] - v if i in c else -v
        return TM(c, arb((self.r + o.r).upper()))

    def smul(self, s):
        s = acb(s)
        return TM({i: v * s for i, v in self.c.items()}, arb((self.r * up(s)).upper()))

    def __mul__(self, o):
        if not isinstance(o, TM):
            return self.smul(o)
        c = {}
        pair = Ctx.pair
        for i, ai in self.c.items():
            for j, bj in o.c.items():
                k = pair.get((i, j))
                if k is not None:
                    if MUT == "jet" and k == Ctx.units[min(MUT_PAR, Ctx.n - 1)] and (i == 0 or j == 0):
                        continue
                    t = ai * bj
                    c[k] = c[k] + t if k in c else t
        da, db = self.absdeg(), o.absdeg()
        tail = arb(0)
        for d1 in range(Ctx.K + 1):
            for d2 in range(Ctx.K + 1):
                if d1 + d2 > Ctx.K:
                    tail = tail + Ctx.bpow[d1 + d2] * da[d1] * db[d2]
        ba, bb = self.boxabs(), o.boxabs()
        r = tail + self.r * bb + ba * o.r + self.r * o.r
        return TM(c, arb(r.upper()))

    def __truediv__(self, n):
        return self.smul(acb(1) / n)

    __rmul__ = __mul__


def tm_var(i, x):
    """the parameter x_i + delta_i"""
    c = {0: acb(x)}
    if Ctx.K >= 1:
        c[Ctx.units[i]] = acb(1)
    return TM(c)


# ======================================================================================================================
# polynomials in z whose coefficients are Taylor models: mon[idx] an acb_poly, rem an arb_poly of nonnegative radii
# ======================================================================================================================
def absp(p):
    return arb_poly([up(c) for c in p.coeffs()])


class PT:
    __slots__ = ("mon", "r", "_abs")

    def __init__(self, mon, r=None):
        self.mon, self.r, self._abs = mon, (arb_poly([0]) if r is None else r), None

    def absdeg(self):
        if self._abs is None:
            a = [arb_poly([0]) for _ in range(Ctx.K + 1)]
            for i, p in self.mon.items():
                a[Ctx.deg[i]] = a[Ctx.deg[i]] + absp(p)
            self._abs = a
        return self._abs

    def boxabs(self):
        a = self.absdeg()
        s = arb_poly([0])
        for d in range(Ctx.K + 1):
            s = s + a[d] * Ctx.bpow[d]
        return s

    def __add__(self, o):
        m = dict(self.mon)
        for i, p in o.mon.items():
            m[i] = m[i] + p if i in m else p
        return PT(m, self.r + o.r)

    def __sub__(self, o):
        m = dict(self.mon)
        for i, p in o.mon.items():
            m[i] = m[i] - p if i in m else -p
        return PT(m, self.r + o.r)

    def smul(self, s):
        s = acb(s)
        u = up(s)
        return PT({i: p * s for i, p in self.mon.items()}, self.r * u)

    def __mul__(self, o):
        if not isinstance(o, PT):
            return self.smul(o)
        m = {}
        pair = Ctx.pair
        for i, ai in self.mon.items():
            for j, bj in o.mon.items():
                k = pair.get((i, j))
                if k is not None:
                    t = ai * bj
                    m[k] = m[k] + t if k in m else t
        da, db = self.absdeg(), o.absdeg()
        tail = arb_poly([0])
        for d1 in range(Ctx.K + 1):
            for d2 in range(Ctx.K + 1):
                if d1 + d2 > Ctx.K:
                    tail = tail + (da[d1] * db[d2]) * Ctx.bpow[d1 + d2]
        r = tail + self.r * o.boxabs() + self.boxabs() * o.r + self.r * o.r
        return PT(m, r)

    def shift(self, n):
        return PT({i: p.left_shift(n) for i, p in self.mon.items()}, self.r.left_shift(n))

    def derivative(self):
        return PT({i: p.derivative() for i, p in self.mon.items()}, self.r.derivative())

    __rmul__ = __mul__


def pt_from(tms, N):
    """z-polynomial sum_j tms[j] z^j (j < N) from scalar Taylor models"""
    idxs = set()
    for t in tms[:N]:
        idxs |= set(t.c)
    mon = {i: acb_poly([t.c.get(i, acb(0)) for t in tms[:N]]) for i in idxs}
    return PT(mon, arb_poly([t.r for t in tms[:N]]))


def pt_const(t):
    return PT({i: acb_poly([v]) for i, v in t.c.items()}, arb_poly([t.r]))


# ======================================================================================================================
# the series recursion and the residual numerators, over Taylor models
# ======================================================================================================================
def series_tm(x, M, J):
    """series_jet_M with Taylor models: d[j][mu], s[j][mu], g[j][nu] for j < J (x: the M + 1 centre values)"""
    I = acb(0, 1)
    w = tm_var(1, x[1]) * FPM.W0()
    Aj = tm_var(0, x[0])
    Fh = {1: Aj * (-I / 2), -1: Aj * (I / 2)}
    for i, nu in enumerate(range(3, M + 1, 2)):
        B, C = tm_var(2 + 2 * i, x[2 + 2 * i]), tm_var(3 + 2 * i, x[3 + 2 * i])
        Fh[nu] = B * (-I / 2) + C * acb(0.5)
        Fh[-nu] = B * (I / 2) + C * acb(0.5)
    odd = [mu for mu in range(-M, M + 1) if mu % 2]
    even = [nu for nu in range(-(M + 1), M + 2) if nu % 2 == 0]
    Z = TM({})

    def mul(Ad, Bd, keep):
        out = {kk: Z for kk in keep}
        for i, ai in Ad.items():
            for j, bj in Bd.items():
                if i + j in out:
                    out[i + j] = out[i + j] + ai * bj
        return out
    d = [{mu: Fh[mu] * 2 for mu in odd}]
    s, g = [], [{nu: TM.const(1 if nu == 0 else 0) for nu in even}]
    e = [{nu: Z for nu in even}]
    ce = [{nu: Z for nu in even}]
    for j in range(J):
        sj = {mu: d[j][mu] * (2 * j + 1) + d[j][mu] * w * (I * mu) for mu in odd}
        for i in range(1, j + 1):
            t = mul(g[i], s[j - i], odd)
            for mu in odd:
                sj[mu] = sj[mu] - t[mu]
        s.append(sj)
        m = j + 1
        em = {nu: Z for nu in even}
        for i in range(m):
            t = mul(d[i], d[m - 1 - i], even)
            for nu in even:
                em[nu] = em[nu] + t[nu] / 2
        e.append(em)
        cm = {nu: Z for nu in even}
        for i in range(m):
            t = mul(g[i], e[m - i], even)
            for nu in even:
                cm[nu] = cm[nu] + t[nu]
        ce.append(cm)
        g.append({nu: cm[nu] / (2 * m) for nu in even})
        num = {mu: s[j][mu] * (2 * j + 2) + s[j][mu] * w * (I * mu) for mu in odd}
        for i in range(1, j + 2):
            t = mul(g[i], d[j + 1 - i], odd)
            for mu in odd:
                num[mu] = num[mu] - t[mu] * (2 * (j + 1 - i))
        for mm in range(1, j + 2):
            t = mul(ce[mm], d[j + 1 - mm], odd)
            for mu in odd:
                num[mu] = num[mu] - t[mu]
        d.append({mu: num[mu] / (2 * j + 2) for mu in odd})
    return odd, even, d, s, g, w


def residual_tm(M, x, N, mutate=None):
    """the residual numerators Np, Nv, Nc (dicts of PT) of the truncated series Y_N over the box, as FP.residual_numerators"""
    odd, even, d, s, g, w = series_tm(x, M, N)
    P = {mu: pt_from([d[j][mu] for j in range(N)], N) for mu in odd}
    Q = {mu: pt_from([s[j][mu] for j in range(N)], N) for mu in odd}
    C = {nu: pt_from([g[j][nu] for j in range(N)], N) for nu in even}
    if mutate == "series":
        top = M
        cs = dict(P[top].mon)
        p0 = cs[0].coeffs()
        p0[5] = p0[5] * (1 + acb("1e-6"))
        cs[0] = acb_poly(p0)
        P[top] = PT(cs, P[top].r)
    I = acb(0, 1)
    X = PT({0: acb_poly([0, 1])})
    one = PT({0: acb_poly([1])})
    sm = {mu: pt_const(w * (I * mu)) for mu in odd}

    def pconv(Ad, Bd, keep):
        out = {}
        for i, a in Ad.items():
            for j, b in Bd.items():
                if i + j in keep:
                    t = a * b
                    out[i + j] = t if (i + j) not in out else out[i + j] + t
        return out
    V = {mu: Q[mu] - (one + sm[mu]) * P[mu] for mu in odd}
    Cm1 = {nu: (C[nu] - one if nu == 0 else C[nu]) for nu in even}
    CQ = pconv(Cm1, Q, set(odd))
    Wd = {mu: V[mu] + CQ[mu] for mu in odd}
    CW = pconv(Cm1, Wd, set(odd))
    Eh = {k: v * 0.5 for k, v in pconv(P, P, set(even)).items()}
    CE = pconv(C, Eh, set(even))
    CEP = pconv(CE, P, set(odd))
    Np = {mu: V[mu] + CQ[mu] - (X * P[mu].derivative()) * 2 for mu in odd}
    Nv = {mu: V[mu] + CQ[mu] + CW[mu] + X * ((one * -2 - sm[mu]) * Q[mu] - (one + sm[mu]) * Wd[mu] + CEP[mu])
          - (X * X * V[mu].derivative()) * 2 for mu in odd}
    Nc = {nu: CE[nu] * 0.5 - C[nu].derivative() for nu in even}
    return Np, Nv, Nc, (odd, even)


# ======================================================================================================================
# the bounds
# ======================================================================================================================
def coef_bounds(pt, k):
    """per degree d the sum of |coefficients of delta^alpha, |alpha| = d| of z^k, and the remainder radius of z^k (arb upper)"""
    a = pt.absdeg()
    cs = [a[d].coeffs() for d in range(Ctx.K + 1)]
    rc = pt.r.coeffs()
    degs = [arb(c[k].upper()) if k < len(c) else arb(0) for c in cs]
    rem = arb(rc[k].upper()) if k < len(rc) else arb(0)
    return degs, rem


def lin_orders(pt, kmin):
    """per order k >= kmin: the centre coefficient and the first-degree coefficients (one per parameter), as acb"""
    cs0 = pt.mon[0].coeffs() if 0 in pt.mon else []
    lins = [pt.mon[u].coeffs() if u in pt.mon else [] for u in Ctx.units]
    L = max(len(pt.r.coeffs()), len(cs0), max((len(l) for l in lins), default=0))
    out = []
    for k in range(kmin, L):
        c0 = cs0[k] if k < len(cs0) else acb(0)
        g = [l[k] if k < len(l) else acb(0) for l in lins]
        out.append((k, c0, g))
    return out


def corner_max(pt, kmin, shift, scale, R, kind, kwj, wj, half=False):
    """w_j * max over the sign vectors s of sum_k a_k |c_k0 + b sum_i s_i g_k,i| : the first-degree model's largest weighted
    residual over the box (a convex function of delta, so its maximum is at a corner); a_k is the weight of order k in
    FP.intbound (linear in the coefficient)"""
    rows = lin_orders(pt, kmin)
    ak = [wj * FP.intbound(FP.Maj(arb(scale) * R ** int(k - kmin), kmin - shift), kind, kwj) for k, _, _ in rows]
    best = arb(0)
    h = acb(0.5 if half else 1)
    for sg in itertools.product((-1, 1), repeat=Ctx.n):
        tot = arb(0)
        for a, (k, c0, g) in zip(ak, rows):
            v = c0
            for si, gi in zip(sg, g):
                v = v + gi * (si * h) * Ctx.b
            tot = tot + a * up(v)
        if tot > best:
            best = arb(tot.upper())
    return best


def maj_parts(pt, kmin, shift, scale, R):
    """the majorants (Maj objects: K, q) of the centre, degree-1, degree-2, ... and remainder parts of the tail of pt from
    order kmin: |p(t)|/t^shift * scale <= K |t|^(kmin - shift) on |t| <= R"""
    L = max(len(pt.r.coeffs()), max(len(a.coeffs()) for a in pt.absdeg()))
    parts = [arb(0) for _ in range(Ctx.K + 2)]       # centre, degree 1.. K (coefficient sums, no b), remainder
    for k in range(kmin, L):
        degs, rem = coef_bounds(pt, k)
        for d in range(Ctx.K + 1):
            parts[d] = parts[d] + degs[d] * Ctx.bpow[d] * R ** int(k - kmin)
        parts[Ctx.K + 1] = parts[Ctx.K + 1] + rem * R ** int(k - kmin)
    return [FP.Maj(p * scale, kmin - shift) for p in parts]


def lower_ok(pt, kmin, R, tol=arb("1e-60")):
    """every Taylor coefficient of the orders below kmin contains 0 and is negligible (they are exactly 0 by the recursion)"""
    ok = True
    for i, p in pt.mon.items():
        for k, c in enumerate(p.coeffs()[:kmin]):
            ok &= bool(c.contains(0)) and bool(up(c) * Ctx.bpow[Ctx.deg[i]] * R ** k < tol)
    return ok


def centre_run(M, rp, k, mutate=None):
    """lemma S at the box centre (the point run whose weights, exponents, N and vanishing orders the box uses)"""
    return L6.lemma_S_M(M, rp, k, box="0", verbose=False, mutate="series" if mutate == "series" else None)


def box_tube(M, rp, k, bstr, K=2, mutate=None, verbose=True, c0=None, corners=True):
    """rho_box over x +- b (all M + 1 parameters), and the checks of lemma S's statement on the box"""
    global MUT
    ctx.prec = PREC
    t0 = time.time()
    if c0 is None:
        c0 = centre_run(M, rp, k, mutate)
    centre_ok = bool(c0["ok"])
    x = FPM.ZEROS[M]
    xs = [acb(v) for v in x]
    N, kmins, wts, comps, kw = c0["N"], c0["kmins"], c0["wts"], c0["comps"], c0["kw"]
    Ctx.setup(M + 1, K, arb(bstr))
    MUT = "jet" if mutate == "jet" else None
    Rp = arb(rp) ** 2
    a_eff = arb((arb(2).sqrt() / 4 - k * Rp / 2).lower())
    Np, Nv, Nc, (odd, even) = residual_tm(M, xs, N, mutate)
    MUT = None
    R = c0["R"]
    FP.Maj.R = R
    # the majorants of the tails, per part
    parts, lows, src = {}, [], {}
    it = iter(kmins)
    for mu in odd:
        km = next(it)
        parts[("p", mu)] = maj_parts(Np[mu], km, 1, arb(0.5), R); lows.append(lower_ok(Np[mu], km, R))
        src[("p", mu)] = (Np[mu], km, 1, 0.5)
        km = next(it)
        parts[("v", mu)] = maj_parts(Nv[mu], km, 2, arb(0.5), R); lows.append(lower_ok(Nv[mu], km, R))
        src[("v", mu)] = (Nv[mu], km, 2, 0.5)
    for nu in even:
        km = next(it)
        parts[("c", nu)] = maj_parts(Nc[nu], km, 0, arb(1), R); lows.append(lower_ok(Nc[nu], km, R))
        src[("c", nu)] = (Nc[nu], km, 0, 1.0)
    half = mutate == "half"
    with FPM.rate(a_eff, L6S.intbound_strict):
        Fj, lin = {}, {}
        for i, cp in enumerate(comps):
            kind = "fast" if cp[0] == "v" else "slow"
            Fj[cp] = [arb(wts[i]) * FP.intbound(m, kind, kw[cp]) for m in parts[cp]]   # centre, d1.., remainder
            pt, km, sh, sc = src[cp]
            # the first-degree part: the largest weighted sum of |c_k0 + b g_k . s| over the corners s (<= centre + b sum_i |g_i|)
            lin[cp] = corner_max(pt, km, sh, sc, R, kind, kw[cp], arb(wts[i]), half) if corners else (Fj[cp][0] + Fj[cp][1])
            if half and not corners:
                lin[cp] = Fj[cp][0] + Fj[cp][1] / 2
            if corners:
                Fj[cp][1] = arb(max(lin[cp] - Fj[cp][0], arb(0)).upper())
        tot = {cp: arb((lin[cp] + sum((v for v in Fj[cp][2:]), arb(0))).upper()) for cp in comps}
        jstar = max(comps, key=lambda cp: float(tot[cp].upper()))
        Fbox = arb(max(t.upper() for t in tot.values()))
        # the Lipschitz matrix over the box (balls of the plain recursion, wide but only entering through |.|) in the centre's weights
        FP.Maj.BOX = True
        xb = L6.xs_of(M, bstr)
        sa, Nb, P, Q, C, Rb = FPM.setup_M(xb, M, rp, PREC, N)
        Lb, _, _, _ = FPM.lipschitz_M(sa, P, Q, C, k, arb("1e-20"), wts)
        lip0 = FPM.wnorm(Lb, wts)
        rho = 4 * Fbox / (1 - lip0) if lip0 < 1 else arb(1)
        Lb, _, _, _ = FPM.lipschitz_M(sa, P, Q, C, k, rho, wts)
        FP.Maj.BOX = False
        lip = FPM.wnorm(Lb, wts)
    selfmap = Fbox + lip * rho
    ok = bool(lip < 1) and bool(selfmap < rho) and all(lows) and centre_ok
    # the decomposition at the maximizing component, in rho units: 4 / (1 - lip0) per unit of F
    fac = 4 / (1 - lip0)
    b = Ctx.b
    dec = [fac * v for v in Fj[jstar]]
    out = dict(M=M, rp=rp, k=k, box=bstr, K=K, N=N, ok=ok, corners=corners, centre_ok=centre_ok, lows_ok=all(lows), lip=lip, lip0=lip0, F=Fbox,
               rho=rho, selfmap=selfmap, jstar=jstar, rho_centre=c0["rho"], F_centre=c0["F"], dec=dec, b=b, wts=wts, comps=comps,
               kw=kw, c0=c0, sec=time.time() - t0, tot=tot, Fj=Fj, mutate=mutate)
    # R1, R2: coefficients of b and b^2 in rho_box (maximizing component): R1 = dec[1]/b etc.; remainder in the last slot
    out["R1"] = dec[1] / b if K >= 1 else arb(0)
    out["R2"] = (dec[2] / (b * b) if K >= 2 else arb(0))
    out["Rrem"] = dec[-1]
    if verbose:
        print(f"M = {M}, rp = {rp}, k = {k}, box +-{bstr}, K = {K}: N = {N}, {out['sec']:.1f} s")
        print(f"  centre: rho {float(c0['rho'].upper()):.6g}   box: lip0 {float(lip0.upper()):.6f}, lip(rho_box) {float(lip.upper()):.6f}, "
              f"F_box {float(Fbox.upper()):.4g}")
        print(f"  rho_box = {float(rho.upper()):.6g} = centre {float(dec[0].upper()):.4g} + b R1 {float((dec[1] if K >= 1 else arb(0)).upper()):.4g}"
              f" + b^2 R2 {float((dec[2] if K >= 2 else arb(0)).upper()):.4g} + remainder {float(dec[-1].upper()):.4g}   (component {jstar})")
        print(f"  R1 = {float(out['R1'].upper()):.5g}, R2 = {float(out['R2'].upper()):.5g}; lemma S on the box with this tube: "
              f"lip < 1 {bool(lip < 1)}, F + lip rho < rho {bool(selfmap < rho)}, lower orders {all(lows)}, centre ok {centre_ok} => ok {ok}")
    return out


def decimal(x, d, n=60):
    """x + d as a decimal string (arb parse of x, exact shift)"""
    return (arb(x) + d).str(n, radius=False)


def sample_points(M, x, b, n, seed):
    """all 2^(M+1) corners of the box, then random interior points: lists of shifts as arb"""
    random.seed(seed)
    pts = []
    for sg in itertools.product((-1, 1), repeat=M + 1):
        pts.append([arb(s) * b for s in sg])
    while len(pts) < n:
        pts.append([arb(random.uniform(-1, 1)) * b for _ in range(M + 1)])
    return pts[:n]


def lemma_S_at(M, rp, k, x, delta, N):
    """lemma S's own run (FPM.run_M, as lemma6_sector_M.lemma_S_M at a point) at x + delta with the truncation order N of the centre:
    the weighted residual of the same polynomial Y_N, the thing the box bound is about (at a point the optimal truncation of
    lemma S can pick another N, which is another polynomial and another rho)"""
    ctx.prec = PREC
    Rp = arb(rp) ** 2
    a_eff = arb((arb(2).sqrt() / 4 - k * Rp / 2).lower())
    FP.Maj.BOX = False
    xs = [acb(decimal(v, dl)) for v, dl in zip(x, delta)]
    o = FPM.run_M(xs, M, rp, verbose=False, a_in=a_eff, intbound=L6S.intbound_strict, k_in=k, sym=True, N_in=N)
    o["ok"] = bool(o["ok"])
    return o


def cmd_tube(opts):
    M = int(opts.get("M", "3"))
    rp = opts.get("rp", "0.110" if M == 3 else "0.141")
    k = int(opts.get("k", "12"))
    bstr = opts.get("box", "1e-9")
    K = int(opts.get("K", "2"))
    mutate = opts.get("mutate")
    npts = int(opts.get("npts", "24"))
    out = box_tube(M, rp, k, bstr, K, mutate, corners=opts.get("corners", "1") != "0")
    b = out["b"]
    x = list(FPM.ZEROS[M])
    pts = sample_points(M, x, b, npts, int(opts.get("seed", "7")))
    rows, worst = [], 0.0
    ok = out["ok"]
    for dl in pts:
        o = lemma_S_at(M, rp, k, x, dl, out["N"])
        rp_ = o["rho"]
        good = bool(o["ok"]) and bool(rp_ <= out["rho"])
        rows.append(dict(delta=[float(d.mid()) for d in dl], rho=float(rp_.upper()), ok_pt=bool(o["ok"]), below=bool(rp_ <= out["rho"])))
        worst = max(worst, float(rp_.upper()))
        ok &= good
    print(f"  lemma S's own rho at {len(pts)} points of the box ({sum(1 for r in rows if abs(max(abs(d) for d in r['delta'])) >= 0.999 * float(b.mid()))} corners): "
          f"largest {worst:.6g}, smallest {min(r['rho'] for r in rows):.6g}; rho_box {float(out['rho'].upper()):.6g}; "
          f"all below rho_box: {all(r['below'] for r in rows)}, all lemma S ok: {all(r['ok_pt'] for r in rows)}")
    ratio = float(out["rho"].upper()) / worst
    if "vs" in opts:
        # the constants of an earlier lemma S over a box (b5_path_review_lemmaS.json: eta_j <= coefficient |z|^exponent, complex box)
        ref = json.load(open(opts["vs"]))
        print(f"  against {os.path.basename(opts['vs'])} (box {ref['box']}, N {ref['N']}, lip {ref['lip']:.4f}); eta_j <= coefficient |z|^e: mine / stored")
        for i, cp in enumerate(out["comps"]):
            man, e, ex = ref["eta"][f"{cp[0]}{cp[1]:+d}"]
            theirs = arb(int(man)) * arb(2) ** int(e)
            mine = out["rho"] / arb(out["wts"][i])
            good = (ex == out["kw"][cp]) and bool(mine <= theirs)
            print(f"    {cp[0]}{cp[1]:+d}: {float(mine.upper()):.4g} / {float(theirs.upper()):.4g} = {float((mine / theirs).upper()):.3g}  exponent {out['kw'][cp]} vs {ex}")
            ok &= good
        print(f"  lip {float(out['lip'].upper()):.4f} against {ref['lip']:.4f}")
    print(f"  rho_box / largest sampled = {ratio:.4g}")
    print(f"TUBE OVER THE BOX x +- {bstr}: {ok}" + (f"   (mutation {mutate}: must be False)" if mutate else ""))
    if "json" in opts:
        rec = dict(M=M, rp=rp, k=k, box=bstr, K=K, mutate=mutate, N=out["N"], ok=bool(ok), rho_box=out["rho"].str(12), rho_centre=out["rho_centre"].str(12),
                   lip0=out["lip0"].str(10), lip=out["lip"].str(10), F_box=out["F"].str(10), R1=out["R1"].str(10), R2=out["R2"].str(10),
                   jstar=list(out["jstar"]), parts_rho=[v.str(10) for v in out["dec"]],
                   tube_factor=float((out["rho"] / out["rho_centre"]).upper()), weights=[float(w) for w in out["wts"]],
                   comps=[list(c) for c in out["comps"]], kw=[out["kw"][c] for c in out["comps"]], sampled=rows,
                   worst_sampled=worst)
        with open(opts["json"], "w") as fh:
            json.dump(rec, fh, indent=1)
    return 0 if (ok and not mutate) else (1 if not ok else 3)


def cmd_check(opts):
    """the Taylor models against point runs: at sampled points every residual coefficient lies in its model"""
    M = int(opts.get("M", "3"))
    rp = opts.get("rp", "0.110" if M == 3 else "0.141")
    k = int(opts.get("k", "12"))
    bstr = opts.get("box", "1e-9")
    K = int(opts.get("K", "2"))
    mutate = opts.get("mutate")
    ctx.prec = PREC
    c0 = centre_run(M, rp, k)
    N = c0["N"]
    x = list(FPM.ZEROS[M])
    xs = [acb(v) for v in x]
    Ctx.setup(M + 1, K, arb(bstr))
    global MUT
    MUT = "jet" if mutate == "jet" else None
    Np, Nv, Nc, (odd, even) = residual_tm(M, xs, N, mutate)
    MUT = None
    b = Ctx.b
    random.seed(11)
    bad, tot, worst_rel = 0, 0, 0.0
    maxdeg = 0
    for t in range(int(opts.get("npts", "6"))):
        dl = [arb(random.choice((-1, 1)) * random.uniform(0.3, 1.0)) * b for _ in range(M + 1)]
        xp = [acb(arb(v) + d) for v, d in zip(x, dl)]
        sa, Np_, P, Q, C, R = FPM.setup_M(xp, M, rp, PREC, N)
        Rn, Rv, Rc, _ = FP.residual_numerators(sa, P, Q, C)
        for tag, TMd, PTd in (("p", Rn, Np), ("v", Rv, Nv), ("c", Rc, Nc)):
            for mu, poly in TMd.items():
                pt = PTd[mu]
                cs = poly.coeffs()
                for kk, c in enumerate(cs):
                    val = acb(0)
                    for i, p in pt.mon.items():
                        co = p.coeffs()
                        if kk < len(co):
                            mono = Ctx.mons[i]
                            term = co[kk]
                            for tt, e in enumerate(mono):
                                if e:
                                    term = term * dl[tt] ** int(e)
                            val = val + term
                    rr = pt.r.coeffs()
                    rad = rr[kk] if kk < len(rr) else arb(0)
                    gap = abs(c - val) - rad
                    tot += 1
                    # the point run's coefficient lies in the model's ball: |c - T(delta)| <= rem (up to rounding of c)
                    if not gap <= arb("1e-50") * (1 + up(c)):
                        bad += 1
                        worst_rel = max(worst_rel, float((gap / (1 + up(c))).upper()))
    print(f"Taylor models (K = {K}, box +-{bstr}) against {opts.get('npts', '6')} point runs: {tot - bad} of {tot} residual coefficients inside; "
          f"worst excess {worst_rel:.3g}")
    ok = bad == 0
    print("CHECK PASSES" if ok else "CHECK FAILS")
    return 0 if ok else 1


def cmd_orders(opts):
    """Part 1: which orders carry F at the centre and over the box, the plain ball's wrapping, the real derivative"""
    M = int(opts.get("M", "3"))
    rp = opts.get("rp", "0.110" if M == 3 else "0.141")
    k = int(opts.get("k", "12"))
    bstr = opts.get("box", "1e-9")
    ctx.prec = PREC
    c0 = centre_run(M, rp, k)
    N = c0["N"]
    x = list(FPM.ZEROS[M])
    xs = [acb(v) for v in x]
    Ctx.setup(M + 1, 1, arb(bstr))
    Np, Nv, Nc, (odd, even) = residual_tm(M, xs, N)
    R, wts, comps, kw, kmins = c0["R"], c0["wts"], c0["comps"], c0["kw"], c0["kmins"]
    FP.Maj.R = R
    a_eff = c0["a_eff"]
    # the plain ball run over the box (lemma S's own, with the wrapping)
    FP.Maj.BOX = True
    xb = L6.xs_of(M, bstr)
    sa, Nb, Pb, Qb, Cb, Rb = FPM.setup_M(xb, M, rp, PREC, N)
    Npb, Nvb, Ncb, _ = FP.residual_numerators(sa, Pb, Qb, Cb)
    FP.Maj.BOX = False
    _, _, d, s, g, w = series_tm(xs, M, N)

    def rad(c):
        return float((c.real.rad() + c.imag.rad()))
    print(f"series coefficient d_j[+{M}], box +-{bstr}: the plain ball's radius, and the model's first-degree radius b sum_i |d d_j / d x_i|")
    print(f"{'j':>4s} {'|d_j|':>11s} {'plain radius':>13s} {'b sum|d_j,i|':>13s} {'plain / model':>14s}")
    for j in (5, 10, 20, 30, 40, N - 1):
        t = d[j][M]
        lin = float((sum((up(t.c[i]) for i in Ctx.units if i in t.c), arb(0)) * Ctx.b).upper())
        r = rad(Pb[M].coeffs()[j])
        print(f"{j:4d} {float(up(t.c[0]).upper()):11.3e} {r:13.3e} {lin:13.3e} {r / max(lin, 1e-300):14.3e}")
    idx = {cp: i for i, cp in enumerate(comps)}
    km_of = dict(zip([cp for mu in odd for cp in (("p", mu), ("v", mu))] + [("c", nu) for nu in even], kmins))
    rows = []
    with FPM.rate(a_eff, L6S.intbound_strict):
        for (tag, Nx, Nbx, shift, scale) in (("p", Np, Npb, 1, 0.5), ("v", Nv, Nvb, 2, 0.5), ("c", Nc, Ncb, 0, 1.0)):
            for mu in (odd if tag != "c" else even):
                cp = (tag, mu)
                km = km_of[cp]
                kind = "fast" if tag == "v" else "slow"
                cs = Nbx[mu].coeffs()
                pt = Nx[mu]
                for kk in range(km, km + 3):
                    degs, rem = coef_bounds(pt, kk)
                    unit = arb(wts[idx[cp]]) * FP.intbound(FP.Maj(arb(scale) * R ** int(kk - km), km - shift), kind, kw[cp])
                    rows.append((cp, kk, float((degs[0] * unit).upper()), float((degs[1] * Ctx.b * unit).upper()),
                                 float((arb(rad(cs[kk])) * unit).upper())))
    print("residual numerators, per component and order k: the weighted contribution to F of the centre coefficient, of b sum_i |d/dx_i|, of the plain ball's radius")
    print(f"{'comp':8s} {'order':>5s} {'F centre':>11s} {'F b-deriv':>11s} {'F plain radius':>15s} {'plain / b-deriv':>16s}")
    for cp, kk, f0, f1, fr in rows:
        print(f"{cp[0]}{cp[1]:+d}:".ljust(8) + f" {kk:5d} {f0:11.3e} {f1:11.3e} {fr:15.3e} {fr / max(f1, 1e-300):16.3e}")
    tot = {}
    for cp, kk, f0, f1, fr in rows:
        t = tot.setdefault(kk - km_of[cp], [0.0, 0.0, 0.0])
        t[0] += f0; t[1] += f1; t[2] += fr
    print("sum over the components, by order above the first (0 = N for p, v and N - 1 for c): centre, b-derivative, plain radius")
    for o_, t in sorted(tot.items()):
        print(f"  +{o_}: {t[0]:.3e} {t[1]:.3e} {t[2]:.3e}")
    return 0


def cmd_tubes(opts):
    M = int(opts.get("M", "3"))
    rp = opts.get("rp", "0.110" if M == 3 else "0.141")
    k = int(opts.get("k", "12"))
    K = int(opts.get("K", "2"))
    c0 = centre_run(M, rp, k)
    res = []
    for bstr in opts.get("boxes", "1e-12,1e-10,1e-9,1e-8,1e-7").split(","):
        o = box_tube(M, rp, k, bstr, K, None, True, c0=c0, corners=opts.get("corners", "1") != "0")
        res.append(dict(box=bstr, ok=bool(o["ok"]), rho_box=o["rho"].str(12), lip=o["lip"].str(10), factor=float((o["rho"] / o["rho_centre"]).upper()),
                        R1=o["R1"].str(10), R2=o["R2"].str(10), parts=[v.str(8) for v in o["dec"]]))
    if "json" in opts:
        with open(opts["json"], "w") as fh:
            json.dump(dict(M=M, rp=rp, k=k, K=K, rows=res), fh, indent=1)
    if "csv" in opts:
        with open(opts["csv"], "w", newline="") as fh:
            wr = csv.writer(fh, lineterminator="\n")
            wr.writerow(["M", "rp", "k", "K", "box", "rho_box", "rho_box_over_centre", "contraction", "R1", "R2"])
            for r in res:
                wr.writerow([M, rp, k, K, r["box"], r["rho_box"], f"{r['factor']:.6g}", r["lip"], r["R1"], r["R2"]])
    return 0 if all(r["ok"] for r in res) else 1


def cmd_zero(opts):
    """is Theorem A(M)'s certified zero inside x +- b? Reads the certificate's box (centre p, half-width h in (A, w), the others
    p + C (dA, dw) +- w) and runs lemma S at p, whose rho falls to about 0 there while rho(x) is that of a point off the zero"""
    M = int(opts.get("M", "3"))
    ctx.prec = PREC
    b = arb(opts.get("box", "1e-9"))
    rec = json.load(open(opts.get("cert", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", f"A_M_box_M{M}_1e-10.json"))))
    p, h, w = rec["p"], arb(rec["h"]), arb(rec["w"][0])
    half = [h, h] + [h * (abs(arb(r[0])) + abs(arb(r[1]))) + w for r in rec["C"]]
    ok = True
    for nm, xi, pi, hi in zip(("A", "w/w_inf", "B3", "C3"), FPM.ZEROS[M], p, half):
        d = abs(arb(xi) - arb(pi)) + hi
        inside = bool(d < b)
        ok &= inside
        print(f"  {nm:8s} |x - p| {float(abs(arb(xi) - arb(pi)).upper()):.3e}, + half-width {float(hi.upper()):.2e} = {float(d.upper()):.3e}: "
              f"{'inside' if inside else 'OUTSIDE'} +-{opts.get('box', '1e-9')}")
    rp, k = opts.get("rp", "0.110" if M == 3 else "0.141"), int(opts.get("k", "12"))
    cx = centre_run(M, rp, k)
    old, FPM.ZEROS[M] = FPM.ZEROS[M], list(p)
    cp = centre_run(M, rp, k)
    FPM.ZEROS[M] = old
    print(f"  lemma S's rho at x: {float(cx['rho'].upper()):.4g} (N = {cx['N']}), at the certified zero's centre p: {float(cp['rho'].upper()):.4g} (N = {cp['N']})")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    if "x" in opts:
        FPM.ZEROS[int(opts.get("M", "3"))] = opts["x"].split(",")
    cmd = pos[0] if pos else "tube"
    if opts.get("mutate") not in (None, "jet", "half", "series"):
        print("unknown mutation")
        return 2
    return dict(tube=cmd_tube, check=cmd_check, orders=cmd_orders, tubes=cmd_tubes, zero=cmd_zero)[cmd](opts)


MUT_PAR = 2

if __name__ == "__main__":
    sys.exit(main())
