#!/usr/bin/env python3
"""Planted-truth test of the bound algebra b8_alg.py (#364; proof/B8_algebra_review.md section 3).

Own code: it shares no line with b8_alg.py. For random sums of c X^a theta^b rho^g n^e it builds the same bound with
b8_alg and compares it with the true value of the expression, computed in mpmath at 60 digits at sample points of
the region (X = 1 + |x|, theta = |x|/X) for n = n_0, n_0^1.5, n_0^3 and 10^6 n_0:
  - pointwise: the bound, evaluated from its terms at the point, is at least the true value (a lower bound: at most);
  - supremum: bsup_r (the supremum over the region and over every n >= n_0) is at least the largest true value.
Operations: mono, sum, product, scalar, quotient (inv_lo, lo_mono, scale_lo), lower_one_minus + qinv, from_desc with
Q sums, products and qinv (value, x f' and x (x f')' against 3-jet arithmetic, itself checked against mp.diff).
The regions are drawn at random: near boxes (|x| in [r_lo, r_hi]) and a far box (|x| from x_F to R(n) = (k n/ln n)^(1/2),
rho <= its value at n_0, as B8_constants.md 1.3). A refusal (ValueError, or an exception from the region box) is
counted, not a violation, but a refusal must be right: cases that must refuse are drawn and counted ("must refuse").
Prints, per operation, draws, refusals, violations and the smallest ratio bound/true (>= 1 for an upper bound; >> 1
means loose, near 1 means the test has power).

    python3 b8_alg_check.py [--draws=2000] [--seed=1] [--prec=53] [--procs=4] [--mutate=NAME]
Exit 0 if there is no violation, 1 otherwise. Mutations (each must exit 1): exp1 (mono's X exponent one too low), expn (its n exponent one too low),
uplo (every upper rounding is a lower rounding), dropkey (a sum drops its second operand), norefuse (the refusal of n^e, e > 0 is
off), thlo (the lower bound of theta on F uses the upper end), badmerge (terms merged into the smaller exponent), invlo
(inv_lo rounds down), qinvd (qinv's derivative bound without the factor 2 in d2).
"""
import math
import random
import sys
from multiprocessing import Pool

import mpmath as mpm
from flint import arb, ctx
import b8_alg as E

mp = mpm.mp
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
NDRAW = int(OPTS.get("draws", 2000))
SEED = int(OPTS.get("seed", 1))
PREC = int(OPTS.get("prec", 53))
PROCS = int(OPTS.get("procs", 4))
MUT = OPTS.get("mutate", "")
TOL = mpm.mpf(10) ** -40            # a ratio below 1 - TOL is a violation


def apply_mutation(name):
    if name == "":
        return
    if name == "exp1":
        orig = E.B.mono
        E.B.mono = staticmethod(lambda c, eX=0, eT=0, eR=0, eN=0: orig(c, eX - 1, eT, eR, eN))
    elif name == "expn":
        orig = E.B.mono
        E.B.mono = staticmethod(lambda c, eX=0, eT=0, eR=0, eN=0: orig(c, eX, eT, eR, eN - 1))
    elif name == "uplo":
        E.up = E.lo
    elif name == "dropkey":
        orig = E.B.__add__

        def add(self, o):
            o2 = E.B({r: {} if self.t[r] else dict(o.t[r]) for r in E.REG})
            return orig(self, o2)
        E.B.__add__ = add
    elif name == "norefuse":
        orig = E.term_sup

        def ts(r, key, a, c):
            v = orig(r, key, a, c)
            if v is None and key[1] > 0 and not E.BOX[r]["far"]:
                bx = E.BOX[r]
                th = bx["thhi"] ** key[0] if key[0] >= 0 else arb(1)
                return E.up(c * th * (bx["Xhi"] ** a if a > 0 else bx["Xlo"] ** a) * E.BOX["n0"] ** key[1])
            return v
        E.term_sup = ts
    elif name == "thlo":
        orig = E._theta_far
        E._theta_far = lambda r, eT, lower=False: orig(r, eT, False)
    elif name == "badmerge":
        def merge(r, d, key, a, c):
            if key not in d:
                d[key] = (a, c)
                return
            a0, c0 = d[key]
            lo_ = min(a, a0)
            d[key] = (lo_, E.up(c + c0 * E.BOX[r]["Xlo"] ** (max(a, a0) - lo_)))
        E._merge = merge
    elif name == "invlo":
        def inv(lob):
            out = E.B()
            for r in E.REG:
                (k, (a, c)), = lob.t[r].items()
                out.t[r][(-k[0], -k[1])] = (-a, E.lo(1 / c))
            return out
        E.inv_lo = inv
    elif name == "qinvd":
        orig = E.qinv

        def qi(g):
            q = orig(g)
            if g.d is not None and g.d2 is not None:
                il = q.v
                q.d2 = g.d2 * il * il + g.d * g.d * il * il * il
            return q
        E.qinv = qi
    else:
        raise SystemExit(f"unknown mutation {name}")


# ---------------------------------------------------------------- truth side (mpmath only)
def mpf_of(a):
    """exact mpf of an arb midpoint (the bounds' coefficients are exact after upper() / lower())"""
    m, e = a.mid().man_exp()
    return mpm.mpf(int(m)) * mpm.mpf(2) ** int(e)


def dec(x, nd=14, down=True):
    """decimal string of x rounded down (or up) to nd digits after the point, exactly"""
    s = mpm.floor(x * mpm.mpf(10) ** nd) if down else mpm.ceil(x * mpm.mpf(10) ** nd)
    return mpm.nstr(s / mpm.mpf(10) ** nd, nd + 8)


def eval_bound(b, r, X, th, n):
    """a bound's terms at a point; far-region keys carry no theta"""
    s = mpm.mpf(0)
    for (kb, ke), (a, c) in b.t[r].items():
        s += mpf_of(c) * X ** a * (th ** kb if kb != 0 else 1) * n ** ke
    return s


class Reg:
    """a drawn region with its box, its true sample set and its truth data"""

    def __init__(self, rng, far, n0):
        self.far = far
        self.n0 = n0
        if far:
            self.xF = mpm.mpf(rng.uniform(5, 40))
            self.k = mpm.mpf(rng.uniform(0.2, 1.0))
            while self.R(n0) < 2 * self.xF:
                self.k *= 2
            self.r_lo = self.xF
            self.box = dict(Xlo=arb(dec(1 + self.xF)), Xhi=None, thlo=arb(dec(self.xF / (1 + self.xF))), thhi=arb(1),
                            rho=arb(dec((1 + self.R(n0)) ** 2 / n0, 14, False)), far=True)
        else:
            self.r_lo = mpm.mpf(0) if rng.random() < 0.3 else mpm.mpf(rng.uniform(0.01, 3))
            self.r_hi = self.r_lo + mpm.mpf(rng.uniform(0.05, 25))
            Xlo, Xhi = 1 + self.r_lo, 1 + self.r_hi
            self.box = dict(Xlo=arb(dec(Xlo)), Xhi=arb(dec(Xhi, 14, False)), thlo=arb(dec(self.r_lo / Xlo)),
                            thhi=arb(dec(self.r_hi / Xhi, 14, False)), rho=arb(dec(Xhi ** 2 / n0, 14, False)), far=False)

    def R(self, n):
        return mpm.sqrt(self.k * n / mpm.log(n))

    def radii(self, n, rng, m=18):
        """|x| samples for this n: both ends, a geometric and a random set"""
        lo_ = self.r_lo if self.r_lo > 0 else mpm.mpf(10) ** -12
        hi_ = self.R(n) if self.far else self.r_hi
        out = [lo_, hi_]
        for i in range(1, m):
            t = mpm.mpf(i) / m
            out.append(lo_ * (hi_ / lo_) ** t)
            out.append(lo_ + (hi_ - lo_) * mpm.mpf(rng.random()))
        return out


def n_set(n0):
    return [n0, n0 ** mpm.mpf("1.5"), n0 ** 3, 10 ** 6 * n0]


def setup(seed):
    rng = random.Random(seed)
    mp.dps = 60
    L0 = rng.uniform(20, 90)
    n0 = mpm.exp(mpm.mpf(L0))
    regs = {"a": Reg(rng, False, n0), "b": Reg(rng, False, n0), "F": Reg(rng, True, n0)}
    ctx.prec = PREC
    # the box value of n_0 must not exceed the true n_0: the integer part, an exact decimal below it
    E.configure({k: v.box for k, v in regs.items()}, arb(str(int(mpm.floor(n0)))))
    return rng, n0, regs


class Stat:
    def __init__(self):
        self.draws = self.refused = self.viol = self.mustref = self.mustref_ok = 0
        self.minratio = None

    def add(self, ratio, up=True):
        """ratio = bound/true for an upper bound (true/bound for a lower bound), must be >= 1"""
        if self.minratio is None or ratio < self.minratio:
            self.minratio = ratio
        if ratio < 1 - TOL:
            self.viol += 1


# random terms: (c, eX, eT, eR, eN)
def rterm(rng, reg_boxes, allow_pos=False, small=1.0):
    while True:
        t = rterm0(rng, reg_boxes, allow_pos, small)
        c, eX, eT, eR, eN = t
        e = eN - eR
        ok = e <= 0 and (eX + 2 * eR <= 0 or eX + 2 * eN <= 0)       # what the far region can bound
        if allow_pos or ok or rng.random() < 0.08:
            return t


def rterm0(rng, reg_boxes, allow_pos=False, small=1.0):
    c = "%.6g" % (10 ** rng.uniform(-3, 3) * small)
    eX = rng.randint(-5, 5)
    eT = rng.choice([0, 0, 1, 2, 3, -1, -2, 4]) if all(rb.r_lo > 0 for rb in reg_boxes) else rng.choice([0, 0, 1, 2, 3, 4])
    eR = rng.choice([0, 0, 1, 2, -1])
    eN = rng.choice([0, -1, -2, -3, -4]) if not allow_pos else rng.choice([1, 0, -1])
    return c, eX, eT, eR, eN


def true_term(t, X, th, n):
    c, eX, eT, eR, eN = t
    rho = X ** 2 / n
    return mpm.mpf(c) * X ** eX * th ** eT * rho ** eR * n ** eN


def bmono(t):
    c, eX, eT, eR, eN = t
    return E.B.mono(arb(c), eX=eX, eT=eT, eR=eR, eN=eN)


def points(regs, rng, n0):
    """(name, X, theta, n) for every region, n and sample radius"""
    for nm, rg in regs.items():
        for n in n_set(n0):
            for r in rg.radii(n, rng):
                X = 1 + r
                yield nm, X, r / X, n


def check_pointwise(st, b, f, regs, rng, n0, lower=False):
    """b bounds f(nm, X, th, n) (an upper bound; a lower bound if lower) at every sample; returns the sup of f per region"""
    sup = {nm: mpm.mpf(0) for nm in regs}
    for nm, X, th, n in points(regs, rng, n0):
        tv = f(nm, X, th, n)
        bv = eval_bound(b, nm, X, th, n)
        if lower:
            st.add(tv / bv if bv > 0 else mpm.inf)
        else:
            st.add(bv / tv if tv > 0 else mpm.inf)
        sup[nm] = max(sup[nm], abs(tv))
    return sup


def check_sup(st, b, sup):
    for nm, s in sup.items():
        bs = mpf_of(E.bsup_r(b, nm))
        st.add(bs / s if s > 0 else mpm.inf)


def build_sum(rng, regs, nterm, allow_pos=False, small=1.0):
    ts = [rterm(rng, regs.values(), allow_pos, small) for _ in range(nterm)]
    b = bmono(ts[0])
    for t in ts[1:]:
        b = b + bmono(t)
    return ts, b


def tsum(ts):
    return lambda nm, X, th, n: sum(true_term(t, X, th, n) for t in ts)


# ---------------------------------------------------------------- operations
def op_mono(rng, regs, n0, st):
    ts, b = build_sum(rng, regs, 1)
    sup = check_pointwise(st, b, tsum(ts), regs, rng, n0)
    check_sup(st, b, sup)


def op_sum(rng, regs, n0, st):
    ts, b = build_sum(rng, regs, rng.randint(2, 6))
    sup = check_pointwise(st, b, tsum(ts), regs, rng, n0)
    check_sup(st, b, sup)


def op_mul(rng, regs, n0, st):
    t1, b1 = build_sum(rng, regs, rng.randint(1, 3))
    t2, b2 = build_sum(rng, regs, rng.randint(1, 3))
    b = b1 * b2
    sup = check_pointwise(st, b, lambda nm, X, th, n: tsum(t1)(nm, X, th, n) * tsum(t2)(nm, X, th, n), regs, rng, n0)
    check_sup(st, b, sup)
    s = "%.5g" % (10 ** rng.uniform(-2, 2))
    b3 = b1 * arb(s)
    sup = check_pointwise(st, b3, lambda nm, X, th, n: mpm.mpf(s) * tsum(t1)(nm, X, th, n), regs, rng, n0)
    check_sup(st, b3, sup)


def op_quot(rng, regs, n0, st):
    """f/g with g >= a one-term lower bound: inv_lo, scale_lo; g1 g2 >= scale_lo"""
    t1, b1 = build_sum(rng, regs, rng.randint(1, 3))
    # g = c0 X^a th^b rho^g n^e with c0 above the lower coefficient
    gs = []
    for _ in range(2):
        c, eX, eT, eR, eN = rterm(rng, regs.values())
        eX2 = rng.randint(-3, 3)
        eN2 = rng.choice([0, 1, 2, 3])
        c0 = mpm.mpf(c)
        gs.append((c0, eX2, eT, eN2, "%.6g" % float(c0 * mpm.mpf(rng.uniform(0.3, 1.0)))))
    lows = [E.lo_mono(arb(cl), eX=a, eT=b, eN=e) for (c0, a, b, e, cl) in gs]
    for (c0, a, b, e, cl), lw in zip(gs, lows):
        check_pointwise(st, lw, lambda nm, X, th, n: c0 * X ** a * th ** b * n ** e, regs, rng, n0, lower=True)
    il = E.inv_lo(lows[0])
    fb = b1 * il
    sup = check_pointwise(st, fb, lambda nm, X, th, n: tsum(t1)(nm, X, th, n) / (gs[0][0] * X ** gs[0][1] * th ** gs[0][2] * n ** gs[0][3]),
                          regs, rng, n0)
    check_sup(st, fb, sup)
    sl = E.scale_lo(lows[0], lows[1])
    check_pointwise(st, sl, lambda nm, X, th, n: gs[0][0] * gs[1][0] * X ** (gs[0][1] + gs[1][1]) * th ** (gs[0][2] + gs[1][2]) *
                    n ** (gs[0][3] + gs[1][3]), regs, rng, n0, lower=True)


def op_inv(rng, regs, n0, st):
    """lower_one_minus and qinv: |1 + E| >= 1 - sup|E|, 1/|1 + E| <= qinv; E = a random multiple (|.| <= 1) of a sum"""
    ts, b = build_sum(rng, regs, rng.randint(1, 4), small=10 ** rng.uniform(-8, -1))
    try:
        lw = E.lower_one_minus(b)
    except ValueError:
        st.refused += 1
        return
    q = E.qinv(E.Q(b, None, None, lw))
    ph = mpm.mpf(rng.uniform(0.0, 1.0))

    def lowtrue(nm, X, th, n):
        return 1 - ph * tsum(ts)(nm, X, th, n)
    check_pointwise(st, lw, lowtrue, regs, rng, n0, lower=True)
    check_pointwise(st, q.v, lambda nm, X, th, n: 1 / lowtrue(nm, X, th, n), regs, rng, n0)


# ---- from_desc and Q: complex x, 3-jet truth
class Jet:
    def __init__(self, a, b, c):
        self.a, self.b, self.c = a, b, c           # f, x f', x (x f')'

    def __add__(s, o):
        return Jet(s.a + o.a, s.b + o.b, s.c + o.c)

    def __mul__(s, o):
        if not isinstance(o, Jet):
            return Jet(s.a * o, s.b * o, s.c * o)
        return Jet(s.a * o.a, s.a * o.b + s.b * o.a, s.a * o.c + 2 * s.b * o.b + s.c * o.a)

    def inv(s):
        return Jet(1 / s.a, -s.b / s.a ** 2, 2 * s.b ** 2 / s.a ** 3 - s.c / s.a ** 2)


def poly_jet(coef, x, n):
    """p = sum coef[(j, m)] n^-j x^m as a jet"""
    a = b = c = mpm.mpf(0)
    for (j, m), cf in coef.items():
        t = cf * n ** (-j) * x ** m
        a += t
        b += m * t
        c += m * m * t
    return Jet(a, b, c)


def jet_selftest():
    mp.dps = 50
    coef = {(0, 2): mpm.mpc(1, 2), (1, -1): mpm.mpc(-3, 1)}
    x0, n = mpm.mpc(0.7, 0.4), mpm.mpf(10) ** 4

    def f(x):
        p = poly_jet(coef, x, n)
        return 1 / (p.a * p.a + 2)
    p = poly_jet(coef, x0, n)
    j = (p * p + Jet(mpm.mpf(2), 0, 0)).inv()
    d1 = x0 * mpm.diff(f, x0)
    d2 = x0 * d1 / x0 + x0 ** 2 * mpm.diff(f, x0, 2)             # x (x f')' = x f' + x^2 f''
    assert abs(j.a - f(x0)) < 1e-30 and abs(j.b - d1) < 1e-25 and abs(j.c - d2) < 1e-20, (j.b, d1, j.c, d2)


def rdesc(rng, n0, regs, negw=False, sign=None):
    """random sum_{(j,m)} c eps^j x^m, with m >= m0 and m - 2j <= w; returns (coef complex, descriptor of moduli x m^k)"""
    k = rng.randint(1, 5)
    coef = {}
    for _ in range(k):
        j = rng.randint(0, 4)
        m = rng.randint(0, 8) if not negw else rng.randint(0, 2 * j)
        coef[(j, m)] = mpm.mpc(rng.uniform(-3, 3), rng.uniform(-3, 3)) * mpm.mpf(10) ** (-rng.randint(0, 3))
        if sign is not None:             # aligned phases: real coefficients of one sign, tight bounds for real positive x
            coef[(j, m)] = sign * abs(coef[(j, m)])
    m0 = min(m for (_, m) in coef) - rng.choice([0, 0, 1])
    w = max(m - 2 * j for (j, m) in coef) + rng.choice([0, 0, 1])
    m0 = max(m0, 0)

    def desc(pw):
        cc = {jm: arb(mpm.nstr(abs(cf) * (jm[1] ** pw), 25)) for jm, cf in coef.items() if jm[1] ** pw > 0 or pw == 0}
        return dict(m0=m0, w=w, coef=cc if cc else {(0, m0): arb(0)})
    # each coefficient is rounded up in decimal so the ball contains at least the modulus
    for dct in (desc(0),):
        pass
    return coef, desc(0), desc(1), desc(2)


def upshift(desc):
    """make every descriptor coefficient a ball whose upper end is above the exact modulus (decimal string of 25 digits
    can be below it by 1e-25 relative)"""
    for k, v in desc["coef"].items():
        desc["coef"][k] = arb(v) * arb("1.000000000000000000001")
    return desc


def op_desc(rng, regs, n0, st):
    coef, d0, d1, d2 = rdesc(rng, n0, regs)
    d0, d1, d2 = upshift(d0), upshift(d1), upshift(d2)
    try:
        q = E.from_desc(d0, d1, d2)
    except Exception:
        st.refused += 1
        return
    ph = rng.uniform(0, 2 * math.pi)
    for nm, X, th, n in points(regs, rng, n0):
        x = (X - 1) * mpm.expjpi(mpm.mpf(rng.uniform(0, 0.93)))
        j = poly_jet(coef, x, n)
        for bnd, tv in ((q.v, abs(j.a)), (q.d, abs(j.b)), (q.d2, abs(j.c))):
            bv = eval_bound(bnd, nm, X, th, n)
            st.add(bv / tv if tv > 0 else mpm.inf)


def op_q(rng, regs, n0, st):
    """Q sum, product, qinv of from_desc quantities against the jet truth"""
    aligned = rng.random() < 0.5
    cs = [rdesc(rng, n0, regs, negw=(i == 2), sign=(None if not aligned else (1 if i < 2 else -1))) for i in range(3)]
    qs = []
    for (coef, d0, d1, d2) in cs:
        qs.append(E.from_desc(upshift(d0), upshift(d1), upshift(d2)))
    # small p3 so that 1 + p3 has a lower bound: scale its moduli down
    coef3, d03, d13, d23 = cs[2]
    shrink = mpm.mpf(1)

    def sd(d):
        return dict(m0=d["m0"], w=d["w"], coef={k: v * arb(mpm.nstr(shrink, 20)) * arb("1.000001") for k, v in d["coef"].items()})
    # calibrate so that sup |p3| is between 0.05 and 0.6 (2 x the second-order terms of 1/(1 + p3) then matter)
    q3 = E.from_desc(sd(upshift(d03)))
    top = max(mpf_of(E.bsup_r(q3.v, nm)) for nm in regs)
    if top <= 0:
        st.refused += 1
        return
    shrink = mpm.mpf(rng.uniform(0.05, 0.6)) / top
    coef3 = {k: v * shrink for k, v in coef3.items()}
    q3 = E.from_desc(sd(upshift(d03)), sd(upshift(d13)), sd(upshift(d23)))
    one = E.const(1)
    try:
        lw = E.lower_one_minus(q3.v)
    except ValueError:
        st.refused += 1
        return
    onep = Q_plus(one, q3, lw)
    qi = E.qinv(onep)
    expr = qs[0] * qs[1] + qs[0]
    for nm, X, th, n in points(regs, rng, n0):
        x = (X - 1) * mpm.expjpi(mpm.mpf(rng.uniform(0, 0.93)))
        if aligned:
            x = X - 1
        j0, j1, j2 = (poly_jet(cs[0][0], x, n), poly_jet(cs[1][0], x, n), poly_jet(coef3, x, n))
        tj = j0 * j1 + j0
        ij = (Jet(mpm.mpf(1), 0, 0) + j2).inv()
        for bnd, tv in ((expr.v, abs(tj.a)), (expr.d, abs(tj.b)), (expr.d2, abs(tj.c)),
                        (qi.v, abs(ij.a)), (qi.d, abs(ij.b)), (qi.d2, abs(ij.c))):
            bv = eval_bound(bnd, nm, X, th, n)
            st.add(bv / tv if tv > 0 else mpm.inf)


def Q_plus(one, q3, lw):
    s = one + q3
    s.lo = lw
    return s


def op_refuse(rng, regs, n0, st):
    """a term with n^e, e > 0, on a near region must stop the computation (B8_constants.md 3)"""
    t = ("%.6g" % (10 ** rng.uniform(-3, 3)), rng.randint(-3, 3), 0, 0, rng.choice([1, 2]))
    b = bmono(t)
    st.mustref += 1
    try:
        E.bsup_r(b, "a")
    except ValueError:
        st.mustref_ok += 1
        return
    st.viol += 1


OPS = {"refuse": op_refuse, "mono": op_mono, "sum": op_sum, "mul": op_mul, "quot": op_quot, "inv": op_inv, "desc": op_desc, "q": op_q}


def run_op(args):
    name, seed0, ndraw = args
    apply_mutation(MUT)
    st = Stat()
    for i in range(ndraw):
        rng, n0, regs = setup(seed0 * 100003 + i)
        try:
            OPS[name](rng, regs, n0, st)
            st.draws += 1
        except ValueError as ex:
            if "unbounded" not in str(ex) and "not positive" not in str(ex):
                raise
            st.refused += 1
            st.draws += 1
    return name, st


if __name__ == "__main__":
    mp.dps = 60
    jet_selftest()
    jobs = []
    per = max(1, NDRAW // PROCS)
    for nm in OPS:
        for p in range(PROCS):
            jobs.append((nm, SEED * 1000 + p, per))
    with Pool(PROCS) as pool:
        res = pool.map(run_op, jobs)
    tot = {}
    for nm, st in res:
        t = tot.setdefault(nm, Stat())
        t.draws += st.draws
        t.refused += st.refused
        t.viol += st.viol
        t.mustref += st.mustref
        t.mustref_ok += st.mustref_ok
        if st.minratio is not None and (t.minratio is None or st.minratio < t.minratio):
            t.minratio = st.minratio
    bad = 0
    print(f"b8_alg_check: draws per op {per * PROCS}, seed {SEED}, flint prec {PREC}, mutate '{MUT}'")
    print(f"{'op':6} {'draws':>6} {'refused':>8} {'violations':>10} {"min(b/t)-1":>16}")
    for nm, t in tot.items():
        mr = "none" if t.minratio is None else mpm.nstr(t.minratio - 1, 4)
        print(f"{nm:6} {t.draws:6d} {t.refused:8d} {t.viol:10d} {mr:>16}" + (f"   must refuse {t.mustref}, did {t.mustref_ok}" if t.mustref else ""))
        bad += t.viol
    print("FAIL: a bound below the true value" if bad else "ok: no bound below its true value")
    sys.exit(1 if bad else 0)
