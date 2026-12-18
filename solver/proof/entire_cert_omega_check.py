#!/usr/bin/env python3
"""A second implementation of the (A, w) Krawczyk step of entire_cert_omega.py (issue #353, review note
proof/P5_cert_review.md). It imports nothing from solver/proof or solver/inner_amp, and no python-flint: the arithmetic
is mpmath's interval context (mpmath.iv, outward rounding at IV_PREC bits), with complex numbers as rectangles of two
real intervals.

Shared with entire_cert_omega.py: the input files (the sigma strings and fit_info of the node files), the stated
constants of the hypotheses (kbar, C, r, b, M, RHO_X, RHO_T) and the stated box (centre and h), all copied from
proof/P5_cert.md, and the mathematics (Hermite's remainder formula, Cauchy's estimate, Krawczyk's operator). The
(H_sigma) radii are recomputed from the files by the rule of entire_cert_omega.py's docstring, with code written here,
and each radius adds the strings' own rounding, round_rad(): a bound derived here from mpmath's source (round_bound),
not taken from the first code.

Written differently from it:
  - the (H_T) tail is bounded by its first term times a geometric series (ratio r R / (K + 1 + b)), with Gamma(y)
    bounded below by DLMF 5.6.1, Gamma(y) > sqrt(2 pi) y^(y - 1/2) e^(-y) for y > 0; no Gamma function is evaluated;
  - x = A^2 enters as u = (A - A_c)(A + A_c) around x_c = A_c^2, and every polynomial in x (G_K at a node, and each
    delta weight x^m E_(K-m)(kbar x)) is re-expanded at x_c in interval arithmetic before it is evaluated on the box;
  - the delta weights are evaluated on the box as polynomials, not as products of interval factors;
  - the strings' rounding is (1/2 + 2^-18) units of the 20th digit per part (round_bound), the two parts combined in
    quadrature.

    python3 entire_cert_omega_check.py real [--mutate=box|tail|homega|coef|stated|round]
    python3 entire_cert_omega_check.py planted [--mutate=box|tail|homega|coef|hermite]
Exit 0: no mutation and every check passes, or a mutation and its check fires (C1 for box, tail, homega, coef; D1 for
hermite, R1-R5 for stated: each stated constant one unit off in its last digit and the radii 1% off; W1 for round:
the rounding bound without its allowance, exactly half a unit). Exit 1 otherwise.

Checks. C1: K(X) in the interior of X at h = 1e-4 (and the scan h = 1e-5). R1-R5 (real): the rule's constants
recomputed from the files (non-rigorous floats; they say whether the rules were applied as written). W1 (real): the
rounding bound dominates the writer's error, exactly (in fractions), on midpoints that include the worst cases (a node
string the bound does not cover stops the run). P1 (planted): the
planted zero lies in X and in K(X). D1 (planted): Hermite's bounds |E|, |dE/dt|, |dE/dx| dominate the exact remainder
of f(x, t) = e^(x - x_c) / (15 - t) at 24 points (mutation hermite: the three bounds / 30). D2, D3 (planted): the node
enclosures and the model's enclosures of G, dG/dA, dG/dw contain the planted function's exact values.
"""
import json
import math
import os
import random
import sys
import decimal
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal
from fractions import Fraction

import mpmath as mp
from mpmath import iv

IV_PREC = 320
iv.prec = IV_PREC
mp.mp.prec = IV_PREC

HERE = os.path.dirname(os.path.abspath(__file__))
AMP = os.path.join(HERE, "..", "inner_amp")

# ------------------------------------------------------------------ the stated constants (proof/P5_cert.md)
K = 22
KBAR = ("1.05123", "0.320662")
HT = {"C": "46.8", "r": "0.89", "b": "4.79"}
M_STATED = "0.107"
RHO_X, RHO_T = "0.05", 10
A_C, W_C = "2.719205325327", "0.9999999925260"
H = "1e-4"
NODES = (0.99, 1.0, 1.01)
F1250 = {w: f"scan45J1250/sigF_w{w:.4f}_K45_J1250_p1280.json" for w in NODES}
F1500 = {w: f"scan43J1500/sigF_w{w:.4f}_K43_J1500_p1280.json" for w in NODES}
F1500_TOP = "scan45J1500/sigF_w1.0000_K45_J1500_p1280.json"
FA1 = {w: f"scan39J1000/sigF_w{w:.4f}_K39_J1000_p960.json" for w in NODES}

CHECKS = {}


def check(name, ok, msg):
    CHECKS[name] = CHECKS.get(name, True) and bool(ok)
    print(f"  {'PASS' if ok else 'FAIL'}  {name}: {msg}", flush=True)


# ------------------------------------------------------------------------------------ interval helpers

def I(v):
    return v if isinstance(v, type(iv.mpf(0))) else iv.mpf(v)


def hi(x):
    return mp.mpf(I(x).b)


def lo(x):
    return mp.mpf(I(x).a)


def mag(x):
    x = I(x)
    return max(abs(mp.mpf(x.a)), abs(mp.mpf(x.b)))


def sym(rho):
    """the interval [-rho, rho] for an upper bound rho"""
    r = hi(rho)
    return iv.mpf([-r, r])


class CI:
    """a complex rectangle re + i im of two real intervals"""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = I(re), I(im)

    @staticmethod
    def of(o):
        return o if isinstance(o, CI) else CI(o, 0)

    def __add__(self, o):
        o = CI.of(o)
        return CI(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = CI.of(o)
        return CI(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return CI.of(o) - self

    def __neg__(self):
        return CI(-self.re, -self.im)

    def __mul__(self, o):
        if not isinstance(o, CI):
            o = I(o)
            return CI(self.re * o, self.im * o)
        return CI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, CI):
            o = I(o)
            return CI(self.re / o, self.im / o)
        d = o.re * o.re + o.im * o.im                 # o must exclude 0; d > 0 then
        return CI((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)

    def absup(self):
        """an upper bound of |z| over the rectangle"""
        a, b = mag(self.re), mag(self.im)
        return hi(iv.sqrt(iv.mpf(a) * a + iv.mpf(b) * b))

    def mid(self):
        return mp.mpc((lo(self.re) + hi(self.re)) / 2, (lo(self.im) + hi(self.im)) / 2)

    def rad(self):
        return max(hi(self.re) - lo(self.re), hi(self.im) - lo(self.im)) / 2


def disc(rho):
    """a rectangle that contains the disc |z| <= rho"""
    return CI(sym(rho), sym(rho))


def cexp(z):
    e = iv.exp(z.re)
    return CI(e * iv.cos(z.im), e * iv.sin(z.im))


def frac(v):
    man, e = mp.mpf(v).man_exp
    return Fraction(int(man)) * Fraction(2) ** e                  # int: gmpy2's mpz does not convert to Decimal


def outward(x, n=12):
    """[lo, hi] of the real interval x, rounded outward to n significant digits"""
    a, b = frac(lo(x)), frac(hi(x))
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        da = Decimal(a.numerator) / Decimal(a.denominator)
        db = Decimal(b.numerator) / Decimal(b.denominator)
        q = Decimal(1).scaleb(db.adjusted() - n + 1)
        # the 60-digit quotients are within 1e-59 relative; widen by one unit of q before rounding
        return (str((da - q / 10 ** 30).quantize(q, rounding=ROUND_FLOOR)),
                str((db + q / 10 ** 30).quantize(q, rounding=ROUND_CEILING)))


def up3(v, n=3):
    """v rounded up to n significant digits, as a string (v an mpf, mpmath at 40 digits)"""
    with mp.workdps(40):
        v = mp.mpf(v)
        e = int(mp.floor(mp.log10(v)))
        q = mp.mpf(10) ** (e - n + 1)
        return mp.nstr(mp.ceil(v / q) * q, n + 2)


# ------------------------------------------------------------------------------------ polynomials in x

def binom_shift(coef, xc):
    """the Taylor coefficients at x_c of the polynomial sum_k coef[k] x^k (coef: CI list, xc: real interval)"""
    n = len(coef) - 1
    xp = [I(1)]
    for _ in range(n):
        xp.append(xp[-1] * xc)
    out = []
    for j in range(n + 1):
        s = CI(0)
        for k in range(j, n + 1):
            s = s + coef[k] * (xp[k - j] * math.comb(k, j))
        out.append(s)
    return out


def horner(c, u):
    s = CI(0)
    for a in reversed(c):
        s = s * u + a
    return s


def dhorner(c, u):
    s = CI(0)
    for j in range(len(c) - 1, 0, -1):
        s = s * u + c[j] * j
    return s


def gk(sig, kb, n):
    """the x^k coefficients of e^(-kbar x) sum_m sig_m x^m, k <= n"""
    nk = [CI(1)]
    for j in range(n):
        nk.append(nk[-1] * (-kb))
    e = [nk[j] / math.factorial(j) for j in range(n + 1)]
    return [sum((sig[m] * e[k - m] for m in range(k + 1)), CI(0)) for k in range(n + 1)]


def weight_polys(kb, n):
    """the coefficient lists of q_m(x) = x^m E_(n-m)(kbar x), E_j(z) = sum_(i<=j) (-z)^i / i!, m = 0..n"""
    nk = [CI(1)]
    for j in range(n):
        nk.append(nk[-1] * (-kb))
    e = [nk[j] / math.factorial(j) for j in range(n + 1)]
    return [[CI(0)] * m + [e[k - m] for k in range(m, n + 1)] for m in range(n + 1)]


# ------------------------------------------------------------------------------------ the bounds

def gamma_lower(y):
    """Gamma(y) > sqrt(2 pi) y^(y - 1/2) e^(-y) for y > 0 (DLMF 5.6.1): a lower bound, as an interval's lower end"""
    y = I(y)
    return lo(iv.sqrt(2 * iv.pi) * iv.exp((y - iv.mpf("0.5")) * iv.log(y) - y))


def tail(ht, R, n=K):
    """upper bounds of sum_(k>n) C (r R)^k / Gamma(k + b) and of sum_(k>n) k C r^k R^(k-1) / Gamma(k + b): the
    first term times 1 / (1 - q), the ratio of consecutive terms being at most q from k = n + 1 on"""
    C, r, b = I(ht["C"]), I(ht["r"]), I(ht["b"])
    R = iv.mpf(hi(R))
    k = n + 1
    g = iv.mpf(gamma_lower(k + b))
    rr = r * R
    t0 = C * rr ** k / g
    q0 = rr / (k + b)
    t1 = C * k * r ** k * R ** (k - 1) / g
    q1 = q0 * iv.mpf(k + 1) / k
    if not (hi(q1) < 1):
        raise ValueError("the tail ratio is not below 1 at k = n + 1")
    return hi(t0 / (1 - q0)), hi(t1 / (1 - q1))


def hermite(M, ts, t, d, rho_t=RHO_T, rho_x=RHO_X):
    """upper bounds of |E|, |dE/dt|, |dE/dx| for |G| <= M on {|x - x_c| <= rho_x} x {|t| <= rho_t}; t a real interval,
    d an upper bound of |x - x_c|"""
    rho = iv.mpf(rho_t)
    mw = iv.mpf(1)
    for ti in ts:
        mw = mw * iv.mpf(lo(rho - abs(ti)))
    om, dom = iv.mpf(1), iv.mpf(0)
    for ti in ts:
        dom = dom * (t - ti) + om
        om = om * (t - ti)
    at = mag(t)
    gap = iv.mpf(lo(rho - at))
    rx = iv.mpf(lo(I(rho_x))) - iv.mpf(hi(d))
    if not (lo(gap) > 0 and lo(mw) > 0 and lo(rx) > 0):
        raise ValueError("the point is not inside the (H_omega) polydisc")
    om, dom = iv.mpf(mag(om)), iv.mpf(mag(dom))
    M = iv.mpf(hi(M))
    E = M * rho * om / (mw * gap)
    Et = M * rho / mw * (dom / gap + om / (gap * gap))
    Ex = E / rx
    return hi(E), hi(Et), hi(Ex)


def lagrange(ts, t):
    L, Lp = [], []
    for i, ti in enumerate(ts):
        others = [tj for j, tj in enumerate(ts) if j != i]
        den = iv.mpf(1)
        for tj in others:
            den = den * (ti - tj)
        num = iv.mpf(1)
        for tj in others:
            num = num * (t - tj)
        dn = iv.mpf(0)
        for a, ta in enumerate(others):
            p = iv.mpf(1)
            for b_, tb in enumerate(others):
                if b_ != a:
                    p = p * (t - tb)
            dn = dn + p
        L.append(num / den)
        Lp.append(dn / den)
    return L, Lp


class Model:
    def __init__(self, nodes, kb, ht, M, Ac, rho_t=RHO_T):
        """nodes: [{'t': interval, 's': CI list (k <= K), 'rad': interval list}]"""
        self.nodes, self.kb, self.ht, self.M, self.rho_t = nodes, kb, ht, M, rho_t
        self.Ac = I(Ac)
        self.xc = self.Ac * self.Ac
        self.ts = [nd["t"] for nd in nodes]
        W = weight_polys(kb, K)
        Wc = [binom_shift(w, self.xc) for w in W]
        for nd in nodes:
            nd["c"] = binom_shift(gk(nd["s"], kb, K), self.xc)
            nd["wc"] = Wc

    def node(self, nd, u, R):
        """enclosures of G(x, t_i) and dG/dx(x, t_i) for x = x_c + u"""
        P, Pp = horner(nd["c"], u), dhorner(nd["c"], u)
        d = dp = iv.mpf(0)
        for m in range(K + 1):
            d = d + nd["rad"][m] * iv.mpf(horner(nd["wc"][m], u).absup())
            dp = dp + nd["rad"][m] * iv.mpf(dhorner(nd["wc"][m], u).absup())
        T, Tp = tail(self.ht, R)
        return P + disc(iv.mpf(hi(d)) + T), Pp + disc(iv.mpf(hi(dp)) + Tp)

    def enclose(self, A, w):
        A, w = I(A), I(w)
        u = (A - self.Ac) * (A + self.Ac)
        R = hi(A) ** 2
        t = (w - 1) * 100
        E, Et, Ex = hermite(self.M, self.ts, t, mag(u), self.rho_t)
        L, Lp = lagrange(self.ts, t)
        G, Gx, Gt = CI(0), CI(0), CI(0)
        for i, nd in enumerate(self.nodes):
            N, Np = self.node(nd, u, R)
            G = G + N * L[i]
            Gx = Gx + Np * L[i]
            Gt = Gt + N * Lp[i]
        return G + disc(E), (Gx + disc(Ex)) * (2 * A), (Gt + disc(Et)) * 100


def krawczyk(model, Ac, wc, h):
    """K(X) = y - Y F(y) + (I - Y J(X)) (X - y) for F = (Re G, Im G)(A, w); ok when K(X) is in the interior of X"""
    y = [I(Ac), I(wc)]
    h = I(h)
    G0, _, _ = model.enclose(y[0], y[1])
    X = [y[0] + sym(h), y[1] + sym(h)]
    _, GA, Gw = model.enclose(X[0], X[1])
    J = [[GA.re, Gw.re], [GA.im, Gw.im]]
    with mp.workdps(30):
        Jm = mp.matrix([[(lo(J[i][j]) + hi(J[i][j])) / 2 for j in range(2)] for i in range(2)])
        Ym = Jm ** -1
        Y = [[iv.mpf(mp.mpf(mp.nstr(Ym[i, j], 16))) for j in range(2)] for i in range(2)]   # any real Y is allowed
    F = [G0.re, G0.im]
    Kx, margins, ok = [], [], True
    for i in range(2):
        k = y[i] - (Y[i][0] * F[0] + Y[i][1] * F[1])
        for j in range(2):
            mij = iv.mpf(1 if i == j else 0) - (Y[i][0] * J[0][j] + Y[i][1] * J[1][j])
            k = k + mij * sym(h)
        Kx.append(k)
        inside = lo(k) > hi(y[i] - h) and hi(k) < lo(y[i] + h)
        ok = ok and inside
        margins.append(min(lo(k) - hi(y[i] - h), lo(y[i] + h) - hi(k)))
    return ok, Kx, margins, G0, J


def report(label, res, h):
    ok, Kx, margins, G0, J = res
    js = "; ".join(f"{mp.nstr((lo(J[i][j]) + hi(J[i][j])) / 2, 5)} +- {mp.nstr((hi(J[i][j]) - lo(J[i][j])) / 2, 2)}"
                   for i in range(2) for j in range(2))
    print(f"   {label}h {h}: |G(y)| <= {mp.nstr(G0.absup(), 3)}; J(X) entries {js}; margins "
          f"{mp.nstr(margins[0], 3)}, {mp.nstr(margins[1], 3)}: {'CERTIFIED' if ok else 'NOT certified'}")
    if ok:
        print(f"      K(X): A in [{', '.join(outward(Kx[0]))}], w in [{', '.join(outward(Kx[1]))}]")


# ------------------------------------------------------------------------------------ the real data

def strs(fn):
    return json.load(open(os.path.join(AMP, fn)))["sigma_str"]


def mpc_of(p):
    return mp.mpc(mp.mpf(p[0]), mp.mpf(p[1]))


# ------------------------------------------------------------------------------------ the strings' rounding

WRITER_DPS, WRITER_DIGITS = 60, 20            # amp_flint.Amp's mp.mp.dps, and the digits of sigma_str's mp.nstr
ROUND_UNITS = Decimal("0.500003814697265625")  # 1/2 + 2^-18, exact
HALF_UNIT = Decimal("0.5")


def round_bound(p, units=ROUND_UNITS):
    """an upper bound of |x - p| for a part p = mp.nstr(T, 20) of sigma_str, x the arb midpoint that amp_flint.to_mp
    turned into T at mp.dps 60: `units` units of the 20th significant digit of p, 0 for p = "0.0".

    The writer (mpmath 1.3.0): to_mp's mp.mpf(int(m)) rounds the midpoint to nearest at 203 bits (from_int, then
    mpf_pos at mp.prec = dps_to_prec(60)); ldexp and mpc() add no rounding, so |x - T| <= 2^-203 |T|. nstr calls
    libmpf.to_str(T, 20): to_digits_exp(T, 23) floors T twice, to the fixed-point grid 2^-f (to_fixed, f = 86 - exp -
    bc) and then to 10^-fixdps (bin_to_radix), so the digit string V has V <= |T| < V + 10^-fixdps + 2^-f; to_str
    rounds V's 20 leading digits up when the 21st is 5-9 (carrying 9s into the exponent) and truncates otherwise, then
    strips trailing zeros. Rounding up leaves | |T| - |p| | <= u/2, u = 10^(E - 19) and E the leading digit's exponent
    of p (a carry only raises E); truncating leaves 0 <= |T| - |p| < u/2 + 2^-f, more than u/2 when T lies within 2^-f
    above a half point (the 21st digit then reads 4). 2^-f <= 2^-85 |T| < 2^-85 10^20 u < 2.6e-6 u, and 2^-203 |T| <
    1e-41 u, so |x - p| < (1/2 + 2^-18) u. Valid for 2^-3500 < |T| < 2^3500 (to_digits_exp divides by a power of 10
    outside it): p with |E| < 1000 and at most 20 significant digits, else ValueError."""
    d = Decimal(p)
    if d == 0:
        return Decimal(0)
    if len(d.normalize().as_tuple().digits) > WRITER_DIGITS or not abs(d.adjusted()) < 1000:
        raise ValueError(f"{p} is not a 20-digit nstr string the rounding bound covers")
    return units.scaleb(d.adjusted() - WRITER_DIGITS + 1)


def round_rad(pair, units=ROUND_UNITS):
    """an upper bound (an interval's upper end) of |x - s| for the complex s = (re, im) of sigma_str: the bounds of the
    two parts combined as sqrt(re^2 + im^2)"""
    a, b = (iv.mpf(str(round_bound(q, units))) for q in pair)
    return iv.mpf(hi(iv.sqrt(a * a + b * b)))


def writer(m, e):
    """amp_flint_par.py's sigma_str part of the midpoint m 2^e: amp_flint.to_mp at mp.dps 60, then mp.nstr(., 20)"""
    with mp.workdps(WRITER_DPS):
        T = mp.ldexp(mp.mpf(int(m)), int(e))
        return mp.nstr(mp.mpc(T, 0).real, WRITER_DIGITS)


def _dyadic(q, bits, up):
    """the dyadic m 2^e with at most `bits` bits nearest to the positive fraction q from above (up) or below"""
    e = q.numerator.bit_length() - q.denominator.bit_length() - bits
    while True:
        num, den = (q.numerator << -e, q.denominator) if e <= 0 else (q.numerator, q.denominator << e)
        m = -(-num // den) if up else num // den
        if m.bit_length() <= bits:
            return m, e
        e += 1


def writer_values(rng, n_random=3000, n_half=300):
    """midpoints m 2^e: random 960- and 1280-bit ones at the data's magnitudes, and the hard cases: the worst case just
    below the first point of the 2^-f grid above a half point Q (a 21-digit decimal ending in 5), the next 203-bit float
    above and below Q, exact ties (j / 2^(20 - E), j odd), carries to a power of ten, and short values"""
    out = []
    for _ in range(n_random):
        bits = rng.choice((960, 1280))
        m = rng.getrandbits(bits) | (1 << (bits - 1))
        out.append(("random", m if rng.random() < 0.5 else -m, int(rng.uniform(-400, 3) / 0.30103) - bits))
    for _ in range(n_half):
        E = rng.randint(-400, 3)
        Q = Fraction(rng.randrange(10 ** 19, 10 ** 20) * 10 + 5) * Fraction(10) ** (E - 20)
        p = Q.numerator.bit_length() - Q.denominator.bit_length()
        p = p + 1 if Fraction(2) ** p <= Q else p             # floor(log2 Q) + 1 = exp + bc of T near Q
        g = Fraction(math.ceil(Q * Fraction(2) ** (86 - p))) / Fraction(2) ** (86 - p)
        m, e = _dyadic(g, 203, False)
        if Fraction(m) * Fraction(2) ** e == g:
            m -= 1
        out.append(("worst", m, e))
        out += [("above", *_dyadic(Q, 203, True)), ("below", *_dyadic(Q, 203, False))]
    for E in range(-9, 20):                                   # below 1e-9 no such j exists
        b = 20 - E
        lo_, hi_ = math.ceil(Fraction(10) ** E * 2 ** b), math.floor(Fraction(10) ** (E + 1) * 2 ** b)
        out += [("tie", rng.randrange(lo_, hi_) | 1, -b) for _ in range(5)]
    for k in range(-20, 3):
        for d in ("-0.6", "-0.4", "0.4", "0.6"):
            q = Fraction(10) ** k * (1 + Fraction(d) * Fraction(10) ** -20)
            out += [("carry", *_dyadic(q, 1280, True)), ("carry", *_dyadic(q, 1280, False))]
    out += [("short", v, -3) for v in (1, 8, 1000)] + [("short", 1, 0), ("zero", 0, 0)]
    return out


def writer_check(units):
    """W1: |x - s| <= round_bound(s) exactly, in fractions, for the writer's s of every midpoint of writer_values (a
    node string that round_bound does not cover stops the run in real_nodes)"""
    rng = random.Random(687)
    vals = writer_values(rng)
    worst, n_over_half, bad = Fraction(0), 0, []
    for kind, m, e in vals:
        s = writer(m, e)
        err = abs(Fraction(m) * Fraction(2) ** e - Fraction(Decimal(s)))
        if Decimal(s) == 0:
            if err:
                bad.append((kind, s))
            continue
        u = Fraction(Decimal(1).scaleb(Decimal(s).adjusted() - WRITER_DIGITS + 1))
        worst = max(worst, err / u)
        n_over_half += err > u / 2
        if not err <= Fraction(round_bound(s, units)):
            bad.append((kind, s))
    kinds = sorted({k for k, _, _ in vals})
    check("W1", not bad,
          f"the rounding bound, {units} units of the 20th digit, dominates the writer's |x - s| at {len(vals)} "
          f"midpoints ({', '.join(f'{k} {sum(1 for v in vals if v[0] == k)}' for k in kinds)}): largest |x - s| "
          f"{mp.nstr(mp.mpf(worst.numerator) / worst.denominator, 10)} units, above half a unit at {n_over_half}; "
          f"{len(bad)} exceed the bound")
    return worst


def hsigma_radii():
    """the (H_sigma) rule of entire_cert_omega.py, rewritten: rad_m = up3(10 (fit error + J spread)); fit error =
    S1_err[2m+1] / a1 + |s_m| e1 / a1 (e1 := 0, plus |s_m| 2.3e-274 / a1, when family 1_1 has err inf and residual 0),
    a1 = fit_info[K_1][1] / sigma_err[(K-1)/2] of the scan39J1000 file at the same wf; J spread |s(J1250) - s(J1500)|,
    for m = 22 at wf != 1 the relative spread at w_inf times |s_m|"""
    out, info = {}, {}
    with mp.workdps(40):
        top12, top15 = strs(F1250[1.0]), strs(F1500_TOP)
        top_rel = abs(mpc_of(top12[K]) - mpc_of(top15[K])) / abs(mpc_of(top12[K]))
        for w in NODES:
            r = json.load(open(os.path.join(AMP, F1250[w])))
            ra = json.load(open(os.path.join(AMP, FA1[w])))
            assert ra["wf"] == r["wf"] == w
            a1 = mp.mpf(ra["fit_info"][f"{ra['K']}_1"][1]) / mp.mpf(ra["sigma_err"][(ra["K"] - 1) // 2])
            m1, e1, res1 = r["fit_info"]["1_1"]
            if e1 < float("inf"):
                e1, drop = mp.mpf(e1), mp.mpf(0)
            elif res1 == 0.0:
                e1, drop = mp.mpf(0), mp.mpf("2.3e-274")
            else:
                raise SystemExit("family 1_1 has no plateau")
            s15 = strs(F1500[w])
            rads, rel = [], []
            for m in range(K + 1):
                s = mpc_of(r["sigma_str"][m])
                step = e1 if m == 0 else mp.mpf(r["fit_info"][f"{2 * m + 1}_1"][1])
                fit = step / a1 + abs(s) * e1 / a1 + abs(s) * drop / a1
                if m < len(s15):
                    sp = abs(s - mpc_of(s15[m]))
                elif w == 1.0:
                    sp = abs(s - mpc_of(top15[m]))
                else:
                    sp = top_rel * abs(s)
                v = 10 * (fit + sp)
                rads.append(up3(v) if v > 0 else "0")
                rel.append(float(mp.mpf(rads[-1]) / abs(s)))
            out[w], info[w] = rads, rel
    return out, info


def real_nodes(rad_mut=None, units=ROUND_UNITS):
    """the three nodes; each (H_sigma) radius is the rule's plus the bound of its string's rounding"""
    rads, info = hsigma_radii()
    nodes = []
    for w in NODES:
        ss = strs(F1250[w])
        s = [CI(iv.mpf(a), iv.mpf(b)) for a, b in ss[:K + 1]]
        try:
            rnd = [round_rad(p, units) for p in ss[:K + 1]]
        except ValueError as err:
            raise SystemExit(f"wf {w}: {err}")
        rad = [iv.mpf(x) + rnd[m] for m, x in enumerate(rads[w])]
        if rad_mut:
            rad = rad_mut(s, rad)
        nodes.append({"wf": w, "t": (iv.mpf(w) - 1) * 100, "s": s, "rad": rad, "s_str": ss, "rnd": rnd})
    return nodes, rads, info


def delta_at(model, nd, key):
    """upper bounds of sum_m nd[key][m] |q_m(x_c)| and sum_m nd[key][m] |q_m'(x_c)|: delta and delta' at x_c"""
    d = dp = iv.mpf(0)
    for m in range(K + 1):
        d = d + nd[key][m] * iv.mpf(horner(nd["wc"][m], iv.mpf(0)).absup())
        dp = dp + nd[key][m] * iv.mpf(dhorner(nd["wc"][m], iv.mpf(0)).absup())
    return hi(d), hi(dp)


def round_report(model, units):
    """delta at x_c of the rounding radii alone, per node, beside entire_cert_omega.py's delta_round (when its log
    has one); and the same with the two parts' bounds added instead of combined in quadrature"""
    ref = json.load(open(os.path.join(HERE, "logs", "entire_cert_omega_real.json"))).get("delta_round", {})
    print("(H_sigma) rounding: delta and delta' at x_c of the rounding radii alone (the first code's delta_round; "
          "ratio; ratio with the parts' bounds added)")
    for nd in model.nodes:
        nd["rnd_sum"] = [iv.mpf(str(round_bound(a, units))) + iv.mpf(str(round_bound(b, units)))
                         for a, b in nd["s_str"][:K + 1]]
        d, dp = delta_at(model, nd, "rnd")
        ds, dps = delta_at(model, nd, "rnd_sum")
        dr, rule = ref.get(str(nd["wf"])), delta_at(model, nd, "rad")
        print(f"   wf {nd['wf']}: {mp.nstr(d, 6)}, {mp.nstr(dp, 6)}" + (
              f" ({dr[0]:.6g}, {dr[1]:.6g}; {float(d) / dr[0]:.6f}, {float(dp) / dr[1]:.6f}; "
              f"{float(ds) / dr[0]:.9f}, {float(dps) / dr[1]:.9f})" if dr else "") +
              f"; the whole delta {mp.nstr(rule[0], 4)}, {mp.nstr(rule[1], 4)}")


def rules_check(nodes, rads, info, kb):
    """R1-R5: the rules' constants recomputed here in floats (mpmath at 30 digits), against the stated ones"""
    print("the rules, recomputed (floats, not rigorous)")
    ref = json.load(open(os.path.join(HERE, "logs", "entire_cert_omega_real.json")))
    worst = 0.0
    for w in NODES:
        theirs = ref["radinfo"][str(w)]
        worst = max(worst, max(abs(a - b) / b for a, b in zip(info[w], theirs) if b > 0))
    check("R1", worst < 1e-9, f"(H_sigma) radii / |s_m| equal the first code's radinfo to {worst:.1e} relative "
                              f"(largest {max(max(v) for v in info.values()):.2e} of |s_m|)")
    kbc = complex(float(KBAR[0]), float(KBAR[1]))
    with mp.workdps(30):
        far, bs = [], []
        for nd in nodes:
            s = [mpc_of(p) for p in nd["s_str"][:K + 1]]
            rat = [s[k] / s[k + 1] for k in range(K)]
            for k0 in (6, 12):
                ks = list(range(k0, K))
                n = len(ks)
                sk, skk = sum(ks), sum(k * k for k in ks)
                sr, skr = sum(rat[k] for k in ks), sum(k * rat[k] for k in ks)
                c0 = (n * skr - sk * sr) / (n * skk - sk * sk)        # least squares rat ~ c0 k + c1
                c1 = (sr - c0 * sk) / n
                kap, beta = 1 / c0, c1 / c0
                far.append(complex(kap))
                bs.append(float(beta.real))
    fz = max(far, key=lambda z: abs(z - kbc))
    r_rule, b_rule = up3(abs(fz - kbc), 4), str(math.floor(min(bs) * 100) / 100)
    check("R2", float(r_rule) == float(HT["r"]) and abs(float(b_rule) - float(HT["b"])) < 1e-9,
          f"(H_T)'s r and b from the ratio fits (windows 6..21 and 12..21, three nodes): far end {fz:.4f}, r {r_rule}"
          f" (stated {HT['r']}), b {b_rule} (stated {HT['b']}); the m = 5 Prony points are not recomputed here")
    cmax, arg = mp.mpf(0), None
    with mp.workdps(30):
        for nd in nodes:
            g = gk(nd["s"], kb, K)
            for k in range(4, K + 1):
                v = abs(g[k].mid()) * mp.gamma(k + mp.mpf(HT["b"])) / mp.mpf(HT["r"]) ** k
                if v > cmax:
                    cmax, arg = v, (nd["wf"], k)
    c_rule = up3(2 * cmax)
    check("R3", mp.mpf(c_rule) == mp.mpf(HT["C"]), f"(H_T)'s C = 2 max |g_k| Gamma(k + b) / r^k = {c_rule} "
                                                    f"(stated {HT['C']}; max at wf {arg[0]}, k {arg[1]})")
    return c_rule


def m_rule(nodes, kb, xc, rho_t=RHO_T, nth=64, nph=256):
    """the (H_omega) rule: 4 x max over the torus of the quadratic in t through the midpoint G_22 at the nodes"""
    with mp.workdps(20):
        g = [[z.mid() for z in gk(nd["s"], kb, K)] for nd in nodes]
        ts = [mp.mpf(lo(nd["t"])) for nd in nodes]
        xcm = (lo(xc) + hi(xc)) / 2
        best = mp.mpf(0)
        xs = [xcm + mp.mpf(RHO_X) * mp.expjpi(2 * mp.mpf(i) / nth) for i in range(nth)]
        vals = [[mp.polyval(gi[::-1], x) for x in xs] for gi in g]
        for j in range(nph):
            t = rho_t * mp.expjpi(2 * (j + mp.mpf("0.5")) / nph)
            L = []
            for i, ti in enumerate(ts):
                p = mp.mpf(1)
                for l_, tl in enumerate(ts):
                    if l_ != i:
                        p *= (t - tl) / (ti - tl)
                L.append(p)
            for a in range(nth):
                best = max(best, abs(sum(L[i] * vals[i][a] for i in range(3))))
    return up3(4 * best), best


def newton_centre(nodes, kb, A0="2.7192", t0="0"):
    """the zero of the midpoint model sum_i L_i(t) P_i(A^2) by Newton in (A, t), in mpmath floats"""
    with mp.workdps(40):
        P = [[z.mid() for z in gk(nd["s"], kb, K)] for nd in nodes]
        ts = [mp.mpf(lo(nd["t"])) for nd in nodes]

        def f(A, t):
            x = A * A
            tot = 0
            for i in range(3):
                Li = mp.mpf(1)
                for l_ in range(3):
                    if l_ != i:
                        Li *= (t - ts[l_]) / (ts[i] - ts[l_])
                tot += Li * mp.polyval(P[i][::-1], x)
            return tot
        A, t = mp.mpf(A0), mp.mpf(t0)
        for _ in range(30):
            v = f(A, t)
            dA, dt = mp.diff(lambda a: f(a, t), A), mp.diff(lambda s: f(A, s), t)
            J = mp.matrix([[dA.real, dt.real], [dA.imag, dt.imag]])
            step = mp.lu_solve(J, mp.matrix([-v.real, -v.imag]))
            A, t = A + step[0], t + step[1]
        return A, 1 + t / 100


# ------------------------------------------------------------------------------------ the planted function

class Planted:
    """S(x, t) = e^(k1 x) + c e^(k2 x), k1 with a pole at t = 40, zero at x = xi(t), real at t* = 0.0003 only"""
    tstar = mp.mpf("0.0003")

    @staticmethod
    def k1(t):
        return mp.mpc("1.30", "1.05") + mp.mpf("0.004") * t / (1 - t / 40)

    @staticmethod
    def k2(t):
        return mp.mpc("0.72", "0.20") + mp.mpf("0.003") * t

    def xi(self, t):
        return 7.4 + mp.mpc("0.0004", "-0.077") * (t - self.tstar)

    def c(self, t):
        return -mp.exp((self.k1(t) - self.k2(t)) * self.xi(t))

    def sigma(self, t, n):
        a, b, c = self.k1(t), self.k2(t), self.c(t)
        return [(a ** k + c * b ** k) / mp.factorial(k) for k in range(n + 1)]

    def G(self, x, t, kb):
        return mp.exp((self.k1(t) - kb) * x) + self.c(t) * mp.exp((self.k2(t) - kb) * x)

    # interval versions, for the rigorous torus bound
    def k1_iv(self, t):
        return CI(iv.mpf("1.30"), iv.mpf("1.05")) + (t * iv.mpf("0.004")) / (CI(1) - t / 40)

    def k2_iv(self, t):
        return CI(iv.mpf("0.72"), iv.mpf("0.20")) + t * iv.mpf("0.003")

    def G_iv(self, x, t, kb):
        k1, k2 = self.k1_iv(t), self.k2_iv(t)
        xi = CI(iv.mpf("7.4")) + CI(iv.mpf("0.0004"), iv.mpf("-0.077")) * (t - iv.mpf("0.0003"))
        c = -cexp((k1 - k2) * xi)
        return cexp((k1 - kb) * x) + c * cexp((k2 - kb) * x)


def planted_nodes(P, kb):
    nodes = []
    with mp.workdps(100):
        for w in NODES:
            t = (mp.mpf(w) - 1) * 100                        # mp.mpf(w) is the exact binary float
            sig = P.sigma(t, K)
            s, rad = [], []
            for k, z in enumerate(sig):
                m = z * (1 + mp.mpf("3e-13") * (-1) ** k)      # midpoints off by 3e-13, radii 1e-11 relative
                s.append(CI(iv.mpf(m.real), iv.mpf(m.imag)))
                rad.append(iv.mpf(up3(10 * mp.mpf("1e-12") * abs(z))))
            nodes.append({"wf": w, "t": (iv.mpf(w) - 1) * 100, "s": s, "rad": rad, "exact": sig})
    return nodes


def planted_constants(P, kb_mp, nodes):
    with mp.workdps(40):
        C = 1 + max(abs(P.c(mp.mpf(lo(nd["t"])))) for nd in nodes)
        r = max(max(abs(P.k1(mp.mpf(lo(nd["t"]))) - kb_mp), abs(P.k2(mp.mpf(lo(nd["t"]))) - kb_mp)) for nd in nodes)
        return {"C": up3(C * (1 + mp.mpf("1e-20")), 6), "r": up3(r * (1 + mp.mpf("1e-20")), 6), "b": "1"}


def torus_bound(P, kb, xc, nth=64, nph=256):
    """a rigorous upper bound of |G| on |x - x_c| = RHO_X, |t| = RHO_T: arcs as intervals"""
    best = mp.mpf(0)
    two_pi = 2 * iv.pi
    for i in range(nth):
        th = iv.mpf([i, i + 1]) / nth * two_pi
        x = CI(xc) + CI(iv.cos(th), iv.sin(th)) * I(RHO_X)
        for j in range(nph):
            ph = iv.mpf([j, j + 1]) / nph * two_pi
            t = CI(iv.cos(ph), iv.sin(ph)) * RHO_T
            best = max(best, P.G_iv(x, t, kb).absup())
    return up3(best * (1 + mp.mpf("1e-20")), 4)


def domination(mut):
    """D1: Hermite's three bounds against the exact remainder of f(x, t) = e^(x - x_c) / (15 - t) through the nodes
    t = -1, 0, 1 (|f| <= e^RHO_X / 5 on the polydisc); the remainder is e^(x - x_c) w(t) / (w(15) (15 - t))"""
    ts_mp = [mp.mpf(-1), mp.mpf(0), mp.mpf(1)]
    ts = [iv.mpf(-1), iv.mpf(0), iv.mpf(1)]
    M = iv.exp(iv.mpf(RHO_X)) / 5
    w15 = (15 + 1) * 15 * (15 - 1)
    worst = [0.0, 0.0, 0.0]
    for t in ("-0.9", "-0.5", "-0.01", "0.01", "0.5", "0.9"):
        for dxs in ("0", "0.01", "0.03", "0.045"):
            tm, d = mp.mpf(t), mp.mpf(dxs)
            ex = mp.exp(d)                                  # x - x_c = d, real
            om = (tm + 1) * tm * (tm - 1)
            dom = 3 * tm * tm - 1
            E = ex * om / (w15 * (15 - tm))
            Et = ex / w15 * (dom / (15 - tm) + om / (15 - tm) ** 2)
            Ex = E                                           # d/dx e^(x - x_c) = e^(x - x_c)
            b = hermite(M, ts, iv.mpf(t), iv.mpf(dxs))
            if mut:
                b = [v / 30 for v in b]
            for n, (tr, bd) in enumerate(zip((E, Et, Ex), b)):
                worst[n] = max(worst[n], float(abs(tr) / bd))
    check("D1", max(worst) < 1, f"Hermite's bounds dominate the exact remainder of e^(x - x_c)/(15 - t) at 24 points:"
                                f" largest |true|/bound for E, dE/dt, dE/dx {worst[0]:.3g}, {worst[1]:.3g}, "
                                f"{worst[2]:.3g}")
    _ = ts_mp


def contains(z, v):
    """the rectangle z contains the complex number v"""
    return lo(z.re) <= v.real <= hi(z.re) and lo(z.im) <= v.imag <= hi(z.im)


def truth_inside(P, kb_mp, model, Ac, wc):
    """D2: the node enclosures contain the exact G(x, t_i) and dG/dx(x, t_i) at x_c and x_c +- 0.04; D3: the model's
    enclosures of G, dG/dA, dG/dw at 9 points of the box h = 1e-4 contain the planted function's exact values"""
    ok2, ok3 = True, True
    with mp.workdps(60):
        for nd in model.nodes:
            t = mp.mpf(lo(nd["t"]))
            for dx in ("0", "0.04", "-0.04"):
                u = iv.mpf(dx)
                x = mp.mpf(Ac) ** 2 + mp.mpf(dx)
                N, Np = model.node(nd, u, hi(iv.mpf(Ac) ** 2 + u))
                g = P.G(x, t, kb_mp)
                gp = mp.diff(lambda s: P.G(s, t, kb_mp), x)
                ok2 = ok2 and contains(N, g) and contains(Np, gp)
        for da in (-1, 0, 1):
            for dw in (-1, 0, 1):
                A = mp.mpf(Ac) + da * mp.mpf("0.9e-4")
                w = mp.mpf(wc) + dw * mp.mpf("0.9e-4")
                f = lambda a, ww: P.G(a * a, (ww - 1) * 100, kb_mp)
                G, GA, Gw = model.enclose(iv.mpf(A), iv.mpf(w))
                ok3 = ok3 and contains(G, f(A, w)) and contains(GA, mp.diff(lambda a: f(a, w), A)) \
                    and contains(Gw, mp.diff(lambda ww: f(A, ww), w))
    check("D2", ok2, "the node enclosures G_K +- (delta + tail) contain the exact planted G and dG/dx at the nodes")
    check("D3", ok3, "the model's enclosures of G, dG/dA, dG/dw contain the exact planted values at 9 points of the box")


# ------------------------------------------------------------------------------------ run

def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    mutate = opts.get("mutate")
    if not args or args[0] not in ("real", "planted"):
        print(__doc__)
        sys.exit(2)
    stage = args[0]
    global HT, M_STATED, A_C
    want = {"box": ("C1",), "tail": ("C1",), "homega": ("C1",), "coef": ("C1",), "hermite": ("D1",),
            "stated": ("R1", "R2", "R3", "R4", "R5"), "round": ("W1",)}
    if mutate is not None and (mutate not in want or (mutate == "hermite" and stage == "real")
                               or (mutate in ("stated", "round") and stage == "planted")):
        raise SystemExit(f"mutations: {', '.join(want)} (hermite: planted only; stated, round: real only)")
    units = HALF_UNIT if mutate == "round" else ROUND_UNITS  # round: exactly half a unit, no allowance
    if mutate == "stated":                                  # each stated constant one unit off in its last digit
        HT, M_STATED, A_C = {"C": "46.9", "r": "0.891", "b": "4.80"}, "0.108", "2.719205325337"
    print(f"entire_cert_omega_check {stage}" + (f", mutate {mutate}" if mutate else "")
          + f"; mpmath {mp.__version__}, iv.prec {iv.prec}; python {sys.version.split()[0]}")
    assert "flint" not in sys.modules
    ht = dict(HT)
    if stage == "real":
        kb = CI(iv.mpf(KBAR[0]), iv.mpf(KBAR[1]))
        coef = (lambda s, rad: rad[:K] + [iv.mpf(s[K].absup())]) if mutate == "coef" else None
        nodes, rads, info = real_nodes(coef, units)
        if mutate == "stated":
            info = {w: [v * 1.01 for v in vals] for w, vals in info.items()}
        rules_check(nodes, rads, info, kb)
        print("the strings' rounding (amp_flint_par.py's writer; exact, in fractions)")
        writer_check(units)
        Ac, wc = A_C, W_C
        An, wn = newton_centre(nodes, kb)
        check("R4", abs(An - mp.mpf(Ac)) < mp.mpf("1e-12") and abs(wn - mp.mpf(wc)) < mp.mpf("1e-12"),
              f"the zero of the midpoint model by Newton, A {mp.nstr(An, 16)}, w {mp.nstr(wn, 16)}, rounds to the stated "
              f"centre ({Ac}, {wc})")
        Mr, Mraw = m_rule(nodes, kb, I(Ac) * I(Ac))
        check("R5", mp.mpf(Mr) == mp.mpf(M_STATED), f"(H_omega)'s M by the rule: 4 x {mp.nstr(Mraw, 5)} = {Mr} "
                                                    f"(stated {M_STATED})")
        M = iv.mpf(M_STATED)
    else:
        P = Planted()
        kb_mp = mp.mpc("1.01", "0.625")
        kb = CI(iv.mpf("1.01"), iv.mpf("0.625"))
        nodes = planted_nodes(P, kb)
        if mutate == "coef":
            nodes = [dict(nd, rad=nd["rad"][:K] + [iv.mpf(nd["s"][K].absup())]) for nd in nodes]
        ht = planted_constants(P, kb_mp, nodes)
        An, wn = newton_centre(nodes, kb, "2.72", "0")
        Ac, wc = mp.nstr(An, 13), mp.nstr(wn, 13)
        xc = I(Ac) * I(Ac)
        M = iv.mpf(torus_bound(P, kb, xc))
        print(f"planted: kbar 1.01 + 0.625i; exact (H_T) C {ht['C']}, r {ht['r']}, b 1; rigorous torus bound M "
              f"{mp.nstr(hi(M), 4)}; centre {Ac}, {wc}")
        domination(mutate == "hermite")
    if mutate == "tail":
        ht = dict(ht, C=str(mp.mpf(ht["C"]) * 10 ** 5))
    if mutate == "homega":
        M = M * 10 ** 4
    model = Model(nodes, kb, ht, M, Ac)
    xc = model.xc
    if stage == "planted":
        truth_inside(P, kb_mp, model, Ac, wc)
    else:
        round_report(model, units)
    T0, T0p = tail(ht, xc)
    print(f"(H_T) tail at x_c {mp.nstr(T0, 3)}, its x-derivative {mp.nstr(T0p, 3)}")
    E0 = hermite(M, model.ts, (I(wc) - 1) * 100, iv.mpf(0))
    print(f"(H_omega) at the centre: |E| <= {mp.nstr(E0[0], 3)}, |dE/dw| <= {mp.nstr(100 * E0[1], 3)}")
    wbox = str(mp.mpf(wc) + 3 * mp.mpf(H)) if mutate == "box" else wc
    res = krawczyk(model, Ac, wbox, H)
    report("C1: ", res, H)
    check("C1", res[0], f"K(X) in the interior of X at h = {H}")
    if stage == "planted" and mutate is None:
        true = (iv.sqrt(iv.mpf("7.4")), 1 + iv.mpf("0.0003") / 100)
        inside = all(lo(res[1][i]) < lo(true[i]) and hi(true[i]) < hi(res[1][i]) for i in range(2))
        check("P1", res[0] and inside, "the planted zero (sqrt 7.4, 1.000003) lies in K(X)")
    if mutate is None:
        r5 = krawczyk(model, Ac, wc, "1e-5")
        report("scan: ", r5, "1e-5")
    if mutate is None:
        ok = all(CHECKS.values())
        print("ALL PASS" if ok else "NOT all checks pass: " + ", ".join(k for k, v in CHECKS.items() if not v))
    else:
        fired = all(not CHECKS.get(n, True) for n in want[mutate])
        print(f"{'PASS' if fired else 'FAIL'} (mutation {mutate}: {', '.join(want[mutate])} expected to fail, "
              f"{'they did' if fired else 'not all did'})")
        ok = fired
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
