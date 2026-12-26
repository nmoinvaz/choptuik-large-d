#!/usr/bin/env python3
"""f_c != f_1 at kappa = infinity for every real n >= 4 (notes/NO_ECHO_EVERY_REAL_D.md, #1326).

    python no_echo_every_real_D.py --procs=2 --csv=no_echo_every_real_D.csv
    python no_echo_every_real_D.py --mutate=same|coef|drop|lemma|sheet|hull     # each must exit 1

n = D - 2, m = 1/sqrt(n) in [0, 1/2], t = 1 + w, z = t^2/(1 - t^2), q = z/m, omega = (z - ln(1 + z))/(2 m^2).
    (E)  de/domega = e/(1 + e)^2 + c e + a,  1 + e = (w + psi)/(t - 1/t),  u = 1 + m q,  a = u/q^2,
         c = (2 u - 1)/q^2,  dq/domega = 2 u/q,  du/domega = 2 m u/q.
The cone's solution f_1 is continued through Im omega >= 0 and the center's f_c through Im omega <= 0, each from large
Re omega, where the note's barrier lemma gives |e| <= 0.12. The lemma does |omega| >= 20. This program does the rest,
in ball arithmetic (python-flint), for each piece of m and each of the two solutions (|Im omega| = h below):
  1. the path: the line h = 1 from Re omega = 22 to -1, then down the line Re omega = -1 to the real axis;
  2. strips of h in [0, 1]: a row from Re omega = -1 to -21;
  3. strips of h in [1, min(21, n pi/2)] (21 for f_1): a row from Re omega = 22 to -21;
  4. |e| <= 0.12 on the whole strip at the left end of every row, from where the lemma goes on.
A row runs at the middle height of its strip. A Picard box about each step's rectangle covers the rest of the strip,
e being analytic in omega. Then e of f_1 and e of f_c at omega = -1 are two disjoint balls, so f_1 != f_c.
Steps: Taylor series of order 8 with the integral remainder, in the box of its coefficient, on a Picard enclosure. A
step carries e at the mid m, with a radius for other starts (by the derivative along the flow), and de/dm as a ball,
so one run covers every m of its piece. A root of q(omega) is certified by Krawczyk's test (R. Krawczyk, Computing 4
(1969) 187), in arb (F. Johansson, IEEE Trans. Comput. 66 (2017) 1281).
Controls that must fail: --mutate=same (f_1 by two paths instead of f_1 and f_c), coef (c times 1.001: the exact
solution at n = 4 and the other program's value at n = 1000 are then missed), drop (one row left out), lemma (R = 12),
sheet (the starts of a piece are offered a root on the next sheet of the logarithm), hull (Krawczyk's derivative over
the box alone: a box without a root is then returned for y^2 = 3/4)."""
import cmath
import copy
import csv
import math
import sys
import time
from pathlib import Path

from flint import acb, acb_series, arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
MUT = kw.get("mutate")
PREC, N = 80, 8
TOL = 1e-6                                         # the largest Taylor remainder of a step
ctx.prec = PREC
X, XS = 21, 22                                     # computed |Re omega| <= X; rows start at Re omega = XS
A, B = 1.0, 1.0                                    # the comparison point omega = -A, the path's height B
EMAX = arb("0.12")                                 # the barrier of the lemma
NEXT_SHEET = False                                 # --mutate=sheet, while a piece is computed
I = acb(0, 1)
UNIT = acb(arb("0.5", "0.5"), 0)                   # [0, 1]


class Stop(Exception):
    pass


def disc(r):
    return acb(arb(0, r), arb(0, r))


def hull(a, b):
    mid, rad = (a + b) / 2, abs(a - b).upper() / 2
    return arb(mid.mid(), (rad + mid.rad()).upper())


def widen(w):
    return acb(arb(w.real.mid(), w.real.rad() * 1.2 + arb("1e-18")), arb(w.imag.mid(), w.imag.rad() * 1.2 + arb("1e-18")))


def split(v):
    mid = acb(v.real.mid(), v.imag.mid())
    return mid, abs(v - mid).upper()


def sqrtb(z):
    """the principal root, by the mean value: acb.sqrt of a wide ball is far too wide"""
    mid, rad = split(z)
    low = abs(mid) - rad
    if bool(low > 0) and (bool(mid.real > 0) or bool(abs(mid.imag) > rad)):
        return mid.sqrt() + disc(rad / (2 * low.sqrt()))
    return z.sqrt()


# ------------------------------------------------------------------ g(z) = (z - ln(1 + z))/z^2 = int_0^1 t/(1 + t z)

def series_g(z):
    total, p = acb(0), acb(1)
    for k in range(32):
        total += p / (k + 2)
        p *= -z
    return total + disc(2 * abs(z).upper() ** 32)


def series_dg(z):
    total, p = acb(0), acb(1)
    for k in range(32):
        total += -(k + 1) * p / (k + 3)
        p *= -z
    return total + disc(4 * 33 * abs(z).upper() ** 32)


def log1(z):
    """ln(1 + z), continued from the upper half plane across z < -1"""
    w = 1 + z
    return (-w).log() + I * arb.pi() if bool(w.real < 0) else w.log()


def far_g(z):
    return (z - log1(z)) / (z * z)


def far_dg(z):
    return 1 / (z * (1 + z)) - 2 * far_g(z) / z


def g_point(z):
    return series_g(z) if bool(abs(z) < arb("0.5")) else far_g(z)


def dg_point(z):
    return series_dg(z) if bool(abs(z) < arb("0.5")) else far_dg(z)


def clearance(mid, rad):
    """a lower bound of |1 + t z| for 0 <= t <= 1 and |z - mid| <= rad"""
    re = mid.real
    if bool(re >= 0):
        d = arb(1)
    elif bool(abs(mid) * abs(mid) <= -re):
        d = abs(1 + mid)
    else:
        d = abs(mid.imag) / abs(mid)
    return d - rad


def gfun(z):
    mid, rad = split(z)
    d = clearance(mid, rad)
    if bool(d > arb("0.05")):
        return g_point(mid) + disc(rad / (3 * d * d))          # |g'| <= 1/(3 d^2)
    if bool(abs(z) < arb("0.5")):
        return series_g(z)
    return far_g(mid) + far_dg(z) * (z - mid)


def gprime(z):
    mid, rad = split(z)
    d = clearance(mid, rad)
    if bool(d > arb("0.05")):
        return dg_point(mid) + disc(rad / (2 * d * d * d))     # |g''| <= 1/(2 d^3)
    if bool(abs(z) < arb("0.5")):
        return series_dg(z)
    zz = z * (1 + z)
    second = -(1 + 2 * z) / (zz * zz) - 2 * far_dg(z) / z + 2 * far_g(z) / (z * z)
    return far_dg(mid) + second * (z - mid)


# ------------------------------------------------------------------ q(omega)

def expm1(v):
    return v.exp() - 1


def krawczyk(x, res, slope, derivative, failed):
    """a ball holding the root near x of an equation with value res at x (all parameters) and derivative(box). The
    mean value from x needs the derivative on the segments from x, so it is taken over the hull of the box and x"""
    def over(b):
        return derivative(b if MUT == "hull" else b.union(x))
    base = x - res / slope
    box = base
    for _ in range(15):
        trial = widen(box)
        box = base + (1 - over(trial) / slope) * (trial - x)
        if trial.contains(box):
            for _ in range(3):                                 # the root is in every further image
                k = base + (1 - over(box) / slope) * (box - x)
                if not box.contains(k):
                    break
                box = k
            return box
        if not (box.is_finite() and bool(abs(box - x).upper() < 1 + abs(x))):
            break
    raise Stop(failed)


def flt(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))


def log_root(m, w, guess):
    """the same q by L = ln(1 + z), z = m q: exp(L) - 1 - L = 2 w m^2, whose right side holds m and w only once;
    for |z| not small, near the center (z = -1) as well"""
    mm, wm = m.mid(), acb(w.real.mid(), w.imag.mid())
    c = 2 * wm * mm * mm
    near_center = bool(abs(1 + mm * guess) < arb("0.5")) and bool(c.real > arb("0.25"))
    L = mm * guess - c if near_center else log1(mm * guess)    # z = -1 + exp(L), L = -1 - c + exp(L)
    L, fc_ = flt(L), flt(c)
    for _ in range(60):                                        # Newton in floats: Krawczyk certifies the result
        v = cmath.exp(L)
        d = (v - 1 - L - fc_) / (v - 1) if abs(L) > 1e-2 else (L * L * (0.5 + L / 6 + L * L / 24) - fc_) / (v - 1)
        L -= d
        if abs(d) < 1e-15 * (1 + abs(L)):
            break
    L = acb(L.real, L.imag)
    failed = "no root in L at omega = %s, m = %s" % (w.str(5), m.str(5))
    k = krawczyk(L, expm1(L) - L - 2 * w * m * m, expm1(L), expm1, failed)
    q, u = expm1(k) / m, k.exp()
    if not bool(m.rad() > 0):
        return q, u
    # q = z/m takes m twice, so the quotient is far wider than the roots: the mean value in m about mm is not
    k0 = krawczyk(L, expm1(L) - L - 2 * w * mm * mm, expm1(L), expm1, failed)
    if not k.contains(k0):                                     # the root at mm must be the one of the family k
        return q, u
    q_m, u_m = by_m(q, u, w, m)
    dm = arb(0, m.rad())
    return expm1(k0) / mm + q_m * dm, k0.exp() + u_m * dm


def root(m, w, guess, depth=0):
    """balls holding the root q of q^2 g(mq) = 2 w near guess and u = 1 + mq, for all m and w of the balls, by
    Krawczyk's test; a ball of m too wide for one test is halved and the two enclosures joined"""
    try:
        return root_once(m, w, acb(guess))
    except Stop:
        if depth >= 4 or not bool(m.rad() > 0):
            raise
        lo, mid, hi = m.lower(), m.mid(), m.upper()
        left, right = root(hull(lo, mid), w, guess, depth + 1), root(hull(mid, hi), w, guess, depth + 1)
        return left[0].union(right[0]), left[1].union(right[1])


def root_once(m, w, q):
    mm, wm = m.mid(), acb(w.real.mid(), w.imag.mid())
    if bool(m.lower() > 0) and bool(abs(mm * q) > arb("0.5")):
        return log_root(m, w, q)
    fm, fw, v = float(mm), flt(wm), flt(q)
    for _ in range(40):                                        # Newton in floats: Krawczyk certifies the result
        z = fm * v
        g = sum((-z) ** k / (k + 2) for k in range(24)) if abs(z) < 0.2 else (z - cmath.log(1 + z)) / (z * z)
        d = (v * v * g - 2 * fw) * (1 + z) / v                 # d/dq (q^2 g(mq)) = q/(1 + mq)
        v -= d
        if abs(d) < 1e-15 * (1 + abs(v)):
            break
    q = acb(v.real, v.imag)
    res = q * q * gfun(mm * q) - 2 * w
    if bool(m.rad() > 0):
        res += q * q * q * gprime(m * q) * arb(0, m.rad())    # d/dm = q^3 g'(mq), by the mean value
    q = krawczyk(q, res, q / (1 + mm * q), lambda box: 1 / (1 / box + m),
                 "no root at omega = %s, m = %s" % (w.str(5), m.str(5)))
    return q, 1 + m * q


def next_sheet(m, w):
    """a certified root (q, u) whose L = ln(1 + mq) is on the next branch, Im L near 2 pi; for --mutate=sheet"""
    c = 2 * flt(w) * float(m.mid()) ** 2
    L = 2j * cmath.pi
    for _ in range(200):                                       # L = ln(c + 1 + L) + 2 pi i contracts onto it
        L = cmath.log(c + 1 + L) + 2j * cmath.pi
    L = acb(L.real, L.imag)
    k = krawczyk(L, expm1(L) - L - 2 * w * m * m, expm1(L), expm1, "no root on the next sheet")
    return expm1(k) / m, k.exp()


def principal(m, w, u):
    """whether the certified root u = 1 + mq of omega = w is on the sheet of the principal logarithm. Its L, with
    exp L = u and exp L - 1 - L = 2 w m^2, is u - 1 - 2 w m^2, and 0 < Im L < pi says L = ln u with Im z > 0. A ball
    of m that reaches 0, where L = 0, takes |z| < 1/2 instead: no other sheet has a root there for such small w m^2"""
    if not bool(m.lower() > 0):
        return bool(abs(u - 1).upper() < arb("0.5")) and bool(abs(2 * w * m * m).upper() < 1)
    L = u - 1 - 2 * w * m * m
    return bool(L.imag > 0) and bool(L.imag < arb.pi())


def same_root(flow, root_, m):
    """whether the root that the step's box (q, u) holds is the one that Krawczyk's (q, u) holds. On the hull H of the
    two, the derivative of the equation over its value at the root must have a positive real part: then it takes no
    value twice there (Noshiro, Warschawski). By the center the variable is u, with u - 1 - ln u = 2 omega m^2, else
    q, with q^2 g(mq) = 2 omega"""
    (Q, U), (q, u) = flow, root_
    if bool(abs(u) < arb("0.5")):
        H, at = U.union(u), acb(u.real.mid(), u.imag.mid())
        ratio, height_ = (H - 1) * inv(H) * at / (at - 1), H.imag.rad()
    else:
        H, at = Q.union(q), acb(q.real.mid(), q.imag.mid())
        ratio, height_ = H * inv(1 + m * H) * (1 + m.mid() * at) / at, m.upper() * H.imag.rad()
    # two roots on different branches of the logarithm differ by at least pi in the imaginary part of u = 1 + mq
    return bool(ratio.real > 0) and bool(2 * height_ < 3)


def q_guess(m, w, side):
    """a float start for the root"""
    if abs(m) < 1e-9:
        return side * 2 * cmath.sqrt(w)
    c = 2 * w * m * m
    if abs(c) < 1:
        z = cmath.sqrt(2 * c) * side + 2 * c / 3
    elif side < 0 and c.real > 0.2:
        u = 0j                                                 # near the center: u = exp(u - 1 - c), |u| < 1/2
        for _ in range(100):
            u = cmath.exp(u - 1 - c)
        return (u - 1) / m
    else:
        z = c + cmath.log(1 + c)
    for _ in range(100):
        step = (z - cmath.log(1 + z) - c) * (1 + z) / z
        z -= step
        if abs(step) < 1e-14 * (1 + abs(z)):
            break
    return z / m


# ------------------------------------------------------------------ Taylor steps of (E), rows of omega

CF = arb("1.001") if MUT == "coef" else arb(1)       # the factor on c


def inv(z):
    """1/z for a wide ball: the image of its disc is a disc. acb's own division is far wider on such balls"""
    x, y, rx, ry = z.real.mid(), z.imag.mid(), z.real.rad(), z.imag.rad()
    rho = (rx * rx + ry * ry).sqrt().upper()
    d = x * x + y * y - rho * rho
    if not bool(d > 0):
        return acb(arb("nan"), arb("nan"))
    r = arb(0, (rho / d).upper())
    return acb(x / d + r, -y / d + r)


def fc(p, u):
    """c = (1 + 2 m q)/q^2 = (2 u - 1)/q^2 with p = 1/q; a = u/q^2"""
    return p * p * (2 * u - 1) * CF


def fe(p2, u, e):
    """de/domega on series, with p2 = 1/q^2"""
    return e / ((1 + e) * (1 + e)) + p2 * ((2 * u - 1) * CF * e + u)


def fe_ball(p, u, e):
    """de/domega on balls, with p = 1/q and e/(1 + e)^2 = s (1 - s), s = 1/(1 + e)"""
    s = inv(1 + e)
    return s * (1 - s) + p * p * ((2 * u - 1) * CF * e + u)


def fq(q, u):
    return 2 * u / q


def series_e(start, H, m):
    """the series in t of q, u, e along omega0 + t H"""
    q0, u0, e0 = start
    ctx.cap = 1
    q, u, e = acb_series([q0]), acb_series([u0]), acb_series([e0])
    for k in range(N + 1):                                     # one more coefficient is right after each pass
        ctx.cap = k + 2
        flow = H * fq(q, u)
        q, u = acb_series([q0]) + flow.integral(), acb_series([u0]) + (m * flow).integral()
    p2 = 1 / (q * q)
    for k in range(N + 1):
        ctx.cap = k + 2
        e = acb_series([e0]) + (H * fe(p2, u, e)).integral()
    return q, u, e


def disc_of(c, r, d, sd, m):
    """a disc (center, radius) holding e = c + eps + (m' - m0) d(m') for every m' of the ball m"""
    mid = c.mid()
    return mid, (abs(c - mid).upper() + r + (abs(d).upper() + sd) * m.rad()).upper()


def apriori_e(q0, u0, c0, r0, H, m):
    """balls Q and U and a disc for e holding the solution on omega + [0, 1] H, for every start q in q0, u in u0 and
    e in the disc |e - c0| <= r0: (Q, U, a ball holding e, sup |e|), or None. Picard: a set that the integral map
    takes into itself holds the solution"""
    S = H * UNIT
    flow = S * 2 * u0 * inv(q0)
    Q, U = widen(q0 + flow), widen(u0 + m * flow)
    for _ in range(10):
        flow = S * 2 * U * inv(Q)
        V, Y = q0 + flow, u0 + m * flow
        if Q.contains(V) and U.contains(Y):
            break
        Q = Q if Q.contains(V) else widen(Q.union(V))          # widen only what does not yet hold its image
        U = U if U.contains(Y) else widen(U.union(Y))
        if not (Q.is_finite() and U.is_finite()):
            return None
    else:
        return None
    p = inv(Q)
    p2 = p * p
    A, C = p2 * U, p2 * (2 * U - 1) * CF                       # de/domega = e/(1 + e)^2 + C e + A
    w0 = 1 + c0
    h = abs(H).upper()
    rho = r0
    for _ in range(10):
        den = abs(w0) * abs(w0) - rho * rho                    # s = 1/(1 + e) on the disc: center a, radius b
        if not bool(den > 0):
            return None
        a, b = w0.conjugate() / den, rho / den
        value = a * (1 - a) + C * c0 + A
        spread = (abs(1 - 2 * a) * b + b * b + abs(C) * rho)
        new = (r0 + h * (abs(value).upper() + spread.upper())).upper()
        if bool(new <= rho):
            return V, Y, c0 + disc(new), (abs(c0) + new).upper()
        rho = (new * arb("1.05") + arb("1e-18")).upper()
        if not bool(rho < 2):
            return None
    return None


def tighter(a, b):
    """of two balls holding the same values, the narrower"""
    return b if b.is_finite() and not (a.is_finite() and bool(a.rad() <= b.rad())) else a


def by_m(q, u, w, m):
    """dq/dm and du/dm at fixed omega, from q^2 g(mq) = 2 omega: both dq/dm = -q^2 u g'(mq) and, without the
    logarithm, dq/dm = -q/m + 4 omega u/(mq), du/dm = 4 omega u/q. The first is wide by mq = -1 and the second cancels
    near mq = 0, so each part takes the narrower"""
    q_m = -q * q * u * gprime(u - 1)
    u_m = q + m * q_m
    if not bool(m.lower() > 0):
        return q_m, u_m
    p_m = -q / m + 4 * w * u / (m * q)
    v_m = 4 * w * u / q
    return (acb(tighter(q_m.real, p_m.real), tighter(q_m.imag, p_m.imag)),
            acb(tighter(u_m.real, v_m.real), tighter(u_m.imag, v_m.imag)))


def step_e(state, w0, H, m):
    """one step from omega = w0 to w0 + H, for every m of the ball and every omega of w0 and H.

    state = (q, u at m, q, u at the mid m0, c, r, d, s): e(omega; m) = c + eps + (m - m0) d(m), |eps| <= r,
    |d(m) - d| <= s. c is carried at the exact m0 by its series; a start off by eps stays within exp(x) |eps|, x = the
    largest Re of the integral of F_e; d solves d' = F_e d + F_m.
    Returns (q at m0 by series, c, r, d, s, box of e on the step), or None."""
    q, u, q0, u0, c, r, d, sd = state
    m0 = m.mid()
    box = apriori_e(q, u, *disc_of(c, r, d, sd, m), H, m)
    if box is None:
        return None
    Q, U, E, rho = box                                         # every solution, on the whole step
    if not bool(rho < arb("0.9")):
        return None
    p = inv(Q)
    C = fc(p, U)
    s = inv(1 + E)
    F_e = s * s * (2 * s - 1) + C
    x = (H * F_e).real.upper()
    angle = 4 * rho.asin()                                    # the same derivative from the disc |e| <= rho alone
    if bool(angle < arb("1.5")):
        k = 1 - rho
        high = (1 + rho) / (k * k * k)
        low = (1 - rho) / ((1 + rho) * (1 + rho) * (1 + rho)) * angle.cos()
        part = acb(hull(low, high), arb(0, (high * angle.sin()).upper()))
        other = (H * (part + C)).real.upper()
        if bool(other < x):
            x, F_e = other, part + C
    if not bool(x < arb("0.5")):
        return None
    qr, ur, er = series_e((Q, U, E), H, m0)
    if not bool(abs(er[N + 1]).upper() < TOL):
        return None
    qc, uc, ec = series_e((q0, u0, c), H, m0)
    q1 = sum((qc[k] for k in range(N, -1, -1)), acb(0)) + qr[N + 1]
    e1 = sum((ec[k] for k in range(N, -1, -1)), acb(0)) + er[N + 1]
    mid, rad = split(e1)
    # F_m = dc/dm e + da/dm along q(m), u(m), with a = u/q^2, c = (2u - 1)/q^2
    q_m, u_m = by_m(Q, U, w0 + H * UNIT, m)
    F_m = p * p * (u_m * (1 + 2 * E) - 2 * p * q_m * ((2 * U - 1) * E + U))
    dmid, drad = split(d * (H * F_e).exp() + H * (H * F_e * UNIT).exp() * F_m)
    if not (mid.is_finite() and rad.is_finite() and dmid.is_finite() and drad.is_finite()):
        return None
    grow = x.exp()
    return q1, mid, (rad + grow * r).upper(), dmid, (drad + grow * sd).upper(), E, rho, (Q, U)


class Walk:
    """q and e of one solution at omega = x + i side h; a row with w > 0 certifies the strip |h' - h| <= w too:
    e is analytic in omega, so a Picard box about each step's rectangle holds the solution over the strip"""

    def __init__(self, m, side, x, h, seen, start=(acb(0), EMAX, acb(0), arb(0)), w=0.0):
        self.m, self.side, self.x, self.h, self.seen, self.w = m, side, x, h, seen, w
        self.c, self.r, self.d, self.sd = start
        self.last = 1.0                                        # the last step taken
        (self.q, self.u), (self.q0, self.u0) = self.q_at(m, x, h), self.q_at(m.mid(), x, h)
        w0 = acb(x, side * arb(h))
        if NEXT_SHEET and x == float(XS):
            (self.q, self.u), (self.q0, self.u0) = next_sheet(m, w0), next_sheet(m.mid(), w0)
        # which root a start at XS takes: by the center the one with |u| < 1/2, u = 1 + mq, unique there since
        # u = exp(u - 1 - c), c = 2 omega m^2, contracts for Re c > 0.2, and it is the slit's root 0 < u < 1 at h = 0;
        # away from the center the one with Im z > 0 and the principal ln(1 + z), since omega(zeta) maps the upper
        # half plane one to one; Im z > 0 alone holds on the sheets omega + i pi n k as well
        near_center = side < 0 and bool(2 * XS * m * m > arb("0.25"))
        if x == float(XS) and not bool(abs(self.u) < arb("0.5") if near_center else self.q.imag > 0):
            raise Stop("the start at Re omega = %g is not certified on its sheet, h = %g" % (x, h))
        if x == float(XS) and not near_center:
            if not (principal(m, w0, self.u) and principal(m.mid(), w0, self.u0)):
                raise Stop("the start at Re omega = %g has a root on another sheet of ln(1 + z), h = %g" % (x, h))

    def q_at(self, m, x, h, near=None):
        if near is None:
            near = q_guess(float(m.mid()), complex(x, self.side * h), self.side)
        return root(m, acb(x, self.side * arb(h)), near)

    def state(self):
        return self.q, self.u, self.q0, self.u0, self.c, self.r, self.d, self.sd

    def e(self):
        """a ball holding e here, for every m"""
        return self.c + self.d * arb(0, self.m.rad()) + disc(self.r + self.sd * self.m.rad())

    def size(self):
        return abs(self.c) + self.r + (abs(self.d) + self.sd) * self.m.rad()

    def box(self, H):
        """balls of q, u, e over omega + [0, 1] H"""
        return apriori_e(self.q, self.u, *disc_of(self.c, self.r, self.d, self.sd, self.m), H, self.m)

    def go(self, x=None, h=None):
        """to Re omega = x at the same height, or to height h at the same Re omega (both exact)"""
        along_x = x is not None
        target = x if along_x else h
        while (self.x if along_x else self.h) != target:
            at = self.x if along_x else self.h
            sign = 1 if target > at else -1
            step = min(1.0, 0.1 + 0.12 * math.hypot(self.x, self.h), 1.5 * self.last, abs(target - at))
            w0 = acb(self.x, self.side * arb(self.h))
            for _ in range(12):
                new = target if step >= abs(target - at) else at + sign * step
                delta = arb(new) - arb(at)
                H = acb(delta, 0) if along_x else acb(0, self.side * delta)
                o = step_e(self.state(), w0, H, self.m)
                if o is not None and self.w:
                    strip = arb(0, self.w)
                    if self.box(acb(hull(delta, arb(0)), strip)) is None:
                        o = None
                if o is not None:
                    break
                step /= 2
                if self.w and step < 0.01:                     # a strip too wide: split it rather than crawl
                    raise Stop("steps under 0.01 at omega = %g + %g i, side %d, m = %s"
                               % (self.x, self.h, self.side, self.m.str(5)))
            else:
                raise Stop("no step at omega = %g + %g i, side %d, m = %s" % (self.x, self.h, self.side, self.m.str(5)))
            if step < abs(target - at):
                self.last = step
            x2, h2 = (new, self.h) if along_x else (self.x, new)
            q1, self.c, self.r, self.d, self.sd, E, rho, flow = o
            q0, u0 = self.q_at(self.m.mid(), x2, h2, q1.mid())
            q, u = self.q_at(self.m, x2, h2, q1.mid())
            if not (same_root(flow, (q0, u0), self.m.mid()) and same_root(flow, (q, u), self.m)):
                raise Stop("the root left its branch at omega = %g + %g i" % (x2, h2))
            self.q, self.u, self.q0, self.u0, self.x, self.h = q, u, q0, u0, x2, h2
            self.seen["steps"] += 1
            self.seen["emax"] = max(self.seen["emax"], float(rho))
            self.seen["near"] = min(self.seen["near"], float(abs(1 + E).lower()))
            if not bool(self.size() < arb("0.5")):
                raise Stop("the enclosure grew too wide at omega = %g + %g i, side %d, m = %s"
                           % (x2, h2, self.side, self.m.str(5)))

    def left_end(self):
        """on to Re omega = -X, where |e| <= 0.12 must hold over the whole strip"""
        self.go(x=-float(X))
        mid, radius = disc_of(self.c, self.r, self.d, self.sd, self.m)
        left = (abs(mid) + radius).upper()
        if self.w:
            for sign in (1, -1):
                box = self.box(acb(0, sign * self.w))
                if box is None:
                    raise Stop("no box at the left end, height %g" % self.h)
                left = left.max(box[3])
        if not bool(left <= EMAX):
            raise Stop("|e| = %s at the left end, height %g" % (left.str(3), self.h))
        self.seen["left"] = max(self.seen["left"], float(left))


# ------------------------------------------------------------------ (S), at the tip

def fs(s, y, m):
    return y * (y - s) * (y * y + m) / (1 + m * s * s)


def step_s(a, d, c, r, m):
    """y(a + d) from the disc (c, r) at a, along the straight segment: (mid, rad), or None"""
    y0 = c + disc(r)
    s_all = a + d * UNIT
    W = y0 + UNIT * d * fs(s_all, y0, m)
    for _ in range(10):
        W = widen(W)
        V = y0 + UNIT * d * fs(s_all, W, m)
        if W.contains(V):
            break
        W = W.union(V)
        if not W.is_finite() or bool(abs(W).upper() > 60):
            return None
    else:
        return None

    def series(start, t0):
        ctx.cap = N + 2
        s = acb_series([a + d * t0, d], N + 2)
        y = acb_series([start], N + 2)
        for _ in range(N + 1):
            y = acb_series([start], N + 2) + (d * fs(s, y, m)).integral()
        return y

    yr = series(V, UNIT)
    if not bool(abs(yr[N + 1]).upper() < TOL):
        return None
    y = series(c, acb(0))
    y1 = sum((y[k] for k in range(N, -1, -1)), acb(0)) + yr[N + 1]
    dF = d * ((2 * V - s_all) * (V * V + m) + 2 * V * V * (V - s_all)) / (1 + m * s_all * s_all)
    mid, rad = split(y1)
    if not (mid.is_finite() and rad.is_finite()):
        return None
    return mid, (rad + dF.real.upper().exp() * r).upper()


def run_s(s0, s1, c, r, m):
    """y along s0 -> s1 (balls: every segment between them), cut in two while a step fails"""
    cuts = [(0.0, 1.0)]
    while cuts:
        u, v = cuts.pop()
        o = step_s(s0 + (s1 - s0) * arb(u), (s1 - s0) * arb(v - u), c, r, m)
        if o is None or not bool(o[1] < arb("0.3")):
            if v - u < 1e-3:
                raise Stop("no step in s from %s to %s, m = %s, y = %s" % (s0.str(3), s1.str(3), m.str(5), c.str(5)))
            cuts += [((u + v) / 2, v), (u, (u + v) / 2)]
            continue
        c, r = o
    return c, r


def s_of(q):
    """s = sqrt(q), arg q in (-pi/2, 3 pi/2): the variable of (S), ds/dy = y (y - s)(y^2 + m)/(1 + m s^2)"""
    return sqrtb(-I * q) * (I * arb.pi() / 4).exp()


# ------------------------------------------------------------------ one piece of m, one solution

def chained(done, lo, hi):
    return bool(done) and done[0][0] == lo and done[-1][1] >= hi and all(p[1] == q[0] for p, q in zip(done, done[1:]))


def height(m, side):
    """the largest |Im omega| to compute: 21, or less in the center's strip, n pi/2 high"""
    lo = m.lower()
    if side > 0 or not bool(lo > 0):
        return float(X)
    top = arb.pi() / (2 * lo * lo)
    return float(X) if bool(top >= X) else math.nextafter(float(top.upper()), math.inf)


def low_rows(path, seen):
    """down the line Re omega = -A from height B to 0, with a row to the left from the middle of every strip"""
    m, side = path.m, path.side
    done, hi, w = [], B, B / 4
    while hi > 0:
        lo = max(0.0, hi - w)
        mid, half = (lo + hi) / 2, (hi - lo) / 2
        try:
            down = copy.copy(path)
            down.go(h=mid)
            row = copy.copy(down)
            row.w = half
            if row.box(acb(0, arb(0, half))) is None:
                raise Stop("no box on the line Re omega = -A at height %g" % mid)
            row.left_end()
            down.go(h=lo)
        except Stop as err:
            if w < 1e-3:
                raise
            w /= 2
            seen["splits"] += 1
            seen["why"] = str(err)
            continue
        path.__dict__.update(down.__dict__)
        done.append((lo, hi))
        hi, w = lo, min(B / 2, 1.5 * w)
    return done[::-1]


def far_rows(m, side, top, seen):
    """rows in the middle of strips of the heights from B to top, a strip halved while it fails; the strips done"""
    done, a, w = [], B, 0.5
    while a < top:
        b = min(top, a + min(w, 2.0))
        try:
            Walk(m, side, float(XS), (a + b) / 2, seen, w=(b - a) / 2).left_end()
        except Stop as err:
            if w < 1e-3:
                raise
            w = (b - a) / 2
            seen["splits"] += 1
            seen["why"] = str(err)
            continue
        if not (MUT == "drop" and a <= 2.0 < b):
            done.append((a, b))
        a, w = b, 1.3 * (b - a)
    return done


def new_counts():
    return {"emax": 0.0, "near": 9.0, "steps": 0, "left": 0.0, "splits": 0, "why": ""}


def one_side(m, side, height_of_path=B):
    """side = +1: f_1 above; side = -1: f_c below. Returns a dict with e(-A) = e +- er; raises Stop."""
    ctx.prec = PREC
    seen = new_counts()
    path = Walk(m, side, float(XS), height_of_path, seen)
    path.go(x=-A)
    if height_of_path > B:
        path.go(h=B)
    low = low_rows(path, seen)
    top = height(m, side)
    far = far_rows(m, side, top, seen)
    value = path.e()
    c, r = split(value)
    seen.update(e=c, er=r, cover=chained(low, 0.0, B) and chained(far, B, top) and path.h == 0.0)
    return seen


def check_piece(args):
    global NEXT_SHEET
    k, m_lo, m_hi = args
    ctx.prec = PREC
    NEXT_SHEET = MUT == "sheet"
    t0 = time.time()
    m = hull(arb(m_lo), arb(m_hi))
    row = {"k": k, "m_lo": m_lo, "m_hi": m_hi}
    try:
        up = one_side(m, 1)
        dn = one_side(m, 1, 2 * B) if MUT == "same" else one_side(m, -1)
        e1, ec = up["e"] + disc(up["er"]), dn["e"] + disc(dn["er"])
        tests = dict(cover=up["cover"] and dn["cover"], apart=not e1.overlaps(ec))
        row.update(ok=all(tests.values()), failed=" ".join(n for n, v in tests.items() if not v),
                   e1_re=float(up["e"].real.mid()), e1_im=float(up["e"].imag.mid()), e1_r=float(up["er"]),
                   ec_re=float(dn["e"].real.mid()), ec_im=float(dn["e"].imag.mid()), ec_r=float(dn["er"]),
                   gap=float(abs(e1 - ec).lower()), emax=max(up["emax"], dn["emax"]),
                   near=min(up["near"], dn["near"]), left=max(up["left"], dn["left"]),
                   steps=up["steps"] + dn["steps"], splits=up["splits"] + dn["splits"],
                   seconds=round(time.time() - t0, 1))
    except (Stop, AssertionError, ZeroDivisionError) as err:
        row.update(ok=False, failed=str(err), seconds=round(time.time() - t0, 1))
    return row


# ------------------------------------------------------------------ the equations, the lemma, the overlaps

def form():
    """sympy: (S) and (E) from (w + psi)^2 psi' = n ((1 + w) psi - w)"""
    import sympy as sp
    t, u, m = sp.symbols("t u m", positive=True)
    n = 1 / m ** 2
    du = 1 - n * (t ** 2 - 1 - t * u) / u ** 2            # u = w + psi, t = 1 + w
    psi_w = n * ((t * (u - t + 1)) - (t - 1)) / u ** 2    # psi' from the plane equation
    ok = [sp.simplify(du - 1 - psi_w) == 0]
    s = n ** sp.Rational(1, 4) * t / sp.sqrt(1 - t ** 2)
    y = -n ** sp.Rational(1, 4) * sp.sqrt(1 - t ** 2) / u
    dyds = (sp.diff(y, t) + sp.diff(y, u) * du) / sp.diff(s, t)
    ok.append(sp.simplify(dyds - y * (y - s) * (y ** 2 + m) / (1 + m * s ** 2)) == 0)
    e = s / y - 1
    z = m * s ** 2
    w = (z - sp.log(1 + z)) / (2 * m ** 2)
    q = s ** 2
    dedw = (sp.diff(e, t) + sp.diff(e, u) * du) / sp.diff(w, t)
    rhs = e / (1 + e) ** 2 + ((1 + 2 * m * q) * e + 1 + m * q) / q ** 2
    ok.append(sp.simplify(dedw - rhs) == 0)
    ok.append(sp.simplify(sp.diff(q, t) / sp.diff(w, t) - 2 * (1 + m * q) / q) == 0)
    ok.append(sp.simplify(e - (u / (t - 1 / t) - 1)) == 0)
    return all(ok), "(S), (E), dq/domega and 1 + e = u/(t - 1/t), from the plane equation"


def lemma():
    """the inequalities of the barrier lemma, with R = 20 (12 under --mutate=lemma)"""
    R = arb(12 if MUT == "lemma" else 20)
    F0, r = arb("0.9"), EMAX
    a = F0 / R
    cu = 3 * a
    # |1/(n z^2)| <= max over |z| <= 0.98 of |g|/(2R), and 1/(4 |z|^2) beyond
    x = arb("0.98")
    nz = max((-(1 - x).log() - x) / (x * x) / (2 * R), 1 / (4 * x * x))
    cd = 2 * a + nz
    low = (1 - 2 * r * r) / (1 + r) ** 2
    ok = bool(r * (low - cu) > a) and bool(r * (low - cd) > a)
    deriv = (1 - r) / (1 + r) ** 3 * (4 * r.asin()).cos()
    ok &= bool(deriv > cd)
    pi = arb.pi()
    v = (pi - 1) / (2 * pi)
    ok &= bool((1 - v + arb(-1).exp() + pi * v * (1 - v)) / 2 <= F0)
    # rows of the center's solution pass the bottom line n pi/2 < |Im omega| <= X when n < 2 X/pi. At Re omega >= XS
    # it is still the branch |zeta| <= 1/2 of zeta = exp(zeta - 1 - 2 m^2 omega), where the same two bounds hold
    m2 = pi / (2 * X)
    zeta = (-arb("0.5") - 2 * XS * m2).exp()
    zeta = (zeta - 1 - 2 * XS * m2).exp()
    size = 4 * (1 - zeta) * (1 - zeta)                         # n |z|^2 is at least this, n >= 4
    a_far, c_far = zeta / size, 2 * zeta / size + 1 / size
    ok &= bool(a_far <= a) and bool(c_far <= cd)
    return ok, ("lemma: R = %s, |a| <= %.4f, |c| <= %.4f above and %.4f below, Re (1+e)^-2 >= %.4f, derivative %.4f; "
                "past the bottom line |zeta| <= %.4f, |a| <= %.4f, |c| <= %.4f" % (
                    R.str(3, radius=False), float(a), float(cu), float(cd), float(low), float(deriv), float(zeta),
                    float(a_far), float(c_far)))


def exact4():
    """at n = 4 the cone's solution is psi = w: e = (t - 1)/(t + 1), t = sqrt(m q/(1 + m q))"""
    m = arb("0.5")
    seen = new_counts()
    missed, total = [], 0

    def test(p):
        nonlocal total
        ctx.prec = PREC
        t = sqrtb((p.u - 1) / p.u)
        total += 1
        if not p.e().overlaps((t - 1) / (t + 1)):
            missed.append("omega = %g + %g i" % (p.x, p.h))
    try:
        path = Walk(m, 1, float(XS), B, seen)
        for x in (8.0, 1.0, -A):
            path.go(x=x)
            test(path)
        for h in (0.5, 0.0):
            path.go(h=h)
            test(path)
            row = copy.copy(path)
            for x in (-8.0, -float(X)):
                row.go(x=x)
                test(row)
        for h in (3.0, 9.0, 21.0):
            row = Walk(m, 1, float(XS), h, seen)
            for x in (8.0, -1.0, -float(X)):
                row.go(x=x)
                test(row)
    except Stop as err:
        missed.append(str(err))
    return not missed, "n = 4: the exact solution psi = w in %d enclosures%s" % (
        total, "" if not missed else "; %d missed, first at %s" % (len(missed), missed[0]))


def overlap1000():
    """e(-A) at n = 1000 against the other program's (no_echo_tip.py): its y(0), from the far contraction, carried
    by (S) from s = 0 to the point s of omega = -A"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import no_echo_tip as other
    sys.argv = argv
    ctx.prec = 90
    m90 = 1 / arb(1000).sqrt()
    theirs = [other.tip(acb(k * m90)) for k in (1, -1)]
    ctx.prec = PREC
    m = 1 / arb(1000).sqrt()
    y0 = [theirs[0][0] + disc(theirs[0][1]), I * (theirs[1][0] + disc(theirs[1][1]))]
    ok, text = True, []
    for side, y in zip((1, -1), y0):
        path = Walk(m, side, float(XS), B, new_counts())
        path.go(x=-A)
        path.go(h=0.0)
        s = s_of(path.q)
        c, r = run_s(acb(0), s, *split(y), m)
        e, mine = s / (c + disc(r)) - 1, path.e()
        ok &= e.overlaps(mine)
        text.append("%s against %s" % (mine.str(6), e.str(6)))
    return ok, "n = 1000: e(-1) of f_1 %s; of f_c %s" % tuple(text)


def planted_root():
    """Krawczyk's test from a point outside its boxes: y^2 = 3/4 from x = 1, the residual a ball as in root(). With
    the derivative over the box alone it returns a box near 0.854, which holds no root"""
    try:
        box = krawczyk(acb(1), acb(arb("0.25", "0.001")), acb(2), lambda y: 2 * y, "no root of y^2 = 3/4")
    except Stop as err:
        return False, str(err)
    ok = bool(box.contains(acb(arb("0.75").sqrt())))
    return ok, "the root test from a point outside its box, y^2 = 3/4 from x = 1: %s %s sqrt(3)/2" % (
        box.str(6), "holds" if ok else "does not hold")


def other_root():
    """the root test on the two roots near omega = 0: it must take each for itself and refuse the other"""
    cases = 0
    for m, w in ((arb("0.1"), acb(10, 1)), (arb("0.5"), acb(3, 1)), (arb("0.05"), acb(-4, 2))):
        a, b = (root(m, w, q_guess(float(m), complex(float(w.real), float(w.imag)), side)) for side in (1, -1))
        if not (same_root(a, a, m) and same_root(b, b, m) and not same_root(a, b, m) and not same_root(b, a, m)):
            return False, "the root test fails at m = %s, omega = %s" % (m.str(3), w.str(3))
        cases += 1
    return True, "the root test takes each of the two roots for itself and refuses the other, at %d points" % cases


def pieces():
    """[0, 1/2] in 64 pieces of m"""
    return [(j, j / 128, (j + 1) / 128) for j in range(64)]


def main():
    bad = 0

    def say(ok, text):
        nonlocal bad
        bad += not ok
        print(("ok    " if ok else "FAIL  ") + text, flush=True)

    t0 = time.time()
    say(*form())
    say(*lemma())
    say(*planted_root())
    say(*other_root())
    say(*exact4())
    say(*overlap1000())
    todo = pieces()
    if "pieces" in kw:
        todo = [todo[int(x)] for x in kw["pieces"].split(",")]
    elif MUT in ("same", "drop", "sheet"):
        todo = todo[-1:]
    elif MUT:
        todo = []
    rows = []
    procs = int(kw.get("procs", 1))
    assert procs <= 2
    if procs > 1:
        from concurrent.futures import ProcessPoolExecutor
        pool = ProcessPoolExecutor(procs)
        results = pool.map(check_piece, todo)
    else:
        results = map(check_piece, todo)
    for row in results:
        rows.append(row)
        print(row, flush=True)
    if rows:
        good = [r for r in rows if r["ok"]]
        whole = "pieces" not in kw and not MUT
        say(len(good) == len(rows) and (not whole or len(rows) == 64), "%d of %d pieces of m pass%s" % (
            len(good), len(rows), "; they fill [0, 1/2]: every real n >= 4" if whole else ""))
    if "csv" in kw and rows:
        keys = ["k", "m_lo", "m_hi", "ok", "failed", "e1_re", "e1_im", "e1_r", "ec_re", "ec_im", "ec_r", "gap", "emax",
                "near", "left", "steps", "splits", "seconds"]
        with open(kw["csv"], "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
    import flint
    print("python-flint %s, FLINT %s, %d bits, %.0f s" % (flint.__version__, flint.__FLINT_VERSION__, PREC, time.time() - t0))
    print("FAIL" if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
