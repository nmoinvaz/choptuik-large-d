#!/usr/bin/env python3
"""Referee's second program for Proposition E.2 of paper/echofree (D >= 998), in ball arithmetic (python-flint).

Same statement as no_echo_tip.py, other method in all three parts:
  ray     |Theta - pi/4| on arg s = pi/4, |s| <= 4.5.  Each Taylor step is taken at the midpoint in eps and in the start value;
          the remainder is Cauchy's estimate on a Picard disc, and the two radii are carried by bounds of the derivatives.
  sector  no singular point in G, by continuation in eps.  Let y(s, eps) be analytic on G for some eps.  On the boundary of G it
          is bounded for every eps in [-e1, e1] (axis and ray: part ray; three edges: the contraction |h + 1| <= 0.3).  By the
          maximum principle the same bound holds inside, so by Montel the set of such eps is closed; it is open since the
          solution depends analytically on eps.  So eps = 0 is enough, where discs with a Picard bound cover G at 400 bits.
  chain   the constants of item 3, from my own derivation, rounded outward; the sum against pi/4.

  python3 solver/newmath/paper_review_tip.py [ray] [sector] [chain] [--pieces 64] [--csv FILE]
  controls, must exit 1: --mutate sign (ray), gap (sector: five neighboring rows of discs left out), pole (sector: a pole added), rate (chain)
"""
import argparse
import csv
import math
import sys
import time

from flint import acb, acb_mat, arb, ctx

ap = argparse.ArgumentParser()
ap.add_argument("parts", nargs="*", default=["ray", "sector", "chain"])
ap.add_argument("--pieces", type=int, default=64)
ap.add_argument("--k", default="")
ap.add_argument("--csv", default="")
ap.add_argument("--mutate", default="")
args = ap.parse_args()
ctx.prec = 100
E1 = arb("0.0317")
PI = arb.pi()
RAY = acb((PI / 4).cos(), (PI / 4).sin())
fails = []


def say(ok, t):
    print(("ok    " if ok else "FAIL  ") + t, flush=True)
    if not ok:
        fails.append(t)


def U(x):
    return arb(x.abs_upper()) if isinstance(x, arb) else arb(abs(x).upper())


def cmid(z):
    return acb(z.real.mid(), z.imag.mid())


def disc(c, r):
    r = arb(U(r).mid())
    return c + acb(arb(0, r), arb(0, r))


def rad(z):
    return U(z - cmid(z))


def cdot(u, v):
    return (acb_mat(1, len(u), u) * acb_mat(len(v), 1, v))[0, 0] if u else acb(0)


# ------------------------------------------------------------------ y' = y (y - s)(y^2 + e)/(1 + e s^2)
SGN = -1 if args.mutate == "sign" else 1


def coeffs(s0, y0, e, n):
    """Taylor coefficients at s0 (point data, balls of rounding size)."""
    y = [y0]
    y2, g1, g2, num, d = [], [], [], [], [1 + e * s0 * s0, 2 * e * s0, e]
    for k in range(n):
        y2.append(cdot(y, y[::-1]))
        g1.append(y2[k] - (s0 * y[k] + (y[k - 1] if k else 0)))          # y^2 - s y
        g2.append(y2[k] + (e if k == 0 else 0))
        num = SGN * cdot(g1, g2[::-1])
        r = num - sum(((i) * y[i] * d[k + 1 - i] for i in range(max(1, k - 1), k + 1) if k + 1 - i <= 2), acb(0))
        y.append(r / ((k + 1) * d[0]))
    return y


def f(s, y, e):
    return SGN * y * (y - s) * (y * y + e) / (1 + e * s * s)


def fy(s, y, e):
    return SGN * ((2 * y - s) * (y * y + e) + 2 * y * y * (y - s)) / (1 + e * s * s)


def fe(s, y, e):
    return SGN * y * (y - s) * (1 - y * y * s * s) / (1 + e * s * s) ** 2


def picard(s0, y0, e, rho):
    """W with |y(s) - y0| <= W for |s - s0| <= rho, for the ball y0; None if not found"""
    W = U(f(s0, y0, e)) * rho * arb("1.3") + arb("1e-30")
    for _ in range(12):
        F = U(f(disc(s0, rho), disc(y0, W), e))
        if F * rho < W:
            return W
        W = U(F * rho * arb("1.15"))
        if not W < 3:
            return None
    return None


def step(s0, H, sets, e0, de, N, quad=False):
    """sets = [(midpoint, radius)].  Returns the sets at s0 + H and the increment of int Q ds for the pair."""
    e = e0 + acb(arb(0, de)) if de > 0 else e0
    rho = arb((U(H) * arb("2.000001")).mid())
    out, info = [], []
    for c, r in sets:
        W = picard(s0, disc(c, r), e, rho)
        if W is None:
            return None
        co = coeffs(s0, c, e0, N)
        val = acb(0)
        for x in reversed(co):
            val = val * H + x
        rem = W * arb(2) ** (-N)                                          # sum_{k>N} W 2^-k
        S = s0 + H * arb("0.5", "0.5")
        Y = disc(c, r + W)                                                # crude tube on the segment, refined once
        Y = disc(c, r + U(f(S, Y, e)) * U(H))
        g = (H * fy(S, Y, e)).real.upper()
        g = U(arb(g).exp())                                               # |dy/dy0| at the end of the step
        g1 = g.max(arb(1))                                                # and anywhere on it
        drift = g1 * U(H) * U(fe(S, Y, e)) * de
        out.append((cmid(val), U(g * r + drift + rem + rad(val))))
        info.append((co, W, Y, U(g1 * r + drift)))
    if not quad:
        return out, None
    # Q = (f(yc) - f(y1))/(yc - y1) - omega'(s), polynomial in yc, y1, s over 1 + e s^2 ; omega' = s^3/(1 + e s^2)
    def Q(s, a, b, e):
        a2, b2 = a * a, b * b
        # y^4 - s y^3 + e y^2 - e s y
        return (SGN * ((a + b) * (a2 + b2) - s * (a2 + a * b + b2) + e * (a + b) - e * s) - s**3) / (1 + e * s * s)
    # quadrature: Gauss is not used; integrate the Taylor polynomials on nodes with Cauchy's remainder for Q on |s-s0| <= rho
    (ca, Wa, Ya, da), (cb, Wb, Yb, db) = info
    D = disc(s0, rho)
    supQ = U(Q(D, disc(sets[0][0], sets[0][1] + Wa), disc(sets[1][0], sets[1][1] + Wb), e))
    qk = series_Q(s0, ca, cb, e0, N)
    val = acb(0)
    for k in range(N - 1, -1, -1):
        val = val * H + qk[k] / (k + 1)
    val = val * H
    rem = supQ * U(H) * arb(2) ** (-N) * 2
    S = s0 + H * arb("0.5", "0.5")
    a, b = Ya, Yb
    den = 1 + e * S * S
    Qa = (3 * a * a + 2 * a * b + b * b - S * (2 * a + b) + e) / den
    Qb = (3 * b * b + 2 * a * b + a * a - S * (2 * b + a) + e) / den
    # numerator + e (a + b - S), numerator split as (a - S)(...) + (b - S)(...) + 0 at a = b = S to keep the ball small
    ua, ub = a - S, b - S
    top = 3 * S * S * (ua + ub) + S * (3 * ua * ua + 3 * ub * ub + 3 * ua * ub) + (ua + ub) * (ua * ua + ub * ub) + e * (S + ua + ub)
    Qe = (a + b - S) / den - top * S * S / den ** 2
    err = U(H) * (U(Qa) * da + U(Qb) * db + U(Qe) * de) + rem
    return out, disc(val, err)


def series_Q(s0, a, b, e, N):
    n = N
    mul = lambda u, v: [cdot(u[:k + 1], v[k::-1]) for k in range(n)]
    a, b = a[:n], b[:n]
    a2, b2, ab = mul(a, a), mul(b, b), mul(a, b)
    p = [x + y for x, y in zip(a, b)]
    c1 = mul(p, [x + y for x, y in zip(a2, b2)])
    t = [x + y + z for x, y, z in zip(a2, ab, b2)]
    num = []
    for k in range(n):
        v = c1[k] - s0 * t[k] - (t[k - 1] if k else 0) + e * p[k]
        if k == 0:
            v -= e * s0
        if k == 1:
            v -= e
        num.append(SGN * v - (s0 ** (3 - k) * (1, 3, 3, 1)[k] if k < 4 else 0))
    d = [1 + e * s0 * s0, 2 * e * s0, e]
    q = []
    for k in range(n):
        r = num[k] - (q[k - 1] * d[1] if k else 0) - (q[k - 2] * d[2] if k > 1 else 0)
        q.append(r / d[0])
    return q


def omega(s, e):
    """(z - ln(1+z))/(2 e^2) as a power series in z = e s^2, |z| < 1"""
    z = e * s * s
    az = U(z)
    tot, t = acb(0), acb(1)
    for k in range(80):
        tot += t / (k + 2)
        t = t * (-z)
    return s**4 / 2 * disc(tot, az**80 / (1 - az))


def start(s0, e):
    """ball for y at s0 in the outer region, |h + 1| <= 0.3"""
    A = (1 + e * s0 * s0) / s0**4
    h = disc(acb(-1), arb("0.3"))
    y = s0 / (1 + A * h)
    return cmid(y), rad(y)


def march(d, r0, r1, sets, e0, de, N=12, quad=False, h0=0.18):
    r, L = arb(r0), acb(0)
    r1 = arb(r1)
    sg = 1 if r1 > r else -1
    peak = 0
    while (r1 - r) * sg > arb("1e-20"):
        h = arb(h0 / (3 + float(r.mid()) ** 3))
        while True:
            hh = h if h < abs(r1 - r) else abs(r1 - r)
            o = step(d * r, d * hh * sg, sets, e0, de, N, quad)
            if o is not None:
                break
            h = h / 2
            if h < arb("1e-4"):
                return None
        sets, dl = o
        if quad:
            L += dl
        r = arb((r + sg * hh).mid()) if abs(r1 - r) > hh else r1
        peak = max(peak, *(float(U(c)) + float(q) for c, q in sets))
        if any(not q < 1 for _, q in sets):
            return None
    return sets, L, peak


def ray_piece(k, m):
    lo, hi = E1 * k / m, E1 * (k + 1) / m
    e0, de = acb(((lo + hi) / 2).mid()), U((hi - lo) / 2) * arb("1.0000001")
    tips = []
    for sg in (1, -1):
        ee = sg * e0
        full = ee + acb(arb(0, de))
        w = omega(acb(arb("3.4")), full)
        if not w.real > 16:
            return None
        o = march(acb(1), "3.4", "0", [start(acb(arb("3.4")), full)], ee, de)
        if o is None:
            return None
        tips.append((o[0][0], o[2]))
    (y1, p1), (ym, p2) = tips
    I = acb(0, 1)
    yc = (I * ym[0], ym[1])
    # the two values at the tip belong to the same eps; keep them as independent balls
    o = march(RAY, "0", "4.5", [yc, y1], e0, de, quad=True)
    if o is None:
        return None
    (c, q), L, pk = o
    e = e0 + acb(arb(0, de))
    s = RAY * arb("4.5")
    dif0 = disc(yc[0], yc[1]) - disc(y1[0], y1[1])
    YC, Y1 = disc(*c), disc(*q)
    # h_c - h_1 = -(s/A)(yc - y1)/(yc y1), s/A = s^5/zeta; arg = arg(dif0) + Im L + pi + 5 pi/4 - arg zeta - arg(yc y1)
    zeta = 1 + e * s * s
    # arg of yc y1 along the ray: both start near arg pi/2 and 0 and end near s; continuous since each stays off the negative axis
    ph = dif0.arg() + L.imag + PI + 5 * PI / 4 - zeta.arg() - (YC / s).arg() - (Y1 / s).arg() - PI / 2
    th = ph - 9 * PI / 4 + zeta.arg() / 2 - PI / 4             # Im omega is already taken out of L
    # mod 2 pi
    turns = round(float(th.mid()) / (2 * math.pi))
    th = th - 2 * PI * turns
    return th, max(p1, p2, pk)


def ray_part():
    m = args.pieces
    lo, hi = (int(x) for x in args.k.split(":")) if args.k else (0, m)
    worst, peak, rows = arb(0), 0, []
    for k in range(lo, hi):
        r = ray_piece(k, m)
        if r is None:
            say(False, f"ray: piece {k} of {m} has no enclosure")
            return arb(9)
        th, pk = r
        worst = worst.max(U(th))
        peak = max(peak, pk)
        rows.append((k, m, float(th.mid()), float(U(th))))
        if args.csv:
            with open(args.csv, "a", newline="") as fh:
                if not fh.tell():
                    fh.write("piece,of,theta_minus_quarter_pi,bound\n")
                csv.writer(fh, lineterminator="\n").writerow([k, m, f"{float(th.mid()):.6f}", f"{math.ceil(float(U(th)) * 1e6) / 1e6:.6f}"])
    say(bool(worst < arb("0.47")), f"ray: |Theta - pi/4| <= {float(worst):.5f} at |s| = 4.5 for {hi - lo} of {m} pieces of [0, 0.0317]; "
        f"first mid {rows[0][2]:+.5f}, last mid {rows[-1][2]:+.5f}; |y| <= {peak:.3f} on axis and ray for both signs of eps")
    return worst


# ------------------------------------------------------------------ eps = 0: discs that cover G
def sector_part():
    # edges of G in the outer region for every eps: omega on them, by balls
    ok = True
    pieces = 24
    def quart(w):
        return RAY * (-w).pow(acb("0.25")) if w.real < 0 else w.pow(acb("0.25"))
    for j in range(pieces):
        e = acb(arb((-E1 + 2 * E1 * (arb(j) + arb("0.5")) / pieces).mid(), U(E1 / pieces) * arb("1.0001")))
        def outer(w):
            o = omega(quart(4 * w), e)
            x, y = o.real, o.imag
            # reached by the path 1 + i up to y = 16, then right: distance of the path from 0 is at least 16
            return bool(y >= 16) or bool((y - x) / arb(2).sqrt() >= 16) or (bool(x >= 16) and bool(y >= 0)) or (bool(x >= 16) and bool(y >= -arb("1e-20")))
        n = 400
        for i in range(n):
            t = arb((arb(i) + arb("0.5")) / n, arb("0.5") / n * arb("1.0001"))
            for w in (acb(24, 22 * t), acb(-36, 22 * t), acb(-36 + 60 * t, 22)):
                if not outer(w):
                    # x = 24 near the axis: omega is real for real s, Im omega has the sign of y
                    if w.real.contains(24) and w.real.rad() < 1e-9 and omega(quart(4 * w), e).real >= 16:
                        continue
                    ok = False
                    print("      not in the outer region:", j, w, omega(quart(4 * w), e), flush=True) if i in (0, n // 2, n - 1) else None
    say(ok, "sector: the edges x = 24, y = 22 and x = -36 of G lie in the outer region for every |eps| <= 0.0317")
    ctx.prec = 420
    NS = 150
    zero = acb(0)
    # tip value at eps = 0, from |h+1| <= 0.3 at s = 6 (omega = 324) inwards
    o = march(acb(1), "6", "0", [start(acb(6), zero)], zero, arb(0), N=NS, h0=0.18)
    c, r = o[0][0]
    al = disc(c, r)
    say(bool(r < arb("1e-40")), f"sector: y_1(0) at eps = 0 is {al.real.str(20, radius=False)}, radius {float(r):.1e}")
    pole = args.mutate == "pole"
    # centres on rays arg s = theta_j, radii r_i; every centre is reached from the previous one on its ray
    R1 = 4 * arb(42.4)
    rmax = float((4 * (arb(36) ** 2 + 22**2).sqrt()).root(4)) + 0.02
    disks = []                                    # (centre, radius) with a Picard bound
    nray = 4 * 58 + 1
    nstep = 0
    good = True
    for j in range(nray):
        if args.mutate == "gap" and 28 <= j <= 32:
            continue
        th = PI / 4 * j / (nray - 1)
        d = acb(th.cos(), th.sin())
        cur, r = (c, r_tip) if False else (c, o[0][0][1]), arb(0)
        cr = cur
        while True:
            s0 = d * r
            y = disc(*cr)
            # only the part of G outside the outer region of eps = 0 needs discs
            w4 = (s0**4) / 4
            if w4.real > 17 or w4.imag > 17 or w4.imag - w4.real > 24:
                break
            rho = arb(0.45 / (2.6 + float(r) ** 3))
            while picard(s0, y, zero, rho) is None:
                rho = rho * arb("0.8")
                if rho < arb("1e-3"):
                    good = False
                    break
            if pole and U(s0 - acb("2.5") * acb((PI / 8).cos(), (PI / 8).sin())) < rho:
                good = False
            if not good:
                break
            rho = arb(rho.mid())
            if j % 4 == 0 or r > arb("1.4"):
                disks.append((complex(float(s0.real.mid()), float(s0.imag.mid())), float(rho) * (1 - 1e-12)))
            h = rho * arb("0.5")
            st = step(s0, d * h, [cr], zero, arb(0), NS)
            if st is None:
                good = False
                break
            cr = st[0][0]
            r = arb((r + h).mid())
            nstep += 1
            if not cr[1] < arb("1e-15"):
                good = False
                break
        if not good:
            break
    say(good, f"sector: eps = 0, {nstep} discs on {nray} rays from the tip, each with a Picard bound, last radius {float(cr[1]):.1e}")
    # cover: boxes in s; G lies in 0 <= arg s <= pi/4, s^4/4 in the rectangle
    import bisect
    ctx.prec = 60
    disks.sort(key=lambda t: t[0].real)
    xs = [t[0].real for t in disks]
    rm = max(t[1] for t in disks)
    cand = [t for t in disks]
    def covered(x0, y0, h, dep):
        cx, cy, hr = x0 + h / 2, y0 + h / 2, h / math.sqrt(2) * (1 + 1e-12)
        i0, i1 = bisect.bisect_left(xs, cx - rm), bisect.bisect_right(xs, cx + rm)
        for i in range(i0, i1):
            c, r = disks[i]
            if abs(complex(cx, cy) - c) + hr < r - 1e-12:
                return True
        # outside G?
        b = acb(arb(cx, h / 2 * (1 + 1e-12)), arb(cy, h / 2 * (1 + 1e-12)))
        w = b**4 / 4
        if w.real > 24 or w.imag > 22 or w.real < -36 or b.imag - b.real > 0 or b.imag < 0:
            return True
        # outer region of eps = 0: s^4/4 = x + iy with y >= 16, or y - x >= 16 sqrt 2, or x >= 16
        if w.imag > 16 or w.imag - w.real > arb("22.7") or w.real > 16:
            return True
        if dep == 0:
            return False
        return all(covered(x0 + a * h / 2, y0 + bb * h / 2, h / 2, dep - 1) for a in (0, 1) for bb in (0, 1))
    miss = 0
    H = 0.1
    n1 = int(rmax / H) + 1
    for a in range(n1):
        for b in range(n1):
            if not covered(a * H, b * H, H, 9):
                miss += 1
    say(miss == 0, f"sector: the discs cover G ({miss} of {n1 * n1} boxes not covered)")
    ctx.prec = 100


# ------------------------------------------------------------------ item 3
def chain_part(ray):
    n0 = 1 / E1**2
    # (a) |omega A| = |(z - ln(1+z))(1+z)/(2 z^2)| on Im z >= 0: maximum principle, so the real line and infinity (value 1/2)
    def OA(z, lg):
        return (z - lg) * (1 + z) / (2 * z * z)
    best = arb(0)
    m = 20000
    for i in range(m):                              # z = -1/v, v in [1e-3, 0.999]
        v = arb(1e-3 + (0.999 - 1e-3) * (i + 0.5) / m, (0.999 - 1e-3) / m * 0.500001)
        z = acb(-1 / v)
        lg = acb((1 / v - 1).log(), PI)
        best = best.max(U(OA(z, lg)))
    # ends: z = -1/v, v <= 1e-3: |1 - v ln.. |/2 (1+v); v >= 0.999: factor (1 - v)
    v = arb("0.001")
    end1 = (1 + v * (1 / v).log() + v * PI) / 2
    end2 = (1 - arb("0.999")) * (arb(1) + arb(8)) / 2 + arb("0.001") * arb("0.001").log().__abs__()
    say(bool(best < arb("0.575")) and bool(end1 < arb("0.575")) and bool(end2 < arb("0.575")), f"|omega A| <= {float(best):.5f} on z < -1, below 1/2 on z > -1, so <= 0.575")
    # (b) |omega|/n for |z| >= 1/2: 1/omega has its maximum on |z| = 1/2 or on the real line
    lowm = arb(10)
    for i in range(4000):
        t = arb((i + 0.5) / 4000, 0.500001 / 4000) * PI
        z = acb(t.cos(), t.sin()) / 2
        lowm = lowm.min(arb((z - (1 + z).log()).abs_lower()) / 2)
    say(bool(lowm > arb("0.0465")), f"|omega| >= {float(lowm):.5f} n on |z| = 1/2")
    q = arb("0.5")
    sA = (arb("0.5") + sum((q**k / ((k + 1) * (k + 2)) for k in range(1, 60)), arb(0)) + q**59) / 2
    sB = (-(1 - q).log() - q) / q / 2
    say(bool(sA < arb("0.31")) and bool(sB < arb("0.2")), f"|z| <= 1/2: |omega A| <= {float(sA):.4f}, |omega B| <= {float(sB):.4f}")
    say(bool(arb("0.575") / arb("0.0465") <= arb("0.31") * 40) and bool(n0 / 40 > 16), "so |A| <= 0.31/d and |B| <= 0.2/d with d = min(|omega|, n/40) >= 16")
    rt = arb(2).sqrt()
    def rhsb(H, a, b):                               # sup |b(omega, e)| for |h| <= H, |A| <= a, |B| <= b
        u = a * H
        plus = 2 + u if args.mutate != "rate" else 6
        return H * (u * plus / (1 - u) ** 2 + 5 * a + b)
    v = rt * rhsb(arb("1.3"), arb("0.31") / 16, arb("0.2") / 16)
    u = arb("0.31") / 16 * arb("1.3")
    lip = rt * ((1 + u) / (1 - u) ** 3 - 1 + 5 * arb("0.31") / 16 + arb("0.2") / 16)
    say(bool(v < arb("0.3")) and bool(lip < 1), f"|h + 1| <= 0.3 is kept for |omega| >= 16: {float(v):.5f}; contraction {float(lip):.4f}")
    # (c) |omega B| <= 1.25 for Re omega <= 0, i.e. Re z <= ln|1+z|, so |1+z| >= 0.278
    r = arb("0.278")
    c1 = bool(-1 - r - r.log() > 0)
    bb = arb(0)
    for i in range(20000):
        v = arb(1e-3 + (1 / 1.278 - 1e-3) * (i + 0.5) / 20000, (1 / 1.278 - 1e-3) / 20000 * 0.500001)
        bb = bb.max(U((1 - acb((1 / v - 1).log(), PI) * (-v)) / 2))
        t = arb((i + 0.5) / 20000, 0.500001 / 20000) * PI
        z1 = acb(t.cos(), t.sin()) * r
        bb = bb.max(U((1 - acb(r.log(), t) / (z1 - 1)) / 2))
    say(c1 and bool(bb < arb("1.25")), f"|omega B| <= {float(bb):.4f} where |1+z| >= 0.278")
    # (d) the end of the ray
    x0, y0, m0 = arb(1000), arb(0), arb(1000)
    for k in range(400):
        e = acb(arb(float(E1) * (k + 0.5) / 400, float(E1) / 400 * 0.5001))
        w = omega(RAY * arb("4.5"), e)
        x0, y0, m0 = x0.min(arb((-w.real).lower())), y0.max(arb(w.imag.upper())), m0.min(arb(w.abs_lower()))
    print(f"      end of the ray: -Re omega >= {float(x0):.4f}, Im omega <= {float(y0):.4f}, |omega| >= {float(m0):.4f}")
    say(bool(x0 >= arb("84.5")) and bool(y0 <= arb("36.8")) and bool(m0 >= arb("91.0")), "so Re omega <= -84.5, Im omega <= 36.8, |omega| >= 91.0")
    x0, m0 = arb("84.5"), arb("91.0")
    # (e) |h+1| on the outer path. first |omega|/t of Re s on (1 +- i): |s| >= |omega|(1 - sqrt2/t)
    a, b, sup = arb("0.575"), arb("1.25"), arb("0.3")
    for t in (10, 20):
        mt = m0 * (1 - rt / 20) if t == 10 else m0
        q = 1 - rt / t
        H = 1 + sup
        u = a * H / (q * mt)
        c = H * (a * H * (2 + u) / (1 - u) ** 2 + 5 * a + b)
        c = rt * c * (1 + rt / (mt * q)) + mt * arb("0.3") * (-mt / t).exp()
        sup = U(c / mt)
        print(f"      |h + 1| <= {float(U(c)):.4f}/|omega| for |omega| >= {float(mt):.2f}")
    ce = U(c)
    say(bool(ce <= arb("9.11")), "so |h + 1| <= 9.11/|omega| on the path")
    xi = a * (1 + ce / m0) / m0
    cE = 4 * a * ce + ((1 + xi) / (1 - xi) ** 3 - 1 - 4 * xi) * m0**2
    say(bool(cE <= arb("24.61")), f"|E| <= {float(U(cE)):.4f}/|omega|^2")
    far = U(cE * (1 / x0 + 2 / (PI * n0)))
    say(bool(far + ray < PI / 4), f"outer path {float(far):.5f}; with the ray {float(ray):.5f}: {float(U(far + ray)):.5f} < pi/4")


t0 = time.time()
ray = arb("0.2685")
if "ray" in args.parts:
    ray = ray_part()
if "sector" in args.parts:
    sector_part()
if "chain" in args.parts:
    chain_part(ray)
print(f"{len(fails)} failures, {time.time() - t0:.0f} s")
sys.exit(1 if fails else 0)
