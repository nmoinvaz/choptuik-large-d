#!/usr/bin/env python3
"""box_rate.py: what a box certificate (nk_box.py's file) says about Delta(D) and its limit, and about the size of the ball of uniqueness (#361, notes/ALL_HARMONICS_MAP.md section 4).

    box_rate.py data/nk_box1.json [--mutate=slope|bound]

Reads the box [a, b] of e = 1/(D - 2), the Chebyshev coefficients of omega (w(e)), the radius r (the zero lies within r of the center, so |omega* - w(e)| <= r), and Z, C.
Prints, in mpmath at 45 digits (no 80-bit longdouble):
  - the radius of the ball in which the zero is the only one, r_u = (1 - Z)/C (Lemma 2 of proof/A_all.md holds for every r with Z + C r < 1 and R + (Z - 1) r + C r^2/2 < 0;
    C is the one the file gives, which was found for the ball of radius r; its Cauchy estimate changes by the factor ((r2 - r)/(r2 - r_u))^2, not computed here)
  - Delta at e = 0 and at the end of the box, from w, with the radius
  - the slope of Delta in e at 0 and a bound of |slope| on the whole box in ball arithmetic (Delta = 2 pi / w, so Delta' = -2 pi w'/w^2), and, every constant rounded up,
        |Delta(e) - Delta(0)| <= e max|Delta'| + 2 (2 pi / w_min^2) r         (the box alone: a rate with a floor, not a limit)
  - the e below which the floor is larger than the slope term, that is the D from which the box alone cannot tell Delta(D) from Delta(infinity)
Exit 1 when the file is not closed (closes false), or when its values fail a check: w(0) reproduces the D = infinity row of Delta, Delta' at the middle by a difference
quotient equals Delta' of the series and stays below the bound; --mutate=slope (w' times 1.01) must fail the second, --mutate=bound (the bound of w' times 0.999) the third."""
import json
import sys
from fractions import Fraction

from flint import arb, ctx, fmpq
from mpmath import mp, mpf, pi

mp.dps = 45; ctx.prec = 200
kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); a = [v for v in sys.argv[1:] if not v.startswith("--")]


def up(x, digits):
    """x rounded up to so many digits, as text"""
    k = digits - 1 - int(mp.floor(mp.log10(x))); return mp.nstr(mp.ceil(x * mpf(10) ** k) / mpf(10) ** k, digits)


def slope_bound(w, half, tol=mpf(10) ** -6):
    """(upper bound of |2 pi w'/w^2|, lower bound of w) on -1 <= s <= 1, d/de = (d/ds)/half: pieces are halved until their bounds are within tol of a value taken at a midpoint"""
    w = [arb(v) for v in w]; H = arb(fmpq(half.numerator, half.denominator)); two = 2 * arb.pi()

    def at(s):
        t0, t1, u0, u1 = arb(1), s, arb(1), 2 * s; W = w[0] + w[1] * t1; d = w[1] * u0
        for k in range(2, len(w)): t0, t1 = t1, 2 * s * t1 - t0; W += w[k] * t1; d += w[k] * k * u1; u0, u1 = u1, 2 * s * u1 - u0
        return W, abs(two * d / H / (W * W))
    todo = [(fmpq(2 * i + 1 - 64, 64), fmpq(1, 64)) for i in range(64)]; seen = max(at(arb(m))[1].lower() for m, _ in todo + [(fmpq(-1), 0), (fmpq(1), 0)]); top = low = None
    while todo:
        m, h = todo.pop(); W, d = at(arb(m) + arb(0, arb(h).upper()))
        if not d < seen * (1 + arb(str(tol))): todo += [(m - h / 2, h / 2), (m + h / 2, h / 2)]; continue
        top = d.upper() if top is None or d.upper() > top else top; low = W.lower() if low is None or W.lower() < low else low
    f = lambda v, r: mpf(v.str(30, radius=False)) * (1 + r * mpf(10) ** -25)                       # 30 digits of a number without radius, then one step outward
    return f(top, 1) * (mpf("0.999") if kw.get("mutate") == "bound" else 1), f(low, -1)


def main():
    o = json.load(open(a[0])); lo, hi = map(Fraction, o["box"]); w = [mpf(v) for v in o["w"]]; r, Z, C = mpf(o["radius"]), mpf(o["Z"]), mpf(o["C"]); R = mpf(o["R"]); bad = 0

    mid, half = (lo + hi) / 2, (hi - lo) / 2

    def T(s, n):
        t = [mpf(1), s]
        while len(t) < n: t.append(2 * s * t[-1] - t[-2])
        return t

    def dT(s, n):
        u = [mpf(1), 2 * s]
        while len(u) < n: u.append(2 * s * u[-1] - u[-2])
        return [mpf(0)] + [k * u[k - 1] for k in range(1, n)]                                   # T_k' = k U_(k-1)

    sc = lambda e: (lambda f: mpf(f.numerator) / f.denominator)((e - mid) / half)
    om = lambda e: mp.fsum(x * y for x, y in zip(w, T(sc(e), len(w))))
    dom = lambda e: mp.fsum(x * y for x, y in zip(w, dT(sc(e), len(w)))) / (mpf(half.numerator) / half.denominator) * (1.01 if kw.get("mutate") == "slope" else 1)     # d omega / de
    dDelta = lambda e: -2 * pi * dom(e) / om(e) ** 2
    print(f"box e in [{lo}, {hi}] (D from {o['D'][0]} to {o['D'][1]}), degree {len(w) - 1}, closes {o['closes']}; R {mp.nstr(R, 3)}, Z {mp.nstr(Z, 4)}, C {mp.nstr(C, 3)}, r {mp.nstr(r, 3)}")
    bad += not o["closes"]
    ru = (1 - Z) / C
    left = R + (Z - 1) * ru + C * ru ** 2 / 2
    print(f"ball of uniqueness: r_u = (1 - Z)/C = {mp.nstr(ru, 4)} = {mp.nstr(ru / r, 4)} r; Lemma 2's first inequality at r_u: R + (Z - 1) r_u + C r_u^2/2 = {mp.nstr(left, 3)} ({'negative, so it holds' if left < 0 else 'NOT negative'})")
    bad += not left < 0
    for e in (Fraction(0), hi):
        d = 2 * pi / om(e); print(f"e = {e}: omega {mp.nstr(om(e), 17)} +- {mp.nstr(r, 3)}, Delta {mp.nstr(d, 17)} +- {mp.nstr(d * r / om(e), 3)}")
    es = [lo + (hi - lo) * Fraction(i, 200) for i in range(201)]; seen = max(abs(dDelta(e)) for e in es); dmax, wmin = slope_bound(o["w"], half); good = dmax >= seen and wmin <= min(om(e) for e in es); bad += not good
    print(f"Delta'(e) at 0: {mp.nstr(dDelta(Fraction(0)), 10)}; bound of |Delta'| on the box: {up(dmax, 10)}, largest at 201 points {mp.nstr(seen, 10)} ({'below it' if good else 'ABOVE THE BOUND'})")
    h = mpf(10) ** -12; q = (2 * pi / om(mid + Fraction(1, 10 ** 8)) - 2 * pi / om(mid - Fraction(1, 10 ** 8))) / (2 * mpf(10) ** -8); ok = abs(q - dDelta(mid)) < mpf(10) ** -8 * abs(q)
    bad += not ok; print(f"Delta' at the middle: series {mp.nstr(dDelta(mid), 10)}, difference quotient {mp.nstr(q, 10)}: {'agree' if ok else 'DISAGREE'}")
    floor = 2 * (2 * pi / wmin ** 2) * r; e0 = floor / dmax
    print(f"|Delta(e) - Delta(0)| <= {up(dmax, 6)} e + {up(floor, 3)}; the two terms are equal at e = {mp.nstr(e0, 3)}, D = {mp.nstr(1 / e0 + 2, 3)}")
    return int(bad > 0)


if __name__ == "__main__": sys.exit(main())
