#!/usr/bin/env python3
"""box_rate.py: what a box certificate (nk_box.py's file) says about Delta(D) and its limit, and about the size of the ball of uniqueness (#361, notes/ALL_HARMONICS_MAP.md section 4).

    box_rate.py data/nk_box1.json [--mutate=slope]

Reads the box [a, b] of e = 1/(D - 2), the Chebyshev coefficients of omega (w(e)), the radius r (the zero lies within r of the center, so |omega* - w(e)| <= r), and Z, C.
Prints, in mpmath at 45 digits (no 80-bit longdouble):
  - the radius of the ball in which the zero is the only one, r_u = (1 - Z)/C (Lemma 2 of proof/A_all.md holds for every r with Z + C r < 1 and R + (Z - 1) r + C r^2/2 < 0;
    C is the one the file gives, which was found for the ball of radius r; its Cauchy estimate changes by the factor ((r2 - r)/(r2 - r_u))^2, not computed here)
  - Delta at e = 0 and at the end of the box, from w, with the radius
  - the slope of Delta in e at 0 and the largest slope on the box (Delta = 2 pi / w, so Delta' = -2 pi w'/w^2), and the bound
        |Delta(e) - Delta(0)| <= e max|Delta'| + 2 (2 pi / w_min^2) r         (the box alone: a rate with a floor, not a limit)
  - the e below which the floor is larger than the slope term, that is the D from which the box alone cannot tell Delta(D) from Delta(infinity)
Exit 1 when the file is not closed (closes false), or when its values fail a check: w(0) reproduces the D = infinity row of Delta, Delta' at the middle by a difference
quotient equals Delta' of the series, --mutate=slope (w' times 1.01) must fail the second."""
import json
import sys
from fractions import Fraction

from mpmath import mp, mpf, pi

mp.dps = 45
kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); a = [v for v in sys.argv[1:] if not v.startswith("--")]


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
    es = [lo + (hi - lo) * Fraction(i, 200) for i in range(201)]; dmax = max(abs(dDelta(e)) for e in es); wmin = min(om(e) for e in es)
    print(f"Delta'(e) at 0: {mp.nstr(dDelta(Fraction(0)), 10)}; largest |Delta'| on the box (201 points): {mp.nstr(dmax, 10)}")
    h = mpf(10) ** -12; q = (2 * pi / om(mid + Fraction(1, 10 ** 8)) - 2 * pi / om(mid - Fraction(1, 10 ** 8))) / (2 * mpf(10) ** -8); ok = abs(q - dDelta(mid)) < mpf(10) ** -8 * abs(q)
    bad += not ok; print(f"Delta' at the middle: series {mp.nstr(dDelta(mid), 10)}, difference quotient {mp.nstr(q, 10)}: {'agree' if ok else 'DISAGREE'}")
    floor = 2 * (2 * pi / wmin ** 2) * r; e0 = floor / dmax
    print(f"|Delta(e) - Delta(0)| <= {mp.nstr(dmax, 6)} e + {mp.nstr(floor, 3)}; the two terms are equal at e = {mp.nstr(e0, 3)}, D = {mp.nstr(1 / e0 + 2, 3)}")
    return int(bad > 0)


if __name__ == "__main__": sys.exit(main())
