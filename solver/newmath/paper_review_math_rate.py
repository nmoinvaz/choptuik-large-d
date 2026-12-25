#!/usr/bin/env python3
"""Referee's bound for Eq. (1) of paper/math: |Delta(e) - Delta(0)| <= S e + c on [0, 1/2000], with S and c enclosed in ball arithmetic.

  python3 paper_review_math_rate.py NK_BOX1.json [--mutate=slope|radius]
The file holds omega(e) as a Chebyshev polynomial (keys w, box, radius). S = sup |2 pi omega'/omega^2| is taken over balls that cover [-1, 1], so it is
a bound at every e, not a maximum over sampled points. c is the error of Delta at e = 0 plus that at 1/2000. Prints both and exits 1 when
S > 10.3753 or c > 5.32e-13. Controls, exit 1: slope (omega' times 1.00001), radius (the radius times 1.01)."""
import json
import sys
from fractions import Fraction

from flint import arb, ctx

ctx.prec = 160
o = json.load(open([v for v in sys.argv[1:] if not v.startswith("--")][0])); mut = next((v.split("=")[1] for v in sys.argv if v.startswith("--mutate=")), "")
q = lambda f: arb(f.numerator) / f.denominator
lo, hi = map(Fraction, o["box"]); half = q((hi - lo) / 2); w = [arb(str(v)) for v in o["w"]]; r = arb(str(o["radius"])) * (arb("1.01") if mut == "radius" else 1); n = len(w); assert (lo, hi) == (0, Fraction(1, 2000))
T = [[1], [0, 1]]
while len(T) < n: T.append([2 * a - b for a, b in zip([0] + T[-1], T[-2] + [0] * 2)])
p = [sum((w[k] * T[k][i] for k in range(n) if i < len(T[k])), arb(0)) for i in range(n)]                  # powers of s
d = [i * p[i] for i in range(1, n)]; d2 = [i * d[i] for i in range(1, n - 1)]


def ev(c, x):
    v = arb(0)
    for a in reversed(c): v = v * x + a
    return v


N, S, wmin = 12000, arb(0), None
for i in range(N):
    m = arb(2 * i + 1 - N) / N; h = arb(0, 1) / N; x = m + h; om = ev(p, m) + ev(d, x) * h; dom = ev(d, m) + ev(d2, x) * h
    s = abs(2 * arb.pi() * dom * (arb("1.00001") if mut == "slope" else 1) / half / (om * om)); S = s if s.upper() > S.upper() else S; wmin = om if wmin is None or om.lower() < wmin.lower() else wmin
s0 = abs(2 * arb.pi() * ev(d, arb(-1)) / half / ev(p, arb(-1)) ** 2); err = lambda x: 2 * arb.pi() * r / (ev(p, x) * (ev(p, x) - r)); c = err(arb(-1)) + err(arb(1))
print(f"slope at e = 0: {s0.str(12)}; sup over [0, 1/2000]: at most {S.upper().str(10, radius=False)}; error at both ends: at most {c.upper().str(5, radius=False)}; closes {o.get('closes')}, radius {o['radius']}")
ok = S.upper() <= arb("10.3753") and c.upper() <= arb("5.32e-13"); print("ok    |Delta(D) - Delta(inf)| <= 10.3753/(D - 2) + 5.32e-13 for D >= 2002" if ok else "FAIL"); sys.exit(0 if ok else 1)
