#!/usr/bin/env python3
"""Two box certificates (nk_box.py) that meet at one e = 1/(D - 2): is it the same solution on both sides? (#361, proof/A_all.md section 7)

    python3 nk_box_join.py LEFT.json LEFT_poly.json RIGHT.json RIGHT_poly.json [--mutate=shift]

LEFT holds the smaller e: a record like data/nk_box1.json (box, radius) and nk_box.py's poly.json, the center in the norm sum |Y_(j,mu)| rho^j + |w|.
At the common end each box has one zero within its radius r of its center. The zeros are one if one ball lies in the other: |center - center| + (smaller r) <= (larger r).
Exit 1 if not. --mutate=shift moves w of RIGHT by 1e-8 and must fail.
"""
import json
import sys
from fractions import Fraction

from flint import acb, arb, ctx

ctx.prec = 200
a = [v for v in sys.argv[1:] if not v.startswith("--")]
(p, P), (q, Q) = ((json.load(open(a[i])), json.load(open(a[i + 1]))) for i in (0, 2))
assert Fraction(p["box"][1]) == Fraction(q["box"][0]) and P["rho"] == Q["rho"] == p["rho"] == q["rho"], "the boxes do not meet, or their norms differ"


def at_end(o, s):
    """the center at the end s = -1 or 1 of its box: sum of the Chebyshev coefficients times s^k"""
    Y = {}
    for k, y in enumerate(o["Y"]):
        for v in y: Y[v[0], v[1]] = Y.get((v[0], v[1]), acb(0)) + s ** k * acb(arb(v[2]) + (v[4] if len(v) > 4 else 0), arb(v[3]) + (v[5] if len(v) > 4 else 0))
    return Y, sum((s ** k * arb(v) for k, v in enumerate(o["w"])), arb(0))


(Y1, w1), (Y2, w2) = at_end(P, 1), at_end(Q, -1)
if "--mutate=shift" in sys.argv: w2 += arb("1e-8")
both = min(m for _, m in Y1) < 0 and min(m for _, m in Y2) < 0      # the harmonics of both signs are stored; else each counts twice
gap = sum((abs(Y1.get(k, acb(0)) - Y2.get(k, acb(0))) for k in Y1.keys() | Y2.keys()), arb(0)) * (1 if both else 2) + abs(w1 - w2)
small, large = sorted((Fraction(p["radius"]), Fraction(q["radius"])))      # printed to three digits, hence the 1%
need = gap + arb(small.numerator) / small.denominator * arb("1.01"); room = arb(large.numerator) / large.denominator * arb("0.99"); ok = bool(need < room)
print(f"at D = {Fraction(2) + 1 / Fraction(p['box'][1])}: centers {gap.str(3)} apart, radii {p['radius']} and {q['radius']}: {'one ball lies in the other, one solution on both boxes' if ok else 'NOT SHOWN'}")
sys.exit(int(not ok))
