#!/usr/bin/env python3
"""A box certificate (nk_box.py) that starts at e = 0, and a certificate of one point there: is it the same solution? (#361, proof/A_all_second_box.md)

    python3 nk_box_join_point.py BOX.json POLY.json CENTRE.json --r=R [--first=data/nk_box1.json] [--mutate=shift|same]

BOX is a record like data/nk_box1.json (box, radius), POLY nk_box.py's poly.json and CENTRE a center of nk_point.py at D = infinity whose certificate holds one zero
within R of it, in the norm sum |Y_(j,mu)| rho^j + |w|. The box has one zero within its radius r of its center at e = 0. The two are one if the point's ball lies
in the box's: |center - center| + R <= r. Exit 1 if not. --mutate=shift moves w of CENTRE by 2 r and must fail.
--first: the record of the first solution's box, which must cover this one. Over the whole of each box omega is within sum |w_k| (k >= 1) + radius of w_0; the two
ranges must not meet, so that the two solutions differ at every D of this box. --mutate=same puts this box's w in place of the first's and must fail.
"""
import json
import sys
from fractions import Fraction

from flint import acb, arb, ctx

ctx.prec = 200
a = [v for v in sys.argv[1:] if not v.startswith("--")]
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
o, P, C = (json.load(open(f)) for f in a[:3])
assert Fraction(o["box"][0]) == 0 and C["D"] == "inf" and P["rho"] == C["rho"] == o["rho"], "the box does not start at e = 0, or the norms differ"


def val(v):
    return acb(arb(v[2]) + (v[4] if len(v) > 4 else 0), arb(v[3]) + (v[5] if len(v) > 4 else 0))


Y1 = {}
for k, y in enumerate(P["Y"]):
    for v in y:
        Y1[v[0], v[1]] = Y1.get((v[0], v[1]), acb(0)) + (-1) ** k * val(v)
w1 = sum(((-1) ** k * arb(v) for k, v in enumerate(P["w"])), arb(0))
Y2 = {(v[0], v[1]): val(v) for v in C["Y"]}
w2 = arb(C["omega"])
r = arb(o["radius"])
if kw.get("mutate") == "shift":
    w2 += 2 * r
both = min(m for _, m in Y1) < 0 and min(m for _, m in Y2) < 0  # the harmonics of both signs are stored; else each counts twice
gap = sum((abs(Y1.get(k, acb(0)) - Y2.get(k, acb(0))) for k in Y1.keys() | Y2.keys()), arb(0)) * (1 if both else 2) + abs(w1 - w2)
ok = bool(gap + arb(kw["r"]) * arb("1.05") < r * arb("0.95"))  # both radii are printed to two digits
print(f"at D = infinity: centers {gap.str(3)} apart, radii {kw['r']} (point) and {o['radius']} (box): {'the point ball lies in the box ball, one solution' if ok else 'NOT SHOWN'}")
if "first" in kw:
    f = json.load(open(kw["first"]))
    assert Fraction(f["box"][0]) == 0 and Fraction(f["box"][1]) >= Fraction(o["box"][1]), "the first solution's box does not cover this one"

    def span(w, radius):
        w = [arb(v) for v in w]
        return w[0] + arb(0, (sum((abs(v) for v in w[1:]), arb(0)) + arb(radius) * arb("1.05")).upper())

    mine = span(P["w"], o["radius"])
    other = mine if kw.get("mutate") == "same" else span(f["w"], f["radius"])
    apart = bool(abs(mine - other) > 0)
    ok = ok and apart
    print(f"Delta over the box: {(2 * arb.pi() / mine).str(8)}; the first solution's over its box: {(2 * arb.pi() / other).str(8)}: {'they do not meet' if apart else 'NOT SHOWN apart'}")
sys.exit(int(not ok))
