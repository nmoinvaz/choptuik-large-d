#!/usr/bin/env python3
"""The weighted norms behind nk_point.py's cuts are bounds: a check of nk_point.Exact (#361, proof/A_all.md section 6).

    python3 nk_weight_check.py CENTER.json D [--small=30] [--big=60] [--mutate=unweighted]

The fields of CENTER.json are enclosed twice, on a small box (the center and --small more powers and harmonics) and on a big one. The big box's float coefficients, weighted by exp(sigma |mu|) x^j,
give a lower value of the true weighted norm; Exact on the small box must not be below it. Exit 1 if it is, or if Exact gives no value at more than half of the weights. --mutate=unweighted takes the small box's float norm plus its unweighted error instead, and must fail.
"""
import sys
from fractions import Fraction

from flint import arb

import nk_point
from nk_fixed import Fld
from nk_point import Exact, Norms, Point, State, kw

KEYS = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1"); WEIGHTS = ((0.1, 1.0), (0.2, 1.0), (0.3, 1.0), (0.45, 1.0), (0.0, 1.1), (0.0, 1.2), (0.0, 1.35), (0.0, 1.5))


class Floats:
    """what Norms reads of a Matrices object"""
    def __init__(s, st):
        s.f, s.err = {}, {}; s.rf = float(st.rho)
        for k in KEYS: s.f[k], s.err[k] = getattr(st, k).floats()


def main():
    arg = [v for v in sys.argv[1:] if not v.startswith("--")]; e = 1 / (Fraction(arg[1]) - 2) if arg[1] != "inf" else Fraction(0); J, M = int(kw.get("J", 40)), int(kw.get("M", 21)); st = {}
    points = {}
    for name, more in (("small", int(kw.get("small", 30))), ("big", int(kw.get("big", 60)))): nk_point.kw.update(dN=str(more), dL=str(more)); points[name] = Point(arb(e.numerator) / e.denominator, Fraction(kw.get("rho", "41/1024")), J, M)
    for name, p in points.items():                                                       # Fld.S, the storage width of every field, is now the big box's: one width for both
        full, w, Eh = p.load(arg[0]); st[name] = State(Fld.of([[v.mid() for v in r] for r in p.real(full)], p.Mc), w, p.e, p.rho, p.N, p.L, Eh, its=6, rigorous=True, most=1e-2); st[name].derivative_fields()
    a, b, ex, bad, gap, none = Floats(st["small"]), Floats(st["big"]), Exact(st["small"]), 0, 0, 0; print("| sigma | x | largest true/float of the small box | largest true/Exact | largest Exact/true |\n|---|---|---|---|---|")
    for sg, x in WEIGHTS:
        true, old = Norms(b, sigma=sg, x=x), Norms(a, sigma=sg, x=x); v = ex(sg, x); q = [(true.n[k] / (1 + 1e-9), (old.n[k] + a.err[k]), v[0][k] if v else float("inf"), k) for k in KEYS if true.n[k] > 0]
        worst = max(q, key=lambda t: t[0] / t[1]); over = max(q, key=lambda t: t[0] / t[2]); loose = max(t[2] / t[0] for t in q); gap += worst[0] > worst[1] * (1 + 1e-9); bad += over[0] > over[2]; none += v is None
        print(f"| {sg} | {x} | {worst[0] / worst[1]:.10g} ({worst[3]}) | " + ("no value | |" if v is None else f"{over[0] / over[2]:.10g} ({over[3]}) | {loose:.6g} |"), flush=True)
    same = abs(Norms(a).n["Y"] / Norms(b).n["Y"] - 1); assert same < 1e-12, same                    # the center is one and the same in both boxes
    print(f"float norm plus its unweighted error below the true norm: {gap} of {len(WEIGHTS)} weights; Exact below it: {bad}, without a value: {none}"); return int((gap if nk_point.mutate == "unweighted" else bad) > 0 or gap == 0 or 2 * none > len(WEIGHTS))


if __name__ == "__main__": sys.exit(main())
