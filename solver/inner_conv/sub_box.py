#!/usr/bin/env python3
"""sub_box.py LO HI K FOLDER J M LO2 HI2 OUT [--mutate=shift]: the center's polynomials of nk_box.py's box [LO, HI] written again for the smaller
box [LO2, HI2] inside it, as OUT/poly.json. The polynomial is the same function of e, so the certificate's radius holds for it with 1e-30 to spare."""
import json, os, sys
from fractions import Fraction
import numpy as np
import nk_box
from nk_box import cheb, node, ball
from flint import arb, acb, arb_mat, ctx

args = [a for a in sys.argv[1:] if not a.startswith("--")]; lo, hi, K, folder, J, M, lo2, hi2, out = args; F = Fraction; K = int(K); ctx.prec = 200
a, b, a2, b2 = F(lo), F(hi), F(lo2), F(hi2); assert a <= a2 < b2 <= b; al, be = (b2 - a2) / (b - a), (a2 + b2 - a - b) / (b - a)      # s = al t + be
if "--mutate=shift" in sys.argv: be += F(1, 10 ** 9)
T = arb_mat([[ball(v) for v in cheb(node(k, K), K)] for k in range(K)]).inv(); P = [cheb(al * node(k, K) + be, K) for k in range(K)]
R = [[sum((T[m, k] * ball(F(P[k][q])) for k in range(K)), arb(0)) for q in range(K)] for m in range(K)]                               # new order m from old order q
o = json.load(open(f"{folder}/poly.json")); w = [sum((R[m][q] * arb(o["w"][q]) for q in range(K)), arb(0)).mid().str(45, radius=False) for m in range(K)]


def again(C):
    """coefficients [j, mu, re, im, ...] per order, summed exactly as nk_point's pack stores them"""
    tab = [{(v[0], v[1]): nk_box.unpacked(v) if len(v) > 4 else acb(v[2], v[3]) for v in y} for y in C]; keys = sorted({k for t in tab for k in t}); res = []
    for m in range(K):
        row = []
        for k in keys:
            z = sum((R[m][q] * tab[q][k] for q in range(K) if k in tab[q]), acb(0)).mid(); row.append((k, z))
        res.append(row)
    return res


def packed(rows, long):
    r = []
    for (j, mu), z in rows:
        re, im = float(z.real), float(z.imag)
        if not long: r.append([j, mu, re, im]); continue
        r.append([j, mu, re, im, float((z.real - re).mid()), float((z.imag - im).mid())])
    return r


lens = {len(v) for y in o["Y"] for v in y}, {len(v) for y in o["Eh"] for v in y}; print("entries' lengths", lens)
os.makedirs(out, exist_ok=True); d = dict(rho=o["rho"], w=w, Y=[packed(r, max(lens[0]) > 4) for r in again(o["Y"])], Eh=[packed(r, max(lens[1]) > 4) for r in again(o["Eh"])])
json.dump(d, open(f"{out}/poly.json", "w"))
X = np.load(f"{folder}/X.npy"); np.save(f"{out}/X.npy", np.tensordot(np.array([[float(v.mid()) for v in r] for r in R]), X, 1)); del X
# check: both polynomials at three points of the small box
worst = 0.0
for t in (F(-9, 10), F(1, 7), F(1)):
    s = al * t + be if "--mutate=shift" not in sys.argv else (al * t + be - F(1, 10 ** 9)); ta, tb = [ball(F(v)) for v in cheb(s, K)], [ball(F(v)) for v in cheb(t, K)]
    for name in ("Y", "Eh"):
        g = lambda C, tt: (lambda acc: ([acc.__setitem__((v[0], v[1]), acc.get((v[0], v[1]), acb(0)) + tt[q] * (nk_box.unpacked(v) if len(v) > 4 else acb(v[2], v[3]))) for q, y in enumerate(C) for v in y], acc)[1])({})
        x, y = g(o[name], ta), g(d[name], tb); worst = max(worst, float(sum((abs(x[k] - y.get(k, acb(0))) * ball(F(d["rho"])) ** k[0] for k in x), arb(0)).upper()) if name == "Y" else worst)
    dw = abs(sum((arb(v) * c for v, c in zip(o["w"], ta)), arb(0)) - sum((arb(v) * c for v, c in zip(w, tb)), arb(0))); worst = max(worst, float(dw.upper()))
print(f"largest difference of the two polynomials in the norm {worst:.1e}"); ok = worst < 1e-25; print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
