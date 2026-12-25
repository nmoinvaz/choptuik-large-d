#!/usr/bin/env python3
"""trunc_cut_zero_compare.py: the zero of the M-harmonic system at the center of nk_point.py --cut=M against Theorem A(M)'s zero in every coordinate (A, w/w_inf, B_nu, C_nu), not in w alone (#361, proof/A_all_truncation_review2.md).

The center's Y_(0,mu) is twice the coefficient of e^(i mu theta) of Theorem A's F = A sin(theta) + sum_nu (B_nu sin(nu theta) + C_nu cos(nu theta)), so A = -Im Y_(0,1), B_nu = -Im Y_(0,nu), C_nu = Re Y_(0,nu)
(the first row of the center of M = 1 reads Y_(0,1) = -i 2.5421480476, and the stored zeros of conv.py have A = |Y_(0,1)|). Each coordinate must lie in the enclosure the proof notes state for
Theorem A(M): M = 1 A_certify.md 11.7, M = 3 A_M.md (A, w; B_3, C_3 are the stored center of A_lemmas_M.md line 2015 to 1e-9, not an enclosure), M = 5 and 7 A_lemmas_M.md Theorem A(5), A(7).
The unit is w_inf = 2 pi / 1.64389375, as in the solvers.

    trunc_cut_zero_compare.py CENTRE_M1.json CENTRE_M3.json ...      centers saved by nk_point.py START inf 60 M --cut=M --Mc=M --M2=M --centre=1 --save=FILE
    --mutate=conj      takes B and C from the conjugate center (theta -> -theta): must fail     exit 1 when a coordinate is outside its enclosure"""
import json
import re
import sys

from flint import arb, ctx

ctx.prec = 200
args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
ENC = {  # M: {name: (lo, hi)}, endpoints rounded outward in the notes
    1: dict(A=("2.54214804761338", "2.54214804761975"), w=("0.776994013607438", "0.776994013612010")),
    3: dict(A=("2.72647588563034", "2.72647588563142"), w=("1.01560309485744", "1.01560309485803"), B3=("0.144419477", "0.144419479"), C3=("0.011087425", "0.011087427")),
    5: dict(A=("2.71857918921174", "2.71857918921175"), w=("0.999228403206567", "0.999228403206568"), B3=("0.149203574911447", "0.149203574911448"), C3=("0.0147190524902513", "0.0147190524902514"),
            B5=("0.00840534690576166", "0.00840534690576167"), C5=("0.00147034518159157", "0.00147034518159158")),
    7: dict(A=("2.71923774123696", "2.71923774123697"), w=("1.00002556319903", "1.00002556319904"), B3=("0.148980081765815", "0.148980081765816"), C3=("0.0147709109019161", "0.0147709109019162"),
           B5=("0.00842441670924801", "0.00842441670924802"), C5=("0.00151122567855477", "0.00151122567855478"), B7=("0.000474221876922253", "0.000474221876922254"), C7=("0.000121684325435763", "0.000121684325435764"))}


def coords(path):
    o = json.load(open(path)); Y = {}
    for v in o["Y"]:
        if v[0] == 0 and v[1] > 0: Y[v[1]] = (arb(v[2]) + v[4], arb(v[3]) + v[5])
    c = {"A": -Y[1][1], "w": arb(o["omega"]) / (2 * arb.pi() / arb("1.64389375"))}
    for nu in range(3, max(Y) + 1, 2): c[f"B{nu}"], c[f"C{nu}"] = -Y[nu][1], Y[nu][0]
    if kw.get("mutate") == "conj":
        for nu in range(3, max(Y) + 1, 2): c[f"B{nu}"] = -c[f"B{nu}"]
    return c, int(re.search(r"centre_M(\d+)", path)[1])


def main():
    bad = 0
    for p in args:
        c, M = coords(p)
        for k, (lo, hi) in ENC[M].items():
            v = c[k]; ok = not (v < arb(lo)) and not (v > arb(hi)); bad += not ok
            print(f"M {M} {k}: center {v.str(18, radius=False)}, Theorem A [{lo}, {hi}]: {'inside' if ok else 'OUTSIDE'}")
    print("every coordinate inside" if not bad else f"{bad} outside"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
