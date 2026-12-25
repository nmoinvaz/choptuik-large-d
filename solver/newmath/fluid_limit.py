#!/usr/bin/env python3
"""fluid_limit.py [--w=1,0.99,0.9,0.5,0.2] [--n=60,120] [--csv=FILE] [--mutate=recursion]: the central densities eta_00 at which a perfect fluid
p = w rho has a self-similar solution smooth at the sonic point at D = infinity, as the zeros of the late coefficients a_n(w, eta_00) of
C. R. Clark and G. L. Pimentel, arXiv:2612.11914, recursion (2.23), against r_j^2/2 of the scalar's list (no_echo.py at D = inf) at w = 1.
A zero is kept if it is the same at both n to 1e-7. Controls: the published 2/(1 + w)^2 and, at w = 1/5, 50/9."""
import csv
import sys
from fractions import Fraction as Fr

import numpy as np
from mpmath import mp, mpf

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
R = ["1", "1.622522091387", "2.105483070234", "2.511054801035", "2.866293018709", "3.185673639148"]           # no_echo.py --D=inf


def late(w, eta, n):
    """a_n and its size scale, exactly the recursion (2.23)"""
    L = (1 + w)**2 * eta - 2; a, b, d = [mpf(0)], [mpf(1)], [mpf(1)]; c = 1 if kw.get("mutate") == "recursion" else 2
    for k in range(1, n + 1):
        a.append(((L + 2) * b[k - 1] - 2 * d[k - 1] + sum((k + j + c * w / (1 + w)) * a[j] * d[k - 1 - j] for j in range(1, k))) / w)
        b.append(-sum(a[j] * b[k - j] for j in range(1, k + 1)) / (2 * k)); d.append(-w / (k * (1 + w)) * sum(a[j] * d[k - j] for j in range(1, k + 1)))
    return a[n]


def zeros(w, n, lo, hi, m):
    xs = [lo + (hi - lo) * mpf(i) / m for i in range(m + 1)]; v = [mp.sign(late(w, x, n)) for x in xs]; out = []
    for x, y, p, q in zip(xs, xs[1:], v, v[1:]):
        if p * q < 0:
            for _ in range(44):
                z = (x + y) / 2; s = mp.sign(late(w, z, n)); x, y = (z, y) if s == p else (x, z)
            out.append((x + y) / 2)
    return out


if __name__ == "__main__":
    mp.dps = 40; n1, n2 = map(int, kw.get("n", "40,60").split(",")); rows, bad = [], 0; lo, hi, m = kw.get("range", "0.3,5.5,65").split(",")
    for t in kw.get("w", "1").split(","):
        w = mpf(Fr(t).numerator) / Fr(t).denominator; A, B = zeros(w, n1, mpf(lo), mpf(hi), int(m)), zeros(w, n2, mpf(lo), mpf(hi), int(m)); keep = [b for b in B if any(abs(a - b) < 1e-7 for a in A)]
        ref = [("2/(1+w)^2", 2 / (1 + w)**2)] + ([("50/9", mpf(50) / 9)] if t in ("1/5", "0.2") else []) + ([(f"r_{j}^2/2", mpf(r)**2 / 2) for j, r in enumerate(R)] if w == 1 else [])
        print(f"w {t}: " + ", ".join(mp.nstr(z, 12) for z in keep) + f"   ({len(B) - len(keep)} zeros moved with n)")
        for name, v in ref:
            if not mpf(lo) < v < mpf(hi): continue
            e = min([abs(z - v) for z in keep] + [mpf(9)]); bad += e > 1e-7; print(f"    {name} = {mp.nstr(v, 12)}: nearest zero off by {mp.nstr(e, 2)}  {'OK' if e < 1e-7 else 'FAIL'}")
        if w == 1: extra = [z for z in keep if min(abs(z - v) for _, v in ref) > 1e-7]; bad += len(extra); print("    zeros with no partner:", [mp.nstr(z, 8) for z in extra])
        rows += [[t, j, mp.nstr(z, 13)] for j, z in enumerate(keep)]
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["w", "j", "eta_00"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
