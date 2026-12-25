#!/usr/bin/env python3
"""trunc_compare.py: the zeros of the M-harmonic system for M = 1, 3, ..., against the full solution's center (#361, proof/A_all_truncation.md section 5).

conv.py's Newton (float64, the system of trunc_fm.py) at every odd M, each started from the last M's zero (M = 1 from its own stored start, then 3 from conv.py's ZEROS['first'],
5, 7, ... lifted). For each M the row holds omega_M, Delta_M = 2 pi / omega_M and the distance to the center of nk_point.py (the omega of CENTER, a saved center; its zero is within 2.2e-15 of it,
proof/A_all.md section 6), the ratio to the previous row, and the same for A = |Y_(0,1)|. The float64 floor of the rows is about 1e-13 in omega (their residual is in the column `residual`).

    trunc_compare.py OUT.csv CENTER_NORMS.json [--Mmax=31] [--J=46] [--rho=0.05] [--mutate=shift]
    trunc_compare.py data/trunc_compare.csv data/trunc_norms.json      from solver/inner_conv (writes data/trunc_compare.csv, 3 min, float64)
    CENTER_NORMS.json is trunc_norms.py's output (its `omega`, a decimal of the center's omega). Exit 1 when a distance does not fall by a factor 2 per step of M over M = 5 ... 15, or a Newton run does not converge.
    --mutate=shift moves the center's omega by 1e-6: the distances then stop falling (exit 1)."""
import csv
import json
import os
import sys

import numpy as np
from mpmath import mp, mpf, pi

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import conv

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]


def main():
    mp.dps = 30; Mmax, J, rho = int(kw.get("Mmax", 31)), int(kw.get("J", 46)), float(kw.get("rho", 0.05)); w_c = mpf(json.load(open(args[1]))["omega"]) + (mpf("1e-6") if kw.get("mutate") == "shift" else 0)
    rows, prev, bad = [], None, 0
    for M0, name, Jr, rr in ((1, "first1", 34, 0.1), (3, "first", J, rho)):
        _, A, w, H = conv.ZEROS[name]; s = conv.Conv(M0, Jr, rr); x = s.forward(A, w * conv.W0, H); x, r, st = s.newton(x)
        if M0 == 1: rows.append((1, Jr, rr, r, x, s)); continue
        rows.append((3, Jr, rr, r, x, s)); last = (s, x)
    s, x = last
    for M in range(5, Mmax + 1, 2):
        t = conv.Conv(M, J, rho); x, r, st = t.newton(t.lift(s, x)); s = t; rows.append((M, J, rho, r, x, t)); print(f"M {M}: |R| {r:.0e}", flush=True)
        if r > 1e-8: bad += 1
    out = []; prevd = None
    for M, Jr, rr, r, x, t in rows:
        w = mpf(float(x[t.n])); d = abs(w - w_c); a = float(t.report(x)["A"]); out.append(dict(M=M, J=Jr, rho=rr, residual=f"{r:.0e}", omega=mp.nstr(w, 16), Delta=mp.nstr(2 * pi / w, 14), dist_omega=mp.nstr(d, 4), ratio_to_previous=("" if prevd is None else mp.nstr(prevd / d, 4)), A=f"{a:.12f}")); prevd = d
    with open(args[0], "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(out[0])); wr.writeheader(); wr.writerows(out)
    for o in out: print(o)
    d = [float(o["dist_omega"]) for o in out if 5 <= o["M"] <= 15]; ok = all(a > 2 * b for a, b in zip(d, d[1:])); print("falls by more than 2 per step over M = 5..15:", ok)
    return 0 if ok and not bad else 1


if __name__ == "__main__": sys.exit(main())
