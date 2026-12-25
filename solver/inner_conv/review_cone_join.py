#!/usr/bin/env python3
"""review_cone_join.py: distances between centre polynomials (the norm of the certificate: sum |dY(p, mu)| rho^p + |dw|), in python-flint balls (#89 review, step 6).

    review_cone_join.py join  --box=NAME,LO,HI,POLY ... [--out=data/review_cone_join.csv]   the later runs' neighbours at each shared e
    review_cone_join.py omega --box=NAME,LO,HI,POLY,RECORD.json ...                          the later omega polynomial against main's record (earlier run), at 9 e
    --mutate=shift   moves the second box's centre by 1e-9 in omega (the join distances must then fail the 1e-13 line: exit 1)
Exit 0 when every distance is below its line (join: 1e-13; omega: 1e-15, the printed digits of the record are 45)."""
import argparse
import csv
import json
import sys
from fractions import Fraction

from flint import arb, ctx

import review_cone_range as R


def dist(PA, boxA, PB, boxB, e, shift=0.0):
    ctx.prec = 128
    eb = R.fq(e); YA, wA = R.centre_at(PA, boxA[0], boxA[1], eb); YB, wB = R.centre_at(PB, boxB[0], boxB[1], eb)
    MA, MB = PA["MY"], PB["MY"]; M = max(MA, MB); tot = arb(0); rho = R.fq(R.RHO)
    for p in range(max(len(YA), len(YB))):
        for mu in range(-M, M + 1):
            a = YA[p][mu + MA] if p < len(YA) and abs(mu) <= MA else None; b = YB[p][mu + MB] if p < len(YB) and abs(mu) <= MB else None
            if a is None and b is None: continue
            d = (a if a is not None else 0 * YB[0][0]) - (b if b is not None else 0 * YA[0][0])
            tot += abs(d)
    return (tot + abs(wA - wB - shift)).upper()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("join", "omega")); ap.add_argument("--box", action="append", default=[]); ap.add_argument("--out"); ap.add_argument("--mutate", choices=("shift",))
    cfg = ap.parse_args(); ctx.prec = 128; ok = True; bs = [b.split(",") for b in cfg.box]
    if cfg.mode == "join":
        P = [R.read_poly(b[3]) for b in bs]; rows = []
        for i in range(len(bs) - 1):
            e = Fraction(bs[i][2]); assert e == Fraction(bs[i + 1][1])
            d = dist(P[i], (Fraction(bs[i][1]), Fraction(bs[i][2])), P[i + 1], (Fraction(bs[i + 1][1]), Fraction(bs[i + 1][2])), e, 1e-9 if cfg.mutate else 0.0)
            print(f"box {bs[i][0]} and box {bs[i + 1][0]} at e = {e} (D = {'inf' if e == 0 else 2 + 1 / e}): centres {float(d):.3e} apart in the norm of the certificate"); rows.append((bs[i][0], bs[i + 1][0], str(e), float(d)))
            ok = ok and float(d) < 1e-13
        if cfg.out and not cfg.mutate:
            with open(cfg.out, "w", newline="") as f:
                w = csv.writer(f); w.writerow(["box_a", "box_b", "e", "centre_distance"]); [w.writerow([a, b, e, f"{d:.4e}"]) for a, b, e, d in rows]
    else:
        for b in bs:
            lo, hi = Fraction(b[1]), Fraction(b[2]); P = R.read_poly(b[3]); rec = json.load(open(b[4])); wr = [arb(v) for v in eval(rec["w"]) ] if isinstance(rec["w"], str) else [arb(v) for v in rec["w"]]
            worst = 0.0
            for k in range(9):
                e = lo + (hi - lo) * k / 8; s = (2 * R.fq(e) - R.fq(lo) - R.fq(hi)) / (R.fq(hi) - R.fq(lo)); T = [arb(1), s]
                while len(T) < max(len(wr), P["K"]): T.append(2 * s * T[-1] - T[-2])
                wA = sum((P["w"][m] * T[m] for m in range(P["K"])), arb(0)); wB = sum((wr[m] * T[m] for m in range(len(wr))), arb(0)); d = float((abs(wA - wB)).upper()); worst = max(worst, d)
            print(f"box {b[0]}: omega polynomial, later run against main's record ({len(wr)} Chebyshev coefficients, record {rec['code']['commit']}): largest |dw| over 9 e is {worst:.2e}"); ok = ok and worst < 1e-15
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
