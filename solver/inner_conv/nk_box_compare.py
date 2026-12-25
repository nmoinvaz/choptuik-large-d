#!/usr/bin/env python3
"""Delta(D) of a box certificate (nk_box.py) against the full solver's rows and the single-D certificates (#361, proof/A_all.md section 7).

    python3 nk_box_compare.py data/nk_box1.json [--mutate=shift]

The file holds the box [a, b] of 1/(D - 2), the Chebyshev coefficients of w on it (nk_box.py's poly.json) and the radius that bounds |w - w(center)|. Every row of hp/data/delta_all.csv and data/nk_runs.csv inside must agree within the radius plus its own error.
Exit 1 if one does not, or if there are fewer than 5 rows. --mutate=shift moves w by 1e-9 and must fail.
"""
import csv
import json
import os
import sys
from fractions import Fraction

from mpmath import mp, mpf, pi

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    mp.dps = 40; arg = [v for v in sys.argv[1:] if not v.startswith("--")]; o = json.load(open(arg[0])); a, b = map(Fraction, o["box"]); w = [mpf(v) for v in o["w"]]; r = mpf(o["radius"])
    if "--mutate=shift" in sys.argv: w[0] += mpf("1e-9")
    rows = [(q["D"], q["Delta"], q["err"] or "0", f"solver ({q['kind']})") for q in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv"), newline=""))]
    rows += [(q["D"], q["Delta"], q["Delta_err"], "certificate at this D") for q in csv.DictReader(open(os.path.join(HERE, "data", "nk_runs.csv"), newline="")) if q["closes"] == "yes"]; bad = n = 0; print("| D | Delta of the box | difference | allowed | source |\n|---|---|---|---|---|")
    for D, delta, err, src in sorted(rows, key=lambda q: float(q[0])):
        e = Fraction(0) if D == "inf" else 1 / (Fraction(D) - 2)
        if not a <= e <= b: continue
        s = (e - (a + b) / 2) / ((b - a) / 2); s = mpf(s.numerator) / s.denominator; t = [mpf(1), s]
        while len(t) < len(w): t.append(2 * s * t[-1] - t[-2])
        om = sum(x * y for x, y in zip(w, t)); d = 2 * pi / om; gap = d - mpf(delta); allow = d * r / om * mpf("1.000001") + abs(mpf(err)); ok = abs(gap) <= allow; bad += not ok; n += 1
        print(f"| {D} | {mp.nstr(d, 17)} | {mp.nstr(gap, 3)} | {mp.nstr(allow, 3)} | {src}{'' if ok else ' DIFFERS'} |")
    print(f"{n} rows, {bad} outside"); return int(bad > 0 or n < 5)


if __name__ == "__main__": sys.exit(main())
