#!/usr/bin/env python3
"""The Delta(D) formula of data/delta_formula.json against the walk's points solved below its lowest fitted D, 3.00621875 (#1206, #1302).

The solved Delta are data/stretched_walk.csv's rows at M' 384 (W152 and on), none of them in the fit. W152 was solved 2 h before the
fit was made, the others after it. The bar at each D is the spread over the passing fits (data/formula_cut_i1206r_predict.csv) at
the nearest D above or equal: a spread, not a bound.

    python3 delta_formula_score.py [--csv=data/delta_formula_score.csv] [--mutate=point]

Exit 1 when a miss exceeds its bar. --mutate=point moves the lowest solved Delta by 1e-7 and must fail.
"""
import csv
import json
import os
import sys
from decimal import Decimal

from delta_formula import delta

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def rows(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def main():
    opt = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
    with open(os.path.join(DATA, "delta_formula.json")) as f:
        F = json.load(f)
    bars = {Decimal(r["D"]): r["spread_cells"] for r in rows("formula_cut_i1206r_predict.csv")}
    solved = [r for r in rows("stretched_walk.csv") if r["M"] == "384" and r["verdict"] == "PASS"]
    out, bad = [], 0
    for r in solved:
        d, value = Decimal(r["D"]), Decimal(r["Delta"])
        if opt.get("mutate") == "point" and r is solved[-1]:
            value += Decimal("1e-7")
        formula, bar = delta(r["D"], F), bars[min(b for b in bars if b >= d)]
        miss = value - formula
        ok = abs(miss) <= Decimal(bar)
        bad += not ok
        out.append(dict(W=r["W"], D=r["D"], Delta=r["Delta"], formula=f"{formula:.20f}", miss=f"{miss:.3e}", bar=bar, inside=int(ok)))
        print(f"{'ok  ' if ok else 'FAIL'} W{r['W']} D {r['D']:<11} solved {value:.14f} formula {formula:.14f} miss {miss:+.2e} bar {bar}")
    if not opt.get("mutate"):
        with open(opt.get("csv") or os.path.join(DATA, "delta_formula_score.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    return 1 if bad or not out else 0


if __name__ == "__main__":
    sys.exit(main())
