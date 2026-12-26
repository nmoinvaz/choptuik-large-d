#!/usr/bin/env python3
"""Delta(D = infinity) of solutions 3 and 4 as a polynomial in x = 1/(D - 2) (#1326).

    python3 limit_1326s34.py [--mutate=x] > data/limit_1326s34.txt

Two sets of points per solution, each fitted at degrees 2, 3 and 4 with la.polyfit (float64 fit of a double-double solve, #1167):
`stored` is ladder_table.stored(), the M 32 rows of the ladder for D >= 100, up to D 1291 (solution 4's are kf 5 rows, a tied
tail); `series` is series_ref_1326s34.csv, the series solver's Delta at D 50-519 (7 digits). The limit of each fit is printed with the
largest residual. The limit quoted is the highest degree's and its spread the change from the degree below: a fit-choice spread,
no bound. The exit is 1 if a set's highest-degree fit leaves a residual over 5e-5, which --mutate=x (a point moved by 1e-3) must
cause.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "solver", "proof"))
import la  # noqa: E402
import numpy as np  # noqa: E402

from ladder_table import SERIES, stored  # noqa: E402


def fit(D, y, shift):
    x = 1 / (np.asarray(D, dtype=float) - shift)
    out = []
    for deg in (2, 3, 4):
        if len(D) > deg + 1:
            c = la.polyfit(x, y, deg)
            out.append((deg, c[-1], float(np.abs(y - np.polyval(c, x)).max())))
    return out


def main():
    mutate = "--mutate=x" in sys.argv
    ref = [r for r in csv.DictReader(open(SERIES, newline=""))]
    bad = 0
    for sol in ("3", "4"):
        st = {float(D): float(v) for D, v in stored(sol).items() if D >= 100}
        se = {float(r["D"]): float(r["Delta"]) for r in ref if r["solution"] == sol and float(r["D"]) >= 50}
        for name, d in (("stored", st), ("series", se)):
            D = sorted(d)
            y = np.array([d[k] for k in D])
            if mutate:
                y[-1] += 1e-3
            res = fit(D, y, 2.0)
            print(f"solution {sol} {name}: {len(D)} points D {D[0]:g}-{D[-1]:g}")
            for deg, v, r in res:
                print(f"  degree {deg}: limit {v:.7f}, largest residual {r:.2e}")
            spread = abs(res[-1][1] - res[-2][1])
            print(f"  limit {res[-1][1]:.6f}, spread {spread:.1e}")
            bad += res[-1][2] > 5e-5
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
