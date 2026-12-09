#!/usr/bin/env python3
"""The local log-slope L(D) = (D - 3) Delta'/Delta of the low-D points and of the sqrt(D - 3) formula
(plot_lowD_values.C_DELTA). Points: data/delta_dd_lowD.csv and, below its lowest D, data/delta_tilted_lowD.csv
(lowD_rows.py joins them; tilted=False leaves the second out), the largest M at each D, differences between neighbours,
D <= --Dmax. A power law Delta = c (D - 3)^alpha has L = alpha at every D; the formula's L goes to 0 as 0.71 sqrt(D - 3).
Prints the table and the largest |measured - formula|; plot_lowD_logslope.py draws it.
    cd hp && python3 lowD_logslope.py [--Dmax=3.3]
"""
import csv
import math
import os
import sys

import plot_lowD_values as P
from lowD_rows import rows as table_rows

HERE = os.path.dirname(os.path.abspath(__file__))


def formula_L(D, h=1e-6):
    return (D - 3) * (P.formula(P.C_DELTA, D + h) - P.formula(P.C_DELTA, D - h)) / (2 * h) / P.formula(P.C_DELTA, D)


def table(Dmax=3.3, tilted=True):
    """[(D midpoint, L measured, L of the formula)] between neighbouring points at the largest M"""
    rows = table_rows(tilted)
    best = {}
    for r in rows:
        D, M = float(r["D"]), int(r["M"])
        if D <= Dmax and (D not in best or M > best[D][0]):
            best[D] = (M, float(r["Delta_hi"]) + float(r["Delta_lo"] or 0))
    Ds = sorted(best)
    out = []
    for a, b in zip(Ds, Ds[1:]):
        Dm = (a + b) / 2
        L = (Dm - 3) * (best[b][1] - best[a][1]) / (b - a) / ((best[a][1] + best[b][1]) / 2)
        out.append((Dm, L, formula_L(Dm)))
    return out


def main():
    Dmax = float(dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a).get("Dmax", 3.3))
    rows = table(Dmax)
    print("| D (midpoint) | s = sqrt(D - 3) | L measured | L of the formula |")
    print("|---|---|---|---|")
    for Dm, L, Lf in rows:
        print(f"| {Dm:.6f} | {math.sqrt(Dm - 3):.4f} | {L:.5f} | {Lf:.5f} |")
    worst = max(rows, key=lambda r: abs(r[1] - r[2]))
    peak = max(rows, key=lambda r: r[1])
    print(f"largest |measured - formula| {abs(worst[1] - worst[2]):.1e} at D {worst[0]:.6f}; L of the formula at 3.0425, 3.04, 3.02: "
          + ", ".join(f"{formula_L(D):.4f}" for D in (3.0425, 3.04, 3.02)))
    print(f"peak L {peak[1]:.4f} at D {peak[0]:.4f}; lowest D {rows[0][0]:.4f}: L {rows[0][1]:.4f} (formula {rows[0][2]:.4f}); "
          "nearest midpoints to 3.0425 and 3.04: "
          + ", ".join(f"D {r[0]:.5f} L {r[1]:.4f} (formula {r[2]:.4f})" for r in (min(rows, key=lambda r: abs(r[0] - D0)) for D0 in (3.0425, 3.04)))
          + f"; below 0.15 up to D {max(r[0] for r in rows if r[0] < peak[0] and r[1] < 0.15):.4f}")


if __name__ == "__main__":
    main()
