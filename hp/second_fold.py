#!/usr/bin/env python3
"""Fold signs of the second echoing solution's branch in D, beside the known solution's (#1326).

    python3 second_fold.py TABLE.csv [--mutate=fold]      (TABLE.csv: hp/data/second_solution_low.csv)

With s = 1/(D-2), the slope between neighbouring points m = (Y_b - Y_a)/(s_b - s_a) for Y = Delta, A (|harmonic 1 of p1|
sqrt(n), the table's column) and c1 = A/sqrt(n). At a fold in D, Y(s) has a square-root branch point: m grows without
bound and 1/m^2 goes to 0 linearly in s. A fold is called when 1/m^2 falls over three consecutive points (two successive
decreases, walking down in D) for Delta and for A, while the known solution's does not. The known Delta comes from
the table's Delta_known (D from 74) or delta_all.csv (cubic in s through the four nearest rows), the known A and c1 from
the table's columns (D from 74).
Prints each m and 1/m^2, and the D where a line through the last three 1/m^2 reaches 0 when they fall. Also prints where the
two Deltas cross and the second's A there (cubics in s through the four nearest points). Exit 0: no fold called, 1: a fold
called or a NaN in a slope. --mutate=fold bends the second solution's last points of the table onto a planted square-root
branch (fold at n = 0.9 (D_min - 2), below the table's lowest D) and must exit 1. Rows without an A (the finer grids below D 36, typed
from a report) are left out.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DELTA_ALL = os.path.join(HERE, "data", "delta_all.csv")


def known_delta(D):
    """the known Delta at D < 74 from delta_all.csv: cubic in s through the four nearest rows (err below 1e-10, within 0.5
    of D), or None"""
    rows = []
    for r in csv.DictReader(open(DELTA_ALL)):
        if r["Delta"] and r["err"] and float(r["err"]) < 1e-10 and abs(float(r["D"]) - D) < 0.5:
            rows.append((float(r["D"]), float(r["Delta"])))
    rows = sorted(set(rows), key=lambda t: abs(t[0] - D))[:4]
    if len(rows) < 4:
        return None
    s = [1 / (d - 2) for d, _ in rows]
    return float(np.polyval(np.polyfit(s, [v for _, v in rows], 3), 1 / (D - 2)))


def slopes(Ds, Y):
    """(D midpoint, m, 1/m^2) between neighbouring points, Ds descending"""
    out = []
    for i in range(len(Ds) - 1):
        sa, sb = 1 / (Ds[i] - 2), 1 / (Ds[i + 1] - 2)
        m = np.float64(Y[i + 1] - Y[i]) / np.float64(sb - sa)
        out.append((0.5 * (Ds[i] + Ds[i + 1]), m, 1 / (m * m)))
    return out


def bends(sl):
    """True when 1/m^2 fell over the last three points (two successive decreases) of the slopes sl"""
    w = [t[2] for t in sl]
    return len(w) >= 3 and w[-1] < w[-2] < w[-3]


def fold_d(sl):
    """the D where a line through the last three 1/m^2 against D reaches 0, or None"""
    d = [t[0] for t in sl[-3:]]
    w = [t[2] for t in sl[-3:]]
    a, b = np.polyfit(d, w, 1)
    return -b / a if a > 0 else None


def crossing(Ds, Y, A):
    """(D, Delta, A) where the second solution's Delta meets the known one's between two neighbouring points, or None"""
    def at(D, v):
        i = sorted(range(len(Ds)), key=lambda j: abs(1 / (Ds[j] - 2) - 1 / (D - 2)))[:4]
        return float(np.polyval(np.polyfit([1 / (Ds[j] - 2) for j in i], [v[j] for j in i], 3), 1 / (D - 2)))

    def gap(D):
        k = known_delta(D)
        return None if k is None else at(D, Y) - k
    for hi, lo in zip(Ds, Ds[1:]):
        a, b = gap(hi), gap(lo)
        if a is None or b is None or a * b > 0:
            continue
        for _ in range(40):
            D = 0.5 * (hi + lo)
            hi, lo = (D, lo) if gap(D) * a > 0 else (hi, D)
        return D, known_delta(D), at(D, A)
    return None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    rows = sorted((r for r in csv.DictReader(open(args[0])) if r["A"]), key=lambda r: -float(r["D"]))
    Ds = [float(r["D"]) for r in rows]
    n = [d - 2 for d in Ds]
    Y = {"Delta": [float(r["Delta"]) for r in rows], "A": [float(r["A"]) for r in rows]}
    Y["c1"] = [a / np.sqrt(k) for a, k in zip(Y["A"], n)]
    if o.get("mutate") == "fold":
        sf, k = 1 / (0.9 * (min(Ds) - 2)), 0.3
        for q in Y:
            Y[q] = [Y[q][0] + k * (np.sqrt(sf - 1 / (Ds[0] - 2)) - np.sqrt(sf - 1 / (d - 2))) for d in Ds]
    kd = [(float(r["D"]), float(r["Delta_known"]) if r["Delta_known"] else known_delta(float(r["D"]))) for r in rows]
    kd = [(d, v) for d, v in kd if v is not None]
    K = {"Delta": [v for _, v in kd]}
    kn = [(float(r["D"]), float(r["A_known"])) for r in rows if r["A_known"]]
    kD = [d for d, _ in kn]
    K["A"] = [a for _, a in kn]
    K["c1"] = [a / np.sqrt(d - 2) for d, a in kn]
    called = {}
    for q in ("Delta", "A", "c1"):
        for who, dd, yy in (("second", Ds, Y[q]), ("known", [d for d, _ in kd] if q == "Delta" else kD, K[q])):
            sl = slopes(dd, yy)
            if any(not np.isfinite(t[1]) or not np.isfinite(t[2]) for t in sl):
                print(f"NaN or infinite slope in {q} {who}")
                sys.exit(1)
            called[(q, who)] = bends(sl)
            print(f"{q} {who}: " + "  ".join(f"D {d:.1f} m {m:.4f} 1/m2 {w:.5f}" for d, m, w in sl))
            if bends(sl):
                print(f"  1/m^2 falls over the last three points; line reaches 0 at D {fold_d(sl):.2f}")
    x = crossing(Ds, Y["Delta"], Y["A"])
    print(f"the two Deltas cross at D {x[0]:.2f}, Delta {x[1]:.5f}, the second's A {x[2]:.4f}" if x else "the two Deltas do not cross")
    fold = called[("Delta", "second")] and called[("A", "second")] and not called[("Delta", "known")]
    print("FOLD CALLED" if fold else "no fold called")
    sys.exit(1 if fold else 0)


if __name__ == "__main__":
    main()
