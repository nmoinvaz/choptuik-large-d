#!/usr/bin/env python3
"""What is left of the loop between light cone and center: two fits, no derivation (notes/STORY.md, #1326).

    python3 solver/newmath/loop_gaps.py miss [--mutate=constant|shuffle]
        calculated minus measured gain at the held fields of rest_gain_held.csv as e^(-L) (a + b k), L the length of the rest, k the calculated gain, a and b complex.
        Fitted on the 20 fields between solutions 2 and 3, also with each field left out, and then used unchanged on the seven rows from solution 3 on.
        Bars: rms below 0.06 on the 20, below half of the unfitted rms on the seven.  constant: 1 in place of e^(-L).  shuffle: L of another field
    python3 solver/newmath/loop_gaps.py line [--mutate=rate]
        artanh(1/F), F the rate of the field at the center (rest_shape.csv), against the share of half a period: a straight line from 15 to 60 %.
        Bars at D 4: off by less than 0.015 in every solution and less than 0.005 in solutions 5 and 6.  rate: F itself in its place
Each command exits 1 when a bar is missed.  Numpy, float64."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")


def rows(name):
    with open(os.path.join(HERE, name), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def rms(v):
    return float(np.sqrt(np.mean(np.abs(v) ** 2)))


def turns(v):
    return f"{abs(v):.2f} at {np.angle(v) / 2 / math.pi:+.2f}"


def miss():
    R = rows("rest_gain_held.csv")
    gain = lambda q: np.array([float(r[q + "_size"]) * np.exp(2j * math.pi * float(r[q + "_turns"])) for r in R])  # noqa: E731
    k, d, L = gain("calculated"), gain("calculated") - gain("measured"), np.array([float(r["wait"]) for r in R])
    low = np.array([not r["field"].startswith("solution") and float(r["h"]) < 5.66 for r in R])
    high = np.array([float(r["h"]) > 5.66 for r in R])
    if MUT == "shuffle":
        L = np.random.default_rng(1).permutation(L)
    w = np.ones(len(R)) if MUT == "constant" else np.exp(-L)
    A = np.c_[w, w * k]
    fit = lambda i: np.linalg.lstsq(A[i], d[i], rcond=None)[0]  # noqa: E731
    q = fit(low)
    out = [d[i] - A[i] @ fit(low & (np.arange(len(R)) != i)) for i in np.flatnonzero(low)]
    a, b, c, e = rms(d[low]), rms(d[low] - A[low] @ q), rms(d[high]), rms(d[high] - A[high] @ q)
    print(f"{low.sum()} fields between solutions 2 and 3: rms {a:.3f} -> {b:.3f}, each left out {rms(np.array(out)):.3f}; a {turns(q[0])}, b {turns(q[1])} of a turn")
    print(f"{high.sum()} rows from solution 3 on, not fitted: rms {c:.3f} -> {e:.3f}")
    return b < 0.06 and e < c / 2


def line():
    W, ok = {}, True
    for r in rows("rest_shape.csv"):
        W.setdefault((float(r["D"]), int(r["solution"])), []).append((float(r["share"]), float(r["rate"])))
    for (D, k), P in sorted(W.items()):
        x, F = np.array([p for p in sorted(P) if 0.149 < p[0] < 0.601]).T
        y = F if MUT == "rate" else np.arctanh(1 / F)
        b, a = np.polyfit(x, y, 1)
        off = np.abs(y - a - b * x).max()
        print(f"D {D:g}, solution {k}: slope {b:+.3f}, start {a:.3f}, off by {off:.4f}; slope over 2 arcoth sqrt(D - 1) {b / (2 * math.atanh(1 / math.sqrt(D - 1))):.3f}")
        ok &= D != 4 or off < (0.005 if k in (5, 6) else 0.015)
    return ok


if __name__ == "__main__":
    todo = {"miss": miss, "line": line}.get(sys.argv[1] if len(sys.argv) > 1 else "")
    good = todo() if todo else sys.exit(__doc__)
    print("PASS" if good else "FAIL")
    sys.exit(not good)
