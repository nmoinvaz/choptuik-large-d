#!/usr/bin/env python3
"""What is left of the loop between light cone and center: two fits, no derivation (notes/STORY.md, #1326).

    python3 solver/newmath/loop_gaps.py miss [--mutate=constant|shuffle]
        calculated minus measured gain at the held fields of rest_gain_held.csv as e^(-L) (a + b k), L the length of the rest, k the calculated gain, a and b complex.
        Fitted on the 20 fields between solutions 2 and 3, also with each field left out, and then used unchanged on the seven rows from solution 3 on.
        Bars: rms below 0.06 on the 20, below half of the unfitted rms on the seven.  constant: 1 in place of e^(-L).  shuffle: L of another field
    python3 solver/newmath/loop_gaps.py line [--mutate=rate]
        artanh(1/F), F the rate of the field at the center (rest_shape.csv), against the share of half a period: a straight line from 15 to 60 %.
        Bars at D 4: off by less than 0.015 in every solution and less than 0.005 in solutions 5 and 6.  rate: F itself in its place
    python3 solver/newmath/loop_gaps.py power [--D=D] [--hmax=H] [--flip=CURVE [--bar=E]] [--mutate=shuffle]
        the same fit with the power p of e^(-p L) left free, a and b complex (p on a grid of 0.01 from 0 to 3, a and b by least squares at each p), on the
        fields of rest_gain_held[_D<D>].csv that are no solution and have h up to H (5.66 at D 4).  --flip=CURVE takes the whole sum of flip_wave.csv on that curve in
        place of the calculated gain, and keeps the fields where the two weights differ by less than E (0.05) of it.  Prints p, its 1 sigma interval from the rms profile
        (sigma^2 the rms's own estimate, one real degree for each of the 4 real numbers of a and b), and p with each field left out, with L cut at each of
        three windows, and with b k dropped.  The rows' k and L with a known p (1, 1.5 and the fitted one) and the noise of the fit's own rms give p back with a median error
        over 20 seeds, the power the rows have to tell p apart; below 0.25 is a bar for the fitted one, for the two rivals a note.  The fit's rms must be below 0.06
        as in `miss`.  exit 1 when a bar is missed.  shuffle: L of another field, which must fail the rms bar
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


def power():
    D = float(next((a[4:] for a in sys.argv if a.startswith("--D=")), 4))
    hmax = float(next((a[7:] for a in sys.argv if a.startswith("--hmax=")), 5.66 if D == 4 else "nan"))
    if math.isnan(hmax):
        sys.exit("give --hmax=H, the half period of solution 3, for a D other than 4")
    R = [r for r in rows("rest_gain_held.csv" if D == 4 else f"rest_gain_held_D{D:g}.csv") if not r["field"].startswith("solution") and float(r["h"]) <= hmax]
    curve = next((a[7:] for a in sys.argv if a.startswith("--flip=")), "")
    bar = float(next((a[6:] for a in sys.argv if a.startswith("--bar=")), 0.05))
    if curve:
        flip = {r["solution"]: r for r in rows("flip_wave.csv") if float(r["D"]) == D and r["name"] == "whole" and float(r["curve"]) == float(curve)}
        R = [r for r in R if r["field"] in flip and float(flip[r["field"]]["error"]) < bar]
        for r in R:
            f = flip[r["field"]]
            r["calculated_size"], r["calculated_turns"] = f["size"], f["turns"]
    gain = lambda q: np.array([float(r[q + "_size"]) * np.exp(2j * math.pi * float(r[q + "_turns"])) for r in R])  # noqa: E731
    k, d, L = gain("calculated"), gain("calculated") - gain("measured"), np.array([float(r["wait"]) for r in R])
    if MUT == "shuffle":
        L = np.random.default_rng(1).permutation(L)
    P = np.arange(0, 3.0001, 0.01)

    def profile(k, d, L, drop=False, keep=None):
        i = np.ones(len(d), bool) if keep is None else keep
        r2 = []
        for p in P:
            w = np.exp(-p * L[i])
            A = np.c_[w] if drop else np.c_[w, w * k[i]]
            x = np.linalg.lstsq(A, d[i], rcond=None)[0]
            r2.append(np.sum(np.abs(d[i] - A @ x) ** 2))
        return np.array(r2), int(i.sum()), 2 if drop else 4

    def best(*a, **kw):
        r2, n, m = profile(*a, **kw)
        return P[np.argmin(r2)], r2, n, m

    noise = math.sqrt(best(k, d, L)[1].min() / len(L))

    def planted(p, drop, seed):
        g = np.random.default_rng(seed)
        a, b = g.normal(size=2) + 1j * g.normal(size=2)
        e = np.exp(-p * L) * (a + (0 if drop else b) * k) + noise * (g.normal(size=len(L)) + 1j * g.normal(size=len(L))) / math.sqrt(2)
        return best(k, e, L, drop=False)[0]

    p, r2, n, m = best(k, d, L)
    ok = math.sqrt(r2.min() / n) < 0.06
    for q in sorted({1.0, 1.5, round(p, 2)}):
        got = np.array([planted(q, False, s) for s in range(20)])
        err = np.median(abs(got - q))
        ok &= q != round(p, 2) or err < 0.25
        print(f"planted p {q}{' (the fit)' if q == round(p, 2) else ''} at noise {noise:.3f}: median {np.median(got):.2f}, 16th to 84th percentile {np.percentile(got, 16):.2f} to {np.percentile(got, 84):.2f} over 20 seeds, median error {err:.2f}{'' if err < 0.25 else ': the rows do not tell this p'}")
    s2 = r2.min() / max(n * 2 - m, 1)
    inside = P[(r2 - r2.min()) / s2 <= 1]
    print(f"{n} fields up to h {hmax:g}: p = {p:.2f}, 1 sigma {inside.min():.2f} to {inside.max():.2f} (from the rms profile, a and b free), rms {math.sqrt(r2.min() / n):.3f}")
    alts = {f"field {j} left out": best(k, d, L, keep=np.arange(n) != j)[0] for j in range(n)}
    alts.update({f"L at {c:g} and above left out": best(k, d, L, keep=L >= c)[0] for c in (np.percentile(L, 20), np.percentile(L, 40))})
    alts["b k dropped"] = best(k, d, L, drop=True)[0]
    v = np.array(list(alts.values()))
    print(f"p over the fit choices: {v.min():.2f} to {v.max():.2f}, the spread (max minus min) {v.max() - v.min():.2f}; b k dropped {alts['b k dropped']:.2f}")
    for rival in (1.0, 1.5):
        print(f"  p - {rival:g} = {p - rival:+.2f}, {abs(p - rival) / max((inside.max() - inside.min()) / 2, 1e-9):.1f} half widths")
    return ok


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
    todo = {"miss": miss, "line": line, "power": power}.get(sys.argv[1] if len(sys.argv) > 1 else "")
    good = todo() if todo else sys.exit(__doc__)
    print("PASS" if good else "FAIL")
    sys.exit(not good)
