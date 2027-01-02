#!/usr/bin/env python3
"""The number p = (D - 2) period/(4 w), w = 2 arcoth sqrt(D - 1), its growth with the solution number, and solution 3 near D = 3 (notes/STORY.md, #1326).

  python3 solver/newmath/cone_number.py write RAWDIR          cone_number.csv; RAWDIR = I1326-lowd-mm5/rt/rtwalk/s3 of choptuik-large-d-raw
  python3 solver/newmath/cone_number.py check [RAWDIR] [--mutate=NAME]     the CSV against a new computation, and the bars; exit 1 when one is missed
                                                              without RAWDIR the rows of `near3` are only held against their bars
  number  p of every solution at D 4; its period 2 w p against the stored one without the 2 (by definition), and the area of one reversal: p is also the
          power of a field that is not smooth on the past light cone.  Bar: the area is w within 1 % from solution 2 on       --mutate=area  (w from D - 2)
  law     p = a k + b at D 4 from D 3.5 to 5 without D 4, 15 fits; the same on synthetic data with a = sqrt 2, b = 0.  Bars: the synthetic data come
          back within 0.02 and 0.06; the real b is above 0.06 in every fit                                                    --mutate=root2  (synthetic for real)
  near3   solution 3 on the cone and at the center, D 3.2 to 3.0017: least miss of two exact reversals, the spike on the cone and the arrival of the
          center's second burst.  Bar: they lie within 0.02 of half a period                                                  --mutate=delay  (light takes no time)
Numpy, float64."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "cone_number.csv")
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
NEAR = ("M192/3.2", "M192/3.05", "M192/3.01", "M192/3.004", "M256/3.0017")
R2 = math.sqrt(2)


def read(name):
    return list(csv.DictReader(open(os.path.join(ROOT, name), newline="")))


def w(D):
    return 2 * math.atanh(1 / math.sqrt(D - (2 if MUT == "area" else 1)))


def periods():
    P = {}
    for name, key in (("solver/newmath/flow_period.csv", "period"), ("hp/data/solutions_all_D.csv", "Delta"), ("solver/newmath/center_size.csv", "Delta"), ("solver/newmath/flow_period_walk6.csv", "period")):
        for r in read(name):
            if r["D"] != "inf" and r.get("grade", "solved") == "solved" and r.get("best", "1") == "1":
                P.setdefault((round(float(r["D"]), 6), int(r["solution"])), float(r[key]))
    return P


def number(P):
    rows, bad = [], 0
    area = {int(r["solution"]): float(r["w"]) for r in read("solver/newmath/reversal.csv") if r["D"] in ("4", "4.0") and r["w"]}
    for k in range(1, 7):
        p = 2 * P[4.0, k] / 4 / w(4)
        rows.append(("number", 4, k, "p", p))
        if k in area:
            rows.append(("number", 4, k, "area_over_w", area[k] / w(4)))
            bad += k > 1 and abs(area[k] / w(4) - 1) > 0.01
    return rows, bad


def fit(data, kmin, lo, hi, ds, dc, decay):
    """p = a(D) k + b(D) [+ c(D) 2^-k], polynomials in D - 4, D 4 left out; a, b at D 4, the worst miss and the condition number"""
    line = lambda D, k: [k * (D - 4) ** i for i in range(ds + 1)] + [(D - 4) ** i for i in range(dc + 1)] + ([0.5 ** k, 0.5 ** k * (D - 4)] if decay else [])
    q = [(line(D, k), v) for (D, k), v in data.items() if lo <= D <= hi and k >= kmin and abs(D - 4) > 1e-6]
    A, b = np.array([a for a, _ in q]), np.array([v for _, v in q])
    x = np.linalg.lstsq(A, b, rcond=None)[0]
    return x[0], x[ds + 1], np.abs(A @ x - b).max(), np.linalg.cond(A)


def law(P):
    real = {(D, k): (D - 2) * v / 4 / w(D) for (D, k), v in P.items() if 3.4 <= D <= 5.01 and 2 < k < 7}
    plant = {(D, k): (R2 + 0.49 * (D - 4) - 0.09 * (D - 4) ** 2) * k + 0.30 * (D - 4) + 0.006 * (-0.6) ** (k - 3) for D, k in real}
    rows, bad = [], 0
    for name, data in (("synthetic", plant), ("solved", plant if MUT == "root2" else real)):
        got = []
        for kmin in (3, 4):
            for lo, hi in ((3.5, 5.01), (3.6, 4.81), (3.7, 5.01)):
                for ds, dc, decay in ((2, 2, 0), (3, 2, 0), (2, 2, 1)):
                    if decay and kmin > 3:
                        continue
                    a, b, miss, cond = fit(data, kmin, lo, hi, ds, dc, decay)
                    bad += miss > 0.02 or cond > 1e5
                    got.append((a, b))
        a, b = np.array(got).T
        rows += [("law", 4, "", f"{name}_{n}", v) for n, v in (("slope_least", a.min()), ("slope_most", a.max()), ("offset_least", b.min()), ("offset_most", b.max()))]
        bad += np.abs(a - R2).max() > 0.02 or np.abs(b).max() > 0.06 if name == "synthetic" else b.min() < 0.06
    for (D, k), v in sorted(P.items()):
        if 3 < D <= 7 and k > 3 and (D, k - 1) in P:
            rows.append(("step", D, k, "p_step", (D - 2) * (v - P[D, k - 1]) / 4 / w(D)))
    return rows, bad


def near3(raw):
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import reversal_switch as V
    Q, rt = V.modules()
    sys.argv = argv
    N, rows = Q.NQ, []
    tg = 2 * np.pi * np.arange(N) / N
    for name in NEAR:
        st = rt.load_state(os.path.join(raw, name + ".rts"))
        D, h, mu = float(st["D"]), st["Delta"] / 2, st["mu"]
        g, tau, _ = V.cone(Q, st)
        F = R2 * np.array(Q.center_rt(st).V)
        T = np.append(tau, tau[0] + h)
        at = lambda t: np.interp(np.mod(t, 2 * np.pi), np.append(tg, 2 * np.pi), T) / h
        x, y = np.append(tau, tau[0] + h) / h, np.append(g, -g[0])
        j = np.where(y[:-1] * y[1:] <= 0)[0][0]
        zero = x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j])
        pos = np.mod(tau / h - zero, 1)
        o = np.argsort(pos)
        u, G = pos[o], np.abs(g[o])
        s = math.sqrt(D - 1)
        q = np.tanh(np.linspace(-9, 9, 6001))
        E = np.log(s + q) / (1 - s * s) + np.log1p(q) / (2 * (s - 1)) - np.log1p(-q) / (2 * (s + 1))
        E -= E[3000]
        two = np.minimum(np.interp(u * h, E, q), -np.interp((u - 1) * h, E, q))
        rows.append(("near3", D, 3, "period", 2 * h))
        rows.append(("near3", D, 3, "largest_miss_of_exact_reversals", np.abs(G - np.abs(two)).max()))
        arr = np.mod(at(tg + (0 if MUT == "delay" else math.log(2) / mu)) - zero, 1)
        o = np.argsort(arr)
        a, f = arr[o], F[o]
        turn = lambda x, v, lo, hi: [i for i in range(1, len(x) - 1) if lo < x[i] < hi and v[i] >= v[i - 1] and v[i] > v[i + 1]]
        flips = [a[i] for i in range(N - 1) if f[i] * f[i + 1] < 0]
        rows.append(("near3", D, 3, "center_reversal_arrives", min(flips, key=lambda v: abs(v - 0.28)) if MUT != "delay" else flips[0]))
        spike = turn(u, G, 0.65, 0.9)
        if spike:
            i = spike[-1]
            burst = max((k for k in turn(a, np.abs(f), 0.02, 0.98) if a[k] > 0.5 or MUT == "delay"), key=lambda k: abs(f[k]) if a[k] > 0.65 or MUT == "delay" else 0)
            rows += [("near3", D, 3, "spike_at", u[i]), ("near3", D, 3, "dent", min(G[(u > 0.65) & (u < u[i])])), ("near3", D, 3, "spike", G[i]), ("near3", D, 3, "burst_arrives", a[burst]), ("near3", D, 3, "burst", abs(f[burst]))]
    return rows


def bars3(rows):
    v = {(D, n): float(x) for t, D, _, n, x in rows if t == "near3"}
    Ds = sorted({float(D) for D, n in v if n == "spike_at"})
    return sum(abs(v[D, "burst_arrives"] - v[D, "spike_at"]) > 0.02 for D in Ds) + (len(Ds) != 3)


if __name__ == "__main__":
    todo = sys.argv[1] if len(sys.argv) > 1 else ""
    raw = next((a for a in sys.argv[2:] if not a.startswith("--")), None)
    if todo not in ("write", "check") or todo == "write" and (MUT or not raw) or MUT == "delay" and not raw:
        sys.exit(__doc__)
    P = periods()
    (A, bad1), (B, bad2) = number(P), law(P)
    old = [(r["table"], float(r["D"]), r["solution"], r["name"], float(r["value"])) for r in csv.DictReader(open(OUT))] if todo == "check" else []
    C = near3(raw) if raw else [r for r in old if r[0] == "near3"]
    rows = A + B + C
    for t, D, k, n, x in rows:
        if t != "step":
            print(f"{t:7s} D {D:<7g} {str(k):2s} {n:34s} {x:.6g}")
    bad = [("number", bad1), ("law", bad2), ("near3", bars3(C))]
    if todo == "check" and not MUT:
        new = {(t, round(float(D), 6), str(k), n): x for t, D, k, n, x in rows}
        bad.append(("csv", sum(abs(new.get((t, round(D, 6), k, n), 1e9) - x) > 1e-4 * max(1, abs(x)) for t, D, k, n, x in old) + (len(new) != len(old))))
    if todo == "write":
        with open(OUT, "w", newline="") as o:
            out = csv.writer(o, lineterminator="\n")
            out.writerow(("table", "D", "solution", "name", "value"))
            out.writerows((t, f"{D:.9g}", k, n, f"{x:.8g}") for t, D, k, n, x in rows)
    for n, b in bad:
        print("FAIL" if b else "ok  ", n, int(b))
    sys.exit(any(b for _, b in bad))
