#!/usr/bin/env python3
"""The number p = (D - 2) period/(4 w), w = 2 arcoth sqrt(D - 1), its growth with the solution number, and solution 3 near D = 3 (notes/STORY.md, #1326).

  python3 solver/newmath/cone_number.py write RAWDIR RAWDIR2  cone_number.csv; RAWDIR = I1326-lowd-mm5/rt/rtwalk/s3 of choptuik-large-d-raw, RAWDIR2 = a clone of choptuik-large-d-raw2
  python3 solver/newmath/cone_number.py check [RAWDIR] [--mutate=NAME]     the CSV against a new computation, and the bars; exit 1 when one is missed
                                                              without RAWDIR the rows of `near3` are only held against their bars
  number  p of every solution at D 4; its period 2 w p against the stored one without the 2 (by definition), and the area of one reversal: p is also the
          power of a field that is not smooth on the past light cone.  Bar: the area is w within 1 % from solution 2 on       --mutate=area  (w from D - 2)
  law     p = a k + b at D 4 from D 3.5 to 5 without D 4, 15 fits; the same on synthetic data with a = sqrt 2, b = 0.  Bars: the synthetic data come
          back within 0.02 and 0.06; the real b is above 0.06 in every fit                                                    --mutate=root2  (synthetic for real)
  room    the period less the time of two exact reversals (|g| < 0.9), and the largest rate, solutions 1 and 2.  Bars: at D 4 less than 0 for solution 1,
          more than 3 for solution 2; above 0 for solution 1 from D 6 up, where its rate still stays below 0.9             --mutate=slow  (the exact one 20 % faster)
  meet    the rate at which two exact reversals cross that lie a half period apart, against the largest rate.  Bars: solution 1 at D 4 crosses between 0.84 and
          0.88 and turns back less than 0.06 below; solutions 2 to 6 cross above 0.98; solution 1 above D 8 turns back more than 0.1 below --mutate=slow
  ends    the D at which the rest of solutions 3 to 11 ends, rest^2 carried on to 0, and k/(D - 2) there; the D of a rest of 0.5 against a power of k through
          solutions 3 to 7.  Bars: k/(D - 2) grows by more than 0.03 from solution 3 to 10; the power is more than 1.5 % too high from solution 8 on
                                                                                                                              --mutate=scale  (one value for all)
  near3   solution 3 at D 3.2 to 3.0017 and solution 2 at D 3.005 to 3.00064631757, on the cone and at the center: largest miss of two exact reversals, the spike on the cone and the arrival of the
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
NEAR2 = ("I1326-rtlow192-dh610/s2_D3.005_M192", "I1326-rtlow192-dh610/s2_D3.002_M192", "I1326-rtlow192-dh610/s2_D3.001_M192", "I1326-rtlow192-dh610/s2_D3.00064631757_M192",
         "I1326-rtlow-macm3/e192/D3.000300078589", "I1326-rtlow-macm3/f192/D3.0000889249")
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


def exact(D, c=0.9):
    """the time of one exact reversal from -c to c: dg/dtau = (1 - g^2)(s + g)"""
    s = math.sqrt(D - 1)
    F = lambda g: math.log(s + g) / (1 - s * s) + math.log(1 + g) / (2 * (s - 1)) - math.log(1 - g) / (2 * (s + 1))
    return (F(c) - F(-c)) * (0.8 if MUT == "slow" else 1)


def room(P):
    """reversal_switch_swing.csv and _high.csv have the largest rate"""
    top = {}
    for f in ("reversal_switch_swing.csv", "reversal_switch_high.csv"):
        for r in read("solver/newmath/" + f):
            top[float(r["D"]), int(r.get("solution") or 1)] = (float(r["largest_rate"]), 2 * float(r["half_period"]))
    rows, left = [], {}
    for (D, k), (g, period) in sorted(top.items(), key=lambda q: (q[0][1], q[0][0])):
        if k > 2 or k == 1 and rows and rows[-1][2] == 1 and (D - 3) / (rows[-1][1] - 3) < 1.15:
            continue
        left[D, k] = period - 2 * exact(D)
        rows += [("room", D, k, "room_for_a_rest", left[D, k]), ("room", D, k, "largest_rate", g)]
    for D in (5.0, 6.0, 7.0):
        left[D, 1] = P[D, 1] - 2 * exact(D)
        rows.append(("room", D, 1, "room_for_a_rest", left[D, 1]))
    bad = (left[4.0, 1] >= 0) + (left[4.0, 2] <= 3) + any(v <= 0 for (D, k), v in left.items() if k == 1 and D >= 6) + any(top[D, 1][0] >= 0.9 for D, k in top if k == 1 and D >= 4)
    return rows, bad


def meet():
    """two exact reversals at the half period of a solution: the rate c at which their curves cross, against the largest rate; no bound for a rest is needed"""
    top = {}
    for r in read("solver/newmath/cone_waves.csv"):
        if float(r["D"]) == 4:
            k = int(r["solution"])
            top[4.0, k] = (max(R2 * abs(float(r["rate"])), top.get((4.0, k), (0,))[0]), float(r["half_period"]))
    for f in ("reversal_switch_swing.csv", "reversal_switch_high.csv"):
        for r in read("solver/newmath/" + f):
            D = float(r["D"])
            if int(r.get("solution") or 1) == 1 and min(abs(D - q) for q in (3.14, 3.3, 3.3997, 8.25, 10, 20.0437)) < 1e-3:
                top[D, 1] = (float(r["largest_rate"]), float(r["half_period"]))
    rows, x = [], {}
    for (D, k), (g, h) in sorted(top.items()):
        lo, hi = 0.0, 1 - 1e-12
        for _ in range(60):
            c = (lo + hi) / 2
            lo, hi = (c, hi) if exact(D, c) < h else (lo, c)
        x[D, k] = lo, g
        rows += [("meet", D, k, "exact_reversals_cross_at", lo), ("meet", D, k, "largest_rate", g)]
    c, g = x[4.0, 1]
    bad = int(not 0.84 < c < 0.88 or not 0 < c - g < 0.06) + sum(x[4.0, k][0] < 0.98 for k in range(2, 7)) + sum(a - b < 0.1 for (D, k), (a, b) in x.items() if D > 8)
    return rows, bad


def ends():
    """rest^2 falls linearly in D where the largest rate passes 0.9, so the last two rests go on to 0"""
    rest = {}
    for r in read("solver/newmath/reversal.csv"):
        if r["kind"] == "polar" and r["wait"] and 2 < int(r["solution"]) < 12 and float(r["D"]) > 6:
            rest.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["wait"])))
    rows, x, half = [], {}, {}
    for k, a in sorted(rest.items()):
        D, v = np.array(sorted(q for q in a if q[1] > 0)).T
        none = min(d for d, q in a if q == 0 and d > D[-1])
        end = D[-1] + v[-1] ** 2 * (D[-1] - D[-2]) / (v[-2] ** 2 - v[-1] ** 2)
        half[k] = float(np.interp(-0.5, -v, D))
        x[k] = k / (end - 2)
        if MUT == "scale":
            x[k] = 0.25
        rows += [("ends", 0, k, "last_D_with_rest", D[-1]), ("ends", 0, k, "first_D_without", none), ("ends", 0, k, "end", end), ("ends", 0, k, "k_over_D_minus_2", x[k]), ("ends", 0, k, "D_at_rest_0.5", half[k])]
    low = [k for k in half if k < 8]
    b, a = np.polyfit(np.log(low), np.log([half[k] - 2 for k in low]), 1)
    off = {k: (2 + math.exp(a) * k ** b) / half[k] - 1 for k in half if k > 7}
    rows += [("ends", 0, 0, "power", b), ("ends", 0, 0, "factor", math.exp(a))] + [("ends", 0, k, "power_too_high_by", v) for k, v in off.items()]
    return rows, int(x[10] - x[3] < 0.03) + int(min(off.values()) < 0.015)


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


def near2(raw2):
    """solution 2: the field's rate around a reversal on the cone, and the center's second burst in the time at which its light arrives"""
    sys.path.insert(0, HERE)
    argv, sys.argv = sys.argv, sys.argv[:1]
    import reversal_switch as V
    Q, rt = V.modules()
    sys.argv = argv
    N, rows = Q.NQ, []
    ends = np.append(2 * np.pi * np.arange(N) / N, 2 * np.pi)
    for name in NEAR2:
        st = rt.load_state(os.path.join(raw2, name + ".rts"))
        D, h, mu = float(st["D"]), st["Delta"] / 2, st["mu"]
        g, tau, _ = V.cone(Q, st)
        F = R2 * np.array(Q.center_rt(st).V)
        x, y = np.append(tau, tau[0] + h) / h - tau[0] / h, np.append(g, -g[0])
        over = lambda f, u, p: np.interp(np.mod(u, p), ends * p / (2 * np.pi), np.append(f, -f[0])) * (-1) ** np.floor(u / p)
        X = np.linspace(0, 3, 30001)[:-1]
        G = np.interp(np.mod(X, 1), x, y) * (-1) ** np.floor(X)
        first = X[np.where(G[:-1] * G[1:] <= 0)[0][0]]
        t = np.linspace(0, 6 * np.pi, 60001)[:-1]
        late = t + (0 if MUT == "delay" else math.log(2) / mu)
        A = np.floor(late / (2 * np.pi)) + np.interp(np.mod(late, 2 * np.pi), ends, x)
        C = over(F, t, 2 * np.pi)
        sign = np.sign(np.interp(first + 0.5, X, G))
        cone = (X - first > 0.6) & (X - first < 1.2)
        seen = (A - first > 0.7) & (A - first < 1.2)
        u, v, a, f = X[cone] - first, sign * G[cone], A[seen] - first, sign * C[seen]
        top = lambda q: [i for i in range(1, len(q) - 1) if q[i - 1] <= q[i] > q[i + 1]]
        rows.append(("near2", D, 2, "zeros_on_cone", float((v[:-1] * v[1:] < 0).sum())))
        b = max(top(f), key=lambda i: f[i], default=None)
        if b is not None:
            rows += [("near2", D, 2, "burst", f[b]), ("near2", D, 2, "burst_arrives", a[b])]
        spike = top(v)
        if spike:
            rows.append(("near2", D, 2, "spike_at", u[spike[-1]]))
    return rows


def bars2(rows):
    v = {(float(D), n): float(x) for t, D, _, n, x in rows if t == "near2"}
    Ds = sorted({D for D, n in v if n == "spike_at"})
    return sum(abs(v.get((D, "burst_arrives"), 9) - v[D, "spike_at"]) > 0.01 for D in Ds) + (len(Ds) != 5) + (v[min(D for D, _ in v), "zeros_on_cone"] != 3)


def bars3(rows):
    v = {(D, n): float(x) for t, D, _, n, x in rows if t == "near3"}
    Ds = sorted({float(D) for D, n in v if n == "spike_at"})
    return sum(abs(v[D, "burst_arrives"] - v[D, "spike_at"]) > 0.02 for D in Ds) + (len(Ds) != 3)


if __name__ == "__main__":
    todo = sys.argv[1] if len(sys.argv) > 1 else ""
    dirs = [a for a in sys.argv[2:] if not a.startswith("--")]
    if todo not in ("write", "check") or len(dirs) not in (0, 2) or todo == "write" and (MUT or not dirs) or MUT == "delay" and not dirs:
        sys.exit(__doc__)
    P = periods()
    (A, bad1), (B, bad2), (S, bad4), (M, bad6), (N, bad5) = number(P), law(P), room(P), meet(), ends()
    old = [(r["table"], float(r["D"]), r["solution"], r["name"], float(r["value"])) for r in csv.DictReader(open(OUT))] if todo == "check" else []
    C = near3(dirs[0]) if dirs else [r for r in old if r[0] == "near3"]
    E2 = near2(dirs[1]) if dirs else [r for r in old if r[0] == "near2"]
    rows = A + B + S + M + N + C + E2
    for t, D, k, n, x in rows:
        if t not in ("step", "room"):
            print(f"{t:7s} D {D:<12.9g} {str(k):2s} {n:34s} {x:.6g}")
    bad = [("number", bad1), ("law", bad2), ("room", bad4), ("meet", bad6), ("ends", bad5), ("near3", bars3(C)), ("near2", bars2(E2))]
    if todo == "check" and not MUT:
        new = {(t, round(float(D), 9), str(k), n): x for t, D, k, n, x in rows}
        bad.append(("csv", sum(abs(new.get((t, round(D, 9), k, n), 1e9) - x) > 1e-4 * max(1, abs(x)) for t, D, k, n, x in old) + (len(new) != len(old))))
    if todo == "write":
        with open(OUT, "w", newline="") as o:
            out = csv.writer(o, lineterminator="\n")
            out.writerow(("table", "D", "solution", "name", "value"))
            out.writerows((t, f"{D:.12g}", k, n, f"{x:.8g}") for t, D, k, n, x in rows)
    for n, b in bad:
        print("FAIL" if b else "ok  ", n, int(b))
    sys.exit(any(b for _, b in bad))
