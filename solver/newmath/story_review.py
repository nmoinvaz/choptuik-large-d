#!/usr/bin/env python3
"""One number or more of each computed claim of notes/STORY.md, calculated again from the stored tables (notes/STORY_REVIEW.md, #1326).

  python3 solver/newmath/story_review.py write                 story_review.csv: claim, what, told, calculated, bar, verdict
  python3 solver/newmath/story_review.py check [--mutate=s]    the same held against the CSV; exit 1 when a verdict or a number differs. s: sqrt(D) for sqrt(D - 1)

The claims have the numbers of the note. It imports no script of the repository. Verdicts: holds (told number met within the bar), fails (not met), and for
rows without a told number the calculated one alone. Numpy and scipy, float64, 20 s."""
import csv
import math
import os
import sys

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, least_squares
from scipy.special import hankel1

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "story_review.csv")
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
ROWS, NODES = [], {}


def read(name):
    return list(csv.DictReader(open(os.path.join(ROOT, name) if "/" in name else os.path.join(HERE, name), newline="")))


def put(claim, what, got, told=None, bar=None):
    ROWS.append((claim, what, "" if told is None else f"{told:g}", f"{got:.6g}", "" if bar is None else f"{bar:g}", "" if told is None else "holds" if abs(got - told) <= bar else "fails"))


def root(D):
    return math.sqrt(D if MUT == "s" else D - 1)


def area(D):
    return math.log((root(D) + 1) / (root(D) - 1))


def clock(x, D):
    """time at which the exact reversal has the rate x, counted from rate 0"""
    s = root(D)
    return -math.log(1 - x) / (2 * (s + 1)) + math.log(1 + x) / (2 * (s - 1)) - math.log((s + x) / s) / (s * s - 1)


def two(D, bound=0.9):
    return 2 * (clock(bound, D) - clock(-bound, D))


def periods():
    P = {}
    for name, key in (("hp/data/solutions_all_D.csv", "Delta"), ("flow_period_walk6.csv", "period"), ("flow_period.csv", "period"), ("flow_seven.csv", "period")):
        for r in read(name):
            if r["D"] != "inf" and r.get("grade", "solved") == "solved" and r.get("best", "1") == "1":
                P.setdefault((round(float(r["D"]), 6), int(r.get("solution", 7))), float(r[key]))
    return P


def cone_rates():
    """D 4: half period and a spline of the rate g on the light cone, its upward zero at 0"""
    got = {}
    for r in read("cone_waves.csv"):
        if r["D"] == "4":
            got.setdefault(int(r["solution"]), []).append((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])))
    out = {}
    for k, v in got.items():
        t, y, h = (np.array(x) for x in zip(*sorted(v)))
        f = CubicSpline(np.concatenate([t + i * h[0] for i in range(-2, 4)]), np.concatenate([(-1) ** i * y for i in range(-2, 4)]))
        q = np.linspace(0, 2 * h[0], 4001)
        i = np.where((f(q)[:-1] < 0) & (f(q)[1:] >= 0))[0][0]
        zero = brentq(f, q[i], q[i + 1])
        out[k] = h[0], lambda x, f=f, zero=zero: f(x + zero)
        NODES[k] = np.concatenate([t + i * h[0] for i in range(3)]) - zero
    return out


def turns(h, A, D):
    """(arg H1_mu(m b) + pi mu)/2 pi, b from the size A at the center (notes/PERIOD_CLOSURE.md section 1)"""
    n, s, d = D - 2, root(D), (D - 2) * h / 2

    def size(b):
        v = d / math.hypot(b, d)
        return math.hypot(b, d) - s * math.log(2) + v * math.atanh(v / s) + s / 2 * math.log(1 - (v / s) ** 2)
    x, mu = math.sqrt(2 - n / 4) * brentq(lambda b: size(b) - n * A, 1e-6, 200), d / area(D)
    X = np.linspace(x, x + 400, 40001)
    a = np.unwrap(np.angle(hankel1(mu, X)))
    far = X[-1] - mu * math.pi / 2 - math.pi / 4 + (4 * mu * mu - 1) / 8 / X[-1]
    return (a[0] - 2 * math.pi * round((a[-1] - far) / 2 / math.pi) + math.pi * mu) / 2 / math.pi


def ladder(P):
    p = {k: P[4.0, k] / 2 / area(4) for k in range(1, 7)}
    for k, told in zip(p, (1.31, 2.92, 4.30, 5.70, 7.10, 8.50)):
        put(9, f"p of solution {k} at D 4", p[k], told, 0.006)
    for k in (3, 4, 5):
        put(9, f"step of p from {k} to {k + 1} at D 4", p[k + 1] - p[k], 1.40, 0.01)
    put(9, "largest miss of p = 1.40 k + 0.10, solutions 3 to 6, percent", max(abs(100 * (1.4 * k + 0.1) / p[k] - 100) for k in range(3, 7)), 0.1, 0.05)
    for k in (3, 4, 5, 6):
        put(9, f"p - sqrt(2) k of solution {k} at D 4", p[k] - math.sqrt(2) * k)
    for D in (6.0, 7.0):
        for k in range(1, 7):
            put(9, f"step of p from {k} to {k + 1} at D {D:g}", (D - 2) * (P[D, k + 1] - P[D, k]) / 4 / area(D), 1.99, 0.005)
    put(5, "growth per period of solution 1 at D 4", math.exp(P[4.0, 1] * float(next(r["rate"] for r in read("growth_flow.csv") if r["state"] == "s1_4"))), 1e4, 100)
    put(1, "times smaller after a period, solution 1 at D 4", math.exp(P[4.0, 1]), 31, 0.5)
    for k, told in ((3, 3.067),):
        put(21, f"D of the largest period of solution {k}", max((v, D) for (D, i), v in P.items() if i == k)[1], told, 0.002)
    for D in (3.2, 3.1, 3.05, 3.01, 3.0017):
        put(21, f"two rests of solution 3 at D {D:g}, period less two exact reversals", P[D, 3] - two(D))


def modes():
    for k in range(1, 7):
        names = [r["state"] for r in read("growth_flow.csv") if r["solution"] == str(k) and r["D"] == "4"]
        a = area(4) / (periods()[4.0, k] / 2)
        real = [float(r["rate"]) for r in read("growth_flow.csv") if r["state"] == names[-1] and float(r["rate"]) > 1e-6 and abs(float(r["phase"])) < 1e-6]
        put(4, f"real growing modes of solution {k} at D 4 above the rate of the cone", sum(v > 1.3 * a for v in real), 2 * k - 1, 0)


def cone(P, G):
    for k, bar in ((2, 0.01), (3, 0.01), (4, 3e-4), (5, 1e-4), (6, 1e-5)):
        h, f = G[k]
        t = np.linspace(0, h, 100001)[:-1]
        put(6, f"area of a reversal over the exact one, solution {k} at D 4", h * np.mean(1 - f(t) ** 2) / area(4), 1, bar)
    for k in G:
        h, f = G[k]
        t = np.linspace(0, 2 * h, 200001)[:-1]
        put(7, f"time with |g| below 0.9 per period, solution {k} at D 4", 2 * h * np.mean(np.abs(f(t)) < 0.9), *((3.948, 0.04) if k > 1 else ()))
    put(8, "largest rate of solution 1 at D 4", np.abs(G[1][1](np.linspace(0, G[1][0], 20001))).max(), 0.82, 0.005)
    put(8, "period of solution 1 less two exact reversals at D 4, bound 0.9", P[4.0, 1] - two(4), -0.50, 0.01)
    for b in (0.8, 0.85, 0.95):
        put(8, f"the same, bound {b:g}", P[4.0, 1] - two(4, b))
    line = sorted(D for D, k in P if k == 1 and 3.5 <= D < 40)
    for b in (0.85, 0.9, 0.95):
        room = [(D, P[D, 1] - two(D, b)) for D in line]
        put(8, f"D above which solution 1 has room, bound {b:g}", next((D + x * (E - D) / (x - y) for (D, x), (E, y) in zip(room, room[1:]) if x < 0 <= y), math.nan), *((5.3, 0.1) if b == 0.9 else ()))
    swing = sorted((float(r["D"]), float(r["share_at_rest"]), 2 * float(r["half_period"])) for r in read("reversal_switch_swing.csv") if r["solution"] == "1")
    put(8, "share of the period with |g| above 0.9, solution 1 at D 3.0000057", swing[0][1], 0, 0.001)
    put(8, "room there", swing[0][2] - two(swing[0][0]))
    put(8, "largest D near 3 where solution 1 passes 0.9", max(D for D, x, _ in swing if x > 0 and D < 3.5))
    s = root(4)
    for r in (("flip_shell.csv"),):
        for k in range(2, 7):
            miss = []
            for q in read(r):
                if q["solution"] == str(k) and q["D"] == "4":
                    a, x = float(q["clock"]), math.log(float(q["X"]))
                    miss.append(abs(a + x + math.log(math.cosh((a - x) / s))))
            put(6, f"path inward against the exact one, solution {k} at D 4, median of ln", float(np.median(miss)), 0, 0.03)
    rest = [(float(r["D"]), float(r["at_rest"]) * (float(r["D"]) - 2)) for r in read("reversal_switch_rest.csv")]
    put(2, "states up to D 6 with 2m/r^(D-3) within 2 % of 1/(D-2)", sum(abs(c - 1) < 0.02 for D, c in rest if D <= 6), 80, 0)
    size = {}
    K = math.exp(2 * (s - 1) * (math.log(2) / 2 / (s + 1) + math.log((s - 1) / s) / (s * s - 1)))
    put(10, "factor in front of the growing part, by hand", K, 0.641, 0.001)
    for k in (3, 4, 5, 6):
        h, f = G[k]
        t = np.linspace(-h / 2, 0, 20001)
        e = 1 + f(t)
        m = (e < 0.02) & (e > 0.005)
        size[k] = math.exp(np.mean(np.log(e[m]) - 2 * (s - 1) * t[m]) - 2 * (s - 1) * h)
    for k in (3, 4, 5):
        put(10, f"growing part of solution {k} over that of {k + 1} at D 4, read on the cone", size[k] / size[k + 1])
        put(10, "the same from the two periods alone", math.exp((s - 1) * (P[4.0, k + 1] - P[4.0, k])), 15, 0.3)
    for k in (3, 4, 5, 6):
        h, f = G[k]
        t = NODES[k][(NODES[k] > 0.2) & (NODES[k] < 2.5)]
        left = CubicSpline(t, [1 - f(x) - math.exp(brentq(lambda u: clock(1 - math.exp(u), 4) - x, -30, -1e-9)) for x in t])
        made = left(1, 1) + 2 * (s + 1) * left(1)
        put(11, f"growing part made up to one unit of time over its final size, solution {k} at D 4", made * math.exp(-2 * (s - 1)) / 4 / s / (K * math.exp(-2 * (s - 1) * h)))
    for k, told in zip(G, (1.63, 2.95, 4.30, 5.70, 7.10, 8.50)):
        h, f = G[k]
        t = np.linspace(0, h, 100001)[:-1]
        put(12, f"power on the cone of solution {k} at D 4, from its own area", h / (h * np.mean(1 - f(t) ** 2)), told, 0.006)
    put(6, "distance of the singular point of the exact reversal from real time, D 4 (told as pi/(4s))", quad(lambda u: s / (1 + u * u) / (s * s + u * u), 0, math.inf)[0], 0.453, 0.001)
    put(6, "the same by hand, pi/(2(s + 1))", math.pi / 2 / (s + 1))


def core(P):
    half, step, theta = area(4) / 2, math.sqrt(2) / 4, 1.0
    for m in range(1, 9):
        x = (math.exp(-half) - step) * math.exp(-(2 * m - 1) * half) + (math.exp(half) + step) * math.exp((2 * m - 1) * half)
        theta /= math.exp(math.lgamma(1 + x) + math.lgamma(x) - 2 * math.lgamma(0.5 + x)) * (x - 1.5) / (x + 1.5)
    put(16, "factor of the later reversals in the tails' part at D 4", theta, 2.377, 0.001)
    A = {}
    for r in read("center_size.csv"):
        if r["D"] != "inf":
            A.setdefault((round(float(r["D"]), 6), int(r["solution"])), float(r["A"]))
    for r in read("rest_least.csv"):
        A.setdefault((round(float(r["D"]), 6), int(r["solution"])), float(r["mean_rate"]) * float(r["half_period"]) / 2)
    for D, k, told in ((4.0, 2, 3.04), (4.0, 6, 2.81), (6.0, 7, 1.08), (7.0, 5, 0.79)):
        put(13, f"center over the wall's edge, solution {k} at D {D:g}", math.sqrt(2 - (D - 2) / 4) * area(D) * math.sqrt((4 * A[D, k] / P[D, k]) ** 2 - 1), told, 0.01)
    T = {(D, k): turns(P[D, k] / 2, A[D, k], D) for D, top in ((4.0, 6), (5.0, 7), (6.0, 7)) for k in range(2, top + 1)}
    for (D, k), v in T.items():
        if (D, k + 1) in T:
            put(15, f"turns from solution {k} to {k + 1} at D {D:g}", T[D, k + 1] - v, 1, 0.022 if D < 5.5 else 0.044)
    put(15, "turns from solution 2 to 6 at D 4, less 4", T[4.0, 6] - T[4.0, 2] - 4)
    held = {(int(r["at"]), int(r["solution"])): float(r["value"]) for r in read("rest_length.csv") if r["table"] == "periods"}
    for a in (3, 4):
        F = 4 * A[4.0, a] / P[4.0, a]
        for k in range(a + 1, 7):
            h = brentq(lambda h: turns(h, F * h / 2, 4.0) - T[4.0, a] - (k - a), 2, 16)
            put(18, f"half period of {k} from {a}, percent off: mean rate of {a} kept", 100 * (2 * h / P[4.0, k] - 1))
            put(18, f"half period of {k} from {a}, percent off: constant C and shape of {a} (stored)", held[a, k])
    for r in read("rest_wave.csv"):
        if r["table"] == "carry" and r["D"] in ("4", "5") and r["name"] == "core_size":
            put(14, f"wave on the cone from the center's rate over the solved one, solution {r['solution']} at D {r['D']}", float(r["value"]))


def fields():
    R = [r for r in read("rest_held.csv") if float(r["step"]) < 1e-5]
    h, A, c = np.array([(float(r["h"]), float(r["A"]), complex(float(r["c_re"]), float(r["c_im"]))) for r in R]).T
    h, A = h.real, A.real
    scale = np.abs(c) + 0.05 * np.median(np.abs(c))

    def powers(h, A, top):
        return np.stack([(h - 4.7) ** i * (A - 5) ** (j - i) for j in range(top + 1) for i in range(j + 1)], -1)
    B, C = powers(h, A, 1), powers(h, A, 2)

    def parts(x):
        return x[:3] + 1j * x[3:6], x[6:12] + 1j * x[12:]

    def miss(x):
        a, b = parts(x)
        cut = lambda v: np.exp(np.clip(v.real, -30, 30) + 1j * v.imag)  # noqa: E731
        v = (cut(B @ a) - cut(C @ b) - c) / scale
        return np.concatenate([v.real, v.imag])
    rng = np.random.default_rng(1)
    best = min((least_squares(miss, rng.normal(0, 1, 18), max_nfev=300) for _ in range(25)), key=lambda o: o.cost)
    a, b = parts(best.x)
    put(17, "two exponentials, 18 numbers, rms percent", 100 * math.sqrt(2 * best.cost / len(c)), 0.6, 0.05)
    for top in (2, 3, 4, 5):
        M = powers(h, A, top) / scale[:, None]
        put(17, f"one polynomial, {2 * M.shape[1]} numbers, rms percent", 100 * math.sqrt(np.mean(np.abs(M @ np.linalg.lstsq(M, c / scale, rcond=None)[0] - c / scale) ** 2)))
    i, j = np.argmin(h), np.argmax(h)
    ln = C @ b - B @ a
    put(17, "turns of the second part over the first between solutions 2 and 3 (forced, both are zeros of the sum)", abs(ln[j] - ln[i]) / 2 / math.pi, 1, 1e-3)


def rest_of_it():
    off = [abs(float(r["strength"]) - 1) for r in read("center_pole.csv") if float(r["strength_error"]) < 0.003]
    put(20, f"strength of the pole times sqrt(D - 1), median miss of {len(off)} states", float(np.median(off)), 5e-5, 1e-5)
    v = {(r["table"], float(r["D"]), r["name"]): float(r["value"]) for r in read("cone_number.csv") if r["table"] in ("near2", "near3")}
    for t, D, told in (("near3", 3.01, 0.016), ("near3", 3.004, 0.006), ("near3", 3.0017, 0.002), ("near2", 3.002, 0.006), ("near2", 3.0000889249, 0.002)):
        put(22, f"spike after the light of the second burst, solution {t[-1]} at D {D:.8g}", v[t, D, "spike_at"] - v[t, D, "burst_arrives"], told, 6e-4)
    near = [float(r["miss_in_steps"]) for r in read("solver/inner_conv/data/near_part_balance.csv") if 6 <= int(r["number"]) <= 33]
    put(23, f"largest miss of {len(near)} solutions from 6 to 33, in steps", max(map(abs, near)), 0.01, 2e-4)
    w, P = {}, periods()
    for r in read("solver/inner_conv/data/large_d_series.csv"):
        w.setdefault(int(r["solution"]), []).append(float(r["w"]))
    for k in (1, 3):
        D = min((d for d, i in P if i == k), key=lambda d: abs(d - 80))
        put(24, f"series in 1/(D - 2) at D {D:g} over the solved period, solution {k}, less 1", 2 * math.pi / sum(v / (D - 2) ** j for j, v in enumerate(w[k])) / P[D, k] - 1, 0, 1e-9)
    q = [(float(r["clock"]), float(r["mode1"])) for r in read("data/tune_three_leave.csv") if r["case"] == "m1t" and 2 <= int(r["stage"]) <= 9]
    put(5, "rate at which a collapse with one tuned number leaves solution 2", math.log(q[-1][1] / q[0][1]) / (q[-1][0] - q[0][0]), 1.761, 0.01)
    wait = {}
    for r in read("reversal.csv"):
        if r["kind"] == "polar" and r["wait"] and float(r["D"]) > 6:
            wait.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r["wait"])
    for k, lo, hi in ((3, 13.8282, 16), (10, 38, 47)):
        put(25, f"last D with a rest, solution {k}", max(D for D, x in wait[k].items() if x > 0), lo, 1e-3)
        put(25, f"next D without, solution {k}", min(D for D, x in wait[k].items() if x == 0 and D > lo), hi, 1e-3)


def main():
    P = periods()
    ladder(P)
    modes()
    cone(P, cone_rates())
    core(P)
    fields()
    rest_of_it()
    ROWS.sort(key=lambda r: r[0])
    for r in ROWS:
        print(f"{r[0]:3d}  {r[1]:112s} told {r[2]:8s} calculated {r[3]:12s} {r[5]}")
    new = [("claim", "what", "told", "calculated", "bar", "verdict")] + [tuple(map(str, r)) for r in ROWS]
    if "write" in sys.argv:
        csv.writer(open(OUT, "w", newline=""), lineterminator="\n").writerows(new)
        return 0
    old = [tuple(r) for r in csv.reader(open(OUT, newline=""))]
    num = lambda x: float(x) if x else 0.0  # noqa: E731
    same = [o[:3] == n[:3] and o[4:] == n[4:] and (o == n or abs(num(o[3]) - num(n[3])) <= 1e-3 * abs(num(o[3])) + 1e-6) for o, n in zip(old, new)]
    print(f"{len(ROWS)} rows, {sum(r[5] == 'holds' for r in ROWS)} hold, {sum(r[5] == 'fails' for r in ROWS)} fail; {len(new) - sum(same)} differ from the CSV")
    return 0 if all(same) and len(old) == len(new) else 1


if __name__ == "__main__":
    if MUT not in ("", "s") or not {"write", "check"} & set(sys.argv[1:]) or (MUT and "write" in sys.argv):
        sys.exit(__doc__)
    sys.exit(main())
