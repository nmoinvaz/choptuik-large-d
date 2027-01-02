#!/usr/bin/env python3
"""What one period of a higher solution is made of on the past light cone, and what ends a rest (notes/REST_PARTS.md, #1326).

g = sqrt2 dphi/dln r on the cone, s = sqrt(D - 1), n = D - 2, h half a period, tau = -ln r. The exact reversal obeys dg/dtau = (1 - g^2)(s + g)
(REVERSAL_FORMULA.md), so near a rest 1 - |g| fades at 2(s + 1) after a reversal and grows at 2(s - 1) before the next one.

  python3 solver/newmath/rest_parts.py write                    rest_parts.csv, all tables below
  python3 solver/newmath/rest_parts.py check [--mutate=NAME]    the CSV against a new computation, and the bars below; exit 1 when one is missed

  parts   D 4: time per period with |g| < 0.9, and the exact reversal's. Bar: solutions 2 to 6 within 1 %            --mutate=law   (s from D)
  factor  the growing part's size at the last reversal over that of the next solution, exp(2(s - 1) dh), at every D.
          Bars: 3 to 4 has its largest value between D 4 and 4.5; at D 6 and 7 it climbs toward exp(16 arcoth(s)/(s + 1))   --mutate=rate  (s + 1)
  made    D 4: the growing part made up to tau over its end value, one unit of tau after the light of the center's reversal has
          reached the cone. Bar: within 12 % of 1 in solutions 3 to 6                                                 --mutate=fade  (fading rate 2s)
  wall    the center's distance from the light cone over the edge of the centrifugal wall, m w0 sqrt(F^2 - 1), F its mean rate.
          Bars: above 1 up to D 6, below 1 from D 6.5                                                                 --mutate=mass  (m^2 = 2)
Numpy and scipy, float64."""
import collections
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import make_interp_spline

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(HERE, "rest_parts.csv")
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
S_OF = lambda D: math.sqrt(D if MUT == "law" else D - 1)


def read(name):
    return list(csv.DictReader(open(os.path.join(HERE, name))))


def tails(t, s):
    """1 - g and 1 + g of the exact reversal at the time t, g(0) = 0"""
    fade, grow = 2 * (s + 1), 2 * (s - 1)
    lo, hi = np.full_like(t, -25.0), np.full_like(t, 25.0)
    for _ in range(90):
        u = (lo + hi) / 2
        minus, plus = math.log(2) - np.logaddexp(0, 2 * u), math.log(2) - np.logaddexp(0, -2 * u)
        early = -minus / fade + plus / grow - np.log((s + np.tanh(u)) / s) / (s * s - 1) < t
        lo, hi = np.where(early, u, lo), np.where(early, hi, u)
    return 2 / (1 + np.exp(lo + hi)), 2 / (1 + np.exp(-lo - hi))


def cone():
    """D 4, each solution: h, tau and g over two half periods from an upward zero of g"""
    rows, out = collections.defaultdict(list), {}
    for r in read("cone_waves.csv"):
        if r["D"] == "4":
            rows[int(r["solution"])].append((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])))
    for k, w in rows.items():
        w.sort()
        h = w[0][2]
        x = np.concatenate([[a + i * h for a, _, _ in w] for i in range(4)])
        y = np.concatenate([[(-1) ** i * b for _, b, _ in w] for i in range(4)])
        i = next(i for i in range(len(y) - 1) if y[i] < 0 <= y[i + 1])
        out[k] = h, x[i:] - (x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])), y[i:]
    return out


def parts():
    s, C = S_OF(4), cone()
    g = np.linspace(-0.9, 0.9, 200001)
    f = 1 / ((1 - g * g) * (s + g))
    rows = [(4, 0, "two_exact_reversals", 2 * float(((f[1:] + f[:-1]) / 2 * np.diff(g)).sum()))]
    for k, (h, x, y) in sorted(C.items()):
        t = np.linspace(0, 2 * h, 80001)
        rows += [(4, k, "period", 2 * h), (4, k, "outside_rests", 2 * h * float((np.abs(make_interp_spline(x, y, k=3)(t)) < 0.9).mean()))]
    return rows


def periods():
    P = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["D"] != "inf" and r["grade"] == "solved" and r["best"] == "1":
            P[round(float(r["D"]), 5)][int(r["solution"])] = float(r["Delta"])
    for name, key in (("flow_period.csv", "period"), ("center_size.csv", "Delta"), ("flow_period_walk6.csv", "period")):
        for r in read(name):
            if r["D"] != "inf":
                P[round(float(r["D"]), 5)].setdefault(int(r["solution"]), float(r[key]))
    for r in read("flow_seven.csv"):
        P[round(float(r["D"]), 5)].setdefault(7, float(r["period"]))
    return P


def factor():
    rows = []
    for D, v in sorted(periods().items()):
        if 3 < D <= 10:
            s = S_OF(D)
            rows += [(D, k, "times_smaller_in_next", math.exp((s + (1 if MUT == "rate" else -1)) * (v[k + 1] - v[k]))) for k in range(2, 7) if k in v and k + 1 in v]
            rows += [(D, 0, "times_smaller_limit", math.exp(16 * math.atanh(1 / s) / (s + 1)))] if D in (6, 7) else []
    return rows


def made():
    s, rows = S_OF(4), []
    fade, grow = 2 * (s + (0 if MUT == "fade" else 1)), 2 * (s - 1)
    light = {int(r["solution"]): float(r["delay"]) for r in read("flow_shell_states.csv") if r["D"] == "4"}
    front = math.exp(grow * (math.log(2) / (2 * (s + 1)) + math.log((s - 1) / s) / (s * s - 1)))
    for k, (h, x, y) in sorted(cone().items()):
        if k in light:
            m = (x > 0.01) & (x < h - 0.01)
            u = make_interp_spline(x[m], 1 - y[m] - tails(x[m], s)[0], k=5)
            at = lambda t: float((u(t, 1) + fade * u(t)) * math.exp(-grow * t) / (fade + grow) / (front * math.exp(-grow * h)))
            rows += [(4, k, "light_of_center_arrives", light[k]), (4, k, "made_one_later", at(light[k] + 1))]
            rows += [(4, k, f"made_at_{t:g}", at(t)) for t in (1.0, 1.5, 2.0, 2.75, 4.0)]
    return rows


def wall():
    size = {}
    for r in read("center_size.csv"):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7:
            size[float(r["D"]), int(r["solution"])] = 2 * float(r["A"]) / float(r["h"])
    for r in read("rest_least.csv"):
        size.setdefault((float(r["D"]), int(r["solution"])), float(r["mean_rate"]))
    rows = []
    for (D, k), F in sorted(size.items()):
        m2 = 2.0 if MUT == "mass" else 2 - (D - 2) / 4
        if k >= 2 and D in (3.5, 4, 4.5, 5, 6, 6.5, 7, 8):
            rows.append((D, k, "center_over_wall_edge", math.sqrt(m2) * 2 * math.atanh(1 / S_OF(D)) * math.sqrt(F * F - 1)))
    return rows


def main():
    rows = [(f"{D:g}", str(k), name, f"{v:.6g}") for D, k, name, v in parts() + factor() + made() + wall()]
    if "write" in sys.argv:
        with open(OUT, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([("D", "solution", "name", "value")] + rows)
        print(f"{len(rows)} rows")
        return 0
    val = {r[:3]: float(r[3]) for r in rows}
    stored = {(r["D"], r["solution"], r["name"]): float(r["value"]) for r in read("rest_parts.csv")}
    exact = val["4", "0", "two_exact_reversals"]
    three = {float(D): v for (D, k, name), v in val.items() if k == "3" and name == "times_smaller_in_next"}
    climb = {D: [v for (d, k, name), v in sorted(val.items()) if d == D and name == "times_smaller_in_next"] + [val[D, "0", "times_smaller_limit"]] for D in ("6", "7")}
    ends = {k[1]: v for k, v in val.items() if k[2] == "made_one_later"}
    edge = [(float(k[0]), v) for k, v in val.items() if k[2] == "center_over_wall_edge"]
    tests = [
        ("the CSV is a new computation's", stored.keys() == val.keys() and all(abs(val[k] - v) <= 2e-4 * abs(v) + 1e-9 for k, v in stored.items())),
        ("parts: solutions 2 to 6 outside the rests within 1 % of two exact reversals", all(abs(val["4", str(k), "outside_rests"] / exact - 1) < 0.01 for k in range(2, 7))),
        ("factor: largest from solution 3 to 4 between D 4 and 4.5", 4 <= max(three, key=three.get) <= 4.5),
        ("factor: climbs toward its limit at D 6 and 7", all(a < b for v in climb.values() for a, b in zip(v, v[1:]))),
        ("made: within 12 % one unit after the light", sorted(ends) == list("3456") and all(abs(v - 1) < 0.12 for v in ends.values())),
        ("wall: outside up to D 6, inside from D 6.5", all((v > 1) == (D <= 6) for D, v in edge)),
    ]
    for text, ok in tests:
        print(("PASS " if ok else "FAIL ") + text)
    return 0 if all(ok for _, ok in tests) else 1


if __name__ == "__main__":
    assert MUT in ("", "law", "rate", "fade", "mass"), MUT
    sys.exit(main())
