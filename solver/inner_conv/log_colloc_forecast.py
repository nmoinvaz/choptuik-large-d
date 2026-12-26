#!/usr/bin/env python3
"""
What log_colloc.py will need at lower D (#1326).

  log_colloc_forecast.py collect CSV SOLUTION:MACHINE:FILE.jsonl ...    all solves of the records in one table
  log_colloc_forecast.py laws [--leave]                                 the three laws and their misses; --leave: each fitted without the lowest two D and tested there
  log_colloc_forecast.py table                                          radial points, harmonics, unknowns, memory and time against D for solutions 3 and 4
  log_colloc_forecast.py memory                                         peak memory at D 7, 6, 5 and 4 for solutions 4 to 7, an estimate
"""
import csv, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]; DATA = ROOT / "hp/data"; CENTER, UEND = 0.054, 1.3
COLS = "solution D M N uend u0 shape Delta radius tail_N tail_M steps factorings seconds GB machine utc".split()


def collect(out, files):
    got = []
    for f in files:
        k, m, f = f.split(":")
        for r in map(json.loads, open(f)):
            if r["ok"]: got.append([k, r["D"], r["M"], r["N"], r["uend"], r["u0"], r.get("bend", "0"), r["Delta"]] + [f"{r[q]:.4g}" if r.get(q) else "" for q in ("scale", "tail_N", "tail_M")] + [r["steps"], r.get("factorings", ""), r["seconds"], r.get("GB", ""), m, r["utc"]])
    got.sort(key=lambda r: (int(r[0]), -float(r[1]), r[-1]))
    with open(out, "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([COLS] + got)
    print(len(got), "solves")


def data():
    s = [r for r in csv.DictReader(open(DATA / "log_colloc_solves.csv"))]; t = {(r["solution"], float(r["D"])): float(r["Delta"]) for r in csv.DictReader(open(DATA / "solutions_all_D.csv")) if r["best"] == "1" and r["solution"] in "234" and r["D"][0].isdigit()}
    for r in csv.DictReader(open(DATA / "points_log_s4.csv")): t[r["solution"], float(r["D"])] = float(r["Delta"])
    return s, t


def laws(leave=False):
    """L = ln(radius / 0.054) of the light cone against 1/sqrt(D - 3); fall of the last harmonics times the period; radial points for 1e-6 over period times ln(1 + uend/u0)"""
    s, t = data(); out = {}
    for k in "34":
        p = {float(r["D"]): float(r["radius"]) for r in s if r["solution"] == k and r["radius"]}; D = np.array(sorted(p, reverse=True)); L = np.log([p[d] / CENTER for d in D]); x = 1 / np.sqrt(D - 3); u = slice(None, -2 if leave else None)
        c = np.polyfit(x[u], L[u], 1); miss = L - np.polyval(c, x); print(f"solution {k}: L = {c[0]:.2f}/sqrt(D-3) {c[1]:+.2f} from D {D[u][0]:g} to {D[u][-1]:g}, largest miss {np.abs(miss[u]).max():.2f}" + (f", at the D left out {D[-2]:g}, {D[-1]:g}: {miss[-2]:+.2f}, {miss[-1]:+.2f}" if leave else ""))
        q = {}
        for r in s:
            if r["solution"] == k and r["tail_M"]: q.setdefault(float(r["D"]), {})[int(r["M"])] = float(r["tail_M"])
        f = [(d, np.log(v[min(v)] / v[max(v)]) / (max(v) - min(v)) * t[k, d]) for d, v in sorted(q.items(), reverse=True) if len(v) > 1 and (k, d) in t]; print("  fall per harmonic times the period:", ", ".join(f"{d:g}: {v:.2f}" for d, v in f))
        n = {}
        for r in s:
            d = float(r["D"])
            if r["solution"] == k and (k, d) in t and int(r["M"]) >= 57 and d <= 8 and r["shape"] == "n1" and float(r["uend"]) <= 1.3: n.setdefault((d, int(r["M"])), []).append((int(r["N"]), abs(float(r["Delta"]) - t[k, d]), np.log1p(float(r["uend"]) / float(r["u0"]))))
        g = []
        for (d, M), v in sorted(n.items(), reverse=True):
            v = sorted({a[0]: a for a in v}.values()); e = np.log([a[1] for a in v])
            if len(v) > 1 and e[0] > np.log(1e-6): i = next((i for i in range(1, len(v)) if e[i] < np.log(1e-6)), len(v) - 1); N = v[i - 1][0] + (e[i - 1] - np.log(1e-6)) / (e[i - 1] - e[i]) * (v[i][0] - v[i - 1][0]); g.append(N / t[k, d] / v[0][2]); print(f"  D {d:g} M {M}: 1e-6 at {N:.0f} points, {g[-1]:.2f} times period times ln(1 + uend/u0)")
        out[k] = c, max(g) if g else None
    return out, t


def guess(t, D):
    """solution 4's period where it is not solved: the periods of solutions 2, 3 and 4 are nearly equally spaced"""
    at = lambda k: np.interp(np.log(D - 3), *zip(*sorted((np.log(d - 3), v) for (q, d), v in t.items() if q == k and 3 < d < 20))); return 2 * at("3") - at("2")


def table():
    out, t = laws(); print("solution 4's period from 2 and 3, relative miss where it is known:", ", ".join(f"D {d:g}: {guess(t, d) / v - 1:+.1e}" for (q, d), v in sorted(t.items(), reverse=True) if q == "4" and d <= 12 and d in (12, 10, 9, 8, 7.5, 7)))
    print("| solution | D | period | L | points | harmonics | unknowns | matrix, GB | peak, GB | hours per solve, 6 threads |\n|---|---|---|---|---|---|---|---|---|---|")
    for k, Ds in ("3", (6, 5.4, 4.85, 4.5, 4.16, 3.85, 3.55, 3.3, 3.12, 3.037)), ("4", (7, 6.5, 6, 5.5, 5, 4.5, 4, 3.5, 3.1, 3.04)):
        c, g = out[k]; d = np.array(sorted(a for q, a in t if q == k)); low = d[:6]
        for D in Ds:
            P = t.get((k, D)); mark = ""
            if P is None: P = guess(t, D); mark = " (e)"
            L = np.polyval(c, 1 / np.sqrt(D - 3)); N = g * P * np.log1p(UEND * np.exp(L)); M = 8.5 * P; n = 2 * (M + 1) * (N + 1); print(f"| {k} | {D:g} | {P:.2f}{mark} | {L:.1f} | {N:.0f} | {M:.0f} | {n:.0f} | {8e-9 * n * n:.0f} | {1.4 * 8e-9 * n * n:.0f} | {(0.185e-6 * n * n + 4e-13 * n ** 3) / 3600:.2f} |")


def memory():
    """peak in GB of one dense solve to 1e-6 for solutions 4 to 7: estimates.  Periods equally spaced from solutions 2 and 3; ln(radius) of 5 to 7 continued with
    0.9 times the difference of 4 and 3 (measured at D 10 for 5); factor of the points 3.8 and 5.3 measured for 4 and 5, 6.5 and 7.7 guessed for 6 and 7"""
    sys.stdout, old = open("/dev/null", "w"), sys.stdout; out, t = laws(); sys.stdout = old; L = lambda k, D: np.polyval(out[k][0], 1 / np.sqrt(D - 3))
    print("| D | solution 4 | solution 5 | solution 6 | solution 7 |\n|---|---|---|---|---|")
    for D in (10, 7, 6, 5, 4):
        q = lambda k: np.interp(np.log(D - 3), *zip(*sorted((np.log(d - 3), v) for (a, d), v in t.items() if a == k and 3 < d < 20))); p3, dp = q("3"), q("3") - q("2"); r = []
        for k, g in zip((4, 5, 6, 7), (3.8, 5.3, 6.5, 7.7)):
            p = p3 + (k - 3) * dp; l = L("4", D) + 0.9 * (k - 4) * (L("4", D) - L("3", D)); N = g * p * np.log1p(UEND * np.exp(l)); M = 8.5 * p; r.append(f"{1.4 * 8e-9 * (2 * (M + 1) * (N + 1)) ** 2:.0f} (M {M:.0f}, {N:.0f})")
        print(f"| {D:g} | " + " | ".join(r) + " |")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["collect"]: collect(a[1], a[2:])
    elif a[:1] == ["laws"]: laws("--leave" in a)
    elif a[:1] == ["table"]: table()
    elif a[:1] == ["memory"]: memory()
    else: sys.exit(__doc__)
