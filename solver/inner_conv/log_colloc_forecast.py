#!/usr/bin/env python3
"""
What log_colloc.py will need at lower D (#1326).

  log_colloc_forecast.py collect CSV [--add] SOLUTION:MACHINE:FILE.jsonl ...    all solves of the records in one table (hp/data/log_colloc_solves.csv, and log_chain_solves.csv for pieces)
  log_colloc_forecast.py laws [--leave]                                 the three laws and their misses; --leave: each fitted without the lowest two D and tested there
  log_colloc_forecast.py table                                          radial points, harmonics, unknowns, memory and time against D for solutions 3 and 4
  log_colloc_forecast.py memory                                         peak memory at D 7, 6, 5 and 4 for solutions 4 to 7, an estimate
  log_colloc_forecast.py pieces                                         memory and hours with the radius in pieces, for solutions 4 to 6
"""
import csv, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]; DATA = ROOT / "hp/data"; CENTER, UEND = 0.054, 1.3
COLS = "solution D M N uend u0 shape Delta radius tail_N tail_M steps factorings seconds GB machine utc".split()


def collect(out, files, add=False):
    got = list(csv.reader(open(out)))[1:] if add else []
    for f in files:
        k, m, f = f.split(":")
        for r in map(json.loads, open(f)):
            if r["ok"]: got.append([k, r["D"], r["M"], r["N"], r["uend"], r["u0"], r.get("bend", "0"), r["Delta"]] + [f"{r[q]:.4g}" if r.get(q) else "" for q in ("scale", "tail_N", "tail_M")] + [r["steps"], r.get("factorings", ""), r["seconds"], r.get("GB", ""), m, r["utc"]] + [r.get(q, False) for q in ("degrees", "cut", "fine") if "chain" in out])
    got = list({(str(r[0]), str(float(r[1])), str(r[2]), str(r[3]), r[7], r[16]): r for r in got}.values()); got.sort(key=lambda r: (int(r[0]), -float(r[1]), str(r[16]), str(r[7])))
    with open(out, "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([COLS + (["pieces", "cut", "fine"] if "chain" in out else [])] + got)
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


def sizes(k, D, out, t):
    """period, harmonics and points for 1e-6 of solution k (3 to 7) in one piece.  Periods equally spaced from solutions 2 and 3; ln(radius) of 5 to 7 continued
    with 0.9 times the difference of 4 and 3 (measured at D 10 for 5); factor of the points 3.5, 3.8 and 5.3 measured for 3, 4 and 5, 6.5 and 7.7 guessed for 6 and 7"""
    at = lambda q: np.interp(np.log(D - 3), *zip(*sorted((np.log(d - 3), v) for (a, d), v in t.items() if a == q and 3 < d < 20))); L = lambda q: np.polyval(out[q][0], 1 / np.sqrt(D - 3))
    p = at("3") + (k - 3) * (at("3") - at("2")); l = L("3") if k == 3 else L("4") + 0.9 * (k - 4) * (L("4") - L("3")); return p, 8.5 * p, {3: 3.5, 4: 3.8, 5: 5.3, 6: 6.5, 7: 7.7}[k] * p * np.log1p(UEND * np.exp(l))


def quiet():
    sys.stdout, old = open("/dev/null", "w"), sys.stdout; r = laws(); sys.stdout = old; return r


def memory():
    """peak in GB of one dense solve to 1e-6 for solutions 4 to 7: estimates"""
    out, t = quiet(); print("| D | solution 4 | solution 5 | solution 6 | solution 7 |\n|---|---|---|---|---|")
    for D in (10, 7, 6, 5, 4):
        r = [sizes(k, D, out, t) for k in (4, 5, 6, 7)]; print(f"| {D:g} | " + " | ".join(f"{1.4 * 8e-9 * (2 * (M + 1) * (N + 1)) ** 2:.0f} (M {M:.0f}, {N:.0f})" for _, M, N in r) + " |")


def need(D):
    """harmonics a period for 1e-6: 10.5 at D 6 and 5 more for each unit that ln(D - 3) falls, 8.6 at least, from the walk of solution 4 between D 7.5 and 6; below that continued"""
    return max(8.6, 10.5 + 5 * (np.log(3) - np.log(D - 3)))


def chain(k, D, out, t, M=None):
    """solution k by log_chain.py walk: period, M = `need` periods and 8 for the step, points inside and at the cone by its rule (cut 0.7, uend 1.2, pieces of 28, times the ratio of the one-piece
    factors for other solutions), columns with one shift of 8 for every four pieces; then GB of the factors, of the columns in double-double and of the largest block"""
    P, _, N = sizes(k, D, out, t); dens = {3: 3.5, 4: 3.8, 5: 5.3, 6: 6.5, 7: 7.7}[k]; M = M or need(D) * P + 8; far = np.expm1(N / dens / P) / UEND; f = max(dens / 3.8, 1); c = 17 + 4.8 * f * P * np.log(1.2 / 0.7); a = 3.65 * f * P * np.log1p(0.7 * far)
    n = 32e-9 * (M + 1) ** 2; cols = 2 * M + 35 + 2 * a / 28; return P, M, a, c, cols, n * (a * 29.5 + c * (c + 1)), 32e-9 * (M + 1) * (a + c) * cols, n * c * c


def pieces():
    """all in memory: factors, 3 arrays of columns and 3 of the largest block; on disk: factors and 2 arrays of columns, with 3 of the largest block in memory.  Hours: the
    refinement, M^2 N times the columns, from 22.2 s at D 7, M 73, 162 points, 188 columns, 6 threads of macmini-m5-pro, 1.2 times that with the LU; a point takes about 8"""
    out, t = quiet(); print("| solution | D | period | M | points inside + at the cone | one piece, GB | factors, GB | all in memory, GB | on disk, GB | then in memory, GB | hours a point |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for k, Ds in (4, (7, 6, 5.5, 5, 4.5, 4, 3.55, 3.1)), (5, (7, 6, 5, 4, 3.55, 3.1)), (6, (7, 5, 3.55, 3.1)):
        for D in Ds: P, M, a, c, cols, fac, X, top = chain(k, D, out, t); _, m, N = sizes(k, D, out, t); h = 8 * 1.2 * 22.2 / 3600 * (M / 73) ** 2 * (a + c) / 162 * cols / 188; print(f"| {k} | {D:g} | {P:.2f} | {M:.0f} | {a:.0f} + {c:.0f} | {1.4 * 32e-9 * (m * N) ** 2:.0f} | {fac:.2g} | {fac + 3 * X + 3 * top:.2g} | {fac + 2 * X:.2g} | {3 * top:.2g} | {h:.2g} |")
    for D, M, got in (7, 73, "162, 0.83 and 2.19"), (6, 109, "237, 2.65 and 4.71"): _, _, a, c, _, fac, X, top = chain(4, D, out, t, M); print(f"check at D {D}, M {M}: points {a + c:.0f}, factors {fac:.2f} GB, all {fac + 3 * X + 3 * top:.2f} GB; measured {got}")


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if v != "--add"]
    if a[:1] == ["collect"]: collect(a[1], a[2:], "--add" in sys.argv)
    elif a[:1] == ["laws"]: laws("--leave" in a)
    elif a[:1] == ["table"]: table()
    elif a[:1] == ["memory"]: memory()
    elif a[:1] == ["pieces"]: pieces()
    else: sys.exit(__doc__)
