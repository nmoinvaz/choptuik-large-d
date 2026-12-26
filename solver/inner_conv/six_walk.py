#!/usr/bin/env python3
"""six_walk.py: solution 6 followed down in D from the states of infinity to D 82, at M 17, with a cubic guess in x = 1/(D - 2) (#1326).

    six_walk.py walk OUT D... --seeds=DIR --main=CSV [--a=0.03] [--J=130] [--dx=0.001]    solve down to each D, steps in x of at most --dx
    six_walk.py check OUT --main=CSV [--mutate=five]                                      the identification of OUT/walk.csv again
--seeds holds the states s6_D<D>_M17_J130.txt made before (any a; re-expanded to --a).  --main is hp/data/solutions_all_D.csv: at each point every
solution of that table is interpolated in x (points graded "not resolved" and not best left out, at most 5e-4 beyond its range) and the nearest is
printed.  A walk or check exits 1 when the nearest is not solution 6.  --mutate=five gives one point solution 5's value of the table and must
exit 1.  A point is not taken when it fails or misses the cubic by more than 0.4% in omega or the first coefficient; the step in x is then halved."""
import csv
import glob
import math
import os
import re
import sys

import numpy as np

import ladder_n as L
import six_solve as S
from conv_v import revar

HEAD = ["D", "Delta", "nearest", "distance", "second", "second_distance", "A", "miss", "M", "J", "a", "steps", "seconds"]


def table(path):
    """{solution: (x, Delta) sorted in x, without near-coincident points}"""
    pts = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            if r["D"] == "inf" or r["grade"] == "not resolved" or r["best"] != "1": continue
            pts.setdefault(int(r["solution"]), []).append((S.x_of(r["D"]), float(r["Delta"])))
    for s, p in pts.items():
        keep = []
        for x, v in sorted(p):
            if not keep or x - keep[-1][0] > 2e-4: keep.append((x, v))
        pts[s] = keep
    return pts


def at(p, x):
    """the cubic through the four points of p nearest to x (fewer if p is short); None more than 5e-4 outside p"""
    if x < p[0][0] - 5e-4 or x > p[-1][0] + 5e-4: return None
    near = sorted(p, key=lambda k: abs(k[0] - x))[:4]
    return sum(v * np.prod([(x - b) / (u - b) for b, _ in near if b != u]) for u, v in near)


def identify(tab, D, Delta):
    """[(distance, solution)] of the table's solutions at D, nearest first"""
    x = S.x_of(D)
    d = [(abs(Delta - v), s) for s, v in ((s, at(p, x)) for s, p in tab.items() if len(p) > 1) if v is not None]
    return sorted(d)


def line(tab, D, Delta):
    d = identify(tab, D, Delta)
    if not d: return "no solution of the table at this D", None
    second = f", then {d[1][1]} at {d[1][0]:.1e}" if len(d) > 1 else ""
    return f"nearest {d[0][1]} at {d[0][0]:.1e}{second}", d


def check(out, main, mutate):
    tab = table(main)
    with open(f"{out}/walk.csv") as f: rows = list(csv.DictReader(f))
    if mutate == "five":
        r = next(r for r in rows if at(tab[5], S.x_of(r["D"])) is not None and at(tab[6], S.x_of(r["D"])) is not None
                 and abs(at(tab[5], S.x_of(r["D"])) - at(tab[6], S.x_of(r["D"]))) > 3e-3)
        r["Delta"] = repr(float(at(tab[5], S.x_of(r["D"]))))
        print(f"mutated: D {r['D']} given solution 5's value {r['Delta']}")
    bad = 0
    for r in rows:
        text, d = line(tab, r["D"], float(r["Delta"]))
        if d is None or d[0][1] != 6: bad += 1
        print(f"D {r['D']}: Delta {float(r['Delta']):.9f}  {text}{'' if d and d[0][1] == 6 else '  FAILS'}")
    print(f"{len(rows)} points, {bad} not solution 6")
    return bad


def D_of(x):
    return f"{2 + 1 / x:.6g}"


def guess(known, x, M, J, a):
    """the polynomial through the four states of known [(x, path)] nearest to x"""
    near = sorted(known, key=lambda k: abs(k[0] - x))[:4]
    X = [k[0] for k in near]
    states = [S.load(p, M, J, a) for _, p in near]
    c = [np.prod([(x - X[j]) / (X[i] - X[j]) for j in range(len(X)) if j != i]) for i in range(len(X))]
    return tuple(sum(ci * s[n] for ci, s in zip(c, states)) for n in range(3))


def walk(out, Ds, seeds, main, a, J, dx, M=17):
    tab = table(main)
    known = []
    for p in glob.glob(f"{seeds}/s6_D*_M{M}_J*.txt"):
        known.append((S.x_of(re.search(r"_D([0-9.]+|inf)_M", p)[1]), p))
    rows = []
    if os.path.exists(f"{out}/walk.csv"):
        with open(f"{out}/walk.csv") as f: rows = list(csv.DictReader(f))
        for r in rows: known.append((S.x_of(r["D"]), f"{out}/states/s6_D{r['D']}_M{M}_J{J}_a{a:.6g}.txt"))
    bad = 0
    for target in Ds:
        xt = S.x_of(target)
        start = max(k[0] for k in known if k[0] <= xt + 1e-12)
        if abs(start - xt) < 1e-12: continue
        x0 = max(k[0] for k in known if k[0] < xt)
        step = dx
        while x0 < xt - 1e-12:
            x = xt if x0 + 1.3 * step >= xt else x0 + step
            D = target if x == xt else D_of(x)
            g = guess(known, x, M, J, a)
            rec = S.solve(out, D, M, J, a, g)
            miss = None
            if rec["path"]:
                miss = float(max(abs(rec["omega"] - g[0]) / rec["omega"], abs(rec["A"] - abs(g[1][0, 0])) / rec["A"]))
            if miss is None or miss > 0.004:
                why = f"no solve, exit {rec['exit']}" if miss is None else f"{miss:.1e} from the prediction"
                print(f"D {D}: not taken, {why}", flush=True)
                if rec["path"]: os.replace(rec["path"], rec["path"] + ".rejected")
                step = (x - x0) / 2
                if step < 5e-5: print(f"stopped before D {D}"); return 1
                continue
            text, d = line(tab, D, rec["Delta"])
            ok = bool(d) and d[0][1] == 6
            bad += not ok
            row = [D, f"{rec['Delta']:.12f}", d[0][1] if d else "", f"{d[0][0]:.2e}" if d else "", d[1][1] if d and len(d) > 1 else "",
                   f"{d[1][0]:.2e}" if d and len(d) > 1 else "", f"{rec['A']:.9f}", f"{miss:.1e}", M, J, f"{a:g}", rec["steps"], rec["seconds"]]
            new = not os.path.exists(f"{out}/walk.csv")
            with open(f"{out}/walk.csv", "a") as f:
                w = csv.writer(f, lineterminator="\n")
                if new: w.writerow(HEAD)
                w.writerow(row)
            print(f"D {D}: Delta {rec['Delta']:.9f}  {text}  miss {miss:.1e}  {rec['seconds']:.0f} s{'' if ok else '  FAILS'}", flush=True)
            if not ok: return 1
            known.append((x, rec["path"]))
            x0 = x
            step = min(dx, 2 * step)
    return int(bad > 0)


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[0] == "walk":
        sys.exit(walk(os.path.abspath(args[1]), args[2:], kw["seeds"], kw["main"], float(kw.get("a", 0.03)), int(kw.get("J", 130)), float(kw.get("dx", 0.001))))
    elif args[0] == "check":
        sys.exit(1 if check(os.path.abspath(args[1]), kw["main"], kw.get("mutate")) else 0)
    else:
        sys.exit(__doc__)
