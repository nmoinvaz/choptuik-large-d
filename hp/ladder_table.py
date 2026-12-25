#!/usr/bin/env python3
"""The table of the echoing solutions solved by ladder_reduce.py and ladder_solve.py, and where their Delta(D) cross (#1326).

    python3 ladder_table.py write RAW/I1326-ladder [-o data/ladder_solutions.csv]
    python3 ladder_table.py cross [--at=46] [--mutate=swap]

write makes data/ladder_solutions.csv (RAW is a clone of the raw-data repository: folder I1326-ladder), cross reads it. write has no control
of its own; cross has --mutate=swap. cross runs as written from hp/.

write reads every solved stage's record (`*.npz.jsonl`) and names its solution by its folder. `released` is the highest harmonic of the
center's free data that is solved for (those above it are held at the start's values), and `step` the change of Delta from the
stage before it.

cross takes, at each D, the row with the most harmonics on the finest grid. It finds each pair's crossing from polynomials in 1/(D - 2)
through the four, five and six nearest D, and prints the spread of the three. The known solution's Delta comes from
delta_all.csv and the second's also from second_solution_low.csv. --at prints every solution's Delta at that D.
--mutate=swap exchanges the third and the fourth at D 50 (--swap), and the spread must pass --tol (exit 1).
"""
import csv
import glob
import itertools
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

from dd_parts import D_exact, D_mp, total  # noqa: E402

TABLE = os.path.join(HERE, "data", "ladder_solutions.csv")
NAMES = ["known", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth"]
COLS = ["solution", "D", "M", "released", "Delta", "step", "A", "h3", "h13", "F", "delta_error", "ks", "utc", "file"]


def collect(raw):
    rows = {}
    for p in sorted(glob.glob(os.path.join(raw, "*", "*.npz.jsonl"))):
        folder = os.path.basename(os.path.dirname(p))
        name = next((n for n in NAMES if folder.startswith(n)), None)
        if name is None:
            continue
        for line in open(p):
            r = json.loads(line)
            if r.get("mutate", "none") != "none":
                continue
            row = dict(solution=name, D=r["D"], M=r["M"], released=r["kf"], Delta=r["Delta"], A=f"{r['A']:.12g}", h3=f"{r['h']['3']:.6g}",
                       h13=f"{r['h']['13']:.4g}", F=f"{r['F']:.1e}", delta_error=f"{r['F'] * r['gain']:.1e}", ks=r["ks"], utc=r["utc"],
                       file=os.path.relpath(p, raw)[:-len(".jsonl")])
            k = name, D_exact(r, r.get("kind") or "direct"), r["M"], r["kf"]
            if k not in rows or row["utc"] > rows[k]["utc"]:
                rows[k] = row
    out = [rows[k] for k in sorted(rows, key=lambda k: (NAMES.index(k[0]), -k[1], k[2], k[3]))]
    for a, b in itertools.pairwise([dict(solution="")] + out):
        same = all(a.get(k) == b[k] for k in ("solution", "D", "M"))
        b["step"] = mp.nstr(mp.mpf(b["Delta"]) - mp.mpf(a["Delta"]), 4) if same else ""
    return out


def best(rows):
    """{solution: {D: Delta}}, from the finest grid's row with the most harmonics"""
    top = {}
    for r in rows:
        k, v = (r["solution"], r["D"]), (int(r["M"]), int(r["released"]))
        if k not in top or v > top[k][0]:
            top[k] = v, mp.mpf(r["Delta"])
    out = {}
    for (name, D), (_, d) in top.items():
        out.setdefault(name, {})[mp.mpf(D)] = d
    return out


def load(path):
    """every solution's {D: Delta}, with the known one's and the second's from their own tables"""
    pts = best(csv.DictReader(open(path, newline="")))
    for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_all.csv"), newline="")):
        if 38 <= D_exact(r, r.get("kind") or "direct") <= 140 and D_mp(r, r.get("kind") or "direct") not in pts.setdefault("known", {}):
            pts["known"][D_mp(r, r.get("kind") or "direct")] = total(r)
    for r in csv.DictReader(open(os.path.join(HERE, "data", "second_solution_low.csv"), newline="")):
        if 38 <= D_exact(r, r.get("kind") or "direct") <= 140:
            pts.setdefault("second", {}).setdefault(D_mp(r, r.get("kind") or "direct"), mp.mpf(r["Delta"]))
    return pts


def value(pts, D, n):
    x = lambda d: 1 / (d - 2)  # noqa: E731
    near = sorted(pts, key=lambda d: abs(x(d) - x(D)))[:n]
    return mp.fsum(pts[a] * mp.fprod((x(D) - x(b)) / (x(a) - x(b)) for b in near if b != a) for a in near)


def crossing(p, q, n):
    f = lambda D: value(p, D, n) - value(q, D, n)  # noqa: E731
    lo, hi = max(min(p), min(q)), min(max(p), max(q))
    grid = [lo + (hi - lo) * i / 200 for i in range(201)]
    for a, b in itertools.pairwise(grid):
        if f(a) * f(b) < 0:
            for _ in range(60):
                m = (a + b) / 2
                a, b = (a, m) if f(a) * f(m) <= 0 else (m, b)
            return a
    return None


def main(argv):
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    mp.mp.dps = 40
    if argv[0] == "write":
        out = argv[argv.index("-o") + 1] if "-o" in argv else TABLE
        rows = collect(argv[1])
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, COLS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{len(rows)} rows, {len({(r['solution'], r['D']) for r in rows})} solution and D pairs, to {out}")
        return 0
    pts = load(o.get("table", TABLE))
    if o.get("mutate") == "swap":
        D = mp.mpf(o.get("swap", "50"))
        pts["third"][D], pts["fourth"][D] = pts["fourth"][D], pts["third"][D]
    names = [n for n in NAMES if n in pts]
    if "at" in o:
        D = mp.mpf(o["at"])
        for n in names:
            print(f"{n:8s} at D {o['at']}: " + (mp.nstr(pts[n][D], 13) if D in pts[n] else f"{mp.nstr(value(pts[n], D, 5), 8)} by interpolation"
                  if min(pts[n]) < D else "not solved this low"))
    worst = 0
    for a, b in itertools.combinations(names, 2):
        r = [crossing(pts[a], pts[b], n) for n in (4, 5, 6)]
        if all(v is None for v in r):
            print(f"{a} and {b}: no crossing between D {mp.nstr(max(min(pts[a]), min(pts[b])), 5)} and {mp.nstr(min(max(pts[a]), max(pts[b])), 5)}")
            continue
        r = [v for v in r if v is not None]
        spread = max(r) - min(r)
        worst = max(worst, spread)
        print(f"{a} and {b}: D {mp.nstr(r[-1], 7)}, Delta {mp.nstr(value(pts[a], r[-1], 5), 8)}, spread {mp.nstr(spread, 2)}")
    return 1 if worst > float(o.get("tol", "0.05")) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
