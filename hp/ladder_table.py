#!/usr/bin/env python3
"""The table of the echoing solutions solved by ladder_reduce.py and ladder_solve.py, and where their Delta(D) cross (#1326).

    python3 ladder_table.py write RAW/I1326-ladder [-o data/ladder_solutions.csv]
    python3 ladder_table.py cross [--at=46] [--mutate=swap]
    python3 ladder_table.py points write RAW/I1326-1326s34 [-o data/points_1326s34.csv]
    python3 ladder_table.py points check [--table data/points_1326s34.csv] [--tol=1e-5] [--mutate=shift]

write makes data/ladder_solutions.csv (RAW is a clone of the raw-data repository: folder I1326-ladder), cross reads it. write has no control
of its own; cross has --mutate=swap. cross runs as written from hp/.

write reads every solved stage's record (`*.npz.jsonl`) and names its solution by its folder. `released` is the highest harmonic of the
center's free data that is solved for (those above it are held at the start's values), and `step` the change of Delta from the
stage before it.

cross takes, at each D, the row with the most harmonics on the finest grid. It finds each pair's crossing from polynomials in 1/(D - 2)
through the four, five and six nearest D, and prints the spread of the three. The known solution's Delta comes from
delta_all.csv and the second's also from second_solution_low.csv. --at prints every solution's Delta at that D.
--mutate=swap exchanges the third and the fourth at D 50 (--swap), and the spread must pass --tol (exit 1).

points write makes data/points_1326s34.csv (#1326) from the folder's `*/walk.jsonl` (up_walk.py: solutions 3 and 4 walked up in
D, M 32), `m48/rows.jsonl` (48-point solves, already in the table's columns) and `grid/sol<n>/D*_M48_x0.8.npz.jsonl` (sixth_grid.py's
48-point solves: `error` is the larger of the change from the start's Delta and F times the gain; a run that ended on its
outer-step floor, with no row, comes from its log: the median of the last 50 outer steps' Delta, `error` their spread). `error` is the largest change among the
point's own checks: the last released harmonic's summed step and harmonic 13's first-order step, a size and no bound. `form` is S
and the highest harmonic released, `constraint` the end state's max |F|. points check takes each M 32 row against the cubic in
1/(D - 2) through the four nearest other points of its solution (the stored rows of third_solution.csv and ladder_high_D.csv
too), and each M 48 row against that cubic and against the M 32 row at its D; a miss over --tol fails (exit 1). --mutate=shift adds 1e-4 to the
largest-D row's Delta, and the check must then fail.
"""
import csv
import glob
import itertools
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

from dd_parts import D_exact, D_mp, total  # noqa: E402

TABLE = os.path.join(HERE, "data", "ladder_solutions.csv")
NAMES = ["known", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth"]
POINTS = os.path.join(HERE, "data", "points_1326s34.csv")
POINT_COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds", "kf", "ties", "node_change", "series", "verdict"]
SERIES = os.path.join(HERE, "data", "series_ref_1326s34.csv")
UNCOUNTED = ("tied tail", "no test", "not solved")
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


def point_rows(raw):
    """the rows of points_1326s34.csv from a raw folder's walks and 48-point solves"""
    out = []
    for p in sorted(glob.glob(os.path.join(raw, "*", "walk.jsonl"))):
        for line in open(p):
            r = json.loads(line)
            kf = r["kf"]
            err = max(abs(r["steps"].get(str(kf), 0.0)), abs(r.get("h13_first_order") or 0.0))
            out.append(dict(solution=r["solution"].replace("sol", ""), D=r["D_str"], Delta=r["Delta"], form=f"S kf{kf}", M=r["M"],
                            error=f"{err:.1e}", constraint=f"{r['F']:.1e}", seconds=round(sum(r["stage_seconds"].values()))))
    p = os.path.join(raw, "m48", "rows.jsonl")
    out += [json.loads(line) for line in open(p)] if os.path.exists(p) else []
    out += grid_verdicts(grid_rows(raw))
    return sorted(out, key=lambda r: (r["solution"], int(r["M"]), mp.mpf(r["D"])))


def solution_of(path):
    """the n of the grid/sol<n> folder a path is under"""
    return next(x[3:] for x in path.split(os.sep) if x.startswith("sol") and x[3:].isdigit())


def grid_rows(raw):
    """sixth_grid.py's solves at 48 points: grid/sol<n>/**/D*_M48_x0.8.npz.jsonl, the last record of each D and kf. error is the
    change from the start state's Delta or |F| times the gain, the larger. A start that is itself the root (the outer step
    under 1e-10 and the change under 1e-30) is a repeat and says so in form: it checks the root and no more. ties is how far
    the held tail quotients were from the solution's own, node_change the Delta of the 0.8 row less that of the x0.75 solve
    of the same D and kf"""
    best, node = {}, {}
    for p in sorted(glob.glob(os.path.join(raw, "grid", "sol*", "**", "D*_M48_x0.[78]*.npz.jsonl"), recursive=True)):
        rows = [json.loads(line) for line in open(p) if line.strip()]
        rows = [r for r in rows if r.get("method") == "sixth_grid" and r.get("mutate", "none") == "none"]
        if not rows:
            continue
        r, sol = rows[-1], solution_of(p)
        key = (sol, mp.mpf(r["D"]), r["kf"])
        if "_x0.75" in p:
            node[key] = mp.mpf(r["Delta"])
            continue
        change = abs(mp.mpf(r["Delta"]) - mp.mpf(r["from_Delta"]))
        err = max(change, mp.mpf(r["F"]) * mp.mpf(r["gain"]))
        repeat = " repeat" if r["step"] <= 1e-10 and change < mp.mpf("1e-30") else ""
        row = dict(solution=sol, D=r["D"].removesuffix(".0"), Delta=r["Delta"], form=f"sixth_grid kf{r['kf']} x0.8{repeat}", M=r["M"], error=mp.nstr(err, 2),
                   constraint=f"{r['F']:.1e}", seconds=r["seconds"], kf=r["kf"], ties=f"{r['ties_apart']:.1e}")
        if key not in best or r["utc"] > best[key][0]:
            best[key] = r["utc"], row
    for key, v in best.items():
        if key in node:
            v[1]["node_change"] = mp.nstr(mp.mpf(v[1]["Delta"]) - node[key], 2)
    solved = set(best)
    for p in sorted(glob.glob(os.path.join(raw, "grid", "sol*", "**", "D*_M48_x0.8.log"), recursive=True), key=os.path.getmtime):
        text, sol = open(p).read(), solution_of(p)
        head = re.match(r"D (\S+), M 48 -> 48, kf (\d+)", text)
        outer = re.findall(r"^  ties \d+ \|t\| \S+: \|s\| \S+, next step \S+, Delta (\S+), \|F\| (\S+)$", text, re.M)
        if not (head and "NOT SOLVED" in text and len(outer) >= 150) or (sol, mp.mpf(head[1]), int(head[2])) in solved:
            continue
        last = [mp.mpf(d) for d, _ in outer[-50:]]
        sec = re.search(r"NOT SOLVED .* (\d+) s", text)[1]
        row = dict(solution=sol, D=head[1].removesuffix(".0"), Delta=mp.nstr(sorted(last)[len(last) // 2], 15), form=f"sixth_grid kf{head[2]} x0.8 floor", M=48, kf=int(head[2]),
                   error=mp.nstr(max(last) - min(last), 2), constraint=f"{float(sorted(f for _, f in outer[-50:])[25]):.1e}", seconds=sec)
        best[sol, mp.mpf(head[1]), int(head[2])] = "", row
    return [v[1] for v in best.values()]


def grid_verdicts(rows):
    """a row at kf 5 holds the harmonics above the fifth by quotients that are not its own: its verdict is `tied tail` and its
    error the larger of its change and its miss from the series solver's Delta (series_ref_1326s34.csv, 7 digits). A repeat,
    whose start was already its root, is `no test`, a solve that stopped at its floor `not solved`. The rest are `own tail`"""
    ref = {(r["solution"], mp.mpf(r["D"])): r["Delta"] for r in csv.DictReader(open(SERIES, newline=""))}
    for r in rows:
        r.setdefault("verdict", "")
        if "form" not in r or not r["form"].startswith("sixth_grid"):
            continue
        r["verdict"] = ("not solved" if " floor" in r["form"] else "no test" if " repeat" in r["form"] else "tied tail" if r["kf"] == 5
                        else "own tail")
        s = ref.get((r["solution"], mp.mpf(r["D"])))
        if s:
            r["series"] = s
            if r["verdict"] == "tied tail":
                r["error"] = mp.nstr(max(mp.mpf(r["error"]), abs(mp.mpf(r["Delta"]) - mp.mpf(s))), 2)
    return rows


def stored(sol):
    """{D: Delta} of the stored M 32 rows of a solution with the most harmonics released"""
    name, path, key = {"3": ("third", "third_solution.csv", "released"), "4": ("fourth", "ladder_high_D.csv", "kf")}[sol]
    best_kf = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", path), newline="")):
        if r["solution"] == name and int(r["M"]) == 32 and int(float(r[key])) >= best_kf.get(r["D"], (-1,))[0] and r.get("tail", "none") in ("none", "5", ""):
            best_kf[r["D"]] = int(float(r[key])), mp.mpf(r["Delta"])
    out = {mp.mpf(d): v[1] for d, v in best_kf.items()}
    if sol == "4":
        for r in csv.DictReader(open(os.path.join(HERE, "data", "ladder_solutions.csv"), newline="")):
            if r["solution"] == "fourth" and int(r["M"]) == 32 and int(r["released"]) == 5:
                out.setdefault(mp.mpf(r["D"]), mp.mpf(r["Delta"]))
    return out


def points_check(rows, tol, mutate):
    """the misses of the rows against their neighbors' curves, worst first, and whether one that counts is over tol. A row whose
    verdict is `tied tail` or `no test` is listed and does not count: it has not been solved. The mutation moves the highest D
    among the rows that count by 1e-4"""
    rows = [dict(r) for r in rows]
    if mutate == "shift":
        top = max((r for r in rows if r.get("verdict") not in UNCOUNTED), key=lambda r: mp.mpf(r["D"]))
        top["Delta"] = mp.nstr(mp.mpf(top["Delta"]) + mp.mpf("1e-4"), 30)
    misses = []

    def add(value, what, r):
        misses.append((value, what + ("" if r.get("verdict") not in UNCOUNTED else f" ({r['verdict']}, not counted)"), r.get("verdict") not in UNCOUNTED))

    for sol in sorted({r["solution"] for r in rows}):
        mine = {mp.mpf(r["D"]): mp.mpf(r["Delta"]) for r in rows if r["solution"] == sol and int(r["M"]) == 32}
        pts = {**stored(sol), **mine}
        for D, d in mine.items():
            others = {k: v for k, v in pts.items() if k != D}
            misses.append((abs(d - value(others, D, 4)), f"solution {sol} D {mp.nstr(D, 8)} M 32 against the cubic through its neighbors", True))
        for r in rows:
            if r["solution"] == sol and int(r["M"]) == 48:
                D, d = mp.mpf(r["D"]), mp.mpf(r["Delta"])
                others = {k: v for k, v in pts.items() if k != D}
                add(abs(d - value(others, D, 4)), f"solution {sol} D {r['D']} kf {r['kf']} M 48 against the cubic through its neighbors", r)
                if D in pts:
                    add(abs(d - pts[D]), f"solution {sol} D {r['D']} kf {r['kf']} M 48 against M 32", r)
                if r.get("series"):
                    add(abs(d - mp.mpf(r["series"])), f"solution {sol} D {r['D']} kf {r['kf']} M 48 against the series", r)
                base = [q for q in rows if q["solution"] == sol and q["D"] == r["D"] and q["M"] == r["M"] and q.get("kf") == "5"]
                if r.get("kf") not in ("", "5", None) and base:
                    add(abs(d - mp.mpf(base[0]["Delta"])), f"solution {sol} D {r['D']} M 48 kf {r['kf']} against kf 5", r)
    misses.sort(key=lambda m: -m[0])
    counted = [m for m in misses if m[2]]
    return misses, bool(counted) and counted[0][0] > tol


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
    if argv[0] == "points":
        mp.mp.dps = 40
        table = o.get("table", POINTS)
        if argv[1] == "write":
            out = argv[argv.index("-o") + 1] if "-o" in argv else POINTS
            rows = point_rows(argv[2])
            with open(out, "w", newline="") as f:
                w = csv.DictWriter(f, POINT_COLS, lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
            print(f"{len(rows)} rows to {out}")
            return 0
        misses, bad = points_check(list(csv.DictReader(open(table, newline=""))), float(o.get("tol", "1e-5")), o.get("mutate", "none"))
        counted = [m for m in misses if m[2]]
        for m, what, _ in misses[:8]:
            print(f"  miss {mp.nstr(m, 3)}: {what}")
        print(f"{len(misses)} checks, {len(counted)} count, worst counted {mp.nstr(counted[0][0], 3) if counted else 'none'}: "
              f"{'FAIL' if bad else 'pass'} (--tol {o.get('tol', '1e-5')})")
        return 1 if bad else 0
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
