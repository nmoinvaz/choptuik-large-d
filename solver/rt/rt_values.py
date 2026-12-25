"""The table of Delta solved by rtshoot: read from its logs, compared with our own form's values (#1328).

    python3 solver/rt/rt_values.py collect SOLUTION=LOG ... [-o solver/rt/data/rt_values.csv] [--known=CSV] [--mutate=keep]
    python3 solver/rt/rt_values.py check [-o CSV] [--bar=1e-13] [--mutate]      exit 1 when a row at 48 points or more misses its known value

The solver does not impose RT's constraint, so a root of its equations need not solve Einstein's. A row whose constraint exceeds 1e-3
is a false root: collect prints it and leaves it out (--mutate=keep writes it), and check fails on one.

SOLUTION is 1 or 2, as in notes/SECOND_SOLUTION.md. Rows are kept by (solution, D, M); a later log replaces an earlier row.
The known values: hp/data/delta_all.csv for the first solution; for the second a file with the columns D, Delta, from (--known).
Seconds are wall times of one Newton run on 3 or 4 threads of busy machines (macbook-air-m3, dh610).
D is rounded to 12 decimals. D_solved is the double the solver used, as the log prints it: walks that add up their steps stand at
3.067500000000008, not 3.0675, and Delta is the value there (up to 1e-13 from the value at D).
"""
import csv
import os
import re
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "rt_values.csv")
FIRST = os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv")
HEAD = ["solution", "D", "D_solved", "M", "Delta", "constraint", "top_harmonics", "seconds", "known", "known_err", "known_from", "difference"]
SOLVED = re.compile(r"SOLVED D (\S+) Delta (\S+)(?: start error \S+)?;? ?(?:M (\d+))?;? ?constraint (\S+), top quarter of harmonics (\S+),")
NEWTON = re.compile(r"Newton .*; (\d+) unknowns, (\S+) s")
FALSE_ROOT = Decimal("1e-3")
kw = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "") for a in sys.argv[2:] if a.startswith("--"))

LEG = re.compile(r"\bD (\S+) M (\d+) Delta (\S+) theta \S+ step \S+ top (\S+) ends .*constraint ([^;]+); leg (\d+) s")
HIGHER = re.compile(r"^ *(?:\S+ +)?M (\d+) Delta ([^;]+);.*constraint (\S+), top quarter of harmonics (\S+),.*?; ([\d.]+) s")

# the later walk prints a point on five lines: its D and M, Newton, the bounds, and SOLVED with Delta
AT = re.compile(r"^\[ *[\d.]+ s\] D (\S+) M (\d+) kc")
BOUNDS = re.compile(r"^ *prediction off by \S+; constraint (\S+), top quarter of harmonics (\S+),")
POINT = re.compile(r"^\[ *[\d.]+ s\] SOLVED D (\S+) Delta (\S+) next step")


def rows(path):
    if not os.path.exists(path):
        return {}
    with open(path, newline="") as f:
        return {(int(r["solution"]), Decimal(r["D"]), int(r["M"])): r for r in csv.DictReader(f)}


def known(path):
    with open(path, newline="") as f:
        return {Decimal(r["D"]): (r["Delta"], r.get("err", ""), r.get("from", "delta_all.csv")) for r in csv.DictReader(f)}


def place(D):
    return dict(D=f"{round(Decimal(D), 12).normalize():f}", D_solved=D)


def read(sol, path):
    secs = size = D = at = bounds = None
    for line in open(path):
        m = AT.search(line)
        if m:
            at, bounds = m, None
        bounds = BOUNDS.search(line) or bounds
        m = POINT.search(line)
        if m and at and bounds and at[1] == m[1]:
            yield dict(solution=sol, **place(m[1]), M=int(at[2]), Delta=m[2], constraint=bounds[1], top_harmonics=bounds[2], seconds=secs)
        m = LEG.search(line)
        if m:
            D = m[1]
            yield dict(solution=sol, **place(D), M=int(m[2]), Delta=m[3], constraint=m[5], top_harmonics=m[4], seconds=m[6])
        m = HIGHER.search(line)
        if m and D:
            yield dict(solution=sol, **place(D), M=int(m[1]), Delta=m[2], constraint=m[3], top_harmonics=m[4], seconds=m[5])
        m = NEWTON.search(line)
        if m:
            size, secs = int(m[1]), m[2]
        m = SOLVED.search(line)
        if m and "NOT SOLVED" not in line:
            # 7 fields at each of K = 8 nodes, 3 at the centre, 4 at the light cone, mu
            M = int(m[3]) if m[3] else (size - 1) // 63
            yield dict(solution=sol, **place(m[1]), M=M, Delta=m[2], constraint=m[4], top_harmonics=m[5], seconds=secs)


def compare(r, ref):
    v = ref.get(Decimal(r["D"]))
    r["known"], r["known_err"], r["known_from"] = v or ("", "", "")
    r["difference"] = f"{abs(Decimal(r['Delta']) - Decimal(v[0])):.1e}" if v else ""


def false_root(r):
    return Decimal(r["constraint"]) > FALSE_ROOT


def target():
    return sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else OUT


def collect():
    out = target()
    T = rows(out)
    for a in sys.argv[2:]:
        if re.match(r"[12]=", a):
            sol, path = a.split("=", 1)
            for r in read(int(sol), path):
                if false_root(r):
                    print(f"false root left out: solution {sol} D {r['D']} M {r['M']} Delta {r['Delta']} constraint {r['constraint']}")
                    if kw.get("mutate") != "keep":
                        continue
                T[int(sol), Decimal(r["D"]), r["M"]] = r
    ref = {1: known(FIRST), 2: known(kw["known"]) if "known" in kw else None}
    for (sol, _, _), r in T.items():
        if ref[sol] is not None:
            compare(r, ref[sol])
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(T[k] for k in sorted(T, key=lambda k: (k[0], k[1], k[2])))
    print(f"{len(T)} rows in {out}")
    return 0


def check():
    bar, bad, n = Decimal(kw.get("bar", "1e-13")), 0, 0
    for (sol, D, M), r in sorted(rows(target()).items()):
        if false_root(r):
            bad += 1
            print(f"solution {sol} D {D} M {M}: constraint {r['constraint']} FAIL")
            continue
        if not r["known"] or M < 48:
            continue
        v = Decimal(r["Delta"]) * (1 + Decimal("1e-11") if "mutate" in kw else 1)
        d = abs(v - Decimal(r["known"]))
        lim = max(bar, 10 * Decimal(r["known_err"] or 0))
        n += 1
        bad += d > lim
        print(f"solution {sol} D {D} M {M}: |difference| {d:.1e} {'ok' if d <= lim else 'FAIL'}")
    print(f"rt_values: {n} values compared, {bad} off")
    return 1 if bad or not n else 0


if __name__ == "__main__":
    sys.exit(dict(collect=collect, check=check)[sys.argv[1]]())
