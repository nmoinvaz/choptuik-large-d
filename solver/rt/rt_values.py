"""The table of Delta solved by rtshoot: read from its logs, compared with our own form's values (#1328).

    python3 solver/rt/rt_values.py collect SOLUTION=LOG ... [-o solver/rt/data/rt_values.csv] [--known=CSV] [--mutate=keep]
    python3 solver/rt/rt_values.py check [-o CSV] [--bar=1e-13] [--mutate[=grid]]      exit 1 when a row at 48 points or more misses its known value

The solver does not impose RT's constraint, so a root of its equations need not solve Einstein's. A row whose constraint exceeds 1e-3
is a false root: collect prints it and leaves it out (--mutate=keep writes it), and check fails on one.

LOG is a log of rtshoot, the walk.csv of a walk in sqrt(D - 3), rt_low_end.csv, whose rows at 192 points and more are read, or the walk.jsonl
of rt_low.py, whose accepted rows of that solution are read, without its first states (tag seed), its solves on other nodes and its solves on other
settings.

SOLUTION counts from 1, as in notes/SECOND_SOLUTION.md. Rows are kept by (solution, D, M); a later log replaces an earlier row.
The known values: hp/data/delta_all.csv for the first solution; for the second a file with the columns D, Delta, from (--known).
Seconds are wall times of one Newton run on 3 or 4 threads of busy machines (macbook-air-m3, dh610).
grid_change is the change of Delta from the next smaller M at the same D, empty where there is none: an estimate of the error of the
smaller M, not a bound, and at least 1e-25, where Delta's printed digits end. Where the two solves stand at slightly different D_solved (rt_low_end.csv's, at one mu), the slope of Delta in D takes
that part out. --mutate=grid of check scales one Delta by 1 + 1e-11 and must exit 1.
D is rounded to 12 decimals. D_solved is the double the solver used, as the log prints it: walks that add up their steps stand at
3.067500000000008, not 3.0675, and Delta is the value there (up to 1e-13 from the value at D).
"""
import csv
import json
import os
import re
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "rt_values.csv")
FIRST = os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv")
HEAD = ["solution", "D", "D_solved", "M", "Delta", "constraint", "top_harmonics", "seconds", "known", "known_err", "known_from", "difference", "grid_change"]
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

# a stored state of a walk in eps, named by its eps, solved again at a larger M. rtshoot's exit 1 (constraint above 1000 times the top
# quarter of harmonics) does not leave a row out here: the constraint's own bar below decides
STORED = re.compile(r"\bw_eps(\S+) D \S+ as stored")
AGAIN = re.compile(r"\bM (\d+) rc \d Delta ([^;]+);.*constraint \S+ -> (\S+), top \S+ -> (\S+), .*; (\d+) s")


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


def read_eps(sol, path):
    """the walk.csv of a walk in eps = sqrt(D - 3) and W = eps omega_1. The constraint is linear in omega_1 at leading order, so it is divided
    by eps to stand in the units of the other rows. The seconds count from the start of the walk, or of its restart"""
    before = 0
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            now = int(r["seconds"])
            yield dict(solution=sol, **place(r["D"]), M=int(r["M"]), Delta=r["Delta"], constraint=f"{Decimal(r['constraint']) / Decimal(r['eps']):.2e}",
                       top_harmonics=r["top"], seconds=now - before if now >= before else now)
            before = now


def read_low_end(sol, path):
    """rt_low_end.csv (rt_low_end.py). Its rows at 128 points are left to the walk's own log"""
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if int(r["M"]) >= 192:
                yield dict(solution=sol, **place(r["D"]), M=int(r["M"]), Delta=r["Delta"], constraint=r["constraint"], top_harmonics=r["top"], seconds=r["seconds"])


def read_low(sol, path):
    """walk.jsonl (rt_low.py)"""
    with open(path) as f:
        for r in map(json.loads, f):
            if r["solution"] == sol and r["taken"] and not r["tag"]:
                yield dict(solution=sol, **place(r["D"]), M=r["M"], Delta=r["Delta"], constraint=r["constraint"], top_harmonics=r["top"], seconds=r["seconds"])


def read(sol, path):
    with open(path) as f:
        head = f.readline()
    if path.endswith(".jsonl"):
        yield from read_low(sol, path)
        return
    for start, reader in (("eps,D,M,", read_eps), ("M,eps,D,", read_low_end)):
        if head.startswith(start):
            yield from reader(sol, path)
            return
    secs = size = D = at = bounds = eps = None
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
        m = STORED.search(line)
        if m:
            eps = m[1]
        m = AGAIN.search(line)
        if m:
            yield dict(solution=sol, **place(f"{3 + Decimal(eps) ** 2:.26f}"), M=int(m[1]), Delta=m[2], constraint=m[3], top_harmonics=m[4], seconds=m[5])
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


def grid_changes(T):
    """grid_change of every row of T. A solve of rt_low_end.csv that is left out of T for its constraint still serves as the smaller M"""
    A = {(1, Decimal(r["D"]), r["M"]): r for r in read_low_end(1, os.path.join(HERE, "rt_low_end.csv"))} | T
    best = {}
    for (sol, D, M), r in sorted(T.items()):
        best.setdefault(sol, {})[D] = (Decimal(r["D_solved"]), Decimal(r["Delta"]))
        r["grid_change"] = ""
        a = max((m for s, d, m in A if (s, d) == (sol, D) and m < M), default=None)
        if a:
            r["_from"] = A[sol, D, a]
    for (sol, D, M), r in T.items():
        a = r.pop("_from", None)
        if a:
            d = Decimal(r["D_solved"]) - Decimal(a["D_solved"])
            slope = 0
            if d:
                near = sorted(best[sol])
                i = near.index(D)
                lo, hi = best[sol][near[max(i - 1, 0)]], best[sol][near[min(i + 1, len(near) - 1)]]
                slope = (hi[1] - lo[1]) / (hi[0] - lo[0])
            r["grid_change"] = f"{max(abs(Decimal(r['Delta']) - Decimal(a['Delta']) - slope * d), Decimal('1e-25')):.1e}"


def same_state(r, T):
    """A log prints D's leading double only: a row at the double of a stored row of the same D takes that row's digits"""
    for (sol, D, _), t in T.items():
        if (sol, D) == (r["solution"], Decimal(r["D"])) and len(r["D_solved"]) < len(t["D_solved"]) and float(t["D_solved"]) == float(r["D_solved"]):
            r["D_solved"] = t["D_solved"]


def false_root(r):
    return Decimal(r["constraint"]) > FALSE_ROOT


def target():
    return sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else OUT


def collect():
    out = target()
    T = rows(out)
    for a in sys.argv[2:]:
        if re.match(r"\d+=", a):
            sol, path = a.split("=", 1)
            for r in read(int(sol), path):
                if false_root(r):
                    print(f"false root left out: solution {sol} D {r['D']} M {r['M']} Delta {r['Delta']} constraint {r['constraint']}")
                    if kw.get("mutate") != "keep":
                        continue
                same_state(r, T)
                T[int(sol), Decimal(r["D"]), r["M"]] = r
    ref = {1: known(FIRST), 2: known(kw["known"]) if "known" in kw else None}
    for (sol, _, _), r in T.items():
        if ref.get(sol) is not None:
            compare(r, ref[sol])
    grid_changes(T)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(T[k] for k in sorted(T, key=lambda k: (k[0], k[1], k[2])))
    print(f"{len(T)} rows in {out}")
    return 0


def check():
    bar, bad, n = Decimal(kw.get("bar", "1e-13")), 0, 0
    T = rows(target())
    stored = {k: r["grid_change"] for k, r in T.items()}
    if kw.get("mutate") == "grid":
        k = next(k for k, v in stored.items() if v)
        T[k]["Delta"] = str(Decimal(T[k]["Delta"]) * (1 + Decimal("1e-11")))
    grid_changes(T)
    for k, r in T.items():
        if r["grid_change"] != stored[k]:
            bad += 1
            print(f"solution {k[0]} D {k[1]} M {k[2]}: grid_change {stored[k]} stored, {r['grid_change']} from the rows FAIL")
    for (sol, D, M), r in sorted(rows(target()).items()):
        if false_root(r):
            bad += 1
            print(f"solution {sol} D {D} M {M}: constraint {r['constraint']} FAIL")
            continue
        if not r["known"] or M < 48:
            continue
        v = Decimal(r["Delta"]) * (1 + Decimal("1e-11") if kw.get("mutate") == "" else 1)
        d = abs(v - Decimal(r["known"]))
        lim = max(bar, 10 * Decimal(r["known_err"] or 0))
        n += 1
        bad += d > lim
        print(f"solution {sol} D {D} M {M}: |difference| {d:.1e} {'ok' if d <= lim else 'FAIL'}")
    print(f"rt_values: {n} values compared, {bad} off")
    return 1 if bad or not n else 0


if __name__ == "__main__":
    sys.exit(dict(collect=collect, check=check)[sys.argv[1]]())
