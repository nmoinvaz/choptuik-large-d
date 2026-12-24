"""The table of Delta solved by rtshoot: read from its logs, compared with our own form's values (#1328).

    python3 solver/rt/rt_values.py collect SOLUTION=LOG ... [-o solver/rt/data/rt_values.csv] [--known=CSV]
    python3 solver/rt/rt_values.py check [--bar=1e-13] [--mutate]      exit 1 when a row at 64 points or more misses its known value

SOLUTION is 1 or 2, as in notes/SECOND_SOLUTION.md. Rows are kept by (solution, D, M); a later log replaces an earlier row.
The known values: hp/data/delta_all.csv for the first solution; for the second a file with the columns D, Delta, from (--known).
Seconds are wall times of one Newton run on 3 or 4 threads of busy machines (macbook-air-m3, dh610).
D is rounded to 12 decimals: the logs of the first walks print sums of steps such as 6.531250000000001, which is the D solved.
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
HEAD = ["solution", "D", "M", "Delta", "constraint", "top_harmonics", "seconds", "known", "known_err", "known_from", "difference"]
SOLVED = re.compile(r"SOLVED D (\S+) Delta (\S+)(?: start error \S+)?;? ?(?:M (\d+))?;? ?constraint (\S+), top quarter of harmonics (\S+),")
NEWTON = re.compile(r"Newton .*; (\d+) unknowns, (\S+) s")
kw = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "") for a in sys.argv[2:] if a.startswith("--"))


def rows(path):
    if not os.path.exists(path):
        return {}
    with open(path, newline="") as f:
        return {(int(r["solution"]), Decimal(r["D"]), int(r["M"])): r for r in csv.DictReader(f)}


def known(path):
    with open(path, newline="") as f:
        return {Decimal(r["D"]): (r["Delta"], r.get("err", ""), r.get("from", "delta_all.csv")) for r in csv.DictReader(f)}


def read(sol, path):
    secs = size = None
    for line in open(path):
        m = NEWTON.search(line)
        if m:
            size, secs = int(m[1]), m[2]
        m = SOLVED.search(line)
        if m and "NOT SOLVED" not in line:
            # 7 fields at each of K = 8 nodes, 3 at the centre, 4 at the light cone, mu
            M = int(m[3]) if m[3] else (size - 1) // 63
            yield dict(solution=sol, D=f"{round(Decimal(m[1]), 12).normalize():f}", M=M, Delta=m[2], constraint=m[4], top_harmonics=m[5], seconds=secs)


def compare(r, ref):
    v = ref.get(Decimal(r["D"]))
    r["known"], r["known_err"], r["known_from"] = v or ("", "", "")
    r["difference"] = f"{abs(Decimal(r['Delta']) - Decimal(v[0])):.1e}" if v else ""


def collect():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else OUT
    T = rows(out)
    for a in sys.argv[2:]:
        if re.match(r"[12]=", a):
            sol, path = a.split("=", 1)
            T.update({(int(sol), Decimal(r["D"]), r["M"]): r for r in read(int(sol), path)})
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
    for (sol, D, M), r in sorted(rows(OUT).items()):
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
