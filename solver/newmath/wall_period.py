#!/usr/bin/env python3
"""wall_period.py [--write] [--check] [--mutate=scale] CSV DIR... (#1326)

Compares twice the half period of every walked flow state DIR/sK_D_GRID.txt (K = 2 to 5, D from 8) with the best stored
Delta(D) of solutions_all_D.csv of the same solution. A state whose solve in DIR's walk log did not reach FLOOR (env, default
1e-22) is left out. Delta(D) at the state's D is the quadratic through the three nearest stored rows, and the spread is its
difference from the straight line through the two nearest: it says how far the stored rows are apart, not how wrong the
state is. The rows are written with --write to CSV. --check exits 1 unless every state is within 3 spreads and 1e-3 of
the table. --mutate=scale multiplies the half periods by 1.01, so that --check must exit 1.
wall_period.csv is, from the root of choptuik-large-d-raw2:
`FLOOR=1e-19 python3 <code>/solver/newmath/wall_period.py --write <code>/solver/newmath/wall_period.csv I1326-wall-dh170/walk*/s*`
"""
import csv
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
TABLE = os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")
FLOOR = float(os.environ.get("FLOOR", "1e-22"))
ITER = re.compile(r"\s+it \d+ residual (\S+)")
NAME = re.compile(r"s(\d)_([0-9.]+)_(G\d+)\.txt$")
FIELDS = ["solution", "D", "grid", "two_h", "table_delta", "diff", "spread"]


def stored(k):
    rows = [(float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(TABLE)) if r["solution"] == str(k) and r["best"] == "1"]
    return sorted(rows)


def delta_at(rows, d):
    near = sorted(rows, key=lambda r: abs(r[0] - d))[:3]
    (x0, y0), (x1, y1), (x2, y2) = near
    quad = y0 * (d - x1) * (d - x2) / ((x0 - x1) * (x0 - x2)) + y1 * (d - x0) * (d - x2) / ((x1 - x0) * (x1 - x2)) \
        + y2 * (d - x0) * (d - x1) / ((x2 - x0) * (x2 - x1))
    line = y0 + (y1 - y0) * (d - x0) / (x1 - x0)
    return quad, abs(quad - line)


def failed(d):
    """the state files of DIR whose solve in a walk log there did not reach the floor (a killed solve leaves a file; the last solve of a name counts)"""
    last = {}
    for log in glob.glob(os.path.join(d, "walk_s*_G*.log")):
        for sec in open(log).read().split("\n$ ")[1:]:
            words = sec.split("\n")[0].split()
            if "solve" not in words:
                continue
            res = [float(m[1]) for m in map(ITER.match, sec.split("\n")) if m]
            ok = any(x.startswith("SOLVED D ") for x in sec.split("\n")) or bool(res) and min(res) < FLOOR
            last[os.path.basename(words[words.index("solve") + 2])] = ok
    bad = {n for n, ok in last.items() if not ok}
    return bad


def half(path):
    return float(open(path).read().split("\n")[2].split()[0])


def main():
    out, dirs = ARGS[0], ARGS[1:]
    rows = []
    for d in dirs:
        skip = failed(d)
        for p in sorted(glob.glob(os.path.join(d, "s*_*_G*.txt"))):
            m = NAME.search(p)
            if not m or os.path.basename(p) in skip or int(m[1]) not in (2, 3, 4, 5) or float(m[2]) < 8:
                continue
            k, D = int(m[1]), float(m[2])
            two_h = 2 * half(p) * (1.01 if KW.get("mutate") == "scale" else 1)
            table, spread = delta_at(stored(k), D)
            rows.append([k, f"{D:g}", m[3], f"{two_h:.9f}", f"{table:.9f}", f"{two_h - table:.3e}", f"{spread:.3e}"])
    rows.sort(key=lambda r: (r[0], float(r[1]), r[2]))
    bad = [r for r in rows if abs(float(r[5])) > max(3 * float(r[6]), 1e-9) and abs(float(r[5])) > 1e-3]
    print(",".join(FIELDS))
    for r in rows:
        print(",".join(map(str, r)))
    if "write" in KW:
        with open(out, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows)
    if "check" in KW:
        print(f"{len(rows)} states, {len(bad)} beyond 3 spreads and 1e-3", file=sys.stderr)
        return 1 if bad or not rows else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
