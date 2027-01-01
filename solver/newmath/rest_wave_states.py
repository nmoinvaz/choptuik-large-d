#!/usr/bin/env python3
"""rest_wave_states.py: the states of solutions 3, 4 and 5 that fill the gaps between the stored ones from D 5.5 to 9 (#1326).

    rest_wave_states.py --write=CSV [--drop=SOL:D,...] RAW_FOLDER...        read the SOLVED line of each <D>.log under RAW_FOLDER/s<solution>/ and write the states that count; --drop leaves out solved states that fail the period rule
    rest_wave_states.py --check=CSV [--raw=DIR] [--mutate=period|constraint|top|log|sparse]     exit 1 if a row fails

A row of solver/newmath/rest_wave_states.csv is a state of `rtshoot newton` (96 harmonics) that counts when
(1) the log ends SOLVED, its constraint is below 1e-7 and the top quarter of its harmonics below 1e-6, and
(2) its period is within 2e-6 of the interpolating polynomial in ln(D - 2) through the six nearest other values of its solution
(the rows of this file, hp/data/points_rt_third.csv, points_rt_fourth.csv and points_rt_fifth.csv, and the log-grid rows of points_log_s3.csv, s4 and s5; values with no error or an error above 1e-6 are not used).
The six values are those of states on both sides when they exist.  The polynomial is exact through them, so the 2e-6 holds the period to
what the neighbors predict; it is not a second solve of the point.
raw_path is the state's file in the second raw-data repository; with --raw=DIR (the clone, or its fetched tree) --check reads the log beside it and compares
the D, the period, the constraint and the top quarter to the row, to the digits stored.
--mutate: period moves one period by 5e-6, constraint raises one constraint to 2e-7, top raises one top quarter to 2e-6, log changes the period
that the log gives (needs --raw), sparse leaves out the neighbors so that a point has fewer than six.  Each must exit 1.
"""
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "hp", "data")
STORED = {3: "points_rt_third.csv", 4: "points_rt_fourth.csv", 5: "points_rt_fifth.csv"}
LOG = {3: "points_log_s3.csv", 4: "points_log_s4.csv", 5: "points_log_s5.csv"}
FIELDS = ["solution", "D", "period", "constraint", "top_quarter", "raw_path"]
LAST = re.compile(r"^SOLVED.*? D ([0-9.]+) Delta ([0-9.]+) M (\d+); constraint ([0-9.e+-]+), top quarter of harmonics ([0-9.e+-]+), series ends", re.M)
CONSTRAINT, TOP, PERIOD, NEIGHBORS, STORED_ERROR = 1e-7, 1e-6, 2e-6, 6, 1e-6


def stored(sol):
    """(D, Delta) of the stored RT and log-grid points of a solution with an error below STORED_ERROR; an RT point replaces a log-grid one at the same D."""
    out = []
    for name in (STORED[sol], LOG[sol]):
        for row in csv.DictReader(open(os.path.join(DATA, name))):
            if row["solution"] in ("", str(sol)) and row["error"] and float(row["error"]) < STORED_ERROR \
                    and all(abs(float(row["D"]) - q[0]) > 1e-9 for q in out):
                out.append((float(row["D"]), float(row["Delta"])))
    return out


def lagrange(xs, ys, x):
    total = 0.0
    for i, xi in enumerate(xs):
        w = ys[i]
        for j, xj in enumerate(xs):
            if j != i:
                w *= (x - xj) / (xi - xj)
        total += w
    return total


def predict(points, D, n=NEIGHBORS):
    """Delta at D from the n values nearest in ln(D - 2), the point itself left out."""
    near = sorted((p for p in points if abs(p[0] - D) > 1e-9), key=lambda p: abs(math.log(p[0] - 2) - math.log(D - 2)))[:n]
    if len(near) < n:
        return None, near
    xs = [math.log(p[0] - 2) for p in near]
    return lagrange(xs, [p[1] for p in near], math.log(D - 2)), near


def read_log(path):
    m = LAST.findall(open(path).read())
    if not m:
        return None
    D, Delta, M, c, top = m[-1]
    return float(D), Delta, int(M), c, top


def write(csv_path, folders, drop=()):
    rows = []
    for folder in folders:
        for sol in (3, 4, 5):
            d = os.path.join(folder, f"s{sol}")
            if not os.path.isdir(d):
                continue
            for name in sorted(os.listdir(d), key=lambda s: (len(s), s)):
                if name.endswith(".log") and os.path.exists(os.path.join(d, name[:-4] + ".rts")):
                    r = read_log(os.path.join(d, name))
                    if r and r[2] == 96 and f"{sol}:{r[0]:g}" not in drop:
                        rows.append({"solution": sol, "D": f"{r[0]:g}", "period": r[1][:14], "constraint": r[3], "top_quarter": r[4],
                                     "raw_path": os.path.join(os.path.basename(os.path.normpath(folder)), f"s{sol}", name[:-4] + ".rts")})
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"])))
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows written to {csv_path}")
    return rows


def check(csv_path, raw, mutate):
    rows = list(csv.DictReader(open(csv_path)))
    fails = []
    if mutate in ("period", "constraint", "top") and rows:
        r = rows[len(rows) // 2]
        if mutate == "period":
            r["period"] = f"{float(r['period']) + 5e-6:.12f}"
        else:
            r["constraint" if mutate == "constraint" else "top_quarter"] = "2e-7" if mutate == "constraint" else "2e-6"
    by = {s: stored(s) for s in (3, 4, 5)}
    own = {s: [(float(r["D"]), float(r["period"])) for r in rows if int(r["solution"]) == s] for s in (3, 4, 5)}
    for r in rows:
        s, D, per = int(r["solution"]), float(r["D"]), float(r["period"])
        pool = own[s] + [q for q in by[s] if all(abs(q[0] - o[0]) > 1e-9 for o in own[s])]
        if mutate == "sparse" and r is rows[0]:
            pool = [p for p in pool if abs(p[0] - D) > 1e-9][:3]
        if float(r["constraint"]) >= CONSTRAINT:
            fails.append(f"{s} D {D:g}: constraint {r['constraint']} is not below {CONSTRAINT:g}")
        if float(r["top_quarter"]) >= TOP:
            fails.append(f"{s} D {D:g}: top quarter {r['top_quarter']} is not below {TOP:g}")
        pred, near = predict(pool, D)
        if pred is None:
            fails.append(f"{s} D {D:g}: only {len(near)} neighbors")
        elif abs(per - pred) >= PERIOD:
            fails.append(f"{s} D {D:g}: period {per:.9f} is {per - pred:+.2e} from the polynomial {pred:.9f}")
        if raw:
            log_path = os.path.join(raw, r["raw_path"][:-4] + ".log")
            log = read_log(log_path) if os.path.exists(log_path) else None
            if log is None:
                fails.append(f"{s} D {D:g}: no solved log {log_path}")
                continue
            period = f"{float(log[1]) + 5e-6:.12f}" if mutate == "log" and r is rows[0] else log[1][:14]
            if abs(log[0] - D) > 1e-12 or period != r["period"] or log[3] != r["constraint"] or log[4] != r["top_quarter"]:
                fails.append(f"{s} D {D:g}: the log says D {log[0]:g} period {period} constraint {log[3]} top {log[4]}")
    for f in fails:
        print("FAIL", f)
    print(f"{len(rows)} rows, {len(fails)} fail" + ("" if raw else "; logs not read (no --raw)"))
    return 1 if fails else 0


def main(argv):
    opts = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    rest = [a for a in argv if not a.startswith("--")]
    if "write" in opts:
        write(opts["write"], rest, opts.get("drop", "").split(","))
        return 0
    if "check" in opts:
        return check(opts["check"], opts.get("raw"), opts.get("mutate"))
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
