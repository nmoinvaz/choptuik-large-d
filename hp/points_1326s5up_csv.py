#!/usr/bin/env python3
"""Table of the fifth echoing solution on 48 points (#1326): one row per D from the stage states of I1326-1326s5up.

    python3 points_1326s5up_csv.py RAW/I1326-1326s5up --csv=data/points_1326s5up.csv [--bar=1e-5]
    python3 points_1326s5up_csv.py RAW/I1326-1326s5up --check=data/points_1326s5up.csv [--mutate=bump]

A row is the stage with the most free harmonics kf of s/*/D<D>*.npz.jsonl (ladder_reduce.py's records, M 48). error is the
change of Delta from the stage before it (kf 5 to 9), a size and no bound; empty where a D has one stage. Every row holds
the high harmonics of p1 tied to the state's own quotients, so its grade is "tied tail". constraint and seconds are empty:
no ham.json was made and the walks were stopped. The exit is 1 when a row is farther than --bar from the polynomial in
1/(D-2) through the other rows (every row but the ends, which have no rows on both sides, so the check is coarse: the
misses of the four rows are 1.7e-6 and 3.2e-6), or with --check when the rebuilt rows differ from the file.
--mutate=bump adds 100 times --bar to the second row and must fail.
"""
import csv
import glob
import io
import json
import os
import sys

from mpmath import mp

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds", "kf", "grade"]


def rows(raw):
    stages = {}
    for f in sorted(glob.glob(os.path.join(raw, "s", "*", "*.npz.jsonl"))):
        if "points" in os.path.basename(f) or "_lag" in os.path.basename(f):
            continue
        with open(f) as g:
            r = json.loads([x for x in g if x.strip()][-1])
        if r["M"] == 48 and r.get("mutate", "none") == "none":
            stages.setdefault(mp.mpf(r["D"]), {})[int(r["kf"])] = mp.mpf(r["Delta"])
    out = []
    for D, by in sorted(stages.items()):
        kf = sorted(by)
        out.append(dict(D=D, Delta=by[kf[-1]], kf=kf[-1], error="" if len(kf) < 2 else f"{float(abs(by[kf[-1]] - by[kf[-2]])):.1e}"))
    return out


def out_of_line(r, bar):
    bad = []
    for i in range(1, len(r) - 1):
        near = r[:i] + r[i + 1:]
        x = [1 / (p["D"] - 2) for p in near]
        at = 1 / (r[i]["D"] - 2)
        fit = mp.fsum(p["Delta"] * mp.fprod((at - x[k]) / (x[j] - x[k]) for k in range(len(x)) if k != j) for j, p in enumerate(near))
        if abs(fit - r[i]["Delta"]) > bar:
            bad.append((mp.nstr(r[i]["D"], 17), float(r[i]["Delta"] - fit)))
    return bad


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    mp.dps = 40
    bar = mp.mpf(opt.get("bar", "1e-5"))
    r = rows(pos[0])
    if len(r) < 4:
        raise SystemExit(f"{pos[0]}: fewer than 4 rows")
    if opt.get("mutate") == "bump":
        r[1]["Delta"] += 100 * bar
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerows([COLS, *[["5", mp.nstr(p["D"], 17), mp.nstr(p["Delta"], 20), "Gundlach", "48", p["error"], "", "", str(p["kf"]),
                          "tied tail"] for p in r]])
    fail = 0
    for D, miss in out_of_line(r, bar):
        print(f"out of line: D {D} is {miss:+.1e} from the other rows")
        fail = 1
    if "csv" in opt and not fail:
        with open(opt["csv"], "w") as f:
            f.write(buf.getvalue())
    if "check" in opt:
        with open(opt["check"]) as f:
            if f.read() != buf.getvalue():
                print(f"{opt['check']} differs from the rows rebuilt from {pos[0]}")
                fail = 1
    print(f"{len(r)} rows, {'FAIL' if fail else 'PASS'}")
    return fail


if __name__ == "__main__":
    sys.exit(main())
