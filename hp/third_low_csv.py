#!/usr/bin/env python3
"""hp/data/third_solution_low.csv: Delta of the third echoing solution below D 45, from the end states of #1328.

    python3 third_low_csv.py RAW/I1326-third-dh610 --csv=data/third_solution_low.csv [--rt=RTCSV ...]
    python3 third_low_csv.py RAW/I1326-third-dh610 --check=data/third_solution_low.csv [--mutate=low|neighbour]

One row per converged form S solve (a run folder's direct_s.jsonl, beside its jump.log) with harmonics of p1 up to kfreeze
>= 21 freed, and per solve at M != 32 (the check of the grid). Folders whose name has `failed` are skipped. solution is 3.
D is the run's D string; Delta is the sum of the eight stored parts at 40 digits. form is S plus kfreeze (`S kf29`) or, from
RT's walk (--rt: the walk.csv of rtshoot), `RT`. M is the number of points in tau. error is the larger of the row's three
discretization changes of Delta (kc+20, ks+200, steps halved; the first-order bounds of jump's discretization line) and the
change of Delta from the next lower kfreeze solved at the same D (a size, not a bound: the next shift is smaller); blank
where a row has neither. constraint is RT's constraint at the point (blank for form S, which solves the constraint exactly).
seconds is the sum of the Newton iterations' times, one machine, threads as set by the run.

--check rebuilds the table and exits 1 when any row of OUT.csv differs, or when a form's Delta, as a cubic in 1/(D-2) through
the four nearest other rows of that form and M, is off by more than 1e-6 (the rows are 1e-9 apart at worst).
--mutate=low adds 1e-3 to one row's Delta and --mutate=neighbour adds 1e-5; each must make --check exit 1. The script needs no long double and runs on any machine.
"""
import csv
import glob
import json
import os
import sys

import mpmath as mp
import numpy as np

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds"]
LINE_TOL = 1e-6


def seconds(folder):
    t = 0.0
    p = os.path.join(folder, "jump_s.jsonl")
    if os.path.exists(p):
        for l in open(p):
            r = json.loads(l)
            t += float(r.get("s", 0.0)) if "it" in r else 0.0
    return t


def rows_s(raw):
    out = []
    for p in sorted(glob.glob(os.path.join(raw, "**", "direct_s.jsonl"), recursive=True)):
        if "failed" in p or "/pilot/" in p or "/trial_" in p:
            continue
        r = json.loads(open(p).read().strip().splitlines()[-1])
        kf = int(r["system"].split()[-1]) if r.get("system", "").startswith("kfreeze") else 0
        if "D_str" not in r or "Delta_parts" not in r or (kf < 21 and int(r["M"]) == 32):
            continue
        with mp.workdps(60):
            delta = mp.nstr(mp.fsum(mp.mpf(x) for x in r["Delta_parts"]), 40)
        d = r.get("disc") or {}
        bound = max([float(d[k]["dDelta_bound"]) for k in ("kc+20", "ks+200", "steps halved") if k in d] or [float("nan")])
        out.append(dict(D=r["D_str"], Delta=delta, kf=kf, M=int(r["M"]), disc=bound, seconds=seconds(os.path.dirname(p)),
                        F=float(r.get("F_solve", "nan"))))
    return out


def rows_rt(path):
    out = []
    for r in csv.DictReader(open(path)):
        out.append(dict(D=r["D"], Delta=r["Delta"], kf=-1, M=int(r["M"]), disc=float(r.get("err", "nan") or "nan"),
                        seconds=float(r.get("seconds", "nan") or "nan"), constraint=r.get("constraint", "")))
    return out


def build(raw, rt=()):
    rs = rows_s(raw)
    key = {}
    for r in rs:
        key.setdefault((r["D"], r["M"]), {})[r["kf"]] = r
    table = []
    for r in rs:
        lower = [k for k in key[(r["D"], r["M"])] if k < r["kf"]]
        shift = abs(mp.mpf(r["Delta"]) - mp.mpf(key[(r["D"], r["M"])][max(lower)]["Delta"])) if lower else None
        errs = [x for x in (r["disc"], float(shift) if shift is not None else None) if x is not None and x == x]
        table.append(dict(solution=3, D=r["D"], Delta=r["Delta"], form=f"S kf{r['kf']}", M=r["M"],
                          error=f"{max(errs):.3e}" if errs else "", constraint="", seconds=f"{r['seconds']:.0f}"))
    for p in rt:
        for r in rows_rt(p):
            table.append(dict(solution=3, D=r["D"], Delta=r["Delta"], form="RT", M=r["M"],
                              error=f"{r['disc']:.3e}" if r["disc"] == r["disc"] else "", constraint=r["constraint"],
                              seconds=f"{r['seconds']:.0f}"))
    table.sort(key=lambda t: (-float(t["D"]), t["form"], t["M"]))
    return table


def line_check(table):
    bad = []
    groups = {}
    for t in table:
        groups.setdefault((t["form"], t["M"]), []).append(t)
    for g, rows in groups.items():
        for i, t in enumerate(rows):
            others = sorted((o for j, o in enumerate(rows) if j != i), key=lambda o: abs(float(o["D"]) - float(t["D"])))[:4]
            if len(others) < 4:
                continue
            x = [1.0 / (float(o["D"]) - 2.0) for o in others]
            y = [float(o["Delta"]) for o in others]
            span = max(x) - min(x)
            if span > 0.25 * abs(1.0 / (float(t["D"]) - 2.0)) + 0.05:
                continue
            pred = np.polyval(np.polyfit(x, y, 3), 1.0 / (float(t["D"]) - 2.0))
            if abs(pred - float(t["Delta"])) > LINE_TOL:
                bad.append((t["D"], t["form"], t["M"], float(t["Delta"]) - float(pred)))
    return bad


def main():
    a = sys.argv[1:]
    if not a or a[0].startswith("-"):
        raise SystemExit(__doc__)
    raw, opts = a[0], dict(x.lstrip("-").split("=", 1) for x in a[1:] if "=" in x)
    rt = [x.split("=", 1)[1] for x in a[1:] if x.startswith("--rt=")]
    table = build(raw, rt)
    mut = opts.get("mutate")
    if mut == "low":
        table[len(table) // 2]["Delta"] = f"{float(table[len(table) // 2]['Delta']) + 1e-3:.30f}"
    elif mut == "neighbour":
        table[len(table) // 2]["Delta"] = f"{float(table[len(table) // 2]['Delta']) + 1e-5:.30f}"
    if "csv" in opts:
        bad = line_check(table)
        if bad:
            print("rows out of line with their neighbours:", bad)
            return 1
        with open(opts["csv"], "w", newline="") as f:
            w = csv.DictWriter(f, COLS)
            w.writeheader()
            w.writerows(table)
        print(f"wrote {len(table)} rows to {opts['csv']}")
        return 0
    if "check" in opts:
        old = list(csv.DictReader(open(opts["check"])))
        new = [{k: str(v) for k, v in t.items()} for t in table]
        bad = line_check(table)
        diff = [i for i, (o, n) in enumerate(zip(old, new)) if o != n] + ([-1] if len(old) != len(new) else [])
        if bad or diff:
            print("check failed:", "line", bad, "rows differing", diff[:10])
            return 1
        print(f"{len(table)} rows match {opts['check']}; every row is on its neighbours' cubic to {LINE_TOL:g}")
        return 0
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
