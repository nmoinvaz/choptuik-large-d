#!/usr/bin/env python3
"""hp/data/third_solution_low.csv: Delta of the third echoing solution below D 45, from the end states of #1328.

    python3 third_low_csv.py RAW/I1326-third-dh610 --csv=data/third_solution_low.csv
    python3 third_low_csv.py RAW/I1326-third-dh610 --check=data/third_solution_low.csv [--mutate=low|neighbour|m64]

One row per converged form S solve (a run folder's direct_s.jsonl, beside its jump.log) with harmonics of p1 up to kfreeze
>= 21 freed, and per full solve at M != 32 (the check of the grid; of two with the same D and M the one with the larger ks). Folders whose name has `failed` are skipped. solution is 3.
D is the run's D string; Delta is the sum of the eight stored parts at 40 digits. form is S plus kfreeze (`S kf29`) or `S full` (every harmonic freed) or, from
RT's walk (the last finished stage of each raw/rt/D*.log), `RT`. M is the number of points in tau. error is the largest of: the row's
three discretization changes of Delta (kc+20, ks+200, steps halved); the change from the next lower kfreeze at the same D; the
distance to every other solve at the same D; and the same number at the nearest D at or below where form S was solved on 48 points, or at the lowest such D for a row below it.
The last is needed because an RT solve starts from the 32-point form S state of its D and keeps part of it: at D 27.1407 the
two agree to 4e-12, while 48 points move form S by 3e-9 at D 24.1407 and 1.6e-7 at D 19.6407. These are sizes, not bounds.
constraint is RT's constraint at the point (blank for form S, which solves the constraint exactly).
seconds is the sum of the Newton iterations' times, one machine, threads as set by the run.

--check rebuilds the table and exits 1 when any row of OUT.csv differs, or when a form's Delta, as a quartic in 1/(D-2) through
the five nearest other rows of that form and M, is off by more than 1e-6 plus the row's own error plus its neighbours' errors weighted by the quartic's Lagrange weights (the RT rows 1 apart in D are within 4e-8 of it); a row whose five nearest rows are over 2.5 apart in D is not checked this way (the M 64 rows are 1 to 3 apart). An RT M 64 row must lie within 1e-5 of the M 48 row at the same D (the change grows from 2e-13 at D 25 to 2e-6 at D 15; a sanity bound, not an error bar).
--mutate=low adds 1e-3 to one row's Delta, --mutate=neighbour 1e-5, and --mutate=m64 1e-4 to an RT M 64 row; each must make --check exit 1. The script needs no long double and runs on any machine.
"""
import csv
import glob
import json
import os
import re
import sys

import mpmath as mp
import numpy as np

COLS = ["solution", "D", "Delta", "form", "M", "error", "constraint", "seconds"]
LINE_TOL = 1e-6
RT_BAR = 1e-4
NB = 5
MAXGAP = 2.5
M64_BAR = 1e-5


def seconds(folder):
    t = 0.0
    p = os.path.join(folder, "jump_s.jsonl")
    if os.path.exists(p):
        for l in open(p):
            r = json.loads(l)
            t += float(r.get("s", 0.0)) if "it" in r else 0.0
    return t


def rows_s(raw, full32=False):
    out = []
    for p in sorted(glob.glob(os.path.join(raw, "**", "direct_s.jsonl"), recursive=True)):
        if "failed" in p or "/pilot/" in p or "/trial_" in p:
            continue
        r = json.loads(open(p).read().strip().splitlines()[-1])
        kf = int(r["system"].split()[-1]) if r.get("system", "").startswith("kfreeze") else 0
        if "D_str" not in r or "Delta_parts" not in r or (kf < 21 and int(r["M"]) == 32 and not (full32 and kf == 0)):
            continue
        with mp.workdps(60):
            delta = mp.nstr(mp.fsum(mp.mpf(x) for x in r["Delta_parts"]), 40)
        d = r.get("disc") or {}
        bound = max([float(d[k]["dDelta_bound"]) for k in ("kc+20", "ks+200", "steps halved") if k in d] or [float("nan")])
        out.append(dict(D=r["D_str"], Delta=delta, kf=kf, M=int(r["M"]), ks=int(r.get("ks", 0)), disc=bound, seconds=seconds(os.path.dirname(p)),
                        F=float(r.get("F_solve", "nan"))))
    best = {}
    for r in out:
        k = (r["D"], r["M"], r["kf"])
        if k not in best or r["ks"] > best[k]["ks"]:
            best[k] = r
    return list(best.values())


STAGE = re.compile(r"^stage (\S+) done: D (\S+) M (\d+), (\d+) left out, \|F\| (\S+); Delta (\S+); constraint (\S+),")


def rows_rt(raw):
    out = []
    for p in sorted(glob.glob(os.path.join(raw, "rt", "D*.log")) + glob.glob(os.path.join(raw, "rt_m64", "D*.log")) + glob.glob(os.path.join(raw, "rt_m96", "D*.log"))):
        if not re.fullmatch(r"D[0-9.]+\.log", os.path.basename(p)):
            continue
        lines = open(p).read().splitlines()
        st = [m for m in (STAGE.match(l) for l in lines) if m]
        if not st:
            continue
        m = st[-1]
        if float(m.group(7)) > RT_BAR:
            continue
        t = [float(x) for l in lines for x in re.findall(r"([0-9.]+) s$", l)]
        out.append(dict(D=m.group(2), Delta=m.group(6), kf=-1, M=int(m.group(3)), disc=float("nan"), seconds=max(t, default=0.0),
                        constraint=m.group(7), left=int(m.group(4))))
    return out


def build(raw):
    rs = rows_s(raw)
    key = {}
    for r in rs:
        key.setdefault((r["D"], r["M"]), {})[r["kf"]] = r
    table = []
    for r in rs:
        lower = [k for k in key[(r["D"], r["M"])] if k < r["kf"]]
        shift = abs(mp.mpf(r["Delta"]) - mp.mpf(key[(r["D"], r["M"])][max(lower)]["Delta"])) if lower else None
        errs = [x for x in (r["disc"], float(shift) if shift is not None else None) if x is not None and x == x]
        table.append(dict(solution=3, D=r["D"], Delta=r["Delta"], form=f"S kf{r['kf']}" if r["kf"] else "S full", M=r["M"],
                          error=f"{max(errs):.3e}" if errs else "", constraint="", seconds=f"{r['seconds']:.0f}"))
    rt = rows_rt(raw)
    for r in rt:
        other = [abs(mp.mpf(r["Delta"]) - mp.mpf(o["Delta"])) for o in rt if o["D"] == r["D"] and o["M"] != r["M"]]
        table.append(dict(solution=3, D=r["D"], Delta=r["Delta"], form="RT", M=r["M"],
                          error=f"{float(max(other)):.3e}" if other else "", constraint=r["constraint"], seconds=f"{r['seconds']:.0f}"))
    solves = [(r["D"], (r["M"], 0, r["kf"]), r["Delta"]) for r in rows_s(raw, full32=True)] + [(r["D"], (r["M"], 1, 0), r["Delta"]) for r in rt]
    for t in table:
        own = (t["M"], int(t["form"] == "RT"), int(t["form"].split("kf")[1]) if "kf" in t["form"] else 0)
        cand = [o for o in solves if o[0] == t["D"] and o[1] != own]
        if cand:
            gap = max(float(abs(mp.mpf(t["Delta"]) - mp.mpf(o[2]))) for o in cand)
            t["error"] = f"{max(gap, float(t['error']) if t['error'] else 0.0):.3e}"
    checked = sorted((float(t["D"]), float(t["error"])) for t in table if t["form"].startswith("S") and t["M"] >= 48)
    for t in table:
        near = [e for d, e in checked if d <= float(t["D"])][-1:] or [e for _, e in checked[:1]]
        if near:
            t["error"] = f"{max(near[0], float(t['error'] or 0.0)):.3e}"
    table.sort(key=lambda t: (-float(t["D"]), t["form"], t["M"]))
    return table


def line_check(table):
    bad = []
    groups = {}
    for t in table:
        groups.setdefault((t["form"], t["M"]), []).append(t)
    for g, rows in groups.items():
        for i, t in enumerate(rows):
            others = sorted((o for j, o in enumerate(rows) if j != i), key=lambda o: abs(float(o["D"]) - float(t["D"])))[:NB]
            if len(others) < NB:
                continue
            x = [1.0 / (float(o["D"]) - 2.0) for o in others]
            y = [float(o["Delta"]) for o in others]
            if max(abs(float(o["D"]) - float(t["D"])) for o in others) > MAXGAP:
                continue
            span = max(x) - min(x)
            if span > 0.25 * abs(1.0 / (float(t["D"]) - 2.0)) + 0.05:
                continue
            x0 = 1.0 / (float(t["D"]) - 2.0)
            pred = np.polyval(np.polyfit(x, y, NB - 1), x0)
            w = [np.prod([(x0 - x[m]) / (x[k] - x[m]) for m in range(NB) if m != k]) for k in range(NB)]
            tol = LINE_TOL + float(t["error"] or 0.0) + sum(abs(w[k]) * float(o["error"] or 0.0) for k, o in enumerate(others))
            if abs(pred - float(t["Delta"])) > tol:
                bad.append((t["D"], t["form"], t["M"], float(t["Delta"]) - float(pred)))
    for t in table:
        if t["form"] == "RT" and t["M"] == 64:
            m48 = [o for o in table if o["form"] == "RT" and o["M"] == 48 and o["D"] == t["D"]]
            if m48 and abs(float(t["Delta"]) - float(m48[0]["Delta"])) > M64_BAR:
                bad.append((t["D"], "RT M64 against M48", float(t["Delta"]) - float(m48[0]["Delta"])))
    return bad


def main():
    a = sys.argv[1:]
    if not a or a[0].startswith("-"):
        raise SystemExit(__doc__)
    raw, opts = a[0], dict(x.lstrip("-").split("=", 1) for x in a[1:] if "=" in x)
    table = build(raw)
    mut = opts.get("mutate")
    if mut == "low":
        table[len(table) // 2]["Delta"] = f"{float(table[len(table) // 2]['Delta']) + 1e-3:.30f}"
    elif mut == "neighbour":
        table[len(table) // 2]["Delta"] = f"{float(table[len(table) // 2]['Delta']) + 1e-5:.30f}"
    elif mut == "m64":
        t = next(t for t in table if t["form"] == "RT" and t["M"] == 64)
        t["Delta"] = f"{float(t['Delta']) + 1e-4:.30f}"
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
        print(f"{len(table)} rows match {opts['check']}; every row is on its neighbours' quartic to {LINE_TOL:g} plus the errors")
        return 0
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
