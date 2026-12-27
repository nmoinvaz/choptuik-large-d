#!/usr/bin/env python3
"""points_series78_csv.py: solution 7 by the series route at D 16 to 50, the rows of hp/data/points_series78.csv (#1326).

    points_series78_csv.py RAW/I1326-1326s78 --csv=hp/data/points_series78.csv [--mutate=jump|step|state]
    points_series78_csv.py RAW/I1326-1326s78 --check=hp/data/points_series78.csv [--mutate=...]

The rows are the kind `low` rows of data/nodes_seven.csv (Delta at the best M, its M step and J step) and the three points D 45.05,
42.05 and 40 at M 49, J 270 (M steps from RAW/ser7/low/m49b.log, J steps from jser.log).  A row counts when (1) its M step and its J step
are each below 1e-6, (2) the cubic in x = 1/(D - 2) through the four nearest other rows meets its Delta to 1e-3 (1e-2 at the two
ends), and (3) the largest residual of conv_v.py's equations on its state over the powers below 30 is below 1e-8 (series_low.constraint,
code that shares nothing with the solver; the states are RAW/ser7/low/states_txt/M*_J*_a*_D*.txt.gz).  error is the larger of the two
steps, which is a step and not a bound.  --check rebuilds the table and exits 1 on a failed row or on any difference
from the file outside the column constraint, which is rounding, depends on the machine and only has to be below its bar.
The controls, each of which must exit 1: jump adds 1e-2 to the middle row's Delta, step sets its J step to 2e-6, state scales a
coefficient of the state of the first row by 1 + 1e-6."""
import csv
import os
import re
import sys

import numpy as np

import series_low as SL

HEAD = SL.HEAD
HERE = os.path.dirname(os.path.abspath(__file__))
NODES = os.path.join(HERE, "data", "nodes_seven.csv")
EXTRA = ["45.05", "42.05", "40"]


def raw_rows(raw):
    low = os.path.join(raw, "ser7", "low")
    rows = []
    with open(NODES) as f:
        for r in csv.DictReader(f):
            if r["kind"] == "low":
                rows.append(dict(D=r["D"], Delta=float(r["Delta"]), M=int(r["M"]), J=int(r["J"]), a=float(r["a"]), M_step=float(r["M_step"]),
                                 J_step=float(r["J_step"]), seconds=float(r["seconds"])))
    mst = {m.group(1): float(m.group(2)) for m in re.finditer(r"M49STEP (\S+) .* step (\S+)", open(os.path.join(low, "m49b.log")).read())}
    for m in re.finditer(r"JSER (\S+) M49 J270 (\S+) J300 \S+ step (\S+) res \S+ sec (\S+)", open(os.path.join(low, "jser.log")).read()):
        if m.group(1) in EXTRA:
            rows.append(dict(D=m.group(1), Delta=float(m.group(2)), M=49, J=270, a=0.03, M_step=mst[m.group(1)], J_step=float(m.group(3)), seconds=float(m.group(4))))
    rows.sort(key=lambda r: -float(r["D"]))
    for r in rows:
        r["last"] = os.path.join(low, "states_txt", f"M{r['M']}_J{r['J']}_a{r['a']:g}_D{r['D']}.txt")
    return rows


def table(rows, mutate):
    if mutate:
        mid = rows[len(rows) // 2]
        if mutate == "jump": mid["Delta"] += 1e-2
        if mutate == "step": mid["J_step"] = 2e-6
    out, failed = [], []
    for k, r in enumerate(rows):
        x = SL.x_of(r["D"])
        others = [(SL.x_of(o["D"]), o["Delta"]) for o in rows if o is not r and abs(o["M_step"]) < 1e-6 and abs(o["J_step"]) < 1e-6]
        near = sorted(others, key=lambda o: abs(o[0] - x))[:4]
        pred = sum(v * np.prod([(x - b[0]) / (u - b[0]) for b in near if b[0] != u]) for u, v in near)
        inside = min(o[0] for o in others) < x < max(o[0] for o in others)
        cont = r["Delta"] - pred
        res = SL.constraint(r, "state" if mutate == "state" and k == 0 else "")
        bad = []
        if not (abs(r["M_step"]) < 1e-6 and abs(r["J_step"]) < 1e-6): bad.append("step")
        if not abs(cont) < (1e-3 if inside else 1e-2): bad.append("continuation")
        if not res < 1e-8: bad.append("constraint")
        print(f"D {r['D']}: Delta {r['Delta']:.12f}  M {r['M']}  M step {r['M_step']:.1e}  J step {r['J_step']:.1e}  leave-one-out {cont:+.1e}"
              f"{'' if inside else ' (end)'}  constraint {res:.1e}{'  FAILS ' + ','.join(bad) if bad else ''}", flush=True)
        if bad: failed.append((r["D"], bad))
        else:
            out.append(["7", r["D"], f"{r['Delta']:.12f}", "series", r["M"], r["J"], f"{r['a']:g}", f"{max(abs(r['M_step']), abs(r['J_step'])):.1e}",
                        f"{abs(r['J_step']):.1e}", f"{res:.1e}", f"{r['seconds']:.0f}"])
    return out, failed


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    out, failed = table(raw_rows(args[0]), kw.get("mutate", ""))
    print(f"{len(out)} rows count, {len(failed)} fail")
    code = 1 if failed else 0
    if "csv" in kw and not failed:
        with open(kw["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + [[str(c) for c in r] for r in out])
    if "check" in kw:
        with open(kw["check"], newline="") as f: have = list(csv.reader(f))
        want, k = [HEAD] + [[str(c) for c in r] for r in out], HEAD.index("constraint")
        if [r[:k] + r[k + 1:] for r in have] != [r[:k] + r[k + 1:] for r in want] or not all(float(r[k]) < 1e-8 for r in have[1:]):
            print(f"{kw['check']} differs from the rebuilt table")
            code = 1
    sys.exit(code)
