#!/usr/bin/env python3
"""highlow_points.py: the finite-D points of a high solution from the walk.csv files of the series walk, and their periods against both predictions.

    highlow_points.py SOLUTION WALK.csv ... --D=D,D... --points=OUT.csv --compare=OUT2.csv --e010=DIR [--machine=NAME] [--mutate=step]

A point is Delta at one D from the solve of the most harmonics M = M0 (the smallest M there) and the most terms J.  N_step is the change from the next
shorter series at M0 (error is the largest step, at least the last digit kept, 1e-12), M_step the change from the next M at that J or, failing that, at the longest J below it.  It is accepted when it has a step and every
step it has is below 1e-6; a refused point is left out and the exit code is 1.  In OUT.csv the column N holds J.
OUT2.csv sets each point against limit_next.py's law and the formula E010 (branch wip/i1326-allform, extracted into DIR by
`git archive origin/wip/i1326-allform solver hp/data`), and the steepness -d ln Delta / d ln(D - 2) between neighbors against 1/2 + d ln F / d ln x of
data/limit_curve.csv at the geometric mean of the two x = k/(D - 2).  --mutate=step adds 2e-6 to every shorter or smaller solve and must exit 1.
"""
import csv
import math
import os
import subprocess
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

import limit_next

HEAD = ("solution,D,Delta,error,M,N,M_step,N_step,start_off,uend,u0,shape,cone_min,cone_max,seconds,seconds_all,GB,machine,utc,residual,floor,returns,"
        "back_off,back_error,map_step,table_step,cone_tail,weakest,tail_ratio,missing").split(",")
HERE = os.path.dirname(os.path.abspath(__file__))


def point(rows, shift):
    """the point of the solves at one D, or None when it has no step"""
    M0 = min(int(r["M"]) for r in rows)
    at = lambda M: sorted((r for r in rows if int(r["M"]) == M), key=lambda r: int(r["J"]))
    best = at(M0)[-1]
    J, d = int(best["J"]), float(best["Delta"])
    shorter = [r for r in at(M0) if int(r["J"]) < J]
    N_step = d - (float(shorter[-1]["Delta"]) + shift) if shorter else None
    more = sorted((r for r in rows if int(r["M"]) > M0 and int(r["J"]) <= J), key=lambda r: (int(r["J"]), int(r["M"])))
    M_step = None
    if more:
        other = more[-1]
        same = [r for r in at(M0) if int(r["J"]) == int(other["J"])]
        if same: M_step = float(other["Delta"]) + shift - float(same[-1]["Delta"])
    steps = [v for v in (M_step, N_step) if v is not None]
    return dict(best=best, M_step=M_step, N_step=N_step, ok=bool(steps) and max(map(abs, steps)) < 1e-6, steps=steps)


def e010(tree, k, D):
    r = subprocess.run([sys.executable, os.path.join(tree, "solver", "newmath", "period_every.py"), str(k), D, "E010"], capture_output=True, text=True, check=True)
    return float(r.stdout.split()[0])


def limit_steepness(x):
    with open(os.path.join(HERE, "data", "limit_curve.csv")) as f: q = list(csv.DictReader(f))
    lx, lF = (np.log([float(r[c]) for r in q]) for c in ("k_over_n", "F"))
    order = np.argsort(lx)
    return 0.5 + float(PchipInterpolator(lx[order], lF[order]).derivative()(math.log(x)))


def main(argv):
    a = [v for v in argv if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in argv if v.startswith("--"))
    k, shift = int(a[0]), 2e-6 if kw.get("mutate") == "step" else 0.0
    solves = []
    for p in a[1:]:
        with open(p) as f:
            solves += list(csv.DictReader(f, fieldnames="solution,D,Delta,M,J,a,decades,steps,seconds".split(",")))
    out, refused = [], []
    for D in sorted(kw["D"].split(","), key=float, reverse=True):
        rows = [r for r in solves if int(r["solution"]) == k and r["D"] == D]
        p = point(rows, shift) if rows else None
        if p is None or not p["ok"]:
            refused.append(D)
            print(f"refused: solution {k} D {D}: {len(rows)} solves, steps {[f'{v:+.1e}' for v in p['steps']] if p else []}")
            continue
        b = p["best"]
        sign = lambda v: "" if v is None else f"{v:+.1e}"
        row = dict.fromkeys(HEAD, "")
        row.update(solution=k, D=D, Delta=b["Delta"], error=f"{max(1e-12, *map(abs, p['steps'])):.1e}", M=b["M"], N=b["J"], M_step=sign(p["M_step"]),
                   N_step=sign(p["N_step"]), shape=f"series a{b['a']}", seconds=b["seconds"], seconds_all=sum(int(r["seconds"]) for r in rows),
                   machine=kw.get("machine", "mm5"), missing="series solve: N is J; no start test, returns or residual")
        out.append(row)
    if shift:
        print(f"{'ok  ' if refused else 'FAIL'} planted step: {len(refused)} of {len(refused) + len(out)} points refused")
        return 1 if refused else 0
    with open(kw["points"], "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    law = limit_next.periods(k, [float(r["D"]) for r in out])
    with open(kw["compare"], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("solution,D,x,Delta,law,law_off_percent,E010,E010_off_percent,D_to,steepness,law_steepness,E010_steepness,limit_curve_steepness".split(","))
        prev = None
        for r in out:
            D, d = float(r["D"]), float(r["Delta"])
            A, B = law[D], e010(kw["e010"], k, r["D"])
            step = [""] * 5
            if prev:
                D0, d0, A0, B0 = prev
                slope = lambda hi, lo: f"{-math.log(lo / hi) / math.log((D - 2) / (D0 - 2)):.4f}"
                step = [f"{D0:g}", slope(d0, d), slope(A0, A), slope(B0, B), f"{limit_steepness(k / math.sqrt((D - 2) * (D0 - 2))):.4f}"]
            w.writerow([k, r["D"], f"{k / (D - 2):.4f}", r["Delta"], f"{A:.5f}", f"{100 * (A / d - 1):+.4f}", f"{B:.6f}", f"{100 * (B / d - 1):+.4f}", *step])
            prev = D, d, A, B
    print(f"{len(out)} points accepted, {len(refused)} refused -> {kw['points']}, {kw['compare']}")
    return 1 if refused else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
