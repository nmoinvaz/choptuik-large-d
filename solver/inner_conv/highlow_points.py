#!/usr/bin/env python3
"""highlow_points.py: the finite-D points of a high solution from the walk.csv files of the series walk, and their periods against both predictions.

    highlow_points.py SOLUTION WALK.csv ... --D=D,D... --points=OUT.csv --compare=OUT2.csv --e010=DIR [--machine=NAME]
    highlow_points.py --selftest [--mutate=bar]

A point is Delta at one D from the solve of the most harmonics M, then the most terms J.  M_step is its change from the next smaller M at the longest
J both have.  N_step is the change from the next shorter series at the largest M solved at two J.  Its status is "counts" (both steps, each below
1e-6), "J step only" or "M step only" (one step, below 1e-6), "fails" (a step of 1e-6 or more) or "unchecked".  Only points that count go to OUT.csv,
where the column N holds J; error is the largest step, at least the last digit kept, 1e-12.  --selftest classifies planted solves; with --mutate=bar
the bar is 1e-3 and it must exit 1.
OUT2.csv sets every point, whatever its status, against limit_next.py's law and the formula E010 (branch wip/i1326-allform, extracted into DIR by
`git archive origin/wip/i1326-allform solver hp/data`), and the steepness -d ln Delta / d ln(D - 2) between neighbors against 1/2 + d ln F / d ln x of
data/limit_curve.csv at the geometric mean of the two x = k/(D - 2).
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


def point(rows, bar=1e-6):
    """the point of the solves at one D, with its steps and status"""
    v = {(int(r["M"]), int(r["J"])): r for r in rows}
    d = lambda m, j: float(v[m, j]["Delta"])
    M, J = max(v)
    M_step = N_step = None
    lower = [m for m, _ in v if m < M]
    if lower:
        m = max(lower)
        both = [j for n, j in v if n == M and (m, j) in v]
        if both: M_step = d(M, max(both)) - d(m, max(both))
    for m in sorted({m for m, _ in v}, reverse=True):
        js = sorted(j for n, j in v if n == m)
        if len(js) > 1:
            N_step = d(m, js[-1]) - d(m, js[-2])
            break
    steps = [s for s in (M_step, N_step) if s is not None]
    if not steps: status = "unchecked"
    elif max(map(abs, steps)) >= bar: status = "fails"
    elif M_step is None: status = "J step only"
    elif N_step is None: status = "M step only"
    else: status = "counts"
    return dict(best=v[M, J], M_step=M_step, N_step=N_step, steps=steps, status=status)


def selftest(bar):
    solve = lambda M, J, d: dict(M=M, J=J, Delta=d)
    cases = [("counts", [solve(57, 1300, 2.0), solve(57, 1700, 2.0 + 1e-8), solve(69, 1700, 2.0 + 2e-8)]),
             ("J step only", [solve(57, 1300, 2.0), solve(57, 1700, 2.0 + 1e-8)]),
             ("M step only", [solve(57, 1300, 2.0), solve(69, 1300, 2.0 + 1e-8)]),
             ("fails", [solve(57, 1300, 2.0), solve(57, 1700, 2.0), solve(69, 1300, 2.0 + 9e-5)]),
             ("unchecked", [solve(57, 1300, 2.0)])]
    bad = 0
    for want, rows in cases:
        got = point(rows, bar)["status"]
        bad += got != want
        print(f"{'ok  ' if got == want else 'FAIL'} planted {want}: {got}")
    return int(bad > 0)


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
    if "selftest" in kw: return selftest(1e-3 if kw.get("mutate") == "bar" else 1e-6)
    k = int(a[0])
    solves = []
    for p in a[1:]:
        with open(p) as f:
            solves += list(csv.DictReader(f, fieldnames="solution,D,Delta,M,J,a,decades,steps,seconds".split(",")))
    points, out = [], []
    for D in sorted(kw["D"].split(","), key=float, reverse=True):
        rows = [r for r in solves if int(r["solution"]) == k and r["D"] == D]
        if not rows: sys.exit(f"no solve of solution {k} at D {D}")
        p = point(rows)
        b = p["best"]
        sign = lambda v: "" if v is None else f"{v:+.1e}"
        points.append(dict(D=D, Delta=b["Delta"], M=b["M"], J=b["J"], M_step=sign(p["M_step"]), N_step=sign(p["N_step"]), status=p["status"]))
        print(f"solution {k} D {D}: Delta {b['Delta']} M {b['M']} J {b['J']}  M_step {sign(p['M_step']) or '-'}  N_step {sign(p['N_step']) or '-'}  {p['status']}")
        if p["status"] != "counts": continue
        row = dict.fromkeys(HEAD, "")
        row.update(solution=k, D=D, Delta=b["Delta"], error=f"{max(1e-12, *map(abs, p['steps'])):.1e}", M=b["M"], N=b["J"], M_step=sign(p["M_step"]),
                   N_step=sign(p["N_step"]), shape=f"series a{b['a']}", seconds=b["seconds"], seconds_all=sum(int(r["seconds"]) for r in rows),
                   machine=kw.get("machine", "mm5"), missing="series solve: N is J; no start test, returns or residual")
        out.append(row)
    with open(kw["points"], "w", newline="") as f:
        w = csv.DictWriter(f, HEAD, lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    law = limit_next.periods(k, [float(r["D"]) for r in points])
    with open(kw["compare"], "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("solution,D,x,Delta,M,J,M_step,N_step,status,law,law_off_percent,E010,E010_off_percent,D_to,steepness,law_steepness,E010_steepness,"
                    "limit_curve_steepness").split(","))
        prev = None
        for r in points:
            D, d = float(r["D"]), float(r["Delta"])
            A, B = law[D], e010(kw["e010"], k, r["D"])
            step = [""] * 5
            if prev:
                D0, d0, A0, B0 = prev
                slope = lambda hi, lo: f"{-math.log(lo / hi) / math.log((D - 2) / (D0 - 2)):.4f}"
                step = [f"{D0:g}", slope(d0, d), slope(A0, A), slope(B0, B), f"{limit_steepness(k / math.sqrt((D - 2) * (D0 - 2))):.4f}"]
            w.writerow([k, r["D"], f"{k / (D - 2):.4f}", r["Delta"], r["M"], r["J"], r["M_step"], r["N_step"], r["status"], f"{A:.5f}",
                        f"{100 * (A / d - 1):+.4f}", f"{B:.6f}", f"{100 * (B / d - 1):+.4f}", *step])
            prev = D, d, A, B
    print(f"{len(out)} of {len(points)} points count -> {kw['points']}, {kw['compare']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
