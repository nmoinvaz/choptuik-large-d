#!/usr/bin/env python3
"""highlow_points.py: the finite-D points of a high solution from the walk.csv files of the series walk, and their periods against both predictions.

    highlow_points.py SOLUTION WALK.csv ... --D=D,D... --points=OUT.csv --compare=OUT2.csv --e010=DIR [--machine=NAME]
    highlow_points.py --harmonics=OUT3.csv WALK.csv ...
    highlow_points.py --selftest [--mutate=bar|rate]

A point is Delta at one D from the solve of the most harmonics M, then the most terms J.  M_step is its change from the next smaller M at the longest
J both have.  N_step is the change from the next shorter series at the largest M solved at two J.  Its status is "counts" (both steps, each below
1e-6), "J step only" or "M step only" (one step, below 1e-6), "fails" (a step of 1e-6 or more) or "unchecked".  Only points that count go to OUT.csv,
where the column N holds J; error is the largest step, at least the last digit kept, 1e-12.  --selftest classifies planted solves; with --mutate=bar
the bar is 1e-3 and it must exit 1.
OUT3.csv holds every change of Delta between two harmonic counts of one solution at one D, at the longest J both have (at two J only where no J is
shared).  Where two changes of equal width follow each other, M_counts_at is the M at which a change of that width falls below 1e-6 if the changes keep
shrinking by the same factor: an extrapolation, not a solve.  --mutate=rate halves that factor's logarithm and must exit 1.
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


def walks(paths):
    out = []
    for p in paths:
        with open(p) as f:
            out += list(csv.DictReader(f, fieldnames="solution,D,Delta,M,J,a,decades,steps,seconds".split(",")))
    return out


def counts_at(M, first, last, width, bar=1e-6, mutate=False):
    """the M whose change from M - width is below bar, from the changes first and last, the last ending at M; None if they do not shrink"""
    q = abs(last / first)
    if mutate: q = math.sqrt(q)
    if abs(last) < bar: return M
    if not q < 1: return None
    n = 0
    while abs(last) * q**n >= bar: n += 1
    return M + n * width


def harmonics(rows, mutate=False):
    """the changes with M, per solution and D"""
    v = {}
    for r in rows:
        v.setdefault((int(r["solution"]), float(r["D"])), {})[int(r["M"]), int(r["J"])] = r
    out = []
    for (k, D), s in sorted(v.items(), key=lambda t: (t[0][0], -t[0][1])):
        pairs = {}
        for J in sorted({j for _, j in s}):
            ms = sorted(m for m, j in s if j == J)
            for a, b in zip(ms, ms[1:]):
                pairs[a, b] = (J, J)
        if not pairs:
            ms = sorted({m for m, _ in s})
            for a, b in zip(ms, ms[1:]):
                pairs[a, b] = (max(j for m, j in s if m == a), max(j for m, j in s if m == b))
        moves = {}
        for (a, b), (Ja, Jb) in sorted(pairs.items()):
            lo, hi = s[a, Ja], s[b, Jb]
            move = float(hi["Delta"]) - float(lo["Delta"])
            M_counts = None
            prev = moves.get(a)
            if prev and Ja == Jb and prev[1] == b - a: M_counts = counts_at(b, prev[0], move, b - a, mutate=mutate)
            if Ja == Jb: moves[b] = move, b - a
            out.append(dict(solution=k, D=lo["D"], x=f"{k / (D - 2):.4f}", M_from=a, M_to=b, J_from=Ja, J_to=Jb, Delta_from=lo["Delta"],
                            Delta_to=hi["Delta"], move=f"{move:+.1e}", M_counts_at=M_counts or ""))
    return out


def selftest(bar, rate):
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
    planted = [solve(M, 1300, 2.0 - d) | dict(solution=15, D="48") for M, d in ((57, 2.2e-3), (69, 2e-4), (81, 0.0))]
    got = harmonics(planted, rate)[-1]["M_counts_at"]
    bad += got != 117
    print(f"{'ok  ' if got == 117 else 'FAIL'} planted changes shrinking tenfold per 12 harmonics, counts at 117: {got}")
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
    if "selftest" in kw: return selftest(1e-3 if kw.get("mutate") == "bar" else 1e-6, kw.get("mutate") == "rate")
    if "harmonics" in kw:
        out = harmonics(walks(a))
        with open(kw["harmonics"], "w", newline="") as f:
            w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(out)
        print(f"{len(out)} changes with M -> {kw['harmonics']}")
        return 0
    k = int(a[0])
    solves = walks(a[1:])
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
