#!/usr/bin/env python3
"""The echoing solutions at one D, and what their numbers n = 1, 2, 3, ... say about the next one (#1326).

    python3 ladder_pattern.py [--at=46,74] [--k=3,4,5] [--out=data/ladder_pattern.csv]      exit 0
    python3 ladder_pattern.py --selftest [--mutate=order]                                 exit 0; with --mutate=order exit 1

Reads data/ladder_solutions.csv (solutions 3 to 7, and the first and second at some D), data/delta_all.csv (the first's Delta),
and data/second_solution_low.csv (the second's Delta and A, the first's A from D 80). At each D in --at the table has, for each
solution n, Delta, the strength A (harmonic 1 of p1 times sqrt(D - 2)) and h3/A, from the row with the most harmonics on the finest
grid. Where a solution has no row at that D but five within 12 of it on both sides, the values are the polynomial in 1/(D - 2)
through the five nearest (kind interpolated). last_step is the change of Delta at the row's last stage (two more harmonics freed), delta_error the
table's |F| times the gain.

The prediction for the next solution n + 1 is the polynomial in 1/(n + 1) through the k last solutions, evaluated at the next
(kind predicted, one row per k). The same is done for each solved n from the k solutions before it, and set beside its solved
value (kind check): that is how far the extrapolation misses one step out. The spread over k is a spread over fit choices, not
a bound, and the solved values have their own errors (the table's delta_error column).

--selftest runs the same code on a made table whose Delta, A and h3/A are cubics in 1/(n + 1): the prediction must equal the
cubic to 1e-10 for k = 4. --mutate=order exchanges the numbers 5 and 6 first, and the misfit must then exceed 1e-10 (exit 1).
"""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from dd_parts import D_exact, D_mp, total  # noqa: E402

DATA = os.path.join(HERE, "data")
NAMES = ["known", "second", "third", "fourth", "fifth", "sixth", "seventh"]
COLS = ["D", "n", "solution", "kind", "k", "Delta", "A", "h3_over_A", "Delta_solved", "A_solved", "h3_over_A_solved", "M", "released",
        "last_step", "delta_error", "source"]
REACH = 12


def read(name):
    with open(os.path.join(DATA, name), newline="") as fh:
        return list(csv.DictReader(l for l in fh if l[:1] != "#"))


def lagrange(pts, x0, k):
    """the polynomial through the k points of pts = [(x, y)] nearest x0, at x0"""
    p = sorted(pts, key=lambda t: abs(t[0] - x0))[:k]
    return mp.fsum(ya * mp.fprod((x0 - xb) / (xa - xb) for xb, _ in p if xb != xa) for xa, ya in p)


def rows_by_solution():
    """{solution: {D: (Delta, A or None, h3/A or None, M, released, source)}}"""
    out, top = {}, {}
    for r in read("ladder_solutions.csv"):
        D = float(D_exact(r, "direct"))
        key, v = (r["solution"], D), (int(r["M"]), int(r["released"]))
        if key not in top or v > top[key]:
            top[key] = v
            a = mp.mpf(r["A"])
            out.setdefault(r["solution"], {})[D] = (mp.mpf(r["Delta"]), a, mp.mpf(r["h3"]) / a, v[0], v[1],
                                                                "ladder_solutions.csv", r["step"], r["delta_error"])
    for r in read("delta_all.csv"):
        D = float(D_mp(r, r.get("kind") or "direct"))
        if 38 <= D <= 140 and D not in out.setdefault("known", {}):
            out["known"][D] = (total(r), None, None, "", "", "delta_all.csv", "", "")
    for r in read("second_solution_low.csv"):
        D = float(D_exact(r, "direct"))
        if r["A"] and 38 <= D <= 140 and D not in out.setdefault("second", {}):
            out["second"][D] = (mp.mpf(r["Delta"]), mp.mpf(r["A"]), None, r["M"], r["kfree"], "second_solution_low.csv", "", r["err"])
        if r["A_known"] and D not in out.setdefault("known", {}):
            out["known"][D] = (mp.mpf(r["Delta_known"]), mp.mpf(r["A_known"]), None, "", "", "second_solution_low.csv")
    return out


def at(rows, D):
    """(Delta, A, h3/A, M, released, source, kind) of one solution at D, or None"""
    if D in rows:
        d, a, h, m, rel, src, step, err = rows[D]
        return d, a, h, m, rel, src, step, err, "solved"
    near = sorted(rows, key=lambda t: abs(t - D))[:5]
    if len(near) < 5 or any(abs(t - D) > REACH for t in near) or not (min(near) < D < max(near)):
        return None
    x = mp.mpf(1) / (mp.mpf(D) - 2)
    out = []
    for i in (0, 1, 2):
        pts = [(1 / (mp.mpf(t) - 2), rows[t][i]) for t in near if rows[t][i] is not None]
        out.append(lagrange(pts, x, 5) if len(pts) == 5 else None)
    return out[0], out[1], out[2], "", "", "interpolated from " + ", ".join(f"{t:g}" for t in sorted(near)), "", "", "interpolated"


def predict(vals, target, k):
    """vals = {n: y}: the polynomial in 1/(n + 1) through the k solutions just below target, at target"""
    pts = [(mp.mpf(1) / (n + 1), y) for n, y in vals.items() if n < target and y is not None]
    pts = sorted(pts, key=lambda t: t[0])[:k]
    return lagrange(pts, mp.mpf(1) / (target + 1), k) if len(pts) == k else None


def table(rows, Ds, ks, mutate=""):
    """CSV rows for each D in Ds"""
    out = []
    order = {n: i for i, n in enumerate(NAMES, 1)}
    if mutate == "order":
        order["fifth"], order["sixth"] = order["sixth"], order["fifth"]
    for D in Ds:
        vals = {"Delta": {}, "A": {}, "h3_over_A": {}}
        for name in NAMES:
            r = at(rows[name], D) if name in rows else None
            n = order[name]
            if r is None:
                continue
            d, a, h, m, rel, src, step, err, kind = r
            out.append(dict(D=f"{D:g}", n=n, solution=name, kind=kind, Delta=mp.nstr(d, 16), A=mp.nstr(a, 12) if a is not None else "",
                            h3_over_A=mp.nstr(h, 8) if h is not None else "", M=m, released=rel, last_step=step, delta_error=err, source=src))
            for q, v in zip(vals, (d, a, h)):
                vals[q][n] = v
        last = max(n for n, v in vals["A"].items() if v is not None)
        for k in ks:
            for target in range(3, last + 2):
                p = {q: predict(vals[q], target, k) for q in vals}
                if any(v is None for v in p.values()):
                    continue
                solved = {q: vals[q].get(target) for q in vals}
                is_check = target <= last and solved["A"] is not None
                row = dict(D=f"{D:g}", n=target, solution=NAMES[target - 1] if target <= len(NAMES) else "", kind="check" if is_check else "predicted",
                           k=k, Delta=mp.nstr(p["Delta"], 16), A=mp.nstr(p["A"], 12), h3_over_A=mp.nstr(p["h3_over_A"], 8))
                if is_check:
                    row.update(Delta_solved=mp.nstr(solved["Delta"], 16), A_solved=mp.nstr(solved["A"], 12),
                               h3_over_A_solved=mp.nstr(solved["h3_over_A"], 8))
                out.append(row)
    return out


def show(rows):
    for r in rows:
        print(f"D {r['D']:>4} n {r['n']} {r['kind']:12s} k {r.get('k', ''):1}  Delta {r['Delta']:>14}  A {r['A']:>10}  h3/A {r['h3_over_A']:>8}"
              + (f"   solved: Delta {r['Delta_solved']} A {r['A_solved']}" if r.get("Delta_solved") else ""))


def selftest(mutate):
    """a made table: every quantity a cubic in 1/(n + 1)"""
    mp.mp.dps = 30
    f = {"Delta": lambda x: 1 + 2 * x - 3 * x * x + 5 * x ** 3, "A": lambda x: 9 - 20 * x + 7 * x * x - 4 * x ** 3,
         "h3_over_A": lambda x: 0.3 - x + 2 * x * x - x ** 3}
    rows = {}
    for n in range(1, 8):
        x = mp.mpf(1) / (n + 1)
        rows[NAMES[n - 1]] = {74.0: (mp.mpf(f["Delta"](x)), mp.mpf(f["A"](x)), mp.mpf(f["h3_over_A"](x)), 32, 5, "made", "", "")}
    got = table(rows, [74.0], [4], mutate)
    worst = 0
    for r in got:
        n = r["n"]
        if r["kind"] == "check" and n >= 5:
            x = mp.mpf(1) / (n + 1)
            worst = max(worst, abs(mp.mpf(r["Delta"]) - f["Delta"](x)), abs(mp.mpf(r["A"]) - f["A"](x)))
    print(f"selftest{' --mutate=' + mutate if mutate else ''}: the largest miss of the cubic is {mp.nstr(worst, 3)}")
    return 0 if worst < 1e-10 else 1


def main(argv):
    o = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    mp.mp.dps = 30
    if "selftest" in o:
        return selftest(o.get("mutate", ""))
    Ds = [float(v) for v in o.get("at", "46,74").split(",")]
    ks = [int(v) for v in o.get("k", "3,4,5").split(",")]
    rows = table(rows_by_solution(), Ds, ks, o.get("mutate", ""))
    show(rows)
    out = o.get("out", os.path.join(DATA, "ladder_pattern.csv"))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
