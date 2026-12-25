#!/usr/bin/env python3
"""The echoing solutions at one D, and what their numbers n = 1, 2, 3, ... say about the next one (#1326).

    python3 ladder_pattern.py [--at=46,74] [--k=3,4,5] [--out=data/ladder_pattern.csv]      exit 0
    python3 ladder_pattern.py --selftest [--mutate=order]                                 exit 0; with --mutate=order exit 1
    python3 ladder_pattern.py smooth [--k=4] [--tol=1e-6] [--require=third] [--mutate=bump]   data/ladder_smooth.csv
    python3 ladder_pattern.py compare                                                     data/ladder_compare.csv
    python3 ladder_pattern.py null [--mutate=shift]                                       data/ladder_null.csv; exit 0; with --mutate=shift 1

Reads data/ladder_solutions.csv (solutions 3 to 7, and the first and second at some D), data/delta_all.csv (the first's Delta),
and data/second_solution_low.csv (the second's Delta and A, the first's A from D 80). At each D in --at the table has, for each
solution n, Delta, the strength A (harmonic 1 of p1 times sqrt(D - 2)) and h3/A, from the row with the most harmonics on the finest
grid. Where a solution has no row at that D but five within 12 of it on both sides, the values are the polynomial in 1/(D - 2)
through the five nearest (kind interpolated). dDelta and dA are the changes from the solution n - 1 at the same D. last_step is the change of Delta at the row's last stage (two more harmonics freed), delta_error the
table's |F| times the gain.

The prediction for the next solution n + 1 is the polynomial in 1/(n + 1) through the k last solutions, evaluated at the next
(kind predicted, one row per k). The same is done for each solved n from the k solutions before it, and set beside its solved
value (kind check): that is how far the extrapolation misses one step out. The spread over k is a spread over fit choices, not
a bound, and the solved values have their own errors (the table's delta_error column).

smooth leaves each interior D of a solution out and predicts its Delta from the k nearest others (polynomial in 1/(D - 2)), from the
rows of ladder_solutions.csv with the most harmonics. A misfit that alternates in sign from row to row means the rows are on different
truncations. Exit 1 when a solution of --require has a misfit above --tol; --mutate=bump adds 1e-3 to the third solution at D 54 first,
and must fail. compare sets those rows beside the rows of solutions_all_D.csv for the same solution and D (kept for the own-tail
solves and the finer grids) where the two differ in M or in value: it is a table, it decides nothing.

null is the ladder's own control: its solves of the first solution (D 46 and 52 in ladder_solutions.csv) against the polynomial in 1/(D - 2)
through the 6 nearest rows of delta_all.csv (err below 1e-12). The difference must be within the row's delta_error (exit 1 if not);
--mutate=shift moves the ladder's values by 1e-9 and must fail.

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
NAMES = ["known", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth", "eleventh"]
COLS = ["D", "n", "solution", "kind", "k", "Delta", "A", "h3_over_A", "Delta_solved", "A_solved", "h3_over_A_solved", "M", "released",
        "dDelta", "dA", "last_step", "delta_error", "source"]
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
        for r in out:
            if r["D"] == f"{D:g}" and r["kind"] in ("solved", "interpolated") and r["n"] - 1 in vals["Delta"]:
                r["dDelta"] = mp.nstr(vals["Delta"][r["n"]] - vals["Delta"][r["n"] - 1], 6)
                if vals["A"].get(r["n"]) is not None and vals["A"].get(r["n"] - 1) is not None:
                    r["dA"] = mp.nstr(vals["A"][r["n"]] - vals["A"][r["n"] - 1], 6)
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


def out_path(o, name):
    """--out, or the CSV of data/, which a --mutate run does not write"""
    return o.get("out") or (os.devnull if o.get("mutate") else os.path.join(DATA, name))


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


def best_rows():
    """{(solution, D): (M, released, row)} of ladder_solutions.csv, the most harmonics on the finest grid"""
    top = {}
    for r in read("ladder_solutions.csv"):
        k, v = (r["solution"], float(D_exact(r, "direct"))), (int(r["M"]), int(r["released"]))
        if k not in top or v > top[k][0]:
            top[k] = v, r
    return top


def smooth(o):
    k, tol, need = int(o.get("k", 4)), float(o.get("tol", "1e-6")), o.get("require", "third").split(",")
    top = best_rows()
    if o.get("mutate") == "bump":
        v, r = top[("third", 54.0)]
        top[("third", 54.0)] = v, dict(r, Delta=str(mp.mpf(r["Delta"]) + mp.mpf("1e-3")))
    rows, worst = [], {}
    for s in ("third", "fourth", "fifth", "sixth", "seventh"):
        pts = sorted((D, mp.mpf(r["Delta"]), v, r) for (n, D), (v, r) in top.items() if n == s)
        for i in range(1, len(pts) - 1):
            D, d, v, r = pts[i]
            pred = lagrange([(1 / (mp.mpf(t[0]) - 2), t[1]) for j, t in enumerate(pts) if j != i], 1 / (mp.mpf(D) - 2), k)
            miss = pred - d
            worst[s] = max(worst.get(s, 0), abs(miss))
            rows.append(dict(solution=s, D=f"{D:g}", M=v[0], released=v[1], Delta=mp.nstr(d, 16), misfit=mp.nstr(miss, 3), last_step=r["step"]))
    with open(out_path(o, "ladder_smooth.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["solution", "D", "M", "released", "Delta", "misfit", "last_step"], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for s, m in worst.items():
        print(f"{s:8s} largest misfit {mp.nstr(m, 3)}  {'within' if m <= tol else 'above'} {tol:g}")
    return 1 if any(worst.get(s, 0) > tol for s in need) else 0


def compare(o):
    top = best_rows()
    with open(os.path.join(DATA, "solutions_all_D.csv"), newline="") as fh:
        table = {}
        for r in csv.DictReader(fh):
            if (r["best"] == "1" or r["grade"] == "not resolved") and r["method"] != "series" and r["D"] != "inf":
                table[(NAMES[int(r["solution"]) - 1], float(D_exact(r, "direct")))] = r
    rows = []
    for (s, D), (v, r) in sorted(top.items(), key=lambda t: (NAMES.index(t[0][0]), t[0][1])):
        t = table.get((s, D))
        if s in ("known", "second") or t is None:
            continue
        diff = mp.mpf(r["Delta"]) - mp.mpf(t["Delta"])
        if t["M"] != str(v[0]) or abs(diff) > 1e-12:
            rows.append(dict(solution=s, D=f"{D:g}", ladder_M=v[0], ladder_released=v[1], ladder_Delta=mp.nstr(mp.mpf(r["Delta"]), 14),
                             table_M=t["M"], table_method=t["method"], table_Delta=mp.nstr(mp.mpf(t["Delta"]), 14),
                             ladder_minus_table=mp.nstr(diff, 3), table_source=t["source"][:60]))
    cols = ["solution", "D", "ladder_M", "ladder_released", "ladder_Delta", "table_M", "table_method", "table_Delta", "ladder_minus_table",
            "table_source"]
    with open(out_path(o, "ladder_compare.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"{r['solution']:8s} D {r['D']:>5}  ladder M {r['ladder_M']} rel {r['ladder_released']:>2} {r['ladder_Delta']}   table M {r['table_M']:>8}"
              f" {r['table_Delta']}   difference {r['ladder_minus_table']}")
    return 0


def null(o):
    pts = []
    for r in read("delta_all.csv"):
        D = D_mp(r, r.get("kind") or "direct")
        if 40 < D < 58 and r.get("err") and float(r["err"]) < 1e-12:
            pts.append((1 / (D - 2), total(r)))
    shift = mp.mpf("1e-9") if o.get("mutate") == "shift" else 0
    rows, bad = [], 0
    for r in read("ladder_solutions.csv"):
        if r["solution"] != "known":
            continue
        D = D_mp(r, "direct")
        ref = lagrange(pts, 1 / (D - 2), 6)
        diff = mp.mpf(r["Delta"]) + shift - ref
        ok = abs(diff) <= mp.mpf(r["delta_error"])
        bad += not ok
        rows.append(dict(D=r["D"], M=r["M"], released=r["released"], ladder_Delta=mp.nstr(mp.mpf(r["Delta"]) + shift, 22), delta_all_Delta=mp.nstr(ref, 22),
                         difference=mp.nstr(diff, 3), delta_error=r["delta_error"], within="yes" if ok else "no"))
        print(f"known at D {r['D']}: ladder minus delta_all {mp.nstr(diff, 3)}, the row's delta_error {r['delta_error']}: {'within' if ok else 'NOT within'}")
    cols = ["D", "M", "released", "ladder_Delta", "delta_all_Delta", "difference", "delta_error", "within"]
    with open(out_path(o, "ladder_null.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 1 if bad else 0


def main(argv):
    o = dict((a[2:].split("=", 1) + ["1"])[:2] for a in argv if a.startswith("--"))
    mp.mp.dps = 30
    if "smooth" in argv:
        return smooth(o)
    if "compare" in argv:
        return compare(o)
    if "null" in argv:
        return null(o)
    if "selftest" in o:
        return selftest(o.get("mutate", ""))
    Ds = [float(v) for v in o.get("at", "46,74").split(",")]
    ks = [int(v) for v in o.get("k", "3,4,5").split(",")]
    rows = table(rows_by_solution(), Ds, ks, o.get("mutate", ""))
    show(rows)
    out = out_path(o, "ladder_pattern.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
