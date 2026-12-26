#!/usr/bin/env python3
"""six_poly.py: the echo period of solution 6 at every D from the lowest node to infinity, one polynomial in x = 1/(D - 2) through its nodes (#1326).

    python3 solver/inner_conv/six_poly.py D...                       print Delta; D from the lowest node up, or inf
    python3 solver/inner_conv/six_poly.py --check [--main=CSV] [--only=held,table,direct] [--write=CSV] [--mutate=node]
The nodes are the rows of kind node in solver/inner_conv/data/nodes_six.csv, which six_nodes.py makes.  --check compares the polynomial with
(1) the held-out rows of that file, pass below 1e-7, (2) every row of solution 6 graded solved in --main (hp/data/solutions_all_D.csv), pass below
max(1e-6, 10 times the row's error), reports (3) the leave-one-out misses, each node from the polynomial through the other nodes, with no limit, and compares it with
(4) the rows of kind direct, solved as the nodes are at table D that (2) misses, pass below 1e-7.
It exits 1 when a row of (1), (2) or (4) misses, and also when there is none of (1) or of (2).  --only restricts the exit code to the checks named.
--mutate=node moves the middle node by 1e-5 and must exit 1.
--write gets every comparison, by default solver/inner_conv/data/nodes_six_misses.csv when --write has no value.

    six_poly.py --regrade[=CSV] [--main=CSV]
lists the rows of solution 6 in --main that the rule of hp/plot_all_solutions.py table changes once these nodes are in hp/data/all_D_nodes.csv: a
Gundlach or RT row further from the polynomial than its error (or 1e-10) takes the miss as its error, and is preliminary from 1e-6 on.  By default it
writes solver/inner_conv/data/nodes_six_regrade.csv.
The committed CSVs were made with --main= the table of origin/main at 4e3fab9e2 (git show 4e3fab9e2:hp/data/solutions_all_D.csv > main.csv):
    python3 solver/inner_conv/six_poly.py --check --write --main=main.csv          nodes_six_misses.csv (exit 1: the march rows of D 62 to 72)
    python3 solver/inner_conv/six_poly.py --regrade --main=main.csv                nodes_six_regrade.csv
Delta is numerical evidence."""
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NODES = os.path.join(HERE, "data", "nodes_six.csv")
MISSES = os.path.join(HERE, "data", "nodes_six_misses.csv")
REGRADE = os.path.join(HERE, "data", "nodes_six_regrade.csv")
MAIN = os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")
HEAD = ["solution", "check", "D", "Delta_ref", "Delta_poly", "miss", "row_error", "limit", "passes", "source"]


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def rows(kind):
    with open(NODES) as f: return [r for r in csv.DictReader(f) if r["kind"] == kind]


def period(nodes, D):
    X = [x_of(r["D"]) for r in nodes]
    F = [float(r["Delta"]) for r in nodes]
    x = x_of(D)
    if not 0 <= x <= max(X) * (1 + 1e-12): raise ValueError(f"D = {D} is outside the range of the nodes, D >= {2 + 1 / max(X):.6g}")
    for xi, f in zip(X, F):
        if abs(x - xi) < 1e-14: return f
    return through(X, F, x)


def through(X, F, x):
    """the polynomial through (X, F) at x, barycentric"""
    top = max(X) - min(X)
    w = [1 / math.prod((xi - xj) * 4 / top for xj in X if xj != xi) for xi in X]
    t = [wi / (x - xi) for wi, xi in zip(w, X)]
    return sum(ti * f for ti, f in zip(t, F)) / sum(t)


def check(main, write, mutate, only):
    nodes, held = [dict(r) for r in rows("node")], rows("held")
    if mutate == "node":
        r = nodes[len(nodes) // 2]
        r["Delta"] = repr(float(r["Delta"]) + 1e-5)
        print(f"mutated: node D {r['D']} moved by 1e-5")
    low = max(x_of(r["D"]) for r in nodes)
    out, bad, count = [], 0, {k: 0 for k in ("held", "table", "direct")}

    def add(kind, D, ref, poly, error, limit, source):
        nonlocal bad
        miss = poly - ref
        ok = "" if limit is None else abs(miss) < limit
        if ok is False and kind in only: bad += 1
        if kind in count: count[kind] += 1
        out.append([6, kind, D, f"{ref:.14f}", f"{poly:.14f}", f"{miss:+.2e}", error, "" if limit is None else f"{limit:.1e}",
                    "" if ok == "" else "yes" if ok else "no", source])

    for r in held:
        add("held", r["D"], float(r["Delta"]), period(nodes, r["D"]), "", 1e-7, "nodes_six.csv")
    for r in rows("direct"):
        add("direct", r["D"], float(r["Delta"]), period(nodes, r["D"]), "", 1e-7, "nodes_six.csv")
    with open(main) as f:
        for r in csv.DictReader(f):
            if r["solution"] != "6" or r["grade"] != "solved" or (r["D"] != "inf" and x_of(r["D"]) > low * (1 + 1e-12)): continue
            error = abs(float(r["error"])) if r["error"] else 0.0
            add("table", r["D"], float(r["Delta"]), period(nodes, r["D"]), r["error"], max(1e-6, 10 * error), r["source"])
    X = [x_of(r["D"]) for r in nodes]
    F = [float(r["Delta"]) for r in nodes]
    for i, r in enumerate(nodes):
        others = [j for j in range(len(nodes)) if j != i]
        end = not min(X[j] for j in others) <= X[i] <= max(X[j] for j in others)
        add("loo end" if end else "loo", r["D"], F[i], through([X[j] for j in others], [F[j] for j in others], X[i]), "", None, "nodes_six.csv")
    if write:
        with open(write, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + out)
    for kind in ("held", "direct", "table", "loo", "loo end"):
        mine = [r for r in out if r[1] == kind]
        if not mine: continue
        worst = max(mine, key=lambda r: abs(float(r[5])))
        failed = [r for r in mine if r[8] == "no"]
        print(f"{kind}: {len(mine)} rows, largest miss {abs(float(worst[5])):.1e} at D {worst[2]}, {len(failed)} fail")
        for r in failed[:12]: print(f"    FAILS D {r[2]}: ref {r[3]} polynomial {r[4]} miss {r[5]} limit {r[7]}")
    step = max(max(float(r["M_step"]), float(r["J_step"])) for r in nodes)
    print(f"solution 6: {len(nodes)} nodes, D >= {2 + 1 / low:.6g}, largest M or J step of a node {step:.1e}")
    return bad + sum(count[k] == 0 for k in ("held", "table") if k in only)


def regrade(main, write):
    nodes = rows("node")
    low = max(x_of(r["D"]) for r in nodes)
    out, seen = [], 0
    with open(main) as f:
        for r in csv.DictReader(f):
            if r["solution"] != "6" or r["method"] not in ("RT", "Gundlach") or r["D"] == "inf" or x_of(r["D"]) > low * (1 + 1e-12): continue
            seen += 1
            miss = abs(float(r["Delta"]) - period(nodes, r["D"]))
            stated = float(r["error"]) if re.fullmatch(r"[\d.]+e-\d+", r["error"] or "") else 0
            if miss <= max(stated, 1e-10): continue
            grade = "preliminary" if r["grade"] == "solved" and miss >= 1e-6 else r["grade"]
            out.append([6, r["D"], r["method"], r["Delta"], r["error"], r["grade"], f"{miss:.1e}", grade])
    with open(write, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([["solution", "D", "method", "Delta", "error", "grade", "new_error", "new_grade"]] + out)
    demoted = sum(r[5] == "solved" and r[7] == "preliminary" for r in out)
    print(f"solution 6: {seen} Gundlach or RT rows from D {2 + 1 / low:.6g} up, {len(out)} take their miss as error, {demoted} of them go from solved to preliminary")


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if "regrade" in kw:
        regrade(kw.get("main") or MAIN, kw["regrade"] or REGRADE)
    elif "check" in kw:
        write = (kw["write"] or MISSES) if "write" in kw else None
        sys.exit(1 if check(kw.get("main") or MAIN, write, kw.get("mutate"), (kw.get("only") or "held,table,direct").split(",")) else 0)
    elif a:
        for D in a:
            try: print(f"solution 6  D {D}  Delta {period(rows('node'), D):.10f}")
            except ValueError as e: sys.exit(str(e))
    else:
        sys.exit(__doc__)
