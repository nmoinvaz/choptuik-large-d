#!/usr/bin/env python3
"""delta_nodes.py: the echo period of an echoing solution at any D in its range, by the polynomial in x = 1/(D - 2) through its nodes (#1326).

    python3 hp/delta_nodes.py SOL D...            print Delta; D from the solution's lowest node up, or inf
    python3 hp/delta_nodes.py --check [SOL...]    misses at the held-out D and at main's stored points; exit 1 if a held-out miss passes --tol=1e-8
                                                  or a stored one --stored-tol=1e-8
    python3 hp/delta_nodes.py --mutate ...        shift one node by 1e-6: --check must fail
    python3 hp/delta_nodes.py --make DIR...       rewrite hp/data/all_D_nodes.csv from the nodes.csv of ladder_nodes.py in DIR...
The rows are numerical evidence.  A D below a solution's lowest node is refused."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NODES = os.path.join(HERE, "data", "all_D_nodes.csv")
HEAD = ["solution", "D", "kind", "Delta", "M", "J", "a", "M_step", "J_step", "seconds"]


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def rows():
    out = {}
    for r in csv.DictReader(open(NODES)):
        out.setdefault(r["solution"], {}).setdefault(r["kind"], []).append(r)
    return out


def period(nodes, D):
    X = [x_of(r["D"]) for r in nodes]; F = [float(r["Delta"]) for r in nodes]; x = x_of(D)
    if not 0 <= x <= max(X) * (1 + 1e-12): raise ValueError(f"D = {D} is outside the range of the nodes, D >= {2 + 1 / max(X):.6g}")
    for xi, f in zip(X, F):
        if abs(x - xi) < 1e-14: return f
    top = max(X); w = [1 / math.prod((xi - xj) * 4 / top for xj in X if xj != xi) for xi in X]; t = [wi / (x - xi) for wi, xi in zip(w, X)]
    return sum(ti * f for ti, f in zip(t, F)) / sum(t)


def stored(sol):
    for r in csv.DictReader(open(os.path.join(HERE, "data", "solutions_all_D.csv"))):
        if r["solution"] == sol and r["best"] == "1" and r["D"] != "inf": yield r["D"], float(r["Delta"])


def make(dirs):
    best = {}
    for d in dirs:
        for r in csv.reader(open(os.path.join(d, "nodes.csv"))):
            state = os.path.join(d, f"s{r[0]}_D{r[1]}_M{r[4]}_J{r[5]}_a{r[6]}.npz")          # the state of this row was solved at this very D
            e = float(np.load(state)["e"])
            if abs(e - x_of(r[1])) > 1e-13 * e: sys.exit(f"solution {r[0]} D {r[1]}: the state was solved at D = {2 + 1 / e:.12g}")
            best[r[0], r[1]] = r
    with open(NODES, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n"); out.writerow(HEAD); out.writerows(sorted(best.values(), key=lambda r: (int(r[0]), r[2] != "node", x_of(r[1]))))
    print(f"{len(best)} rows")


def check(sols, tol, stol, mutate):
    bad = 0
    for sol, r in rows().items():
        if sols and sol not in sols: continue
        nodes = [dict(q) for q in r.get("node", [])]
        if mutate: nodes[len(nodes) // 2]["Delta"] = str(float(nodes[len(nodes) // 2]["Delta"]) + 1e-6)
        low = max(x_of(q["D"]) for q in nodes); held = [(abs(period(nodes, q["D"]) - float(q["Delta"])), q["D"]) for q in r.get("held", []) if x_of(q["D"]) <= low]
        old = [(abs(period(nodes, D) - v), D) for D, v in stored(sol) if x_of(D) <= low]
        step = max(max(float(q["M_step"]), float(q["J_step"])) for q in nodes)
        worst = max(held) if held else (float("nan"), "-"); bad += not (worst[0] <= tol and (not old or max(old)[0] <= stol))
        print(f"solution {sol}: {len(nodes)} nodes, D >= {2 + 1 / low:.6g}; largest M or J step {step:.1e}; held-out miss {worst[0]:.1e} at D {worst[1]} ({len(held)} points)"
              + (f"; {len(old)} stored points, largest miss {max(old)[0]:.1e} at D {max(old)[1]}" if old else ""))
    return bad


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if "make" in kw: make(a)
    elif "check" in kw: sys.exit(check(a, float(kw.get("tol", 1e-8)), float(kw.get("stored-tol", 1e-8)), "mutate" in kw) > 0)
    else:
        for D in a[1:]:
            try: print(f"solution {a[0]}  D {D}  Delta {period(rows()[a[0]]['node'], D):.10f}")
            except ValueError as e: print(e); sys.exit(1)
