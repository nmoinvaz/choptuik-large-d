#!/usr/bin/env python3
"""delta_nodes.py: the echo period of an echoing solution at any D in its range, by the polynomial in x = 1/(D - 2) through its nodes (#1326).

    python3 hp/delta_nodes.py SOL D...            print Delta; D from the solution's lowest node up, or inf
    python3 hp/delta_nodes.py --check [SOL...]    misses at the held-out D and at main's stored points; exit 1 if a held-out miss passes --tol=1e-8
                                                  or a stored one --stored-tol=1e-4
    python3 hp/delta_nodes.py --check --mutate    shift one node by 1e-6: must fail
    python3 hp/delta_nodes.py --check --mutate=swap   relabel one row as the next solution: must fail
    python3 hp/delta_nodes.py --cross             the D where two solutions have the same period, from the polynomials and solution 1's stored solves
    python3 hp/delta_nodes.py --make DIR...       rewrite hp/data/all_D_nodes.csv from the nodes.csv of ladder_nodes.py in DIR...
    python3 hp/delta_nodes.py --add FILE.csv...   put the node, held and direct rows of each FILE (nodes_five.csv and nodes_six.csv in solver/inner_conv/data) in place of that solution's rows
A row's error is its M step (the change of Delta from the next lower M) plus its J step.
The rows are numerical evidence.  A D below a solution's lowest node is refused."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NODES = os.path.join(HERE, "data", "all_D_nodes.csv")
HEAD = ["solution", "D", "kind", "Delta", "M", "J", "a", "M_step", "J_step", "seconds", "error"]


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
    import numpy as np
    best = {}
    for d in dirs:
        for r in csv.reader(open(os.path.join(d, "nodes.csv"))):
            state = os.path.join(d, f"s{r[0]}_D{r[1]}_M{r[4]}_J{r[5]}_a{r[6]}.npz")          # the state of this row was solved at this very D
            e = float(np.load(state)["e"])
            if abs(e - x_of(r[1])) > 1e-13 * e: sys.exit(f"solution {r[0]} D {r[1]}: the state was solved at D = {2 + 1 / e:.12g}")
            best[r[0], r[1]] = r
    for r in best.values(): r[10:] = [f"{float(r[7]) + float(r[8]):.1e}"]                      # each node's own M step plus J step
    with open(NODES, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n"); out.writerow(HEAD); out.writerows(sorted(best.values(), key=lambda r: (int(r[0]), r[2] != "node", x_of(r[1]))))
    print(f"{len(best)} rows")


def add(files):
    """the rows of each file replace its solutions' rows; a direct row, a solve at a D of the main table, is held out as well"""
    kept = [r for kinds in rows().values() for v in kinds.values() for r in v]
    for f in files:
        new = [r for r in csv.DictReader(open(f)) if r["kind"] in ("node", "held", "direct")]
        for r in new: r.update(kind="node" if r["kind"] == "node" else "held", error=f"{float(r['M_step']) + float(r['J_step']):.1e}")
        kept = [r for r in kept if r["solution"] not in {n["solution"] for n in new}] + new
    with open(NODES, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n"); out.writerow(HEAD)
        out.writerows([r[h] for h in HEAD] for r in sorted(kept, key=lambda r: (int(r["solution"]), r["kind"] != "node", x_of(r["D"]))))
    print(f"{len(kept)} rows")


def curves():
    """main's rows of every solution as {solution: sorted [(x, Delta)]}"""
    out = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "solutions_all_D.csv"))):
        if r["best"] == "1": out.setdefault(r["solution"], {})[x_of(r["D"])] = float(r["Delta"])
    return {s: sorted(v.items()) for s, v in out.items()}


def near(curve, x, gap=0.03):
    """the cubic in x through the four nearest stored points, or None where the stored points do not enclose x closely"""
    lo = [u for u, _ in curve if u <= x + 1e-12]; hi = [u for u, _ in curve if u >= x - 1e-12]
    if not lo or not hi or min(hi) - max(lo) > gap or len(curve) < 4: return None
    pts = sorted(curve, key=lambda p: abs(p[0] - x))[:4]
    return sum(f * math.prod((x - v) / (u - v) for v, _ in pts if v != u) for u, f in pts)


def identity(found):
    """each (solution, D, Delta) against every solution's stored curve: the number of rows that lie on another one"""
    C = curves(); bad = count = 0
    for sol, D, delta in found:
        d = {s: abs(delta - v) for s, v in ((s, near(c, x_of(D))) for s, c in C.items()) if v is not None}
        if not d: continue
        count += 1; other = min(d, key=d.get)
        wrong = (other != sol and d[other] < d[sol] and d[sol] > 1e-5) if sol in d else d[other] < 1e-4          # curves cross, so a margin
        if wrong: bad += 1; print(f"solution {sol} D {D}: Delta {delta:.10f} is nearest to solution {other} ({d[other]:.1e}" + (f", own {d[sol]:.1e})" if sol in d else ", own curve not stored there)"))
    print(f"identity: {count} rows compared with the stored curves, {bad} on another solution")
    return bad


def check(sols, tol, stol, mutate):
    found = [(r["solution"], r["D"], float(r["Delta"])) for p in (NODES, os.path.join(HERE, "data", "points_series.csv")) if os.path.exists(p) for r in csv.DictReader(open(p))]
    if mutate == "swap": found[1] = (str(int(found[1][0]) + 1), *found[1][1:])
    bad = identity([f for f in found if not sols or f[0] in sols or mutate == "swap"])
    for sol, r in rows().items():
        if sols and sol not in sols: continue
        nodes = [dict(q) for q in r.get("node", [])]
        if mutate == "": nodes[len(nodes) // 2]["Delta"] = str(float(nodes[len(nodes) // 2]["Delta"]) + 1e-6)
        low = max(x_of(q["D"]) for q in nodes); held = [(abs(period(nodes, q["D"]) - float(q["Delta"])), q["D"]) for q in r.get("held", []) if x_of(q["D"]) <= low]
        old = [(abs(period(nodes, D) - v), D) for D, v in stored(sol) if x_of(D) <= low]
        step = max(float(q["error"]) for q in nodes)
        worst = max(held) if held else (float("nan"), "-"); bad += not (worst[0] <= tol and (not old or max(old)[0] <= stol))
        print(f"solution {sol}: {len(nodes)} nodes, D >= {2 + 1 / low:.6g}; largest node error {step:.1e}; held-out miss {worst[0]:.1e} at D {worst[1]} ({len(held)} points)"
              + (f"; {len(old)} stored points, largest miss {max(old)[0]:.1e} at D {max(old)[1]}" if old else ""))
    return bad


def first(D, k=7, gap=0.8):
    """solution 1's period at D: the polynomial in x through its k nearest stored solves that are at least gap apart in D"""
    pts = []
    for d, v in sorted(((float(d), v) for d, v in stored("1")), key=lambda q: abs(q[0] - D)):
        if all(abs(d - u) > gap for u, _ in pts): pts.append((d, v))
        if len(pts) == k: break
    return sum(v * math.prod((x_of(D) - x_of(u)) / (x_of(d) - x_of(u)) for u, _ in pts if u != d) for d, v in pts)


def cross(top=100.0):
    nodes = {s: r["node"] for s, r in rows().items()}; low = {s: max(float(q["D"]) for q in v if x_of(q["D"]) == max(x_of(w["D"]) for w in v)) for s, v in nodes.items()}; low["1"] = 40.0
    f = {s: (lambda D, v=v: period(v, D)) for s, v in nodes.items()}; f["1"] = first
    for s in sorted(f, key=int):
        for t in sorted(f, key=int):
            if int(t) <= int(s): continue
            a, b = max(low[s], low[t]), top; g = lambda D: f[s](D) - f[t](D); ga = g(a)
            if ga * g(b) > 0: print(f"{s} and {t}: the same order at D {a:g} and {b:g}"); continue
            for _ in range(40):
                m = (a + b) / 2
                if g(m) * ga > 0: a = m
                else: b = m
            print(f"{s} and {t}: D {a:.3f}, Delta {f[t](a):.4f}")


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if "make" in kw: make(a)
    elif "add" in kw: add(a)
    elif "cross" in kw: cross()
    elif "check" in kw: sys.exit(check(a, float(kw.get("tol", 1e-8)), float(kw.get("stored-tol", 1e-4)), kw.get("mutate")) > 0)
    else:
        for D in a[1:]:
            try: print(f"solution {a[0]}  D {D}  Delta {period(rows()[a[0]]['node'], D):.10f}")
            except ValueError as e: print(e); sys.exit(1)
