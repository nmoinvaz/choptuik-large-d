#!/usr/bin/env python3
"""six_nodes.py: solution 6 at the nodes of its polynomial in x = 1/(D - 2), from the M 17 states of six_walk.py and of the D = 82 to infinity runs (#1326).

    six_nodes.py precision OUT D... --seeds=DIR[,DIR] [--M=25,33,41,49] [--J=130,170] [--a=0.03]     the M ladder at the first J, then the last M at the second
    six_nodes.py nodes OUT CSV --seeds=DIR[,DIR] [--Dlow=46] [--count=20] [--held=300,100,50] [--M=41,49] [--J=170,210] [--a=0.03]
                                                  [--split=52 --Mlow=49,57 --Jlow=210,250]
    six_nodes.py direct OUT CSV D... --seeds=DIR[,DIR] [--M=41,49] [--J=170,210] [--a=0.03]           the D as written, rows of kind direct
    six_nodes.py low OUT CSV D... --from=D,D,D [--M=41,49] [--J=250] [--a=0.03] [--mstep=D,D]        below the lowest node, one D after another
    six_nodes.py lowcheck CSV [--mutate=point]                                                        each low point against the three before it
low starts the first D from the states in OUT/states of the three D of --from (quadratic in x) and each later one from the two nearest in x.  A row
of kind low is solved at (M1, J) and (M1, J + 40), and at (M2, J + 40) for the D of --mstep; a J step above 1e-9 raises J by 40 for the next D, and
an M step above 1e-7 at M 41 moves the next D to M 49 and 57.  It stops, exit 1, where omega or the first coefficient misses the start by more than 0.4%.  lowcheck predicts Delta of each low row from the three rows
before it (quadratic in x) and exits 1 above 5e-3; --mutate=point moves the last low row by 0.02 and must exit 1.
--seeds hold M 17 states s6_D<D>_M17_J*.txt; each start is the cubic in x through the four nearest of them.  precision appends to OUT/precision.csv.
nodes solves D_j = 2 + 2 (Dlow - 2)/(1 + cos(pi j/(count - 1))), the last of which is D = infinity, then the held-out D, each at (M1, J1), (M2, J1)
and (M2, J2), with --Mlow and --Jlow for the D below --split, and appends to CSV: Delta is that of (M2, J2), M_step and J_step the size of the
change of Delta at each, seconds the sum of the three.
direct solves the D given in the same way, for rows of main's table that the polynomial misses.
A D already in CSV is skipped, so an interrupted run goes on.  The solutions are all of solution 6.
The table solver/inner_conv/data/nodes_six.csv is written from solver/inner_conv by
    python3 six_nodes.py nodes OUT data/nodes_six.csv --seeds=OUT/seeds,OUT/start/w6
with the built ladder_newton_n at OUT/bin/ladder_newton_e, then by direct at D 71.8419711486, 62.9734504976 and 200 and by low
(--from=46,47.2252,48.8216 --mstep=40,34,26,22) at D 40 42 38 34 31 28 26 24 22."""
import csv
import glob
import math
import os
import re
import sys
from decimal import Decimal

import six_solve as S
from six_walk import guess

NODE_HEAD = ["solution", "D", "kind", "Delta", "M", "J", "a", "M_step", "J_step", "seconds"]


def nodes(Dlow, n):
    out = []
    for j in range(n):
        c = 1 + math.cos(math.pi * j / (n - 1))
        out.append("inf" if c < 1e-12 else f"{2 + 2 * (Dlow - 2) / c:.6g}")          # the string the solver, the file and the row share
    return out


def seeds(dirs):
    known = {}
    for d in dirs.split(","):
        for p in glob.glob(f"{d}/s6_D*_M17_J*.txt"):
            known[S.x_of(re.search(r"_D([0-9.]+|inf)_M", p)[1])] = p
    return sorted(known.items())


def change(a, b):
    """Delta(a) - Delta(b) from all the digits of the two omega"""
    wa, wb = S.omega(a["path"]), S.omega(b["path"])
    return float(Decimal(a["Delta"]) * (wb - wa) / wb)


def chain(out, D, levels, a, known):
    """one solve a (M, J) level, each from the one before; None when one fails"""
    recs = []
    for M, J in levels:
        g = guess(known, S.x_of(D), M, J, a) if not recs else S.load(recs[-1]["path"], M, J, a)
        rec = S.solve(out, D, M, J, a, g)
        if not rec["path"]:
            print(f"D {D} M {M} J {J}: no solve, exit {rec['exit']}", flush=True)
            return None
        recs.append(rec)
        print(f"D {D} M {M} J {J}: Delta {rec['Delta']:.15f}  {rec['steps']} steps  {rec['seconds']:.0f} s  {rec['GB']:.2f} GB"
              + (f"  change {change(rec, recs[-2]):+.2e}" if len(recs) > 1 else ""), flush=True)
    return recs


def add(path, head, row):
    new = not os.path.exists(path)
    with open(path, "a") as f:
        w = csv.writer(f, lineterminator="\n")
        if new: w.writerow(head)
        w.writerow(row)


def precision(out, Ds, known, Ms, Js, a):
    for D in Ds:
        recs = chain(out, D, [(M, Js[0]) for M in Ms] + [(Ms[-1], J) for J in Js[1:]], a, known)
        if recs is None: return 1
        for n, r in enumerate(recs):
            add(f"{out}/precision.csv", ["D", "M", "J", "a", "Delta", "change", "seconds", "GB"],
                [D, r["M"], r["J"], f"{a:g}", f"{r['Delta']:.15f}", f"{change(r, recs[n - 1]):+.2e}" if n else "", r["seconds"], r["GB"]])
    return 0


def run_nodes(out, path, known, todo, Ms, Js, a, split=0, Mlow=None, Jlow=None):
    """one row of CSV a (D, kind) of todo"""
    done = set()
    if os.path.exists(path):
        with open(path) as f: done = {r["D"] for r in csv.DictReader(f)}
    bad = 0
    for D, kind in todo:
        if D in done: continue
        M2, J2 = (Mlow, Jlow) if D != "inf" and float(D) < split else (Ms, Js)
        recs = chain(out, D, [(M2[0], J2[0]), (M2[1], J2[0]), (M2[1], J2[1])], a, known)
        if recs is None:
            bad = 1
            continue
        dM, dJ = change(recs[1], recs[0]), change(recs[2], recs[1])
        add(path, NODE_HEAD, [6, D, kind, f"{recs[2]['Delta']:.14f}", M2[1], J2[1], f"{a:g}", f"{abs(dM):.1e}", f"{abs(dJ):.1e}",
                              f"{sum(r['seconds'] for r in recs):.0f}"])
        print(f"D {D} {kind}: Delta {recs[2]['Delta']:.14f}  M step {dM:+.1e}  J step {dJ:+.1e}", flush=True)
        for r in recs[:2]: os.remove(r["path"])                                        # the states of the last J are kept
    return bad


def state(out, D):
    """the converged state of D in OUT/states with the largest M, then J"""
    paths = glob.glob(f"{out}/states/s6_D{D}_M*_J*_a*.txt")
    if not paths: sys.exit(f"no state of D {D} in {out}/states")
    return max(paths, key=lambda p: [int(v) for v in re.search(r"_M(\d+)_J(\d+)_", p).groups()])


def low(out, path, Ds, first, Ms, J, a, mstep):
    known = [(S.x_of(D), state(out, D)) for D in first]
    done = {}
    if os.path.exists(path):
        with open(path) as f: done = {r["D"]: r for r in csv.DictReader(f) if r["kind"] == "low"}
    for D, r in done.items():
        known.append((S.x_of(D), state(out, D)))
        J = max(J, int(r["J"]) - 40)
    if any(float(r["M_step"] or 0) > 1e-7 and int(r["M"]) == Ms[1] for r in done.values()):
        Ms = [Ms[1], Ms[1] + 8]
    for D in Ds:
        if D in done: continue
        x = S.x_of(D)
        near = sorted(known, key=lambda k: abs(k[0] - x))[:2 if len(known) > len(first) else 3]
        g = guess(near, x, Ms[0], J, a)
        rec = S.solve(out, D, Ms[0], J, a, g)
        if not rec["path"]:
            print(f"D {D} M {Ms[0]} J {J}: no solve, exit {rec['exit']}", flush=True)
            return 1
        miss = float(max(abs(rec["omega"] - g[0]) / rec["omega"], abs(rec["A"] - abs(g[1][0, 0])) / rec["A"]))
        print(f"D {D} M {Ms[0]} J {J}: Delta {rec['Delta']:.14f}  A {rec['A']:.9f}  miss of the start {miss:.1e}  {rec['seconds']:.0f} s", flush=True)
        if miss > 0.004:
            os.replace(rec["path"], rec["path"] + ".rejected")
            return 1
        recs = [rec]
        for M, J2 in [(Ms[0], J + 40)] + ([(Ms[1], J + 40)] if D in mstep else []):
            r = S.solve(out, D, M, J2, a, S.load(recs[-1]["path"], M, J2, a))
            if not r["path"]:
                print(f"D {D} M {M} J {J2}: no solve, exit {r['exit']}", flush=True)
                return 1
            recs.append(r)
            print(f"D {D} M {M} J {J2}: Delta {r['Delta']:.14f}  change {change(r, recs[-2]):+.2e}  {r['seconds']:.0f} s", flush=True)
        dJ = change(recs[1], recs[0])
        dM = f"{abs(change(recs[2], recs[1])):.1e}" if len(recs) > 2 else ""
        add(path, NODE_HEAD, [6, D, "low", f"{recs[-1]['Delta']:.14f}", recs[-1]["M"], recs[-1]["J"], f"{a:g}", dM, f"{abs(dJ):.1e}",
                              f"{sum(r['seconds'] for r in recs):.0f}"])
        for r in recs[:-1]: os.remove(r["path"])
        known.append((x, recs[-1]["path"]))
        if Ms[0] == 41 and float(dM or 0) > 1e-7:
            Ms = [49, 57]
            print(f"M step {dM} above 1e-7: M 49 from the next D", flush=True)
        if abs(dJ) > 1e-9:
            J += 40
            print(f"J step {abs(dJ):.1e} above 1e-9: J {J} from the next D", flush=True)
    return 0


def lowcheck(path, mutate):
    with open(path) as f: rows = list(csv.DictReader(f))
    lows = [r for r in rows if r["kind"] == "low"]
    if mutate == "point":
        lows[-1]["Delta"] = repr(float(lows[-1]["Delta"]) + 0.02)
        print(f"mutated: low D {lows[-1]['D']} moved by 0.02")
    nodes = sorted((r for r in rows if r["kind"] == "node" and r["D"] != "inf"), key=lambda r: float(r["D"]))[:3]
    seq = nodes[::-1] + sorted(lows, key=lambda r: -float(r["D"]))
    bad = 0
    for i in range(3, len(seq)):
        X = [S.x_of(r["D"]) for r in seq[i - 3:i]]
        x = S.x_of(seq[i]["D"])
        poly = sum(float(seq[i - 3 + k]["Delta"]) * math.prod((x - v) / (X[k] - v) for v in X if v != X[k]) for k in range(3))
        miss = float(seq[i]["Delta"]) - poly
        bad += abs(miss) > 5e-3
        print(f"D {seq[i]['D']}: Delta {float(seq[i]['Delta']):.10f}  from the three before {miss:+.1e}{'  FAILS' if abs(miss) > 5e-3 else ''}")
    print(f"{len(seq) - 3} low points, {bad} fail")
    return int(bad > 0 or len(seq) == 3)


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    ints = lambda k, d: [int(v) for v in kw.get(k, d).split(",")]
    a = float(kw.get("a", 0.03))
    if args[0] == "precision":
        sys.exit(precision(os.path.abspath(args[1]), args[2:], seeds(kw["seeds"]), ints("M", "25,33,41,49"), ints("J", "130,170"), a))
    elif args[0] == "nodes":
        todo = [(D, "node") for D in nodes(float(kw.get("Dlow", 46)), int(kw.get("count", 20)))][::-1]
        todo += [(D, "held") for D in kw.get("held", "300,100,50").split(",")]
        sys.exit(run_nodes(os.path.abspath(args[1]), args[2], seeds(kw["seeds"]), todo, ints("M", "41,49"), ints("J", "170,210"), a,
                           float(kw.get("split", 52)), ints("Mlow", "49,57"), ints("Jlow", "210,250")))
    elif args[0] == "direct":
        sys.exit(run_nodes(os.path.abspath(args[1]), args[2], seeds(kw["seeds"]), [(D, "direct") for D in args[3:]],
                           ints("M", "41,49"), ints("J", "170,210"), a))
    elif args[0] == "low":
        sys.exit(low(os.path.abspath(args[1]), args[2], args[3:], kw["from"].split(","), ints("M", "41,49"), int(kw.get("J", 250)), a,
                     kw.get("mstep", "").split(",")))
    elif args[0] == "lowcheck":
        sys.exit(lowcheck(args[1], kw.get("mutate")))
    else:
        sys.exit(__doc__)
