#!/usr/bin/env python3
"""six_nodes.py: solution 6 at the nodes of its polynomial in x = 1/(D - 2), from the M 17 states of six_walk.py and of the D = 82 to infinity runs (#1326).

    six_nodes.py precision OUT D... --seeds=DIR[,DIR] [--M=25,33,41,49] [--J=130,170] [--a=0.03]     the M ladder at the first J, then the last M at the second
    six_nodes.py nodes OUT CSV --seeds=DIR[,DIR] [--Dlow=46] [--count=20] [--held=300,100,50] [--M=41,49] [--J=170,210] [--a=0.03]
                                                  [--split=52 --Mlow=49,57 --Jlow=210,250]
    six_nodes.py direct OUT CSV D... --seeds=DIR[,DIR] [--M=41,49] [--J=170,210] [--a=0.03]           the D as written, rows of kind direct
    six_nodes.py low OUT CSV D... --from=D,D,D [--M=41,49] [--J=170] [--a=0.05] [--da=0.002] [--mstep=D,D]    below the lowest node, one D after another
    six_nodes.py rise OUT CSV D --from=D,D,D --J=J --a=A [--M=57,65]   one row of kind low at an a given by hand
    six_nodes.py mstep OUT CSV D...                                   the step in M of low rows that have none
    six_nodes.py lowcheck CSV [--mutate=point|inside]                                                   each low point against the three before it
low starts each D from OUT/start/low_D<D>.txt where there is one (a solve made by hand at a D between), else from the quadratic in x through the three
states nearest in x, each with its coefficients as they are at its own a, first those in OUT/states of the three D of --from.  A row of kind low is
solved at (M1, J) and (M1, J + 40) at a + da and then at a, where a is --a or the a of the D before.  The a with the smaller J step is kept, J goes up by
40 while that step is above 1e-9 (the other a then at that J too), and the D of --mstep are solved at M2 as well.  The other a, its J step and the
difference of the two Delta at that J
go to low_six_a.csv beside CSV (--da=0: one a, no second file).  An M step above 1e-7 moves the next D up by 8 in both M.  low stops, exit 1, where
omega or the first coefficient misses the start by more than 0.4%, the J step stays above 1e-9 at J + 400 or after 3 h, or Delta misses the polynomial
through the six points above by more than 2e-4.  --J=last starts from the J of the lowest D done, --J=back from 40 below it, --J=next from that J plus its rise over the D before, less 40.  lowcheck predicts Delta of each low row from the three rows
before it (quadratic in x) and exits 1 above 5e-3, or above 2e-4 from the six rows above it; it also leaves each low row with a row below it out once
and exits 1 where the six nearest rows miss it by more than 1e-6.  --mutate=point moves the last low row by 0.02 and --mutate=inside a middle one by 1e-5;
both must exit 1.
--seeds hold M 17 states s6_D<D>_M17_J*.txt; each start is the cubic in x through the four nearest of them.  precision appends to OUT/precision.csv.
nodes solves D_j = 2 + 2 (Dlow - 2)/(1 + cos(pi j/(count - 1))), the last of which is D = infinity, then the held-out D, each at (M1, J1), (M2, J1)
and (M2, J2), with --Mlow and --Jlow for the D below --split, and appends to CSV: Delta is that of (M2, J2), M_step and J_step the size of the
change of Delta at each, seconds the sum of the three.
direct solves the D given in the same way, for rows of main's table that the polynomial misses.
A D already in CSV is skipped, so an interrupted run goes on.  The solutions are all of solution 6.
The table solver/inner_conv/data/nodes_six.csv is written from solver/inner_conv by
    python3 six_nodes.py nodes OUT data/nodes_six.csv --seeds=OUT/seeds,OUT/start/w6
with the built ladder_newton_n at OUT/bin/ladder_newton_e, then by direct at D 71.8419711486, 62.9734504976 and 200 and by low
(--from=46,47.2252,48.8216 --J=250 --a=0.03 --da=0 --mstep=40) at D 40 42 38, and (--from=46,47.2252,48.8216 --mstep=34,26,22) at
D 34 31 28 26, with --J=250 --mstep=22 at D 24 22 (both also write data/low_six_a.csv), by mstep at D 31, with --J=last --M=49,57 --mstep=20 at D 20
(with OUT/start/low_D20.txt, the same D at M 41, J 290), with --J=back --da=0.001 --M=49,57 and --mstep at every D from D 19 to 15, and with --J=next --da=0.002 --M=49,57 at D 14.
rise does not repeat a solve whose state is still in OUT/states, so a stopped run goes on where it was.
rise solves D at (M1, J) and (M1, J2) with J2 at least 15 % of J2 above J, goes on the same way while the J step is above 1e-7, then solves the upper J at
a - 0.002 and at M2.  Its J step and M step are both at a.  It exits 1 and writes no row where a step is above 1e-6.  It was run at D 13 and below."""
import csv
import glob
import math
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

import numpy as np

import six_solve as S
from six_walk import guess

NODE_HEAD = ["solution", "D", "kind", "Delta", "M", "J", "a", "M_step", "J_step", "seconds"]
A_HEAD = ["solution", "D", "a", "J_step", "a_other", "J_step_other", "J", "a_difference"]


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


def six_miss(rows, D, Delta):
    """Delta minus the polynomial in x through the six rows nearest above D (nodes and low); None with fewer than six"""
    up = sorted({float(r["D"]): float(r["Delta"]) for r in rows if r["D"] != "inf" and float(r["D"]) > float(D)}.items())[:6]
    if len(up) < 6: return None
    X, x = [1 / (v - 2) for v, _ in up], S.x_of(D)
    return float(Delta) - sum(up[i][1] * math.prod((x - X[j]) / (X[i] - X[j]) for j in range(6) if j != i) for i in range(6))


def predict(out, known, D, M, J, a):
    """the start of D at a: OUT/start/low_D<D>.txt where there is one, else the quadratic in x through the three states nearest in x, the
    coefficients of each taken as they are, at its own a (re-expanding a state to a larger a blows up its high powers)"""
    given = f"{out}/start/low_D{D}.txt"
    if os.path.exists(given): return S.load(given, M, J, a)
    x = S.x_of(D)
    near = sorted(known, key=lambda k: abs(k[0] - x))[:3]
    states = []
    for _, p in near:
        _, _, _, w, Y, Z = S.L.read(p)
        states.append((w, S.L.fit(Y, M, J), S.L.fit(Z, M, J)))
    X = [k[0] for k in near]
    c = [np.prod([(x - X[j]) / (X[i] - X[j]) for j in range(len(X)) if j != i]) for i in range(len(X))]
    return tuple(sum(ci * s[n] for ci, s in zip(c, states)) for n in range(3))


def trial(out, D, M, J, a, start):
    """the solves at J and J + 40 from the start (w, Y, Z); those that converged"""
    recs = []
    for J2 in (J, J + 40):
        rec = S.solve(out, D, M, J2, a, S.load(recs[-1]["path"], M, J2, a) if recs else start)
        if not rec["path"]:
            print(f"D {D} M {M} J {J2} a {a:g}: no solve, exit {rec['exit']}", flush=True)
            break
        recs.append(rec)
        print(f"D {D} M {M} J {J2} a {a:g}: Delta {rec['Delta']:.14f}  A {rec['A']:.9f}  {rec['seconds']:.0f} s"
              + (f"  change {change(rec, recs[-2]):+.2e}" if len(recs) > 1 else ""), flush=True)
    return recs


def low(out, path, Ds, first, Ms, J0, a, da, mstep):
    known = [(S.x_of(D), state(out, D)) for D in first]
    done = {}
    if os.path.exists(path):
        with open(path) as f: done = {r["D"]: r for r in csv.DictReader(f) if r["kind"] == "low"}
    for D in done: known.append((S.x_of(D), state(out, D)))
    other_a = os.path.join(os.path.dirname(path), "low_six_a.csv")
    if da and os.path.exists(other_a):                                                  # go on from the a of the lowest D that has two
        with open(other_a) as f: two = [r["D"] for r in csv.DictReader(f)]
        if two: a = float(done[min(two, key=float)]["a"])
    if J0 in ("last", "back", "next"):
        J1, J2 = (int(done[D]["J"]) for D in sorted(done, key=float)[:2])
        J0 = J1 - (40 if J0 == "back" else 0) if J0 != "next" else J1 + max(0, J1 - J2 - 40)
    lowest = done[min(done, key=float)] if done else None
    if lowest and lowest["M_step"]:                                                     # a row with a step in M holds the larger M
        M = int(lowest["M"])
        Ms = [M, M + 8] if float(lowest["M_step"]) > 1e-7 else [M - 8, M]
    for D in Ds:
        if D in done: continue
        x, t0 = S.x_of(D), time.time()
        new = round(a + da, 6)
        g = predict(out, known, D, Ms[0], J0, new)
        tries = [trial(out, D, Ms[0], J0, new, g)]
        if not tries[0]: return 1
        rec = tries[0][0]
        miss = float(max(abs(rec["omega"] - g[0]) / rec["omega"], abs(rec["A"] - abs(g[1][0, 0])) / rec["A"]))
        print(f"D {D}: miss of the start {miss:.1e}", flush=True)
        if miss > 0.004:
            for r in tries[0]: os.replace(r["path"], r["path"] + ".rejected")
            return 1
        if da: tries.append(trial(out, D, Ms[0], J0, a, S.load(tries[0][-1]["path"], Ms[0], J0, a)))
        full = [t for t in tries if len(t) == 2]
        if not full: return 1
        best = list(min(full, key=lambda t: abs(change(t[1], t[0]))))
        av, J = best[0]["a"], J0 + 40
        dJ = change(best[1], best[0])
        while abs(dJ) > 1e-9:
            if time.time() - t0 > 10800:
                print(f"D {D}: above 3 h with a J step of {abs(dJ):.1e} at J {J}", flush=True)
                return 1
            if J >= J0 + 400:
                print(f"D {D}: J step {abs(dJ):.1e} still above 1e-9 at J {J}", flush=True)
                return 1
            J += 40
            r = S.solve(out, D, Ms[0], J, av, S.load(best[-1]["path"], Ms[0], J, av))
            if not r["path"]:
                print(f"D {D} M {Ms[0]} J {J}: no solve, exit {r['exit']}", flush=True)
                return 1
            dJ = change(r, best[-1])
            best.append(r)
            print(f"D {D} M {Ms[0]} J {J} a {av:g}: Delta {r['Delta']:.14f}  change {dJ:+.2e}  {r['seconds']:.0f} s", flush=True)
        kept = best[-1]
        other = next((t for t in full if t[0]["a"] != av), None)
        if other and J > J0 + 40:                                                       # the other a at the same J
            r = S.solve(out, D, Ms[0], J, other[0]["a"], S.load(other[-1]["path"], Ms[0], J, other[0]["a"]))
            if r["path"]:
                other.append(r)
                print(f"D {D} M {Ms[0]} J {J} a {r['a']:g}: Delta {r['Delta']:.14f}  {r['seconds']:.0f} s", flush=True)
        dM = ""
        if D in mstep:
            r = S.solve(out, D, Ms[1], J, av, S.load(best[-1]["path"], Ms[1], J, av))
            if not r["path"]:
                print(f"D {D} M {Ms[1]} J {J}: no solve, exit {r['exit']}", flush=True)
                return 1
            dM = f"{abs(change(r, best[-1])):.1e}"
            best.append(r)
            print(f"D {D} M {Ms[1]} J {J} a {av:g}: Delta {r['Delta']:.14f}  M step {dM}  {r['seconds']:.0f} s", flush=True)
        every = best + [r for t in tries for r in t if r not in best]
        with open(path) as f: miss6 = six_miss(list(csv.DictReader(f)), D, best[-1]["Delta"])
        if miss6 is not None:
            print(f"D {D}: miss of the polynomial through the six points above {miss6:+.1e}", flush=True)
            if abs(miss6) > 2e-4: return 1
        add(path, NODE_HEAD, [6, D, "low", f"{best[-1]['Delta']:.14f}", best[-1]["M"], J, f"{av:g}", dM, f"{abs(dJ):.1e}",
                              f"{sum(r['seconds'] for r in every):.0f}"])
        if other:
            at = other[-1]["J"]
            diff = change(next(r for r in best if r["J"] == at), other[-1])
            add(other_a, A_HEAD, [6, D, f"{av:g}", f"{abs(change(best[1], best[0])):.1e}", f"{other[0]['a']:g}",
                                  f"{abs(change(other[1], other[0])):.1e}", at, f"{diff:+.1e}"])
            print(f"D {D}: a {av:g} kept; Delta differs from a {other[0]['a']:g} at J {at} by {diff:+.1e}", flush=True)
        for r in every:
            if r is not best[-1] and os.path.exists(r["path"]): os.remove(r["path"])
        known.append((x, best[-1]["path"]))
        a = av
        if float(dM or 0) > 1e-7:
            Ms = [Ms[1], Ms[1] + 8]
            print(f"M step {dM} above 1e-7: M {Ms[0]} from the next D", flush=True)
    return 0


def more_m(out, path, Ds):
    """the step in M of the low rows of Ds that have none: one solve at M + 8 and the row's J and a, from the row's state"""
    with open(path) as f: rows = list(csv.DictReader(f))
    for row in rows:
        D = row["D"]
        if row["kind"] != "low" or D not in Ds or row["M_step"]: continue
        M, J, a = int(row["M"]) + 8, int(row["J"]), float(row["a"])
        src = f"{out}/states/s6_D{D}_M{row['M']}_J{J}_a{a:g}.txt"
        rec = S.solve(out, D, M, J, a, S.load(src, M, J, a))
        if not rec["path"]:
            print(f"D {D} M {M} J {J}: no solve, exit {rec['exit']}", flush=True)
            return 1
        dM = change(rec, dict(path=src))
        row.update(Delta=f"{rec['Delta']:.14f}", M=M, M_step=f"{abs(dM):.1e}", seconds=f"{float(row['seconds']) + rec['seconds']:.0f}")
        with open(path + ".part", "w") as f:
            w = csv.DictWriter(f, NODE_HEAD, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        os.replace(path + ".part", path)
        os.remove(src)
        print(f"D {D} M {M} J {J} a {a:g}: Delta {rec['Delta']:.14f}  M step {dM:+.1e}  {rec['seconds']:.0f} s", flush=True)
    return 0


def lowcheck(path, mutate):
    with open(path) as f: rows = list(csv.DictReader(f))
    lows = [r for r in rows if r["kind"] == "low"]
    if mutate == "point":
        lows[-1]["Delta"] = repr(float(lows[-1]["Delta"]) + 0.02)
        print(f"mutated: low D {lows[-1]['D']} moved by 0.02")
    if mutate == "inside":
        r = sorted(lows, key=lambda r: float(r["D"]))[len(lows) // 2]
        r["Delta"] = repr(float(r["Delta"]) + 1e-5)
        print(f"mutated: low D {r['D']} moved by 1e-5")
    nodes_of = [r for r in rows if r["kind"] == "node" and r["D"] != "inf"]
    nodes = sorted(nodes_of, key=lambda r: float(r["D"]))[:3]
    seq = nodes[::-1] + sorted(lows, key=lambda r: -float(r["D"]))
    bad = 0
    for i in range(3, len(seq)):
        X = [S.x_of(r["D"]) for r in seq[i - 3:i]]
        x = S.x_of(seq[i]["D"])
        poly = sum(float(seq[i - 3 + k]["Delta"]) * math.prod((x - v) / (X[k] - v) for v in X if v != X[k]) for k in range(3))
        miss = float(seq[i]["Delta"]) - poly
        bad += abs(miss) > 5e-3
        print(f"D {seq[i]['D']}: Delta {float(seq[i]['Delta']):.10f}  from the three before {miss:+.1e}{'  FAILS' if abs(miss) > 5e-3 else ''}")
    for r in seq[3:]:
        miss = six_miss(nodes_of + lows, r["D"], r["Delta"])
        if miss is None: continue
        bad += abs(miss) > 2e-4
        print(f"D {r['D']}: from the six above {miss:+.1e}{'  FAILS' if abs(miss) > 2e-4 else ''}")
    pts = {float(r["D"]): float(r["Delta"]) for r in nodes_of + lows}
    for D in sorted((float(r["D"]) for r in lows), reverse=True):               # each low point left out once
        near = sorted((v for v in pts if v != D), key=lambda v: abs(S.x_of(v) - S.x_of(D)))[:6]
        if min(near) > D: continue
        X, x = {v: S.x_of(v) for v in near}, S.x_of(D)
        miss = pts[D] - sum(pts[u] * math.prod((x - X[v]) / (X[u] - X[v]) for v in near if v != u) for u in near)
        bad += abs(miss) > 1e-6
        print(f"D {D:g}: left out, from the six nearest {miss:+.1e}{'  FAILS' if abs(miss) > 1e-6 else ''}")
    print(f"{len(seq) - 3} low points, {bad} misses above the bounds")
    return int(bad > 0 or len(seq) == 3)


def wider(J):
    """the next J, at least 15 % of itself above J, in steps of 40"""
    return J + 40 * math.ceil((J / 0.85 - J) / 40)


def tail(path):
    """the largest coefficient of Y and Z in the 20 powers up to 0.7 J and up to J"""
    _, J, _, _, Y, Z = S.L.read(path)
    size = lambda k: max(float(np.abs(np.asarray(v[j], dtype=complex)).max()) for v in (Y, Z) for j in range(k - 19, k + 1))
    return size(int(0.7 * J)), size(J)


def left(out, D, M, J, a):
    """the record of a solve that a stopped rise left: its state, and its seconds from solver.log; None where there is none"""
    dst = f"{out}/states/s6_D{D}_M{M}_J{J}_a{a:.6g}.txt"
    if not os.path.exists(dst): return None
    with open(f"{out}/solver.log") as f: secs = re.findall(rf"^== D {re.escape(D)} M {M} J {J} a {re.escape(repr(a))}: exit 0, (\d+) s", f.read(), re.M)
    if not secs: return None
    _, _, _, w, Y, _ = S.L.read(dst)
    return dict(D=D, M=M, J=J, a=a, seconds=float(secs[-1]), path=dst, omega=w, Delta=2 * math.pi / w, A=abs(complex(Y[0, 0])))


def rise(out, path, D, first, Ms, J0, a):
    """one row of kind low at an a given by hand: J0 and wider(J0), then the a 0.002 below and Ms[1] at the upper J"""
    known = [(S.x_of(D), state(out, D)) for D in first]
    with open(path) as f: rows = list(csv.DictReader(f))
    if any(r["D"] == D and r["kind"] == "low" for r in rows): return 0
    known += [(S.x_of(r["D"]), state(out, r["D"])) for r in rows if r["kind"] == "low"]
    start, recs = predict(out, known, D, Ms[0], J0, a), []

    def take(M, J, av, r):
        if not r["path"]:
            print(f"D {D} M {M} J {J} a {av:g}: no solve, exit {r['exit']}", flush=True)
            sys.exit(1)
        recs.append(r)
        r["tail"] = tail(r["path"])
        print(f"D {D} M {M} J {J} a {av:g}: coefficients {r['tail'][0]:.1e} at 0.7 J, {r['tail'][1]:.1e} at J")
        print(f"D {D} M {M} J {J} a {av:g}: Delta {r['Delta']:.14f}  A {r['A']:.9f}  {r['seconds']:.0f} s"
              + (f"  change {change(r, recs[-2]):+.2e}" if len(recs) > 1 else ""), flush=True)
        return r

    def solve(M, J, av, guess):
        return take(M, J, av, left(out, D, M, J, av) or S.solve(out, D, M, J, av, guess()))

    low_J = solve(Ms[0], J0, a, lambda: start)
    miss = float(abs(low_J["omega"] - start[0]) / low_J["omega"])
    print(f"D {D}: miss of the start {miss:.1e}", flush=True)
    if miss > 0.004:
        os.replace(low_J["path"], low_J["path"] + ".rejected")
        return 1
    while True:
        J = wider(int(low_J["J"]))
        up = solve(Ms[0], J, a, lambda: S.load(low_J["path"], Ms[0], J, a))
        dJ = change(up, low_J)
        if abs(dJ) <= 1e-7: break
        if J > J0 + 700:
            print(f"D {D}: J step {abs(dJ):.1e} still above 1e-7 at J {J}", flush=True)
            return 1
        low_J = up
    other_a = round(a - 0.002, 6)
    pair = [(Ms[0], J, other_a), (Ms[1], J, a)]
    with ThreadPoolExecutor(2) as pool:  # two solves of S.THREADS threads each
        runs = [left(out, D, *k) or pool.submit(S.solve, out, D, *k, S.load(up["path"], *k)) for k in pair]
        other, last = [take(*k, r if isinstance(r, dict) else r.result()) for k, r in zip(pair, runs)]
    diff, dM = change(up, other), abs(change(last, up))
    miss6 = six_miss(rows, D, last["Delta"])
    print(f"D {D}: J step {abs(dJ):.1e} from J {low_J['J']} to {J}, M step {dM:.1e}, a difference {diff:+.1e}"
          + ("" if miss6 is None else f", miss of the polynomial through the six points above {miss6:+.1e}"), flush=True)
    if abs(dJ) > 1e-6 or dM > 1e-6 or (miss6 is not None and abs(miss6) > 2e-4): return 1
    add(path, NODE_HEAD, [6, D, "low", f"{last['Delta']:.14f}", Ms[1], J, f"{a:g}", f"{dM:.1e}", f"{abs(dJ):.1e}",
                          f"{sum(r['seconds'] for r in recs):.0f}"])
    add(os.path.join(os.path.dirname(path), "low_six_a.csv"), A_HEAD, [6, D, f"{a:g}", f"{abs(dJ):.1e}", f"{other_a:g}", "", J, f"{diff:+.1e}"])
    for r in recs:
        if r is not last and os.path.exists(r["path"]): os.remove(r["path"])
    return 0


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
        sys.exit(low(os.path.abspath(args[1]), args[2], args[3:], kw["from"].split(","), ints("M", "41,49"), kw.get("J") if kw.get("J") in ("last", "back", "next") else int(kw.get("J", 170)),
                     float(kw.get("a", 0.05)), float(kw.get("da", 0.002)), kw.get("mstep", "").split(",")))
    elif args[0] == "rise":
        sys.exit(rise(os.path.abspath(args[1]), args[2], args[3], kw["from"].split(","), ints("M", "57,65"), int(kw["J"]), a))
    elif args[0] == "mstep":
        sys.exit(more_m(os.path.abspath(args[1]), args[2], args[3:]))
    elif args[0] == "lowcheck":
        sys.exit(lowcheck(args[1], kw.get("mutate")))
    else:
        sys.exit(__doc__)
