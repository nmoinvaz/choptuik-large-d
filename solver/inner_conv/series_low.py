#!/usr/bin/env python3
"""series_low.py: solutions of D = infinity followed to low D with the center series, ladder_newton_n.cpp (#1326).

    series_low.py walk OUT SOL D... --seed=DIR      solve at each D in turn (D as written is the D solved, at most six digits)
    series_low.py raise OUT SOL D...                8 more harmonics at a walked point; its J step stays the one measured before
    series_low.py table OUT... --write=CSV          the points that count, from each OUT/walk.jsonl; exit 1 if a check fails
        [--main=CSV] [--skip=CSV] [--mutate=jump|main|step|state]       --skip leaves out the rows that CSV has

At each D three solves: (M 33, J), (M 41, J) and (M 41, J + 40), at a = --a (0.08), the last two started from the one before.  J starts at --J (170) and goes up by 40 when the last J step is
above --aim (1e-8), and the point is redone at once while it is 1e-6 or more (to J --Jmax, 610).  The first solve starts from the polynomial in x = 1/(D - 2) through the (33, J) states of the four nearest points; the first points
start from the M 17 states in --seed (from all its states if none is at M 17).  A point is not taken when its omega or first coefficient miss the prediction by more than 0.4%, or a solve fails;
the step in x is then halved.  --Jfix sets J whatever the last record had and --Jmin only raises it; a D that
already has a state starts from its largest J.  --M (33) sets the lower harmonic number of the three solves; the other two have 8 more, and the value is
theirs.  --par runs the three at once, each from the prediction.  OUT/threads, if present, gives the solver's threads at each solve.
A solve that stops with "too large for IL" is run again by OUT/bin/ladder_newton_e3, if present (built with -DFL=6 -DIL=3).
OUT/bin/ladder_newton_e may be the double-double build (-DDDNUM, ladder_dd.h).  --dJ (40) is J's step; at J near 1000 and above 40 powers are too few to measure one.
OUT/tol, if present, gives the step below which a solve ends (1e-12).

A point counts in the table when (1) the M step and the J step each move Delta by less than 1e-6, (2) the cubic in x through the four nearest other
points of its solution meets its Delta to 1e-3 (at the two ends the check is one-sided and the limit 1e-2), and (3) where --main has a solved value of
this solution at the same D that did not come from this file, the two agree to 1e-5.  Columns are those of hp/data/points_series.csv: Delta at (M 41, J + 40), error the larger of
the two steps, constraint the largest residual of conv_v.py's equations on that state over the powers below 30 (code that shares nothing with the
solver; above those float64 cancellation swamps it; limit 1e-8), seconds of the last solve.

The committed file, from a clone of choptuik-large-d-raw beside this repository (git clone https://github.com/nmoinvaz/choptuik-large-d-raw
../choptuik-large-d-raw), run from the root; --main takes hp/data/solutions_all_D.csv of the main branch:

    python3 solver/inner_conv/series_low.py table ../choptuik-large-d-raw/I1326-series-low-macm3 --write=hp/data/points_series_low.csv \
        --main=hp/data/solutions_all_D.csv

Solution 4 from D 30 down, at a = 0.07 (at 0.08, J 200 is off by 1.7e-3 in Delta at D 22), with --write=hp/data/points_series_s4low.csv for its table:

    python3 series_low.py walk OUT 4 22 24 26 28 30 20.5 20 19 ... --seed=SEEDS --J=200 --a=0.07 --aim=1e-7
    python3 series_low.py walk OUT 4 11 10 --seed=SEEDS --a=0.07 --aim=1e-7 --Jmin=800 --Jmax=960 --par
    python3 series_low.py raise OUT 4 11 10

The committed file, from the clone of choptuik-large-d-raw, run from the root:

    python3 solver/inner_conv/series_low.py table ../choptuik-large-d-raw/I1326-s4-low-macm3 --write=hp/data/points_series_s4low.csv

Solution 3 below D 9.4 with the double-double build, OUT/threads 4 and OUT/tol 1e-7; the start is the first command's folder:

    python3 series_low.py walk OUT 3 9.1 8.5 --seed=none --aim=1e-7 --Jmin=1000 --Jmax=1500 --dJ=100
    python3 series_low.py walk OUT 3 8.2 7.9 --seed=none --aim=1e-7 --Jmin=1400 --Jmax=2400 --dJ=150
    python3 series_low.py walk OUT 3 7.6 --seed=none --aim=1e-7 --Jmin=1900 --Jmax=3200 --dJ=200

    python3 solver/inner_conv/series_low.py table ../choptuik-large-d-raw/I1326-lowd-mm5/series/s3 --write=hp/data/points_series_s3low.csv \
        --skip=hp/data/points_series_low.csv
"""
import collections
import csv
import glob
import gzip
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

import numpy as np

import ladder_n as L
from conv_v import ConvV, revar

HEAD = ["solution", "D", "Delta", "form", "M", "J", "a", "error", "J_step", "constraint", "seconds"]


def x_of(D):
    return 1 / (float(D) - 2)


def D_of(x):
    return f"{2 + 1 / x:.6g}"


def load(path, M, J, a):
    """a state as (w, Y, Z) at this M, J and a.  Going to a larger a, the re-expansion multiplies an error in power k by up to (a/a0)^k, so only
    the first 60 powers are taken."""
    M0, J0, a0, w, Y, Z = L.read(path)
    if a > a0: Y, Z = Y[:61], Z[:61]
    if a != a0: Y, Z = revar(Y, a0, a, J), revar(Z, a0, a, J)
    return w, L.fit(Y, M, J), L.fit(Z, M, J)


def predict(known, x, M, J, a):
    """the polynomial in x through the four states of known [(x, path)] nearest to x"""
    near = sorted(known, key=lambda k: abs(k[0] - x))[:4]
    X = [k[0] for k in near]
    states = [load(p, M, J, a) for _, p in near]
    c = [np.prod([(x - X[j]) / (X[i] - X[j]) for j in range(len(X)) if j != i]) for i in range(len(X))]
    return tuple(sum(ci * s[n] for ci, s in zip(c, states)) for n in range(3))


def solve(out, sol, D, M, J, a, guess):
    """returns (state path, record) or (None, record)"""
    dst = f"{out}/states/s{sol}_D{D}_M{M}_J{J}.txt"
    L.write(dst + ".in", M, J, a, guess[0], guess[1], guess[2])
    threads = "2"
    if os.path.exists(f"{out}/threads"):
        with open(f"{out}/threads") as f: threads = f.read().strip()
    tol = "1e-12"
    if os.path.exists(f"{out}/tol"):
        with open(f"{out}/tol") as f: tol = f.read().strip()
    exe = os.path.join(out, "bin", "ladder_newton_e")
    t = time.time()
    run = lambda e: subprocess.run(["/usr/bin/time", "-l", "nice", "-n", "12", e, dst + ".in", dst + ".part", str(Decimal(D) - 2), "0", threads, "20", tol], capture_output=True, text=True)
    r = run(exe)
    wide = r.returncode != 0 and "too large for IL" in r.stdout and os.path.exists(exe + "3")
    if wide: r = run(exe + "3")
    sec = time.time() - t
    os.remove(dst + ".in")
    with open(f"{out}/solver.log", "a") as f: f.write(f"== solution {sol} D {D} M {M} J {J} a {a:g} threads {threads}: exit {r.returncode}, {sec:.0f} s\n{r.stdout}{r.stderr}")
    rss = re.search(r"(\d+)\s+maximum resident set size", r.stderr)        # macOS's time counts bytes
    rec = dict(M=M, J=J, wide=wide, seconds=round(sec, 1), maxrss_MB=int(rss[1]) >> 20 if rss else None, steps=len(re.findall(r"^it ", r.stdout, re.M)), exit=r.returncode)
    if r.returncode: return None, rec
    os.replace(dst + ".part", dst)
    with open(dst) as f: head = f.read(4000).split()
    _, _, _, w, Y, _ = L.read(dst)
    rec.update(omega=head[3], Delta=2 * math.pi / w, A=abs(complex(Y[0, 0])))
    return dst, rec


def passes(r):
    return abs(r["M_step"]) < 1e-6 and abs(r["J_step"]) < 1e-6


def walk(out, sol, Ds, seed, a, J, aim, Jfix=0, Jmin=0, Jmax=610, M=33, par=False, dJ=40):
    os.makedirs(f"{out}/states", exist_ok=True)
    log = f"{out}/walk.jsonl"
    hist = {0: []}                                                     # the states solved at (33, J): [(x, state path)]
    done = []
    if os.path.exists(log):
        with open(log) as f: done = [r for r in map(json.loads, f) if r["solution"] == sol and passes(r)]
    for r in done:
        hist[0].append((x_of(r["D"]), f"{out}/states/{r['states'][0]}"))
        J = r["J"] - (0 if abs(r["J_step"]) > aim else dJ)
    J = max(J, Jmin)
    if Jfix: J = Jfix
    seeds = []
    for p in glob.glob(f"{seed}/s{sol}_D*_M17_*.txt") or glob.glob(f"{seed}/s{sol}_D*_M*.txt"):
        m = re.search(r"_D([0-9.]+)_M", p)
        if m: seeds.append((x_of(m[1]), p))
    todo = list(Ds)
    solved = {}                                                        # this run's solves: a point done again reuses one
    while todo:
        D = todo.pop(0)
        x = x_of(D)
        if any(r["D"] == D for r in done): continue
        states, recs = [], []
        triple = ((M, J), (M + 8, J), (M + 8, J + dJ))
        known = hist[0] if len(hist[0]) >= 3 else hist[0] + [s for s in seeds if all(abs(s[0] - o[0]) > 1e-9 for o in hist[0])]
        own = glob.glob(f"{out}/states/s{sol}_D{D}_M*_J*.txt")              # this D solved before, at a smaller J: the best start
        best = max(own, key=lambda p: int(re.search(r"_J(\d+)", p)[1])) if own else None
        start = lambda Mn, Jn: load(best, Mn, Jn, a) if best else predict(known, x, Mn, Jn, a)
        guess0 = predict(known, x, M, J, a)
        if par:                                                            # the three solves side by side
            new = [k for k in triple if (D, *k) not in solved]
            with ThreadPoolExecutor(3) as pool:
                for k, got in zip(new, pool.map(lambda k, g: solve(out, sol, D, *k, a, g), new, [start(*k) for k in new])):
                    solved[(D, *k)] = got
        for n, k in enumerate(triple):                                     # the state just solved is far closer than any prediction
            if (D, *k) not in solved: solved[(D, *k)] = solve(out, sol, D, *k, a, load(states[-1], *k, a) if n else start(*k))
            path, rec = solved[(D, *k)]
            recs.append(rec)
            if path is None: break
            states.append(path)
        miss = None
        if len(states) == 3:
            w, A = float(recs[0]["omega"]), recs[0]["A"]
            miss = max(abs(w - guess0[0]) / w, abs(A - abs(guess0[1][0, 0])) / A)
        tol = 0.004 if len(hist[0]) > 2 else 0.01
        if miss is None or miss > tol:
            why = f"no solve, exit {recs[-1]['exit']}" if miss is None else f"{miss:.1e} from the prediction"
            print(f"solution {sol} D {D}: not taken, {why}", flush=True)
            solved = {k: v for k, v in solved.items() if k[0] != D}
            for p in states: os.replace(p, p + ".rejected")
            if not hist[0]: return
            below = min(hist[0], key=lambda k: abs(k[0] - x))[0]
            mid = (below + x) / 2
            if abs(mid - below) < 2e-4: print(f"solution {sol}: stopped before D {D}", flush=True); return
            todo = [D_of(mid), D] + todo
            continue
        d33, d41, d = (r["Delta"] for r in recs)
        Ms, Js = d41 - d33, d - d41
        if abs(Js) >= 1e-6 and J + 2 * dJ <= Jmax:                            # the point again at a larger J
            print(f"solution {sol} D {D}: J step {Js:+.1e} at J {J + dJ}, again", flush=True)
            J += dJ
            todo = [D] + todo
            continue
        rec = dict(solution=sol, D=D, Delta=f"{d:.12f}", M_step=Ms, J_step=Js, M=M + 8, J=J + dJ, a=a, miss=miss, states=[os.path.basename(p) for p in states],
                   solves=recs, utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
        with open(log, "a") as f: f.write(json.dumps(rec) + "\n")
        print(f"solution {sol} D {D}: Delta {d:.12f}  M step {Ms:+.1e}  J step {Js:+.1e}  J {J + dJ}  miss {miss:.1e}  "
              f"{'/'.join(str(r['steps']) for r in recs)} steps  {'/'.join(format(r['seconds'], '.0f') for r in recs)} s", flush=True)
        hist[0].append((x, states[0]))
        done.append(rec)
        J = J + dJ if abs(Js) > aim else J


def raise_M(out, sol, Ds):
    """8 more harmonics at a recorded point's last J: the new value takes the point's place, the M step is from the old one"""
    log = f"{out}/walk.jsonl"
    for D in Ds:
        def point():
            with open(log) as f: recs = [json.loads(line) for line in f]
            return recs, max(i for i, r in enumerate(recs) if (r["solution"], r["D"]) == (sol, D))
        recs, i = point()
        r = recs[i]
        M, J, a = r["M"] + 8, r["J"], r["a"]
        path, rec = solve(out, sol, D, M, J, a, load(f"{out}/states/{r['states'][2]}", M, J, a))
        if path is None:
            print(f"solution {sol} D {D}: no solve at M {M}, exit {rec['exit']}", flush=True)
            return 1
        recs, i = point()                                              # a walk may have added points meanwhile
        d, Ms = rec["Delta"], rec["Delta"] - r["solves"][2]["Delta"]
        recs[i] = dict(r, Delta=f"{d:.12f}", M_step=Ms, M=M, states=[r["states"][0], r["states"][2], os.path.basename(path)],
                       solves=[r["solves"][0], r["solves"][2], rec], utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()))
        with open(log + ".tmp", "w") as f: f.writelines(json.dumps(v) + "\n" for v in recs)
        os.replace(log + ".tmp", log)
        print(f"solution {sol} D {D}: Delta {d:.12f}  M {M} step {Ms:+.1e}  J {J}  {rec['steps']} steps  {rec['seconds']:.0f} s", flush=True)


def constraint(rec, mutate):
    """the largest residual of conv_v.py's equations on the point's last state, over the powers below 30: at higher powers float64 cancels"""
    path = rec["last"]
    if not os.path.exists(path):                                        # the raw folder holds the states gzipped
        with tempfile.NamedTemporaryFile("wb", suffix=".txt", delete=False) as f: f.write(gzip.open(path + ".gz").read())
        path = f.name
    M, J, a, w, Y, Z = L.read(path)
    if path != rec["last"]: os.remove(path)
    if mutate == "state": Y[3, 0] *= 1 + 1e-6
    s = ConvV(M, 30, a, x_of(rec["D"]))
    r = s.res(s.pack(L.turn(Y[:31], np.pi / 2), L.turn(Z[:31], np.pi / 2), w))[:-1]
    return float(np.abs(r).reshape(2, 31, s.K, 2)[:, :30].max())


def table(outs, write, main, mutate, skip=None):
    pts = {}
    for out in outs:
        with open(f"{out}/walk.jsonl") as f:
            for r in map(json.loads, f): pts[r["solution"], r["D"]] = dict(r, last=f"{out}/states/{r['states'][2]}")
    pts = sorted(pts.values(), key=lambda r: (r["solution"], -float(r["D"])))
    for sol, n in sorted(collections.Counter(r["solution"] for r in pts).items()):
        if n < 5: print(f"solution {sol}: {n} point(s), too few for the continuation test, left out")
    pts = [r for r in pts if sum(o["solution"] == r["solution"] for o in pts) >= 5]
    ref = {}
    if main:
        with open(main) as f:
            for r in csv.DictReader(f):
                if r["grade"] == "solved" and r["D"] != "inf" and r.get("source") != "points_series_low.csv": ref.setdefault((int(r["solution"]), Decimal(r["D"])), []).append(float(r["Delta"]))
    values = {(r["solution"], r["D"]): float(r["Delta"]) for r in pts}
    if mutate:
        r = pts[len(pts) // 2]
        k = (r["solution"], r["D"])
        if mutate == "jump": values[k] += 1e-2
        if mutate == "step": r["J_step"] = 2e-6
        if mutate == "main":
            k = next((r["solution"], r["D"]) for r in pts if (r["solution"], Decimal(r["D"])) in ref)
            values[k] += 3e-5
    rows, failed, compared = [], [], 0
    for r in pts:
        sol, D, x = r["solution"], r["D"], x_of(r["D"])
        bad = []
        if not passes(r): bad.append("step")
        others = [(x_of(o["D"]), values[sol, o["D"]]) for o in pts if o["solution"] == sol and o["D"] != D and passes(o)]
        near = sorted(others, key=lambda o: abs(o[0] - x))[:4]
        pred = sum(v * np.prod([(x - b[0]) / (u - b[0]) for b in near if b[0] != u]) for u, v in near)
        inside = min(o[0] for o in others) < x < max(o[0] for o in others)
        cont = float(values[sol, D] - pred)
        if len(near) < 4 or not abs(cont) < (1e-3 if inside else 1e-2): bad.append("continuation")
        agree = ""
        if (sol, Decimal(D)) in ref:
            compared += 1
            diff = min((values[sol, D] - v for v in ref[sol, Decimal(D)]), key=abs)
            agree = f"  main {diff:+.1e}"
            if not abs(diff) < 1e-5: bad.append("main")
        res = constraint(r, mutate)
        if not res < 1e-8: bad.append("constraint")
        print(f"solution {sol} D {D}: Delta {values[sol, D]:.12f}  M {r['M_step']:+.1e}  J {r['J_step']:+.1e}  leave-one-out {cont:+.1e}{'' if inside else ' (end)'}{agree}"
              f"  constraint {res:.1e}{'  FAILS ' + ','.join(bad) if bad else ''}", flush=True)
        if bad: failed.append((sol, D, bad))
        else:
            rows.append([sol, D, f"{values[sol, D]:.12f}", "series", r["M"], r["J"], f"{r['a']:g}", f"{r.get('error', max(abs(r['M_step']), abs(r['J_step']))):.1e}",
                         f"{abs(r['J_step']):.1e}", f"{res:.1e}", f"{r['solves'][2]['seconds']:.0f}"])
    if skip:
        with open(skip) as f: have = {(int(r["solution"]), Decimal(r["D"])) for r in csv.DictReader(f)}
        rows = [r for r in rows if (r[0], Decimal(r[1])) not in have]
    if write:
        with open(write, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + rows)
    print(f"{len(rows)} points count, {len(failed)} fail, {compared} compared with main")
    return failed


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[0] == "walk":
        out = os.path.abspath(args[1])
        walk(out, int(args[2]), args[3:], kw["seed"], float(kw.get("a", 0.08)), int(kw.get("J", 170)), float(kw.get("aim", 1e-8)), int(kw.get("Jfix", 0)),
             int(kw.get("Jmin", 0)), int(kw.get("Jmax", 610)), int(kw.get("M", 33)), "par" in kw, int(kw.get("dJ", 40)))
    elif args[0] == "raise":
        sys.exit(raise_M(os.path.abspath(args[1]), int(args[2]), args[3:]))
    elif args[0] == "table":
        sys.exit(1 if table(args[1:], kw.get("write"), kw.get("main"), kw.get("mutate"), kw.get("skip")) else 0)
    else:
        sys.exit(__doc__)
