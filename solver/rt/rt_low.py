#!/usr/bin/env python3
"""rt_low.py: a solution followed down in D with the shooting solver of RT's equations, the constraint joined to the weak directions (#1326).

    rt_low.py seed OUT SOL D=STATE... --exe=PATH [--M=48] [--nodes=...]      the first states, from rt_shoot_map.py's files
    rt_low.py walk OUT SOL D... --exe=PATH [--M=48] [--top=1e-6] [--constraint=1e-6] [--threads=4] [--order=6] [--nodes=...] [--noise=...] [--min=0.002] [--min_ln=0.05] [--by=1/D|eps|ln] [--taper=k]
    rt_low.py fine OUT SOL D... --exe=PATH                          the walk's points again on the next number of points
    rt_low.py coarse OUT SOL D... --exe=PATH                        the same on the number of points below the walk's
    rt_low.py nodes OUT SOL D... --exe=PATH [--nodes=...] [--up=1]  the walk's points again on other nodes, orders and tau_c, and on --up sizes more points
    rt_low.py table OUT... [--write=CSV] [--series=CSV] [--mutate=jump|check|end|constraint]      the points that count; exit 1 if a check fails
    rt_low.py rule [--mutate=swap]      from the repository's root: rule (1) near D 3 tested on stored points of solutions 1 to 3

seed: a mapped state is solved at its D.

walk: OUT/M<M>/ holds the solved states <D>.rts, at least three to begin with.  Each D starts from the polynomial in 1/D through the --order nearest states,
below D 3.5 in eps = sqrt(D - 3) with eps omega_1 in place of omega_1, below D 3.15 the same in ln(D - 3) through nine states (--by sets one of them everywhere).
--taper=k takes the harmonics above k from fewer states, down to three (rtshoot predict), where a high order amplifies what the states have wrong.
`rtshoot newton --noise` solves it; a point is refused when the solve fails or Delta misses the prediction by more than 1e-3 of itself, and the step is then
halved, down to --min in D, below D 3.15 to --min_ln in ln(D - 3).  When the top quarter of the harmonics is above --top (1e-6) or the constraint above --constraint (1e-6), the walk goes on at the next
number of points.  fine, coarse and nodes wait for a point the walk has not reached yet, up to --wait (3600) seconds.  One line of OUT/walk.jsonl a solve.
--slow factors the Jacobian in double-double at every stage, for a point near D 8 that stops at the stage 1e-19.
The nodes go with the number of points (NODES).  Any solve stops at once, with exit code 1, when its end nodes are too far in for its number of points.

A point on 64 points or more counts in the table when
(1) it meets the polynomial in 1/(D - 2), below D 3.5 in sqrt(D - 3), below D 3.15 in ln(D - 3), through its eight nearest neighbors to 2e-5
(1e-3 at the two ends);
(2) every second value that it has agrees to 1e-6: the next lower number of points, another setting (nodes), the series' value at the same D (--series);
(3) it has another setting, whose own constraint is below 1e-6 too, or a series value, or a value on 192 points beside one on 256 with both
constraints below 1e-6 and a step below 1e-7, or it lies between two points that have one of these, and those agree to 1e-6; so the lowest point
needs its own, since rule (1) does not see an error of 1e-4 at an end, and so does one whose other setting breaks the limit of the constraint;
another setting has other nodes and other orders of both end series (--kc, --ks) than the point's own solves, by the commands at the top of the
logs; down to D 3.0021 it weighs the constraint ten times less too (--tau_c 1e-8 for 1e-9);
(4) Delta's error by the equations' rows is below 3e-7, and the constraint below 1e-6.
(5) below D 3.0026, where 192 points no longer keep the constraint: (a) 256 points, their constraint below 1e-6 and the solve's last step below
1e-7 (exit 0 means below --tol, 1e-8); (b) another setting on 256 points, its constraint below 1e-6 and its value within 1e-7; (c) a solve on 192
points within 1e-7, at any constraint, as the measure of what the number of points does.
error is the largest of these differences and that error, for a point without a second setting those of the two points around it.
--mutate: jump moves one value by 1e-4, check moves one second value by 2e-6, end drops the last second setting, constraint raises one
constraint to 2e-6, second those of the lowest point's second values,
own that of a second setting between two others, nodes and orders give the lowest second setting the nodes or the orders of the point itself.  Of the
lowest point, for (5): limit and step raise its constraint and last step, other its second setting's constraint, far moves that value and fewer the
one on 192 points by 2e-7, none leaves the latter out.  Each must fail.
--low=D leaves out the points below D, for the controls while the lowest ones do not count, --skip=D,D those that are steps of the walk only, by name.
--write holds the points that count and no others.  hp/data/points_rt_third.csv is
`table OUT NEW --series=hp/data/points_series_s3low.csv --skip=3.0019 --write=hp/data/points_rt_third.csv`, OUT the folder rt/rtwalk/s3 of raw I1326-lowd-mm5
and NEW the folder s3 of I1326-third96-mm5 in the second raw-data repository, which has the points from D 9.1 to 4.34 on 96 points in time.
From D 3.0017 down a second setting in it differs from the first in the nodes and the orders of the end series only, not in the weight of the constraint,
because with the lighter weight the constraint is expected at 2e-6 to 7e-6 there, over the limit; the table prints "same weight".
hp/data/points_rt_fourth.csv is `table OUT... --series=hp/data/points_log_s4.csv --skip=4.597826,4.249412,3.225,3.175 --write=hp/data/points_rt_fourth.csv`, OUT in this
order: the folder s4walk of raw I1326-low4-mm5 (second repository), the folder s4 of I1326-fourth-checks-mm5 for D 5 on 128 points, and the folder walk of
I1326-s4low-win2 for D 3.8 and below (rt_s4_low.py).  Its first states are log-grid states mapped by log_to_rt.py.
hp/data/points_rt_fifth.csv is `table OUT --series=hp/data/points_log_s5.csv --write=hp/data/points_rt_fifth.csv`, OUT the folder walk of raw
I1326-low5-mm5 in the second repository; it exits 1 when a point fails, and the file holds the others.
"""
import csv
import json
import math
import os
import re
import struct
import subprocess
import sys
import time

HEAD = ["solution", "D", "Delta", "form", "M", "J", "a", "error", "J_step", "constraint", "seconds"]
SIZES = [32, 48, 64, 96, 128, 192, 256]
NODES = {128: "0.06,0.17,0.28,0.385,0.49,0.595,0.7,0.8,0.9", 192: "0.042,0.178,0.284,0.389,0.495,0.6,0.705,0.81,0.915", 256: "0.031,0.17,0.28,0.39,0.5,0.61,0.72,0.83,0.937"}        # nearer to the ends on more points
OTHER = {192: "0.03,0.14,0.25,0.36,0.47,0.58,0.69,0.8,0.925", 256: "0.025,0.14,0.255,0.37,0.485,0.6,0.715,0.83,0.945"}
nodes_of = lambda kw, M: kw.get("nodes") or NODES.get(M, "0.07,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9")
LAST = re.compile(r"^SOLVED.*? D ([0-9.]+) Delta ([0-9.]+) M (\d+); constraint ([0-9.e+-]+), top quarter of harmonics ([0-9.e+-]+), series ends: centre ([0-9.e+-]+), light cone ([0-9.e+-]+)", re.M)


def run(cmd, log, threads):
    t = time.time()
    with open(log, "w") as f:      # written as the solve goes, to be read while it runs
        print(" ".join(cmd), file=f, flush=True)
        code = subprocess.run(["nice", "-n", "8", *cmd], stdout=f, stderr=subprocess.STDOUT, env={**os.environ, "RAYON_NUM_THREADS": str(threads), "VECLIB_MAXIMUM_THREADS": "1"}).returncode
    with open(log) as f: return code, f.read(), time.time() - t


def states(out, M):
    d = f"{out}/M{M}"
    return sorted((float(f[:-4]), f"{d}/{f}") for f in os.listdir(d) if re.fullmatch(r"[0-9.]+\.rts", f)) if os.path.isdir(d) else []


def fits(path):
    """stop on end nodes too far in for the number of points: the end series grow like exp(z), and f64 factors fail from z 20 to 28 on (notes/RT_FORMULATION.md 17.8)"""
    with open(path) as f: t = f.read().splitlines()
    M = int(next(s for s in t if s.startswith("M ")).split()[1])
    x = [float(v) for v in next(s for s in t if s.startswith("nodes ")).split()[1:]]
    mu = struct.unpack(">d", bytes.fromhex(t[-1].split()[0]))[0]
    z = M / 2 * x[0] / mu, M / 2 * (1 - x[-1]) / (2 * mu)
    if max(z) > 18: raise SystemExit(f"{path}: M {M}, mu {mu:.4f}, end nodes {x[0]} and {x[-1]}: z {z[0]:.1f} and {z[1]:.1f}, above 18; move them nearer to 0 and 1")


def newton(kw, start, dst, M, tag=""):
    """rtshoot newton from start; dst exists afterwards only if it solved"""
    fits(start)
    log = dst[:-4] + ".log"
    noise = kw.get("noise", "1e-12,1e-19,1e-26")
    code, text, sec = run([kw["exe"], "newton", start, dst + ".new", f"--kc={kw.get('kc', max(120, 2 * M))}", f"--ks={kw.get('ks', 240)}", f"--weak={2 * M + 32}", *([] if "slow" in kw else ["--fast=1"]),
                           f"--iter={kw.get('iter', 8)}", f"--noise={noise}", f"--tau_c={kw.get('tau_c', '1e-9')}", f"--pass={kw.get('pass', '1e-4')}", f"--tol={kw.get('tol', '1e-8')}",
                           *([f"--full={kw['full']}"] if "full" in kw else [])], log, kw["threads"])
    m = LAST.search(text)
    err = re.search(r"Delta's error by the rows ([0-9.e+-]+)", text)
    steps = re.findall(r"weak step ([0-9.e+-]+)", text)
    first = re.search(r"^  start Delta ([0-9.]+)|jacobian 0: .*?Delta ([0-9.]+)", text, re.M)
    rec = dict(M=M, exit=code, seconds=round(sec, 1), jacobians=len(re.findall(r"^  jacobian", text, re.M)), log=os.path.relpath(log, kw["out"]), tag=tag)
    if first: rec["start"] = first[1] or first[2]
    if steps: rec["step"] = float(steps[-1])
    if m: rec["ends"] = max(float(m[6]), float(m[7]))
    if code or not m or not err or not rec["ends"] < 1e-16: return rec      # with a last term of 2e-15 the steps shrink by 0.8 only
    os.replace(dst + ".new", dst)
    alone = re.search(r"the equations alone ([0-9.e+-]+) \+- ([0-9.e+-]+)", text)
    rec.update(Delta=m[2], constraint=float(m[4]), top=float(m[5]), rows=max(float(err[1]), abs(float(alone[1])), float(alone[2])))
    return rec


def note(out, rec):
    rec["utc"] = time.strftime("%Y-%m-%d %H:%M", time.gmtime())
    with open(f"{out}/walk.jsonl", "a") as f: f.write(json.dumps(rec) + "\n")


def regrid(kw, src, dst, M, nodes):
    code, text, _ = run([kw["exe"], "regrid", src, dst, f"--M={M}", f"--nodes={nodes}"], dst[:-4] + ".regrid.log", kw["threads"])
    if code: raise SystemExit(f"regrid {src} to M {M} fails: {text[-300:]}")


def seed(kw, out, sol, pairs):
    M, bad = int(kw.get("M", 48)), 0
    os.makedirs(f"{out}/M{M}", exist_ok=True)
    for D, src in (p.split("=", 1) for p in pairs):
        start = f"{out}/M{M}/seed_{D}.rts"
        regrid(kw, src, start, M, nodes_of(kw, M))
        rec = dict(solution=sol, D=D, nodes=nodes_of(kw, M), **newton(kw, start, f"{out}/M{M}/{D}.rts", M, tag="seed"))
        ok = "Delta" in rec
        note(out, dict(rec, miss=float(rec["Delta"]) - float(rec["start"]) if ok else None, taken=ok))
        bad += not ok
        line = f"{rec['Delta'][:16]}  from the source {float(rec['Delta']) - float(rec['start']):+.1e}  rows {rec['rows']:.0e}  constraint {rec['constraint']:.0e}  top {rec['top']:.0e}" if ok else "no solve"
        print(f"solution {sol} D {D} seed M {M}: {line}  {rec['seconds']:.0f} s", flush=True)
    return bad


VAR = {"1/D": lambda d: 1 / d, "eps": lambda d: math.sqrt(d - 3), "ln": lambda d: math.log(d - 3)}


def predict_ln(near, D, dst):
    """the polynomial in ln(D - 3) through the states of near, of eps omega_1 in place of omega_1"""
    import numpy as np
    from rt_shoot import read, write
    x, total = math.log(D - 3), 0.0
    for d, path in near:
        h, z = read(path)
        M, scale = h["M"], np.ones(len(z[0]))
        for j in range(len(h["nodes"])): scale[(3 + 7 * j) * M:(4 + 7 * j) * M] = math.sqrt((d - 3) / (D - 3))
        total = total + sum(z) * scale * math.prod((x - math.log(b - 3)) / math.log((d - 3) / (b - 3)) for b, _ in near if b != d)
    write(dst, D, M, h["nodes"], [total])


def walk(kw, out, sol, Ds):
    M, least, limit = int(kw.get("M", 48)), float(kw.get("min", 0.002)), float(kw.get("top", 1e-6))
    todo = list(Ds)
    while todo:
        D = todo.pop(0)
        by = kw.get("by") or ("ln" if float(D) < 3.15 else "eps" if float(D) < 3.5 else "1/D")
        var, order = VAR[by], int(kw.get("order", 9 if by == "ln" else 6))
        x = var(float(D))
        known = states(out, M)
        if any(d == float(D) for d, _ in known): continue
        near = sorted(known, key=lambda s: abs(var(s[0]) - x))[:order]
        if len(near) < 3: raise SystemExit(f"{len(near)} states at M {M}: too few to start from")
        pre = f"{out}/M{M}/pre_{D}.rts"
        if by == "ln": predict_ln(sorted(near), float(D), pre)
        else: code, text, _ = run([kw["exe"], "predict", pre, *[p for _, p in sorted(near)], f"--to={D}", f"--by={by}", *([f"--taper={kw['taper']}"] if "taper" in kw else [])], pre[:-4] + ".log", kw["threads"])
        if by != "ln" and code: raise SystemExit(f"predict to D {D} fails: {text[-300:]}")
        rec = dict(solution=sol, D=D, nodes=nodes_of(kw, M), order=len(near), by=by, **newton(kw, pre, f"{out}/M{M}/{D}.rts", M))
        if rec.get("ends", 0) > 1e-24: kw = dict(kw, kc=5 * int(kw.get("kc", max(120, 2 * M))) // 4)      # for the points after this one
        miss = float(rec["Delta"]) - float(rec["start"]) if "Delta" in rec else None
        good = miss is not None and abs(miss) < 1e-3 * float(rec["Delta"])
        note(out, dict(rec, miss=miss, taken=good))
        if not good:
            if miss is not None: os.replace(f"{out}/M{M}/{D}.rts", f"{out}/M{M}/refused_{D}.rts")
            back = min((d for d, _ in known), key=lambda d: abs(d - float(D)))
            half = (var(back) + x) / 2
            mid = {"eps": lambda v: 3 + v * v, "ln": lambda v: 3 + math.exp(v), "1/D": lambda v: 1 / v}[by](half)
            print(f"solution {sol} D {D} M {M}: refused, {'no solve' if miss is None else f'{miss:.1e} from the prediction'}, {rec['seconds']:.0f} s", flush=True)
            if (abs(half - var(back)) < float(kw.get("min_ln", 0.05)) if by == "ln" else abs(mid - back) < least): print(f"stopped above D {D}", flush=True); return 1
            todo = [f"{mid:.7g}", D] + todo
            continue
        line = f"solution {sol} D {D}: Delta {rec['Delta'][:16]}  M {M}  miss {miss:+.1e}  rows {rec['rows']:.0e}  constraint {rec['constraint']:.0e}  top {rec['top']:.0e}  {rec['seconds']:.0f} s"
        if (rec["top"] > limit or rec["constraint"] > float(kw.get("constraint", 1e-6))) and M < SIZES[-1]:
            up = SIZES[SIZES.index(M) + 1]
            os.makedirs(f"{out}/M{up}", exist_ok=True)
            have = {d for d, _ in states(out, up)}
            for d, p in states(out, M):                                      # as the prediction's states: not solved at this M
                if d not in have: regrid(kw, p, f"{out}/M{up}/{os.path.basename(p)}", up, nodes_of(kw, up))
            M = up
            line += f"; on at M {M}"
        print(line, flush=True)
    return 0


def again(kw, out, sol, Ds, kind):
    """the walk's points on the next number of points (fine), on the one below (coarse) or on other nodes (nodes)"""
    bad = 0
    for D in Ds:
        for _ in range(int(kw.get("wait", 3600)) // 10):
            with open(f"{out}/walk.jsonl") as f: own = [r for r in map(json.loads, f) if (r["solution"], r["D"]) == (sol, D) and r["taken"] and not r["tag"]]
            if own: break
            time.sleep(10)
        else:
            print(f"solution {sol} D {D}: the walk has not solved it", flush=True)
            return 1
        r = max(own, key=lambda r: r["M"])
        M = SIZES[SIZES.index(r["M"]) + dict(fine=1, coarse=-1, nodes=int(kw.get("up", 0)))[kind]]
        nodes = nodes_of(kw, M) if kind != "nodes" else kw.get("nodes") or OTHER.get(M, "0.05,0.14,0.24,0.34,0.44,0.54,0.64,0.74,0.84,0.92")
        d = f"{out}/{kind}{M}"
        opts = dict(dict(kc=max(140, 5 * M // 2), ks=280, tau_c="1e-8"), **kw) if kind == "nodes" else kw
        os.makedirs(d, exist_ok=True)
        regrid(kw, next(p for p in (f"{out}/{r['log'][:-4]}.rts", f"{out}/M{r['M']}/{D}.rts") if os.path.exists(p)), f"{d}/start_{D}.rts", M, nodes)
        rec = dict(solution=sol, D=D, nodes=nodes, **newton(opts, f"{d}/start_{D}.rts", f"{d}/{D}.rts", M, tag=kind if kind == "nodes" else ""))
        note(out, dict(rec, taken="Delta" in rec))
        bad += "Delta" not in rec
        print(f"solution {sol} D {D} {kind} M {M}: " + (f"{rec['Delta'][:16]}  step {float(rec['Delta']) - float(r['Delta']):+.1e}  rows {rec['rows']:.0e}" if "Delta" in rec else "no solve") + f"  {rec['seconds']:.0f} s", flush=True)
    return bad


def through(x, near):
    """the polynomial through the points (u, v) of near, at x"""
    y = 0.0
    for u, v in near:
        for b, _ in near: v *= (x - b) / (u - b) if b != u else 1
        y += v
    return y


def rule(mutate):
    """rule (1) near D 3 on stored points: the worst leave-one-out miss below D 3.15, the two lowest points left out"""
    with open("hp/data/points_rt_third.csv") as f: third = sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f))
    with open("hp/data/solutions_all_D.csv") as f: rows = [r for r in csv.DictReader(f) if r["solution"] in "12" and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf"]
    sets, bad = {"3": third}, 0
    for sol in "12":
        P = [(float(r["D"]), float(r["Delta"])) for r in rows if r["solution"] == sol]
        sets[sol] = sorted({min(P, key=lambda p: abs(math.log((p[0] - 3) / (d - 3)))) for d, _ in third})
    for sol, P in sorted(sets.items()):
        worst = {}
        for name, var in (("sqrt(D - 3)", lambda d: math.sqrt(d - 3)), ("ln(D - 3)", lambda d: math.log(d - 3))):
            miss = [through(var(d), sorted(((var(e), v) for e, v in P if e != d), key=lambda o: abs(o[0] - var(d)))[:8]) - y for d, y in P if d < 3.15]
            worst[name] = max(map(abs, miss[2:]))
            print(f"solution {sol}, {len(P)} points, {name}: worst {worst[name]:.1e}; the lowest point {miss[0]:+.1e}")
        root, log = worst.values() if mutate != "swap" else reversed(worst.values())
        bad += not log < root
    print(f"the logarithm is worse for {bad} of {len(sets)} solutions")
    return 1 if bad else 0


def setting(r):
    """a solve's nodes, orders of the end series and weight of the constraint, the last two from the command in its log"""
    path = f"{r['out']}/{r['log']}"
    if not os.path.exists(path) or not r.get("nodes"): return None
    with open(path) as f: had = dict(re.findall(r"--(kc|ks|tau_c)=(\S+)", f.readline()))
    return dict(nodes=[float(x) for x in r["nodes"].split(",")], **{k: float(v) for k, v in had.items()}) if len(had) == 3 else None


def repeats(p, best, mutate):
    """what the second setting of a point's records p shares with its other solves, and whether it has the weight of the constraint of the best"""
    other, solves = setting(p["nodes"]), {m: setting(r) for m, r in p.items() if m != "nodes"}
    if other is None or None in solves.values(): return ["a setting is unknown"], False
    if mutate == "nodes": other["nodes"] = solves[best]["nodes"]
    if mutate == "orders": other.update(kc=solves[best]["kc"], ks=solves[best]["ks"])
    same = [name for name, keys in (("nodes", ["nodes"]), ("orders", ["kc", "ks"])) if any(other[k] == o[k] for o in solves.values() for k in keys)]
    return [f"its second setting repeats the {n}" for n in same], other["tau_c"] == solves[best]["tau_c"]


def below(p, value, mutate):
    """what fails of rule (5), of a point's records p by number of points"""
    own, other, fewer = (dict(p.get(m, {})) for m in (256, "nodes", 192))
    off = lambda r: abs(value - float(r["Delta"])) if r else 1.0
    b, c = off(other), off(fewer)
    if mutate == "limit": own["constraint"] = 2e-6
    if mutate == "step": own["step"] = 2e-7
    if mutate == "other": other["constraint"] = 2e-6
    if mutate == "far": b = 2e-7
    if mutate == "fewer": c = 2e-7
    if mutate == "none": c = 1.0
    good = {"a": own.get("constraint", 1) < 1e-6 and own.get("step", 1e-8) < 1e-7, "b": other.get("M") == 256 and other["constraint"] < 1e-6 and b < 1e-7, "c": c < 1e-7}
    return [f"(5{n})" for n, ok in good.items() if not ok]


def table(outs, write, series, mutate, low=3.0, skip=()):
    """the rows of each solution on 64 points or more, judged by the three rules at the top"""
    pts = {}
    for out in outs:
        with open(f"{out}/walk.jsonl") as f:
            for r in map(json.loads, f):
                if r["taken"] and r["tag"] != "seed" and float(r["D"]) >= low: pts.setdefault((r["solution"], r["D"]), {})["nodes" if r["tag"] else r["M"]] = dict(r, out=out)
    for k in [k for k in pts if k[1] in skip]: print(f"solution {k[0]} D {k[1]}: left out, a step of the walk and no point"); del pts[k]
    ref = {}
    if series:
        with open(series) as f: ref = {(int(r["solution"]), float(r["D"])): float(r["Delta"]) for r in csv.DictReader(f)}
    best = {k: max([m for m in p if m != "nodes"], default=0) for k, p in pts.items()}
    rows, failed = [], []
    for sol in sorted({k[0] for k in pts}):
        keys = sorted((k for k in pts if k[0] == sol and best[k] >= 64), key=lambda k: -float(k[1]))
        value = {k: float(pts[k][best[k]]["Delta"]) for k in keys}
        own_limit, checks = lambda k: pts[k]["nodes"]["constraint"] < 1e-6, {}
        has = [k for k in keys if "nodes" in pts[k]]
        shared = {k: repeats(pts[k], best[k], mutate if k == has[-1] else None) for k in has}
        if mutate == "own": pts[[k for k in keys if "nodes" in pts[k] and best[k] == 192][1]]["nodes"]["constraint"] = 2e-6
        if mutate == "second":
            k = [k for k in keys if "nodes" in pts[k] and own_limit(k) or best[k] > 192][-1]
            for m, r in pts[k].items(): r["constraint"] = 2e-6 if m != best[k] else r["constraint"]
        for k in keys:
            p, D, c = pts[k], float(k[1]), {}
            lower = [m for m in p if m not in ("nodes", best[k])]
            if lower:
                step = value[k] - float(p[max(lower)]["Delta"])
                c[f"{'points' if max(lower) >= 192 and p[max(lower)]['constraint'] < 1e-6 and abs(step) < 1e-7 else 'M'} {max(lower)}"] = step
            if "nodes" in p:                                                     # one above the limit itself must agree, and confirms nothing
                c[f"{'setting at M' if own_limit(k) else 'M'} {p['nodes']['M']}{', same weight' if shared[k][1] else ''}{'' if own_limit(k) else ' above the limit'}"] = value[k] - float(p["nodes"]["Delta"])
            if (sol, D) in ref: c["series"] = value[k] - ref[sol, D]
            checks[k] = c
        second = [k for k in keys if any(not n.startswith("M") for n in checks[k])]
        if mutate == "jump": value[keys[len(keys) // 2]] += 1e-4
        if mutate == "check": checks[second[len(second) // 2]] = {"setting": 2e-6}
        if mutate == "end": second = second[:-1]
        if mutate == "constraint": pts[k := keys[len(keys) // 2]][best[k]]["constraint"] = 2e-6
        for k in keys:
            var = (lambda d: math.log(d - 3)) if float(k[1]) < 3.15 else (lambda d: math.sqrt(d - 3)) if float(k[1]) < 3.5 else (lambda d: 1 / (d - 2))
            own, x, bad = pts[k][best[k]], var(float(k[1])), []
            near = sorted(((var(float(o[1])), value[o]) for o in keys if o != k), key=lambda o: abs(o[0] - x))[:8]
            miss, inside = value[k] - through(x, near), min(o[0] for o in near) < x < max(o[0] for o in near)
            if len(near) < 8 or not abs(miss) < (2e-5 if inside else 1e-3): bad.append("leave-one-out")
            around = [k] if k in second else [o for o in (next((o for o in reversed(second) if float(o[1]) > float(k[1])), None), next((o for o in second if float(o[1]) < float(k[1])), None)) if o]
            if k not in second and len(around) < 2: bad.append("no second setting beyond it")
            if k not in second and any("above the limit" in n for n in checks[k]): bad.append("its second setting is above the limit")
            if not all(abs(d) < 1e-6 for o in {k, *around} for d in checks[o].values()): bad.append("a second value")
            if k in shared: bad += shared[k][0]
            if not own["rows"] < 3e-7: bad.append("rows")
            if not own["constraint"] < 1e-6: bad.append("constraint")
            if float(k[1]) < 3.0026: bad += below(pts[k], value[k], mutate if k == keys[-1] else None)
            error = max([own["rows"], *(abs(d) for o in {k, *around} for d in checks[o].values())])
            print(f"solution {sol} D {k[1]}: Delta {value[k]:.12f}  M {best[k]}  {'  '.join(f'{n} {d:+.1e}' for n, d in checks[k].items())}  rows {own['rows']:.1e}  leave-one-out {miss:+.1e}"
                  f"{'' if inside else ' (end)'}  constraint {own['constraint']:.1e}  start off by {-max((o.get('miss') or 0.0 for o in pts[k].values()), key=abs):+.1e}  {own['seconds']:.0f} s{'  FAILS ' + ', '.join(bad) if bad else ''}")
            if bad: failed.append(k)
            else: rows.append([sol, k[1], f"{value[k]:.12f}", "RT", best[k], "", "", f"{error:.1e}", "", f"{own['constraint']:.1e}", f"{own['seconds']:.0f}"])
    if write:
        with open(write, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + rows)
    print(f"{len(rows)} points count, {len(failed)} fail")
    return 1 if failed else 0


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args[:1] == ["rule"]: sys.exit(rule(kw.get("mutate")))
    if len(args) < 2 or args[0] not in ("seed", "walk", "fine", "coarse", "nodes", "table"): sys.exit(__doc__)
    if args[0] == "table": sys.exit(table(args[1:], kw.get("write"), kw.get("series"), kw.get("mutate"), float(kw.get("low", 3)), kw.get("skip", "").split(",")))
    out = os.path.abspath(args[1])
    kw.update(out=out, exe=os.path.abspath(os.path.expanduser(kw["exe"])), threads=int(kw.get("threads", 4)))
    if args[0] in ("seed", "walk"): sys.exit({"seed": seed, "walk": walk}[args[0]](kw, out, int(args[2]), args[3:]))
    sys.exit(again(kw, out, int(args[2]), args[3:], args[0]))
