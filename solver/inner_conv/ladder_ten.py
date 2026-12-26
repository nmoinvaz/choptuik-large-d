#!/usr/bin/env python3
"""ladder_ten.py: solutions 10 and 11 by ladder_newton_n: the walk down from D = infinity, the M and J steps, the nodes and their checks (#1326).

    ladder_ten.py walk SOL RUN START.txt... --bin=DIR [--M=25] [--J=210] [--dx=1e-4] [--dxmax=0.003] [--to=50] [--cap=1200] [--threads=3]
                  [--a=D:a,D:a,...] [--stops=D,D] [--J0=100]
    ladder_ten.py precision SOL RUN D... --bin=DIR --seeds=DIR[,DIR] [--M=25,33,41] [--J=210,250] [--a=D:a,...] [--jobs=3]
    ladder_ten.py nodes SOL RUN CSV --bin=DIR --seeds=DIR[,DIR] --walk=DIR[,DIR] --M=M1,M2 --J=J1,J2 --a=D:a,... [--da=1.04] [--Dlow=56] [--count=12]
                  [--held=60,74,100,300] [--jobs=3] [--only=D,D] [--Ma=M]
    ladder_ten.py check CSV [--walk=DIR[,DIR]] [--tol=1e-8] [--mutate=node|swap|walk]
                  held-out and leave-one-out misses of the polynomial of hp/delta_nodes.py, and with --walk the distance of each row from the walk;
                  exit 1 on a held-out miss above tol or a row off the walk
    ladder_ten.py residual STATE.txt... [--mutate=y]               each state in conv_v.py's equations, which share no code with the solver; exit 1 above 1e-10

DIR of --bin holds ladder_newton_n (FL 5, IL 3) and ladder_newton_n_64 (FL 6, IL 4, taken when the parts outgrow the first), built from
ladder_newton_n.cpp with -DFL=5 -DIL=3 and -DFL=6 -DIL=4.  --solver=ladder_newton_dd takes a build of wip/i1326-lowd-speed (ae7351cab)
with -DDDNUM, the same solve in double-doubles; each state's .log names the build that made it.  Each solve is at the decimal D as written, n = D - 2.
walk follows the solution down in D from the START states (a D = infinity state, or earlier ones of a walk), in steps of x = 1/(D - 2); a solve whose
omega or first coefficient miss the prediction by more than 0.4% (1% for the first two) is not taken and the step is halved.  A rerun goes on from the
states already in RUN.  --a gives the map parameter as a function of D (the series needs a larger a at smaller D); --stops are D the walk must land on.
nodes solves D_j = 2 + 2 (Dlow - 2)/(1 + cos(pi j/(count - 1))), of which the last is D = infinity, then the held-out D, each at (M1, J1, a),
(M2, J1, a), (M2, J2, a) and (M1, J1, da a), the first from the cubic in x through the four nearest states of --seeds.  CSV gets
solution,D,kind,Delta,M,J,a,M_step,J_step,seconds: Delta is that of (M2, J2, a), each step the size of the change of Delta, seconds the sum of the
four solves.  CSV_a.csv gets the change of Delta at (M1, J1) between a and da a.  With --Ma (low D, where the solves cost most) the first two are
(Ma, J1, a) and (Ma, J1, da a), then (M1, J1, a) from the former: the a step is then at Ma, and CSV_a.csv says so.  A D already in CSV is skipped,
and a solve whose state is already in RUN is read back.  Small steps do not tell the
solutions apart, so a node more than 2e-3 of the walk's range of Delta from the walk's cubic in x there (--walk) is refused.
The tables are written from solver/inner_conv, with RUN, DIR and the walks in the folder I1326-s10-win2 of the raw-data repository.
T is "python3 ladder_ten.py nodes", B is "--bin=DIR --solver=ladder_newton_dd", S10 and S11 are "--seeds=RUN/walk10,RUN/walk10b
--walk=RUN/walk10,RUN/walk10b" and "--seeds=RUN/walk11,RUN/walk11b --walk=RUN/walk11,RUN/walk11b,RUN/walk11c", and A11 is
"--a=190:0.015801688,112:0.022,90:0.026,78:0.028".  data/nodes_ten.csv:
    T 10 RUN/nodes10 data/nodes_ten.csv B S10 --M=49,57 --J=210,250 --a=128:0.0172797,186:0.0171022 --only=inf,2668.2,682.33,314.917,300,186.746,127.92
    T 10 RUN/nodes10 data/nodes_ten.csv B S10 --M=49,57 --J=210,250 --a=56:0.028 --only=96.5449,78.3027,67.2623,74,100
    T 10 RUN/nodes10 data/nodes_ten.csv B S10 --M=49,57 --J=250,300 --a=56:0.028 --only=60.6557,60,57.1163,56
data/nodes_eleven.csv:
    T 11 RUN/nodes11 data/nodes_eleven.csv B S11 --M=49,57 --J=210,250 A11 --only=inf,2668.2,682.33,314.917,300,186.746,127.92,100,96.5449,78.3027
    T 11 RUN/nodes11 data/nodes_eleven.csv B S11 --M=57,65 --J=300,350 A11,67.3:0.030 --only=67.2623,74,60.6557,60,57.1163,56
The same commands write data/nodes_ten_a.csv and data/nodes_eleven_a.csv.  RUN/walk11c holds solves at M 41 J 300 by precision at D 56, 60,
62.48, 65 and 78: below D 62 the walk at M 25 is several times 1e-3 off."""
import csv
import glob
import os
import re
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

import numpy as np

import ladder_low as W
import ladder_n as L
from conv_v import ConvV
from ladder_nodes import nodes as node_list

HEAD = ["solution", "D", "kind", "Delta", "M", "J", "a", "M_step", "J_step", "seconds"]
AT_INFINITY = {"10": "1.0033578250455291978641586", "11": "0.97276694453826477712344336"}  # main's solver/inner_conv/data/ladder_law_solutions.csv
LOCK = threading.Lock()
SOLVER = "ladder_newton_n"                                                      # --solver=ladder_newton_dd takes the double-double build


def low_priority():
    """this process and the solvers it starts at below-normal priority"""
    if os.name != "nt": os.nice(10); return
    import ctypes
    from ctypes import wintypes
    k = ctypes.windll.kernel32; k.GetCurrentProcess.restype = wintypes.HANDLE; k.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)


def solve(bins, run, sol, D, start, threads, reuse=False):
    """the solved state at D (as written) from start = dict(M, J, a, w, Y, Z), or None; with reuse, the state already in run when there is one"""
    M, J, a = start["M"], start["J"], start["a"]; base = f"{run}/s{sol}_D{D}_M{M}_J{J}_a{a:g}"
    if reuse and os.path.exists(base + ".txt"):
        s = W.load(base + ".txt")
        with open(base + ".log") as f: sec = float(re.search(r", ([0-9]+) s$", f.readline().strip())[1])
        s.update(path=base + ".txt", seconds=sec, Delta=2 * np.pi / s["w"], A=abs(s["Y"][0, 0]))
        print(f"solution {sol} D {D} M {M} J {J} a {a:g}: Delta {s['Delta']:.12f}  from the stored state", flush=True); return s
    L.write(base + ".in", M, J, a, start["w"], start["Y"], start["Z"]); n = "0" if D == "inf" else str(Decimal(D) - 2); t = time.time()
    for name in (SOLVER, "ladder_newton_n_64") if SOLVER == "ladder_newton_n" else (SOLVER,):
        exe = f"{bins}/{name}" + (".exe" if os.name == "nt" else "")
        if not os.path.exists(exe): sys.exit(f"no solver {exe}")
        r = subprocess.run([exe, base + ".in", base + ".part", n, "0", str(threads), "20"], capture_output=True, text=True)
        if not (r.returncode and ("too large" in r.stdout or "overflow" in r.stdout)): break
    sec = time.time() - t; os.remove(base + ".in")
    with open(base + ".log", "w") as f: f.write(f"{name} D {D} n {n} threads {threads}: exit {r.returncode}, {sec:.0f} s\n{r.stdout}{r.stderr}")
    if r.returncode:
        if os.path.exists(base + ".part"): os.remove(base + ".part")
        print(f"solution {sol} D {D} M {M} J {J}: no solve, exit {r.returncode}, {sec:.0f} s: {r.stdout.strip().splitlines()[-2:]}", flush=True); return None
    os.replace(base + ".part", base + ".txt"); s = W.load(base + ".txt")
    s.update(path=base + ".txt", seconds=sec, Delta=2 * np.pi / s["w"], A=abs(s["Y"][0, 0]), decades=L.growth(r.stdout.strip().splitlines()[-2]))
    print(f"solution {sol} D {D} M {M} J {J} a {a:g}: Delta {s['Delta']:.12f}  omega {s['w']:.12f}  A {s['A']:.8f}  {s['decades']:.0f} decades  {sec:.0f} s", flush=True)
    return s


def add(path, head, row):
    with LOCK:
        new = not os.path.exists(path)
        with open(path, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(head)
            w.writerow(row)


def seeds(sol, dirs):
    """{x: path} of one state of this solution at each D: the one of the largest M and J"""
    best = {}
    for d in dirs.split(","):
        for p in glob.glob(f"{d}/s{sol}_D*_M*_J*.txt"):
            m = re.search(r"_D([0-9.]+|inf)_M(\d+)_J(\d+)_a[0-9.]+\.txt$", p)
            if not m: continue
            x = W.x_of(m[1]); key = (int(m[2]), int(m[3]))
            if x not in best or key > best[x][0]: best[x] = (key, p)
    if not best: sys.exit(f"no states of solution {sol} in {dirs}")
    return {x: p for x, (_, p) in best.items()}


def a_of(rule, D, start):
    """the map parameter at D: linear in x = 1/(D - 2) through the pairs D:a of rule, constant beyond its ends; start without a rule"""
    if not rule: return start
    pts = sorted((W.x_of(d), float(a)) for d, a in (p.split(":") for p in rule.split(",")))
    return float(f"{np.interp(W.x_of(D), [x for x, _ in pts], [a for _, a in pts]):.6g}")


def reshaped(s, M, J, a, J0):
    """the state at this M, J and a.  At a new a only the first J0 powers are re-expanded and the rest start at zero: the powers above come from
    none of the old ones exactly, and their errors grow with the change of a"""
    if a != s["a"]: s = W.shape(W.shape(s, M, min(J0, s["J"]), s["a"]), M, min(J0, s["J"]), a)
    return W.shape(s, M, J, a)


def from_seeds(known, D, M, J, rule, J0):
    """the cubic in x through the four nearest seed states, or the state at this very D, at this M, J and the rule's a"""
    x = W.x_of(D); near = [x] if x in known else sorted(sorted(known, key=lambda u: abs(u - x))[:4])
    states = [W.load(known[u]) for u in near]; a = a_of(rule, D, states[0]["a"])
    at = [(u, reshaped(t, M, J, a, J0)) for u, t in zip(near, states)]
    return at[0][1] if len(at) == 1 else W.guess(at, x)


def climb(bins, run, sol, D, known, rule, J0):
    """a start for D from the seeds, at the rule's a.  Where the seeds' a is more than 7 % off, it is climbed in steps by M 25 J 210 solves first"""
    s = from_seeds(known, D, 25, 210, None, J0); a = a_of(rule, D, s["a"])
    while max(a / s["a"], s["a"] / a) > 1.07:
        step = float(f"{s['a'] * (1.06 if a > s['a'] else 1 / 1.06):.6g}"); s = solve(bins, run, sol, D, reshaped(s, 25, 210, step, J0), 1)
        if s is None: return None
    return s, a


def walk_delta(sol, dirs):
    """the walk's Delta at any D by the cubic in x through its four nearest states, and the limit for a row off it"""
    best = {}
    for d in dirs.split(","):
        for p in glob.glob(f"{d}/s{sol}_D*_M*_J*_a*.txt"):
            D, M, J = re.search(r"_D([0-9.]+|inf)_M(\d+)_J(\d+)_", p).groups(); x, cut = W.x_of(D), (int(M), int(J))
            if x not in best or cut > best[x][0]: best[x] = (cut, p)                # M 25 is coarse at low D: the largest cuts stand
    known = {x: 2 * np.pi / W.load(p)["w"] for x, (_, p) in best.items()}
    if len(known) < 4: sys.exit(f"fewer than four walk states of solution {sol} in {dirs}")

    def at(D):
        x = W.x_of(D); near = sorted(known, key=lambda u: abs(u - x))[:4]
        return sum(known[u] * np.prod([(x - v) / (u - v) for v in near if v != u]) for u in near)

    return at, 2e-3 * (max(known.values()) - min(known.values()))          # an M 25 walk is itself off by up to 1e-3


def walk(sol, run, starts, bins, M, J, dx0, dxmax, to, cap, threads, rule, stops, J0):
    found = {}
    for p in starts + glob.glob(f"{run}/s{sol}_D*_M{M}_J{J}_a*.txt"):
        m = re.search(r"_D([0-9.]+|inf)_M\d+_J\d+_a[0-9.]+\.txt$", p)
        found[W.x_of(m[1]) if m else 0.0] = W.load(p)
    done = sorted(found.items()); table = f"{run}/walk.csv"

    def record(D, s):
        add(table, ["solution", "D", "omega", "A", "Delta", "M", "J", "a", "decades", "seconds"],
            [sol, D, f"{s['wd']:.18f}", f"{s['A']:.12f}", f"{s['Delta']:.12f}", M, J, f"{s['a']:g}", f"{s['decades']:.0f}", f"{s['seconds']:.0f}"])

    if len(done) == 1 and done[0][0] == 0 and not glob.glob(f"{run}/s{sol}_Dinf_M{M}_J{J}_a*.txt"):
        s = solve(bins, run, sol, "inf", reshaped(done[0][1], M, J, done[0][1]["a"], J0), threads)
        if s is None: sys.exit(1)
        record("inf", s); done = [(0.0, s)]
    marks = sorted([(W.x_of(D), D) for D in stops + [str(to)]])
    end = W.x_of(str(to)); dx = dx0 if len(done) < 2 else min(dxmax, done[-1][0] - done[-2][0])
    while done[-1][0] < end - 1e-12:
        x0 = done[-1][0]; mx, mD = next(m for m in marks if m[0] > x0 + 1e-12); cut = x0 + 1.3 * dx >= mx
        D = mD if cut else W.D_of(x0 + dx); x = W.x_of(D); a0 = done[-1][1]["a"]; a = a_of(rule, D, a0)
        if a > 1.045 * a0 and x - x0 > 1e-4: dx = (x - x0) / 1.6; continue          # a moves by about 4 % at most, or the solve diverges
        g = W.guess([(u, reshaped(t, M, J, a, J0)) for u, t in done[-4:]], x); s = solve(bins, run, sol, D, g, threads)
        tol = 0.004 if len(done) > 2 else 0.01
        miss = None if s is None else max(abs(s["w"] - g["w"]) / s["w"], abs(s["A"] - abs(g["Y"][0, 0])) / s["A"])
        if miss is None or miss > tol:
            if miss is not None:
                print(f"   D {D}: {miss:.1e} from the prediction, not taken", flush=True)
                os.replace(s["path"], s["path"][:-4] + ".rejected")
            dx = (x - x0) / 2
            if dx < 2e-5: print(f"solution {sol}: stopped before D {D}", flush=True); sys.exit(1)
            continue
        print(f"   miss {miss:.1e} of the prediction", flush=True)
        record(D, s); done.append((x, s))
        dx = min(dxmax, (max(x - x0, dx) if cut else x - x0) * min(2.0, max(0.6, (tol / 4 / max(miss, 1e-12)) ** (1 / 3))))
        if s["seconds"] > cap: print(f"solution {sol}: D {D} took {s['seconds']:.0f} s, above {cap:.0f}: stopped", flush=True); return


def change(s, t):
    """Delta(s) - Delta(t) from all the digits of the two omega"""
    return float(Decimal(float(s["Delta"])) * (t["wd"] - s["wd"]) / t["wd"])


def precision(sol, run, Ds, bins, dirs, Ms, Js, rule, J0, jobs):
    known = seeds(sol, dirs)

    def one(D):
        prev = None
        for M, J in [(M, Js[0]) for M in Ms] + [(Ms[-1], J) for J in Js[1:]]:
            s = solve(bins, run, sol, D, from_seeds(known, D, M, J, rule, J0) if prev is None else W.shape(prev, M, J, prev["a"]), 1)
            if s is None: return
            add(f"{run}/precision.csv", ["solution", "D", "M", "J", "a", "omega", "A", "Delta", "step", "seconds"],
                [sol, D, M, J, f"{s['a']:g}", f"{s['wd']:.40f}", f"{s['A']:.15f}", f"{s['Delta']:.15f}", "" if prev is None else f"{change(s, prev):.2e}", f"{s['seconds']:.0f}"])
            prev = s

    with ThreadPoolExecutor(jobs) as pool: list(pool.map(one, Ds))


def run_nodes(sol, run, table, bins, dirs, walks, Ms, Js, rule, J0, da, Dlow, count, held, jobs, only, Ma=0):
    known = seeds(sol, dirs); at, band = walk_delta(sol, walks)
    have = {r["D"] for r in csv.DictReader(open(table)) if r["solution"] == sol} if os.path.exists(table) else set()
    todo = [(D, "node") for D in node_list(Dlow, count)][::-1] + [(D, "held") for D in held]
    second = table[:-4] + "_a.csv"

    def one(job):
        D, kind = job
        M1, M2 = Ms; J1, J2 = Js; got, sec = [], 0.0; M0 = Ma or M1
        plan = [(M1, J1, 1, None), (M2, J1, 1, 0), (M2, J2, 1, 1), (M1, J1, da, 0)]
        if Ma: plan = [(Ma, J1, 1, None), (Ma, J1, da, 0), (M1, J1, 1, 0), (M2, J1, 1, 2), (M2, J2, 1, 3)]
        for M, J, factor, base in plan:
            if base is None and os.path.exists(f"{run}/s{sol}_D{D}_M{M}_J{J}_a{a_of(rule, D, 0):g}.txt"):
                start = W.shape(W.load(f"{run}/s{sol}_D{D}_M{M}_J{J}_a{a_of(rule, D, 0):g}.txt"), M, J, a_of(rule, D, 0))
            elif base is None and glob.glob(f"{run}/s{sol}_D{D}_M*_J{J}_a{a_of(rule, D, 0):g}.txt"):
                start = W.shape(W.load(glob.glob(f"{run}/s{sol}_D{D}_M*_J{J}_a{a_of(rule, D, 0):g}.txt")[0]), M, J, a_of(rule, D, 0))
            elif base is None:
                first = climb(bins, run, sol, D, known, rule, J0)
                if first is None: print(f"solution {sol} D {D}: no node", flush=True); return False
                start = reshaped(first[0], M, J, first[1], J0)
            elif factor == 1: start = W.shape(got[base], M, J, got[base]["a"])
            else: start = reshaped(got[base], M, J, float(f"{got[base]['a'] * factor:.6g}"), J0)
            s = solve(bins, run, sol, D, start, 1, reuse=True)
            if s is None: print(f"solution {sol} D {D}: no node", flush=True); return False
            got.append(s); sec += s["seconds"]
        low, high, wide, other = [got[i] for i in ((2, 3, 4, 1) if Ma else (0, 1, 2, 3))]          # M1, M2, M2 at J2, and the second a
        off = wide["Delta"] - at(D)
        print(f"solution {sol} D {D}: Delta {wide['Delta']:.12f} is {off:+.1e} from the walk's interpolation (limit {band:.1e})", flush=True)
        if not abs(off) <= band: print(f"solution {sol} D {D}: refused, no node", flush=True); return False          # another solution solves these equations too
        dM, dJ, da_ = change(high, low), change(wide, high), change(other, got[0])
        add(second, ["solution", "D", "M", "J", "a", "a2", "a_step"], [sol, D, M0, J1, f"{got[0]['a']:g}", f"{other['a']:g}", f"{abs(da_):.1e}"])
        add(table, HEAD, [sol, D, kind, f"{wide['Delta']:.14f}", M2, J2, f"{wide['a']:g}", f"{abs(dM):.1e}", f"{abs(dJ):.1e}", f"{sec:.0f}"])
        print(f"solution {sol} D {D}: Delta {wide['Delta']:.14f}  M step {dM:+.1e}  J step {dJ:+.1e}  a step {da_:+.1e}  {sec:.0f} s", flush=True)
        return True

    todo = [t for t in todo if t[0] not in have and (not only or t[0] in only)]
    print("to solve: " + " ".join(f"{D}({kind})" for D, kind in todo), flush=True)
    with ThreadPoolExecutor(jobs) as pool: ok = list(pool.map(one, todo))
    return ok.count(False)


def check(table, tol, mutate, walks):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp"))
    from delta_nodes import period
    rows = list(csv.DictReader(open(table))); sol = rows[0]["solution"]
    node = sorted((dict(r) for r in rows if r["kind"] == "node"), key=lambda r: W.x_of(r["D"])); held = [r for r in rows if r["kind"] == "held"]
    if mutate == "node": r = node[len(node) // 2]; r["Delta"] = str(float(r["Delta"]) + 1e-6)
    if mutate == "swap":
        other = "11" if sol == "10" else "10"; node[0]["Delta"] = AT_INFINITY[other]
        print(f"the row at D = {node[0]['D']} carries solution {other}'s Delta {AT_INFINITY[other]}")
    off_walk = False
    if walks:
        at, band = walk_delta(sol, walks); finite = [r for r in node + held if r["D"] != "inf"]
        if mutate == "walk": finite[0]["Delta"] = str(float(finite[0]["Delta"]) + 3 * band)
        worst = max((abs(float(r["Delta"]) - at(r["D"])), r["D"]) for r in finite); off_walk = not worst[0] <= band
        print(f"largest distance from the walk's interpolation {worst[0]:.2e} at D {worst[1]} (limit {band:.1e}, {len(finite)} rows): {'FAIL' if off_walk else 'pass'}")
    top = max(W.x_of(r["D"]) for r in node)
    misses = [(abs(period(node, r["D"]) - float(r["Delta"])), r["D"]) for r in held if W.x_of(r["D"]) <= top]
    loo = [(abs(period(node[:i] + node[i + 1:], r["D"]) - float(r["Delta"])), r["D"]) for i, r in enumerate(node[:-1])]
    print(f"solution {sol}: {len(node)} nodes, D >= {2 + 1 / top:.6g}; largest M step {max(float(r['M_step']) for r in node):.1e}, J step {max(float(r['J_step']) for r in node):.1e}")
    for m, D in misses: print(f"  held out D {D}: miss {m:.2e}")
    for m, D in loo: print(f"  node D {D} by the other {len(node) - 1}: miss {m:.2e}")
    print(f"  (the lowest node is left out of the second list: without it the polynomial would have to extrapolate)")
    bad = not misses or max(misses)[0] > tol
    print(f"largest held-out miss {max(misses)[0]:.2e} at D {max(misses)[1]}, tolerance {tol:g}: {'FAIL' if bad else 'pass'}; largest leave-one-out miss {max(loo)[0]:.2e} at D {max(loo)[1]}")
    return bad or off_walk


def residual(paths, mutate):
    bad = 0
    for p in paths:
        M, J, a, w, Y, Z = L.read(p); D = re.search(r"_D([0-9.]+|inf)_M", p)[1]
        s = ConvV(M, J, a, W.x_of(D))
        if mutate == "y": Y = Y * (1 + 1e-6)
        r = np.abs(s.res(s.pack(L.turn(Y, np.pi / 2), L.turn(Z, np.pi / 2), w))).max(); bad += not r < 1e-10
        print(f"{os.path.basename(p)}: largest residual by conv_v.py {r:.1e}", flush=True)
    return bad


def main():
    args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    ints = lambda key, default: [int(v) for v in kw.get(key, default).split(",")]
    global SOLVER; SOLVER = kw.get("solver", SOLVER)
    cmd = args[0]
    if cmd == "check": sys.exit(check(args[1], float(kw.get("tol", 1e-8)), kw.get("mutate"), kw.get("walk")))
    if cmd == "residual": sys.exit(residual(args[1:], kw.get("mutate")) > 0)
    low_priority(); sol, run = args[1], args[2]; os.makedirs(run, exist_ok=True)
    if cmd == "walk":
        walk(sol, run, args[3:], kw["bin"], int(kw.get("M", 25)), int(kw.get("J", 210)), float(kw.get("dx", 1e-4)), float(kw.get("dxmax", 0.003)),
             int(kw.get("to", 50)), float(kw.get("cap", 1200)), int(kw.get("threads", 3)), kw.get("a"),
             kw["stops"].split(",") if "stops" in kw else [], int(kw.get("J0", 100)))
    elif cmd == "precision":
        precision(sol, run, args[3:], kw["bin"], kw["seeds"], ints("M", "25,33,41"), ints("J", "210,250"), kw.get("a"), int(kw.get("J0", 100)), int(kw.get("jobs", 3)))
    elif cmd == "nodes":
        sys.exit(run_nodes(sol, run, args[3], kw["bin"], kw["seeds"], kw["walk"], ints("M", ""), ints("J", ""), kw.get("a"), int(kw.get("J0", 100)), float(kw.get("da", 1.04)),
                           float(kw.get("Dlow", 56)), int(kw.get("count", 12)), kw.get("held", "60,74,100,300").split(","), int(kw.get("jobs", 3)),
                           kw["only"].split(",") if "only" in kw else [], int(kw.get("Ma", 0))) > 0)
    else: sys.exit(__doc__)


if __name__ == "__main__":
    main()
