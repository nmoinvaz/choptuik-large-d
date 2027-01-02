#!/usr/bin/env python3
"""Solution 8 of the flow of one function, walked in D from its stored state at D 11.6 (notes/FLOW_SEVEN.md section 9, #1326).

The program is solver/newmath/flow_period. FOLDER holds the states in sol/ and the logs in logs/. Run from the repository's root as
`python3 solver/newmath/flow_eight.py CMD`. It follows flow_seven.py; the grids carry their piece count.

  known STATE --bin=PROGRAM [--mutate=known]   solves STATE (solution 8 at D 11.6 or 12.1, converted from the stored state) on G1 and compares the
                                               period with the stored one; exits 1 unless it is within 1e-6
  walk FOLDER --to=D --bin=PROGRAM [--grid=G1|W] [--step=0.05]
                                               solves on a walk grid toward D, down from the lowest state or up from the highest, each start
                                               extrapolated from --states=3 states of that grid at least --gap=0.04 apart in D; each stop in STOPS
                                               between is solved exactly
  moved FOLDER D... --bin=PROGRAM [--dh=0.001] at each D, from the walk's state: grid G2 with the start's half period up by dh, and grid G3
                                               with it down by dh
  table FOLDER [--write]                       flow_eight_solves.csv (every solve) and flow_eight.csv (each D that has two grids and starts moved
                                               to both sides, with the step from solution 7 and the rule of period_step.py)
  check [--mutate=grid|side|period|rule]       exits 1 unless flow_eight.csv follows from flow_eight_solves.csv by that rule
  drive FOLDER --bin=PROGRAM                   the whole walk, by itself: restarts skip every finished solve
"""
import csv
import glob
import math
import os
import re
import resource
import subprocess
import sys
import time
from decimal import Decimal

import period_step

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]

WALKS = ("G1", "W")  # the walk's grids, which carry no accepted period
SERIES = "jn=4 wn=0.3 wf=0.4 x1=0.05 xs=0.2"
GRIDS = {"G1": f"n0=26 nn=30 nf=22 {SERIES} k=50 pieces=24",
         "W": f"n0=26 nn=30 nf=22 {SERIES} k=50 pieces=24",
         "G2": f"n0=26 nn=30 nf=22 {SERIES} k=60 pieces=28",
         "G3": f"n0=28 nn=36 nf=26 {SERIES} k=64 pieces=32"}
STOPS = (10.0, 9.0, 8.0, 7.0, 6.0)  # each walk solves these D exactly
MOVED = 1e-3  # a start counts as moved when its period is at least this far from the end
MUT = KW.get("mutate")
SOLVES = ["D", "grid", "start", "start_period", "n0", "nn", "nf", "k", "pieces", "period", "residual", "last_step", "seconds"]
ACCEPTED = ["D", "period", "error", "solves", "moved_starts", "walk_minus_period", "period7", "step", "rule", "miss"]
THREADS = int(KW.get("threads", "3"))


def solve(bin, source, out, log, *keys, cpu=40000, threads=THREADS):
    """one solve under a CPU time limit; the period, or None when it did not converge"""
    env = dict(os.environ, RAYON_NUM_THREADS=str(threads))
    with open(log, "w") as f:
        subprocess.run(["nice", "-n", "10", bin, "solve", source, out, f"tol={KW.get('tol', '1e-15')}", "floor=1e-9", *keys], stdout=f, stderr=subprocess.STDOUT, env=env,
                       preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu)))
    end = re.search(r"^SOLVED D \S+ period (\S+) ", open(log).read(), re.M)
    return float(end[1]) if end else None


def at_floor(log):
    """the period of a solve that stopped at its rounding floor, where no full Newton step can pass any more, else None"""
    its = re.findall(r"^  it \d+ residual (\S+) .*? period (\S+) next (\S+)", open(log).read(), re.M)
    return float(its[-1][1]) if its and float(its[-1][0]) < 1e-12 and float(its[-1][2]) < 1e-9 else None


def stored(k=8):
    with open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")) as f:
        return sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f) if r["solution"] == str(k) and r["best"] == "1")


def stored_period(D):
    """the parabola through the three stored periods of solution 8 at the lowest D"""
    rows = stored()[:3]
    return sum(P * math.prod((D - b) / (a - b) for b, _ in rows if b != a) for a, P in rows)


def known(source):
    want = dict(stored())
    D = float(open(source).read(400).split("\n")[1].split()[0]) + 2
    ref = want[round(D, 1)] + (1e-5 if MUT == "known" else 0)
    name = os.path.splitext(source)[0] + "_known"
    P = solve(os.path.expanduser(KW["bin"]), source, name + ".txt", name + ".log", "it=30", *GRIDS["G1"].split())
    off = None if P is None else P - ref
    good = off is not None and abs(off) <= 1e-6
    print(f"solution 8 at D {D:g}, G1:", "not solved" if P is None else f"{off:+.1e} from the stored period", "" if good else " FAIL")
    return good


def walked_states(sol):
    """the walk's states, ascending D; at a D solved on both walk grids the finer one"""
    found = {}
    for name in WALKS[::-1]:
        for p in glob.glob(os.path.join(sol, f"s8_*_{name}.txt")):
            found.setdefault(float(re.search(r"s8_([\d.]+)_", os.path.basename(p))[1]), p)
    return sorted(found.items())


def walk(folder):
    bin, to = os.path.expanduser(KW["bin"]), float(KW["to"])
    step, most = float(KW.get("step", "0.05")), float(KW.get("max-step", "0.4"))
    sol, logs = os.path.join(folder, "sol"), os.path.join(folder, "logs")
    grid = KW.get("grid", "G1")
    have = [(d, p) for d, p in walked_states(sol) if p.endswith(f"_{grid}.txt")]
    assert have, f"no solved state on grid {grid} in DIR/sol"
    up = to > have[0][0] + 1e-9 and to > have[-1][0] - 1e-9
    sign = 1 if up else -1
    done = sorted(have, key=lambda q: -sign * q[0])  # the walk's front first
    while sign * (to - done[0][0]) > 1e-9:
        last = done[0][0]
        D = round(min([last + step, to, *(s for s in STOPS if s > last + 1e-9)]) if up else max([last - step, to, *(s for s in STOPS if s < last - 1e-9)]), 4)
        start, out = os.path.join(folder, "start.txt"), os.path.join(sol, f"s8_{D:g}_{grid}.txt")
        log = os.path.join(logs, f"s8_{D:g}_{grid}_walk.log")
        trial = os.path.join(folder, "trial.txt")  # the program saves unfinished states, so a state is named solved only at the end
        near = [done[0]]
        for q in done[1:]:  # states close together differ by their grids' errors, which the extrapolation would magnify
            if abs(q[0] - near[-1][0]) >= float(KW.get("gap", "0.04")):
                near.append(q)
        said = subprocess.run([bin, "predict", start, *[p for _, p in near[:int(KW.get("states", "3"))]], f"d={D:g}", "cmin=-2"], capture_output=True, text=True)
        guess = re.search(r"^start at D \S+ period (\S+)", said.stdout, re.M)
        want = stored_period(D) if len(done) < 3 else float(guess[1]) if guess else 0.0
        keys = [f"h={want / 2:.12f}"] if len(done) < 3 else []
        if len(done) < 3 and guess:  # the first states have no extrapolation: h from the stored periods, held while the rest settles, then freed
            P = solve(bin, start, trial, f"{log[:-9]}_pin.log", f"d={D:g}", *keys, "pinh=1", "it=6", *GRIDS[grid].split())
            P = solve(bin, trial, trial + ".2", log, f"d={D:g}", "it=4", *GRIDS[grid].split()) if P is not None else None
            if P is not None:
                os.replace(trial + ".2", trial)
        else:
            P = solve(bin, start, trial, log, f"d={D:g}", *keys, f"it={KW.get('it', '8')}", *GRIDS[grid].split()) if guess else None
        if guess and P is None:
            P = at_floor(log)  # good enough to extrapolate from; accepted periods come from moved()
        if P is not None and abs(P - want) < 0.02:
            iterations = len(re.findall(r"^  it \d", open(log).read(), re.M))
            print(f"D {D:g} period {P:.12f} start off by {P - want:+.1e} iterations {iterations} step {abs(last - D):g}", flush=True)
            os.replace(trial, out)
            done.insert(0, (D, out))
            step = min(most, step * (1.4 if iterations <= 3 else 1.15 if iterations == 4 else 1.0 if iterations == 5 else 0.7))
        else:
            os.replace(log, f"{log[:-4]}_{abs(last - D):g}.failed") if os.path.exists(log) else None
            step = abs(last - D) / 2
            print(f"D {D:g} failed ({said.stderr.strip()[-200:] if not guess else P}), step now {step:g}", flush=True)
            if step < 0.005:
                sys.exit(f"stopped at D {last:g}")


def moved_jobs(folder, D):
    """the two solves of the moved starts at D: (name, source, keys)"""
    source = dict(walked_states(os.path.join(folder, "sol")))[float(D)]
    dh = float(KW.get("dh", "0.001"))
    return [(f"s8_{float(D):g}_{grid}_{start}", source, [f"dh={sign * dh}", "it=30", *GRIDS[grid].split()])
            for grid, start, sign in (("G2", "up", 1), ("G3", "down", -1)) if KW.get("only", grid) == grid]


def moved(folder, *Ds):
    bin = os.path.expanduser(KW["bin"])
    for D in Ds:
        for name, source, keys in moved_jobs(folder, D):
            P = solve(bin, source, os.path.join(folder, "sol", name + ".txt"), os.path.join(folder, "logs", name + ".log"), *keys)
            print(name, "not solved" if P is None else f"period {P:.12f}", flush=True)


def read(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def write(name, fields, rows):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_log(path):
    """one converged solve from its log s8_<D>_<grid>_<start>.log, else None"""
    with open(path) as f:
        t = f.read()
    end = re.search(r"^SOLVED D \S+ period (\S+) \S+ (\d+) s", t, re.M)
    name = re.match(r"s8_([\d.]+)_(G\d|W)_(\w+)\.log$", os.path.basename(path))
    if not end or not name:
        return None
    first = t.split("\n")[0]
    its = re.findall(r"(?:-> |same matrix: residual )(\S+) .*?next (\S+)", t)
    row = {k: re.search(rf"\b{k}: (\d+)", first)[1] for k in ("n0", "nn", "nf", "k")}
    row.update(D=name[1], grid=name[2], start=name[3], start_period=f"{float(re.search(r'start period (\S+)', first)[1]):.9f}",
               pieces=re.search(r"pieces (\d+)", first)[1], period=str(round(Decimal(end[1]), 14)), residual=its[-1][0],
               last_step=its[-1][1], seconds=end[2])
    return row


def seven():
    """the periods of solution 7 by D: the accepted ones of flow_seven.csv, else the stored best"""
    P = {D: Decimal(str(P)) for D, P in stored(7)}
    P.update({float(r["D"]): Decimal(r["period"]) for r in read("flow_seven.csv")})
    return P


def accept(q, factor=1.0):
    """the row of flow_eight.csv for the solves q at one D, or None without two grids and starts moved to both sides"""
    fine = [r for r in q if r["grid"] not in WALKS]
    if len({(r["nn"], r["nf"]) for r in fine}) < 2:
        return None
    top = max(fine, key=lambda r: (int(r["nn"]), int(r["pieces"]), r["start"]))
    P = Decimal(top["period"])
    moved = [float(r["start_period"]) - float(P) for r in fine if abs(float(r["start_period"]) - float(P)) >= MOVED]
    if not (any(x > 0 for x in moved) and any(x < 0 for x in moved)):
        return None
    D = float(top["D"])
    p = [Decimal(r["period"]) for r in fine]
    walked = [Decimal(r["period"]) for r in q if r["grid"] in WALKS]
    sev = seven().get(D)
    want = factor * period_step.rule(D)
    return dict(zip(ACCEPTED, (top["D"], top["period"], f"{max(p) - min(p):.1e}", len(fine), " ".join(f"{x:+.0e}" for x in sorted(moved)),
                               f"{walked[-1] - P:.1e}" if walked else "", sev or "", f"{P - sev:.9f}" if sev else "",
                               f"{want:.6f}", f"{want / float(P - sev) - 1:+.5f}" if sev else "")))


def table(folder):
    rows = [r for r in map(read_log, sorted(glob.glob(os.path.join(folder, "logs", "*.log")))) if r]
    rows.sort(key=lambda r: (float(r["D"]), r["grid"], r["start"]))
    best = []
    for D in sorted({r["D"] for r in rows}, key=float):
        row = accept([r for r in rows if r["D"] == D])
        best += [row] if row else []
    for r in best:
        print(" ".join(f"{k}={r[k]}" for k in ACCEPTED))
    print(len(rows), "solves,", len(best), "accepted")
    walk = {(float(r["D"]), r["grid"]): r["period"] for r in rows if r["grid"] in WALKS}
    for D in sorted({d for d, g in walk if all((d, w) in walk for w in WALKS)}, reverse=True):
        print(f"D {D:g}: walk on G1 minus on W {float(walk[D, 'G1']) - float(walk[D, 'W']):+.1e}")
    if "write" in KW:
        write("flow_eight_solves.csv", SOLVES, rows)
        write("flow_eight.csv", ACCEPTED, best)


def check():
    solves, rows = read("flow_eight_solves.csv"), read("flow_eight.csv")
    first = rows[0]["D"]
    if MUT == "grid":
        solves = [r for r in solves if not (r["D"] == first and r["grid"] == "G3")]
    if MUT == "side":
        solves = [r for r in solves if not (r["D"] == first and r["start"] == "down")]
    if MUT == "period":
        rows[0]["period"] = str(Decimal(rows[0]["period"]) + Decimal("1e-8"))
    ok = True
    for r in rows:
        again = accept([s for s in solves if s["D"] == r["D"]], 1.05 if MUT == "rule" else 1.0)
        bad = ["not accepted by its solves"] if again is None else [k for k in ACCEPTED if str(again[k]) != r[k]]
        print(f"D {r['D']}: {r['period']} +- {r['error']}" + (f", step {r['step']} rule {r['rule']} miss {r['miss']}" if r["step"] else "")
              + ("  FAIL: " + ", ".join(bad) if bad else ""))
        ok &= not bad
    return ok


def drive(folder):
    """the whole walk, by itself: down on G1 from D 11.6 to D 7 and D 6; the moved starts at D 7 run beside the walk to D 6, those at D 6 after it.
    Every step is skipped when its state or log is there."""
    bin = os.path.expanduser(KW["bin"])
    me = [sys.executable, os.path.abspath(__file__), "walk", folder, f"--bin={bin}", *(f"--{k}={v}" for k, v in KW.items() if k in ("step", "max-step", "gap", "states", "it", "threads", "tol"))]
    for d in ("sol", "logs"):
        os.makedirs(os.path.join(folder, d), exist_ok=True)
    have = lambda D, g: os.path.exists(os.path.join(folder, "sol", f"s8_{D:g}_{g}.txt"))
    undone = lambda D: [n for n, _, _ in moved_jobs(folder, D) if not (os.path.exists(os.path.join(folder, "logs", n + ".log")) and "SOLVED" in open(os.path.join(folder, "logs", n + ".log")).read())]
    started = lambda D: [subprocess.Popen([sys.executable, os.path.abspath(__file__), "moved", folder, str(D), f"--bin={bin}", f"--only={n.split('_')[2]}", "--threads=2"]) for n in undone(D)]
    if not have(7.0, "G1"):
        subprocess.run([*me, "--to=7", "--grid=G1"], check=True)
    jobs = started(7)
    if not have(6.0, "G1"):
        subprocess.run([*me, "--to=6", "--grid=G1"], check=True)
    for j in jobs:
        j.wait()
    for j in started(6):
        j.wait()


if __name__ == "__main__":
    commands = {"known": lambda: known(ARGS[1]), "walk": lambda: walk(ARGS[1]), "moved": lambda: moved(*ARGS[1:]), "table": lambda: table(ARGS[1]), "check": check,
                "drive": lambda: drive(ARGS[1])}
    sys.exit(1 if commands[ARGS[0]]() is False else 0)
