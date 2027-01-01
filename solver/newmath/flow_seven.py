#!/usr/bin/env python3
"""Solution 7 of the flow of one function, built from solutions 5 and 6 (notes/FLOW_SEVEN.md, #1326).

The program is solver/newmath/flow_period with solver/newmath/flow_seven.patch on a copy of it. The patch adds cone=WIDTH to its
predict command and a drift command (how far the period moves per unit of residual). Run from the repository's root as `python3 solver/newmath/flow_seven.py CMD`.

  build DIR                                  copies the program to DIR, applies the patch and builds it; prints the program's path
  start OUT HIGH LOW PERIOD --bin=PROGRAM    a start at the period PERIOD from two solutions at one D, HIGH the one with the longer
       [--cone=0.7]                          period; --cone=0 leaves the cone correction out
"""
import csv
import glob
import math
import os
import re
import resource
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def build(out):
    out = os.path.abspath(out)
    crate = os.path.join(HERE, "flow_period")
    os.makedirs(out, exist_ok=True)
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(os.path.join(crate, name), out)
    for name in ("src", ".cargo"):
        shutil.copytree(os.path.join(crate, name), os.path.join(out, name), dirs_exist_ok=True)
    subprocess.run(["patch", "-p1", "-d", out, "-i", os.path.join(HERE, "flow_seven.patch")], check=True)
    subprocess.run(["cargo", "build", "--release", "--manifest-path", os.path.join(out, "Cargo.toml")], check=True)
    print(os.path.join(out, "target", "release", "flow_period"))


def start(out, high, low, period):
    cone = float(KW.get("cone", "0.7"))
    extra = [f"cone={cone}"] if cone else []
    subprocess.run([os.path.expanduser(KW["bin"]), "predict", out, high, low, f"p={period}", "cmin=-2", *extra], check=True)


GRIDS = {"G1": "n0=20 nn=24 nf=18 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=50",
         "G2": "n0=26 nn=30 nf=22 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=60",
         "G3": "n0=28 nn=36 nf=26 jn=4 wn=0.3 wf=0.4 x1=0.2 xs=0.4 k=64 pieces=24"}
STOPS = (7.0, 6.0, 5.0, 4.5, 4.0)  # each walk solves these D exactly


def solve(bin, source, out, log, *keys, cpu=3600):
    """one solve under a CPU time limit; the period, or None when it did not converge"""
    with open(log, "w") as f:
        subprocess.run([bin, "solve", source, out, f"tol={KW.get('tol', '1e-11')}", *keys], stdout=f, stderr=subprocess.STDOUT,
                       preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu)))
    end = re.search(r"^SOLVED D \S+ period (\S+) ", open(log).read(), re.M)
    return float(end[1]) if end else None


def stored_period(D):
    """the parabola through the three stored periods of solution 7 at the lowest D"""
    with open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv")) as f:
        rows = sorted((float(r["D"]), float(r["Delta"])) for r in csv.DictReader(f) if r["solution"] == "7" and r["best"] == "1")[:3]
    return sum(P * math.prod((D - b) / (a - b) for b, _ in rows if b != a) for a, P in rows)


def walk(folder):
    bin, to = os.path.expanduser(KW["bin"]), float(KW.get("to", "4"))
    step, most = float(KW.get("step", "0.05")), float(KW.get("max-step", "0.4"))
    sol, logs = os.path.join(folder, "sol"), os.path.join(folder, "logs")
    done = sorted((float(m[1]), p) for p in glob.glob(os.path.join(sol, "s7_*_G1.txt")) if (m := re.search(r"s7_([\d.]+)_G1", p)))
    assert done, "no solved state in DIR/sol"
    while done[0][0] > to + 1e-9:
        last = done[0][0]
        D = round(max([last - step, to, *(s for s in STOPS if s < last - 1e-9)]), 4)
        start, out = os.path.join(folder, "start.txt"), os.path.join(sol, f"s7_{D:g}_G1.txt")
        log = os.path.join(logs, f"s7_{D:g}_G1_walk.log")
        trial = os.path.join(folder, "trial.txt")  # the program saves unfinished states, so a state is named solved only at the end
        said = subprocess.run([bin, "predict", start, *[p for _, p in done[:int(KW.get("states", "6"))]], f"d={D:g}", "cmin=-2"], capture_output=True, text=True)
        guess = re.search(r"^start at D \S+ period (\S+)", said.stdout, re.M)
        want = stored_period(D) if len(done) < 3 else float(guess[1]) if guess else 0.0
        keys = [f"h={want / 2:.12f}"] if len(done) < 3 else []
        P = solve(bin, start, trial, log, f"d={D:g}", *keys, f"it={KW.get('it', '30' if len(done) < 3 else '12')}", *GRIDS["G1"].split()) if guess else None
        if P is not None and abs(P - want) < 0.02:
            iterations = len(re.findall(r"^  it \d", open(log).read(), re.M))
            print(f"D {D:g} period {P:.12f} start off by {P - want:+.1e} iterations {iterations} step {last - D:g}", flush=True)
            os.replace(trial, out)
            done.insert(0, (D, out))
            step = min(most, step * (1.4 if iterations <= 3 else 1.15 if iterations == 4 else 1.0 if iterations == 5 else 0.7))
        else:
            os.replace(log, f"{log[:-4]}_{last - D:g}.failed") if os.path.exists(log) else None
            step = (last - D) / 2
            print(f"D {D:g} failed ({said.stderr.strip()[-200:] if not guess else P}), step now {step:g}", flush=True)
            if step < 0.005:
                sys.exit(f"stopped at D {last:g}")


def moved(folder, *Ds):
    bin, dh = os.path.expanduser(KW["bin"]), float(KW.get("dh", "0.001"))
    for D in Ds:
        source = os.path.join(folder, "sol", f"s7_{float(D):g}_G1.txt")
        for grid, start, sign in (("G2", "up", 1), ("G3", "down", -1)):
            name = f"s7_{float(D):g}_{grid}_{start}"
            P = solve(bin, source, os.path.join(folder, "sol", name + ".txt"), os.path.join(folder, "logs", name + ".log"), f"dh={sign * dh}", "it=30",
                      *GRIDS[grid].split(), cpu=20000)
            print(name, "not solved" if P is None else f"period {P:.12f}", flush=True)


if __name__ == "__main__":
    {"build": lambda: build(ARGS[1]), "start": lambda: start(*ARGS[1:5]), "walk": lambda: walk(ARGS[1]), "moved": lambda: moved(*ARGS[1:])}[ARGS[0]]()
