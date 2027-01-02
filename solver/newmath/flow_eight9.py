#!/usr/bin/env python3
"""Solution 8 near D 9 from shorter solutions at the same D (#1326, notes/EIGHT_NINE.md).

Run from the repository's root as
  python3 solver/newmath/flow_eight9.py walk DIR STATE STATE [STATE ...] --bin=BIN --to=D
      [--step=0.1 --min-step=0.005 --states=4 --threads=5 --solve="KEY=V ..."]
BIN is flow_period or the program that flow_build.py builds.
--solve adds keys of `solve` (drop=10 full=1e-5 need the program of flow_build.py).
walk  follows one solution in D from solved states: each start is the polynomial in D through the last states. DIR gets a
      state and a log per D and a row per D in walk.csv. Exits 1 when the step falls under --min-step."""
import os
import subprocess
import sys

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
SOLVE = ["it=20", "tol=1e-10"]


def head(path):
    """D, half period and the number of pieces of a state"""
    with open(path) as f:
        row = f.read(200).split("\n")
    return float(row[1].split()[0]) + 2, float(row[2].split()[0]), int(row[2].split()[2])


def run(cmd):
    env = dict(os.environ, RAYON_NUM_THREADS=KW.get("threads", "5"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    return subprocess.run(["nice", "-n", "10", *cmd], capture_output=True, text=True, env=env)


def solve(binary, start, name, keys):
    """solves start to name.txt with the log name.log; True when it converged"""
    s = run([binary, "solve", start, name + ".txt", *keys])
    with open(name + ".log", "w") as f:
        f.write(s.stdout + s.stderr + f"exit {s.returncode}\n")
    return s.returncode == 0


def walk(out, states):
    binary, to = os.path.abspath(KW["bin"]), float(KW["to"])
    step, low, keep = float(KW.get("step", 0.1)), float(KW.get("min-step", 0.005)), int(KW.get("states", 4))
    os.makedirs(out, exist_ok=True)
    done = [(head(s)[0], s) for s in states]
    sign = 1 if to > done[-1][0] else -1
    done.sort(key=lambda v: sign * v[0])
    while sign * (to - done[-1][0]) > 1e-9:
        D = done[-1][0] + sign * step
        if sign * (D - to) > -0.3 * step:
            D = to
        name = os.path.join(out, f"D{D:.4f}")
        start = name + ".start"
        near = sorted(done, key=lambda v: abs(v[0] - D))[:keep]
        p = run([binary, "predict", start, *[s for _, s in near], f"d={D!r}", "cmin=-2"])
        if p.returncode == 0 and solve(binary, start, name, SOLVE + KW.get("solve", "").split()):
            done.append((D, name + ".txt"))
            h = head(name + ".txt")[1]
            with open(os.path.join(out, "walk.csv"), "a") as f:
                f.write(f"{D:.4f},{2 * h:.12f}\n")
            print(f"D {D:.4f} period {2 * h:.10f} solved", flush=True)
            step = min(step * 1.5, float(KW.get("step", 0.1)))
        else:
            print(f"D {D:.4f} not solved", flush=True)
            step /= 2
            if step < low:
                sys.exit("step under --min-step")
    print("reached", to)


if __name__ == "__main__":
    if len(ARGS) < 4 or ARGS[0] != "walk" or "bin" not in KW or "to" not in KW:
        sys.exit(__doc__)
    walk(ARGS[1], ARGS[2:])
