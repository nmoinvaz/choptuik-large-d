#!/usr/bin/env python3
"""Solution 8 near D 9 from shorter solutions at the same D (#1326, notes/EIGHT_NINE.md).

Run from the repository's root as
  python3 solver/newmath/flow_eight9.py walk DIR STATE STATE [STATE ...] --bin=BIN --to=D
      [--step=0.1 --min-step=0.005 --states=4 --threads=5 --solve="KEY=V ..."]
  python3 solver/newmath/flow_eight9.py held DIR STATE [STATE ...] --bin=BIN --to=H
      [--step=0.02 --max-step=0.1 --min-step=0.002 --states=3 --threads=5]
  python3 solver/newmath/flow_eight9.py close OUT STATE --bin=BIN [--threads=5]
BIN is flow_period or the program that flow_build.py builds. held and close need the latter.
--solve adds keys of `solve` (drop=10 full=1e-5 need the program of flow_build.py).
walk  follows one solution in D from solved states: each start is the polynomial in D through the last states. DIR gets a
      state and a log per D and a row per D in walk.csv. Exits 1 when the step falls under --min-step.
held  walks the half period h at one D from solved states. h and the value at the center are held, and two shapes added to
      the closing equation take up what is left: sizes mu1 and mu2, both zero at a solution. The start of each step is the
      polynomial in h through the last states (`build`). DIR gets a state and a log per h and a row h,mu1,mu2,center in
      held.csv.
close solves a state with h free again, and prints the period and the number of Newton steps."""
import os
import subprocess
import sys

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
SOLVE = ["it=20", "tol=1e-10"]
HELD = ["push=x20,x38", "it=12", "tol=1e-9", "drop=10", "full=1e-3"]
BUILD = ["back=1.2", "fore=0", "core=0", "deeper=0"]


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


def weights(hs, h):
    """of the polynomial through hs, taken at h"""
    out = []
    for i, a in enumerate(hs):
        w = 1.0
        for j, b in enumerate(hs):
            if i != j:
                w *= (h - b) / (a - b)
        out.append(w)
    return out


def held(out, states):
    binary, to = os.path.abspath(KW["bin"]), float(KW["to"])
    step, top, low = (float(KW.get(k, d)) for k, d in (("step", 0.02), ("max-step", 0.1), ("min-step", 0.002)))
    keep = int(KW.get("states", 3))
    os.makedirs(out, exist_ok=True)
    done = [(head(s)[1], s) for s in states]
    sign = 1 if to > done[-1][0] else -1
    done.sort(key=lambda v: sign * v[0])
    while sign * (to - done[-1][0]) > 1e-9:
        h = done[-1][0] + sign * step
        if sign * (h - to) > -0.3 * step:
            h = to
        name = os.path.join(out, f"h{h:.5f}")
        start = name + ".start"
        near = done[-keep:]
        w = weights([a for a, _ in near], h)
        b = run([binary, "build", start, *[s for _, s in near], "w=" + ",".join(f"{v:.12f}" for v in w),
                 f"h={h!r}", *BUILD])
        if b.returncode == 0 and solve(binary, start, name, HELD):
            with open(name + ".log") as f:
                rows = f.read().split("\n")
            last = [x.split() for x in rows if x.strip().startswith("pushed:")][-1]
            center, mu1, mu2 = last[4], last[6], last[7]
            its = sum(x.startswith("  it ") for x in rows)
            done.append((h, name + ".txt"))
            with open(os.path.join(out, "held.csv"), "a") as f:
                f.write(f"{h:.12f},{mu1},{mu2},{center}\n")
            print(f"h {h:.5f} mu {mu1} {mu2} center {center} its {its}", flush=True)
            if its <= 5:
                step = min(step * 1.5, top)
        else:
            print(f"h {h:.5f} not solved", flush=True)
            step /= 2
            if step < low:
                sys.exit("step under --min-step")
    print("reached", to)


def close(out, state):
    binary = os.path.abspath(KW["bin"])
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    ok = solve(binary, state, out, SOLVE + ["drop=10", "full=1e-5"])
    with open(out + ".log") as f:
        rows = f.read().split("\n")
    for x in rows:
        if x.startswith(("SOLVED", "NOT SOLVED")):
            print(x)
    print("Newton steps", sum(x.startswith("  it ") for x in rows))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    mode = ARGS[0] if ARGS else ""
    if "bin" not in KW or mode not in ("walk", "held", "close") or len(ARGS) < {"walk": 4, "held": 3, "close": 3}[mode]:
        sys.exit(__doc__)
    if mode == "close":
        close(ARGS[1], ARGS[2])
    elif "to" not in KW:
        sys.exit(__doc__)
    else:
        {"walk": walk, "held": held}[mode](ARGS[1], ARGS[2:])
