#!/usr/bin/env python3
"""Held fields at D = 4: half periods h at which H closes up to two pushes mu_i (r/R)^p_i, walked up in h (#1326).

A held field has h given, not solved for. At a solution both mu vanish. The start of each step is a polynomial in h
through 2 to --states of the last states, whichever leaves the smallest residual (`build` of flow_period with flow_build.patch), and the solve is `solve ... push=x20,x38`.

Run from the repository's root as
  python3 solver/newmath/flow_held.py walk DIR STATE STATE [STATE ...] --bin=BIN --to=H
      [--step=0.04 --max-step=0.2 --min-step=0.002 --states=4 --gate=5e-4 --pieces=30 --amp=A,H0,SLOPE --threads=6]
amp: the held value is A + SLOPE (h - H0), so that the fields lie on one smooth path; without it the start's value is held.
DIR gets a state and a log per field and a row per field in walk.csv. Exits 1 when the step falls under --min-step."""
import os
import subprocess
import sys
import time

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
GRID = ["deeper=0", "n0=20", "nn=24", "nf=18", "k=50"]
SOLVE = ["push=x20,x38", "it=8", "tol=1e-6", "drop=10", "full=1e-3"]


def read_h(path):
    with open(path) as f:
        return float(f.read().split("\n")[2].split()[0])


def weights(hs, h):
    out = []
    for i, a in enumerate(hs):
        p = 1.0
        for j, b in enumerate(hs):
            if i != j:
                p *= (h - b) / (a - b)
        out.append(p)
    return out


def run(cmd, env):
    return subprocess.run(["nice", "-n", "10", *cmd], capture_output=True, text=True, env=env)


def walk(out, states):
    binary, to = os.path.abspath(KW["bin"]), float(KW["to"])
    step, top, low = (float(KW.get(k, d)) for k, d in (("step", 0.04), ("max-step", 0.2), ("min-step", 0.002)))
    keep, gate, threads = int(KW.get("states", 4)), float(KW.get("gate", 5e-4)), KW.get("threads", "6")
    env = dict(os.environ, RAYON_NUM_THREADS=threads, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    os.makedirs(out, exist_ok=True)
    solved = sorted(((read_h(s), s) for s in states))
    table = os.path.join(out, "walk.csv")
    if not os.path.exists(table):
        with open(table, "w") as f:
            f.write("h,mu1,mu2,center,residual,iterations,start_residual,seconds,dmu1_dh,dmu2_dh,dmu1_dA,dmu2_dA\n")
    while solved[-1][0] < to - 1e-9:
        h = min(solved[-1][0] + step, to)
        name = os.path.join(out, f"h{h:.5f}")
        start, t0 = name + ".start", time.time()
        # states closer than 0.7 step to a later one make the weights large, so they are left out
        spread = [solved[-1]]
        for x in reversed(solved[:-1]):
            if spread[0][0] - x[0] >= 0.7 * step and len(spread) < keep:
                spread.insert(0, x)
        tries = []
        for m in range(2, len(spread) + 1):
            last = spread[-m:]
            w = weights([a for a, _ in last], h)
            trial = f"{start}{m}"
            b = run([binary, "build", trial, *[s for _, s in last], "w=" + ",".join(f"{v:.12f}" for v in w),
                     f"h={h:.15f}", "pieces=" + KW.get("pieces", "30"), *GRID], env)
            if b.returncode:
                sys.exit(f"build failed at h {h}: {b.stdout[-500:]}{b.stderr[-500:]}")
            r = run([binary, "resid", trial], env).stdout
            tries.append((float(r.split(" points ")[1].split()[0]), m, trial))
        first, order, trial = min(tries)
        os.replace(trial, start)
        for _, _, other in tries:
            if other != trial:
                os.remove(other)
        if first > gate:
            print(f"h {h:.5f} start residual {first:.2e} over the gate", flush=True)
            step /= 2
            if step < low:
                sys.exit("step under --min-step")
            continue
        amp = [float(v) for v in KW["amp"].split(",")] if "amp" in KW else None
        held = [f"amp={amp[0] + amp[2] * (h - amp[1]):.15f}"] if amp else []
        s = run([binary, "solve", start, name + ".txt", *SOLVE, *held], env)
        with open(name + ".log", "w") as f:
            f.write(s.stdout + s.stderr + f"exit {s.returncode}\n")
        sec = time.time() - t0
        pushed = [x.split() for x in s.stdout.split("\n") if x.strip().startswith("pushed:")]
        its = len(pushed)
        if s.returncode:
            print(f"h {h:.5f} NOT SOLVED from {first:.2e}, {sec:.0f} s", flush=True)
            step /= 2
            if step < low:
                sys.exit("step under --min-step")
            continue
        p = pushed[-1]
        center, mu1, mu2, res = p[4], p[6], p[7], p[9]
        t = [x.split() for x in s.stdout.split("\n") if x.strip().startswith("tangent:")]
        t = [t[-1][i] for i in (2, 3, 5, 6)] if t else [""] * 4
        with open(table, "a") as f:
            f.write(f"{h:.15f},{mu1},{mu2},{center},{res},{its},{first:.3e},{sec:.0f},{','.join(t)}\n")
        print(f"h {h:.5f} mu {mu1} {mu2} tangent {' '.join(t)} its {its} states {order} start {first:.2e} {sec:.0f} s", flush=True)
        solved.append((h, name + ".txt"))
        if its <= 3:
            step = min(step * (1.6 if first < gate / 5 else 1.25), top)
        elif its >= 6:
            step *= 0.7
    print("reached", to)


if __name__ == "__main__":
    if len(ARGS) < 4 or ARGS[0] != "walk" or "bin" not in KW or "to" not in KW:
        sys.exit(__doc__)
    walk(ARGS[1], ARGS[2:])
