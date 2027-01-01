#!/usr/bin/env python3
"""The runs behind polar_period.csv: every solve of polar_period with its options, one log per run.

    python3 runs.py --exe target/release/polar_period --flow DIR --work DIR --solution 1|2|3 [--only NAME,...] [--threads 6] [--dry]
    python3 runs.py ... --solution 1|2 --drift      how far each grid's period moves per unit of residual
    python3 runs.py ... --solution 1|2 --confirm    multisolver's confirm: the moved grid's solution again from the period
                                                   moved up and down by 1e-3, and on the next finer grid

--flow is the directory with the flow_period solution files s1_4_G3.txt, s2_4_G3.txt and s3_4_G3.txt (raw2
I1326-flow-low-mm5). They give only the first start of each solution, made by start.py. Every other run starts from that
start or from a state an earlier run in the list wrote. A run whose log ends with "converged" is not repeated.
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# time steps by piece: the two pieces at each end of the half period take more
REFINE = "0:8,1:4,-1:4,-2:2"
FINE = ["--steps", "16", "--refine", REFINE]
SOLUTIONS = {
    # flow file, M of the start, S, map of the start, map, options of polar_period, grids, the grid of the moved starts
    1: ("s1_4_G3.txt", 96, 32, "0.1", "0.1", ["--steps", "6"], [64, 80, 96, 128], 96),
    2: ("s2_4_G3.txt", 224, 32, "0.01", "0.01", FINE, [192, 224, 256, 288], 224),
    # solution 3 is near singular: the factors scale by the field
    3: ("s3_4_G3.txt", 448, 48, "0.01", "0.003", FINE + ["--weight", "field"],
        [320, 288, 384], 320),  # a start on 0.003 is noisy
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--flow", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--solution", type=int, required=True, choices=sorted(SOLUTIONS))
    ap.add_argument("--only", default=None)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--drift", action="store_true", help="print how far each grid's period moves per unit of residual")
    ap.add_argument("--confirm", action="store_true", help="run multisolver's confirm after the runs")
    ap.add_argument("--mutate", choices=["adjoint", "coarse"],
                    help="break the drift (adjoint) or give confirm half the points as its finer grid (coarse)")
    a = ap.parse_args()
    flow, M0, S, B0, B, opts, grids, moved = SOLUTIONS[a.solution]
    os.makedirs(a.work, exist_ok=True)
    path = lambda name: os.path.join(a.work, name)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    if a.drift:
        env["POLAR_DRIFT"] = "1"

    def call(cmd, log=None):
        print(" ".join(cmd) + (" > " + log if log else ""), flush=True)
        if a.dry:
            return
        if log:
            with open(log, "w") as f:
                return subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env).returncode
        else:
            subprocess.run(cmd, check=True, env=env, stdout=subprocess.DEVNULL)

    if a.confirm:
        finer = moved // 2 if a.mutate == "coarse" else min(M for M in grids if M > moved)
        ops = path("m%d_%s.ops" % (finer, B))
        if not os.path.exists(ops) and not a.dry:
            call([sys.executable, os.path.join(HERE, "ops.py"), "--M", str(finer), "--stages", "5", "--map=" + B, ops])
        log = path("s%d_confirm%s.log" % (a.solution, "_coarse" if a.mutate == "coarse" else ""))
        cmd = [a.exe, "confirm", path("m%d_%s.ops" % (moved, B)), ops,
               path("s%d_M%d.state" % (a.solution, moved)), "--threads", str(a.threads), "--maxit", "20", *opts]
        print(" ".join(cmd) + " > " + log, flush=True)
        if a.dry:
            return
        with open(log, "w") as f:
            code = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env).returncode
        print("  " + open(log).read().rstrip().split("\n")[-1])
        sys.exit(code)

    start = path("s%d_start.txt" % a.solution)
    if not a.drift and not os.path.exists(start):
        call([sys.executable, os.path.join(HERE, "start.py"), os.path.join(a.flow, flow), start,
              "--M", str(M0), "--S", str(S), "--map=" + B0])

    # name, grid, state to start from, extra options
    first = "s%d_M%d" % (a.solution, grids[0])
    runs = [(first, grids[0], start, [])]
    runs += [("s%d_M%d" % (a.solution, M), M, path(first + ".state"), []) for M in grids[1:]]
    # the moved starts: period and fields of one grid's solution, both moved by 0.1 %
    solved = path("s%d_M%d.state" % (a.solution, moved))
    runs += [("s%d_M%d_%s" % (a.solution, moved, tag), moved, solved, ["--move", s, "--scale", s])
             for tag, s in (("plus", "0.001"), ("minus", "-0.001"))]
    failed = 0
    for name, M, frm, extra in runs:
        if a.only and name not in a.only.split(","):
            continue
        if a.drift:
            if not extra or name == first:
                ops = path("m%d_%s.ops" % (M, B))
                more = opts + (["--mutate", a.mutate] if a.mutate else [])
                log = path(name + "_drift.log")
                failed += bool(call([a.exe, ops, path(name + ".state"), os.devnull, "--threads", str(a.threads), *more],
                                    log))
                if not a.dry:
                    print("  " + open(log).read().rstrip().split("\n")[-1], flush=True)
            continue
        log = path(name + ".log")
        if os.path.exists(log) and open(log).read().rstrip().split("\n")[-1].startswith("converged"):
            continue
        ops = path("m%d_%s.ops" % (M, B))
        if not os.path.exists(ops):
            call([sys.executable, os.path.join(HERE, "ops.py"), "--M", str(M), "--stages", "5", "--map=" + B, ops])
        cmd = [a.exe, ops, frm, path(name + ".state"), "--threads", str(a.threads), "--maxit", "20", *opts, *extra]
        call(cmd, log)
        if not a.dry:
            print("  " + open(log).read().rstrip().split("\n")[-1], flush=True)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
