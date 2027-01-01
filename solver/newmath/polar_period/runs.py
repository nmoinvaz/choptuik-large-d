#!/usr/bin/env python3
"""The runs behind polar_period.csv: every solve of polar.cpp with its options, one log per run.

    python3 runs.py --exe ./polar --flow DIR --work DIR --solution 1|2|3 [--only NAME,...] [--threads 5] [--dry]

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
# solution 3 is near singular: scale by the field and damp the reduced system, in two stages, first with natural damping
# and then accepting a step when the residual falls
NEAR = ["--steps", "16", "--refine", REFINE, "--tol", "1e-5", "--rtol", "1e-8", "--weight", "field"]
SOL3A = NEAR + ["--mu", "1e-13", "--maxit", "4"]
SOL3 = NEAR + ["--mu", "1e-12", "--damp", "residual", "--maxit", "8"]
SOLUTIONS = {
    # flow file, M of the start, S, map of the start, map, first stage, options of polar.cpp, grids, moved starts on grid
    1: ("s1_4_G3.txt", 96, 32, "0.1", "0.1", None, ["--steps", "6", "--tol", "1e-10"], [64, 80, 96, 128], 96),
    2: ("s2_4_G3.txt", 224, 32, "0.01", "0.01", None, ["--steps", "16", "--refine", REFINE, "--tol", "1e-9"],
        [192, 224, 256, 288], 224),
    3: ("s3_4_G3.txt", 448, 48, "0.01", "0.003", SOL3A, SOL3, [320, 288, 384], 320),  # a start on 0.003 is noisy
}
# runs with their own start and options. At M 288 solution 2 has residuals of 2e-15 but its step stays near 2e-8
OWN = {"s2_M288": ("s2_M256", ["--tol", "1e-7"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--flow", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--solution", type=int, required=True, choices=sorted(SOLUTIONS))
    ap.add_argument("--only", default=None)
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--drift", action="store_true", help="print how far each grid's period moves per unit of residual")
    ap.add_argument("--mutate", choices=["adjoint"], help="break the drift, so that its check fails")
    a = ap.parse_args()
    flow, M0, S, B0, B, first_stage, opts, grids, moved = SOLUTIONS[a.solution]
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
                subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=env)
        else:
            subprocess.run(cmd, check=True, env=env, stdout=subprocess.DEVNULL)

    start = path("s%d_start.txt" % a.solution)
    if not a.drift and not os.path.exists(start):
        call([sys.executable, os.path.join(HERE, "start.py"), os.path.join(a.flow, flow), start,
              "--M", str(M0), "--S", str(S), "--map=" + B0])

    # name, grid, state to start from, extra options, with a first stage or not
    first = "s%d_M%d" % (a.solution, grids[0])
    runs = [(first, grids[0], start, [], True)]
    runs += [("s%d_M%d" % (a.solution, M), M, path(first + ".state"), [], False) for M in grids[1:]]
    # the moved starts: period and fields of one grid's solution, both moved by 0.1 %
    solved = path("s%d_M%d.state" % (a.solution, moved))
    runs += [("s%d_M%d_%s" % (a.solution, moved, tag), moved, solved, ["--move", s, "--scale", s], True)
             for tag, s in (("plus", "0.001"), ("minus", "-0.001"))]
    for name, M, frm, extra, staged in runs:
        if a.only and name not in a.only.split(","):
            continue
        if a.drift:
            if not extra or name == first:
                ops = path("m%d_%s.ops" % (M, B))
                more = opts + ["--mu", "0"] + (["--mutate", a.mutate] if a.mutate else [])
                log = path(name + "_drift.log")
                call([a.exe, ops, path(name + ".state"), os.devnull, "--threads", str(a.threads), *more], log)
                if not a.dry:
                    print("  " + open(log).read().rstrip().split("\n")[-1], flush=True)
            continue
        if name in OWN:
            frm, extra = path(OWN[name][0] + ".state"), OWN[name][1]
        log = path(name + ".log")
        if os.path.exists(log) and open(log).read().rstrip().split("\n")[-1].startswith("converged"):
            continue
        ops = path("m%d_%s.ops" % (M, B))
        if not os.path.exists(ops):
            call([sys.executable, os.path.join(HERE, "ops.py"), "--M", str(M), "--stages", "5", "--map=" + B, ops])
        polar = lambda frm, to, more, log: call([a.exe, ops, frm, to, "--threads", str(a.threads), "--maxit", "20", *more], log)
        if first_stage and staged:  # the move belongs to the first stage
            polar(frm, path(name + "_a.state"), first_stage + extra, path(name + "_a.log"))
            frm, extra = path(name + "_a.state"), []
        polar(frm, path(name + ".state"), opts + extra, log)
        if not a.dry:
            print("  " + open(log).read().rstrip().split("\n")[-1], flush=True)


if __name__ == "__main__":
    main()
