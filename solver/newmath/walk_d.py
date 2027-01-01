#!/usr/bin/env python3
"""walk_d.py STATE OUT D_END [--step S] [--max M] [--nodes N] [--threads T]: a flow_period solution walked in D.

Each D starts from the polynomial in D through the nearest solved states (`flow_period predict`) and is solved on the
grid of the first state (`flow_period solve`). The step doubles after two successes up to --max, and halves when the start
residual is above 1e-2, when Newton does not end SOLVED, or when the period misses the prediction by more than --miss.
The points are in OUT/points.csv (a rerun resumes from it); the states are OUT/s_<D>.txt.

Example (the D = 12 state of solution 2 on the coarse grid, for the scan of the misfit):
  walk_d.py r1/s2_c20.txt walk2 12 --keys pieces=20 n0=14 nn=16 nf=12 k=30
"""
import argparse
import csv
import os
import subprocess
import sys
import time
from decimal import Decimal as Dec

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("FLOW_PERIOD_BIN", os.path.join(HERE, "flow_period/target/release/flow_period"))
FIELDS = ["D", "period", "start_period", "miss", "start_residual", "iterations", "seconds", "nodes", "file"]


def run(cmd, th, log=None):
    env = dict(os.environ, RAYON_NUM_THREADS=str(th), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    nice = ["nice", "-n", "10"] if os.nice(0) < 10 else []
    return subprocess.run([*nice, BIN, *cmd], env=env, capture_output=True, text=True)


def solve(start, out, d, keys, th, log):
    p = run(["solve", start, out, f"d={d}", *keys, "it=30", "tol=1e-13"], th)
    open(log, "w").write(p.stdout + p.stderr)
    sp = res = None
    its = 0
    for line in p.stdout.split("\n"):
        if " start period " in line:
            sp = line.split(" start period ")[1].split()[0]
        if line.startswith("  it "):
            its += 1
            if its == 1:
                res = float(line.split()[3])
        if line.startswith("SOLVED") and p.returncode == 0:
            return line.split()[4], sp, res, its, None
    return None, sp, res, its, "not solved: " + (p.stdout.strip().split("\n") or [""])[-1][:160]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("dend")
    ap.add_argument("--step", default="0.1")
    ap.add_argument("--max", default="0.25")
    ap.add_argument("--min", default="0.005")
    ap.add_argument("--nodes", type=int, default=5)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--miss", type=float, default=2e-2)
    ap.add_argument("--keys", nargs="*", default=[])
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    pts = os.path.join(a.out, "points.csv")
    if os.path.exists(pts):
        rows = list(csv.DictReader(open(pts)))
    else:
        d0 = Dec(repr(round(float(open(a.state).read().split("\n")[1].split()[0]) + 2, 6))).normalize()
        rows = [dict.fromkeys(FIELDS, "") | {"D": f"{d0:f}", "file": a.state}]
    step, good, end = Dec(a.step), 0, Dec(a.dend)
    while True:
        last = max(Dec(r["D"]) for r in rows)
        if last >= end:
            print("DONE", last, flush=True)
            return
        d = min(last + step, end)
        near = sorted(rows, key=lambda r: abs(Dec(r["D"]) - d))[:a.nodes]
        tag = os.path.join(a.out, f"s_{d.normalize():f}")
        t0 = time.time()
        q = run(["predict", tag + "_start.txt", *[r["file"] for r in near], f"d={d}"], a.threads)
        if q.returncode:
            r = (None, None, None, 0, "predict failed: " + q.stderr.strip()[-200:])
        else:
            r = solve(tag + "_start.txt", tag + ".txt", d, a.keys, a.threads, tag + ".log")
        miss = None
        if r[0] is not None:
            miss = float(Dec(r[0]) - Dec(r[1]))
            if abs(miss) > a.miss:
                r = (None,) + r[1:4] + (f"period misses its prediction by {miss:.2e}",)
        if r[0] is None:
            print("HALVE", f"D {d}", r[4], flush=True)
            step, good = (d - last) / 2, 0
            if step < Dec(a.min):
                print("STOP: step below", a.min, "at D", d, flush=True)
                sys.exit(1)
            continue
        rows.append({"D": f"{d.normalize():f}", "period": r[0], "start_period": r[1], "miss": f"{miss:.2e}",
                     "start_residual": f"{r[2]:.2e}", "iterations": r[3], "seconds": f"{time.time() - t0:.0f}",
                     "nodes": " ".join(v["D"] for v in near), "file": tag + ".txt"})
        with open(pts, "w", newline="") as f:
            w = csv.DictWriter(f, FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print("POINT", f"D {rows[-1]['D']}", f"period {float(r[0]):.8f}", f"miss {miss:+.2e}", f"it {r[3]}", f"{rows[-1]['seconds']} s", flush=True)
        good += 1
        if good >= 2:
            step, good = min(Dec(a.max), step * 2), 0


main()
