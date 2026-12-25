#!/usr/bin/env python3
"""The fourth echoing solution (#1326) walked down in D with ladder_reduce.py, one D at a time.

    python3 fourth_low_walk.py OUTDIR --states=S1.npz[,S2.npz,...] --to=30 [--h=0.25 --hmax=2 --hmin=0.125 --M=48 --kf=17
        --ks=500 --kc=330 --threads=5 --deg=3 --cap=3600 --approach=held] [--allow_unraw]

Each D is the lowest one so far minus the step. p1's harmonics above --kf are tied by the quotients of the nearest
state's own ratios (ladder_start.py index, rewritten before each D). Plain Newton from the guess slides along the weak directions, so the default approach is held. The guess is the polynomial in 1/(D - 2) through
the --deg + 1 nearest states (ladder_reduce.py walk). A point whose Delta lands within --up (1e-4) of the guess's
takes a step 1.5 times longer, one beyond --down (2e-3) half. A point that does not solve, takes longer than --cap
seconds or lands beyond --jump (1e-2) is renamed to D<D>.failed<n>.* and the step halved; below --hmin the walk
stops, exit 1. With one state so far the guess is that state, and the two Delta tests are not applied.
OUTDIR/walk.jsonl has one row per try, with its grid: M, kf, kc, the first node, ks.
"""
import argparse
import glob
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_out import FLAG, HELP, require_raw  # noqa: E402


def meta_D(path):
    import numpy as np
    with np.load(path) as d:
        return float(json.loads(str(d["meta"]))["D"])


def nodes_of(path):
    import numpy as np
    with np.load(path) as d:
        return json.loads(str(d["meta"]))["nodes"]


def run(script, argv, log, cap):
    try:
        with open(log, "a") as f:
            return subprocess.run([sys.executable, "-u", os.path.join(HERE, script), *argv], stdout=f,
                                  stderr=subprocess.STDOUT, timeout=cap).returncode
    except subprocess.TimeoutExpired:
        return "cap"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--states", required=True)
    ap.add_argument("--to", type=float, required=True)
    for name, value in (("h", 0.25), ("hmax", 2.0), ("hmin", 0.125), ("up", 1e-4), ("down", 2e-3), ("jump", 1e-2), ("cap", 3600.0)):
        ap.add_argument(f"--{name}", type=float, default=value)
    for name, value in (("M", 48), ("kf", 17), ("ks", 500), ("kc", 330), ("threads", 5), ("deg", 3)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--approach", default="held", choices=["held", "newton"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    walk = os.path.join(a.outdir, "walk.jsonl")
    require_raw(walk, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    states = {meta_D(p): os.path.abspath(p) for p in a.states.split(",")}
    h = a.h
    while min(states) > a.to + 1e-9:
        D = max(a.to, min(states) - h)
        Ds = f"{D:.10g}"
        out, log = os.path.join(a.outdir, f"D{Ds}.npz"), os.path.join(a.outdir, f"D{Ds}.log")
        quot = os.path.join(a.outdir, f"D{Ds}.quot.json")
        t0 = time.time()
        nearest = states[min(states)]
        rc = run("ladder_start.py", ["index", os.path.join(a.outdir, "index_guess.npz"), quot, f"--states=4:{nearest}", "--n=4"], log, a.cap)
        if rc == 0:
            rc = run("ladder_reduce.py", ["walk", a.outdir, "--states=" + ",".join(states.values()), f"--D={Ds}", f"--M={a.M}",
                                          f"--kf={a.kf}", f"--tail={a.kf}", f"--quot={quot}", f"--ks={a.ks}", f"--kc={a.kc}",
                                          f"--deg={a.deg}", f"--approach={a.approach}", f"--threads={a.threads}", "--show=1"], log, a.cap)
        with open(log) as f:
            text = f.read()
        start = re.findall(rf"^D {re.escape(Ds)}, M \d+, from .*: Delta (\S+)$", text, re.M)
        solved = re.findall(rf"SOLVED D {re.escape(Ds)}: Delta (\d+\.\d+)", text)
        miss = abs(float(solved[-1]) - float(start[-1])) if rc == 0 and solved and start else None
        ok = miss is not None and (miss <= a.jump or len(states) == 1 and miss <= 5 * a.jump)
        row = dict(D=Ds, M=a.M, kf=a.kf, kc=a.kc, node=nodes_of(nearest)[0], ks=a.ks, h=h, exit=rc, passed=ok, Delta=solved[-1] if solved else None, miss=miss,
                   seconds=round(time.time() - t0))
        with open(walk, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds} h {h:g}: {'PASS' if ok else 'FAIL'} exit {rc} Delta {row['Delta']} miss {miss} {row['seconds']} s", flush=True)
        if ok:
            states[D] = out
            if len(states) > 2:
                h = min(a.hmax, h * 1.5) if miss < a.up else h / 2 if miss > a.down else h
            h = max(a.hmin, int(h / a.hmin) * a.hmin)
        else:
            n = len(glob.glob(os.path.join(a.outdir, f"D{Ds}.failed*.log")))
            for p in glob.glob(os.path.join(a.outdir, f"D{Ds}*")):
                rest = p[len(os.path.join(a.outdir, f"D{Ds}")):]
                if rest.startswith((".npz", ".log", ".quot", "_h")):
                    os.rename(p, os.path.join(a.outdir, f"D{Ds}.failed{n}{rest}"))
            if h <= a.hmin:
                return 1
            h = max(a.hmin, h / 2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
