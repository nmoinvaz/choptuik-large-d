#!/usr/bin/env python3
"""The fourth echoing solution (#1326, #1328) walked down in D with ladder_reduce.py, one D at a time.

    python3 fourth_low_walk.py OUTDIR --states 'GLOB[,GLOB]' --to 40 [--h 0.5 --hmax 1 --hmin 0.0625 --kc 330 --ks 500
        --M 32 --kf 9,13 --tail 5 --deg 3 --threads 4 --miss0 2.85e-7 --h0 1 --cap 3600 --mutate none|miss] [--allow_unraw]

Each D is the lowest one so far minus the step, never below --to. The guess is the polynomial in 1/(D - 2) through the
--deg + 1 nearest states. p1's harmonics above the last free one are held by quotients (ladder_start.py index), and every
point is solved twice: on the quotients of the nearest state, saved as D<D>_lag.npz, then on its own from there, saved as
D<D>.npz. Only the second value goes into the walk, the guesses and the table. The held approach is used: plain Newton
slides along the weak directions, and so do the full solves of form_s.py jump.

A miss is the solved Delta less the guess. A miss under --up (1e-8) takes a step 1.5 times longer, one over --down (1e-6)
half; a point that does not solve or takes over --cap seconds is renamed D<D>.failed<n>* and the step halved, and below
--hmin the walk stops, exit 1. It stops, exit 2, after a point whose miss is over --floor (3e-9) and over --ratio (10)
times the last one's scaled by (step/last step)^4; --miss0 and --h0 are the miss and step before the first point.
--mutate=miss multiplies the first point's miss by 1e6 for this test, which must exit 2. One row per point in
OUTDIR/walk.jsonl with its grid.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

import second_full as sf  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1")


def run(script, argv, log, cap):
    try:
        with open(log, "a") as f:
            return subprocess.run([sys.executable, "-u", os.path.join(HERE, script), *argv], stdout=f, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, **ENV), timeout=cap).returncode
    except subprocess.TimeoutExpired:
        return "cap"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--states", required=True)
    ap.add_argument("--to", type=float, required=True)
    for name, value in (("h", 0.5), ("hmax", 1.0), ("hmin", 0.0625), ("up", 1e-8), ("down", 1e-6), ("ratio", 10.0),
                        ("floor", 3e-9), ("miss0", 2.85e-7), ("h0", 1.0),
                        ("cap", 3600.0)):
        ap.add_argument(f"--{name}", type=float, default=value)
    for name, value in (("M", 32), ("tail", 5), ("ks", 500), ("kc", 330), ("threads", 4), ("deg", 3)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--kf", default="9,13")
    ap.add_argument("--mutate", default="none", choices=["none", "miss"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    walk = os.path.join(a.outdir, "walk.jsonl")
    require_raw(walk, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    paths = [os.path.abspath(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))
             if "_" not in os.path.basename(p) and ".failed" not in os.path.basename(p)]  # stage, first-pass, failed
    states = {p["D"]: p for p in map(sf.read, paths)}
    last, last_step, mutate, h = a.miss0, a.h0, a.mutate, a.h
    if os.path.exists(walk):
        done = [r for r in map(json.loads, open(walk)) if r["passed"]]
        if done:
            last, last_step = abs(done[-1]["miss"]), done[-1]["step"]
    while float(min(states)) > a.to + 1e-9:
        D = max(a.to, float(min(states)) - h)
        Ds = f"{D:.8f}".rstrip("0").rstrip(".")
        near = sorted(states.values(), key=lambda p: abs(1 / (p["D"] - 2) - 1 / (mp.mpf(Ds) - 2)))[:a.deg + 1]
        guess = sf.lagrange(near, mp.mpf(Ds))
        out, log = os.path.join(a.outdir, f"D{Ds}.npz"), os.path.join(a.outdir, f"D{Ds}.log")
        quot = os.path.join(a.outdir, f"D{Ds}.quot.json")
        step, lag = float(min(states) - mp.mpf(Ds)), out.replace(".npz", "_lag.npz")
        solver = [f"--D={Ds}", f"--M={a.M}", f"--tail={a.tail}", f"--ks={a.ks}", f"--kc={a.kc}", "--approach=held",
                  f"--threads={a.threads}", "--show=1"]

        def quotients(state):
            return run("ladder_start.py", ["index", os.path.join(a.outdir, "index_guess.npz"), quot,
                                           f"--states=4:{state}", "--n=4"], log, a.cap)

        t0 = time.time()
        rc = quotients(near[0]["path"])
        if rc == 0:
            rc = run("ladder_reduce.py", ["walk", a.outdir, "--states=" + ",".join(p["path"] for p in near),
                                          f"--kf={a.kf}", f"--quot={quot}", f"--deg={len(near) - 1}", *solver], log, a.cap)
        first = None
        if rc == 0 and os.path.exists(out):
            first = sf.read(out)["Delta"]
            for f in glob.glob(out + "*"):
                os.rename(f, f.replace(out, lag))
            rc = quotients(lag)
            if rc == 0:
                rc = run("ladder_reduce.py", [lag, out, f"--kf={a.kf.split(',')[-1]}", f"--quot={quot}", *solver], log, a.cap)
        row = dict(D=Ds, M=a.M, kf=a.kf, tail=a.tail, kc=a.kc, ks=a.ks, node=near[0]["meta"]["nodes"][0], step=step,
                   exit=rc, states=[mp.nstr(p["D"], 8) for p in near], guess=mp.nstr(guess, 20),
                   seconds=round(time.time() - t0))
        solved = rc == 0 and os.path.exists(out)
        if solved:
            p = sf.read(out)
            row.update(Delta=mp.nstr(p["Delta"], 36), miss=float(p["Delta"] - guess), own_shift=float(p["Delta"] - first),
                       A=p["A"], F=p["meta"].get("F"))
        miss = abs(row.get("miss", float("nan"))) * (1e6 if mutate == "miss" else 1)
        allowed = max(a.ratio * last * (step / last_step) ** 4, a.floor)
        jumped = solved and miss > allowed
        row.update(passed=solved, last_miss=last, last_step=last_step, allowed=allowed, jumped=jumped)
        with open(walk, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds} step {step:g}: {'PASS' if solved else 'FAIL exit ' + str(rc)} Delta {row.get('Delta')} "
              f"miss {row.get('miss')} own shift {row.get('own_shift')} {row['seconds']} s", flush=True)
        if jumped:
            print(f"STOP at D {Ds}: miss {miss:.2e} is over the {allowed:.2e} allowed after {last:.2e} at step {last_step:g}",
                  flush=True)
            return 2
        if solved:
            states[p["D"]] = p
            last, last_step, mutate = miss, step, "none"
            h = min(a.hmax, round(h * 1.5 / a.hmin) * a.hmin) if miss < a.up else max(a.hmin, h / 2) if miss > a.down else h
        else:
            n = len(glob.glob(os.path.join(a.outdir, f"D{Ds}.failed*.log")))
            for name in (f"D{Ds}.log", f"D{Ds}.npz*", f"D{Ds}_*", f"D{Ds}.quot.json"):
                for f in glob.glob(os.path.join(a.outdir, name)):
                    os.rename(f, os.path.join(a.outdir, os.path.basename(f).replace(f"D{Ds}", f"D{Ds}.failed{n}", 1)))
            if h <= a.hmin:
                return 1
            h = max(a.hmin, h / 2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
