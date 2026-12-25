#!/usr/bin/env python3
"""The fourth echoing solution (#1326, #1328) walked down in D with ladder_reduce.py, one D at a time.

    python3 fourth_low_walk.py OUTDIR --states 'GLOB[,GLOB]' --to 40 [--h 1 --hmax 1 --hmin 0.0625 --kc 330 --ks 500
        --M 32 --kf 9,13 --tail 5 --deg 4 --threads 4 --floor 3e-9 --scatter 3e-11 --cap 3600 --top 0
        --tailmax 0 --kscheck --mutate none|miss|tail|ks]
        [--allow_unraw]

Each D is the lowest one so far minus the step, never below --to. The guess is the polynomial in 1/(D - 2) through the
--deg + 1 nearest states. p1's harmonics above the last free one are held by the quotients of the nearest state
(ladder_start.py index); solving a point again on its own quotients moves Delta by under 1e-10. The held approach is used:
plain Newton slides along the weak directions, and so do the full solves of form_s.py jump. The states given must be
this solver's own: the stored D 45 to 47 are 5e-10 to 9e-10 above what it gives, which the extrapolation takes to 1e-8.

A miss is the solved Delta less the guess; miss_lower is the same for one degree less. Each row also has the
extrapolation's weights and their sum of sizes times --scatter, what scatter of that size in the states does to the
miss. A miss under --up (3e-10) takes a step 1.5 times longer, one over --down (1.5e-9) half; a point that does not
solve or takes over --cap seconds is renamed D<D>.failed<n>* and the step halved, and below --hmin the walk stops,
exit 1. It stops, exit 2, after a point whose miss is over --floor (3e-9). --mutate=miss multiplies the first point's
miss by 1e6 for this test, which must exit 2. One row per point in OUTDIR/walk.jsonl with its grid.

--top holds p1 to that harmonic, the quotients above 23 continuing ladder_start.py's power law. top_quarter is the
largest harmonic of p1 from 3M/4 up over the first. A point where it is above --tailmax ends the walk, exit 3: the grid
is too coarse from there. --mutate=tail multiplies the first point's by 1e12 for that test, which must exit 3.

--kscheck runs horizon_ks_check.py before each solve, on the nearest state at the new D, with --ks against 1.3 times it.
A series that has not converged ends the walk, exit 4. --mutate=ks moves the check's last node to 0.7 for that test,
which on 64 points must exit 4.
"""
import argparse
import glob
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import second_full as sf  # noqa: E402
from octo_corrector import load_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1")


def run(script, argv, log, cap):
    try:
        with open(log, "a") as f:
            return subprocess.run([sys.executable, "-u", os.path.join(HERE, script), *argv], stdout=f, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, **ENV), timeout=cap).returncode
    except subprocess.TimeoutExpired:
        return "cap"


def extend(path, top):
    """the quotients of --quot's file continued to harmonic top, by the power law of its last one"""
    d = json.load(open(path))
    q = d["quotients"]
    last = max(int(j) for j in q)
    lg = lambda j: math.log((j - 2) ** 2 / (j * (j - 4)))  # noqa: E731
    power = math.log(abs(complex(*q[str(last)]))) / lg(last)
    for j in range(last + 2, top + 1, 2):
        q[str(j)] = [math.exp(power * lg(j)), 0.0]
    with open(path, "w") as f:
        json.dump(d, f)


def top_quarter(path):
    """p1's largest odd harmonic from 3M/4 up, over its first"""
    z, m = load_o(path)
    M = int(m["M"])
    p = sum(np.asarray(q)[:M] for q in z[::-1])
    th = np.pi * np.arange(M) / M
    size = {n: abs(complex(p @ np.cos(n * th), p @ np.sin(n * th))) for n in range(1, M, 2)}
    return max(v for n, v in size.items() if n >= 3 * M / 4) / size[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--states", required=True)
    ap.add_argument("--to", type=float, required=True)
    for name, value in (("h", 1.0), ("hmax", 1.0), ("hmin", 0.0625), ("up", 3e-10), ("down", 1.5e-9), ("floor", 3e-9),
                        ("scatter", 3e-11), ("cap", 3600.0), ("tailmax", 0.0)):
        ap.add_argument(f"--{name}", type=float, default=value)
    for name, value in (("M", 32), ("tail", 5), ("ks", 500), ("kc", 330), ("threads", 4), ("deg", 4), ("top", 0)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--kf", default="9,13")
    ap.add_argument("--mutate", default="none", choices=["none", "miss", "tail", "ks"])
    ap.add_argument("--kscheck", action="store_true")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    walk = os.path.join(a.outdir, "walk.jsonl")
    require_raw(walk, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    paths = [os.path.abspath(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))
             if "_" not in os.path.basename(p) and ".failed" not in os.path.basename(p)]  # stage, first-pass, failed
    states = {p["D"]: p for p in map(sf.read, paths)}
    mutate, h = a.mutate, a.h
    while float(min(states)) > a.to + 1e-9:
        D = max(a.to, float(min(states)) - h)
        Ds = f"{D:.8f}".rstrip("0").rstrip(".")
        near = sorted(states.values(), key=lambda p: abs(1 / (p["D"] - 2) - 1 / (mp.mpf(Ds) - 2)))[:a.deg + 1]
        guess = sf.lagrange(near, mp.mpf(Ds))
        t = [1 / (p["D"] - 2) for p in near]
        weights = [float(mp.fprod((1 / (mp.mpf(Ds) - 2) - t[j]) / (t[i] - t[j]) for j in range(len(t)) if j != i))
                   for i in range(len(t))]
        spread = a.scatter * sum(map(abs, weights))
        out, log = os.path.join(a.outdir, f"D{Ds}.npz"), os.path.join(a.outdir, f"D{Ds}.log")
        quot = os.path.join(a.outdir, f"D{Ds}.quot.json")
        step = float(min(states) - mp.mpf(Ds))
        solver = [f"--D={Ds}", f"--M={a.M}", f"--tail={a.tail}", f"--ks={a.ks}", f"--kc={a.kc}", "--approach=held",
                  f"--threads={a.threads}", "--show=1"]

        if a.kscheck:
            moved_node = ["--node=0.7"] if a.mutate == "ks" else []
            rc = run("horizon_ks_check.py", [near[0]["path"], f"--D={Ds}", f"--ks={a.ks},{a.ks * 13 // 10}", f"--kc={a.kc}",
                                             f"--points={a.M}", f"--threads={a.threads}", *moved_node], log, a.cap)
            if rc != 0:
                print(f"STOP at D {Ds}: the horizon series' check gives exit {rc}; see {log}", flush=True)
                return 4

        t0 = time.time()
        rc = run("ladder_start.py", ["index", os.path.join(a.outdir, "index_guess.npz"), quot, f"--states=4:{near[0]['path']}",
                                     "--n=4"], log, a.cap)
        if rc == 0 and a.top:
            extend(quot, a.top)
        if rc == 0:
            rc = run("ladder_reduce.py", ["walk", a.outdir, "--states=" + ",".join(p["path"] for p in near),
                                          f"--kf={a.kf}", f"--top={a.top}", f"--quot={quot}", f"--deg={len(near) - 1}", *solver], log, a.cap)
        row = dict(D=Ds, M=a.M, kf=a.kf, tail=a.tail, kc=a.kc, ks=a.ks, node=near[0]["meta"]["nodes"][0], step=step,
                   exit=rc, states=[mp.nstr(p["D"], 8) for p in near], quot_from=mp.nstr(near[0]["D"], 8),
                   guess=mp.nstr(guess, 20), weights=[round(w, 3) for w in weights], scatter_in_miss=spread,
                   seconds=round(time.time() - t0))
        solved = rc == 0 and os.path.exists(out)
        if solved:
            p = sf.read(out)
            row.update(Delta=mp.nstr(p["Delta"], 36), miss=float(p["Delta"] - guess), A=p["A"], F=p["meta"].get("F"),
                       miss_lower=float(p["Delta"] - sf.lagrange(near[:-1], mp.mpf(Ds))) if len(near) > 1 else None,
                       top_quarter=top_quarter(out))
        miss = abs(row.get("miss", float("nan"))) * (1e6 if mutate == "miss" else 1)
        jumped = solved and miss > a.floor
        tail = row.get("top_quarter", 0.0) * (1e12 if mutate == "tail" else 1)
        coarse = solved and a.tailmax > 0 and tail > a.tailmax
        row.update(passed=solved, jumped=jumped, coarse=coarse)
        with open(walk, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds} step {step:g}: {'PASS' if solved else 'FAIL exit ' + str(rc)} Delta {row.get('Delta')} "
              f"miss {row.get('miss')} (one degree less {row.get('miss_lower')}), weights {row['weights']}, "
              f"top quarter {row.get('top_quarter')}, {row['seconds']} s", flush=True)
        if jumped:
            print(f"STOP at D {Ds}: miss {miss:.2e} is over {a.floor:g}; the states' scatter gives {spread:.1e} of it", flush=True)
            return 2
        if coarse:
            print(f"STOP at D {Ds}: the top quarter of p1's harmonics, {tail:.1e}, is over {a.tailmax:g}: {a.M} points are too few",
                  flush=True)
            return 3
        if solved:
            states[p["D"]] = p
            mutate = "none"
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
