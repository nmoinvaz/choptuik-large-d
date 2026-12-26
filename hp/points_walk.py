#!/usr/bin/env python3
"""One echoing solution solved at a list of D with ladder_reduce.py, one D at a time, unattended (#1326).

    python3 points_walk.py OUTDIR --sol 5 --D 47,50,54 --states 'GLOB[,GLOB]' [--M 48 --kf 5,9,13 --tail 5 --deg 2 --kc 330
        --ks 500 --hmob 0 --cap 14400 --threads 1] [--allow_unraw]

Each D is solved from the polynomial in 1/(D - 2) through the --deg + 1 nearest states of the solution, those of the
grid --M counting three times nearer than the others, one state per D (the first of --states, but a state of --M first), with the tail held by that nearest state's own quotients
(ladder_start.py index). A state of another grid is resampled by ladder_reduce.py's walk; its horizon variable hmob is set
to --hmob in a copy first (the Mobius variable of 8 blows up at M 48). A solved D joins the states. A D that does not solve
gets its files renamed D<D>.failed<n>* and the walk goes on to the next.

One row per D in OUTDIR/walk.jsonl: the grid, the stage values of Delta (the changes between them are the row's error), the
miss of the guess, the seconds. The rows' table is fourth_solution_low.py's.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import second_full as sf  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")


def run(script, argv, log, cap):
    try:
        with open(log, "a") as f:
            return subprocess.run([sys.executable, "-u", os.path.join(HERE, script), *argv], stdout=f, stderr=subprocess.STDOUT,
                                  env=dict(os.environ, **ENV), timeout=cap).returncode
    except subprocess.TimeoutExpired:
        return "cap"


def with_hmob(p, folder, hmob):
    """a copy of the state p with its horizon variable set to hmob, unless it has it"""
    if float(p["meta"].get("hmob", 0.0) or 0.0) == hmob:
        return p["path"]
    z = np.load(p["path"], allow_pickle=True)
    d = {k: z[k] for k in z.files}
    d["meta"] = np.array(json.dumps(dict(json.loads(d["meta"].item()), hmob=hmob)))
    out = os.path.join(folder, f"conv_{zlib.crc32(p["path"].encode())}_{os.path.basename(p['path'])}")
    np.savez(out, **d)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--sol", type=int, required=True)
    ap.add_argument("--D", required=True)
    ap.add_argument("--states", required=True)
    for name, value in (("M", 48), ("tail", 5), ("ks", 500), ("kc", 330), ("threads", 1), ("deg", 2)):
        ap.add_argument(f"--{name}", type=int, default=value)
    ap.add_argument("--hmob", type=float, default=0.0)
    ap.add_argument("--cap", type=float, default=14400.0)
    ap.add_argument("--kf", default="5,9,13")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    walk = os.path.join(a.outdir, "walk.jsonl")
    require_raw(walk, allow=a.allow_unraw)
    os.makedirs(os.path.join(a.outdir, "conv"), exist_ok=True)
    paths = [os.path.abspath(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))
             if ".failed" not in os.path.basename(p) and p.endswith(".npz")]
    states = {}
    for p in map(sf.read, paths):
        prior = states.get(p["D"])
        if prior is None or (int(p["meta"]["M"]) == a.M and int(prior["meta"]["M"]) != a.M):
            states[p["D"]] = p
    for Ds in a.D.split(","):
        D = mp.mpf(Ds)
        x = 1 / (D - 2)
        near = sorted(states.values(), key=lambda p: abs(1 / (p["D"] - 2) - x) * (1 if int(p["meta"]["M"]) == a.M else 3))
        near = near[:a.deg + 1]
        guess = sf.lagrange(near, D)
        out, log = os.path.join(a.outdir, f"D{Ds}.npz"), os.path.join(a.outdir, f"D{Ds}.log")
        quot = os.path.join(a.outdir, f"D{Ds}.quot.json")
        use = [with_hmob(p, os.path.join(a.outdir, "conv"), a.hmob) for p in near]
        t0 = time.time()
        rc = run("ladder_start.py", ["index", os.path.join(a.outdir, "index_guess.npz"), quot, f"--states={a.sol}:{near[0]['path']}",
                                     f"--n={a.sol}"], log, 600)
        if rc == 0:
            rc = run("ladder_reduce.py", ["walk", a.outdir, "--states=" + ",".join(use), f"--D={Ds}", f"--M={a.M}",
                                          f"--kf={a.kf}", f"--quot={quot}", f"--deg={len(use) - 1}", f"--tail={a.tail}",
                                          f"--ks={a.ks}", f"--kc={a.kc}", "--near=1e-10", "--approach=held", "--dt=0.05",
                                          "--dt_max=0.2", "--steps=200", f"--threads={a.threads}", "--show=1"], log, a.cap)
        row = dict(solution=a.sol, D=Ds, M=a.M, kf=a.kf, tail=a.tail, kc=a.kc, ks=a.ks, exit=rc,
                   states=[f"{mp.nstr(p['D'], 8)}@{p['meta']['M']}" for p in near], guess=mp.nstr(guess, 20),
                   seconds=round(time.time() - t0), hmob=a.hmob)
        solved = rc == 0 and os.path.exists(out)
        if solved:
            p = sf.read(out)
            stages = {os.path.basename(f)[len(f"D{Ds}_h"):-4]: sf.read(f) for f in sorted(glob.glob(os.path.join(a.outdir, f"D{Ds}_h*.npz")))}
            row.update(Delta=mp.nstr(p["Delta"], 36), miss=float(p["Delta"] - guess), A=p["A"], F=p["meta"].get("F"),
                       node=p["meta"]["nodes"][0], stage_Delta={k: mp.nstr(v["Delta"], 24) for k, v in stages.items()})
            states[p["D"]] = p
        else:
            n = len(glob.glob(os.path.join(a.outdir, f"D{Ds}.failed*.log")))
            for name in (f"D{Ds}.log", f"D{Ds}.npz*", f"D{Ds}_*", f"D{Ds}.quot.json"):
                for f in glob.glob(os.path.join(a.outdir, name)):
                    os.rename(f, os.path.join(a.outdir, os.path.basename(f).replace(f"D{Ds}", f"D{Ds}.failed{n}", 1)))
        row["passed"] = solved
        with open(walk, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds}: {'PASS' if solved else 'FAIL exit ' + str(rc)} Delta {row.get('Delta')} miss {row.get('miss')} "
              f"{row['seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
