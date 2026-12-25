#!/usr/bin/env python3
"""The fourth echoing solution (#1326, #1328) walked down in D on --M points with sixth_grid.py.

    python3 fourth_low_grid.py OUTDIR --states 'GLOB[,GLOB]' --D 26,24,22 [--M 48 --kf 13 --top 47 --deg 3 --threads 5
        --ks 500 --kc 330 --floor 3e-4 --tailmax 1e-5 --cap 7200 --mutate none|miss|tail|ties] [--allow_unraw]

Each D of --D starts from the polynomial in 1/(D - 2) through the --deg + 1 nearest states, each first resampled to --M
points here, so that the Moebius horizon map stays (sixth_grid.py's own resampling drops it). horizon_ks_check.py runs on
that guess, then sixth_grid.py with the ties going up to --top in place of its 23: p1's harmonics above --kf keep the
guess's ratios. One row per D in OUTDIR/walk.jsonl. miss is the solved Delta less the guess's. The walk stops at a D
that does not solve (exit 1), misses by over --floor (exit 2), has a tail (fourth_solution_low.py) over --tailmax
(exit 3) or whose series check fails (exit 4). --mutate=miss multiplies the first miss by 1e6, which must exit 2;
--mutate=tail the first tail by 1e12, which must exit 3; --mutate=ties is sixth_grid.py's, and writes D<D>_ties.npz,
which the walk and the table leave out.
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
import numpy as np  # noqa: E402

import second_full as sf  # noqa: E402
from form_s import resample_s  # noqa: E402
from fourth_solution_low import tail as grid_tail  # noqa: E402
from octo_corrector import load_o, save_o  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

ENV = dict(HP_EXACT_RECIP="1", HP_EXACT_DMAT="1", HP_HORIZON_RELAXED="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
SOLVE = "import sys; sys.path.insert(0, {!r}); import sixth_grid; sixth_grid.TOP = {}; sys.exit(sixth_grid.main())"


def on_points(path, M, cache):
    """the state's eight parts and meta on M points, resampled once and kept in cache"""
    z8, meta = load_o(path)
    if int(meta["M"]) == M:
        return z8, meta
    kept = os.path.join(cache, f"D{meta['D_str'].removesuffix('.0')}_M{M}_from{meta['M']}.npz")
    if not os.path.exists(kept):
        save_o(kept, resample_s(z8, int(meta["M"]), M, len(meta["nodes"])), dict(meta, M=M))
    return load_o(kept)


def guess_at(Ds, near, M, cache, out):
    """the polynomial in 1/(D - 2) through the states near, element by element, saved as a state at D"""
    with mp.workdps(80):
        t = [1 / (p["D"] - 2) for p in near]
        x = 1 / (mp.mpf(Ds) - 2)
        w = [mp.fprod((x - t[j]) / (t[i] - t[j]) for j in range(len(t)) if j != i) for i in range(len(t))]
        got = [on_points(p["path"], M, cache) for p in near]
        parts = [[] for _ in range(8)]
        for k in range(len(got[0][0][0])):
            v = mp.fsum(wi * mp.fsum(mp.mpf(float(q[k])) for q in z8) for wi, (z8, _) in zip(w, got))
            for q in range(8):
                parts[q].append(float(v))
                v -= mp.mpf(parts[q][-1])
        meta = dict(got[0][1], M=M, D=float(Ds), D_str=Ds, solved=False, source="fourth_low_grid.py")
        save_o(out, [np.array(v) for v in parts], meta)
        return mp.fsum(mp.mpf(v[-1]) for v in parts), [float(v) for v in w]


def run(argv, log, cap, env):
    try:
        with open(log, "a") as f:
            return subprocess.run([sys.executable, "-u", *argv], stdout=f, stderr=subprocess.STDOUT, env=env, timeout=cap).returncode
    except subprocess.TimeoutExpired:
        return "cap"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--states", required=True)
    ap.add_argument("--D", required=True)
    for name, value in (("M", 48), ("kf", 13), ("top", 47), ("deg", 3), ("threads", 5), ("ks", 500), ("kc", 330)):
        ap.add_argument(f"--{name}", type=int, default=value)
    for name, value in (("floor", 3e-4), ("tailmax", 1e-5), ("cap", 7200.0)):
        ap.add_argument(f"--{name}", type=float, default=value)
    ap.add_argument("--mutate", default="none", choices=["none", "miss", "tail", "ties"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    cache = os.path.join(a.outdir, "cache")
    walk = os.path.join(a.outdir, "walk.jsonl")
    require_raw(walk, allow=a.allow_unraw)
    os.makedirs(cache, exist_ok=True)
    env = dict(os.environ, RAYON_NUM_THREADS=str(a.threads), PYTHONPATH=os.pathsep.join([HERE, os.environ.get("PYTHONPATH", "")]), **ENV)
    paths = [os.path.abspath(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))]
    paths += sorted(glob.glob(os.path.join(a.outdir, "D*.npz")))
    states = {}
    for p in paths:
        name = os.path.basename(p)
        if "_" not in name and not name.endswith(".J.npz"):     # guesses, controls and sixth_grid.py's Jacobians
            s = sf.read(p)
            if s["meta"].get("solved"):
                states[s["D"]] = s
    for Ds in a.D.split(","):
        x = 1 / (mp.mpf(Ds) - 2)
        near = sorted((s for D, s in states.items() if D != mp.mpf(Ds)), key=lambda p: abs(1 / (p["D"] - 2) - x))[:a.deg + 1]
        name = f"D{Ds}_ties" if a.mutate == "ties" else f"D{Ds}"
        out, log, start = (os.path.join(a.outdir, name + e) for e in (".npz", ".log", "_guess.npz"))
        t0 = time.time()
        guess, weights = guess_at(Ds, near, a.M, cache, start)
        rc = run([os.path.join(HERE, "horizon_ks_check.py"), start, f"--ks={a.ks},{a.ks * 13 // 10}", f"--kc={a.kc}",
                  f"--points={a.M}", f"--threads={a.threads}"], log, a.cap, env)
        if rc != 0:
            print(f"STOP at D {Ds}: the horizon series' check gives exit {rc}; see {log}", flush=True)
            return 4
        rc = run(["-c", SOLVE.format(HERE, a.top), start, out, f"--M={a.M}", f"--kf={a.kf}", f"--threads={a.threads}",
                  f"--ks={a.ks}", f"--mutate={'ties' if a.mutate == 'ties' else 'none'}", "--allow_unraw"], log, a.cap, env)
        row = dict(D=Ds, M=a.M, kf=a.kf, top=a.top, ks=a.ks, kc=a.kc, exit=rc, states=[mp.nstr(p["D"], 8) for p in near],
                   guess=mp.nstr(guess, 20), weights=[round(v, 3) for v in weights], seconds=round(time.time() - t0),
                   mutate=a.mutate, passed=rc == 0 and os.path.exists(out))
        if row["passed"]:
            with open(out + ".jsonl") as f:
                rec = json.loads(f.read().splitlines()[-1])
            s = sf.read(out)
            h = {int(k): v for k, v in rec["h"].items()}
            row.update(Delta=mp.nstr(s["Delta"], 36), miss=float(s["Delta"] - guess), A=rec["A"], F=rec["F"], tail=grid_tail(out),
                       last_free=h[a.kf] / h[1], fall=h[a.kf] / h[a.kf - 2])
        with open(walk, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds}: {'PASS' if row['passed'] else 'FAIL exit ' + str(rc)} Delta {row.get('Delta')} miss {row.get('miss')}, "
              f"tail {row.get('tail')}, h{a.kf}/h1 {row.get('last_free')}, h{a.kf}/h{a.kf - 2} {row.get('fall')}, "
              f"{row['seconds']} s", flush=True)
        if not row["passed"]:
            return 1
        if abs(row["miss"]) * (1e6 if a.mutate == "miss" else 1) > a.floor:
            print(f"STOP at D {Ds}: miss {row['miss']:.2e} is over {a.floor:g}", flush=True)
            return 2
        if row["tail"] * (1e12 if a.mutate == "tail" else 1) > a.tailmax:
            print(f"STOP at D {Ds}: the fields' last harmonics, {row['tail']:.1e}, are over {a.tailmax:g}", flush=True)
            return 3
        if a.mutate != "ties":
            states[s["D"]] = s
    return 0


if __name__ == "__main__":
    sys.exit(main())
