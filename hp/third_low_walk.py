#!/usr/bin/env python3
"""The third echoing solution (#1326, #1328) walked down in D by full solves in form S, with the step set by how far the
fitted guess misses.

    python3 third_low_walk.py OUTDIR --states 'GLOB[,GLOB]' --to 30 [--h 0.25 --hmax 1 --hmin 0.0625 --kfreeze 13 --kc 330
        --ks 504 --mob 8 --threads 5] [--allow_unraw]

Each point is second_full.step (the nearest states fitted in 1/n, jump with --own 1, the same pass rules). The next D is the
lowest D so far minus h, a multiple of hmin so its decimal is exact. A point whose guess missed by less than --up (2e-11 in
max |F|) takes a step 1.5 times longer, one that missed by more than --down (2e-9) or failed takes half. A failed point's
folder is renamed D<D>_failed<n> and the step halved, down to hmin; below it the walk stops, exit 1. Rows go to
OUTDIR/walk.jsonl as second_full's, with h and the guess's start |F|.
"""
import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402

import second_full as sf  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402


def start_F(folder):
    m = re.search(r"start: max \|F\| ([0-9.e+-]+)", open(os.path.join(folder, "jump.log")).read())
    return float(m.group(1)) if m else float("inf")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--states", required=True)
    ap.add_argument("--to", type=float, required=True)
    ap.add_argument("--h", type=float, default=0.25)
    ap.add_argument("--hmax", type=float, default=1.0)
    ap.add_argument("--hmin", type=float, default=0.0625)
    ap.add_argument("--up", type=float, default=2e-11)
    ap.add_argument("--down", type=float, default=2e-9)
    ap.add_argument("--near", type=int, default=9)
    ap.add_argument("--deg", type=int, default=8)
    ap.add_argument("--kfreeze", default="13")
    ap.add_argument("--ks", type=int, default=504)
    ap.add_argument("--kc", type=int, default=330)
    ap.add_argument("--mob", default="8")
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--it_max", type=int, default=14)
    ap.add_argument("--jac", default="qq")
    ap.add_argument("--res", default="od")
    ap.add_argument("--tol", default="1e-44")
    ap.add_argument("--bar", type=float, default=1e-12)
    ap.add_argument("--spread", type=float, default=30)
    ap.add_argument("--mutate", default="none", choices=["none", "ks160"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    log = os.path.join(a.outdir, "walk.jsonl")
    require_raw(log, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    states = [sf.read(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))]
    h = a.h
    while True:
        D = min(float(p["D"]) for p in states) - h
        if D < a.to - 1e-9:
            return 0
        Ds = f"{D:.8f}".rstrip("0").rstrip(".")
        row, p = sf.step(Ds, states, a)
        f0 = start_F(os.path.join(a.outdir, f"D{Ds}"))
        row.update(h=h, start_F=f0)
        with open(log, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds} h {h:g}: {'PASS' if row['passed'] else 'FAIL (' + ', '.join(row['why']) + ')'} start |F| {f0:.2e} Delta "
              f"{row.get('Delta')} miss {row.get('miss')} |F| {row.get('F')} gain {row.get('gain')} {row['seconds']} s", flush=True)
        if row["passed"]:
            states.append(p)
            h = min(a.hmax, round(h * 1.5 / a.hmin) * a.hmin) if f0 < a.up else h / 2 if f0 > a.down else h
            h = max(h, a.hmin)
        else:
            n = len(glob.glob(os.path.join(a.outdir, f"D{Ds}_failed*")))
            os.rename(os.path.join(a.outdir, f"D{Ds}"), os.path.join(a.outdir, f"D{Ds}_failed{n}"))
            if h <= a.hmin:
                return 1
            h = max(a.hmin, h / 2)


if __name__ == "__main__":
    sys.exit(main())
