#!/usr/bin/env python3
"""The fourth echoing solution (#1326, #1328) walked down in D: third_low_walk.py's points and step rule, with a stop on
the miss and a last point exactly at --to.

    python3 fourth_low_walk.py OUTDIR --states 'GLOB[,GLOB]' --to 40 [--h 0.5 --hmax 1 --hmin 0.0625 --kc 330 --ks 500
        --threads 4 --ratio 10 --floor 1e-9 --miss0 2.8e-7 --mutate none|miss] [--allow_unraw]

Each point is second_full.step (the nearest states fitted in 1/n, a full Newton solve with p1's harmonics up to 13 free).
The next D is the lowest D so far minus h, never below --to. A guess with max |F| under --up takes a step 1.5 times
longer, one over --down or a failed point half. The walk stops, exit 2, after a point whose Delta misses its forecast
by more than --ratio times the last passed point's miss and by more than --floor; --miss0 is that miss before the first
point. --mutate=miss multiplies the first point's miss by 1e6 for this test, which must exit 2. A point that fails at
--hmin stops the walk, exit 1. One row per point in OUTDIR/walk.jsonl.
"""
import argparse
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import second_full as sf  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402
from third_low_walk import start_F  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--states", required=True)
    ap.add_argument("--to", type=float, required=True)
    for name, value in (("h", 0.5), ("hmax", 1.0), ("hmin", 0.0625), ("up", 2e-11), ("down", 2e-9), ("bar", 1e-12),
                        ("spread", 30.0), ("ratio", 10.0), ("floor", 1e-9), ("miss0", 2.8e-7)):
        ap.add_argument(f"--{name}", type=float, default=value)
    for name, value in (("near", 9), ("deg", 8), ("ks", 500), ("kc", 330), ("threads", 4), ("it_max", 14)):
        ap.add_argument(f"--{name}", type=int, default=value)
    for name, value in (("kfreeze", "13"), ("mob", "8"), ("jac", "qq"), ("res", "od"), ("tol", "1e-44")):
        ap.add_argument(f"--{name}", default=value)
    ap.add_argument("--mutate", default="none", choices=["none", "miss"])
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    log = os.path.join(a.outdir, "walk.jsonl")
    require_raw(log, allow=a.allow_unraw)
    os.makedirs(a.outdir, exist_ok=True)
    states = [sf.read(p) for g in a.states.split(",") for p in sorted(glob.glob(os.path.expanduser(g)))]
    last = a.miss0
    if os.path.exists(log):
        last = next((abs(float(r["miss"])) for r in map(json.loads, reversed(open(log).readlines())) if r["passed"]), last)
    mutate, a.mutate = a.mutate, "none"  # second_full has mutations of its own
    h = a.h
    while min(float(p["D"]) for p in states) > a.to + 1e-9:
        D = max(a.to, min(float(p["D"]) for p in states) - h)
        Ds = f"{D:.8f}".rstrip("0").rstrip(".")
        row, p = sf.step(Ds, states, a)
        f0 = start_F(os.path.join(a.outdir, f"D{Ds}"))
        miss = abs(float(row.get("miss") or "nan")) * (1e6 if mutate == "miss" else 1)
        jumped = row["passed"] and miss > max(a.ratio * last, a.floor)
        row.update(h=h, start_F=f0, last_miss=last, jumped=jumped, M=32, node=p["meta"]["nodes"][0] if p else None)
        with open(log, "a") as f:
            f.write(json.dumps(row) + "\n")
        print(f"D {Ds} h {h:g}: {'PASS' if row['passed'] else 'FAIL (' + ', '.join(row['why']) + ')'} start |F| {f0:.2e} "
              f"Delta {row.get('Delta')} miss {row.get('miss')} |F| {row.get('F')} {row['seconds']} s", flush=True)
        if jumped:
            print(f"STOP at D {Ds}: miss {miss:.2e} is over {a.ratio:g} times the last {last:.2e}", flush=True)
            return 2
        if row["passed"]:
            states.append(p)
            last = miss
            h = min(a.hmax, round(h * 1.5 / a.hmin) * a.hmin) if f0 < a.up else h / 2 if f0 > a.down else h
            h = max(h, a.hmin)
        else:
            n = len(glob.glob(os.path.join(a.outdir, f"D{Ds}_failed*")))
            os.rename(os.path.join(a.outdir, f"D{Ds}"), os.path.join(a.outdir, f"D{Ds}_failed{n}"))
            if h <= a.hmin:
                return 1
            h = max(a.hmin, h / 2)
    return 0


if __name__ == "__main__":
    sys.exit(main())
