#!/usr/bin/env python3
"""aim_flow.py: the aim tuning in the flow program (notes/AIM_FLOW.md), built on cascade_dd.py and flow_cascade.

  aim_flow.py stage1 STATE MODES.npz OUT [--h=] [--plant=3e-4:0.6] [--sgain=0.00715] [--mutate=drift|gain] [--procs=2]

Stage 1, a planted wrong end point on solution 1. The frame's end point is moved by the drift e of the cone for s < 0.6
(`plant`), and the run refits it at each half period from the amplitude of the shift-like mode (`sgain`).
  1. Invariance: H at the center against the central proper time, after the plant, is the same as in the unplanted
     run. Compared as the extrema of H(0): their values and their proper times. The run without the refit, with the
     sign of the refit turned (mutate=gain), and with the drift left out of the series (mutate=drift) are the controls.
  2. Dwell: x1, the amplitude of the fast mode, is scanned on a fixed grid and the longest end clock is read, for the
     unplanted run, the planted run with the refit and the planted run without it.
The exit code is 0 when the planted run with the refit passes, 1 when a check fails. `--mutate=` builds the refit run with
that mutation and must exit 1.
"""
import csv
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cascade_dd as cd  # noqa: E402

HALF = None


def extrema_tau(path):
    x = np.loadtxt(path)
    t, h = x[:, 1], x[:, 2]
    k = [i for i in range(1, len(t) - 1) if (h[i] - h[i - 1]) * (h[i + 1] - h[i]) < 0]
    return np.array([(t[i], h[i]) for i in k])


def compare(ref, run, first=2, upto=8):
    m = min(len(ref), len(run), upto)
    if m <= first:
        return float("inf"), float("inf"), len(run)
    return (
        float(np.abs(run[first:m, 1] - ref[first:m, 1]).max()),
        float(np.abs(run[first:m, 0] - ref[first:m, 0]).max()),
        len(run),
    )


def cmd_stage1(args):
    state, mz, out = args[0], args[1], args[2]
    plant = cd.opt(args, "plant", "3e-4:0.6")
    sgain = cd.opt(args, "sgain", "0.00715")
    mutate = cd.opt(args, "mutate")
    procs = int(cd.opt(args, "procs", "2"))
    h = float(cd.opt(args, "h", "1.1945942768203081"))
    smax = cd.opt(args, "smax", "9")
    os.makedirs(out, exist_ok=True)
    cd.OUT = out
    z = np.load(mz)
    vec, _ = cd.start_files(z, [0], "v0")
    _, lvec = cd.start_files(z, [0, 1], "v01")
    vec01, _ = cd.start_files(z, [0, 1], "v01")
    base = (f"lvec={lvec}", "theta=1e9", "thetad=1e9")

    def inv(tag, extra, coef="0,0"):
        cmd = [cd.BIN, "run", state, f"vec={vec01}", f"coef={coef}", f"smax={smax}", f"out={out}/{tag}", *base, *extra]
        import subprocess

        env = dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        p = subprocess.run(["nice", "-n", "10"] + cmd, capture_output=True, text=True, env=env)
        return extrema_tau(f"{out}/{tag}.tau"), p.stdout.strip().splitlines()[-1][:60]

    pl = (f"plant={plant}",)
    refit = (f"sgain={sgain}", "sfrom=1")
    mut = (f"mutate={mutate}",) if mutate else ()
    runs = {
        "unplanted": (),
        "refit": pl + refit + mut,
        "no_refit": pl,
        "refit_sign_turned": pl + refit + ("mutate=gain",),
        "drift_left_out": pl + refit + ("mutate=drift",),
    }
    ref, _ = inv("inv_unplanted", runs["unplanted"])
    rows, res = [], {}
    for name, extra in runs.items():
        if name == "unplanted":
            continue
        ex, end = inv("inv_" + name, extra)
        dh, dt, n = compare(ref, ex)
        res[name] = (dh, dt)
        rows.append((name, n, dh, dt, end))
        print(f"invariance {name}: extrema {n} max|dH| {dh:.3e} max|dtau| {dt:.3e}   {end}", flush=True)
    with open(f"{out}/stage1_invariance.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "extrema", "max_dH", "max_dtau", "end"])
        w.writerows(rows)

    grid = [k * 5e-11 for k in range(-10, 7)]

    def dwell(name, extra):
        def one(x):
            r = cd.run_once(state, vec, None, [x], 0, 40, f"dw_{name}_{x:+.0e}", extra + base)
            return x, r.get("outcome", "?"), r.get("s", 0.0)

        with ThreadPoolExecutor(procs) as ex:
            return list(ex.map(one, grid))

    table = []
    best = {}
    for name in ("unplanted", "refit", "no_refit"):
        extra = runs[name] if not (name == "refit" and mutate) else runs[name]
        rr = dwell(name, extra)
        ok = [(s, x, o) for x, o, s in rr if o in ("horizon", "blowup") and s > 0]
        s, x, o = max(ok) if ok else (0.0, 0.0, "none")
        best[name] = s
        table += [(name, x_, o_, s_) for x_, o_, s_ in rr]
        print(f"dwell {name}: longest end clock {s:.3f} at x1 {x:+.2e} ({o}), {s / h:.2f} half periods", flush=True)
    with open(f"{out}/stage1_dwell.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "x1", "outcome", "end_clock"])
        w.writerows(table)

    dh, dt = res["refit"]
    checks = {
        "refit matches unplanted (max|dtau| < 1e-5)": dt < 1e-5,
        "no refit is further by 10 or more": res["no_refit"][1] > 10 * dt,
        "sign turned is further by 10 or more": res["refit_sign_turned"][1] > 10 * dt,
        "drift left out fails (max|dtau| > 1e-3)": res["drift_left_out"][1] > 1e-3,
        "refit keeps 8 half periods": best["refit"] >= 8 * h,
        "refit beats no refit": best["refit"] > best["no_refit"],
    }
    bad = 0
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
        bad += not v
    return 1 if bad else 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "stage1":
        return cmd_stage1(sys.argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
