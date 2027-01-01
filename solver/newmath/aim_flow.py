#!/usr/bin/env python3
"""aim_flow.py: the aim tuning in the flow program (notes/AIM_FLOW.md), built on cascade_dd.py and flow_cascade.

  aim_flow.py stage1 STATE OUT [--plant=1e-4,3e-4] [--procs=3] [--mutate=drift|gain|yext]
  aim_flow.py stage2 STATE MODES OUT --idx=2 --eps=1e-4 [--tag=T] [--lo=-1e-2 --hi=1e-2 --rounds=45] [--mutate=yext]

Every run is made with `qmax=1e9 bigmax=1e30`: no end of a run is decided by a quiet clock or by the size of a series entry.
A run ends at a horizon, which is a fact of the flow, and the readouts are taken from the field at the center.

Stage 1, solution 1 at D = 12 with the end point of the cone frame moved by the drift e for s < 0.6 (`plant`), with the
refit (`ygain`, at each reversal of the field at the center) and without it. The solution is the same in every frame, so the
extrema of H(0) against the central proper time must not move:
  1. with the refit, max|dtau| of extrema 2..8 against the unplanted run is below 1e-6;
  2. without the refit it is 10 times larger;
  3. with the refit's sign turned (mutate=gain) it is 10 times larger than with the refit;
  4. with the drift left out of the series (mutate=drift) it is above 1e-3;
  5. the frame is kept: y, the log of the end point over the central gap, stays within 1e-4 of the unplanted run's at
     reversals 3..6 with the refit, and is off by more than 1e-3 by reversal 6 without it;
  6. the detector of a visit (`visit`, extrema of alternating sign within 2 % of the orbit's) finds at least 20 on the
     unplanted run. `--mutate=yext` looks for 0.30 instead and must fail here.
The dwell (end clock) of each run is written to the CSV and not checked: it is set by how much the run's start is off along
the fast mode, which the plant changes by about 1e-12 of e (the operators of the frame with a drift are not the ones the orbit
was solved with), not by the frame.

Stage 2, solution 2 plus EPS times its mode IDX, times 1 + x. x is bisected on the class of the end (`qmax=2`, a horizon
against a dispersal) with the refit of both orbits (`ygain`, `yext`, `yext2`). The visit is read from the field at the center
of the two ends of the last bracket, the longest run of extrema of alternating sign within 2 % of H1 = 0.36378 (solution 1).
Exit 0 when that run is at least 8, else 1.
"""
import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal, getcontext

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cascade_dd as cd  # noqa: E402

getcontext().prec = 40
H1, H2 = 0.36378, 0.5400
LNC1 = "-0.631444231"
LNC2 = "-0.82525364"
FLAT = ("qmax=1e9", "bigmax=1e30")
REFIT = ("ygain=1", f"yext={H1}", f"yext2={H2}", f"ylnc2={LNC2}")


def extrema(path):
    x = np.loadtxt(path)
    t, h = x[:, 1], x[:, 2]
    k = [i for i in range(1, len(t) - 1) if (h[i] - h[i - 1]) * (h[i + 1] - h[i]) < 0]
    return np.array([(t[i], h[i]) for i in k])


def visit(ext, target, tol=0.02):
    """the longest run of extrema of alternating sign whose size is within tol of target"""
    best = cur = 0
    prev = 0.0
    for _, h in ext:
        if abs(abs(h) - target) <= tol * target and (cur == 0 or h * prev < 0):
            cur += 1
        else:
            cur = 1 if abs(abs(h) - target) <= tol * target else 0
        prev = h
        best = max(best, cur)
    return best


def compare(ref, run, first=2, upto=8):
    m = min(len(ref), len(run), upto)
    if m <= first:
        return float("inf"), float("inf")
    return float(np.abs(run[first:m, 1] - ref[first:m, 1]).max()), float(np.abs(run[first:m, 0] - ref[first:m, 0]).max())


def rev_y(path):
    r = np.loadtxt(path, ndmin=2)
    return r[:, 4] if len(r) else np.zeros(0)


def ydev(ref, run, first=2, last=6):
    a, b = ref[first - 1 : last], run[first - 1 : last]
    m = min(len(a), len(b))
    return float(np.abs(a[:m] - b[:m]).max()) if m else float("inf")


def plain_run(state, vec, coef, smax, tag, extra):
    r = cd.run_once(state, vec, None, coef, 0, smax, tag, extra)
    return r


def cmd_stage1(args):
    state, out = args[0], args[1]
    plants = [s for s in cd.opt(args, "plant", "1e-4,3e-4").split(",")]
    procs = int(cd.opt(args, "procs", "3"))
    mutate = cd.opt(args, "mutate")
    os.makedirs(out, exist_ok=True)
    cd.OUT = out
    n = int(open(state).read().split("\n")[4].split()[1])
    np.zeros((1, n)).tofile(f"{out}/none.vec")
    vec = f"{out}/none.vec"
    mut = (f"mutate={mutate}",) if mutate in ("drift", "gain") else ()
    look = 0.30 if mutate == "yext" else H1
    e_inv = plants[-1]
    jobs = {"unplanted": ()}
    for e in plants:
        jobs[f"refit_{e}"] = (f"plant={e}:0.6",) + REFIT + (mut if e == e_inv else ())
        jobs[f"norefit_{e}"] = (f"plant={e}:0.6",)
    jobs[f"sign_turned_{e_inv}"] = (f"plant={e_inv}:0.6",) + REFIT + ("mutate=gain",)
    jobs[f"drift_left_out_{e_inv}"] = (f"plant={e_inv}:0.6",) + REFIT + ("mutate=drift",)

    def one(item):
        name, extra = item
        r = plain_run(state, vec, [0], 45, f"s1_{name}", FLAT + (f"lnc={LNC1}",) + extra)
        return name, r

    with ThreadPoolExecutor(procs) as pool:
        res = dict(pool.map(one, jobs.items()))
    ref = extrema(f"{out}/s1_unplanted.tau")
    yref = rev_y(f"{out}/s1_unplanted.rev")
    rows, m = [], {}
    for name, r in res.items():
        ex = extrema(f"{out}/s1_{name}.tau")
        dh, dt = compare(ref, ex)
        yd = ydev(yref, rev_y(f"{out}/s1_{name}.rev"), first=3)
        m[name] = (dh, dt, yd)
        rows.append((name, r.get("outcome", "?"), r.get("s", 0.0), len(ex), dh, dt, yd, visit(ex, look)))
        print(f"{name:28s} end {r.get('outcome', '?')} {r.get('s', 0.0):7.3f}  extrema {len(ex):3d}  dH {dh:.2e}  dtau {dt:.2e}"
              f"  dy(3..6) {yd:.2e}  visit {visit(ex, look)}", flush=True)
    with open(f"{out}/stage1.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["run", "outcome", "end_clock", "extrema", "max_dH", "max_dtau", "max_dy_rev3_6", "visit_run"])
        w.writerows(rows)
    rf, nr = m[f"refit_{e_inv}"], m[f"norefit_{e_inv}"]
    checks = {
        "refit matches the unplanted run (max|dtau| < 1e-6)": rf[1] < 1e-6,
        "no refit is 10 times further": nr[1] > 10 * rf[1],
        "refit sign turned is 10 times further": m[f"sign_turned_{e_inv}"][1] > 10 * rf[1],
        "drift left out fails (max|dtau| > 1e-3)": m[f"drift_left_out_{e_inv}"][1] > 1e-3,
        "frame kept with the refit (dy < 1e-4)": rf[2] < 1e-4,
        "frame lost without it (dy > 1e-3)": nr[2] > 1e-3,
        "detector finds 20 extrema on the unplanted run": visit(ref, look) >= 20,
    }
    bad = 0
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
        bad += not v
    return 1 if bad else 0


def cmd_stage2(args):
    state, mz, out = args[0], args[1], args[2]
    idx, eps = int(cd.opt(args, "idx", "2")), cd.opt(args, "eps", "1e-4")
    tag = cd.opt(args, "tag", "s2")
    lo, hi = Decimal(cd.opt(args, "lo", "-1e-2")), Decimal(cd.opt(args, "hi", "1e-2"))
    rounds = int(cd.opt(args, "rounds", "45"))
    smax = float(cd.opt(args, "smax", "30"))
    look = 0.30 if cd.opt(args, "mutate") == "yext" else H1
    os.makedirs(out, exist_ok=True)
    cd.OUT = out
    z = np.load(mz)
    lines = open(state).read().split("\n")
    n = int(lines[4].split()[1])
    r = np.array([float(lines[5 + i].split()[0]) for i in range(n)])
    assert n == z["v"].shape[1]
    np.ascontiguousarray(np.vstack([r, z["v"][idx]])).tofile(f"{out}/{tag}.vec")
    extra = ("bigmax=1e30", "qmax=2", f"lnc={LNC1}") + REFIT
    eps_d = Decimal(eps)

    def run(x, k):
        res = cd.run_once(state, f"{out}/{tag}.vec", None, [x, eps_d * (1 + x)], 0, smax, f"{tag}_{k}", extra)
        return ("H" if cd.collapse_class(res) == "H" else "D"), res

    cl, _ = run(lo, "lo")
    ch, _ = run(hi, "hi")
    if cl == ch:
        print(f"no bracket: both ends {cl}")
        return 2
    for k in range(rounds):
        mid = (lo + hi) / 2
        cm, _ = run(mid, f"m{k % 2}")
        if cm == cl:
            lo = mid
        else:
            hi = mid
    cl, rl = run(lo, "end_lo")
    ch, rh = run(hi, "end_hi")
    best = 0
    rows = []
    for side, res in (("lo", rl), ("hi", rh)):
        ex = extrema(f"{out}/{tag}_end_{side}.tau")
        v1, v2 = visit(ex, look), visit(ex, H2)
        best = max(best, v1)
        rows.append((side, res["end"].split()[1], res["s"], len(ex), v2, v1, f"{lo:.18e}", f"{hi:.18e}"))
        print(f"{tag} end {side}: {res['end'][:60]}  extrema {len(ex)}  solution 2 run {v2}  solution 1 run {v1}", flush=True)
    with open(f"{out}/{tag}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["side", "outcome", "end_clock", "extrema", "run_sol2", "run_sol1", "x_lo", "x_hi"])
        w.writerows(rows)
    return 0 if best >= 8 else 1


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "stage1":
        return cmd_stage1(sys.argv[2:])
    if cmd == "stage2":
        return cmd_stage2(sys.argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
