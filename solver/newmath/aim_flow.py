#!/usr/bin/env python3
"""aim_flow.py: the aim tuning in the flow program (notes/AIM_FLOW.md), built on cascade_dd.py and flow_cascade.

  aim_flow.py calibrate STATE OUT [--kick=1e-5] [--smax=20]
  aim_flow.py stage1 STATE OUT [--plant=1e-4,3e-4] [--procs=3] [--minvisit=20] [--const=FILE] [--mutate=drift|gain|yext]
  aim_flow.py reversals TAU [TAU ...] --csv=OUT [--h1=0.36378 --h2=0.5400]
  aim_flow.py stage2 STATE MODES OUT --idx=2 --eps=1e-4 [--tag=T] [--lo=-1e-2 --hi=1e-2 --rounds=100] [--qmax=2] [--const=FILE] [--norefit] [--family=scale|mode] [--refine=K] [--mutate=yext|gain]

Every run is made with `qmax=1e9 bigmax=1e30`: no end of a run is decided by a quiet clock or by the size of a series entry.
A run ends at a horizon, which is a fact of the flow, and the readouts are taken from the field at the center.

Stage 1, solution 1 at D = 12 with the end point of the cone frame moved by the drift e for s < 0.6 (`plant`), with the
refit (`ygain`, at each reversal of the field at the center) and without it. The solution is the same in every frame, so the
extrema of H(0) against the central proper time must not move:
  1. with the refit, max|dtau| of extrema 2..8 against the unplanted run is below 1e-6;
  2. without the refit it is 10 times larger;
  3. with the refit's sign turned (mutate=gain) it is 10 times larger than with the refit;
  4. with the drift left out of the series (mutate=drift) it is 100 times further than with the refit;
  5. the frame is kept: y, the log of the end point over the central gap, stays within 1e-4 of the unplanted run's at
     reversals 3..6 with the refit, and is off by more than 1e-3 by reversal 6 without it;
  6. the detector of a visit (`visit`, extrema of alternating sign within 2 % of the orbit's) finds at least 20 on the
     unplanted run. `--mutate=yext` looks for 0.30 instead and must fail here.
The dwell (end clock) of each run is written to the CSV and not checked: it is set by how much the run's start is off along
the fast mode, which the plant changes by about 1e-12 of e (the operators of the frame with a drift are not the ones the orbit
was solved with), not by the frame.

Stage 2, solution 2 plus EPS times its mode IDX, times 1 + x (`--family=scale`, the default; with `--family=mode` only the
mode's strength is scaled, solution 2 + EPS (1 + x) mode). x is bisected on the class of the end (`qmax=2`, a horizon
against a dispersal) with the refit of both orbits (`ygain`, `yext`, `yext2`). The visit is read from the field at the center
of the two ends of the last bracket, the longest run of extrema of alternating sign within 2 % of H1 = 0.36378 (solution 1).
Exit 0 when that run is at least 8, else 1. `--norefit` holds the end point (the control), `--mutate=gain` turns the refit's
sign, `--mutate=yext` looks for the wrong height.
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


def preset(args):
    """the constants of the refit of the two orbits, from `calibrate` (D 12) or from a file of key=value lines (--const=FILE)"""
    global H1, H2, LNC1, LNC2, REFIT
    f = cd.opt(args, "const")
    if not f:
        return
    kv = dict(l.split("=", 1) for l in open(f).read().split() if "=" in l)
    H1, H2, LNC1, LNC2 = float(kv["yext"]), float(kv["yext2"]), kv["lnc"], kv["ylnc2"]
    REFIT = ("ygain=1", f"yext={H1}", f"yext2={H2}", f"ylnc2={LNC2}") + tuple(f"{k}={kv[k]}" for k in ("ymu", "yb", "ymu2", "yb2") if k in kv)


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


def cmd_calibrate(args):
    """constants of the refit of one orbit: lnc and yext from the run undisturbed, ymu and yb from a kick of the drift"""
    state, out = args[0], args[1]
    kick = cd.opt(args, "kick", "1e-5")
    smax = cd.opt(args, "smax", "20")
    os.makedirs(out, exist_ok=True)
    cd.OUT = out
    n = int(open(state).read().split("\n")[4].split()[1])
    np.zeros((1, n)).tofile(f"{out}/none.vec")
    vec = f"{out}/none.vec"
    cd.run_once(state, vec, None, [0], 0, float(smax), "cal_ref", FLAT + ("lnc=0",))
    cd.run_once(state, vec, None, [0], 0, float(smax), "cal_kick", FLAT + ("lnc=0", f"kick={kick}", "refit_from=2"))
    yr, yk = rev_y(f"{out}/cal_ref.rev"), rev_y(f"{out}/cal_kick.rev")
    ex = extrema(f"{out}/cal_ref.tau")
    lnc = float(np.median(yr[2:5]))
    m = min(len(yk), len(yr))
    d = yk[:m] - yr[:m]
    b, mu = d[2] / float(kick), d[3] / d[2]
    yext = float(np.median(np.abs(ex[2:8, 1])))
    print(f"lnc={lnc:.10f} yext={yext:.6f} ymu={mu:.5f} yb={b:.5f}")
    print("  y of the undisturbed run at reversals 2..5:", " ".join(f"{v:.3e}" for v in yr[1:5]))
    print("  y of the kicked run minus it, reversals 2..5:", " ".join(f"{v:.3e}" for v in d[1:5]))
    with open(f"{out}/calibrate.txt", "w") as f:
        f.write(f"lnc={lnc:.10f}\nyext={yext:.6f}\nymu={mu:.5f}\nyb={b:.5f}\n")
    return 0


def cmd_stage1(args):
    preset(args)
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
    minvisit = int(cd.opt(args, "minvisit", "20"))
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
        "drift left out is 100 times further": m[f"drift_left_out_{e_inv}"][1] > 100 * rf[1],
        "frame kept with the refit (dy < 1e-4)": rf[2] < 1e-4,
        "frame lost without it (dy > 1e-3)": nr[2] > 1e-3,
        f"detector finds {minvisit} extrema on the unplanted run": visit(ref, look) >= minvisit,
    }
    bad = 0
    for k, v in checks.items():
        print(("ok   " if v else "FAIL ") + k)
        bad += not v
    return 1 if bad else 0


def cmd_stage2(args):
    preset(args)
    state, mz, out = args[0], args[1], args[2]
    idx, eps = int(cd.opt(args, "idx", "2")), cd.opt(args, "eps", "1e-4")
    tag = cd.opt(args, "tag", "s2")
    lo, hi = Decimal(cd.opt(args, "lo", "-1e-2")), Decimal(cd.opt(args, "hi", "1e-2"))
    rounds = int(cd.opt(args, "rounds", "100"))
    smax = float(cd.opt(args, "smax", "30"))
    look = 0.30 if cd.opt(args, "mutate") == "yext" else H1
    family = cd.opt(args, "family", "scale")
    os.makedirs(out, exist_ok=True)
    cd.OUT = out
    z = np.load(mz)
    lines = open(state).read().split("\n")
    n = int(lines[4].split()[1])
    r = np.array([float(lines[5 + i].split()[0]) for i in range(n)])
    assert n == z["v"].shape[1]
    np.ascontiguousarray(np.vstack([r, z["v"][idx]])).tofile(f"{out}/{tag}.vec")
    extra = ("bigmax=1e30", f"qmax={cd.opt(args, 'qmax', '2')}", f"lnc={LNC1}")
    if cd.opt(args, "refine"):
        extra += (f"refine={cd.opt(args, 'refine')}",)
    if "--norefit" not in args:
        extra += REFIT + (("mutate=gain",) if cd.opt(args, "mutate") == "gain" else ())
    eps_d = Decimal(eps)

    def run(x, k):
        coef = [Decimal(0), eps_d * (1 + x)] if family == "mode" else [x, eps_d * (1 + x)]
        res = cd.run_once(state, f"{out}/{tag}.vec", None, coef, 0, smax, f"{tag}_{k}", extra)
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


def cmd_reversals(args):
    """the extrema of H at the center of each run (file `.tau`: clock, proper time, H): clock, proper time, H, interval of
    the clock to the previous one, and the orbit (1 or 2) whose height is within 5 %"""
    h1, h2 = float(cd.opt(args, "h1", "0.36378")), float(cd.opt(args, "h2", "0.5400"))
    rows = []
    for f in [a for a in args if not a.startswith("--")]:
        x = np.loadtxt(f, ndmin=2)
        h = x[:, 2]
        prev = None
        for i in range(1, len(x) - 1):
            if (h[i] - h[i - 1]) * (h[i + 1] - h[i]) < 0:
                near = "1" if abs(abs(h[i]) - h1) <= 0.05 * h1 else "2" if abs(abs(h[i]) - h2) <= 0.05 * h2 else ""
                rows.append((f, i, f"{x[i, 0]:.9g}", f"{x[i, 1]:.9g}", f"{h[i]:.9g}",
                             "" if prev is None else f"{x[i, 0] - prev:.6g}", near))
                prev = x[i, 0]
    with open(cd.opt(args, "csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["file", "row", "clock", "proper_time", "H", "interval", "orbit"])
        w.writerows(rows)
    for r in rows:
        print(*r[1:])
    return 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "calibrate":
        return cmd_calibrate(sys.argv[2:])
    if cmd == "stage1":
        return cmd_stage1(sys.argv[2:])
    if cmd == "stage2":
        return cmd_stage2(sys.argv[2:])
    if cmd == "reversals":
        return cmd_reversals(sys.argv[2:])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
