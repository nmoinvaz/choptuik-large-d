#!/usr/bin/env python3
"""#1302 stage 3: the low-D walk below W66 on the stretched grid, two lanes of i1153/pilot.py solves.

    python3 i1302/walk_s3.py --seed DIR --uniform W66.json,W65.json,W64.json --out DIR [--k_end 259] [--lanes 2]
                             [--threads 9] [--cap_h 10] [--dry N] [--mutate p3] [--allow_unraw]
    python3 i1302/walk_s3.py --seed_k 247 --seed_state W102R --history POINTS.csv --est A,B,C --est E,F,G --tag s4 --out DIR
                             [--k_end 223] ...
    python3 i1302/walk_s3.py --selftest [--mutate delta0|order]

Points are k = 282, 281, ... (D = 3 + k/32000, W = 349 - k; the seed is W66, k 283), all at M' 320 on the seed's map and
chart. --seed DIR holds the seed's three solves (a256w66, a320w66, a384w66: i1302/seed_score.py's); a320w66 is point 283.
Point k starts from point k+2's converged state with pilot.py's --D and --Delta0, and --prev k+3 and --prev2 k+4 where
those points are solved on this grid (the secant or the parabola; with neither, a copy). Point 282 starts from 283.
Delta0 is the parabola through the Delta of points k+2, k+3 and k+4 (6 y2 - 8 y3 + 3 y4; at 282, through 283, 284, 285:
3 y1 - 3 y2 + y3). A point with no solve on this grid (284, 285) takes its uniform walk Delta (--uniform, in the order
283, 284, 285) plus the offset Delta(stretched) - Delta(uniform) at 283.

Each point's bars (raw I1302-dh610/stage3/README.md, written before the walk). A failure writes OUT/STOP, starts no new
point, waits for the running ones and exits 1:
  P1  converged, |F| <= 1e-20
  P2  margin_min >= 4e-4 (rechart.py's R1 bar, 0.8 eps0)
  P3  on parabola starts: |Delta - Delta0| <= 1e-7
  P4  own_plan_steps > steps_tilted: the point is replanned at its own D (pilot.py --replan), and i1153/replan_check.py
      NEW STORED must exit 0; the replanned state is the point's from then on
  P5  the last terms of the two end series at their end nodes are at most 1e-20 (series_tail.py; from stage 7 on)
A point whose record passes is not run again (a restart skips it; a killed pilot.py resumes from its checkpoint). Each
point's row goes to OUT/points.csv, with the M' 320 error estimate: the seed's d2 / (1 - r), scaled by F2's law
exp(-320 a (sqrt((D - 3) / (D_W66 - 3)) - 1)), an estimate resting on the exponential form (seed_score.py).

Stage 4 (#1302) walks on from a later seed, a point of an earlier stage given a new chart (rechart.py on the stretched
grid) and solved again: --seed_k is its k, --seed_state its state (path without .npz), and --history the earlier stage's
points.csv. Points seed_k + 1 and + 2 come from that file: their Delta, shifted by the seed's change (new - old), and,
when they are on the seed's nodes, their states for the parabola and secant of the first points (their unknowns do not
depend on the chart; each point's chart is its start's, which is always this stage's). --est gives the M' checks for the error estimate (each the
three records M' 256, 320, 384, as seed_score.py reads them): with two, log|e320| is taken linear in D through both
instead of F2's law. --tag names the points (w<W><tag>).

Stage 6 (#1302) walks at M' 384 on every second point: --stride S makes the points seed_k - S, seed_k - 2S, ... and every
"k + j" above k + jS, --M names the grid of the seed and of every state, --p3 sets P3's bar (the parabola's miss grows as
S^3), and --history_states A,B gives the states (paths without .npz) of points seed_k + S and + 2S on this grid
(i1302/shift_history.py makes them from another M's). Off M' 320 there is no error estimate and --est is not read.

--lead 1 starts point k from its nearest neighbours k + S, + 2S and + 3S (Delta0 3 y1 - 3 y2 + y3) instead of + 2S, + 3S
and + 4S, so the points run one at a time whatever --lanes says. --start_max X ends a start whose |F| is not below X before
any Newton call; a parabola start that ends so is run again from the secant.
--third STATE (path without .npz, any D on this grid) is the parabola's third state where a point has only two neighbours.

--dry N prints the first N points' commands without running anything. --mutate p3 sets P3's bar to 1e-30 (a parabola
start must then fail P3: the bar can fire on real data). --selftest checks the Delta0 rule against Lagrange's form through
the three points' D, in 50 digits, on planted cubic data (exact for a quadratic, so the residual is the cubic term's), and
the inputs of each point, and bars P1-P3 on planted records (a pass, each bar broken once, P3 skipped on a copy start);
--mutate delta0 (coefficients 6, -8, 2), order (k+2 and k+3 swapped), lead (one point further), p3, tail (P5's bar at 1) and
est (the two-check estimate's exponent negated) must each make it fail.
"""
import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
getcontext().prec = 50
SEED_K = 283
HIST = set()  # points above the seed with a state on this grid (--history)
TAG = "s3"
STRIDE = 1
LEAD = 2
FLAGS = ["--tol", "1e-26", "--it_max", "8", "--chord_from", "1e-5", "--chord_max", "30", "--gate_calls", "3",
         "--gate_F", "1e-3"]
P2_BAR, P3_BAR, TAIL_BAR = 4e-4, Decimal("1e-7"), 1e-20
MUTATE = ""
COLS = ["k", "W", "D", "start", "kind", "Delta0", "Delta", "minus_Delta0", "F", "margin_min", "steps_tilted", "own_plan",
        "replanned", "newton_calls", "wall_s", "e320_estimate", "series_tail", "verdict", "record"]


def d_dec(k):
    return Decimal(3) + Decimal(k) / Decimal(32000)


def w_of(k):
    return 349 - k


def inputs(k):
    """(start, prev, prev2) point numbers of point k: points above the seed have a solve on this grid only in HIST"""
    def on(j):
        return j <= SEED_K or j in HIST
    if k == SEED_K - STRIDE or LEAD == 1:
        s, p, q = (k + j * STRIDE for j in (1, 2, 3))
        if MUTATE == "lead":
            s, p, q = p, q, q + STRIDE
        return s, (p if on(p) else None), (q if on(p) and on(q) else None)
    s, p, q = (k + j * STRIDE for j in (2, 3, 4))
    if MUTATE == "order":
        s, p = p, s
    return s, (p if on(p) else None), (q if on(q) else None)


def delta0(k, y):
    """Delta0 of point k from y (point -> Decimal Delta)"""
    if k == SEED_K - STRIDE or LEAD == 1:
        return 3 * y[k + STRIDE] - 3 * y[k + 2 * STRIDE] + y[k + 3 * STRIDE]
    c = (6, -8, 2) if MUTATE == "delta0" else (6, -8, 3)
    return sum(ci * y[k + j * STRIDE] for ci, j in zip(c, (2, 3, 4)))


def bars(rec, kind, d0):
    """the failed bars P1-P3 of a pilot.py record (a list of strings; empty when the point passes)"""
    dl = Decimal(rec["Delta_str"])
    fails = []
    if not (rec["converged"] and rec["F"] is not None and rec["F"] <= 1e-20):
        fails.append(f"P1 converged {rec['converged']} |F| {rec['F']}")
    if not (rec["margin_min"] is not None and rec["margin_min"] >= P2_BAR):
        fails.append(f"P2 margin_min {rec['margin_min']} < {P2_BAR}")
    if kind == "parabola" and abs(dl - d0) > P3_BAR:
        fails.append(f"P3 |Delta - Delta0| {abs(dl - d0):.2e} > {P3_BAR}")
    if rec.get("series_tail") is not None and not rec["series_tail"] <= TAIL_BAR:
        fails.append(f"P5 an end series' last term {rec['series_tail']:.2e} > {TAIL_BAR}")
    return fails


def lagrange(xs, ys, x):
    out = Decimal(0)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        t = yi
        for j, xj in enumerate(xs):
            if j != i:
                t *= (x - xj) / (xi - xj)
        out += t
    return out


def selftest():
    ok = True

    def f(k):  # planted cubic in D
        x = d_dec(k) - Decimal("3.0088")
        return Decimal("2.04") + 16 * x - Decimal("900") * x * x + Decimal("1e5") * x * x * x

    y = {k: f(k) for k in range(250, 290)}
    worst = Decimal(0)
    for k in range(255, SEED_K):
        ks = (k + 1, k + 2, k + 3) if k == SEED_K - 1 else (k + 2, k + 3, k + 4)
        lag = lagrange([d_dec(j) for j in ks], [y[j] for j in ks], d_dec(k))
        worst = max(worst, abs(delta0(k, y) - lag))
    good = worst <= Decimal("1e-45")
    ok &= good
    print(f"{'ok  ' if good else 'FAIL'} Delta0 against Lagrange through the points' D: largest difference {worst:.2e} (bar 1e-45)")
    want = {282: (283, None, None), 281: (283, None, None), 280: (282, 283, None), 279: (281, 282, 283),
            278: (280, 281, 282)}
    got = {k: inputs(k) for k in want}
    good = got == want
    ok &= good
    print(f"{'ok  ' if good else 'FAIL'} inputs of points 282-278: {got}")
    d0 = Decimal("2.0452992379481644819056561608996861715816172429596")
    base = dict(converged=True, F=1e-27, margin_min=7.9e-4, Delta_str=str(d0 + Decimal("3e-9")))
    cases = [("pass", base, "parabola", []), ("P1", dict(base, F=1e-19), "parabola", ["P1"]),
             ("P2", dict(base, margin_min=3.9e-4), "parabola", ["P2"]),
             ("P3", dict(base, Delta_str=str(d0 + Decimal("2e-7"))), "parabola", ["P3"]),
             ("P5", dict(base, series_tail=1.6e-8), "copy", ["P5"]), ("P5 passes", dict(base, series_tail=1e-84), "copy", []),
             ("P3 on a copy", dict(base, Delta_str=str(d0 + Decimal("2e-7"))), "copy", [])]
    for label, rec, kind, want_bars in cases:
        got_bars = [f[:2] for f in bars(rec, kind, d0)]
        good = got_bars == want_bars
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} planted record {label}: failed bars {got_bars} (want {want_bars})")
    ok &= selftest_stage4()
    ok &= selftest_stride()
    ok &= selftest_lead()
    print("selftest", "passed" if ok else "FAILED", f"(mutate {MUTATE or 'none'})")
    return 0 if ok else 1


def selftest_stage4():
    """inputs and Delta0 of a stage 4 walk (seed 247, points 248 and 249 from the history), then the two-check estimate"""
    global SEED_K, HIST
    saved = SEED_K, set(HIST)
    SEED_K, HIST = 247, {248, 249}
    try:
        ok = True
        want = {246: (247, 248, 249), 245: (247, 248, 249), 244: (246, 247, 248), 243: (245, 246, 247)}
        got = {k: inputs(k) for k in want}
        good = got == want
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} stage 4 inputs of points 246-243: {got}")
        x0 = Decimal("3.0077")
        y = {k: Decimal("2.02") + 16 * (d_dec(k) - x0) - 900 * (d_dec(k) - x0) ** 2 + Decimal("1e5") * (d_dec(k) - x0) ** 3
             for k in range(200, 252)}
        worst = Decimal(0)
        for k in range(210, SEED_K):
            ks = (k + 1, k + 2, k + 3) if k == SEED_K - 1 else (k + 2, k + 3, k + 4)
            worst = max(worst, abs(delta0(k, y) - lagrange([d_dec(j) for j in ks], [y[j] for j in ks], d_dec(k))))
        good = worst <= Decimal("1e-45")
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} stage 4 Delta0 against Lagrange: largest difference {worst:.2e} (bar 1e-45)")
        d1, d2 = d_dec(283), d_dec(247)
        e = lambda d: -6.7e-11 * math.exp(-1500 * float(d - d1))  # noqa: E731  planted: log|e| linear in D
        est = [(d1, e(d1), math.nan), (d2, e(d2), math.nan)]
        worst = max(abs(e_at(k, est) / e(d_dec(k)) - 1) for k in (246, 230, 211))
        good = worst <= 1e-12
        ok &= good
        print(f"{'ok  ' if good else 'FAIL'} two-check estimate against a planted exponential in D: {worst:.1e} (bar 1e-12)")
        return ok
    finally:
        SEED_K, HIST = saved


def selftest_stride():
    """inputs and Delta0 of a walk on every second point (seed 199, points 201 and 203 from the history)"""
    global SEED_K, HIST, STRIDE
    saved = SEED_K, set(HIST), STRIDE
    SEED_K, HIST, STRIDE = 199, {201, 203}, 2
    try:
        want = {197: (199, 201, 203), 195: (199, 201, 203), 193: (197, 199, 201), 191: (195, 197, 199)}
        got = {k: inputs(k) for k in want}
        ok = got == want
        print(f"{'ok  ' if ok else 'FAIL'} stride 2 inputs of points 197-191: {got}")
        x0 = Decimal("3.0062")
        y = {k: Decimal("2.0004") + 18 * (d_dec(k) - x0) - 900 * (d_dec(k) - x0) ** 2 for k in range(140, 206)}
        worst = max(abs(delta0(k, y) - y[k]) for k in range(151, 198, 2))
        good = worst <= Decimal("1e-45")
        print(f"{'ok  ' if good else 'FAIL'} stride 2 Delta0 on a planted parabola: largest difference {worst:.2e} (bar 1e-45)")
        return ok and good
    finally:
        SEED_K, HIST, STRIDE = saved


def selftest_lead():
    """--lead 1 from seed 199 with no history state: inputs and Delta0, and the secant after a refused parabola"""
    global SEED_K, HIST, STRIDE, LEAD
    saved = SEED_K, set(HIST), STRIDE, LEAD
    SEED_K, HIST, STRIDE, LEAD = 199, set(), 2, 1
    try:
        want = {197: (199, None, None), 195: (197, 199, None), 193: (195, 197, 199), 191: (193, 195, 197)}
        got = {k: inputs(k) for k in want}
        ok = got == want
        print(f"{'ok  ' if ok else 'FAIL'} lead 1 inputs of points 197-191: {got}")
        x0 = Decimal("3.0062")
        y = {k: Decimal("2.0004") + 18 * (d_dec(k) - x0) - 900 * (d_dec(k) - x0) ** 2 for k in range(140, 206)}
        worst = max(abs(delta0(k, y) - y[k]) for k in range(151, 198, 2))
        good = worst <= Decimal("1e-45")
        print(f"{'ok  ' if good else 'FAIL'} lead 1 Delta0 on a planted parabola: largest difference {worst:.2e} (bar 1e-45)")
        cases = [("parabola", 1, dict(reason="start"), True), ("parabola", 1, dict(reason="gate"), False),
                 ("secant", 1, dict(reason="start"), False), ("parabola", 0, dict(reason="tol"), False),
                 ("parabola", 124, None, False)]
        back = [secant_next(kind, rc, rec) for kind, rc, rec, _ in cases] == [c[3] for c in cases]
        print(f"{'ok  ' if back else 'FAIL'} the secant follows only a parabola start that --start_max refused")
        return ok and good and back
    finally:
        SEED_K, HIST, STRIDE, LEAD = saved


def secant_next(kind, rc, rec):
    """whether a pilot.py run that ended with rc and record rec is run again from the secant"""
    return kind == "parabola" and rc != 0 and rec is not None and rec.get("reason") == "start"


def seed_estimate(paths):
    """seed_score.py's verdict on an M' check (records M' 256, 320, 384): (verdict, D, e320, rate a, the M' 320 record)"""
    import seed_score
    from mpmath import mp
    mp.dps = seed_score.DPS
    recs = {m: json.load(open(p)) for m, p in zip((256, 320, 384), paths)}
    v, ok, _, est = seed_score.verdict(recs)
    if not ok:
        raise SystemExit(f"the M' check {paths[1]}'s verdict is {v}: the walk does not start")
    D = Decimal(repr(recs[320]["D"])).quantize(Decimal("1e-10"))
    return v, D, float(est["e320"]), (float(est["a"]) if v == "PASS" else math.nan), recs[320]


def e_at(k, est):
    """the M' 320 error estimate of point k from est, (D, e320, a) of one or two M' checks: one scales its e320 by F2's
    law exp(-320 a (sqrt((D - 3) / (D_check - 3)) - 1)); two take log|e320| linear in D through both"""
    if len(est) == 2:
        (d1, e1, _), (d2, e2, _) = est
        if not e1 * e2 > 0:
            return math.nan
        x = float((d_dec(k) - d2) / (d2 - d1))
        return e2 * (e2 / e1) ** (-x if MUTATE == "est" else x)
    d1, e1, a = est[0]
    if not math.isfinite(a):
        return e1
    s = math.sqrt(float(d_dec(k) - 3) / float(d1 - 3))
    return e1 * math.exp(-320 * a * (s - 1))


def main():
    global MUTATE, P3_BAR, TAIL_BAR, SEED_K, TAG, STRIDE, LEAD
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed")
    ap.add_argument("--uniform", default="")
    ap.add_argument("--seed_k", type=int, default=SEED_K)
    ap.add_argument("--seed_state", default=None, help="default: SEED/a320w66_D3.008844_M320")
    ap.add_argument("--history", default=None)
    ap.add_argument("--est", action="append", default=None, help="R256,R320,R384 (default: the seed's three)")
    ap.add_argument("--tag", default=TAG)
    ap.add_argument("--stride", type=int, default=STRIDE)
    ap.add_argument("--lead", type=int, default=LEAD, choices=[1, 2])
    ap.add_argument("--start_max", type=float, default=0)
    ap.add_argument("--third", default=None)
    ap.add_argument("--M", type=int, default=320)
    ap.add_argument("--p3", type=Decimal, default=P3_BAR)
    ap.add_argument("--history_states", default=None, help="A,B: points seed_k + S and + 2S on this grid")
    ap.add_argument("--out")
    ap.add_argument("--k_end", type=int, default=259)
    ap.add_argument("--lanes", type=int, default=2)
    ap.add_argument("--threads", type=int, default=9)
    ap.add_argument("--cap_h", type=float, default=10)
    ap.add_argument("--dry", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default="", choices=["", "p3", "delta0", "order", "est", "lead", "tail"])
    sys.path.insert(0, HP)
    from raw_out import FLAG, HELP, require_raw
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    MUTATE = a.mutate
    SEED_K, TAG, STRIDE, P3_BAR, LEAD = a.seed_k, a.tag, a.stride, a.p3, a.lead
    if MUTATE == "p3":
        P3_BAR = Decimal("1e-30")
    if MUTATE == "tail":
        TAIL_BAR = 1.0
    if a.selftest:
        return selftest()
    py = sys.executable
    import lowD_dd
    from series_tail import last_terms
    out = os.path.abspath(a.out)
    require_raw(out, allow=a.allow_unraw)
    os.makedirs(out, exist_ok=True)
    ests = [] if a.M != 320 else a.est or [",".join(os.path.join(a.seed, f"a{m}w66_D3.008844_M{m}.json") for m in (256, 320, 384))]
    est, vs = [], []
    for e in ests:
        v, De, e320, rate, rec320 = seed_estimate(e.split(","))
        est.append((De, e320, rate))
        vs.append(f"{v} at D {De}: e320 {e320:.3e}, rate a {rate:.4g}")
    seed_state = a.seed_state or os.path.join(a.seed, "a320w66_D3.008844_M320")
    seed_rec = json.load(open(seed_state + ".json"))
    if round(seed_rec["D"], 10) != float(d_dec(SEED_K)):
        raise SystemExit(f"the seed state's D {seed_rec['D']} is not point {SEED_K}'s")
    if seed_rec["M"] != a.M:
        raise SystemExit(f"the seed state's M {seed_rec['M']} is not --M {a.M}")
    state = {SEED_K: seed_state}
    solved = {SEED_K}
    if a.history:
        hist = {int(r["k"]): r for r in csv.DictReader(open(a.history)) if r["verdict"] == "PASS"}
        ks_h = (SEED_K, SEED_K + STRIDE, SEED_K + 2 * STRIDE)
        if any(j not in hist for j in ks_h):
            raise SystemExit(f"--history must hold passing points {list(ks_h)}")
        off = Decimal(seed_rec["Delta_str"]) - Decimal(hist[SEED_K]["Delta"])
        y = {j: Decimal(hist[j]["Delta"]) + off for j in ks_h[1:]}
        from hpkernel.driver import load
        nodes = list(load(seed_state + ".npz")[2]["nodes"])
        given = a.history_states.split(",") if a.history_states else [hist[j]["record"][:-5] for j in ks_h[1:]]
        for j, path in zip(ks_h[1:], given, strict=True):
            m = load(path + ".npz")[2]
            if round(m["D"], 10) != float(d_dec(j)):
                raise SystemExit(f"{path} is at D {m['D']}, not point {j}'s")
            # a state on other nodes (a re-noded seed) or another M cannot be a predictor's
            if list(m["nodes"]) == nodes and m["M"] == a.M:
                state[j] = path
                HIST.add(j)
                solved.add(j)
        what = f"history {a.history} (its states {sorted(HIST) or 'not used: other nodes or M'})"
    else:
        uni = [json.load(open(p)) for p in a.uniform.split(",")]
        if [round(u["D"], 10) for u in uni] != [float(d_dec(k)) for k in (SEED_K, SEED_K + 1, SEED_K + 2)]:
            raise SystemExit("--uniform must be the seed's, and the two points above it, records, in that order")
        y = {k: Decimal(u["Delta_str"]) for k, u in zip((SEED_K, SEED_K + 1, SEED_K + 2), uni)}
        off = Decimal(seed_rec["Delta_str"]) - y[SEED_K]
        y[SEED_K + 1] += off
        y[SEED_K + 2] += off
        what = "uniform walk"
    y[SEED_K] = Decimal(seed_rec["Delta_str"])
    logf = open(os.path.join(out, "walk.log"), "a")

    def log(msg):
        line = time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()) + " " + msg
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    log(f"seed point {SEED_K} (W{w_of(SEED_K)}) {os.path.basename(seed_state)}; M' checks: {'; '.join(vs)}; "
        f"offset of the {what} at the seed {float(off):+.4e}")
    rows = {}
    csvp = os.path.join(out, "points.csv")
    if os.path.exists(csvp):
        for r in csv.DictReader(open(csvp)):
            rows[int(r["k"])] = r
    ks = list(range(SEED_K - STRIDE, a.k_end - 1, -STRIDE))
    for k in ks:  # points done in an earlier run of this driver
        r = rows.get(k)
        if r and r["verdict"] == "PASS":
            solved.add(k)
            state[k] = r["record"][:-5]
            y[k] = Decimal(r["Delta"])
    if os.path.exists(os.path.join(out, "STOP")):
        raise SystemExit("OUT/STOP exists: read it, and move it away to go on")

    def name(k, tag=None):
        return os.path.join(out, f"{tag or f'w{w_of(k)}{TAG}'}_D{lowD_dd.dname(float(d_dec(k)))}_M{a.M}")

    def command(k, secant=False):
        s, p, q = inputs(k)
        prev2 = None if secant or not p else state[q] if q else a.third
        kind = "parabola" if prev2 else "secant" if p else "copy"
        cmd = [py, "-u", os.path.join(HP, "i1153", "pilot.py"), state[s] + ".npz", out, "--D", str(float(d_dec(k))),
               "--Delta0", str(delta0(k, y)), "--threads", str(a.threads), *FLAGS, "--tag", f"w{w_of(k)}{TAG}"]
        cmd += ["--start_max", repr(a.start_max)] if a.start_max else []
        cmd += [FLAG] if a.allow_unraw else []
        if p:
            cmd += ["--prev", state[p] + ".npz"]
        if prev2:
            cmd += ["--prev2", prev2 + ".npz"]
        return cmd, kind, s

    def ready(k):
        return all(j in solved for j in inputs(k) if j is not None)

    if a.dry:
        for k in ks[:a.dry]:
            cmd, kind, s = command(k)
            print(f"point {k} (W{w_of(k)}, D {d_dec(k)}): {kind} from {s}: {' '.join(cmd[2:])}")
            solved.add(k)
            state[k] = name(k)
            y[k] = delta0(k, y)
        return 0

    def record(k):
        return name(k) + ".json"

    def judge(k, kind, d0):
        rec = json.load(open(record(k)))
        if rec["converged"]:
            rec["series_tail"] = max(v[0] for v in last_terms(record(k)[:-5] + ".npz")[0].values())
        return rec, Decimal(rec["Delta_str"]), bars(rec, kind, d0)

    def replan(k, rec):
        tag = f"w{w_of(k)}{TAG}r"
        cmd = [py, "-u", os.path.join(HP, "i1153", "pilot.py"), record(k)[:-5] + ".npz", out, "--replan", "--tol_step",
               "1e-30", "--hmax", "0.05", "--threads", str(a.threads), *FLAGS, "--tag", tag]
        cmd += [FLAG] if a.allow_unraw else []
        log(f"point {k}: own plan {rec['own_plan_steps']} > {rec['steps_tilted']} used: replan ({tag})")
        with open(os.path.join(out, tag + ".out"), "w") as fo:
            rc = subprocess.run(["nice", "-n", "10", "timeout", f"{a.cap_h}h", *cmd], stdout=fo, stderr=subprocess.STDOUT).returncode
        new = name(k, tag) + ".json"
        chk = subprocess.run([py, os.path.join(HP, "i1153", "replan_check.py"), new, record(k)], capture_output=True, text=True)
        open(os.path.join(out, tag + "_check.txt"), "w").write(chk.stdout + chk.stderr)
        log(f"point {k}: replan rc {rc}, replan_check rc {chk.returncode}")
        return (new if rc == 0 and chk.returncode == 0 else None)

    running = {}

    def launch(k, secant=False):
        cmd, kind, s = command(k, secant)
        d0 = delta0(k, y)
        fo = open(os.path.join(out, f"w{w_of(k)}{TAG}.out"), "a")
        pr = subprocess.Popen(["nice", "-n", "10", "timeout", f"{a.cap_h}h", *cmd], stdout=fo, stderr=subprocess.STDOUT)
        running[k] = (pr, kind, s, d0, time.time())
        log(f"point {k} (W{w_of(k)}, D {d_dec(k)}): start, {kind} from {s}, Delta0 {d0}")

    stop = False
    while True:
        if not stop:
            for k in ks:
                if len(running) >= a.lanes:
                    break
                if k in solved or k in running or not ready(k):
                    continue
                launch(k)
        if not running:
            break
        pid, status = os.wait()
        k = next(j for j, v in running.items() if v[0].pid == pid)
        pr, kind, s, d0, t0 = running.pop(k)
        rc = os.waitstatus_to_exitcode(status)
        ended = json.load(open(record(k))) if rc != 0 and os.path.exists(record(k)) else None
        if secant_next(kind, rc, ended):
            log(f"point {k}: the parabola start's |F| {ended['F']:.2e} is not below {a.start_max:g}")
            launch(k, secant=True)
            continue
        fails = [f"pilot.py rc {rc}"] if rc != 0 else []
        rec, dl, replanned = None, None, ""
        if not fails:
            rec, dl, fails = judge(k, kind, d0)
        if not fails and rec["own_plan_steps"] is not None and rec["own_plan_steps"] > rec["steps_tilted"]:
            new = replan(k, rec)
            if new is None:
                fails.append("P4 replan or replan_check failed")
            else:
                replanned = os.path.basename(new)
        verdict = "PASS" if not fails else "FAIL: " + "; ".join(fails)
        rpath = record(k) if not replanned else os.path.join(out, replanned)
        if rec is not None and replanned:
            r2 = json.load(open(rpath))
            dl = Decimal(r2["Delta_str"])
        rows[k] = dict(k=k, W=w_of(k), D=str(d_dec(k)), start=s, kind=kind, Delta0=str(d0), Delta=str(dl) if dl is not None else "",
                       minus_Delta0=(f"{float(dl - d0):.3e}" if dl is not None else ""), F=(repr(rec["F"]) if rec else ""),
                       margin_min=(repr(rec["margin_min"]) if rec else ""), steps_tilted=(rec["steps_tilted"] if rec else ""),
                       own_plan=(rec["own_plan_steps"] if rec else ""), replanned=replanned,
                       newton_calls=(rec["newton_calls"] if rec else ""), wall_s=f"{time.time() - t0:.0f}",
                       e320_estimate=f"{e_at(k, est):.3e}" if est else "", series_tail=(f"{rec['series_tail']:.2e}" if rec and "series_tail" in rec else ""), verdict=verdict,
                       record=rpath)
        with open(csvp, "w", newline="") as f:
            w = csv.DictWriter(f, COLS, lineterminator="\n")
            w.writeheader()
            for j in sorted(rows, reverse=True):
                w.writerow(rows[j])
        log(f"point {k} (W{w_of(k)}): {verdict}" + (f", Delta {dl}, Delta - Delta0 {float(dl - d0):+.2e}" if dl is not None else ""))
        if fails:
            stop = True
            open(os.path.join(out, "STOP"), "w").write(f"point {k} (W{w_of(k)}): {verdict}\n")
        else:
            solved.add(k)
            state[k] = rpath[:-5]
            y[k] = dl
    done = [k for k in ks if k in solved]
    log(f"walk ends: {len(done)} of {len(ks)} points pass" + (", stopped (OUT/STOP)" if stop else ""))
    return 1 if stop or len(done) < len(ks) else 0


if __name__ == "__main__":
    sys.exit(main())
