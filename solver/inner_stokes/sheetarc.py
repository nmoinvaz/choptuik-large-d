#!/usr/bin/env python3
"""Pseudo-arclength continuation of the roots of S_3 along a box edge, through folds (#1076).

At fixed xi1 the residual of the M = 3 selection has two real equations r_3 = 0 in the three real unknowns
x = (v1, v2, t): v = (-2 Im F_3, 2 Re F_3) and t = A on a horizontal edge (wf fixed) or t = wf on a vertical one. Where
the roots fold over the edge no walk in t can follow them. Here the curve r_3(x) = 0 is followed by arclength: the
tangent is the null vector of [J_3 | dr_3/dt] (2 x 3), the predictor steps along it, and the corrector is Newton on
r_3 = 0 with the constraint that the point lies on the plane through the predictor normal to the tangent. The metric
is the Euclidean one in x (v is of order 1 and t moves by 0.1 along an edge, so no further scaling). The step is
halved when the corrector needs more than 5 iterations, does not converge, or the tangent turns by more than 20 degrees,
and grows by 1.5 when it converged in 3 or fewer iterations with a turn below 8 degrees. det J_3, the singular values of
J_3, r_1 (the multiplier R) and max |Y| are recorded at every point. A fold is a sign change of the t component of the
tangent (the curve turns back in t) and of det J_3. It needs float64 only. J_3 and r_1 come from argcount's residual
(`_res3`), with central differences at 1e-4 of |v| (the step of its Newton), so the corrector's solution is the root of
the residual itself.

    python3 sheetarc.py --selftest [--mutate=natural|looseconv]
        a planted curve t = c (v1^3 - 3 v1), v2 = 0.3 sin v1 with two folds: both are passed and the points lie on the
        curve to 1e-8 (natural steps in t instead of arclength, and looseconv, a corrector that stops early, exit 1)
    python3 sheetarc.py arc --out=DIR --axis=A --fixed=0.20654321 --start=A,ReF3,ImF3 --direction=+1 [--seconds=3600]
                            [--name=NAME] [--procs=4] [--allow_unraw]
        one curve from a stored root of S_3; writes DIR/arc_NAME.jsonl (one record per point, fold flags, det J_3)
    python3 sheetarc.py check --raw=RAW --out=DIR [--mutate=shift] [--procs=4] [--allow_unraw]
        the R root of the row wf 0.24404321 followed from A 3.7873456 to +-0.03125 against the stored values (1e-9)
RAW is the folder holding fu022mp_jump_width of the raw-data repository.
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.append(os.path.join(HERE, "..", "..", "hp"))

R1 = 0.249
BOUNDS = dict(rhs=2.4e6, wall=300.0)
DS0, DSMAX, DSMIN = 0.004, 0.01, 1e-7
MAXIT = 5
MAXTURN = math.radians(20)
GROW_TURN = math.radians(8)
TOLX = 1e-10        # the corrector stops when its step is below this in x (F_3 is then right to ~1e-12 at |r_3| 1e-5)
F3MAX = 5.0
HREL = 1e-4


class Fail(Exception):
    """the corrector did not converge, or the residual had no value"""


def F3_of(v):
    return v[0] / 2j + v[1] / 2


def evaluate(spec, x):
    """(residual: r_1 re, im, r_3 two, max |Y| of the path); raises Fail without a value"""
    try:
        if spec[0] == "planted":
            _, c, a, scale = spec
            v1, v2, t = x
            r3 = np.array([t - c * (v1 ** 3 - 3 * v1), v2 - 0.3 * math.sin(v1)]) * scale
            return np.concatenate([[v1 - a, v2 - 0.3 * math.sin(a)], r3]), 1.0
        import argcount as AC
        _, axis, fixed, r1 = spec
        I = AC._probe_inner_np()
        AC._BOUND.clear()
        AC._BOUND.update(BOUNDS, until=time.monotonic() + BOUNDS["wall"])
        A, wf = (x[2], fixed) if axis == "A" else (fixed, x[2])
        r = np.array(AC._res3(I, A, wf, np.array(x[:2]), r1), dtype=float)
        if not np.all(np.isfinite(r)):
            raise Fail("residual not finite")
        return r, float(AC._PATH.get("ymax", float("nan")))
    except Fail:
        raise
    except Exception as ex:
        raise Fail(str(ex)[:80])


def _job(job):
    spec, x = job
    try:
        return evaluate(spec, x)
    except Fail as ex:
        return str(ex)


class Surface:
    def __init__(self, spec, pool=None):
        self.spec, self.pool = spec, pool
        self.evals = 0

    def point(self, x):
        return evaluate(self.spec, x)

    def jac(self, x):
        """(J 4 x 3 of the residual, r, max |Y|) by central differences: 7 evaluations"""
        x = np.asarray(x, float)
        h = [HREL * max(float(np.abs(x[:2]).max()), 1e-3)] * 2 + [HREL * max(abs(x[2]), 1e-3)]
        xs = [x]
        for k in range(3):
            e = np.zeros(3)
            e[k] = h[k]
            xs += [x + e, x - e]
        jobs = [(self.spec, y) for y in xs]
        res = self.pool.map(_job, jobs) if self.pool is not None else list(map(_job, jobs))
        self.evals += len(jobs)
        for r in res:
            if isinstance(r, str):
                raise Fail(r)
        J = np.column_stack([(res[1 + 2 * k][0] - res[2 + 2 * k][0]) / (2 * h[k]) for k in range(3)])
        return J, res[0][0], res[0][1]


def tangent(J):
    """unit null vector of J_3's rows [dr_3/dv | dr_3/dt]"""
    return np.linalg.svd(J[2:])[2][-1]


def correct(S, x, cvec, rhs, tolx=TOLX, maxit=MAXIT, loose=False):
    """Newton on r_3 = 0 with cvec . x = rhs from x: (x, J, r_1 at x, max |Y|, iterations); J at the last iterate"""
    for it in range(1, maxit + 1):
        J, r, ym = S.jac(x)
        g = np.concatenate([r[2:], [cvec @ x - rhs]])
        try:
            dx = np.linalg.solve(np.vstack([J[2:], cvec]), -g)
        except np.linalg.LinAlgError:
            raise Fail("singular")
        if not np.all(np.isfinite(dx)) or float(np.abs(dx).max()) > 0.5:
            raise Fail("diverged")
        x = x + dx
        if float(np.abs(dx).max()) < (1e-3 if loose else tolx):
            return x, J, r[:2] + J[:2] @ dx, ym, it
    raise Fail(f"no convergence in {maxit} iterations")


def record(x, J, r1, ym, tau, ds, s, its, turn, fold):
    J3 = J[2:, :2]
    sv = np.linalg.svd(J3, compute_uv=False)
    F3 = F3_of(x)
    return dict(x=[float(c) for c in x], F3=[F3.real, F3.imag], R=[float(r1[0]), float(r1[1])], det=float(np.linalg.det(J3)),
                smin=float(sv[1]), smax=float(sv[0]), tau=[float(c) for c in tau], ds=ds, s=s, its=its,
                turn=math.degrees(turn), fold=fold, ymax=ym)


def follow(S, x0, direction, stop=None, hits=(), ds0=DS0, dsmax=DSMAX, dsmin=DSMIN, seconds=3600.0, maxsteps=100000,
           natural=False, loose=False, tolx=TOLX, out=None, log=print, f3max=F3MAX):
    """follow the curve from x0 (a point near it) in the direction of increasing (direction +1) or decreasing t at the
    start; returns (points, hit points by t, reason). stop(record) ends the run after the point it is given"""
    t0 = time.monotonic()
    et = np.array([0.0, 0.0, 1.0])
    x, J, r1, ym, its = correct(S, np.asarray(x0, float), et, x0[2], tolx, MAXIT * 2, loose)
    tau = et * direction if natural else tangent(J)
    if not natural and tau[2] * direction < 0:
        tau = -tau
    pts = [record(x, J, r1, ym, tau, 0.0, 0.0, its, 0.0, False)]
    hitpts, todo = {}, sorted(hits)
    if out:
        out.write(json.dumps(pts[0]) + "\n")
        out.flush()
    ds, s = ds0, 0.0
    while True:
        if stop and stop(pts[-1]):
            return pts, hitpts, "stop"
        if time.monotonic() - t0 > seconds:
            return pts, hitpts, f"time {seconds:g} s"
        if len(pts) > maxsteps:
            return pts, hitpts, "steps"
        F3 = F3_of(x)
        if abs(F3) > f3max:
            return pts, hitpts, f"|F_3| above {f3max:g}"
        xp = x + ds * tau
        try:
            xn, Jn, r1n, ym, its = correct(S, xp, tau, tau @ xp, tolx, MAXIT, loose)
            taun = et * direction if natural else tangent(Jn)
            if not natural and taun @ tau < 0:
                taun = -taun
            turn = math.acos(max(-1.0, min(1.0, float(taun @ tau))))
            if turn > MAXTURN and not natural:
                raise Fail(f"turn {math.degrees(turn):.1f} degrees")
        except Fail as ex:
            ds /= 2
            if ds < dsmin:
                return pts, hitpts, f"step below {dsmin:g} at x {np.round(x, 9).tolist()}: {ex}"
            log(f"  halve to {ds:.3g}: {ex}")
            continue
        fold = bool(tau[2] * taun[2] < 0)
        for th in [h for h in todo if min(x[2], xn[2]) < h <= max(x[2], xn[2])]:
            lam = (th - x[2]) / (xn[2] - x[2])
            try:
                hx, hJ, hr, hy, hi = correct(S, x + lam * (xn - x), et, th, tolx, MAXIT * 2, loose)
                hitpts[th] = record(hx, hJ, hr, hy, taun, ds, s, hi, 0.0, False)
                todo.remove(th)
            except Fail as ex:
                log(f"  hit at t {th:.7f} failed: {ex}")
        s += float(np.linalg.norm(xn - x))
        x, tau = xn, taun
        pts.append(record(x, Jn, r1n, ym, tau, ds, s, its, turn, fold))
        if out:
            out.write(json.dumps(pts[-1]) + "\n")
            out.flush()
        if fold:
            log(f"  fold between t {pts[-2]['x'][2]:.9f} and {x[2]:.9f}, det J_3 {pts[-2]['det']:.4g} to {pts[-1]['det']:.4g}")
        if its <= 3 and turn < GROW_TURN:
            ds = min(ds * 1.5, dsmax)


# ------------------------------------------------------------------------------------------- selftest
C_PLANT = 0.5


def planted_dev(p):
    v1, v2, t = p["x"]
    return max(abs(t - C_PLANT * (v1 ** 3 - 3 * v1)), abs(v2 - 0.3 * math.sin(v1)))


def selftest(mutate=None):
    S = Surface(("planted", C_PLANT, 0.3, 1.0))
    start = [-2.0, 0.3 * math.sin(-2.0), C_PLANT * (-8 + 6.0)]
    pts, _, why = follow(S, start, +1, stop=lambda p: p["x"][0] >= 2.0, ds0=0.05, dsmax=0.1, dsmin=1e-6, seconds=60,
                         natural=mutate == "natural", loose=mutate == "looseconv", tolx=1e-13, log=lambda s: None)
    folds = sum(p["fold"] for p in pts)
    flips = sum(1 for a, b in zip(pts[:-1], pts[1:]) if a["det"] * b["det"] < 0)
    dev = max(planted_dev(p) for p in pts)
    reached = pts[-1]["x"][0] >= 2.0
    checks = [("reaches v1 = 2", reached), ("two folds", folds == 2), ("det J_3 changes sign twice", flips == 2),
              ("on the curve to 1e-8", dev < 1e-8)]
    for name, ok in checks:
        print(f"  {'ok  ' if ok else 'FAIL'} {name}")
    print(f"  planted: {len(pts)} points, folds {folds}, det flips {flips}, max deviation {dev:.2e}, ended: {why}")
    return 0 if all(ok for _, ok in checks) else 1


# ------------------------------------------------------------------------------------------- real data
def open_pool(procs):
    if procs <= 1:
        return None
    import multiprocessing as mp
    return mp.get_context("spawn").Pool(procs)


def start_out(a, name):
    from raw_out import require_raw
    os.makedirs(a.out, exist_ok=True)
    path = os.path.join(a.out, f"arc_{name}.jsonl")
    require_raw(path, allow=a.allow_unraw)
    return open(path, "a")


def arc(a):
    A0, re_, im_ = (float(c) for c in a.start.split(","))
    v = [-2 * im_, 2 * re_]
    pool = open_pool(a.procs)
    S = Surface(("edge", a.axis, a.fixed, R1), pool)
    out = start_out(a, a.name or f"{a.axis}{a.fixed}_{'e' if a.direction > 0 else 'w'}")
    pts, _, why = follow(S, [v[0], v[1], A0], a.direction, seconds=a.seconds, out=out, tolx=TOLX)
    last = pts[-1]
    print(f"arc: {len(pts)} points, {S.evals} evaluations, folds {sum(p['fold'] for p in pts)}, ended: {why}")
    print(f"  last x {last['x']} F_3 {last['F3']} det {last['det']:.4g} smin/smax {last['smin'] / last['smax']:.3g}")
    return 0


def check(a):
    A0, wf = 3.7873456, 0.24404321
    path = os.path.join(a.raw, "fu022mp_jump_width", "m3", "points_M3_r0.249_R.jsonl")
    stored = {}
    for line in open(path):
        r = json.loads(line)
        if abs(r["wf"] - wf) < 1e-9 and math.isfinite(r.get("re", float("nan"))) and math.isfinite(r.get("F3re", float("nan"))):
            stored[round(r["A"], 7)] = complex(r["F3re"], r["F3im"])
    if a.mutate == "shift":
        stored = {k: v + 1e-8 for k, v in stored.items()}
    start = stored[A0]
    pool = open_pool(a.procs)
    S = Surface(("edge", "A", wf, R1), pool)
    worst, n = 0.0, 0
    for d, sgn in (("east", 1), ("west", -1)):
        targets = sorted((k for k in stored if sgn * (k - A0) > 0), key=lambda k: sgn * k)
        end = targets[-1]
        pts, hits, why = follow(S, [-2 * start.imag, 2 * start.real, A0], sgn, hits=targets, out=start_out(a, f"check_{d}"),
                                stop=lambda p, end=end, sgn=sgn: sgn * (p["x"][2] - end) >= 0)
        for k in targets:
            h = hits.get(k)
            if h is None:
                print(f"  {d} A {k}: no point")
                worst = float("inf")
                continue
            diff = abs(complex(*h["F3"]) - stored[k])
            worst, n = max(worst, diff), n + 1
            print(f"  {d} A {k}: |F_3 - stored| {diff:.2e}")
        print(f"  {d}: {len(pts)} points, ended {why}")
    ok = worst < 1e-9 and n == 8
    print(f"check: {n} points compared, largest |F_3 - stored| {worst:.2e}: {'PASS' if ok else 'FAIL'} (bar 1e-9)")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["arc", "check"])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default=None, choices=["natural", "looseconv", "shift"])
    ap.add_argument("--out", default=None)
    ap.add_argument("--raw", default=None)
    ap.add_argument("--axis", default="A", choices=["A", "wf"])
    ap.add_argument("--fixed", type=float, default=0.20654321)
    ap.add_argument("--start", default=None, help="A,ReF3,ImF3 of a stored root (t, then F_3)")
    ap.add_argument("--direction", type=int, default=1, choices=[1, -1])
    ap.add_argument("--seconds", type=float, default=3600.0)
    ap.add_argument("--name", default=None)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--allow_unraw", action="store_true", help="outputs outside a raw-data task folder (scratch)")
    a = ap.parse_args()
    if a.selftest:
        return selftest(a.mutate)
    if not a.mode or not a.out:
        ap.error("a mode with --out, or --selftest")
    if a.mode == "arc":
        if not a.start:
            ap.error("--start")
        return arc(a)
    if not a.raw:
        ap.error("--raw")
    return check(a)


if __name__ == "__main__":
    sys.exit(main())
