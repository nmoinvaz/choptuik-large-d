#!/usr/bin/env python3
"""Pseudo-arclength continuation of the roots of S_3 along a box edge, through folds, and the signed count of the zeros
of R on the surface over a box (#1076).

At fixed xi1 the residual of the M = 3 selection has two real equations r_3 = 0 in the three real unknowns
x = (v1, v2, t): v = (-2 Im F_3, 2 Re F_3) and t = A on a horizontal edge (wf fixed) or t = wf on a vertical one. Where
the roots fold over the edge no walk in t can follow them. Here the curve r_3(x) = 0 is followed by arclength: the
tangent is the null vector of [J_3 | dr_3/dt] (2 x 3), the predictor steps along it, and the corrector is Newton on
r_3 = 0 with the constraint that the point lies on the plane through the predictor normal to the tangent. The metric
is the Euclidean one in x (v is of order 1 and t moves by 0.1 along an edge, so no further scaling). The step is
halved when the corrector needs more than 5 iterations or does not converge, the tangent turns by more than 20
degrees, the corrector's miss exceeds sheetcount's accept rule min(0.02, 0.75 ds + 3e-3), or R (the multiplier, r_1)
turns by more than 0.5 rad (argcount's dphi) between two points; it grows by 1.5 when the corrector took 3 or fewer
iterations and the turn was below 8 degrees. det J_3, the singular values of J_3, R and max |Y| are recorded at every
point. A fold is a sign change of the t component of the tangent (the curve turns back in t) and of det J_3; its
place is found by bisection on det J_3. Float64 only. J_3 and R come from argcount's residual (`_res3`) by central
differences at 1e-4 of |v|, so the corrector's solution is the root of the residual itself.

The count. The solution set {S_3 = 0} is a surface over the (A, wf) plane. Its part over a quarter of the box has as
boundary the curves of the roots over the quarter's four edges, joined at the corners. A piece is the arc of roots over
one edge from a root at one of its corners to the root where it leaves the edge's range (a bubble leaves at the same
corner it entered); a ring is a closed arc over an edge touching no corner. The pieces are found from every root at a
corner and joined into closed curves; `scan_edges` also searches every edge at interior points for rings and for roots on
no piece found (selftested; not run on the real boxes).
The surface carries the orientation of the projection where det J_3 > 0, continued across the folds, where det J_3
changes sign. A traversal has the piece of the surface on its left when eps = sign(dt/ds) c sign(det J_3) = +1 (c is +1
on the south and east edge of a quarter, where increasing t runs counterclockwise round it, and -1 on the north and
west edge), and eps has the same value at every point of a closed curve (checked, and listed). The signed number of
zeros of R on the piece over the quarter is the sum over all its boundary curves of eps times the winding of R along the
curve (the phase steps of R over 2 pi). A count is stated for a quarter only when every curve closes, every winding is an
integer to 1e-6, every R step is within 0.5 rad and eps is one sign on each curve. What the count cannot see: a closed
bubble of the surface wholly inside the quarter has no boundary curve; `interior` looks for one (below).

    python3 sheetarc.py --selftest [--mutate=natural|looseconv|noorient|nophase]
        (1) a planted curve t = c (v1^3 - 3 v1), v2 = 0.3 sin v1 with two folds: both are passed and the points lie on
        the curve to 1e-8 (natural steps in t instead of arclength, and looseconv, a corrector that stops early, exit 1)
        (2) a planted surface A = h(v1), wf = v2, R = (z - 0.5 - 0.3i)(z - 1.5 - 0.3i) in z = v1 + i v2, with its fold at
        A = -1 and one zero on each side of the fold (v1 = 0.5 where det J_3 < 0, v1 = 1.5 where det J_3 > 0): the
        signed count over the box A -1.5 to 0.5, wf 0 to 1 is +2, and over its halves cut at A = -0.6 it is +1 and +1
        (noorient drops det J_3 from eps and fails; the sign of the count over the zero with det J_3 < 0 is -1 in a chart)
        (3) a planted R that turns by more than 0.5 rad between points: the step rule halves until every step is within
        0.5 rad (nophase skips the rule and fails)
    python3 sheetarc.py arc --out=DIR --axis=A --fixed=0.20654321 --start=A,ReF3,ImF3 --direction=+1 [--seconds=3600]
                            [--name=NAME] [--procs=4] [--allow_unraw]
        one curve from a stored root of S_3; writes DIR/arc_NAME.jsonl (one record per point, fold flags, det J_3)
    python3 sheetarc.py check --raw=RAW --out=DIR [--mutate=shift] [--procs=4] [--allow_unraw]
        the R root of the row wf 0.24404321 followed from A 3.7873456 to +-0.03125 against the stored values (1e-9)
    python3 sheetarc.py loops --raw=RAW --out=DIR --quarters=SW,SE [--seeds_json=FILE] [--csv=sheetcount_box.csv]
                              [--seconds=N] [--resume | --assemble_only] [--procs=4] [--allow_unraw]
        the pieces over the edges of the quarters from every root at their corners, then the rings, the boundary curves,
        their windings and eps, and the signed count; DIR/pieces.jsonl, roots.json, loops.json. --assemble_only reads the
        stored pieces, finds no more, and lists the curves that close among the roots with two pieces, each with its own
        count. --csv replaces the rows 'surface' and 'curve<k>' of those quarters in sheetcount_box.csv (sheet 'surface':
        the quarter, with the reason a count is not stated; sheet 'curve<k>': one closed boundary curve, its signed count
        in the winding column). SEEDS holds {"i,j": [[ReF3, ImF3], ...]} for the nodes (i the A index, j the wf index).
        The command that wrote the rows of the file for SW and SE (110 pieces, the search stopped before its end):
        sheetarc.py loops --raw=RAW --out=DIR --quarters=SW,SE --assemble_only --procs=1 --csv=solver/inner_stokes/sheetcount_box.csv
    python3 sheetarc.py interior --out=DIR --quarters=SW,SE [--npoints=6] [--seconds=N] [--procs=4] [--allow_unraw]
        at up to 6 interior points of each quarter the roots from the pieces' own F_3 values and from far seeds; each
        root's lift along the line of constant A is followed both ways to the quarter's edge, where it must lie on a piece
        (1e-3 in x); a lift that closes without reaching the edge is a bubble. Exit 1 when a root lies on no piece.
        --mutate=droppieces forgets the pieces over the north edge of SW: more roots then lie on no piece
RAW is the folder holding fu022mp_jump_map, fu022mp_jump_width and fu022mp_corner_r249 of the raw-data repository.
"""
import argparse
import cmath
import csv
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
DPHI = 0.5
TOL_MAX, TOL0 = 0.02, 1e-3
ROOT_TOL = 1e-6
ON_TOL = 1e-3
C_PLANT = 0.5
PLANT_ZEROS = [(0.5, 0.3), (1.5, 0.3)]
SMUT = set()
FAR = [complex(a, b) for a in (-0.1, 0.0, 0.1) for b in (-0.7, -0.5, -0.3)]


class Fail(Exception):
    """the corrector did not converge, or the residual had no value"""


def accept_tol(jump):
    return min(TOL_MAX, 0.75 * jump + 3 * TOL0)


def F3_of(v):
    return v[0] / 2j + v[1] / 2


def v_of(F3):
    return [-2 * F3.imag, 2 * F3.real]


def hplant(v1):
    return C_PLANT * (v1 ** 3 - 3 * v1)


def AW(spec, t):
    """(A, wf) at the parameter t of a spec's edge"""
    return (t, spec[2]) if spec[1] == "A" else (spec[2], t)


def evaluate(spec, x):
    """(residual: r_1 re, im, r_3 two, max |Y| of the path); raises Fail without a value"""
    try:
        if spec[0] == "planted":
            _, c, a, scale = spec
            v1, v2, t = x
            r3 = np.array([t - c * (v1 ** 3 - 3 * v1), v2 - 0.3 * math.sin(v1)]) * scale
            return np.concatenate([[v1 - a, v2 - 0.3 * math.sin(a)], r3]), 1.0
        if spec[0] == "plant2":
            A, wf = AW(spec, x[2])
            R = 1.0 + 0j
            for a, b in PLANT_ZEROS:
                R *= complex(x[0] - a, x[1] - b)
            return np.array([R.real, R.imag, A - hplant(x[0]), wf - x[1]]), 1.0
        import argcount as AC
        A, wf = AW(spec, x[2])
        I = AC._probe_inner_np()
        AC._BOUND.clear()
        AC._BOUND.update(BOUNDS, until=time.monotonic() + BOUNDS["wall"])
        r = np.array(AC._res3(I, A, wf, np.array(x[:2]), spec[-1]), dtype=float)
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


ET = np.array([0.0, 0.0, 1.0])


def phase_step(R0, R1_):
    return cmath.phase(complex(*R1_) / complex(*R0))


def record(x, J, r1, ym, tau, ds, s, its, turn, fold, phase):
    J3 = J[2:, :2]
    sv = np.linalg.svd(J3, compute_uv=False)
    F3 = F3_of(x)
    return dict(x=[float(c) for c in x], F3=[F3.real, F3.imag], R=[float(r1[0]), float(r1[1])], det=float(np.linalg.det(J3)),
                smin=float(sv[1]), smax=float(sv[0]), tau=[float(c) for c in tau], ds=ds, s=s, its=its,
                turn=math.degrees(turn), fold=fold, ymax=ym, phase=float(phase))


def locate_fold(S, p0, p1, tolx, loose):
    """x and F_3 at the zero of det J_3 between two points of the curve, by bisection on the chord's plane"""
    x0, x1 = np.array(p0["x"]), np.array(p1["x"])
    c = (x1 - x0) / np.linalg.norm(x1 - x0)
    lo, hi, best = 0.0, 1.0, None
    for _ in range(10):
        mid = (lo + hi) / 2
        g = x0 + mid * (x1 - x0)
        try:
            xm, Jm, _, _, _ = correct(S, g, c, c @ g, tolx, MAXIT * 2, loose)
        except Fail:
            break
        best = xm
        if np.linalg.det(Jm[2:, :2]) * p0["det"] > 0:
            lo = mid
        else:
            hi = mid
    if best is None:
        return None
    F3 = F3_of(best)
    return dict(x=[float(c_) for c_ in best], F3=[F3.real, F3.imag])


def follow(S, x0, direction, stop=None, hits=(), ds0=DS0, dsmax=DSMAX, dsmin=DSMIN, seconds=3600.0, maxsteps=100000,
           natural=False, loose=False, tolx=TOLX, out=None, log=print, f3max=F3MAX, dphi=DPHI, locate=False, close=False):
    """follow the curve from x0 (a point near it) in the direction of increasing (direction +1) or decreasing t at the
    start; returns (points, hit points by t, reason). stop(record) ends the run after the point it is given; a fold
    record has 'foldpt' with the fold's place when locate; close ends the run when the curve returns to its start (the
    start is then appended as the last point)"""
    t0 = time.monotonic()
    x, J, r1, ym, its = correct(S, np.asarray(x0, float), ET, x0[2], tolx, MAXIT * 2, loose)
    tau = ET * direction if natural else tangent(J)
    if not natural and tau[2] * direction < 0:
        tau = -tau
    pts = [record(x, J, r1, ym, tau, 0.0, 0.0, its, 0.0, False, 0.0)]
    xstart = x.copy()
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
            taun = ET * direction if natural else tangent(Jn)
            if not natural and taun @ tau < 0:
                taun = -taun
            turn = math.acos(max(-1.0, min(1.0, float(taun @ tau))))
            if turn > MAXTURN and not natural:
                raise Fail(f"turn {math.degrees(turn):.1f} degrees")
            if float(np.linalg.norm(xn - xp)) > accept_tol(ds) and not natural:
                raise Fail(f"miss {np.linalg.norm(xn - xp):.3g} above the accept rule")
            ph = phase_step(pts[-1]["R"], r1n)
            if abs(ph) > dphi and "nophase" not in SMUT:
                raise Fail(f"R turns by {ph:.2f} rad")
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
                hx, hJ, hr, hy, hi = correct(S, x + lam * (xn - x), ET, th, tolx, MAXIT * 2, loose)
                hitpts[th] = record(hx, hJ, hr, hy, taun, ds, s, hi, 0.0, False, 0.0)
                todo.remove(th)
            except Fail as ex:
                log(f"  hit at t {th:.7f} failed: {ex}")
        s += float(np.linalg.norm(xn - x))
        xprev, x, tau = x, xn, taun
        pts.append(record(x, Jn, r1n, ym, tau, ds, s, its, turn, fold, ph))
        if out:
            out.write(json.dumps(pts[-1]) + "\n")
            out.flush()
        if fold:
            fp = locate_fold(S, pts[-2], pts[-1], tolx, loose) if locate else None
            if fp:
                pts[-1]["foldpt"] = fp
            log(f"  fold between t {pts[-2]['x'][2]:.9f} and {x[2]:.9f}, det J_3 {pts[-2]['det']:.4g} to {pts[-1]['det']:.4g}"
                + (f", at t {fp['x'][2]:.9f}" if fp else ""))
        if close and s > 0.05:
            u = x - xprev
            lam = min(1.0, max(0.0, float((xstart - xprev) @ u / (u @ u))))
            if float(np.linalg.norm(xprev + lam * u - xstart)) < ON_TOL:
                last = dict(pts[0])
                last.update(phase=phase_step(pts[-1]["R"], pts[0]["R"]), s=s, fold=False)
                pts.append(last)
                return pts, hitpts, "closed"
        if its <= 3 and turn < GROW_TURN:
            ds = min(ds * 1.5, dsmax)


# ------------------------------------------------------------------------------------------- the grid and its pieces
class Grid:
    """the nodes (i, j) at (As[i], wfs[j]); a horizontal segment ('h', j, i) is the edge wf = wfs[j], A in
    [As[i], As[i+1]], a vertical one ('v', i, j) the edge A = As[i], wf in [wfs[j], wfs[j+1]]; a cell (i, j) is the
    quarter [As[i], As[i+1]] x [wfs[j], wfs[j+1]]"""

    def __init__(self, As, wfs, make_spec, tolx=TOLX):
        self.As, self.wfs, self.make_spec, self.tolx = As, wfs, make_spec, tolx
        self.roots = {}
        self.pieces = []
        self.nrings = 0

    def node_AW(self, n):
        return self.As[n[0]], self.wfs[n[1]]

    def seg_info(self, seg):
        """(axis, fixed, lo, hi, lo node, hi node)"""
        k, a, b = seg
        if k == "h":
            return "A", self.wfs[a], self.As[b], self.As[b + 1], (b, a), (b + 1, a)
        return "wf", self.As[a], self.wfs[b], self.wfs[b + 1], (a, b), (a, b + 1)

    def cell_edges(self, cell):
        i, j = cell
        return {"S": (("h", j, i), 1), "N": (("h", j + 1, i), -1), "E": (("v", i + 1, j), 1), "W": (("v", i, j), -1)}

    def cell_nodes(self, cell):
        i, j = cell
        return [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]

    def incident(self, n, segs):
        return [s for s in segs if n in self.seg_info(s)[4:6]]

    def add_root(self, n, x):
        """index of the root of node n at x (a new one if no root there within ROOT_TOL)"""
        for k, r in enumerate(self.roots.setdefault(n, [])):
            if max(abs(r["x"][0] - x[0]), abs(r["x"][1] - x[1])) < ROOT_TOL:
                return k
        self.roots[n].append(dict(x=[float(x[0]), float(x[1])]))
        return len(self.roots[n]) - 1


def _polish_job(job):
    spec, v, t, tolx = job
    try:
        x, _, _, _, _ = correct(Surface(spec), np.array([v[0], v[1], t]), ET, t, tolx, MAXIT * 4)
        return [float(c) for c in x]
    except Fail:
        return None


def polish_many(pool, spec, items, tolx=TOLX):
    """the roots of r_3 = 0 at fixed t from each (v, t): distinct converged x's"""
    jobs = [(spec, v, t, tolx) for v, t in items]
    res = pool.map(_polish_job, jobs, chunksize=1) if pool is not None else list(map(_polish_job, jobs))
    out = []
    for x in res:
        if x is not None and not any(abs(x[0] - y[0]) < ROOT_TOL and abs(x[1] - y[1]) < ROOT_TOL and abs(x[2] - y[2]) < 1e-9
                                     for y in out):
            out.append(x)
    return out


def node_t(G, n, seg):
    axis, fixed, lo, hi, nlo, nhi = G.seg_info(seg)
    return lo if n == nlo else hi


def outside(lo, hi, eps=1e-12):
    return lambda p: p["s"] > 0 and not (lo - eps <= p["x"][2] <= hi + eps)


def exit_root(G, S, pts, lo, hi):
    """(x, record) of the root on the edge's end where the last point left the range, or a Fail"""
    last, prev = pts[-1], pts[-2]
    bound = lo if last["x"][2] < lo else hi
    lam = (bound - prev["x"][2]) / (last["x"][2] - prev["x"][2])
    g = np.array(prev["x"]) + lam * (np.array(last["x"]) - np.array(prev["x"]))
    xe, Je, Re, ye, _ = correct(S, g, ET, bound, G.tolx, MAXIT * 2)
    if float(np.linalg.norm(xe - g)) > 0.05:
        raise Fail("exit point far from the chord")
    return bound, record(xe, Je, Re, ye, last["tau"], 0.0, last["s"], 0, 0.0, False, phase_step(prev["R"], Re))


def trace_piece(G, seg, n, ri, pool, seconds, log=print, locate=True):
    """the piece over seg from root ri of node n into the segment"""
    axis, fixed, lo, hi, nlo, nhi = G.seg_info(seg)
    at_lo = n == nlo
    x0 = list(G.roots[n][ri]["x"]) + [lo if at_lo else hi]
    S = Surface(G.make_spec(axis, fixed), pool)
    pts, _, why = follow(S, x0, 1 if at_lo else -1, stop=outside(lo, hi), seconds=seconds, tolx=G.tolx, log=log, locate=locate)
    piece = dict(seg=seg, start=(n, ri), end=None, reason=why, pts=pts, evals=S.evals)
    if why == "stop":
        try:
            bound, rec = exit_root(G, S, pts, lo, hi)
        except Fail as ex:
            piece["reason"] = f"exit not found: {ex}"
            return piece
        en = nlo if bound == lo else nhi
        xe = rec["x"]
        pts[-1] = rec
        piece["end"] = (en, G.add_root(en, xe))
    return piece


def piece_phase(piece):
    return sum(p["phase"] for p in piece["pts"])


def piece_eps(G, piece, cell):
    """the set of eps values along the piece's stored direction, at the points where the edge's direction is clear"""
    csgn = [v[1] for v in G.cell_edges(cell).values() if v[0] == piece["seg"]][0]
    out = set()
    for p in piece["pts"]:
        if abs(p["tau"][2]) > 0.2 and p["det"] != 0:
            sg = np.sign(p["tau"][2]) * csgn
            out.add(int(sg if "noorient" in SMUT else sg * np.sign(p["det"])))
    return out


def on_piece(pieces, seg, t, v, tol=ON_TOL):
    """whether the root v at t over seg lies on a piece of the list (distance in v to the piece interpolated at t)"""
    for pc in pieces:
        if tuple(pc["seg"]) != tuple(seg):
            continue
        for p, q in zip(pc["pts"][:-1], pc["pts"][1:]):
            tp, tq = p["x"][2], q["x"][2]
            if min(tp, tq) - 1e-12 <= t <= max(tp, tq) + 1e-12 and tp != tq:
                f = (t - tp) / (tq - tp)
                w = [p["x"][k] + f * (q["x"][k] - p["x"][k]) for k in range(2)]
                if max(abs(w[0] - v[0]), abs(w[1] - v[1])) < tol:
                    return True
    return False


def far_cands(G):
    """F_3 candidates for the polish at interior points: a sample of the pieces' points and the far grid"""
    pts = [p for pc in G.pieces for p in pc["pts"]]
    step = max(1, len(pts) // 10)
    return [complex(*p["F3"]) for p in pts[::step]] + FAR


def scan_edges(G, segs, pool, log, ntv=5):
    """roots on the edges at interior t that lie on no piece found; each is followed both ways: a ring is a piece of its
    own, an exit at a corner adds that corner's root (the caller runs the discovery again); returns the corner roots added"""
    added = 0
    cands = far_cands(G)
    for seg in segs:
        axis, fixed, lo, hi, nlo, nhi = G.seg_info(seg)
        spec = G.make_spec(axis, fixed)
        for k in range(1, ntv + 1):
            t = lo + (hi - lo) * k / (ntv + 1)
            roots = polish_many(pool, spec, [(v_of(F), t) for F in cands], G.tolx)
            new = [x for x in roots if not on_piece(G.pieces, seg, t, x)]
            log(f"scan {seg} t {t:.7f}: {len(roots)} roots from {len(cands)} seeds, {len(new)} on no piece")
            for x in new:
                if on_piece(G.pieces, seg, t, x):
                    continue
                S = Surface(spec, pool)
                for d in (1, -1):
                    pts, _, why = follow(S, x, d, stop=outside(lo, hi), tolx=G.tolx, log=log, locate=True, close=True)
                    if why == "closed":
                        G.nrings += 1
                        rid = ("ring", G.nrings)
                        G.pieces.append(dict(seg=seg, start=rid, end=rid, reason="closed", pts=pts, evals=S.evals))
                        log(f"  ring {G.nrings} on {seg} through t {t:.7f}: {len(pts)} points, folds {sum(p['fold'] for p in pts)}")
                        break
                    if why == "stop":
                        try:
                            bound, rec = exit_root(G, S, pts, lo, hi)
                        except Fail as ex:
                            log(f"  exit of a stray root not found: {ex}")
                            continue
                        en = nlo if bound == lo else nhi
                        before = len(G.roots.get(en, []))
                        G.add_root(en, rec["x"])
                        added += len(G.roots[en]) - before
                        log(f"  stray root on {seg} at t {t:.7f} leaves at node {en}: {'new root' if added else 'known root'}")
                    else:
                        G.pieces.append(dict(seg=seg, start=("stray", t), end=None, reason=why, pts=pts, evals=S.evals))
                        log(f"  stray root on {seg} at t {t:.7f} not resolved: {why}")
    return added


def discover(G, segs, pool, seconds, log=print, locate=True, tracefile=None, saved=None):
    """pieces from every root at the corners of segs, joining new roots found at their ends"""
    done = set()
    for pc in G.pieces:
        if pc["start"][0] != "ring" and pc["start"][0] != "stray":
            done.add((pc["start"][0], pc["start"][1], pc["seg"]))
            if pc["end"]:
                done.add((pc["end"][0], pc["end"][1], pc["seg"]))
    npieces = len(G.pieces)
    while True:
        queue = [(n, ri, seg) for n in sorted({m for s in segs for m in G.seg_info(s)[4:6]})
                 for ri in range(len(G.roots.get(n, []))) for seg in G.incident(n, segs) if (n, ri, seg) not in done]
        if not queue:
            return
        n, ri, seg = queue[0]
        done.add((n, ri, seg))
        piece = trace_piece(G, seg, n, ri, pool, seconds, log, locate)
        G.pieces.append(piece)
        npieces += 1
        if piece["end"]:
            done.add((piece["end"][0], piece["end"][1], seg))
        k = piece["pts"]
        log(f"piece {npieces} seg {seg} from node {n} root {ri}: {len(k)} points, folds {sum(p['fold'] for p in k)}, "
            f"end {piece['end']}, {piece['reason']}")
        if tracefile:
            tracefile.write(json.dumps(dict(seg=seg, start=piece["start"], end=piece["end"], reason=piece["reason"],
                                            pts=k)) + "\n")
            tracefile.flush()
        if saved:
            saved()


def assemble(G, cell, partial=False):
    """(curves, reasons): the closed boundary curves of a cell as dicts (pieces in order with direction, winding, eps set,
    fold count), and the reasons the boundary is not known (unresolved pieces, a corner root without two pieces);
    partial gives the curves that close among the roots with two pieces even when others do not"""
    segs = {v[0] for v in G.cell_edges(cell).values()}
    allp = [p for p in G.pieces if tuple(p["seg"]) in segs]
    unres = [f"{p['seg']} from {p['start']}: {p['reason']}" for p in allp if p["end"] is None]
    if unres and not partial:
        return [], unres
    allp = [p for p in allp if p["end"] is not None]
    uniq = {}
    for p in allp:
        key = (tuple(p["seg"]), tuple(sorted([str(p["start"]), str(p["end"])])))
        uniq.setdefault(key, p)
    pcs = list(uniq.values())
    curves = []

    def curve(seq, closed):
        raw = sum(piece_phase(p) * (1 if f else -1) for p, f in seq)
        eps = set()
        for p, f in seq:
            eps |= {e if f else -e for e in piece_eps(G, p, cell)}
        return dict(pieces=[(list(p["seg"]), p["start"], p["end"], f) for p, f in seq], raw=raw / (2 * math.pi),
                    eps=sorted(eps), folds=sum(sum(q["fold"] for q in p["pts"]) for p, _ in seq), closed=closed,
                    points=sum(len(p["pts"]) for p, _ in seq),
                    maxphase=max(abs(q["phase"]) for p, _ in seq for q in p["pts"]),
                    dets=sorted({int(np.sign(q["det"])) for p, _ in seq for q in p["pts"] if q["det"] != 0}))
    for p in [p for p in pcs if p["start"][0] == "ring"]:
        curves.append(curve([(p, True)], True))
    pcs = [p for p in pcs if p["start"][0] != "ring"]
    inc = {}
    for k, p in enumerate(pcs):
        inc.setdefault(tuple(p["start"]), []).append(k)
        inc.setdefault(tuple(p["end"]), []).append(k)
    verts = [(n, i) for n in G.cell_nodes(cell) for i in range(len(G.roots.get(n, [])))]
    bad = [v for v in verts if len(inc.get(v, [])) != 2]
    why = [f"root {v} has {len(inc.get(v, []))} pieces on the cell's edges, not 2" for v in bad]
    if bad and not partial:
        return curves, why
    used = set()
    for v0 in verts:
        if v0 in bad or inc[v0][0] in used:
            continue
        k = inc[v0][0]
        seq, v, open_ = [], v0, False
        while k not in used:
            used.add(k)
            p = pcs[k]
            fwd = tuple(p["start"]) == v
            seq.append((p, fwd))
            v = tuple(p["end"]) if fwd else tuple(p["start"])
            if v in bad:
                open_ = True
                break
            k = [kk for kk in inc[v] if kk != k][0]
        if not open_:
            curves.append(curve(seq, v == v0))
    return curves, why + unres


def curve_count(c):
    """(signed zeros on the piece this curve bounds, reason none is stated)"""
    if not c["closed"]:
        return None, "the curve does not close"
    if len(c["eps"]) != 1:
        return None, f"eps is not one sign along the curve: {c['eps']}"
    if abs(c["raw"] - round(c["raw"])) > 1e-6:
        return None, f"winding {c['raw']:.6f} is not an integer"
    if c["maxphase"] > DPHI + 1e-9:
        return None, f"R step {c['maxphase']:.3f} above {DPHI}"
    return c["eps"][0] * round(c["raw"]), None


def cell_count(curves):
    """(signed count, reason it is not stated)"""
    tot = 0
    for c in curves:
        if not c["closed"]:
            return None, "a curve does not close"
        if len(c["eps"]) != 1:
            return None, f"eps is not one sign along a curve: {c['eps']}"
        w = c["raw"]
        if abs(w - round(w)) > 1e-6:
            return None, f"winding {w:.6f} is not an integer"
        if c["maxphase"] > DPHI + 1e-9:
            return None, f"R step {c['maxphase']:.3f} above {DPHI}"
        tot += c["eps"][0] * round(w)
    return int(tot), None


def cell_result(G, cell, partial=False):
    curves, unres = assemble(G, cell, partial)
    cnt, why = (None, "; ".join(unres)) if unres else cell_count(curves)
    return cnt, why, curves


def describe(c):
    return (f"{len(c['pieces'])} pieces, {c['points']} points, folds {c['folds']}, det J_3 signs {c['dets']}, eps {c['eps']}, "
            f"winding {c['raw']:.9f}, closed {c['closed']}, largest R step {c['maxphase']:.3f}")


# ------------------------------------------------------------------------------------------- selftest
def planted_dev(p):
    v1, v2, t = p["x"]
    return max(abs(t - C_PLANT * (v1 ** 3 - 3 * v1)), abs(v2 - 0.3 * math.sin(v1)))


def selftest_curve(mutate=None):
    S = Surface(("planted", C_PLANT, 5.0, 1.0))
    start = [-2.0, 0.3 * math.sin(-2.0), C_PLANT * (-8 + 6.0)]
    pts, _, why = follow(S, start, +1, stop=lambda p: p["x"][0] >= 2.0, ds0=0.05, dsmax=0.1, dsmin=1e-6, seconds=60,
                         natural=mutate == "natural", loose=mutate == "looseconv", tolx=1e-13, log=lambda s: None)
    folds = sum(p["fold"] for p in pts)
    flips = sum(1 for a, b in zip(pts[:-1], pts[1:]) if a["det"] * b["det"] < 0)
    dev = max(planted_dev(p) for p in pts)
    checks = [("reaches v1 = 2", pts[-1]["x"][0] >= 2.0), ("two folds", folds == 2), ("det J_3 changes sign twice", flips == 2),
              ("on the curve to 1e-8", dev < 1e-8)]
    for name, ok in checks:
        print(f"  {'ok  ' if ok else 'FAIL'} {name}")
    print(f"  planted curve: {len(pts)} points, folds {folds}, det flips {flips}, max deviation {dev:.2e}, ended: {why}")
    return all(ok for _, ok in checks)


def planted_count(As, wfs, cell):
    G = Grid(As, wfs, lambda axis, fixed: ("plant2", axis, fixed), tolx=1e-13)
    segs = sorted({v[0] for v in G.cell_edges(cell).values()})
    for n in G.cell_nodes(cell):
        seg = G.incident(n, segs)[0]
        for x in polish_many(None, G.make_spec(G.seg_info(seg)[0], G.seg_info(seg)[1]),
                             [([v1, G.node_AW(n)[1]], node_t(G, n, seg)) for v1 in np.linspace(-3, 3, 41)], 1e-13):
            G.add_root(n, x)
    discover(G, segs, None, 60, lambda s: None)
    scan_edges(G, segs, None, lambda s: None)
    discover(G, segs, None, 60, lambda s: None)
    return G, cell_result(G, cell)


def selftest_surface():
    ok = True
    for name, As, cell, want in [("whole box A -1.5 .. 0.5", [-1.5, 0.5], (0, 0), 2),
                                 ("left half A -1.5 .. -0.6", [-1.5, -0.6, 0.5], (0, 0), 1),
                                 ("right half A -0.6 .. 0.5", [-1.5, -0.6, 0.5], (1, 0), 1)]:
        G, (cnt, why, curves) = planted_count(As, [0.0, 1.0], cell)
        good = cnt == want
        ok &= good
        print(f"  {'ok  ' if good else 'FAIL'} {name}: signed count {cnt} (planted {want}), {len(curves)} curves, folds "
              f"{[c['folds'] for c in curves]}, det J_3 signs {[c['dets'] for c in curves]}, eps {[c['eps'] for c in curves]}, "
              f"windings {[round(c['raw'], 6) for c in curves]}" + (f", not stated: {why}" if why else ""))
    return ok


def selftest_phase():
    global PLANT_ZEROS
    old = PLANT_ZEROS
    PLANT_ZEROS = [(0.5, 0.3)] * 4
    try:
        S = Surface(("plant2", "A", 0.5))
        pts, _, why = follow(S, [-1.7, 0.5, hplant(-1.7)], +1, stop=lambda p: p["x"][0] > 0.9, ds0=0.5, dsmax=0.5, dsmin=1e-6,
                             seconds=30, tolx=1e-13, log=lambda s: None)
        mx = max(abs(p["phase"]) for p in pts)
    finally:
        PLANT_ZEROS = old
    ok = mx <= DPHI and why == "stop"
    print(f"  {'ok  ' if ok else 'FAIL'} R step rule: largest planted R step {mx:.3f} rad over {len(pts)} points (bar {DPHI}), ended: {why}")
    return ok


def selftest(mutate=None):
    if mutate:
        SMUT.add(mutate)
    ok = selftest_curve(mutate if mutate in ("natural", "looseconv") else None)
    ok &= selftest_surface()
    ok &= selftest_phase()
    print("selftest" + (f" --mutate={mutate}" if mutate else "") + ": " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


# ------------------------------------------------------------------------------------------- real data
def open_pool(procs):
    if procs <= 1:
        return None
    import multiprocessing as mp
    return mp.get_context("spawn").Pool(procs)


def start_out(a, name, mode="a"):
    from raw_out import require_raw
    os.makedirs(a.out, exist_ok=True)
    path = os.path.join(a.out, name)
    require_raw(path, allow=a.allow_unraw)
    return open(path, mode)


def arc(a):
    A0, re_, im_ = (float(c) for c in a.start.split(","))
    pool = open_pool(a.procs)
    S = Surface(("edge", a.axis, a.fixed, R1), pool)
    out = start_out(a, f"arc_{a.name or a.axis + str(a.fixed) + ('_e' if a.direction > 0 else '_w')}.jsonl")
    pts, _, why = follow(S, v_of(complex(re_, im_)) + [A0], a.direction, seconds=a.seconds, out=out, tolx=TOLX, locate=True)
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
        pts, hits, why = follow(S, v_of(start) + [A0], sgn, hits=targets, out=start_out(a, f"arc_check_{d}.jsonl"),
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


NODE_A = [3.6623456, 3.7873456, 3.9123456]
NODE_WF = [0.20654321, 0.25654321, 0.30654321]
CELLS = dict(SW=(0, 0), SE=(1, 0), NW=(0, 1), NE=(1, 1))


def real_grid():
    return Grid(NODE_A, NODE_WF, lambda axis, fixed: ("edge", axis, fixed, R1))


def node_seeds(raw, extra):
    """F_3 values stored in the raw caches at the nodes, by node, then the extra ones"""
    out = {}
    for name, f in (("fu022mp_jump_map", "points_M3_r0.249_L.jsonl"), ("fu022mp_jump_map", "points_M3_r0.249_R.jsonl"),
                    ("fu022mp_jump_map", "points_M3_r0.249_std.jsonl"), ("fu022mp_jump_width", "points_M3_r0.249_L.jsonl"),
                    ("fu022mp_jump_width", "points_M3_r0.249_R.jsonl"), ("fu022mp_corner_r249", "points_M3_r0.249.jsonl")):
        path = os.path.join(raw, name, "m3", f)
        if not os.path.exists(path):
            continue
        for line in open(path):
            r = json.loads(line) if line.strip() else {}
            if not (math.isfinite(r.get("F3re", float("nan"))) and r.get("r1") == R1):
                continue
            for i, A in enumerate(NODE_A):
                for j, wf in enumerate(NODE_WF):
                    if abs(r["A"] - A) < 1e-6 and abs(r["wf"] - wf) < 1e-6:
                        out.setdefault((i, j), []).append(complex(r["F3re"], r["F3im"]))
    for n, vals in extra.items():
        out.setdefault(n, []).extend(vals)
    return out


def dedupe_c(vals, tol=0.01):
    out = []
    for v in vals:
        if not any(abs(v - w) < tol for w in out):
            out.append(v)
    return out


def load_state(a, G):
    rp = os.path.join(a.out, "roots.json")
    pp = os.path.join(a.out, "pieces.jsonl")
    if not (os.path.exists(rp) and os.path.exists(pp)):
        return
    G.roots = {tuple(int(c) for c in k.split(",")): v for k, v in json.load(open(rp)).items()}
    for line in open(pp):
        d = json.loads(line)
        d["seg"] = tuple(d["seg"])
        fix = lambda e: None if e is None else ((e[0], e[1]) if e[0] in ("ring", "stray") else (tuple(e[0]), e[1]))
        d["start"], d["end"] = fix(d["start"]), fix(d["end"])
        G.pieces.append(d)
    G.nrings = sum(1 for p in G.pieces if p["start"][0] == "ring")
    print(f"resumed: {len(G.pieces)} pieces, {sum(len(v) for v in G.roots.values())} roots", flush=True)


def curve_roots(G, c):
    """the corner roots a curve passes, as 'A_i,wf_j:F_3 re,im'"""
    out = []
    for _, st, en, fwd in c["pieces"]:
        n, ri = st if fwd else en
        r = G.roots[tuple(n)][ri]
        F = F3_of(r["x"])
        out.append(f"{n[0]}{n[1]}#{ri}({F.real:.4f}{F.imag:+.4f}i)")
    return " ".join(out)


def csv_rows(G, res):
    """one row 'surface' per quarter (the boundary known or not, the sum of the stated counts) and one row per closed
    curve: sheet 'curve<k>', winding = its signed count, zeros = what it is"""
    rows = []
    for q, d in res.items():
        stated = [c for c in d["curves"] if c["count"] is not None]
        rows.append([q, "surface", "resolved" if d["count"] is not None else "unresolved", d["why"] or "",
                     "" if d["count"] is None else d["count"],
                     f"{len(d['curves'])} boundary curves, {len(stated)} closed with a stated count, their sum {sum(c['count'] for c in stated):+d}"])
        for k, c in enumerate(d["curves"]):
            rows.append([q, f"curve{k}", "resolved" if c["count"] is not None else "unresolved", c["why"] or "",
                         "" if c["count"] is None else c["count"],
                         f"eps {c['eps']} winding {c['raw']:.6f} folds {c['folds']} det J_3 signs {c['dets']} "
                         f"{len(c['pieces'])} pieces; corner roots {curve_roots(G, c)}"])
    return rows


def write_csv(path, rows):
    old = list(csv.reader(open(path))) if os.path.exists(path) else []
    head = old[0] if old else ["cell", "sheet", "status", "broken_edge", "winding", "zeros"]
    keep = [r for r in old[1:] if not (r[1] == "surface" or r[1].startswith("curve")) or r[0] not in {x[0] for x in rows}]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(head)
        w.writerows(keep + rows)


def loops(a):
    qs = a.quarters.split(",")
    cells = [CELLS[q] for q in qs]
    G = real_grid()
    segs = sorted({v[0] for c in cells for v in G.cell_edges(c).values()})
    nodes = sorted({m for s in segs for m in G.seg_info(s)[4:6]})
    pool = open_pool(a.procs)
    os.makedirs(a.out, exist_ok=True)
    log = lambda s: print(s, flush=True)

    def saved():
        json.dump({f"{n[0]},{n[1]}": r for n, r in G.roots.items()}, open(os.path.join(a.out, "roots.json"), "w"))
    if a.resume or a.assemble_only:
        load_state(a, G)
    tf = start_out(a, "pieces.jsonl", "a" if a.resume or a.assemble_only else "w")
    if not G.roots:
        extra = {}
        if a.seeds_json:
            for k, vals in json.load(open(a.seeds_json)).items():
                i, j = (int(c) for c in k.split(","))
                extra[(i, j)] = [complex(*v) for v in vals]
        seeds = node_seeds(a.raw, extra)
        for n in nodes:
            seg = G.incident(n, segs)[0]
            cand = dedupe_c(seeds.get(n, []), 1e-3)
            cand = dedupe_c(cand + [F + d for F in cand for d in (0.05, -0.05, 0.05j, -0.05j)] + FAR, 1e-3)
            spec = G.make_spec(G.seg_info(seg)[0], G.seg_info(seg)[1])
            for x in polish_many(pool, spec, [(v_of(F), node_t(G, n, seg)) for F in cand], G.tolx):
                G.add_root(n, x)
            log(f"node {n} (A {NODE_A[n[0]]}, wf {NODE_WF[n[1]]}): {len(G.roots.get(n, []))} roots from {len(cand)} seeds: "
                f"{[(round(F3_of(r['x']).real, 6), round(F3_of(r['x']).imag, 6)) for r in G.roots.get(n, [])]}")
        saved()
    for rnd in range(0 if a.assemble_only else 3):
        discover(G, segs, pool, a.seconds, log=log, tracefile=tf, saved=saved)
        log(f"edge scan, round {rnd + 1}")
        if not scan_edges(G, segs, pool, log):
            break
        saved()
    res = {}
    for q, c in zip(qs, cells):
        cnt, why, curves = cell_result(G, c, a.assemble_only)
        for cv in curves:
            cv["count"], cv["why"] = curve_count(cv)
        res[q] = dict(count=cnt, why=why, curves=curves)
        nc = sum(cv["count"] is not None for cv in curves)
        log(f"{q}: {len(curves)} boundary curves, {nc} closed with a stated count, sum {sum(cv['count'] or 0 for cv in curves)}; "
            f"whole-quarter count {cnt}" + (f" (not stated: {why[:300]})" if why else ""))
        for cv in curves:
            log(f"   curve count {cv['count']}: " + describe(cv) + (f" [{cv['why']}]" if cv["why"] else ""))
    for pc in [] if a.assemble_only else G.pieces:
        if pc["start"][0] == "stray":
            tf.write(json.dumps(dict(seg=pc["seg"], start=pc["start"], end=None, reason=pc["reason"], pts=pc["pts"])) + "\n")
        elif pc["start"][0] == "ring":
            tf.write(json.dumps(dict(seg=pc["seg"], start=pc["start"], end=pc["end"], reason=pc["reason"], pts=pc["pts"])) + "\n")
    folds = [dict(seg=pc["seg"], start=pc["start"], end=pc["end"], t=p["foldpt"]["x"][2] if "foldpt" in p else None,
                  F3=p["foldpt"]["F3"] if "foldpt" in p else None)
             for pc in G.pieces for p in pc["pts"] if p["fold"]]
    json.dump(dict(roots={f"{n[0]},{n[1]}": r for n, r in G.roots.items()}, cells=res, folds=folds,
                   pieces=[dict(seg=p["seg"], start=p["start"], end=p["end"], reason=p["reason"], points=len(p["pts"]),
                                folds=sum(q["fold"] for q in p["pts"]), phase=piece_phase(p) / (2 * math.pi),
                                dets=sorted({int(np.sign(q["det"])) for q in p["pts"] if q["det"] != 0})) for p in G.pieces]),
              open(os.path.join(a.out, "loops.json"), "w"), default=str, indent=1)
    if a.csv:
        write_csv(a.csv, csv_rows(G, res))
    return 0


def interior(a):
    qs = a.quarters.split(",")
    G = real_grid()
    G.nrings = 0
    for line in open(os.path.join(a.out, "pieces.jsonl")):
        d = json.loads(line)
        d["seg"] = tuple(d["seg"])
        G.pieces.append(d)
    if a.mutate == "droppieces":
        G.pieces = [p for p in G.pieces if p["seg"] != ("h", 1, 0)]
    pool = open_pool(a.procs)
    cands = far_cands(G)
    rep, bad = [], 0
    for q in qs:
        i, j = CELLS[q]
        (A0, A1), (w0, w1) = (NODE_A[i], NODE_A[i + 1]), (NODE_WF[j], NODE_WF[j + 1])
        for fa, fw in [(fa, fw) for fa in (0.25, 0.5, 0.75) for fw in (0.3, 0.7)][:a.npoints]:
            A, wf = A0 + fa * (A1 - A0), w0 + fw * (w1 - w0)
            roots = polish_many(pool, ("edge", "wf", A, R1), [(v_of(F), wf) for F in cands], TOLX)
            ent = dict(quarter=q, A=A, wf=wf, roots=[])
            for x in roots:
                S = Surface(("edge", "wf", A, R1), pool)
                exits = []
                for d in (1, -1):
                    pts, _, why = follow(S, x, d, stop=outside(w0, w1), tolx=TOLX, log=lambda s: None, close=True,
                                         seconds=a.seconds)
                    if why == "stop":
                        try:
                            bound, rec = exit_root(G, S, pts, w0, w1)
                        except Fail as ex:
                            exits.append(dict(why=f"exit not found: {ex}"))
                            continue
                        seg = ("h", j, i) if bound == w0 else ("h", j + 1, i)
                        exits.append(dict(why="edge", wf=bound, on_piece=on_piece(G.pieces, seg, A, rec["x"][:2]),
                                          F3=rec["F3"]))
                    else:
                        exits.append(dict(why=why))
                    if why == "closed":
                        break
                ok = all(e["why"] == "edge" and e["on_piece"] for e in exits)
                bad += not ok
                ent["roots"].append(dict(x=x, F3=[F3_of(x).real, F3_of(x).imag], det=None, exits=exits, ok=ok))
                print(f"{q} ({A:.7f}, {wf:.8f}) root F_3 {F3_of(x):.6f}: " + ", ".join(
                    e["why"] + (f" wf {e['wf']:.8f} on piece {e['on_piece']}" if e["why"] == "edge" else "") for e in exits)
                    + f": {'ok' if ok else 'NOT ON A PIECE'}", flush=True)
            rep.append(ent)
            print(f"{q} ({A:.7f}, {wf:.8f}): {len(roots)} roots from {len(cands)} seeds", flush=True)
    json.dump(rep, open(os.path.join(a.out, "interior.json"), "w"), indent=1)
    print(f"interior: {len(rep)} points, {sum(len(e['roots']) for e in rep)} roots, {bad} not on a listed piece")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", nargs="?", choices=["arc", "check", "loops", "interior"])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default=None, choices=["natural", "looseconv", "shift", "noorient", "nophase", "droppieces"])
    ap.add_argument("--out", default=None)
    ap.add_argument("--raw", default=None)
    ap.add_argument("--axis", default="A", choices=["A", "wf"])
    ap.add_argument("--fixed", type=float, default=0.20654321)
    ap.add_argument("--start", default=None, help="A,ReF3,ImF3 of a stored root (t, then F_3)")
    ap.add_argument("--direction", type=int, default=1, choices=[1, -1])
    ap.add_argument("--seconds", type=float, default=3600.0)
    ap.add_argument("--name", default=None)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--quarters", default="SW,SE")
    ap.add_argument("--seeds_json", default=None, help='{"i,j": [[ReF3, ImF3], ...]} extra seeds at the nodes')
    ap.add_argument("--csv", default=None)
    ap.add_argument("--npoints", type=int, default=6, help="interior: the first N of the 6 points per quarter")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--assemble_only", action="store_true", help="loops: read the stored pieces, find no more, list the closed curves")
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
    if a.mode == "interior":
        return interior(a)
    if not a.raw:
        ap.error("--raw")
    return check(a) if a.mode == "check" else loops(a)


if __name__ == "__main__":
    sys.exit(main())
