#!/usr/bin/env python3
"""Continuation in D toward D = 3 at two tau resolutions per point, moving up in M as needed (notes/HIGH_M.md).

    cd hp && python3 -u lowD_highM.py --start_w STATE_W.npz --start_n STATE_N.npz [--Ms 128,160,192,256,320,384]
        [--dD 0.05] [--D_end 3.0] [--min_step 0.005] [--diff_max 1e-8] [--hours 10] [--point_hours 3] [--auto_nodes]
        [--tag lowDhm] [--out data/lowD_highM/pilot.jsonl] [--points data/lowD_highM/pilot_points.jsonl]

The two start states are converged at the same D and nodes, at the working resolution M_w and the next one M_n
(consecutive in --Ms). At each new D (a grid of --dD below the start, D_end excluded):
  0. after the first move up, the previous working resolution M_c is kept as a helper: solved first from its own
     predictor (cheap), its solution resampled to M_w is a start for M_w (a predictor's first Newton step is large,
     |dz| ~ 3 at |F| ~ 3e-2, and at M = 128 it went astray in the weak directions; lifted starts converge in 3-5
     calls); its Delta is recorded with the pair (Delta_c, diff_c);
  1. M_w: predictor = Lagrange (cubic) through the last <= 4 converged states at M_w, or the lifted helper solution if
     its |F| is smaller, or the last converged state itself (every solve has it as a start; when no start has a finite
     |F| on the reused plan, the plan is taken from that state at the new D and the starts are read again on it);
     Newton (lowD_dd.solve_point: the f64-Jacobian Newton, Solver.newton_mixed, in block storage above M = 128) on the
     plan of the last converged state at M_w;
  2. M_n: plan from the predictor through the last <= 4 states at M_n; start from the better (smaller |F|) of that
     predictor (with 2 or more states) and the M_w solution just found, resampled to M_n;
  2a. if the best start of M_w or M_n is a lift (a solution resampled to this M), or has |F| above --two_pass_above
     (1e-3) on the reused plan, that plan does not fit
     it (on a lean plan the start's |F| is mostly Taylor error, and Newton went astray in the weak directions at
     D 3.25, M 160 from 3.5e-3): two passes as in a move up (4), from the start whose |F| is smallest on its own plan;
  3. the value is Delta(M_n), its error estimate |Delta(M_n) - Delta(M_w)| (an estimator: the change from the next
     resolution, not a bound);
  4. if that difference exceeds --diff_max, or a log-linear fit of the last 3 differences in D projects it above
     --diff_max two points ahead while it is already above --diff_max / --near_factor (20), the resolution moves up (M_w <- M_n, M_n <- the next in --Ms): the new M_n is solved
     at this D from the new M_w's solution resampled, in two passes (pass 1 on the resampled state's own plan to
     |F| <= 1e-14, state <tag>_p1_*; pass 2 on the plan of the pass-1 state, 2-4 times fewer steps), and the point is
     recorded again with the new pair;
  5. --auto_nodes: if the M_n solution's centre or horizon series tail (lowD_dd.tails) exceeds --tail_max (1e-30),
     the nodes change as in lowD_dd.py (a new first node at half the first; a node 0.1 further out while the last is
     below 0.85, then one halfway between the last and the horizon), all resolutions are re-noded (driver.renode)
     and re-solved at this D under a new tag, and the up to 3 earlier states at each resolution are re-noded (not
     re-solved) so that the predictors keep their cubic. The
     nodes also change when a series tail of the next point's M_n start (the M_w solution resampled to M_n) is above
     --lift_tail_max (1e-20): the centre tail of that start grows far faster than the solutions' as D falls (D 3.3:
     4e-8; D 3.25: 1e-2, and Newton went astray from that start). Every pair record has tails_ok: all four series
     tails (centre and horizon, M_w and M_n) at most --tail_max (1e-33 from D 3.1 on); a pair without it is followed
     by the re-noded one at the same D.
  6. --kc / --ks: new series orders (kc 100 -> 60, ks 250 -> 150 after D 3.125: the f64 Jacobian's centre-series
     tangents overflow the f64 range at kc 100 near D 3.15 for M >= 384); at the next start the last point is re-solved
     at every resolution and the same nodes under a new tag (_kc60_ks150), and the pair records the change of Delta.
The plans come from converged states or predictors through them: a state resampled to a larger M needs 3.5-4 times
more Taylor steps (its new top harmonics are aliasing products that the tau-derivative amplifies), and a coarser plan
blows up on it. A start whose residual on the given plan is not finite or above 1 gets its own plan instead.
A failed solve (the helper's included) inserts the midpoint between the last converged D and the target (halving the
step); with --helper_fallback a failed helper does not fail the point: M_w then starts from its own predictor and is
solved in two passes as in 2a, and the pair record says so (helper_fallback); a solve gives up after two steps in a
row with line-search factors <= --stop_lam (1/8: Newton wandering in the
weak directions from a predictor too far off, as at D 3.15 from |F| 0.7), and after --stall (3) accepted steps that
together do not bring max |F| below --stall_factor (1/2) of its value before them (a stall: at D 3.04315, M 320, |F| sat
at 1.4e-2 over steps at line-search factors 1/2 and 1/4, which the line search accepts; #925), and stops at the residual
floor (|F| below --accept and falling by less than --floor_ratio in a step).
The sonic valley (notes/LOW_D.md 17): near D 3.043 min over tau of c - x, where the p equation is singular, has a valley
at x ~ 0.0143 whose floor, the gap min c - x, closes linearly as D falls, and the x integration through it is stiff
like 1 / (c - x). A plan made for one gap then blows up at a smaller one on the starts, the last state's too.
--sonic_refine R reads the starts again on the reused plan with the steps of the segments near x = c split R (then
R^2, ..., --sonic_levels) times when a start's |F| is nan on it; a start finite on such a plan is solved in two passes
on its own plan (the split plan is a gate: its truncation error would floor Newton); --sonic_stop records the valley's
gap for each M_n solution (at the start also for the last 4 M_n states of the history) and stops before a target at
or below the D where the line through the last 3 or 4 gaps reaches 0.
Stop rules (each recorded with its reason): the largest M in --Ms cannot keep the difference below --diff_max; a
point fails with the step below --min_step; the projected time of the next point (the last point's solves or its
running time, the larger) exceeds --point_hours; --hours of wall time in all, counted across restarts, or the next
point would end after them.
Restarts: every Newton step is checkpointed and every converged solve saved (lowD_dd.solve_point); the progress file
<out>.progress.json holds the continuation state, including a pending move up or re-noding; rerun the same command
with --resume to continue from the last converged point (a converged (D, M) is not solved again, a pair is not
recorded twice). A run that stopped on one of its rules keeps the stop in the progress file, and a rerun with wider
limits exits at once; lowD_highM_leg.py continues it from its last point (T82, 2026-10-31).
Records: one per solve in --points (lowD_dd.solve_point's record: Delta hi/lo, |F|, iterations, seconds per
iteration, steps, tails, sensitivities, harmonics, peak RSS), one per point and resolution pair in --out (D, M_w,
M_n, both Deltas, the difference, |F|, iterations, seconds, tails, the decision). States:
<--states>/<tag>_D<D>_M<M>.npz (default hp/data/lowD_states). --out, --points and --states must be in a raw-data
folder (raw_out.py; --allow_unraw writes anyway).
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("DSS_SOLVER_DIR", os.path.normpath(os.path.join(HERE, "..", "solver")))
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

import lowD_dd  # noqa: E402
import sonic_valley  # noqa: E402
from hpkernel.driver import load, make_solver, predict, renode, resample_z, save  # noqa: E402
from raw_out import FLAG, HELP, require_raw  # noqa: E402

STATES = os.path.join(HERE, "data", "lowD_states")


def find_record(path, D, M, nodes, fmax=1e-24):
    """the last converged record of (D, M) on these nodes in a lowD_dd.solve_point jsonl (also after a resumed run,
    where solve_point skips a converged (D, M) without writing a record), with |F| at most fmax (the run's --accept,
    never below 1e-24)"""
    out = None
    if os.path.exists(path):
        for ln in open(path):
            if ln.strip():
                r = json.loads(ln)
                if (r.get("converged") and r["F"] <= fmax and abs(r["D"] - D) < 1e-9 and r["M"] == M
                        and list(r["nodes"]) == list(nodes)):
                    out = r
    return out


def projected_diff(pairs, D_next2):
    """log-linear extrapolation in D of |difference| from the last 3 points at the current resolution pair"""
    if len(pairs) < 3:
        return None
    Ds = np.array([p[0] for p in pairs[-3:]])
    ds = np.array([max(abs(p[1]), 1e-300) for p in pairs[-3:]])
    a, b = np.polyfit(Ds, np.log(ds), 1)
    return float(np.exp(a * D_next2 + b))


def main():
    global STATES
    ap = argparse.ArgumentParser()
    ap.add_argument("--start_w", required=True)
    ap.add_argument("--start_n", required=True)
    ap.add_argument("--Ms", default="128,160,192,256,320,384")
    ap.add_argument("--dD", type=float, default=0.05)
    ap.add_argument("--D_end", type=float, default=3.0)
    ap.add_argument("--min_step", type=float, default=0.005)
    ap.add_argument("--diff_max", type=float, default=1e-8)
    ap.add_argument("--hours", type=float, default=10.0)
    ap.add_argument("--point_hours", type=float, default=3.0)
    ap.add_argument("--auto_nodes", action="store_true")
    ap.add_argument("--tail_max", type=float, default=1e-30)
    ap.add_argument("--tag", default="lowDhm")
    ap.add_argument("--out", default=os.path.join(HERE, "data", "lowD_highM", "pilot.jsonl"))
    ap.add_argument("--points", default=os.path.join(HERE, "data", "lowD_highM", "pilot_points.jsonl"))
    ap.add_argument("--states", default=STATES, help="directory of the solved states (and of earlier ones a resume "
                    "looks for)")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--tol", type=float, default=1e-28)
    ap.add_argument("--accept", type=float, default=1e-27)
    ap.add_argument("--it_max", type=int, default=14)
    ap.add_argument("--kt", type=int, default=36)
    ap.add_argument("--plan_auto", type=int, default=0, choices=[0, 1], help="1: the run's Taylor order chosen once by "
                    "the cost of the planned steps from the M_n start (lowD_dd.choose_kt), kept in the progress file "
                    "(0, the default: --kt)")
    ap.add_argument("--plan_w", type=int, default=lowD_dd.PLAN_W, help="--plan_auto 1: the weight w of the step cost "
                    "k^2 + w k")
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--plan_margin", type=float, default=1e-2, help="the step tolerance of the plan reused from the "
                    "last converged state, relative to --tol_step")
    ap.add_argument("--lift_tail_max", type=float, default=1e-20, help="with --auto_nodes, halve the first node when "
                    "the centre series tail of the next point's M_n start (the M_w solution resampled) is above this")
    ap.add_argument("--near_factor", type=float, default=20.0, help="move up on the projected difference only when "
                    "the difference itself is above --diff_max / near_factor")
    ap.add_argument("--kc", type=int, default=None, help="centre-series order (default: the start's or the run's); a "
                    "change re-solves the last point at every resolution under a new tag")
    ap.add_argument("--ks", type=int, default=None, help="horizon-series order, as --kc")
    ap.add_argument("--floor_ratio", type=float, default=0.5, help="a solve stops when |F| is below --accept and the last "
                    "step reduced it by less than this factor (the residual floor, which rises with M; 0: never)")
    ap.add_argument("--stop_lam", type=float, default=0.125, help="a solve gives up after two steps in a row with "
                    "line-search factors at most this (Newton wandering in the weak directions; 0: never)")
    ap.add_argument("--stall", type=int, default=3, help="a solve fails when this many accepted steps together do not "
                    "bring max |F| below --stall_factor of its value before them (driver.newton_solve's stall rule, or "
                    "lowD_dd.solve_point's for an older hpkernel; 0: never)")
    ap.add_argument("--stall_factor", type=float, default=0.5)
    ap.add_argument("--two_pass_above", type=float, default=1e-3, help="solve M_w or M_n in two passes when its best "
                    "start's |F| on the reused plan is above this (0: never)")
    ap.add_argument("--resume", action="store_true")
    reuse = ap.add_mutually_exclusive_group()
    reuse.add_argument("--adaptive_chord", action="store_true", help="reuse the LU after a full Newton step that cuts "
                       "max |F| at least tenfold, while chord trials halve it (up to 20 trials per build)")
    reuse.add_argument("--chord_from", type=float, default=0.0, help="after a full Newton step with max |F| below this, "
                       "chord steps with its LU while |F| halves each step (lowD_dd.chord_phase; 0, the default: off)")
    ap.add_argument("--helper_fallback", action="store_true", help="when the M_c helper fails, solve M_w from its own "
                    "predictor in two passes instead of failing the point (off: the point fails and the step is halved)")
    ap.add_argument("--helper_it_max", type=int, default=None, help="Newton iterations of the M_c helper (default "
                    "--it_max; a test of --helper_fallback forces the helper to fail with 1)")
    ap.add_argument("--sonic_refine", type=int, default=0, help="when a start's |F| is nan on the reused plan, read the "
                    "starts again on that plan with the steps of the segments near x = c split R, then R^2, ... times "
                    "(--sonic_levels); a start finite on the first such plan is solved on its own plan, in two passes "
                    "where the solve has them (0, the default: off; notes/LOW_D.md 17)")
    ap.add_argument("--sonic_levels", type=int, default=2, help="--sonic_refine: refinements tried (R, R^2, ...)")
    ap.add_argument("--sonic_below", type=float, default=1e-2, help="a segment is near x = c when min over tau of c - x "
                    "at one of its end nodes is below this")
    ap.add_argument("--sonic_stop", action="store_true", help="after each pair, record the gap of the sonic valley of "
                    "the M_n solution (sonic_valley.valley on its own plan); stop before a target at or below the D "
                    "where the line through the last 3 or more gaps at this M_n reaches 0 (the x integration then "
                    "meets x = c)")
    ap.add_argument("--prefer_start", default="", help="two passes: take the start of this label ('predictor', 'lift of "
                    "M_w', 'last state') when it has a finite |F| on its own plan, not the one of smallest |F|. Near a weak "
                    "direction |F| is no measure of the distance to the root: at D 3.04315, M 384 the lift had the smaller "
                    "|F| (1.3e-5 against the predictor's 2.6e-5) and Newton from it stalled at |dz| 0.1-1.3 (#945)")
    ap.add_argument(FLAG, action="store_true", help=HELP)
    a = ap.parse_args()
    STATES = a.states
    require_raw(a.out, a.points, os.path.join(STATES, "x"), allow=a.allow_unraw)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    log = lambda m: print(time.strftime("%H:%M:%S ") + m, flush=True)  # noqa: E731
    Ms = [int(v) for v in a.Ms.split(",")]
    prog_path = a.out + ".progress.json"

    zw, zwl, mw = load(a.start_w)
    zn, znl, mn = load(a.start_n)
    if mw["D"] != mn["D"] or list(mw["nodes"]) != list(mn["nodes"]) or Ms.index(mn["M"]) != Ms.index(mw["M"]) + 1:
        raise SystemExit("the start states must be at the same D and nodes, at consecutive M of --Ms")
    nodes = list(mw["nodes"])
    kc, ks = mw["kc"], mw["ks"]

    def make_tag(nodes_):
        """the states' tag: the base, the node range, and the series orders when not the start's 100 / 250"""
        base = a.tag.split("_x")[0]
        return base + f"_x{nodes_[0]:g}-{nodes_[-1]:g}" + ("" if (kc, ks) == (100, 250) else f"_kc{kc}_ks{ks}")
    D0 = mw["D"]
    st = dict(t_used=0.0, Mw=mw["M"], Mn=mn["M"], nodes=nodes, tag=a.tag, hist_w=[[D0, a.start_w]],
              hist_n=[[D0, a.start_n]], pairs=[], targets=None, done=None, post=None, last_point_s=None, Mc=None,
              hist_c=[])
    if a.resume and os.path.exists(prog_path):
        st = json.load(open(prog_path))
        log(f"resuming: M {st['Mw']}/{st['Mn']}, last D {st['hist_n'][-1][0]}, {st['t_used'] / 3600:.2f} h used")
    if st.get("done"):
        log(f"already stopped: {st['done']}")
        return
    st.setdefault("Mc", None)
    st.setdefault("hist_c", [])
    kc, ks = st.setdefault("kc", kc), st.setdefault("ks", ks)
    if (a.kc and a.kc != kc) or (a.ks and a.ks != ks):
        # new series orders (the f64 Jacobian's centre-series tangents overflow at kc 100 near D 3.15, M >= 384): all
        # resolutions re-solved at the last point and the same nodes, under a new tag, through the nodes stage below
        if st.get("post"):
            raise SystemExit("a point is pending (post stage); change the series orders at a point boundary")
        old = (kc, ks)
        kc, ks = a.kc or kc, a.ks or ks
        st["kc"], st["ks"] = kc, ks
        st["post"] = dict(D=st["hist_n"][-1][0], stage="nodes", t_point=st.get("last_point_s") or 0.0,
                          new_nodes=list(st["nodes"]), old_nodes=list(st["nodes"]), orders_from=list(old))
        st["tag"] = make_tag(st["nodes"])
        log(f"series orders kc {old[0]} -> {kc}, ks {old[1]} -> {ks}: re-solving D {st['post']['D']} at every resolution "
            f"under the tag {st['tag']}")
    if a.plan_auto:
        # the run's Taylor order, chosen once from the latest M_n state at its own D and kept in the progress file, so
        # that a resume plans at the same order
        if "kt_auto" not in st:
            zh_, zl_, m_ = load(st["hist_n"][-1][1])
            st["kt_auto"] = lowD_dd.choose_kt(m_["D"], m_["M"], zh_, zl_, a, st["nodes"], log, kc=kc, ks=ks)
        a.kt = st["kt_auto"]
        log(f"Taylor order {a.kt} (--plan_auto 1)")
    t_start = time.time() - st["t_used"]
    if st["targets"] is None:
        n = int(round((D0 - a.D_end) / a.dD))
        st["targets"] = [round(D0 - a.dD * (i + 1), 6) for i in range(n) if D0 - a.dD * (i + 1) > a.D_end + 1e-9]

    def ns(M, tag=None, tol=None, it_max=None):
        return argparse.Namespace(out=a.points, tag=tag or st["tag"], resume=True, kt=a.kt, kcs=kc, ks=ks, tol_step=a.tol_step,
                                  hmax=a.hmax, solver="newton", it_max=it_max or a.it_max, tol=tol or a.tol, accept=tol or a.accept,
                                  lm=0, jac="f64", threads=a.threads, svd=0, dn_its=2, w=24, stop_lam=a.stop_lam,
                                  floor_ratio=a.floor_ratio, chord_from=a.chord_from, adaptive_chord=a.adaptive_chord,
                                  chord_tol=a.tol, stall=a.stall, stall_factor=a.stall_factor)

    def save_prog():
        st["t_used"] = time.time() - t_start
        json.dump(st, open(prog_path + ".tmp", "w"), indent=1)
        os.replace(prog_path + ".tmp", prog_path)

    def stop(reason):
        st["done"] = reason
        save_prog()
        with open(a.out, "a") as f:
            f.write(json.dumps(dict(stop=reason, D_last=st["hist_n"][-1][0], Mw=st["Mw"], Mn=st["Mn"],
                                    hours=round(st["t_used"] / 3600, 2))) + "\n")
        log(f"STOP: {reason}")

    def zof(path):
        h, l, _ = load(path)
        return np.asarray(h) + np.asarray(l)

    def state_path(D, M):
        return os.path.join(STATES, f"{st['tag']}_D{lowD_dd.dname(D)}_M{M}.npz")

    def plan_of(z, M, D, tol=None):
        """Taylor plan (--tol_step or tol, --hmax) of a state z (an f64 array, or a (hi, lo) pair: a converged state's
        plan needs its lo parts, rounded to f64 it is irregular enough at the sonic line to double the steps) at its
        own M, with the equations at D"""
        s0 = make_solver(D, M, nodes=st["nodes"], kt=a.kt, kc=kc, ks=ks, threads=a.threads)
        zh, zl = (np.asarray(z[0], float), np.asarray(z[1], float)) if isinstance(z, tuple) else (np.asarray(z, float), None)
        return s0.plan(zh, np.zeros_like(zh) if zl is None else zl, tol or a.tol_step, a.hmax)

    def zdd(path):
        h, l, _ = load(path)
        return np.asarray(h), np.asarray(l)

    def plan_prev(hist, M):
        """the plan for the next D at M: the plan of the last converged state at M, at its own D, with --plan_margin
        times the step tolerance. A state that is not a solution at the D of its equations (a predictor, a resampled
        state) is not regular at the sonic line, and its plan has 2.5-4 times more steps."""
        D_, p_ = hist[-1]
        return plan_of(zdd(p_), M, D_, a.tol_step * a.plan_margin)

    def plan_check(D, M, path, used):
        """steps of the converged solution's own plan against the steps used (a ratio above 1: the plan used was
        coarser than the solution's own at --tol_step)"""
        need = sum(len(g) - 1 for g in plan_of(zdd(path), M, D))
        have = sum(len(g) - 1 for g in used)
        if need > have:
            log(f"  D {D} M {M}: the solution's own plan has {need} steps, more than the {have} used")
        return need

    def solve(D, M, starts, segs, tag=None, tol=None, two_pass=False, it_max=None, force_two=False):
        """solve at (D, M) on the plan segs from the start with the smallest |F| among starts [(label, z)];
        returns (ok, record, path). The plan comes from a converged state or a predictor through converged states: a
        state resampled to a larger M needs 3.5-4 times more steps (its new top harmonics are aliasing products that
        the tau-derivative amplifies), which costs time, not accuracy. two_pass: if the best start's |F| on segs is
        above --two_pass_above, solve in two passes as in a move up (pass 1 from the start that is best on its own
        plan, to 1e-14; pass 2 on the plan of the pass-1 state). force_two: two passes whatever the starts' |F|
        (--helper_fallback). it_max: Newton iterations (default --it_max)."""
        s = make_solver(D, M, nodes=st["nodes"], kt=a.kt, kc=kc, ks=ks, threads=a.threads)
        s.set_segs(segs)
        best = None
        nan_starts = refined = False
        for lab, z in starts:
            zz = (np.asarray(z[0], float), np.asarray(z[1], float)) if isinstance(z, tuple) else (np.asarray(z, float), np.zeros(len(z)))
            F = float(np.abs(np.add(*s.residual(*zz))).max())
            log(f"  D {D} M {M}: start '{lab}' |F| {F:.2e} ({sum(len(g) - 1 for g in segs)} steps)")
            nan_starts |= not np.isfinite(F)
            if np.isfinite(F) and (best is None or F < best[0]):
                best = (F, lab, zz)
        if nan_starts and a.sonic_refine > 1:
            # --sonic_refine: a start whose residual is nan on the reused plan, refined near the sonic valley. Near D
            # 3.043 the gap min over tau of c - x closes linearly with D (notes/LOW_D.md 17), and the x integration
            # there is stiff like 1 / (c - x): the plan of the last state, made for a wider gap, blows up on the starts
            # at the new D, the last state's too, while the predictor itself keeps c above x (#926: at 3.04315, M 320,
            # finite with min c - x 1.7e-6 on the last plan with its valley steps split 4 times). Each step of
            # the segments near x = c is split R, then R^2, ... times (--sonic_levels) until a start is finite; all
            # starts are then read on that plan. It is a gate, not a plan to converge on (below)
            zv = np.add(*[np.asarray(v, float) for v in starts[-1][1]]) if isinstance(starts[-1][1], tuple) \
                else np.asarray(starts[-1][1], float)
            for lev in range(1, a.sonic_levels + 1):
                r = a.sonic_refine ** lev
                segs_r = sonic_valley.refine_near(segs, zv, M, st["nodes"], r, a.sonic_below)
                if segs_r == segs:
                    log(f"  D {D} M {M}: no segment near x = c (min c - x above {a.sonic_below:g} at every node); "
                        f"no refinement")
                    break
                s.set_segs(segs_r)
                best_r = None
                for lab, z in starts:
                    zz = (np.asarray(z[0], float), np.asarray(z[1], float)) if isinstance(z, tuple) else (np.asarray(z, float), np.zeros(len(z)))
                    F = float(np.abs(np.add(*s.residual(*zz))).max())
                    log(f"  D {D} M {M}: start '{lab}' |F| {F:.2e} on the reused plan with its steps near x = c split "
                        f"{r} times ({sum(len(g) - 1 for g in segs_r)} steps)")
                    if np.isfinite(F) and (best_r is None or F < best_r[0]):
                        best_r = (F, lab, zz)
                if best_r is not None:
                    if best is None or best_r[0] < best[0]:
                        best, segs, refined = best_r, segs_r, True
                        log(f"  D {D} M {M}: the refined plan is used ({sum(len(g) - 1 for g in segs)} steps)")
                    break
            s.set_segs(segs)
            if refined and not two_pass:
                # the refined plan only admits the start: its steps are the reused plan's, split, and placed for
                # the last state's valley, so its truncation error can floor Newton (#926's planted check: 2.9e-21
                # on the truth at 3.04335, split 16, against 1.2e-28 on its own plan). The admitted start is regular
                # through the valley, so it has a plan of its own (with two passes, the block below plans it)
                zz = best[2]
                segs = s.plan(*zz, a.tol_step, a.hmax)
                s.set_segs(segs)
                F = float(np.abs(np.add(*s.residual(*zz))).max())
                log(f"  D {D} M {M}: plan from start '{best[1]}' admitted by the refined plan: "
                    f"{sum(len(g) - 1 for g in segs)} steps, |F| {F:.2e}")
                if not np.isfinite(F):
                    return False, None, None
                best = (F, best[1], zz)
        if best is None and any(lab == "last state" for lab, _ in starts):
            # the last converged state is one of the starts, so its residual on the reused plan is nan as well, and
            # s.plan() from it does not return either (T105 C at D 3.0425, M 320: one core for 3 h, 2026-11-04 16:25
            # UTC): the solve fails here and the point's fallbacks apply (--helper_fallback, the step halving)
            log(f"  D {D} M {M}: every start, the last state included, has |F| nan on the reused plan; no plan from a nan "
                f"state; the solve fails")
            return False, None, None
        if best is None:
            # every start has a non-finite residual on the reused plan (at D 3.0425 the predictors of M 256 and M 320,
            # the helper's 0.005 past its last state, M 320's at the usual step; T82 2026-10-31). Planning a Taylor
            # integration from a predictor whose residual is nan does not return (one core for hours, T82 2026-10-29
            # and 2026-10-31), so the plan is taken from the last converged state at this D instead (a solution at the
            # previous D, regular at the sonic line) and every start is read again on it; without such a start the
            # solve fails and the point's fallbacks apply (--helper_fallback, the step halving).
            last = [(lab, z) for lab, z in starts if lab == "last state"]
            if not last:
                log(f"  D {D} M {M}: no start with a finite |F| on the plan and no last state; the solve fails")
                return False, None, None
            z = last[0][1]
            zz = (np.asarray(z[0], float), np.asarray(z[1], float)) if isinstance(z, tuple) else (np.asarray(z, float), np.zeros(len(z)))
            segs = s.plan(*zz, a.tol_step, a.hmax)
            s.set_segs(segs)
            log(f"  D {D} M {M}: no start with a finite |F| on the reused plan; plan from the last converged state instead: "
                f"{sum(len(g) - 1 for g in segs)} steps")
            for lab, z in starts:
                zz = (np.asarray(z[0], float), np.asarray(z[1], float)) if isinstance(z, tuple) else (np.asarray(z, float), np.zeros(len(z)))
                F = float(np.abs(np.add(*s.residual(*zz))).max())
                log(f"  D {D} M {M}: start '{lab}' |F| {F:.2e} on that plan")
                if np.isfinite(F) and (best is None or F < best[0]):
                    best = (F, lab, zz)
            if best is None:
                log(f"  D {D} M {M}: no start with a finite |F| on the last state's plan either; the solve fails")
                return False, None, None
        if best[0] > 1.0:
            # the plan does not hold for these starts (top harmonics blown up): plan from the best start itself (the
            # one with the smallest finite |F|; a start whose residual is nan must not be planned from, see below)
            zz = best[2]
            segs = s.plan(*zz, a.tol_step, a.hmax)
            s.set_segs(segs)
            F = float(np.abs(np.add(*s.residual(*zz))).max())
            log(f"  D {D} M {M}: plan from start '{best[1]}' instead: {sum(len(g) - 1 for g in segs)} steps, |F| {F:.2e}")
            if not np.isfinite(F):
                return False, None, None
            best = (F, best[1], zz)
        # a lifted start (a solution resampled to this M) always gets two passes: on the lean plan of a converged state
        # its |F| can look small while the plan does not fit it (D 3.1125, M 256: |F| 1.8e-5 on the 470-step plan of
        # the 3.125 solution, and Newton found no decrease; at 3.125 the same lift converged in 4 iterations on its own
        # 1149-step plan; the local machine's diagnosis, comms 2026-10-24 01:37)
        lifted_best = best[1].startswith("lift")
        if (two_pass and ((a.two_pass_above and best[0] > a.two_pass_above) or lifted_best or force_two or refined)
                and not os.path.exists(os.path.join(STATES, f"{st['tag']}_D{lowD_dd.dname(D)}_M{M}.npz"))):
            # the reused plan does not fit the starts: a lifted or predicted state is not regular at the sonic line, so
            # on a lean plan its |F| is mostly Taylor error, and Newton's correction of it lies in the weak directions
            # (at D 3.25, M 160 the lifted M 128 solution had |F| 3.5e-3 on the reused 257-step plan, and Newton went
            # astray: line-search factors 1/4, 1/128, 1/16). Each start on its own plan instead, then two passes.
            why = (f"best start |F| {best[0]:.1e} > {a.two_pass_above:.0e} on the reused plan" if best[0] > a.two_pass_above
                   else f"best start '{best[1]}' is a lift (|F| {best[0]:.1e} on the reused plan)" if lifted_best
                   else f"the reused plan refined near x = c admits start '{best[1]}' (|F| {best[0]:.1e})" if refined
                   else "after a failed helper (--helper_fallback)")
            log(f"  D {D} M {M}: {why}; two passes")
            # only a start whose residual is finite on the current plan gets its own plan: s.plan() on a state whose
            # residual is nan does not return (the M 320 predictor at D 3.0425, T82 2026-10-31, one core for an hour)
            s.set_segs(segs)
            finite = []
            for lab, z in starts:
                zz = (np.asarray(z[0], float), np.asarray(z[1], float)) if isinstance(z, tuple) else (np.asarray(z, float), np.zeros(len(z)))
                F0 = float(np.abs(np.add(*s.residual(*zz))).max())
                if np.isfinite(F0):
                    finite.append((lab, zz))
                else:
                    log(f"  D {D} M {M}: start '{lab}' |F| nan on the plan; no own plan from it")
            own = []
            for lab, zz in finite:
                sg = s.plan(*zz, a.tol_step, a.hmax)
                s.set_segs(sg)
                F = float(np.abs(np.add(*s.residual(*zz))).max())
                log(f"  D {D} M {M}: start '{lab}' |F| {F:.2e} on its own plan ({sum(len(g) - 1 for g in sg)} steps)")
                if np.isfinite(F):
                    own.append((F, lab, zz, sg))
            if not own:
                return False, None, None
            pref = [o for o in own if a.prefer_start and o[1] == a.prefer_start]
            F1, lab1, zz1, sg1 = pref[0] if pref else min(own, key=lambda o: o[0])
            if pref:
                log(f"  D {D} M {M}: start '{lab1}' taken by --prefer_start (|F| {F1:.2e}; smallest "
                    f"{min(o[0] for o in own):.2e})")
            t = time.time()
            ok1, _, p1 = solve(D, M, [(lab1, zz1)], sg1, tag=st["tag"] + "_p1", tol=1e-14)
            if not ok1:
                return False, None, None
            t1 = time.time() - t
            ok2, r2, p2 = solve(D, M, [("pass 1", zdd(p1))], plan_of(zdd(p1), M, D))
            if ok2:
                r2["seconds_pass1"] = round(t1, 1)
                r2["seconds"] = round(r2["seconds"] + t1, 1)
                r2["two_pass_from"] = lab1
            return ok2, r2, p2
        t = time.time()
        try:
            ok, zh, zl = lowD_dd.solve_point(D, M, best[2][0], best[2][1], f"pilot: {best[1]}", ns(M, tag, tol, it_max),
                                             st["nodes"], STATES, log, segs=segs)
        except ValueError as e:
            # a non-finite Jacobian (the LU refuses it): Newton went astray far enough for the Taylor steps to overflow
            # (D 3.1, M 160 helper: |dz| 5e3 at line-search factor 1/32, then NaN); a failed solve
            log(f"D {D} M {M}: {e}; failed")
            ok = False
        if not ok:
            # a later try at this (D, M) must not resume from the failed run's checkpoint
            ck = os.path.join(STATES, f"{tag or st['tag']}_D{lowD_dd.dname(D)}_M{M}_ckpt.npz")
            if os.path.exists(ck):
                os.replace(ck, ck[:-len(".npz")] + "_failed.npz")
        if tol is not None:
            return ok, None, os.path.join(STATES, f"{tag or st['tag']}_D{lowD_dd.dname(D)}_M{M}.npz")
        rec = find_record(a.points, D, M, st["nodes"], max(1e-24, a.accept)) if ok else None
        if ok and rec is None:
            return False, None, None
        if rec is not None:
            rec["wall"] = round(time.time() - t, 1)
        return ok, rec, os.path.join(STATES, f"{tag or st['tag']}_D{lowD_dd.dname(D)}_M{M}.npz")

    def solve_up(D, path_src, M2):
        """the solve at a larger M2 from a converged state, in two passes: pass 1 from the state resampled to M2 on that
        start's own plan (a coarser plan blows up on it) to |F| <= 1e-14, pass 2 on the plan of the pass-1 solution
        (2-4 times leaner) to --tol. The record and state of pass 2 are the ones used."""
        z0 = lifted(path_src, M2)
        t = time.time()
        ok1, _, p1 = solve(D, M2, [("lift", z0)], plan_of(z0, M2, D), tag=st["tag"] + "_p1", tol=1e-14)
        if not ok1:
            return False, None, None
        t1 = time.time() - t
        ok2, r2, p2 = solve(D, M2, [("pass 1", zdd(p1))], plan_of(zdd(p1), M2, D))
        if ok2:
            r2["seconds_pass1"] = round(t1, 1)
            r2["seconds"] = round(r2["seconds"] + t1, 1)
        return ok2, r2, p2

    def lifted(path, M_new):
        h, l, m = load(path)
        return resample_z(np.asarray(h) + np.asarray(l), m["M"], M_new, len(m["nodes"]))[0]

    def lift_tail(path, M_new):
        """centre and horizon series tails (lowD_dd.tails) of a state resampled to M_new, at its D and the current
        nodes"""
        m = load(path)[2]
        z = lifted(path, M_new)
        s0 = make_solver(m["D"], M_new, nodes=st["nodes"], kt=a.kt, kc=kc, ks=ks, threads=a.threads)
        return lowD_dd.tails(s0, z, 0 * z, st["nodes"], M_new)

    def sonic_gap(path):
        """the sonic valley of a converged state on its own plan: (smallest c - x on the grid, its x), or None when
        no segment is near x = c (sonic_valley.valley_segments)"""
        h, l, m = load(path)
        h, l = np.asarray(h), np.asarray(l)
        s0 = make_solver(m["D"], m["M"], nodes=list(m["nodes"]), kt=a.kt, kc=kc, ks=ks, threads=a.threads)
        out = None
        for b in sonic_valley.valley_segments(h + l, m["M"], list(m["nodes"]), a.sonic_below):
            r = sonic_valley.valley(s0, h, l, list(m["nodes"]), m["M"], b, list(m["segs"][b]))
            if r["finite"] and (out is None or r["gap"] < out[0]):
                out = (r["gap"], r["x"])
        return out

    def sonic_closing(Mn):
        """the D where the line through the recorded valley gaps at Mn (the last 4 at most) reaches 0, or None
        with fewer than 3"""
        pts = [(d, y) for d, y, m_ in st.get("sonic", []) if m_ == Mn][-4:]
        if len(pts) < 3:
            return None
        return sonic_valley.fit_line([p[0] for p in pts], [p[1] for p in pts])[0]

    def write_pair(D, rw, rn, decision, extra=None):
        Dw = rw["Delta"] + rw["Delta_lo"]
        diff = (rn["Delta"] - rw["Delta"]) + (rn["Delta_lo"] - rw["Delta_lo"])
        rec = dict(D=D, Mw=rw["M"], Mn=rn["M"], Delta=rn["Delta"], Delta_lo=rn["Delta_lo"], err_est=abs(diff), diff=diff,
                   Delta_w=rw["Delta"], Delta_w_lo=rw["Delta_lo"], F_w=rw["F"], F_n=rn["F"], its_w=rw["its"], its_n=rn["its"],
                   seconds_w=rw["seconds"], seconds_n=rn["seconds"], steps_w=rw.get("steps"), steps_n=rn.get("steps"),
                   steps_own_w=rw.get("steps_own"), steps_own_n=rn.get("steps_own"), t_its_w=rw.get("t_its"),
                   t_its_n=rn.get("t_its"),
                   **{f"{part}_its_{w}": r.get(f"{part}_its") for part in ("t_call", "t_jac", "t_lu")
                      for w, r in (("w", rw), ("n", rn)) if r.get(f"{part}_its") is not None},
                   tail_c=rn.get("tail_c"), tail_h=rn.get("tail_h"), tail_c_w=rw.get("tail_c"), tail_h_w=rw.get("tail_h"),
                   kc=kc, ks=ks, tails_ok=all(t is None or t <= a.tail_max for t in (rn.get("tail_c"), rn.get("tail_h"),
                                                                                   rw.get("tail_c"), rw.get("tail_h"))),
                   peak_rss_mb_n=rn.get("peak_rss_mb"), nodes=st["nodes"], tag=st["tag"], decision=decision,
                   hours=round((time.time() - t_start) / 3600, 3))
        if extra:
            rec.update(extra)
        seen = os.path.exists(a.out) and any(
            r.get("Mw") == rec["Mw"] and r.get("Mn") == rec["Mn"] and abs(r.get("D", -9) - D) < 1e-9 and r.get("nodes") == rec["nodes"]
            for r in (json.loads(ln) for ln in open(a.out) if ln.strip()))
        if not seen:            # a resumed run does not record a pair twice
            with open(a.out, "a") as f:
                f.write(json.dumps(rec) + "\n")
        log(f"D {D}: Delta(M {rn['M']}) = {rn['Delta']:.16f} ({rn['Delta_lo']:+.2e}), M {rw['M']} -> {rn['M']}: {diff:+.2e}; "
            f"{decision}")
        return Dw, diff

    def post_point(post):
        """after a converged pair at post["D"]: the resolution decision (and the move up), then the series tails (and the
        re-noding). Resumable: the stage and its inputs are in the progress file, and the solves resume from their
        checkpoints or converged states. Returns a stop reason or None."""
        Dt = post["D"]
        if post["stage"] == "resolution":
            Mw, Mn = st["Mw"], st["Mn"]
            diff = [x for d, x, w_, n_ in st["pairs"] if abs(d - Dt) < 1e-9 and (w_, n_) == (Mw, Mn)][-1]
            same = [(d, x) for d, x, w_, n_ in st["pairs"] if (w_, n_) == (Mw, Mn)]
            # two points ahead on the grid still to do (the target list after this point)
            D2 = st["targets"][1] if len(st["targets"]) > 1 else round(Dt - 2 * a.dD, 6)
            proj = projected_diff(same, D2)
            why = None
            if abs(diff) > a.diff_max:
                why = f"|M {Mw} -> {Mn} difference| {abs(diff):.1e} > {a.diff_max:g}"
            elif proj is not None and proj > a.diff_max and abs(diff) > a.diff_max / a.near_factor:
                # only when the difference already nears the limit: the fit of three differences is noisy (D 3.175:
                # 1.4e-11, 2.4e-11, 3.3e-10 projected 1.1e-5 at D 3.075, while the model of section 6 puts the need
                # for M_w = 192 near D 3.1)
                why = f"difference projected to {proj:.1e} at D {D2} (> {a.diff_max:g})"
            elif proj is not None and proj > a.diff_max:
                log(f"D {Dt}: difference projected to {proj:.1e} at D {D2}, but |{diff:.1e}| is still below "
                    f"{a.diff_max:g} / {a.near_factor:g}: no move up")
            if why and Ms.index(Mn) + 1 >= len(Ms):
                if abs(diff) > a.diff_max:
                    return (f"the largest M built ({Mn}) cannot keep the difference below {a.diff_max:g} at D {Dt} "
                            f"(M {Mw} -> {Mn}: {diff:+.2e})")
                log(f"{why}, but M {Mn} is the largest built; continuing at M {Mw} / {Mn}")
            elif why:
                M2 = Ms[Ms.index(Mn) + 1]
                log(f"{why}: moving up to M {Mn} / {M2}")
                ok2, r2, p2 = solve_up(Dt, st["hist_n"][-1][1], M2)
                if not ok2:
                    return f"the move up to M {M2} failed at D {Dt}"
                rn = find_record(a.points, Dt, Mn, st["nodes"], max(1e-24, a.accept))
                _, d2 = write_pair(Dt, rn, r2, f"moved up ({why})")
                st["Mc"], st["hist_c"] = Mw, st["hist_w"]
                st["Mw"], st["Mn"] = Mn, M2
                st["hist_w"] = st["hist_n"]
                st["hist_n"] = [[Dt, p2]]
                st["pairs"].append([Dt, d2, Mn, M2])
                post["t_point"] = rn["seconds"] + r2["seconds"]
            post["stage"] = "nodes"
            save_prog()
        el = time.time() - t_start
        this = el - st["point_start"][1] if st.get("point_start") and abs(st["point_start"][0] - Dt) < 1e-9 else 0.0
        if post["stage"] == "nodes" and "new_nodes" not in post and el + this > a.hours * 3600:
            # a node change serves the next point, and that would end after --hours (projected by this point's time)
            log(f"D {Dt}: the next point would end after {a.hours} h of wall time ({el / 3600:.2f} h used, this point "
                f"{this / 3600:.2f} h): no node change")
        elif post["stage"] == "nodes":
            if "new_nodes" not in post:
                rlast = find_record(a.points, Dt, st["Mn"], st["nodes"], max(1e-24, a.accept))
                tc, th = rlast.get("tail_c", 0.0), rlast.get("tail_h", 0.0)
                new = list(st["nodes"])
                # the start of the next point's M_n: the M_w solution resampled to M_n; its centre series converges far
                # worse than the solutions' (D 3.3: tail 4e-8 against 1e-60; D 3.25: 1e-2, |F| 3.5e-3 in the centre
                # block, and Newton went astray from it; with the first node halved, 3e-32 and |F| 1.9e-5)
                lt, lth = lift_tail(st["hist_w"][-1][1], st["Mn"])
                log(f"D {Dt}: series tails of the M {st['Mw']} solution resampled to M {st['Mn']}: {lt:.1e} (centre), "
                    f"{lth:.1e} (horizon)")
                if a.auto_nodes and (tc > a.tail_max or lt > a.lift_tail_max):
                    new = [round(new[0] / 2, 6)] + new
                    if lt > a.lift_tail_max:
                        log(f"D {Dt}: the centre tail is above {a.lift_tail_max:.0e}: first node {new[1]} -> {new[0]}")
                # the horizon series' radius in u = 1 - x shrinks as D falls (0.29 at D 3.7, 0.195 at 3.3, 0.155 at
                # 3.2, M = 160), so u0 = 1 - (last node) has to follow: a node 0.1 further out while the last is below
                # 0.85, then one halfway to the horizon
                if a.auto_nodes and (th > a.tail_max or lth > a.lift_tail_max):
                    new = new + [round(new[-1] + 0.1, 6) if new[-1] < 0.85 else round(1 - (1 - new[-1]) / 2, 6)]
                    if lth > a.lift_tail_max:
                        log(f"D {Dt}: the horizon tail is above {a.lift_tail_max:.0e}: last node {new[-2]} -> {new[-1]}")
                if tc > a.tail_max or th > a.tail_max:
                    log(f"D {Dt}: tails {tc:.0e} (centre) {th:.0e} (horizon) above {a.tail_max:.0e}"
                        + (f": nodes {st['nodes']} -> {new}" if new != st["nodes"] else
                           (": the nodes cannot move further" if a.auto_nodes else " (no --auto_nodes)")))
                if new != st["nodes"]:
                    post.update(new_nodes=new, old_nodes=st["nodes"])
                    st["nodes"] = new
                    st["tag"] = make_tag(new)
                    save_prog()
            if "new_nodes" in post:
                old, new = post["old_nodes"], post["new_nodes"]
                post.setdefault("old_hist", {k: st[k][:-1][-3:] for k in ("hist_c", "hist_w", "hist_n")})
                save_prog()
                res = []
                keys = ["hist_w", "hist_n"] + (["hist_c"] if st["hist_c"] and abs(st["hist_c"][-1][0] - Dt) < 1e-9 else [])
                for key in keys:
                    D_, p_ = st[key][-1]
                    h, l, m = load(p_)
                    s0 = make_solver(D_, m["M"], nodes=old, kt=a.kt, kc=kc, ks=ks, threads=a.threads)
                    s0.set_segs(m.get("segs") or s0.plan(h, l, a.tol_step, a.hmax))
                    # Taylor steps of 0.001: renode's default 0.004 blows up toward a node at 0.9 at M = 160
                    zr, zrl = renode(s0, h, l, old, new, m["M"], h=0.001)
                    res.append((m["M"], np.asarray(zr) + np.asarray(zrl), (np.asarray(zr), np.asarray(zrl))))
                okw, rw2, pw2 = solve(Dt, res[0][0], [("re-noded", res[0][2])], plan_of(res[0][2], res[0][0], Dt))
                okn, rn2, pn2 = (solve(Dt, res[1][0], [("re-noded", res[1][2])], plan_of(res[1][2], res[1][0], Dt)) if okw
                                 else (False, None, None))
                if not (okw and okn):
                    return f"re-noded solve failed at D {Dt}"
                _, d2 = write_pair(Dt, rw2, rn2, f"re-noded {old} -> {new}" if old != new else
                                   f"re-solved at kc {kc}, ks {ks} (from kc {post['orders_from'][0]}, ks {post['orders_from'][1]})")
                st["hist_w"], st["hist_n"] = [[Dt, pw2]], [[Dt, pn2]]
                st["hist_c"] = []
                if len(res) > 2:
                    okc, rc2, pc2 = solve(Dt, res[2][0], [("re-noded", res[2][2])], plan_of(res[2][2], res[2][0], Dt))
                    if okc:
                        st["hist_c"] = [[Dt, pc2]]
                        post["t_point"] += rc2["seconds"]
                st["pairs"].append([Dt, d2, st["Mw"], st["Mn"]])
                post["t_point"] += rw2["seconds"] + rn2["seconds"]
                # the predictors keep their cubic: the up to 3 states before this point at each resolution, re-noded
                # (not re-solved: |F| ~ 1e-16 from the f64 evaluation of the centre series, far below a predictor's
                # error), saved as <new tag>_D*_M*_rn.npz
                for key in ("hist_c", "hist_w", "hist_n"):
                    if not st[key]:
                        continue
                    M_ = load(st[key][-1][1])[2]["M"]
                    pre = []
                    for D_, p_ in post["old_hist"].get(key, []):
                        h, l, m = load(p_)
                        if m["M"] != M_:
                            continue
                        out = os.path.join(STATES, f"{st['tag']}_D{lowD_dd.dname(D_)}_M{M_}_rn.npz")
                        if not os.path.exists(out):
                            s0 = make_solver(D_, M_, nodes=old, kt=a.kt, kc=kc, ks=ks, threads=a.threads)
                            s0.set_segs(m.get("segs") or s0.plan(h, l, a.tol_step, a.hmax))
                            zr, zrl = renode(s0, h, l, old, new, M_, h=0.001)
                            # without the old state's plan ("segs"): it has one segment fewer than the new nodes
                            save(out, np.asarray(zr), np.asarray(zrl),
                                 dict({k: v for k, v in m.items() if k != "segs"}, nodes=new, renoded_from=p_))
                        pre.append([D_, out])
                    st[key] = pre + st[key]
                    log(f"  {key}: {len(pre)} earlier states re-noded for the predictor")
        # projected time of the next point: the solves of the current pair at this point (after a move up, the pair
        # at the new resolutions; after a re-noding, both solve sets)
        st["last_point_s"] = post["t_point"]
        if st.get("point_start") and abs(st["point_start"][0] - Dt) < 1e-9:
            st["last_point_wall"] = time.time() - t_start - st["point_start"][1]
        log(f"point {Dt} took {post['t_point'] / 60:.1f} min of solves"
            + (f", {st['last_point_wall'] / 60:.1f} min of running time" if st.get("last_point_wall") else "")
            + f"; {(time.time() - t_start) / 3600:.2f} h used")
        st["post"] = None
        save_prog()
        return None

    if a.sonic_stop and not st.get("sonic"):
        # the gaps of the M_n states already converged (the last 4 at most, each on its own plan), so that a started
        # or resumed leg has its line at once
        for D_, p_ in st["hist_n"][-4:]:
            if load(p_)[2].get("segs"):
                sd = sonic_gap(p_)
                if sd is not None:
                    st.setdefault("sonic", []).append([D_, sd[0], st["Mn"]])
                    log(f"D {D_}: sonic valley of the M {st['Mn']} state: min c - x {sd[0]:.4e} at x {sd[1]:.6f}")
        save_prog()
    while True:
        if st.get("post"):
            why = post_point(st["post"])
            if why:
                return stop(why)
            continue
        if not st["targets"]:
            return stop(f"reached the end of the D grid ({a.D_end})")
        if time.time() - t_start > a.hours * 3600:
            return stop(f"{a.hours} h of wall time used")
        Dt = st["targets"][0]
        Dl = st["hist_n"][-1][0]
        # the next point's time: the last point's, as its solves' seconds or (more complete: failed tries, re-noding,
        # restarts) as the running time from its start to its end
        proj = max(st.get("last_point_s") or 0.0, st.get("last_point_wall") or 0.0)
        if proj > a.point_hours * 3600:
            return stop(f"projected time of the next point {proj / 3600:.1f} h > {a.point_hours} h")
        if proj and time.time() - t_start + proj > a.hours * 3600:
            return stop(f"the next point (projected {proj / 3600:.1f} h) would end after {a.hours} h of wall time "
                        f"({(time.time() - t_start) / 3600:.2f} h used)")
        if a.sonic_stop:
            Dz = sonic_closing(st["Mn"])
            if Dz is not None and Dt <= Dz:
                return stop(f"the sonic valley closes at D {Dz:.6f} (the line through the last valley gaps at M "
                            f"{st['Mn']}), at or above the next target {Dt}: there the x integration meets x = c "
                            f"(notes/LOW_D.md 17)")
        if not st.get("point_start") or abs(st["point_start"][0] - Dt) > 1e-9:
            st["point_start"] = [Dt, time.time() - t_start]
        log(f"--- D {Dt} (from {Dl}), M {st['Mw']} / {st['Mn']}, nodes {st['nodes'][0]}..{st['nodes'][-1]}")
        Mw, Mn, Mc = st["Mw"], st["Mn"], st["Mc"]
        # the helper resolution (the previous working M, after a move up): solved from its own predictor, its solution
        # lifted is the working resolution's start; a predictor's first Newton step is large (|dz| ~ 3 at |F| ~ 3e-2)
        # and at M = 128 it went astray in the weak directions, while starts lifted from a converged lower M converge
        # in 3-5 calls
        rc = path_c = None
        ok_c = True
        fallback = False
        if Mc and st["hist_c"]:
            zpc = predict([(d, zof(p)) for d, p in st["hist_c"][-4:]], Dt)
            ok_c, rc, path_c = solve(Dt, Mc, [("predictor", zpc), ("last state", zof(st["hist_c"][-1][1]))],
                                     plan_prev(st["hist_c"], Mc), it_max=a.helper_it_max)
            if not ok_c:
                # its predictor was too far off (D 3.15: |F| 0.7, Newton astray): the point fails and the step is
                # halved, or with --helper_fallback M_w is solved from its own predictor in two passes
                rc = path_c = None
                if a.helper_fallback:
                    log(f"D {Dt}: the M {Mc} helper failed; M {Mw} from its own predictor in two passes (--helper_fallback)")
                    ok_c = fallback = True
        ok_w = ok_n = False
        if ok_c:
            zpw = predict([(d, zof(p)) for d, p in st["hist_w"][-4:]], Dt)
            segs_w = plan_prev(st["hist_w"], Mw)
            starts_w = [("predictor", zpw)] + ([("lift of M_c", lifted(path_c, Mw))] if path_c else []) \
                + [("last state", zof(st["hist_w"][-1][1]))]
            ok_w, rw, path_w = solve(Dt, Mw, starts_w, segs_w, two_pass=True, force_two=fallback)
        if ok_w:
            rw["steps_own"] = plan_check(Dt, Mw, path_w, load(path_w)[2]["segs"])
            zpn = predict([(d, zof(p)) for d, p in st["hist_n"][-4:]], Dt)
            starts = [("lift of M_w", lifted(path_w, Mn)), ("last state", zof(st["hist_n"][-1][1]))]
            if len(st["hist_n"]) >= 2:
                starts.insert(0, ("predictor", zpn))
            segs_n = plan_prev(st["hist_n"], Mn)
            ok_n, rn, path_n = solve(Dt, Mn, starts, segs_n, two_pass=True)
            if ok_n:
                rn["steps_own"] = plan_check(Dt, Mn, path_n, load(path_n)[2]["segs"])
        if not (ok_w and ok_n):
            Dm = round(0.5 * (Dl + Dt), 6)
            Mf = Mc if not ok_c else (Mw if not ok_w else Mn)
            if abs(Dm - Dl) < a.min_step:
                return stop(f"D {Dt} failed at M {Mf} with the step below {a.min_step}")
            log(f"D {Dt} failed at M {Mf}; inserting D {Dm}")
            st["targets"].insert(0, Dm)
            save_prog()
            continue
        extra = dict(helper_fallback=True, Mc=Mc) if fallback else None
        if rc:
            extra = dict(Mc=Mc, Delta_c=rc["Delta"], Delta_c_lo=rc["Delta_lo"], F_c=rc["F"], its_c=rc["its"],
                         seconds_c=rc["seconds"], diff_c=(rw["Delta"] - rc["Delta"]) + (rw["Delta_lo"] - rc["Delta_lo"]))
        if a.sonic_stop:
            sd = sonic_gap(path_n)
            if sd is not None:
                st.setdefault("sonic", []).append([Dt, sd[0], Mn])
                extra = dict(extra or {}, sonic_gap_n=sd[0], sonic_x_n=sd[1])
                log(f"D {Dt}: sonic valley of the M {Mn} solution: min c - x {sd[0]:.4e} at x {sd[1]:.6f}")
        _, diff = write_pair(Dt, rw, rn, "pair", extra)
        st["hist_w"].append([Dt, path_w])
        st["hist_n"].append([Dt, path_n])
        if rc:
            st["hist_c"].append([Dt, path_c])
        st["pairs"].append([Dt, diff, Mw, Mn])
        st["targets"].pop(0)
        st["post"] = dict(D=Dt, stage="resolution", t_point=rw["seconds"] + rn["seconds"] + (rc["seconds"] if rc else 0))
        save_prog()

if __name__ == "__main__":
    main()
