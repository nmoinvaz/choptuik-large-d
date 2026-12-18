#!/usr/bin/env python3
"""#1153 pilot step P1 (notes/LOW_D_CONTINUE.md section 4): Newton in the tilted chart on the valley's segment.

    python3 pilot.py STATE.npz OUT_DIR [--threads 10] [--mutate=nochart] [--it_max 8] [--tol 1e-28] [--accept 1e-20]
                     [--floor_ratio 0.1] [--floor_cut 10] [--floor_dz 1e-12] [--stall 3] [--stall_factor 0.5]
                     [--stop_lam 0.125] [--A 1.45e-3]
                     [--kappa 5.5] [--tol_step 1e-30] [--hmax 0.05] [--tag pilot] [--no_resume] [--allow_unraw]
                     [--replan_all]
                     [--D D --Delta0 X [--prev STATE2.npz [--prev2 STATE3.npz]]] [--no_tol_check] [--replan]
    python3 pilot.py --selftest STATE.npz REF_DIR [--threads 1] [--mutate=idx|chart|rule]
    python3 pilot.py --selftest_reuse STATE.npz RESULT_DIR [--threads 1] [--mutate=noD|noDelta]
    python3 pilot.py --selftest_chart STATE.npz - [--mutate=noh]
    python3 pilot.py --selftest_map STATE.npz - [--threads 4] [--mutate=mapL]

STATE.npz is a converged state of the x-chart leg (I945-win2/leg/states). The valley's segment [0.01, 0.02] is tilted
as in tilt_k2.py (the same h, set_tilt, plan and set_segs sequence, planned once from the start state; the other
segments keep the stored plan), then solved with driver.newton_solve, jac f64 (block storage above M 128), one Newton
step per call so that every accepted step is checkpointed (a resumed run continues from it).

--D and --Delta0 start the solve at a lower D (#1153 P2): STATE.npz is then a converged state of pilot.py at the D above
(same M), D is replaced by --D, Delta by --Delta0 (a decimal string, the series' value), and the state's own plan and
valley angle are reused (planning from a state that is not a solution at its D is not regular at the sonic line, and
an unsolved start's plan can fail to return; lowD_highM.py's plan_prev). The nodes' unknowns are those of the D above.
When the solve converges, the converged state's own plan is made and its tilted steps are logged against the steps used.

A fresh run whose start has |F| not below --start_max ends before any Newton call (reason start).

Stops, in this order after each accepted step: |F| below --accept and the step cut it by less than 1/--floor_ratio
(the residual floor); a call that cut |F| by less than --floor_cut (default 10, 0 turns it off) while |F| is not below --accept
and its step's max|dz| is at most --floor_dz (default 1e-12, 0 turns the guard off; a larger step is still in
Newton's quadratic regime) (reason floor_cut: not converged; the log gives the bound reached, and a resumed run applies it to the last recorded call;
floor_cut_check.py); the jump's rule when --min_cut or --gate_calls is set (reason cut: a call cut |F| by less than --min_cut;
reason gate: |F| not below --gate_F after --gate_calls calls; gate_check.py); --stall accepted steps that did not bring |F| below
--stall_factor of its value before them;
two steps in a row with line-search factors <= --stop_lam; --it_max steps. Before every Newton call, |F| < --tol ends the
solve (reason tol, no call: a converged state costs one residual and one profile); newton_solve itself ends on a line
search that finds no decrease. Converged means the floor rule or --tol. --no_tol_check is that test's control: it calls
Newton first, as the P2/P3 runs did, where a call with |F| < --tol ran a full Jacobian (1843 s at M 320, 3373 s at
M 384) before it returned with the state unchanged (tol_check.py).

--prev STATE2.npz, with --D, starts at the secant predictor instead of the copy: z(D) = z1 + r (z1 - z2), r = (D - D1)/(D1 - D2),
in double-double, from STATE (z1, D1) and STATE2 (z2, D2), both converged tilted states of the same M and nodes; Delta0 still
replaces Delta, and the plan and valley angle are STATE's (secant_check.py). --prev2 STATE3.npz, with --prev, makes it the
parabola through the three: z(D) = z1 + a (z1 - z2) + b (z2 - z3), in double-double, with a and b from the Lagrange form
(quad_check.py); the start's |F| then goes as (D - D1)(D - D2)(D - D3).

--replan replans the tilted segment at the start state itself (no --D; the state is a solution, so its plan is regular),
with --tol_step and --hmax, and keeps the other segments' plans; with --replan_all every segment is replanned there.
A walk's states carry plans inherited from older states, which can be far too coarse where the solution has changed:
the half-node rows' segment [0.0025, 0.005] kept 91 steps where a fresh plan takes 165 to 364, worth |F| 6.4e-7 at
D 3.011 (notes/LOWD_FIGURES.md). The discretization then differs from the stored one,
so the start |F| is not below --tol and Newton re-converges; the check is not bit identity but the new Delta against
the stored plan's at the same D and M (replan_check.py). A fresh run only: a resumed run takes the plan of its checkpoint.

Each state (the start and after every accepted step) is logged, one row in OUT_DIR/<base>.jsonl and one line in the
log: max |F|, Delta, the tilted segment's steps, and over the segment's plan points (the kernel's Taylor stepper, one
step at a time, as p1_valley_profile.py) the tilt's margin min(c - x + omega x_theta) (the p coefficient's
denominator; it must stay positive), min(c - x) (negative past the sonic closing) and the least theta-mean <c - x>
(the tilt's own condition is that it stays positive), with x = xi + h beta at each angle. --mutate=nochart is the
control: the chart's term omega x_theta dropped on the true chart's plan, as tilt_k2.py does; its logged margin has no
chart term either, being the denominator the solver divides by.

--selftest checks the logging on the stored M 320 state against runs that share only the state with it: the x-chart
valley profile (REF_DIR/p1_D3.043150), the scipy DOP853 integration of the tilted segment (REF_DIR/p2/
tilt_D3.043150.json) and tilt_k2's block (REF_DIR/k2/k2b_M320.json), with bars written in `selftest`. --mutate=idx
reads x one plan point early, chart drops the chart term from the logged margin, rule makes the floor rule fire on any
step; each makes the selftest exit 1.

An x-chart state saves the h and h' it was solved with (meta h_x, hp_x), and Chart reads them back when they are its
chart's: numpy's exp, cos and FFT round differently between machines, and one ulp of h moves the tilted block's residual
from about 1e-30 to 1e-16 (D 3.043, M 320: 5e-17 on another machine). States saved before carry no h_x and are read
with the machine's own rounding. --selftest_chart checks the reading (--mutate=noh ignores the stored values).

A state whose meta holds map = [s0, L] lives on tau_map.py's stretched grid (#1302): the solver is
tau_map.make_solver_mapped, set_tilt gets g' at the grid points, and a fresh run plans every segment on the start after
tau_map_gain.gate_plan's finiteness gate, since the stored plan is a uniform grid's. hp/i1302/map_start.py makes such a
start. --selftest_map checks the path: the identity map gives the uniform residual bit for bit (--mutate=mapL: a map
2^-40 from the identity, which must fail).
"""
import argparse
import json
import os
import subprocess
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
import numpy as np  # noqa: E402

import lowD_dd  # noqa: E402
import nleq  # noqa: E402
from hpkernel.driver import (JACS, dd_add, dd_axpy, dd_norm, junk_subspace, load, make_solver, newton_solve,  # noqa: E402
                             newton_step, rnorm, save, stalled)
from raw_out import FLAG, HELP, require_raw  # noqa: E402

getcontext().prec = 50
VALLEY = (0.01, 0.02)
IGNORE_STORED_H = False  # the control of --selftest_chart: the stored h_x, hp_x are not read


def tilt_chart(c_a, M, xa, A, kappa, iv=None):
    """h and h' = dh/dtheta on the half grid theta_j = pi j / M, and the valley's index iv at x_a (tilt_k2.py's h:
    h' = A (phi - <phi>), phi = exp(kappa (cos 2 (theta - theta_v) - 1)), h from h' by the spectral integral)"""
    th = np.pi * np.arange(2 * M) / M
    if iv is None:
        iv = int(np.argmin(c_a - xa))
    phi = np.exp(kappa * (np.cos(2 * (th - th[iv])) - 1))
    hp_ = A * (phi - phi.mean())
    k = np.fft.fftfreq(2 * M, d=1.0 / (2 * M))
    k[M] = 0.0
    hk = np.fft.fft(hp_)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.real(np.fft.ifft(np.where(k != 0, hk / (1j * k), 0.0)))
    return h[:M], hp_[:M], iv


def beta(xi, xa, xb):
    s = (xi - xa) / (xb - xa)
    return 16 * s * s * (1 - s) ** 2


def profile(s, zh, zl, segs, b, M, h, hp_, chart=True, mutate=""):
    """the tilted segment b along its plan, one Taylor step per call (hp/sonic_valley.py's `valley`): the margin
    min(c - x + omega x_theta), min(c - x) and the least theta-mean of c - x over the plan points, with their xi, the
    step count and the end state's largest difference from the next node (absolute, and relative to that node's
    largest value as in tilt_k2.py). chart False drops omega x_theta from the margin (the control's denominator)."""
    xs = segs[b]
    xa, xb = xs[0], xs[-1]
    omega = 2 * np.pi / float(zh[-1] + zl[-1])
    o = 2 * M + 4 * M * b
    sh, sl = np.array(zh[o:o + 4 * M]), np.array(zl[o:o + 4 * M])
    out = dict(steps=len(xs) - 1, finite=True, margin_min=np.inf, gap_min=np.inf, mean_min=np.inf)
    for j in range(len(xs)):
        if j:
            r = s.integrate(zh, zl, sh, sl, xs[j - 1:j + 1])
            sh, sl = np.asarray(r[0]), np.asarray(r[1])
        st = (sh + sl).reshape(4, M)
        if not np.all(np.isfinite(st)):
            out.update(finite=False)
            break
        xi = xs[j - 1] if mutate == "idx" and j else xs[j]
        be = beta(xi, xa, xb)
        d = st[3] - (xi + h * be)
        mg = d + (omega * hp_ * be if chart else 0.0)
        for key, v, at in (("margin", mg.min(), int(mg.argmin())), ("gap", d.min(), int(d.argmin())), ("mean", d.mean(), -1)):
            if v < out[key + "_min"]:
                out.update({key + "_min": float(v), key + "_xi": xi, key + "_theta_index": at})
    if out["finite"]:
        # hi and lo words apart: their float sum would hide a difference below 1e-16
        diff = float(np.abs((sh - zh[o + 4 * M:o + 8 * M]) + (sl - zl[o + 4 * M:o + 8 * M])).max())
        out.update(end_abs=diff, end_rel=diff / float(np.abs(zh[o + 4 * M:o + 8 * M]).max()))
    else:
        out.update(end_abs=float("inf"), end_rel=float("inf"))
    for key in ("margin", "gap", "mean"):
        if not out["finite"] or out[key + "_min"] == np.inf:
            out[key + "_min"] = None
    return out


def at_floor(F_prev, F_now, accept, ratio):
    """the residual floor: |F| below accept and the last step cut it by less than 1/ratio"""
    return bool(F_now < accept and F_now > ratio * F_prev)


def cut_factor(F_prev, F_now):
    """how many times a call cut |F|: infinite for 0, nan for a non-finite |F|"""
    return F_prev / F_now if F_now > 0 else (float("inf") if F_now == 0 else float("nan"))


def floor_cut(F_prev, F_now, cut):
    """the floor of a Newton run: the last call cut |F| by less than `cut` (0 turns it off); a non-finite |F| fires"""
    return bool(cut and not F_prev >= cut * F_now)


def floor_stop(Fs, accept, cut, dz=None, floor_dz=None):
    """the stop after a step: |F| is not below accept (the floor rule above covers that), the last call cut it by less than
    `cut`, and that step's max|dz| is at most floor_dz. A larger step is still in Newton's quadratic regime, where |F| falls
    to about c|F|^2, a cut under 10 while c|F| > 0.1. dz or floor_dz None: no guard; a non-finite |F| fires"""
    if not (len(Fs) >= 2 and not Fs[-1] < accept and floor_cut(Fs[-2], Fs[-1], cut)):
        return False
    return floor_dz is None or dz is None or not np.isfinite(Fs[-1]) or not dz > floor_dz


def gated(Fs, calls, F_gate, min_cut):
    """the stop rule of a long jump: "cut" when the last call cut |F| by less than min_cut, "gate" when |F| is not below
    F_gate after `calls` calls (0 turns a part off); a non-finite |F| fails both"""
    if min_cut and len(Fs) >= 2 and not Fs[-2] >= min_cut * Fs[-1]:
        return "cut"
    if calls and len(Fs) - 1 >= calls and not Fs[-1] < F_gate:
        return "gate"
    return None


def dec(hi, lo):
    return Decimal(float(hi)) + Decimal(float(lo))


def git_rev():
    r = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=8", "HEAD"], capture_output=True, text=True)
    return r.stdout.strip() or None


def extrapolate(zh, zl, D1, ph, pl, D2, D):
    """the secant predictor: z(D) = z1 + r (z1 - z2), r = (D - D1)/(D1 - D2), in double-double, from the converged states z1
    at D1 and z2 at D2 (r from the decimal D's, so that 0.0025/0.0005 is 5 and not 5 + 4e-15); returns z(D) and r"""
    r = float((Decimal(repr(D)) - Decimal(repr(D1))) / (Decimal(repr(D1)) - Decimal(repr(D2))))
    dh, dl = dd_add(zh, zl, -np.asarray(ph), -np.asarray(pl))
    return (*(np.array(x) for x in dd_axpy(r, dh, dl, zh, zl)), r)


def extrapolate_quad(zh, zl, D1, ph, pl, D2, qh, ql, D3, D):
    """the quadratic predictor: the parabola through the converged states z1, z2, z3 at D1, D2, D3 (the nearest D first), at D,
    z1 + a (z1 - z2) + b (z2 - z3) with P = (D - D1)(D - D2)/(D1 - D3), a = (D - D1)/(D1 - D2) + P/(D1 - D2), b = -P/(D2 - D3);
    a and b are formed from the decimal D's and applied as two doubles each, so that a non-dyadic weight costs no accuracy;
    returns z(D) and (a, b)"""
    d1, d2, d3, d = (Decimal(repr(x)) for x in (D1, D2, D3, D))
    P = (d - d1) * (d - d2) / (d1 - d3)
    a, b = (d - d1) / (d1 - d2) + P / (d1 - d2), -P / (d2 - d3)
    d12 = dd_add(zh, zl, -np.asarray(ph), -np.asarray(pl))
    d23 = dd_add(ph, pl, -np.asarray(qh), -np.asarray(ql))
    h, l = zh, zl
    for w, (dh, dl) in ((a, d12), (b, d23)):
        w0 = float(w)
        h, l = dd_axpy(w0, dh, dl, h, l)
        h, l = dd_axpy(float(w - Decimal(w0)), dh, dl, h, l)
    return np.array(h), np.array(l), (float(a), float(b))


def extrapolate_poly(zs, Ds, D):
    """the polynomial through the converged states zs[i] = (zh, zl) at Ds[i] (the nearest D first), at D: z1 + sum_i L_i (z_i - z1)
    with the Lagrange weights L_i formed from the decimal D's and applied as two doubles each (they sum to 1 with L_1 = 1 - sum);
    returns z(D) and the weights"""
    d = [Decimal(repr(float(x))) for x in Ds]
    x = Decimal(repr(float(D)))
    w = []
    for i in range(1, len(d)):
        L = Decimal(1)
        for j in range(len(d)):
            if j != i:
                L *= (x - d[j]) / (d[i] - d[j])
        w.append(L)
    h, l = np.array(zs[0][0]), np.array(zs[0][1])
    for L, (zh, zl) in zip(w, zs[1:]):
        dh, dl = dd_add(zh, zl, -np.asarray(zs[0][0]), -np.asarray(zs[0][1]))
        w0 = float(L)
        h, l = dd_axpy(w0, dh, dl, h, l)
        h, l = dd_axpy(float(L - Decimal(w0)), dh, dl, h, l)
    return np.array(h), np.array(l), [float(v) for v in w]


def start_state(zh, zl, meta, D=None, Delta0=None, prev=None, prev2=None, prev3=None):
    """the state to start from: D and Delta replaced when given (Delta0 a decimal string, split into its hi and lo words),
    and for a state saved by this script (its meta holds the valley angle iv) its plan and iv, to be reused. prev, the
    converged state at the D above this one's (zh, zl, meta of --prev), makes the start the secant predictor's z(D) from the
    two states instead of a copy of the first (the plan, iv and unknowns' layout are the first's; Delta0 still replaces Delta);
    prev2, the one at the D above that, makes it the parabola through the three; prev3, the one above that, the cubic through the four"""
    zh, zl, meta = np.array(zh), np.array(zl), dict(meta)
    if prev is not None:
        if D is None:
            raise SystemExit("--prev needs --D")
        ph, pl, pm = prev
        if len(ph) != len(zh) or int(pm["M"]) != int(meta["M"]) or list(pm["nodes"]) != list(meta["nodes"]):
            raise SystemExit("--prev is not a state of the same M and nodes")
        if float(pm["D"]) == float(meta["D"]):
            raise SystemExit("--prev is at the same D as the state")
        if prev2 is None:
            zh, zl, r = extrapolate(zh, zl, float(meta["D"]), ph, pl, float(pm["D"]), float(D))
            meta["secant"] = dict(r=r, D1=float(meta["D"]), D2=float(pm["D"]))
        else:
            qh, ql, qm = prev2
            if len(qh) != len(zh) or int(qm["M"]) != int(meta["M"]) or list(qm["nodes"]) != list(meta["nodes"]):
                raise SystemExit("--prev2 is not a state of the same M and nodes")
            if len({float(meta["D"]), float(pm["D"]), float(qm["D"])}) != 3:
                raise SystemExit("--prev2 is at the same D as another state")
            if prev3 is None:
                zh, zl, (a, b) = extrapolate_quad(zh, zl, float(meta["D"]), ph, pl, float(pm["D"]), qh, ql, float(qm["D"]), float(D))
                meta["quad"] = dict(a=a, b=b, D1=float(meta["D"]), D2=float(pm["D"]), D3=float(qm["D"]))
            else:
                rh, rl, rm = prev3
                if len(rh) != len(zh) or int(rm["M"]) != int(meta["M"]) or list(rm["nodes"]) != list(meta["nodes"]):
                    raise SystemExit("--prev3 is not a state of the same M and nodes")
                Ds = [float(meta["D"]), float(pm["D"]), float(qm["D"]), float(rm["D"])]
                if len(set(Ds)) != 4:
                    raise SystemExit("--prev3 is at the same D as another state")
                zh, zl, w = extrapolate_poly([(zh, zl), (ph, pl), (qh, ql), (rh, rl)], Ds, float(D))
                meta["quad"] = dict(w=w, Ds=Ds)
    elif prev2 is not None or prev3 is not None:
        raise SystemExit("--prev2 and --prev3 need --prev")
    if D is not None:
        meta["D"] = float(D)
    if Delta0 is not None:
        d = Decimal(Delta0)
        zh[-1], zl[-1] = float(d), float(d - Decimal(float(d)))
    tilted = "iv" in meta or "h" in meta
    iv = meta.get("iv")
    return zh, zl, meta, [list(g) for g in meta["segs"]] if tilted else None, None if iv is None else int(iv)


def map_gp(M, s0, L):
    """g'(s_j) of tau_map's arctan map at s_j = pi j / M, from 40 digits (as i1274/tilt_det.angles)"""
    import mpmath as mp
    import tau_map
    with mp.workdps(40):
        return [float(tau_map.g_and_gp(mp.pi * j / M, mp.mpf(s0), mp.mpf(L))[1]) for j in range(M)]


class Chart:
    """the tilted solver of one state: kernel solver, chart h and h', plan, and the profile of a state"""

    def __init__(self, zh, zl, meta, threads, A, kappa, mutate, tol_step, hmax, segs_t=None, iv=None, log=print):
        self.M, self.nodes, self.D = int(meta["M"]), list(meta["nodes"]), float(meta["D"])
        M = self.M
        kfreeze, match_node = meta.get("kfreeze"), meta.get("match_node")
        self.kt = int(meta.get("kt", 36))
        self.kc = int(meta.get("kc", meta.get("kcs", 60)))
        self.ks = int(meta.get("ks", 100))
        self.kfreeze = None if kfreeze is None else int(kfreeze)
        self.match_node = None if match_node is None else int(match_node)
        segs = [list(g) for g in meta["segs"]]
        # a designed chart (renode.py) carries its segment and its h, h' in the meta; the valley's chart is A, kappa, iv
        self.designed = "h" in meta
        valley = tuple(meta["valley"]) if self.designed else VALLEY
        self.b = next((i for i in range(len(self.nodes) - 1) if (self.nodes[i], self.nodes[i + 1]) == valley), None)
        if self.b is None:
            raise SystemExit(f"nodes {self.nodes} have no segment {list(valley)}")
        self.xa, self.xb = self.nodes[self.b], self.nodes[self.b + 1]
        if self.b != max(range(len(self.nodes) - 1), key=lambda i: len(segs[i])) and segs_t is None and not self.designed:
            raise SystemExit(f"the densest segment of an x-chart state is not the valley's {list(VALLEY)}")
        if self.designed:
            self.h, self.hp, self.iv = np.array(meta["h"], float), np.array(meta["hp"], float), None
        else:
            o = 2 * M + 4 * M * self.b
            c_a = np.asarray(zh[o + 3 * M:o + 4 * M]) + np.asarray(zl[o + 3 * M:o + 4 * M])
            self.h, self.hp, self.iv = tilt_chart(c_a, M, self.xa, A, kappa, iv)
            # numpy's exp, cos and FFT round differently between machines, and one ulp of h moves the tilted block's
            # residual from 1e-30 to 1e-16: a state that stores the h, h' it was solved with is read with those bits
            hx = None if IGNORE_STORED_H else meta.get("h_x")
            if (hx is not None and len(hx) == M and meta.get("iv") == self.iv and meta.get("A") == A
                    and meta.get("kappa") == kappa):
                hx, hpx = np.array(hx, float), np.array(meta["hp_x"], float)
                dev = max(np.abs(hx - self.h).max(), np.abs(hpx - self.hp).max())
                if not dev <= 1e-12 * A:
                    raise SystemExit(f"the stored h_x, hp_x differ from this chart's by {dev:.3e} (A {A:g})")
                self.h, self.hp = hx, hpx
        self.A, self.kappa, self.mutate = A, kappa, mutate
        # a stretched tau grid (meta map = [s0, L], tau_map.py's arctan map; #1302): its solver, and g' at the grid
        # points for set_tilt, which checks h' against h's derivative in theta there
        self.grid = meta.get("map")
        if self.grid is None:
            self.gp = None
            self.s = make_solver(self.D, M, nodes=self.nodes, kt=self.kt, kc=self.kc, ks=self.ks, threads=threads,
                                 kfreeze=self.kfreeze, match_node=self.match_node)
        else:
            import tau_map
            if self.kfreeze is not None:
                raise SystemExit("a mapped grid has no kfreeze (tau_map.make_solver_mapped)")
            s0, L = float(self.grid[0]), float(self.grid[1])
            self.gp = map_gp(M, s0, L)
            self.s = tau_map.make_solver_mapped(self.D, M, s0, L, nodes=self.nodes, kt=self.kt, kc=self.kc, ks=self.ks,
                                                threads=threads, match_node=self.match_node)
        self.set(0)
        if self.grid is not None and not meta.get("map_planned"):
            # a start of map_start.py carries the uniform grid's plan, and a mapped grid's top harmonics are stiffer
            # (an L 0.7 solve on the uniform plan overflowed, notes/LOW_D_SPEEDUP.md step 5): every segment is planned
            # on the start, once its residual is finite on a gate plan (tau_map_gain.gate_plan); the states saved after
            # carry map_planned and keep their plan
            from tau_map_gain import gate_plan
            t0 = time.time()
            plan, gate = gate_plan(self.s, zh, zl, segs, M, self.nodes, tol_step, hmax)
            if plan is None:
                raise SystemExit(f"mapped grid {self.grid}: {gate}")
            segs_t = [list(g) for g in plan]
            log(f"mapped grid {self.grid}: every segment planned on the start after the gate ({gate}), "
                f"{sum(len(g) - 1 for g in segs)} stored steps -> {sum(len(g) - 1 for g in segs_t)} "
                f"({time.time() - t0:.0f} s)")
        if segs_t is None:
            self.s.set_segs(segs)
            t0 = time.time()
            plan = self.s.plan(zh, zl, tol_step, hmax)
            segs_t = [list(g) for g in segs]
            segs_t[self.b] = list(plan[self.b])
            log(f"plan on the true chart: {len(segs[self.b]) - 1} steps in x -> {len(segs_t[self.b]) - 1} in xi "
                f"({time.time() - t0:.0f} s)")
        self.segs = [list(g) for g in segs_t]
        self.s.set_segs(self.segs)
        # the control runs the true chart's steps: planned on the mutated field the step size collapses (tilt_k2.py)
        if mutate:
            self.set(1)

    def replan(self, zh, zl, tol_step, hmax, every=False):
        """the valley segment replanned at the state itself, on the true chart; every: all segments, else the others
        keep their plan"""
        self.set(0)
        plan = self.s.plan(zh, zl, tol_step, hmax)
        segs = [list(g) for g in (plan if every else self.segs)]
        segs[self.b] = list(plan[self.b])
        self.segs = segs
        self.s.set_segs(self.segs)
        if self.mutate:
            self.set(1)

    def set(self, mutate):
        z0 = np.zeros_like(self.h)
        if self.gp is None:
            self.s.set_tilt(self.xa, self.xb, list(self.h), list(z0), list(self.hp), list(z0), mutate)
        else:
            self.s.set_tilt(self.xa, self.xb, list(self.h), list(z0), list(self.hp), list(z0), mutate, self.gp)

    def profile(self, zh, zl, mutate=""):
        return profile(self.s, zh, zl, self.segs, self.b, self.M, self.h, self.hp, chart=not self.mutate, mutate=mutate)

    def F(self, zh, zl):
        fh, fl = self.s.residual(zh, zl)
        F = float(np.abs(np.asarray(fh) + np.asarray(fl)).max())
        return F if np.isfinite(F) else float("inf")


# the fields of a Newton call's record that each logged step keeps (junk_call_check.py checks that junk_call's are here)
STEP_KEYS = ("dz", "lam", "dDelta", "piv", "t", "t_call", "t_res", "t_jac", "t_lu", "t_solve", "junk", "junk_sigma",
             "weak_kept_sigma", "junk_edge_sigma", "dz_full", "t_prod", "products", "gmres_converged", "changes", "damping",
             "trials", "theta")
CHORD_KEYS = ("chords", "chord_rejected", "chord_F", "chord_converged")


def chord_after(s, zh, zl, rec, tol, chord_from, chord_max, log, mutate=0):
    """After a Newton call whose step was taken whole (lam 1) and left max |F| below chord_from: chord steps with that
    call's LU, while each halves max |F| (Shamanskii's method: lowD_dd.chord_phase, as lowD_highM.py --chord_from).
    Returns (zh, zl, step): step is None when no chord step was taken (the state is then returned unchanged), else the
    fields of the row it makes (chords taken, chord_rejected, the |F| after each, chord_converged). mutate:
    chord_phase's controls. A chord evaluation that raises (a non-finite residual on a trial) ends the phase with the
    state it was given."""
    if not (chord_from and rec.get("lam") == 1.0):
        return zh, zl, None
    try:
        zc, zcl, recs, conv = lowD_dd.chord_phase(s, zh, zl, tol, chord_from, chord_max, log, mutate)
    except Exception as e:
        log(f"chord phase raised {type(e).__name__}: {e}; the state before it is kept")
        return zh, zl, None
    taken = [r for r in recs if r["accepted"]]
    if not taken:
        return zh, zl, None
    return np.asarray(zc), np.asarray(zcl), dict(chords=len(taken), chord_rejected=len(recs) - len(taken),
                                                 chord_F=[r["F_trial"] for r in taken], chord_converged=bool(conv),
                                                 dz=taken[-1]["dz"])


def junk_call(s, zh, zl, tol, w, delta_max, keep=False, max_halvings=10, jac="f64", edge=0, sigma_floor=0.0):
    """One Newton call with the f64 Jacobian whose step leaves the near-null centre directions alone: the part of the
    step in driver.junk_subspace (of the w weakest right singular directions, those whose Delta component is below
    delta_max) is removed, then newton_solve's Armijo search. The equations fix those directions only to about
    |F| / sigma, and Delta does not feel them; at M 384 below D 3.02 a pair of them sits at the f64 rounding floor, and
    the plain step along it is (u . F) / sigma, hundreds at a far start. keep: the control, the basis computed but the
    step kept whole (newton_solve's step). Returns (zh, zl, [record]) in newton_solve's record format, with the
    directions removed (junk), their singular values and the step's max|dz| before the removal (dz_full). jac: newton_step's
    Jacobian (f64g refines the f64 LU's step by GMRES with exact products). edge > 0: the record also holds the
    singular values of a second window of w + edge directions from the same LU, ascending (junk_edge_sigma), for the
    log only: the step is the w window's. Its first w agree with the w window's to the subspace iteration's accuracy,
    and the ones past w say whether the window ends in a gap. sigma_floor: a weak direction whose singular value is
    below it is removed whatever its Delta component (driver.junk_subspace); 0 removes by Delta content alone."""
    t0 = time.time()
    dh, dl, Fh, Fl, pmin, pmax, info = newton_step(s, zh, zl, jac)
    nF = dd_norm(Fh, Fl)
    base = dict(it=0, F=nF, piv=(pmin, pmax), **info)
    if nF < tol:
        return zh, zl, [dict(base, dz=dd_norm(dh, dl), Delta=float(zh[-1]), t=round(time.time() - t0, 1))]
    V, sk, sd = junk_subspace(s, w, delta_max, sigma_floor=sigma_floor)
    full = dd_norm(dh, dl)
    if keep:
        sh, sl = np.asarray(dh), np.asarray(dl)                   # newton_solve's step, low parts kept
    else:
        d = np.asarray(dh) + np.asarray(dl)
        sh, sl = d - V @ (V.T @ d), np.zeros_like(d)
    n0 = rnorm(Fh, Fl)
    lam = 1.0
    junk = dict(junk=int(V.shape[1]), junk_sigma=[float(x) for x in sk], weak_kept_sigma=[float(x) for x in sd],
                dz_full=full, junk_keep=keep)
    if edge > 0:
        _, ek, ed = junk_subspace(s, w + edge, delta_max, sigma_floor=sigma_floor)
        junk["junk_edge_sigma"] = sorted(float(x) for x in list(ek) + list(ed))
    trials = []                                                  # each trial's lam and |F|_2 against the start's
    junk["trials"] = trials
    for _ in range(max_halvings + 1):
        th, tl = dd_add(zh, zl, sh * lam, sl * lam)
        Th, Tl = s.residual(th, tl)
        n1 = rnorm(Th, Tl)
        trials.append(dict(lam=lam, F2=n1, F2_0=n0))
        if np.isfinite(n1) and n1 <= (1 - 1e-4 * lam) * n0:      # newton_solve's Armijo rule (armijo 1e-4)
            return th, tl, [dict(base, **junk, dz=dd_norm(sh, sl), lam=lam, dDelta=float(sh[-1] + sl[-1]) * lam,
                                 Delta=float(th[-1]), t=round(time.time() - t0, 1))]
        lam *= 0.5
    return zh, zl, [dict(base, **junk, failed="line search", Delta=float(zh[-1]), t=round(time.time() - t0, 1))]


def solve(a):
    state, outdir = a.state, a.out_dir
    require_raw(os.path.join(outdir, "x"), allow=a.allow_unraw)
    zh, zl, meta, segs_t, iv = start_state(*load(state), a.D, a.Delta0, load(a.prev) if a.prev else None,
                                                  load(a.prev2) if a.prev2 else None)
    M, D = int(meta["M"]), float(meta["D"])
    base = f"{a.tag}{'_nochart' if a.mutate else ''}_D{lowD_dd.dname(D)}_M{M}"
    path = lambda ext: os.path.join(outdir, base + ext)  # noqa: E731
    os.makedirs(outdir, exist_ok=True)
    logf = open(path(".log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    t0 = time.time()
    fp = lowD_dd.start_fingerprint(zh, zl, [meta["segs"], a.A, a.kappa, a.mutate, a.D, a.Delta0]
                                   + (["replan", a.tol_step, a.hmax] if a.replan else [])
                                   + (["replan_all"] if a.replan_all else [])
                                   + (["prev", os.path.basename(a.prev)] if a.prev else [])
                                   + (["prev2", os.path.basename(a.prev2)] if a.prev2 else [])
                                   + (["junk", a.junk, a.junk_delta_max, a.junk_keep] if a.junk else [])
                                   + (["junk_sigma_floor", a.junk_sigma_floor] if a.junk and a.junk_sigma_floor else [])
                                   + (["chord", a.chord_from, a.chord_max, a.chord_mutate] if a.chord_from else [])
                                   + (["jac", a.jac] if a.jac != "f64" else [])
                                   + (["damping", a.damping, a.nleq_mutate] if a.damping != "armijo" else []))
    res = None if a.no_resume else lowD_dd.resume_checkpoint(path("_ckpt.npz"), fp, log)
    Fs, rows = [], []
    if res is not None:
        zh, zl, mc = res
        zh, zl = np.asarray(zh), np.asarray(zl)
        Fs, segs_t, iv = mc["Fs"], mc["segs"], mc.get("iv")
        rows = [json.loads(ln) for ln in open(path(".jsonl")) if ln.strip()][:len(Fs)]
        log(f"resuming from the checkpoint after {len(Fs) - 1} steps")
    else:
        for ext in (".jsonl",):
            if os.path.exists(path(ext)):
                os.replace(path(ext), path(ext) + ".old")
    log(f"{base}: {state}, mutate {a.mutate or 'none'}, threads {a.threads}, A {a.A:g}, jac {a.jac}, hp rev {git_rev()}")
    if "secant" in meta:
        sc = meta["secant"]
        log(f"secant start from D {sc['D1']} ({os.path.basename(state)}) and D {sc['D2']} ({os.path.basename(a.prev)}): "
            f"r {sc['r']:.12g}")
    if "quad" in meta:
        qd = meta["quad"]
        log(f"quadratic start from D {qd['D1']} ({os.path.basename(state)}), D {qd['D2']} ({os.path.basename(a.prev)}) and D "
            f"{qd['D3']} ({os.path.basename(a.prev2)}): a {qd['a']:.12g}, b {qd['b']:.12g}")
    ch = Chart(zh, zl, meta, a.threads, a.A, a.kappa, 1 if a.mutate else 0, a.tol_step, a.hmax, segs_t, iv, log)
    old_steps, t_replan = len(ch.segs[ch.b]) - 1, None
    old_counts = [len(g) - 1 for g in ch.segs]
    if a.replan and res is None:
        t1 = time.time()
        ch.replan(zh, zl, a.tol_step, a.hmax, every=a.replan_all)
        t_replan = time.time() - t1
        log(f"replan at the state: {old_steps} tilted steps -> {len(ch.segs[ch.b]) - 1} ({t_replan:.0f} s), A {a.A:g}")
        if a.replan_all:
            new_counts = [len(g) - 1 for g in ch.segs]
            log(f"every segment replanned: steps per segment {old_counts} -> {new_counts} ({sum(old_counts)} -> "
                f"{sum(new_counts)})")
    meta_c = dict(D=D, M=M, nodes=ch.nodes, kt=ch.kt, kc=ch.kc, ks=ch.ks, kfreeze=ch.kfreeze, match_node=ch.match_node,
                  segs=ch.segs, iv=ch.iv, A=a.A, kappa=a.kappa, mutate=a.mutate, start=fp, state=os.path.basename(state),
                  prev=os.path.basename(a.prev) if a.prev else None, prev2=os.path.basename(a.prev2) if a.prev2 else None)
    if ch.grid is not None:
        meta_c["map"] = [float(v) for v in ch.grid]
        meta_c["map_planned"] = True
    if ch.designed:
        meta_c.update({k: meta[k] for k in ("valley", "h", "hp", "design", "map_start") if k in meta})
        meta_c.pop("iv")
    else:
        meta_c.update(h_x=[float(x) for x in ch.h], hp_x=[float(x) for x in ch.hp])

    def row(it, step=None):
        t1 = time.time()
        F = ch.F(zh, zl)
        pr = ch.profile(zh, zl, a.sabotage)
        r = dict(it=it, F=F, Delta=float(zh[-1]), Delta_str=str(dec(zh[-1], zl[-1])), Delta_lo=float(zl[-1]),
                 **{k: v for k, v in pr.items() if k != "finite"}, finite=pr["finite"], wall_s=round(time.time() - t0, 1),
                 rss_mb=lowD_dd.peak_rss_mb(), load=lowD_dd.load_avg())
        if step:
            r.update(step)
        with open(path(".jsonl"), "a") as f:
            f.write(json.dumps(r) + "\n")
        fm = lambda v, f: "-" if v is None else format(v, f)  # noqa: E731
        log(f"state {it}: |F| {F:.2e} Delta {zh[-1]:.16f} ({zl[-1]:+.2e}); {r['steps']} tilted steps, margin "
            f"{fm(r['margin_min'], '.3e')}, min(c-x) {fm(r['gap_min'], '.3e')}, <c-x> {fm(r['mean_min'], '.4f')}, "
            f"end rel {r['end_rel']:.2e} ({time.time() - t1:.0f} s)")
        return r

    def log_floor_cut():
        dD = rows[-1].get("dDelta")
        log(f"|F| {Fs[-2]:.2e} -> {Fs[-1]:.2e}: the call cut max|F| by {cut_factor(Fs[-2], Fs[-1]):.3g}, less than "
            f"{a.floor_cut:g}: the floor, bound reached max|F| {Fs[-1]:.2e}, Delta {rows[-1]['Delta_str']}"
            + ("" if dD is None else f", last step dDelta {dD:+.2e}"))

    if not rows:
        r0 = row(0)
        rows.append(r0)
        Fs.append(r0["F"])
    reason = None
    if a.D is not None and not np.isfinite(Fs[0]):
        reason = "nonfinite start"
        log("the start's residual is not finite on the reused plan: no Newton step")
    elif res is None and a.start_max and not Fs[0] < a.start_max:
        reason = "start"
        log(f"the start's |F| {Fs[0]:.2e} is not below {a.start_max:g}: no Newton call")
    elif res is not None and floor_stop(Fs, a.accept, a.floor_cut, rows[-1].get("dz"), a.floor_dz or None):
        reason = "floor_cut"
        log_floor_cut()
    lams = []
    hist = []
    calls = 0
    carry = None  # nleq: what the next call's lam prediction needs (not kept in the checkpoint)
    while len(Fs) - 1 < a.it_max and reason is None:
        if Fs[-1] < a.tol and not a.no_tol_check:
            reason = "tol"
            log(f"|F| {Fs[-1]:.2e} < {a.tol:g}: no Newton call")
            break
        k = len(Fs)
        log(f"Newton call {k} of at most {a.it_max}")
        calls += 1
        try:
            if a.damping == "nleq":
                zh2, zl2, rec1, carry = nleq.call(ch.s, zh, zl, prev=carry, jac=a.jac, mutate=a.nleq_mutate, log=log)
                h1 = [rec1]
                log(f"nleq call: max|F| {rec1['F']:.3e}, max|dz| {rec1['dz']:.3e}, "
                    + (f"lam {rec1['lam']:.4g}, theta {rec1['theta']:.4g}" if "lam" in rec1 else rec1.get("failed", ""))
                    + f", {len(rec1['trials'])} trials")
            elif a.junk:
                zh2, zl2, h1 = junk_call(ch.s, zh, zl, a.tol, a.junk, a.junk_delta_max, keep=a.junk_keep, jac=a.jac,
                                         edge=a.junk_edge, sigma_floor=a.junk_sigma_floor)
                j = h1[-1]
                log(f"junk-frozen step: {j.get('junk', 0)} directions removed (sigma "
                    + ", ".join(f"{x:.1e}" for x in j.get("junk_sigma", [])) + "), weak ones with Delta content solved ("
                    + ", ".join(f"{x:.1e}" for x in j.get("weak_kept_sigma", [])) + f"); max|dz| {j.get('dz_full', 0):.3e} "
                    + (f"-> {j['dz']:.3e}" if "dz" in j else "") + (" (control: kept)" if a.junk_keep else "")
                    + ("; edge window (" + ", ".join(f"{x:.2e}" for x in j["junk_edge_sigma"]) + ")"
                       if "junk_edge_sigma" in j else ""))
            else:
                # f64g: no dd finish, whose exact retry is the dense path that M 320 refuses
                zh2, zl2, h1 = newton_solve(ch.s, zh, zl, tol=a.tol, it_max=1, verbose=True, jac=a.jac,
                                            **({} if a.jac == "f64" else dict(dd_finish=False)))
        except Exception as e:  # the control's non-finite residual can end the kernel call
            log(f"newton_solve raised {type(e).__name__}: {e}")
            reason = f"raised {type(e).__name__}"
            break
        rec = h1[-1] if h1 else {}
        hist += h1
        if "failed" in rec:
            reason = rec["failed"]
            log(f"no step: {reason}")
            break
        changed = not (np.array_equal(zh2, zh) and np.array_equal(zl2, zl))
        zh, zl = np.asarray(zh2), np.asarray(zl2)
        step = {x: rec[x] for x in STEP_KEYS if x in rec}
        if "lam" not in rec:
            reason = "tol"
        if changed:
            r = row(k, step)
            rows.append(r)
            Fs.append(r["F"])
            save(path("_ckpt.npz"), zh, zl, dict(meta_c, Fs=Fs, it=k))
        if reason:
            break
        lams.append(rec["lam"])
        if not Fs[-1] < a.accept and floor_cut(Fs[-2], Fs[-1], a.floor_cut) and not floor_stop(
                Fs, a.accept, a.floor_cut, rows[-1].get("dz"), a.floor_dz or None):
            log(f"|F| {Fs[-2]:.2e} -> {Fs[-1]:.2e}: a cut of {cut_factor(Fs[-2], Fs[-1]):.3g} with max|dz| "
                f"{rows[-1]['dz']:.2e} above {a.floor_dz:g} is not a floor (Newton's quadratic regime); the run goes on")
        if at_floor(Fs[-2], Fs[-1], a.accept, a.floor_ratio):
            reason = "floor"
            log(f"|F| {Fs[-2]:.1e} -> {Fs[-1]:.1e}: below {a.accept:g} and cut by less than {1 / a.floor_ratio:g}: the "
                "residual floor")
        elif floor_stop(Fs, a.accept, a.floor_cut, rows[-1].get("dz"), a.floor_dz or None):
            reason = "floor_cut"
            log_floor_cut()
        elif not Fs[-1] < a.tol and (why := gated(Fs, a.gate_calls, a.gate_F, a.min_cut)):
            reason = why
            log(f"|F| {Fs[-2]:.1e} -> {Fs[-1]:.1e} at call {len(Fs) - 1}: the jump's stop rule ({why}; min cut {a.min_cut:g}, "
                f"|F| below {a.gate_F:g} after {a.gate_calls} calls)")
        elif not Fs[-1] < a.tol and stalled(Fs[:-1], Fs[-1], a.stall, a.stall_factor):
            reason = "stall"
            log(f"|F| {Fs[-1 - a.stall]:.1e} -> {Fs[-1]:.1e} over {a.stall} accepted steps: a stall")
        elif len(lams) >= 2 and max(lams[-2:]) <= a.stop_lam:
            reason = "stop_lam"
            log(f"two steps with line-search factors {lams[-2]:g}, {lams[-1]:g} <= {a.stop_lam:g}")
        if reason is None and a.chord_from and Fs[-1] < a.chord_from and not Fs[-1] < a.tol and len(Fs) - 1 < a.it_max:
            zh, zl, cs = chord_after(ch.s, zh, zl, rec, a.tol, a.chord_from, a.chord_max, log, a.chord_mutate)
            if cs is not None:
                k = len(Fs)
                log(f"chord steps after call {k - 1}: {cs['chords']} taken, {cs['chord_rejected']} rejected")
                r = row(k, cs)
                rows.append(r)
                Fs.append(r["F"])
                save(path("_ckpt.npz"), zh, zl, dict(meta_c, Fs=Fs, it=k))
    if reason is None:
        reason = "it_max"
    converged = reason in ("floor", "tol")
    last = rows[-1]
    own = None
    if converged and not a.mutate:
        # the plan is a start-state property; a converged state must not need more steps than the plan it was solved on
        own = len(ch.s.plan(zh, zl, a.tol_step, a.hmax)[ch.b]) - 1
        log(f"the converged state's own plan: {own} tilted steps, {last['steps']} used")
    res = dict(state=os.path.basename(state), D=D, M=M, mutate=a.mutate or "none", A=a.A, kappa=a.kappa, jac=a.jac, junk=a.junk,
               junk_delta_max=a.junk_delta_max if a.junk else None, junk_keep=a.junk_keep,
               junk_sigma_floor=a.junk_sigma_floor if a.junk else None, chord_from=a.chord_from or None,
               chord_max=a.chord_max if a.chord_from else None, chord_mutate=a.chord_mutate if a.chord_from else None,
               chord_rows=sum(1 for r in rows if "chords" in r), converged=converged,
               reason=reason, Delta=last["Delta"], Delta_str=last["Delta_str"], F=last["F"], steps_taken=len(Fs) - 1,
               steps_tilted=last["steps"], margin_min=min((r["margin_min"] for r in rows if r["margin_min"] is not None),
                                                          default=None),
               gap_min=min((r["gap_min"] for r in rows if r["gap_min"] is not None), default=None),
               mean_min=min((r["mean_min"] for r in rows if r["mean_min"] is not None), default=None),
               end_rel=last["end_rel"], F_start=Fs[0], Delta_start=rows[0]["Delta_str"], accept=a.accept,
               floor_ratio=a.floor_ratio, floor_cut=a.floor_cut, tol=a.tol, tol_step=a.tol_step, hmax=a.hmax, kt=ch.kt,
               kc=ch.kc, ks=ch.ks, threads=a.threads, wall_s=round(time.time() - t0, 1), peak_rss_mb=lowD_dd.peak_rss_mb(), rev=git_rev(),
               rows=len(rows), Delta0=a.Delta0, prev=os.path.basename(a.prev) if a.prev else None,
               prev2=os.path.basename(a.prev2) if a.prev2 else None, quad=meta.get("quad"),
               secant_r=meta.get("secant", {}).get("r"), own_plan_steps=own, newton_calls=calls, replan=a.replan,
               plan_steps_before=old_steps, replan_s=None if t_replan is None else round(t_replan, 1),
               replan_all=a.replan_all, seg_steps_before=old_counts, seg_steps=[len(g) - 1 for g in ch.segs],
               final={k: last[k] for k in ("margin_min", "margin_xi", "margin_theta_index", "gap_min", "gap_xi", "gap_theta_index",
                                           "mean_min", "end_rel") if k in last})
    json.dump(res, open(path(".json"), "w"), indent=1)
    save(path(".npz" if converged else "_fail.npz"), zh, zl, dict(meta_c, Delta=float(zh[-1])))
    log(f"{base}: {reason}, converged {converged}, Delta {res['Delta_str']}, |F| {res['F']:.2e}, {res['steps_taken']} "
        f"steps, {res['wall_s']:.0f} s")
    return 0 if converged else 1


def selftest(a):
    """the logging against references that share only the state: bars written before the first run"""
    ref = a.ref_dir
    zh, zl, meta = load(a.state)
    zh, zl = np.asarray(zh), np.asarray(zl)
    if int(meta["M"]) != 320:
        raise SystemExit("--selftest runs on the M 320 state of D 3.04315")
    p1 = json.load(open(os.path.join(ref, "p1_D3.043150", "valley_fit.json")))
    p2 = json.load(open(os.path.join(ref, "p2", "tilt_D3.043150.json")))
    k2 = json.load(open(os.path.join(ref, "k2", "k2b_M320.json")))
    rel = lambda x, y: abs(x - y) / abs(y)  # noqa: E731
    checks = []

    # h = 0, the stored x plan: the x chart's own valley profile (p1_valley_profile.py, 13235 steps)
    t0 = time.time()
    ch0 = Chart(zh, zl, meta, a.threads, 0.0, a.kappa, 0, 1e-30, 0.05, segs_t=[list(g) for g in meta["segs"]])
    r0 = ch0.profile(zh, zl, a.mutate)
    checks += [("h=0 steps", r0["steps"], p1["steps"], r0["steps"] == p1["steps"]),
               ("h=0 min(c-x)", r0["gap_min"], p1["gap"], rel(r0["gap_min"], p1["gap"]) <= 1e-6),
               ("h=0 least <c-x>", r0["mean_min"], p1["mean_c_minus_x_min_over_segment"],
                rel(r0["mean_min"], p1["mean_c_minus_x_min_over_segment"]) <= 1e-9),
               ("h=0 end |diff|", r0["end_abs"], p1["end_mismatch"], r0["end_abs"] <= 1e-19)]
    print(f"h = 0 profile {time.time() - t0:.0f} s", flush=True)

    # the tilt: scipy's DOP853 margin (p2) and tilt_k2's block
    t0 = time.time()
    ch = Chart(zh, zl, meta, a.threads, 1.45e-3, 5.5, 0, 1e-30, 0.05)
    r = ch.profile(zh, zl, a.mutate)
    chart = a.mutate != "chart"
    if not chart:
        r = profile(ch.s, zh, zl, ch.segs, ch.b, ch.M, ch.h, ch.hp, chart=False)
    checks += [("tilted steps", r["steps"], k2["steps_tilted"], r["steps"] == k2["steps_tilted"]),
               ("margin", r["margin_min"], p2["margin_min"], rel(r["margin_min"], p2["margin_min"]) <= 5e-2),
               ("least <c-x>", r["mean_min"], p1["mean_c_minus_x_min_over_segment"],
                rel(r["mean_min"], p1["mean_c_minus_x_min_over_segment"]) <= 1e-2),
               ("end rel", r["end_rel"], k2["end_rel"], rel(r["end_rel"], k2["end_rel"]) <= 1e-3)]
    print(f"tilted profile {time.time() - t0:.0f} s", flush=True)

    # the floor rule (accept 1e-20, ratio 0.1) on planted |F| pairs: it stops below accept after a cut by less than
    # 10 times, goes on after a cut by more than 10 times, and goes on above accept however small the cut
    rule = (lambda f0, f1: True) if a.mutate == "rule" else (lambda f0, f1: at_floor(f0, f1, 1e-20, 0.1))
    checks += [(f"rule: {f0:g} -> {f1:g} {'stops' if want else 'goes on'}", rule(f0, f1), want, rule(f0, f1) is want)
               for f0, f1, want in ((1e-21, 6e-22, True), (1e-21, 1e-25, False), (1e-15, 1e-18, False), (1e-9, 6e-10, False))]
    ok = all(c[3] for c in checks)
    for name, got, want, good in checks:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {got} (reference {want})")
    print("selftest", "passed" if ok else "FAILED", f"(mutate {a.mutate or 'none'})")
    return 0 if ok else 1


def selftest_reuse(a):
    """the start at a new D, on a converged tilted state (--selftest_reuse STATE.npz RESULT_DIR; the state is P1's M 320
    state at D 3.04315 and RESULT_DIR holds its result json). Bars written before the run:
    - replacing nothing: the start |F| is the stored one (relative 1e-6), the tilted steps and Delta are the stored ones, and
      the margin is the stored final row's (relative 1e-12): the reused plan and valley angle reproduce the state;
    - Delta + 1e-6 and D + 1e-4 (each alone) give a finite |F| of at least 1e-12 (the floor is 5e-29): the overrides reach
      the solver. --mutate=noD or noDelta drops one override, and its check then fails."""
    res = json.load(open(os.path.join(a.out_dir, "pilot_D3.043150_M320.json")))
    last = [json.loads(ln) for ln in open(os.path.join(a.out_dir, "pilot_D3.043150_M320.jsonl")) if ln.strip()][-1]
    zh0, zl0, meta0 = load(a.state)
    checks = []
    shift = str(Decimal(res["Delta_str"]) + Decimal("1e-6"))
    for name, D, Delta0 in (("same", None, None), ("Delta + 1e-6", None, shift), ("D + 1e-4", res["D"] + 1e-4, None)):
        if (a.mutate == "noD" and D is not None) or (a.mutate == "noDelta" and Delta0 is not None):
            D, Delta0 = None, None
        zh, zl, meta, segs_t, iv = start_state(zh0, zl0, meta0, D, Delta0)
        t0 = time.time()
        ch = Chart(zh, zl, meta, a.threads, res["A"], res["kappa"], 0, res["tol_step"], res["hmax"], segs_t, iv)
        F = ch.F(zh, zl)
        r = ch.profile(zh, zl) if np.isfinite(F) else dict(steps=0, margin_min=None)
        print(f"{name}: |F| {F:.3e}, {r['steps']} steps ({time.time() - t0:.0f} s)", flush=True)
        if name == "same":
            checks += [("same: |F| is the stored", F, res["F"], abs(F - res["F"]) <= 1e-6 * res["F"]),
                       ("same: tilted steps", r["steps"], res["steps_tilted"], r["steps"] == res["steps_tilted"]),
                       ("same: Delta", str(dec(zh[-1], zl[-1])), res["Delta_str"], str(dec(zh[-1], zl[-1])) == res["Delta_str"]),
                       ("same: margin", r["margin_min"], last["margin_min"],
                        abs(r["margin_min"] - last["margin_min"]) <= 1e-12 * abs(last["margin_min"])),
                       ("same: iv", ch.iv, meta0["iv"], ch.iv == meta0["iv"])]
        else:
            checks.append((f"{name}: |F| finite and above 1e-12", F, ">= 1e-12", bool(np.isfinite(F) and F >= 1e-12)))
    ok = all(c[3] for c in checks)
    for name, got, want, good in checks:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {got} (reference {want})")
    print("selftest_reuse", "passed" if ok else "FAILED", f"(mutate {a.mutate or 'none'})")
    return 0 if ok else 1


def selftest_chart(a):
    """the stored chart (--selftest_chart STATE.npz -, an x-chart state): Chart reads h_x, hp_x from the meta when they
    are its chart's (same M, iv, A and kappa) and within 1e-12 A of the rebuilt h, h', and refuses them beyond that.
    Bars: rebuilt values moved by one ulp come back bit for bit; moved by 1e-9 A they are refused; with no h_x the chart
    is the rebuilt one. --mutate=noh ignores the stored values, and the first check then fails."""
    global IGNORE_STORED_H
    IGNORE_STORED_H = a.mutate == "noh"
    zh, zl, meta = load(a.state)
    zh, zl, meta, segs_t, iv = start_state(zh, zl, meta)
    if "h" in meta or iv is None:
        raise SystemExit("--selftest_chart needs an x-chart state saved by pilot.py (its meta holds iv)")
    meta = {k: v for k, v in meta.items() if k not in ("h_x", "hp_x")}
    A, kappa = float(meta.get("A", 1.45e-3)), float(meta.get("kappa", 5.5))
    meta.update(A=A, kappa=kappa)
    ch0 = Chart(zh, zl, meta, 1, A, kappa, 0, 1e-30, 0.05, segs_t, iv)
    up = lambda v: np.nextafter(v, np.inf)  # noqa: E731
    ch1 = Chart(zh, zl, dict(meta, h_x=list(up(ch0.h)), hp_x=list(up(ch0.hp))), 1, A, kappa, 0, 1e-30, 0.05, segs_t, iv)
    try:
        Chart(zh, zl, dict(meta, h_x=list(ch0.h + 1e-9 * A), hp_x=list(ch0.hp)), 1, A, kappa, 0, 1e-30, 0.05, segs_t, iv)
        refused = False
    except SystemExit:
        refused = True
    checks = [("one ulp up is read bit for bit", bool(np.array_equal(ch1.h, up(ch0.h)) and np.array_equal(ch1.hp, up(ch0.hp)))),
              ("1e-9 A off is refused", refused),
              ("no h_x: the rebuilt chart", bool(np.array_equal(ch0.h, tilt_chart(None, ch0.M, ch0.xa, A, kappa, ch0.iv)[0])))]
    for name, good in checks:
        print(f"{'ok  ' if good else 'FAIL'} {name}")
    ok = all(c[1] for c in checks)
    print("selftest_chart", "passed" if ok else "FAILED", f"(mutate {a.mutate or 'none'})")
    return 0 if ok else 1


def selftest_map(a):
    """the stretched-grid path (--selftest_map STATE.npz -, a designed-chart state, #1302): the state with meta map
    [s0, 1], the identity map, gives the uniform solver's residual bit for bit (hi and lo words) on the state's stored
    plan, through tau_map.make_solver_mapped and set_tilt with g' = 1. --mutate=mapL uses L = 1 - 2^-40 instead (its h' error,
    about 4e-15, passes set_tilt's bar), and the comparison must then fail."""
    zh, zl, meta = load(a.state)
    if "h" not in meta or meta.get("map") is not None:
        raise SystemExit("--selftest_map needs a designed-chart state on the uniform grid")
    segs_t = [list(g) for g in meta["segs"]]
    L = 1.0 - 2.0 ** -40 if a.mutate == "mapL" else 1.0
    out = []
    for m in (meta, dict(meta, map=[1.94, L])):
        ch = Chart(zh, zl, m, a.threads, 0.0, 0.0, 0, 1e-30, 0.05, segs_t, None)
        fh, fl = ch.s.residual(zh, zl)
        out.append((np.asarray(fh), np.asarray(fl)))
    same = bool(np.array_equal(out[0][0], out[1][0]) and np.array_equal(out[0][1], out[1][1]))
    diff = float(np.abs((out[0][0] - out[1][0]) + (out[0][1] - out[1][1])).max())
    F = float(np.abs(out[0][0] + out[0][1]).max())
    print(f"{'ok  ' if same else 'FAIL'} map [1.94, {L!r}] against the uniform grid: residual bit for bit {same} "
          f"(max difference {diff:.3e}, uniform max|F| {F:.3e}, {len(out[0][0])} rows)")
    print("selftest_map", "passed" if same else "FAILED", f"(mutate {a.mutate or 'none'})")
    return 0 if same else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out_dir", help="the output folder, or with --selftest the reference folder (I1153-mac)")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--selftest_reuse", action="store_true")
    ap.add_argument("--selftest_chart", action="store_true")
    ap.add_argument("--selftest_map", action="store_true")
    ap.add_argument("--D", type=float, help="the D to solve at, from the converged tilted state of the D above")
    ap.add_argument("--Delta0", help="Delta at the start, a decimal string")
    ap.add_argument("--prev", help="with --D: the converged state at the D above STATE's; the start is the secant predictor "
                    "z(D) = z1 + r (z1 - z2) from the two (Delta0 replaces its Delta)")
    ap.add_argument("--prev2", help="with --prev: the converged state at the D above that one's; the start is the parabola "
                    "through the three states")
    ap.add_argument("--mutate", default="", help="solve: nochart; selftest: idx, chart or rule; selftest_reuse: noD or noDelta; selftest_chart: noh")
    ap.add_argument("--threads", type=int, default=10)
    ap.add_argument("--tag", default="pilot")
    ap.add_argument("--it_max", type=int, default=8)
    ap.add_argument("--tol", type=float, default=1e-28)
    ap.add_argument("--accept", type=float, default=1e-20)
    ap.add_argument("--floor_ratio", type=float, default=0.1)
    ap.add_argument("--floor_dz", type=float, default=1e-12, help="the floor rule fires only on a step with max|dz| at "
                    "most this (0: no guard)")
    ap.add_argument("--floor_cut", type=float, default=10, help="stop when a call cuts |F| by less than this factor, not "
                    "converged (reason floor_cut; 0: off)")
    ap.add_argument("--stall", type=int, default=3)
    ap.add_argument("--stall_factor", type=float, default=0.5)
    ap.add_argument("--stop_lam", type=float, default=0.125)
    ap.add_argument("--min_cut", type=float, default=0, help="stop when a call cuts |F| by less than this factor (0: off)")
    ap.add_argument("--gate_calls", type=int, default=0, help="stop when |F| is not below --gate_F after this many calls (0: off)")
    ap.add_argument("--gate_F", type=float, default=1e-3)
    ap.add_argument("--start_max", type=float, default=0, help="end a fresh run before any Newton call when the start's |F| is not "
                    "below this (reason start; 0: off)")
    ap.add_argument("--A", type=float, default=1.45e-3)
    ap.add_argument("--kappa", type=float, default=5.5)
    ap.add_argument("--tol_step", type=float, default=1e-30)
    ap.add_argument("--hmax", type=float, default=0.05)
    ap.add_argument("--no_resume", action="store_true")
    ap.add_argument("--no_tol_check", action="store_true", help="control: call Newton before testing |F| < tol")
    ap.add_argument("--replan", action="store_true", help="replan the tilted segment at the start state itself")
    ap.add_argument("--replan_all", action="store_true", help="with --replan, every segment replanned at the state, not "
                    "only the tilted one")
    ap.add_argument("--jac", choices=JACS, default="f64", help="newton_step's Jacobian: f64 (the f64 LU's step), f64g (that step "
                    "refined by GMRES with exact products J v, driver.GMRES), ...; dd needs the dense path (M <= dense_m_max)")
    ap.add_argument("--junk", type=int, default=0, help="each Newton call leaves the near-null centre directions alone: "
                    "of the JUNK weakest right singular directions, those without Delta content are removed from the step "
                    "(junk_call; 0: newton_solve's step)")
    ap.add_argument("--junk_delta_max", type=float, default=1e-9, help="with --junk: a direction whose Delta component is "
                    "below this is removed")
    ap.add_argument("--junk_sigma_floor", type=float, default=0.0, help="with --junk: a direction whose singular value is "
                    "below this is removed whatever its Delta component, as below the LU's rounding its vector is rounding "
                    "too (0: by Delta content alone)")
    ap.add_argument("--damping", choices=("armijo", "nleq"), default="armijo", help="armijo: newton_solve's search on "
                    "|F|_2; nleq: the error-oriented damping of NLEQ-ERR (nleq.py), each trial one residual and one solve "
                    "with the step's LU")
    ap.add_argument("--nleq_mutate", choices=("", "sign"), default="", help="with --damping nleq, the control: the Newton "
                    "step's sign flipped, so no trial may pass")
    ap.add_argument("--junk_keep", action="store_true", help="with --junk, the control: the directions are computed but the "
                    "step is kept whole")
    ap.add_argument("--junk_edge", type=int, default=0, help="with --junk, log the singular values of a window of JUNK + "
                    "JUNK_EDGE directions beside each step's (junk_edge_sigma; the step is unchanged)")
    ap.add_argument("--chord_from", type=float, default=0.0, help="after a Newton call taken whole (lam 1) that leaves max "
                    "|F| below this, chord steps with its LU while each halves |F| (chord_after; logged as one row; 0, the "
                    "default: off). Not with --junk, whose step leaves near-null directions out, or --damping nleq")
    ap.add_argument("--chord_max", type=int, default=20, help="with --chord_from: chord steps per phase at most")
    ap.add_argument("--chord_mutate", type=int, choices=(0, 1, 2), default=0, help="with --chord_from, the controls: 1 "
                    "flips the chord step's sign (every trial must be rejected), 2 also takes it without the test")
    ap.add_argument(FLAG, dest="allow_unraw", action="store_true", help=HELP)
    a = ap.parse_args()
    if a.chord_from and (a.junk or a.damping != "armijo"):
        ap.error("--chord_from is not for --junk or --damping nleq")
    a.ref_dir = a.out_dir
    if a.selftest_map:
        if a.mutate not in ("", "mapL"):
            ap.error("--selftest_map takes --mutate mapL")
        sys.exit(selftest_map(a))
    if a.selftest_chart:
        if a.mutate not in ("", "noh"):
            ap.error("--selftest_chart takes --mutate noh")
        sys.exit(selftest_chart(a))
    if a.selftest_reuse:
        if a.mutate not in ("", "noD", "noDelta"):
            ap.error("--selftest_reuse takes --mutate noD or noDelta")
        sys.exit(selftest_reuse(a))
    if a.selftest:
        if a.mutate not in ("", "idx", "chart", "rule"):
            ap.error("--selftest takes --mutate idx, chart or rule")
        a.sabotage = a.mutate
        sys.exit(selftest(a))
    if a.mutate not in ("", "nochart"):
        ap.error("--mutate takes nochart")
    if a.replan and (a.D is not None or a.Delta0 is not None or a.mutate):
        ap.error("--replan replans at a solved state: no --D, --Delta0 or --mutate")
    if a.replan_all and not a.replan:
        ap.error("--replan_all goes with --replan")
    if a.prev and (a.D is None or a.replan):
        ap.error("--prev needs --D and does not go with --replan")
    if a.prev2 and not a.prev:
        ap.error("--prev2 needs --prev")
    if a.damping == "nleq" and a.junk:
        ap.error("--damping nleq does not go with --junk")
    if a.nleq_mutate and a.damping != "nleq":
        ap.error("--nleq_mutate goes with --damping nleq")
    a.sabotage = ""
    sys.exit(solve(a))


if __name__ == "__main__":
    main()
