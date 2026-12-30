#!/usr/bin/env python3
"""turns_collapse.py: how far light turns in collapses near the threshold, against the echoing solution (notes/LIGHT_TURNS_COLLAPSE.md).

Float64 only, no 80-bit longdouble.  Needs numpy, scipy; `echo` shares the ray flow of light_rays_check.py.

    turns_collapse.py echo BG.npz.. --out=CSV [--halves=12] [--rand=2000] [--naim=241] [--mutate=twice]
        the most a ray turns inside the light cone x = 1 of a stored solution 1 (BG.npz are the samples of `light_rays.py sample`).
        Counting: the angle of the position about the center, summed over the steps of the ray (arctan2 of the cross and the dot
        product of successive positions), from the start to the first step with x >= 1, or to the end of `--halves` half echoes.
        Starts: x = 0.995 at every aim from 1e-6 to pi/2 off the inward direction and every phase of two echoes, refined seven times
        around the largest (`light_rays_check.py turns`), and `--rand` random starts at x 0.01 to 0.995 in any direction and phase.
        Units pi; a straight line is 1.  Below D 3.4627 the rings keep a ray in: the value is then a lower bound (LOWER, exit 0).
        A state that is in light_rays_turns.csv must match 2 x its level_7 to 5e-3 (that table searched 121 aims in the first level; --naim=121 reproduces it) (FAIL otherwise).
    turns_collapse.py echotable DIR [--out=turns_collapse_echo.csv] [--mutate=shift]
        merges the echo_*.csv of DIR (the files A_<D>: first sampling, B_<D>: second) into one row per D; the two must agree to 1 %
        where the value is a bound.  --mutate=shift moves the second sampling by 2 % and must exit 1
    turns_collapse.py collapse DIR [--bg=NPZ,..] [--out=turns_collapse_angles.csv] [--cases=turns_collapse_cases.csv]
        tables of the collapse runs of DIR (logs/angles_*.jsonl, logs/pring_*.jsonl, logs/bracket_*.txt written by the run script): one
        row per run at p = p* (1 - 10^-k) with the most turning of any ray, in units of pi, and one row per case with the bracket
        of p*, of p_ring and the fraction 1 - p_ring/p*.  Echoes shown = 0.25 (groups - 1) / Delta, with Delta of the echo from the
        samples --bg (interpolated in D).  A row is a black hole or a run that stopped early: it carries its verdict.
    turns_collapse.py matched BG.npz.. --out=CSV (turns_collapse_matched.csv) [--halves=12] [--nph=24] [--phases=FILE] [--append] [--perphase=CSV] [--theta=0.3] [--xsfac=1] [--mutate=twice]
        the collapse's own start set inside a stored solution: at each of `--nph` phases of the echo, 12 radii 0.1 to 3 s (s the
        feature scale: first x where |p| = |x phi_x| on the cone reaches --theta of its largest, as the null-cone program's
        `feature_scale`) times 120 directions pi (k + 1/2) / 120 off the outward one, counted to the end of 1 .. --halves half echoes.
        A ray leaves at the radius 30 s the program uses (a fixed r, so x = 30 s e^(tau - tau0)) or at the cone.  The level at
        each number of half echoes is the largest over phases.  Control: it may not exceed the level of `echo` for the same
        state (every ray inside comes in along the cone), and the largest ray recounted by `turned` (not exiting at the fixed radius) may not be below it; --mutate=twice counts every step twice and must exit 1.  --xsfac scales s (the sensitivity to the slice and the rule)
    turns_collapse.py replay RAYS --bg=NPZ --fixed=USTAR,OFFSET [--out=CSV] [--dx=1.3] [--dpsi=0.05] [--dphase=0.05] [--halves=6]
        the largest-turning ray of each group of a collapse's .rays file, started in the stored solution NPZ at the phase and radius of the fit
        (`phasemap`), counted to the end of --halves half echoes, beside the collapse's own number; nearby starts are the largest over a window
    turns_collapse.py halves ECHO_B.csv.. --bgdir=DIR [--out=turns_collapse_halves.csv] [--halves=16]
        the ray of `echo` that turns most (aim and phase of the csv, starting at the cone x = 0.995) counted after 1 .. --halves half echoes.
        The half echoes it stays inside before its level (to 0.5 %) are the depth a collapse must have: H/2 echoes of 1/(gamma ln 10) Delta
        decades each (gamma of hp/data/gamma_all.csv, the highest M of each D, linear in D where D has none: marked)
    turns_collapse.py compare [--dir=solver/newmath] [--out=turns_collapse_compare.csv] [--mutate=shift]
        one row per family, D and grid from turns_collapse_angles.csv, turns_collapse_echo.csv and turns_collapse_halves.csv: the level of the
        collapse (largest over the runs within the width of the bracket of p*; of any ray, and of the rays of the echoing part), the closeness at
        which the echoing-part level is within 2 % of its final value, the level of step 1 and the collapse's share of it, and whether the two agree
        within 5 % (bar).  The decades the cone-start ray needs come from the halves table.  turns_collapse_matched.csv (the `matched` table at 96 phases) gives the level
        of the collapse's own start set and the range of its group sets; the collapse's echoing level is marked when it lies in that range (5 % slack).  The closeness at which the echoing level should stop climbing is predicted from the matched half echoes H that reach the
        level: H/2 echoes of 1/(gamma ln 10) Delta decades each, and again with the fall of the feature scale by e^2 that the echoing
        part needs first (2/(gamma ln 10) more decades).  The rule is first run on planted levels (3 % off must agree, 10 % off
        must not); --mutate=shift sets the bar to 0 and must exit 1
    turns_collapse.py replaysum CSV [--out=turns_collapse_replay_summary.csv] [--mutate=shift]
        reads a replay table and prints the correlation of the replayed turning with the collapse's own, the median of their ratio and how many
        groups agree within 5 % and 20 %; FAIL (exit 1) when the correlation is below 0.5.  --mutate=shift pairs each replay with another group's
        collapse value (a shift of 10 rows) and must exit 1.  Replay tables: turns_collapse_replay.csv (the `replay` output of the dense shell run at D 3.5)
    turns_collapse.py pstarcheck --bin=PROGRAM --work=DIR [--mutate=drop]
        control of the collapse program: the stored p* of the gauss bump at D 4 must still split a dispersal from a black hole;
        --mutate=drop drops a source term in the program (NC_DROP_DELTA) and must exit 1
    turns_collapse.py flat [--mutate=twice]     control: in flat space no ray turns by more than pi; exit 1 when one does.  `echo` runs it first.
        --mutate=twice adds every step's angle twice (a ray counted twice) and must exit 1
"""
import csv
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
assert MUT in (None, "twice", "shift"), MUT

_argv = sys.argv
sys.argv = sys.argv[:1]
sys.path.insert(0, HERE)
import light_rays_check as LRC  # noqa: E402

sys.argv = _argv


def turned(b, x0, th, t, steps=100, halves=12, dup=False):
    """angle / pi turned about the center from the start to the first x >= 1 (or to `halves` half echoes), and whether the ray was still
    inside at the end; x0, th, t arrays.  dup counts every step's angle twice (the control)"""
    X = np.stack([x0, 0 * x0])
    p = np.stack([np.cos(th) * b["a"].ev(x0, t % (2 * b["T"])), np.sin(th)])
    i = np.arange(x0.size)
    angle = np.zeros(x0.size)
    inside = np.zeros(x0.size, bool)
    dt = b["T"] / steps
    for _ in range(halves * steps):
        k1 = LRC.flow(b, t, X, p)
        k2 = LRC.flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1])
        k3 = LRC.flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1])
        k4 = LRC.flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
        Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        p = p / np.sqrt((p ** 2).sum(0))
        t = t + dt
        step = np.arctan2(X[0] * Y[1] - X[1] * Y[0], (X * Y).sum(0))
        angle[i] += (2 if dup else 1) * step
        r = np.sqrt((Y ** 2).sum(0))
        ok = (r < 1) & ((r > b["lo"] + 1e-3) | (b["lo"] == 0))
        X, p, t, i = Y[:, ok], p[:, ok], t[ok], i[ok]
        if not i.size:
            break
    inside[i] = True
    return np.abs(angle) / np.pi, inside


def echo_one(name, halves, nrand, dup=False, naim=241):
    b = LRC.background(name)
    lo, hi, tc, tw = np.log(1e-6), np.log(np.pi / 2), b["T"], b["T"]
    nph, top = 24, []
    for lev in range(7):
        q, t = (v.ravel() for v in np.meshgrid(np.linspace(lo, hi, naim), np.linspace(tc - tw, tc + tw, nph)))
        th = np.pi - np.exp(q)
        v, ins = turned(b, np.full(q.size, 0.995), th, t, halves=halves, dup=dup)
        j = int(np.argmax(v))
        top.append(float(v[j]))
        w = (hi - lo) / 20
        lo, hi, tc, tw = max(np.log(1e-6), q[j] - w), min(np.log(np.pi / 2), q[j] + w), t[j], tw / 4
        naim, nph = 61, 12
    fine, fins = turned(b, np.array([0.995]), np.array([th[j]]), np.array([t[j]]), steps=400, halves=halves, dup=dup)
    g = np.random.default_rng(7)
    x0 = g.uniform(0.01, 0.995, nrand)
    thr = np.pi * g.random(nrand) * g.choice([-1, 1], nrand) % (2 * np.pi)
    vr, _ = turned(b, x0, thr, 2 * b["T"] * g.random(nrand), halves=halves, dup=dup)
    return dict(D=b["D"], top=top, fine=float(fine[0]), alive=bool(fins[0]), randmax=float(vr.max()), aim=float(np.pi - th[j]),
                phase=float((t[j] / (2 * b["T"])) % 1))


def stored_levels():
    """most turning of the states of light_rays_turns.csv (its units are turns of 2 pi), by state name"""
    with open(os.path.join(HERE, "light_rays_turns.csv")) as h:
        return {r["state"]: float(r["level_7"]) for r in csv.DictReader(h)}


STORED = stored_levels()


def cmd_echo():
    halves, nrand, rows, bad = int(KW.get("halves", 12)), int(KW.get("rand", 2000)), [], cmd_flat()
    for name in ARGS[1:]:
        r = echo_one(name, halves, nrand, dup=MUT == "twice", naim=int(KW.get("naim", 241)))
        lev = r["top"]
        stem = os.path.basename(name)[:-4]
        flag = lev[-1] - lev[-3] > 0.02 or abs(r["fine"] - lev[-1]) > 0.02 or r["randmax"] > lev[-1] + 0.02
        unbounded = flag and (r["alive"] or r["randmax"] > lev[-1] + 0.02)
        ref = STORED.get(stem)
        refbad = ref is not None and abs(lev[-1] - 2 * ref) > 5e-3 * 2 * ref
        flag = (flag and not unbounded) or refbad
        bad |= flag
        print(f"{'FAIL' if flag else 'LOWER' if unbounded else 'ok  '} {stem}: D {r['D']:g} most turning {lev[-1]:.4f} pi (levels {' '.join(f'{v:.3f}' for v in lev)}; quarter step "
              f"{r['fine']:.4f}; random starts {r['randmax']:.4f}; still inside after {halves} half echoes: {r['alive']})"
              + (f"; stored table 2 x {ref:.4f} = {2 * ref:.4f}" if ref is not None else "") + ("; no bound, a lower bound" if unbounded else ""))
        rows.append([stem, f"{r['D']:g}", halves, 'lower bound' if unbounded else 'bound', *(f"{v:.4f}" for v in lev), f"{r['fine']:.4f}", f"{r['randmax']:.4f}", int(r["alive"]), f"{r['aim']:.6f}", f"{r['phase']:.4f}"])
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["state", "D", "halves", "kind"] + [f"level_{k}" for k in range(1, 8)] + ["fine_step", "random_starts", "alive_at_end", "aim_rad", "phase"])
            w.writerows(rows)
    return bad


def cmd_flat():
    b = LRC.flat()
    g = np.random.default_rng(3)
    n = 4000
    x0, th, t = g.uniform(0.01, 0.995, n), 2 * np.pi * g.random(n), g.random(n)
    v, _ = turned(b, x0, th, t, halves=12, dup=MUT == "twice")
    top = float(v.max())
    bad = top > 1 + 1e-6
    print(f"{'FAIL' if bad else 'ok  '} flat space: the most any of {n} rays turns is {top:.6f} pi (bar 1)")
    return bad


def cmd_echotable():
    import glob
    d = ARGS[1]
    got = {}
    for f in sorted(glob.glob(os.path.join(d, "echo_*.csv"))):
        tag = os.path.basename(f)[5:-4]
        with open(f) as h:
            for r in csv.DictReader(h):
                got[tag] = r
    rows, bad = [], False
    for D in sorted({float(r["D"]) for r in got.values()}):
        ds = f"{D:g}"
        a, b = got.get(f"A_{ds}"), got.get(f"B_{ds}")
        va = float(a["level_7"]) if a else float("nan")
        vb = float(b["level_7"]) * (1.02 if MUT == "shift" else 1) if b else float("nan")
        kind = (a or b)["kind"]
        gap = 100 * (vb - va) / va if a and b else float("nan")
        flag = kind == "bound" and a and b and abs(gap) > 1
        bad |= bool(flag)
        rnd = max(float(r["random_starts"]) for r in (a, b) if r)
        print(f"{'FAIL' if flag else 'ok  '} D {ds}: {kind} {va:.4f} pi ({a['state'] if a else '-'}), {vb:.4f} pi ({b['state'] if b else '-'}), gap {gap:+.3f} %")
        rows.append([ds, kind, a["state"] if a else "", f"{va:.4f}", b["state"] if b else "", f"{vb:.4f}", f"{gap:+.4f}", f"{rnd:.4f}",
                     a["halves"] if a else ""])
    if "out" in KW and not MUT:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["D", "kind", "state_A", "most_turning_over_pi_A", "state_B", "most_turning_over_pi_B", "gap_B_vs_A_percent",
                        "random_starts_max_over_pi", "half_echoes"])
            w.writerows(rows)
    return bad


def read_jsonl(path):
    import json
    with open(path) as h:
        return [json.loads(line) for line in h if line.strip()]


def echo_period(paths):
    """(D, Delta) of the echo from samples: Delta = 2 T, T the half echo"""
    pts = {}
    for p in paths:
        b = LRC.background(p)
        pts[round(b["D"], 6)] = 2 * b["T"]
    return sorted(pts.items())


def read_groups(d, tag, fam, p):
    """(group, u0, s0, max_angle / pi) of the .rays file of the run at p, or None"""
    fs = glob.glob(os.path.join(d, f"work_{tag}", f"d_{fam}_*_{p}.csv.rays"))
    if not fs:
        return None
    a = np.genfromtxt(fs[0], delimiter=",", names=True)
    return np.atleast_1d(a["group"]), np.atleast_1d(a["u0"]), np.atleast_1d(a["s0"]), np.atleast_1d(a["max_angle"]) / np.pi


def late_split(g, efold):
    """largest turning (units pi) of the groups whose feature scale is below exp(-efold) of group 0's (the echo regime), the group and
    ln(s0 of group 0 / s0) of it; and the largest of the groups before (the first swing)"""
    ls = np.log(g[2][0] / g[2])
    late = ls >= efold
    first = float(g[3][~late].max()) if (~late).any() else float("nan")
    if not late.any():
        return first, float("nan"), -1, float("nan")
    i = int(np.argmax(np.where(late, g[3], -1)))
    return first, float(g[3][i]), int(g[0][i]), float(ls[i])


def center_lapse(name):
    """alpha(0, tau) at the N sample times of one echo of a stored state (a = 1 at the center)"""
    F = np.load(name)["F"]
    return F[2][0] * F[3][0]


def retard_factor(al0, Delta, nsub=8, efolds=40.0):
    """h(tau) at the N sample times, with u* - u = (-t) h(tau): h = integral over sigma >= 0 of alpha(0, tau + sigma) exp(-sigma) d sigma"""
    Nt = len(al0)
    dx = Delta / (Nt * nsub)
    sg = np.arange(0.0, efolds, dx) + dx / 2
    pos = (np.arange(Nt)[:, None] * 1.0 + sg[None, :] / (Delta / Nt)) % Nt
    ext = np.append(al0, al0[0])
    return (np.interp(pos, np.arange(Nt + 1), ext) * np.exp(-sg)[None, :]).sum(1) * dx


def fit_ustar(g, xs_t, al0, Delta, efold=2.0, lo_angle=1.5, fixed=None):
    """the accumulation time u* and the phase offset of a collapse's groups, from s0 = x_s(tau) (-t) with u* - u = (-t) h(tau):
    returns (u*, phi / Delta, c, rms of ln s0, the groups used, the phase tau / Delta of each group in [0, 1)).  c is a free scale of s;
    x_s(tau) is the feature scale of the solution (period Delta), alpha(0, tau) its center lapse"""
    ls = np.log(g[2][0] / g[2])
    ok = ls >= efold
    last = np.nonzero(g[3] > lo_angle)[0]
    if len(last):
        ok &= np.arange(len(ls)) <= last.max()
    idx = np.nonzero(ok)[0]
    u0, s0 = g[1][idx], g[2][idx]
    Nt = len(xs_t)
    lx = np.log(np.append(xs_t, xs_t[0]))
    h = retard_factor(al0, Delta)
    lh = np.log(np.append(h, h[0]))
    best = (np.inf, 0.0, 0.0, 0.0, None)
    ulast = g[1][idx[-1]]
    ustars = [fixed[0]] if fixed else ulast + s0[-1] * np.geomspace(3.0, 3000.0, 400)
    for ustar in ustars:
        lt = -np.log(ustar - u0)
        for phi in ([fixed[1]] if fixed else np.linspace(0, 1, 120, endpoint=False)):
            th = lt / Delta + phi
            for _ in range(4):
                th = lt / Delta + phi + np.interp(((th % 1.0) * Nt), np.arange(Nt + 1), lh) / Delta
            pos = (th % 1.0) * Nt
            lm = np.log(s0) - np.log(ustar - u0) + np.interp(pos, np.arange(Nt + 1), lh) - np.interp(pos, np.arange(Nt + 1), lx)
            c = lm.mean()
            rms = float(np.sqrt(((lm - c) ** 2).mean()))
            if rms < best[0]:
                best = (rms, ustar, phi, float(np.exp(c)), th % 1.0)
    return best[1], best[2], best[3], best[0], idx, best[4]


def cmd_collapse():
    import re
    pts = echo_period([p for v in KW.get("bg", "").split(",") for p in glob.glob(v)]) if "bg" in KW else []
    delta = (lambda D: float(np.interp(D, [q[0] for q in pts], [q[1] for q in pts]))) if pts else (lambda D: float("nan"))
    arows, crows = [], []
    for d in ARGS[1:]:
        for f in sorted(glob.glob(os.path.join(d, "logs", "angles_*.jsonl"))):
            tag = os.path.basename(f)[7:-6]
            fam, D, N = re.match(r"(\w+?)_([\d.]+)_N(\d+)", tag).groups()
            D, N = float(D), int(N)
            pl0, ph = (float(v) for v in open(os.path.join(d, "logs", f"bracket_{tag}.txt")).read().split())
            width = (ph - pl0) / ph
            for r in read_jsonl(f):
                if "--nr" not in r["extra"]:
                    continue
                p = float(r["p"])
                k = round(-np.log10(1 - p / ph))
                g = read_groups(d, tag, fam, r["p"])
                fl = late_split(g, float(KW.get("efold", 2.0))) if g is not None else (float("nan"),) * 4
                arows.append([fam, f"{D:g}", N, k, f"{1 - p / ph:.3e}", r["p"], r["verdict"], f"{r['u']:.4f}", f"{r.get('maxang', float('nan')) / np.pi:.4f}",
                              r.get("groups", ""), f"{0.25 * (r.get('groups', 1) - 1) / delta(D):.2f}", r.get("alive", ""), f"{width:.2e}", int(k <= -np.log10(width) - 0.5),
                              f"{fl[0]:.4f}", f"{fl[1]:.4f}", fl[2], f"{fl[3]:.2f}", *r.get("hist", [])])
            pl, ps = (float(v) for v in open(os.path.join(d, "logs", f"bracket_{tag}.txt")).read().split())
            ring = [r for r in read_jsonl(os.path.join(d, "logs", f"pring_{tag}.jsonl"))] if os.path.exists(os.path.join(d, "logs", f"pring_{tag}.jsonl")) else []
            ring = [r for r in ring if "--stopm" in r["extra"]]
            lo = max((float(r["p"]) for r in ring if r["mring"] < 1), default=float("nan"))
            hi = min((float(r["p"]) for r in ring if r["mring"] >= 1), default=float("nan"))
            rr = min((r for r in ring if r["mring"] >= 1), key=lambda r: float(r["p"]), default=None)
            gk = [read_groups(d, tag, fam, r["p"]) for r in read_jsonl(f) if "--nr" in r["extra"]]
            gk = [x for x in gk if x is not None]
            u_r, r_r, lnr = (float(rr["uring"]), float(rr["rring"]), float("nan")) if rr else (float("nan"),) * 3
            if rr and gk:
                u0, s0 = gk[-1][1], gk[-1][2]
                s_r = float(np.exp(np.interp(u_r, u0, np.log(s0)))) if u0[0] <= u_r else float("nan")
                lnr = float(np.log(s0[0] / s_r)) if s_r == s_r else float("nan")
            crows.append([fam, f"{D:g}", N, f"{pl:.15g}", f"{ps:.15g}", f"{lo:.10g}", f"{hi:.10g}", f"{1 - hi / ps:.5f}", f"{1 - lo / ps:.5f}",
                          f"{u_r:.4f}", f"{r_r:.4f}", f"{lnr:.2f}", f"{lnr / delta(D):.2f}"])
    arows.sort(key=lambda r: (r[0], float(r[1]), r[2], r[3]))
    crows.sort(key=lambda r: (r[0], float(r[1]), r[2]))
    for r in arows:
        print(*r[:18], sep=" ")
    for r in crows:
        print("case", *r)
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["family", "D", "N", "k", "one_minus_p_over_pstar", "p", "verdict", "u_end", "max_angle_over_pi", "spawn_groups", "echoes_shown",
                        "alive_at_end", "p_star_rel_width", "k_within_p_star", "first_swing_max_over_pi", "echo_regime_max_over_pi", "echo_regime_max_group", "echo_regime_max_ln_s0_ratio"]
                       + [f"rays_ge_{m}pi" for m in (1, 2, 3, 4, 6, 8)])
            w.writerows(arows)
    if "cases" in KW:
        with open(KW["cases"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["family", "D", "N", "pstar_dispersed_end", "pstar_black_hole_end", "pring_no_ring_end", "pring_ring_end", "one_minus_pring_over_pstar_hi",
                        "one_minus_pring_over_pstar_lo", "u_ring", "r_ring",
                        "ln_s_fall_before_ring", "echoes_before_ring"])
            w.writerows(crows)
    return False

def feature_scale_cone(name, theta):
    """x_s at the N sample times of one echo: the first x where |p| of the stored state reaches theta of its largest over x < 1"""
    z = np.load(name)
    F = z["F"]
    m = F.shape[1]
    u = np.cos(np.pi * np.arange(m) / (m - 1))
    xs = np.linspace(0, 1, 701) ** 2
    V = LRC.C.chebvander(1 - 2 * xs ** 2, m - 1) @ np.linalg.inv(LRC.C.chebvander(u, m - 1))
    p = np.abs(V @ F[0])
    out = np.zeros(p.shape[1])
    for j in range(p.shape[1]):
        c = p[:, j]
        i = int(np.argmax(c >= theta * c.max()))
        t = (theta * c.max() - c[i - 1]) / (c[i] - c[i - 1])
        out[j] = xs[i - 1] + t * (xs[i] - xs[i - 1])
    return out


def trace(b, x0, th, t0, xex0, halves, steps=100):
    """turning (units pi, per ray) after 1..halves half echoes of rays that start at x0 with aim th (0 outward) at time t0 and stop at
    the cone x = 1 or at x = xex0 exp(t - t0) (a fixed radius): array (halves, n)"""
    n = x0.size
    X = np.stack([x0, 0 * x0])
    p = np.stack([np.cos(th) * b["a"].ev(x0, np.full(n, t0)), np.sin(th)])
    t = np.full(n, t0)
    angle = np.zeros(n)
    live = x0 < 1
    dt = b["T"] / steps
    out = np.zeros((halves, n))
    for h in range(halves):
        for _ in range(steps):
            if not live.any():
                break
            k1 = LRC.flow(b, t, X, p)
            k2 = LRC.flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1])
            k3 = LRC.flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1])
            k4 = LRC.flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
            Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            p = p / np.sqrt((p ** 2).sum(0))
            step = np.arctan2(X[0] * Y[1] - X[1] * Y[0], (X * Y).sum(0))
            angle += np.where(live, (2 if MUT == "twice" else 1) * step, 0.0)
            t = t + dt
            r = np.sqrt((Y ** 2).sum(0))
            live &= (r < 1) & (r < xex0 * np.exp(t - t0))
            X = np.where(live, Y, X)
            p = np.where(live, p, np.stack([np.ones(n), np.zeros(n)]))
        out[h] = np.abs(angle) / np.pi
    return out


def matched_one(name, halves, nph, theta, fac, steps=100, phases=None):
    """largest turning (units pi) of the collapse's start set at 1..halves half echoes, over nph phases; phase and x_s of the largest"""
    b = LRC.background(name)
    xs_t = feature_scale_cone(name, theta) * fac
    Nt = len(xs_t)
    T2 = 2 * b["T"]
    nr, npsi = 12, 120
    j, k = np.meshgrid(np.arange(nr), np.arange(npsi), indexing="ij")
    best = np.zeros(halves)
    where = [(0.0, 0.0)] * halves
    per = np.zeros((nph, halves))
    top = (-1.0, None)
    for ph in range(nph):
        t0 = T2 * ((ph + 0.5) / nph if phases is None else phases[ph])
        xs0 = float(np.interp(t0 / T2 * Nt, np.arange(Nt + 1), np.append(xs_t, xs_t[0])))
        x0 = xs0 * 0.1 * 30.0 ** ((j.ravel() + 0.5) / nr)
        th = np.pi * (k.ravel() + 0.5) / npsi
        tr_out = trace(b, x0, th, t0, 30.0 * xs0, halves, steps)
        for h in range(halves):
            v = tr_out[h]
            i = int(np.argmax(v))
            per[ph, h] = v[i]
            if v[i] > best[h]:
                best[h] = v[i]
                where[h] = (t0 / T2, xs0)
            if h == halves - 1 and v[i] > top[0]:
                top = (float(v[i]), (x0[i], th[i], t0))
    return b, best, where, xs_t, per, top


def cmd_phasemap():
    """phasemap RAYS --bg=NPZ [--fixed=USTAR,OFFSET] --out=CSV --phases-out=FILE: the phase of each echo-regime group of a collapse run in the echo of NPZ"""
    g = read_rays(ARGS[1])
    xs_t = feature_scale_cone(KW["bg"], float(KW.get("theta", 0.3)))
    Delta = 2 * float(LRC.background(KW["bg"])["T"])
    fixed = tuple(float(v) for v in KW["fixed"].split(",")) if "fixed" in KW else None
    us, phi, c, rms, idx, th = fit_ustar(g, xs_t, center_lapse(KW["bg"]), Delta, float(KW.get("efold", 2.0)), fixed=fixed)
    print(f"u* {us:.6f}  offset {phi:.4f}  scale c {c:.4f}  rms of ln s0 {rms:.3f}  groups {idx[0]}..{idx[-1]} of {len(g[0])}")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["group", "u0", "s0", "phase", "max_angle_over_pi"])
            w.writerows([[int(g[0][i]), f"{g[1][i]:.10g}", f"{g[2][i]:.6g}", f"{t:.6f}", f"{g[3][i]:.4f}"] for i, t in zip(idx, th)])
    if "phases-out" in KW:
        open(KW["phases-out"], "w").write("\n".join(f"{t:.6f}" for t in th) + "\n")
    return False


def read_rays(f):
    a = np.genfromtxt(f, delimiter=",", names=True)
    return np.atleast_1d(a["group"]), np.atleast_1d(a["u0"]), np.atleast_1d(a["s0"]), np.atleast_1d(a["max_angle"]) / np.pi


def cone_start(b, tc, x0c, steps=400):
    """the event where the outgoing null ray that leaves the center at time tc reaches the radius r0, given as x0c = r0 / (-t at tc): (time, x).
    The collapse starts its rays on a slice of outgoing null cones, so a start at radius r0 is later than the center's time"""
    dt = b["T"] / steps
    X = np.array([[1e-6], [0.0]]); p = np.array([[float(b["a"].ev(1e-6, tc))], [0.0]]); t = tc
    for _ in range(40 * steps):
        k1 = LRC.flow(b, np.array([t]), X, p)
        k2 = LRC.flow(b, np.array([t + dt / 2]), X + dt / 2 * k1[0], p + dt / 2 * k1[1])
        k3 = LRC.flow(b, np.array([t + dt / 2]), X + dt / 2 * k2[0], p + dt / 2 * k2[1])
        k4 = LRC.flow(b, np.array([t + dt]), X + dt * k3[0], p + dt * k3[1])
        Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        p = p / np.sqrt((p ** 2).sum(0))
        g0, g1 = X[0, 0] * np.exp(-(t - tc)) - x0c, Y[0, 0] * np.exp(-(t + dt - tc)) - x0c
        if g1 >= 0:
            w = -g0 / (g1 - g0)
            return t + w * dt, X[0, 0] + w * (Y[0, 0] - X[0, 0])
        X, t = Y, t + dt
    raise RuntimeError("the null ray does not reach the start radius")


def cmd_replay():
    """replay RAYS --bg=NPZ --fixed=USTAR,OFFSET --out=CSV: the largest-turning ray of each echo-regime group of a collapse run (its start
    radius over s and aim are the columns start_over_s, psi_over_pi of RAYS), started in solution 1 at the phase and radius the fit gives,
    and the largest over starts within a factor --dx (1.3) of that radius and --dpsi (0.05 pi) of that aim, and over the exact start with
    the phase moved by up to --dphase (0.05 of a period)"""
    a = np.genfromtxt(ARGS[1], delimiter=",", names=True)
    g = (np.atleast_1d(a["group"]), np.atleast_1d(a["u0"]), np.atleast_1d(a["s0"]), np.atleast_1d(a["max_angle"]) / np.pi)
    sr, pp = np.atleast_1d(a["start_over_s"]), np.atleast_1d(a["psi_over_pi"])
    name = KW["bg"]
    b = LRC.background(name)
    Delta = 2 * float(b["T"])
    xs_t = feature_scale_cone(name, float(KW.get("theta", 0.3)))
    al0 = center_lapse(name)
    fixed = tuple(float(v) for v in KW["fixed"].split(","))
    us, phi, c, rms, idx, th_g = fit_ustar(g, xs_t, al0, Delta, float(KW.get("efold", 2.0)), fixed=fixed)
    Nt = len(xs_t)
    h = retard_factor(al0, Delta)
    dx, dpsi, halves = float(KW.get("dx", 1.3)), float(KW.get("dpsi", 0.05)), int(KW.get("halves", 6))
    dph = float(KW.get("dphase", 0.05))
    fx = np.exp(np.linspace(-np.log(dx), np.log(dx), 9))
    fd = np.linspace(-dpsi, dpsi, 9)
    rows = []
    for i, tg in zip(idx, th_g):
        hh = float(np.interp(tg * Nt, np.arange(Nt + 1), np.append(h, h[0])))
        x0c = sr[i] * g[2][i] * hh / (us - g[1][i])
        xexc = 30.0 * g[2][i] * hh / (us - g[1][i])
        if "nocone" in KW:
            ts, x0, xex = tg * Delta, x0c, xexc
        else:
            ts, x0 = cone_start(b, tg * Delta, x0c)
            xex = xexc * np.exp(ts - tg * Delta)
        F, D = np.meshgrid(fx, fd, indexing="ij")
        xx = np.append(x0, np.minimum(x0 * F.ravel(), 0.999))
        tt = np.append(pp[i] * np.pi, np.clip(pp[i] * np.pi + D.ravel() * np.pi, 0.001, np.pi - 0.001))
        v = trace(b, xx, tt, ts, xex, halves)[-1]
        vp = max(trace(b, np.array([x0]), np.array([pp[i] * np.pi]), ts + d * Delta, xex, halves)[-1][0] for d in dph * np.linspace(-1, 1, 13))
        rows.append([int(g[0][i]), f"{tg:.5f}", f"{x0:.5f}", f"{pp[i]:.4f}", f"{g[3][i]:.4f}", f"{v[0]:.4f}", f"{v.max():.4f}", f"{vp:.4f}"])
        print(*rows[-1])
    if "out" in KW and not MUT:
        with open(KW["out"], "w", newline="") as hf:
            w = csv.writer(hf, lineterminator="\n")
            w.writerow(["group", "phase", "x0", "psi_over_pi", "collapse_over_pi", "replay_exact_over_pi", "replay_best_nearby_over_pi", "replay_best_phase_over_pi"])
            w.writerows(rows)
    return False


def gamma_of(D):
    """(gamma, interpolated) at D from the highest M row of hp/data/gamma_all.csv"""
    best = {}
    with open(os.path.join(HERE, "..", "..", "hp", "data", "gamma_all.csv")) as h:
        for r in csv.DictReader(h):
            if r["gamma"] and r["kind"] in ("lowD", "dd", "qd", "direct"):
                d, m = round(float(r["D"]), 6), int(r["M"])
                if d not in best or m > best[d][0]:
                    best[d] = (m, float(r["gamma"]))
    ds = sorted(best)
    if round(D, 6) in best:
        return best[round(D, 6)][1], False
    return float(np.interp(D, ds, [best[d][1] for d in ds])), True


def cmd_halves():
    halves, rows, bad = int(KW.get("halves", 16)), [], False
    for f in ARGS[1:]:
        r = next(csv.DictReader(open(f)))
        b = LRC.background(os.path.join(KW["bgdir"], r["state"] + ".npz"))
        t0 = float(r["phase"]) * 2 * float(b["T"])
        cum = trace(b, np.array([0.995]), np.array([np.pi - float(r["aim_rad"])]), t0, 1e9, halves)[:, 0]
        lev = float(cum[-1])
        h = int(np.argmax(cum >= lev * 0.995)) + 1
        D, Delta = float(r["D"]), 2 * float(b["T"])
        g, interp = gamma_of(D)
        dec = h / 2 * Delta / (g * np.log(10))
        bad |= abs(lev - float(r["level_7"])) > 5e-3 * float(r["level_7"])
        print(f"{'FAIL' if bad else 'ok  '} D {D:g}: level {lev:.4f} pi (echo table {float(r['level_7']):.4f}) after {h} half echoes = {h / 2:g} echoes = {dec:.1f} decades (gamma {g:.5f}{' interpolated' if interp else ''}, Delta {Delta:.5f})")
        rows.append([f"{D:g}", f"{lev:.4f}", h, f"{h / 2:g}", f"{Delta:.5f}", f"{g:.5f}", int(interp), f"{dec:.1f}"] + [f"{v:.4f}" for v in cum])
    if "out" in KW:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["D", "level_over_pi", "half_echoes_to_level", "echoes_to_level", "Delta", "gamma", "gamma_interpolated", "decades_to_level"] + [f"after_half_{k}_over_pi" for k in range(1, halves + 1)])
            w.writerows(rows)
    return bad


def agrees(level, ref, bar):
    return abs(level - ref) <= bar * ref


def cmd_compare():
    d = KW.get("dir", HERE)
    ang = [r for r in csv.DictReader(open(os.path.join(d, "turns_collapse_angles.csv"))) if r["k_within_p_star"] == "1" and r["verdict"] == "dispersed"]
    echo = {round(float(r["D"]), 6): (r["kind"], float(r["most_turning_over_pi_B"] or r["most_turning_over_pi_A"])) for r in csv.DictReader(open(os.path.join(d, "turns_collapse_echo.csv")))}
    hv = {round(float(r["D"]), 6): r for r in csv.DictReader(open(os.path.join(d, "turns_collapse_halves.csv")))}
    mp = os.path.join(d, "turns_collapse_matched.csv")
    mt = {round(float(r["D"]), 6): r for r in csv.DictReader(open(mp)) if r["group_set_max_over_pi"]} if os.path.exists(mp) else {}
    mh = {}
    if os.path.exists(mp):
        for r in csv.DictReader(open(mp)):
            mh.setdefault(round(float(r["D"]), 6), []).append((int(r["half_echoes"]), float(r["most_turning_over_pi"])))
    bar = 0.0 if MUT == "shift" else 0.05
    rows, bad = [], not (agrees(1.03, 1.0, bar) and not agrees(1.10, 1.0, bar))
    for key in sorted({(r["family"], float(r["D"]), r["N"]) for r in ang}):
        rs = sorted((r for r in ang if (r["family"], float(r["D"]), r["N"]) == key), key=lambda r: int(r["k"]))
        late = [(int(r["k"]), float(r["echo_regime_max_over_pi"])) for r in rs if r["echo_regime_max_over_pi"] != "nan"]
        allv = max(float(r["max_angle_over_pi"]) for r in rs)
        lt = max(v for _, v in late) if late else float("nan")
        kp = next((k for k, v in late if v >= 0.98 * late[-1][1]), -1) if late else -1
        kind, st = echo.get(round(key[1], 6), ("", float("nan")))
        esh = next((r["echoes_shown"] for r in rs if int(r["k"]) == kp), "")
        agree = kind == "bound" and agrees(lt, st, bar)
        h = hv.get(round(key[1], 6))
        rows.append([key[0], f"{key[1]:g}", key[2], rs[-1]["k"], f"{allv:.3f}", f"{lt:.3f}", kp, f"{st:.3f}" if kind else "", kind,
                     f"{100 * allv / st:.1f}" if kind else "", f"{100 * lt / st:.1f}" if kind else "", int(agree),
                     h["decades_to_level"] if h else "", rs[-1]["echoes_shown"], esh]
                    + ([mt[round(key[1], 6)]["most_turning_over_pi"], mt[round(key[1], 6)]["group_set_min_over_pi"], mt[round(key[1], 6)]["group_set_max_over_pi"],
                        f"{100 * lt / float(mt[round(key[1], 6)]['most_turning_over_pi']):.1f}",
                        int(float(mt[round(key[1], 6)]["group_set_min_over_pi"]) * (1 - bar) <= lt <= float(mt[round(key[1], 6)]["group_set_max_over_pi"]) * (1 + bar))]
                       if round(key[1], 6) in mt else [""] * 5)
                    + (lambda hh, hr: [hh, f"{hh / 2 * float(hr['Delta']) / (float(hr['gamma']) * np.log(10)):.2f}",
                                                    f"{(hh / 2 * float(hr['Delta']) + 2) / (float(hr['gamma']) * np.log(10)):.2f}"] if hh and hr else ["", "", ""])(
                        next((q for q, v in sorted(mh.get(round(key[1], 6), [])) if v >= 0.995 * max([v for _, v in mh.get(round(key[1], 6), [(0, 1)])])), 0), h))
    print(f"{'FAIL' if bad else 'ok  '} planted 3 % off agrees and 10 % off does not; {len(rows)} rows; agree within 5 %: {sum(int(r[11]) for r in rows)}")
    if "out" in KW and not MUT:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["family", "D", "N", "deepest_k", "collapse_max_over_pi", "collapse_echoing_max_over_pi", "k_echoing_within_2pct", "step1_over_pi", "step1_kind",
                        "collapse_share_percent", "echoing_share_percent", "agree_within_5pct", "decades_cone_start_needs", "echoes_shown_deepest_k", "echoes_shown_at_plateau_k",
                        "matched_max_over_pi", "matched_group_set_min_over_pi", "matched_group_set_max_over_pi", "echoing_share_of_matched_percent", "in_group_set_range",
                        "matched_half_echoes_to_level", "predicted_plateau_k", "predicted_plateau_k_after_fall_e2"])
            w.writerows(rows)
    return bad


def cmd_replaysum():
    rows = list(csv.DictReader(open(ARGS[1])))
    col = np.array([float(r["collapse_over_pi"]) for r in rows])
    if MUT == "shift":
        col = np.roll(col, 10)
    out = {}
    for key in ("replay_exact_over_pi", "replay_best_nearby_over_pi", "replay_best_phase_over_pi"):
        v = np.array([float(r[key]) for r in rows])
        ratio = v / col
        out[key] = (float(np.corrcoef(v, col)[0, 1]), float(np.median(ratio)), int((abs(ratio - 1) <= 0.05).sum()), int((abs(ratio - 1) <= 0.2).sum()),
                    float(v.max()))
    bad = out["replay_exact_over_pi"][0] < 0.5
    print(f"{'FAIL' if bad else 'ok  '} {len(rows)} groups; collapse maximum {col.max():.3f} pi")
    for key, (c, m, w5, w20, mx) in out.items():
        print(f"     {key}: correlation {c:.3f}, median ratio to the collapse {m:.3f}, within 5 %: {w5}, within 20 %: {w20}, maximum {mx:.3f} pi")
    if "out" in KW and not MUT:
        with open(KW["out"], "w", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            w.writerow(["replay_kind", "groups", "correlation", "median_ratio", "within_5pct", "within_20pct", "max_over_pi", "collapse_max_over_pi"])
            w.writerows([[k, len(rows), f"{c:.3f}", f"{m:.3f}", w5, w20, f"{mx:.3f}", f"{col.max():.3f}"] for k, (c, m, w5, w20, mx) in out.items()])
    return bad


def cmd_pstarcheck():
    """pstarcheck --bin=PROGRAM --work=DIR [--log=JSONL]: the stored p* of the gauss bump at D 4 (N 160, notes/RING_THRESHOLD.md) must still bracket the
    threshold: the run just below it disperses and the run just above forms a black hole.  --mutate=drop runs the program with a source term
    dropped (NC_DROP_DELTA=1) and must exit 1"""
    import json
    import subprocess
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    if MUT == "drop":
        env["NC_DROP_DELTA"] = "1"
    log = KW.get("log", os.path.join(KW["work"], "pstarcheck.jsonl"))
    os.makedirs(KW["work"], exist_ok=True)
    subprocess.run([sys.executable, os.path.join(HERE, "ring_threshold.py"), "scan", "--family=gauss", "--n=2", "--N=160", "--ps=1.19082831759,1.19082831768",
                    f"--log={log}", f"--bin={KW['bin']}", f"--work={KW['work']}"], env=env, check=True, stdout=subprocess.DEVNULL)
    got = [json.loads(line)["verdict"] for line in open(log)][-2:]
    ok = got == ["dispersed", "black_hole"]
    print(("ok  " if ok else "FAIL") + f" stored p* of gauss D 4: verdicts below and above {got} (want dispersed, black_hole)")
    return not ok


def cmd_matched():
    rows, bad = [], False
    ref = {}
    if "echo" in KW:
        for r in csv.DictReader(open(KW["echo"])):
            ref[float(r["D"])] = float(r["most_turning_over_pi_A"].lstrip(">=\u2265 "))
    halves = int(KW.get("halves", 12))
    for name in ARGS[1:]:
        phases = [float(v) for v in open(KW["phases"]).read().split()] if "phases" in KW else None
        b, best, where, xs_t, per, top1 = matched_one(name, halves, len(phases) if phases else int(KW.get("nph", 24)), float(KW.get("theta", 0.3)),
                                                float(KW.get("xsfac", 1)), phases=phases)
        D = b["D"]
        top = ref.get(round(D, 6), float("nan"))
        over = bool(np.isfinite(top) and best.max() > top * 1.001)
        again = float(turned(b, np.array([top1[1][0]]), np.array([top1[1][1]]), np.array([top1[1][2]]), halves=halves)[0][0])
        over |= best[-1] > again + 1e-6
        bad |= over
        print(f"{'FAIL' if over else 'ok  '} D {D:g}: matched start set, most turning /pi at 1..{halves} half echoes: " + " ".join(f"{v:.3f}" for v in best)
              + f"; the largest ray counted again by the cone-exit integrator {again:.3f}; x_s {xs_t.min():.4f} to {xs_t.max():.4f}" + (f"; the cone starts give {top:.3f}" if np.isfinite(top) else ""))
        nph = per.shape[0]
        if "perphase" in KW:
            with open(KW["perphase"], "w", newline="") as h:
                w = csv.writer(h, lineterminator="\n")
                w.writerow(["phase"] + [f"over_pi_at_{q + 1}_half_echoes" for q in range(halves)])
                w.writerows([[f"{phases[i] if phases else (i + 0.5) / nph:.6f}"] + [f"{v:.4f}" for v in per[i]] for i in range(nph)])
        stride = max(1, int(round(0.25 / (2 * float(b["T"])) * nph)))
        sets = [per[[(o + stride * q) % nph for q in range(int(np.ceil(nph / stride)) )], -1] for o in range(stride)]
        mx = np.array([v.max() for v in sets])
        print(f"     groups at tau steps 0.25 (= {stride} of {nph} phases): the largest over a group set is {mx.min():.3f} to {mx.max():.3f}"
              f" (median {np.median(mx):.3f}) at {halves} half echoes; phases: " + " ".join(f"{v:.2f}" for v in per[:, -1]))
        for h in range(halves):
            gs = [f"{mx.min():.4f}", f"{np.median(mx):.4f}", f"{mx.max():.4f}"] if h == halves - 1 else ["", "", ""]
            rows.append([os.path.basename(name)[:-4], f"{D:g}", h + 1, f"{best[h]:.4f}", f"{where[h][0]:.4f}", f"{where[h][1]:.5f}", f"{xs_t.min():.5f}", f"{xs_t.max():.5f}"] + gs)
    if "out" in KW and not MUT:
        fresh = "append" not in KW or not os.path.exists(KW["out"])
        with open(KW["out"], "w" if fresh else "a", newline="") as h:
            w = csv.writer(h, lineterminator="\n")
            if fresh:
                w.writerow(["state", "D", "phases", "half_echoes", "most_turning_over_pi", "phase_of_most", "xs_at_most", "xs_min", "xs_max",
                            "group_set_min_over_pi", "group_set_median_over_pi", "group_set_max_over_pi"])
            w.writerows(r[:2] + [nph] + r[2:] for r in rows)
    return bad


if __name__ == "__main__":
    cmds = {"echo": cmd_echo, "flat": cmd_flat, "echotable": cmd_echotable, "collapse": cmd_collapse, "matched": cmd_matched, "halves": cmd_halves, "replaysum": cmd_replaysum, "compare": cmd_compare, "phasemap": cmd_phasemap, "replay": cmd_replay, "pstarcheck": cmd_pstarcheck}
    if not ARGS or ARGS[0] not in cmds:
        sys.exit(__doc__)
    sys.exit(1 if cmds[ARGS[0]]() else 0)
