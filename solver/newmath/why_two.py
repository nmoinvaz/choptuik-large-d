#!/usr/bin/env python3
"""Why the two-lobed distortion of solution 1 starts to grow at D = 3.973 (#1335, notes/WHY_TWO_LOBES.md).

The solver is cone_match.py's (regular solutions from the center and the light cone, matched), with the number of lobes l
taken real: it enters by L = l (l + n - 1), n = D - 2, and by the powers x^l at the center.  For l >= 2 the traceless
equation gives H0 = H2 + (q - 1) K, q = D - 3.  At l = 1 that equation is absent and H0 = H2 + (q - 1 + g) K is a gauge
condition: g = 0 continues the l > 1 system, g = 1 holds the shift of the center, with rate +1.

    python3 why_two.py lobes --in=DIR --d5=DIR [--procs=4]   # why_two_lobes.csv, why_two_zero.csv: rates against real l
    python3 why_two.py dpath --d5=DIR                        # why_two_dpath.csv: the l = 2 rate followed from D 4 to 5
    python3 why_two.py branches --in=DIR --d5=DIR            # why_two_branches.csv, why_two_at_one.csv: real on the axis
    python3 why_two.py window --in=DIR                       # why_two_window.csv: two real rates near l = 1.7, Im = 0
    python3 why_two.py step --in=DIR                         # why_two_step.csv: cone_match's fixed step against this one
    python3 why_two.py shift --in=DIR                        # why_two_shift.csv: the shift of the center, g from 1 to 0
    python3 why_two.py shifterror --in=DIR --d5=DIR          # why_two_shift_error.csv: how far the shift's rate is from 1
    python3 why_two.py five --d5=DIR                         # why_two_five.csv: D 5, from the stored l = 1 rates up in l
    python3 why_two.py ends --in=DIR --d5=DIR [--procs=4]    # why_two_ends.csv: the l = 1 limit in the gauge g
    python3 why_two.py accuracy --in=DIR --d5=DIR            # why_two_accuracy.csv: more harmonics, residuals
    python3 why_two.py split --in=DIR [--mutate=split]       # why_two_split.csv: d lambda / dD at D 3.97 by part
    python3 why_two.py couple --in=DIR --mid=DIR             # why_two_coupling.csv, why_two_coupling_rates.csv,
                                                              # why_two_coupling_terms.csv, why_two_coupling_removed.csv
    python3 why_two.py predict --in=DIR [--mutate=lift]      # why_two_predict.csv, why_two_predict_zero.csv: D_l from
                                                              # the lift of l = 2 scaled as 1 / l (l + D - 3); 1: missed
    python3 why_two.py check --in=DIR --d5=DIR [--mutate=coupling|cone|start|split]   # controls; 1 with a mutation

--in holds d39c_D*_M96.npz and d39b_D*_M64.npz (I1335-oldpuzzle-mm5/in/ of choptuik-large-d-raw2), --d5 the states
lift1231_D*_M96.npz of D 4.25 to 6 (I1332-horizon/st/ of the same repository), --mid lowDv_D3.7500_M80.npz and
lowDv_D3.8000_M80.npz (I1231-macm3/inputs/ of choptuik-large-d-raw).  The other states are in hp/data/lowD_states.
float64 only.  Run with one BLAS thread per process (OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1).
"""
import json
import os
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cone_match import BASE, LOW, Problem, coefficients, fold, options, residual  # noqa: E402
from cone_match_bg import Background  # noqa: E402

T0 = time.time()


def say(*v):
    print(f"[{time.time() - T0:6.0f} s]", *v, flush=True)


# ---------------------------------------------------------------- the background
class Bg(Background):
    """n_cpl is the D - 2 of the scalar field's normalization sqrt(2 n), which enters the perturbation equations only in
    the couplings between field and metric.  Below D 3.8 the light-cone series is used only for 1 - x <= 0.15."""

    def __init__(s, path, n_cpl=None):
        low = float(json.loads(str(np.load(path)["meta"]))["D"]) < 3.8
        super().__init__(path, h=2.5e-4 if low else 5e-4)
        if low:
            s.UC = 0.1500001
        s.XC = max(Background.XC, s.nodes[0])
        s.n_cpl, s._gap = n_cpl, None

    def derivatives(s, x, v, vx):
        out = super().derivatives(x, v, vx)
        if s.n_cpl is not None:
            f = np.sqrt(s.n_cpl / s.n)
            out["ph"] = {k: f * w for k, w in out["ph"].items()}
        return out

    def gap(s, x):
        """min over tau of c - x"""
        if s._gap is None:
            xs = [float(v) for v in np.concatenate([np.linspace(0.0005, 0.01, 8), np.linspace(0.0125, 0.3, 116),
                                                    np.linspace(0.31, 0.9, 60)])]
            vals = s.fields(xs)
            s._gap = (np.array(xs), np.array([(vals[t][0][3].real - t).min() for t in xs]))
        return float(np.interp(x, *s._gap))


# ---------------------------------------------------------------- the problem
METRIC = ("H1", "H2", "K")


class Why(Problem):
    """cone_match's problem with real l and, to take d lambda / dD apart, a D of its own in each place it enters:
    n_ang in L = l (l + n - 1), n_fib in the other explicit n of the equations, the background's in bg.
    gauge: g above, used only at l = 1.  couple: factors on the coupling terms, keys "H1", "H2", "K" (that metric field
    in the field equation), "value", "deriv" (undifferentiated or differentiated metric there), "W" (all of it), "E1",
    "E2", "C" (chi in that metric equation).  ends: another Why whose equations set the two starting subspaces.

    The step is at most h and at most cfl (c - x) / (omega m), m the highest harmonic, so the phase per step stays near
    cfl.  cone_match's fixed step fails from l = 6 on (why_two_step.csv)."""

    def __init__(p, bg, l, J=16, gauge=0, n_ang=None, n_fib=None, couple=None, ends=None, mutate=None, cfl=1.0,
                 **change):
        super().__init__(bg, l, mutate=mutate, **{**BASE, "J": J, **change})
        assert l == 1 or gauge == 0, "above l = 1 the traceless equation fixes the gauge"
        p.fun = coefficients(gauge, mutate)
        if n_ang is not None:
            p.L = l * (l + n_ang - 1.0)
        if n_fib is not None:
            p.q = n_fib - 1.0
        p.couple, p.ends = couple or {}, ends
        p.cfl = cfl
        gap = l + bg.n - 2.0                      # one family of singular exponents at the center is -gap
        if gap < 1.5:
            p.cut = -gap / 2

    def precompute(p, xs):
        new = [x for x in xs if x not in p._pre]
        super().precompute(xs)
        if not p.couple:
            return
        for x in new:
            for name, terms in p._pre[x].items():
                for (f, d), M in terms.items():
                    k = 1.0
                    if name == "W" and f in METRIC:
                        k = p.couple.get("W", 1.0) * p.couple.get(f, 1.0)
                        k *= p.couple.get("value" if d == (0, 0) else "deriv", 1.0)
                    elif name != "W" and f == "chi":
                        k = p.couple.get(name, 1.0)
                    if k != 1.0:
                        terms[(f, d)] = k * M

    def step(p, x):
        return p.cfl * p.bg.gap(x) / (p.om * (2 * p.J + 1))

    def grid_centre(p):
        a, x = [p.x0], p.x0
        while x < 0.05:
            x *= np.exp(min(25 * p.h, p.step(x) / x))
            a.append(x)
        a[-1] = 0.05
        b, x = [], 0.05
        while x < p.xm:
            x += min(p.h, p.step(x))
            b.append(x)
        b[-1] = p.xm
        p.na = len(a)
        return np.array(a + b)

    def grid_cone(p):
        g, x = [1 - p.us], 1 - p.us
        while x > p.xm:
            x -= min(p.h, p.step(x))
            g.append(x)
        g[-1] = p.xm
        return np.array(g)

    def solve(p, guess, fixed=None, tol=1e-7, maxit=20, dl=1e-5, far=0.2):
        """cone_match's successive linear problems with the derivative taken from the last two points, one matching per
        step.  Leaves fixed["ratio"], sigma_min / sigma_next at the point before the last small step"""
        from scipy.linalg import eig
        fixed = {} if fixed is None else fixed
        z0, z1 = complex(guess), complex(guess) + dl * (1 + 1j)
        M0, M = p.matching(z0, fixed), p.matching(z1, fixed)
        for _ in range(maxit):
            with np.errstate(all="ignore"):
                ev = eig(M, -(M - M0) / (z1 - z0), right=False)
            ev = ev[np.isfinite(ev)]
            step = ev[np.argmin(np.abs(ev))]
            if abs(step) > far:
                step *= far / abs(step)
            if abs(step) < tol:
                sv = np.linalg.svd(M, compute_uv=False)
                fixed["second"], fixed["ratio"] = sv[-2] / sv[0], float(sv[-1] / sv[-2])
                return z1 + step, fixed["second"] > 1e-11, fixed          # else every lambda passes: not a root
            z0, z1, M0 = z1, z1 + step, M
            M = p.matching(z1, fixed)
        fixed["ratio"] = 1.0
        return z1, False, fixed

    def centre_start(p, lam, fixed):
        return Problem.centre_start(p.ends or p, lam, fixed)

    def cone_start(p, lam, fixed, mutate_series=False):
        return Problem.cone_start(p.ends or p, lam, fixed)


ROOT_BAR = 1e-2


def solve(bg, l, guess, tol=1e-7, maxit=20, **kw):
    """(lambda, converged, problem, fixed, ratio): ratio is sigma_min / sigma_next of the matching matrix at lambda; a
    converged step with a ratio above ROOT_BAR is not a root"""
    p = Why(bg, l, **kw)
    p.build()
    lam, ok, fixed = p.solve(guess, tol=tol, maxit=maxit)
    ratio = fixed["ratio"]
    return lam, bool(ok and ratio < ROOT_BAR), p, fixed, ratio


def follow(bg, key, targets, lam0, make, max_miss=0.04, min_step=2e-3, note=""):
    """the root along the parameter `key` from targets[0] (where lam0 is a guess) through the other targets, each solve
    started from a polynomial through the roots before; a step is halved when the solve fails or lands away from that
    start.  make(value) gives Why's arguments.  Returns [(value, lambda, ratio, miss)] and the reason it stopped"""
    pts = []
    queue = list(targets)
    while queue:
        t = queue[0]
        if pts:
            use = pts[-3:] if len(pts) > 2 else pts[-2:]
            v = np.array([u[0] for u in use])
            guess = sum(u[1] * np.prod([(t - w) / (u[0] - w) for w in v if w != u[0]]) for u in use) if len(use) > 1 \
                else use[0][1]
        else:
            guess = lam0
        try:
            lam, ok, _, _, ratio = solve(**{"bg": bg, **make(t)}, guess=complex(guess))
        except (AssertionError, np.linalg.LinAlgError) as e:
            lam, ok, ratio = guess, False, 1.0
            say(f"{note} {key} {t}: {e}")
        miss = abs(lam - guess)
        if not ok or (pts and miss > max_miss):
            if not pts:
                return pts, f"no root at the first {key} {t}"
            if abs(t - pts[-1][0]) / 2 < min_step:
                return pts, f"lost at {key} {t:.6f} (converged {ok}, miss {miss:.1e})"
            queue.insert(0, (t + pts[-1][0]) / 2)
            continue
        queue.pop(0)
        pts.append((t, lam, ratio, miss))
        say(f"{note} {key} {t:.5f}: lambda {lam.real:+.7f} {lam.imag:+.7f}i  ratio {ratio:.1e} miss {miss:.1e}")
    return pts, "done"


# ---------------------------------------------------------------- states and starting values
def state_path(D, dirs, M=None):
    if D < 3.72:
        return f"{LOW}/lowDhm_D{D:.4f}_M{M or 96}.npz" if D < 3.69 else f"{LOW}/lowDv_D{D:.4f}_M{M or 96}.npz"
    if D < 3.84:
        return f"{dirs['mid']}/lowDv_D{D:.4f}_M80.npz"
    if D < 3.96 - 1e-9 and (M or 96) == 96:
        return f"{dirs['in']}/d39c_D{D:.4f}_M96.npz"
    if D < 3.995:
        return f"{dirs['in']}/d39b_D{D:.4f}_M{M or 64}.npz"
    if D == 4.0:
        return f"{LOW}/d4hm_D4.0000_M96.npz"
    return f"{dirs['d5']}/lift1231_D{D:.4f}_M96.npz"


# the two-lobed rate near the states, from scalar_waves_rates.csv (3.85 to 5) and lines between them
START = {3.85: 0.088078 + 0.957246j, 3.9: 0.050272 + 0.807578j, 3.95: 0.015196 + 0.668071j,
         3.96: 0.0087 + 0.6420j, 3.98: -0.0044 + 0.5893j, 4.0: -0.017388 + 0.537402j, 5.0: -0.369732 + 1.140544j}


def frequency(pts, om):
    """min over the track of the distance of Im lambda from a multiple of omega, where a pair meets on the real axis"""
    return min(abs((u[1].imag + om / 2) % om - om / 2) for u in pts)


def write(name, header, rows):
    with open(os.path.join(HERE, name), "w", newline="\n") as f:
        f.write(header + "\n" + "".join(",".join(str(v) for v in r) + "\n" for r in rows))
    say(f"wrote {name}: {len(rows)} rows")


def pool(procs, fun, jobs):
    from multiprocessing import get_context
    if procs <= 1:
        return [fun(j) for j in jobs]
    with get_context("spawn").Pool(procs, maxtasksperchild=1) as P:
        return P.map(fun, jobs, chunksize=1)


# ---------------------------------------------------------------- step 1: the rate against real l
DOWN = [2.0, 1.95, 1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3, 1.2, 1.1, 1.05, 1.02, 1.01, 1.005, 1.0]
UP = [2.0, 2.05, 2.1, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0]
LOBE_D = (3.85, 3.96, 4.0, 5.0)
ZERO_D = (3.9, 3.95, 3.98, 4.25, 4.5, 4.75)
TRACK_HEADER = "D,l,re,im,im_folded,root_ratio,miss,J,M,state"


def track_rows(D, bg, pts, J):
    return [[D, f"{t:.6f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{fold(v.imag, bg.om):.8f}", f"{r:.1e}", f"{m:.1e}", J,
             bg.M, os.path.basename(bg.path)] for t, v, r, m in pts]


def zero_of(bg, pts, J, note):
    """the l where Re lambda = 0, by secant between the two roots of the track that bracket it"""
    pts = sorted(pts, key=lambda u: u[0])
    for a, b in zip(pts[:-1], pts[1:]):
        if a[1].real > 0 >= b[1].real:
            break
    else:
        return None
    (l0, v0), (l1, v1) = a[:2], b[:2]
    for _ in range(12):
        t = l0 - v0.real * (l1 - l0) / (v1.real - v0.real)
        guess = v0 + (t - l0) / (l1 - l0) * (v1 - v0)
        lam, ok, _, _, _ = solve(bg, t, guess, J=J)
        assert ok, (note, "no root at", t)
        say(f"{note} zero: l {t:.7f}, lambda {lam.real:+.2e} {lam.imag:+.7f}i")
        if abs(lam.real) < 2e-7:
            return t, lam
        l0, v0, l1, v1 = (l0, v0, t, lam) if lam.real < 0 else (t, lam, l1, v1)
    say(f"{note}: no zero found between l {l0} and {l1}; Re lambda jumps there")
    return None


DPATH_STATES = (4.0, 4.25, 4.5, 4.75, 5.0)


def between(dirs, D, tmp):
    """the state at D between the stored ones of D 4 to 5, by the cubic through the four nearest"""
    near = sorted(sorted(DPATH_STATES, key=lambda d: abs(d - D))[:4])
    data = [state_data(state_path(d, dirs)) for d in near]
    z = sum(np.prod([(D - e) / (d - e) for e in near if e != d]) * u for d, (u, _) in zip(near, data))
    path = os.path.join(tmp, f"between{os.getpid()}_{D:.4f}.npz")
    np.savez(path, zh=z, meta=json.dumps(dict(data[0][1], D=float(D))))
    return Bg(path)


def d_path(dirs, J=16):
    """the two-lobed rate followed in D from 4 to 5, in steps of 0.05"""
    with tempfile.TemporaryDirectory() as tmp:
        targets = [round(4.0 + 0.05 * k, 2) for k in range(21)]
        pts, why = follow(None, "D", targets, START[4.0], lambda d: dict(bg=between(dirs, d, tmp), l=2, J=J),
                          max_miss=0.02, min_step=0.005, note="D path")
    say(f"D path: {why}")
    assert why == "done", why
    rows = [[f"{d:.4f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{r:.1e}", f"{m:.1e}", J] for d, v, r, m in pts]
    write("why_two_dpath.csv", "D,re,im,root_ratio,miss,J", rows)


def dpath_rate(D):
    r = [r for r in table("why_two_dpath.csv") if abs(float(r[0]) - D) < 1e-9][0]
    return complex(float(r[1]), float(r[2]))


def lobe_job(job):
    D, way, dirs, J = job
    bg = Bg(state_path(D, dirs))
    start = dpath_rate(D) if D > 4 else START[D]
    targets = DOWN if way == "down" else UP
    pts, why = follow(bg, "l", targets, start, lambda l: dict(l=l, J=J), note=f"D {D}")
    z = zero_of(bg, pts, J, f"D {D}")
    say(f"D {D} {way}: {why}")
    return D, way, why, track_rows(D, bg, pts, J), z, bg.om, frequency(pts, bg.om) if pts else None, bg.M, os.path.basename(bg.path)


def table(name):
    with open(os.path.join(HERE, name)) as f:
        return [line.split(",") for line in f.read().split()[1:]]


def lobes(dirs, procs, J, only):
    """only: "D:way,..." to solve those tracks again and merge them into the tables"""
    jobs = [(D, way, dirs, J) for D in LOBE_D for way in ("down", "up")]
    for D in ZERO_D:
        jobs.append((D, "up" if D < 3.973 else "down", dirs, J))
    rows, zeros = [], []
    if only:
        want = {(float(a.split(":")[0]), a.split(":")[1]) for a in only.split(",")}
        jobs = [j for j in jobs if (j[0], j[1]) in want]
        redone = {(j[0], j[1]) for j in jobs}
        rows = [[float(r[0]), *r[1:]] for r in table("why_two_lobes.csv")
                if (float(r[0]), "down" if float(r[1]) < 2 else "up") not in redone]
        zeros = [[float(r[0]), *r[1:]] for r in table("why_two_zero.csv")
                 if (float(r[0]), "down" if float(r[1]) < 2 else "up") not in redone]
    done = pool(procs, lobe_job, jobs)
    for D, way, why, track, z, om, near, M, state in done:
        rows += track
        print(f"D {D} {way}: {why}; Im lambda stays {near:.4f} from the real axis (omega {om:.4f})")
        if z:
            zeros.append([D, f"{z[0]:.7f}", f"{z[1].imag:.7f}", f"{fold(z[1].imag, om):.7f}", J, M, state])
    seen, keep = set(), []
    for r in sorted(rows, key=lambda r: (r[0], float(r[1]))):
        if (r[0], r[1]) not in seen:
            seen.add((r[0], r[1]))
            keep.append(r)
    write("why_two_lobes.csv", TRACK_HEADER, keep)
    write("why_two_zero.csv", "D,l0,im,im_folded,J,M,state", sorted(zeros))


# ---------------------------------------------------------------- where the pair is real on the half-period axis
def branch_start(D, om):
    """the track's root of largest l that lies on the axis Im lambda = omega, and the Re lambda where the pair met"""
    rows = sorted((float(r[1]), float(r[2]), float(r[4])) for r in table("why_two_lobes.csv")
                  if float(r[0]) == D and float(r[1]) < 2)
    on = [r for r in rows if abs(r[2] - om) < 2e-3]
    l, a, _ = on[-1] if on else rows[0]
    above = [r for r in rows if r[0] > l]
    return l, a, above[0][1] if above else a, bool(on)


def two_roots(bg, J, l, a1, met):
    """the two roots on the axis at l, the second sought around the mirror image of the first"""
    om = bg.om
    found = []
    for guess in (a1, 2 * met - a1, a1 + 0.02, a1 - 0.02, a1 + 0.05, a1 - 0.05, a1 + 0.1, a1 - 0.1):
        lam, ok, _, _, _ = solve(bg, l, guess + 1j * om, J=J)
        if ok and abs(abs(lam.imag) - om) < 2e-3 and abs(lam.real - a1) < 0.3 \
                and all(abs(lam.real - u.real) > 1e-3 for u in found):
            found.append(complex(lam.real, abs(lam.imag)))
        if len(found) == 2:
            break
    return sorted(found, key=lambda v: v.real)


def branch_job(job):
    """both roots on the axis, followed from where they appear down to l = 1"""
    D, dirs, J = job
    bg = Bg(state_path(D, dirs))
    start = branch_start(D, bg.om)
    l0, a1, met, on = start
    roots = two_roots(bg, J, l0, a1, met) if on else []
    for drop in (0.004, 0.008, 0.016, 0.03, 0.05):        # the track stopped just short of the axis
        if len(roots) == 2:
            break
        roots, l0 = two_roots(bg, J, start[0] - drop, a1, met), start[0] - drop
    say(f"D {D}: at l {l0} the roots on the axis are {[f'{v.real:+.5f}' for v in roots]}")
    say(f"D {D}: start at l {l0}")
    steps = [0.0, 0.001, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.065, 0.08, 0.1, 0.13, 0.16, 0.2,
             0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7]
    targets = [l0 - h for h in steps if l0 - h > 1.004] + [1.0]
    rows, at_one = [], []
    for name, root in zip(("lower", "upper"), roots):
        pts, why = follow(bg, "l", targets, root, lambda l: dict(l=l, J=J), max_miss=0.015, min_step=2e-4,
                          note=f"D {D} {name}")
        say(f"D {D} {name}: {why}")
        rows += [[D, name, f"{v.real:.8f}", f"{v.imag:.8f}", f"{t:.7f}", f"{r:.1e}", J, bg.M, os.path.basename(bg.path)]
                 for t, v, r, _ in pts]
        if pts and abs(pts[-1][0] - 1.0) < 1e-9:
            at_one.append((name, pts[-1][1], True, pts[-1][2]))
    return D, rows, at_one


def branches(dirs, procs, J, only):
    """only: "D,..." to redo those D and merge them into the tables"""
    Ds = [float(v) for v in only.split(",")] if only else list(LOBE_D)
    done = pool(procs, branch_job, [(D, dirs, J) for D in Ds])
    rows, ones = [], []
    if only and os.path.exists(os.path.join(HERE, "why_two_branches.csv")):
        rows = [[float(r[0]), *r[1:]] for r in table("why_two_branches.csv") if float(r[0]) not in Ds]
        ones = [[float(r[0]), *r[1:]] for r in table("why_two_at_one.csv") if float(r[0]) not in Ds]
    for D, r, at_one in done:
        rows += r
        for way, lam, ok, ratio in at_one:
            ones.append([D, way, f"{lam.real:.8f}", f"{lam.imag:.8f}", int(ok), f"{ratio:.1e}", J])
        if not r:
            print(f"D {D}: no track point on the axis")
    write("why_two_branches.csv", "D,way,re,im,l,root_ratio,J,M,state", rows)
    write("why_two_at_one.csv", "D,way,re,im,converged,root_ratio,J", ones)


# ---------------------------------------------------------------- where the pair meets the real axis, Im lambda = 0
def window_job(job):
    """the stretch of l about the track's sign change of Im lambda that has two real rates, its edges by halving"""
    D, dirs, J = job
    bg = Bg(state_path(D, dirs))
    pts = sorted((float(r[1]), float(r[2]), float(r[3])) for r in table("why_two_lobes.csv")
                 if float(r[0]) == D and 1.3 < float(r[1]) <= 2.0)
    i = next(i for i in range(len(pts) - 1) if pts[i][2] * pts[i + 1][2] < 0 and abs(pts[i][2]) < 0.5)
    (l1, a1, b1), (l2, a2, b2) = pts[i], pts[i + 1]
    mid = l1 - b1 * (l2 - l1) / (b2 - b1)
    a = a1 + (mid - l1) / (l2 - l1) * (a2 - a1)
    rows = []

    def two(l, near):
        found = []
        for off in (0.008, -0.008, 0.002, -0.002):
            v, ok, _, _, _ = solve(bg, l, near + off + 0j, J=J, tol=1e-9, maxit=10)
            if ok and abs(v.imag) < 1e-5 and abs(v.real - near) < 0.1 and all(abs(v.real - u) > 2e-4 for u in found):
                found.append(v.real)
            if len(found) == 2:
                break
        rows.append([D, f"{l:.7f}"] + ([f"{u:.8f}" for u in sorted(found)] if len(found) == 2 else ["", ""]) + [J])
        say(f"D {D} window: l {l:.6f}, real rates {[f'{u:+.6f}' for u in sorted(found)]}")
        return found if len(found) == 2 else None

    inside, l_in = None, mid
    for l_in in (mid, mid - 0.002, mid + 0.002, mid - 0.005, mid + 0.005):
        inside = two(l_in, a)
        if inside:
            break
    if not inside:
        say(f"D {D} window: no two real rates found about l {mid:.4f}")
        return rows
    for side in (-1, 1):
        good, roots, bad = l_in, inside, l_in + side * 0.02
        assert not two(bad, sum(roots) / 2), ("two real rates still at l", bad)
        for _ in range(4):
            m = (good + bad) / 2
            got = two(m, sum(roots) / 2)
            good, roots, bad = (m, got, bad) if got else (good, roots, m)
    return rows


def window(dirs, procs, J):
    out = pool(procs, window_job, [(D, dirs, J) for D in (3.85, 3.96, 4.0)])
    rows = [r for rows in out for r in rows]
    write("why_two_window.csv", "D,l,real_low,real_high,J", sorted(rows, key=lambda r: (r[0], float(r[1]))))


# ---------------------------------------------------------------- the l = 1 limit
GAUGES = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]


def end_job(job):
    D, branch, dirs, J, lam0 = job
    bg = Bg(state_path(D, dirs))
    if branch == "shift":
        g = GAUGES[::-1]
    elif (D, branch) == (3.85, "two_lower"):        # through the meeting of the two real rates to g = 1
        g = GAUGES
    else:                                           # enough to show that the rate moves with g
        g = GAUGES[:3]
    pts, why = follow(bg, "g", g, lam0, lambda v: dict(l=1, J=J, gauge=v), note=f"D {D} {branch}")
    say(f"D {D} {branch}: {why}")
    return D, branch, why, [[D, branch, f"{t:.6f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{fold(v.imag, bg.om):.8f}", f"{r:.1e}",
                             f"{m:.1e}", J, bg.M, os.path.basename(bg.path)] for t, v, r, m in pts]


def ends(dirs, procs, J):
    """the gauge g up from 0 at l = 1, for each rate the two-lobed branch ends in, and the shift from 1 down to 0"""
    at1 = [(float(r[0]), "two", complex(float(r[2]), float(r[3]))) for r in table("why_two_lobes.csv")
           if float(r[1]) == 1.0]
    at1 += [(float(r[0]), f"two_{r[1]}", complex(float(r[2]), float(r[3]))) for r in table("why_two_at_one.csv")
            if r[4] == "1"]
    jobs = [(D, name, dirs, J, lam) for D, name, lam in at1 if D in LOBE_D]
    jobs += [(D, "shift", dirs, J, 1.0 + 0j) for D in LOBE_D]
    done = pool(procs, end_job, jobs)
    out = []
    for D, branch, why, r in done:
        out += r
        print(f"D {D} {branch}: {why}")
    write("why_two_ends.csv", "D,branch,g,re,im,im_folded,root_ratio,miss,J,M,state", out)


# ---------------------------------------------------------------- the shift of the center, followed from g = 1 to 0
# Below D 4 it needs 24 harmonics, and a start off exactly 1, where the exponents at the center cannot be counted.
def shift_job(job):
    D, dirs = job
    bg = Bg(state_path(D, dirs))
    pts, why = follow(bg, "g", GAUGES[::-1], 1.002 + 0.001j, lambda g: dict(l=1, J=24, gauge=g), note=f"D {D} shift J 24")
    say(f"D {D} shift: {why}")
    return [[D, f"{g:.6f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{r:.1e}", 24, bg.M] for g, v, r, _ in pts]


def shift_error_job(job):
    """the shift's rate with J harmonics, which is 1 at g = 1"""
    D, J, g, dirs = job
    bg = Bg(state_path(D, dirs))
    v, ok, _, _, ratio = solve(bg, 1, 1.002 + 0.001j, J=J, gauge=g, tol=1e-9)
    say(f"D {D} J {J} g {g}: the shift's rate {v.real:.7f} {v.imag:+.7f}i, converged {ok}")
    return [D, J, g, f"{v.real:.8f}", f"{v.imag:.8f}", f"{abs(v - 1):.1e}", f"{ratio:.1e}", bg.M]


def shift_error(dirs, procs):
    jobs = [(D, J, 1.0, dirs) for D in (5.0, 4.0, 3.96, 3.85) for J in (12, 16, 24)]
    # g = 2 is H0 = H2 + n K, which does not hold the shift
    out = pool(procs, shift_error_job, jobs + [(5.0, 16, 2.0, dirs)])
    write("why_two_shift_error.csv", "D,J,g,re,im,off_one,root_ratio,M", out)


def shift(dirs, procs):
    out = pool(procs, shift_job, [(4.0, dirs)])      # at D 3.96 the path strays to another root near 0.992
    write("why_two_shift.csv", "D,g,re,im,root_ratio,J,M", [r for rows in out for r in rows])


# ---------------------------------------------------------------- D 5: from the stored l = 1 rates, and the zero in l
# the first program's rates at l = 1, D 5, which pass its own constraint test (scalar_waves_l1.csv)
ONE_D5 = (0.721559 + 0j, -0.326525 + 0j, 0.413206 + 1.310089j, -0.907009 + 1.950269j)
UP_ONE = (1.0, 1.004, 1.008, 1.012, 1.016, 1.02, 1.025, 1.03, 1.035, 1.038, 1.039, 1.0394)


def five_job(job):
    k, dirs, J = job
    bg = Bg(state_path(5.0, dirs))
    if k > len(ONE_D5):                                       # does the rate at l = 1 move with the gauge number?
        n = k - len(ONE_D5) - 1
        pts, why = follow(bg, "g", GAUGES[:3], ONE_D5[n], lambda g: dict(l=1, J=J, gauge=g), note=f"D 5 gauge {n}")
        assert why == "done", why
        return [[f"gauge_{n}", "1.0000000", f"{g:.2f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{r:.1e}", J]
                for g, v, r, _ in pts]
    if k < len(ONE_D5):
        pts, why = follow(bg, "l", list(UP_ONE), ONE_D5[k], lambda l: dict(l=l, J=J), max_miss=0.02, min_step=1e-4,
                          note=f"D 5 from {ONE_D5[k]:.3f}")
        say(f"D 5 from {ONE_D5[k]:.3f}: {why}")
        return [[f"from_one_{k}", f"{t:.7f}", "0.00", f"{v.real:.8f}", f"{v.imag:.8f}", f"{r:.1e}", J] for t, v, r, _ in pts]
    # the upper real root's zero, by the secant in l from the two rows of why_two_branches.csv about it
    rows = [r for r in table("why_two_branches.csv") if float(r[0]) == 5 and r[1] == "upper"]
    pts = sorted((float(r[4]), complex(float(r[2]), float(r[3]))) for r in rows if 1.57 < float(r[4]) < 1.582)
    i = next(i for i in range(len(pts) - 1) if pts[i][1].real > 0 >= pts[i + 1][1].real)
    a, b = pts[i], pts[i + 1]
    for _ in range(8):
        l = a[0] - a[1].real * (b[0] - a[0]) / (b[1].real - a[1].real)
        v, ok, _, _, ratio = solve(bg, l, a[1] + (l - a[0]) / (b[0] - a[0]) * (b[1] - a[1]), J=J, tol=1e-9)
        assert ok, ("no root at l", l)
        say(f"D 5 zero: l {l:.7f}, lambda {v.real:+.2e} {v.imag:+.7f}i")
        a, b = (l, v), a if (v.real > 0) == (b[1].real > 0) else b
        a, b = sorted((a, b), key=lambda u: u[0])
        if abs(v.real) < 1e-6:
            break
    assert abs(v.real) < 1e-4, ("no zero", l, v)
    return [["zero_upper", f"{l:.7f}", "0.00", f"{v.real:.8f}", f"{v.imag:.8f}", f"{ratio:.1e}", J]]


def five(dirs, procs, J):
    out = pool(procs, five_job, [(k, dirs, J) for k in range(len(ONE_D5) + 4)])
    write("why_two_five.csv", "kind,l,g,re,im,root_ratio,J", [r for rows in out for r in rows])


# ---------------------------------------------------------------- accuracy of the tracks
ACCURACY = (dict(J=20, ku=44), dict(J=24, ku=44), dict(J=16, cfl=0.5), dict(J=16, x0=5e-5), dict(J=16, xm=0.45),
            dict(J=16, us=0.10))


def accuracy_job(job):
    D, l, dirs = job
    bg = Bg(state_path(D, dirs))
    hit = [r for r in table("why_two_lobes.csv") if float(r[0]) == D and abs(float(r[1]) - l) < 1e-9]
    if not hit:
        return []
    guess = complex(float(hit[0][2]), float(hit[0][3]))
    out = []
    for change in ACCURACY:
        lam, ok, p, fixed, ratio = solve(bg, l, guess, **change)
        cen, con, _ = p.mode(lam, fixed)
        res = max(residual(p, lam, cen, con).values())
        name = " ".join(f"{k}={v}" for k, v in change.items())
        say(f"D {D} l {l} {name}: lambda {lam.real:+.8f} {lam.imag:+.8f}i, moved {abs(lam - guess):.1e}, residual {res:.1e}")
        out.append([D, l, name, f"{guess.real:.8f}", f"{guess.imag:.8f}", f"{lam.real:.8f}", f"{lam.imag:.8f}",
                    f"{abs(lam - guess):.1e}", f"{res:.1e}", int(ok)])
    return out


def accuracy(dirs, procs):
    jobs = [(D, l, dirs) for D in LOBE_D for l in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0)]
    out = [r for rows in pool(procs, accuracy_job, jobs) for r in rows]
    write("why_two_accuracy.csv", "D,l,change,re_table,im_table,re,im,moved,residual,converged", out)


# ---------------------------------------------------------------- what cone_match's fixed step does at larger l
def step_job(job):
    """the tracks' rate again with cone_match.Problem, whose step is h everywhere, from the tracks' rate"""
    D, l, dirs = job
    guess = next(complex(float(r[2]), float(r[3])) for r in table("why_two_lobes.csv")
                 if float(r[0]) == D and abs(float(r[1]) - l) < 1e-9)
    p = Problem(Bg(state_path(D, dirs)), l, **{**BASE, "J": 16})
    p.build()
    lam, ok, _ = p.solve(guess, tol=1e-7, maxit=30)
    say(f"D {D} l {l}: stepped {guess.real:+.6f} {guess.imag:+.6f}i, fixed step {lam.real:+.6f} {lam.imag:+.6f}i, "
        f"converged {ok}")
    return [D, l, f"{guess.real:.8f}", f"{guess.imag:.8f}", f"{lam.real:.8f}", f"{lam.imag:.8f}", f"{abs(lam - guess):.1e}",
            int(bool(ok))]


def step(dirs, procs):
    out = pool(procs, step_job, [(D, l, dirs) for D in (3.85, 4.0) for l in (2.0, 3.0, 4.0, 6.0, 8.0)])
    write("why_two_step.csv", "D,l,re_stepped,im_stepped,re_fixed,im_fixed,moved,converged", out)


# ---------------------------------------------------------------- step 2: d lambda / dD by part
SLOTS = ("angular", "fiber", "coupling", "background")
STENCIL = ((-2, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0))


def state_data(path):
    d = np.load(path)
    return d["zh"], json.loads(str(d["meta"]))


class Family:
    """the states at D0 - 2 h .. D0 + 2 h: the state at D0 and its derivative in D"""

    def __init__(s, dirs, D0, M, tmp, h=0.01):
        s.D0, s.M, s.tmp, s.h = D0, M, tmp, h
        s.z0, s.meta = state_data(state_path(D0, dirs, M))
        s.near, s.dz = {}, 0.0
        for k, w in STENCIL:
            z, meta = state_data(state_path(round(D0 + k * h, 4), dirs, M))
            assert meta["nodes"] == s.meta["nodes"] and meta["M"] == s.meta["M"], "states differ in layout"
            s.near[k] = state_path(round(D0 + k * h, 4), dirs, M)
            s.dz = s.dz + w * z / (12 * h)
        s.count = 0

    def background(s, d_bg=0.0, d_cpl=0.0):
        """the background with its D moved by d_bg and the field's normalization taken at D - 2 = n0 + d_cpl"""
        s.count += 1
        path = os.path.join(s.tmp, f"state{os.getpid()}_{s.count}.npz")
        meta = dict(s.meta, D=float(s.D0 + d_bg))
        np.savez(path, zh=s.z0 + d_bg * s.dz, meta=json.dumps(meta))
        return Bg(path, n_cpl=s.D0 - 2.0 + d_cpl)

    def problem(s, l, J, slot=None, d=0.0, ends=None, **kw):
        n0 = s.D0 - 2.0
        bg = s.background(d if slot == "background" else 0.0, d if slot == "coupling" else 0.0)
        p = Why(bg, l, J=J, n_ang=n0 + (d if slot == "angular" else 0.0), n_fib=n0 + (d if slot == "fiber" else 0.0),
                ends=ends, **kw)
        p.build()
        return p


def null_vectors(p, lam, fixed, dl=1e-5):
    M = p.matching(lam, fixed)
    u, sv, vh = np.linalg.svd(M)
    w, v = u[:, -1], vh[-1].conj()
    Ml = (p.matching(lam + dl, fixed) - p.matching(lam - dl, fixed)) / (2 * dl)
    return w, v, w.conj() @ Ml @ v, M


def slot_slopes(fam, l, J, lam, fixed, base, slot, d, w, v, den, us):
    """{"both", "ends", "interior"}: d lambda / dD from the slot's D, through the two starting subspaces and between them"""
    out = {}
    plus = fam.problem(l, J, slot, d, us=us)
    minus = fam.problem(l, J, slot, -d, us=us)
    for where in ("both", "ends", "interior"):
        pair = []
        for q, sign in ((plus, 1), (minus, -1)):
            if where == "both":
                p = q
            elif where == "ends":
                p = fam.problem(l, J, us=us, ends=q)
            else:
                p = fam.problem(l, J, slot, sign * d, us=us, ends=base)
            pair.append(p.matching(lam, fixed))
        out[where] = -(w.conj() @ ((pair[0] - pair[1]) / (2 * d)) @ v) / den
    return out


NEAR = 0.02                                   # a neighbor's root farther than this from the tracks' prediction is another one


def solved_slope(fam, l, J, lam, us, pred):
    """d lambda / dD of the roots solved on the four neighbor states, each predicted with the slope pred"""
    total, roots = 0.0, {}
    for k, weight in STENCIL:
        guess = lam + k * fam.h * pred
        r, ok, _, _, _ = solve(Bg(fam.near[k]), l, guess, J=J, us=us, tol=1e-9)
        say(f"split l {l} J {J} on {os.path.basename(fam.near[k])}: {r.real:+.7f} {r.imag:+.7f}i, predicted within "
            f"{abs(r - guess):.1e}")
        assert ok and abs(r - guess) < NEAR, ("no root, or another one, on", fam.near[k], r, guess)
        roots[k] = r
        total += weight * r / (12 * fam.h)
    return total, roots


def split_job(job):
    dirs, D0, l, J, M, us, d, guess, pred, tmp = job
    fam = Family(dirs, D0, M, tmp)
    base = fam.problem(l, J, us=us)
    lam, ok, fixed = base.solve(guess, tol=1e-10, maxit=30)
    assert ok, ("no root", l, guess, lam)
    w, v, den, _ = null_vectors(base, lam, fixed)
    say(f"split l {l} J {J} M {M} us {us}: lambda {lam.real:+.8f} {lam.imag:+.8f}i")
    rows = []
    for slot in SLOTS:
        part = slot_slopes(fam, l, J, lam, fixed, base, slot, d, w, v, den, us)
        for where, value in part.items():
            rows.append((l, J, M, us, d, slot, where, value))
            say(f"split l {l} {slot:10s} {where:8s} {value.real:+.7f} {value.imag:+.7f}i")
    slope, _ = solved_slope(fam, l, J, lam, us, pred)
    say(f"split l {l}: solved slope {slope.real:+.7f} {slope.imag:+.7f}i")
    return l, J, M, us, d, lam, slope, rows


def lobes_guess(l, D0):
    """the rate of l lobes at D0 and its slope in D, from the tracks at D 3.96 and 4"""
    with open(os.path.join(HERE, "why_two_lobes.csv")) as f:
        rows = [line.split(",") for line in f.read().split()[1:]]
    at = {float(r[0]): complex(float(r[2]), float(r[3])) for r in rows if abs(float(r[1]) - l) < 1e-9}
    a, b = 3.96, 4.0
    return at[a] + (D0 - a) / (b - a) * (at[b] - at[a]), (at[b] - at[a]) / (b - a)


def split_table(results, drop=None):
    """rows for the CSV and the relative miss of the sum of the parts against the solved slope"""
    rows, miss = [], []
    for l, J, M, us, d, lam, slope, parts in results:
        head = [3.97, l, J, M, us, d, f"{lam.real:.8f}", f"{lam.imag:.8f}"]
        total = 0.0
        for _, _, _, _, _, slot, where, value in parts:
            rows.append(head + [slot, where, f"{value.real:.8f}", f"{value.imag:.8f}"])
            if where == "both" and slot != drop:
                total += value
        rows.append(head + ["sum_of_parts", "both", f"{total.real:.8f}", f"{total.imag:.8f}"])
        rows.append(head + ["solved_slope", "both", f"{slope.real:.8f}", f"{slope.imag:.8f}"])
        miss.append((l, J, M, us, d, abs(total.real - slope.real) / abs(slope.real), abs(total - slope) / abs(slope)))
    return rows, miss


SPLIT_BAR = 0.01


def split(dirs, procs, J, mutate, D0=3.97):
    with tempfile.TemporaryDirectory() as tmp:
        jobs = []
        for l in (2.0, 4.0):
            g, pred = lobes_guess(l, D0)
            jobs.append((dirs, D0, l, J, 64, 0.15, 1e-4, g, pred, tmp))
            jobs.append((dirs, D0, l, J, 48, 0.15, 1e-4, g, pred, tmp))
            jobs.append((dirs, D0, l, J, 64, 0.05, 1e-4, g, pred, tmp))
            jobs.append((dirs, D0, l, 20, 64, 0.15, 1e-4, g, pred, tmp))
            jobs.append((dirs, D0, l, J, 64, 0.15, 3e-4, g, pred, tmp))     # at d 1e-3 the l = 4 background is off
        if mutate == "split":
            jobs = [jobs[0]]
        results = pool(procs, split_job, jobs)
    rows, miss = split_table(results, "coupling" if mutate == "split" else None)
    bad = False
    for l, J, M, us, d, re, both in miss:
        ok = re < SPLIT_BAR
        bad |= not ok
        print(f"  [{'ok' if ok else 'FAIL'}] l {l} J {J} M {M} us {us} delta {d}: the parts against the solved slope of Re lambda "
              f"{re:.2e}, of lambda {both:.2e}, bar {SPLIT_BAR}")
    if not mutate:
        write("why_two_split.csv", "D,l,J,M,us,delta,lambda_re,lambda_im,part,where,dre_dD,dim_dD", rows)
    if bad:
        print("FAIL: the parts do not add up to the solved slope")
    return int(bad)


# ---------------------------------------------------------------- step 3: the coupling scaled by s
COUPLE_D = (3.50, 3.55, 3.60, 3.65, 3.70, 3.75, 3.80, 3.85, 3.90, 3.95, 3.97, 3.99)
S_VALUES = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0)
REMOVED_D = (3.55, 3.65, 3.75, 3.85, 3.95, 3.99)


def crossing(pairs):
    """the D where Re lambda = 0: the cubic through the four points around the sign change; and the same by a line"""
    pairs = sorted(pairs)
    for i in range(len(pairs) - 1):
        if pairs[i][1] > 0 >= pairs[i + 1][1]:
            break
    else:
        return None
    four = pairs[max(0, min(i - 1, len(pairs) - 4)):][:4]
    x = np.array([p[0] for p in four]) - pairs[i][0]
    coef = np.linalg.solve(np.vander(x, len(x)), np.array([p[1] for p in four]))
    roots = [r.real for r in np.roots(coef) if abs(r.imag) < 1e-12 and 0 <= r.real <= pairs[i + 1][0] - pairs[i][0]]
    (a, fa), (b, fb) = pairs[i], pairs[i + 1]
    return a + roots[0], a - fa * (b - a) / (fb - fa)


def couple_job(job):
    """at one D, the root for every s, each started from the ones before"""
    dirs, D, J, start = job
    bg = Bg(state_path(D, dirs))
    targets = list(S_VALUES)
    pts, why = follow(bg, "s", targets, start, lambda s: dict(l=2, J=J, couple={"W": s}), min_step=0.005,
                      note=f"D {D}")
    say(f"D {D}: {why}")
    return D, why, [(t, v, r) for t, v, r, _ in pts], bg.M, os.path.basename(bg.path), bg.om


def couple_starts(dirs, J):
    """the two-lobed rate at every D of COUPLE_D with full coupling, followed down in D from 3.99"""
    order = sorted(COUPLE_D, reverse=True)
    out, hist = {}, []
    for D in order:
        bg = Bg(state_path(D, dirs))
        if not hist:
            guess = START[3.98] + (START[4.0] - START[3.98]) / 2
        elif len(hist) == 1:
            guess = hist[-1][1] + (D - hist[-1][0]) * (-0.65 - 2.6j)
        else:
            (d0, v0), (d1, v1) = hist[-2], hist[-1]
            guess = v1 + (D - d1) / (d1 - d0) * (v1 - v0)
        lam, ok, _, _, ratio = solve(bg, 2, guess, J=J, maxit=40)
        assert ok, ("no root at D", D, guess, lam, ratio)
        say(f"full coupling D {D}: lambda {lam.real:+.7f} {lam.imag:+.7f}i, start off by {abs(lam - guess):.1e}")
        out[D] = lam
        hist.append((D, lam))
    return out


TERMS = {"all of the field equation's": {"W": 0.0}, "H1 in the field equation": {"H1": 0.0},
         "H2 in the field equation": {"H2": 0.0}, "K in the field equation": {"K": 0.0},
         "undifferentiated metric in the field equation": {"value": 0.0},
         "derivatives of the metric in the field equation": {"deriv": 0.0},
         "chi in E_t-theta": {"E1": 0.0}, "chi in E_r-theta": {"E2": 0.0}, "chi in the constraint C": {"C": 0.0}}


def term_job(job):
    """d lambda / d s_j for each coupling term j at s = 1, on the state at D"""
    dirs, D, J, start = job
    bg = Bg(state_path(D, dirs))
    base = Why(bg, 2, J=J)
    base.build()
    lam, ok, fixed = base.solve(start, tol=1e-10)
    w, v, den, _ = null_vectors(base, lam, fixed)
    out, d = {}, 1e-3
    for name, off in TERMS.items():
        key = next(iter(off))
        pair = []
        for sign in (1, -1):
            p = Why(bg, 2, J=J, couple={key: 1.0 + sign * d})
            p.build()
            pair.append(p.matching(lam, fixed))
        out[name] = -(w.conj() @ ((pair[0] - pair[1]) / (2 * d)) @ v) / den
        say(f"D {D} d lambda / ds, {name}: {out[name].real:+.6f} {out[name].imag:+.6f}i")
    return D, lam, out


def couple(dirs, procs, J):
    starts = couple_starts(dirs, J)
    done = pool(procs, couple_job, [(dirs, D, J, starts[D]) for D in COUPLE_D])
    rates = []
    for D, why, pts, M, state, om in done:
        print(f"D {D}: {why}")
        rates += [[D, f"{s:.4f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{fold(v.imag, om):.8f}", f"{r:.1e}", J, M, state]
                  for s, v, r in pts]
    write("why_two_coupling_rates.csv", "D,s,re,im,im_folded,root_ratio,J,M,state", rates)
    rows = []
    for s in S_VALUES:
        pairs = [(D, v.real) for D, _, pts, _, _, _ in done for t, v, _ in pts if abs(t - s) < 1e-9]
        c = crossing(pairs)
        if c:
            rows.append([s, f"{c[0]:.6f}", f"{c[1]:.6f}", len(pairs)])
            print(f"s {s}: D_2 {c[0]:.6f} (line {c[1]:.6f})")
    write("why_two_coupling.csv", "s,D2_cubic,D2_line,points", rows)

    D2 = float(rows[0][1])
    near = sorted(COUPLE_D, key=lambda D: abs(D - D2))[:2]
    terms = pool(procs, term_job, [(dirs, D, J, starts[D]) for D in sorted(near)])
    (Da, la, ta), (Db, lb, tb) = terms
    f = (D2 - Da) / (Db - Da)
    dre_dD = (lb.real - la.real) / (Db - Da)
    out = []
    for name in TERMS:
        dl = ta[name] + f * (tb[name] - ta[name])
        out.append([name, f"{dl.real:.6f}", f"{dl.imag:.6f}", f"{-dl.real / dre_dD:.6f}"])
    write("why_two_coupling_terms.csv", "term,dre_ds,dim_ds,dD2_ds", out)
    # with one term removed altogether: the D where Re lambda is 0
    removed = []
    for name, off in TERMS.items():
        got = pool(procs, removed_job, [(dirs, D, J, starts[D], off) for D in REMOVED_D])
        pairs = [(D, v.real) for D, v, ok in got if ok]
        c = crossing(pairs)
        removed.append([name, f"{c[0]:.6f}" if c else "", f"{c[1]:.6f}" if c else "", len(pairs)])
        print(f"without {name}: D_2 {c}")
    write("why_two_coupling_removed.csv", "term,D2_cubic,D2_line,points", removed)


def removed_job(job):
    """the root at one D with the terms of `off` scaled from 1 to 0 in steps"""
    dirs, D, J, start, off = job
    bg = Bg(state_path(D, dirs))
    key = next(iter(off))
    pts, why = follow(bg, "s", [1.0, 0.75, 0.5, 0.25, 0.0], start, lambda s: dict(l=2, J=J, couple={key: s}),
                      min_step=0.005, note=f"D {D} {key}")
    ok = why == "done"
    return D, pts[-1][1] if pts else 0j, ok


# ---------------------------------------------------------------- step 4: one candidate, predicted at other l
# The answer of the metric lifts Re lambda by an amount taken at l = 2 and scaled as 1 / L, L = l (l + D - 3).
KNOWN_D = {2: 3.973, 3: 3.673, 4: 3.604, 6: 3.555, 8: 3.535}        # notes/SCALAR_WAVES.md
TEST_D = (3.50, 3.55, 3.60, 3.65, 3.70)
TRACK_L = (2.0, 2.25, 2.5, 2.75, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0)
PREDICT_BAR = 0.01


def predict_job(job):
    """the test wave at one D, followed in l from the stored two-lobed rate"""
    dirs, D, J, start = job
    pts, why = follow(Bg(state_path(D, dirs)), "l", list(TRACK_L), start, lambda l: dict(l=l, J=J, couple={"W": 0.0}),
                      note=f"test wave D {D}")
    assert why == "done", (D, why)
    return [[str(int(l)), f"{D:.4f}", f"{v.real:.8f}", f"{v.imag:.8f}"] for l, v, _, _ in pts if l in (3, 4, 6, 8)]


def predict(dirs, procs, J, mutate, stored=False):
    with open(os.path.join(HERE, "why_two_coupling_rates.csv")) as f:
        rates = [line.split(",") for line in f.read().split()[1:]]
    full = {float(r[0]): float(r[2]) for r in rates if float(r[1]) == 1}
    test2 = {float(r[0]): complex(float(r[2]), float(r[3])) for r in rates if float(r[1]) == 0}
    rows = [["2", f"{D:.4f}", f"{v.real:.8f}", f"{v.imag:.8f}"] for D, v in sorted(test2.items())]
    if mutate or stored:                                              # take the test wave's stored rates
        with open(os.path.join(HERE, "why_two_predict.csv")) as f:
            rows += [r[:4] for r in (line.split(",") for line in f.read().split()[1:]) if r[0] != "2"]
    else:
        for got in pool(procs, predict_job, [(dirs, D, J, test2[D]) for D in TEST_D]):
            rows += got
    zeros, bad = [], False
    for l, known in KNOWN_D.items():
        pairs = []
        for r in rows:
            D = float(r[1])
            if int(r[0]) != l or D not in full:
                continue
            L2, Ll = 2 * (D - 1), l * (l + D - 3)
            lift = 0.0 if mutate == "lift" else (full[D] - test2[D].real) * L2 / Ll
            r += [f"{lift:.8f}", f"{float(r[2]) + lift:.8f}"]
            pairs.append((D, float(r[2]) + lift))
        c = crossing(pairs)
        miss = c[0] - known if c else float("nan")
        ok = abs(miss) <= PREDICT_BAR
        bad |= not ok
        # the lift that would put the zero at the known D, and the candidate's there, through the four nearest D
        near = sorted((float(r[1]) for r in rows if int(r[0]) == l and len(r) == 6), key=lambda D: abs(D - known))[:4]
        need, given = (float(np.polyval(np.polyfit(near, [next(f(r) for r in rows if int(r[0]) == l and float(r[1]) == D)
                                                          for D in near], 3), known))
                       for f in (lambda r: -float(r[2]), lambda r: float(r[4])))
        zeros.append([l, f"{c[0]:.6f}" if c else "", known, f"{miss:+.6f}" if c else "", f"{need:.4f}", f"{given:.4f}"])
        print(f"  [{'ok' if ok else 'FAIL'}] l {l}: D_l predicted {zeros[-1][1] or 'none'}, known {known}, "
              f"miss {miss:+.4f}, bar {PREDICT_BAR}{'  (the lift is from this l)' if l == 2 else ''}")
    if not mutate:
        write("why_two_predict.csv", "l,D,re_test,im_test,lift,re_predicted",
              sorted([r for r in rows if len(r) == 6], key=lambda r: (int(r[0]), float(r[1]))))
        write("why_two_predict_zero.csv", "l,D_predicted,D_known,miss,lift_needed_at_D_known,lift_of_candidate_there", zeros)
    if bad:
        print("FAIL: the candidate misses a known D_l")
    return int(bad)


# ---------------------------------------------------------------- controls
BAR_ONE, BAR_STORED = 1e-5, 2e-4
STORED_L1 = (0.721559 + 0j, 0.413206 + 1.310089j)          # scalar_waves_l1.csv, D 5, ranks 1 and 2: the g = 0 system


def check(dirs, mutate):
    """the controls; 1 with a FAIL line"""
    fails = []

    def ck(label, ok, info):
        print(f"  [{'ok' if ok else 'FAIL'}] {label}: {info}", flush=True)
        if not ok:
            fails.append(label)

    other = mutate if mutate in ("coupling", "cone") else None
    d5 = Bg(state_path(5.0, dirs))
    lam, ok, p, fixed, ratio = solve(d5, 1, 0.95 + 0j, J=12, gauge=1.0, mutate=other)
    ck("l = 1, g = 1: the shift of the center has rate 1", ok and abs(lam - 1) < BAR_ONE,
       f"lambda {lam.real:.7f} {lam.imag:+.7f}i, converged {ok}, bar {BAR_ONE:.0e}")
    for want in STORED_L1:
        lam, ok, p, fixed, ratio = solve(d5, 1, want + 0.02 + 0.01j, J=16, mutate=other)
        ck("l = 1, g = 0: the first program's rate", ok and abs(lam - want) < BAR_STORED,
           f"lambda {lam.real:+.6f} {lam.imag:+.6f}i against {want:.6f}, converged {ok}, bar {BAR_STORED:.0e}")
    d4 = Bg(state_path(4.0, dirs))
    start = 3.0 + 8.0j if mutate == "start" else -0.017 + 0.537j
    lam, ok, p, fixed, ratio = solve(d4, 2.0, start, J=12, maxit=12, mutate=other)
    ck("l = 2 at D 4 converges to a root", ok and abs(lam - (-0.01707 + 0.53750j)) < 1e-3,
       f"start {start}, lambda {lam.real:+.6f} {lam.imag:+.6f}i, converged {ok}, sigma ratio {ratio:.1e}")
    if mutate != "start":
        lam, ok, p, fixed, ratio = solve(d4, 2.0, 3.0 + 8.0j, J=12, maxit=12, mutate=other)
        ck("a start far from any rate does not count as converged", not ok,
           f"start 3+8j, ends at {lam.real:+.4f} {lam.imag:+.4f}i, converged {ok}, sigma ratio {ratio:.1e}")
    if fails:
        print("FAIL:", "; ".join(fails))
        return 1
    print("all controls pass")
    return 0


if __name__ == "__main__":
    args, kw = options(sys.argv[1:])
    dirs = {"in": kw.get("in"), "d5": kw.get("d5"), "mid": kw.get("mid")}
    procs, J = int(kw.get("procs", 4)), int(kw.get("J", 16))
    cmd = args[0] if args else ""
    if cmd == "lobes":
        lobes(dirs, procs, J, kw.get("only"))
    elif cmd == "branches":
        branches(dirs, procs, J, kw.get("D"))
    elif cmd == "dpath":
        d_path(dirs, J)
    elif cmd == "window":
        window(dirs, procs, J)
    elif cmd == "step":
        step(dirs, procs)
    elif cmd == "shift":
        shift(dirs, procs)
    elif cmd == "shifterror":
        shift_error(dirs, procs)
    elif cmd == "five":
        five(dirs, procs, J)
    elif cmd == "ends":
        ends(dirs, procs, J)
    elif cmd == "accuracy":
        accuracy(dirs, procs)
    elif cmd == "split":
        sys.exit(split(dirs, procs, J, kw.get("mutate")))
    elif cmd == "couple":
        couple(dirs, procs, int(kw.get("J", 12)))
    elif cmd == "predict":
        sys.exit(predict(dirs, procs, J, kw.get("mutate"), "stored" in kw))
    elif cmd == "check":
        sys.exit(split(dirs, 1, J, "split") if kw.get("mutate") == "split" else check(dirs, kw.get("mutate")))
    else:
        sys.exit(__doc__)
