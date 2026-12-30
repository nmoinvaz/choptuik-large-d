#!/usr/bin/env python3
"""Why the two-lobed distortion of solution 1 starts to grow at D = 3.973 (#1335, notes/WHY_TWO_LOBES.md).

The solver is cone_match.py's (regular solutions from the center and the light cone, matched), with the number of lobes l
taken real: it enters by L = l (l + n - 1), n = D - 2, and by the powers x^l at the center.  For l >= 2 the traceless
equation gives H0 = H2 + (q - 1) K, q = D - 3.  At l = 1 that equation is absent and H0 = H2 + (q - 1 + g) K is a gauge
condition: g = 0 continues the l > 1 system, g = 1 holds the shift of the center, with rate +1.

    python3 why_two.py lobes --in=DIR --d5=DIR [--procs=4]   # why_two_lobes.csv, why_two_zero.csv: rates against real l
    python3 why_two.py ends --in=DIR --d5=DIR [--procs=4]    # why_two_ends.csv: the l = 1 limit in the gauge g
    python3 why_two.py accuracy --in=DIR --d5=DIR            # why_two_accuracy.csv: more harmonics, residuals
    python3 why_two.py split --in=DIR [--mutate=split]       # why_two_split.csv: d lambda / dD at D 3.97 by part
    python3 why_two.py couple --in=DIR --mid=DIR             # why_two_coupling.csv, why_two_coupling_terms.csv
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
    "E2", "C" (chi in that metric equation).  ends: another Why whose equations set the two starting subspaces."""

    def __init__(p, bg, l, J=16, gauge=0, n_ang=None, n_fib=None, couple=None, ends=None, mutate=None, **change):
        super().__init__(bg, l, mutate=mutate, **{**BASE, "J": J, **change})
        assert l == 1 or gauge == 0, "above l = 1 the traceless equation fixes the gauge"
        p.fun = coefficients(gauge, mutate)
        if n_ang is not None:
            p.L = l * (l + n_ang - 1.0)
        if n_fib is not None:
            p.q = n_fib - 1.0
        p.couple, p.ends = couple or {}, ends
        p.stepped = bg.D < 3.8                    # c - x gets small: a fixed step is unstable for the high harmonics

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
        return p.bg.gap(x) / (p.om * (2 * p.J + 1))

    def grid_centre(p):
        if not p.stepped:
            return super().grid_centre()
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
        if not p.stepped:
            return super().grid_cone()
        g, x = [1 - p.us], 1 - p.us
        while x > p.xm:
            x -= min(p.h, p.step(x))
            g.append(x)
        g[-1] = p.xm
        return np.array(g)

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
    sv = np.linalg.svd(p.matching(lam, fixed), compute_uv=False)
    ratio = float(sv[-1] / sv[-2])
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
            lam, ok, _, _, ratio = solve(bg, **make(t), guess=complex(guess))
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
    for _ in range(8):
        t = l0 - v0.real * (l1 - l0) / (v1.real - v0.real)
        guess = v0 + (t - l0) / (l1 - l0) * (v1 - v0)
        lam, ok, _, _, _ = solve(bg, t, guess, J=J)
        assert ok, (note, "no root at", t)
        say(f"{note} zero: l {t:.7f}, lambda {lam.real:+.2e} {lam.imag:+.7f}i")
        if abs(lam.real) < 2e-7:
            return t, lam
        l0, v0, l1, v1 = (l0, v0, t, lam) if lam.real < 0 else (t, lam, l1, v1)
    return t, lam


def d_path(dirs, D):
    """the two-lobed rate at D above 4, followed in D from D 4"""
    guess, last, lam = START[4.0], None, None
    for d in np.arange(4.0, D + 1e-9, 0.25):
        bg = Bg(state_path(float(d), dirs))
        if last is not None:
            guess = lam + (lam - last) if last != lam else lam
        new, ok, _, _, _ = solve(bg, 2, guess, maxit=40)
        assert ok, ("no l = 2 root at D", d, new)
        say(f"D {d}: l = 2 lambda {new.real:+.7f} {new.imag:+.7f}i")
        last, lam = (lam if lam is not None else new), new
    return lam


def lobe_job(job):
    D, way, dirs, J = job
    bg = Bg(state_path(D, dirs))
    start = START[D] if D in START else d_path(dirs, D)
    targets = DOWN if way == "down" else UP
    pts, why = follow(bg, "l", targets, start, lambda l: dict(l=l, J=J), note=f"D {D}")
    z = zero_of(bg, pts, J, f"D {D}")
    say(f"D {D} {way}: {why}")
    return D, way, why, track_rows(D, bg, pts, J), z, bg.om, frequency(pts, bg.om) if pts else None, bg.M, os.path.basename(bg.path)


def lobes(dirs, procs, J):
    jobs = [(D, way, dirs, J) for D in LOBE_D for way in ("down", "up")]
    for D in ZERO_D:
        jobs.append((D, "up" if D < 3.973 else "down", dirs, J))
    done = pool(procs, lobe_job, jobs)
    rows, zeros = [], []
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


# ---------------------------------------------------------------- the l = 1 limit
GAUGES = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]


def end_job(job):
    D, branch, dirs, J, lam0 = job
    bg = Bg(state_path(D, dirs))
    g = GAUGES if branch == "two" else GAUGES[::-1]
    pts, why = follow(bg, "g", g, lam0, lambda v: dict(l=1, J=J, gauge=v), note=f"D {D} {branch}")
    say(f"D {D} {branch}: {why}")
    return D, branch, why, [[D, branch, f"{t:.6f}", f"{v.real:.8f}", f"{v.imag:.8f}", f"{fold(v.imag, bg.om):.8f}", f"{r:.1e}",
                             f"{m:.1e}", J, bg.M, os.path.basename(bg.path)] for t, v, r, m in pts]


def ends(dirs, procs, J):
    with open(os.path.join(HERE, "why_two_lobes.csv")) as f:
        rows = [line.split(",") for line in f.read().split()[1:]]
    at1 = {float(r[0]): complex(float(r[2]), float(r[3])) for r in rows if float(r[1]) == 1.0}
    jobs = [(D, "two", dirs, J, at1[D]) for D in LOBE_D if D in at1]
    jobs += [(D, "shift", dirs, J, 1.0 + 0j) for D in LOBE_D]
    done = pool(procs, end_job, jobs)
    out = []
    for D, branch, why, r in done:
        out += r
        print(f"D {D} {branch}: {why}")
    write("why_two_ends.csv", "D,branch,g,re,im,im_folded,root_ratio,miss,J,M,state", out)


# ---------------------------------------------------------------- accuracy of the tracks
def accuracy_job(job):
    D, l, dirs = job
    bg = Bg(state_path(D, dirs))
    with open(os.path.join(HERE, "why_two_lobes.csv")) as f:
        rows = [line.split(",") for line in f.read().split()[1:]]
    hit = [r for r in rows if float(r[0]) == D and abs(float(r[1]) - l) < 1e-9]
    if not hit:
        return None
    guess = complex(float(hit[0][2]), float(hit[0][3]))
    lam, ok, p, fixed, ratio = solve(bg, l, guess, J=20, ku=44)
    cen, con, _ = p.mode(lam, fixed)
    res = max(residual(p, lam, cen, con).values())
    say(f"D {D} l {l}: J 20 lambda {lam.real:+.8f} {lam.imag:+.8f}i, moved {abs(lam - guess):.1e}, residual {res:.1e}")
    return [D, l, f"{guess.real:.8f}", f"{guess.imag:.8f}", f"{lam.real:.8f}", f"{lam.imag:.8f}", f"{abs(lam - guess):.1e}",
            f"{res:.1e}", int(ok)]


def accuracy(dirs, procs):
    jobs = [(D, l, dirs) for D in LOBE_D for l in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0)]
    out = [r for r in pool(procs, accuracy_job, jobs) if r]
    write("why_two_accuracy.csv", "D,l,re_J16,im_J16,re_J20,im_J20,moved,residual_J20,converged", out)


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


def solved_slope(fam, l, J, lam, us):
    """d lambda / dD of the roots solved on the four neighbor states"""
    total, roots = 0.0, {}
    for k, weight in STENCIL:
        r, ok, _, _, _ = solve(Bg(fam.near[k]), l, lam + k * fam.h * roots.get("slope", -0.6 + 0j), J=J, us=us, tol=1e-9)
        assert ok, ("no root on", fam.near[k])
        roots[k] = r
        total += weight * r / (12 * fam.h)
    return total, roots


def split_job(job):
    dirs, D0, l, J, M, us, d, guess, tmp = job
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
    slope, _ = solved_slope(fam, l, J, lam, us)
    say(f"split l {l}: solved slope {slope.real:+.7f} {slope.imag:+.7f}i")
    return l, J, M, us, d, lam, slope, rows


def lobes_guess(l, D0):
    """the rate of l lobes at D0, from the tracks"""
    with open(os.path.join(HERE, "why_two_lobes.csv")) as f:
        rows = [line.split(",") for line in f.read().split()[1:]]
    at = {float(r[0]): complex(float(r[2]), float(r[3])) for r in rows if abs(float(r[1]) - l) < 1e-9}
    a, b = 3.96, 4.0
    return at[a] + (D0 - a) / (b - a) * (at[b] - at[a])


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
            g = lobes_guess(l, D0)
            jobs.append((dirs, D0, l, J, 64, 0.15, 1e-4, g, tmp))
            jobs.append((dirs, D0, l, J, 48, 0.15, 1e-4, g, tmp))
            jobs.append((dirs, D0, l, J, 64, 0.05, 1e-4, g, tmp))
            jobs.append((dirs, D0, l, 20, 64, 0.15, 1e-3, g, tmp))
        if mutate == "split":
            jobs = [jobs[0]]
        results = pool(procs, split_job, jobs)
    rows, miss = split_table(results, "coupling" if mutate == "split" else None)
    bad = False
    for l, J, M, us, d, re, both in miss:
        ok = re < SPLIT_BAR
        bad |= not ok
        print(f"  [{'ok' if ok else 'FAIL'}] l {l} J {J} M {M} us {us}: the parts against the solved slope of Re lambda "
              f"{re:.2e}, of lambda {both:.2e}, bar {SPLIT_BAR}")
    if not mutate:
        write("why_two_split.csv", "D,l,J,M,us,delta,lambda_re,lambda_im,part,where,dre_dD,dim_dD", rows)
    if bad:
        print("FAIL: the parts do not add up to the solved slope")
    return int(bad)


# ---------------------------------------------------------------- step 3: the coupling scaled by s
COUPLE_D = (3.50, 3.55, 3.60, 3.65, 3.70, 3.75, 3.80, 3.85, 3.90, 3.95, 3.97, 3.99)
S_VALUES = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.0)


def couple_start(dirs, D):
    """the two-lobed rate at D with the full coupling, from the first program's table"""
    known = {3.50: 0.4427 + 2.0j, 3.55: 0.3832, 3.60: 0.3257, 3.65: 0.2712, 3.70: 0.2203, 3.80: 0.1289}
    with open(os.path.join(HERE, "scalar_waves_rates.csv")) as f:
        rows = [line.split(",") for line in f.read().split("\n")[1:] if line]
    for r in rows:
        if abs(float(r[0]) - D) < 1e-9 and r[1] == "2" and r[10] == "1" and known.get(round(D, 2)) is not None \
                and abs(float(r[3]) - known[round(D, 2)].real) < 2e-3:
            return complex(float(r[3]), float(r[4]))
    return None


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
        got = pool(procs, removed_job, [(dirs, D, J, starts[D], off) for D in COUPLE_D])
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
        lobes(dirs, procs, J)
    elif cmd == "ends":
        ends(dirs, procs, J)
    elif cmd == "accuracy":
        accuracy(dirs, procs)
    elif cmd == "split":
        sys.exit(split(dirs, procs, J, kw.get("mutate")))
    elif cmd == "couple":
        couple(dirs, procs, int(kw.get("J", 12)))
    elif cmd == "check":
        sys.exit(split(dirs, 1, J, "split") if kw.get("mutate") == "split" else check(dirs, kw.get("mutate")))
    else:
        sys.exit(__doc__)
