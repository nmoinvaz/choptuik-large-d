#!/usr/bin/env python3
"""border_second.py: tuned borders at D = 4 by the evolution of solver/newmath/family_referee.py (#1331).

    border_second.py ref SOL.txt [--N=16]                    the stored solution's own zero profile and gap ratio, from its piece 0
    border_second.py modes SOL.txt OUT.npz [--N=18 --m=11 --turns=5]   the growing modes of a stored solution, as profiles at piece 0
    border_second.py border OUTDIR SOL.txt [options]          one strength-tuned border, and the difference of its two sides

The unknown is h = d(r phi)/dr on outgoing cones, X = r/R with R the radius of the domain's last ray, as in
family_referee.py (Christodoulou 1986).  Nothing of aim_tune*.py is used.  Between two zeros of the central d h/dX the time steps are
fixed, so the map from the strength to the state at the next zero is smooth; at each zero the domain is cut to a ray just outside the
self-similar cone, from a schedule made once (the cut is exact: rays move inward and do not cross, so the data outside a ray never
reach inside it).  2m/r = 1 - gbar/g.  --mutate=adaptive takes the time steps of family_referee's own evolve, which change with
the state, and must make the test of a smooth difference fail."""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "newmath"))
import family_referee as FR  # noqa: E402

np.seterr(all="ignore")
BAR = "bar"


class Segment:
    """one Chebyshev grid of family_referee on a state H, with the fixed time step of its schedule entry"""

    def __init__(s, core, N, dt=None):
        s.core, s.N = core, N
        s.g = FR.Grid(min(0.5 * core, 0.1), 2.0, N, 0.5, N + 4)
        s.dt = dt
        s.w = np.concatenate([[(b - a) / 2 / (n - 1)**2] * n for a, b, n in zip(s.g.ed, s.g.ed[1:], s.g.n)])

    def ratio(s, H):
        g = s.g
        gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
        return float((abs(g.X - gm / gm[-1]) / s.w).max())

    def gm1(s, H):
        g = s.g
        return float((g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2)))[-1])

    def rk4(s, H, h):
        g = s.g
        U = H[:, None]
        k1 = g.rhs(U)
        k2 = g.rhs(U + h / 2 * k1)
        k3 = g.rhs(U + h / 2 * k2)
        U = U + h / 6 * (k1 + 2 * k2 + 2 * k3 + g.rhs(U + h * k3))
        U[g.inn] = U[g.out]
        return U[:, 0]

    def advance(s, H, tau):
        """floor(tau / dt) steps of dt and one shorter one, so the result is smooth in tau and in H"""
        n = int(tau // s.dt)
        for _ in range(n):
            H = s.rk4(H, s.dt)
        r = tau - n * s.dt
        return s.rk4(H, r) if r > 0 else H

    def slope(s, H):
        return float(s.g.D[0] @ H)


def cfl_dt(seg, H, tau, cfl):
    """family_referee's own step for a piece of length tau (ceil of the count), the control of --mutate=adaptive"""
    return tau / math.ceil(tau * seg.ratio(H) / cfl)


def to_zero(seg, H, R0, chunk=0.02, adaptive=None):
    """evolve from the state H (edge radius R0) to the next zero of the central slope.  Returns H there, the elapsed -ln R, the elapsed
    u, the largest ratio |v| / w met (for the schedule's step) and the largest 2m/r of the states passed"""
    t, u, sign, top, ratio, prev = 0.0, 0.0, 0.0, 0.0, 0.0, None

    def du(tt, G, tau):
        return 2 * R0 * math.exp(-tt) / seg.gm1(G) * tau

    while t < 12:
        if adaptive:
            seg.dt = cfl_dt(seg, H, chunk, adaptive)
        mid = seg.advance(H, chunk / 2)
        new = seg.advance(mid, chunk / 2)
        ratio = max(ratio, seg.ratio(H))
        sl = seg.slope(new)
        gH, gmid, gnew = (seg.gm1(x) for x in (H, mid, new))
        top = max(top, largest_2mr(seg, new))
        if sign and sl * sign < 0:
            a, fa, b, fb = 0.0, seg.slope(H), chunk, sl
            for _ in range(40):
                c = b - fb * (b - a) / (fb - fa)
                fc = seg.slope(seg.advance(H, c))
                a, fa, b, fb = b, fb, c, fc
                if abs(b - a) < 1e-15 or fb == fa or fb == 0:
                    break
            Hz, tz = seg.advance(H, b), t + b
            mz = seg.advance(H, b / 2)
            u += 2 * R0 * b * (math.exp(-t) / gH + 4 * math.exp(-t - b / 2) / seg.gm1(mz) + math.exp(-t - b) / seg.gm1(Hz)) / 6
            return Hz, tz, u, ratio, top
        u += 2 * R0 * chunk * (math.exp(-t) / gH + 4 * math.exp(-t - chunk / 2) / gmid + math.exp(-t - chunk) / gnew) / 6
        if not sign and t > 0.2:
            sign = math.copysign(1.0, sl)
        H, t = new, t + chunk
    raise RuntimeError("no next zero")


def two_m_over_r(seg, H):
    g = seg.g
    gg = np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
    return 1 - (g.B @ gg) / gg


def largest_2mr(seg, H):
    return float(two_m_over_r(seg, H)[1:].max())


def regrid(seg, H, Xc, core, N, dt=None):
    """the state seen from the ray at X = Xc of the grid of seg, on a new grid"""
    new = Segment(core, N, dt)
    return new, seg.g.at(H[:, None], Xc * new.g.X)[:, 0]


def core_of(fn):
    """size of the smallest structure of a profile fn(X) at the center, as family_referee.Saved.grids"""
    X = np.r_[0, np.geomspace(1e-7, 1, 3000)]
    return 1 / np.abs(np.gradient(fn(X), X)).max()


HOLE, DISP = 0.95, 0.05


class Reference:
    """the profile of a stored solution at its first central zero, seen from the cone, for fitting the cone of another state"""

    def __init__(s, path, N):
        s.o = FR.Saved(path)
        core = core_of(lambda X: s.o(0, X))
        seg = Segment(core, N)
        H = s.o(0, seg.g.X)
        seg.dt = 0.7 / seg.ratio(H)
        s.H, s.t, s.u, _, _ = to_zero(seg, H, 1.0)
        s.seg, s.xs = seg, np.linspace(0.02, 1, 300)
        s.turn = np.sign(float((seg.g.D @ seg.g.D)[0] @ s.H))
        s.half = s.o.h

    def fit(s, seg, H):
        """X_c in (0, 1.5] for which H(X_c x) is +- the reference profile, and the rms miss"""
        from scipy.optimize import minimize_scalar
        sg = np.sign(float((seg.g.D @ seg.g.D)[0] @ H)) / s.turn
        A = s.seg.g.at(s.H[:, None], s.xs)[:, 0] * sg

        def miss(Xc):
            return float(np.sum((seg.g.at(H[:, None], Xc * s.xs)[:, 0] - A)**2))
        m = minimize_scalar(miss, bounds=(0.3, 1.0), method="bounded", options={"xatol": 1e-13})
        return m.x, math.sqrt(m.fun / len(s.xs))


def start_fn(o, Xm, modes=(), eps=()):
    """the profile of the start on X in [0, 1] of a domain whose last ray is Xm times the solution's cone"""
    def f(X):
        v = o(0, X * Xm)
        for m, e in zip(modes, eps):
            v = v + e * m(X * Xm)
        return v
    return f


def run(start, q, schedule, N, cuts=None, cone_ref=None, margin=1.02, fit_max=1e-2, stop_after=None, adaptive=None):
    """one run of the start (profile function at X in [0, 1]) times q.  With cone_ref (a Reference) the run fits the cone at each zero
    and appends the cut to schedule ((Xe, core, dt) per segment, the first being the start's); without it, the entries of schedule are
    used, the last one again when it runs out.  Returns a dict."""
    fresh = cone_ref is not None
    core = core_of(start) if fresh else schedule[0][1]
    seg = Segment(core, N)
    H = q * start(seg.g.X)
    if fresh:
        schedule.clear()
        seg.dt = 0.7 / seg.ratio(H)
        schedule.append((1.0, core, seg.dt))
    else:
        seg.dt = schedule[0][2]
    out = dict(zero=[], t=[], u=[], top=[], H=[], Xc=[], resid=[], status="", last=0.0)
    R0 = 1.0
    for k in range(stop_after or 40):
        if fresh:
            seg.dt = 0.7 / seg.ratio(H)
        try:
            Hz, t, u, ratio, top = to_zero(seg, H, R0, adaptive=adaptive)
        except RuntimeError:
            out["status"], out["last"] = "disp", largest_2mr(seg, H)
            return out
        if fresh:
            schedule[-1] = (schedule[-1][0], schedule[-1][1], 0.7 / max(ratio, seg.ratio(H)))
        out["t"].append(t)
        out["u"].append(u)
        out["top"].append(top)
        out["H"].append(Hz.copy())
        R0 *= math.exp(-t)
        out["last"] = largest_2mr(seg, Hz)
        if top > HOLE:
            out["status"] = "hole"
            return out
        if k >= 1 and top < DISP:
            out["status"] = "disp"
            return out
        if fresh:
            Xc, res = cone_ref.fit(seg, Hz)
            out["Xc"].append(Xc)
            out["resid"].append(res)
            Xe = min(1.0, Xc * margin) if res < fit_max else 1.0
            core = core_of(lambda X: seg.g.at(Hz[:, None], Xe * X)[:, 0])
            schedule.append((Xe, core, 0.0))
        else:
            Xe, core, _ = schedule[min(k + 1, len(schedule) - 1)]
        seg, H = regrid(seg, Hz, Xe, core, N)
        seg.dt = schedule[min(k + 1, len(schedule) - 1)][2] if not fresh else 0.7 / seg.ratio(H)
        R0 *= Xe
    out["status"] = "long"
    return out
