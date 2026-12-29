#!/usr/bin/env python3
"""light_trap.py: how the echo of solution 1 opens and closes the place where light can be held, D = 3.4 to 3.8 (notes/LIGHT_TRAP.md, #1335).

Run from the repository root.

    light_trap.py trap --bg=DIR [--mutate=c|floor]
                                  light_trap.csv and light_trap_open.csv: with the metric held still at each moment, where light can circle (the
                                  least value of V = alpha^2/x^2 - a^2), where it slips off (the next greatest value), and the largest 2m/r
    light_trap.py rays --bg=DIR [--mutate=field|still]
                                  light_trap_rays.csv and light_trap_exit.csv: random rays through the echoing metric, and the moment of the pulse
                                  at which a ray that had stayed at least a half echo goes out through a sphere for the last time

"Held still" is the metric frozen at one tau.  A ray's energy per unit angular momentum is H = y + (c/x) sqrt(y^2 + a^2), y = x p_x/L, c = alpha/a.
Its least value over y is sqrt(V), so frozen rays with sqrt(V_held) <= H < sqrt(V_wall) stay inside the wall.  A half echo T = pi/omega is one
period of the metric; moments are given as tau/T.

`trap` first runs the same code on a planted metric that obeys the same field equation, x c_x = (n - 1) c (a^2 - 1), and whose answers come from its
formula.  It exits 1 and writes nothing when the planted answers are missed.  --mutate=c takes V without the factor a^2 on c, and --mutate=floor
searches for the held place only above x = 0.06; both must exit 1.

`rays` draws NRAY rays: start moment, x in (0.012, 0.1) and direction uniform and independent.  They are followed for 8 half echoes on a table of a
and c, and those that come within 0.01 of the center are left out.  Its checks: on a planted metric that stands still the energy H is kept, and the
rays inside the wall with H below sqrt(V_wall) are exactly those that stay; and a sample of the real rays is followed again by the second
integrator (light_rays_check.py's flow, DOP853, its own table).  --mutate=field drops the term (n - 1)(a^2 - 1) from the equation of motion, and
--mutate=still follows the rays in the metric of one moment; both must exit 1.

    light_trap.py turn --bg=DIR [--mutate=angle|still]
                                  light_trap_turn.csv: at each moment, the largest x from which a ray that starts moving neither out nor in still
                                  turns back within a half echo, in the echoing metric and in the metric of that moment

`turn`: a ray at the held place moves neither out nor in.  Rays are started that way at every x above it, cos theta = -x / c(x), and one turns
back if it moves inward at any time in the half echo.  With the metric still these are exactly the rays inside the wall, so the echoing flow is
compared with the wall itself.  The table also has the rays that all start at the held place's angle, cos theta = -x_held / c(x_held), where a turn
is a change from moving out to moving in; while the trap is closed they take the angle at which it closed or opens again, whichever is nearer.  Its
checks: on the planted metric standing still the first kind turn back up to the wall and the second, given 12 half echoes, up to where the energy
says, H = sqrt(V_wall); and at D 3.5 the second integrator turns a ray back just inside the stored x and not just outside it.  --mutate=angle
starts the first kind at the held place's angle and --mutate=still follows the echoing columns in the still metric; both must exit 1.

    light_trap.py drift --bg=DIR [--mutate=field|start]
                                  light_trap_drift.csv, light_trap_drift_path.csv and light_trap_edge.csv: the closed ray of D 3.45 started
                                  at tau = 0 in the metrics of D 3.45, 3.475 and 3.5, where it is each time the trap reopens, and the cells
                                  of (x, y) at a reopening from which a ray stays inside x = 0.3 for 1 and for 6 more half echoes

`drift` checks that the second integrator puts the ray at the same places, and that at D 3.45 the closed ray returns to itself.  --mutate=field
drops the term of the equation of motion as for `rays`, and --mutate=start moves the second integrator's start by 1 %; both must exit 1.

DIR holds the samples of light_movie.py (its docstring)."""
import math
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import light_movie as M  # noqa: E402

lr, lrc = M.lr, M.lrc
TRAP_CSV = os.path.join(HERE, "light_trap.csv")
OPEN_CSV = os.path.join(HERE, "light_trap_open.csv")
RAYS_CSV = os.path.join(HERE, "light_trap_rays.csv")
EXIT_CSV = os.path.join(HERE, "light_trap_exit.csv")
TURN_CSV = os.path.join(HERE, "light_trap_turn.csv")
PATH_CSV = os.path.join(HERE, "light_trap_drift_path.csv")
PULSE_CSV = os.path.join(HERE, "light_trap_drift.csv")
EDGE_CSV = os.path.join(HERE, "light_trap_edge.csv")
NSTART, TURN_STEPS = 200, 320                              # start places tried in each of two passes, and steps in a half echo
NRAY, HALVES, XOUT, BINS = 4000, 8, (0.12, 0.3), 20        # 0.12 lies inside the wall at D 3.8; 0.3 is outside every wall
SETTINGS = ((192, 480, 320), (288, 720, 640))              # moments and x points of the table, steps in a half echo; the first is the table's
XMIN, XMAX = 0.01, 0.7
NX, NMOMENT = (1500, 6000), (96, 384)                      # two x grids and two numbers of moments; the first of each is the table's


# ---------------------------------------------------------------------------------------------- one moment
def potential(bg, tau, x, mutate=""):
    """V and dV/dx"""
    a, ax, _, al, alx, _ = bg.eval(tau, x)
    if mutate == "c":
        al, alx = al / a, (alx - al * ax / a) / a
    return (al / x) ** 2 - a ** 2, 2 * al * alx / x ** 2 - 2 * al ** 2 / x ** 3 - 2 * a * ax


def bisect(f, lo, hi, iters=50):
    """roots of f between lo and hi, arrays, where f(lo) and f(hi) differ in sign"""
    lo, hi = np.array(lo, float), np.array(hi, float); low = f(lo) < 0
    for _ in range(iters):
        mid = (lo + hi) / 2; same = (f(mid) < 0) == low
        lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
    return (lo + hi) / 2


def trap(bg, tau, nx=NX[0], mutate=""):
    """(x held, x wall, x inner, V held, V wall), or None where V has no least value.  x inner is where V regains its value at the wall."""
    x = np.geomspace(0.06 if mutate == "floor" else XMIN, XMAX, nx); dv = potential(bg, tau, x, mutate)[1]
    rise = np.flatnonzero((dv[:-1] < 0) & (dv[1:] >= 0))
    if not rise.size:
        return None
    i = rise[0]; fall = np.flatnonzero((dv[:-1] > 0) & (dv[1:] <= 0)); fall = fall[fall > i]
    if not fall.size:
        return None
    f = lambda v: potential(bg, tau, v, mutate)[1]
    held, wall = bisect(f, x[[i, fall[0]]], x[[i + 1, fall[0] + 1]])
    vh, vw = potential(bg, tau, np.array([held, wall]), mutate)[0]
    inner = bisect(lambda v: potential(bg, tau, v, mutate)[0] - vw, [XMIN / 2], [held])[0]
    return float(held), float(wall), float(inner), float(vh), float(vw)


def gravity(bg, tau):
    """the largest 2m/r = 1 - 1/a^2 and the x where it sits"""
    x = np.linspace(0.005, 1, 4000); a = bg.eval(tau, x)[0]; i = int(np.argmax(a)); return float(1 - 1 / a[i] ** 2), float(x[i])


def switches(bg, T, moments, nx=NX[0], mutate=""):
    """the moments tau/T at which the trap closes and opens, found between the moments of a grid and then halved down, and the share of T open"""
    s = np.arange(moments + 1) / moments; op = [trap(bg, v * T, nx, mutate) is not None for v in s]; out = []
    for i in range(moments):
        if op[i] != op[i + 1]:
            lo, hi = s[i], s[i + 1]
            for _ in range(30):
                mid = (lo + hi) / 2
                if (trap(bg, mid * T, nx, mutate) is not None) == op[i]:
                    lo = mid
                else:
                    hi = mid
            out.append(("closes" if op[i] else "opens", (lo + hi) / 2))
    edges = [0.0, *(v for _, v in out), 1.0]; state = op[0]; share = 0.0
    for lo, hi in zip(edges, edges[1:]):
        share += (hi - lo) * state; state = not state
    return out, share


# ---------------------------------------------------------------------------------------------- planted metrics
PN, PX0 = 1.5, 0.01                                        # n = D - 2 and the x^2 at which the planted 2m/r peaks
PT = 1.7


def planted_a2(s, x2, mean, swing):
    return 1 + (mean + swing * math.cos(2 * math.pi * s)) * (x2 / PX0) * np.exp(1 - x2 / PX0)


def planted_c(s, x2, mean, swing):
    """from x c_x = (n - 1) c (a^2 - 1) and c = 1 at x = 1"""
    amp = mean + swing * math.cos(2 * math.pi * s)
    return np.exp((PN - 1) / 2 * amp * math.e * (np.exp(-1 / PX0) - np.exp(-x2 / PX0)))


def planted(mean, swing, Nq=192, N=64):                 # 128 nodes miss a by 8e-6, 192 by 7e-8
    """the planted metric sampled like a state and read by the same class"""
    x2 = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2; F = np.zeros((5, Nq + 1, N))
    for j in range(N):
        s = 2 * j / N                                      # N samples of two periods of the metric
        F[2, :, j] = np.sqrt(planted_a2(s, x2, mean, swing)); F[3, :, j] = planted_c(s, x2, mean, swing)
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "planted.npz"); np.savez(p, F=F, om=math.pi / PT, n=PN)
        return lr.State(p)


def planted_exact(s, mean, swing):
    """held, wall and inner x of the planted metric from its formula, or None"""
    from scipy.optimize import brentq

    def V(x):
        return planted_a2(s, x * x, mean, swing) * ((planted_c(s, x * x, mean, swing) / x) ** 2 - 1)

    def dV(x, h=1e-30):
        return float(np.imag(V(x + 1j * h)) / h)           # complex step: exact to rounding
    x = np.geomspace(XMIN, XMAX, 40001); d = np.imag(V(x + 1e-30j)); rise = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0))
    if not rise.size:
        return None
    fall = np.flatnonzero((d[:-1] > 0) & (d[1:] <= 0)); i, j = rise[0], fall[fall > rise[0]][0]
    held, wall = (brentq(dV, x[k], x[k + 1], xtol=1e-14) for k in (i, j))
    return held, wall, brentq(lambda v: V(v) - V(wall), XMIN / 2, held, xtol=1e-14)


PLANTED = (2.6, 1.2)                                       # mean and swing of the planted a^2 - 1: opens and closes once in each period


def planted_trap(mutate):
    bg = planted(*PLANTED); worst = 0.0; agree = True
    for s in np.arange(48) / 48:
        got, want = trap(bg, s * PT, NX[0], mutate), planted_exact(s, *PLANTED)
        if (got is None) != (want is None):
            agree = False
        elif got is not None:
            worst = max(worst, max(abs(g - w) for g, w in zip(got[:3], want)))
    lo, hi = 0.0, 0.5
    for _ in range(30):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if planted_exact(mid, *PLANTED) else (lo, mid)
    sw, share = switches(bg, PT, NMOMENT[0], NX[0], mutate)
    miss = abs(share - 2 * lo)
    ok = agree and worst < 1e-6 and miss < 1e-5 and [w for w, _ in sw] == ["closes", "opens"]
    print(f"{'PASS' if ok else 'FAIL'} planted: open and closed at the same {'48 moments' if agree else 'moments: NO'}; held, wall and inner x within "
          f"{worst:.1e} of the formula (bar 1e-6); open share {share:.6f} against {2 * lo:.6f} (bar 1e-5)", flush=True)
    return ok


# ---------------------------------------------------------------------------------------------- the table
def cmd_trap(bgdir, mutate):
    if not planted_trap(mutate) or mutate:
        return 1
    rows, summary = [], []
    for D in M.BGS:
        bg = lr.State(M.bg_path(bgdir, D)); T = bg.Delta / 2
        fine = 0.0; got = {}
        for i in range(NMOMENT[0]):
            s = i / NMOMENT[0]; t = trap(bg, s * T); g, gx = gravity(bg, s * T); got[i] = t
            rows.append([f"{D:g}", f"{s:.6f}", *(["", "", "", ""] if t is None else [f"{t[0]:.6f}", f"{t[1]:.6f}", f"{t[2]:.6f}", f"{t[4] - t[3]:.6g}"]),
                         f"{g:.6f}", f"{gx:.6f}"])
            u = trap(bg, s * T, NX[1])
            assert (t is None) == (u is None), (D, s, "the two x grids disagree")
            if t is not None:
                fine = max(fine, max(abs(p - q) for p, q in zip(t[:3], u[:3])))
        (sw, share), (sw2, share2) = (switches(bg, T, m) for m in NMOMENT)
        assert [w for w, _ in sw] == ["closes", "opens"] == [w for w, _ in sw2], (D, sw, sw2)
        counted = sum(t is not None for t in got.values()) / NMOMENT[0]
        g = [float(r[6]) for r in rows if r[0] == f"{D:g}"]
        thr = [gravity(bg, v * T)[0] for _, v in sw]
        summary.append([f"{D:g}", f"{T:.6f}", f"{share:.5f}", f"{sw[0][1]:.5f}", f"{sw[1][1]:.5f}", f"{min(g):.4f}", f"{max(g):.4f}",
                        f"{thr[0]:.4f}", f"{thr[1]:.4f}", f"{counted:.5f}", f"{abs(share2 - share):.1e}", f"{fine:.1e}"])
        print(*summary[-1], flush=True)
    M.write_csv(TRAP_CSV, "D moment x_held x_wall x_inner depth gravity_max gravity_x".split(), rows)
    M.write_csv(OPEN_CSV, ("D half_echo open_share closes opens gravity_low gravity_high gravity_at_closing gravity_at_opening open_share_counted "
                           "share_change_more_moments x_change_finer_grid").split(), summary)
    return 0


# ---------------------------------------------------------------------------------------------- rays
class Table:
    """a, c = alpha/a and x da/dx on a grid in tau/T (periodic) and ln x, read with six-point interpolation in both"""

    def __init__(t, bg, T, nt, nx):
        t.T, t.n, t.nt, t.nx = T, bg.n, nt, nx; t.u0 = math.log(0.009); t.du = -t.u0 / (nx - 1); x = np.exp(t.u0 + t.du * np.arange(nx))
        tab = np.empty((3, nt, nx))
        for i in range(nt):
            a, ax, _, al, _, _ = bg.eval(i * T / nt, x); tab[:, i] = a, al / a, x * ax
        t.tab = tab.reshape(3, -1)

    @staticmethod
    def weights(s):
        d = s[None] - np.arange(6.0)[:, None]
        return np.stack([np.prod(d[[j for j in range(6) if j != i]], axis=0) / math.prod(i - j for j in range(6) if j != i) for i in range(6)])

    def __call__(t, s, u):
        """(a, c, x da/dx) at the moments s = tau/T and u = ln x, arrays of one length"""
        fi = (s % 1) * t.nt; i0 = fi.astype(int) - 2; fj = (u - t.u0) / t.du; j0 = np.clip(fj.astype(int) - 2, 0, t.nx - 6)
        idx = ((i0 + np.arange(6)[:, None]) % t.nt)[:, None] * t.nx + (j0 + np.arange(6)[:, None])[None]
        w = t.weights(fi - i0)[:, None] * t.weights(fj - j0)[None]
        return np.einsum("fijr,ijr->fr", t.tab[:, idx], w)


def slope(tab, s, u, y, mutate=""):
    """d(ln x)/dtau and dy/dtau of H = y + (c/x) sqrt(y^2 + a^2)"""
    a, c, au = tab(s, u); S = np.sqrt(y * y + a * a); cx = c * np.exp(-u)
    k = 0.0 if mutate == "field" else (tab.n - 1) * (a * a - 1)
    return 1 + cx * y / S, -cx * ((k - 1) * S + a * au / S)


def march(tab, q, u, y, halves, steps, mutate="", keep=()):
    """rays from the moments q = tau/T.  Returns the time, in half echoes since the start, at which each last went out through each sphere of XOUT
    (nan if never), which went out past the light cone, which came near the center, and the ln x of the rays `keep` after every step."""
    n = q.size; u, y = u.copy(), y.copy(); last = np.full((len(XOUT), n), np.nan); gone = np.zeros(n, bool); central = np.zeros(n, bool)
    h = tab.T / steps; path = [u[list(keep)].copy()]
    for k in range(halves * steps):
        live = np.flatnonzero(~gone & ~central)
        if live.size:
            s = q[live] + (k / steps if mutate != "still" else 0.0); v, w = u[live], y[live]; d = 1 / steps if mutate != "still" else 0.0
            k1 = slope(tab, s, v, w, mutate); k2 = slope(tab, s + d / 2, v + h / 2 * k1[0], w + h / 2 * k1[1], mutate)
            k3 = slope(tab, s + d / 2, v + h / 2 * k2[0], w + h / 2 * k2[1], mutate); k4 = slope(tab, s + d, v + h * k3[0], w + h * k3[1], mutate)
            nv = v + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); nw = w + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            for i, xo in enumerate(XOUT):
                lx = math.log(xo); up = (v < lx) & (nv >= lx)
                last[i, live[up]] = (k + (lx - v[up]) / (nv[up] - v[up])) / steps
            u[live], y[live] = nv, nw
            gone[live] = nv >= 0; central[live] = nv < math.log(0.01)
        if keep:
            path.append(u[list(keep)].copy())
    return last, gone, central, np.array(path)


def draw(tab, n, seed=1335):
    g = np.random.default_rng(seed); q = g.random(n); u = np.log(0.012 + 0.088 * g.random(n))
    a = tab(q, u)[0]
    return q, u, a / np.tan(math.pi * g.random(n))


def planted_rays(mutate):
    """a planted metric that stands still: H is kept, so which rays stay is known"""
    bg = planted(PLANTED[0], 0.0); tab = Table(bg, PT, 8, SETTINGS[0][1]); held, wall, _, vh, vw = trap(bg, 0.0)
    q, u, y = draw(tab, 800); a, c, _ = tab(q, u); H = y + c * np.exp(-u) * np.sqrt(y * y + a * a)
    stay = (np.exp(u) < wall) & (H < math.sqrt(vw) * (1 - 1e-6))
    goes = (H > math.sqrt(vw) * (1 + 1e-6)) | ((np.exp(u) > wall) & (H < math.sqrt(vw) * (1 - 1e-6)))
    h = tab.T / SETTINGS[0][2]; v, w = u.copy(), y.copy(); gone = np.zeros(q.size, bool); near = np.zeros(q.size, bool); drift = 0.0
    for k in range(HALVES * SETTINGS[0][2]):
        live = np.flatnonzero(~gone & ~near); s = q[live]; p, r = v[live], w[live]
        if not live.size:
            break
        k1 = slope(tab, s, p, r, mutate); k2 = slope(tab, s, p + h / 2 * k1[0], r + h / 2 * k1[1], mutate)
        k3 = slope(tab, s, p + h / 2 * k2[0], r + h / 2 * k2[1], mutate); k4 = slope(tab, s, p + h * k3[0], r + h * k3[1], mutate)
        v[live] = p + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); w[live] = r + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        a, c, _ = tab(s, v[live]); E = w[live] + c * np.exp(-v[live]) * np.sqrt(w[live] ** 2 + a * a)
        drift = max(drift, float((np.abs(E - H[live]) / np.abs(H[live])).max()))
        gone[live] = v[live] >= 0; near[live] = v[live] < math.log(0.01)
    wrong = int((stay & (gone | near)).sum()); wrong_out = int((goes & ~gone & ~near & (np.exp(v) < wall)).sum())
    ok = vh > 0 and stay.sum() > 20 and drift < 1e-6 and wrong == 0 and wrong_out == 0
    print(f"{'PASS' if ok else 'FAIL'} planted, standing still: H kept to {drift:.1e} (bar 1e-6); of {int(stay.sum())} rays the wall must hold, "
          f"{wrong} left; of {int(goes.sum())} it cannot hold, {wrong_out} are still inside it (bars 0)", flush=True)
    return ok


def against_second(bgdir, D, tab, mutate):
    """the same rays of the real metric by the second integrator, over two half echoes"""
    from scipy.integrate import solve_ivp
    b = M.second(bgdir, D, "echo"); q, u, y = draw(tab, 200); steps = SETTINGS[0][2]
    _, _, _, path = march(tab, q, u, y, 2, steps, mutate, keep=range(q.size))
    ts = np.arange(0, 2 * steps + 1, 16); worst = 0.0; used = 0
    for r in range(q.size):
        if used == 16:
            break
        if np.exp(path[:, r]).min() < 0.02:                 # near the center the two treat rays differently
            continue
        x0 = math.exp(u[r]); a = float(b["a"].ev(x0, q[r] * tab.T)); th = math.atan2(1, y[r] / float(tab(q[r:r + 1], u[r:r + 1])[0][0]))

        def f(t, v):
            dX, dp, _ = lrc.flow(b, np.array([t]), v[:2, None], v[2:, None]); return np.concatenate([dX.ravel(), dp.ravel()])
        sol = solve_ivp(f, (q[r] * tab.T, (q[r] + 2) * tab.T), [x0, 0, math.cos(th) * a, math.sin(th)], method="DOP853", rtol=1e-11, atol=1e-13,
                        dense_output=True)
        xs = np.hypot(*sol.sol(q[r] * tab.T + ts / steps * tab.T)[:2]); inside = np.logical_and.accumulate(xs < 0.9)
        worst = max(worst, float(np.abs(xs - np.exp(path[ts, r]))[inside].max())); used += 1
    ok = worst < 1e-4 and used == 16
    print(f"{'PASS' if ok else 'FAIL'} D {D:g}: {used} rays against the second integrator over 2 half echoes: x differs by at most {worst:.1e} "
          f"(bar 1e-4)", flush=True)
    return ok


def cmd_rays(bgdir, mutate):
    if not planted_rays(mutate) and not mutate:
        return 1
    good = True
    for D in (3.4, 3.5) if mutate else ():
        bg = lr.State(M.bg_path(bgdir, D)); tab = Table(bg, bg.Delta / 2, *SETTINGS[0][:2])
        good &= against_second(bgdir, D, tab, mutate)
    if mutate:
        return 1                                            # the two lines above must both read FAIL
    opens = {r["D"]: (float(r["closes"]), float(r["opens"])) for r in M.read_csv(OPEN_CSV)}
    hist, summary = [], []
    for D in M.BGS:
        bg = lr.State(M.bg_path(bgdir, D)); T = bg.Delta / 2; closes, again = opens[f"{D:g}"]; res = []
        for k, (nt, nx, steps) in enumerate(SETTINGS):
            tab = Table(bg, T, nt, nx)
            if k == 0 and D in (3.4, 3.5, 3.8) and not against_second(bgdir, D, tab, mutate):
                return 1
            q, u, y = draw(tab, NRAY); last, gone, central, _ = march(tab, q, u, y, HALVES, steps)
            res.append((q, last, gone, central))
        for i, xo in enumerate(XOUT):
            row = [f"{D:g}", f"{xo:g}", NRAY]; vals = []
            for k, (q, last, gone, central) in enumerate(res):
                use = gone & ~central & (last[i] >= 1); s = (q[use] + last[i][use]) % 1
                lag = (s - closes) % 1; shut = float((lag < again - closes).mean()) if use.any() else float("nan")
                vals.append((int(central.sum()), int((~gone & ~central).sum()), int(use.sum()), shut, *(np.percentile(lag, (25, 50, 75)) if use.any() else [float('nan')] * 3)))
                if k == 0:
                    for j, c in enumerate(np.histogram(s, BINS, (0, 1))[0]):
                        hist.append([f"{D:g}", f"{xo:g}", f"{j / BINS:.2f}", int(c)])
            a, b = vals
            both = np.isfinite(res[0][1][i]) & np.isfinite(res[1][1][i]) & res[0][2] & res[1][2] & (res[0][1][i] < 3)
            moved = float(np.median(np.abs(res[0][1][i] - res[1][1][i])[both])) if both.any() else float("nan")
            row += [a[0], a[1], a[2], f"{a[3]:.4f}", f"{again - closes:.4f}", *(f"{v:.3f}" for v in a[4:]), b[2], f"{b[3]:.4f}", f"{b[5]:.3f}", f"{moved:.1e}"]
            summary.append(row); print(*row, flush=True)
    M.write_csv(RAYS_CSV, "D x_out moment_from exits".split(), hist)
    M.write_csv(EXIT_CSV, ("D x_out rays through_center inside_at_end left_after_a_half_echo share_leaving_while_closed closed_share "
                           "lag_after_closing_q1 lag_median lag_q3 fine_left fine_share_while_closed fine_lag_median fine_exit_time_change").split(), summary)
    return 0 if good else 1


# ---------------------------------------------------------------------------------------------- the wall against the real flow
def turns_back(tab, q, u, y, halves, steps, still, fixed):
    """which of the rays started at the moments q turn back within `halves` half echoes, before the light cone, and when (in half echoes).  A turn
    is a change from moving out to moving in.  A ray started level (not fixed) that begins to fall inward has turned back at once."""
    n = q.size; u, y = u.copy(), y.copy(); turned = np.zeros(n, bool); when = np.full(n, np.nan); h = tab.T / steps; d = 0.0 if still else 1 / steps
    was_out = np.zeros(n, bool)
    if not fixed:                                             # level rays: the sign of the radial acceleration at the start
        e = 1e-6; v0, w0 = slope(tab, q, u, y)
        turned = slope(tab, q if still else q + e / tab.T, u + e * v0, y + e * w0)[0] - v0 < 0; when[turned] = 0.0
    live = np.flatnonzero(~turned)
    for k in range(halves * steps + 1):
        if not live.size:
            break
        s = q[live] + k * d; v, w = u[live], y[live]
        k1 = slope(tab, s, v, w)
        back = was_out[live] & (k1[0] <= 0)
        turned[live[back]] = True; when[live[back]] = k / steps; was_out[live] = k1[0] > 1e-12
        if k == halves * steps:                              # the velocity at the very end is looked at, and no further step taken
            break
        k2 = slope(tab, s + d / 2, v + h / 2 * k1[0], w + h / 2 * k1[1]); k3 = slope(tab, s + d / 2, v + h / 2 * k2[0], w + h / 2 * k2[1])
        k4 = slope(tab, s + d, v + h * k3[0], w + h * k3[1])
        u[live] = v + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y[live] = w + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        live = live[~back & (u[live] < 0)]
    return turned, when


def farthest(tab, q, x_from, still, cot=None, halves=1, steps=TURN_STEPS):
    """for each moment q: the largest start x, above x_from, that turns back (nan if none), and how often the answer changes along x.  cot: the
    fixed starting angle of each moment; without it every ray starts level, moving neither out nor in.  Also returns when the farthest one turns."""
    n = q.size; top = np.minimum(20 * x_from, 0.9)
    grid = x_from[:, None] * (top / x_from * (1 / 1.001))[:, None] ** (np.arange(NSTART) / (NSTART - 1)) * 1.001

    def run(x):
        xs, qq = x.ravel(), np.repeat(q, x.shape[1]); u = np.log(xs); a, c, _ = tab(qq, u)
        if cot is None:
            cos = np.clip(-xs / c, -0.999999, 0); y = a * cos / np.sqrt(1 - cos * cos)
        else:
            y = a * np.repeat(cot, x.shape[1])
        t, w = turns_back(tab, qq, u, y, halves, steps, still, cot is not None); return t.reshape(x.shape), w.reshape(x.shape)
    t = run(grid)[0]; last = np.where(t.any(1), NSTART - 1 - np.argmax(t[:, ::-1], 1), 0); flips = (t[:, 1:] != t[:, :-1]).sum(1)
    lo, hi = grid[np.arange(n), last], grid[np.arange(n), np.minimum(last + 1, NSTART - 1)]
    fine = lo[:, None] + (hi - lo)[:, None] * (np.arange(NSTART) / NSTART)[None]; f, when = run(fine); j = NSTART - 1 - np.argmax(f[:, ::-1], 1)
    best = np.where(f.any(1), fine[np.arange(n), j], lo)
    return np.where(t.any(1), best, np.nan), flips, np.where(t.any(1) & f.any(1), when[np.arange(n), j], np.nan)


def aim(bg, tau, held):
    """cot theta of the ray that moves neither out nor in at x = held: cos theta = -held / c"""
    a, _, _, al, _, _ = bg.eval(tau, np.array([held])); cos = -held * a[0] / al[0]; return float(cos / math.sqrt(1 - cos * cos))


def frozen_by_energy(bg, tau, t, cot):
    """the largest start x with H = a (cos theta + c / x) / sin theta below sqrt(V_wall), from the held place t[0] outward"""
    sin = 1 / math.sqrt(1 + cot * cot); cos = cot * sin

    def over(x):
        a, _, _, al, _, _ = bg.eval(tau, x); return a * (cos + al / a / x) / sin - math.sqrt(t[4])
    return float(bisect(over, [t[0]], [t[1] * 1.001])[0])


def planted_turn(mutate):
    bg = planted(PLANTED[0], 0.0); tab = Table(bg, PT, 8, SETTINGS[0][1]); t = trap(bg, 0.0); cot = aim(bg, 0.0, t[0]); at = np.array([t[0]])
    level = farthest(tab, np.zeros(1), at, True, np.array([cot]) if mutate == "angle" else None)[0][0]
    ok = abs(level / t[1] - 1) < 1e-4
    print(f"{'PASS' if ok else 'FAIL'} planted, standing still: rays started level turn back from up to x = {level:.6f}, the wall is at {t[1]:.6f} "
          f"(bar 1e-4 of it)", flush=True)
    want = frozen_by_energy(bg, 0.0, t, cot); got = farthest(tab, np.zeros(1), at, True, np.array([cot]), 12)[0][0]
    two = abs(got / want - 1) < 1e-4
    print(f"{'PASS' if two else 'FAIL'} planted, standing still, 12 half echoes: rays at the held place's angle turn back from up to x = {got:.6f}, "
          f"the energy says {want:.6f} (bar 1e-4 of it)", flush=True)
    return ok and two


def second_turns(b, q, x, T):
    """does the ray started level at x at the moment q turn back within a half echo, by the second integrator"""
    from scipy.integrate import solve_ivp
    a, al = float(b["a"].ev(x, q * T)), float(b["al"].ev(x, q * T)); cos = -x * a / al

    def f(t, v):
        dX, dp, _ = lrc.flow(b, np.array([t]), v[:2, None], v[2:, None]); return np.concatenate([dX.ravel(), dp.ravel()])
    sol = solve_ivp(f, (q * T, (q + 1) * T), [x, 0, cos * a, math.sqrt(1 - cos * cos)], method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
    ts = np.concatenate([[q * T + 1e-6], np.linspace(q * T, (q + 1) * T, 2001)[1:]]); d = f_all(b, ts, sol.sol(ts))
    return bool(d[0] < 0 or ((d[:-1] > 0) & (d[1:] <= 0)).any())


def f_all(b, ts, v):
    """the radial velocity of the second integrator's states"""
    dX = lrc.flow(b, ts, v[:2], v[2:])[0]; return (dX * v[:2]).sum(0)


def cmd_turn(bgdir, mutate):
    if not planted_turn(mutate) or mutate == "angle":
        return 1
    opens = {r["D"]: (float(r["closes"]), float(r["opens"])) for r in M.read_csv(OPEN_CSV)}
    rows = []
    for D in M.BGS:
        bg = lr.State(M.bg_path(bgdir, D)); T = bg.Delta / 2; tab = Table(bg, T, *SETTINGS[0][:2]); closes, again = opens[f"{D:g}"]
        merge = {}                                                  # held place and angle at the two moments the trap is shut
        for name, s in (("closes", closes - 2e-4), ("opens", again + 2e-4)):
            h = trap(bg, s * T)[0]; merge[name] = (h, aim(bg, s * T, h))
        q = np.arange(NMOMENT[0]) / NMOMENT[0]; held = np.empty(q.size); cot = np.empty(q.size); wall = np.full(q.size, np.nan)
        is_open = np.zeros(q.size, bool)
        for i, s in enumerate(q):
            t = trap(bg, s * T)
            if t is None:
                held[i], cot[i] = merge["closes" if s - closes < again - s else "opens"]
            else:
                is_open[i] = True; held[i], wall[i] = t[:2]; cot[i] = aim(bg, s * T, t[0])
        frozen = mutate == "still"
        still = farthest(tab, q, held, True)[0]; real, f2, when = farthest(tab, q, held, frozen)
        astill = farthest(tab, q, held, True, cot)[0]; areal = farthest(tab, q, held, frozen, cot)[0]
        if np.array_equal(real, still, equal_nan=True):
            print(f"FAIL D {D:g}: the echoing columns equal the still ones"); return 1
        fine = farthest(Table(bg, T, *SETTINGS[1][:2]), q, held, False, steps=2 * TURN_STEPS)[0]
        both = np.isfinite(fine) & np.isfinite(real); unsure = int((np.isfinite(fine) != np.isfinite(real)).sum())
        miss = np.abs(fine[both] / real[both] - 1)
        for i, s in enumerate(q):
            rows.append([f"{D:g}", f"{s:.6f}", int(is_open[i]), f"{held[i]:.6f}",
                         *("" if np.isnan(v) else f"{v:.6f}" for v in (wall[i], still[i], real[i], astill[i], areal[i])),
                         "" if np.isnan(when[i]) else f"{when[i]:.3f}", int(f2[i])])
        o = is_open & np.isfinite(real); w = real[o] / wall[o] - 1
        sv = is_open & np.isfinite(still); sm = np.abs(still[sv] / wall[sv] - 1)
        print(f"D {D:g}: open moments: still metric against the wall, median {100 * np.median(sm):.2f}%; echoing against the wall "
              f"{100 * w.min():+.0f}% to {100 * w.max():+.0f}% (median {100 * np.median(w):+.0f}%), {int((is_open & ~np.isfinite(real)).sum())} with none.  "
              f"Closed moments: {int((~is_open & np.isfinite(real)).sum())} of {int((~is_open).sum())} still turn rays back, up to x = "
              f"{np.nanmax(np.where(is_open, np.nan, real)) if np.isfinite(real[~is_open]).any() else float('nan'):.4f}.  Finer table and steps: "
              f"{unsure} moments differ in whether any turns back, median change {np.median(miss):.1e}, largest {miss.max():.1e}.  At "
              f"{int((np.isfinite(when) & (when == 0)).sum())} of {int(np.isfinite(when).sum())} moments the farthest ray turns at the very start", flush=True)
        if D == 3.5:
            b = M.second(bgdir, D, "echo"); used = bad = 0
            for i in range(0, q.size, 6):
                if np.isfinite(real[i]) and f2[i] == 1:
                    used += 1; bad += (not second_turns(b, q[i], real[i] * 0.997, T)) + second_turns(b, q[i], real[i] * 1.003, T)
            ok = used >= 8 and bad == 0
            print(f"{'PASS' if ok else 'FAIL'} D {D:g}: at {used} moments the second integrator turns a ray back 0.3% inside the stored x and not 0.3% "
                  f"outside it; {bad} disagree (bar 0)", flush=True)
            if not ok:
                return 1
    M.write_csv(TURN_CSV, "D moment open x_held x_wall x_still x_echoing x_angle_still x_angle_echoing echoing_turns_at answer_changes".split(), rows)
    return 0


# ---------------------------------------------------------------------------------------------- from one reopening to the next
RING_D, DRIFT_D = 3.45, (3.45, 3.475, 3.5)                 # the ring ray of RING_D, started at tau = 0 in each of DRIFT_D
PULSES, MORE, STAY_OUT = 10, 6, 0.3                        # reopenings recorded; half echoes of the longer set; a ray that goes beyond has left
EX, EY = (0.02, 0.2, 180), (-2.0, 0.4, 160)                # x and y of the cells of the sets: low edge, high edge, number
RETURNS = 1e-4                                             # how closely the ring ray must come back at D 3.45
DOTS = np.linspace(0, 2, 81)                               # moments, in half echoes, at which the paths of the start are written


def follow(tab, q, u, y, halves, steps, mutate=""):
    """one ray from the moment q = tau/T: ln x and y after every step"""
    u, y = np.array([u], float), np.array([y], float); q = np.array([q], float); h = tab.T / steps; d = 1 / steps; out = [(u[0], y[0])]
    for k in range(int(round(halves * steps))):
        s = q + k * d; k1 = slope(tab, s, u, y, mutate); k2 = slope(tab, s + d / 2, u + h / 2 * k1[0], y + h / 2 * k1[1], mutate)
        k3 = slope(tab, s + d / 2, u + h / 2 * k2[0], y + h / 2 * k2[1], mutate); k4 = slope(tab, s + d, u + h * k3[0], y + h * k3[1], mutate)
        u = u + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y = y + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        out.append((u[0], y[0]))
        if not math.log(0.01) < u[0] < 0:
            break
    return np.array(out)


def pulses_stayed(tab, q, u, y, halves, steps):
    """for rays from the moment q: how many whole half echoes each goes on without passing STAY_OUT or coming near the center"""
    n = u.size; u, y = u.copy(), y.copy(); done = np.zeros(n, int); live = np.arange(n); h = tab.T / steps; d = 1 / steps
    for m in range(halves):
        for k in range(steps):
            if not live.size:
                return done
            s = np.full(live.size, q + m + k * d); v, w = u[live], y[live]
            k1 = slope(tab, s, v, w); k2 = slope(tab, s + d / 2, v + h / 2 * k1[0], w + h / 2 * k1[1])
            k3 = slope(tab, s + d / 2, v + h / 2 * k2[0], w + h / 2 * k2[1]); k4 = slope(tab, s + d, v + h * k3[0], w + h * k3[1])
            u[live] = v + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); y[live] = w + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            live = live[(u[live] < math.log(STAY_OUT)) & (u[live] > math.log(0.01))]
        done[live] = m + 1
    return done


def second_path(b, x, y, ts, T):
    """x and y of the ray started at (x, y) at tau = 0, at the moments ts = tau/T, by the second integrator"""
    from scipy.integrate import solve_ivp
    a = float(b["a"].ev(x, 0.0)); th = math.atan2(1, y / a)

    def f(t, v):
        dX, dp, _ = lrc.flow(b, np.array([t]), v[:2, None], v[2:, None]); return np.concatenate([dX.ravel(), dp.ravel()])

    def left(t, v):
        return math.hypot(v[0], v[1]) - 0.8
    left.terminal = True
    sol = solve_ivp(f, (0, ts[-1] * T), [x, 0, math.cos(th) * a, math.sin(th)], method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True,
                    events=left)
    ts = ts[ts * T <= sol.t[-1]]; v = sol.sol(ts * T); r = np.hypot(v[0], v[1])
    return ts, r, (v[0] * v[2] + v[1] * v[3]) / (v[0] * v[3] - v[1] * v[2])


def cmd_drift(bgdir, mutate):
    opens = {float(r["D"]): (float(r["closes"]), float(r["opens"])) for r in M.read_csv(OPEN_CSV)}
    ring = lr.State(M.bg_path(bgdir, RING_D))
    z, Phi, _, nr = lr.newton_scan(ring, 0.0, ring.Delta / 2, np.geomspace(0.06, 0.11, 6), np.linspace(-0.8, 0.0, 9), nsteps=400,
                                   xlim=(ring.XLO, 1.0), iters=30)
    stable = [j for j in np.flatnonzero(nr < 1e-9) if abs(Phi[0, 0, j] + Phi[1, 1, j]) < 2]
    assert stable, "no stable closed ray found"
    x0, y0 = float(z[0, stable[0]]), float(z[1, stable[0]])
    print(f"start: the stable closed ray of D {RING_D:g} at tau = 0, x = {x0:.6f}, y = {y0:.6f}", flush=True)
    path_rows, pulse_rows, edge_rows, good = [], [], [], True
    for D in DRIFT_D:
        bg = lr.State(M.bg_path(bgdir, D)); T = bg.Delta / 2; tab = Table(bg, T, *SETTINGS[0][:2]); steps = 2 * TURN_STEPS
        closes, again = opens[D]; halves = PULSES + 1
        full = follow(tab, 0.0, math.log(x0), y0, halves, steps, mutate); s = np.arange(len(full)) / steps
        at = [again + k for k in range(PULSES) if again + k <= s[-1]]
        pts = [(math.exp(np.interp(v, s, full[:, 0])), float(np.interp(v, s, full[:, 1]))) for v in at]
        for v in DOTS:
            if v <= s[-1]:
                path_rows.append([f"{D:g}", f"{v:.6f}", f"{math.exp(np.interp(v, s, full[:, 0])):.6f}", f"{np.interp(v, s, full[:, 1]):.6f}"])
        xc = EX[0] + (EX[1] - EX[0]) * (np.arange(EX[2]) + 0.5) / EX[2]; yc = EY[0] + (EY[1] - EY[0]) * (np.arange(EY[2]) + 0.5) / EY[2]
        X, Y = np.meshgrid(xc, yc)
        kept = pulses_stayed(tab, again, np.log(X.ravel()), Y.ravel(), MORE, TURN_STEPS).reshape(X.shape)
        for level in (1, MORE):
            for j in range(EY[2]):
                on = np.concatenate([[False], kept[j] >= level, [False]]); edge = np.flatnonzero(on[1:] != on[:-1])
                edge_rows += [[f"{D:g}", level, f"{yc[j]:.5f}", f"{EX[0] + (EX[1] - EX[0]) * a / EX[2]:.5f}",
                               f"{EX[0] + (EX[1] - EX[0]) * b / EX[2]:.5f}"] for a, b in zip(edge[::2], edge[1::2])]
        still_in = pulses_stayed(tab, again, np.log(np.array([p[0] for p in pts])), np.array([p[1] for p in pts]), 1, steps)
        for k, ((x, y), v) in enumerate(zip(pts, at)):
            pulse_rows.append([f"{D:g}", k + 1, f"{v:.5f}", f"{x:.6f}", f"{y:.6f}", int(still_in[k] >= 1 and x < STAY_OUT)])
        first_out = next((k + 1 for k, p in enumerate(pulse_rows[-len(pts):]) if not p[5]), 0) if pts else 1
        moved = max(math.hypot(x - pts[0][0], y - pts[0][1]) for x, y in pts)
        # the second program follows the same start as far as the third reopening
        b2 = M.second(bgdir, D, "echo"); ts = np.array(at[:3]); t2, r2, y2 = second_path(b2, x0 * (1.01 if mutate == "start" else 1), y0, ts, T)
        miss = max(math.hypot(r - p[0], q - p[1]) for r, q, p in zip(r2, y2, pts)) if t2.size else math.inf
        agrees = t2.size == ts.size and miss < 1e-4
        print(f"{'PASS' if agrees else 'FAIL'} D {D:g}: the second integrator puts the ray at the first {t2.size} reopenings within {miss:.1e} of "
              f"these (bar 1e-4)", flush=True)
        good &= agrees
        if D == RING_D:
            back = len(pts) == PULSES and moved < RETURNS
            print(f"{'PASS' if back else 'FAIL'} D {D:g}: the closed ray is at the same x and y at all {len(pts)} reopenings within {moved:.1e} "
                  f"(bar {RETURNS:g})", flush=True)
            good &= back
        print(f"D {D:g}: reopens at {again:.4f}; at the reopenings x = " + " ".join(f"{p[0]:.4f}" for p in pts) +
              f"; first reopening from which it does not stay one more pulse: {first_out or 'none'} (0 = all {len(pts)} stay); "
              f"cells that stay 1 more pulse {int((kept >= 1).sum())}, {MORE} more {int((kept >= MORE).sum())}", flush=True)
    if not good:
        return 1
    M.write_csv(PATH_CSV, "D moment x y".split(), path_rows)
    M.write_csv(PULSE_CSV, "D reopening moment x y stays_one_more".split(), pulse_rows)
    M.write_csv(EDGE_CSV, "D more_pulses y x_from x_to".split(), edge_rows)
    return 0


def main(argv):
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    cmd = next((v for v in argv if not v.startswith("--")), "")
    mutate = kw.get("mutate", "")
    mutations = {"trap": ("c", "floor"), "rays": ("field", "still"), "turn": ("angle", "still"), "drift": ("field", "start")}
    assert cmd in mutations and mutate in ("", *mutations[cmd]) and "bg" in kw, __doc__
    return {"trap": cmd_trap, "rays": cmd_rays, "turn": cmd_turn, "drift": cmd_drift}[cmd](kw["bg"], mutate)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
