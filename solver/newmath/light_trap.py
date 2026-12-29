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


def main(argv):
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    cmd = next((v for v in argv if not v.startswith("--")), "")
    mutate = kw.get("mutate", "")
    mutations = {"trap": ("c", "floor"), "rays": ("field", "still")}
    assert cmd in mutations and mutate in ("", *mutations[cmd]) and "bg" in kw, __doc__
    return {"trap": cmd_trap, "rays": cmd_rays}[cmd](kw["bg"], mutate)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
