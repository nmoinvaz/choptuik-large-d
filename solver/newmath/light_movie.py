#!/usr/bin/env python3
"""light_movie.py: moving pictures of light rays near the middle of solution 1 around D = 3.5 (notes/LIGHT_MOVIE.md, #1335).

Run from the repository root.

    light_movie.py rings  --bg=DIR      solver/newmath/light_movie_rings.csv: closed rays with the echo averaged out, three ways of averaging
    light_movie.py averages --bg=DIR [--mutate=apart|slope]
                                        solver/newmath/light_movie_averages.csv: closed rays with the echo averaged out, seven ways of averaging,
                                        after a planted case with a known ring
    light_movie.py counts --bg=DIR      solver/newmath/light_movie_counts.csv: of 2000 rays, how many are still inside (needs no other CSV)
    light_movie.py draw   --bg=DIR      light_movie_35.svg, light_movie_three.svg, light_stay.svg and solver/newmath/light_movie_rays.csv
    light_movie.py --check --bg=DIR [--mutate=shift|echo|count]
                                        drawn positions against a second integrator (1e-3), and the ray counts by a second program

--check exits 1 on a miss.  It must fail with --mutate=shift (moves one drawn dot), --mutate=echo (holds the panel with the echo averaged out to
the rays with the echo) and --mutate=count (recounts D = 3.4 on the D = 3.45 background).

The rays are those of light_rays.py in (x, y = x pi), x = r/(-t).  The second program is light_rays_check.py's flow in Cartesian coordinates with its
own interpolation of the same background.

"echo" is the solution as it is.  "averaged" holds a and c = alpha/a at their means over one echo at every x, alpha = <a><c>.  "averaged_lapse" holds a
and alpha at their means.  In both the slope of alpha is that of the averaged alpha itself.  "formula_slope" (rings only) takes the slope of c from
x c_x = (n - 1) c (a^2 - 1) with the averaged a and c, which those do not satisfy.

averages: with y = x p_x / L the energy of a ray per unit angular momentum is H = y + (c/x) sqrt(y^2 + a^2), and (ln x, y) are a canonical pair.
In a metric that does not change, H is least over y at sqrt(alpha^2/x^2 - a^2), so closed rays are the extrema of V = alpha^2/x^2 - a^2 and the
stable ones its minima; six of the seven ways average the metric and take those.  "ray_energy" averages H over the echo at fixed (ln x, y), the
first-order average of the ray equations, and takes the extrema of its least value over y.  At a closed ray that least value is the angle turned
per unit of tau.  averages exits 1 unless the planted ring is found, "a_c" and "a_alpha" give the closed rays of light_movie_rings.csv (found
there from the ray equations), and "ray_energy" with the echo removed first gives "a_c"; it writes the CSV only without --mutate.
--mutate=apart averages c and sqrt(y^2 + a^2) separately; --mutate=slope takes the slope of c from the field equation.

DIR holds `light_rays.py sample STATE.npz --out=DIR --Nq=N --refine=20` of the states of hp/data/lowD_states named in BGS below (N is the number
after _nq).  Those of D = 3.4 and 3.5 are also in choptuik-large-d-raw2, I1335-mm5/in/bg."""
import csv
import math
import os
import sys
import tempfile
import xml.etree.ElementTree as ET

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
ARGV, sys.argv = sys.argv, sys.argv[:1]                    # the two ray programs read sys.argv when imported
import light_rays as lr  # noqa: E402
import light_rays_check as lrc  # noqa: E402
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

sys.argv = ARGV

BGS = {3.4: "lift1231_D3.4000_M192_nq400", 3.45: "lowDmac15_D3.4500_M160_nq400", 3.475: "lowDmac15_D3.4750_M160_nq400",
       3.5: "lift1231_D3.5000_M192_nq240", 3.55: "lowDhm_D3.5500_M96_nq240", 3.6: "lowDhm_D3.6000_M96_nq240", 3.8: "lift1231_D3.8000_M160_nq240"}
RINGS_CSV = os.path.join(HERE, "light_movie_rings.csv")
COUNTS_CSV = os.path.join(HERE, "light_movie_counts.csv")
RAYS_CSV = os.path.join(HERE, "light_movie_rays.csv")
AVERAGES_CSV = os.path.join(HERE, "light_movie_averages.csv")
ECHO_RINGS = os.path.join(HERE, "light_rays_rings.csv")
SVGS = {"35": "light_movie_35.svg", "three": "light_movie_three.svg", "stay": "light_stay.svg"}
MARKS = (1, 2, 3, 4, 5, 10, 20)
NRAYS, SPREAD, NBUNDLE = 2000, 2.5, 12                     # rays counted; half-width of the bundle in degrees; rays in the bundle
HALVES, PER_HALF = 6, 48                                   # half echoes shown and drawn frames in each
DUR, MOVE = 14.0, 12.5                                     # seconds of a loop and of motion in it
TOL = 1e-3


# ---------------------------------------------------------------------------------------------- backgrounds
class Mean(lr.Bg):
    """a and alpha held at their means over an echo"""
    sh = 1

    def __init__(s, path, kind):
        z = np.load(path); F, om, n = z["F"], float(z["om"]), float(z["n"]); s.om, s.n, s.Delta = om, n, 2 * np.pi / om
        a, al = mean_nodes(F, kind); u = np.cos(np.pi * np.arange(F.shape[1]) / (F.shape[1] - 1)); V = C.chebvander(u, F.shape[1] - 1)
        s.ca, s.cl = np.linalg.solve(V, a), np.linalg.solve(V, al)
        s.d = [(C.chebder(c), C.chebder(c, 2)) for c in (s.ca, s.cl)]

    def eval(s, tau, x):
        x = np.clip(np.asarray(x, float), 0.005, 1.0); u = 1 - 2 * x ** 2; out = []
        for c, (d1, d2) in zip((s.ca, s.cl), s.d):
            f1 = C.chebval(u, d1); out += [C.chebval(u, c), -4 * x * f1, -4 * f1 + 16 * x ** 2 * C.chebval(u, d2)]
        return tuple(out)


class Vec(lr.State):
    """lr.State for one time per ray"""

    def eval(s, tau, x):
        x = np.clip(np.asarray(x, float), 0.5 * s.XLO, 1.0); u = 1 - 2 * x ** 2
        e = s.ww[:, None] * np.exp(1j * s.om * s.kk[:, None] * np.atleast_1d(tau)[None, :]); cf = np.einsum("imk,kb->imb", s.Ck, e, optimize=True).real
        val = lambda c: C.chebval(u, c, tensor=False)
        a, c, aq, aqq = val(cf[0]), val(cf[1]), val(-2 * C.chebder(cf[0])), val(4 * C.chebder(cf[0], 2))
        k = s.n - 1; ax = 2 * x * aq; axx = 2 * aq + 4 * x ** 2 * aqq; cx = c * k * (a ** 2 - 1) / x
        cxx = cx * k * (a ** 2 - 1) / x + c * k * (2 * a * ax / x - (a ** 2 - 1) / x ** 2)
        return a, ax, axx, a * c, ax * c + a * cx, axx * c + 2 * ax * cx + a * cxx


def mean_nodes(F, kind):
    a = F[2].mean(-1)
    return a, a * F[3].mean(-1) if kind == "averaged" else (F[2] * F[3]).mean(-1)


def bg_path(bg, D):
    p = os.path.join(bg, BGS[D] + ".npz")
    if not os.path.exists(p):
        sys.exit(f"{p} is missing: see the sampling command in the docstring")
    return p


def first(bg, D, kind):
    """the background for the first program"""
    return lr.State(bg_path(bg, D)) if kind == "echo" else Mean(bg_path(bg, D), kind)


def second(bg, D, kind):
    """the background for the second program"""
    if kind == "echo":
        return lrc.state(bg_path(bg, D))
    z = np.load(bg_path(bg, D)); F = z["F"].copy(); a, al = mean_nodes(F, kind); F[2], F[3] = a[:, None], (al / a)[:, None]
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "mean.npz"); np.savez(p, F=F, om=z["om"], n=z["n"])
        return lrc.state(p)


def half_echo(bg_dir, D):
    return math.pi / float(np.load(bg_path(bg_dir, D))["om"])


# ---------------------------------------------------------------------------------------------- the first program
def integrate(b, x0, y0, T, halves, per_half=PER_HALF, sub=10):
    """rays from tau = 0: x and the angle at halves * per_half + 1 times, the time each crosses the light cone x = 1 (in half echoes, inf if none)
    and the angle there.  A ray that has crossed stays at x = 1."""
    x, y = np.array(x0, float), np.array(y0, float); phi = np.zeros_like(x); left = np.full(x.size, np.inf); h = T / per_half / sub
    xs, phis = [x.copy()], [phi.copy()]

    def f(t, x, y):
        X, P, Ph, _ = lr.field_y(b, t, x, y); return X, P, Ph
    for k in range(halves * per_half * sub):
        t = k * h; inside = np.isinf(left)
        if inside.any():
            u, v = x[inside], y[inside]
            k1 = f(t, u, v); k2 = f(t + h / 2, u + h / 2 * k1[0], v + h / 2 * k1[1]); k3 = f(t + h / 2, u + h / 2 * k2[0], v + h / 2 * k2[1])
            k4 = f(t + h, u + h * k3[0], v + h * k3[1])
            nu, nv, dphi = (h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(3))
            nu, nv = u + nu, v + nv; wall = nu < lr.State.XLO; nu = np.where(wall, lr.State.XLO, nu); nv = np.where(wall, np.abs(nv), nv)
            out = nu >= 1; frac = np.where(out, (1 - u) / np.where(out, nu - u, 1), 1)
            i = np.flatnonzero(inside); x[i] = np.where(out, 1, nu); y[i] = nv; phi[i] += frac * dphi; left[i[out]] = (k + frac[out]) / (per_half * sub)
        if (k + 1) % sub == 0:
            xs.append(x.copy()); phis.append(phi.copy())
    return np.array(xs), np.array(phis), left


def bundle(a_at_start, x0, y0):
    """NBUNDLE rays from (x0, y0 = a cot theta) with directions theta spread by SPREAD degrees on each side"""
    off = np.linspace(-SPREAD, SPREAD, NBUNDLE); th = math.atan2(1, y0 / a_at_start) + np.radians(off)
    return np.full(NBUNDLE, x0), a_at_start / np.tan(th), off


# ---------------------------------------------------------------------------------------------- rings
def rest_points(b):
    from scipy.optimize import fsolve

    def f(z, tau=0.0):
        X, P, _, _ = lr.field_y(b, tau, z[:1], z[1:]); return np.array([X[0], P[0]])
    found = []
    for x0 in np.geomspace(0.02, 0.3, 8):
        for y0 in (-1.1, -0.85, -0.65, -0.45):
            with np.errstate(all="ignore"):
                z, _, ier, _ = fsolve(f, [x0, y0], full_output=True, xtol=1e-13)
                ok = ier == 1 and 0.011 < z[0] < 0.99 and np.abs(f(z)).max() < 1e-8
            if ok and not any(np.abs(z - w).max() < 1e-6 for w in found):
                found.append(z)
    out = []
    for z in sorted(found, key=lambda v: v[0]):
        J = np.array([(f(z + h) - f(z - h)) / 2e-6 for h in np.eye(2) * 1e-6]).T; w = np.linalg.eigvals(J)
        out.append((z, w[np.argmax(w.real + 1e-9 * w.imag)]))
    return out


def cmd_rings(bg):
    rows = []
    for D in BGS:
        full = lr.State(bg_path(bg, D)); miss = max(float(full.spectral_cx_miss(t, np.linspace(0.02, 0.9, 89)).max()) for t in np.linspace(0, full.Delta / 2, 9))
        for kind in ("averaged", "averaged_lapse", "formula_slope"):
            if kind == "formula_slope":
                b = lr.State(bg_path(bg, D)); m = b.kk == 0; b.Ck, b.kk, b.ww = b.Ck[:, :, m], b.kk[m], b.ww[m]
            else:
                b = Mean(bg_path(bg, D), kind)
            pts = rest_points(b)
            for z, w in pts:
                word = "unstable" if abs(w.imag) < 1e-6 else "spiral out" if w.real > 1e-4 else "stable"
                rows.append([f"{D:g}", kind, f"{z[0]:.6f}", f"{z[1]:.6f}", f"{w.real:.4f}", f"{abs(w.imag):.4f}", word, f"{miss:.1e}"])
            if not pts:
                rows.append([f"{D:g}", kind, "", "", "", "", "none", f"{miss:.1e}"])
            print(D, kind, [r[2:7] for r in rows if r[0] == f"{D:g}" and r[1] == kind], flush=True)
    write_csv(RINGS_CSV, "D background x y growth swing kind slope_miss".split(), rows)


def write_csv(path, head, rows):
    with open(path, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(head); w.writerows(rows)
    print(f"wrote {os.path.relpath(path)}: {len(rows)} rows")


def read_csv(path):
    with open(path) as h:
        return list(csv.DictReader(h))


# ---------------------------------------------------------------------------------------------- seven averages
XGRID = np.geomspace(0.015, 0.9, 500)


def cheb(nodes):
    """coefficients in u = 1 - 2 x^2 of a function given at the Chebyshev points of u"""
    N = nodes.shape[0] - 1
    return np.linalg.solve(C.chebvander(np.cos(np.pi * np.arange(N + 1) / N), N), nodes)


def with_slope(coef, x):
    """values and slopes in x, shape (len(x),) + the trailing shape of the coefficients"""
    u = 1 - 2 * x ** 2; v = C.chebval(u, coef); d = C.chebval(u, C.chebder(coef))
    return np.moveaxis(v, -1, 0) if v.ndim > 1 else v, np.moveaxis(d, -1, 0) * (-4 * x).reshape((-1,) + (1,) * (d.ndim - 1)) if d.ndim > 1 else -4 * x * d


def mean_metrics(a, c):
    """way of averaging to (a, c or alpha, which of the two) at the points of u, from a and c there over one echo (points, times)"""
    m = lambda q: q.mean(-1); al = a * c
    return {"a_c": (m(a), m(c), "c"), "a_alpha": (m(a), m(al), "alpha"), "a2_alpha2": (np.sqrt(m(a * a)), np.sqrt(m(al * al)), "alpha"),
            "a2_c2": (np.sqrt(m(a * a)), np.sqrt(m(c * c)), "c"), "ln_a_ln_alpha": (np.exp(m(np.log(a))), np.exp(m(np.log(al))), "alpha"),
            "a2_c": (np.sqrt(m(a * a)), m(c), "c")}


def static_ring(A, K, kind):
    """x to (slope of V = alpha^2/x^2 - a^2, y of the ray at rest, angle turned per unit of tau), nan where light cannot circle"""
    ca, ck = cheb(A), cheb(K)

    def at(x):
        a, ax = with_slope(ca, x); al, alx = with_slope(ck, x)
        if kind == "c":
            al, alx = a * al, ax * al + a * alx
        V = (al / x) ** 2 - a * a
        with np.errstate(invalid="ignore"):
            return (np.where(V > 0, 2 * al * alx / x ** 2 - 2 * al ** 2 / x ** 3 - 2 * a * ax, np.nan),
                    -a * x / np.sqrt((al / a) ** 2 - x ** 2), np.sqrt(V))
    return at


def energy_ring(a, c, n, mutate=""):
    """the same for H = y + (c/x) sqrt(y^2 + a^2) averaged over the echo at fixed (ln x, y)"""
    ca, cc = cheb(a), cheb(c)

    def at(x):
        av, ax = with_slope(ca, x); cv, cx = with_slope(cc, x)
        if mutate == "slope":
            cx = (n - 1) * cv * (av ** 2 - 1) / x[:, None]
        ok = cv.mean(-1) > x; lo, hi = np.full(x.size, -1e3), np.zeros(x.size)

        for _ in range(60):                                                     # dH/dy rises with y
            y = (lo + hi) / 2; r = np.sqrt(y[:, None] ** 2 + av ** 2)
            up = 1 + pair(cv, y[:, None] / r, mutate) / x > 0; hi = np.where(up, y, hi); lo = np.where(up, lo, y)
        y = (lo + hi) / 2; r = np.sqrt(y[:, None] ** 2 + av ** 2)
        W = y + pair(cv, r, mutate) / x
        slope = pair(cx, r, mutate) / x - pair(cv, r, mutate) / x ** 2 + pair(cv, av * ax / r, mutate) / x
        return np.where(ok, slope, np.nan), y, np.where(ok, W, np.nan)
    return at


def pair(f, g, mutate):
    """the mean of the product over the echo, or with --mutate=apart the product of the means"""
    return f.mean(-1) * g.mean(-1) if mutate == "apart" else (f * g).mean(-1)


def closed(at, grid=XGRID):
    """[(x, y, angle rate, kind)] where the slope changes sign"""
    from scipy.optimize import brentq
    d = at(grid)[0]; out = []
    for i in np.flatnonzero(d[1:] * d[:-1] < 0):
        x = brentq(lambda v: at(np.array([v]))[0][0], grid[i], grid[i + 1], xtol=1e-13)
        _, y, w = at(np.array([x]))
        out.append((x, float(y[0]), float(w[0]), "stable" if d[i] < 0 else "unstable"))
    return out


def planted(mutate):
    """a = 1 + 0.3 cos, c = c0(x) (1 + 0.4 cos) with c0 = k (x^2 + x*^2) / (2 x*): c0/x is least at x*, so every way of averaging has its stable
    ring there; for the ray energy, y and the angle rate follow from a direct minimum over y at c0/x = k"""
    from scipy.optimize import minimize_scalar
    xs, k = 0.07, math.sqrt(1 + 1.2 ** 2); u = np.cos(np.pi * np.arange(81) / 80); q = (1 - u) / 2; t = 2 * np.pi * np.arange(64) / 64
    a = np.ones((u.size, 1)) * (1 + 0.3 * np.cos(t)); c = (k * (q + xs ** 2) / (2 * xs))[:, None] * (1 + 0.4 * np.cos(t))
    bad = []
    for name, way in mean_metrics(a, c).items():
        got = [r for r in closed(static_ring(*way)) if r[3] == "stable"]
        miss = abs(got[0][0] - xs) if len(got) == 1 else np.inf
        print(f"{'PASS' if miss < 1e-8 else 'FAIL'} planted {name}: stable ring {miss:.1e} from x = {xs}")
        bad += [name] if not miss < 1e-8 else []
    best = minimize_scalar(lambda y: y + k * np.mean((1 + 0.4 * np.cos(t)) * np.sqrt(y * y + (1 + 0.3 * np.cos(t)) ** 2)), bracket=(-2, -0.5, 0), tol=1e-12)
    got = [r for r in closed(energy_ring(a, c, 3.5, mutate)) if r[3] == "stable"]
    miss = max(abs(got[0][0] - xs), abs(got[0][1] - best.x), abs(got[0][2] - best.fun)) if len(got) == 1 else np.inf
    print(f"{'PASS' if miss < 1e-6 else 'FAIL'} planted ray_energy: stable ring, its y and its angle rate within {miss:.1e} of x = {xs}, a direct minimum")
    return bad + (["ray_energy"] if not miss < 1e-6 else [])


def cmd_averages(bg, mutate=""):
    bad = planted(mutate); rows, miss_flow, miss_removed = [], 0.0, 0.0; flow = read_csv(RINGS_CSV)
    for D in BGS:
        z = np.load(bg_path(bg, D)); F, om, n = z["F"], float(z["om"]), float(z["n"]); a, c = F[2], F[3]; half = math.pi / om
        ways = {name: static_ring(*way) for name, way in mean_metrics(a, c).items()}
        ways["ray_energy"] = energy_ring(a, c, n, mutate)
        found = {name: closed(at) for name, at in ways.items()}
        removed = closed(energy_ring(a.mean(-1, keepdims=True), c.mean(-1, keepdims=True), n, mutate))
        miss_removed = max(miss_removed, gap([r[0] for r in removed], [r[0] for r in found["a_c"]]))
        for name, kind in (("a_c", "averaged"), ("a_alpha", "averaged_lapse")):
            theirs = [float(r["x"]) for r in flow if r["D"] == f"{D:g}" and r["background"] == kind and r["x"]]
            miss_flow = max(miss_flow, gap([r[0] for r in found[name]], theirs))
        for name, rings in found.items():
            for x, y, w, stable in rings:
                rows.append([f"{D:g}", name, f"{x:.6f}", f"{y:.6f}", stable, f"{half:.4f}", f"{2 * math.pi / w:.4f}"])
            if not rings:
                rows.append([f"{D:g}", name, "", "", "none", f"{half:.4f}", ""])
        print(f"D {D:g}: " + " | ".join(f"{name} " + (" ".join(f"{r[3]} {r[0]:.4f}" for r in v) or "none") for name, v in found.items()), flush=True)
    for ok, text in ((miss_flow < 2e-6, f"a_c and a_alpha against the closed rays of the ray equations: within {miss_flow:.1e} in x (bar 2e-6)"),
                     (miss_removed < 1e-9, f"ray_energy with the echo removed first against a_c: within {miss_removed:.1e} in x (bar 1e-9)")):
        print(("PASS " if ok else "FAIL ") + text)
        bad += [] if ok else [text]
    if mutate:
        print("FAILED" if bad else "all checks passed")
    elif not bad:
        write_csv(AVERAGES_CSV, "D average x y kind half_echo turn".split(), rows)
    return 1 if bad else 0


def gap(x, w):
    """largest distance between two sorted lists of rings, inf if they differ in number"""
    return max((abs(p - q) for p, q in zip(sorted(x), sorted(w))), default=0.0) if len(x) == len(w) else np.inf


# ---------------------------------------------------------------------------------------------- counts
def starts(b, num, seed=5):
    """the starts of light_rays_check.py caught: x log-uniform from 0.005 to 0.6, any direction, any time of the echo"""
    g = np.random.default_rng(seed); x0 = np.exp(g.uniform(np.log(0.005), np.log(0.6), num)); th = np.pi * g.random(num)
    return x0, th, 2 * b["T"] * g.random(num)


def count(b, num, marks, steps=200):
    """how many of the rays are inside after each of the half echoes in marks, and which are after each, by the second program's flow"""
    x0, th, t = starts(b, num); X = np.stack([x0, 0 * x0]); p = np.stack([np.cos(th) * b["a"].ev(x0, t), np.sin(th)])
    i = np.arange(num); dt = b["T"] / steps; out = {}
    for half in range(1, max(marks) + 1):
        for _ in range(steps if i.size else 0):
            k1 = lrc.flow(b, t, X, p); k2 = lrc.flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1])
            k3 = lrc.flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1]); k4 = lrc.flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
            X = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]); p = p / np.sqrt((p ** 2).sum(0)); t = t + dt
            ok = (X ** 2).sum(0) < 1; X, p, t, i = X[:, ok], p[:, ok], t[ok], i[ok]
            if not i.size:
                break
        if half in marks:
            out[half] = i.copy()
    return out


def cmd_counts(bg):
    rows = []
    for D in BGS:
        for kind in ("echo", "averaged", "averaged_lapse"):
            left = count(second(bg, D, kind), NRAYS, MARKS)
            rows.append([f"{D:g}", kind, NRAYS, *(left[m].size for m in MARKS)])
            print(*rows[-1], flush=True)
    write_csv(COUNTS_CSV, ["D", "background", "rays", *(f"after_{m}" for m in MARKS)], rows)


# ---------------------------------------------------------------------------------------------- the pictures
def colors():
    c = ramp([1, 2, 3, 4, 5, 6])
    return {"ray": c[2], "ring": c[5]}


def radius(x, R):
    """the middle is drawn larger: the drawn distance goes as the square root of x"""
    return R * math.sqrt(x)


def num(v):
    return f"{v:.2f}".rstrip("0").rstrip(".")


def keytime(half):
    return f"{half / HALVES * MOVE / DUR:.5f}".rstrip("0").rstrip(".") or "0"


def animate(attribute, times, values, mode=""):
    return f'<animate attributeName="{attribute}" dur="{DUR:g}s" repeatCount="indefinite"{mode} keyTimes="{";".join(times)}" values="{";".join(values)}"/>'


def shown(times_on, times_off):
    """visible from half echo times_on to times_off, None for the end of the loop"""
    k, v = ["0"], ["0"]
    if times_on <= 0:
        v = ["1"]
    else:
        k.append(keytime(times_on)); v.append("1")
    if times_off is not None:
        k.append(keytime(times_off)); v.append("0")
    return animate("opacity", k, v, ' calcMode="discrete"')


def stage(svg, ident, cx, cy, R, ring, ringlabel):
    """the plane through the center: the light cone, faint circles and the ring (x from, x to)"""
    svg.add(f'<g id="panel-{ident}" data-cx="{num(cx)}" data-cy="{num(cy)}" data-r="{num(R)}">')
    svg.add(f'<circle cx="{num(cx)}" cy="{num(cy)}" r="{num(R)}" fill="none" stroke="{G.INK}" stroke-width="2"/>')
    for x in (0.1, 0.25, 0.5):
        svg.add(f'<circle cx="{num(cx)}" cy="{num(cy)}" r="{num(radius(x, R))}" fill="none" stroke="{G.GRID}" stroke-width="1"/>')
    color = colors()["ring"]
    if ring[1] - ring[0] > 1e-3:
        r0, r1 = radius(ring[0], R), radius(ring[1], R)
        svg.add(f'<circle cx="{num(cx)}" cy="{num(cy)}" r="{num((r0 + r1) / 2)}" fill="none" stroke="{color}" stroke-width="{num(r1 - r0)}" stroke-opacity="0.22"/>')
    else:
        svg.add(f'<circle cx="{num(cx)}" cy="{num(cy)}" r="{num(radius(ring[0], R))}" fill="none" stroke="{color}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    svg.add(f'<circle cx="{num(cx)}" cy="{num(cy)}" r="2" fill="{G.INK_SOFT}"/>')
    svg.text(cx, cy - R - 7, "light cone", size=11, anchor="middle")
    svg.text(cx, cy + radius(ring[1], R) + 15, ringlabel, size=11, anchor="middle", fill=color)
    svg.add("</g>")


def rays(svg, ident, cx, cy, R, xs, phis, left):
    """the dots with fading trails, and the counters below them"""
    color = colors()["ray"]; steps = HALVES * PER_HALF
    for j in range(xs.shape[1]):
        stop = min(left[j], HALVES); ks = [k for k in range(steps + 1) if k / PER_HALF < stop - 1e-9]
        halves = [k / PER_HALF for k in ks]; end = [(xs[k, j], phis[k, j]) for k in ks]
        if left[j] < HALVES:
            halves.append(float(left[j])); end.append((xs[-1, j], phis[-1, j]))
        else:
            halves.append(float(HALVES)); end.append((xs[steps, j], phis[steps, j]))
        px = [cx + radius(x, R) * math.cos(f) for x, f in end]; py = [cy - radius(x, R) * math.sin(f) for x, f in end]
        times = [keytime(h) for h in halves]
        if times[-1] != "1":
            times.append("1"); px.append(px[-1]); py.append(py[-1])
        vx, vy = [num(v) for v in px], [num(v) for v in py]
        gone = animate("opacity", ["0", keytime(left[j]), keytime(left[j] + 0.15), "1"], ["1", "1", "0", "0"]) if left[j] < HALVES - 0.2 else ""
        n = len(halves); arc = [0.0]
        for i in range(1, n):
            arc.append(arc[-1] + math.hypot(float(vx[i]) - float(vx[i - 1]), float(vy[i]) - float(vy[i - 1])))
        d = "M" + " ".join(f"{a},{b}" for a, b in zip(vx[:n], vy[:n]))
        pick = sorted(set(range(0, n, 4)) | {n - 1})
        svg.add(f'<g>{gone}<defs><path id="t-{ident}-{j}" class="trail" d="{d}"/></defs>')
        for length, opacity in ((90, 0.14), (48, 0.22), (18, 0.4)):
            off = [f"{length - arc[i]:.0f}" for i in pick]; kt = [keytime(halves[i]) for i in pick]
            if kt[-1] != "1":
                kt.append("1"); off.append(off[-1])
            svg.add(f'<use href="#t-{ident}-{j}" fill="none" stroke="{color}" stroke-width="2.4" stroke-linecap="round" stroke-opacity="{opacity}" '
                    f'stroke-dasharray="{length} 100000" stroke-dashoffset="{off[0]}">{animate("stroke-dashoffset", kt, off)}</use>')
        svg.add(f'<circle class="ray" data-panel="{ident}" data-ray="{j}" cx="{vx[0]}" cy="{vy[0]}" r="3.2" fill="{color}">'
                f'{animate("cx", times, vx)}{animate("cy", times, vy)}</circle></g>')


def counters(svg, cx, y, phis, left):
    n = len(left); events = sorted(float(v) for v in left if v < HALVES)
    marks = [0.0] + events + [None]
    for i in range(len(marks) - 1):
        if marks[i + 1] is not None and keytime(marks[i]) == keytime(marks[i + 1]):
            continue
        svg.add(f'<g opacity="0">{shown(marks[i], marks[i + 1])}')
        svg.text(cx, y, f"rays still inside: {n - i} of {n}", size=14, fill=G.INK, anchor="middle", tabular=True)
        svg.add("</g>")
    turns = phis.max(axis=1) / (2 * math.pi)
    steps = [(0.0, 0)]
    for k, v in enumerate(turns):
        t = int(v * 10 + 0.5)
        if t > steps[-1][1]:
            steps.append((k / PER_HALF, t))
    for i, (when, t) in enumerate(steps):
        svg.add(f'<g opacity="0">{shown(when, steps[i + 1][0] if i + 1 < len(steps) else None)}')
        svg.text(cx, y + 20, f"turns made: {t / 10:.1f}", size=14, fill=G.INK, anchor="middle", tabular=True)
        svg.add("</g>")


def clock(svg, x0, x1, y):
    svg.line(x0, y, x1, y, G.INK_SOFT, 2)
    for h in range(HALVES + 1):
        x = x0 + (x1 - x0) * h / HALVES
        svg.line(x, y - 5, x, y + 5, G.INK_SOFT, 1); svg.text(x, y + 19, f"{h}", size=12, anchor="middle", tabular=True)
    svg.text((x0 + x1) / 2, y + 37, "time, in half echoes (an echo is one repeat of the solution)", size=12, anchor="middle")
    svg.add(f'<circle cx="{num(x0)}" cy="{num(y)}" r="7" fill="{G.INK}">{animate("cx", ["0", keytime(HALVES), "1"], [num(x0), num(x1), num(x1)])}</circle>')


def finish(svg, height, name):
    text = svg.finish(height)
    with open(os.path.join(HERE, name), "w") as h:
        h.write(text)
    print(f"wrote {name}: {len(text.encode()) / 1000:.0f} kB")


def ring_values(bg):
    """the two rings the bundles start on: averaged at D = 3.5, and the closed ray with the echo at D = 3.4 with its range of x"""
    avg = [r for r in read_csv(RINGS_CSV) if r["D"] == "3.5" and r["background"] == "averaged" and r["kind"] == "stable"]
    echo = [r for r in read_csv(ECHO_RINGS) if r["state"] == BGS[3.4] and r["kind"] == "stable"]
    assert len(avg) == 1 and echo, "ring rows"
    x, y = float(echo[0]["x"]), float(echo[0]["y"])
    b = first(bg, 3.4, "echo"); xs, _, left = integrate(b, [x], [y], half_echo(bg, 3.4), 1, per_half=80, sub=5)
    assert np.isinf(left[0]) and abs(xs[-1, 0] - x) < 1e-3, "the closed ray does not close"
    return (float(avg[0]["x"]), float(avg[0]["y"])), (x, y), (float(xs.min()), float(xs.max()))


def panels(bg):
    """movie, panel, D, background, start"""
    (xa, ya), (xe, ye), _ = ring_values(bg)
    a35 = float(first(bg, 3.5, "averaged").eval(0.0, np.array([xa]))[0][0])
    a34 = float(first(bg, 3.4, "echo").eval(0.0, np.array([xe]))[0][0])
    one, three = bundle(a35, xa, ya), bundle(a34, xe, ye)
    return [("35", "as-is", 3.5, "echo", one), ("35", "averaged", 3.5, "averaged", one),
            ("three", "D3.4", 3.4, "echo", three), ("three", "D3.5", 3.5, "echo", three), ("three", "D3.8", 3.8, "echo", three)]


def cmd_draw(bg):
    (xa, _), _, band = ring_values(bg); runs, rows = {}, []
    for movie, panel, D, kind, (x0, y0, off) in panels(bg):
        xs, phis, left = integrate(first(bg, D, kind), x0, y0, half_echo(bg, D), HALVES)
        runs[movie, panel] = (xs, phis, left)
        for j in range(NBUNDLE):
            rows.append([movie, panel, f"{D:g}", kind, j, f"{off[j]:.4f}", f"{x0[j]:.8f}", f"{y0[j]:.8f}", "" if np.isinf(left[j]) else f"{left[j]:.4f}",
                         f"{phis[-1, j] / 2 / math.pi:.4f}"])
        print(movie, panel, "left after", " ".join("-" if np.isinf(v) else f"{v:.2f}" for v in left), flush=True)
    write_csv(RAYS_CSV, "movie panel D background ray offset_deg x0 y0 left_half_echoes turns".split(), rows)

    def legend_lines(svg, y, lines):
        for i, line in enumerate(lines):
            svg.text(20, y + 18 * i, line, size=12.5)

    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, "Can light keep circling? Dimension D = 3.5", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "The same twelve rays of light, started together in slightly different directions, in two versions of one space-time.", size=13)
    for panel, cx, head, subs in (("as-is", 220, "As the solution is", ("it echoes: it repeats itself, smaller each time",)),
                                  ("averaged", 660, "With the echo averaged out", ("each place keeps its average over one echo.",
                                                                                  "One way of averaging: others leave no ring here."))):
        svg.text(cx, 82, head, size=15, fill=G.INK, anchor="middle", weight="bold")
        for i, line in enumerate(subs):
            svg.text(cx, 99 + 16 * i, line, size=12, anchor="middle")
        stage(svg, panel, cx, 328, 180, (xa, xa), "the averaged ring")
        xs, phis, left = runs["35", panel]; rays(svg, panel, cx, 328, 180, xs, phis, left); counters(svg, cx, 533, phis, left)
    clock(svg, 140, 740, 584)
    legend_lines(svg, 652, (
        "Each dot is a ray of light; its tail shows where it has just been. The picture is the flat slice through the center.",
        "It shrinks along with the solution, so a ray that stays put here is falling into the collapse point.",
        "Outer circle: the light cone of that point. A ray that crosses it never comes back.",
        "Dashed circle: where light circles for ever once the echo is averaged out. The rays start on it, and stay very close together.",
        "The middle is drawn larger: the thin circles lie at 1/10, 1/4 and 1/2 of the way to the light cone.",
        "Averaged here: the stretch of distances and the speed of light. Averaging the clock rate instead leaves no ring at D = 3.5."))
    finish(svg, 768, SVGS["35"])

    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, "Held at D = 3.4, lost at D = 3.5, lost sooner at D = 3.8", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "The same twelve rays of light in all three, started on the circle that light can follow for ever at D = 3.4.", size=13)
    for panel, cx in (("D3.4", 150), ("D3.5", 440), ("D3.8", 730)):
        xs, phis, left = runs["three", panel]
        svg.text(cx, 84, f"D = {panel[1:]}", size=15, fill=G.INK, anchor="middle", weight="bold")
        stage(svg, panel, cx, 244, 132, band, "the ring at D = 3.4")
        rays(svg, panel, cx, 244, 132, xs, phis, left); counters(svg, cx, 402, phis, left)
    clock(svg, 140, 740, 458)
    legend_lines(svg, 526, (
        "Each dot is a ray of light; its tail shows where it has just been. Held rays stay so close that the twelve look like one.",
        "The picture is the flat slice through the center, shrinking with the solution. A ray that crosses the light cone is gone.",
        "Colored band: where the circling ray of D = 3.4 runs; the echo moves it in and out. It is drawn in all three to compare.",
        "The middle is drawn larger: the thin circles lie at 1/10, 1/4 and 1/2 of the way to the light cone."))
    finish(svg, 606, SVGS["three"])
    still()


def still():
    rows = {(r["D"], r["background"]): r for r in read_csv(COUNTS_CSV)}
    Ds = sorted({float(d) for d, _ in rows}); color = colors()["ray"]
    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, f"How many of {NRAYS} rays of light are still inside the light cone", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "Rays are started all over the middle, in every direction. Each box counts those that have not yet left.", size=13)
    w, h, top = 66, 34, 128
    for kind, x0, head in (("echo", 90, "as the solution is (it echoes)"), ("averaged", 500, "with the echo averaged out")):
        svg.text(x0 + 2.5 * w, 82, head, size=14, fill=G.INK, anchor="middle", weight="bold")
        svg.text(x0 + 2.5 * w, 101, "after this many half echoes", size=12, anchor="middle")
        for m in range(1, 6):
            svg.text(x0 + (m - 0.5) * w, 120, str(m), size=12, anchor="middle", tabular=True)
        for i, D in enumerate(Ds):
            r = rows[f"{D:g}", kind]
            for m in range(1, 6):
                n = int(r[f"after_{m}"]); shade = math.log1p(n) / math.log1p(NRAYS)
                svg.add(f'<rect class="cell" data-d="{D:g}" data-background="{kind}" data-mark="{m}" data-n="{n}" x="{x0 + (m - 1) * w + 1}" y="{top + i * h + 1}" '
                        f'width="{w - 2}" height="{h - 2}" rx="4" fill="{color}" fill-opacity="{0.6 * shade:.3f}" stroke="{G.GRID}"/>')
                svg.text(x0 + (m - 0.5) * w, top + i * h + 22, str(n), size=13, fill=G.INK, anchor="middle", tabular=True)
    for i, D in enumerate(Ds):
        for x in (50, 460):
            svg.text(x, top + i * h + 22, f"D {D:g}", size=13, fill=G.INK, anchor="middle")
    y = top + len(Ds) * h + 26
    late, lapse = (", ".join(rows[f"{D:g}", kind]["after_20"] for D in Ds) for kind in ("averaged", "averaged_lapse"))
    for i, line in enumerate((
            "A darker box means more rays. A ray that has crossed the light cone never comes back.",
            "Averaged: at every place the stretch of distances and the speed of light are held at their averages over one echo.",
            f"Still inside after 20 half echoes with the echo averaged out, rows top to bottom: {late}.",
            f"Averaging the clock rate instead of the speed of light: {lapse}. Other ways of averaging give other numbers.")):
        svg.text(20, y + 18 * i, line, size=12.5)
    finish(svg, y + 18 * 4, SVGS["stay"])


# ---------------------------------------------------------------------------------------------- checks
def drawn(name):
    """{panel: {ray: (half echoes, drawn positions in units of the light cone's radius, trail positions)}} read back from a movie"""
    root = ET.parse(os.path.join(HERE, name)).getroot(); ns = "{http://www.w3.org/2000/svg}"; frames, out, trails = {}, {}, {}
    for g in root.iter(ns + "g"):
        if g.get("id", "").startswith("panel-"):
            frames[g.get("id")[6:]] = tuple(float(g.get(k)) for k in ("data-cx", "data-cy", "data-r"))
    for p in root.iter(ns + "path"):
        if p.get("class") == "trail":
            trails[p.get("id")[2:]] = np.array([v.split(",") for v in p.get("d")[1:].split()], float)
    for c in root.iter(ns + "circle"):
        if c.get("class") != "ray":
            continue
        panel, j = c.get("data-panel"), int(c.get("data-ray")); cx, cy, R = frames[panel]; an = {a.get("attributeName"): a for a in c.findall(ns + "animate")}
        kt = np.array(an["cx"].get("keyTimes").split(";"), float); px = np.array(an["cx"].get("values").split(";"), float); py = np.array(an["cy"].get("values").split(";"), float)
        halves = np.minimum(kt * DUR / MOVE * HALVES, HALVES)          # the key times are written to five places
        out.setdefault(panel, {})[j] = (halves, np.stack([px - cx, cy - py], 1) / R, (trails[f"{panel}-{j}"] - [cx, cy]) * [1, -1] / R)
    return out


def plane(q):
    """drawn position to position in the plane: the drawn distance is sqrt(x)"""
    return q * np.hypot(q[..., 0], q[..., 1])[..., None]


def reference(b, x0, y0, times):
    """positions of the rays at times (tau), shape (len(times), rays, 2), by the second program's flow"""
    from scipy.integrate import solve_ivp
    n = x0.size; a = b["a"].ev(x0, 0 * x0); th = np.arctan2(1, y0 / a)
    z0 = np.concatenate([x0, 0 * x0, np.cos(th) * a, np.sin(th)])
    out = np.full((times.size, n, 2), np.nan); live = np.arange(n); z = z0.reshape(4, n); t0, done = 0.0, 0
    for stop in np.arange(1, HALVES + 1) * b["T"]:
        sel = np.flatnonzero((times > t0 - 1e-12) & (times <= stop + 1e-9))

        def f(t, v):
            w = v.reshape(4, -1); dX, dp, _ = lrc.flow(b, np.full(w.shape[1], t), w[:2], w[2:]); return np.concatenate([dX.ravel(), dp.ravel()])
        sol = solve_ivp(f, (t0, stop), z[:, live].ravel(), method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
        for i in sel:
            out[i, live] = sol.sol(times[i]).reshape(4, -1)[:2].T
        z[:, live] = sol.y[:, -1].reshape(4, -1); t0 = stop
        live = live[np.hypot(z[0, live], z[1, live]) < 1.5]
        if not live.size:
            break
    return out


def check(bg, mutate):
    bad = []

    def say(ok, text):
        print(("PASS " if ok else "FAIL ") + text, flush=True)
        if not ok:
            bad.append(text)
    movies = {m: drawn(SVGS[m]) for m in ("35", "three")}
    table = read_csv(RAYS_CSV)
    for movie, panel, D, kind, (x0, y0, _) in panels(bg):
        dots = movies[movie][panel]; T = half_echo(bg, D)
        assert sorted(dots) == list(range(NBUNDLE)), f"{panel}: rays missing"
        if mutate == "shift" and (movie, panel) == ("35", "averaged"):
            h, q, tr = dots[3]; q = q.copy(); q[50] += 0.02; dots[3] = (h, q, tr)
        if mutate == "echo" and (movie, panel) == ("35", "averaged"):
            kind = "echo"
        left = {int(r["ray"]): float(r["left_half_echoes"] or "inf") for r in table if r["movie"] == movie and r["panel"] == panel}
        use = {j: dots[j][0] <= min(left[j], HALVES) + 1e-4 for j in dots}
        mids = {j: (dots[j][0][use[j]][1:] + dots[j][0][use[j]][:-1]) / 2 for j in dots}
        halves = np.unique(np.concatenate([np.concatenate([dots[j][0][use[j]], mids[j]]) for j in dots]))
        ref = reference(second(bg, D, kind), x0, y0, halves * T)
        at = corners = trail = 0.0; out = 0
        for j, (h, q, tr) in dots.items():
            h, p = h[use[j]], plane(q[use[j]])
            r = ref[np.searchsorted(halves, h), j]
            miss = np.hypot(*(p - r).T)
            at = max(at, float(np.where(np.isnan(miss), np.inf, miss).max()))
            qm = (q[use[j]][1:] + q[use[j]][:-1]) / 2
            miss = np.hypot(*(plane(qm) - ref[np.searchsorted(halves, mids[j]), j]).T)
            corners = max(corners, float(np.where(np.isnan(miss), np.inf, miss).max()))
            trail = max(trail, float(np.abs(tr - q[:len(tr)]).max()))
            end = np.hypot(*ref[np.searchsorted(halves, h[-1]), j])
            out += int((left[j] < HALVES) != (abs(end - 1) < 0.01))
        say(at <= TOL, f"{SVGS[movie]} {panel}: drawn frames are within {at:.1e} of the second integrator (bar {TOL:g}, the light cone's radius is 1)")
        say(corners <= TOL, f"{SVGS[movie]} {panel}: halfway between frames within {corners:.1e} (bar {TOL:g})")
        say(trail == 0, f"{SVGS[movie]} {panel}: trails run through the drawn frames (largest difference {trail:.1e})")
        say(out == 0, f"{SVGS[movie]} {panel}: {sum(v < HALVES for v in left.values())} rays leave; {out} disagree with the second integrator")
    root = ET.parse(os.path.join(HERE, SVGS["stay"])).getroot()
    rows = {(r["D"], r["background"]): r for r in read_csv(COUNTS_CSV)}
    cells = [c for c in root.iter("{http://www.w3.org/2000/svg}rect") if c.get("class") == "cell"]
    wrong = sum(rows[c.get("data-d"), c.get("data-background")][f"after_{c.get('data-mark')}"] != c.get("data-n") for c in cells)
    say(len(cells) == 70 and wrong == 0, f"{SVGS['stay']}: {len(cells)} boxes, {wrong} differ from light_movie_counts.csv")
    num_first = 200; pick = np.arange(0, NRAYS, NRAYS // num_first)
    for D in (3.4, 3.5, 3.6):
        b2 = second(bg, D, "echo"); left = count(b2, NRAYS, (1, 2, 3, 5))
        same = all(left[m].size == int(rows[f"{D:g}", "echo"][f"after_{m}"]) for m in left)
        say(same, f"D {D:g}: recount of {NRAYS} rays gives {[left[m].size for m in left]} after {list(left)} half echoes, the table's numbers")
        x0, th, t = starts(b2, NRAYS)
        b1 = Vec(bg_path(bg, 3.45 if mutate == "count" and D == 3.4 else D))
        worst, central = first_inside(b1, x0[pick], th[pick], t[pick], b2["T"], left, pick)
        say(worst == 0, f"D {D:g}: the first program, {num_first} of the same rays, {central} of them through the very center left out: "
                        f"{worst} inside by one program and out by the other (bar 0)")
    print("FAILED" if bad else "all checks passed")
    return 1 if bad else 0


def first_inside(b, x0, th, t0, T, left, pick, steps=100):
    """the same rays by the first program: the most rays that differ from `left` after any of its half echoes, and the number left out.  Left out
    are rays that come within XLO of the center, where this program turns them back instead of taking them through."""
    a = b.eval(t0, x0)[0]; x, y = x0.copy(), a / np.tan(th); inside = np.ones(x.size, bool); central = x0 <= b.XLO; h = T / steps; worst = 0

    def f(t, u, v):
        X, P, _, _ = lr.field_y(b, t, u, v); return X, P
    for half in range(1, max(left) + 1):
        for k in range(steps):
            i = np.flatnonzero(inside & ~central)
            if not i.size:
                break
            u, v, t = x[i], y[i], t0[i] + ((half - 1) * steps + k) * h
            k1 = f(t, u, v); k2 = f(t + h / 2, u + h / 2 * k1[0], v + h / 2 * k1[1]); k3 = f(t + h / 2, u + h / 2 * k2[0], v + h / 2 * k2[1])
            k4 = f(t + h, u + h * k3[0], v + h * k3[1])
            u, v = (w + h / 6 * (k1[c] + 2 * k2[c] + 2 * k3[c] + k4[c]) for c, w in enumerate((u, v)))
            central[i] |= u <= b.XLO
            out = ~(u < 1); x[i] = np.where(out, 0.5, u); y[i] = np.where(out, 0, v); inside[i[out]] = False
        if half in left:
            worst = max(worst, int(((inside != np.isin(pick, left[half])) & ~central).sum()))
    return worst, int(central.sum())


def main(argv):
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    cmd = "check" if "check" in kw else next((v for v in argv if not v.startswith("--")), "")
    mutate = kw.get("mutate", "")
    mutations = {"check": ("shift", "echo", "count"), "averages": ("apart", "slope")}
    assert cmd in ("rings", "averages", "counts", "draw", "check") and mutate in ("", *mutations.get(cmd, ())) and "bg" in kw, __doc__
    if cmd == "averages":
        return cmd_averages(kw["bg"], mutate)
    if cmd == "check":
        return check(kw["bg"], mutate)
    {"rings": cmd_rings, "counts": cmd_counts, "draw": cmd_draw}[cmd](kw["bg"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
