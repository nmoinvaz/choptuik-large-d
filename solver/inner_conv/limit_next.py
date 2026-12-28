#!/usr/bin/env python3
"""limit_next.py: the periods of the echoing solutions at finite D from both conditions to order omega (#1326).

n = D - 2, omega = 2 pi/Delta, nu = omega^2/n, theta_0 the shape number; G, S and the leading order are limit_curve.py's.  A disturbance of the center's
curve has the exponent omega^2 w_0 + omega w_1 with w_0' = -C^2/(2S(2S - nu C^2)) and w_1' = -2i/(2S - nu C^2) (first harmonic), and joins at the light cone the
heat-form tail 2F1(-i omega/2, 1/2 - i omega/2; n/2; z), the one `balance` uses (limit_left.py: the exact tail of the series' equations is 2F1(1 + i omega/2, 3/2 + i omega/2;
(n+3)/2; nu); notes/LIMIT_CURVE_LEFT.md section 1).  With d = theta - theta_0, on a path above the center (d = 0) and the cone (2d = nu G),

    I_0 = -int G dtheta/(2d(2d - nu G)),    I_1 = int 2 dtheta/(2d - nu G), less the tail's own logarithm,
    L = omega^2 I_0 - i omega I_1 + i Im ln[Gamma(n/2)/(Gamma(n/2 + 1/2 + i omega) 2^(i omega) Gamma(-i omega))] + pi omega/2,
    Re L = a_k  (size),    Im L = 2 pi (k + b(omega))  (phase).

a_k and b are what is left of the two conditions at D = infinity, read off the solved shape numbers there (data/ladder_law_states.csv).  They are carried to
finite D unchanged: that is an assumption, not derived.  No period at finite D enters.  Below the first solution's omega b is continued as a straight line.

    limit_next.py check [--mutate=corner|order|path]    controls: a_k = b = 0; I_1 left out; the path below the cone
    limit_next.py table [--csv=data/limit_next.csv]     predicted against solved periods
    limit_next.py forecast SOLUTION D ...               Delta at D
    limit_next.py forecasts [--csv=data/limit_curve_forecast2.csv]     solutions 15 to 50, written before their solves
    limit_next.py scores    the stored forecasts against the solves made after them (data/limit_walk_points.csv), in percent
"""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import loggamma

import limit_curve as L

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
FAR = 1e9                                                                            # n/omega^2 that stands for D = infinity


def G(t):
    """limit_curve's G at complex theta, K by the arithmetic-geometric mean"""
    p = -np.expm1(-2 * t); a, b = np.ones_like(p), np.sqrt(p)
    for _ in range(9): a, b = (a + b) / 2, np.sqrt(a * b)
    return p / a ** 2


def balance(w, n, th, height=0.5, step=0.05):
    """L of the docstring; the trapezoid rule in x on theta = exp(x + i height)"""
    nu = w * w / n; x = np.arange(math.log(th) - 38, 34, step); t = np.exp(x + 1j * (-height if MUT == "path" else height)); g = G(t); d = t - th; c = 2 * d - nu * g
    i0 = -step * np.sum(t * g / (2 * d * c)); i1 = step * np.sum(2 * t / c - t / (t + 1)) + math.log(nu / 2)
    if MUT == "order": i1 = 0
    a = (loggamma(n / 2 + 0j) - loggamma(n / 2 + .5 + 1j * w)).imag - w * math.log(2) if n < 1e6 else -w * math.log(n)
    return w * w * i0 - 1j * w * i1 + 1j * (a - loggamma(-1j * w).imag) + math.pi * w / 2


STATES = {int(r["solution"]): (float(r["omega"]), math.atanh(float(r["k"]))) for r in csv.DictReader(open(HERE + "data/ladder_law_states.csv"))}
LEFT = {k: balance(w, FAR * w * w, th) for k, (w, th) in STATES.items()}
SIZE = {k: 0.0 if MUT == "corner" else v.real for k, v in LEFT.items()}
_w = [STATES[k][0] for k in sorted(STATES)]; _b = [LEFT[k].imag / 2 / math.pi - k for k in sorted(STATES)]; _spline = CubicSpline(_w, _b); _slope = (_b[4] - _b[0]) / (_w[4] - _w[0])


def phase_left(w): return 0.0 if MUT == "corner" else float(_spline(w)) if w >= _w[0] else _b[0] + _slope * (w - _w[0])


def periods(k, Ds, start=None, size=None, phase=phase_left):
    """{D: Delta} of solution k, followed down from D = infinity by Newton steps in (ln omega, ln theta_0); it ends early where a step fails"""
    w, th = start or STATES[k]; z = np.array([math.log(w), math.log(th)]); x, x0, z0, h, out = 0.0, 0.0, None, 2e-4 / k ** .5, {}; a = SIZE[k] if size is None else size

    def F(v, n): l = balance(math.exp(v[0]), n, math.exp(v[1])); return np.array([l.real - a, l.imag / 2 / math.pi - k - phase(math.exp(v[0]))])
    for D in sorted(Ds, reverse=True):
        xt = 1 / (D - 2)
        while x < xt - 1e-15:
            xn = min(xt, x + h); g = z if z0 is None else z + (z - z0) * (xn - x) / (x - x0); s = g.copy(); ok = False
            for _ in range(12):
                f = F(s, 1 / xn); J = np.array([(F(s + e, 1 / xn) - f) / 1e-6 for e in 1e-6 * np.eye(2)]).T; d = np.linalg.solve(J, -f); s = s + np.clip(d, -.2, .2)
                if np.abs(d).max() < 1e-10: ok = True; break
            if not ok or np.abs(s - g).max() > .15:
                h = (xn - x) / 2
                if h < 1e-8: return out
                continue
            z0, x0, z, x = z, x, s, xn; h *= 1.3
        out[D] = 2 * math.pi / math.exp(z[0])
    return out


def solved():
    rows = {}
    for r in csv.DictReader(open(HERE + "../../hp/data/solutions_all_D.csv")):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf": rows.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r["Delta"])
    return rows


def near(rows, k, xs): return sorted({min(rows[k], key=lambda D: abs(math.log((D - 2) * x / k))) for x in xs if k / x + 2 > min(rows[k]) * .97})


def check():
    bad = 0

    def say(ok, text):
        nonlocal bad; bad += not ok; print(("ok   " if ok else "FAIL ") + text, flush=True)
    a = balance(4.0, 100.0, .03); e = max(abs(balance(4.0, 100.0, .03, height=h, step=s) - a) for h, s in ((.3, .05), (.7, .05), (.5, .025))); say(e < 1e-8, f"L does not depend on the path's height or step: {e:.1e} (bar 1e-8)")
    P = L.spline(L.curve()); r = []
    for k in (10 ** 4, 10 ** 6):
        x = .1; n = k / x; F = float(P(x)); w = 2 * math.pi * math.sqrt(n) / F; nu = w * w / n
        ys = np.linspace(-9, -2, 60); f = lambda y: balance(w, n, math.exp(y)).real; v = [f(y) for y in ys]; back = []
        for lo, hi, u, t in zip(ys, ys[1:], v, v[1:]):                               # two roots at one omega, one on each branch of the folded curve
            if u * t < 0: back.append(balance(w, n, math.exp(brentq(f, lo, hi, xtol=1e-12))).imag / 2 / math.pi / k - 1)
        r.append(min(back, key=abs, default=9.0))
    say(abs(r[1]) < 2e-2 and abs(r[1]) < abs(r[0]) / 3, f"on limit_curve's F(0.1) the phase gives k back up to {r[0]:+.1e} at k = 1e4 and {r[1]:+.1e} at 1e6 (bar 2e-2, and a third of the first)")
    rows = solved(); miss = {}
    for k in (5, 8, 11):
        Ds = near(rows, k, (.05, .1, .2)); T = periods(k, Ds); miss[k] = max(abs(T[D] / rows[k][D] - 1) if D in T else 9.0 for D in Ds)
    say(max(miss.values()) < 1.5e-2, "solved periods at k/n near 0.05, 0.1, 0.2: largest miss " + ", ".join(f"solution {k} {100 * v:.2f}%" for k, v in miss.items()) + " (bar 1.5%)")
    say(miss[5] > miss[8] > miss[11], "the miss falls with the solution's number")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def table(out):
    rows = solved(); lines = []
    for k in range(1, 12):
        Ds = near(rows, k, (.005, .01, .02, .05, .1, .15, .2, .3, .4, .5, .6, .8, 1.0)); T = periods(k, Ds)
        lines += [[k, f"{D:g}", f"{k / (D - 2):.4f}", f"{rows[k][D]:.10f}", f"{T[D]:.6f}", f"{100 * (T[D] / rows[k][D] - 1):+.3f}"] for D in reversed(Ds) if D in T]
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["solution", "D", "k_over_n", "Delta_solved", "Delta_law", "miss_percent"]); c.writerows(lines)


def forecasts(out):
    f = open(out, "w", newline="") if out else sys.stdout; print("solution,D,k_over_n,two_orders", file=f)
    for k in (15, 20, 30, 40, 50):
        T = periods(k, [k / x + 2 for x in (.05, .1, .2, .4)])
        for x in (.05, .1, .2, .4): print(f"{k},{k / x + 2:g},{x},{T[k / x + 2]:.5f}", file=f)


def scores():
    here = os.path.dirname(os.path.abspath(__file__)) + "/data/"; f = {}
    for n in ("limit_curve_forecast.csv", "limit_curve_forecast2.csv", "limit_curve_forecast3.csv"):
        for r in csv.DictReader(open(here + n)): f.setdefault((int(r["solution"]), float(r["D"])), {}).update({c: float(r[c]) for c in r if c in ("three_terms_free", "two_orders", "center") and r[c]})
    m = {c: [] for c in ("two_orders", "three_terms_free", "center")}; print("solution D solved M J two_orders% three_terms_free% center% (limit_center.py)")
    for r in csv.DictReader(open(here + "limit_walk_points.csv")):
        q = f.get((int(r["solution"]), float(r["D"]))); d = float(r["Delta"])
        if q: e = {c: 100 * (q[c] / d - 1) for c in m if c in q}; [m[c].append(e[c]) for c in e]; print(r["solution"], r["D"], f"{d:.6f}", r["M"], r["J"], *(f"{e[c]:+.2f}" if c in e else "-" for c in m))
    for c in m: print(f"{c}: {len(m[c])} scored, largest {max(map(abs, m[c])):.2f}%, root mean square {np.sqrt(np.mean(np.square(m[c]))):.2f}%")


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[:1] == ["check"]: sys.exit(1 if check() else 0)
    elif a[:1] == ["table"]: table(next((v.split("=", 1)[1] for v in sys.argv if v.startswith("--csv=")), ""))
    elif a[:1] == ["forecasts"]: forecasts(next((v.split("=", 1)[1] for v in sys.argv if v.startswith("--csv=")), ""))
    elif a[:1] == ["scores"]: scores()
    elif a[:1] == ["forecast"]:
        for D, d in periods(int(a[1]), [float(v) for v in a[2:]]).items(): print(f"solution {a[1]} D {D:g}: Delta {d:.5f}")
    else: sys.exit(__doc__)
