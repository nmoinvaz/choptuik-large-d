#!/usr/bin/env python3
"""limit_curve.py: the periods of the high echoing solutions as one curve, Delta = F(k/n)/sqrt(n) for k, n = D - 2 -> infinity, no number fitted (notes/EVEN_SPACING.md, section 7).

    limit_curve.py check [--mutate=drift|cone|phase]    the known ends of the curve, a second quadrature and the solved periods; exit 1 when one fails
    limit_curve.py table [--out=FILE]                   data/limit_curve.csv
    limit_curve.py shape                                the least value of F and its slope at a few k/n
    limit_curve.py data                                 the solved periods taken to k = infinity at fixed k/n, beside F
    limit_curve.py forecast [--out=FILE]                data/limit_curve_forecast.csv: periods of solutions 15 to 50 from F and solutions 3 to 11
    limit_curve.py pvcheck [--mutate=oldpv]             the two principal values of the size integral against a 40-digit value, nu from 0.1 to 1e-4; exit 1 above 1e-12 (1e-10 on the far branch, where 2 d - nu g is known to 1e-14 only)

The center tends to the exact curve of notes/LADDER_LAW.md, step 1, whose period has the squared length C^2 = G(th)/G(th0), G = (4/pi^2)(1 - e^(-2 th)) K(e^(-th))^2, th = th0 + 2 B S.
The principal value at a pole is Re of the integral over a semicircle of radius h about it (F is real on the axis), so that no sum of two large terms and no position of the pole enters; the symmetric sum it replaces, `pv`, lost digits at nu <= 3e-4 (oldpv).
Mutations: drift doubles the term (2 s/n) f_ss, cone turns the sign of the pole at the light cone, phase counts half of the turns.
A disturbance e^(-w^2 w0) obeys f_s + (2 s/n) f_ss = f_ll, so w0' = -C^2/(2 S (2 S - nu C^2)), nu = w^2/n: a pole at the center S = 0 and one at the light cone 2 S = nu C^2.
Size:   PV of the integral of C^2/(2 S (2 S - nu C^2)) from the zigzag at S = -th0/(2 B) to infinity is 0.   It gives th0(nu).
Phase:  half turns about both poles, (n/2) q/(1 - q) = 2 k with q = nu (C^2)'/2 at the light cone.          It gives k/n.   F = 2 pi/sqrt(nu)."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import ellipkm1

import step_scaling

HERE = os.path.dirname(os.path.abspath(__file__)); GX, GW = np.polynomial.legendre.leggauss(40); GX2, GW2 = np.polynomial.legendre.leggauss(80); MUTATE = ""; DRIFT = 1.0
NUS = (3e-4, .001, .003, .006, .01, .015, .02, .03, .04, .05, .06, .07, .08, .09, .1, .11, .115, .12, .123, .126, .1275); FAR = (22, 24, 26, 28, 30, 34, 40, 60, 100, 200)


def G(t): p = -np.expm1(-2 * t); return (4 / math.pi ** 2) * p * ellipkm1(p) ** 2
def agm(a, b):
    for _ in range(30): m = (a + b) / 2; g = np.sqrt(a * b); a, b = m, np.where(abs(m - g) > abs(m + g), -g, g)
    return a


def Gc(t): p = -np.expm1(-2 * t); return p / agm(1, np.sqrt(p)) ** 2
def gl(f, a, b): return (b - a) / 2 * float(np.dot(GW, f((a + b) / 2 + (b - a) / 2 * GX)))
def tsub(a, b): s = a - b; z = s - a; return s, (a - (s - z)) - (b + z)
def pv(f, c, h): return gl(lambda s: f(c + s) + f(c - s), 0, h)
def pvc(f, h): u = h * np.exp(1j * math.pi / 2 * (1 + GX2)); return -float(np.real(math.pi / 2 * np.dot(GW2, f(u) * 1j * u)))


def slope(y, h=1e-4): return (math.log(G(math.exp(y + h))) - math.log(G(math.exp(y - h)))) / (2 * h)


def size(y0, nu, step=.5):
    """the size integral times 2 B for th0 = e^y0, and ln th and q at the light cone"""
    t0 = math.exp(y0); nu *= DRIFT; gap = lambda y: 2 * t0 * math.expm1(y - y0) - nu * G(math.exp(y)); hi = y0 + .05
    while gap(hi) < 0: hi += .05
    yc = brentq(gap, y0 + 1e-13, hi, xtol=1e-14)

    def F(y): t = np.exp(y); d = t0 * np.expm1(y - y0); g = G(t); return t * g / (2 * d * (2 * d - nu * g))
    def Fc(tc, dw, u): hi, lo = dw; big = abs(hi) > 1; ew = math.exp(hi) * np.exp(u) if big else np.exp(hi + u); e = (ew - 1 if big else np.expm1(hi + u)) + lo * ew; g = Gc(tc * np.exp(u)); return ew * g / (2 * e * (2 * t0 * e - nu * g))
    d = yc - y0; h = min(d / 2, 1.0); end = math.log(300)
    a0, ac = (pv(F, y0, h), pv(F, yc, h)) if MUTATE == "oldpv" else (pvc(lambda u: Fc(t0, (0.0, 0.0), u), h), pvc(lambda u: Fc(math.exp(yc), tsub(yc, y0), u), h)); size.pv = a0, ac; total = a0 + ac * (-1 if MUTATE == "cone" else 1)
    if d > 2 * h + 1e-12:
        N = math.ceil((d - 2 * h) / step); total += sum(gl(F, y0 + h + (d - 2 * h) * i / N, y0 + h + (d - 2 * h) * (i + 1) / N) for i in range(N))
    s, c = h, yc + h
    while c < end: e = min(c + min(s, step), end); total += gl(F, c, e); s += e - c; c = e
    s, c = h, y0 - h
    while c > y0 - 45: e = c - min(s, step); total += gl(F, e, c); s += c - e; c = e
    return total + G(300.) / 1200, yc, nu * G(math.exp(yc)) * slope(yc) / math.exp(yc) / 2


def roots(nu, n=90):
    """(k/n, F, ln th0, ln th at the light cone) of every solution of the size condition at nu, the far branch first"""
    a = math.pi / math.sqrt(nu * DRIFT); ys = np.linspace(math.log(8) - 1.5 * a - 2, -1.2, n); v = [size(y, nu)[0] for y in ys]; out = []
    for p, r, fp, fr in zip(ys, ys[1:], v, v[1:]):
        if fp * fr < 0: y = brentq(lambda y: size(y, nu)[0], p, r, xtol=1e-12); _, yc, q = size(y, nu); out.append((q / ((2 if MUTATE == "phase" else 4) * DRIFT * (1 - q)), 2 * math.pi / math.sqrt(nu), y, yc))
    if not out: raise ValueError(f"the size condition has no solution at nu = {nu:g}")
    return out


def curve(nus=NUS, far=FAR): return sorted(set(p for nu in nus for p in roots(nu / DRIFT)) | set(roots((2 * math.pi / F) ** 2)[0] for F in far))


def spline(P): L = CubicSpline(np.log([p[0] for p in P]), np.log([p[1] for p in P])); return lambda x: math.exp(L(math.log(x)))


def scaled(T, x, lo): return {k: step_scaling.at(T, k, k / x + 2) * math.sqrt(k / x) for k in sorted(T) if lo <= k <= 11 and step_scaling.inside(T, k, k / x + 2)}


def fit(v, powers, held=0.0): k = np.array(list(v), float); return np.linalg.lstsq(np.array([k ** -p for p in powers]).T, np.array(list(v.values())) - held, rcond=None)[0]


def data(F, planted=False):
    T = step_scaling.periods(); worst = 0
    print("  k/n      F   from the solved periods, 3 terms in 1/sqrt(k), solutions 3-11 and 5-11, and the misses in %")
    for x in (.02, .05, .1, .15, .2, .25, .3, .4, .5):
        v = scaled(T, x, 3); f = F(x)
        if planted: v = {k: f * (1 - .9 / math.sqrt(k) + .3 / k + .2 / k ** 1.5) for k in v}
        a, b = (fit({k: w for k, w in v.items() if k >= lo}, (0, .5, 1))[0] for lo in (3, 5)); worst = max(worst, abs(a / f - 1), abs(b / f - 1)); print(f"{x:5.2f} {f:8.3f} {a:8.3f} {b:8.3f}   {100 * (a / f - 1):+.1f} {100 * (b / f - 1):+.1f}")
    return worst


def forecast(F, out):
    T = step_scaling.periods(); rows = []
    for x in (.05, .1, .2, .4):
        v = scaled(T, x, 3); f = F(x); a = fit(v, (.5, 1), f); b = fit(v, (0, .5, 1)); c = fit({k: w for k, w in v.items() if k >= 5}, (0, .5))
        for k in (15, 20, 30, 40, 50):
            n = k / x; z = k ** -.5; r = math.sqrt(n); rows.append([k, f"{n + 2:g}", x, *(f"{w / r:.5f}" for w in (f + a[0] * z + a[1] * z * z, b[0] + b[1] * z + b[2] * z * z, c[0] + c[1] * z, f))])
    with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["solution", "D", "k_over_n", "curve_held", "three_terms_free", "two_terms_free", "curve_alone"]); w.writerows(rows)
    print(f"{len(rows)} forecasts in {out}")


def check():
    ok = True

    def say(name, miss, bar): nonlocal ok; good = miss <= bar; ok &= good; print(f"{'ok  ' if good else 'FAIL'} {name}: {miss:.1e}, bar {bar:.0e}")
    x, F, y0, _ = roots(1e-4)[-1]; nu = 1e-4
    say("k/n -> 0: the shape number is 0.02752 of LADDER_LAW.md, step 5", abs(math.tanh(math.exp(y0)) / .02752 - 1), 2e-3)
    say("k/n -> 0: omega^2 grows by 1.895 from one solution to the next", abs(nu / x / 1.895 - 1), 2e-3)
    P = [roots((2 * math.pi / F) ** 2)[0] for F in (300, 600)]
    say("k/n -> infinity: F = 16 k/n + 4", max(abs(p[1] / (16 * p[0] + 4) - 1) for p in P), 1e-6)
    V = brentq(lambda v: v - 1 / math.tanh(v), 1.1, 1.3); r = [(math.log(8) - p[2]) / (p[1] / 2) for p in P]
    say("k/n -> infinity: ln(8/th0) sqrt(nu)/pi goes to the root 1.19968 of V = coth V like 1/F", abs((r[1] * 600 - r[0] * 300) / 300 / V - 1), 1e-3)
    say("the size integral with steps of 0.2 for 0.5", max(abs(size(p[2], nu, .2)[0] - size(p[2], nu)[0]) for nu in (.01, .1) for p in roots(nu)), 1e-7)
    f = spline(curve()); say("3 terms on planted periods return F", data(f, True), .02); say("the solved periods taken to k = infinity", data(f), .05)
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


def pvcheck():
    """the two principal values of size() at the root y0 of the size condition, for nu = 0.1 ... 1e-4, against the same integrals in 40 digits: [c - h, c + h] about the pole, as F - R/(y - pole) plus the logarithm of the pole's place"""
    import mpmath as mp
    mp.mp.dps = 40; ok = True; print("  nu        h      y0          relative error at y0, at the light cone")
    for nu, b in ((.1, -1), (.01, -1), (.003, -1), (.001, -1), (3e-4, -1), (1e-4, -1), ((2 * math.pi / 600) ** 2, 0)):
        y0 = roots(nu)[b][2]; size(y0, nu); f0, fc = size.pv; Y0 = mp.mpf(y0); t0 = mp.exp(Y0); N = mp.mpf(nu)
        def Gm(t):
            p = -mp.expm1(-2 * t)
            with mp.workdps(45 + max(0, int(-mp.log10(p)))): return 4 / mp.pi ** 2 * p * mp.ellipk(1 - p) ** 2
        a = lambda y: 2 * t0 * mp.expm1(y - Y0) - N * Gm(mp.exp(y)); Yc = mp.findroot(lambda y: a(y) / Gm(mp.exp(y)), mp.mpf(size(y0, nu)[1]), tol=mp.mpf(10) ** -70, maxsteps=100)
        F = lambda y: mp.exp(y) * Gm(mp.exp(y)) / (2 * t0 * mp.expm1(y - Y0) * a(y)); h = min((Yc - Y0) / 2, mp.mpf(1)); yc = mp.mpf(size(y0, nu)[1])
        R = [Gm(t0) / (2 * a(Y0)), mp.exp(Yc) * Gm(mp.exp(Yc)) / (2 * t0 * mp.expm1(Yc - Y0) * (a(Yc + mp.mpf(10) ** -15) - a(Yc - mp.mpf(10) ** -15)) / 2e-15)]
        errs = []
        for c, pole, r, f in ((Y0, Y0, R[0], f0), (yc, Yc, R[1], fc)):
            hh = min((yc - Y0) / 2, mp.mpf(1))
            v = mp.quad(lambda y: F(y) - r / (y - pole), [c - hh, c + hh / 3, c + hh], method="gauss-legendre") + r * mp.log((c + hh - pole) / (pole - c + hh))
            errs.append(abs(f - v) / abs(v))
        good = max(errs) <= (1e-12 if abs(y0) < 10 else 1e-10); ok &= good; print(f"{'ok  ' if good else 'FAIL'} {nu:7.1e} {float(h):.1e} {y0:9.5f}  {float(errs[0]):.1e} {float(errs[1]):.1e}")
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


def shape(P):
    f = CubicSpline(np.log([p[0] for p in P]), np.log([p[1] for p in P])); d = f.derivative(); x = brentq(lambda y: d(y), math.log(.15), math.log(.4)); print(f"least F {math.exp(f(x)):.3f} at k/n {math.exp(x):.4f}")
    for v in (.05, .1, .2, .4, .6, .9, 1.5, 3, 6, 12): y = math.log(v); F = math.exp(f(y)); print(f"k/n {v:g}: F {F:.3f}, slope {F * d(y) / v:.2f}")


if __name__ == "__main__":
    kw = dict((a[2:].split("=") + [""])[:2] for a in sys.argv[1:] if a.startswith("--")); a = [a for a in sys.argv[1:] if not a.startswith("--")]; MUTATE = kw.get("mutate", "")
    DRIFT = 2.0 if MUTATE == "drift" else 1.0
    if a == ["check"] and MUTATE in ("", "drift", "cone", "phase"):
        try: sys.exit(check())
        except ValueError as e: print(f"FAIL {e}"); sys.exit(1)
    if a == ["pvcheck"] and MUTATE in ("", "oldpv"): sys.exit(pvcheck())
    if a == ["table"]:
        P = curve(); out = kw.get("out", f"{HERE}/data/limit_curve.csv")
        with open(out, "w", newline="") as fh: w = csv.writer(fh, lineterminator="\n"); w.writerow(["k_over_n", "F", "nu", "theta0", "theta_cone"]); w.writerows([f"{x:.8f}", f"{F:.6f}", f"{(2 * math.pi / F) ** 2:.8g}", f"{math.exp(y):.8g}", f"{math.exp(c):.8g}"] for x, F, y, c in P)
        print(f"{len(P)} points in {out}; least F {min(p[1] for p in P):.4f}")
    elif a == ["data"]: data(spline(curve()))
    elif a == ["shape"]: shape(curve())
    elif a == ["forecast"]: forecast(spline(curve()), kw.get("out", f"{HERE}/data/limit_curve_forecast.csv"))
    else: sys.exit(__doc__)
