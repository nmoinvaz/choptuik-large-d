#!/usr/bin/env python3
"""no_echo_large_D.py [--quick] [--csv=FILE] [--members=FILE] [--mutate=ode|koebe|phase]: checks of the proof in notes/NO_ECHO_LARGE_D.md.

Symbolic (sympy), with zeta = 1/(1 - U), U = (1 + w)^2/Q, F = (1 + w)(1 - psi) = 1 + f, kappa = Q/(1 - Q), L = N - n/2, z = zeta - 1:
A1  the plane system of Theorem 1 becomes (1).            A2  (2) in the strip variable omega, and p, q, l through a1, a2, a3.
A3  the equation of h = f/p.                              A4  the difference's rate M and its expansion 1 + p + 2 a1.
A5  the limit at the critical point is (T), its series.   A6  D = infinity: F = Ak/r obeys (1) at kappa = 0.
Numerical, double precision, no enclosures:
B   |a1|, |a2|, |a3| <= 4/d at 60000 points of the half plane, kappa from 1e-4 to 1e4 (Lemma 2).
C   the phase of the difference: theta = L + 1/4 - arg(delta)/pi mod 1 tends to 0 as r grows, and r theta to b(1 - Q/2) with b = 0.91026 of no_echo_infinity.py:
    PASS if |theta| < 1.2/r and |r theta - b (1 - Q/2)| < 1/r.
D   the criterion "delta is real at omega_t" against members made by other code (no_echo_rule.csv, series at the center and at the cone, 600 bits): |L - m - 3/4 - theta| < 1e-9.
E   kappa = infinity, n = 1.5 to 11: the difference at zeta = -2 over its large-n form, 2 s0 n^(5/4) |z|^(5/2) |zeta|^(-1/2) e^(Re omega), is not 0 (PASS above 0.5).
--members writes the members with 8 < N < 16 at n = 4, 6.109774, 8.167782, the first zeros of S(n), by the same criterion, and stops (no_echo_late.py --members checks them).
--mutate=ode changes a coefficient of (1), koebe leaves the strip's height out of d, phase leaves the factor zeta^(-1/2) out of theta's count; each must fail."""
import csv
import sys

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate"); bad = 0


def check(name, ok):
    global bad
    bad += not ok; print(f"{name}: {'OK' if ok else 'FAIL'}", flush=True)


def symbolic():
    w, Q, lam, f, s, L, ka, h, hc, h1, om, x, A, k, r = sp.symbols("w Q lam f zeta L kappa h h_c h_1 omega x A k r"); fz = sp.Symbol("f_zeta"); z = s - 1; zero = lambda e: sp.simplify(sp.together(e)) == 0
    K = Q / (1 - Q); n = lam / Q; N = n / (2 * (1 - Q)); c = (s + ka) / (1 + ka); two = 2 if mut != "ode" else 3
    one = lambda c: (c * (1 + two * s * f) + s**2 * f**2) * (2 * s * z * fz - 1 - f) - lam * z**2 * f
    U = (1 + w)**2 / Q; Z = 1 / (1 - U); psi = 1 - (1 + f) / (1 + w); dpsi = -fz * sp.diff(Z, w) / (1 + w) + (1 + f) / (1 + w)**2           # psi' along w
    e0 = (w * (w + 2) + K * (w + psi)**2) * dpsi - 2 * N * ((1 + w) * psi - w); e1 = one((s + K) / (1 + K)).subs(s, Z)
    ratio = sp.simplify(sp.together(e0 / e1)); check("A1 plane system gives (1)", not ratio.has(f) and not ratio.has(fz) and ratio != 0)
    La = 2 * L / (1 + ka); a1, a2, a3 = s * (s + ka) / (L * z**2), (s + ka) / (L * z), s / (L * z); dz = s * (s + ka) / (L * z); p = c / (La * z**2); q = s**2 * p**2 / c; ell = sp.diff(p, s) * dz / p
    fo = f / (1 + 2 * s * f + s**2 * f**2 / c) + p * (1 + f)
    check("A2 (2) and p, q, l", zero(one(c).subs({fz: fo / dz, lam: La})) and zero(p - (a1 - a2) / 2) and zero(s * p - a1 / 2) and zero(q - a1 * (a1 - a3) / 4) and zero(ell - a3 + 2 * a1) and zero(dz - 2 * s * z * p))
    check("A3 equation of h", zero((fo.subs(f, p * h) - ell * p * h) / p - (h / (1 + a1 * h + q * h**2) + 1 + (p - ell) * h)) and zero(p - ell - ((5 * a1 - a2) / 2 - a3)))
    B1, B3, t = sp.symbols("B1 B3 t"); D = lambda h: 1 + B1 * h + B1 * (B1 - B3) / 4 * h**2; g = lambda h: h / D(h)
    M = (1 - B1 * (B1 - B3) / 4 * hc * h1) / (D(hc) * D(h1)); ex = sp.series(M.subs({B1: t * B1, B3: t * B3, hc: -1 + t * hc, h1: -1 + t * h1}), t, 0, 2).removeO()
    check("A4 rate of the difference", zero(g(hc) - g(h1) - (hc - h1) * M) and zero(ex - 1 - 2 * t * B1))
    b = 1 / (2 * om); lim = lambda h: h / (1 + b * h + b**2 / 4 * h**2) + 1 + sp.Rational(5, 2) * b * h; F = f
    ok = zero((lim(4 * om * F) / (4 * om) - F / om) - (F / (1 + F)**2 + (1 + F) / (4 * om)))
    cs = [1]; fs = lambda x: sum(v * x**i for i, v in enumerate(cs))
    for i in range(1, 6): cs.append(sp.expand(x * fs(x)**2 * (fs(x) + 4 * x * sp.diff(fs(x), x))).coeff(x, i))
    P = fs(-1 / (4 * om)); res = sp.expand(sp.together((sp.diff(P, om) - (P - 1) / P**2 - P / (4 * om)) * P**2 * om)); res = sp.expand(res.subs(om, 1 / x)); low = min(sp.Poly(res, x).monoms())[0]
    check(f"A5 limit (T), series {cs}", ok and low >= 6 - 1 and all(v > 0 for v in cs) and all(cs[i] >= (4 * i - 3) * cs[i - 1] for i in range(1, 6)))
    U = A**2 / r**2; F = A * k / r; kA = (r - A * k) / (1 - k**2); dU = 2 * A / r**2; FU = (sp.diff(F, A) + sp.diff(F, k) * kA) / dU; Zz = 1 / (1 - U)
    check("A6 D = infinity", zero(one(s).subs({fz: FU / (1 / (1 - U)**2), f: F - 1, lam: r**2}, simultaneous=True).subs(s, Zz)))


def koebe():
    rng = np.random.default_rng(1); worst = 0
    for _ in range(60):
        ka = 10**rng.uniform(-4, 4); L = 1.0; n = 2 * L / ka; N = n / 2 + L; m = 1000
        rad = 10**rng.uniform(-5, 5, m); th = np.pi * rng.uniform(0, 1, m)**rng.choice([1, 4]); base = rng.choice([0, 1, -ka], m); s = base + rad * np.exp(1j * th); z = s - 1
        om = N * np.log1p(z / (1 + ka)) - n / 2 * np.log(s); om = np.where(abs(z) < 1e-3, z**2 / 2 * L / (1 + ka) * (1 - 2 * z / 3 * (1 + 1 / (1 + ka))), om)
        a = np.maximum.reduce([abs(s * (s + ka) / (L * z**2)), abs((s + ka) / (L * z)), abs(s / (L * z))]); H = np.where(om.real <= 0, np.pi * N / 2, np.pi / 2 * min(L, n / 2))
        d = abs(om) if mut == "koebe" else np.minimum(abs(om), H); worst = max(worst, (a * d).max())
    check(f"B  largest |a_i| d = {worst:.3f} <= 4", worst <= 4)


def phase(lam, ka, R=4.0):
    n = lam * (1 + ka) / ka; L = n * ka / 2; N = n / 2 + L; ds = lambda s: s * (s + ka) / (L * (s - 1))
    def inverse(w, s):
        old = np.inf
        for _ in range(80):
            d = (N * np.log1p((s - 1) / (1 + ka)) - n / 2 * np.log1p(s - 1) - w) * ds(s); s -= d
            if abs(d) < 1e-14 * abs(s) or old <= abs(d) < 1e-11 * abs(s): return s
            old = abs(d)
        raise RuntimeError("no inverse")
    def rhs(s, f): c = (s + ka) / (1 + ka); return c / (lam * (s - 1)**2) * (1 + f) + f / (1 + 2 * s * f + s * s * f * f / c)
    def go(w0, y, w1, G): d = w1 - w0; return solve_ivp(lambda t, y: [d * v for v in G(y)], (0, 1), y, method="DOP853", rtol=1e-12, atol=1e-16).y[:, -1]
    one = lambda y: [ds(y[0]), rhs(y[0], y[1])]; out = []
    for sg in (-1, 1):                                                       # -1: the center's solution, +1: the other; from Re omega = 40 along a horizontal line
        w0 = sg * 1j * min(R, 0.01 * lam); w = sg * 1j * R; s = inverse(w0, 1 + 2 * np.sqrt(abs(w0) / lam) * np.exp(1j * np.pi * (1 - sg * 0.5) / 2)); s = go(w, go(w0, [s, 0j], w, lambda y: [ds(y[0]), 0]), w + 40, lambda y: [ds(y[0]), 0])[0]
        y = go(w + 40, [s, -(s + ka) / (1 + ka) / (lam * (s - 1)**2)], w, one); y = go(w, y, -2 * R + w, one); out.append(go(-2 * R + w, y, -2 * R + 0j, one))
    def both(y):
        s, a, b = y[0], y[1], y[2]; c = (s + ka) / (1 + ka); D = lambda f: 1 + 2 * s * f + s * s * f * f / c
        return [ds(s), rhs(s, a), rhs(s, b), c / (lam * (s - 1)**2) + (1 - s * s * a * b / c) / (D(a) * D(b))]
    d0 = out[0][1] - out[1][1]; X = L * np.pi + 2 * R; y = go(-2 * R + 0j, np.array([out[0][0], out[0][1], out[1][1], np.log(d0)]), -X + 0j, both); y = go(-X + 0j, y, -X + 1j * L * np.pi, both)
    th = L + (0.25 if mut != "phase" else 0.75) - y[3].imag / np.pi; return n, L, np.angle(d0) / np.pi, th - round(th), abs(out[0][0] - out[1][0]), y[0]


def small(n, rho=2.0):
    """delta over its large-n form at zeta = -rho, kappa = infinity"""
    def seg(f, path, d): return solve_ivp(lambda t, y: [d(t) * (1 + y[0] + n * (path(t) - 1)**2 * y[0] / (1 + path(t) * y[0])**2) / (2 * path(t) * (path(t) - 1))], (0, 1), [f + 0j], method="DOP853", rtol=1e-13, atol=1e-18).y[0, -1]
    f0 = -1 / (n + 1); e = -1e-4; fc = seg(f0 + 2 * n * f0 * (1 + f0) / (n + 3) * e, lambda t: e - (rho + e) * t, lambda t: -rho - e)
    A = rho + 80 / n; f = seg(-1 / (n * (A - 1)**2), lambda t: A + (rho - A) * t, lambda t: rho - A); f = seg(f, lambda t: rho * np.exp(1j * np.pi * t), lambda t: 1j * np.pi * rho * np.exp(1j * np.pi * t))
    return (fc - f) / (2 * 0.13281292462752 * n**1.25 * (rho + 1)**2.5 * rho**-0.5 * np.exp(-n / 2 * (rho + np.log(rho) + 1)))


def members(n, lo, hi, step=0.1):
    """the N in (lo, hi) where arg(delta) is a multiple of pi"""
    g = lambda N: (lambda o: o[1] + 0.25 - o[3])(phase(n - n * n / (2 * N), 2 * N / n - 1, 3.0)); out = []; a, ga = lo, g(lo)
    while a < hi - step / 2:
        b = a + step; gb = g(b)
        for m in range(int(np.floor(min(ga, gb))) + 1, int(np.floor(max(ga, gb))) + 1):
            if abs(gb - ga) < 0.6: out.append(brentq(lambda N: g(N) - m, a, b, xtol=1e-10))
        a, ga = b, gb
    return out


if __name__ == "__main__":
    if "members" in kw:
        with open(kw["members"], "w", newline="") as h:
            out = csv.writer(h, lineterminator="\n"); out.writerow(["n", "N"])
            for n in (4, 6.109774, 8.167782):
                v = members(n, 8.05, 16.05); print(f"n {n}: " + " ".join(f"{N:.7f}" for N in v)); out.writerows([[n, f"{N:.8f}"] for N in v])
        sys.exit(0)
    symbolic(); koebe(); rows = []
    for ka in (0.05, 1.0, 30.0):
        for lam in ((50.0, 200.0) if "quick" in kw else (50.0, 200.0, 800.0, 3200.0)):
            n, L, a0, th, e, s = phase(lam, ka); Q = ka / (1 + ka); r = lam**.5; want = 0.91026 * (1 - Q / 2); ok = abs(th) < 1.2 / r and abs(th * r - want) < 1 / r and e < 1e-10 and abs(s.imag) < 1e-8 and s.real < -ka
            check(f"C  Q {Q:.4f}, r^2 {lam:g}, n {n:.1f}, L {L:.1f}: arg delta(-8)/pi {a0:.4f}, theta {th:.6f}, r theta {th * r:.5f} (rule {want:.5f})", ok); rows.append([f"{Q:.6f}", f"{lam:g}", f"{n:.6f}", f"{L:.6f}", f"{a0:.6f}", f"{th:.8f}", f"{th * r:.6f}", f"{want:.6f}"])
    here = __file__.rsplit("/", 1)[0] if "/" in __file__ else "."; T = [v for v in csv.DictReader(open(here + "/no_echo_rule.csv")) if float(v["r2"]) > 12]; T = T[::9] if "quick" in kw else T; worst = 0
    for v in T:
        n, N = float(v["n"]), float(v["N"]); Q = 1 - n / (2 * N); o = phase(n * Q, Q / (1 - Q), 3.0); worst = max(worst, abs(o[1] - 0.75 - int(v["m"]) - o[3]), o[4])
    check(f"D  {len(T)} members of no_echo_rule.csv, largest miss {worst:.1e}", worst < 1e-9)
    ns = (1.5, 2, 3, 4, 5, 6.109774, 7, 8.167782, 9, 10.205442, 11); v = [small(n) for n in ns]; print("   " + ", ".join(f"n {n:g}: {abs(u):.3f}" for n, u in zip(ns, v)))
    check(f"E  least |delta| over its large-n form {min(abs(u) for u in v):.3f}; real at the zeros of S(n), n = 4, 6.109774, 8.167782, 10.205442", min(abs(u) for u in v) > 0.5 and all(abs(v[i].imag) < 1e-4 for i in (3, 5, 7, 9)))
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["Q", "r2", "n", "L", "arg_delta0_over_pi", "theta", "r_theta", "rule"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
