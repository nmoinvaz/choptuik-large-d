#!/usr/bin/env python3
"""The second form of the law of the echoing solutions at D = infinity: the zigzag at s = -s0 against the tail s -> infinity
(notes/LADDER_LAW.md).  S = omega^2 s, C = L/(2 pi) with L the length of a period, L2 = <F^2>/2, k the shape number.

    E(k)   = int_{-S0}^{S} C^2/(4 S^2) dS + Cinf^2/(4 S)  as S -> infinity, the path passing above 0;  Im E = -pi L2/omega^2
    phase  = L2 - 1/2 + (arg Gamma(1 + i omega) + omega ln(2 artanh k/omega^2))/pi                  = 2 n + p(l)
    size   = omega^2 Re E + pi omega/2                                                              = q(l),   l = ln(2 omega/artanh k)
p and q are polynomials in l; everything else has no free number.

    ladder_law_tail.py states DIR [...]        data/ladder_law_states.csv from the states DIR/nN.txt of ladder_climb.py
    ladder_law_tail.py table                   phase - 2 n, size and l of each state
    ladder_law_tail.py forms [--first=1] [--last=9] [--to=60] [--write]     three forms with equal numbers of free constants, fitted to solutions first..last (with --last every n up to --to, in a file of its own)
    ladder_law_tail.py score [2_9]             the committed forecasts against the states
    ladder_law_tail.py scalings                simple scalings y = c0 + c1 n fitted to solutions 3 and up: the largest miss in units of a step
    ladder_law_tail.py check [--mutate=gamma|path]     the tail's jump against late terms of its series, Im E against the power, the interpolations
"""
import csv
import glob
import os
import sys

import numpy as np
from mpmath import mp
from scipy.optimize import fsolve

import ladder_law as law

HERE = os.path.dirname(os.path.abspath(__file__)); STATES = f"{HERE}/data/ladder_law_states.csv"; FORMS = f"{HERE}/data/ladder_law_forms_forecast.csv"
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv if a.startswith("--")); CACHE = {}


def tail(k):
    """E(k), S0 in the unit omega = 1"""
    if k in CACHE: return CACHE[k]
    a, B = law.shape(k); s0 = mp.atanh(B / a) / (2 * B); c2 = lambda s: (law.period(B * mp.coth(2 * B * (s + s0)), B) / (2 * mp.pi)) ** 2 / (4 * s * s); r, X = s0 / 2, 30 / B
    e = mp.quad(c2, [-s0, -0.99 * s0, -0.8 * s0, -r]) + mp.quad(lambda t: c2(r * mp.expj(t)) * 1j * r * mp.expj(t), [mp.pi, mp.pi / 2, 0]) + mp.quad(c2, [r, 1.5 * s0, 5 * s0, 20 * s0, 1 / B, 5 / B, X]) + 1 / (8 * B * X)
    CACHE[k] = complex(e), float(s0); return CACHE[k]


LK = (np.log(0.02), np.log(0.3)); CHEB = {}


def smooth(name, f):
    """f(k) by Chebyshev interpolation in ln k on 0.02 < k < 0.3 (error below 1e-9, see check), for the root searches"""
    if name not in CHEB: CHEB[name] = np.polynomial.Chebyshev.interpolate(np.vectorize(lambda y: float(f(float(np.exp(y))))), 28, domain=LK)
    return lambda k: float(CHEB[name](np.log(k)))


reE = smooth("reE", lambda k: tail(k)[0].real); power = smooth("power", law.power)
reP, imP, lnr, ths = (smooth(q, lambda k, i=i: (law.action(k)[0].real, law.action(k)[0].imag, law.action(k)[1], law.action(k)[2])[i]) for i, q in enumerate(("reP", "imP", "lnr", "ths")))


def zigzag(k, w): k, w = float(k), float(w); return np.array([w * w * reP(k) - w * ths(k), w * w * imP(k) - w * lnr(k)])


def ell(k, w): return np.log(2 * w / np.arctanh(k))


def conditions(k, w):
    k, w = float(k), float(w); g = float(mp.im(mp.loggamma(1 + 1j * mp.mpf(w))))
    return np.array([w * w * power(k) - 0.5 + (g + w * np.log(2 * np.arctanh(k) / w ** 2)) / np.pi, w * w * reE(k) + np.pi * w / 2])


def states(): return {int(r["solution"]): dict(M=int(r["M"]), J=int(r["J"]), w=float(r["omega"]), A=float(r["A"]), L=float(r["half_mean_F2"]), k=float(r["k"])) for r in csv.DictReader(open(STATES))}


def write_states(dirs):
    import ladder_climb as lc
    rows = {}
    for d in dirs:
        for p in glob.glob(f"{d}/n*.txt"):
            b = os.path.basename(p)[1:-4]
            if b.isdigit(): M, J, a, w, Y, Z = lc.read(p); L, k, s0 = lc.quantities(w, Y[0]); rows[int(b)] = [int(b), M, J, f"{a:.8f}", repr(float(w)), repr(float(2 * np.pi / w)), repr(float(abs(Y[0, 0]))), repr(float(L)), repr(float(k))]
    with open(STATES, "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "M", "J", "a", "omega", "Delta", "A", "half_mean_F2", "k"]] + [rows[n] for n in sorted(rows)])


def solve(cond, basis, D, ns, targets):
    """fit the remainders of cond at ns in the given basis, then solve for (k, omega) at each target"""
    step = 2 if cond is conditions else 2 * np.pi; at = 0 if cond is conditions else 1; shift = lambda n: np.eye(2)[at] * step * n
    U = np.array([basis(D[n]["k"], D[n]["w"]) for n in ns]); C = np.linalg.lstsq(U, np.array([cond(D[n]["k"], D[n]["w"]) - shift(n) for n in ns]), rcond=None)[0]
    R = np.polyfit([D[n]["k"] for n in ns], [D[n]["A"] ** 2 / D[n]["w"] ** 2 / law.harmonics(D[n]["k"])[0] ** 2 for n in ns], 2); out = {}; m = max(ns); z = np.array([D[m]["k"], D[m]["w"]])
    for n in range(m + 1, max(targets) + 1):
        z, _, ok, _ = fsolve(lambda q: cond(*q) - shift(n) - np.array(basis(*q)) @ C, z * [0.98, 1 + 0.4 / n], full_output=True)
        if ok != 1: raise SystemExit(f"no root near n = {n}")
        if n in targets: out[n] = (z[1], np.sqrt(np.polyval(R, z[0])) * law.harmonics(z[0])[0] * z[1], z[0])
    return out, C


def plain(D, ns, targets, deg):
    x = lambda n: np.sqrt(np.asarray(n) + 1.0); v = {q: np.polyfit(x(list(ns)), [D[n][q] ** 2 for n in ns], deg) for q in "wA"}
    return {n: (np.sqrt(np.polyval(v["w"], x(n))), np.sqrt(np.polyval(v["A"], x(n))), np.nan) for n in targets}


lin = lambda k, w: [1, ell(k, w)]
quad = lambda k, w: [1, ell(k, w), ell(k, w) ** 2]
zz = lambda k, w: [1, np.log(w), lnr(k)]


def forms(D, ns, targets):
    """three forms with six free constants each, and two with four; the ratio of A to the shape's first harmonic adds three to each form of the law, for A only"""
    return {"tail, 6": solve(conditions, quad, D, ns, targets)[0], "zigzag, 6": solve(zigzag, zz, D, ns, targets)[0], "plain, 6": plain(D, ns, targets, 2), "tail, 4": solve(conditions, lin, D, ns, targets)[0], "plain, 8": plain(D, ns, targets, 3)}


if __name__ == "__main__":
    import warnings; warnings.simplefilter("ignore"); np.seterr(all="ignore"); v = [a for a in sys.argv[1:] if not a.startswith("--")]; cmd = v[0] if v else ""
    if cmd == "states": write_states(v[1:])
    elif cmd == "table":
        print("  n   M    omega      k         phase - 2 n     size     l")
        for n, d in states().items(): p, q = conditions(d["k"], d["w"]); print(f"{n:3d}  {d['M']:2d}  {d['w']:.6f}  {d['k']:.6f}  {p - 2 * n:+.5f}  {q:+.5f}  {ell(d['k'], d['w']):.4f}")
    elif cmd == "forms":
        D, last, to = states(), int(OPT.get("last", 9)), int(OPT.get("to", 60)); T = [n for n in (10, 12, 15, 20, 25, 30, 40, 50, 60) if last < n <= to] if "last" not in OPT else list(range(last + 1, to + 1)); F = forms(D, range(int(OPT.get("first", 1)), last + 1), T)
        for n in T:
            for f, o in F.items(): print(f"{n:3d}  {f:10s} omega {o[n][0]:.5f}  A {o[n][1]:.5f}  k {o[n][2]:.5f}" + (f"   minus solved {o[n][0] - D[n]['w']:+.5f} {o[n][1] - D[n]['A']:+.5f} {o[n][2] - D[n]['k']:+.6f}" if n in D else ""))
        if "write" in OPT:
            with open(FORMS if "last" not in OPT else FORMS.replace(".csv", f"_{OPT.get('first', 1)}_{last}.csv"), "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", f"form_and_free_constants_fitted_to_{OPT.get("first", 1)}_to_{last}", "omega", "A", "k"]] + [[n, g.replace(",", ""), f"{o[n][0]:.6f}", f"{o[n][1]:.6f}", f"{o[n][2]:.6f}"] for n in T for g, o in F.items()])
    elif cmd == "score":
        D = states()
        for r in csv.reader(open(FORMS if len(v) < 2 else FORMS.replace(".csv", f"_{v[1]}.csv"))):
            if r[0].isdigit() and int(r[0]) in D: d = D[int(r[0])]; print(f"{r[0]:>3s}  {r[1]:10s} omega {float(r[2]) - d['w']:+.5f}  A {float(r[3]) - d['A']:+.5f}  k {float(r[4]) - d['k']:+.6f}")
    elif cmd == "scalings":
        D = {n: d for n, d in states().items() if n >= 3}; n = np.array(sorted(D)); g = lambda f: np.array([f(D[m]) for m in n]); ln = lambda d: np.log(np.e * d["w"] / 2 / np.arctanh(d["k"]))
        for name, y, step in (("omega^2", g(lambda d: d["w"] ** 2), None), ("A^2", g(lambda d: d["A"] ** 2), None), ("1/Delta^2", g(lambda d: (d["w"] / 2 / np.pi) ** 2), None), ("omega^3", g(lambda d: d["w"] ** 3), None), ("A^2 ln A", g(lambda d: d["A"] ** 2 * np.log(d["A"])), None),
                              ("<F^2>/2", g(lambda d: d["L"]), None), ("<F^2>/2, step 1", g(lambda d: d["L"]), 1), ("<F^2>/2, step 2", g(lambda d: d["L"]), 2), ("<F^2>/2 - (omega/pi) ln(e omega/(2 artanh k)), step 2", g(lambda d: d["L"] - d["w"] / np.pi * ln(d)), 2),
                              ("zigzag phase gI + 2 pi n, step 2 pi", g(lambda d: zigzag(d["k"], d["w"])[1]), 2 * np.pi)):
            c = np.polyfit(n, y, 1) if step is None else (step, np.mean(y - step * n)); r = (y - np.polyval(c, n)) / c[0]; h = n >= n[-1] - 2
            print(f"{name:55s} step {c[0]:8.4f}{' fitted' if step is None else ' fixed '}  largest miss {abs(r).max():7.4f} steps   last local step {(y[-1] - y[-2]):8.4f}  the one before {(y[-2] - y[-3]):8.4f}")
    elif cmd == "check":
        bad = 0; mut = OPT.get("mutate", "")
        def ok(name, v, lim): global bad; b = not v < lim; bad += b; print("FAIL" if b else "ok  ", f"{name}: {v:.2e} (limit {lim:g})")
        mp.dps = 30
        for w in (4, 10):                                          # a_m = (-iw/2)_m ((1-iw)/2)_m/m! against Gamma(m - 1/2 - iw)/(2^(1+iw) sqrt(pi) Gamma(-iw)), extrapolated in 1/m
            z = mp.mpc(0, w); G = mp.gamma(z if mut == "gamma" else -z); f = lambda m: mp.rf(-z / 2, m) * mp.rf((1 - z) / 2, m) / mp.factorial(m) / (mp.gamma(m - mp.mpf(1) / 2 - z) / (2 ** (1 + z) * mp.sqrt(mp.pi) * G)); ms = [200, 400, 800, 1600]; t = [f(m) for m in ms]
            for j in range(1, 4): t = [(2**j * b - a) / (2**j - 1) for a, b in zip(t, t[1:])]
            ok(f"late terms of the tail over its jump, omega {w}", float(abs(t[0] - 1)), 1e-5)
            x = mp.mpf(3) * w; a = -z / 2; F = [mp.exp(a * (mp.log(x) + q * mp.pi * 1j)) * mp.hyperu(a, mp.mpf(1) / 2, mp.mpc(-x, q * mp.mpf(10) ** -25)) for q in (1, -1)]       # the Borel sums on both sides of x > 0
            e = 2j * mp.pi * mp.exp(a * mp.log(x) - x) * mp.hyperu(mp.mpf(1) / 2 - a, mp.mpf(1) / 2, x) * 1 / (2 ** (1 + z) * mp.sqrt(mp.pi) * G); ok(f"jump of the tail between the two sides, omega {w}", float(min(abs((F[0] - F[1]) / e - 1), abs((F[1] - F[0]) / e - 1))), 1e-10)
        mp.dps = 15
        for k in (0.03, 0.1, 0.25): e = tail(k)[0]; ok(f"Im E + pi L2/omega^2, k {k}", abs((e.conjugate() if mut == "path" else e).imag + np.pi * law.power(k)), 1e-6); ok(f"interpolated Re E, k {k}", abs(reE(k) - e.real), 1e-9)
        for k in (0.05,): w = 1e4; ok("arg Gamma(1 + iw) against w ln w - w + pi/4", abs(float(mp.im(mp.loggamma(1 + 1j * mp.mpf(w)))) - (w * np.log(w) - w + np.pi / 4)), 1e-4)
        print("PASS" if not bad else f"{bad} FAILED"); sys.exit(bad > 0)
    else: print(__doc__)
