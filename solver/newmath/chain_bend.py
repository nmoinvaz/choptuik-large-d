#!/usr/bin/env python3
"""chain_bend.py: the delay T(L) = 2 pi i/(dL/dm) and the curve of the growing rates of the echoing solutions at D = infinity (notes/CHAIN_BEND.md, #1326).

  delay  [--csv=FILE] [--mutate=shift|shuffle]   T along each chain from a cubic polynomial in m through its dots; the collapse of T over solutions 7 to 11
  curve  [--csv=FILE] [--mutate=swap]            line, parabola, circle and a conic symmetric about the real axis, fitted to the dots and tested on dots left out at the far end
  (derive, ends, forecast: see their sections below)
Rates: solutions 4 to 10 of mode_field.csv with cone_law_echo.chain's copies; solution 11 from SOL11 (the ten pairs computed for #1326, 6 decimals) unless mode_field.csv has it.
--mutate: shift takes the derivative half a dot off, shuffle takes the labels of solutions' omegas in the collapse test as if they were right; swap exchanges the models' names.
Exit 1 when a bar is missed."""
import csv
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
KW = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); MUT = KW.get("mutate", "")
argv = sys.argv; sys.argv = sys.argv[:1]; sys.path.insert(0, HERE)
import cone_law_echo as E  # noqa: E402
sys.argv = argv

SOL11 = (6.459085965696718, [2.050137 + 1.067052j, 2.603990 + 2.106180j, 3.132350 + 3.136873j, 3.666873 + 4.170306j, 4.202913 + 5.206444j, 4.738087 + 6.247314j,
                             5.271210 + 7.294375j, 5.801957 + 8.349055j, 6.330383 + 9.412148j, 6.856536 + 10.484328j])


def say(ok, text):
    print(("ok   " if ok else "FAIL ") + text, flush=True); return not ok


def chains():
    """{k: (omega, [dots from the slowest to the fastest])} for k = 4 to 11"""
    st = E.stored(); out = {}
    for k in range(4, 12):
        w, v = st[k] if k in st else SOL11
        ch = E.chain(w, v)[1] if k in st else sorted(v, key=lambda z: z.real)
        out[k] = (w, list(ch if ch[0].real < ch[-1].real else ch[::-1]))
    return out


DEG = 3


def smooth(ch, kind="poly"):
    """L(m) through the dots m = 1..n: a cubic polynomial (Chebyshev basis, least squares), or the not-a-knot cubic spline"""
    n = len(ch); m = np.arange(1, n + 1.0); z = np.array(ch)
    if kind == "spline":
        from scipy.interpolate import CubicSpline
        s = CubicSpline(m, z, bc_type="not-a-knot"); return s, s.derivative(), None
    d = min(DEG, n - 2); c = C.chebfit((m - m.mean()) / (n / 2), z, d)
    f = lambda x: C.chebval((np.asarray(x) - m.mean()) / (n / 2), c); g = lambda x: C.chebval((np.asarray(x) - m.mean()) / (n / 2), C.chebder(c)) / (n / 2)
    return f, g, np.linalg.cond(C.chebvander((m - m.mean()) / (n / 2), d))


def delay(ch, kind="poly", off=0.0):
    """T at the dots m = 1..n, 2 pi i/(dL/dm); off moves where dL/dm is taken"""
    f, g, _ = smooth(ch, kind); m = np.arange(1, len(ch) + 1.0); return 2j * math.pi / g(m + off)


def leave_out(ch):
    """largest relative change of T at the dots when one other dot is left out of the cubic"""
    n = len(ch); T0 = delay(ch); w = 0.0
    for j in range(n):
        idx = [i for i in range(n) if i != j]; f, g, _ = smooth([ch[i] for i in idx]); m = np.array(idx) + 1.0
        # the leave-out curve is in its own m: refit with the true m of the kept dots
        c = C.chebfit((m - m.mean()) / (n / 2), np.array([ch[i] for i in idx]), min(DEG, n - 3)); gd = C.chebval((np.arange(1, n + 1.0) - m.mean()) / (n / 2), C.chebder(c)) / (n / 2)
        T = 2j * math.pi / gd; keep = np.array([i for i in range(n) if i != j]); w = max(w, float(np.max(np.abs(T[keep] / T0[keep] - 1))))
    return w


def curves(ch, kind="poly"):
    """(y(m) inverse, T) of one chain as functions of the place: dict with m grid, Im L and T on a fine grid inside 1..n"""
    n = len(ch); f, g, _ = smooth(ch, kind); m = np.linspace(1, n, 400); return m, f(m), 2j * math.pi / g(m)


def spread(cs, var, ks, grid=60):
    """rms over the common grid and solutions of |T_k(u) - mean T(u)| over the mean |T|; var(k, m, L) is the variable at each point"""
    tab = {}
    for k in ks:
        m, L, T = cs[k]; u = var(k, m, L); tab[k] = (u, T)
    lo = max(u.min() for u, _ in tab.values()); hi = min(u.max() for u, _ in tab.values()); g = np.linspace(lo, hi, grid)
    A = np.array([np.interp(g, u, T.real) + 1j * np.interp(g, u, T.imag) for u, T in (tab[k] for k in ks)])    # u is monotone along the chain
    mean = A.mean(axis=0); return float(np.sqrt(np.mean(np.abs(A - mean) ** 2)) / np.mean(np.abs(mean))), (lo, hi)


def collapse(data):
    """S of the candidate variables, ω-permutation nulls, the best exponent a, its error from leaving out one solution"""
    ks = [7, 8, 9, 10, 11]; cs = {k: curves(data[k][1]) for k in ks}; w = {k: data[k][0] for k in ks}; out = {}
    var = lambda a, om: (lambda k, m, L: L.imag / om[k] ** a)
    out["Im L"] = spread(cs, var(0, w), ks)
    out["Im L / omega"] = spread(cs, var(1, w), ks)
    out["place s"] = spread(cs, lambda k, m, L: (m - 1) / (len(data[k][1]) - 1), ks)
    out["m"] = spread(cs, lambda k, m, L: m, ks)
    out["Re L"] = spread(cs, lambda k, m, L: L.real, ks)
    out["|L|"] = spread(cs, lambda k, m, L: np.abs(L), ks)
    out["L - first dot"] = spread(cs, lambda k, m, L: (L - np.array(data[k][1][0])).imag, ks)
    import itertools
    sh = []
    for p in itertools.permutations(range(5)):
        if p == tuple(range(5)): continue
        om = {k: w[ks[p[i]]] for i, k in enumerate(ks)}; sh.append((spread(cs, var(1, om), ks)[0], spread(cs, var(0.5, om), ks)[0]))
    sh = np.array(sh)
    fit = lambda sub: min(((spread({k: cs[k] for k in sub}, var(a, w), sub)[0], a) for a in np.linspace(-2, 4, 241)))
    best = fit(ks); loo = [fit([x for x in ks if x != d])[1] for d in ks]
    return out, sh, best, loo


def plant(w, n, rng, noise=1e-8, irregular=0.003, T0=4.70 + 2.45j, T1=-0.035 + 0.0j, T2=0.0):
    """a chain of n dots from dL/dm = 2 pi i/T(L), T(L) = T0 + T1 (L - 2) + T2 (L - 2)^2, as the solver would store it: reduced mod 2 i omega, conjugated into the upper half plane, in random order.
    Returns the stored rates and the true dots and T at them.  The first two dots are moved by `irregular` of a step; every dot gets noise."""
    T = lambda L: T0 + T1 * (L - 2) + T2 * (L - 2) ** 2; f = lambda L: 2j * math.pi / T(L)
    L = [2.06 + 1.07j]
    for _ in range(n - 1):
        a = L[-1]; k1 = f(a); k2 = f(a + k1 / 2); k3 = f(a + k2 / 2); k4 = f(a + k3); L.append(a + (k1 + 2 * k2 + 2 * k3 + k4) / 6)
    L = np.array(L); true = L.copy(); st = abs(L[1] - L[0]); L[:2] += irregular * st * np.array([1 + 0.6j, -0.8j]); L = L + noise * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    v = []
    for z in L:
        y = (z.imag + w) % (2 * w) - w; v.append(complex(z.real, abs(y)))
    return list(rng.permutation(np.array(v))), true, T(true)


def drift(cs, w, ks, var, grid=60, om=None):
    """residual rms (over the common grid) of T_k(u) = a(u) + b(u)/omega_k fitted over ks, over the mean |T|; om gives the omega each solution is paired with"""
    t = {k: (var(k, *cs[k][:2]), cs[k][2]) for k in ks}; lo = max(u.min() for u, _ in t.values()); hi = min(u.max() for u, _ in t.values()); g = np.linspace(lo, hi, grid)
    A = np.array([np.interp(g, u, T.real) + 1j * np.interp(g, u, T.imag) for u, T in (t[k] for k in ks)]); X = np.c_[np.ones(len(ks)), 1 / np.array([(om or w)[k] for k in ks])]
    c = np.linalg.lstsq(X, A, rcond=None)[0]; return float(np.sqrt(np.mean(np.abs(A - X @ c) ** 2)) / np.mean(np.abs(A))), (g, c)


def delay_cmd():
    import itertools
    bad = 0; data = chains(); rng = np.random.default_rng(1326); rows = []; ks = [7, 8, 9, 10, 11]
    # plant: the same code (stored rates -> E.chain -> smooth -> delay) on chains of known T
    global DEG
    DEG = 1 if MUT == "line" else 3; worst = 0.0
    for k, w in ((8, 5.84), (11, 6.46)):
        for T2 in (0.0, 0.004):
            v, true, Tt = plant(w, k - 1, rng, T2=T2); ch = E.chain(w, v)[1]; ch = ch if ch[0].real < ch[-1].real else ch[::-1]
            got = delay(ch, off=0.5 if MUT == "shift" else 0.0); e = np.abs(got / Tt - 1)[2:]; worst = max(worst, float(e.max())); dots = float(np.max(np.abs(np.array(ch) - true)) / abs(true[1] - true[0]))
            bad += say(dots < 0.01, f"plant k = {k}, T2 = {T2}: chain from E.chain within {100 * dots:.2f}% of a step of the planted dots")
    bad += say(worst < 0.005, f"plant: T recovered at dots 3.. within {100 * worst:.2f}% (bar 0.5%)")
    if MUT in ("line", "shift"): print("PASS" if not bad else f"{bad} FAILED"); return bad
    for k in range(4, 12):
        ch = data[k][1]; T = delay(ch); Ts = delay(ch, "spline"); lo = leave_out(ch) if len(ch) > 5 else float("nan"); f, g, _ = smooth(ch)
        for m, (z, t, s) in enumerate(zip(ch, T, Ts), 1): rows.append([k, m, f"{z.real:.6f}", f"{z.imag:.6f}", f"{t.real:.5f}", f"{t.imag:.5f}", f"{s.real:.5f}", f"{s.imag:.5f}"])
        print(f"solution {k:2d}: T at the dots {T[0]:.3f} to {T[-1]:.3f}; cubic against spline {100 * np.max(np.abs(T[1:-1] / Ts[1:-1] - 1)):.2f}% inside, {100 * max(abs(T[0] / Ts[0] - 1), abs(T[-1] / Ts[-1] - 1)):.1f}% at the ends; leaving one dot out {100 * lo:.2f}%")
    cs = {k: curves(data[k][1]) for k in ks}; w = {k: data[k][0] for k in ks}
    if MUT == "shuffle": w = {k: data[ks[(i + 2) % 5]][0] for i, k in enumerate(ks)}
    vs = {"Im L": lambda k, m, L: L.imag, "Im L / omega": lambda k, m, L: L.imag / w[k], "Im L / omega^2": lambda k, m, L: L.imag / w[k] ** 2, "Re L": lambda k, m, L: L.real,
          "place s": lambda k, m, L: (m - 1) / (len(data[k][1]) - 1)}
    print("variable           S (spread over solutions)  V (along the chain)  residual of a + b/omega  5th percentile of 119 omega-permutations")
    best = {}; res = {}
    for name, var in vs.items():
        S, _ = spread(cs, var, ks); t = {k: (var(k, *cs[k][:2]), cs[k][2]) for k in ks}
        lo = max(u.min() for u, _ in t.values()); hi = min(u.max() for u, _ in t.values()); g = np.linspace(lo, hi, 60); A = np.array([np.interp(g, u, T.real) + 1j * np.interp(g, u, T.imag) for u, T in (t[k] for k in ks)])
        V = float(np.sqrt(np.mean(np.abs(A.mean(0) - A.mean()) ** 2)) / np.mean(np.abs(A)))
        R = drift(cs, w, ks, var)[0]; null = [drift(cs, w, ks, var, om={k: w[ks[p[i]]] for i, k in enumerate(ks)})[0] for p in itertools.permutations(range(5)) if p != tuple(range(5))]
        p5 = float(np.percentile(null, 5)); best[name] = (R, p5); res[name] = (S, V, R, p5)
        print(f"{name:18s} {100 * S:6.2f}%  {100 * V:6.2f}%  {100 * R:8.4f}%  {100 * p5:8.4f}%")
    nm = "place s"; bad += say(res[nm][2] <= 5e-4 and res[nm][2] < res[nm][3], f"T = a(s) + b(s)/omega over solutions 7 to 11: residual {100 * res[nm][2]:.4f}% (bar 0.05%), permuted-omega 5th percentile {100 * res[nm][3]:.3f}%")
    bad += say(min(res, key=lambda q: res[q][2]) == nm, "the place s has the smallest residual of the five variables: " + ", ".join(f"{q} {100 * r[2]:.3f}%" for q, r in res.items()))
    bad += say(all(res[q][0] > 0.5 * res[q][1] for q in res), "no variable collapses T as it stands: S over solutions is more than half of V along the chain for each")
    fc = []
    for k in (9, 10, 11):
        sub = list(range(k - 4, k)); csk = {q: curves(data[q][1]) for q in sub + [k]}; vv = vs["place s"]; _, (g, c) = drift(csk, w | {q: data[q][0] for q in sub + [k]}, sub, vv)
        m, L, T = csk[k]; u = vv(k, m, L); sel = (u >= g[0]) & (u <= g[-1]); pred = c[0] + c[1] / data[k][0]; Tp = np.interp(u[sel], g, pred.real) + 1j * np.interp(u[sel], g, pred.imag)
        e = float(np.sqrt(np.mean(np.abs(Tp - T[sel]) ** 2)) / np.mean(np.abs(T[sel]))); fc.append(e); print(f"T of solution {k} from {k - 4} to {k - 1} by a(s) + b(s)/omega: rms miss {100 * e:.3f}% of |T|")
    bad += say(max(fc) < 3e-3, f"the forecast of T for 9, 10, 11: worst {100 * max(fc):.3f}% (bar 0.3%)")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "m", "L_re", "L_im", "T_cubic_re", "T_cubic_im", "T_spline_re", "T_spline_im"]] + rows)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


if __name__ == "__main__":
    fs = {"delay": delay_cmd}; a = [x for x in sys.argv[1:] if not x.startswith("--")]; bad = sum(int(fs[x]()) for x in (a or ["delay"])); sys.exit(bool(bad))
