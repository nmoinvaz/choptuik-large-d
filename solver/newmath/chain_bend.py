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
        ch = np.array(ch if ch[0].real < ch[-1].real else ch[::-1]); out[k] = (w, list(ch if ch[0].imag < ch[-1].imag else ch.conj() + 2j * w))      # of the two mirror copies, the one that starts at the slowest swing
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



def model_F(model, th):
    """F(p) and its gradient for p of shape (N, 2): zero on the curve.  Frame: the dots shifted by their mean (conic: by the mean of Re only) and divided by their largest size"""
    if model == "conic":
        a, c, d = th; return (lambda p: a * p[:, 0] ** 2 + c * p[:, 1] ** 2 + d * p[:, 0] - 1), (lambda p: np.c_[2 * a * p[:, 0] + d, 2 * c * p[:, 1]])
    nv = np.array([math.cos(th[0]), math.sin(th[0])]); tv = np.array([-nv[1], nv[0]]); h = th[1]
    if model == "line": return (lambda p: p @ nv - h), (lambda p: np.tile(nv, (len(p), 1)))
    if model == "circle": k = th[2]; return (lambda p: k * np.sum(p * p, 1) / 2 + p @ nv - h), (lambda p: k * p + nv)
    k, s0 = th[2], th[3]; return (lambda p: p @ nv - h - k * (p @ tv - s0) ** 2 / 2), (lambda p: nv - k * ((p @ tv - s0))[:, None] * tv)


def project(F, gF, z, n=30):
    """signed distance of each row of z to F = 0, by Newton steps along the gradient"""
    p = z.copy()
    for _ in range(n): g = gF(p); p = p - (F(p) / np.sum(g * g, 1))[:, None] * g
    return np.sign(F(z)) * np.hypot(*(z - p).T)


def fit_model(model, pts):
    """least squares of the orthogonal distance of the dots (complex) to the curve, equal weights.  Returns the distance function of complex points"""
    sh = complex(pts.real.mean(), 0.0) if model == "conic" else complex(pts.mean()); q = np.c_[(pts - sh).real, (pts - sh).imag]; sc = float(np.abs(q).max()); q = q / sc
    c = q[-1] - q[0]; n0 = np.array([-c[1], c[0]]) / np.hypot(*c); a0 = math.atan2(n0[1], n0[0]); h0 = float(n0 @ q.mean(0))
    th0 = {"line": [a0, h0], "circle": [a0, h0, 1e-3], "parabola": [a0, h0, 1e-3, 0.0]}.get(model)
    if th0 is None: th0 = list(np.linalg.lstsq(np.c_[q[:, 0] ** 2, q[:, 1] ** 2, q[:, 0]], np.ones(len(q)), rcond=None)[0])
    def res(th): F, gF = model_F(model, th); return project(F, gF, q)
    th = least_squares(res, th0, xtol=1e-11, ftol=1e-11, gtol=1e-11, max_nfev=400).x; F, gF = model_F(model, th)
    return th, (lambda z: project(F, gF, np.c_[(np.asarray(z) - sh).real, (np.asarray(z) - sh).imag] / sc) * sc)


MODELS = ("line", "parabola", "circle", "conic")


def score(ch, j, models=MODELS):
    """{model: (rms in-sample distance, largest left-out distance, largest in-sample distance)} over the mean step; j dots left out at the far end"""
    ch = np.array(ch); st = abs(np.diff(ch).mean()); n = len(ch) - j; out = {}
    for md in models:
        _, dist = fit_model(md, ch[:n]); i = dist(ch[:n]); o = dist(ch[n:]) if j else np.zeros(1)
        out[md] = (float(np.sqrt(np.mean(i ** 2)) / st), float(np.abs(o).max() / st), float(np.abs(i).max() / st))
    return out


def local_conic(ch):
    """the symmetric conic a x^2 + c y^2 + d x = 1 with the cubic fit's point, slope and curvature at the middle of the chain; also the point, slope and second derivative"""
    f, g, _ = smooth(ch); m0 = (1 + len(ch)) / 2; z = complex(f(m0)); d1 = complex(g(m0)); h = 1e-3; d2 = complex((g(m0 + h) - g(m0 - h)) / (2 * h))
    x, y, xp, yp, xpp, ypp = z.real, z.imag, d1.real, d1.imag, d2.real, d2.imag
    M = np.array([[x * x, y * y, x], [2 * x * xp, 2 * y * yp, xp], [2 * (xp * xp + x * xpp), 2 * (yp * yp + y * ypp), xpp]]); return np.linalg.solve(M, [1, 0, 0]), z, d1, d2


def local_conic_scaled(ch, f):
    """local_conic with the second derivative multiplied by f"""
    (a, c, d), z, d1, d2 = local_conic(ch); x, y, xp, yp, xpp, ypp = z.real, z.imag, d1.real, d1.imag, f * d2.real, f * d2.imag
    M = np.array([[x * x, y * y, x], [2 * x * xp, 2 * y * yp, xp], [2 * (xp * xp + x * xpp), 2 * (yp * yp + y * ypp), xpp]]); return np.linalg.solve(M, [1, 0, 0]), z, d1, d2


def plant_curve(truth, rng, ref, noise=1e-3):
    """eleven dots in even steps on a known curve of the data's size and bend (the middle dot's point, step and curvature of chain `ref`), noise as a fraction of a step"""
    (a, c, d), z, d1, d2 = local_conic(ref); t = np.arange(11) - 5.0; st = d1; u = st / abs(st); sag = float((d2 / u).imag) / 2     # signed bend, in the normal direction per step^2
    if truth == "line": zz = z + st * t
    elif truth == "parabola": zz = z + st * t + 1j * u * sag * t ** 2 * 1.0
    elif truth == "circle": R = abs(st) ** 2 / (2 * abs(sag)); ph = t * abs(st) / R; zz = z + u * R * np.sin(ph) + 1j * np.sign(sag) * u * R * (1 - np.cos(ph))
    else:
        x = z.real + st.real * t + 0.5 * d2.real * t ** 2; q = (1 - d * x - a * x * x) / c; zz = x + 1j * np.sqrt(np.maximum(q, 0))
    return zz + noise * abs(st) * (rng.standard_normal(11) + 1j * rng.standard_normal(11)) / math.sqrt(2)


def curve_cmd():
    bad = 0; data = chains(); rng = np.random.default_rng(1326); rows = []; names = dict(zip(MODELS, MODELS[::-1] if MUT == "swap" else MODELS))
    (a, c, d), z, d1, d2 = local_conic(data[11][1]); kind = "ellipse" if a * c > 0 else "hyperbola"
    print(f"     the symmetric conic with the point, slope and curvature of solution 11's middle: a, c, d = {a:.3e}, {c:.3e}, {d:.3e}: a {kind}")
    for truth in MODELS:
        sc = score(plant_curve(truth, rng, data[11][1]), 2); win = min(sc, key=lambda m: sc[m][1]); ok = sc[truth][1] <= 2 * sc[win][1] + 2e-3
        print("     plant " + truth + ": " + ", ".join(f"{names[m]} {100 * v[1]:.3f}%" for m, v in sc.items())); bad += say(names[truth] == truth and ok, f"plant on a {truth}: its model's left-out miss is within a factor 2 of the best (+0.2%) (noise 0.1% of a step)")
    if MUT == "swap": print("PASS" if not bad else f"{bad} FAILED"); return bad
    print("solution j   " + "  ".join(f"{m:>17s}" for m in MODELS) + "    (in-sample rms / largest left-out miss, % of a step)"); agg = {m: [] for m in MODELS}
    for k in range(7, 12):
        for j in (0, 1, 2, 3):
            if len(data[k][1]) - j < 5: continue
            sc = score(data[k][1], j); print(f"{k:5d} {j}   " + "  ".join(f"{100 * sc[m][0]:7.2f}/{100 * sc[m][1]:7.2f} " for m in MODELS))
            for m in MODELS: rows.append([k, j, m, f"{sc[m][0]:.5f}", f"{sc[m][1]:.5f}", f"{sc[m][2]:.5f}"]); agg[m].append(sc[m][1] if j else sc[m][2])
    for k in (9, 10, 11):
        z = np.array(data[k][1]); x, y = z.real, z.imag; stp = abs(np.diff(z).mean()); A = np.c_[2 * x, 2 * y, np.ones(len(z))]; cx, cy, cc = np.linalg.lstsq(A, x ** 2 + y ** 2, rcond=None)[0]
        r = least_squares(lambda q: np.hypot(x - q[0], y - q[1]) - q[2], [cx, cy, math.sqrt(cc + cx ** 2 + cy ** 2)]); v = [float(np.abs(np.polyval(np.polyfit(x, y, d), x) - y).max() / stp) for d in (1, 2)]
        print(f"     vertical distance (the coordinator's look), solution {k}: line {100 * v[0]:.2f}%, parabola y(x) {100 * v[1]:.2f}%, circle radius {r.x[2]:.1f} centered at {complex(r.x[0], r.x[1]):.1f}, its largest miss {100 * np.abs(r.fun).max() / stp:.2f}%")
    j2 = {m: np.mean([float(r[4]) for r in rows if r[2] == m and r[1] in (1, 2, 3)]) for m in MODELS}
    worst = lambda m, ref: min(float(r[4]) / float(q[4]) for r, q in zip([r for r in rows if r[2] == m and r[1] > 0], [r for r in rows if r[2] == ref and r[1] > 0]))
    ratio = [float(r[4]) / float(q[4]) for r, q in zip([r for r in rows if r[2] == "circle" and r[1] > 0], [r for r in rows if r[2] == "parabola" and r[1] > 0])]
    bad += say(worst("line", "parabola") >= 2 and worst("conic", "parabola") >= 2, f"line and symmetric conic are told from the parabola: their left-out miss is at least {min(worst('line', 'parabola'), worst('conic', 'parabola')):.1f} times the parabola's in every case (bar 2)")
    bad += say(0.9 <= min(ratio) and max(ratio) <= 1.1, f"parabola and circle are not told apart: circle/parabola left-out miss {min(ratio):.3f} to {max(ratio):.3f} over k = 7 to 11 and j = 1 to 3 (bar: within 10%)")
    for k in range(7, 12):
        (a, c, d), z, d1, d2 = local_conic(data[k][1]); lo = None
        for f in np.linspace(0.05, 6, 1200):
            (a2, c2, _), *_ = local_conic_scaled(data[k][1], f)
            if a2 * c2 > 0 and lo is None: lo = f
        print(f"     solution {k}: the symmetric conic with the middle dot's point, slope and curvature is a {'hyperbola' if a * c < 0 else 'ellipse'}" + (f"; it becomes an ellipse if the curvature is taken {lo:.2f} times as large" if lo else "; no ellipse for curvature up to 6 times"))
        bad += say(a * c < 0, f"solution {k}: hyperbola type at the cubic's own curvature")
    print(f"mean left-out miss over k = 7 to 11, j = 1 to 3: " + ", ".join(f"{m} {100 * v:.2f}%" for m, v in j2.items()))
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "left_out", "model", "rms_in_sample", "largest_left_out", "largest_in_sample"]] + rows)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def ends_cmd():
    bad = 0; data = chains(); ks = list(range(4, 12)); w = np.array([data[k][0] for k in ks]); L1 = np.array([data[k][1][0] for k in ks]); st = np.array([np.diff(data[k][1]).mean() for k in ks])
    L0 = []
    for k in ks:
        ch = data[k][1]; f, _, _ = smooth(ch); a = complex(f(0.0)); n = len(ch); m = np.arange(1, n + 1.0); q = np.polyfit(m, ch, 2) if n > 4 else None
        L0.append((a, complex(np.polyval(q, 0.0)) if q is not None else float("nan"), L1[ks.index(k)] - st[ks.index(k)]))
        print(f"solution {k:2d}: dot 0 by the cubic {a:.3f}, by a parabola {L0[-1][1]:.3f}, first dot less the mean step {L0[-1][2]:.3f}")
    print("  (the cubic's own error at the end, leaving one dot out, is the spread between these three)")
    tgt = {"L1": (2 + 1j, L1), "step": (0.5 + 1j, st), "dot0": (1.5 + 0j, np.array([x[2] for x in L0]))}
    if MUT == "tilt": tgt = {n: (v[0] + 0.2, v[1]) for n, v in tgt.items()}
    u = 1 / w; rows = []
    for name, (h, y) in tgt.items():
        for part, getv in (("re", np.real), ("im", np.imag)):
            yy = getv(y); inf = []
            rms = []
            for p in (1, 2, 3):
                c = np.polyfit(u ** p, yy, 1); inf.append(c[1]); rms.append(float(np.sqrt(np.mean((np.polyval(c, u ** p) - yy) ** 2))))
            from scipy.optimize import curve_fit
            try:
                f = lambda x, a, b, c: a + b * np.exp(-c * x); po, _ = curve_fit(f, w, yy, p0=[yy[-1], yy[0] - yy[-1], 0.5], maxfev=20000); inf.append(po[0]); rms.append(float(np.sqrt(np.mean((f(w, *po) - yy) ** 2))))
                if abs(po[0]) > 10: inf[-1] = float("nan"); rms[-1] = float("inf")
            except Exception: inf.append(float("nan")); rms.append(float("inf"))
            hv = getv(np.array([h]))[0]; ok = [i for i in range(4) if rms[i] <= 2 * min(rms) and not math.isnan(inf[i])]; sp = max(abs(np.array(inf)[ok] - hv)); rows.append([name, part, *[f"{v:.4f}" for v in inf], f"{hv:.4f}"])
            bad += say(sp < 0.10, f"{name} {part}: limit as omega grows by 1/omega^p (p = 1, 2, 3) and exp(-c omega): {', '.join(f'{v:.3f}' for v in inf)}; fit rms {', '.join(f'{v:.4f}' for v in rms)}; models within twice the best rms: {[('p1', 'p2', 'p3', 'exp')[i] for i in ok]}; hypothesis {hv:g}, worst miss {sp:.3f} (bar 0.10)")
    rr = [[k, "dot0_by_cubic", f"{L0[i][0].real:.4f}", f"{L0[i][0].imag:.4f}"] for i, k in enumerate(ks) if k in (8, 10, 11)]
    for k in (8, 10, 11):
        w, th, g = limit_pieces(k); dots = list(data[k][1]); c, _, _ = fit_c(dots, g); kap = np.array([A_of(z, w, g) * np.exp(-c * z) for z in dots]); K = np.exp(np.mean(np.log(np.abs(kap))) + 1j * np.angle(kap.mean()))
        f = lambda z: A_of(z, w, g) - K * np.exp(c * z); stp = np.diff(dots).mean(); keep = max(abs(newton(f, z) - z) for z in dots) / abs(stp)
        z = dots[0]; before = []
        for _ in range(2): z = newton(f, z - stp); before.append(z)
        z = dots[-1]; beyond = []
        for _ in range(3): z = newton(f, z + stp); beyond.append(z)
        ph = per_dot([2 + 0j, dots[0]], g, c)[0]
        print(f"solution {k}: condition A(lam) = K exp(c lam), c = {c:.3f}, keeps the dots within {100 * keep:.1f}% of a step; roots one and two steps before dot 1: {before[0]:.3f}, {before[1]:.3f}; first roots beyond the last dot: " + ", ".join(f"{b:.3f}" for b in beyond) + f"; phase from the real rate 2 to dot 1: {ph:.3f} of 2 pi i")
        bad += say(abs(ph - 1) < 0.2, f"solution {k}: the phase from the real rate 2 to the first dot is {ph:.3f} of a step (bar: within 0.2 of 1)")
        rr += [[k, "before_1", f"{before[0].real:.4f}", f"{before[0].imag:.4f}"], [k, "before_2", f"{before[1].real:.4f}", f"{before[1].imag:.4f}"]] + [[k, f"beyond_{j}", f"{b.real:.4f}", f"{b.imag:.4f}"] for j, b in enumerate(beyond, 1)] + [[k, "phase_from_2_to_dot_1", f"{ph.real:.4f}", f"{ph.imag:.4f}"]]
    if "roots" in KW:
        with open(KW["roots"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "what", "re", "im"]] + rr)
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["quantity", "part", "limit_p1", "limit_p2", "limit_p3", "limit_exp", "hypothesis"]] + rows)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


XG, WG = np.polynomial.legendre.leggauss(12)


def limit_pieces(k):
    """omega, theta and, for the paths s = +1, -1 of cone_law_echo.limit, dG/dX and ln(t - theta) on its grid E.X (t = exp(X + 0.4 i s)); copied from limit()"""
    return pieces_at(*E.L.STATES[k])


def pieces_at(w, th):
    def side(s):
        t = np.exp(E.X + 0.4j * s); e = 1e-4; return (E.L.G(t * np.exp(e)) - E.L.G(t * np.exp(-e))) / (2 * e), np.log(t - th)
    return w, th, {s: side(s) for s in (1, -1)}


def row_a(lam, w, th, g, s=-1, tail=None):
    """a_s(lam) = (omega^2/4) I_s(lam, 2) + T_s(lam), the first entry of limit()'s row s; tail(lam) replaces T_s"""
    dG, ls = g[s]; I = 0.02 * np.sum(np.exp((lam - 2) * ls) * dG); T = np.exp(lam * (math.log(w / 2) + 1j * s * math.pi / 2)) if tail is None else tail(lam)
    return w * w / 4 * I + T


def det_limit(lam, w, th, g):
    """limit()'s det"""
    def row(s):
        dG, ls = g[s]; I = lambda a: 0.02 * np.sum(np.exp((lam - a) * ls) * dG); T = np.exp(lam * (math.log(w / 2) + 1j * s * math.pi / 2)); Z = np.exp(lam * (math.log(th) + 1j * s * math.pi))
        return w * w / 4 * I(2) + T, w * lam / 2 * I(1) + 1j * s * (T - Z)
    (a, b), (c, d) = row(1), row(-1); return (a * d - b * c) / w ** 3


def newton(f, z, steps=100):
    for _ in range(steps):
        dz = f(z) / ((f(z + 1e-5) - f(z - 1e-5)) / 2e-5); z = z - dz * min(1, 0.3 / abs(dz))
        if abs(dz) < 1e-10: return z
    return complex("nan")


def dlnA(lam, g):
    """d ln I_-(lam, 2)/d lam on the grid of limit_pieces"""
    dG, ls = g[-1]; e = np.exp((lam - 2) * ls) * dG; return np.sum(ls * e) / np.sum(e)


def per_dot(dots, g, c, gam=0.0):
    """for each pair of neighbouring dots, (Phi(L_{m+1}) - Phi(L_m))/(-2 pi i) by Gauss-Legendre along the segment, Phi' = d ln A/d lam - c - gam lam: 1 where the phase condition holds"""
    out = []
    for a, b in zip(dots[:-1], dots[1:]):
        pts = (a + b) / 2 + (b - a) / 2 * XG; out.append((b - a) / 2 * sum(w * (dlnA(p, g) - (c(p) if callable(c) else c) - gam * p) for w, p in zip(WG, pts)) / (-2j * math.pi))
    return np.array(out)


def fit_c(dots, g, with_gamma=False):
    x0 = [1.9, -0.6] + ([0.0, 0.0] if with_gamma else [])
    def res(p):
        d = per_dot(dots, g, complex(p[0], p[1]), complex(p[2], p[3]) if with_gamma else 0.0) - 1; return np.r_[d.real, d.imag]
    r = least_squares(res, x0); return complex(r.x[0], r.x[1]), (complex(r.x[2], r.x[3]) if with_gamma else 0j), float(np.sqrt(np.mean(r.fun ** 2) * 2))


def derive_cmd():
    bad = 0; data = chains(); rows = []; rng = np.random.default_rng(1326)
    # plant: chain = roots of (omega^2/4) I(lam, 2) + exp(lam c0) with a known c0; the fit must return c0 and a per-dot phase of 1
    c0 = 1.9 - 0.6j; w, th, g = limit_pieces(9); seeds = data[9][1]; tl = lambda l: np.exp(l * c0 * (1 if MUT != "planted" else 1.3))
    ch = [newton(lambda z: row_a(z, w, th, g, -1, tl), z) for z in seeds]; dd = np.array(ch); ok = np.all(np.isfinite(dd))
    cf, _, rms = fit_c(list(dd), g); bad += say(ok and abs(cf - 1.9 + 0.6j) < 1e-6 and rms < 1e-6, f"plant: roots of (w^2/4) I + exp(lam c0), c0 = 1.9-0.6i: the fit returns {cf:.6f}, rms miss of the per-dot phase {rms:.1e}")
    bad += say(not np.any(np.abs(per_dot(list(dd), g, c0 + 0.3) - 1) < 0.05), "control: the per-dot phase with c off by 0.3 is not 1 at any dot")
    row = 1 if MUT == "row" else -1; miss = []
    for k in (8, 10, 11):
        w, th, g = limit_pieces(k); full = []
        z = newton(lambda q: det_limit(q, w, th, g), 2 + 1.5j); full.append(z); full.append(newton(lambda q: det_limit(q, w, th, g), z + 0.6 + 1.4j))
        for _ in range(k - 3): full.append(newton(lambda q: det_limit(q, w, th, g), 2 * full[-1] - full[-2]))
        one = [newton(lambda q: row_a(q, w, th, g, row), z + 0.05 * (full[1] - full[0])) for z in full]; st = abs(np.diff(full).mean()); miss.append(np.abs(np.array(one) - np.array(full)) / st)
    mm = [np.nan_to_num(m, nan=9.0) for m in miss]; bad += say(all(m[0] < 0.15 and np.all(m[2:] < 0.03) for m in mm), f"the roots of the single row a_-(lam) = 0 are the limit's det roots: first root off by {', '.join(f'{100 * m[0]:.1f}%' for m in mm)} of a step (bar 15%), the third and later by at most {100 * max(m[2:].max() for m in mm):.1f}% (bar 3%), solutions 8, 10, 11")
    worst_limit, slopes, trows = [], [], []
    print("k   omega  theta   T_lim middle  ln(w/2th)+i pi/2   T_seg (stored)   variants: mean per-dot phase and its worst miss from 1 (limit's tail; w e^{-i pi/4}; fitted c; fitted c and gamma)")
    for k in range(5, 12):
        w, th, g = limit_pieces(k); dots = list(data[k][1]); mid = dots[len(dots) // 2]; Tl = -dlnA(mid, g) + math.log(w / 2) - 1j * math.pi / 2; Tc = math.log(w / (2 * th)) + 1j * math.pi / 2
        Ts = 2j * math.pi / (dots[len(dots) // 2 + 1] - dots[len(dots) // 2]); vs = []
        for c in (math.log(w / 2) - 1j * math.pi / 2, math.log(w) - 1j * math.pi / 4): d = per_dot(dots, g, c); vs.append((d.mean(), np.abs(d - 1).max()))
        c1, _, r1 = fit_c(dots, g); d = per_dot(dots, g, c1); vs.append((d.mean(), np.abs(d - 1).max())); c2, g2, r2 = fit_c(dots, g, True); d = per_dot(dots, g, c2, g2); vs.append((d.mean(), np.abs(d - 1).max()))
        print(f"{k:2d} {w:6.3f} {th:6.4f}  {Tl:.3f}  {Tc:.3f}  {Ts:.3f}  " + "  ".join(f"{m:.3f}/{x:.3f}" for m, x in vs) + f"   c {c1:.3f}  c, gamma {c2:.3f}, {g2:.4f}")
        rows.append([k, f"{w:.6f}", f"{th:.6f}", f"{Tl.real:.4f}", f"{Tl.imag:.4f}", f"{Tc.real:.4f}", f"{Tc.imag:.4f}", f"{Ts.real:.4f}", f"{Ts.imag:.4f}", *[f"{v:.4f}" for v in (vs[0][1], vs[1][1], vs[2][1], vs[3][1])], f"{c1.real:.4f}", f"{c1.imag:.4f}", f"{c2.real:.4f}", f"{c2.imag:.4f}", f"{g2.real:.5f}", f"{g2.imag:.5f}", f"{r1:.4f}", f"{r2:.4f}"])
        if k in (8, 9, 10, 11):
            bad += say(abs(Tl - Tc) < 0.15, f"solution {k}: T of the limit at the middle dot {Tl:.3f} against ln(omega/2theta) + i pi/2 = {Tc:.3f} (bar 0.15)")
            bad += say(vs[2][1] < 0.06, f"solution {k}: with one complex constant c = {c1:.3f} in the tail's exponent the worst per-dot phase miss is {vs[2][1]:.3f} (bar 0.06); with a gamma lam term {vs[3][1]:.3f}")
        worst_limit.append(vs[0][1])
        Tm = np.array([2j * math.pi / (b - a) for a, b in zip(dots[:-1], dots[1:])]); Tp = np.array([-0.5 * (dlnA(a, g) + dlnA(b, g)) for a, b in zip(dots[:-1], dots[1:])]); slopes.append((float(np.polyfit(np.arange(len(Tm)), Tm.imag, 1)[0]), float(np.polyfit(np.arange(len(Tp)), Tp.imag, 1)[0]))); rows[-1] += [f"{slopes[-1][0]:.5f}", f"{slopes[-1][1]:.5f}"]
    from scipy.special import digamma
    gv = {"limit: ln(w/2) - i pi/2": lambda w: math.log(w / 2) - 1j * math.pi / 2, "Gamma(-iw+lam)/(Gamma(-iw) 2^lam)": lambda w: (lambda p: digamma(-1j * w + p) - math.log(2)), "2^lam Gamma(-iw)/Gamma(-iw+lam)": lambda w: (lambda p: -digamma(-1j * w + p) + math.log(2)), "w e^{-i pi/4} (read off the data)": lambda w: math.log(w) - 1j * math.pi / 4}
    print("tail exponents tried, k = 10 and 11: mean per-dot phase (1 wanted) and the worst miss")
    for k in (10, 11):
        w, th, g = limit_pieces(k); dots = list(data[k][1])
        for name, mk_ in gv.items():
            d = per_dot(dots, g, mk_(w)); print(f"   k = {k:2d}  {name:36s} mean {d.mean():.3f}  worst miss {np.abs(d - 1).max():.3f}  first, last dot {d[0]:.2f}, {d[-1]:.2f}"); trows.append([k, name, f"{d.mean().real:.4f}", f"{d.mean().imag:.4f}", f"{np.abs(d - 1).max():.4f}", f"{d[0].real:.3f}", f"{d[0].imag:.3f}", f"{d[-1].real:.3f}", f"{d[-1].imag:.3f}"])
            if name.startswith(("Gamma", "2^")): bad += say(np.abs(d - 1).max() > 0.1, f"k = {k}: the tail exponent {name} does not close (worst miss {np.abs(d - 1).max():.3f}, bar: above 0.1)")
    bad += say(min(worst_limit) > 0.2, f"the limit's own tail does not close: the worst per-dot phase miss is {min(worst_limit):.3f} to {max(worst_limit):.3f} at k = 5 to 11 (a statement of the known miss; bar: above 0.2)")
    bad += say(all(a < 0 < b for a, b in slopes), f"the Im part of T falls along the stored chains ({min(a for a, _ in slopes):.3f} to {max(a for a, _ in slopes):.3f} per dot) and rises along the limit's integral ({min(b for _, b in slopes):.3f} to {max(b for _, b in slopes):.3f} per dot): the bend has the wrong sign")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "omega", "theta", "T_limit_mid_re", "T_limit_mid_im", "T_closed_re", "T_closed_im", "T_stored_re", "T_stored_im", "worst_phase_miss_limit_tail", "worst_phase_miss_w_e_i_pi_4", "worst_phase_miss_fit_c", "worst_phase_miss_fit_c_gamma", "c_re", "c_im", "c2_re", "c2_im", "gamma_re", "gamma_im", "rms_c", "rms_c_gamma", "slope_ImT_stored", "slope_ImT_limit"]] + rows)
    if "tails" in KW:
        with open(KW["tails"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "tail_exponent", "mean_phase_re", "mean_phase_im", "worst_miss", "first_dot_re", "first_dot_im", "last_dot_re", "last_dot_im"]] + trows)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def A_of(lam, w, g):
    dG, ls = g[-1]; return w * w / 4 * 0.02 * np.sum(np.exp((lam - 2) * ls) * dG)


def bend_rule_miss(data, k):
    """worst dot of solution k, in steps, of the bend rule of plot_chain_forecast.py (bow and bent copied): the even chain from E.guess plus the bend of k-3, k-2, k-1 taken on by a parabola in k"""
    from scipy.interpolate import CubicSpline
    ends = {j: (1 / data[j][0], data[j][1][0], np.diff(data[j][1]).mean(), data[j][1][-1]) for j in range(5, 12)}; z0, st, _ = E.guess(ends, (k - 3, k - 2, k - 1), k); sp = np.linspace(0, 1, k - 1)
    def bow(ch):
        ch = np.array(ch); x = np.linspace(0, 1, len(ch)); b = (ch - (ch[0] + (ch[-1] - ch[0]) * x)) / ((ch[-1] - ch[0]) / (len(ch) - 1)); re, im = CubicSpline(x, b.real), CubicSpline(x, b.imag); return lambda y: re(y) + 1j * im(y)
    b = [bow(data[j][1])(sp) for j in (k - 3, k - 2, k - 1)]; pred = z0 + st * ((k - 2) * sp + b[0] - 3 * b[1] + 3 * b[2])
    return float(np.abs(pred - np.array(data[k][1])).max() / abs(st))


def period_forecast(k):
    """omega and theta = artanh(k) of solution k from the row 'tail 6' of ladder_law_forms_forecast_2_9.csv (fitted to solutions 2 to 9; LADDER_LAW.md, The forecasts and their scores)"""
    for r in csv.DictReader(open(os.path.join(ROOT, "solver/inner_conv/data/ladder_law_forms_forecast_2_9.csv"))):
        if int(r["solution"]) == k and r["form_and_free_constants_fitted_to_2_to_9"] == "tail 6": return float(r["omega"]), math.atanh(float(r["k"]))
    raise KeyError(k)


def train(data, ks):
    """per solution: c, ln K of the corrected condition A(lam) = K exp(c lam), first dot, mean step, and theta; all against u = 1/omega"""
    rows = []
    for j in ks:
        w, th, g = limit_pieces(j); d = list(data[j][1]); c, _, _ = fit_c(d, g); kap = np.array([A_of(z, w, g) * np.exp(-c * z) for z in d])
        rows.append((1 / w, c, math.log(np.abs(kap)).mean() if False else float(np.mean(np.log(np.abs(kap)))) + 1j * float(np.angle(kap.mean())), d[0], np.diff(d).mean(), th))
    return rows


def predict(rows, w, th, n, deg=2):
    """the chain of n dots for omega w and theta th from quadratic fits in 1/omega of the training rows; (dots, c, ln K)"""
    u = np.array([r[0] for r in rows]); ev = lambda col: complex(np.polyval(np.polyfit(u, np.array([r[col] for r in rows]).real, deg), 1 / w), np.polyval(np.polyfit(u, np.array([r[col] for r in rows]).imag, deg), 1 / w))
    c, lk, L1, st = ev(1), ev(2), ev(3), ev(4); _, _, g = pieces_at(w, th)[0], None, pieces_at(w, th)[2]
    f = lambda z: A_of(z, w, g) - np.exp(lk) * np.exp(c * z); dots = []; z = L1
    for m in range(n):
        z = newton(f, z if m == 0 else z + (dots[-1] - dots[-2] if m > 1 else st)); dots.append(z)
    return dots, c, lk, ev(5)


def forecast_cmd():
    bad = 0; data = chains(); tol = 0.06; out = []
    c0, c1, l0, l1 = 1.9 - 0.6j, 0.5 + 0.2j, -1.0 + 1.9j, 2.0 - 1.0j; pl = {}
    for j in range(7, 12):
        w, th, g = limit_pieces(j); cj = c0 + c1 / w; lj = l0 + l1 / w; cj = cj * (1.05 if (MUT == "plant" and j == 11) else 1)
        pl[j] = (w, [newton(lambda z: A_of(z, w, g) - np.exp(lj + cj * z), z) for z in data[j][1]])
    w, th = E.L.STATES[11]; got, cc, lk, _ = predict(train(pl, range(7, 11)), w, th, 10); e = float(np.abs(np.array(got) - np.array(pl[11][1])).max() / abs(np.diff(pl[11][1]).mean()))
    bad += say(e < 1e-4, f"plant: chains from roots of A(lam) = exp(ln K + c lam), c and ln K linear in 1/omega, solutions 7 to 10 train and 11 is predicted within {e:.1e} of a step (bar 1e-4); c back {cc:.4f} against {c0 + c1 / w:.4f}")
    retro = []
    print("retro: solutions 9, 10, 11 from the four before (omega and theta of the target as solved), worst dot off in % of a step; the rival is the bend rule of plot_chain_forecast.py")
    for k in (9, 10, 11):
        w, th = E.L.STATES[k]; rows = train(data, range(k - 4, k)); dots, c, lk, _ = predict(rows, w, th, k - 1); st = abs(np.diff(data[k][1]).mean())
        e = np.abs(np.array(dots) - np.array(data[k][1])) / st; rival = bend_rule_miss(data, k)
        retro.append([k, f"{100 * float(np.nanmax(e)):.3f}", f"{100 * rival:.3f}"])
        bad += say(np.all(np.isfinite(e)) and e.max() < tol, f"solution {k}: rule A worst dot off by {100 * np.nanmax(e):.2f}% of a step (bar {100 * tol:.0f}%); the bend rule {100 * rival:.2f}%")
    print("forecast: solutions 12, 15, 20 with omega and theta from the period forecast of LADDER_LAW.md (ladder_law_forms_forecast_2_9.csv, tail 6), training on solutions 8 to 11")
    rows = train(data, range(8, 12))
    for k in (12, 15, 20):
        for tag, (w, th) in (("period forecast", period_forecast(k)), ("solved omega and theta", E.L.STATES[k])):
            dots, c, lk, _ = predict(rows, w, th, k - 1); ok = all(np.isfinite(z) for z in dots)
            print(f"  solution {k} ({tag}): omega {w:.6f}, theta {th:.5f}; c {c:.3f}; first {dots[0]:.4f}, last {dots[-1]:.4f}, mean step {np.diff(dots).mean():.4f}")
            for m, z in enumerate(dots, 1): out.append([k, m, f"{z.real:.5f}", f"{z.imag:.5f}", tag, f"{w:.6f}", f"{th:.5f}"])
            bad += say(ok, f"solution {k} ({tag}): {k - 1} roots found")
    a12 = [complex(float(r["rate_re"]), float(r["rate_im"])) for r in csv.DictReader(open(os.path.join(HERE, "chain_forecast_12.csv")))]
    p12 = [complex(float(r[2]), float(r[3])) for r in out if r[0] == 12 and r[4] == "period forecast"]; d12 = np.abs(np.array(a12) - np.array(p12)) / abs(np.diff(a12).mean()) * 100
    print(f"solution 12: rule A against chain_forecast_12.csv (the bend rule): {d12.min():.1f} to {d12.max():.1f}% of a step"); retro.append(["12 against chain_forecast_12.csv", f"{d12.max():.3f}", f"{d12.min():.3f}"])
    if "retro" in KW:
        with open(KW["retro"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "rule_A_worst_percent_of_step", "bend_rule_worst_percent_of_step (for row 12: smallest difference)"]] + retro)
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "pair", "rate_re", "rate_im", "omega_from", "omega", "theta"]] + out)
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def svg_cmd():
    """chain_bend_delay.svg: T between neighboring dots of solutions 7 to 11, the limit's T from the limit curve (nothing fitted) and the same with one fitted constant"""
    sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]; import data_graphs as G
    data = chains(); svg = G.Svg(860); mids = {}
    for k in range(7, 12):
        d = list(data[k][1]); w, th, g = limit_pieces(k); c, _, _ = fit_c(d, g); m = [(a + b) / 2 for a, b in zip(d[:-1], d[1:])]
        mids[k] = (m, np.array([2j * math.pi / (b - a) for a, b in zip(d[:-1], d[1:])]), np.array([-dlnA(z, g) + math.log(w / 2) - 1j * math.pi / 2 for z in m]), np.array([-dlnA(z, g) + c for z in m]))
    y0 = G.caption(svg, 16, 26, "The delay along each chain, measured and derived", "T = 2 pi i over the step between neighboring dots, against the place along the chain (Im of the rate).") + 14; yt = y0
    for part, (lo, hi), name in ((np.real, (2.5, 5.0), "Re T"), (np.imag, (1.2, 3.2), "Im T")):
        xm, ym = G.axes(svg, 66, yt, 640, 200, (1, 11), (lo, hi), "Im of the rate", name, xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        for c_, k in enumerate(range(7, 12)):
            m, Tm, Tl, Tc = mids[k]; x = [z.imag for z in m]
            svg.add(f'<polyline points="{" ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in zip(x, part(Tm)))}" fill="none" stroke="{G.SERIES[c_]}" stroke-width="2.5"/>')
            if k in (7, 11):
                for T_, dash in ((Tl, "6 4"), (Tc, "2 3")): svg.add(f'<polyline points="{" ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in zip(x, part(T_)))}" fill="none" stroke="{G.SERIES[c_]}" stroke-width="1.8" stroke-dasharray="{dash}"/>')
        yt += 200 + 70
    for c_, k in enumerate(range(7, 12)):
        svg.line(726, y0 + 30 + 22 * c_, 746, y0 + 30 + 22 * c_, G.SERIES[c_], 3); svg.text(754, y0 + 34 + 22 * c_, f"solution {k}", size=12)
    svg.text(726, y0 + 160, "dashed: the limit,", size=11); svg.text(726, y0 + 174, "nothing fitted", size=11); svg.text(726, y0 + 192, "dotted: its integral with", size=11); svg.text(726, y0 + 206, "one constant fitted", size=11)
    h = G.footnote(svg, ["Infinite D; solver/newmath/chain_bend.py; solutions 7 and 11 shown for the derived curves"], None, [], yt, "https://github.com/nmoinvaz/choptuik-large-d")
    out = KW.get("svg", os.path.join(HERE, "chain_bend_delay.svg")); open(out, "w").write(svg.finish(h)); print("wrote", out); return 0


def check_cmd():
    """every command at its plain setting (exit 0 wanted) and with each of its --mutate= settings (exit 1 wanted)"""
    import subprocess
    plan = {"delay": ("line", "shift", "shuffle"), "curve": ("swap",), "ends": ("tilt",), "derive": ("row", "planted"), "forecast": ("plant",)}; bad = 0
    for cmd, muts in plan.items():
        for m in ("",) + muts:
            r = subprocess.run([sys.executable, os.path.abspath(__file__), cmd] + ([f"--mutate={m}"] if m else []), capture_output=True, text=True); want = 1 if m else 0
            bad += say(r.returncode == want, f"{cmd}{' --mutate=' + m if m else ''}: exit {r.returncode}, wanted {want}")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


if __name__ == "__main__":
    fs = {"delay": delay_cmd, "curve": curve_cmd, "ends": ends_cmd, "derive": derive_cmd, "forecast": forecast_cmd, "check": check_cmd, "svg": svg_cmd}; a = [x for x in sys.argv[1:] if not x.startswith("--")]; bad = sum(int(fs[x]()) for x in (a or ["delay"])); sys.exit(bool(bad))
