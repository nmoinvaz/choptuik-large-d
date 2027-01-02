#!/usr/bin/env python3
"""The center's reversal as a problem of its own, and what fixes the period (notes/CENTER_FLIP.md, #1326).

At the center T is the proper time left, F = sqrt2 dphi/dln T, omega = |sqrt2 dphi/dT|, r_c = 1/omega the core's size, beta = -dr_c/dT the rate at which
it shrinks (1/beta is the momentary rate of the self-similar core), b = artanh beta, sigma = int omega dT. n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s,
h half the period. The equations are in center_flow.py.

Run from the repository's root as `python3 solver/newmath/center_flip.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  exact   [--mutate=rate]             the core's tail on the exact reversal at the core rate s: closed form, reflected whole, nothing transmitted
  core    [--mutate=dimension]        the uniform collapse and self-similar cores keep F, and the error falls with the points
  repeat  DIR [--mutate=kick|dimension]  a solved state's data on one ray, evolved in proper time: after half a period F repeats with the other sign
  bounce  [--mutate=rate]             the isolated reversal: a self-similar core meets the exact reversal and leaves at the rate at which it came;
                                      K s of the symmetric one (rate s) against the solved solutions'
  speed   DIR [--mutate=boost]        b after and before a reversal for each solution, and T/r_c after it from an evenly growing b
  rays    DIR [--mutate=slope]        three numbers per ray: rms against the solved field, and the place of the next reversal from straight lines
  numbers DIR                         one solved ray kept by m numbers only and evolved through the reversal. Exits 0 when m = 4 bounces and m = 24 does not
  flow    DIR [--mutate=dimension]    the flow of one function: mismatch of the stored states, period by Newton, growing rates against rt_modes.csv
  push    DIR [--mutate=place]        the push mu that a half period h asks for, next to the solved ones; --walk=K,H,STEP follows it from solution K to h = H
  cone    DIR [--mutate=order]        how ingoing rays separate at the light cone, and how much more a sharper push there moves h, against the exact exponents
  sharp   DIR [--mutate=order]        solution 3 at a half period 0.02 too long, held by one push that is ever sharper at the light cone
  plot    [--check]                   center_flip.svg from center_flip.csv

DIR holds the raw folders that reversal_core.py lists. The rows go to center_flip.csv. Float64; numpy, scipy, sympy (exact) and the packages of
the state readers. On one core `flow` takes some minutes, the others about a minute each."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV, SVG = (os.path.join(HERE, f) for f in ("center_flip.csv", "center_flip.svg"))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
FIELDS = ["table", "D", "solution", "at", "name", "value"]
TABLES = ("repeat", "curve", "bounce", "speed", "rays", "ray", "numbers", "flow", "push", "cone", "sharp")
QUIET, LOWD, S4LOW, LOW4, LOW5 = "I1326-quiet-mm5/", "I1326-lowd-mm5/rt/rtwalk/", "I1326-s4low-win2/walk/", "I1326-low4-mm5/s4walk/", "I1326-low5-mm5/"
STATES = {(1, 4.0): QUIET + "s1_D4_M48.rts", (2, 4.0): QUIET + "s2_D4_M96.rts", (3, 4.0): QUIET + "s3_D4_M128.rts", (4, 4.0): QUIET + "s4_D4_M192.rts",
          (2, 5.0): "I1326-whole-d-dh170/at/s2_D5_M96.rts", (3, 3.5): LOWD + "M192_oldnodes/3.5.rts", (4, 3.5): S4LOW + "nodes160/3.5.rts", (3, 5.0): LOWD + "s3/M96/5.rts", (4, 5.0): LOW4 + "M128/5.rts",
          (3, 6.0): LOWD + "s3/M96/6.rts", (4, 6.0): LOW4 + "M128/6.rts", (5, 6.0): LOW5 + "two128/6.a.rts"}
KNOWN = {3.2: 1.0433, 3.5: 1.0920, 4.0: 1.1477, 5.0: 1.2135, 6.0: 1.2543, 7.0: 1.2815, 10.0: 1.3391}   # K sqrt(D-1) of the highest solution at each D, CENTER_POLE.md section 4


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def rows_of(table):
    return [r for r in csv.DictReader(open(CSV)) if r["table"] == table]


def save(table, rows):
    if MUT:
        return
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] != table] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old + [dict(zip(FIELDS, (table,) + r)) for r in rows], key=lambda r: TABLES.index(r["table"])))


def solution(directory, key, D=None, **kw):
    from center_flow import Solution
    path = os.path.join(directory, STATES[key])
    if not os.path.exists(path):
        sys.exit(f"{path} is missing: see the commands in reversal_core.py")
    return Solution(os.path.abspath(path), D, **kw)


# the pieces of the isolated reversal

def core_table(n, rate, top):
    """the self-similar core on a ray (REVERSAL_CORE.md section 1), scaled to omega = 1 at the center: spline of q_v against ln r"""
    from scipy.integrate import solve_ivp
    from scipy.interpolate import make_interp_spline

    def f(_, Y):
        q1, q2, _ = Y
        y = rate * (q1 + q2) - q1 * q2
        b, c = (rate - q1) / (q2 - q1), y + n / 2 - 1
        return [b * (n / 2 * q2 + c * q1), -(1 - b) * (n / 2 * q1 + c * q2), -b]

    x, shift = 1e-9, math.log(rate)
    end = lambda _, Y: Y[2] - (top + 0.2 - shift)            # noqa: E731
    end.terminal = True
    sol = solve_ivp(f, (2 * x, 900.0 if rate > 1 else 8.0), [rate * x, -rate * x, math.log(x)], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True, events=end)
    Y = sol.sol(np.r_[np.geomspace(sol.t[0], 0.05, 2500)[:-1], np.linspace(0.05, sol.t[-1], 6000)])
    sp, last = make_interp_spline(Y[2] + shift, Y[1], k=5), Y[2][-1] + shift
    return lambda v: np.where(v < -16, -np.exp(np.minimum(v, -16)), sp(np.clip(v, -17, last)))


def reversal_q(n, x):
    """q_v along an outgoing ray through the exact reversal, zero at x = ln r = 0"""
    s = math.sqrt(n + 1)

    def g(c):
        return (np.logaddexp(c, -c) - math.log(2) + s * c) / n

    y = np.asarray(x, float) + g(-math.atanh(1 / s))
    c = np.where(y > 0, y * n / (s + 1), y * n / (s - 1))
    for _ in range(80):
        c = c - (g(c) - y) * n / (np.tanh(c) + s)
    T = np.tanh(c)
    return (1 + s * T) / (s + T)


def from_q(n, q, top, center=0.0):
    """H(r) of the field whose q_v is q(ln r), with q_v = -r at the center"""
    from center_flow import bary, cheb, integral
    z, w, D = cheb(24)
    I, a = integral(D), math.log(1e-8)
    e = np.r_[np.linspace(a, -3.0, 16), np.arange(-2.8, top, 0.2)[:-1], top]
    P, phi = [], center - 1e-8 / math.sqrt(2)
    for x0, x1 in zip(e[:-1], e[1:]):
        v = q(x0 + (x1 - x0) * (z + 1) / 2)
        p = phi + I @ v * (x1 - x0) / 2 / math.sqrt(2)
        phi = p[-1]
        P.append(p + 2 / n * v / math.sqrt(2))

    def H(r):
        out = np.empty(len(r))
        for i, v in enumerate(r):
            if v <= 1e-8:
                out[i] = center - v * (1 + 2 / n) / math.sqrt(2)
                continue
            j = min(len(P) - 1, max(0, int(np.searchsorted(e, math.log(v))) - 1))
            out[i] = bary(2 * (math.log(v) - e[j]) / (e[j + 1] - e[j]) - 1, z, w, P[j])
        return out
    return H, math.exp(top)


def center_curve(rec):
    """x = (u - u_f) omega_before, omega/omega_before and beta through the first reversal of a record"""
    from scipy.interpolate import make_interp_spline
    from scipy.optimize import brentq
    a = np.array(rec)
    u, i = np.unique(a[:, 0], return_index=True)
    w = a[i, 1]
    k = np.where((w[:-1] > 0) & (w[1:] <= 0))[0]
    if not len(k):
        return None
    top = w[:k[0] + 1].max()
    sp = make_interp_spline((u - u[k[0]]) * top, w / top, k=5)
    x0 = brentq(sp, 0, (u[k[0] + 1] - u[k[0]]) * top)
    d = sp.derivative()
    return dict(w=lambda x: sp(np.asarray(x) + x0), beta=lambda x: d(np.asarray(x) + x0) / sp(np.asarray(x) + x0)**2 * np.sign(sp(np.asarray(x) + x0)),
                first=(u[0] - u[k[0]]) * top - x0, last=(u[-1] - u[k[0]]) * top - x0, u=u[k[0]] + x0 / top, top=top)


def nearest_pole(f, X=1.5, tol=1e-7):
    """nearest pole of f(x) in the upper half plane and its residue, by the AAA algorithm (Nakatsukasa, Sete and Trefethen 2018) on |x| < X"""
    import scipy.linalg as sl
    z = (X * np.cos(np.pi * (np.arange(49)[::-1] + 0.5) / 49)).astype(complex)
    v = f(z.real).astype(complex)
    keep, zz, vv, r = np.arange(len(z)), [], [], np.full(len(z), v.mean())
    while len(zz) < 24:
        j = np.argmax(abs(v - r))
        zz.append(z[j])
        vv.append(v[j])
        keep = keep[keep != j]
        C = 1 / (z[keep, None] - np.array(zz))
        w = np.linalg.svd((v[keep, None] - np.array(vv)) * C, full_matrices=False)[2][-1].conj()
        r = v.copy()
        r[keep] = (C @ (w * np.array(vv))) / (C @ w)
        if abs(v - r).max() < tol * abs(v).max():
            break
    m, zz, vv = len(zz), np.array(zz), np.array(vv)
    E, B = np.zeros((m + 1, m + 1), complex), np.eye(m + 1)
    E[0, 1:], E[1:, 0], E[1:, 1:], B[0, 0] = w, 1, np.diag(zz), 0
    p = sl.eigvals(E, B)
    p = p[np.isfinite(p) & (abs(p) < 1e3)]
    ring = 1e-6 * np.exp(0.5j * np.pi * np.arange(4))
    best = [(q, np.mean([(w * vv / (q + a - zz)).sum() / (w / (q + a - zz)).sum() * a for a in ring])) for q in p if q.imag > 0.05]
    return min((b for b in best if abs(b[1]) > 0.1), key=lambda b: abs(b[0]))


def isolated(n, rate, L, more=8.0, N=20, rtol=1e-12):
    """a self-similar core of the given rate (size 1) meets the exact reversal that starts at ln r = L"""
    from center_flow import Evolution
    q = core_table(n, rate, L + 2)
    H, R = from_q(n, lambda x: q(x) + 1 + reversal_q(n, x - L), L + 2.0)
    e = Evolution(n, H, R, N=N, rtol=rtol)
    end = e.through(more)
    return center_curve(e.rec), end


# commands

def exact():
    import sympy as sp
    x = sp.Symbol("x", real=True)
    A = sp.atan(sp.sinh(x))
    u = sp.sqrt(sp.cosh(x)) * (1 + sp.sinh(x) * A)
    k = sp.Rational(3, 5) if MUT == "rate" else sp.Rational(1, 2)
    V = 1 / (4 * sp.cosh(x)**2) - 2 * sp.diff(sp.log(u), x, 2)
    f = sp.sqrt(sp.cosh(x)) * (sp.cosh(x) * A + sp.tanh(x)) / (1 + sp.sinh(x) * A)
    rest = sp.lambdify(x, sp.diff(f, x, 2) - (k**2 + V) * f, "mpmath")
    import mpmath as mp
    mp.mp.dps = 30
    miss = max(abs(rest(mp.mpf(v))) for v in ("0.1", "0.7", "1.9", "3.3"))
    ok = verdict(miss < 1e-20, f"f = sqrt(cosh) (cosh A + tanh)/(1 + sinh A), A = arctan sinh, solves f'' = (1/4 + V) f: largest rest {mp.nstr(miss, 3)} at four points")
    F = sp.lambdify(x, f / sp.sqrt(sp.cosh(x)), "mpmath")
    ok &= verdict(abs(F(mp.mpf(1.3)) + F(mp.mpf(-1.3))) < 1e-25 and abs(F(mp.mpf(60)) - 1) < 1e-20, "f/sqrt(cosh) is odd and runs from -1 to 1: the tail leaves as it came")
    T = lambda q: mp.gamma(1 + q) * mp.gamma(q) * mp.rgamma(q + 0.5)**2 * (1.5 - q) / (1.5 + q)   # noqa: E731
    q = -mp.mpf(k.p) / k.q
    ok &= verdict(abs(T(q)) < 1e-25 and abs(abs(1 / mp.sin(mp.pi * q)) - 1) < 1e-25, f"transmitted {mp.nstr(T(q), 3)}, reflected in time {mp.nstr(abs(1 / mp.sin(mp.pi * q)), 6)}")
    n, g, v = sp.symbols("n g v")
    s = sp.sqrt(n + 1)
    # a core at rest in the reversal's frame: time exponent -1/2; its rate there is coth(w0/2) = s
    ok &= verdict(sp.simplify(((s + 1) / (s - 1) + 1) / ((s + 1) / (s - 1) - 1) - s) == 0, "coth(w0/2) = sqrt(D - 1)")
    return 0 if ok else 1


def core():
    from center_flow import Evolution
    ok = True
    for D, rate in ((4.0, None), (4.0, 1.5), (3.5, 1.3), (6.0, 1.3)):
        n = D - 2
        k = 1 / math.sqrt(n + 1) if rate is None else rate
        top = -1.24 if rate is None else 1.5                       # the uniform collapse has no ray that reaches farther
        q = core_table(n, k, top)
        H, R = from_q(n, q, top)
        miss = {}
        for N in (12, 20):
            e = Evolution(n + (0.05 if MUT == "dimension" else 0), H, R, N=N, rtol=1e-12)
            e.run(k * (1 - math.exp(-2.0)))                   # the core has omega = 1 at T = k
            a = np.array(e.rec)
            miss[N] = abs(a[:, 1] * (k - a[:, 0]) - k).max()
        ok &= verdict(miss[20] < 1e-6, f"D {D:g} rate {k:.4f}: F over two units of ln T within {miss[20]:.1e} with 20 points per domain, {miss[12]:.1e} with 12")
    return 0 if ok else 1


def repeat(directory):
    from center_flow import Evolution
    rows, ok = [], True
    for key, bar in (((2, 4.0), 1e-4), ((3, 4.0), 2e-3)):
        o = solution(directory, key, pieces=4)
        t = 2 * np.pi * np.arange(-4096, 8192) / 4096
        lT, F = np.log(o.T(t)), o.F(t)
        i = np.where((F[:-1] * F[1:] < 0) & (t[:-1] >= 0))[0][0]
        Tf = lT[i] + (lT[i + 1] - lT[i]) * F[i] / (F[i] - F[i + 1])
        t0 = np.interp(-(Tf + o.h / 2), -lT, t)
        H, lnR = o.ray(t0)
        T0, sg = o.T(t0)[0], np.sign(o.F(t0)[0])
        R = math.exp(lnR) / T0 * 0.97
        kick = 0.002 if MUT == "kick" else 0.0
        e = Evolution(o.n + (0.01 if MUT == "dimension" else 0), lambda r: sg * H(r * T0 / math.exp(lnR)) + kick * r, R, N=24, rtol=1e-13)
        e.run(1 - math.exp(-o.h))
        a = np.array(e.rec)
        lu = np.log(1 - a[:, 0])
        Fe = a[:, 1] * (1 - a[:, 0])
        Fs = sg * np.array([o.F(np.interp(-(v + math.log(T0)), -lT, t))[0] for v in lu])
        to = lu + math.log(T0) - Tf
        parts = [abs(Fe - Fs)[m].max() if m.any() else 9 for m in (to > 0.5, to > -0.5, to > -o.h / 2 + 0.05)]
        ok &= verdict(parts[2] < bar and parts[0] < bar / 10, f"solution {key[0]} D {key[1]:g}: F of the evolved ray against the state's, largest miss {parts[0]:.1e} until 0.5 before the reversal, "
                      f"{parts[1]:.1e} through it, {parts[2]:.1e} over half a period")
        rows += [(key[1], key[0], "", nm, f"{v:.2e}") for nm, v in zip(("before", "through", "half_period"), parts)]
    save("repeat", rows)
    return 0 if ok else 1


def bounce():
    rows, ok = [], True
    for D, rate, L in ((4.0, 1.2, 0.7), (4.0, 1.5, 1.4), (4.0, 0, 1.15), (5.0, 1.5, 1.1), (5.0, 0, 1.7), (5.0, 0, 2.2), (6.0, 0, 2.2), (7.0, 0, 2.2), (10.0, 0, 2.0)):
        n, s = D - 2, math.sqrt(D - 1)
        k = rate or (1.35 if MUT == "rate" else s)
        c, end = isolated(n, k, L)
        p, res = nearest_pole(c["w"])
        x = np.linspace(0.15, 1.6, 300)
        after, before = -c["w"](x).min(), c["w"](-x).max()
        K, late = abs(p.imag) * math.sqrt(after * before) * s, min(5.0 if D < 9 else 2.5, c["last"] * 0.97)
        out = -float(c["beta"](late))
        rows += [(D, "", f"{k:.4f}/{L:g}", nm, f"{v:.5f}") for nm, v in (("beta_in", 1 / k), ("beta_out", out), ("at_x", late), ("K_s", K), ("after_over_before", after / before), ("pole_im", p.imag), ("pole_re", p.real), ("strength_s", abs(res) * s))]
        good = abs(abs(res) * s - 1) < 0.03
        if rate:
            good &= late < 3 or abs(out - 1 / k) < 0.08
        elif L > 0.55:
            good &= abs(K / KNOWN[D] - 1) < 0.05
        ok &= verdict(good, f"D {D:g} core rate {k:.3f} L {L:g}: beta in {1 / k:.3f}, out {out:.3f} at x = {late:.1f}; K s {K:.4f}" + (f" (solved solutions {KNOWN[D]})" if not rate else "")
                      + f", largest rate after/before {after / before:.4f}, pole {p.real:+.3f}{p.imag:+.4f}i, strength x s {abs(res) * s:.3f}")
        if D == 4.0 and rate == 1.2:
            v = np.linspace(-6, min(6, c["last"]), 121)
            rows += [(D, "", f"{a:.3f}", "bounce", f"{b:.5f}") for a, b in zip(v, c["w"](v))]
    for D, Ls in ((3.2, (0.5, 0.7)), (3.5, (0.7, 0.9)), (4.0, (0.9, 1.15)), (5.0, (1.7, 2.2))):
        # the runs are not yet symmetric in time; their K goes linearly with after/before, and is taken to after/before = 1
        s, pts = math.sqrt(D - 1), []
        for L in Ls:
            c, _ = isolated(D - 2, 1.35 if MUT == "rate" else s, L)
            p, _ = nearest_pole(c["w"])
            x = np.linspace(0.15, 1.6, 300)
            after, before = -c["w"](x).min(), c["w"](-x).max()
            pts.append((after / before, abs(p.imag) * math.sqrt(after * before) * s))
        (r1, K1), (r2, K2) = pts
        K = K2 + (1 - r2) * (K2 - K1) / (r2 - r1)
        rows += [(D, "", "symmetric", "K_s", f"{K:.4f}")]
        ok &= verdict(abs(K / KNOWN[D] - 1) < 0.03, f"D {D:g} core rate {s:.3f}: K s {K1:.4f}, {K2:.4f} at after/before {r1:.3f}, {r2:.3f}; taken to 1: {K:.4f} (solved solutions {KNOWN[D]})")
    save("bounce", rows)
    return 0 if ok else 1


def orbit_ratio(b0, b1, S):
    """int exp(-int tanh b) dsigma over a rest of length S while b grows evenly from b0 to b1: T/r_c at its start"""
    a, s = (b1 - b0) / S, np.linspace(0, S, 20001)
    f = (math.cosh(b0) / np.cosh(b0 + a * s))**(1 / a)
    return float(np.sum(f[1:] + f[:-1]) / 2 * s[1])


def speed(directory):
    import reversal_core as rc
    rows, ok, seen = [], True, {}
    for key in STATES:
        rc.STATES[key] = STATES[key]
        S = rc.State(directory, key)
        L = np.linspace(0, S.h, 40001)
        F = S.up * S.rate(S.flip - L)
        beta = (1 + np.gradient(F, L) / F) / F
        sigma = np.r_[0, np.cumsum((F[1:] + F[:-1]) / 2) * L[1]]
        m = (L > 0.2) & (L < 1.0)
        i = np.where(m)[0][np.argmin(beta[m])]
        j = np.where((L > S.h / 2) & (L < S.h - 0.25))[0]
        hi, b0 = math.atanh(beta[j].max()), math.atanh(beta[i])
        w0 = 2 * math.atanh(1 / math.sqrt(S.n if MUT == "boost" else S.n + 1))
        rest = sigma[-1] - sigma[i]
        model = orbit_ratio(b0, b0 + w0, rest)
        seen.setdefault(key[1], []).append((key[0], b0, hi, F[i], model))
        rows += [(key[1], key[0], "", nm, f"{v:.4f}") for nm, v in (("h", S.h), ("b_after", b0), ("b_before", hi), ("w0", w0), ("sigma", rest), ("T_over_r", F[i]), ("T_over_r_even", model))]
        print(f"solution {key[0]} D {key[1]:g}: b after a reversal {b0:+.3f}, before the next {hi:.3f}, w0 {w0:.3f}; T/r_c after {F[i]:.3f}, with b growing evenly by w0 {model:.3f}")
        if key == (3, 4.0):
            v = np.r_[np.linspace(-1.6, -0.02, 160), np.linspace(-0.02, 2.5, 200)]
            T = np.exp(-v)                                  # in units of the time left at the reversal
            w = S.up * S.rate(S.flip - v) / T
            top = -w[v < 0].min()
            rows += [(4.0, 3, f"{(1 - t) * top:.3f}", "solved", f"{-y / top:.5f}") for t, y in zip(T, w) if (1 - t) * top > -6]
    for D, q in seen.items():
        q = [v for v in q if v[0] > 1]
        ok &= verdict(max(v[1] for v in q) - min(v[1] for v in q) < 0.05 and max(abs(v[4] / v[3] - 1) for v in q if v[0] > 2) < 0.12, f"D {D:g}: b after a reversal the same for solutions {[v[0] for v in q]} within 0.05, T/r_c within 12 % from solution 3 on")
    save("speed", rows)
    return 0 if ok else 1


class Ray:
    """q_v on a ray, x = ln X: core of rapidity b and size e^-lw, exact reversal at L; then shapes that vanish like r^2 at the center"""
    RAPIDITY, X = np.r_[np.linspace(0.02, 0.5, 13), np.linspace(0.56, 2.2, 28)], np.linspace(-7, 9, 801)

    def __init__(s, n):
        from scipy.interpolate import RectBivariateSpline, make_interp_spline
        s.n = n
        s.core = RectBivariateSpline(s.RAPIDITY, s.X, [core_table(n, 1 / math.tanh(b), 9.0)(s.X) for b in s.RAPIDITY])
        x = np.linspace(-9, 9, 3601)
        s.turn = make_interp_spline(x, reversal_q(n, x), k=5)

    def __call__(s, th, x):
        lw, b, L = th[:3]
        y = np.clip(x + lw, -40, 9)
        q = np.where(y < -7, -np.exp(y), s.core.ev(np.clip(b, 0.02, 2.2), np.maximum(y, -7))) + 1 + s.turn(np.clip(x - L, -9, 9))
        if len(th) > 3:
            r = np.exp(np.clip(x + lw, -40, 40))
            z = 2 * np.log1p(r) / math.log1p(math.exp(lw)) - 1
            q = q + np.polynomial.chebyshev.chebvander(z, len(th) - 4) @ th[3:] * (r / (1 + r))**2
        return q

    def fit(s, o, clock, shapes=0):
        """best numbers for the solved ray at this clock after the reversal, and the rms miss of q_v"""
        from scipy.optimize import least_squares
        f, H = o.at(o.reversal + clock)
        H = -H * o.sign
        lw = math.log(-(f.g.slope[0] @ H) * math.sqrt(2))
        x = np.linspace(-lw - 3, 0, 110)
        q = f.g.matrix(np.exp(x)) @ f.g.q_v(H)
        best = None
        for b in (0.2, 0.6, 1.1):
            for L in (-3.0, -1.0, 0.0, 1.0):
                r = least_squares(lambda v: s(v, x) - q, [lw, b, L], bounds=([-1, 0.02, -9], [9, 2.2, 5]))
                best = r if best is None or r.cost < best.cost else best
        if shapes:
            best = least_squares(lambda v: s(v, x) - q, np.r_[best.x, np.zeros(shapes)], bounds=(np.r_[-1, 0.02, -9, np.full(shapes, -9)], np.r_[9, 2.2, 5, np.full(shapes, 9)]))
        far = x > -lw - 2
        return best.x, float(np.sqrt(np.mean((s(best.x, x) - q)[far]**2))), x, q


def path(o, m=400):
    """the center over one period against the clock: ln T, beta, sigma, ln r_c"""
    from scipy.integrate import cumulative_simpson
    s = np.linspace(0, 2 * o.h, 2 * m + 1)
    w, rate = np.empty(len(s)), np.empty(len(s))
    for i, v in enumerate(s):
        f, H = o.at(v)
        w[i], rate[i] = o.omega(v) * math.exp(v), 2 * math.exp(-v) / f.g.terms(H)[2][-1]
    sg = np.r_[0, np.cumsum((abs(w * rate)[1:] + abs(w * rate)[:-1]) / 2 * np.diff(s))]
    u = np.r_[0, cumulative_simpson(rate, x=s)]
    return s, u, w, sg, -np.log(abs(w) + 1e-300)


def rays(directory):
    rows, ok, off = [], True, []
    for key in ((2, 4.0), (3, 4.0), (4, 4.0)):
        o = solution(directory, key, pieces=8 + 4 * (key[0] - 2))
        R, sl = Ray(o.n), math.sqrt(o.n + 1)
        if MUT == "slope":
            sl = 1 / sl
        s, _, _, sg, lr = path(o)
        end = o.reversal + o.h
        near = np.where((s > end - 0.8) & (s < end - 0.25))[0]
        j = near[np.argmin(lr[near])]
        for place in (0.2, 0.3, 0.4, 0.5, 0.6, 0.7):
            th, rms, x, q = R.fit(o, place * o.h)
            s0 = o.reversal + place * o.h
            line = ((np.interp(end, s, sg) - np.interp(s0, s, sg)) - (np.interp(s0, s, lr) - lr[j]) / sl) / (1 + 1 / sl)
            off.append(th[2] + th[0] - line)
            ok &= rms < 0.02 or key[0] == 2 or place > 0.6
            rows += [(4.0, key[0], f"{place:g}", nm, f"{v:.4f}") for nm, v in (("rms", rms), ("b", th[1]), ("place", th[2] + th[0]), ("place_less_lines", off[-1]))]
            print(f"solution {key[0]} D 4 at {place:g} of the rest: rms of q_v {rms:.4f}, b {th[1]:.3f}, reversal at ln(r/r_c) = {th[2] + th[0]:.3f}, less the straight-line place {off[-1]:+.3f}")
            if key[0] == 3 and place == 0.5:
                rows_ray = [(4.0, 3, f"{a:.3f}", nm, f"{v:.4f}") for nm, y in (("solved", q), ("three", R(th, x))) for a, v in zip(x, y)]
    save("ray", rows_ray)
    ok &= verdict(ok, "three numbers give q_v within an rms of 0.02 on the rays of solutions 3 and 4 up to 0.6 of the rest")
    ok &= verdict(max(off) - min(off) < 0.25, f"the place of the reversal follows from straight lines up to one constant: {min(off):.2f} to {max(off):.2f}")
    save("rays", rows)
    return 0 if ok else 1


def numbers(directory):
    from center_flow import Evolution
    o, rows, out = solution(directory, (3, 4.0)), [], {}
    R = Ray(o.n)
    for m in (0, 4, 8, 13, 17, 21):
        th, rms, _, _ = R.fit(o, 0.75 * o.h, m)
        H, top = from_q(o.n, lambda x: R(th, x - th[0]), th[0])
        e = Evolution(o.n, H, top, N=20)
        e.through(3.0)
        c = center_curve(e.rec)
        x = np.linspace(0.2, min(3.0, c["last"]), 200)
        at = min(1.0, 0.95 * c["last"])
        out[m] = float(-c["beta"](at)), float(-c["w"](x).min()), float(c["beta"](-1.5))
        rows += [(4.0, 3, m + 3, nm, f"{v:.4f}") for nm, v in zip(("rms", "beta_out", "after_over_before", "beta_in"), (rms,) + out[m])]
        print(f"{m + 3} numbers, rms {rms:.4f}: the core goes in at {out[m][2]:.2f}, comes out at {out[m][0]:.2f} one core time later (> 0: outward), largest rate after/before {out[m][1]:.2f}")
    save("numbers", rows)
    return 0 if verdict(out[0][0] > 0.5 and out[21][0] < 0.25, "with three numbers the center bounces, with 24 it stands still as in the solution") else 1


def flow(directory):
    rows, ok = [], True
    known = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "solver/rt/data/rt_modes.csv"))):
        if r["kind"] == "physical" and float(r["D"]) == 4 and float(r["lambda"]) > 0:
            known.setdefault(int(r["solution"]), {})[round(float(r["lambda"]), 3)] = float(r["lambda"])
    for k, S, N in ((2, 8, 18), (3, 12, 18), (4, 20, 18)):
        o = solution(directory, (k, 4.0), D=4.02 if MUT == "dimension" else None, pieces=S, N=N)
        rate, _, miss = o.rates()
        want = sorted(known.get(k, {}).values(), reverse=True)
        got = [float(v) for v in rate[:2 * k - 1]]
        rows += [(4.0, k, i + 1, "rate", f"{v:.5f}") for i, v in enumerate(got)] + [(4.0, k, "", "mismatch", f"{miss:.1e}")]
        text = f"solution {k}: largest mismatch of the stored state per piece {miss:.1e}; growing rates " + " ".join(f"{v:.4f}" for v in got)
        good = miss < 1e-6
        if want:
            off = max(abs(a - b) for a, b in zip(got, want))
            good &= off < 1e-3
            text += f", from rt_modes.csv within {off:.1e}"
        if k < 4:
            h, moved = o.h, o.newton(3)
            good &= abs(o.h - h) < 5e-6
            rows += [(4.0, k, "", "h", f"{o.h:.9f}"), (4.0, k, "", "h_less_stored", f"{o.h - h:.1e}")]
            text += f"; Newton h {o.h:.9f}, stored {h:.9f}, last step {moved[-1]:.0e}"
        ok &= verdict(good, text)
    save("flow", rows)
    return 0 if ok else 1


class Pushed:
    """half a period of given length h that starts at the center's reversal; its end repeats the start up to a push mu v there, v a bump of q_v of unit
    area at ln X = X0 with the width 0.3"""
    X0 = -0.6

    def __init__(p, o, S, N=16, rtol=1e-9):
        from center_flow import flow as flow_on
        p.n, p.h, p.S, p.N, p.rtol, p.mu, p.f, p.H = o.n, o.h, S, N, rtol, 0.0, [], []
        for j in range(S):
            f, H = o.at(o.reversal + j * o.h / S)
            g = flow_on(o.n, f.g.X1 if j == 0 else 0.45 * f.g.core(H), N=N)
            p.f.append(g)
            p.H.append(f.g.at(H, g.g.X) * o.sign)

    def shape(p):
        from scipy.special import erf
        u = (np.log(np.maximum(p.f[0].g.X, 1e-300)) - p.X0) / 0.3
        return (erf(u) + 1) / 2 / math.sqrt(2) + 2 / p.n * np.exp(-u * u) / (0.3 * math.sqrt(math.pi)) / math.sqrt(2)

    def matrix(p):
        """the closing matrix with mu as its last unknown, the residual, its size, and the change of the residual with h"""
        off = np.cumsum([0] + [f.M for f in p.f])
        T = off[-1]
        A, b, dh, v = np.zeros((T + 1, T + 1)), np.zeros(T + 1), np.zeros(T + 1), p.shape()
        for j, f in enumerate(p.f):
            k = (j + 1) % p.S
            to, sg = slice(off[k], off[k + 1]), 1 if k else -1
            _, st = f.evolve(p.H[j], p.h / p.S, p.rtol)
            H, Z = f.tangent(p.H[j], st)
            I = f.g.matrix(p.f[k].g.X)
            A[to, off[j]:off[j + 1]] += I @ Z
            A[to, to] -= sg * np.eye(p.f[k].M)
            b[to], dh[to] = sg * p.H[k] - I @ H, I @ f.rhs(H) / p.S
            if k == 0:
                b[to] += p.mu * v
                A[to, T] = -v
        c = p.f[0].g.slope[0] * p.f[0].g.X1 * 5
        A[T, :off[1]], b[T] = c, -c @ p.H[0]
        return A, b, T, dh

    def solve(p, steps=9, bar=3e-5):
        """Newton's method for the pieces and mu at fixed h; True when the last step is below the bar"""
        for _ in range(steps):
            A, b, T, _ = p.matrix()
            x = np.linalg.solve(A, b)
            size = abs(x[:T]).max()
            cut, at = min(1.0, 0.25 / size), 0
            for j, H in enumerate(p.H):
                p.H[j] = H + cut * x[at:at + len(H)]
                at += len(H)
            p.mu += cut * x[T]
            if size < bar:
                return True
            if size > 50:
                return False
        return False

    def copy(p):
        return p.h, p.mu, list(p.f), [H.copy() for H in p.H]


def follow(p, end, step, say=print, least=1.5e-3, most=0.07):
    """the push mu(h) from the solved period on, by a secant start and Newton's method"""
    from center_flow import flow as flow_on
    a, b, out = None, p.copy(), [(p.h, p.mu)]
    while (end - b[0]) * step > 0:
        w = step / (b[0] - a[0]) if a else 0.0
        p.h, p.f, p.H = b[0] + step, list(b[2]), [H.copy() for H in b[3]]
        p.mu = b[1] + (w * (b[1] - a[1]) if a else 0.0)
        if a:
            p.H = [H + w * (H - f.g.at(Ha, g.g.X)) for H, Ha, f, g in zip(b[3], a[3], a[2], b[2])]
        # the grid follows the core; near the reversal the core has no edge, and the neighbors' counts
        size = [f.g.core(H) for f, H in zip(p.f, p.H)]
        for j in range(p.S):
            x1 = 0.45 * min(size[j], 1.25 * min(size[j - 1], size[(j + 1) % p.S]))
            if abs(math.log(x1 / p.f[j].g.X1)) > 0.3:
                g = flow_on(p.n, x1, N=p.N)
                p.H[j], p.f[j] = p.f[j].g.at(p.H[j], g.g.X), g
        try:
            done = p.solve()
        except RuntimeError:
            done = False
        if not done:
            step /= 2
            if abs(step) < least:
                say(f"stops at h = {b[0]:.4f}")
                break
            continue
        a, b = b, p.copy()
        out.append((p.h, p.mu))
        say(f"h {p.h:.5f}  push {p.mu:+.4e}")
        step *= 1.3 if abs(step) < most else 1.0
    return out


def push(directory):
    if "walk" in KW:
        k, end, step = KW["walk"].split(",")
        o = solution(directory, (int(k), 4.0))
        p = Pushed(o, 20 if int(k) < 4 else 26)
        p.solve()
        got = follow(p, float(end), float(step), say=lambda t: print(t, flush=True))
        kept = [r for r in rows_of("push") if r["name"] == "slope" or not min(got)[0] - 1e-9 <= float(r["at"]) <= max(got)[0] + 1e-9]
        save("push", sorted([(float(r["D"]), r["solution"], r["at"], r["name"], r["value"]) for r in kept] + [(4.0, k, f"{h:.5f}", "mu", f"{m:.5e}") for h, m in got], key=lambda r: float(r[2] or 0)))
        return 0
    if MUT == "place":
        Pushed.X0 = -2.5
    stored, ok, rows, slopes = sorted((float(r["at"]), float(r["value"])) for r in rows_of("push") if r["name"] == "mu"), True, [], {}
    for k, S in ((2, 14), (3, 20)):
        o = solution(directory, (k, 4.0), pieces=max(8, 6 * k - 6))
        got = []
        for N in (16, 20):
            p = Pushed(o, S, N=N, rtol=1e-10)
            A, _, T, v = p.matrix()
            got.append(float(np.linalg.solve(A, -v)[T]))
        slopes[k] = got[1]
        ok &= verdict(abs(got[0] / got[1] - 1) < 0.1, f"solution {k}: the push per unit of h is {got[0]:+.3e} on 16 points per domain, {got[1]:+.3e} on 20")
        rows.append((4.0, k, "", "slope", f"{slopes[k]:.4e}"))
    for step in (0.01, -0.01):
        o = solution(directory, (3, 4.0))
        p = Pushed(o, 20)
        p.h += step
        ok &= verdict(p.solve(), f"solution 3, h {p.h:.6f}: push {p.mu:+.3e}, from the slope {slopes[3] * step:+.3e}")
        ok &= verdict(abs(p.mu / (slopes[3] * step) - 1) < 0.05 and abs(np.interp(p.h, *zip(*stored)) / p.mu - 1) < 0.05, "the slope and the stored curve agree with it")
    ok &= verdict(abs(slopes[3] / slopes[2]) < 0.1, "solution 3's period is held by a push more than 10 times smaller than solution 2's")
    kept = [(float(r["D"]), r["solution"], r["at"], r["name"], r["value"]) for r in rows_of("push") if r["name"] == "mu"]
    save("push", kept + rows)
    return 0 if ok else 1


def sharp(directory):
    o = solution(directory, (3, 4.0))
    w, rows, ok, got = 1.31550, [], True, []
    for p in 4 * np.exp(w * np.arange(3)):
        q = Pushed(o, 20, N=20, rtol=1e-10)
        q.shape = lambda p=p, q=q: q.f[0].g.X**p
        q.h += 0.02
        ok &= verdict(q.solve(steps=8, bar=1e-4), f"half period {q.h:.6f}: a field repeats with one push (r/R)^{p:.1f} of H of the size {q.mu:+.3e}")
        got.append(q.mu)
        rows.append((4.0, 3, f"{p:.3f}", "sharp", f"{q.mu:.4e}"))
    want = -math.exp(o.n * o.h / 2 - (2 if MUT == "order" else 1) * w)
    ok &= verdict(abs(got[1] / got[2] / want - 1) < 0.25, f"the last step makes the push {got[1] / got[2]:.1f} times smaller, expected {want:.1f} for small changes")
    save("sharp", rows)
    return 0 if ok else 1


def cone(directory):
    rows, ok = [], True
    for key in ((1, 4.0), (2, 4.0), (3, 4.0), (4, 4.0), (3, 3.5), (4, 3.5), (3, 5.0), (4, 5.0), (3, 6.0), (4, 6.0), (5, 6.0)):
        test = key in ((2, 4.0), (3, 4.0))
        if MUT and not test:
            continue
        o = solution(directory, key, pieces=8 if key[0] < 3 else 12 if key[0] == 3 else 20, N=24 if test else 18)
        n, m = o.n, 24 * o.S
        g2, y = [], []
        for j in range(m):
            f, H = o.at(j * o.h / m)
            _, G, Gb = f.g.terms(H)
            g2.append(2 * (f.g.P @ f.rhs(H))[-1]**2)        # g^2 on the cone, from the field's change along it
            y.append((n - 1) * (G[-1] / Gb[-1] - 1))
        w, apart = o.h * (1 - np.mean(g2)), o.h * (1 - np.mean(y))
        order = n * o.h / (2 * w)
        rows += [(key[1], key[0], "", nm, f"{v:.5f}") for nm, v in (("w", w), ("separation", apart), ("order", order))]
        text, good = "", abs(apart / w - 1) < 2e-4
        if test:
            # dh for a unit push (r/R)^p of H at the end of each piece
            off = np.cumsum([0] + [f.M for f in o.f])
            T, p = off[-1], 4 * np.exp(w * np.arange(3))
            A, B = np.zeros((T + 1, T + 1)), np.zeros((T + 1, 3 * o.S))
            for j, (_, Z, v) in enumerate(o.linear()):
                k = (j + 1) % o.S
                to = slice(off[k], off[k + 1])
                A[to, off[j]:off[j + 1]] += Z
                A[to, to] -= (1 if k else -1) * np.eye(o.f[k].M)
                A[to, T] = v
                B[to, 3 * j:3 * j + 3] = o.f[k].g.X[:, None]**p
            A[T, :off[1]] = o.f[0].rhs(o.H[0]) * np.gradient(np.log(o.f[0].g.X + 0.02))
            R = np.linalg.solve(A, B)[T].reshape(o.S, 3)
            got = [float(R[:, i] @ R[:, i + 1] / (R[:, i] @ R[:, i])) for i in range(2)]
            want = -math.exp(n * o.h / 2 - (2 if MUT == "order" else 1) * w)
            good &= abs(got[1] / want - 1) < 0.1
            text = f"; a push (r/R)^p moves h {got[1]:.2f} times as much when p grows from {p[1]:.1f} to {p[2]:.1f} ({got[0]:.2f} from {p[0]:.0f} to {p[1]:.1f}), expected {want:.2f}"
            rows += [(key[1], key[0], "", nm, f"{v:.4f}") for nm, v in (("sharper", got[1]), ("sharper_expected", want))]
            rows += [(key[1], key[0], f"{(j + 1) * o.h / o.S:.4f}", f"response_{q:.3f}", f"{R[j, i]:.5e}") for j in range(o.S) for i, q in enumerate(p)]
        ok &= verdict(good, f"solution {key[0]} D {key[1]:g}: w {w:.5f}, rays near the cone separate by exp({apart:.5f}); n h/(2 w) = {order:.3f}{text}")
    save("cone", rows)
    return 0 if ok else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    color, svg = ramp([1, 2, 3, 4, 5]), Svg(1000)
    alone, solved = INK_SOFT, color[3]
    top = caption(svg, 16, 26, "The center's reversal by itself is a bounce. In the solutions a small field around the core leaves it standing",
                  "D = 4 unless marked. The field's rate at the center is given in units of its largest value before the reversal.")

    def curve(pts, X, Y, c, dash="", width=3):
        svg.add('<path d="' + "".join(("L" if i else "M") + f"{X(x):.1f} {Y(y):.1f}" for i, (x, y) in enumerate(pts)) + f'" fill="none" stroke="{c}" stroke-width="{width}"{dash}/>')

    def dot(x, y, c, tip, r=5, hollow=False):
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" ' + (f'fill="none" stroke="{c}" stroke-width="2.4"' if hollow else f'fill="{c}" stroke="{SURFACE}"') + f"><title>{tip}</title></circle>")

    def head(x, y, text, items):
        svg.text(x, y - 44, text, size=14, fill=INK, weight=700)
        for dx, kind, c, label in items:
            if kind == "line":
                svg.line(x + dx, y - 24, x + dx + 24, y - 24, c, 3)
            else:
                dot(x + dx + 12, y - 24, c, label, hollow=kind == "ring")
            svg.text(x + dx + 30, y - 20, label, size=13, fill=INK)

    num = lambda v: f"{v:g}"                                 # noqa: E731
    W, H, left, right, t = 390, 270, 70, 560, top + 64
    X, Y = axes(svg, left, t, W, H, (-6, 6), (-4, 1.5), "time from the reversal, in units of the core's size before it", "field's rate at the center", xfmt=num, yfmt=num)
    head(left, t, "How the center reverses", ((0, "line", alone, "by itself (bounce)"), (190, "line", solved, "in solution 3")))
    svg.line(left, Y(0), left + W, Y(0), INK_SOFT, 1.2)
    curve([(float(r["at"]), float(r["value"])) for r in rows_of("bounce") if r["name"] == "bounce"], X, Y, alone)
    curve([(float(r["at"]), float(r["value"])) for r in rows_of("speed") if r["name"] == "solved" and float(r["value"]) > -4], X, Y, solved)

    X, Y = axes(svg, right, t, W, H, (-4, 0), (-1.5, 1.0), "ln r, light cone at 0", "field's rate along a light ray", xfmt=num, yfmt=num)
    head(right, t, "One light ray in the middle of a rest, solution 3", ((0, "dot", solved, "solved"), (100, "line", INK_SOFT, "core and next reversal: 3 numbers")))
    svg.line(right, Y(0), right + W, Y(0), INK_SOFT, 1.2)
    ray = [(float(r["at"]), float(r["value"]), r["name"]) for r in rows_of("ray") if float(r["at"]) > -4]
    curve([(x, y) for x, y, nm in ray if nm == "three"], X, Y, INK_SOFT)
    for x, y, nm in [r for r in ray if r[2] == "solved"][::3]:
        dot(X(x), Y(y), solved, f"ln r {x:.2f}: {y:.3f}", 4)

    t2 = t + H + 116
    X, Y = axes(svg, left, t2, W, H, (3, 10), (1, 8), "half the period", "time left over the core's size", xfmt=num, yfmt=num)
    head(left, t2, "Just after a reversal: longer rests leave more time", ((-8, "dot", color[2], "solution 2"), (88, "dot", color[3], "3"), (132, "dot", color[4], "4"), (176, "dot", color[5], "5"), (220, "ring", INK_SOFT, "core speeding up evenly")))
    got = {}
    for r in rows_of("speed"):
        if r["name"] in ("h", "T_over_r", "T_over_r_even"):
            got.setdefault((float(r["D"]), int(r["solution"])), {})[r["name"]] = float(r["value"])
    for (D, k), q in sorted(got.items()):
        if q["h"] > 3:
            dot(X(q["h"]), Y(q["T_over_r"]), color[k], f"solution {k}, D {D:g}: {q['T_over_r']:.2f}")
            dot(X(q["h"]), Y(q["T_over_r_even"]), color[k], f"solution {k}, D {D:g}: {q['T_over_r_even']:.2f} from an evenly growing speed", 7, True)
    for D in (3.5, 4.0, 5.0, 6.0):
        k = max(k for d, k in got if d == D)
        svg.text(X(got[D, k]["h"]) + 14, Y(got[D, k]["T_over_r"]) + 5, f"D = {D:g}", size=13, fill=INK)

    q = sorted((float(r["at"]), 1e4 * float(r["value"])) for r in rows_of("push") if r["name"] == "mu")
    big = 1.15 * max(abs(y) for _, y in q)
    X, Y = axes(svg, right, t2, W, H, (math.floor(q[0][0] * 2) / 2, math.ceil(q[-1][0] * 2) / 2), (-big, big), "half the period asked for", "push needed, in 1/10000", xfmt=num, yfmt=num)
    head(right, t2, "A tiny push once per half period allows other periods", ((0, "line", INK_SOFT, "push followed from solution 3"),))
    svg.line(right, Y(0), right + W, Y(0), INK_SOFT, 1.2)
    curve(q, X, Y, INK_SOFT)
    for k, h in ((3, 5.662486),):
        if q[0][0] <= h <= q[-1][0]:
            dot(X(h), Y(0), color[k], f"solution {k}, half period {h}", 7)
            svg.text(X(h) + 10, Y(0) - 10, f"solution {k}", size=13, fill=INK)
    end = footnote(svg, ["solver/newmath/center_flip.csv, #1326"], None, ["numerical evidence"], t2 + H + 58, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        return 0 if verdict(open(SVG).read() == text, "center_flip.svg matches center_flip.csv") else 1
    open(SVG, "w").write(text)
    return 0


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    dirs = [a for a in sys.argv[2:] if not a.startswith("--")]
    alone = {"exact": exact, "core": core, "bounce": bounce, "plot": plot}
    with_states = {"repeat": repeat, "speed": speed, "rays": rays, "numbers": numbers, "flow": flow, "push": push, "cone": cone, "sharp": sharp}
    if cmd in alone:
        return alone[cmd]()
    if cmd in with_states and dirs:
        return with_states[cmd](dirs[0])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.path[:0] = [HERE]
    sys.exit(main())
