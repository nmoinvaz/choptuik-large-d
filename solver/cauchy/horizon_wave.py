#!/usr/bin/env python3
"""What sets the size of the wave on the Cauchy horizon (notes/HORIZON_WAVE.md, #1332).

1. closed(n, w): the wave of the flat problem (g = 0, K = e^s) on the horizon, |P|/|m_1| = |sin(pi n/2)| / |sin(pi (n/2 - i w))|,
   n = D - 2, w = 2 pi/Delta, m_1 the first harmonic of m on the past light cone. free_ode integrates the equations for it.
2. `run` takes the full solution of outer_patch.py and, in step with it, solves the equations for p, m and K that are linear
   once g(s, tau) is given: with g replaced by (a) its mean over tau (one complex amplitude), (b) its mean and its 2w component,
   (c) all of it, on Mb points of the half period (Mb = M for the rows of the note), and the same with g scaled by +-lam, whose
   difference is the first order in g. With all of g on all M points the replay gives the full run's p back (--groups=full).
   The wave is split by the cone data: A from their first harmonic (group m1only), B from the rest (group split; B = run - A).

usage: horizon_wave.py run D:M:SOLUTION [--points=N] [--bits=160 --J=40 --Jc=80 --s0=0.1 --send=40 --tol=1e-30] [--mb=8]
                       [--groups=a,h1,h2,...,split,m1only,modes,full] [--profile=FILE] [--csv=FILE]
                       the options of data/cauchy_horizon.csv's row of that run; the cone data are data/cone_data.csv's.
                       groups: a (always: flat, a, a+, a-), hJ (g to the Jth harmonic of 2w), split (A and B), m1only (A),
                       modes (cone harmonics 1, 3, 5, 7, 9 and the rest), full (the control), cutQ (g dropped beyond s = Q/n)
                       --profile writes per step the mean, minimum and maximum of g, 2<p^2>, K, |p_1| and |m_1| (data/horizon_wave_profile.csv)
       horizon_wave.py table FILE ...        puts the --csv files together as data/horizon_wave.csv
       horizon_wave.py report | split         the table of the note from data/horizon_wave.csv
       horizon_wave.py flat | free | large    the closed form against the ODE; p1 against the free wave; p1 at large D (data/horizon_wave_large.csv)
       horizon_wave.py scaling [FILE]         the layer in sigma = n s from data/horizon_wave_profile.csv
       horizon_wave.py check [--mutate=closed|ode|even|g|drop|stored] [--stored]   planted cases (flat space against the closed form
                       and sympy; the full solution at D 10 against its replay) and, with --stored, the stored rows
Mutations: closed, the sine of the closed form with a sinh; ode, w off by 1e-6 in the ODE; even, a wrong parameter in the terminating
series; g, the replay's g scaled by 1 + 1e-6; drop, the mean-only replay held to the bar of the full one; stored, a stored row off by 1%.
Needs gmpy2, mpmath, numpy and (for check) sympy; no 80-bit np.longdouble."""
import csv
import math
import os
import sys
import time

import gmpy2
import mpmath as mpm
import numpy as np

import outer_patch as op

HERE = os.path.dirname(os.path.abspath(__file__))
mp = gmpy2.mpfr
Z = gmpy2.mpc(0)
HEAD = ["solution", "D", "M", "points", "Mb", "Delta", "omega", "m1", "p1_table", "p1_run", "free", "bits", "J", "Jc", "s0", "send", "tol",
        "lam", "angle_run", "angle_free", "seconds"]


def closed(n, w):
    """|P|/|m_1| of the flat problem: Gauss's formula for the hypergeometric function at 1, then the reflection formula twice"""
    n, w = mpm.mpf(n), mpm.mpf(w)
    return abs(mpm.sin(mpm.pi * n / 2)) / abs(mpm.sin(mpm.pi * (n / 2 - 1j * w)))


def free_ode(n, w, floor=45, J=60, wrong=False):
    """|P|/|m_1| from the flat equations themselves, by Taylor steps in a = 1 - w' from the point w' = 0 (the cone) to a = 10^-floor:
    -w' p' = (i w/a + 1 - n/2) p - (n/2) m,  a m' = (1 - n/2) m - (n/2) p, with p smooth at the cone"""
    h, c = mpm.mpf(n) / 2, 1 - mpm.mpf(n) / 2
    I = mpm.mpc(0, mpm.mpf(w) * (1 + (mpm.mpf("1e-6") if wrong else 0)))
    p, m = [h / (I + c)], [mpm.mpf(1)]
    for j in range(3 * J):
        m.append((j * m[j] + c * m[j] - h * p[j]) / (j + 1))
        k = j + 1
        p.append(((k - 1) * p[k - 1] + c * p[k - 1] + h * m[k] - h * m[k - 1]) / (I + c + k))
    x = mpm.mpf(1) / 4
    P, M = mpm.polyval(p[::-1], x), mpm.polyval(m[::-1], x)
    a = 1 - x
    while a > mpm.mpf(10) ** -floor:
        p, m, x0, a0 = [P], [M], 1 - a, a
        for j in range(J):
            m.append((j * m[j] + c * m[j] - h * p[j]) / ((j + 1) * a0))
            r = (I + c * a0) * p[j] - h * a0 * m[j] + (h * m[j - 1] - c * p[j - 1] if j else 0)
            r += (a0 - x0) * j * p[j] - ((j - 1) * p[j - 1] if j else 0)
            p.append(-r / (x0 * a0 * (j + 1)))
        t = a0 / 2 if x0 > mpm.mpf(1) / 2 else min(a0, x0) / 2
        P, M = mpm.polyval(p[::-1], t), mpm.polyval(m[::-1], t)
        a = a0 - t
    return abs(P)


def lgc(a):
    x = max(abs(v) for v in np.asarray(a).ravel())
    return float(gmpy2.log10(x)) if x else -1e9


def csolve(A, y):
    """Gaussian elimination with row pivoting for real or complex object arrays"""
    A, y = A.copy(), y.copy()
    n = len(y)
    for i in range(n):
        k = i + int(np.argmax([float(abs(v)) for v in A[i:, i]]))
        if k != i:
            A[[i, k]], y[[i, k]] = A[[k, i]], y[[k, i]]
        f = A[i + 1:, i] / A[i, i]
        A[i + 1:, i:] -= f[:, None] * A[i, i:]
        y[i + 1:] -= f * y[i]
    for i in range(n - 1, -1, -1):
        y[i] = (y[i] - (A[i, i + 1:] * y[i + 1:]).sum()) / A[i, i]
    return y


def coarse(f, M2, ks=None):
    """an antiperiodic function on M points of the half period, cut to its odd harmonics below M2 (or to the ones in ks) and put on M2 points"""
    M, pi = len(f), gmpy2.const_pi()
    odd = range(1, M2, 2) if ks is None else ks
    c = [sum((f[j] * gmpy2.cos(pi * k * j / M) for j in range(M)), mp(0)) * 2 / M for k in odd]
    d = [sum((f[j] * gmpy2.sin(pi * k * j / M) for j in range(M)), mp(0)) * 2 / M for k in odd]
    return np.array([sum((a * gmpy2.cos(pi * k * j / M2) + b * gmpy2.sin(pi * k * j / M2) for k, a, b in zip(odd, c, d)), mp(0)) for j in range(M2)], dtype=object)


PHASES = {}


def tone(f):
    """the first harmonic of an antiperiodic function on M points of the half period, as the complex amplitude of e^{i w tau}"""
    M, pi = len(f), gmpy2.const_pi()
    key = (M, gmpy2.get_context().precision)
    if key not in PHASES:
        PHASES[key] = [gmpy2.mpc(gmpy2.cos(pi * k / M), -gmpy2.sin(pi * k / M)) for k in range(M)]
    return sum((f[k] * PHASES[key][k] for k in range(M)), Z) * 2 / M


def taper(M, M2, jmax):
    """T (M2 x M): g on M points of its period -> only its harmonics |j| <= jmax (in units of 2 w), on M2 points"""
    pi = gmpy2.const_pi()
    return np.array([[(1 + 2 * sum((gmpy2.cos(2 * pi * j * (mp(a) / M2 - mp(b) / M)) for j in range(1, jmax + 1)), mp(0))) / M for b in range(M)]
                     for a in range(M2)], dtype=object)


def shift(g, t):
    """the series g(t0 + t) in t from the series g(t0 + .) given (J + 1 rows)"""
    J = len(g) - 1
    out = np.array(g, dtype=object)
    for k in range(J):
        for j in range(J - 1, k - 1, -1):
            out[j] = out[j] + t * out[j + 1]
    return out


class Replay:
    """p, m, K from m on the cone and a g(s, tau) that is given (a series in s on each step), on V points of the half period;
    V = 1 is the complex amplitude of the first harmonic (A = i w)"""

    def __init__(self, name, n, A, m0, T, lam, tol, mutate=None):
        self.name, self.n, self.h2, self.A, self.V = name, n, n / 2, A, len(m0)
        self.m0, self.TT, self.tol = m0, T.T, tol
        self.lam = lam * (1 + mp("1e-6")) if mutate == "g" else lam
        self.state, self.sub, self.tail = None, 0, 0.0
        self.mutate, self.scut = mutate, None

    def g_of(self, gfull):
        return (gfull @ self.TT) * self.lam

    def conv(self, a, b, k):
        return (a[:k + 1] * b[k::-1]).sum(0)

    def cone(self, gcone, Jc, s0):
        n, V, h2 = self.n, self.V, self.h2
        g = self.g_of(gcone)
        m, K, p, pt = (np.full((Jc + 1, V), mp(0), dtype=object) for _ in range(4))
        m[0], K[0] = self.m0, np.array([mp(1)] * V, dtype=object)
        for k in range(Jc + 1):
            if k:
                m[k] = (m[k - 1] - self.conv(g, m, k - 1) - h2 * (p[k - 1] + m[k - 1])) / k
                K[k] = (K[k - 1] - self.conv(K, g, k - 1)) / k
            r = -h2 * m[k]
            if k:
                r = r + (K[1:k + 1] * pt[k - 1::-1]).sum(0) - (g[1:k + 1] * p[k - 1::-1]).sum(0)
                r = r + sum((K[i] * (k - i + 1) * p[k - i + 1] for i in range(2, k + 1)), np.array([mp(0)] * V, dtype=object))
            p[k] = csolve(self.A + np.diag((1 - g[0]) * (1 + k) - n / 2), -r)
            pt[k] = self.A @ p[k]
        s = mp(s0)
        self.state = tuple(op.horner(X, s) for X in (m, K, p))

    def series(self, g, J):
        h2 = self.h2
        m0, K0, p0 = self.state
        V = self.V
        m, K, p, q, pt = (np.full((J + 1, V), mp(0), dtype=object) for _ in range(5))
        m[0], K[0], p[0] = m0, K0, p0
        for k in range(J):
            m[k + 1] = (m[k] - self.conv(g, m, k) - h2 * (p[k] + m[k])) / (k + 1)
            K[k + 1] = (K[k] - self.conv(K, g, k)) / (k + 1)
            pt[k] = self.A @ p[k]
            r = self.conv(K, pt, k) + p[k] - self.conv(g, p, k) - h2 * (p[k] + m[k])
            q[k] = ((r + (K[1:k + 1] * q[k - 1::-1]).sum(0)) if k else r) / (1 - K[0])
            p[k + 1] = q[k] / (k + 1)
        return m, K, p

    def limit(self, X, J):
        return min(10 ** ((np.log10(self.tol) + lgc(X[0]) - lgc(X[k])) / k) for k in (J, J - 1))

    def advance(self, gfull, h, J, s=None):
        g = self.g_of(gfull)
        if self.scut is not None and s is not None:
            if s >= self.scut:
                g = g * 0
            elif s + h > self.scut:
                h1 = self.scut - s
                self.adv(g, h1, J)
                self.adv(g * 0, h - h1, J)
                return
        self.adv(g, h, J)

    def adv(self, g, h, J):
        t = mp(0)
        while h - t > h * mp("1e-14"):
            gt = shift(g, t) if t else g
            S = self.series(gt, J)
            lim = float(h - t) if self.name == "full" else min(self.limit(S[0], J), self.limit(S[2], J), float(h - t))
            self.sub += t > 0 or lim < float(h - t)
            self.state = tuple(op.horner(X, mp(lim)) for X in S)
            t = t + mp(lim)


def lockstep(path, kw, log=print):
    """the full run of outer_patch.py and the replays in step with it"""
    t0 = time.time()
    bits, J, Jc = int(kw.get("bits", 160)), int(kw.get("J", 40)), int(kw.get("Jc", 80))
    s0, send, tol = float(kw.get("s0", 0.1)), float(kw.get("send", 40)), float(kw.get("tol", 1e-30))
    Mb, mutate = int(kw.get("mb", 8)), kw.get("mutate")
    o = op.Outer(path, bits, None, int(kw.get("points", 0)))
    n, M, w = o.n, o.M, 2 * gmpy2.const_pi() / o.Delta
    lam = mp(10) ** (-0.4 * abs(math.log10(tol)))
    c = tone(o.m0)
    iw = np.array([[gmpy2.mpc(0, w)]], dtype=object)
    Ab = op.deriv(Mb, w)[0]
    mb0 = coarse(o.m0, Mb)
    c1 = np.array([c], dtype=object)
    Tmean = np.array([[mp(1) / M] * M], dtype=object)
    Tb, Tc = taper(M, Mb, 1), taper(M, Mb, Mb // 2 - 1)
    zero = np.array([[mp(0)] * M], dtype=object)
    Tmean_b = np.array([[mp(1) / M] * M for _ in range(Mb)], dtype=object)
    groups = set(kw.get("groups", "a,b").split(","))
    specs = [("flat", 1, iw, c1, zero, 0)] + [(nm, 1, iw, c1, Tmean, l) for nm, l in (("a", 1), ("a+", lam), ("a-", -lam))]
    specs = [x for x in specs if x[0] in ("flat", "a") or "abornoff" not in groups]
    for g, nm, T in (("b", "b", Tb), ("c", "c", Tc)):
        if g in groups:
            specs.append((nm, Mb, Ab, mb0, T, 1))
        if g + "born" in groups:
            specs += [(nm + "+", Mb, Ab, mb0, T, lam), (nm + "-", Mb, Ab, mb0, T, -lam)]
    if "split" in groups or "m1only" in groups:
        pi = gmpy2.const_pi()
        m1 = np.array([c.real * gmpy2.cos(pi * j / Mb) - c.imag * gmpy2.sin(pi * j / Mb) for j in range(Mb)], dtype=object)
        specs.append(("m1", Mb, Ab, m1, Tc, 1))
        if "split" in groups:
            specs.append(("mr", Mb, Ab, mb0 - m1, Tc, 1))
    if "modes" in groups:
        top = (1, 3, 5, 7, 9)
        specs += [(f"k{k}", Mb, Ab, coarse(o.m0, Mb, [k]), Tc, 1) for k in top]
        specs.append(("kr", Mb, Ab, coarse(o.m0, Mb, [k for k in range(11, Mb, 2)]), Tc, 1))
    if "fl" in groups:
        specs += [("fl+", Mb, Ab, mb0, Tmean_b + lam * (Tc - Tmean_b), 1), ("fl-", Mb, Ab, mb0, Tmean_b - lam * (Tc - Tmean_b), 1)]
    cuts = [g for g in groups if g.startswith("cut")]
    for g in sorted(cuts):
        specs.append((g, Mb, Ab, mb0, Tc, 1))
    for g in sorted(groups):
        if g[0] == "h" and g[1:].isdigit():
            specs.append((g, Mb, Ab, mb0, taper(M, Mb, int(g[1:])), 1))
    if "full" in groups:
        specs.append(("full", M, o.A, o.m0, np.array([[mp(int(i == j)) for j in range(M)] for i in range(M)], dtype=object), 1))
    reps = [Replay(nm, n, A, m, T, mp(l), tol, mutate if nm == "full" else None) for nm, V, A, m, T, l in specs]
    for r in reps:
        if r.name.startswith("cut"):
            r.scut = mp(r.name[3:]) / n
    S = o.cone_series(Jc)
    e0 = np.zeros((Jc + 1, 1), dtype=object)
    e0[0, 0] = mp(1)
    gcone = (n - 1) * (S[0] - e0)
    for r in reps:
        r.cone(gcone, Jc, s0)
    s = mp(s0)
    b, m, K, p = (op.horner(A, s) for A in S)
    steps, worst, show = 0, 0.0, min(1.0, 2 * s0)
    prof, row_sol = [], (path + ":1").split(":")[2]

    def rec(b, m, K, p, s):
        gg = [float((n - 1) * (x - 1)) for x in b]
        prof.append([row_sol, f"{o.D:.6f}".rstrip("0").rstrip("."), f"{float(s):.6f}", f"{sum(gg) / M:.6e}", f"{min(gg):.6e}", f"{max(gg):.6e}",
                     f"{float(2 * sum(x * x for x in p) / M):.6e}", f"{float(min(K)):.6e}", f"{float(max(K)):.6e}",
                     f"{float(abs(tone(p))):.6e}", f"{float(abs(tone(m))):.6e}"])
    if "profile" in kw:
        for si in [0.0] + [x / float(n) for x in (0.25, 0.5, 1, 2, 4, 8, 16, 32) if x / float(n) < s0]:
            rec(*(op.horner(A, mp(si)) for A in S), mp(si))
    e1 = np.zeros((J + 1, 1), dtype=object)
    e1[0, 0] = mp(1)
    while s < send:
        A = o.step_series(b, m, K, p, J)
        h = float(min(mp(send), mp(show)) - s)
        for X in (A[0] - e1, A[1], A[3]):
            h = min([h] + [10 ** ((np.log10(tol) + op.lg(X[0]) - op.lg(X[k])) / k) for k in (J, J - 1)])
        now = o.check(b, m, K, A[0][1])
        if not now < op.BROKEN:
            raise SystemExit(op.broke(float(s), now))
        worst = max(worst, now)
        gfull = (n - 1) * (A[0] - e1)
        for r in reps:
            r.advance(gfull, mp(h), J, s)
        b, m, K, p = (op.horner(X, mp(h)) for X in A)
        s, steps = s + mp(h), steps + 1
        if "profile" in kw:
            rec(b, m, K, p, s)
        if s >= show - 1e-12 or s >= send:
            log(f"  s {float(s):6.2f} steps {steps:4d} {time.time() - t0:.0f} s")
            show *= 2
    send_ = float(s)
    ph = abs(c) / c
    rot = gmpy2.mpc(gmpy2.cos(w * s), gmpy2.sin(w * s)) * ph
    run = tone(p) * rot
    out = {"flat": None}
    for r in reps:
        pp = r.state[2]
        out[r.name] = (pp[0] if r.V == 1 else tone(pp)) * rot
    for nm in [r.name for r in reps if r.name.endswith("+")]:
        if nm[:-1] + "-" in out:
            out["born_" + nm[:-1]] = (out[nm] - out[nm[:-1] + "-"]) / (2 * lam)
    free = float(closed(float(n), float(w))) * float(abs(c))
    row = dict(solution=(path + ":1").split(":")[2], D=f"{o.D:.6f}".rstrip("0").rstrip("."), M=M, points=int(kw.get("points", 0)), Mb=Mb,
               Delta=f"{o.Delta:.12f}", omega=f"{float(w):.12f}", m1=f"{float(abs(c)):.9e}", p1_table=kw.get("p1", ""), p1_run=f"{float(abs(run)):.9e}",
               free=f"{free:.9e}", bits=bits, J=J, Jc=Jc, s0=s0, send=send, tol=tol, lam=f"{float(lam):.1e}",
               angle_run=f"{math.degrees(math.atan2(float(run.imag), float(run.real))):.3f}",
               angle_free="", seconds=f"{time.time() - t0:.0f}")
    res = {nm: complex(float(v.real), float(v.imag)) for nm, v in out.items() if v is not None}
    for nm, v in res.items():
        row[f"re_{nm}"], row[f"im_{nm}"] = f"{v.real:.9e}", f"{v.imag:.9e}"
    row["re_run"], row["im_run"] = f"{float(run.real):.9e}", f"{float(run.imag):.9e}"
    if "profile" in kw:
        new = not os.path.exists(kw["profile"])
        with open(kw["profile"], "a", newline="") as f:
            w_ = csv.writer(f, lineterminator="\n")
            if new:
                w_.writerow(["solution", "D", "s", "mean_g", "min_g", "max_g", "two_p2", "K_min", "K_max", "p1_abs", "m1_abs"])
            w_.writerows(prof)
    row["subdivided"] = "/".join(f"{r.name}:{r.sub}" for r in reps if r.sub)
    row["worst_constraint"] = f"{worst:.1e}"
    return row


PAIRS = [(1.075, 2.3738), (1.3, 1.9231), (2.25, 1.8489), (2.75, 1.9149), (3.0, 1.95), (5.5, 1.2), (9.7, 2.5), (14.76, 2.8631),
         (20.3, 3.0), (45.008, 3.3896)]


def even_residual(n, wrong=False):
    """sympy: at even n the solution of the flat equations that is smooth at the cone is (1 - w)^(n/2) times a polynomial in w = 1 - 1/K
    (the 2F1 of Gauss's formula terminates since C - A = 1 - n/2 is not positive), so it has no part (1 - w)^(i omega) and P = 0.
    Returns the residual of w (1 - w) p'' + [(1 - w)(2 - n/2) + i W - (1 - n/2) w] p' + [i W n/(2 (1 - w)) + n - 1] p."""
    import sympy as sp
    w, W = sp.symbols("w W")
    h = sp.Rational(n, 2)
    N, C = h - 1, 2 - h + W
    poly = sum(sp.rf(-N, k) * sp.rf(1 + h + (1 if wrong else 0), k) / (sp.rf(C, k) * sp.factorial(k)) * w ** k for k in range(int(N) + 1))
    p = (1 - w) ** h * poly
    r = w * (1 - w) * sp.diff(p, w, 2) + ((1 - w) * (2 - h) + W - (1 - h) * w) * sp.diff(p, w) + (W * h / (1 - w) + (n - 1)) * p
    return sp.simplify(sp.cancel(sp.together(r)))


def check_flat(mutate, say):
    """the closed form against the flat equations, at ten (n, w), 10 digits; zeros at even n"""
    mpm.mp.dps = 40
    worst = 0
    for n, w in PAIRS:
        c = closed(n, w)
        if mutate == "closed":
            c = abs(mpm.sin(mpm.pi * n / 2)) / abs(mpm.sinh(mpm.pi * (n / 2 - 1j * w)))
        worst = max(worst, abs(free_ode(n, w, wrong=mutate == "ode") / c - 1))
    say(worst < 1e-10, f"flat wave, closed form against the ODE at {len(PAIRS)} (n, w): the largest relative difference {float(worst):.1e}, bar 1e-10")
    z = [(float(free_ode(n, 1.9)), float(closed(n, 1.9))) for n in (2, 4, 6, 10)]
    say(max(a for a, _ in z) < 1e-30 and max(b for _, b in z) < 1e-30, f"zeros at n = 2, 4, 6, 10: ODE {max(a for a, _ in z):.0e}, closed {max(b for _, b in z):.0e}, bar 1e-30")
    res = [even_residual(n, mutate == "even") for n in (2, 4, 6)]
    say(all(r == 0 for r in res), f"even n = 2, 4, 6: the solution smooth at the cone is (1 - w)^(n/2) times a polynomial, residual {res} (sympy)")
    big = float(free_ode(1.0, 1.9)) / float(closed(1.0, 1.9))
    say(abs(big - 1) < 1e-10 and abs(float(closed(1, 1.9)) * float(mpm.cosh(mpm.pi * 1.9)) - 1) < 1e-12, f"odd n = 1: closed = 1/cosh(pi w), ratio to the ODE {big:.12f}")


def flat_replay(n, w, bits=160, J=30, Jc=60, s0=0.1, send=30.0, tol=1e-24):
    """the Replay engine on its own with g = 0: |P|/|m_1| at (n, w) from the series at the cone and Taylor steps in s"""
    gmpy2.get_context().precision = bits
    n, w = mp(n), mp(w)
    r = Replay("flat", n, np.array([[gmpy2.mpc(0, w)]], dtype=object), np.array([mp(1)], dtype=object), np.array([[mp(0)]], dtype=object), mp(0), tol)
    r.cone(np.full((Jc + 1, 1), mp(0), dtype=object), Jc, s0)
    s = mp(s0)
    g = np.full((J + 1, 1), mp(0), dtype=object)
    while s < send:
        S = r.series(g, J)
        h = min(r.limit(S[0], J), r.limit(S[2], J), float(send - s))
        r.state = tuple(op.horner(X, mp(h)) for X in S)
        s += mp(h)
    return abs(r.state[2][0])


def check(mutate, stored):
    bad = 0

    def say(ok, text):
        nonlocal bad
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {text}", flush=True)
    check_flat(mutate, say)
    for n, w in ((3.0, 1.95), (1.3, 1.9231), (2.75, 1.9149)):
        a, b = float(flat_replay(n, w)), float(closed(n, w))
        say(abs(a / b - 1) < 1e-6, f"the replay engine with g = 0 at n {n}, w {w}: |P|/|m_1| {a:.9e}, closed form {b:.9e}")
    kw = dict(bits="128", J="30", Jc="60", s0="0.1", send="20", tol="1e-24", mb="16", groups="a,c,full")
    row = lockstep("10:48", {**kw, "mutate": mutate} if mutate == "g" else kw, lambda t: None)
    p = complex(float(row["re_run"]), float(row["im_run"]))
    f = complex(float(row["re_full"]), float(row["im_full"]))
    say(all(row[f"{c}_full"] == row[f"{c}_run"] for c in ("re", "im")), f"D 10, M 48: the replay with all of g on all points gives the run's wave back in all 10 digits written: {abs(f - p) / abs(p):.1e} apart")
    c = complex(float(row["re_c"]), float(row["im_c"]))
    say(abs(c / p - 1) < 1e-3, f"all of g on {row['Mb']} points: {abs(c / p - 1):.1e} from the run, bar 1e-3")
    a = complex(float(row["re_a"]), float(row["im_a"]))
    say(abs(a / p - 1) < (1e9 if mutate != "drop" else 1e-3), f"g's mean only: {abs(a / p - 1):.1e} from the run (--mutate=drop holds it to the bar of the line above: it must fail)")
    if stored:
        bad += not check_stored(say, mutate)
    print("PASS" if not bad else f"{bad} FAILED")
    return int(bad > 0)


def check_stored(say, mutate=None):
    rows = list(csv.DictReader(open(os.path.join(HERE, "data", "horizon_wave.csv"))))
    ok = len(rows) > 0
    for r in rows:
        p1 = float(r["p1_run"]) * (1.01 if mutate == "stored" else 1)
        good = abs(p1 / float(r["p1_table"]) - 1) < 2e-3
        fl, m1 = cplx(r, "flat"), float(r["m1"])
        n, w = float(r["D"]) - 2, float(r["omega"])
        good &= abs(abs(fl) - m1 * float(closed(n, w))) < 1e-9 * m1
        a, b = cplx(r, "m1"), cplx(r, "mr")
        if a is not None and b is not None and int(r["Mb"]) == (int(r["points"] or 0) or int(r["M"])):
            good &= abs((a + b) / cplx(r, "run") - 1) < 1e-8
        ok &= good
        if not good:
            say(False, f"solution {r['solution']} D {r['D']}: p1 {p1:.4e} against the table's {r['p1_table']}, or the flat wave or the sum of the two parts off")
    say(ok, f"{len(rows)} stored rows: the run's p1 is the table's to 2e-3, the flat replay is the closed form, the two parts add to the run")
    phase = {(r["solution"], round(float(r["D"]), 4)): float(r["angle"]) for r in csv.DictReader(open(os.path.join(HERE, "data", "horizon_phase.csv")))}
    seen, bad = 0, 0
    for r in rows:
        k = (r["solution"], round(float(r["D"]), 4))
        if k in phase:
            run = cplx(r, "run")
            d = abs((math.degrees(math.atan2(run.imag, run.real)) + (0.5 if mutate == "stored" else 0) - phase[k] + 180) % 360 - 180)
            seen += 1
            bad += d > 0.05
    say(seen > 0 and not bad, f"the run's angle against data/horizon_phase.csv: {seen} cases, {bad} more than 0.05 degrees apart")
    ok &= seen > 0 and not bad
    return ok


KEYS = ["run", "flat", "a", "a+", "a-", "born_a", "born_b", "born_c", "b", "h1", "h2", "h3", "h4", "h5", "c", "m1", "mr", "full", "k1", "k3", "k5", "k7", "k9", "kr", "cut2", "cut4", "cut8", "cut16", "cut32", "cut64"]
COLS = ["solution", "D", "M", "points", "Mb", "Delta", "omega", "m1", "p1_table", "p1_run", "free", "bits", "J", "Jc", "s0", "send", "tol", "lam",
        "seconds", "worst_constraint", "subdivided"] + [f"{p}_{k}" for k in KEYS for p in ("re", "im")]


def cplx(r, k):
    return complex(float(r[f"re_{k}"]), float(r[f"im_{k}"])) if r.get(f"re_{k}") else None


def table(paths):
    rows = [r for p in paths for r in csv.DictReader(open(p))]
    rows.sort(key=lambda r: (int(r["solution"]), float(r["D"])))
    with open(os.path.join(HERE, "data", "horizon_wave.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, COLS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows({**{k: "" for k in COLS}, **r} for r in rows)
    print(len(rows), "rows")
    return 0


def ang(z, ref):
    return math.degrees(math.atan2((z / ref).imag, (z / ref).real))


def merged(rows):
    """one record per (solution, D): each wave from the row with the most points Mb that has it"""
    cases = {}
    for r in sorted(rows, key=lambda r: int(r["Mb"])):
        c = cases.setdefault((int(r["solution"]), float(r["D"])), {"row": r})
        c["row"] = r if int(r["Mb"]) >= int(c["row"]["Mb"]) else c["row"]
        for k in KEYS:
            if cplx(r, k) is not None:
                c[k] = (cplx(r, k), int(r["Mb"]))
    return cases


BAR = (0.05, 5.0)


def ok(z, ref):
    return abs(abs(z) / abs(ref) - 1) < BAR[0] and abs(ang(z, ref)) < BAR[1]


def scaling(path=None, sigmas=(0.5, 1, 2, 4, 8, 16, 32, 64)):
    """data/horizon_wave_profile.csv (one row per step of a full run): the layer in sigma = n s, for each D"""
    rows = list(csv.DictReader(open(path or os.path.join(HERE, "data", "horizon_wave_profile.csv"))))
    by = {}
    for r in rows:
        by.setdefault((int(r["solution"]), float(r["D"])), []).append(r)
    print("| D | n | " + " | ".join(f"s={x:g}/n" for x in sigmas) + " |")
    print("|---|---|" + "---|" * len(sigmas))
    for what, fmt, f in (("mean g / mean g at the cone", "{:.3f}", lambda r, r0: float(r["mean_g"]) / float(r0["mean_g"])),
                         ("p_1 / m_1 (amplitudes)", "{:.3f}", lambda r, r0: float(r["p1_abs"]) / float(r["m1_abs"]))):
        print(f"| {what} | | " + " | " * (len(sigmas) - 1) + " |")
        for (sol, D), v in sorted(by.items()):
            n = D - 2
            cells = []
            for x in sigmas:
                r = min(v, key=lambda r: abs(n * float(r["s"]) - x))
                cells.append("" if abs(n * float(r["s"]) - x) > 0.35 * x else fmt.format(f(r, v[0])))
            print(f"| {D:g} | {n:g} | " + " | ".join(cells) + " |")
    print()
    for (sol, D), v in sorted(by.items()):
        hit = next((r for r in v if float(r["s"]) > 0 and float(r["p1_abs"]) < 0.5 * float(r["m1_abs"])), None)
        if hit:
            print(f"D {D:g}: |p_1| first falls below half of |m_1| at s = {float(hit['s']):.3f}, sigma = n s = {(D - 2) * float(hit['s']):.1f}, K = {float(hit['K_min']):.3f} to {float(hit['K_max']):.3f}")
    return 0


def against_free():
    """p1 of every row of data/cauchy_horizon.csv with cone data, against the flat wave of the same m_1, n and omega"""
    cone = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "cone_data.csv"))):
        cone.setdefault((r["solution"], r["D"]), {}).setdefault(int(r["M"]), []).append(float(r["m"]))
    seen = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "cauchy_horizon.csv"))):
        seen.setdefault((r["solution"], r["D"]), r)
    mpm.mp.dps = 30
    rat, even = [], []
    for (sol, D), r in seen.items():
        if (sol, D) not in cone:
            continue
        M, v = max(cone[(sol, D)].items())
        m1 = abs(sum(v[k] * complex(math.cos(math.pi * k / M), -math.sin(math.pi * k / M)) for k in range(M))) * 2 / M
        n, w = float(D) - 2, 2 * math.pi / float(r["Delta"])
        free = float(closed(n, w)) * m1
        (even if abs(n / 2 - round(n / 2)) < 1e-9 else rat).append((float(r["p1"]) / free if free > 0 else math.inf, float(r["p1"]), free))
    allr = [x[0] for x in rat + even]
    print(f"{len(rat) + len(even)} (solution, D) with cone data; {len(even)} at even D: p1 from {min(x[1] for x in even):.2e} to {max(x[1] for x in even):.2e}, "
          f"free wave at most {max(x[2] for x in even):.1e}")
    r2 = sorted(x[0] for x in rat)
    print(f"{len(rat)} others: p1/free from {r2[0]:.3g} to {r2[-1]:.3g}, median {r2[len(r2) // 2]:.3g}; within a factor 2 of the free wave: {sum(0.5 < x < 2 for x in r2)}")
    return 0


def large(sols=("1", "3", "4", "5", "7", "9", "11"), dmin=40.0):
    """p1 of the stored table at large D against the flat wave of the same cone data (data/horizon_wave_large.csv), and 1/n fits"""
    cone = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "cone_data.csv"))):
        cone.setdefault((r["solution"], r["D"]), {}).setdefault(int(r["M"]), []).append(float(r["m"]))
    best = {}
    for r in csv.DictReader(open(os.path.join(HERE, "data", "cauchy_horizon.csv"))):
        if r["solution"] not in sols or float(r["D"]) < dmin or (float(r["D"]) >= 50 and int(r["solution"]) >= 4 and not r["harmonics"]):
            continue
        k = (r["solution"], r["D"])
        if k not in best or (int(r["M"]), int(r["harmonics"] or 0)) > (int(best[k]["M"]), int(best[k]["harmonics"] or 0)):
            best[k] = r
    mpm.mp.dps = 30
    out = []
    for (sol, D), r in sorted(best.items(), key=lambda t: (int(t[0][0]), float(t[0][1]))):
        if (sol, D) not in cone:
            continue
        M, v = max(cone[(sol, D)].items())
        c = abs(sum(v[k] * complex(math.cos(math.pi * k / M), -math.sin(math.pi * k / M)) for k in range(M))) * 2 / M
        w, n, p1 = 2 * math.pi / float(r["Delta"]), float(D) - 2, float(r["p1"])
        free = float(closed(n, w)) * c
        out.append([sol, D, f"{n:g}", f"{w:.6f}", f"{c:.5f}", f"{p1:.4e}", f"{free:.4e}", f"{p1 / free:.3g}", f"{math.exp(-math.pi * w):.4e}"])
    with open(os.path.join(HERE, "data", "horizon_wave_large.csv"), "w", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["solution", "D", "n", "omega", "m1", "p1", "free", "p1_over_free", "exp_minus_pi_omega"])
        wr.writerows(out)
    for sol in sols:
        pts = [(float(x[2]), float(x[5])) for x in out if x[0] == sol and float(x[1]) >= 55]
        if len(pts) < 4:
            continue
        n_, p_ = np.array(pts).T
        fits = []
        for deg in (1, 2):
            X = np.vander(1 / n_, deg + 1, increasing=True)
            fits.append(np.linalg.lstsq(X, p_, rcond=None)[0][0])
        print(f"solution {sol}: {len(pts)} dimensions with D >= 55, p1 {p_[0]:.3e} at n {n_[0]:g} to {p_[-1]:.3e} at n {n_[-1]:g}; limit of a fit in 1/n of degree 1, 2: {fits[0]:.3e}, {fits[1]:.3e}")
    return 0


def flat_table():
    mpm.mp.dps = 40
    print("| n | w | closed form | ODE | relative difference |")
    print("|---|---|---|---|---|")
    for n, w in PAIRS:
        a, b = closed(n, w), free_ode(n, w)
        print(f"| {n:g} | {w:g} | {mpm.nstr(a, 12)} | {mpm.nstr(b, 12)} | {mpm.nstr(abs(a / b - 1), 2)} |")
    return 0


def split_table(path=None):
    """A = the wave from the first harmonic of the cone data, B = the wave from the others (B = run - A where mr was not run)"""
    rows = list(csv.DictReader(open(path or os.path.join(HERE, "data", "horizon_wave.csv"))))
    print("| sol | D | n | omega | p1 | A: size, angle | B: size, angle | A / (m1 e^(-pi w)) | A / free | A+B / p1 |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for (sol, D), c in sorted(merged(rows).items()):
        if "m1" not in c:
            continue
        r = c["row"]
        run, A = cplx(r, "run"), c["m1"][0]
        B = c["mr"][0] if "mr" in c else run - A
        w, m1 = float(r["omega"]), float(r["m1"])
        deg = lambda z: math.degrees(math.atan2(z.imag, z.real))
        print(f"| {sol} | {D:g} | {D - 2:g} | {w:.3f} | {abs(run):.3e} | {abs(A):.2e}, {deg(A):+.0f} | {abs(B):.2e}, {deg(B):+.0f} | {abs(A) / (m1 * math.exp(-math.pi * w)):.3f} "
              f"| {abs(A) / abs(c['flat'][0]) if abs(c['flat'][0]) > 1e-12 * abs(A) else float('inf'):.3g} | {abs(A + B) / abs(run):.6f} |")
    return 0


def report(path=None):
    """the table of notes/HORIZON_WAVE.md 3 from data/horizon_wave.csv: the replays against the run, and the two parts"""
    rows = list(csv.DictReader(open(path or os.path.join(HERE, "data", "horizon_wave.csv"))))
    print("| sol | D | omega | p1 | free / p1 | a: mean g | b: + 2w | Born of a / p1 | A / p1 | B / p1 | angle A to B |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for (sol, D), c in sorted(merged(rows).items()):
        r = c["row"]
        run = cplx(r, "run")
        fr = abs(c["flat"][0]) / abs(run)
        out = [f"{sol}", f"{D:g}", f"{float(r['omega']):.3f}", f"{abs(run):.3e}", f"{fr:.2g}" if fr > 1e-9 else "0"]
        for k in ("a", "h1"):
            z = c.get(k, (None,))[0]
            out.append((f"{abs(z) / abs(run) - 1:+.1e}, {ang(z, run):+.1f}" + ("" if ok(z, run) else " x")) if z is not None else "")
        out.append(f"{abs(c['born_a'][0]) / abs(run):.3g}" if "born_a" in c else "")
        if "m1" in c:
            A = c["m1"][0]
            B = c["mr"][0] if "mr" in c else run - A
            out += [f"{abs(A) / abs(run):.3g}", f"{abs(B) / abs(run):.3g}", f"{ang(B, A):+.0f}"]
        else:
            out += ["", "", ""]
        print("| " + " | ".join(out) + " |")
    return 0


def write(path, row):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, list(row), lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow(row)


def main(a):
    kw = {k: v for k, _, v in (x[2:].partition("=") for x in a if x.startswith("--"))}
    cmd, args = a[0], [v for v in a[1:] if not v.startswith("--")]
    if cmd == "run":
        for name in args:
            row = lockstep(name, kw)
            print("ROW", row, flush=True)
            if "csv" in kw:
                write(kw["csv"], row)
        return 0
    if cmd == "table":
        return table(args)
    if cmd == "scaling":
        return scaling(args[0] if args else None)
    if cmd == "free":
        return against_free()
    if cmd == "large":
        return large()
    if cmd == "flat":
        return flat_table()
    if cmd == "split":
        return split_table(args[0] if args else None)
    if cmd == "report":
        return report(args[0] if args else None)
    if cmd == "check":
        return check(kw.get("mutate"), "stored" in kw)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
