#!/usr/bin/env python3
"""What sets the size of the wave on the Cauchy horizon (notes/HORIZON_WAVE.md, #1332).

1. closed(n, w): the wave of the flat problem (g = 0, K = e^s) on the horizon, |P|/|m_1| = |sin(pi n/2)| / |sin(pi (n/2 - i w))|,
   n = D - 2, w = 2 pi/Delta, m_1 the first harmonic of m on the past light cone. free_ode integrates the equations for it.
2. `run` takes the full solution of outer_patch.py and, in step with it, solves the equations for p, m and K that are linear
   once g(s, tau) is given, with g replaced by (a) its mean over tau (one complex amplitude), (b) its mean and its 2w
   component, (c) all of it on Mb points of the half period, and the same with g scaled by +-lam, whose difference is the
   first order in g. With all of g on all M points the replay must give the full run's p back bit for bit (--mutate=g breaks it).

usage: horizon_wave.py run D:M:SOLUTION [--points=N] [--bits=160 --J=40 --Jc=80 --s0=0.1 --send=40 --tol=1e-30] [--mb=16] [--csv=FILE]
                       the options of data/cauchy_horizon.csv's row of that run; the cone data are data/cone_data.csv's
       horizon_wave.py table FILE ...        puts the --csv files together as data/horizon_wave.csv
       horizon_wave.py check [--mutate=closed|ode|g|drop] [--stored]   planted cases (flat space against the closed form; the full
                       solution at D 4 against its replay) and, with --stored, the stored rows
Mutations: closed, the sine of the closed form with a sinh; ode, w off by 1e-6 in the ODE; g, the replay's g scaled by 1 + 1e-6;
drop, the replay without g's 2w component where it has to keep all of g."""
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


def coarse(f, M2):
    """an antiperiodic function on M points of the half period, cut to its odd harmonics below M2 and put on M2 points"""
    M, pi = len(f), gmpy2.const_pi()
    odd = range(1, M2, 2)
    c = [sum((f[j] * gmpy2.cos(pi * k * j / M) for j in range(M)), mp(0)) * 2 / M for k in odd]
    d = [sum((f[j] * gmpy2.sin(pi * k * j / M) for j in range(M)), mp(0)) * 2 / M for k in odd]
    return np.array([sum((a * gmpy2.cos(pi * k * j / M2) + b * gmpy2.sin(pi * k * j / M2) for k, a, b in zip(odd, c, d)), mp(0)) for j in range(M2)], dtype=object)


def tone(f):
    """the first harmonic of an antiperiodic function on M points of the half period, as the complex amplitude of e^{i w tau}"""
    M, pi = len(f), gmpy2.const_pi()
    return sum((f[k] * gmpy2.mpc(gmpy2.cos(pi * k / M), -gmpy2.sin(pi * k / M)) for k in range(M)), Z) * 2 / M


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
        self.mutate = mutate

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

    def advance(self, gfull, h, J):
        g = self.g_of(gfull)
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
    Mb, mutate = int(kw.get("mb", 16)), kw.get("mutate")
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
    specs = [("flat", 1, iw, c1, zero, 0), ("a", 1, iw, c1, Tmean, 1), ("a+", 1, iw, c1, Tmean, lam), ("a-", 1, iw, c1, Tmean, -lam),
             ("b", Mb, Ab, mb0, Tb, 1), ("c", Mb, Ab, mb0, Tc, 1), ("c+", Mb, Ab, mb0, Tc, lam), ("c-", Mb, Ab, mb0, Tc, -lam),
             ("b+", Mb, Ab, mb0, Tb, lam), ("b-", Mb, Ab, mb0, Tb, -lam)]
    if "full" in kw:
        specs.append(("full", M, o.A, o.m0, np.array([[mp(int(i == j)) for j in range(M)] for i in range(M)], dtype=object), 1))
    reps = [Replay(nm, n, A, m, T, mp(l), tol, mutate if nm == "full" else None) for nm, V, A, m, T, l in specs]
    S = o.cone_series(Jc)
    e0 = np.zeros((Jc + 1, 1), dtype=object)
    e0[0, 0] = mp(1)
    gcone = (n - 1) * (S[0] - e0)
    for r in reps:
        r.cone(gcone, Jc, s0)
    s = mp(s0)
    b, m, K, p = (op.horner(A, s) for A in S)
    steps, worst, show = 0, 0.0, min(1.0, 2 * s0)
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
            r.advance(gfull, mp(h), J)
        b, m, K, p = (op.horner(X, mp(h)) for X in A)
        s, steps = s + mp(h), steps + 1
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
    row["subdivided"] = "/".join(f"{r.name}:{r.sub}" for r in reps if r.sub)
    row["worst_constraint"] = f"{worst:.1e}"
    return row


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
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
