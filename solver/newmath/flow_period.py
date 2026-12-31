#!/usr/bin/env python3
"""Periods of discretely self-similar solutions from the flow of one function (notes/FLOW_PERIOD.md, #1326).

The program is the Rust crate solver/newmath/flow_period (its README has the commands). This script makes its starts and checks its
solutions. Run from the repository's root as `python3 solver/newmath/flow_period.py CMD`.

  start IN OUT [--pieces=20] [--bin=PROGRAM]   a start from a stored state (.rts) or from a saved solution of the Python flow programs
                                               (.npz with h, n, N, X, H)
"""
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
BIN = os.path.expanduser(KW.get("bin", os.path.join(HERE, "flow_period", "target", "release", "flow_period")))
CHEB = np.polynomial.chebyshev


def points(n):
    return -np.cos(np.pi * np.arange(n) / (n - 1))


def bary(z, f):
    """the polynomial through f at points(len(f)), at each z"""
    w = (-1.0)**np.arange(len(f))
    w[0] /= 2
    w[-1] /= 2
    d = np.atleast_1d(z)[:, None] - points(len(f))
    hit = np.abs(d) < 1e-15
    d[hit] = 1
    c = w / d
    v = c @ f / c.sum(1)
    i, k = np.where(hit)
    v[i] = f[k]
    return v


def primitive(n):
    """the matrix that integrates from the first of points(n)"""
    x = points(n)
    w = (-1.0)**np.arange(n)
    w[0] /= 2
    w[-1] /= 2
    d = x[:, None] - x + np.eye(n)
    D = w / w[:, None] / d
    D -= np.diag(D.sum(1))
    B = D.copy()
    B[0] = np.eye(n)[0]
    inv = np.linalg.inv(B)
    inv[:, 0] = 0
    return D, inv


class Stored:
    """H = phi + (2/n) r phi_r on the light rays u = const of a state of the solver solver/rt, as a function of X = r/R"""
    N = 24  # points in xi between two nodes

    def __init__(s, path):
        import reversal_core as rc
        Q, rt_limit, s.rs, _ = rc.readers()
        from rt_shoot_check import Eqs, unpack_z
        from scipy.integrate import solve_ivp
        st = rt_limit.load_state(path)
        s.D, s.mu, s.Delta = float(st["D"]), st["mu"], st["Delta"]
        s.n, s.h, s.a = s.D - 2, s.Delta / 2, s.Delta / 4 / math.pi
        # at the center the lapse is p(t) exp(-a t) and T = q(t) exp(-a t)
        nq = Q.NQ
        t = 2 * np.pi * np.arange(nq) / nq
        p = np.exp(-.5 * Q.trig(Q.antiderivative(st["f"]["d3"][0.0]), t, 2 * np.pi))
        s.k = np.fft.fftfreq(nq, 1 / nq)
        s.ph = np.fft.fft(p) / nq
        s.qh = s.ph / (s.a - 1j * s.k)
        F = -s.rs.fourier(st["f"]["d4"][0.0], t, True) / 2 * s.series(s.qh, t) / s.series(s.ph, t)
        lnT = np.log(s.series(s.qh, t))
        rate = np.fft.ifft(1j * s.k * np.fft.fft(lnT)).real - s.a
        s.kk = s.k + .5
        s.cph = np.fft.fft(F * rate / math.sqrt(2) * np.exp(-.5j * t)) / nq / (1j * s.kk)  # phi at the center
        head, parts = s.rs.read(path)
        cen, node, _, mu = unpack_z(head, parts)
        eq = Eqs(head["D"], mu, head["M"])
        xi = [0.0] + list(head["nodes"]) + [.988]
        c = (points(s.N) + 1) / 2
        s.x, s.y, s.worst = [], [], 0.0
        for i in range(len(xi) - 1):
            x = xi[i] + (xi[i + 1] - xi[i]) * c
            if i == 0:
                y = [None] + [eq.centre(cen, v)[0].reshape(7, -1) for v in x[1:]]
            else:
                y0 = node[i - 1].reshape(7, -1)
                y = [y0] + list(solve_ivp(eq.rhs, (x[0], x[-1]), y0.ravel(), method="DOP853", rtol=1e-12, atol=1e-13, t_eval=x[1:]).y.T.reshape(-1, 7, head["M"]))
            if i < len(node):
                s.worst = max(s.worst, np.abs(y[-1] - node[i].reshape(7, -1)).max())
            s.x.append(x)
            s.y.append(y)
        cone = Q.cone_rt(st)
        m = len(cone.V)
        s.tc = 2 * np.pi * np.arange(-m, 3 * m) / m
        s.lnR = np.concatenate([cone.u - k * s.h for k in (-1, 0, 1, 2)])
        s.D_, s.I_ = primitive(s.N)

    def series(s, c, t):
        return (np.exp(1j * np.outer(np.atleast_1d(t), s.k)) @ c).real

    def ray(s, clock):
        """ln X (X in the first piece) and H at the points of each piece, on the ray that meets the past light cone at ln R = -clock"""
        t0 = np.interp(clock, -(s.lnR - s.lnR[len(s.lnR) // 4]), s.tc) - math.log(2) / s.mu
        lap = (np.exp(-s.a * t0) * s.series(s.ph, t0))[0]
        f, mu, L, out = s.rs.fourier, s.mu, 0.0, []
        for i, (x, ys) in enumerate(zip(s.x, s.y)):
            plus, qv = np.full(s.N, mu), np.zeros(s.N)
            for j, v in enumerate(x):
                if v > 0:
                    t = np.array([(t0 + math.log1p(v) / mu) % (4 * np.pi)])
                    plus[j] = mu - v * f(ys[j][1], t, False)[0]
                    qv[j] = v * f(ys[j][5], t, True)[0] / plus[j]
            c = (x[-1] - x[0]) / 2
            if i == 0:
                g = np.empty(s.N)
                g[1:] = (plus[1:] / (mu * (1 + x[1:])) - 1) / x[1:]
                g[0] = np.polyfit(x[1:7], g[1:7], 5)[-1]
                a = s.I_ @ (g * c)
                lr = np.r_[-np.inf, math.log(lap / mu) + np.log(x[1:]) + a[1:]]
            else:
                lr = L + s.I_ @ (plus / (x * mu * (1 + x)) * c)
            L = lr[-1]
            out.append((x, lr, qv))
        # from the last point to the cone xi = 1 by polynomials
        x, lr, qv = out[-1]
        z = lambda v: 2 * (v - x[0]) / (x[-1] - x[0]) - 1
        cq, cl = CHEB.chebfit(z(x), qv, 14), CHEB.chebfit(z(x), lr, 14)
        xs = x[-1] + (1 - x[-1]) * (points(s.N) + 1) / 2
        out.append((xs, CHEB.chebval(z(xs), cl), CHEB.chebval(z(xs), cq)))
        lrc, phi, res = out[-1][1][-1], (np.exp(1j * t0 * s.kk) @ s.cph).real, []
        for i, (x, lr, qv) in enumerate(out):
            w = qv / math.sqrt(2)
            if i == 0:
                key = np.r_[0, np.exp(lr[1:] - lrc)]
                p1 = np.r_[0, w[1:] / key[1:]]
                p1[0] = np.polyfit(key[1:8], p1[1:8], 6)[-1]
                g = p1 * (s.D_ @ key)
            else:
                key = lr - lrc
                g = w * (s.D_ @ key)
            p = phi + s.I_ @ g
            phi = p[-1]
            res.append((key, p + 2 / s.n * w))
        return res

    def __call__(s, clock):
        res = s.ray(clock)

        def H(X):
            X = np.minimum(np.atleast_1d(X), 1.0)
            out = np.empty(len(X))
            left = np.ones(len(X), bool)
            for i, (key, h) in enumerate(res):
                top = key[-1] if i == 0 else math.exp(key[-1])
                m = left & ((X <= top) | (i == len(res) - 1))
                left &= ~m
                if m.any():
                    v = X[m] if i == 0 else np.log(X[m])
                    lo, hi = np.full(len(v), -1.0), np.ones(len(v))
                    for _ in range(54):
                        mid = (lo + hi) / 2
                        up = bary(mid, key) < v
                        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
                    out[m] = bary((lo + hi) / 2, h)
            return out
        return H


class Saved:
    """a solution saved by the Python flow programs: X and H of each piece, domains of N points (the first in X, the others in ln X)"""

    def __init__(s, path):
        z = np.load(path, allow_pickle=True)
        s.n, s.h, s.N = float(z["n"]), float(z["h"]), int(z["N"])
        s.X, s.H = [np.asarray(v, float) for v in z["X"]], [np.asarray(v, float) for v in z["H"]]
        s.S, s.D = len(s.H), s.n + 2

    def __call__(s, clock):
        j = clock / s.h * s.S
        if abs(j - round(j)) > 1e-9:
            sys.exit(f"this file has {s.S} pieces: ask for --pieces={s.S}")
        X, H = s.X[round(j)], s.H[round(j)]

        def f(x):
            x = np.minimum(np.atleast_1d(x), 1.0)
            out = np.empty(len(x))
            for a in range(0, len(X) - 1, s.N - 1):
                b = slice(a, a + s.N)
                g = (lambda v: v) if a == 0 else np.log
                m = (x <= X[b][-1] * (1 + 1e-14)) & ((x > X[a]) | (a == 0))
                if m.any():
                    lo, hi = g(X[a]) if a else 0.0, g(X[b][-1])
                    out[m] = bary(2 * (g(x[m]) - lo) / (hi - lo) - 1, H[b])
            return out
        return f


def start(src, out):
    s = Stored(src) if src.endswith(".rts") else Saved(src)
    S = int(KW.get("pieces", getattr(s, "S", 20)))
    g = subprocess.run([BIN, "grid", f"d={s.D!r}", "j=14"], capture_output=True, text=True, check=True).stdout.split("\n")
    X = np.array([float(v) for v in g[2:] if v])
    spec = g[0].split()
    xs, K = float(spec[7]), int(spec[8])
    rows = ["flow 1", f"{s.D - 2!r} 0", f"{float(s.h)!r} 0 {S}", g[0]]
    y = -.2 - .2 * np.cos(np.pi * np.arange(60) / 59)
    for j in range(S):
        f = s(j * s.h / S)
        c = CHEB.chebfit(y / .2 + 1, f(np.exp(y)), 10)  # near the cone a polynomial in ln X, as Taylor coefficients
        p = np.polynomial.Chebyshev(c, domain=[-.4, 0]).convert(kind=np.polynomial.Polynomial, domain=[-1, 1], window=[-1, 1]).coef
        b = np.zeros(K + 1)
        b[:len(p)] = p * xs**np.arange(len(p))
        rows += [g[1]] + [f"{float(v)!r} 0" for v in np.r_[f(X), b]]
    open(out, "w").write("\n".join(rows) + "\n")
    print(f"{out}: D {s.D:g}, period {2 * s.h:.12f}, {S} pieces")


if __name__ == "__main__":
    {"start": lambda: start(*ARGS[1:3])}[ARGS[0]]()
