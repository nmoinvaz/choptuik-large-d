#!/usr/bin/env python3
"""ball_slice.py: slices of constant time of a stored echoing solution, against the static ball of static_ball.py (#1326, notes/STATIC_BALL.md).

Gauge of the center series (conv_v.py): c = 1 at the center, so t is the proper time of the central observer, tau = -ln(-t), theta = omega tau, x = r e^tau,
u = x^2/n, e = 1/n, y = xi Y = p - m = 2 r Pi, sigma = u Z, p + m = sigma/sqrt n = 2 r Phi, a^2 = 1 + u E/(n - 1), c = alpha/a.  With Pi(0) = e^tau Y(0, theta)/(2 sqrt n)
the ball of the slice has r_c = 1/Pi(0), s = r Pi(0) = sqrt(u) |Y(0)| / 2 (no n in it), and x_c = 2 sqrt n/|Y(0)| is the ball's size in units of the light cone.

State sources (read only): a text state of the center series (M J a omega, then per power of v the harmonics of Y and of Z: center_ladder.read_state), or an
npz of log_colloc.py.  Both give, on G lines theta_g = pi g/G of a half echo, Y, Z, E, c as functions of u.

usage: ball_slice.py check STATE.txt.gz|STATE.npz D SOLUTION [--mutate=omega|cone]   the period against hp/data/solutions_all_D.csv, the Y and Z equations at points of the
                                         lines, the cone's d = 1 - 2 m^2 against data/plateau.csv; exit 1 when one fails
       ball_slice.py slices STATE D SOLUTION OUTDIR         the table of every line: theta, tau, Pi(0), x_c, cone radius, d, and the comparison with the ball
Exit 1 when a check fails."""
import csv
import gzip
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def say(ok, text):
    global bad
    bad += not ok
    print("ok  " if ok else "FAIL", text, flush=True)


def cheb_nodes(N, lo, hi):
    return lo + (hi - lo) * (np.cos(np.pi * np.arange(N + 1) / N) + 1) / 2        # from hi down to lo


def cheb_diff(N):
    """the differentiation matrix on cos(pi i/N), i = 0..N"""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.r_[2, np.ones(N - 1), 2] * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    Dm = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    return Dm - np.diag(Dm.sum(1))


class Lines:
    """G lines theta_g = pi g / G over a half echo; per line the series of Y, Z and the solved E, c on Chebyshev nodes of 0 <= u <= umax"""

    def __init__(s, path, D, G=64, N=400, vmax=None):
        s.D, s.n = float(D), float(D) - 2
        s.e, s.G, s.N = 1 / s.n, G, N
        t = (gzip.open(path, "rt") if path.endswith(".gz") else open(path)).read().split()
        M, J, a = int(t[0]), int(t[1]), float(t[2])
        s.w = float(t[3]) * (1.01 if mutate == "omega" else 1.0)
        s.Delta = 2 * math.pi / float(t[3])
        K = (M + 1) // 2
        assert len(t) == 4 + (J + 1) * 4 * K
        x = np.array(t[4:], float).reshape(J + 1, 2, K, 2)
        s.Yc, s.Zc = (x[:, k, :, 0] + 1j * x[:, k, :, 1] for k in (0, 1))       # coefficient of v^j e^(i mu theta), mu = 1, 3, ..., half of the real field
        s.mu = 2 * np.arange(K) + 1
        s.a, s.J, s.K = a, J, K
        s.vmax = vmax or 1 - 25.0 / J
        vmax = s.vmax
        s.theta = np.pi * np.arange(G) / G
        s.v = cheb_nodes(N, 0.0, vmax)                                              # nodes in v = u/(u + a), from vmax down to 0
        s.u = s.a * s.v / (1 - s.v)
        s.umax = s.u[0]
        s.Dm = cheb_diff(N) * (2 / vmax) * ((1 - s.v) ** 2 / s.a)[:, None]         # d/du on the nodes
        s.solve()

    def series(s, u, theta):
        """Y, Z at u (array) and theta (array of the same shape or scalar), by Horner in v = u/(u + a)"""
        v = u / (u + s.a)
        out = []
        for c in (s.Yc, s.Zc):
            acc = np.zeros(np.broadcast(u, theta).shape + (s.K,), complex)
            for j in range(s.J, -1, -1):
                acc = acc * v[..., None] + c[j]
            out.append(2 * (acc * np.exp(1j * s.mu * np.asarray(theta)[..., None])).real.sum(-1))
        return out

    def solve(s):
        G, N, e = s.G, s.N, s.e
        e1 = e / (1 - e)
        u = s.u
        s.Y, s.Z, s.E, s.c, s.F = (np.zeros((G, N + 1)) for _ in range(5))
        s.Y0 = np.zeros(G)
        for g in range(G):
            Y, Z = s.series(u, np.full(N + 1, s.theta[g]))
            Q = Y * Y + e * u * Z * Z
            A = 2 * e1 * u[:, None] * s.Dm + np.diag(1 + 2 * e1 + e1 * u * Q / 2)
            F = np.linalg.solve(A, Q / 2)
            E = F / (1 - e1 * u * F)
            co = C.chebfit(2 * s.v / s.vmax - 1, E * s.a / (1 - s.v) ** 2, N)       # E du/dv on x = 2v/vmax - 1
            ic = C.chebint(co, lbnd=-1) * s.vmax / 2                                 # integral of E du from u = 0
            s.Y[g], s.Z[g], s.E[g], s.F[g] = Y, Z, E, F
            s.c[g] = np.exp(0.5 * C.chebval(2 * s.v / s.vmax - 1, ic))
            s.Y0[g] = Y[-1]                                                           # the node u = 0
        assert s.u[-1] == 0.0

    def at(s, g, u, name):
        """the field `name` on line g at u (array): Chebyshev interpolation"""
        if not hasattr(s, "_co"):
            s._co = {}
        if (name, g) not in s._co:
            s._co[name, g] = C.chebfit(2 * s.v / s.vmax - 1, getattr(s, name)[g], s.N)
        co = s._co[name, g]
        u = np.asarray(u)
        return C.chebval(2 * (u / (u + s.a)) / s.vmax - 1, co)

    def cone(s, tol=1e-13):
        """x_h(theta_g) with w x_h' = x_h - c(theta, x_h), periodic of period pi (even fields), by Newton on the lines; returns x_h"""
        G = s.G
        k = np.fft.fftfreq(G, 1 / G) * 2                                           # a function of period pi has the harmonics e^(2 i k theta)

        def ddth(f):
            return np.fft.ifft(1j * k * np.fft.fft(f)).real

        def resid(x):
            c = np.array([s.at(g, x[g] ** 2 / s.n, "c") for g in range(G)])
            return s.w * ddth(x) - (x - (c if mutate != "cone" else 0.9 * c))
        x = s.cone_start()
        lim = math.sqrt(0.97 * s.umax * s.n)
        for it in range(60):
            f = resid(x)
            if np.abs(f).max() < tol:
                break
            Jm = np.zeros((G, G))
            h = 1e-7
            for g in range(G):
                d = np.zeros(G)
                d[g] = h
                Jm[:, g] = (resid(x + d) - f) / h
            dx = np.linalg.solve(Jm, f)
            lam = 1.0
            while lam > 1e-4:
                y = np.clip(x - lam * dx, 0.3, lim)
                if np.abs(resid(y)).max() < np.abs(f).max():
                    break
                lam /= 2
            x = y
        s.xh = x
        s.cone_resid = np.abs(resid(x)).max()
        return x

    def cone_start(s, periods=10, sub=4):
        """x_h at the lines by RK4 of w x' = x - c backward over `periods` half echoes (the backward direction contracts), c between lines by its harmonics in theta"""
        G = s.G
        xs = np.linspace(0.3, math.sqrt(0.97 * s.umax * s.n), 500)
        cg = np.array([s.at(g, xs ** 2 / s.n, "c") for g in range(G)])
        ch = np.fft.rfft(cg, axis=0) / G
        k = np.arange(ch.shape[0])
        wgt = np.where((k == 0) | (2 * k == G), 1.0, 2.0)

        def c_of(th, x):
            i = np.interp(x, xs, np.arange(len(xs)))
            i0 = int(min(max(math.floor(i), 0), len(xs) - 2))
            f = i - i0
            h = ch[:, i0] * (1 - f) + ch[:, i0 + 1] * f
            return float((wgt * h * np.exp(2j * k * th)).sum().real)

        def rhs(t, x):
            return (x - c_of(t, x)) / s.w
        x, th, dth = 2.0, periods * math.pi, -math.pi / G / sub
        out = np.zeros(G)
        for i in range(periods * G * sub):
            k1 = rhs(th, x)
            k2 = rhs(th + dth / 2, x + dth / 2 * k1)
            k3 = rhs(th + dth / 2, x + dth / 2 * k2)
            k4 = rhs(th + dth, x + dth * k3)
            x += dth / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            th += dth
            if i >= (periods - 1) * G * sub and (i + 1) % sub == 0:
                out[int(round((th % math.pi) / math.pi * G)) % G] = x
        return out

    def derived(s):
        """at the cone: m = (sigma/sqrt n - y)/2, d = 1 - 2 m^2 (the plateau's measure); needs cone() first"""
        out = []
        for g in range(s.G):
            u = s.xh[g] ** 2 / s.n
            y = math.sqrt(u) * s.at(g, u, "Y")
            sg = u * s.at(g, u, "Z")
            out.append((sg / math.sqrt(s.n) - y) / 2)
        s.m_cone = np.array(out)
        s.d_cone = 1 - 2 * s.m_cone ** 2
        return s.d_cone


def residual_check(L, n_pts=5):
    """the Y and Z equations of conv_v.py at points of u, with delta = u d/du by the Chebyshev matrix and d/dtheta from the harmonics"""
    e = L.e
    worst = 0.0
    inner = (L.u > 0.005) & (L.u < 0.9 * L.umax)
    inner = inner & (L.u < 1.0)
    for g in range(0, L.G, max(1, L.G // 6)):
        u = L.u
        Y, Z, E, c = (getattr(L, k)[g] for k in ("Y", "Z", "E", "c"))
        h = 1e-5
        tp, tm = (L.series(u, np.full(len(u), L.theta[g] + d)) for d in (h, -h))
        Yt, Zt = [(a - b) / (2 * h) for a, b in zip(tp, tm)]
        dY, dZ = u * (L.Dm @ Y), u * (L.Dm @ Z)
        r1 = Y + 2 * dY + L.w * Yt - c * (Z + e * (Z + 2 * dZ + u * E * Z))
        r2 = 2 * Z + 2 * dZ + L.w * Zt - c * (2 * (L.Dm @ Y) + E * Y)
        worst = max(worst, np.abs(r1[inner]).max(), np.abs(r2[inner]).max())
    return worst


def reference_delta(D, solution):
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["best"] == "1" and float(r["D"]) == float(D) and int(r["solution"]) == int(solution):
            return float(r["Delta"])


def plateau_row(D, solution):
    for r in csv.DictReader(open(os.path.join(HERE, "data", "plateau.csv"))):
        if float(r["D"]) == float(D) and int(r["solution"]) == int(solution):
            return r


def check(path, D, solution):
    L = Lines(path, D)
    ref = reference_delta(D, solution)
    say(abs(L.Delta - ref) < 1e-5, f"period {L.Delta:.9f} against solutions_all_D.csv {ref:.9f}: {L.Delta - ref:+.1e}")
    r = residual_check(L)
    say(r < 1e-4, f"the Y and Z equations of conv_v.py at points of 7 lines, 0.005 < u < 1: largest residual {r:.1e} (|Y| up to 5.4)")
    L.cone()
    say(L.cone_resid < 1e-9, f"the cone w x' = x - c: residual {L.cone_resid:.1e}, x_h from {L.xh.min():.4f} to {L.xh.max():.4f}")
    d = L.derived()
    row = plateau_row(D, solution)
    if row:
        say(abs(d.min() - float(row["dmin"])) < 2e-4, f"least d on the cone {d.min():.5f} against plateau.csv {float(row['dmin']):.5f}")
    return L


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
    args = [a for a in sys.argv[1:] if not a.startswith("--")][1:]
    if cmd == "check":
        check(args[0], args[1], args[2])
    else:
        sys.exit(__doc__)
    print("PASS" if not bad else f"{bad} FAILED")
    sys.exit(bad > 0)
