#!/usr/bin/env python3
"""The small wave left on the light cone between two reversals (notes/REST_WAVE.md, #1326).

A rest is a wedge of the flat plane X = sqrt(n) ln r, T = sqrt(2n) |phi| (n = D - 2, s = sqrt(n+1), w0 = 2 arcoth s, h half a period,
d = n h/2). O, the fixed point of the half period's boost, is the origin; the reversal lines are T cosh(w0/2) -+ X sinh(w0/2) = d and the light
cone is X = -T. The leftover is dy = y - 1 less the exact tails of both reversals, y = (n-1)(1/|grad r|^2 - 1). Through the whole chain
Psi = (-1)^j r^(n/2) dy obeys
    Psi_TT = Psi_XX + [2 - n/4 + sum_j V(chi_j)] Psi,   V = sech^2/4 - 2 (ln u)'',  u = sqrt(cosh)(1 + sinh atan sinh),   chi_j the distance to line j.

Run from the repository's root as `python3 solver/newmath/rest_wave.py CMD`. A CMD exits 1 when a bar is missed, and each --mutate= must exit 1.

  master  [--mutate=well|sign]        the equation above against the linearized field equations through one exact reversal
  march   [--mutate=start]            the numbers of `carry`: against the Bessel function without the reversal lines, and against a finer run with them
  plane   DIR [--mutate=origin|mass]  the states on that plane: the place of the reversal lines, and the wave equation in the open rest
  tail    DIR [--mutate=rate|reverse] the leftover near the core against the self-similar solution of the center's momentary rate, nothing fitted
  carry   DIR [--mutate=mass|depth|swap] [--period=1.03]  the leftover near the core carried to the light cone by the equation, against the leftover there;
                                      with --period the equation repeats after another period than the solution's (no rows are written)
  cone    DIR                         the core's tail read directly on the light cone, the places of its zeros, and the front of the core's reversal.
                                      Exits 1: it meets the cone only below D 3.5
  count   DIR [--mutate=origin]       turns of the wave from the light cone to its first zero outside the core, less the solution's number
  free    DIR [--mutate=mass]         is a half period singled out when the center's rate is free? Exits 0 when it is NOT
  push    DIR BG                      the push F_m on the light rings against the wave's part with m turns (BG: samples by ring_resonance.py sample)
  blind   DIR                         carry, tail and count on the states kept back: solution 4 at D 3.15 to 3.2 and solution 5 at D 6 to 7.5
  plot    [--check]                   rest_wave.svg from rest_wave.csv and rest_wave_curves.csv

DIR holds the raw folders that reversal_core.py lists, with I1326-lowd-mm5, I1326-low4-mm5, I1326-low5-mm5 and I1326-s4low-win2. The rows go to
rest_wave.csv, the curves of the picture to rest_wave_curves.csv. Float64, the quoted fits in double-double (solver/proof/la.py)."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV, CURVES, SVG = (os.path.join(HERE, f) for f in ("rest_wave.csv", "rest_wave_curves.csv", "rest_wave.svg"))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
PERIOD = float(KW.get("period", 1))
FIELDS = ["table", "D", "solution", "at", "name", "value"]
TABLES = ("master", "plane", "tail", "carry", "cone", "count", "free", "push", "blind")
WINDOW = (0.27, 0.72)   # part of a rest on the light cone that is compared, from one reversal's center to the next
RING = (0.35, 0.60)     # the ring near the core that is carried, in units of b
CUT = 2.5               # least distance of a used point from a reversal line
SHOWN = ((4, 3.5), (4, 5.0), (5, 6.5))   # solution and D of the curves in the picture
NOISE = 0.05            # assumed error of the ring's data, relative to their rms: the square of the wave is left out

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path[:0] = [HERE, os.path.join(ROOT, "solver", "proof")]
import reversal_chain as chain  # noqa: E402
import reversal_core as core  # noqa: E402
import la  # noqa: E402
sys.argv = argv

S4LOW, S4, S3LOW, S3, S5 = ("I1326-s4low-win2/walk/", "I1326-low4-mm5/s4walk/", "I1326-lowd-mm5/rt/rtwalk/s3/M192/", "I1326-lowd-mm5/rt/rtwalk/s3/M96/", "I1326-low5-mm5/walk/")
STATES = {(4, 4.0): "I1326-quiet-mm5/s4_D4_M192.rts", (3, 4.0): "I1326-quiet-mm5/s3_D4_M128.rts", (3, 3.5): "I1326-lowd-mm5/rt/rtwalk/M192_oldnodes/3.5.rts"}
STATES |= {(4, float(D)): f"{S4LOW}M{M}/{D}.rts" for M, Ds in ((160, "3.225 3.35 3.45 3.5 3.6 3.7 3.8"), (192, "3.25 3.3 3.4")) for D in Ds.split()}
STATES |= {(4, float(D)): f"{S4}{f}/{D}.rts" for f, Ds in (("fine128b", "3.9 4.1 4.2 4.3 4.4 4.5"), ("M128", "4.6 4.7 4.8 4.9 5 5.18 5.3 5.5")) for D in Ds.split()}
STATES |= {(3, float(D)): f"{f}{D}.rts" for f, Ds in ((S3LOW, "3.2 3.3 3.4 3.6"), (S3, "3.8 4.1 4.28 4.4 4.55 4.7 4.85 5 5.4")) for D in Ds.split()}
BLIND = {(4, 3.15): S4LOW + "M160/3.15.rts", (4, 3.175): S4LOW + "M160/3.175.rts", (4, 3.2): S4LOW + "M192/3.2.rts",
         (5, 6.0): "I1326-low5-mm5/two128/6.a.rts", (5, 6.25): S5 + "M128/6.25.rts", (5, 6.5): "I1326-low5-mm5/two96/6.5.a.rts",
         (5, 7.0): S5 + "M96/7.rts", (5, 7.5): S5 + "M96/7.5.rts"}


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def rows_of(table):
    return [r for r in csv.DictReader(open(CSV)) if r["table"] == table]


def save(table, rows):
    if MUT or PERIOD != 1:
        return
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] != table] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old + [dict(zip(FIELDS, (table,) + r)) for r in rows], key=lambda r: TABLES.index(r["table"])))


def save_curves(rows):
    """the states drawn in the picture; rows of the others stay as they are"""
    if MUT or PERIOD != 1:
        return
    rows = [r for r in rows if (r[1], float(r[0])) in SHOWN]
    old = list(csv.reader(open(CURVES)))[1:] if os.path.exists(CURVES) else []
    done = {(r[0], str(r[1])) for r in rows}
    with open(CURVES, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["D", "solution", "place", "leftover", "carried", "core_carried"])
        w.writerows(sorted([r for r in old if (r[0], r[1]) not in done] + [[str(v) for v in r] for r in rows], key=lambda r: (int(r[1]), float(r[0]), float(r[2]))))


# the master equation

def well(c):
    """V(chi), real or complex argument"""
    c = np.asarray(c)
    S, C = np.sinh(c), np.cosh(c)
    if MUT == "well":
        return 0.25 / C**2
    gd = 2 * np.arctan(np.tanh(c / 2))
    f = 1 + S * gd
    f1, f2 = C * gd + S / C, S * gd + 1 + 1 / C**2
    return (0.25 / C**2 - 2 * (0.5 / C**2 + f2 / f - (f1 / f)**2)) * (-1 if MUT == "sign" else 1)


def master():
    """the matrix that takes (e^(-i Om chi), e^(i Om chi)) before a reversal to after it: solved field equations against the master equation"""
    from scipy.integrate import solve_ivp
    import period_closure as pc
    rows, worst = [], 0.0
    for n in (1.4, 2.0, 3.0, 4.0):
        for K in (1.3, 1.5, 2.0):
            M, Om = pc.scatter(n, K)
            X, cols = 14.0, []
            for side in (-1j, 1j):
                y = solve_ivp(lambda c, z: [z[1], (well(c) - Om**2) * z[0]], (-X, X), [np.exp(-side * Om * X), side * Om * np.exp(-side * Om * X)],
                              method="DOP853", rtol=1e-12, atol=1e-14).y[:, -1]
                a, b = (y[0] + 1j * y[1] / Om) / 2 * np.exp(1j * Om * X), (y[0] - 1j * y[1] / Om) / 2 * np.exp(-1j * Om * X)
                cols.append((-a, -b))  # Psi changes sign against r^(n/2) dy at each reversal
            N = np.array(cols).T
            miss = max(abs(N[0, 0] - M[0, 0]) / abs(M[0, 0]), abs(N[0, 1] - M[0, 1]) / abs(M[0, 0]))
            worst = max(worst, miss)
            rows.append((f"{n + 2:g}", "", f"{K:g}", "miss", f"{miss:.2e}"))
            print(f"n {n:g} K {K:g}: passes with {complex(M[0, 0]):.5f}, master equation {complex(N[0, 0]):.5f}; reflected {complex(M[0, 1]):.5f}, {complex(N[0, 1]):.5f}")
    save("master", rows)
    return 0 if verdict(worst < 1e-3, f"the master equation carries a wave through one reversal as the field equations do, worst miss {worst:.1e} (bar 1e-3)") else 1


# a solved state on the plane

class Rest:
    def __init__(self, directory, key, path, deep=None):
        core.STATES[key] = path
        S = self.S = core.State(directory, key)
        self.k, self.D, n = key[0], S.D, S.D - 2
        assert abs(S.D - key[1]) < 1e-6
        self.n, self.s, self.h = n, math.sqrt(n + 1), S.h
        self.w0, self.d = 2 * math.atanh(1 / self.s), n * S.h / 2
        self.mu, self.m = self.d / self.w0, math.sqrt((2.0 if MUT == "mass" else 2 - n / 4))
        top = max(x for x in S.st["nodes"])
        nodes = [round(float(x), 3) for x in (np.arange(0.06, 0.90, 0.02) if deep is None else deep) if x < top]
        S.deepen(nodes)
        self.nodes = nodes + [float(x) for x in S.st["nodes"] if x > max(nodes)]
        Q, _, self.rs, _ = core.readers()
        Q.NQ = chain.NQ
        self.phi, self.lnr, self.g = chain.on_cone(Q, S.st)
        i = int(np.argmax(np.abs(self.g)))
        self.up = np.sign(self.g[i])
        # on_cone's ln r has mean 0 over [0, 2 pi), State.lnr has mean level - h/2
        self.fixed = self.lnr[i] - (0 if MUT == "origin" else self.h / 2) + S.level(1.0) - self.up * self.phi[i] + self.d * self.s / n
        self.grid = 2 * np.pi * np.arange(chain.NQ) / chain.NQ
        center = chain.anti(self.rs.fourier(S.st["f"]["d4"][0.0], self.grid, True) / 2)
        self.b = chain.distance(float(np.abs(center).max()), 2 * self.h, self.D)
        self._center(center)

    def _spline(self, f, t, anti):
        from scipy.interpolate import CubicSpline
        turn = np.floor(t / (2 * np.pi))
        v = CubicSpline(np.append(self.grid, 2 * np.pi), np.append(f, -f[0] if anti else f[0]))(t - 2 * np.pi * turn)
        return (-1.0)**turn * v if anti else v

    def _center(self, field):
        """the center's path in a rest: ln T (as ln r on the plane, r = T) and the rate F against the field f, which rises"""
        S, t = self.S, np.linspace(-4 * np.pi, 6 * np.pi, 40001)
        f = -self.up * self._spline(field, t, True)
        clock = np.interp(self.grid, S.t, S.lnT) + S.Delta / (4 * np.pi) * self.grid
        L = self._spline(clock, t, False) - S.Delta / (4 * np.pi) * t + math.log(S.mu) - self.fixed  # near the center r = (T_u - T_v)/2 = mu xi e^..
        turns = np.where(np.diff(np.sign(np.gradient(f))) != 0)[0]
        a, b = min(((a + 1, b) for a, b in zip(turns, turns[1:]) if f[b] > f[a]), key=lambda ab: abs(L[ab[0]] + self.s * f[ab[1]] - self.h / 2))
        self.path = f[a:b + 1], L[a:b + 1], -np.gradient(f[a:b + 1], L[a:b + 1])

    def line(self, x, t):
        """X, T, y and the field f at depth x and times t"""
        S, n, rn = self.S, self.n, math.sqrt(self.n)
        s2, d2, s4, d4, om = (self.rs.fourier(S.st["f"][nm][x], self.grid, nm in ("s4", "d4")) for nm in ("s2", "d2", "s4", "d4", "w"))
        f = -self.up * self._spline(chain.anti((d4 - x * s4) / 2), t, True)
        y = (n - 1) * ((S.mu + x * (om - s2) / 2)**2 / ((S.mu - x * (s2 + d2) / 2) * (S.mu - x * (s2 - d2) / 2)) - 1)
        lnr = np.array(S.lnr(t % (2 * np.pi), x)) - self.h * np.floor(t / (2 * np.pi))
        return rn * (lnr - self.fixed), rn * f + self.d * self.s / rn, self._spline(y, t, False), f

    def dist(self, X, T):
        """distance from the last and to the next reversal line"""
        c, s = self.s / math.sqrt(self.n), 1 / math.sqrt(self.n)
        return T * c - X * s - self.d, self.d - T * c - X * s

    def left(self, y, a, b):
        return y - 1 - tail_y(a, self.n) - tail_y(b, self.n)

    def points(self, cut=CUT, nt=3001):
        """rows zeta = ln(T - X), R = X^2 - T^2, u = Psi (T - X)^mu, X, dy, f, a, b, xi at every depth, farther than cut from both lines"""
        t, out = np.linspace(-2 * np.pi, 4 * np.pi, nt), []
        for x in self.nodes:
            X, T, y, f = self.line(x, t)
            a, b = self.dist(X, T)
            ok = (a > cut) & (b > cut) & (X < 0) & (X * X > T * T) & (np.gradient(f) > 0)
            if ok.sum() > 2:
                X, T, f, a, b = X[ok], T[ok], f[ok], a[ok], b[ok]
                dy, z = self.left(y[ok], a, b), np.log(T - X)
                out.append(np.stack([z, X * X - T * T, dy * np.exp(math.sqrt(self.n) * X / 2 + self.mu * z), X, dy, f, a, b, np.full(X.size, x)]))
        return np.concatenate(out, 1)

    def cone(self):
        """one rest on the light cone: place from the center of one reversal to the next, ln(2T), the leftover of 1 - |g|, the two tails"""
        g, ph = (np.concatenate([v * (-1)**j for j in range(4)]) for v in (self.g, self.phi))
        f = -self.up * ph
        T = math.sqrt(self.n) * f + self.d * self.s / math.sqrt(self.n)
        a, b = self.dist(-T, T)
        j = np.where((a > 1.2) & (b > 1.2) & (np.gradient(f) > 0))[0]
        j = j[:np.argmax(np.diff(j) > 1) + 1] if (np.diff(j) > 1).any() else j
        T, e = T[j], 1 - np.abs(g[j])
        tau = (T - self.d * math.exp(-self.w0 / 2)) / math.sqrt(self.n) + math.log(2) / self.n
        tails = sum(tail_g(self.s, self.h, tau))
        return tau / self.h, np.log(2 * T), e - tails, tails, f[j]

    def core_tail(self, f, lnr, rate="moment"):
        """y - 1 of the self-similar solution at points of field f and ln r - fixed, with the center's rate when its field was f; z and F"""
        fc, L, F = self.path
        z, F = lnr - np.interp(f, fc, L), np.interp(f, fc, F)
        if rate == "mean":
            F = np.full_like(F, 2 * fc[-1] / self.h)
        return phi_tail(self.n, F, z), z, F


def tail_y(a, n):
    """y - 1 of an exact reversal at the distance a = ln cosh chi + ln 2"""
    c = np.arccosh(np.maximum(1, np.exp(np.minimum(a, 40) - math.log(2))))
    return np.where(a > 18, -4 * np.exp(-2 * a), n * n / (n + 1 - np.tanh(c)**2) - n)


def tail_g(s, h, tau):
    """1 - |g| of the exact reversals centered at tau = 0 (long after it) and at tau = h (long before it)"""
    z = np.linspace(-17, 17, 100001)
    L = np.logaddexp(z, -z)
    up, down = z - L + math.log(2), -z - L + math.log(2)

    def clock(p, q, g):
        return p / (2 * (s - 1)) - q / (2 * (s + 1)) - np.log(s + g) / (s * s - 1)
    t = clock(up, down, np.tanh(z)) - clock(math.log1p(-1 / s), math.log1p(1 / s), -1 / s)
    return np.exp(np.interp(tau, t, down)), np.exp(np.interp(tau - h, t, up))


TAILS = {}


def member_tail(n, k):
    """z and y - 1 along the self-similar solution of rate k: z = ln(r/T) at equal field, T the center's time left"""
    key = round(n, 6), round(k / 0.02)
    if key not in TAILS:
        k = key[1] * 0.02
        _, s, q1, q2 = core.orbit(n, k, lmax=40.0)
        TAILS[key] = s - np.concatenate([[0], np.cumsum((q2[1:] + q2[:-1]) / 2 * np.diff(s))]) / k, k * (q1 + q2) - q1 * q2 - 1
    return TAILS[key]


def phi_tail(n, F, z):
    out = np.empty(len(z))
    for i, (f, x) in enumerate(zip(np.clip(F, 1.06, 8.0), z)):
        lo = math.floor(f / 0.02)
        w = f / 0.02 - lo
        out[i] = (1 - w) * np.interp(x, *member_tail(n, lo * 0.02)) + w * np.interp(x, *member_tail(n, (lo + 1) * 0.02))
    return out


# the wave that is regular at the light cone and repeats under the boost, marched from the cone inward

class March:
    """d_R (u_z - mu u + R u_R) + M^2 u / 4 = 0 for u = Psi p^mu, z = ln p, p = T - X, R = X^2 - T^2, u(z + w0) = -u(z)"""

    def __init__(self, D, h, Rmax, N=80, steps=36, order=44, part=0.45, lines=True, most=0.006):
        n, s = D - 2, math.sqrt(D - 1)
        self.n, self.w0, self.d = n, 2 * math.atanh(1 / s), n * h / 2
        self.mu, self.m2, self.N, self.lines, self.most = self.d / self.w0, 2.0 if MUT == "mass" else 2 - n / 4, N, lines, most
        self.zeta = math.log(2 * self.d) - self.w0 / 2 + self.w0 * np.arange(N) / N
        self.k = np.fft.fftfreq(N, 1 / N) + 0.5
        E = np.exp(2j * np.pi * np.outer(np.arange(N) / N, self.k))
        self.back = np.conj(E.T) / N
        self.A = ((E * (2j * np.pi * self.k / self.w0)) @ self.back).real - self.mu * np.eye(N)
        far = math.exp(-2 * self.w0)
        R0 = part * min(3.94 * self.d, 4 * self.d**2 * far * (1 - far))  # the nearest poles of V, of the lines near by and of line j = 2
        J, r = 128, 1.6 * R0
        W = np.array([self.mass(x) for x in r * np.exp(2j * np.pi * np.arange(J) / J)])
        c = (np.fft.fft(W, axis=0) / J).real / r**np.arange(J)[:, None]
        U = [np.eye(N)]
        for q in range(1, order + 1):  # Taylor series at the cone
            U.append(np.linalg.solve(q * (self.A + q * np.eye(N)), -sum(c[q - 1 - i][:, None] * U[i] for i in range(q)) / 4))
        u = sum(U[i] * R0**i for i in range(order + 1))
        v = self.A @ u + sum(i * U[i] * R0**i for i in range(1, order + 1))
        self.grid = [(math.log(R0), u, v - self.A @ u)]
        for l1 in np.linspace(math.log(R0), math.log(Rmax * 1.02), steps)[1:]:
            u, v = self.step(u, v, self.grid[-1][0], l1)
            self.grid.append((l1, u, v - self.A @ u))

    def mass(self, R):
        """m^2 and the wells of the reversal lines j = -2..2 at every zeta (lines farther off are 1e-6 of it)"""
        p, j = np.exp(self.zeta), (0.5 - np.arange(-2, 3))[:, None]
        c = (p * np.exp(self.w0 * j) - R / p * np.exp(-self.w0 * j)) / 2 - self.d
        return self.m2 + self.lines * well(np.where(np.abs(c) > 30, 30, c)).sum(0)

    def step(self, u, v, l0, l1):
        K = max(1, math.ceil((l1 - l0) / self.most))
        H, A = (l1 - l0) / K, self.A

        def rate(l, u, v):
            return v - A @ u, -(math.exp(l) / 4 * self.mass(math.exp(l)))[:, None] * u
        for i in range(K):
            l = l0 + i * H
            a = rate(l, u, v)
            b = rate(l + H / 2, u + H / 2 * a[0], v + H / 2 * a[1])
            c = rate(l + H / 2, u + H / 2 * b[0], v + H / 2 * b[1])
            e = rate(l + H, u + H * c[0], v + H * c[1])
            u, v = u + H / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]), v + H / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        return u, v

    def rows(self, z, R):
        """the matrix from the cone's values u(zeta, 0) to u at the points (z, R)"""
        E = (np.exp(2j * np.pi * np.outer((z - self.zeta[0]) / self.w0, self.k)) @ self.back)
        lR, U, dU = (np.array([g[i] for g in self.grid]) for i in range(3))
        x = np.log(R)
        i = np.clip(np.searchsorted(lR, x) - 1, 0, len(lR) - 2)
        H = lR[i + 1] - lR[i]
        q = (x - lR[i]) / H
        w = np.stack([2 * q**3 - 3 * q * q + 1, (q**3 - 2 * q * q + q) * H, 3 * q * q - 2 * q**3, (q**3 - q * q) * H])
        return np.array([(e @ (a * U[c] + b * dU[c] + f * U[c + 1] + g * dU[c + 1])).real for e, c, a, b, f, g in zip(E, i, *w)])

    def modes(self, K):
        c = 2 * np.pi * np.outer((self.zeta - self.zeta[0]) / self.w0, np.arange(K) + 0.5)
        return np.concatenate([np.cos(c), np.sin(c)], 1)

    def tilt(self, c, z):
        """1 - |g| on the cone at ln p = z of the wave with u = modes c there: (dy'/n - dy)/2, ' = d/dtau"""
        K = len(c) // 2
        a = 2 * np.pi * (np.arange(K) + 0.5) / self.w0
        q = np.outer(z - self.zeta[0], a)
        u, du = np.cos(q) @ c[:K] + np.sin(q) @ c[K:], -np.sin(q) * a @ c[:K] + np.cos(q) * a @ c[K:]
        p, n = np.exp(z), self.n
        size = np.exp(math.sqrt(n) * p / 4 - self.mu * z)
        return ((2 * math.sqrt(n) / p * size * (du - self.mu * u) + n / 2 * size * u) / n - size * u) / 2


def solve_cone(M, z, R, u, K=16, prior=1.0, fine=True, noise=NOISE):
    """the cone's modes from u at the points: least squares with the error noise x rms(u), and |modes| about prior x rms(u). Returns them and the relative
    misfit, or with fine=False the misfit's vector from a double-precision fit, for a search"""
    A, size = M.rows(z, R) @ M.modes(K), math.sqrt(np.mean(u**2))
    w, p = noise * size * math.sqrt(len(u) / (2 * K)), prior * size / math.sqrt(K)
    B, y = np.concatenate([A / w, np.eye(2 * K) / p]), np.concatenate([u / w, np.zeros(2 * K)])
    c = np.asarray(la.lstsq(B, y, cov=False).x) if fine else np.linalg.lstsq(B, y, rcond=None)[0]
    return (c, math.sqrt(np.mean((A @ c - u)**2)) / size) if fine else (A @ c - u) / size / math.sqrt(len(u))


def compare(x, seen, given):
    """relative rms miss, correlation and size of `given` against `seen` within WINDOW"""
    m = (x > WINDOW[0]) & (x < WINDOW[1])
    a, b = seen[m], given[m]
    return math.sqrt(np.mean((a - b)**2) / np.mean(a**2)), float((a * b).sum() / math.sqrt((a * a).sum() * (b * b).sum())), float((a * b).sum() / (a * a).sum())


def ring_of(S, lo=RING[0], hi=RING[1], most=400):
    P = S.points()
    j = np.where((P[1] > (lo * S.b)**2) & (P[1] < (hi * S.b)**2))[0]
    return P[:, j[::max(1, len(j) // most)]]


def core_on(S, P, rate="moment"):
    """the core's tail dy and u at the points P"""
    lnr = P[3] / math.sqrt(S.n)
    dy, z, F = S.core_tail(-P[5] if MUT == "reverse" else P[5], lnr, "mean" if MUT == "rate" else rate)
    return dy, dy * P[2] / P[4], z, F


def march():
    import mpmath as mp
    ok, part = True, 0.01 if MUT == "start" else 0.45
    for D, h, R in ((3.225, 9.861, 90.0), (4.0, 7.506, 78.0), (5.0, 5.585, 62.0), (7.5, 3.7544, 60.0)):
        A, B, C = March(D, h, R, part=part, lines=False), March(D, h, R, part=part), March(D, h, R, N=112, part=0.8 * part, most=0.003)
        lam, z = complex(A.mu, 3 * math.pi / A.w0), math.sqrt(A.m2 * R)
        bessel = complex(mp.gamma(1 - lam) * mp.besselj(-lam, z) * mp.mpf(z / 2)**lam)
        x, one = A.zeta[:1] + 0.3, np.full(1, R)
        a = complex((A.rows(x, one) @ np.exp(-1j * lam.imag * A.zeta))[0] / np.exp(-1j * lam.imag * x[0]))
        zs = A.zeta[0] + A.w0 * np.linspace(0.05, 1.05, 21)
        b, c = (M.rows(zs, np.full(21, R)) @ M.modes(16) for M in (B, C))
        off = float(np.abs(b - c).max() / np.abs(c).max())
        print(f"D {D:g}, half a period {h:g}, R = {R:g}: off the Bessel function by {abs(a / bessel - 1):.1e}; 16 modes with the reversal lines, two resolutions: {off:.1e}")
        ok &= abs(a / bessel - 1) < 1e-2 and off < 1e-2
    return 0 if verdict(ok, "the regular waves are known to 1 % on the ring") else 1


# commands on the states

def each(directory, table=None, deep=None, solutions=(3, 4)):
    keys = [key for key in sorted(table or STATES) if key[0] in solutions]
    for k, D in keys[::4] if MUT else keys:  # a control needs no more
        yield Rest(directory, (k, D), (table or STATES)[k, D], deep)


def plane(directory):
    rows, off, miss = [], [], []
    rng = np.random.default_rng(1)
    for S in each(directory, {key: path for key, path in STATES.items() if key[1] in (3.3, 3.5, 4.0, 4.4, 5.0)}):
        t, n = np.linspace(-2 * np.pi, 4 * np.pi, 12001), S.n
        for x in (0.42, 0.6, 0.8):
            x = min(S.nodes, key=lambda v: abs(v - x))
            X, T, y, f = S.line(x, t)
            a, b = S.dist(X, T)
            q = np.arctanh(np.sqrt(np.clip(n + 1 - n * n / (y + n - 1), 0, 1 - 1e-15)))
            got = [np.median((c - np.log(np.cosh(q)))[m]) for c, o in ((a, b), (b, a)) for m in [(np.gradient(f) > 0) & (X < 0) & (o > 4) & (q > 0.3) & (q < 1.6) & (c < 12)] if m.any()]
            off += got if S.D >= 3.5 else []
            rows += [(f"{S.D:g}", S.k, f"{x:.2f}", nm, f"{v:.4f}") for nm, v in zip(("after_line", "before_line"), got)]
        P = S.points(4.0)
        psi, p, q = P[4] * np.exp(math.sqrt(n) * P[3] / 2), np.exp(P[0]), -P[1] / np.exp(P[0])
        inside = np.where(P[1] < (0.7 * S.b)**2)[0]
        for i in rng.choice(inside, min(6, len(inside)), replace=False) if len(inside) else ():
            m = (abs(p - p[i]) < 1) & (abs(q - q[i]) < 1)
            powers = [(i1, i2) for i1 in range(6) for i2 in range(6 - i1)]
            if m.sum() < 80:
                continue
            j = np.where(m)[0][::max(1, m.sum() // 150)]
            c = dict(zip(powers, np.asarray(la.lstsq(np.stack([(p[j] - p[i])**i1 * (q[j] - q[i])**i2 for i1, i2 in powers], 1), psi[j] / abs(psi[j]).max(), cov=False).x)))
            miss.append((4 * c[1, 1] - S.m**2 * c[0, 0]) / (S.m**2 * math.sqrt(np.mean((psi[j] / abs(psi[j]).max())**2))))
        print(f"solution {S.k} D {S.D:g}: distance to the reversal lines less ln cosh chi(y), at three depths: " + " ".join(r[4] for r in rows if r[:2] == (f"{S.D:g}", S.k)))
    med, q90 = (float(np.quantile(np.abs(miss), v)) if miss else math.inf for v in (0.5, 0.9))
    rows.append(("", "", "", "wave_equation_median_miss", f"{med:.4f}"))
    save("plane", rows)
    ok = verdict(max(abs(v - math.log(2)) for v in off) < 0.25, f"the distance is ln 2 = 0.693 more, as for the exact reversal, from D 3.5 up: {min(off):.3f} to {max(off):.3f} (bar 0.25)")
    ok &= verdict(med < 0.03, f"psi_TT - psi_XX = m^2 psi at {len(miss)} random points of the open rests: median miss {med:.3f} of the local size (bar 0.03), nine in ten below {q90:.3f}")
    return 0 if ok else 1


def tail(directory, table=None, name="tail"):
    rows, good, total = [], 0, 0
    for S in each(directory, table, solutions=(3, 4, 5)):
        P = ring_of(S, 0.45, 0.85)
        dy, _, z, F = core_on(S, P)
        r, size = float(np.corrcoef(P[2], dy * P[2] / P[4])[0, 1]), float((P[2]**2 / P[4] * dy).sum() / (P[2]**2).sum())
        good, total = good + (r > 0.9), total + 1
        rows += [(f"{S.D:g}", S.k, "ring", nm, f"{v:.4f}") for nm, v in (("correlation", r), ("size", size))]
        print(f"solution {S.k} D {S.D:g}: ring 0.45 to 0.85 b, z {z.min():.1f} to {z.max():.1f}: core's tail against the leftover: correlation {r:.3f}, size {size:.2f}")
    if name == "tail":
        save("tail", rows)
    return rows, verdict(good >= 0.85 * total, f"correlation above 0.9 at {good} of {total} states (bar 85 %)")


def carry(directory, table=None, name="carry"):
    rows, good, total, curves, planted = [], 0, 0, [], []
    rng, last = np.random.default_rng(3), None
    for S in each(directory, table, solutions=(3, 4, 5)):
        P = ring_of(S)
        if MUT == "depth":
            P[1] *= 1.2
        M = March(S.D, S.h * PERIOD, P[1].max())
        P[2] *= np.exp((M.mu - S.mu) * P[0])
        x, z, left, tails, _ = S.cone()
        ok = tails < 0.03
        x, z, left = x[ok], z[ok], left[ok]
        c, fit = solve_cone(M, P[0], P[1], P[2])
        got = M.tilt(c, z)
        if MUT == "swap":  # the wave of one state against the light cone of the next one
            (last, got) = (x, got), np.interp(x, *last) if last else -got
        a = compare(x, left, got)
        c2, _ = solve_cone(M, P[0], P[1], core_on(S, P)[1])
        cored = M.tilt(c2, z)
        b = compare(x, left, cored)
        K = 16
        truth = rng.normal(size=2 * K) / (1 + np.tile(np.arange(K), 2) / 3)**2
        c3, _ = solve_cone(M, P[0], P[1], M.rows(P[0], P[1]) @ M.modes(K) @ truth)
        planted.append(compare(x, M.tilt(truth, z), M.tilt(c3, z))[0])
        if S.k > 3:
            good, total = good + (a[1] > 0.85 and a[0] < 0.55), total + 1
        rows += [(f"{S.D:g}", S.k, "cone", nm, f"{v:.4f}") for nm, v in (("miss", a[0]), ("correlation", a[1]), ("size", a[2]), ("ring_misfit", fit), ("planted_miss", planted[-1]),
                                                                       ("core_miss", b[0]), ("core_correlation", b[1]), ("core_size", b[2]))]
        print(f"solution {S.k} D {S.D:g}: ring misfit {fit:.3f}; on the cone the leftover carried: miss {a[0]:.2f} correlation {a[1]:+.3f} size {a[2]:.2f}; "
              f"the core's tail carried: {b[0]:.2f} {b[1]:+.3f} {b[2]:.2f}; planted wave: {planted[-1]:.2f}", flush=True)
        j = np.where((x > 0.2) & (x < 0.76))[0]
        curves += [(f"{S.D:g}", S.k, f"{x[i]:.4f}", f"{left[i]:.4e}", f"{got[i]:.4e}", f"{cored[i]:.4e}") for i in j[::max(1, len(j) // 60)]]
    if name == "carry":
        save("carry", rows)
    save_curves(curves)
    ok = verdict(good == total, f"carried to the cone the leftover near the core has correlation above 0.85 with the leftover there and misses it by less than 0.55 at {good} of {total} states of solutions 4 and 5 (bar: all)")
    ok &= verdict(float(np.median(planted)) < 0.1, f"planted waves come back within {np.median(planted):.2f} (median, bar 0.1), worst {max(planted):.2f}")
    return rows, ok


def cone(directory):
    rows, good, total, gaps, fronts = [], 0, 0, [], []
    for S in each(directory, deep=[0.1, 0.2]):
        x, z, left, tails, f = S.cone()
        T = np.exp(z) / 2
        dy, zz, F = S.core_tail(f, -T / math.sqrt(S.n))
        got = (np.gradient(dy, T / math.sqrt(S.n)) / S.n - dy) / 2
        r = compare(x, left, got)
        front = (S.s - 1) * (math.hypot(1, S.b / S.d) - 1) / 4 + math.log(2) / S.n / S.h
        near = (tails < 0.02) & (x > 0.2) & (x < 0.76)
        zeros = [[float(x[i]) for i in np.where((v[:-1] * v[1:] < 0) & near[1:])[0]] for v in (left, got)]
        gaps += [min(abs(a - b) for b in zeros[0]) for a in zeros[1] if zeros[0]]
        fronts.append((S.k, front))
        good, total = good + (r[1] > 0.8), total + 1
        rows += [(f"{S.D:g}", S.k, "cone", nm, f"{v:.4f}") for nm, v in (("correlation", r[1]), ("size", r[2]), ("front", front), ("z_mid", np.interp(0.5, x, zz)), ("F_mid", np.interp(0.5, x, F)))]
        rows += [(f"{S.D:g}", S.k, nm, f"{i + 1}", f"{v:.4f}") for nm, q in zip(("zero_seen", "zero_core"), zeros) for i, v in enumerate(q)]
        rows += [(f"{S.D:g}", S.k, "center", f"rate_{p:g}", f"{np.interp(p, (S.path[1][0] - S.path[1]) / S.h, S.path[2]):.4f}") for p in (0.2, 0.35, 0.5, 0.65)]
        print(f"solution {S.k} D {S.D:g}: core's tail on the cone: correlation {r[1]:+.2f}, size {r[2]:.2f}; zeros seen at " + " ".join(f"{v:.2f}" for v in zeros[0]) + "; the core's at "
              + " ".join(f"{v:.2f}" for v in zeros[1]) + f"; front of the core's reversal {front:.3f}; z in mid-rest {np.interp(0.5, x, zz):.2f}")
    save("cone", rows)
    print(f"zeros of the core's tail: median distance to the nearest zero seen {np.median(gaps):.3f} of a rest ({len(gaps)} zeros); the front moves over "
          + ", ".join(f"{max(v for q, v in fronts if q == k) - min(v for q, v in fronts if q == k):.3f} (solution {k})" for k in (3, 4)))
    return 0 if verdict(good >= 0.7 * total, f"the core's tail alone has correlation above 0.8 with the leftover on the cone at {good} of {total} states (bar 70 %)") else 1


def zeros_in(S, field=0.0):
    """m rho of the leftover's zeros on the line of one field value of the rest, from the core outward"""
    found, t = [], np.linspace(-2 * np.pi, 4 * np.pi, 2401)
    for x in S.nodes:
        X, T, y, f = S.line(x, t)
        a, b = S.dist(X, T)
        j = np.where((a > 0.5) & (b > 0.5) & (X < 0) & (np.gradient(f) > 0))[0]
        if len(j) > 4 and f[j].min() < field < f[j].max():
            X0, T0, dy = (float(np.interp(field, f[j], v[j])) for v in (X, T, S.left(y, a, b)))
            found.append((X0, T0, dy))
    found.sort()
    out = []
    for (X0, T0, d0), (X1, T1, d1) in zip(found, found[1:]):
        if d0 * d1 < 0:
            w = d0 / (d0 - d1)
            out.append(S.m * math.sqrt(max((X0 + w * (X1 - X0))**2 - (T0 + w * (T1 - T0))**2, 0)))
    return out


def count(directory, table=None, name="count"):
    from period_closure import argument
    rows, bad, total = [], [], 0
    for S in each(directory, table, deep=np.arange(0.04, 0.86, 0.02), solutions=(3, 4, 5)):
        z = zeros_in(S)
        turns = [argument(S.mu, v) / (2 * math.pi) + S.mu / 2 - S.k for v in z[:3]]
        rows += [(f"{S.D:g}", S.k, f"zero_{i + 1}", "turns_minus_k", f"{v:.4f}") for i, v in enumerate(turns)]
        if 3.6 <= S.D <= 5.5 and turns:
            total += 1
            bad += [S.D] if abs(turns[0]) > 0.11 else []
        print(f"solution {S.k} D {S.D:g}: turns from the light cone, less {S.k}, at the zeros from the core outward: " + " ".join(f"{v:+.3f}" for v in turns))
    if name == "count":
        save("count", rows)
        return 0 if verdict(total and not bad, f"solution k has k turns to the first zero outside the core within 0.11, D 3.6 to 5.5: {total - len(bad)} of {total}") else 1
    return rows


# the closure with a free rate

def free(directory):
    from scipy.interpolate import CubicSpline
    from scipy.optimize import least_squares
    D, knots, error = 4.0, np.linspace(0.04, 0.96, 9), 0.01
    S = Rest(directory, (3, D), STATES[3, D], [0.1, 0.2])
    f0, L0, F0 = S.path
    n, s, w0, x = S.n, S.s, S.w0, np.linspace(0, 1, 2001)
    shape, start = np.interp(x, (L0[0] - L0) / S.h, F0), L0[0] + s * f0[-1] - S.h / 2

    def core_points(h, c):
        """zeta, R, u of the tail of a core whose rate over the rest is solution 3's times exp(spline c), at z = 1.2 to 2.6"""
        F = shape * np.exp(CubicSpline(knots, c, bc_type="natural")(x))
        F = np.where((x > 0.02) & (x < 0.98), np.maximum(F, 1.09), F)
        f = np.concatenate([[0], np.cumsum((F[1:] + F[:-1]) / 2 * np.diff(x))]) * h
        A, d, out = f[-1] / 2, n * h / 2, []
        i = np.linspace(4, len(x) - 5, 60).astype(int)
        for z in np.linspace(1.2, 2.6, 8):
            T, X = math.sqrt(n) * (f[i] - A) + d * s / math.sqrt(n), math.sqrt(n) * (start - s * A + h / 2 - x[i] * h + z)
            a, b = (T * s - X) / math.sqrt(n) - d, d - (T * s + X) / math.sqrt(n)
            m = (a > CUT) & (b > CUT) & (X * X > T * T) & (F[i] > 1.08)
            if m.any():
                X, T, zeta = X[m], T[m], np.log(T[m] - X[m])
                out.append(np.stack([zeta, X * X - T * T, phi_tail(n, F[i][m], np.full(m.sum(), z)) * np.exp(math.sqrt(n) * X / 2 + d / w0 * zeta)]))
        return np.concatenate(out, 1), 2 * A / h

    rows, best = [], []
    for h in (5.3, 5.7, 6.1, 6.5, 6.9, 7.3, 7.7, 8.1):
        M, runs = None, []
        for c0 in (-0.15, 0.0, 0.15):
            P, _ = core_points(h, np.full(9, c0))
            if M is None or 1.5 * P[1].max() > math.exp(M.grid[-1][0]):
                M = March(D, h, 1.6 * P[1].max(), N=64, steps=30)

            def residual(c):
                P, _ = core_points(h, c)
                if P[1].max() > math.exp(M.grid[-1][0]) or P.shape[1] < 40:
                    return np.ones(489)
                e = solve_cone(M, *P, prior=3.0, fine=False, noise=error)
                return np.concatenate([0.01 * c, e, np.zeros(480 - len(e))])
            r = least_squares(residual, np.full(9, c0), max_nfev=40, diff_step=1e-3)
            P, mean = core_points(h, r.x)
            if P[1].max() < math.exp(M.grid[-1][0]) and P.shape[1] >= 40:
                runs.append((solve_cone(M, *P, prior=3.0, noise=error)[1], mean))
        best.append(min(runs))
        rows += [("4", "", f"{h:g}", "misfit", f"{best[-1][0]:.4f}"), ("4", "", f"{h:g}", "mean_rate", f"{best[-1][1]:.4f}")]
        print(f"D 4, half a period {h:g}: best misfit {best[-1][0]:.4f} at the mean rate {best[-1][1]:.3f} (solved: 5.662 and 7.506, 2.080 and 2.049)", flush=True)
    save("free", rows)
    worst = max(b[0] for b in best)
    return 0 if verdict(worst < 0.02, f"no half period from 5.3 to 8.1 is refused: misfit {min(b[0] for b in best):.4f} to {worst:.4f} (bar 0.02)") else 1


# the push on the light rings

def push(directory, bg):
    argv, sys.argv = sys.argv, sys.argv[:1]
    import ring_resonance as rr
    sys.argv = argv
    rows, ratios = [], {}
    for k in (3, 4):
        sol = rr.Solution(k, bg)
        for mu, G, D in zip(sol.mu, sol.G, sol.D):
            H = rr.Ham(mu, G)
            r = rr.center(H)
            key = k, round(float(D), 6)
            if r is None or key not in STATES:
                continue
            F = [rr.normal_form(r["A"], r["K"], H.harmonics(r["x"], r["p"], 8), m) for m in (1, 2, 3)]
            S = Rest(directory, key, STATES[key], [0.1, 0.2])
            x, z, left, tails, _ = S.cone()
            ok = tails < 0.03
            T, y, n = np.exp(z[ok]) / 2, left[ok], S.n
            v, cols = T / (S.d * math.exp(-S.w0 / 2)), []
            for m in range(4):  # the parts with m turns in ln v across the rest
                lam = complex(S.mu, 2 * math.pi * m / S.w0)
                w = np.exp(math.sqrt(n) * T / 2 - lam * np.log(v)) * (-0.5 - lam / (math.sqrt(n) * T)) / 2
                cols += [w.real] if m == 0 else [w.real, w.imag]
            B = np.array(cols).T
            size = np.abs(B).max(0)
            c = np.asarray(la.lstsq(B / size, y, cov=False).x) / size
            i = int(np.argmin(abs(x[ok] - 0.5)))
            part = [math.hypot(*c[2 * m - 1:2 * m + 1]) * math.hypot(B[i, 2 * m - 1], B[i, 2 * m]) for m in (1, 2, 3)]
            # the share of the time near the center's reversal, a fifth of the half period
            J, Hs = 64, rr.Ham(mu, G, M=64)
            th = 2 * np.pi * np.arange(J) / J
            drive = np.array([rr.substitute(rr.substitute(q, F[0]["T"]), rr.ZQ)[1, 0] for q in Hs.jets(r["x"], r["p"])])
            flips = S.S.t[np.where(np.diff(np.sign(S.S.F)) != 0)[0]]
            close = np.min([abs((th - q + np.pi) % (2 * np.pi) - np.pi) for q in flips], 0) < 0.2 * np.pi
            for m in (1, 2, 3):
                near, far = (abs((drive * w * np.exp(-1j * m * th)).mean()) for w in (close, ~close))
                ratios.setdefault(m, []).append(F[m - 1]["F"] / part[m - 1])
                rows += [(f"{D:g}", k, m, nm, f"{q:.5g}") for nm, q in (("push", F[m - 1]["F"]), ("wave_part", part[m - 1]), ("push_reversal", near), ("push_rest", far))]
            print(f"solution {k} D {D:g}: push {' '.join('%.4f' % f['F'] for f in F)}; wave's parts with 1, 2, 3 turns {' '.join('%.1e' % p for p in part)}")
    save("push", rows)
    print("push over the wave's part: " + ", ".join(f"m = {m}: {min(v):.0f} to {max(v):.0f}" for m, v in ratios.items()))
    return 0 if verdict(min(max(v) / min(v) for v in ratios.values()) > 5, "the push is not in proportion to the wave's part with as many turns: for each m the ratio changes more than fivefold over the states") else 1


def blind(directory):
    rows, ok = tail(directory, BLIND, "blind")
    more, ok2 = carry(directory, BLIND, "blind")
    rows += more + count(directory, BLIND, "blind")
    save("blind", rows)
    return 0 if ok and ok2 else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    color, svg = ramp([1, 2, 3, 4, 5]), Svg(1000)
    seen, sent, own = INK, color[4], SERIES[0]
    top = caption(svg, 16, 26, "The small wave left on the light cone between two reversals comes from the core: one linear equation carries it out, nothing is fitted",
                  "Top: 1 - |g| on the light cone less the exact tails of both reversals. Bottom left: where solution 4's wave is zero. Bottom right: how often the wave turns between light cone and core.")
    items = ((16, "dot", seen, "solved, what is left on the light cone"), (300, "line", sent, "the wave near the core, carried outward"), (600, "dash", own, "the same from the core's self-similar field alone"))
    for x, kind, c, label in items:
        if kind == "dot":
            svg.add(f'<circle cx="{x + 12}" cy="{top}" r="4.5" fill="{c}"/>')
        else:
            svg.add(f'<line x1="{x}" y1="{top}" x2="{x + 26}" y2="{top}" stroke="{c}" stroke-width="3"' + (' stroke-dasharray="6 4"' if kind == "dash" else "") + "/>")
        svg.text(x + 34, top + 4, label, size=13, fill=INK)
    t, H = top + 48, 230
    rows = list(csv.DictReader(open(CURVES)))
    for i, (k, D) in enumerate(SHOWN):
        left, W = 70 + 318 * i, 246
        q = [[float(r[c]) for c in ("place", "leftover", "carried", "core_carried")] for r in rows if int(r["solution"]) == k and float(r["D"]) == D and WINDOW[0] - 0.02 <= float(r["place"]) <= WINDOW[1]]
        big = 1.25e4 * max(abs(r[1]) for r in q)
        X, Y = axes(svg, left, t, W, H, (0.2, 0.8), (-big, big), "place between two reversals", "wave, in 1/10000", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(left, t - 10, f"solution {k}, D = {D:g}", size=14, fill=INK, weight=700)
        svg.line(left, Y(0), left + W, Y(0), INK_SOFT, 1.2)
        for j, c, dash in ((3, own, ' stroke-dasharray="6 4"'), (2, sent, "")):
            pts = "".join(("L" if a else "M") + f"{X(r[0]):.1f} {Y(max(-big, min(big, 1e4 * r[j]))):.1f}" for a, r in enumerate(q))
            svg.add(f'<path d="{pts}" fill="none" stroke="{c}" stroke-width="3"{dash}/>')
        for r in q[::3]:
            svg.add(f'<circle cx="{X(r[0]):.1f}" cy="{Y(1e4 * r[1]):.1f}" r="4" fill="{seen}" stroke="{SURFACE}"><title>place {r[0]:.2f}: {r[1]:.2e}</title></circle>')
    t2 = t + H + 96
    X, Y = axes(svg, 70, t2, 390, 300, (0.1, 0.8), (3.1, 5.6), "place between two reversals", "dimension D", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    zeros = [r for r in rows_of("cone") if r["solution"] == "4"]
    svg.text(70, t2 - 30, "Zeros of the wave on the light cone, solution 4", size=14, fill=INK, weight=700)
    svg.add(f'<circle cx="80" cy="{t2 - 14}" r="4.5" fill="{seen}"/><circle cx="160" cy="{t2 - 14}" r="5" fill="none" stroke="{own}" stroke-width="2.4"/><line x1="314" y1="{t2 - 14}" x2="338" y2="{t2 - 14}" stroke="{INK_SOFT}" stroke-width="3"/>')
    svg.text(90, t2 - 10, "solved", size=13, fill=INK)
    svg.text(171, t2 - 10, "from the core's field", size=13, fill=INK)
    svg.text(344, t2 - 10, "light from its reversal", size=13, fill=INK)
    front = sorted((float(r["D"]), float(r["value"])) for r in zeros if r["name"] == "front")
    svg.add('<path d="' + "".join(("L" if i else "M") + f"{X(x):.1f} {Y(D):.1f}" for i, (D, x) in enumerate(front)) + f'" fill="none" stroke="{INK_SOFT}" stroke-width="3"/>')
    for r in zeros:
        if r["at"] in ("zero_seen", "zero_core"):
            x, y = X(float(r["value"])), Y(float(r["D"]))
            svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" ' + (f'r="4" fill="{seen}"' if r["at"] == "zero_seen" else f'r="5.4" fill="none" stroke="{own}" stroke-width="2.4"') + f'><title>D {r["D"]}, place {float(r["value"]):.2f}</title></circle>')
    X, Y = axes(svg, 560, t2, 390, 300, (3, 6.6), (-0.3, 0.5), "dimension D", "turns less the solution's number", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.text(560, t2 - 30, "Turns of the wave, light cone to first zero outside the core", size=14, fill=INK, weight=700)
    svg.line(560, Y(0), 950, Y(0), INK_SOFT, 1.6)
    for i, k in enumerate((3, 4, 5)):
        svg.add(f'<circle cx="{570 + 110 * i}" cy="{t2 - 14}" r="5" fill="{color[k]}"/>')
        svg.text(581 + 110 * i, t2 - 10, f"solution {k}", size=13, fill=INK)
    for r in rows_of("count") + rows_of("blind"):
        if r["at"] == "zero_1" and r["name"] == "turns_minus_k":
            k = int(r["solution"])
            svg.add(f'<circle cx="{X(float(r["D"])):.1f}" cy="{Y(float(r["value"])):.1f}" r="5" fill="{color[k]}" stroke="{SURFACE}"><title>solution {k}, D {r["D"]}: {k} turns {float(r["value"]):+.3f}</title></circle>')
    end = footnote(svg, ["solver/newmath/rest_wave.csv, rest_wave_curves.csv, #1326"], None, ["numerical evidence; the wave says where the core is, not how long the period is"], t2 + 300 + 58, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        return 0 if verdict(open(SVG).read() == text, "rest_wave.svg matches the CSVs") else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    assert MUT in (None, "start", "well", "sign", "origin", "mass", "rate", "reverse", "depth", "swap"), MUT
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = {"master": master, "march": march, "plane": plane, "tail": lambda d: 0 if tail(d)[1] else 1, "carry": lambda d: 0 if carry(d)[1] else 1, "cone": cone, "count": count, "free": free,
           "push": push, "blind": blind, "plot": plot}
    sys.exit(cmd[args[0]](*args[1:]))
