import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import center_course as cc  # noqa: E402
import center_data as cd  # noqa: E402
import rest_length as rl  # noqa: E402
sys.argv = argv
# ln T of the center on the plane at a reversal, + s A - h/2
PLACE = {(4.0, 3): 1.12991, (4.0, 4): 1.18247, (4.0, 5): 1.19986, (5.0, 3): 0.51767, (5.0, 4): 0.54876, (5.0, 5): 0.56542, (6.0, 3): 0.22659, (6.0, 4): 0.25726, (6.0, 5): 0.27642, (7.0, 3): 0.05418, (7.0, 5): 0.10692}
DEPTHS = (0.6, 1.0)
LINE = True                                                  # the finite part along the real line; False: by a loop, which loses digits at long rests
MASS = None                                                  # 2.0 for the control


def index(n, h, q):
    return complex(n * h / 2, math.pi * (2 * q + 1)) / (2 * math.atanh(1 / math.sqrt(n + 1)))


def right(D, h, q):
    n, s, w0, _ = rl.pc.patch(D)
    th = math.atanh(s / 3)
    return 8 * THETA.setdefault(D, rl.between(D, th).real) * np.exp(-n * h + index(n, h, q) * (th + w0 / 2))


THETA = {}


def wave(D, F, F1, z):
    """the linear wave of the core at ln(r/T) = z, complex, over the factor e^(n X/(2 sqrt n)), and its slope in z"""
    a, n = cc.tools(D)[0](F), D - 2
    g = cc.power(n, F)
    u, e = 1 + F1 * (a[..., 1] + a[..., 2] * z + a[..., 3] * z * z), a[..., 0] * np.exp(g * z)
    return e * u, e * (g * u + F1 * (a[..., 2] + 2 * a[..., 3] * z))


def flux(D, h, X, T, P, PX, q):
    """steps of the flux of the complex wave P along the curve, and of its conjugate, against phi_q"""
    n, _, w0, m2 = rl.pc.patch(D)
    m2 = MASS or m2
    lam, rho2 = index(n, h, q), X * X - T * T
    e, d = entire(-m2 / 4 * rho2, lam)
    p = np.exp(-lam * np.log(math.sqrt(m2) / 2 * (-X - T)))
    f, v = p * e, -X - T
    fX, fT = lam / v * f - p * d * m2 / 2 * X, lam / v * f + p * d * m2 / 2 * T
    dT, dX = np.gradient(T), np.gradient(X)
    out = []
    for A, AX in ((P, PX), (P.conj(), PX.conj())):
        AT = (np.gradient(A) - AX * dX) / dT
        out.append(-((A * fX - f * AX) * dT + (A * fT - f * AT) * dX))
    return out


def entire(w, lam, N=70):
    """sum of w^k/(k! Gamma(k + 1 - lam)) and its slope in w"""
    import mpmath as mp
    a = complex(mp.rgamma(1 - mp.mpc(lam))) * np.ones_like(np.asarray(w, complex))
    s, d = a.copy(), 0 * a
    for k in range(1, N):
        b = a / (k * (k - lam))
        d, a = d + k * b, b * w
        s = s + a
    return s, d


def cap(D, h, L, f, F, F1, z, q, j, N=64):
    """what the part of the wave between the curve and the light cone at the point j of the course still adds: the finite part, by a loop around the cone"""
    n, s, _, m2 = rl.pc.patch(D)
    m2, rn, lam = MASS or m2, math.sqrt(n), index(n, h, q)
    T = rn * f + h * rn / 2 * s
    u, w = np.polynomial.legendre.leggauss(N)
    th, w = math.pi * (u + 1), math.pi * w
    P1 = -rn * (L[j] + z) - T[j]
    P = P1 * np.exp(1j * th)
    X = -P - T[j]
    e, d = entire(-m2 / 4 * P * (P + 2 * T[j]), lam)
    p = np.exp(-lam * (np.log(math.sqrt(m2) / 2 * P1) + 1j * th))
    f0, fT = p * e, lam / P * p * e + p * d * m2 / 2 * T[j]
    i = np.array([j - 1, j, j + 1])
    zz = X[:, None] / rn - L[i][None]
    A = np.exp(rn * X / 2)[:, None] / 2 * wave(D, F[i][None], F1[i][None], zz)[0]
    B = np.exp(rn * X / 2)[:, None] / 2 * wave_c(D, F[i][None], F1[i][None], zz)
    out = []
    for W in (A, B):
        WT = (W[:, 2] - W[:, 0]) / (T[j + 1] - T[j - 1])
        out.append(-np.sum(w * 1j * P * (W[:, 1] * fT - f0 * WT)) / (np.exp(-2j * math.pi * lam) - 1))
    return out


def wave_c(D, F, F1, z):
    """the conjugate wave, continued to complex z"""
    a, n = cc.tools(D)[0](F).conj(), D - 2
    g = cc.power(n, F).conj()
    return a[..., 0] * np.exp(g * z) * (1 + F1 * (a[..., 1] + a[..., 2] * z + a[..., 3] * z * z))


def condition(D, h, L, f, F, F1, z, q, ends=(0.6,), x=None, factor=True):
    """I_q over T_q for sums that stop at the shares `ends`: without and with the cap"""
    n, s, _, _ = rl.pc.patch(D)
    rn = math.sqrt(n)
    X, T = rn * (L + z), rn * f + h * rn / 2 * s
    w, wz = wave(D, F, F1, z)
    E = np.exp(rn * X / 2) / 2
    k = np.exp(cc.tools(D)[1](F)) if factor else 1 + 0j * F
    a, b = flux(D, h, X, T, w * E, E * (wz / rn + rn / 2 * w), q)
    run, r = np.cumsum(a * k + b * k.conj()), right(D, h, q)
    out = []
    for e in ends:
        j = min(int(np.searchsorted(x, e)), len(x) - 2)
        c, d = (cap_line if LINE else cap)(D, h, L, f, F, F1, z, q, j)
        here = run[j] - (a[j] * k[j] + b[j] * k[j].conj()) / 2
        out.append((here / r, (here + c * k[j] + d * k[j].conj()) / r))
    return out, abs(run).max() / abs(r)


class Pair:
    """what solutions a and b = a + 1 at one D give for the next ones: the common end, both ends of the course, the place and what is left of the two conditions"""

    def __init__(self, D, a, b, S):
        self.D, self.n, self.s, self.a, self.b = D, D - 2, math.sqrt(D - 1), S[D, a], S[D, b]
        self.fall = lambda h: math.exp(-h / 2)
        t = {R.k: abs(R(0.0, 1)[0]) ** 0.5 for R in (self.a, self.b)}
        self.slope = (t[b] - t[a]) / (self.fall(self.a.h) - self.fall(self.b.h))
        self.end, self.size = t[b] + self.slope * self.fall(self.b.h), {}
        pa = PLACE.get((D, a))
        self.vb = PLACE[D, b]
        self.vs = (self.vb - pa) / (self.fall(self.a.h) - self.fall(self.b.h)) if pa else 0.43
        for R in (self.a, self.b):
            x = np.linspace(0, R.h, 8001)
            f = R(x)
            self.size[R.k] = float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(x))) / 2
        x = np.linspace(0, 12, 2401)
        self.x, self.ln = x, {R.k: self.toward(R, x) for R in (self.a, self.b)}

    def left(self, h):
        """time left at the reversal in units of its length"""
        return self.end - self.slope * self.fall(h)

    def place(self, h):
        return self.vb + self.vs * (self.fall(self.b.h) - self.fall(h))

    def tau(self, h, x):
        """-ln(time left) since the reversal at the time x toward the common end"""
        v = self.end * np.exp(-x) - self.slope * self.fall(h)
        return np.log(self.left(h) / np.where(v > 0, v, np.nan))

    def toward(self, R, x):
        """ln of the rate per unit of x"""
        t = self.tau(R.h, x)
        ok = (t > 0) & (t < 0.97 * R.h)
        u = self.end * np.exp(-x)
        out = np.full(x.size, np.nan)
        out[ok] = np.log(np.abs(R(t[ok])) * u[ok] / (u[ok] - self.slope * self.fall(R.h)))
        return out

    def apart(self, w):
        """E(w), w = x - h/2, from ln F_a - ln F_b = E(x - h_a/2) - E(x - h_b/2)"""
        d, half = self.ln[self.a.k] - self.ln[self.b.k], (self.b.h - self.a.h) / 2
        ok = np.isfinite(d) & (self.x > 0.3)
        out = np.zeros_like(w)
        for j in range(12):
            y = w + self.a.h / 2 - j * half
            out += np.where(y > 0.3, np.interp(y, self.x[ok], d[ok]), 0)
        return out

    def first(self, h, tau):
        """the rate after a reversal, for a half period h"""
        x = np.log(self.end / (self.left(h) * np.exp(-tau) + self.slope * self.fall(h)))
        ln = np.interp(x, self.x[1:], self.ln[self.b.k][1:]) - self.apart(x - self.b.h / 2) + self.apart(x - h / 2)
        u = self.end * np.exp(-x)
        return np.exp(ln) * (u - self.slope * self.fall(h)) / u

    def last(self, h, y, carry=True):
        """the rate at the time y before the next reversal: equal time in units of the length of that reversal"""
        v = {R.k: np.log1p(self.left(h) * np.expm1(y) / self.left(R.h)) for R in (self.a, self.b)}
        Fa, Fb = np.abs(self.a(self.a.h - v[self.a.k])), np.abs(self.b(self.b.h - v[self.b.k]))
        r = (self.fall(self.b.h) - self.fall(h)) / (self.fall(self.a.h) - self.fall(self.b.h)) if carry else 0
        return Fb + r * (Fb - Fa)

    def joints(self, h):
        """where the two known ends stop"""
        x1 = self.b.h / 2 - 1
        return float(self.tau(h, np.array([x1]))[0]), h - 1.0

    def course(self, h, m, N=1601):
        """tau, f + A, F, F' over the rest, artanh(1/F) a cubic between the ends plus the bumps m; and A"""
        from scipy.interpolate import CubicHermiteSpline, CubicSpline
        t1, t2 = self.joints(h)
        t, e = np.linspace(0, h, N), 1e-4
        F = np.empty(N)
        i, j = t <= t1, t >= t2
        F[i], F[j] = self.first(h, np.maximum(t[i], 1e-9)), self.last(h, h - t[j])
        F[0] = 0
        g = lambda v: np.arctanh(1 / v)  # noqa: E731
        p, q = (self.first(h, np.array([t1 - e, t1 + e])), self.last(h, h - np.array([t2 - e, t2 + e])))
        c = CubicHermiteSpline([t1, t2], [g(p).mean(), g(q).mean()], [np.diff(g(p))[0] / 2 / e, np.diff(g(q))[0] / 2 / e])
        k = ~i & ~j
        B = cc.bumps(t[k], 1.0, t1, t2, max(len(m), 1))[0]
        F[k] = 1 / np.tanh(c(t[k]) + (np.asarray(m) @ B if len(m) else 0))
        I = np.r_[0, np.cumsum((F[1:] + F[:-1]) / 2 * np.diff(t))]
        return t, I, F, CubicSpline(t, F)(t, 1), I[-1] / 2


def conditions(D, h, A, v, t, I, F, F1, stop=(0.65, 0.65), first=0.04, points=300):
    """I_0 over T_0 and I_1 over its largest running sum, with the cap, on both curves"""
    x = np.linspace(first, max(stop) + 0.01, points)
    f, r, r1 = np.interp(x * h, t, I) - A, np.interp(x * h, t, F), np.interp(x * h, t, F1)
    L, out = v - math.sqrt(D - 1) * A + h / 2 - x * h, []
    for q in (0, 1):
        for z in DEPTHS:
            got, top = condition(D, h, L, f, r, r1, z, q, (stop[q],), x)
            out.append(got[0][1] / (top if q else 1))
    return out


def solve(D, a, target, S, stop=(0.65, 0.7), numbers=2):
    """h of the solution `target` from the ends of a and a + 1: h, A, the numbers of the middle, the largest miss of the four equations, and the equal step"""
    P = Pair(D, a, a + 1, S)
    step = P.b.h + (target - a - 1) * (P.b.h - P.a.h)

    def left(u):
        c = P.course(u[0], u[1:])
        q = conditions(D, u[0], c[4], P.place(u[0]), *c[:4], stop)
        k = len(q) // 2
        e = np.log(sum(q[:k]) / k), sum(q[k:]) / k
        return np.array([e[0].real, e[0].imag, e[1].real, e[1].imag]), c
    u = np.r_[step, np.zeros(numbers)]
    for _ in range(25):
        g, c = left(u)
        J = np.array([(left(u + d)[0] - g) / 1e-4 for d in 1e-4 * np.eye(numbers + 1)]).T
        s = np.linalg.lstsq(J, -g, rcond=None)[0]
        u = u + s * min(1, 0.15 / abs(s).max())
        if abs(s).max() < 1e-6:
            g, c = left(u)
            return dict(h=u[0], A=c[4], m=u[1:], miss=abs(g).max(), step=step, course=c, pair=P)
    return None


class One:
    """both ends, the place and, with `middle`, the stretched middle from one solution: F(tau) after the reversal and F(h - tau) before the next one are its own, nothing is carried"""

    def __init__(self, D, b, S, first=1.0, last=0.6, middle=False, swap=False, long=1.0):
        self.D, self.b, self.t1, self.t2, self.middle, self.swap, self.long = D, S[D, b], first, last, middle, swap, long
        self.h0 = self.b.h * long
        x = np.linspace(0, self.b.h, 8001)
        f = self.b(x)
        self.size = float(np.sum((f[1:] + f[:-1]) / 2 * np.diff(x))) / 2
        self.v = PLACE[D, b]

    def rate(self, t):
        return np.abs(self.b(np.asarray(t) / self.long))

    def place(self, h):
        return self.v

    def course(self, h, m, N=1601):
        from scipy.interpolate import CubicHermiteSpline, CubicSpline
        t, e, h0, g = np.linspace(0, h, N), 1e-4, self.h0, lambda v: np.arctanh(1 / v)
        t1, t2 = self.t1, h - self.t2
        a, z = (lambda q: self.rate(q)), (lambda q: self.rate(h0 - h + q))
        if self.swap:
            a, z = (lambda q: self.rate(h0 - q)), (lambda q: self.rate(h - q))
        i, j = t <= t1, t >= t2
        F = np.where(i, a(np.minimum(t, t1)), z(np.maximum(t, t2)))
        k = ~i & ~j

        def join(a, z, t1, t2):
            p, q = a(np.array([t1 - e, t1 + e])), z(np.array([t2 - e, t2 + e]))
            return CubicHermiteSpline([t1, t2], [g(p).mean(), g(q).mean()], [np.diff(g(p))[0] / 2 / e, np.diff(g(q))[0] / 2 / e])
        y = join(a, z, t1, t2)(t[k])
        if self.middle:                                     # what the solution's own middle has beyond its cubic, at equal share of the middle
            s1, s2 = self.t1, h0 - self.t2
            s = s1 + (t[k] - t1) / (t2 - t1) * (s2 - s1)
            y = y + g(self.rate(s)) - join(self.rate, self.rate, s1, s2)(s)
        if len(m):
            y = y + np.asarray(m) @ cc.bumps(t[k], 1.0, t1, t2, len(m))[0]
        F[k] = 1 / np.tanh(np.maximum(y, 0.05))
        I = np.r_[0, np.cumsum((F[1:] + F[:-1]) / 2 * np.diff(t))]
        return t, I, F, CubicSpline(t, F)(t, 1), I[-1] / 2


def equations(P, D, u, stop=(0.65, 0.7)):
    c = P.course(u[0], u[1:])
    q = conditions(D, u[0], c[4], P.place(u[0]), *c[:4], stop)
    k = len(q) // 2
    return sum(q[:k]) / k, sum(q[k:]) / k, c


def root(P, D, h, m=(0.0, 0.0), both=True, stop=(0.65, 0.7)):
    """least squares for h and the numbers of the middle from the start h, m; I_0 alone if not both"""
    from scipy.optimize import least_squares

    def left(u):
        try:
            a, b, _ = equations(P, D, u, stop)
        except (ValueError, FloatingPointError, IndexError):
            return np.full(4 if both else 2, 9.0)
        e = np.log(a), b
        out = np.array([e[0].real, e[0].imag, e[1].real, e[1].imag])[:4 if both else 2]
        return np.where(np.isfinite(out), out, 9.0)
    r = least_squares(left, np.r_[h, m], x_scale=np.r_[0.3, np.full(len(m), 0.1)], diff_step=1e-5, xtol=1e-9, ftol=1e-12, gtol=1e-12, max_nfev=60)
    a, b, c = equations(P, D, r.x, stop)
    return dict(h=r.x[0], m=r.x[1:], A=c[4], miss=abs(r.fun).max(), gain=a, second=b, course=c, ok=r.status > 0)


FIRST = 0.04                                                 # where the sum starts, as a share of the rest


def gain(P, D, h, m, stop=0.65, points=300):
    """I_0 over T_0 alone, the mean of both curves, and the least rate between shares 0.1 and 0.9"""
    t, I, F, F1, A = P.course(h, m)
    x = np.linspace(FIRST, stop + 0.01, points)
    f, r, r1 = np.interp(x * h, t, I) - A, np.interp(x * h, t, F), np.interp(x * h, t, F1)
    L = P.place(h) - math.sqrt(D - 1) * A + h / 2 - x * h
    i = (t > 0.1 * h) & (t < 0.9 * h)
    return np.mean([condition(D, h, L, f, r, r1, z, 0, (stop,), x)[0][0][1] for z in DEPTHS]), float(F[i].min())


def branches(P, D, H, M):
    """for every h in H the numbers m of the middle with |I_0| = |T_0|, and the turns of I_0/T_0 there"""
    from scipy.optimize import brentq
    out = []
    for h in H:
        size = []
        for m in M:
            try:
                g, low = gain(P, D, h, (m,))
                size.append(math.log(abs(g)) if np.isfinite(g) and low > 1.05 else np.nan)
            except (ValueError, IndexError):
                size.append(np.nan)
        for a, b, x, y in zip(M, M[1:], size, size[1:]):
            if np.isfinite(x) and np.isfinite(y) and x * y < 0:
                m = brentq(lambda v: math.log(abs(gain(P, D, h, (v,))[0])), a, b, xtol=1e-7)  # noqa: B023
                g, low = gain(P, D, h, (m,))
                out.append((h, m, np.angle(g) / 2 / math.pi, low))
    return out


def cap_line(D, h, L, f, F, F1, z, q, j, K=20, near=1.0):
    """`cap` along the real line: a power series next to the cone, whose finite part is known, then Gauss points up to the curve"""
    n, s, _, m2 = rl.pc.patch(D)
    m2, rn, lam = MASS or m2, math.sqrt(n), index(n, h, q)
    T = rn * f + h * rn / 2 * s
    P1, i = -rn * (L[j] + z) - T[j], np.array([j - 1, j, j + 1])
    c0 = np.exp(-lam * math.log(math.sqrt(m2) / 2))

    def smooth(v):
        """v^(1 + lam) (Psi phi_T - phi Psi_T) for the wave and its conjugate"""
        X = -v - T[j]
        e, d = entire(-m2 / 4 * v * (v + 2 * T[j]), lam)
        W = np.exp(rn * X / 2)[:, None] / 2 * wave(D, F[i][None], F1[i][None], X[:, None] / rn - L[i][None])[0]
        return [c0 * (W_[:, 1] * (lam * e + v * d * m2 / 2 * T[j]) - v * e * (W_[:, 2] - W_[:, 0]) / (T[j + 1] - T[j - 1])) for W_ in (W, W.conj())]
    v1 = min(near, P1)
    x = (1 - np.cos(np.pi * (np.arange(K) + 0.5) / K)) / 2
    V, out = np.vander(x, K, increasing=True), []
    u, w = np.polynomial.legendre.leggauss(16)
    edges = np.geomspace(v1, P1, max(2, int(2 * math.log(P1 / v1) / math.log(2)) + 2)) if P1 > v1 * 1.0001 else [v1]
    rest = [(a + b) / 2 + (b - a) / 2 * u for a, b in zip(edges, edges[1:])]
    far = [smooth(v) for v in rest]
    for a, S in enumerate(smooth(x * v1)):
        c = np.linalg.solve(V, S)
        r = np.sum(c / (np.arange(K) - lam)) * v1 ** (-lam)
        for v, g, (lo, hi) in zip(rest, far, zip(edges, edges[1:])):
            r += (hi - lo) / 2 * np.sum(w * v ** (-lam - 1) * g[a])
        out.append(-r)
    return out


WAVES, CORES, TERMS, NEAR = {}, {}, 16, 9.0


def along(D, F, F1, lo, hi, order=22):
    """y - 1 at one F and F' as a polynomial in z from lo to hi: smooth enough for a finite part at the cone"""
    core = CORES[D]
    k = np.arange(core.F.size)
    w = np.where((k == 0) | (k == k[-1]), 0.5, 1.0) * (-1.0) ** k / (F - core.F + 1e-300)
    i = (core.z > lo - 0.05) & (core.z < hi + 0.05)
    y = (core.U[i, 2, :2] @ w) / w.sum()
    return np.polynomial.Chebyshev.fit(core.z[i], y[:, 0] - 1 + F1 * y[:, 1], order)


def real_wave(D, F, F1, z):
    """y - 1 of the core and its slope in z to first order in the drift, real, from the field equations, for F from 1.16 to 6 and z from -0.2 to 6.4"""
    from scipy.interpolate import BarycentricInterpolator, CubicSpline, RectBivariateSpline
    if D not in WAVES:
        core = CORES[D] = cc.Core(D - 2, lo=1.15, hi=6.0, N=44, z1=6.5, keep=2)
        g, x = np.linspace(1.16, 5.95, 480), np.linspace(-0.2, 6.4, 331)
        U = BarycentricInterpolator(core.F, CubicSpline(core.z, core.U[:, 2, :2])(x), axis=-1)(g)          # z, order, F
        WAVES[D] = [RectBivariateSpline(g, x, (U[:, i] - (i == 0)).T) for i in (0, 1)]
    a, b = WAVES[D]
    F, z = np.broadcast_arrays(F, z)
    return a.ev(F, z) + F1 * b.ev(F, z), a.ev(F, z, dy=1) + F1 * b.ev(F, z, dy=1)


DUALS = {}


def dual(D, h, top):
    """the weight with every later reversal in it (loop_second_round.py), kept for each h"""
    import loop_second_round as second
    key = D, round(h, 9)
    if key not in DUALS or DUALS[key][0] < top:
        DUALS[key] = top, second.Dual(D - 2, h, top, **({"m2": MASS} if MASS else {}))
    return DUALS[key][1]


def gain_real(P, D, h, m, stop=0.65, points=300, first=0.04, close=True):
    """I_0/T_0 on each curve without splitting the core's wave into two exponentials: real wave, weight with the reversals in it, cap along the real line"""
    n, s, _, _ = rl.pc.patch(D)
    t, I, F, F1, A = P.course(h, m)
    x, rn = np.linspace(first, stop + 0.01, points), math.sqrt(n)
    f, r, r1 = np.interp(x * h, t, I) - A, np.interp(x * h, t, F), np.interp(x * h, t, F1)
    L, T, out = P.place(h) - s * A + h / 2 - x * h, rn * f + h * rn / 2 * s, []
    q = dual(D, h, 1.02 * max(float(((rn * (L + z))**2 - T * T).max()) for z in DEPTHS))
    u, w = np.polynomial.legendre.leggauss(16)
    K = TERMS
    c = (1 - np.cos(np.pi * (np.arange(K) + 0.5) / K)) / 2
    V, j = np.vander(c, K, increasing=True), len(x) - 2
    i = np.array([j - 1, j, j + 1])
    for z in DEPTHS:
        X = rn * (L + z)
        y, yz = real_wave(D, r, r1, z)
        E = np.exp(rn * X / 2)
        Y, YX = y * E, E * (yz / rn + rn / 2 * y)
        p, pX, pT = q.at(X, T)
        dT, dX = np.gradient(T), np.gradient(X)
        YT = (np.gradient(Y) - YX * dX) / dT
        d = -((Y * pX - p * YX) * dT + (Y * pT - p * YT) * dX)
        a = d[:j + 1].sum() - d[j] / 2
        if close:
            Q = [along(D, r[e], r1[e], min(z, -T[j] / rn - L[j]) - 0.1, max(z, -T[j] / rn - L[j]) + 0.1) for e in i]

            def smooth(v):
                W = np.exp(rn * (-v - T[j]) / 2)[:, None] * np.stack([a((-v - T[j]) / rn - L[e]) for a, e in zip(Q, i)], 1)  # noqa: B023
                U = 2 * T[j] + v
                G, H, Gz = q.parts(U, v)
                return q.norm * (W[:, 1] * (v * (Gz + H + q.lam * G) / U - H) - v * G * (W[:, 2] - W[:, 0]) / (T[j + 1] - T[j - 1]))
            P1 = float(-X[j] - T[j])
            v1 = min(NEAR, P1)
            b = np.sum(np.linalg.solve(V, smooth(c * v1)) / (np.arange(K) - q.lam)) * v1 ** (-q.lam)
            e = np.geomspace(v1, P1, max(2, int(2 * math.log2(P1 / v1)) + 2)) if P1 > v1 * 1.0001 else [v1]
            for lo, hi in zip(e, e[1:]):
                v = (lo + hi) / 2 + (hi - lo) / 2 * u
                b += (hi - lo) / 2 * np.sum(w * v ** (-q.lam - 1) * smooth(v))
            a -= b
        out.append(a / right(D, h, 0))
    return out


def wide_tools(D):
    """tail and factor of center_course.tools with windows that follow the fall of the tail, for any D below 6"""
    import rest_length_review as review
    from scipy.interpolate import CubicSpline
    if ("wide", D) not in cc.TOOLS:
        n, low = D - 2, max(1.2, 1.01 * math.sqrt(8 / (10 - D)))
        g = np.linspace(low, 5.5, 60)
        core = cc.Core(n, lo=low - 0.02, hi=6.0, N=44, z1=16 / (n / 2) + 0.3, keep=10)
        T = [cc.tails(core, v, 9 / abs(cc.power(n, v).real), 16 / abs(cc.power(n, v).real)) for v in g]
        f = np.array([review.core_factor(D, v) for v in g])
        cc.TOOLS["wide", D] = CubicSpline(g, np.array([[t[0], *t[1]] for t in T])), CubicSpline(g, np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f)))
    cc.TOOLS[D] = cc.TOOLS["wide", D]


class Constant:
    """a rest with one constant rate m[0]; the center reverses at the distance v from the line of the exact reversal"""

    def __init__(self, v=0.0):
        self.v = v

    def place(self, h):
        return self.v

    def course(self, h, m, N=1601):
        t = np.linspace(0, h, N)
        return t, m[0] * t, np.full(N, float(m[0])), np.zeros(N), m[0] * h / 2
