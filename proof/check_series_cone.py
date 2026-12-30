#!/usr/bin/env python3
"""check_series_cone.py: the series of an echoing solution at the light cone x = 1, from one periodic function (#1329; proof/A_series_cone.md).

Variables as in hp: x = r / (-t), tau = -ln(-t), c = alpha / a, p and m the two characteristic fields of the scalar,
d/dtau = omega d/dtheta, and the clock is chosen so c = 1 at x = 1.  In u = 1 - x the four fields are power series
p, m, a, c = sum_k (.)_k(theta) u^k.  The crossing field m_0 is free; a_0 comes from the constraint on the cone, p_0 from a
first-order periodic equation, and every later order is found from the one before (section 2 of the note).

    check_series_cone.py test   [--mutate=exponent|constraint|clock]   an exact test function: constraint 1e-20, mean exponents, radius at two precisions
    check_series_cone.py state  [--mutate=...]                         solution 1 of D = 4 (in/d4.npz): the series against the stored state

Needs gmpy2 (arbitrary precision) and numpy.  It does not use np.longdouble.  Arithmetic is mpfr at `--bits` (default 220).
"""
import os
import sys
import time

import gmpy2
import numpy as np
from gmpy2 import mpfr

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = kw.get("mutate")
assert MUT in (None, "exponent", "constraint", "clock", "nofix"), MUT
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
HERE = os.path.dirname(os.path.abspath(__file__))


def setbits(bits):
    gmpy2.get_context().precision = int(bits)


def arr(v):
    return np.array([mpfr(x) for x in v], dtype=object)


class Grid:
    """N = 2H + 1 equally spaced points of theta in [0, 2 pi); spectral derivative, zero-mean antiderivative and mean"""

    def __init__(s, N):
        assert N % 2 == 1
        s.N, s.H = N, (N - 1) // 2
        th = [2 * gmpy2.const_pi() * j / N for j in range(N)]
        s.th = arr(th)
        s.C = np.array([[gmpy2.cos(h * t) for t in th] for h in range(s.H + 1)], dtype=object)
        s.S = np.array([[gmpy2.sin(h * t) for t in th] for h in range(s.H + 1)], dtype=object)
        s.h = arr(range(s.H + 1))

    def fwd(s, f):
        A = s.C.dot(f) * (mpfr(2) / s.N)
        B = s.S.dot(f) * (mpfr(2) / s.N)
        A[0] = A[0] / 2
        return A, B

    def inv(s, A, B):
        return s.C.T.dot(A) + s.S.T.dot(B)

    def d(s, f):
        A, B = s.fwd(f)
        return s.inv(s.h * B, -s.h * A)

    def antid(s, f):
        A, B = s.fwd(f)
        h = s.h.copy()
        h[0] = 1
        A2, B2 = -B / h, A / h
        A2[0] = 0
        B2[0] = 0
        return s.inv(A2, B2)

    def mean(s, f):
        return sum(f) / s.N

    def solve(s, om, kappa, rest):
        """the periodic solution of om f' + kappa(theta) f = rest, for a nonzero mean of kappa"""
        kb = s.mean(kappa)
        Psi = s.antid(kappa - kb) / om
        e = arr([gmpy2.exp(x) for x in Psi])
        r = e * rest
        A, B = s.fwd(r)
        wh = om * s.h
        den = kb * kb + wh * wh
        g = s.inv((kb * A - wh * B) / den, (wh * A + kb * B) / den)
        return g / e


def conv(X, Y, k, lo=0):
    """the order k coefficient of the product of two series, summing X[i] Y[k - i] for i = lo..k"""
    out = X[lo] * Y[k - lo]
    for i in range(lo + 1, k + 1):
        out = out + X[i] * Y[k - i]
    return out


class Cone:
    """the series at the cone for the crossing field m0 (a grid vector), n = D - 2 and omega"""

    def __init__(s, n, om, m0, K, N, bits=220, mut=None):
        setbits(bits)
        s.n, s.om, s.K, s.mut = mpfr(n), mpfr(om), K, mut
        s.g = Grid(N)
        s.mexp = []
        one = arr([1] * N)
        zero = arr([0] * N)
        s.one, s.zero = one, zero
        n_, g = s.n, s.g
        s.m = [m0]
        # a_0: b = 1 / a^2 obeys om b' - (2 m0^2 + n - 1) b = -(n - 1)
        A = 2 * m0 * m0 + n_ - 1
        b = g.solve(s.om, -A, arr([-(n_ - 1)] * N))
        a0 = arr([1 / gmpy2.sqrt(x) for x in b])
        if mut == "constraint":
            a0 = a0 + mpfr("1e-3")
        s.a = [a0]
        s.c = [one if mut != "clock" else one * mpfr("1.01")]
        s.p, s.G, s.a2, s.s2, s.a3 = [], [], [a0 * a0], [], [a0 * a0 * a0]
        s.build()

    def build(s):
        n_, om, g = s.n, s.om, s.g
        a, c, m, p, G, a2, a3 = s.a, s.c, s.m, s.p, s.G, s.a2, s.a3
        one = s.one
        s.xM = []
        for k in range(s.K + 1):
            g1 = [a2[j] - (one if j == 0 else 0) for j in range(k + 1)]
            G.append((n_ - 1) * conv(c, g1, k))
            c.append((k * c[k] - G[k]) / (k + 1))
            e0 = one + c[1]
            if s.mut == "exponent":
                e0 = e0 * mpfr("1.02")
            kap = (k + 1) * e0 - n_ / 2
            s.mexp.append(g.mean(kap))
            rest = (n_ / 2) * m[k]
            if k > 0:
                e = [one + c[1]] + [c[i + 1] for i in range(1, k + 1)]
                q = [e[0]] + [e[i] - e[i - 1] for i in range(1, k + 1)]
                rest = rest + om * g.d(p[k - 1])
                for j in range(k):
                    rest = rest - q[k - j] * j * p[j]
                for i in range(1, k + 1):
                    rest = rest + (G[i] - c[i]) * p[k - i] + (n_ / 2) * c[i] * (p[k - i] + m[k - i])
            p.append(g.solve(om, kap, rest))
            pk = p[k]
            # a_(k+1), with s2 = p^2 + m^2
            s.s2.append(conv(p, p, k) + conv(m, m, k))
            Hk = conv(a, s.s2, k) + (n_ - 1) * (a[k] - conv(a, a2, k))
            a.append((2 * k * a[k] - Hk) / (2 * (k + 1)))
            a2.append(conv(a, a, k + 1))
            a3.append(conv(a, a2, k + 1))
            # m_(k+1)
            sser = [2 * one, c[1] - one] + [c[i] for i in range(2, k + 2)]
            r = [sser[0]] + [sser[i] - sser[i - 1] for i in range(1, k + 1)]
            rhs = om * g.d(m[k])
            if k > 0:
                rhs = rhs - om * g.d(m[k - 1])
            for j in range(k):
                rhs = rhs - r[k - j] * (j + 1) * m[j + 1]
            pmser = [p[j] + m[j] for j in range(k + 1)]
            rhs = rhs + conv(G, m, k) - conv(c, m, k) + (n_ / 2) * conv(c, pmser, k)
            m.append(rhs / (2 * (k + 1)))
        s.finish()

    def finish(s):
        """the constraint x M = 0 at orders 0..K - 1 (the orders that use a_(k+1) and m_(k+1))"""
        g, om = s.g, s.om
        a, c, p, m = s.a, s.c, s.p, s.m
        ac = [conv(a, c, k) for k in range(len(a))]
        pm2 = [conv(p, p, k) - conv(m, m, k) for k in range(len(p))]
        s.xM = []
        for k in range(len(p)):
            t = om * g.d(a[k])
            if k > 0:
                t = t - om * g.d(a[k - 1])
            t = t - (k + 1) * a[k + 1] + 2 * k * a[k]
            if k > 0:
                t = t - (k - 1) * a[k - 1]
            t = t - conv(ac, pm2, k) / 2
            s.xM.append(t)

    def at(s, name, u):
        S = getattr(s, name)
        out = S[0] * 0
        uk = mpfr(1)
        for k in range(len(S) if name in "pmac" else 0):
            out = out + S[k] * uk
            uk = uk * u
        return out


class Center:
    """the series in x at the center, from the free p_1(theta) (p = x p_1 + ..., m_1 = -p_1) and c_0(theta); a_0 = 1"""

    def __init__(s, n, om, p1, c0, K, N, bits=220):
        setbits(bits)
        s.n, s.om, s.K = mpfr(n), mpfr(om), K
        g = s.g = Grid(N)
        n_, one, zero = s.n, arr([1] * N), arr([0] * N)
        a, c, p, m, G = [one, zero], [c0], [zero, p1], [zero, -p1], [zero]
        s.a, s.c, s.p, s.m, s.G = a, c, p, m, G
        a2 = [one]
        for j in range(1, K + 1):
            if j > 1:
                a.append(zero)
                p.append(zero)
                m.append(zero)
            if j >= 2:
                a2 = [conv(a, a, i) for i in range(j + 1)]
                s2 = [conv(p, p, i) + conv(m, m, i) for i in range(j + 1)]
                T = conv(a, s2, j) + (n_ - 1) * (a[j] - conv(a, a2, j))
                a[j] = T / (2 * j + 2 * (n_ - 1))
            a2 = [conv(a, a, i) for i in range(j + 1)]
            g1 = [a2[i] - (one if i == 0 else 0) for i in range(j + 1)]
            cj = (n_ - 1) * sum((g1[i] * c[j - i] for i in range(2, j + 1)), zero)
            c.append(cj / j)
            G.append(cj)
            if j == 1:
                continue
            pm = [p[i] + m[i] for i in range(j + 1)]
            r3 = -om * g.d(p[j - 1]) - (j - 1) * p[j - 1]
            r4 = -om * g.d(m[j - 1]) - (j - 1) * m[j - 1]
            for l in range(1, j + 1):
                r3 = r3 + (G[l] - c[l]) * p[j - l] + (n_ / 2) * c[l] * pm[j - l]
                r4 = r4 - G[l] * m[j - l] + c[l] * m[j - l] - (n_ / 2) * c[l] * pm[j - l]
            for l in range(1, j):
                r3 = r3 + c[l] * (j - l) * p[j - l]
                r4 = r4 - c[l] * (j - l) * m[j - l]
            r3, r4 = r3 / c[0], r4 / c[0]
            A, B, C, D = 1 - j - n_ / 2, -n_ / 2, n_ / 2, j - 1 + n_ / 2
            det = A * D - B * C
            p[j] = (D * r3 - B * r4) / det
            m[j] = (A * r4 - C * r3) / det

    def at(s, name, x):
        S = getattr(s, name)
        out = S[0] * 0
        xk = mpfr(1)
        for k in range(len(S)):
            out = out + S[k] * xk
            xk = xk * x
        return out


def dmat(N):
    """the spectral derivative matrix on N = 2H + 1 equally spaced points of [0, 2 pi), float64"""
    H = (N - 1) // 2
    th = 2 * np.pi * np.arange(N) / N
    C = np.array([np.cos(h * th) for h in range(H + 1)])
    S = np.array([np.sin(h * th) for h in range(H + 1)])
    F = np.zeros((N, N))
    F[: H + 1] = C * 2 / N
    F[0] = 1 / N
    F[H + 1:] = S[1:] * 2 / N
    I = np.zeros((N, N))
    I[:, : H + 1] = C.T
    I[:, H + 1:] = S[1:].T
    return I @ Dcoef(H) @ F


def Dcoef(H):
    """d/dtheta on the coefficients (A_0, A_1.., B_1..): A' = h B, B' = -h A"""
    N = 2 * H + 1
    Dc = np.zeros((N, N))
    for h in range(1, H + 1):
        Dc[h, H + h] = h
        Dc[H + h, h] = -h
    return Dc


def rhs(x, y, n, om, D):
    """d/dx of (p, m, a, c) on the grid (E1 to E4), and the Jacobian of that right side"""
    N = len(y) // 4
    p, m, a, c = y[:N], y[N: 2 * N], y[2 * N: 3 * N], y[3 * N:]
    a2 = a * a
    G = (n - 1) * c * (a2 - 1)
    d3 = x * (x - c)
    d4 = x * (x + c)
    N3 = -x * om * (D @ p) + G * p - c * p + n / 2 * c * (p + m)
    N4 = -x * om * (D @ m) - G * m + c * m - n / 2 * c * (p + m)
    f = np.concatenate([N3 / d3, N4 / d4, (a * (p * p + m * m) + (n - 1) * (a - a * a2)) / (2 * x), G / x])
    return f


def rhs_jac(x, y, n, om, D):
    N = len(y) // 4
    p, m, a, c = y[:N], y[N: 2 * N], y[2 * N: 3 * N], y[3 * N:]
    a2 = a * a
    G = (n - 1) * c * (a2 - 1)
    d3 = x * (x - c)
    d4 = x * (x + c)
    N3 = -x * om * (D @ p) + G * p - c * p + n / 2 * c * (p + m)
    N4 = -x * om * (D @ m) - G * m + c * m - n / 2 * c * (p + m)
    I = np.eye(N)
    J = np.zeros((4 * N, 4 * N))
    dg = lambda v: np.diag(v)
    J[:N, :N] = (-x * om * D + dg(G - c + n / 2 * c)) / d3[:, None]
    J[:N, N: 2 * N] = dg(n / 2 * c / d3)
    J[:N, 2 * N: 3 * N] = dg(2 * (n - 1) * c * a * p / d3)
    J[:N, 3 * N:] = dg(((n - 1) * (a2 - 1) * p - p + n / 2 * (p + m)) / d3 + N3 / (x * (x - c) ** 2))
    J[N: 2 * N, :N] = dg(-n / 2 * c / d4)
    J[N: 2 * N, N: 2 * N] = (-x * om * D + dg(-G + c - n / 2 * c)) / d4[:, None]
    J[N: 2 * N, 2 * N: 3 * N] = dg(-2 * (n - 1) * c * a * m / d4)
    J[N: 2 * N, 3 * N:] = dg((-(n - 1) * (a2 - 1) * m + m - n / 2 * (p + m)) / d4 - N4 / (x * (x + c) ** 2))
    J[2 * N: 3 * N, :N] = dg(a * p / x)
    J[2 * N: 3 * N, N: 2 * N] = dg(a * m / x)
    J[2 * N: 3 * N, 2 * N: 3 * N] = dg((p * p + m * m + (n - 1) * (1 - 3 * a2)) / (2 * x))
    J[3 * N:, 2 * N: 3 * N] = dg(2 * (n - 1) * c * a / x)
    J[3 * N:, 3 * N:] = dg((n - 1) * (a2 - 1) / x)
    dom = np.concatenate([-x * (D @ p) / d3, -x * (D @ m) / d4, 0 * a, 0 * c])
    return J, dom


def transport(y0, S0, xa, xb, n, om, D, rtol=1e-12, atol=1e-14):
    """integrate y' = f from xa to xb together with the variational columns S0 (4N x k; the last column is d/d om when `domcol`)"""
    from scipy.integrate import solve_ivp
    N4 = len(y0)
    k = S0.shape[1]

    def f(x, z):
        y = z[:N4]
        Y = z[N4:].reshape(N4, k)
        J, dom = rhs_jac(x, y, n, om, D)
        dY = J @ Y
        dY[:, -1] += dom
        return np.concatenate([rhs(x, y, n, om, D), dY.ravel()])

    r = solve_ivp(f, (xa, xb), np.concatenate([y0, S0.ravel()]), method="DOP853", rtol=rtol, atol=atol)
    z = r.y[:, -1]
    return z[:N4], z[N4:].reshape(N4, k), r.nfev


def cmd_transport():
    """the right side against the stored state: from x = 0.03 to x = 0.4 and from x = 0.9 down to 0.4, at every harmonic the state holds"""
    z = np.load(D4)
    F, om, n = z["F"], float(z["om"]), float(z["n"])
    Hs = int(kw.get("Hs", 40))
    N = 2 * Hs + 1
    D = dmat(N)
    th = 2 * np.pi * np.arange(N) / N

    def grid(v):
        A, B = harmonics(v, Hs)
        return sum(A[h] * np.cos(h * th) + B[h] * np.sin(h * th) for h in range(Hs + 1))

    def y_at(x):
        st = state_fields(F, x)
        return np.concatenate([grid(st[i]) for i in range(4)])

    for xa, xb in ((0.03, 0.4), (0.9, 0.4), (0.4, 0.8)):
        y0 = y_at(xa)
        yb, _, nf = transport(y0, np.zeros((len(y0), 1)), xa, xb, n, om, D)
        ref = y_at(xb)
        err = [float(np.abs(yb[i * N: (i + 1) * N] - ref[i * N: (i + 1) * N]).max() / np.abs(ref[i * N: (i + 1) * N]).max()) for i in range(4)]
        print(f"x {xa} -> {xb}: relative max diff p m a c " + " ".join(f"{e:.1e}" for e in err), f"({nf} evaluations)")


def sup(v):
    return max(abs(x) for x in v)


D4 = kw.get("state", "/home/nathan/Source/out-coneside/in/d4.npz")


def harmonics(f, Hs):
    """A_h, B_h (h = 0..Hs) of samples at theta_j = 2 pi j / N, as floats"""
    N = len(f)
    X = np.fft.rfft(f) / N
    A, B = 2 * X.real[: Hs + 1], -2 * X.imag[: Hs + 1]
    A[0] = X.real[0]
    B[0] = 0
    return A, B


def on_grid(g, A, B):
    """the trigonometric polynomial with floats A_h, B_h on the grid g, in mpfr"""
    Hs = len(A) - 1
    Am = arr([0] * (g.H + 1))
    Bm = arr([0] * (g.H + 1))
    for h in range(Hs + 1):
        Am[h], Bm[h] = mpfr(float(A[h])), mpfr(float(B[h]))
    return g.inv(Am, Bm)


def cheb_interp(F, q):
    """barycentric interpolation of rows of F (Nq + 1 nodes q_j = (1 - cos(pi j / Nq)) / 2) at the point q"""
    Nq = F.shape[0] - 1
    qj = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2
    w = (-1.0) ** np.arange(Nq + 1)
    w[0] /= 2
    w[-1] /= 2
    d = q - qj
    if np.any(d == 0):
        return F[int(np.argmin(abs(d)))]
    t = w / d
    return (t[:, None] * F).sum(0) / t.sum()


def state_fields(F, x):
    """p, m, a, c of the stored state at x, on its tau samples.  The nodes x_j = sqrt(q_j) are the half t >= 0 of the 2 Nq + 1 Chebyshev
    points of [-1, 1]; a and c are even in x, and p(-x) = m(x) (p + m is even and p - m is odd), so each field is interpolated on the whole set"""
    Nq = F.shape[1] - 1
    t = np.cos(np.pi * np.arange(2 * Nq + 1) / (2 * Nq))[::-1]
    w = (-1.0) ** np.arange(2 * Nq + 1)
    w[0] /= 2
    w[-1] /= 2
    d = x - t
    j = np.where(d == 0)[0]
    W = (w / np.where(d == 0, 1, d)) if len(j) == 0 else np.eye(2 * Nq + 1)[j[0]]
    W = W / W.sum() if len(j) == 0 else W
    out = []
    for r, mirror in ((0, 1), (1, 0), (2, 2), (3, 3)):
        pos = F[r]
        neg = F[mirror] if mirror < 2 else F[r]
        full = np.concatenate([neg[:0:-1], pos], axis=0)
        out.append((W[:, None] * full).sum(0))
    return out


def cmd_state():
    bits, Hs, N, K = int(kw.get("bits", 220)), int(kw.get("Hs", 35)), int(kw.get("N", 191)), int(kw.get("K", 50))
    z = np.load(D4)
    F, om, n = z["F"], float(z["om"]), float(z["n"])
    setbits(bits)
    g = Grid(N)
    Am, Bm = harmonics(F[1, -1], Hs)
    m0 = on_grid(g, Am, Bm)
    S = Cone(n, om, m0, K, N, bits=bits, mut=MUT)
    for name, r in (("a", 2), ("p", 0)):
        A, B = harmonics(F[r, -1], Hs)
        ref = on_grid(g, A, B)
        print(f"cone order 0: {name} series against the state at x = 1: max diff {float(sup(getattr(S, name)[0] - ref)):.2e} of {float(sup(ref)):.2g}")
    for x in [float(v) for v in kw.get("xs", "0.9,0.8,0.7").split(",")]:
        u = mpfr(1) - mpfr(x)
        st = state_fields(F, x)
        row = []
        for nm, i, ser in zip("pmac", range(4), (S.p, S.m, S.a, S.c)):
            A, B = harmonics(st[i], Hs)
            ref = on_grid(g, A, B)
            val = sum((ser[k] * u ** k for k in range(K + 1)), ref * 0)
            row.append(f"{nm} {float(sup(val - ref) / sup(ref)):.2e}")
        print(f"x = {x}: relative max diff, K = {K}: " + ", ".join(row))
    print("mean exponents", [f"{float(v):.4f}" for v in S.mexp[:6]])
    rr = []
    for k in range(10, K + 1, 10):
        nk = max(float(sup(S.p[k])), float(sup(S.m[k])), float(sup(S.a[k])), float(sup(S.c[k])))
        rr.append((k, nk ** (-1 / k)))
    print("root test", rr)


def center_data(F, Hs, nodes=8):
    """p_1 = lim (p - m) / (2 x) by extrapolation in q = x^2 from the first nodes (it is analytic in q), and c_0, as harmonics up to Hs"""
    Nq = F.shape[1] - 1
    qj = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2
    idx = np.arange(1, nodes + 1)
    lag = np.ones(nodes)
    for i in range(nodes):
        for j in range(nodes):
            if i != j:
                lag[i] *= (0 - qj[idx[j]]) / (qj[idx[i]] - qj[idx[j]])
    p1 = (lag[:, None] * ((F[0, idx] - F[1, idx]) / (2 * np.sqrt(qj[idx, None])))).sum(0)
    return harmonics(p1, Hs), harmonics(F[3, 0], Hs)


def cmd_center():
    """the center series built from p_1 and c_0 of the state, against the state's nodes nearest the center"""
    bits, Hs, N, K = int(kw.get("bits", 160)), int(kw.get("Hs", 95)), int(kw.get("N", 191)), int(kw.get("K", 30))
    z = np.load(D4)
    F, om, n = z["F"], float(z["om"]), float(z["n"])
    setbits(bits)
    g = Grid(N)
    (A1, B1), (A0, B0) = center_data(F, Hs, int(kw.get("nodes", 8)))
    S = Center(n, om, on_grid(g, A1, B1), on_grid(g, A0, B0), K, N, bits=bits)
    Nq = F.shape[1] - 1
    qj = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2
    for j in [int(v) for v in kw.get("nodes_at", "1,2,3,5,8").split(",")]:
        x = float(np.sqrt(qj[j]))
        row = []
        for nm, i in zip("pmac", range(4)):
            A, B = harmonics(F[i, j], Hs)
            ref = on_grid(g, A, B)
            val = S.at(nm, mpfr(x))
            row.append(f"{nm} {float(sup(val - ref) / sup(ref)):.2e}")
        print(f"node {j} (x = {x:.4f}): relative max diff, K = {K}: " + ", ".join(row), flush=True)
    rr = []
    for k in range(5, K + 1, 5):
        nk = max(float(sup(S.p[k])), float(sup(S.m[k])), float(sup(S.a[k])), float(sup(S.c[k])))
        rr.append((k, round(nk ** (-1 / k), 4)))
    print("root test", rr)


class Profile:
    """the stored state on N = 2 Hs + 1 theta points at any x, from the 2 Nq + 1 Chebyshev points of [-1, 1] (p(-x) = m(x); a, c even)"""

    def __init__(s, F, Hs, N):
        Nq = F.shape[1] - 1
        s.t = np.cos(np.pi * np.arange(2 * Nq + 1) / (2 * Nq))[::-1]
        w = (-1.0) ** np.arange(2 * Nq + 1)
        w[0] /= 2
        w[-1] /= 2
        s.w = w
        s.N = N

        def regrid(f):
            X = np.fft.rfft(f, axis=-1) / f.shape[-1]
            Y = np.zeros(f.shape[:-1] + (N // 2 + 1,), dtype=complex)
            Y[..., : Hs + 1] = X[..., : Hs + 1]
            return np.fft.irfft(Y * N, n=N, axis=-1)

        s.full = []
        for r, mirror in ((0, 1), (1, 0), (2, 2), (3, 3)):
            pos = regrid(F[r])
            neg = regrid(F[mirror]) if mirror < 2 else pos
            s.full.append(np.concatenate([neg[:0:-1], pos], axis=0))

    def at(s, x):
        d = x - s.t
        j = np.where(d == 0)[0]
        W = s.w / np.where(d == 0, 1, d) if len(j) == 0 else np.eye(len(s.t))[j[0]]
        W = W / W.sum() if len(j) == 0 else W
        return np.concatenate([W @ f for f in s.full])


def transport_tangent(S0, xa, xb, prof, n, om, D, rtol=1e-11, atol=1e-13):
    """the columns S0 (4N x k) carried from xa to xb by the linearized equations about the stored state; the last column also gets
    the explicit omega term"""
    from scipy.integrate import solve_ivp
    N4, k = S0.shape

    def f(x, z):
        J, dom = rhs_jac(x, prof.at(x), n, om, D)
        dY = J @ z.reshape(N4, k)
        dY[:, -1] += dom
        return dY.ravel()

    r = solve_ivp(f, (xa, xb), S0.ravel(), method="DOP853", rtol=rtol, atol=atol)
    return r.y[:, -1].reshape(N4, k), r.nfev


def sector(H, par):
    return [h for h in range(H + 1) if par == "all" or h % 2 == (1 if par == "odd" else 0)]


class Iso:
    """the matching map at x = xm.  Unknowns: harmonics up to Hmax of p_1 and c_0 (center series) and m_0 (cone series), and omega.
    Mismatch: p, m, c of the center series carried to xm minus those of the cone series carried to xm.  The columns are tangents of the
    series about the stored state (mpfr differences at eps = 1e-25), carried to xm by the linearized equations about the stored state."""

    def __init__(s, F, om, n, par, Hmax, Nt=191, Hc=95, Hk=31, Kc=30, Kk=40, xc=0.006, uc=0.2, xm=0.4, bits=160, mut=None):
        s.F, s.om, s.n, s.par, s.Hmax, s.Nt, s.Kc, s.Kk, s.xc, s.uc, s.xm, s.bits, s.mut = F, om, n, par, Hmax, Nt, Kc, Kk, xc, uc, xm, bits, mut
        s.Nk = 2 * Hk + 1
        s.D = dmat(Nt)
        s.prof = Profile(F, Hc, Nt)
        (A1, B1), (A0, B0) = center_data(F, Hc)
        Am, Bm = harmonics(F[1, -1], Hk)
        s.base = [[A1, B1], [A0, B0], [Am, Bm]]
        s.pars = ["odd", "even", "odd"] if par == "sym" else ["all"] * 3
        for i in range(3):
            for k in range(2):
                v = s.base[i][k]
                keep = np.array([h in sector(len(v) - 1, s.pars[i]) for h in range(len(v))])
                v[~keep] = 0
                if k == 1:
                    v[0] = 0
        s.co = [(i, kind, h) for i in range(3) for kind in (0, 1) for h in sector(Hmax, s.pars[i]) if not (kind == 1 and h == 0)]
        s.nu = len(s.co)

    def grid_of(s, i, g, hit=None, eps=None):
        A, B = s.base[i]
        Am, Bm = arr([0] * (g.H + 1)), arr([0] * (g.H + 1))
        for h in range(min(len(A), g.H + 1)):
            Am[h], Bm[h] = mpfr(float(A[h])), mpfr(float(B[h]))
        if hit is not None and hit[0] == i:
            (Am, Bm)[hit[1]][hit[2]] += eps
        return g.inv(Am, Bm)

    def series(s, which, om, hit=None, eps=None):
        if which == "c":
            S = Center(s.n, om, s.grid_of(0, s.gcen, hit, eps), s.grid_of(1, s.gcen, hit, eps), s.Kc, s.Nt, bits=s.bits)
            return np.concatenate([np.array([float(v) for v in S.at(nm, mpfr(s.xc))]) for nm in "pmac"])
        S = Cone(s.n, om, s.grid_of(2, s.gcon, hit, eps), s.Kk, s.Nk, bits=s.bits, mut=s.mut)
        return np.concatenate([np.array([float(v) for v in S.at(nm, mpfr(1) - mpfr(s.uc))]) for nm in "pmac"])

    def tangents(s):
        setbits(s.bits)
        s.gcen, s.gcon = Grid(s.Nt), Grid(s.Nk)
        eps = mpfr("1e-25")
        out = {}
        for which, blocks in (("c", (0, 1)), ("k", (2,))):
            def raw(om, hit=None, e=None, which=which):
                setbits(s.bits)
                if which == "c":
                    S = Center(s.n, om, s.grid_of(0, s.gcen, hit, e), s.grid_of(1, s.gcen, hit, e), s.Kc, s.Nt, bits=s.bits)
                    return np.concatenate([np.array(list(S.at(nm, mpfr(s.xc)))) for nm in "pmac"])
                S = Cone(s.n, om, s.grid_of(2, s.gcon, hit, e), s.Kk, s.Nk, bits=s.bits, mut=s.mut)
                return np.concatenate([np.array(list(S.at(nm, mpfr(1) - mpfr(s.uc)))) for nm in "pmac"])

            y0 = raw(mpfr(s.om))
            cols = []
            for j, hit in enumerate(s.co):
                if hit[0] in blocks:
                    cols.append((j, [float(v) for v in (raw(mpfr(s.om), hit, eps) - y0) / eps]))
            cols.append((s.nu, [float(v) for v in (raw(mpfr(s.om) + eps) - y0) / eps]))
            out[which] = (np.array([float(v) for v in y0]), cols)
        return out

    def pad(s, y):
        """a 4 Nk vector of grid values on the cone series' grid onto the transport grid, by harmonics"""
        r = []
        for i in range(4):
            f = y[i * s.Nk: (i + 1) * s.Nk]
            X = np.fft.rfft(f) / s.Nk
            Y = np.zeros(s.Nt // 2 + 1, dtype=complex)
            Y[: len(X)] = X
            r.append(np.fft.irfft(Y * s.Nt, n=s.Nt))
        return np.concatenate(r)

    def coef(s, f, i):
        X = np.fft.rfft(f, axis=0) / s.Nt
        A, B = 2 * X.real, -2 * X.imag
        A[0] = X.real[0]
        B[0] = 0
        return [A, B]

    def evaluate(s):
        t0 = time.time()
        T = s.tangents()
        print(f"  series and tangents {time.time() - t0:.0f} s", flush=True)
        N = s.Nt
        cols = {}
        for which, xa in (("c", s.xc), ("k", 1 - s.uc)):
            y0, cl = T[which]
            S0 = np.array([c for _, c in cl]).T
            if which == "k":
                S0 = np.array([s.pad(S0[:, j]) for j in range(S0.shape[1])]).T
            Y, nf = transport_tangent(S0, xa, s.xm, s.prof, s.n, s.om, s.D)
            print(f"  {which}: carried to xm, {nf} evaluations, {time.time() - t0:.0f} s", flush=True)
            for (j, _), col in zip(cl, Y.T):
                cols.setdefault(j, np.zeros(4 * N))
                cols[j] = cols[j] + (col if which == "c" else -col)
        Jm = np.array([cols.get(j, np.zeros(4 * N)) for j in range(s.nu + 1)]).T
        fld = lambda v, i: v[i * N: (i + 1) * N]
        blk_field = {0: 0, 1: 3, 2: 1}
        J = np.zeros((s.nu, s.nu + 1))
        Ja = np.zeros((s.nu, s.nu + 1))
        for j in range(s.nu + 1):
            C = {i: s.coef(fld(Jm[:, j], blk_field[i]), i) for i in range(3)}
            Ca = s.coef(fld(Jm[:, j], 2), 1)
            for r, (i, kind, h) in enumerate(s.co):
                J[r, j] = C[i][kind][h]
                Ja[r, j] = Ca[kind][h] if i == 1 else 0.0
        base_c = (T["c"][0], s.prof.at(s.xc))
        base_k = (s.pad(T["k"][0]) if False else T["k"][0], s.prof.at(1 - s.uc))
        return J, Ja, base_c, base_k, T

    def shift(s):
        z = np.zeros(s.nu)
        for r, (i, kind, h) in enumerate(s.co):
            A, B = s.base[i]
            z[r] = h * B[h] if kind == 0 else -h * A[h]
        return z


def cmd_iso():
    """the matching map's linear part at the state of solution 1, for perturbations and mismatches limited to the first H harmonics"""
    par = kw.get("sector", "sym")
    Hs = [int(v) for v in kw.get("Hlist", "3,5,7,9,11,13,15").split(",")]
    z = np.load(D4)
    F, om, n = z["F"], float(z["om"]), float(z["n"])
    I = Iso(F, om, n, par, max(Hs), xc=float(kw.get("xc", 0.006)), uc=float(kw.get("uc", 0.2)), xm=float(kw.get("xm", 0.4)),
            Hk=int(kw.get("Hk", 15)), Hc=int(kw.get("Hc", 95)), Kc=int(kw.get("Kc", 30)), Kk=int(kw.get("Kk", 40)), bits=int(kw.get("bits", 160)), mut=MUT)
    J, Ja, (yc, sc), (yk, sk), T = I.evaluate()
    N = I.Nt
    dc = max(float(np.abs(yc[i * N: (i + 1) * N] - sc[i * N: (i + 1) * N]).max()) for i in range(4))
    ykp = I.pad(yk)
    dk = max(float(np.abs(ykp[i * N: (i + 1) * N] - sk[i * N: (i + 1) * N]).max()) for i in range(4))
    print(f"series against the state: center at x = {I.xc}: {dc:.2e}; cone at x = {1 - I.uc:.2f}: {dk:.2e}", flush=True)
    z0 = I.shift()
    rows = []
    for H in Hs:
        idx = [r for r, (i, kind, h) in enumerate(I.co) if h <= H]
        JH = J[np.ix_(idx, idx + [I.nu])]
        zH = z0[idx]
        border = np.concatenate([zH, [0.0]]) if MUT != "nofix" else np.zeros(len(idx) + 1)
        Jb = np.vstack([JH, border])
        sv = np.linalg.svd(Jb, compute_uv=False)
        Uj, Sj, Vj = np.linalg.svd(JH)
        nv = Vj[-1]
        nsh = np.concatenate([zH, [0.0]])
        cosang = abs(nv @ nsh) / np.linalg.norm(nsh)
        JaH = Ja[np.ix_(idx, idx + [I.nu])]
        slave = np.abs(JaH @ nv).max() / max(np.abs(JaH).max(), 1e-300)
        rows.append((H, len(idx), float(Sj[-1]), float(Sj[-2]), float(sv[-1]), float(sv[0]), float(cosang), float(slave)))
        print("H %2d  unknowns %3d  J: smallest %.3e next %.3e  bordered: smallest %.3e largest %.3e  cos(null, shift) %.4f  a-row on null %.2e" % rows[-1], flush=True)
    return rows


def cmd_centerplant():
    """the center series for a planted p1, c0: its values at x = 0.03 carried to x = 0.06 by the ODE against its values at 0.06"""
    bits, N, K, Hs = int(kw.get("bits", 220)), int(kw.get("N", 63)), int(kw.get("K", 30)), int(kw.get("Hs", 12))
    setbits(bits)
    n, om = 2.0, 1.5
    g = Grid(N)
    P1 = mpfr("0.2") * g.C[1] + mpfr("0.1") * g.S[3]
    C0 = mpfr("0.4") + mpfr("0.1") * g.C[2]
    S = Center(n, om, P1, C0, K, N, bits=bits)
    Nd = 2 * Hs + 1
    D = dmat(Nd)
    th = 2 * np.pi * np.arange(Nd) / Nd
    P1d = 0.2 * np.cos(th) + 0.1 * np.sin(3 * th)
    C0d = 0.4 + 0.1 * np.cos(2 * th)

    def ser(x):
        out = []
        for nm in "pmac":
            v = S.at(nm, mpfr(x))
            A, B = g.fwd(v)
            out.append(sum(float(A[h]) * np.cos(h * th) + float(B[h]) * np.sin(h * th) for h in range(Hs + 1)))
        return np.concatenate(out)

    xa, xb = 0.03, 0.06
    ya, yb = ser(xa), ser(xb)
    yt, _, nf = transport(ya, np.zeros((len(ya), 1)), xa, xb, n, om, D)
    err = [float(np.abs(yt[i * Nd: (i + 1) * Nd] - yb[i * Nd: (i + 1) * Nd]).max()) for i in range(4)]
    print("sizes", [float(np.abs(yb[i * Nd: (i + 1) * Nd]).max()) for i in range(4)])
    print("series at 0.03 carried to 0.06 against the series at 0.06, abs max diff p m a c", " ".join(f"{e:.1e}" for e in err))


def main():
    cmd = ARGS[0] if ARGS else "test"
    if cmd == "iso":
        return cmd_iso()
    if cmd == "centerplant":
        return cmd_centerplant()
    if cmd == "transport":
        return cmd_transport()
    if cmd == "center":
        return cmd_center()
    if cmd == "test":
        return cmd_test()
    if cmd == "state":
        return cmd_state()
    raise SystemExit(f"unknown command {cmd}")


def cmd_test():
    setbits(220)
    N, K = int(kw.get("N", 63)), int(kw.get("K", 20))
    om, n = mpfr("1.5"), 2
    g = Grid(N)
    m0 = mpfr("0.25") + mpfr("0.08") * g.C[1]
    S = Cone(n, om, m0, K, N, mut=MUT)
    for k in range(K):
        print(k, float(sup(S.xM[k])), float(sup(S.p[k])), float(sup(S.m[k])), float(S.mexp[k]))


if __name__ == "__main__":
    main()
