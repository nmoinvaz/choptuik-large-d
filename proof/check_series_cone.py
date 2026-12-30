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
    for x in (0.9, 0.8, 0.7):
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


def main():
    cmd = ARGS[0] if ARGS else "test"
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
