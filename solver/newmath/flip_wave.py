#!/usr/bin/env python3
"""draft"""
import csv
import math
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate")
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import center_exact as ce  # noqa: E402
import rest_length as rl  # noqa: E402
sys.argv = argv


def rise(u):
    return 1 / (1 + np.exp(-(np.clip(np.real(u), -600, 600) + 1j * np.imag(u))))


def well(x):
    x = np.where(np.abs(np.real(x)) > 30, 30, x)
    return 2 / np.sinh(x)**2 - 0.75 / np.cosh(x)**2


class Weight:
    """phi = v^(-lam) G(ln U, R), R = U v, U = T - X, v = -X - T: smooth in v, G = 1 at the cone, factor -e^d for each rest, in the potential of all reversals. ln U runs beside the real
    axis, moved by i off, so that a reversal's line is passed at the imaginary distance `beside` at R = top"""

    def __init__(q, n, h, top, beside=0.6, N=None, m2=None, on=1.0, order=60, part=0.6, rtol=1e-13, lam=None, cut=33):
        import mpmath as mp
        from scipy.integrate import solve_ivp
        q.n, q.h, q.d, q.a, q.on, q.top = n, h, n * h / 2, math.atanh(1 / math.sqrt(n + 1)), on, top
        q.w0, q.m2, q.off = 2 * q.a, 2 - n / 4 if m2 is None else m2, math.asin(beside / math.sqrt(q.d**2 + top))
        q.N = N = N or next(v for p in range(5, 12) for v in (2**p, 3 * 2**(p - 1)) if v > 3 * cut / q.off * q.w0 / 2 / math.pi)
        q.lam = complex(q.d, math.pi) / q.w0 if lam is None else lam
        q.x0 = math.log(2 * q.d) - q.a
        q.x, j = q.x0 + q.w0 * np.arange(N) / N, np.fft.fftfreq(N, 1 / N)
        q.z, q.ik = q.x + 1j * q.off, 2j * np.pi * j / q.w0
        keep = np.abs(q.ik) * q.off < cut                                       # beyond this the modes are rounding
        r = 4 * q.d * min(q.d * math.sin(q.off), 0.75)                          # inside the nearest pole of the potentials in R
        q.R0, K = part * r, 384
        M = np.array([q.mass(q.z, w) for w in 0.8 * r * np.exp(2j * np.pi * np.arange(K) / K)])
        M = (np.fft.fft(M, axis=0) / K)[:order] / (0.8 * r)**np.arange(order)[:, None]
        C, c = [np.where(np.arange(N) == 0, 1 + 0j, 0)], [np.ones(N, complex)]
        for p in range(1, order + 1):
            C.append(-0.25 * keep * np.fft.fft(sum(M[p - 1 - i] * c[i] for i in range(p))) / N / (q.ik + p) / (p - q.lam))
            c.append(np.fft.ifft(C[-1] * N))
        q.C, P = np.array(C), q.R0**np.arange(order + 1)
        q.last = np.abs(q.C[-1]).max() * P[-1]
        start, size = np.concatenate([P @ q.C, (P * (np.arange(order + 1) - q.lam)) @ q.C]), np.real(q.lam) / 2

        def f(y, u):                                                            # G and H = R G_R - lam G, over R^size
            R, G, H = math.exp(y), u[:N], u[N:]
            return np.concatenate([H + (q.lam - size) * G, -(q.ik + size) * H - R / 4 * keep * np.fft.fft(q.mass(q.z, R) * np.fft.ifft(G))])
        q.size, q.unit = size, np.abs(start).max() * q.R0**-size
        o = solve_ivp(f, (math.log(q.R0), math.log(top)), start * q.R0**-size / q.unit, method="DOP853", rtol=rtol, atol=rtol * 0.01, dense_output=True)
        q.sol, q.evals = o.sol, o.nfev
        q.norm = complex(mp.mpf(math.sqrt(q.m2) / 2)**(-mp.mpc(q.lam)) / mp.gamma(1 - mp.mpc(q.lam)))

    def mass(q, z, R):
        """m^2 and the potentials at ln U = z. A reversal acts from just behind the one before it on"""
        if not q.on:
            return q.m2 + 0 * z

        def to(j):
            e = np.exp(z - (2 * j - 1) * q.a)
            return q.d - (e - R / e) / 2
        return q.m2 + q.on * sum(well(to(j)) * rise((z - q.x0 - (j - 1) * q.w0 - 0.3 * q.w0) / 0.06) for j in range(-2, 4))

    def modes(q, R):
        """Fourier coefficients of G and H on the shifted line at a real R"""
        if R < q.R0:
            P = R**np.arange(len(q.C))
            return P @ q.C, (P * (np.arange(len(q.C)) - q.lam)) @ q.C
        u = q.sol(math.log(R)) * q.unit * R**q.size
        return u[:q.N], u[q.N:]

    def at(q, U, v, nodes=9, across=15):
        """phi, U d phi/dU, v d phi/dv at complex points: polynomials in ln R through real R and in ln U through the shifted line, no wider than the next reversal's line is away"""
        U, v = np.asarray(U, complex), np.asarray(v, complex)
        lU, lR = np.log(U), np.log(U * v)
        out = np.zeros((3, U.size), complex)
        cheb = lambda m: np.cos(np.pi * (np.arange(m) + 0.5) / m)               # noqa: E731
        for i in range(U.size):
            y = lR[i].real + max(0.02, 1.5 * abs(lR[i].imag)) * cheb(nodes)
            line = math.log(q.d + math.sqrt(q.d**2 + abs(U[i] * v[i]))) - q.a
            far = abs((lU[i].real - line + q.w0 / 2) % q.w0 - q.w0 / 2)
            j = np.rint((lU[i].real - q.x0 + min(0.3, max(0.6 * far, 1.5 * q.off)) * cheb(across)) / q.w0 * q.N).astype(int)
            x = q.x0 + j * q.w0 / q.N + 1j * q.off
            for c, t in zip(bary(y, lR[i]), y):
                G, H = (np.fft.ifft(f) * q.N for f in q.modes(math.exp(t)))
                row = bary(x, lU[i])
                g, h, slope = row @ G[j % q.N], row @ H[j % q.N], row @ (np.fft.ifft(q.ik * np.fft.fft(G)))[j % q.N]
                out[:, i] += c * np.array([g, slope + h + q.lam * g, h])
        return out * q.norm * np.exp(-q.lam * np.log(v))


def bary(nodes, x):
    """weights of the polynomial through the nodes at x"""
    w = np.array([1 / np.prod((a - np.delete(nodes, i)) / abs(nodes[0] - nodes[-1]) * 2) for i, a in enumerate(nodes)]) / (x - nodes)
    return w / w.sum()


class Curve:
    """the exact field of a center along b - a = k, as an analytic function of s = (a + b)/2, and the small field beside the reversal at the end of the rest"""

    def __init__(q, c, k, floor=1e-11):
        F, q.c, q.h, q.d = c.field, c, c.h, c.n * c.h / 2
        q.j = j = int(np.argmin(np.abs(F.k - k)))
        q.k, q.m = F.k[j], np.arange(F.N // 2)
        rows = []
        for f in (c.up * F.sig[0][j], c.up * F.sig[2][j], F.l[0][j] + F.s, F.l[2][j], F.y[0][j], F.y[2][j]):
            a = np.fft.rfft(f)[:-1] * np.where(q.m > 0, 2, 1) / F.N
            rows.append(np.where(np.abs(a) > floor * np.abs(a).max(), a, 0))
        last = max(np.flatnonzero(r)[-1] for r in rows) + 1
        q.w, q.f = math.pi / q.h * q.m[:last], np.array(rows)[:, :last]
        q.pole = -math.log(floor) / q.w[-1]                                     # how far from the real axis the field's own singular points are, where a ray to or from the center's reversal passes

    def far(q, x):
        """the distance from the nearest singular point of the field"""
        off = np.abs((x - q.c.t0 + np.outer((q.k / 2, -q.k / 2), np.ones_like(x)) + q.h / 2) % q.h - q.h / 2).min(0)
        return np.sqrt(off**2 + q.pole**2)

    def read(q, s, nodes=22):
        """sqrt2 phi, ln r, y and their k-derivatives at complex s, by a polynomial through the real axis"""
        s = np.atleast_1d(s).astype(complex)
        wide = 0.8 * q.far(s.real)
        x = s.real[:, None] + wide[:, None] * np.cos(np.pi * (np.arange(nodes) + 0.5) / nodes)
        row = np.array([bary(a, b) for a, b in zip(x, s)])
        E = np.exp(1j * x[:, :, None] * q.w)
        sig, sigk, l, lk, y, yk = (np.einsum("ij,ijk->ik", row, (E * 1.0) @ q.f.T) + np.conj(np.einsum("ij,ijk->ik", np.conj(row), E @ q.f.T))).T / 2
        return sig, sigk, l - s, lk, y, yk

    def small(q, s, before=None):
        """U, v and the small field with its k-derivative, along a path s that lies above the real axis, or on it before or after the reversal"""
        c, n, sq = q.c, q.c.n, q.c.sq
        sig, sigk, l, lk, y, yk = q.read(s)
        lev, levk = -sq * sig - (l - c.fixed) - q.h / 2, -sq * sigk - lk              # ln(2 cosh chi)
        th, thk = sq * (l - c.fixed) + sig + q.h * sq / 2, sq * lk + sigk
        chi = np.arccosh(np.exp(lev) / 2 + 0j)
        chi = np.where(np.imag(chi) < 0 if before is None else before, -chi, chi)   # beside the real axis chi lies above it
        t, u = np.tanh(chi), 1 / np.cosh(chi)**2
        chik = levk / t
        size = np.exp(n / 2 * (l - c.fixed))
        D, Dk = y - n * n / (sq * sq - t * t) + n - 1, yk - 2 * n * n * t * u / (sq * sq - t * t)**2 * chik
        f, fk = (1 + u / n)**2 / t, (-4 * u * (1 + u / n) / n - (1 + u / n)**2 * u / t**2) * chik
        P, Pk = -size * f * D, -size * (n / 2 * lk * f * D + fk * D + f * Dk)
        e = math.exp(math.atanh(1 / sq))
        return dict(U=e * (q.d + chi - th), v=-(th + q.d + chi) / e, Uk=e * (chik - thk), vk=-(thk + chik) / e, P=P, Pk=Pk, chi=chi, th=th, dy=D)

    def middle(q):
        """the share of the rest at which this curve is as far from the last reversal's line as from the next one's"""
        from scipy.optimize import brentq

        def more(x):
            sig, _, l, *_ = q.read(q.c.t0 + q.h * np.array([x, x + 1]))
            lev = (-q.c.sq * sig - l).real
            return lev[0] - lev[1]
        return brentq(more, 0.1, 0.95)

    def path(q, start, count=600, pass_at=0.8):
        """s and ds over half a period from the share `start` of the rest, on a path above the real axis. It passes the reversal's line at the imaginary distance pass_at in chi, or as far as
        the field's own singular points allow"""
        x = q.c.t0 + (start + np.arange(count) / count) * q.h
        sig, sigk, l, *_ = q.read(x)
        lev = (-q.c.sq * sig - l).real
        i = np.argmin(lev)
        rate = (np.sqrt(2 * (lev[i - 20] - lev[i])) + np.sqrt(2 * (lev[i + 20] - lev[i]))) / (40 * q.h / count)
        low, free = 0.4 * q.pole, 0.4 * q.far(x)
        y = low + (pass_at / rate - low) * np.exp(-((x - x[i]) * rate / 2.2)**4)
        y = (y**-4 + free**-4)**-0.25
        w = 2j * np.pi * np.fft.fftfreq(count, q.h / count)
        return x + 1j * y, (1 + 1j * np.fft.ifft(w * np.fft.fft(y)).real) * q.h / count

    def flux(q, W, s, before=None):
        """what the sum gains per unit of s"""
        o = q.small(s, before)
        p, pU, pv = W.at(o["U"], o["v"])
        o["p"] = p
        return 2 * (p * o["Pk"] - o["P"] * (pU / o["U"] * o["Uk"] + pv / o["v"] * o["vk"])), o

    def running(q, W, count=600):
        """the sum over one half period from the middle of the rest, and as a function of the share of the rest at which the ray left the center, read on the real axis"""
        from scipy.interpolate import CubicSpline
        s, ds = q.path(q.middle(), count)
        J, o = q.flux(W, s)
        u, X = np.arange(count + 1), np.append(s.real, s[0].real + q.h)
        y, C = CubicSpline(X, np.append(s.imag, s[0].imag), bc_type="periodic"), CubicSpline(u, np.append(J * ds, J[0] * ds[0])).antiderivative()
        g, w = np.polynomial.legendre.leggauss(6)

        def at(share):
            """from the curve's own beginning"""
            x = q.c.t0 + share * q.h + q.k / 2
            turn = math.floor((x - X[0]) / q.h)
            x -= turn * q.h
            leg = x + 0.5j * y(x) * (1 - g)
            chi = q.small(np.array([x + 1j * y(x)]))["chi"][0].real
            return C((x - X[0]) / q.h * count) + turn * C(count) - 0.5j * y(x) * np.sum(w * q.flux(W, leg, chi < 0)[0]), chi
        return C(count), at, o, J, s
