#!/usr/bin/env python3
"""The field equations of the massless scalar in any D as an evolution in light rays, spectral, in two forms (notes/CENTER_FLIP.md, #1326).

Metric -G Gb du^2 - 2 G du dr + r^2 dOmega_n^2, n = D - 2, u the proper time at the center. The unknown on a ray u = const is
H = phi + (2/n) r phi_r. With p = phi_r
    ln G = 2 int r p^2 dr,   Gb = (n-1) r^(1-n) int G r^(n-2) dr,   dr/du = -Gb/2 along ingoing light,
    dH/du = (p/n) [(n-1) G - (n/2) Gb]   along ingoing light.
The grid is X = r/R in [0, 1], R(u) an ingoing ray, so no boundary condition enters: Chebyshev points in X near the center and in ln X in the
domains outside, derivatives from the upwind side at the shared points, DOP853 in time.

  Evolution  in proper time u, for any data; it stops at a horizon.
  Flow       R the past light cone, clock s = -ln R: then the equations are autonomous, dH/ds = f(H), and a discretely self-similar solution
             is H -> -H after s = h, half the period. `tangent` gives the exact linearization of the scheme.
  Solution   a solved state (solver/rt, .rts) as H on every ray, cut into pieces of the half period.

Float64. No command of its own: center_flip.py uses it."""
import math
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.integrate._ivp import dop853_coefficients as dop
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
A8, B8, E3, E5 = dop.A[:12, :12], dop.B, dop.E3, dop.E5


def cheb(N):
    x = -np.cos(np.pi * np.arange(N) / (N - 1))
    w = (-1.0)**np.arange(N)
    w[0] /= 2
    w[-1] /= 2
    d = x[:, None] - x[None, :] + np.eye(N)
    D = (w[None, :] / w[:, None]) / d
    return x, w, D - np.diag(D.sum(1))


def integral(D):
    """from a derivative matrix the integral from the first point"""
    B = D.copy()
    B[0] = 0
    B[0, 0] = 1
    inv = np.linalg.inv(B)
    inv[:, 0] = 0
    return inv


def bary(z, x, w, f):
    d = z - x
    k = np.abs(d) < 2e-15
    if k.any():
        return f[np.argmax(k)]
    c = w / d
    return (c @ f) / c.sum()


class Grid:
    def __init__(g, n, X1, ratio=1.5, N=16):
        nd = max(1, math.ceil(math.log(1 / X1) / math.log(ratio) - 1e-9))
        L, (x, w, D) = math.log(1 / X1) / nd, cheb(N)
        X = [X1 * (x + 1) / 2] + [X1 * np.exp(L * (j + (x + 1) / 2))[1:] for j in range(nd)]
        g.n, g.X1, g.N, g.L, g.x, g.w, g.X = n, X1, N, L, x, w, np.concatenate(X)
        g.X[-1] = 1.0
        g.M = M = g.X.size
        g.dom = [slice(0, N)] + [slice(N - 1 + j * (N - 1), N + (j + 1) * (N - 1)) for j in range(nd)]
        D0, DL = D * 2 / X1, D * 2 / L
        g.DX = np.zeros((M, M))
        g.shared, g.DXi = np.array([s.start for s in g.dom[1:]]), np.zeros((nd, M))
        for j, s in enumerate(g.dom):
            g.DX[s] = 0
            g.DX[s, s] = D0 if j == 0 else DL / g.X[s][:, None]
            if j < nd:
                g.DXi[j, s] = D0[-1] if j == 0 else DL[-1] / g.X[s][-1]

        def solve(c):  # (1 + c X d/dX) f = h
            P = np.zeros((M, M))
            P[:N, :N] = np.linalg.inv(np.eye(N) + c * g.X[:N, None] * D0)
            for s in g.dom[1:]:
                B = np.eye(N) + c * DL
                B[0] = 0
                B[0, 0] = 1
                rhs = np.zeros((N, M))
                rhs[1:, s] = np.eye(N)[1:]
                rhs[0] = P[s.start]
                P[s] = np.linalg.inv(B) @ rhs
            return P

        g.P, g.P2 = solve(2 / n), solve(1 / (n - 1))
        inner, outer = np.zeros((M, N)), np.zeros((M, M))   # integrals over X in the first domain, over ln X in the others
        inner[:N] = integral(D0)
        inner[N:] = inner[N - 1]
        for s in g.dom[1:]:
            T = np.zeros((N, M))
            T[:, s] = integral(DL)
            outer[s] = T + outer[s.start]
        g.inner, g.outer = inner, outer[:, N - 1:]
        g.slope = np.zeros((M, M))                          # H -> p R = dphi/dX
        g.slope[:N] = D0 @ g.P[:N]
        g.slope[N:] = (n / 2) * (np.eye(M) - g.P)[N:] / g.X[N:, None]
        g.lnG = np.zeros((M, M))                            # p^2 -> ln G
        g.lnG[:, :N] += 2 * inner * g.X[None, :N]
        g.lnG[:, N - 1:] += 2 * g.outer * g.X[None, N - 1:]**2

    def terms(g, H):
        p = g.slope @ H
        G = np.exp(g.lnG @ (p * p))
        return p, G, g.P2 @ G

    def outward(g, H, a):
        """dH/dX, at a shared point from the side the field comes from"""
        d = g.DX @ H
        d[g.shared] = np.where(a[g.shared] >= 0, d[g.shared], g.DXi @ H)
        return d

    def at(g, f, Xn):
        """f, one or more columns on the grid, at the points Xn"""
        out = np.empty((len(Xn),) + f.shape[1:])
        for j, s in enumerate(g.dom):
            m = (Xn <= g.X[s][-1] * (1 + 1e-14)) & ((Xn > g.X[s][0]) if j else True)
            if not m.any():
                continue
            z = Xn[m] * 2 / g.X1 - 1 if j == 0 else np.log(Xn[m] / g.X1) / g.L * 2 - 2 * (j - 1) - 1
            d = z[:, None] - g.x[None, :]
            hit = np.abs(d) < 2e-15
            d[hit] = 1.0
            c = g.w / d
            c /= c.sum(1)[:, None]
            c[hit.any(1)] = hit[hit.any(1)]
            out[m] = c @ f[s]
        return out

    def matrix(g, Xn):
        return g.at(np.eye(g.M), Xn)

    def field(g, q, center, slope):
        """H from q_v = sqrt2 dphi/dln r at the points, the field at the center and q_v/X there"""
        N, q = g.N, q.copy()
        q[0] = 0
        p = q[:N] / np.r_[1.0, g.X[1:N]]
        p[0] = slope
        return center + (g.inner @ p + g.outer @ q[N - 1:]) / math.sqrt(2) + 2 / g.n * q / math.sqrt(2)

    def q_v(g, H):
        return g.slope @ H * g.X * math.sqrt(2)

    def core(g, H):
        a = np.abs(g.slope @ H * g.X)
        i = np.argmax(a > 0.25)
        return g.X[i] if a[i] > 0.25 else 1.0


GRIDS = {}


def grid(n, X1, ratio=1.4, N=16):
    key = n, min(0.5, math.exp(round(math.log(X1) * 4) / 4)), ratio, N
    if key not in GRIDS:
        GRIDS[key] = Grid(*key)
    return GRIDS[key]


class Evolution:
    """H on X = r/R in proper time u, from data(r) on the ray u = 0 out to r = R; rec holds u, omega = -sqrt2 dphi/du at the center, least Gb/G"""
    def __init__(e, n, data, R, N=16, rtol=1e-11, ratio=1.4):
        e.n, e.N, e.rtol, e.ratio, e.u, e.R, e.rec = n, N, rtol, ratio, 0.0, R, []
        e.g = grid(n, 0.1, ratio, N)
        for _ in range(12):
            e.H = data(R * e.g.X)
            g = grid(n, e.g.core(e.H) / 2, ratio, N)
            if g is e.g:
                break
            e.g = g
        e.H = data(R * e.g.X)

    def rhs(e, _, y):
        g, H, R, n = e.g, y[:-1], y[-1], e.n
        p, G, Gb = g.terms(H)
        a = (Gb - g.X * Gb[-1]) / 2
        return np.append((p / n * ((n - 1) * G - n / 2 * Gb) + a * g.outward(H, a)) / R, -Gb[-1] / 2)

    def omega(e):
        return -(e.g.slope[0] @ e.H) / e.R * math.sqrt(2)

    def run(e, u_end, max_steps=60000):
        from scipy.integrate import DOP853
        while e.u < u_end:
            c0 = e.g.core(e.H)
            g = grid(e.n, c0 / 2, e.ratio, e.N)
            if g is not e.g:
                e.H, e.g = e.g.at(e.H, g.X), g
            o = DOP853(e.rhs, e.u, np.append(e.H, e.R), u_end, rtol=e.rtol, atol=e.rtol / 100)
            for k in range(max_steps):
                o.step()
                if o.status == "failed":
                    return "failed"
                e.H, e.R, e.u = o.y[:-1].copy(), o.y[-1], o.t
                p, G, Gb = e.g.terms(e.H)
                e.rec.append((e.u, -p[0] / e.R * math.sqrt(2), (Gb / G).min()))
                if e.rec[-1][2] < 0.02:
                    return "horizon"
                if o.status == "finished" or (k % 5 == 4 and not 0.6 < e.g.core(e.H) / c0 < 1.7):
                    break
        return "done"

    def through(e, more=6.0, legs=600):
        """on through the first reversal of the center, then `more` in units of 1/(largest omega before)"""
        for _ in range(legs):
            r = e.run(e.u + 0.5 / max(abs(e.omega()), 1e-9))
            if r != "done" or e.omega() < 0 or e.u > 60:
                break
        if r == "done" and e.omega() < 0:
            r = e.run(e.u + more / max(a[1] for a in e.rec))
        return r


class Flow:
    """dH/ds on X = r/R, R the light cone's radius, s = -ln R"""
    def __init__(f, g):
        f.g, f.n, f.M = g, g.n, g.M

    def rhs(f, Z):
        """Z: H, or H and tangent columns"""
        g, n, X = f.g, f.n, f.g.X
        H = Z if Z.ndim == 1 else Z[:, 0]
        p, G, Gb = g.terms(H)
        a, c = (Gb - X * Gb[-1]) / 2, (n - 1) * G - n / 2 * Gb
        d = g.outward(H, a)
        rate = p * c / n + a * d
        out = 2 * rate / Gb[-1]
        if Z.ndim == 1:
            return out
        W = Z[:, 1:]
        dp = g.slope @ W
        dG = G[:, None] * (g.lnG @ (2 * p[:, None] * dp))
        dGb = g.P2 @ dG
        da = (dGb - X[:, None] * dGb[-1]) / 2
        dW = g.DX @ W
        low = a[g.shared] < 0
        dW[g.shared[low]] = (g.DXi @ W)[low]
        dr = (dp * c[:, None] + p[:, None] * ((n - 1) * dG - n / 2 * dGb)) / n + da * d[:, None] + a[:, None] * dW
        return np.c_[out, 2 * dr / Gb[-1] - (2 * rate / Gb[-1]**2)[:, None] * dGb[-1]]

    def step(f, Z, dt, k0=None):
        K = [f.rhs(Z) if k0 is None else k0]
        for i in range(1, 12):
            K.append(f.rhs(Z + dt * sum(A8[i, j] * K[j] for j in range(i) if A8[i, j])))
        return Z + dt * sum(B8[j] * K[j] for j in range(12) if B8[j]), K

    def evolve(f, H, S, rtol=1e-9):
        """H after S, and the steps taken"""
        t, dt, steps, atol = 0.0, min(S, 0.01), [], rtol / 100
        k0 = f.rhs(H)
        while t < S * (1 - 1e-13):
            dt = min(dt, S - t)
            new, K = f.step(H, dt, k0)
            K = np.array(K + [f.rhs(new)])
            sc = atol + rtol * np.maximum(abs(H), abs(new))
            a, b = (((E5 @ K) / sc)**2).sum(), (((E3 @ K) / sc)**2).sum()
            err = dt * a / math.sqrt((a + 0.01 * b) * f.M) if a + b > 0 else 0.0
            if not np.isfinite(err):
                dt *= 0.2
                if dt < 1e-9:
                    raise RuntimeError("the flow ends")
                continue
            if err < 1:
                t, H, k0 = t + dt, new, K[12]
                steps.append(dt)
                if abs(H).max() > 1e3:
                    raise RuntimeError("the flow ends")
            dt *= min(4.0, max(0.2, 0.9 * err**(-1 / 8))) if err > 0 else 4.0
        return H, steps

    def tangent(f, H, steps):
        """H after the steps and the matrix of its derivatives"""
        Z = np.c_[H, np.eye(f.M)]
        for dt in steps:
            Z, _ = f.step(Z, dt)
        return Z[:, 0], Z[:, 1:]


FLOWS = {}


def flow(n, X1, ratio=1.5, N=16):
    g = grid(n, X1, ratio, N)
    return FLOWS.setdefault(id(g), Flow(g))


class Solution:
    """a solved state as H on the rays u = const, in pieces of its half period; clock s = -ln(radius of the light cone)"""
    def __init__(o, path, D=None, pieces=12, N=18, rtol=1e-10):
        sys.path[:0] = [HERE]
        argv, sys.argv = sys.argv, sys.argv[:1]
        import reversal_core as core
        core.STATES["here"] = path
        Q, rt_limit, rs, _ = core.readers()
        from rt_shoot_check import Eqs, unpack_z
        sys.argv = argv
        st = rt_limit.load_state(path)
        o.D, o.mu, o.h = float(st["D"]), st["mu"], st["Delta"] / 2
        o.n = (o.D if D is None else D) - 2
        o.fourier, o.a = rs.fourier, st["Delta"] / (4 * math.pi)
        # center: lapse p e^(-a t), proper time left T = q e^(-a t), rate F = sqrt2 dphi/dln T
        NQ = Q.NQ
        t = 2 * np.pi * np.arange(NQ) / NQ
        lapse = np.exp(-0.5 * Q.trig(Q.antiderivative(st["f"]["d3"][0.0]), t, 2 * np.pi))
        o.k = np.fft.fftfreq(NQ, 1 / NQ)
        o.ph, o.d4 = np.fft.fft(lapse) / NQ, st["f"]["d4"][0.0]
        o.qh = o.ph / (o.a - 1j * o.k)
        o.nodes(rs, Eqs, unpack_z, path)
        cone = Q.cone_rt(st)
        m = len(cone.V)
        o.tc = 2 * np.pi * np.arange(-m, 3 * m) / m
        o.lnr = np.concatenate([cone.u - k * o.h for k in (-1, 0, 1, 2)])
        o.lnr = o.lnr - o.lnr[m]
        # the field at the center: odd over half a period
        m = 4096
        tt = 2 * np.pi * np.arange(m) / m
        lT, kk = np.log(o.T(tt)) + o.a * tt, np.fft.fftfreq(m, 1 / m)
        g = o.F(tt) * (np.fft.ifft(1j * kk * np.fft.fft(lT)).real - o.a) / math.sqrt(2)
        o.kc = kk + 0.5
        o.phc = np.fft.fft(g * np.exp(-0.5j * tt)) / m / (1j * o.kc)
        o.pieces(pieces, N, rtol)

    def nodes(o, rs, Eqs, unpack_z, path, last=0.988, pts=24):
        """the state's fields between its nodes, by its own equations in xi"""
        head, parts = rs.read(path)
        cen, node, _, mu = unpack_z(head, parts)
        eq = Eqs(head["D"], mu, head["M"])
        x = [0.0] + list(head["nodes"]) + [last]
        c = (1 - np.cos(np.pi * np.arange(pts) / (pts - 1))) / 2
        o.xs, o.ys = [], []
        for i in range(len(x) - 1):
            xs = x[i] + (x[i + 1] - x[i]) * c
            if i == 0:
                ys = [eq.centre(cen, v)[0].reshape(7, -1) for v in xs[1:]]
            else:
                sol = solve_ivp(eq.rhs, (x[i], x[i + 1]), node[i - 1].ravel(), method="DOP853", rtol=1e-12, atol=1e-13, t_eval=xs[1:])
                ys = list(sol.y.T.reshape(-1, 7, head["M"]))
            o.xs.append(xs)
            o.ys.append(ys)

    def ev(o, c, t):
        return (np.exp(1j * np.outer(np.atleast_1d(t), o.k)) @ c).real

    def T(o, t):
        return np.exp(-o.a * np.atleast_1d(t)) * o.ev(o.qh, t)

    def F(o, t):
        t = np.atleast_1d(t)
        return -o.fourier(o.d4, t % (4 * np.pi), True) / 2 * o.ev(o.qh, t) / o.ev(o.ph, t)

    def ray(o, t0):
        """H as a function of X on the ray that leaves the center at similarity time t0, and ln(light cone's radius)"""
        z, w, D = cheb(len(o.xs[0]))
        I, mu, n = integral(D), o.mu, o.n
        L = math.log((np.exp(-o.a * t0) * o.ev(o.ph, t0))[0] / mu)
        seg = []
        for i, (xs, ys) in enumerate(zip(o.xs, o.ys)):
            r = np.empty((len(xs), 2))                       # (dln r/dx) x, q_v
            for j, x in enumerate(xs):
                if x == 0:
                    r[j] = 1.0, 0.0
                    continue
                y = ys[j - 1] if i == 0 or j > 0 else o.ys[i - 1][-1]
                t = np.array([(t0 + math.log1p(x) / mu) % (4 * np.pi)])
                p2, p4 = o.fourier(y[1], t, False)[0], o.fourier(y[5], t, True)[0]
                r[j] = (mu - x * p2) / (mu * (1 + x)), x * p4 / (mu - x * p2)
            c = (xs[-1] - xs[0]) / 2
            if i == 0:
                g = np.r_[0.0, (r[1:, 0] - 1) / xs[1:]]
                g[0] = np.polyfit(xs[1:7], g[1:7], 5)[-1]
                lnr = np.r_[-np.inf, L + np.log(xs[1:]) + (I @ g * c)[1:]]
            else:
                lnr = L + I @ (r[:, 0] / xs) * c
            L = lnr[-1]
            seg.append((lnr, r[:, 1]))
        # the last piece, to the light cone, by its polynomial in xi
        a, b = o.xs[-1][0], o.xs[-1][-1]
        fit = [np.polynomial.chebyshev.chebfit(z, v, 14) for v in seg[-1]]
        far = 2 * (b + (1 - b) * (z + 1) / 2 - a) / (b - a) - 1
        seg.append(tuple(np.polynomial.chebyshev.chebval(far, v) for v in fit))
        lnR = seg[-1][0][-1]
        phi, keys, val = (np.exp(1j * t0 * o.kc) @ o.phc).real, [], []
        for i, (lnr, q) in enumerate(seg):
            f = q / math.sqrt(2)
            if i == 0:
                r = np.r_[0.0, np.exp(lnr[1:] - lnR)]
                d = np.r_[0.0, f[1:] / r[1:]]
                d[0] = np.polyfit(r[1:8], d[1:8], 6)[-1]
                p, key = phi + I @ (d * (D @ r)), r
            else:
                p, key = phi + I @ (f * (D @ lnr)), lnr - lnR
            phi = p[-1]
            keys.append(key)
            val.append(p + 2 / n * f)

        def H(X):
            out = np.empty(len(X))
            for j, v in enumerate(X):
                i = next((i for i, k in enumerate(keys) if v <= (k[-1] if i == 0 else math.exp(k[-1]))), len(keys) - 1)
                y = v if i == 0 else math.log(v)
                g = lambda q: bary(q, z, w, keys[i]) - y     # noqa: E731, B023
                q = -1.0 if g(-1.0) >= 0 else 1.0 if g(1.0) <= 0 else brentq(g, -1, 1, xtol=1e-15, rtol=1e-15)
                out[j] = bary(q, z, w, val[i])
            return out
        return H, lnR

    def pieces(o, S, N, rtol):
        o.S, o.rtol, o.f, o.H = S, rtol, [], []
        for j in range(S):
            t0 = np.interp(j * o.h / S, -o.lnr, o.tc) - math.log(2) / o.mu
            H, _ = o.ray(t0)
            f = flow(o.n, 0.02, N=N)
            for _ in range(6):
                g = flow(o.n, 0.45 * f.g.core(H(f.g.X)), N=N)
                if g is f:
                    break
                f = g
            o.f.append(f)
            o.H.append(H(f.g.X))
        s = np.linspace(0, o.h, 4 * S + 1)
        w = np.array([o.omega(v) for v in s])
        i = np.where(w[:-1] * w[1:] < 0)[0][0]
        o.reversal = brentq(o.omega, s[i], s[i + 1], xtol=1e-9)
        o.sign = np.sign(o.omega(o.reversal + 0.3 * o.h))

    def at(o, s):
        """grid and H at any clock s"""
        k = math.floor(s / o.h)
        t, q = s - k * o.h, o.h / o.S
        j = min(o.S - 1, int(t / q))
        d = t - j * q
        return o.f[j], (o.H[j] if d < 1e-12 else o.f[j].evolve(o.H[j], d, 1e-9)[0]) * (-1)**k

    def omega(o, s):
        """sqrt2 dphi/dX at the center, X in units of the light cone's radius"""
        f, H = o.at(s)
        return (f.g.slope[0] @ H) * math.sqrt(2)

    def linear(o):
        """for each piece the mismatch with the next one, the matrix onto the next grid, and the rate f(H) at its end over the number of pieces"""
        out = []
        for j, f in enumerate(o.f):
            k = (j + 1) % o.S
            _, steps = f.evolve(o.H[j], o.h / o.S, o.rtol)
            H, Z = f.tangent(o.H[j], steps)
            I = np.eye(f.M) if o.f[k] is f else f.g.matrix(o.f[k].g.X)
            out.append((I @ H - (1 if k else -1) * o.H[k], I @ Z, I @ f.rhs(H) / o.S))
        return out

    def rates(o):
        """growing rates of small changes, from the eigenvalues of the linearized map over half a period; and the largest mismatch"""
        M, miss = np.eye(o.f[0].M), 0.0
        for r, Z, _ in o.linear():
            M, miss = Z @ M, max(miss, abs(r).max())
        w = np.linalg.eigvals(-M)
        w = w[np.argsort(-abs(w))]
        return np.log(abs(w)) / o.h, w, miss

    def newton(o, steps=3):
        """moves the pieces and the half period h to a repeating solution of the flow; returns the sizes of the steps in h"""
        moved = []
        for _ in range(steps):
            off = np.cumsum([0] + [f.M for f in o.f])
            T = off[-1]
            A, b = np.zeros((T + 1, T + 1)), np.zeros(T + 1)
            for j, (r, Z, v) in enumerate(o.linear()):
                k = (j + 1) % o.S
                to = slice(off[k], off[k + 1])
                A[to, off[j]:off[j + 1]] += Z
                A[to, to] -= (1 if k else -1) * np.eye(o.f[k].M)
                A[to, T], b[to] = v, -r
            A[T, :off[1]] = o.f[0].rhs(o.H[0]) * np.gradient(np.log(o.f[0].g.X + 0.02))
            x = np.linalg.solve(A, b)
            o.H = [H + x[off[j]:off[j + 1]] for j, H in enumerate(o.H)]
            o.h += x[T]
            moved.append(x[T])
        return moved
