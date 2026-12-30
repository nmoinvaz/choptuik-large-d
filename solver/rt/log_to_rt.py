#!/usr/bin/env python3
"""log_to_rt.py: a log-grid state (the npz of solver/inner_conv/log_colloc.py) as a state of the shooting solver of RT's equations (#1326).

    log_to_rt.py STATE.npz OUT.rts [--M=96] [--nodes=...] [--grid=448] [--cut=N] [--over=8] [--mesh=1e-11] [--mutate=lam|n|w|cone]

rt_shoot_map.py's map, on the log state itself.  RT's null coordinates do not depend on the label of time, so they are found in the state's own theta
and x = sqrt(u/h(theta)) = r/(X |t|), X = sqrt(n h) the light cone.  There u^s = -e^{-lam tau} w^s(theta, x) obey

    (x k + s e) w_x = lam w - omega w_theta,    e = c/X,    k(theta) = e(theta, 1),

and RT's formulas are rt_shoot_map.py's with its lapse c replaced by e/k and d/dt by d/dtheta / k.  Form A's time theta - omega ln X squeezes these
states (a D 5.5 state needs hundreds of harmonics there), which is why they do not go through form S and form A as a series state does.

Fields are Chebyshev elements in x, halved until their last terms are below --mesh; w^s is found on each element by collocation, w^- from the cone
inward, w^+ from the center out.  Checks, exit 1 when one fails: the stored cone against the lapse (1 - omega X'/X = c/X), the light-ray equations
at random x, a against the state's radial equation (1/a^2 = 1 - e1 u F), the inversion, and Delta from RT's formula against the state's.
--mutate: lam scaled by 1 + 1e-5 (lam), n for n - 1 in the constraint (n), w^- without its derivative in theta on one element (w), the cone moved
by 0.1% (cone).  Some --grid fail the light-ray check on a state that passes on others.  Float64, one thread.
"""
import os
import sys
import time

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "inner_conv"))
from log_colloc import CUT, shape, split                                # noqa: E402
from rt_shoot import NODES, write                                       # noqa: E402
from rt_shoot_map import Arith, Map                                     # noqa: E402

cheb = np.polynomial.chebyshev


def lobatto(k):
    """the points -1..1 (increasing) of degree k, the matrix from values there to Chebyshev coefficients, and d/dx there"""
    x = np.cos(np.pi * (k - np.arange(k + 1)) / k)
    A = np.linalg.inv(cheb.chebvander(x, k))
    return x, A, cheb.chebval(x, cheb.chebder(A)).T


class State:
    """Y, Z and c of a log-grid state at any u and theta.  u = U H(U, theta); the radius U is logarithmic, s = ln(1 + U/u0)/S, in pieces"""

    def __init__(s, path):
        q = np.load(path)
        M, s.u0, uend, s.bend = int(q["M"]), float(str(q["u0"])), float(str(q["uend"])), str(q["bend"]) if "bend" in q else "0"
        deg = split(str(q["degrees"]) if "degrees" in q else int(q["N"]))
        K, N, x = (M + 1) // 2, sum(deg), q["h"]
        nf = 4 * K * (N + 1)
        assert len(x) == nf + 2 * K + 2, "not a state of log_colloc.py"
        s.D = str(q["D"]); s.n = float(s.D) - 2; s.K = K
        y, z, l, s.w = x[:nf // 2].reshape(2 * K, N + 1), x[nf // 2:nf].reshape(2 * K, N + 1), x[nf:-1], float(x[-1])
        s.S = np.log1p(uend / s.u0)
        cut = float(str(q["cut"]) if "cut" in q else CUT)
        b = np.log1p(cut / s.u0) / s.S; p = len(deg) - 1
        s.breaks = np.array([b * i / p for i in range(p)] + [b, 1.0]) if p else np.array([0.0, 1.0])
        s.tab = [lobatto(k) for k in deg]
        first = np.r_[0, np.cumsum(deg)]
        s.Y, s.Z = ([f[:, o:o + k + 1] @ t[1].T for o, k, t in zip(first, deg, s.tab)] for f in (y, z))         # [piece][harmonic part, coefficient]
        s.mu = 2 * np.arange(K) + 1
        s.lnh = np.zeros(K + 1, complex); s.lnh[0] = l[0]; s.lnh[1:] = l[1::2] + 1j * l[2::2]                   # ln h = Re sum lnh e^{2 i k theta}
        g = np.zeros_like(l); gam = q["gam"] if "gam" in q else np.zeros(1); g[:min(len(g), len(gam))] = gam[:len(g)]
        s.gam = np.zeros(K + 1, complex); s.gam[0] = g[0]; s.gam[1:] = g[1::2] + 1j * g[2::2]
        s.even = 2 * np.arange(K + 1)

    def cone_parts(s, th):
        """h0, h and gam on the lines th"""
        B = np.exp(1j * th[:, None] * s.even)
        return np.exp(s.lnh[0].real), np.exp(np.real(B @ s.lnh)), np.real(B @ s.gam)

    def cone(s, th):
        """X = sqrt(n h) and 1 - omega X'/X"""
        B = np.exp(1j * th[:, None] * s.even)
        return np.sqrt(s.n * np.exp(np.real(B @ s.lnh))), 1 - s.w * np.real(B @ (1j * s.even * s.lnh)) / 2

    def radius(s, u, th):
        """U with U H(U, theta) = u, by Newton"""
        h0, h, gam = s.cone_parts(th)
        U = u / h0
        for _ in range(100):
            beta, dbeta, beta2, dbeta2 = shape(s.bend, U)
            H = h0 + beta * (h - h0) + beta2 * gam * h
            d = (u / H - U) / (1 + (dbeta * (h - h0) + dbeta2 * gam * h) / H)
            U = U + np.clip(d, -0.6 * U, 1.5 * U + 1e-300)
            if np.abs(d).max() < 1e-15 * max(U.max(), 1e-30): break
        else:
            assert np.abs(d).max() < 1e-12, "the radius does not converge"
        return U

    def pieces(s, U):
        """for each piece that holds points: its number, the points and their places on -1..1"""
        v = np.log1p(U / s.u0) / s.S
        assert v.max() <= 1 + 1e-12, "a point past the outer end of the state"
        which = np.clip(np.searchsorted(s.breaks, v, "right") - 1, 0, len(s.tab) - 1)
        for k in np.unique(which):
            i = np.nonzero(which == k)[0]
            yield k, i, 2 * (v[i] - s.breaks[k]) / (s.breaks[k + 1] - s.breaks[k]) - 1

    def fields(s, u, th):
        """Y, Z and c at the points"""
        Y, Z, c = np.zeros(len(u)), np.zeros(len(u)), np.zeros(len(u))
        for k, i, X in s.pieces(s.radius(u, th)):
            a = th[i] * s.mu[:, None]
            cos, sin = np.cos(a), np.sin(a)
            T = cheb.chebvander(X, s.Y[k].shape[1] - 1)
            for out, F in ((Y, s.Y[k]), (Z, s.Z[k])):
                val = F @ T.T                                           # [harmonic part, point]
                out[i] = (val[0::2] * cos - val[1::2] * sin).sum(0)
            val = s.c[k] @ cheb.chebvander(X, s.c[k].shape[1] - 1).T    # [harmonic, point]
            c[i] = np.real((val * np.exp(1j * th[i] * s.kc[:, None])).sum(0))
        return Y, Z, c

    def lapse(s, lines=None):
        """c on `lines` values of theta in [0, pi) at the radius points: (1 + 2 e1 + 2 e1 delta + e1 u Q/2) F = Q/2, E = F/(1 - e1 u F), ln c = int E du/2,
        with delta = u d/du at fixed theta, Q = Y^2 + e u Z^2, e = 1/n, e1 = e/(1 - e)"""
        lines = lines or max(64, 4 * s.K)
        th = np.pi * np.arange(lines) / lines
        e = 1 / s.n; e1 = e / (1 - e)
        h0, h, gam = s.cone_parts(th)
        ang = th * s.mu[:, None]; cos, sin = np.cos(ang), np.sin(ang)
        g0, out, met, F0 = np.zeros(lines), [], [], None
        for k, (x, A, D) in enumerate(s.tab):
            a, b = s.breaks[k], s.breaks[k + 1]; n = len(x) - 1
            v = a + (b - a) * (x + 1) / 2; U = s.u0 * np.expm1(s.S * v)
            beta, dbeta, beta2, dbeta2 = (np.asarray(q)[:, None] * np.ones(1) for q in shape(s.bend, U))
            H = h0 + beta * (h - h0) + beta2 * gam * h                                              # [radius, line]
            rho = 1 / (1 + (dbeta * (h - h0) + dbeta2 * gam * h) / H)                               # d ln U / d ln u
            u = U[:, None] * H
            val = [cheb.chebval(x, f[k].T) for f in (s.Y, s.Z)]
            Y, Z = (w[0::2].T @ cos - w[1::2].T @ sin for w in val)
            Q = Y * Y + e * u * Z * Z
            dU = 2 * D / (s.S * (U + s.u0))[:, None] / (b - a)                                      # d/dU
            L = (rho.T * 2 * e1)[:, :, None] * (U[:, None] * dU)[None]                              # [line, row, column]
            i = np.arange(n + 1)
            L[:, i, i] += (1 + 2 * e1 + e1 * u * Q / 2).T
            r = (Q / 2).T.copy()
            if F0 is not None:                                                                      # the value the last piece ended on
                L[:, 0] = 0; L[:, 0, 0] = 1; r[:, 0] = F0
            F = np.linalg.solve(L, r[:, :, None])[:, :, 0].T
            F0 = F[-1]
            E = F / (1 - e1 * u * F)
            dg = E * H / rho / 2                                                                    # d ln c / dU
            co = cheb.chebint(A @ (dg * (s.S * (U + s.u0))[:, None] * (b - a) / 2), lbnd=-1, axis=0)
            g = g0 + cheb.chebval(x, co).T
            g0 = g[-1]
            out.append(A @ np.exp(g))                                                               # [coefficient, line]
            met.append(A @ (1 - e1 * u * F))
        for name, f in (("c", out), ("m", met)):
            f = [np.fft.rfft(q, axis=1) / lines for q in f]                                         # even harmonics: period pi in theta
            for q in f: q[:, 1:(lines + 1) // 2] *= 2
            setattr(s, name, [q.T for q in f])                                                      # [harmonic, coefficient]
        s.kc = 2 * np.arange(lines // 2 + 1)

    def metric(s, u, th):
        """1/g_rr = 1 - e1 u F at the points, from the radial equation on each line"""
        out = np.zeros(len(u))
        for k, i, X in s.pieces(s.radius(u, th)):
            val = s.m[k] @ cheb.chebvander(X, s.m[k].shape[1] - 1).T
            out[i] = np.real((val * np.exp(1j * th[i] * s.kc[:, None])).sum(0))
        return out


class Element:
    """fields as sum_k f[:, k] T_k(h), h = (x - x0) / s, on [lo, hi]"""

    def __init__(self, lo, hi, f):
        self.lo, self.hi, self.x0, self.s, self.f = lo, hi, (lo + hi) / 2, (hi - lo) / 2, f

    def values(self, h, der=0):
        """[field, point of h, theta]"""
        f = cheb.chebder(self.f, der, axis=1) / self.s ** der if der else self.f
        return np.einsum("pk,ikj->ipj", cheb.chebvander(h, f.shape[1] - 1), f, optimize=True)


class LogMap(Map):
    """rt_shoot_map.py's Map with the fields p, m, a, e of a log state and w^+- by collocation, in the state's theta"""
    degree = 16

    def __init__(self, path, grid=448, mesh=1e-11, mutate=None):
        self.A = Arith(53)
        self.mut = mutate
        f = self.state_ = State(path)
        f.lapse()
        self.D, self.n = float(f.D), f.n
        self.n1 = self.n - (1 if mutate != "n" else 0)
        self.om, self.Delta = f.w, 2 * np.pi / f.w
        M = self.M = grid
        th = self.th = np.pi * np.arange(M) / M
        diff = th[:, None] - th[None, :] + np.eye(M)
        sg = np.where((np.add.outer(np.arange(M), np.arange(M)) % 2) == 0, 1, -1)
        off = 1 - np.eye(M, dtype=int)
        self.De, self.Do = (sg * off) / np.tan(diff), (sg * off) / np.sin(diff)
        X, k = f.cone(th)
        self.X = X * (1.001 if mutate == "cone" else 1.0)
        self.mesh, self.metric_miss = mesh, 0.0
        self.x, self.V, self.Dx = lobatto(self.degree)
        self.k = self.points(np.array([1.0]))[2][0]                     # e on the cone
        self.cone_miss = float(np.abs(self.k - k).max())
        if not self.cone_miss < 1e-7:
            raise SystemExit(f"FAIL: the lapse on the stored cone misses the cone's equation by {self.cone_miss:.1e}")
        self.fields = self.elements(0.0, 1.0)
        self.rays()

    def points(self, x):
        """p, m, e, Y and Z at the radii x on every line theta: [x, theta]"""
        f, n = self.state_, self.n
        th = np.tile(self.th, len(x))
        R = np.tile(self.X, len(x))
        u = (np.repeat(x, self.M) * R) ** 2 / n
        Y, Z, c = f.fields(u, th)
        d, s = np.sqrt(u) * Y, u * Z / np.sqrt(n)
        return tuple(v.reshape(len(x), self.M) for v in ((s + d) / 2, (s - d) / 2, c / R, Y, Z))

    def elements(self, lo, hi):
        """the fields on [lo, hi], halved until the last terms of p, m and e are below mesh times the largest value"""
        x = lo + (hi - lo) * (self.x + 1) / 2
        p, m, e, Y, Z = self.points(x)
        coef = [self.V @ v for v in (p, m, e)]
        worst = max(np.abs(q[-3:]).max() / max(np.abs(v).max(), 1e-3) for q, v in zip(coef, (p, m, e)))
        if worst > self.mesh:
            if hi - lo < 4e-3:
                raise SystemExit(f"FAIL: the fields are not resolved at x = {lo:.4f}: last terms {worst:.1e}")
            mid = (lo + hi) / 2
            return self.elements(lo, mid) + self.elements(mid, hi)
        a = self.constraint(x, p, m, e, Y, Z)
        u = (np.repeat(x, self.M) * np.tile(self.X, len(x))) ** 2 / self.n
        r = self.state_.metric(u, np.tile(self.th, len(x))).reshape(a.shape)
        self.metric_miss = max(self.metric_miss, float(np.abs(1 / a ** 2 - r).max()))
        return [Element(lo, hi, np.stack([coef[0], coef[1], self.V @ a, coef[2]]))]

    def constraint(self, x, p, m, e, Y, Z):
        """a = 1/sqrt(1 + y), (omega d/dtheta - (n1 k + k q)) y = k q, k q = k (p^2 + m^2) - e (p^2 - m^2)/x"""
        out = np.zeros_like(p)
        for i, r in enumerate(x):
            kq = self.k * (p[i] ** 2 + m[i] ** 2) - e[i] * r ** 2 * self.X ** 3 * Y[i] * Z[i] / self.n ** 2
            y = np.linalg.solve(self.om * self.De - np.diag(self.n1 * self.k + kq), kq)
            out[i] = 1 / np.sqrt(1 + y)
        return out

    # ------------------------------------------------------------ the light rays
    def e_at(self, x, der=0):
        """e at the radii x (all within one field element) on the lines theta"""
        el = self.find(self.fields, (x.min() + x.max()) / 2)
        return el.values((x - el.x0) / el.s, der)[3]

    def collocate(self, lo, hi, sgn, w0, forward, drop=False):
        """(x k + sgn e) w_x = lam w - om w_theta on [lo, hi] from the values w0 at lo (forward) or hi"""
        N, M = self.degree, self.M
        x = lo + (hi - lo) * (self.x + 1) / 2
        D = self.Dx * 2 / (hi - lo)
        v = x[:, None] * self.k + sgn * self.e_at(x)
        start = 0 if forward else N
        rest = [i for i in range(N + 1) if i != start]
        A = np.zeros((N * M, N * M))
        r = np.arange(M)
        rhs = np.zeros((N, M))
        for a, i in enumerate(rest):
            for b, j in enumerate(rest):
                A[a * M + r, b * M + r] = v[i] * D[i, j]
            A[a * M:(a + 1) * M, a * M:(a + 1) * M] += (0 if drop else self.om) * self.De - self.lam * np.eye(M)
            rhs[a] = -v[i] * D[i, start] * w0
        w = np.zeros((N + 1, M))
        w[start] = w0
        w[rest] = sl.solve(A, rhs.ravel(), overwrite_a=True, check_finite=False).reshape(N, M)
        return Element(lo, hi, (self.V @ w)[None]), w[N if forward else 0]

    def at_cone(self, lo):
        """w^- on [lo, 1] as (x - 1) q, q = -e^g at x = 1, and lam from the periodic g: om g' = lam - (k - e_x)"""
        N, M = self.degree, self.M
        x = lo + (1 - lo) * (self.x + 1) / 2
        D = self.Dx * 2 / (1 - lo)
        rate = self.k - self.e_at(np.array([1.0]), 1)[0]
        self.lam = rate.mean()
        if self.mut == "lam":
            self.lam = self.lam * (1 + 1e-5)
        self.mu = self.lam * self.Delta / (4 * np.pi)
        J = (np.ones((M, M)) + np.outer((-1.0) ** np.arange(M), (-1.0) ** np.arange(M))) / M
        q1 = -np.exp(np.linalg.solve(self.De + J, (rate.mean() - rate) / self.om))
        g = (x[:N, None] * self.k - self.e_at(x[:N])) / (x[:N, None] - 1)
        A = np.zeros((N * M, N * M))
        r = np.arange(M)
        rhs = np.zeros((N, M))
        for i in range(N):
            for j in range(N):
                A[i * M + r, j * M + r] = g[i] * (x[i] - 1) * D[i, j]
            A[i * M:(i + 1) * M, i * M:(i + 1) * M] += self.om * self.De - self.lam * np.eye(M) + np.diag(g[i])
            rhs[i] = -g[i] * (x[i] - 1) * D[i, N] * q1
        q = np.zeros((N + 1, M))
        q[N] = q1
        q[:N] = sl.solve(A, rhs.ravel(), overwrite_a=True, check_finite=False).reshape(N, M)
        fine = lobatto(N + 1)
        wf = (fine[0][:, None] - 1) * (1 - lo) / 2 * (cheb.chebvander(fine[0], N) @ (self.V @ q))          # degree N + 1 exactly
        return Element(lo, 1.0, (fine[1] @ wf)[None]), (lo - 1) * q[0]

    def rays(self):
        first, w = self.at_cone(self.fields[-1].lo)
        self.wm = [first]
        for i, el in enumerate(reversed(self.fields[:-1])):
            e, w = self.collocate(el.lo, el.hi, -1, w, False, drop=self.mut == "w" and i == 0)
            self.wm.insert(0, e)
        self.wp = []
        for el in self.fields:
            e, w = self.collocate(el.lo, el.hi, 1, w, True)
            self.wp.append(e)

    # ------------------------------------------------------------ values at points
    def at_grid(self, e, x):
        return e.values(np.array([(float(x) - e.x0) / e.s]))[:, 0]

    def at(self, els, i, th, x, der, L):
        D = self.Do if (els is self.fields and i < 2) else self.De
        val, dth = np.zeros(len(x)), np.zeros(len(x))
        ix = np.minimum(np.searchsorted(np.array([e.hi for e in els]), x, "left"), len(els) - 1)
        for j in np.unique(ix):
            q = np.nonzero(ix == j)[0]
            e = els[j]
            f = cheb.chebder(e.f[i], der) / e.s ** der if der else e.f[i]
            T = cheb.chebvander((x[q] - e.x0) / e.s, f.shape[0] - 1)
            val[q] = (T * (L[q] @ f.T)).sum(1)
            dth[q] = (T * (L[q] @ (D @ f.T))).sum(1)
        return val, dth

    def omegas(self, th, x, xi):
        """rt_shoot_map.py's omegas with c = e/k and d/dt = d/dtheta / k"""
        mu, om = self.mu, self.om
        L, Lo = self.weights(th, False), self.weights(th, True)
        F = self.fields
        wp, wpt = self.at(self.wp, 0, th, x, 0, L)
        wm, wmt = self.at(self.wm, 0, th, x, 0, L)
        wpx, wpxt = self.at(self.wp, 0, th, x, 1, L)
        wmx, wmxt = self.at(self.wm, 0, th, x, 1, L)
        wpxx, _ = self.at(self.wp, 0, th, x, 2, L)
        wmxx, _ = self.at(self.wm, 0, th, x, 2, L)
        a, at = self.at(F, 2, th, x, 0, L)
        ax, _ = self.at(F, 2, th, x, 1, L)
        e, _ = self.at(F, 3, th, x, 0, L)
        k, _ = self.at(F, 3, th, np.ones(len(x)), 0, L)
        c = e / k
        der = 1 if xi == 0 else 0
        p, _ = self.at(F, 0, th, x, der, Lo)
        m, _ = self.at(F, 1, th, x, der, Lo)
        if der == 0:
            p, m = p / x, m / x
        W = (wp + wm) / 2
        Ap, Am = -mu * W / (c * wmx), -mu * W / (c * wpx)
        zt = 1 + om * (-at / a - (wpt + wmt) / (2 * W) + (wpxt / wpx + wmxt / wmx) / 2) / k
        zx = -ax / a - (wpx + wmx) / (2 * W) + (wpxx / wpx + wmxx / wmx) / 2
        o3p, o3m = Ap * (zt + (x + c) * zx) - mu, Am * (zt + (x - c) * zx) + mu
        o4p, o4m = np.sqrt(2) * Ap * c * p, -np.sqrt(2) * Am * c * m
        if xi == 0:
            return None, o3p, o3m, o3p, o3m, o4p, o4m
        o2p, o2m = mu / xi - Ap * c / x, mu / xi + Am * c / x
        H = xi * mu * a * W / (x * np.sqrt(-wpx * wmx))
        return 2 * (H - mu) / xi + o2p + o2m, o2p, o2m, o3p, o3m, o4p, o4m

    def ray_check(self, grid, P=60, seed=1):
        """the largest residual of the two light-ray equations at random x, relative to lam w, on the grid's lines or at random theta"""
        rng = np.random.default_rng(seed)
        th = self.th[rng.integers(0, self.M, P)] if grid else rng.uniform(0, np.pi, P)
        x = rng.uniform(0, 1, P)
        L = self.weights(th, False)
        e, _ = self.at(self.fields, 3, th, x, 0, L)
        k, _ = self.at(self.fields, 3, th, np.ones(P), 0, L)
        out = []
        for els, s in ((self.wm, -1), (self.wp, 1)):
            w, wt = self.at(els, 0, th, x, 0, L)
            wx, _ = self.at(els, 0, th, x, 1, L)
            lhs = (x * k + s * e) * wx
            out.append(np.abs(lhs - self.lam * w + self.om * wt).max() / max(np.abs(self.lam * w).max(), np.abs(lhs).max()))
        return float(max(out))


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    unknown = set(kw) - {"M", "nodes", "grid", "cut", "over", "mesh", "mutate"}
    if len(pos) != 2 or unknown or kw.get("mutate") not in (None, "lam", "n", "w", "cone"):
        sys.exit(f"unknown options {sorted(unknown)}\n{__doc__}" if unknown else __doc__)
    t0 = time.time()
    g = LogMap(pos[0], int(kw.get("grid", 448)), float(kw.get("mesh", 1e-11)), kw.get("mutate"))
    nodes = [float(v) for v in kw["nodes"].split(",")] if "nodes" in kw else NODES
    print(f"{pos[0]}: D {g.state_.D} grid {g.M} Delta {g.Delta:.13f}; lam {g.lam:.14f} mu {g.mu:.14f}; X {g.X.min():.4f}..{g.X.max():.4f}; "
          f"cone missed by {g.cone_miss:.1e}; {len(g.fields)} elements in x; {time.time() - t0:.0f} s", flush=True)
    over = int(kw.get("over", 8))
    ray, off = g.ray_check(True), g.ray_check(False)
    print(f"  light-ray equations {ray:.1e} on the grid, {off:.1e} between its angles; a against the radial equation {g.metric_miss:.1e}; "
          f"{time.time() - t0:.0f} s", flush=True)
    if not (max(ray, off) < 5e-10 and g.metric_miss < 1e-8):
        sys.exit("FAIL: the light rays or a are off, nothing written (try another --grid)")
    g.table()
    if not np.isfinite(g.tab[1]).all():
        sys.exit("FAIL: w^+ + w^- is not positive everywhere, nothing written")
    move = g.settled(over)
    print(f"  harmonics 0..10 on the line xi = 0.5 move by {move:.1e} from {over} to {2 * over} points of t per grid angle; {time.time() - t0:.0f} s", flush=True)
    if not move < 1e-7:
        sys.exit("FAIL: not settled, nothing written (raise --over)")
    M, parts, dd = g.state(int(kw["M"]) if "M" in kw else 96, nodes, int(kw["cut"]) if "cut" in kw else None, over)
    ok = g.inv < 1e-9 and abs(dd) < 1e-6
    print(f"  inversion {g.inv:.1e}; Delta by RT's formula minus the state's {dd:+.1e}; {'ok' if ok else 'FAIL'}; {time.time() - t0:.0f} s", flush=True)
    if not ok:
        sys.exit("FAIL: the inversion or Delta is off, nothing written")
    write(pos[1], g.D, M, nodes, parts)
    print(f"  {pos[1]}: M {M}, harmonics to {g.cut} kept, floor of the rest {g.floor:.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
