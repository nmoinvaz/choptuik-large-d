#!/usr/bin/env python3
"""A starting state for polar.cpp from a solution on outgoing light rays (a flow_period "flow 1" file, n = 2).

Only the starting fields are taken from it. The file holds H = d(r phi)/dr on S clocks s = -ln R over half a period,
R the radius of the past light cone on the ray u, X = r/R. The node positions below are that file's layout; the metric,
the time derivative and the polar slices are integrated here, in double precision, which is enough for a guess.

Bondi form: ds^2 = -g G du^2 - 2 g du dr + r^2 dOmega^2, G = (1/r) int_0^r g dr, (ln g)_r = r phi_r^2 for the
field of polar.cpp. Polar slices are du/dr = -1/G, and on them a phi_t/alpha = phi_u/G, phi_r|_t = phi_r - phi_u/G.
The slice through the cone point of clock s0 is the polar time tau = s0 of polar.cpp (the cone is r = -t).

    python3 start.py IN OUT --M 120 --S 24 [--h H] [--map B]

--h replaces the half period written into OUT; the fields are unchanged. The half period of IN is never printed.
"""
import argparse

import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.integrate import solve_ivp

EDGES = [0.0, 0.01, 0.04, 0.1, 0.2, 0.32, 0.45, 0.58, 0.7, 0.8, 0.88, 0.94, 1.0]
DEG = 40


def read(path):
    tok = open(path).read().split()
    assert tok[0] == "flow"
    it = iter(float(x) for x in tok[2:])
    nx = lambda: next(it)
    dim = nx() + nx()
    assert dim == 2.0, "D = 4 only"
    h = nx() + nx()
    S = int(nx())
    n0, nn, nf, jn = int(nx()), int(nx()), int(nx()), int(nx())
    wn, wf, x1, xs = nx(), nx(), nx(), nx()
    kser = int(nx())
    pieces = []
    for _ in range(S):
        j, mm = int(nx()), int(nx())
        u = np.array([nx() + nx() for _ in range(mm)])
        pieces.append((j, u))
    return h, S, (n0, nn, nf, jn, wn, wf, x1, xs, kser), pieces


def cheb_nodes(n):
    return -np.cos(np.pi * np.arange(n) / (n - 1))


def bary(values, nodes, t):
    w = (-1.0) ** np.arange(len(nodes))
    w[0] *= 0.5
    w[-1] *= 0.5
    d = t[:, None] - nodes[None, :]
    hit = np.abs(d) < 1e-14
    d[hit] = 1.0
    c = w / d
    out = (c @ values) / c.sum(axis=1)
    i, j = np.nonzero(hit)
    out[i] = values[j]
    return out


class Piece:
    def __init__(self, spec, j, u):
        n0, nn, nf, jn, wn, wf, x1, xs, kser = spec
        width = lambda i: wn if i < jn else wf
        points = lambda i: nn if i < jn else nf
        edge = lambda i: -x1 - sum(width(q) for q in range(i))
        self.xs, self.x1 = xs, x1
        self.doms = []          # (lnX lo, lnX hi, values), and the core in X
        core_x = np.exp(edge(j))
        m = n0 + sum(points(i) - 1 for i in range(j))
        assert len(u) == m - 1 + kser + 1
        self.series = u[m - 1:]
        # the value at ln X = -x1 comes from the series
        head = np.append(u[:m - 1], np.polyval(self.series[::-1], -x1 / xs))
        self.core = (core_x, head[:n0])
        lo = n0 - 1
        for i in range(j - 1, -1, -1):
            q = points(i)
            self.doms.append((edge(i + 1), edge(i + 1) + width(i), head[lo:lo + q]))
            lo += q - 1

    def __call__(self, X):
        out = np.empty_like(X)
        with np.errstate(divide="ignore"):
            l = np.where(X > 0, np.log(np.where(X > 0, X, 1.0)), -1e9)
        ser = l > -self.x1
        out[ser] = np.polyval(self.series[::-1], l[ser] / self.xs)
        cx, cv = self.core
        core = X <= cx
        out[core] = bary(cv, cheb_nodes(len(cv)), 2 * X[core] / cx - 1)
        for a, b, v in self.doms:
            sel = ~ser & ~core & (l > a - 1e-12) & (l <= b + 1e-12)
            out[sel] = bary(v, cheb_nodes(len(v)), 2 * (l[sel] - a) / (b - a) - 1)
        return out


class Grid:
    """my own piecewise Chebyshev grid in X"""

    def __init__(self):
        t = -np.cos(np.pi * np.arange(DEG + 1) / DEG)
        self.t = t
        self.X = np.array([a + (b - a) * (t + 1) / 2 for a, b in zip(EDGES, EDGES[1:])])

    def coef(self, f):
        return [C.chebfit(self.t, row, DEG) for row in f]

    def deriv(self, f):
        return np.array([C.chebval(self.t, C.chebder(c)) * 2 / (b - a)
                         for c, a, b in zip(self.coef(f), EDGES, EDGES[1:])])

    def integral(self, f):
        out, base = [], 0.0
        for c, a, b in zip(self.coef(f), EDGES, EDGES[1:]):
            ci = C.chebint(c, lbnd=-1) * (b - a) / 2
            v = base + C.chebval(self.t, ci)
            out.append(v)
            base = v[-1]
        return np.array(out)

    def at(self, coefs, X):
        """coefs[..., domain, degree] at the scalar point X"""
        d = min(max(np.searchsorted(EDGES, X, side="right") - 1, 0), len(EDGES) - 2)
        a, b = EDGES[d], EDGES[d + 1]
        basis = C.chebvander(np.array([2 * (X - a) / (b - a) - 1]), DEG)[0]
        return coefs[..., d, :] @ basis


def over_x(g, f, at0):
    out = f / np.where(g.X > 0, g.X, 1.0)
    out[g.X == 0] = at0
    return out


def fields(g, H, kap):
    """metric and derivatives on one ray from H on my grid"""
    hX = g.deriv(H)
    h0 = H[0, 0]
    hbar = over_x(g, g.integral(H), h0)
    dif = H - hbar
    Q = over_x(g, dif, hX[0, 0] / 2)
    lng = kap * g.integral(np.where(g.X > 0, dif * Q, 0.0))
    gg = np.exp(lng)
    G = over_x(g, g.integral(gg), gg[0, 0])
    return hX, hbar, Q, gg, G


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--M", type=int, default=120)
    ap.add_argument("--S", type=int, default=24)
    ap.add_argument("--h", type=float, default=None)
    ap.add_argument("--map", type=float, default=0.0)
    a = ap.parse_args()
    h, S0, spec, pieces = read(a.inp)
    g = Grid()
    H = np.array([Piece(spec, j, u)(g.X.ravel().copy()).reshape(g.X.shape) for j, u in pieces])
    # anti-periodic in s with period h: Fourier in odd harmonics of pi s / h
    full = np.concatenate([H, -H])
    n2 = len(full)
    m = np.fft.fftfreq(n2, 1.0 / n2)
    cf = np.fft.fft(full, axis=0) / n2
    odd = np.abs(m) % 2 == 1
    spec_size = np.abs(cf).max(axis=(1, 2))
    print("s-harmonics: largest %.2e, at the top %.2e, even ones %.2e"
          % (spec_size.max(), spec_size[np.abs(m) > n2 / 2 - 5].max(), spec_size[~odd].max()))

    # the field's normalization, from the flow equation H_s = (G/G1 - X) H_X + (g - G)(H - Hbar)/(G1 X)
    mm = m.copy()
    mm[n2 // 2] = 0
    Hs = np.fft.ifft(cf * (1j * np.pi * mm / h)[:, None, None] * n2, axis=0).real[:S0]

    def miss(kap, k):
        hX, hbar, Q, gg, G = fields(g, H[k], kap)
        G1 = G[-1, -1]
        rhs = (G / G1 - g.X) * hX + (gg - G) * Q / G1
        return np.abs(rhs - Hs[k]).max() / np.abs(Hs[k]).max()

    trial = [0.5, 1.0, 2.0, 4.0]
    table = [max(miss(kp, k) for k in (0, S0 // 3, 2 * S0 // 3)) for kp in trial]
    kap = trial[int(np.argmin(table))]
    print("flow equation miss for (ln g)_r = kap (H - Hbar)^2 / r: "
          + ", ".join("kap %g: %.1e" % p for p in zip(trial, table)))
    assert min(table) < 1e-2, "no normalization fits"

    # per clock: G, P/G = R phi_u/G and Q - P/G = R phi_r|_t, as Chebyshev coefficients
    data = np.empty((S0, 3) + g.X.shape)
    for k in range(S0):
        hX, hbar, Q, gg, G = fields(g, H[k], kap)
        integrand = G * hX / 2 + (gg - G) * Q / 2
        P = over_x(g, g.integral(integrand), integrand[0, 0])
        data[k] = G, P / G, Q - P / G
    cof = np.array([[g.coef(data[k, q]) for q in range(3)] for k in range(S0)])   # [k, q, domain, degree]
    sign = np.array([1.0, -1.0, -1.0])[None, :, None, None]
    fc = np.fft.fft(np.concatenate([cof, cof * sign]), axis=0) / (2 * S0)
    fc[S0] = 0

    def at_s(s, X):
        c = np.tensordot(np.exp(1j * np.pi * m * s / h), fc, axes=1).real
        return g.at(c, min(max(X, 0.0), 1.0))

    def slope(z, y, s0):
        sg = y[0]
        G1 = at_s(s0 + sg, 1.0)[0]
        G = at_s(s0 + sg, z * np.exp(sg))[0]
        return [-np.exp(sg) / 2 * G1 / G]

    M = a.M
    y = (1 - np.cos(np.pi * np.arange(M + 1) / M)) / 2
    if a.map:
        y = a.map * y / (1 + a.map - y)
    z = np.sqrt(y)
    # v = e^-tau phi_r / z loses all its digits at the center: below z = 0.02 it is a cubic in y fitted on [0.02, 0.08]
    near = z < 0.02
    zfit = np.linspace(0.02, 0.08, 9)
    zc = np.concatenate([z, zfit])
    out = []
    for k in range(a.S):
        s0 = k * h / a.S
        order = np.argsort(-zc, kind="stable")
        sol = solve_ivp(slope, (1.0, zc.min()), [0.0], t_eval=zc[order], args=(s0,), rtol=1e-11, atol=1e-13)
        sg = np.empty(len(zc))
        sg[order] = sol.y[0]
        U, v = np.empty(len(zc)), np.empty(len(zc))
        for j in range(len(zc)):
            X = zc[j] * np.exp(sg[j])
            G, pu, pr = at_s(s0 + sg[j], X)
            scale = np.sqrt(kap) * np.exp(sg[j])
            U[j] = scale * pu
            v[j] = scale * pr / zc[j] if zc[j] > 0 else 0.0
        v[:M + 1][near] = np.polyval(np.polyfit(zfit**2, v[M + 1:], 3), y[near])
        U, v = U[:M + 1], v[:M + 1]
        out.append((U, v))
        print("slice %2d: center at s - s0 = %.4f, U(0) %.3f v(0) %.3f" % (k, sg[0], U[0], v[0]))
    with open(a.out, "w") as f:
        f.write("polar 2\n%d %d %.17g\n%.17g 0\n" % (M, a.S, a.map, a.h if a.h is not None else h))
        for U, v in out:
            for x in np.concatenate([U, v]):
                f.write("%.17g 0\n" % x)


main()
