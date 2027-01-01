#!/usr/bin/env python3
"""A starting state for polar_period from a solution on outgoing light rays (a flow_period "flow 1" file, n = 2).

Only the starting fields are taken from it. The file holds H = d(r phi)/dr on S clocks s = -ln R over half a period,
R the radius of the past light cone on the ray u, X = r/R. The node positions below are that file's layout; the metric,
the time derivative, the evolution between the file's clocks (--fine points per piece) and the polar slices are
integrated here, in double precision, which is enough for a guess.

Bondi form: ds^2 = -g G du^2 - 2 g du dr + r^2 dOmega^2, G = (1/r) int_0^r g dr, (ln g)_r = r phi_r^2 for the
field of polar_period. Polar slices are du/dr = -1/G, and on them a phi_t/alpha = phi_u/G, phi_r|_t = phi_r - phi_u/G.
The slice through the cone point of clock s0 is the polar time tau = s0 of polar_period (the cone is r = -t).

    python3 start.py IN OUT --M 120 --S 24 [--h H] [--map B] [--fine n]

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


def refine(g, H, h, n):
    """the file's states are the starts of S0 shooting pieces; evolve each to the next and keep n points of it.

    Method of lines on my grid, RK4. Characteristics run inward, so each domain takes its outer value from the next."""
    t = g.t
    V = np.linalg.inv(C.chebvander(t, DEG))
    Dm = C.chebvander(t, DEG - 1) @ C.chebder(np.eye(DEG + 1), axis=0) @ V
    Im = C.chebvander(t, DEG + 1) @ C.chebint(np.eye(DEG + 1), lbnd=-1, axis=0) @ V
    w = np.diff(EDGES)[:, None]
    X = g.X
    safe = np.where(X > 0, X, 1.0)

    def integral(f):
        loc = (f @ Im.T) * w / 2
        base = np.cumsum(loc[..., :, -1], axis=-1)
        loc[..., 1:, :] += base[..., :-1, None]
        return loc

    def rhs(H):
        hX = (H @ Dm.T) * 2 / w
        hbar = integral(H) / safe
        hbar[..., 0, 0] = H[..., 0, 0]
        dif = H - hbar
        Q = dif / safe
        Q[..., 0, 0] = hX[..., 0, 0] / 2
        gg = np.exp(2.0 * integral(dif * Q))
        G = integral(gg) / safe
        G[..., 0, 0] = gg[..., 0, 0]
        G1 = G[..., -1:, -1:]
        r = (G / G1 - X) * hX + (gg - G) * Q / G1
        r[..., :-1, -1] = r[..., 1:, 0]
        return r

    piece = h / len(H)
    dt = 2.5 * np.diff(EDGES).min() / DEG**2
    steps = int(np.ceil(piece / n / dt))
    dt = piece / n / steps
    y, out = H.copy(), [H.copy()]
    for _ in range(n):
        for _ in range(steps):
            k1 = rhs(y)
            k2 = rhs(y + dt / 2 * k1)
            k3 = rhs(y + dt / 2 * k2)
            k4 = rhs(y + dt * k3)
            y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(y.copy())
    nxt = np.concatenate([H[1:], -H[:1]])
    gap = np.abs(out[-1] - nxt).max(axis=(1, 2)) / np.abs(H).max()
    print("pieces evolved to the next clock: largest miss %.1e, median %.1e (%d steps each)"
          % (gap.max(), np.median(gap), n * steps))
    assert gap.max() < 1e-2, "the evolution does not reproduce the file"
    return np.array(out[:-1]).transpose(1, 0, 2, 3).reshape((-1,) + g.X.shape)


KAP = 2.0  # (ln g)_r = KAP (H - Hbar)^2 / r for the field of polar_period


def polar_slices(inp, fine):
    """half period, the fields at (s, X) and du/dr along a polar slice, from a flow_period solution file"""
    h, S0, spec, pieces = read(inp)
    g = Grid()
    H = np.array([Piece(spec, j, u)(g.X.ravel().copy()).reshape(g.X.shape) for j, u in pieces])
    H = refine(g, H, h, fine)
    S0 = len(H)
    m = np.fft.fftfreq(2 * S0, 1.0 / (2 * S0))
    # per clock: G, P/G = R phi_u/G and Q - P/G = R phi_r|_t, as Chebyshev coefficients
    data = np.empty((S0, 3) + g.X.shape)
    for k in range(S0):
        hX, hbar, Q, gg, G = fields(g, H[k], KAP)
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

    return h, at_s, slope


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--M", type=int, default=120)
    ap.add_argument("--S", type=int, default=24)
    ap.add_argument("--h", type=float, default=None)
    ap.add_argument("--map", type=float, default=0.0)
    ap.add_argument("--fine", type=int, default=32)
    a = ap.parse_args()
    h, at_s, slope = polar_slices(a.inp, a.fine)
    M = a.M
    y = (1 - np.cos(np.pi * np.arange(M + 1) / M)) / 2
    if a.map < 0:
        y = -a.map * np.expm1(y * np.log1p(-1 / a.map))
    elif a.map:
        y = a.map * y / (1 + a.map - y)
    z = np.sqrt(y)
    # v = e^-tau phi_r / z loses its digits at the center. Where X = r/R < 1e-4 it is a cubic in y fitted at
    # 1e-4 <= X <= 8e-4; X = z e^sigma, and sigma at the center can be large, so these radii differ from slice to slice.
    out = []
    for k in range(a.S):
        s0 = k * h / a.S
        sol = solve_ivp(slope, (1.0, 1e-9), [0.0], args=(s0,), rtol=1e-11, atol=1e-13, dense_output=True)
        s_center = sol.sol(1e-9)[0]
        zfit = np.linspace(1e-4, 8e-4, 25) * np.exp(-s_center)
        zc = np.concatenate([z, zfit])
        sg = sol.sol(np.maximum(zc, 1e-9))[0]
        near = z * np.exp(sg[:M + 1]) < 1e-4
        U, v = np.empty(len(zc)), np.empty(len(zc))
        for j in range(len(zc)):
            X = zc[j] * np.exp(sg[j])
            G, pu, pr = at_s(s0 + sg[j], X)
            scale = np.sqrt(KAP) * np.exp(sg[j])
            U[j] = scale * pu
            v[j] = scale * pr / zc[j] if zc[j] > 0 else 0.0
        v[:M + 1][near] = np.polyval(np.polyfit((zfit / zfit[-1])**2, v[M + 1:], 3), y[near] / zfit[-1]**2)
        U, v = U[:M + 1], v[:M + 1]
        out.append((U, v))
        print("slice %2d: center at s - s0 = %.4f, U(0) %.3f v(0) %.3f" % (k, sg[0], U[0], v[0]))
    with open(a.out, "w") as f:
        f.write("polar 2\n%d %d %.17g\n%.17g 0\n" % (M, a.S, a.map, a.h if a.h is not None else h))
        for U, v in out:
            for x in np.concatenate([U, v]):
                f.write("%.17g 0\n" % x)


if __name__ == "__main__":
    main()
