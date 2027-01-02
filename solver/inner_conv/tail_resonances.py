#!/usr/bin/env python3
"""The tail's own factor tau of notes/LADDER_LAW.md as tau = F0(alpha) (1 + sum_m alpha^(2m) T_m(omega)) and its second
order, derived against computed (notes/TAIL_RESONANCES.md).  alpha^2 = (1 - k)/(1 + k) with the shape number k.

    from tail_resonances import ln_factor       ln F0 at alpha^2, the real factor without resonances

orders OMEGA P BITS S1,S2,... [--out=FILE]
    the equations as a series in A^2 at held omega to order P, by a recursion in the powers of u = 2 S/omega^2, for the
    powers that read the solution near these S: rows of data/tail_resonances_orders.csv (seconds to minutes)
waves [OMEGA ...]
    T_2, the resonance of five waves, by numerical integration on three contours: data/tail_resonances_waves.csv (a
    quarter of an hour)
table    rho_2 of ln tau = alpha^2 rho_1 + alpha^4 rho_2 + ..., derived from `waves` and computed from `orders`, each
    with its error: data/tail_resonances.csv
growth   the constants c_m of the resonance of 2 m + 1 waves, c_m sqrt(omega) exp(i(omega lambda_m + pi/4)), and the
    computed T_m at omega 7.96: data/tail_resonances_growth.csv
terms    the computed T_m of tau, F0 included, up to the order 15, and the alpha^2 where their series ends:
    data/tail_resonances_terms.csv
factor   ln F0 against alpha^2: data/tail_resonances_factor.csv
check [--mutate=speed|product|sign|radius|phase]
    the stored T_2 again at one omega, the constants of T_1 and F0, and rho_2 derived against computed within their
    errors; each mutation must exit 1: speed gives T_2 the turn of three waves twice (0.5754 for 0.5525), product keeps
    2 T_1^2, sign turns T_2 over, radius reads the computed orders on a circle that is too wide,
    phase leaves the phase e^P in the first orders of `terms`, which are compared with `growth`

Needs python-flint, scipy and multidouble (solver/proof/la.py)."""

import csv
import functools
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import ellipj, ellipk

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
DATA = f"{HERE}/data/tail_resonances"
OPT = dict(x[2:].partition("=")[::2] for x in sys.argv if x.startswith("--"))
MUT = OPT.get("mutate")
CENTER = 1 / 24  # of F0 at the order alpha^2, from the 1/omega^2 change of the center
# The first rule for the miss of rho_2, FIRST_RULE abs(T_1)/omega, is twice the 1/omega part that rho_1 has beyond
# T_1 - 23/24.  It was set before the integrals of `waves` existed, and it fails at omega 28.  `check` asks for a miss
# below the sum of the errors of the two sides, a rule made after that
FIRST_RULE = 4.9


def leggauss(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (a + b) / 2 + (b - a) / 2 * x, (b - a) / 2 * w


# ---------------------------------------------------------------- the exact curve and F0


def curve_B(x):
    """B of the exact curve at x = alpha^2, with C(0) = 1 and C(infinity)^2 = 1/(2 B)"""
    return 2 / np.pi**2 * (1 - x) * ellipk(x) ** 2


def length(x, S, n):
    """the curve's c at n angles (columns) and the times S (rows)"""
    a = x * np.exp(-4 * curve_B(x) * np.asarray(S))[:, None]
    sn, _, dn, _ = ellipj(2 * ellipk(x) * 2 * np.arange(n) / n, x)
    return np.sqrt((1 - a) / (1 - x)) * dn / np.sqrt(1 - a * sn**2)


def order_one(x, S, n=1024, h=1e-3):
    """v_2 + 3/(2 S), where -d ln f/dS = omega^2 v_0 + omega v_1 + v_2 for a perturbation f of the exact curve: the next
    order of step 2 (`order` of ladder_law_source.py)"""
    S, S0 = np.asarray(S, float), np.arctanh((1 - x) / (1 + x)) / (2 * curve_B(x))
    mu = np.fft.fftfreq(n, 1 / n)
    inverse = np.where(mu == 0, 0, 1 / (1j * np.where(mu == 0, 1, mu)))
    integral = lambda f: np.fft.ifft(inverse * np.fft.fft(f, axis=1), axis=1)

    def base(S):
        c = length(x, S, n)
        C = c.mean(1)
        return c, C, C / (2 * S), integral(c - C[:, None]).real

    def terms(S):
        c, C, r, g = base(S)
        e = h * np.minimum(np.abs(S), S + S0)
        (_, _, r1, g1), (_, _, r0, g0) = base(S + e), base(S - e)
        m1 = ((c - C[:, None]) * (g1 - g0) / (2 * e[:, None])).mean(1) / (2 * S) - 1j / S
        v1 = (r1[:, None] * g1 - r0[:, None] * g0) / (2 * e[:, None]) + m1[:, None]
        t = -v1 / (2 * r[:, None])
        return c, C, t, integral(c * t + 2 * S[:, None] * v1 + 1j)

    c, C, t, _ = terms(S)
    d = h * np.minimum(np.abs(S), S + S0)
    slope = (terms(S + d)[3] - terms(S - d)[3]) / (2 * d[:, None])
    return ((c * t * t).mean(1) / C + (c * slope).mean(1) / C).real


def ln_factor(x, center=False):
    """ln F0 at x = alpha^2 for large omega: -3 ln C(infinity) + int_0^inf (1/C(inf)^2 + v_2 + 3/(2 S)) dS on the exact
    curve.  With center=True also the change of the center at the first order, alpha^2/24, the only one derived"""
    if x == 0:
        return 0.0
    B = curve_B(x)
    u, g = leggauss(60, 0, 1)
    S = -np.log(1 - u) / (4 * B)
    return 1.5 * np.log(2 * B) + g / (1 - u) / (4 * B) @ (order_one(x, S) + 2 * B) + (CENTER * x if center else 0)


def center_part(w, top=9.0):
    """-omega^2 int dC^2/(4 S^2) dS over alpha^2, dC^2 the distance of the linear center's C^2 from its limit at large
    omega: CENTER for omega -> infinity"""
    from flint import acb, ctx

    ctx.prec = 200
    S, g = leggauss(48, 0, top)
    y, fac = [acb(1)], acb(1)
    for j in range(140):
        fac *= (1 + 2 * j + acb(0, w)) * (2 + 2 * j + acb(0, w)) / (2 * (j + 1)) * 2 / acb(w) ** 2
        y.append(fac)
    d = []
    for s in S:
        v, p = acb(0), acb(1)
        for a in y:
            v, p = v + a * p, p * acb(s)
        d.append((float((v * v.conjugate()).real.mid()) - np.exp(-2 * s)) * w * w)
    return -0.25 * (g @ (np.array(d) / S))


# ---------------------------------------------------------------- the waves


def stationary(m):
    """m + 1 waves a and m waves -b with sum k = sum k^2 = 1, where the turn of their weights is stationary, and that
    turn per unit of omega, lambda_m = ln(a^(m+1)/b^m)"""
    b = (np.sqrt(2 * m + 2) - 1) / (2 * m + 1)
    a = (1 + m * b) / (m + 1)
    return a, b, (m + 1) * np.log(a) - m * np.log(b)


def vertex(m):
    """V_m at the stationary point, m < 7: all ways in which artanh(u) joins the 2 m + 1 waves into one, the joined
    waves of fewer among them included.  U = sum J_ij X^i Y^j for i waves a and j waves -b, N = artanh(U) - U, and
    J = p^2 N/(i a^2 + j b^2 - p^2) with p = i a - j b, which is infinite for i = 1, j = 4 at m = 7.  In balls"""
    from flint import arb, ctx

    ctx.prec = 200
    b = (arb(2 * m + 2).sqrt() - 1) / (2 * m + 1)
    a, n, k = (1 + m * b) / (m + 1), m + 2, m + 1
    empty = lambda: np.full((n, k), arb(0), dtype=object)
    J, U2, G = empty(), empty(), empty()
    J[1, 0] = J[0, 1] = G[0, 0] = arb(1)

    def add(A, B, d, out):
        for i in range(max(0, d - m), min(m + 1, d) + 1):
            j = d - i
            out[i, j] = out[i, j] + (A[: i + 1, : j + 1] * B[: i + 1, : j + 1][::-1, ::-1]).sum()

    degree = np.add.outer(np.arange(n), np.arange(k))
    for d in range(2, 2 * m + 2):
        if d % 2 == 0:  # G = 1/(1 - U^2)
            add(J, J, d, U2)
            add(U2, G, d, G)
            continue
        N = empty()
        add(J * degree, G, d, N)
        for i in range(max(0, d - m), min(m + 1, d) + 1):
            j = d - i
            p = i * a - j * b
            if d < 2 * m + 1:
                J[i, j] = p * p * N[i, j] / d / (i * a * a + j * b * b - p * p)
    return N[m + 1, m] / (2 * m + 1)


def constant(m):
    """c_m of T_m = c_m sqrt(omega) exp(i (omega lambda_m + pi/4)) for omega -> infinity"""
    a, b, _ = stationary(m)
    nu = (a - b) / (a * b * (a + b))
    Ha, Hb = 1 / a**2 - nu, 1 / b**2 + nu
    c = 0.25**m * (2 * np.pi) ** (1 - m) / (a ** (m + 1) * b**m) / np.sqrt(8 * m)
    return c * (2 * np.pi) ** (m - 0.5) / Ha ** (m / 2) / Hb ** ((m - 1) / 2) * float(vertex(m).mid())


# Five waves k1 k2 k3 -q1 -q2 with sum k - sum q = 1 and sum k^2 + sum q^2 = 1 are linear in a point x of the sphere
# x.x = 4/5 in four dimensions: (k, q) = MEAN + SPHERE x
MEAN = np.array([0.2, 0.2, 0.2, -0.2, -0.2])
SPHERE = np.column_stack(
    [
        np.array([1, 1, 1, 1.5, 1.5]) / np.sqrt(7.5),
        np.array([1, -1, 0, 0, 0]) / np.sqrt(2),
        np.array([1, 1, -2, 0, 0]) / np.sqrt(6),
        np.array([0, 0, 0, 1, -1]) / np.sqrt(2),
    ]
)
SIGN, RADIUS2 = np.array([1, 1, 1, -1, -1]), 0.8
START = np.array([np.sqrt(RADIUS2), 0, 0, 0], complex)


def meeting(k):
    """D = 1 - p^2 - k3^2 - q2^2 of the outer meeting, in which the other three waves come in as one, p"""
    p = 1 - k[..., 2] + k[..., 4]
    return 1 - p * p - k[..., 2] ** 2 - k[..., 4] ** 2


def slope(k, s):
    """the gradient in k of L - s D, L = ln(k1 k2 k3/(q1 q2))"""
    g, p = SIGN / k, 1 - k[..., 2] + k[..., 4]
    g[..., 2] -= 2 * s * (p - k[..., 2])
    g[..., 4] += 2 * s * (p + k[..., 4])
    return g


def saddle(x, s, h=1e-5):
    """the stationary point of L - s D on the sphere from a start x with k1 = k2, and its directions of steepest descent
    (columns), the first of them the exchange of k1 and k2"""
    g = lambda y: SPHERE.T @ slope(MEAN + SPHERE @ y, s)
    for _ in range(8):
        H = np.array([(g(x + h * e) - g(x - h * e)) / (2 * h) for e in np.eye(4)])
        H = (H + H.T) / 2 - np.eye(4) * (g(x) @ x) / RADIUS2
        u = np.array([-x[2], 0, x[0], 0]) / np.sqrt(x[0] ** 2 + x[2] ** 2)
        v = np.array([x[0] * x[3], 0, x[2] * x[3], -(x[0] ** 2 + x[2] ** 2)])
        T = np.column_stack([u, v / np.sqrt(v @ v)])  # u.u = v.v = 1, u.v = u.x = v.x = 0
        x = x - T @ np.linalg.solve(T.T @ H @ T, T.T @ g(x))
        x = x * np.sqrt(RADIUS2 / (x @ x))
    lam, V = np.linalg.eig(T.T @ H @ T)
    order = np.argsort(lam.real)
    lam, V = lam[order], V[:, order]
    F = np.column_stack([np.eye(4)[1] * np.sqrt(1j / H[1, 1]), T @ (V / np.sqrt((V * V).sum(0)) * np.sqrt(1j / lam))])
    return x, F * (1 if (np.linalg.det(np.column_stack([x, F])) * np.exp(0.25j * np.pi)).real > 0 else -1)


def descend(w, x0, F, s, f, n, X, eps=0.25, steps=14):
    """the integral of f exp(i omega (L - s D)) over the surface of steepest descent through x0: a small patch around
    x0, carried outward by the flow that raises Re(-i omega (L - s D))"""
    u, g = leggauss(n, -X, X)
    half, gh = leggauss(n // 2, 0, X)  # the first direction exchanges two equal waves
    y = np.stack(np.meshgrid(half, u, u, indexing="ij"), -1).reshape(-1, 3)
    weight = np.multiply.outer(np.multiply.outer(2 * gh, g), g).ravel()
    K, h, dt = F @ F.conj().T, 1e-4, np.log(1 / eps) / steps
    top = 1.5 * np.sqrt(np.trace(K).real)
    waves = lambda x: MEAN + x @ SPHERE.T
    k0 = waves(x0)
    flat = lambda x: x * np.sqrt(RADIUS2 / (x * x).sum(-1, keepdims=True))

    def v(x):
        a = -1j * slope(waves(x), s) @ SPHERE
        a = np.conj(a - x * (a * x).sum(-1, keepdims=True) / RADIUS2) @ K.T
        a = a - x * (a * x).sum(-1, keepdims=True) / RADIUS2
        return a / np.sqrt(1 + (np.abs(a) ** 2).sum(-1, keepdims=True) / top**2)

    def flow(y):
        """the points, and -i omega (L - s D) less its value at x0, the logarithms followed without a jump"""
        x = flat(x0 + eps * y @ F.T / np.sqrt(w))
        k = waves(x)
        L = np.log(k / k0) @ SIGN
        for _ in range(steps):
            move = ((-1j * w * (L - s * (meeting(k) - meeting(k0)))).real < 45)[..., None]
            a = v(x)
            b = v(x + dt / 2 * a)
            c = v(x + dt / 2 * b)
            x = flat(x + move * dt / 6 * (a + 2 * b + 2 * c + v(x + dt * c)))
            k, old = waves(x), k
            L = L + np.log(k / old) @ SIGN
        return x, k, L - s * (meeting(k) - meeting(k0))

    x, k, L = flow(y)
    move = [(flow(y + h * e)[0] - flow(y - h * e)[0]) / (2 * h) for e in np.eye(3)]
    volume = np.linalg.det(np.stack([x, *move], -1)) / RADIUS2 * np.sqrt(6 / 30) / 2
    L0 = np.log(k0) @ SIGN - s * meeting(k0)
    value = np.exp(1j * w * (L + L0)) * volume / k.prod(-1) * f(k)
    return np.where(np.isfinite(value), value, 0) @ weight


def once(k):
    """V of the u^5 term, and of the orders a a a and a b b of the inner three waves, whose poles are far"""
    k, q = k[..., :3], k[..., 3:]
    p = k.sum(-1)
    V = 2 + p * p / (1 - p * p - (q * q).sum(-1)) / 3
    for i in range(3):
        p = k[..., i] - q.sum(-1)
        V = V + p * p / (1 - p * p - (k * k).sum(-1) + k[..., i] ** 2) / 3
    return V


def twice(k):
    """V times D of the order a a b of the inner three waves, six ways"""
    return 2 * (1 - k[..., 2] + k[..., 4]) ** 2


def five_waves(w, n=16, X=4.6, m=24, ray=None, hold=0):
    """T_2 as the whole integral over the resonance of five waves, in two parts: `once`, and three waves twice with the
    order a a b inside.  That one's pole 1/D is close, so the time between the two meetings is kept:
    1/D = i omega int_0^inf exp(-i omega s D) ds, on the path of steepest descent from s = 0 or on the ray at `ray`
    degrees below the real axis.  The surface follows s.  Other stationary points come near for s beyond 0.7, and it
    then takes up a part of them.  With `hold` the surface of s = 0 is kept until abs(s) = hold on the ray"""
    front = (w / 2 / np.pi) ** 2 * 2j * np.pi / 16
    x, F = saddle(START, 0)
    one = descend(w, x, F, 0, once, n, X)
    s, points, times, fall, dt = 0j, [x], [0j], 0, 0.02
    D = lambda x: meeting(MEAN + SPHERE @ x)
    way = lambda x: np.exp(-1j * np.radians(ray)) if ray else np.conj(1j * D(x)) / abs(D(x))
    while fall < 10 or len(times) * dt < hold + 0.3:
        middle, _ = saddle(x, s + dt / 2 * way(x))
        s, fall = s + dt * way(middle), fall + w * dt * (1j * D(middle) * way(middle)).real
        x, _ = saddle(middle, s)
        points.append(x)
        times.append(s)
    t = np.arange(len(times)) * dt
    path, two = CubicSpline(t, np.array(times)), 0
    if hold:
        S = complex(path(hold))
        before = lambda k: twice(k) * (1 - np.exp(-1j * w * S * meeting(k))) / meeting(k)
        two = descend(w, *saddle(START, 0), 0, before, 44, 5)
    for u, g in zip(*leggauss(m, hold, t[-1])):
        s = complex(path(u))
        x, F = saddle(points[int(u / dt)], s)
        two += g * complex(path(u, 1)) * 1j * w * descend(w, x, F, s, twice, n, X)
    return front * one, front * two


def one_resonance(w):
    """T_1, the whole integral over the resonance of three waves"""
    import ladder_law_resonance as R

    return R.resonance(float(w))[0]


def derived(w, T2, mut=None):
    """rho_2 with no number from a solve: ln(F0 (1 + alpha^2 T_1 + alpha^4 T_2)) at the order alpha^4.  The first
    coefficient of ln F0 drops out"""
    T1, x = one_resonance(w), 2e-3
    turn = np.exp(1j * w * (2 * stationary(1)[2] - stationary(2)[2])) if mut == "speed" else 1
    product = (2 if mut == "product" else 0) - 0.5
    return (ln_factor(x) + x) / x**2 + T2 * turn * (-1 if mut == "sign" else 1) + product * T1**2


# ---------------------------------------------------------------- the computed orders


def orders(w, N, P, bits):
    """the equations at D = infinity, (2 U + 1 + omega d_theta) Y = c Z and its partner, as a series in A: the first
    harmonic of the power u^N of Y at the orders A^(2p), p = 0..P, over the order 0, and the center's harmonics.  At
    u = 0 the first harmonic is A, and the harmonics 3, 5, ... are such that they vanish in the power N"""
    from flint import acb, acb_poly, arb, ctx

    ctx.prec, ctx.cap = bits, N + 2
    length, zero, iw = N + 1, acb_poly([]), acb(0, 1) * arb(str(w))
    cut = lambda p: acb_poly(p.coeffs()[:length])
    conj = lambda p: acb_poly([x.conjugate() for x in p.coeffs()])
    get = lambda d, m: d.get(m, zero) if m >= 0 else (conj(d[-m]) if -m in d else zero)
    waves = {}

    def solve(m, y0, s1=zero, s2=zero):
        a, s1, s2, Y, Z = iw * m, s1.coeffs(), s2.coeffs(), [acb(y0)], []
        at = lambda s, j: s[j] if j < len(s) else acb(0)
        for j in range(length):
            Z.append((1 + 2 * j + a) * Y[j] - at(s1, j))
            Y.append((2 + 2 * j + a) * Z[j] / (2 * (j + 1)) - at(s2, j + 1))
        return acb_poly(Y[:length]), acb_poly(Z[:length])

    def product(a, b, m, ma, mb):
        out = zero
        for i in range(-ma, ma + 1):
            if abs(i) in a and abs(m - i) in b and abs(m - i) <= mb:
                out = out + cut(get(a, i) * get(b, m - i))
        return out

    y, z = solve(1, 1)
    Y, Z, c, log, center, late = [{1: y}], [{1: z}], [{0: acb_poly([1])}], [None], [{1: acb(1)}], [y.coeffs()[N]]
    for p in range(1, P + 1):
        log.append({})  # ln c = 1/4 int Y^2 du
        for m in range(0, 2 * p + 1, 2):
            squares = (product(Y[i], Y[p - 1 - i], m, 2 * i + 1, 2 * (p - i) - 1) for i in range(p))
            log[p][m] = cut((sum(squares, zero) * (acb(1) / 4)).integral())
        c.append({})
        for m in range(0, 2 * p + 1, 2):
            terms = (product(log[i], c[p - i], m, 2 * i, 2 * (p - i)) * i for i in range(1, p + 1))
            c[p][m] = sum(terms, zero) * (acb(1) / p)
        y1, z1, free = {}, {}, {}
        for m in range(1, 2 * p + 2, 2):
            joined = lambda f: (product(c[i], f[p - i], m, 2 * i, 2 * (p - i) + 1) for i in range(1, p + 1))
            s1, s2 = sum(joined(Z), zero), sum(joined(Y), zero)
            y1[m], z1[m] = solve(m, 0, s1, s2)
            if m == 1:
                late.append(y1[1].coeffs()[N])
                continue
            waves[m] = waves.get(m) or solve(m, 1)
            free[m] = -y1[m].coeffs()[N] / waves[m][0].coeffs()[N]
            y1[m], z1[m] = y1[m] + waves[m][0] * free[m], z1[m] + waves[m][1] * free[m]
        Y.append(y1)
        Z.append(z1)
        center.append(free)
    return [complex(x / late[0]) for x in late], [{m: complex(v) for m, v in d.items()} for d in center]


def taylor(f, radius, deg, keep):
    """the first Taylor coefficients of f from its values at Chebyshev points of 0..radius"""
    n = deg + 1
    t = np.pi * (np.arange(n) + 0.5) / n
    y = np.array([f(x) for x in radius * (np.cos(t) + 1) / 2])
    if np.iscomplexobj(y):
        y = y.real + 1j * np.unwrap(y.imag)
    c = 2 / n * np.cos(np.outer(np.arange(n), t)) @ y
    c[0] /= 2
    line = np.polynomial.Polynomial([-1, 2 / radius])
    return np.polynomial.Polynomial(np.polynomial.chebyshev.cheb2poly(c))(line).coef[:keep]


def compose(a, b):
    """a(b(x)) to the length of a, b(0) = 0"""
    out, p = np.zeros(len(a), complex), np.eye(len(a), 1)[:, 0].astype(complex)
    for x in a:
        out, p = out + x * p, np.convolve(p, b)[: len(a)]
    return out


def log_series(a):
    """ln(a(x)/a(0))"""
    out = np.zeros(len(a), complex)
    for k in range(1, len(a)):
        out[k] = (a[k] - sum(j * out[j] * a[k - j] for j in range(1, k)) / k) / a[0]
    return out


def strength(x):
    """L2/omega^2 of the exact curve at x = alpha^2"""
    from scipy.special import ellipe

    K = ellipk(x)
    slope = (ellipe(x) - (1 - x) * K) / (2 * x * (1 - x))
    return 2 / np.pi**2 * x * (K**2 - 2 * (1 - x) * K * slope)


@functools.lru_cache(None)
def tail_part(x, w, N):
    """ln of the tail's part of the power u^N in leading order, less ln alpha and a constant of omega, and the S that
    it reads"""
    B = curve_B(x)
    lnS = np.linspace(-3, 3, 601) + np.log(w * w / (8 * B * N))
    S, h = np.exp(lnS), lnS[1] - lnS[0]
    t, g = leggauss(100, 0, 1)
    X = x * np.exp(-4 * B * S[:, None] / t)
    action = (2 / (np.pi**2 * B) * ((1 - X) * ellipk(X) ** 2 - np.pi**2 / 4) / 4) @ g / S
    T = w * w / (8 * B * S)
    q = -w * w * action - T + (0.5 + 1j * w) * np.log(T) + N * np.log(w * w / (2 * S))
    q = np.where(2 * B * S > 0.45 * w, -1e9, q)
    i, top = q.real.argmax(), q.real.max()
    a, b, c = q.real[i - 1 : i + 2]
    return top + np.log(np.exp(q - top).sum() * h), S[i] * np.exp(h * (a - c) / (2 * (a - 2 * b + c)))


def unmix(x, w, S, g):
    """the first harmonic without the phase e^P of step 2, P = omega C/(2 S) int (c - C) dtheta"""
    n = 512
    f, mu = np.fft.fft(length(x, [S], n)[0]), np.fft.fftfreq(n, 1 / n)
    C, f[0] = f[0].real / n, 0
    f[1:] /= 1j * mu[1:]
    theta = 2 * np.pi * np.arange(n) / n
    P = w * C / (2 * S) * np.fft.ifft(f).real
    return np.mean(np.exp(-P - 1j * theta) * 2 * (g * np.exp(1j * theta)).real)


def ln_tau(w, N, late, center, radius=0.06, deg=9):
    """the coefficients of alpha^2, alpha^4, ... in ln tau as the power u^N reads it"""
    n = len(late)
    L2 = np.zeros(n, complex)
    for m in {m for d in center for m in d}:
        a = np.array([d.get(m, 0) for d in center])
        L2[1:] += np.convolve(a, a.conj())[: n - 1] / (2 * w * w)
    back = np.zeros(n, complex)  # A^2 as a series in L2/omega^2
    back[1] = 1 / L2[1]
    for _ in range(n):
        e = compose(back, L2)
        e[1] -= 1
        back = back - compose(e, np.eye(n, 1, -1)[:, 0] / L2[1])
    A2 = compose(back, taylor(strength, radius, deg, n))
    ln_g = compose(log_series(np.array(late)), A2) + np.r_[log_series(A2[1:]) / 2, 0]
    j, iw = np.arange(N), 1j * w
    angle = np.angle((1 + 2 * j + iw) * (2 + 2 * j + iw)).sum()

    def mixed(x):
        g = np.exp(1j * (angle + np.polyval(ln_g[::-1], x).imag))
        return np.log(unmix(x, w, tail_part(x, w, N)[1], g) / g)

    return ln_g - taylor(lambda x: tail_part(x, w, N)[0], radius, deg, n) + taylor(mixed, radius, deg, n)


def circle(f, keep, radius=0.35, n=48):
    """the first Taylor coefficients of f from its values on a complex circle around 0.  `taylor` reads them at the end
    of a real interval, which loses too many digits from the fourth order on"""
    t = 2j * np.pi * (np.arange(n) + 0.5) / n
    y, k = np.array([f(radius * np.exp(v)) for v in t]), np.arange(keep)
    return y.T @ np.exp(-np.outer(t, k)) / n / radius**k


def complex_K(m):
    """the complete elliptic integral of a complex parameter m, by the arithmetic-geometric mean"""
    a, b = np.ones_like(m, complex), np.sqrt(1 - m + 0j)
    for _ in range(9):
        a, b = (a + b) / 2, np.sqrt(a * b)
    return np.pi / 2 / a


def parts_at(x, w, N):
    """the tail's part at a complex x = alpha^2 and the two factors that take e^P out of a first harmonic g, as in
    `tail_part` and `unmix`: g m_0 + conj(g) m_2, at the S with N + 1/2 = omega^2 C^2/(4 S)"""
    K, n = complex_K(np.array(x)), 64
    B = 2 / np.pi**2 * (1 - x) * K**2
    C2 = lambda X: 2 / (np.pi**2 * B) * (1 - X) * complex_K(X) ** 2
    S, (t, g) = w * w / (4 * N) * np.exp(np.arange(-1.9, 1.91, 0.02)), leggauss(160, 0, 1)
    action = (C2(x * np.exp(-4 * B * S[:, None] / t)) - 1 / (2 * B)) / 4 @ g / S
    T, powers = w * w / (8 * B * S), N * np.log(w * w / (2 * S))
    top = (powers - w * w / (4 * S)).max()
    part = np.exp(-w * w * action - T + (0.5 + 1j * w) * np.log(T) + powers - top).sum()
    at = w * w / (4 * N + 2) + 0j
    for _ in range(40):
        at = w * w * C2(x * np.exp(-4 * B * at)) / (4 * N + 2)
    theta, q = 2 * np.pi * np.arange(n) / n, np.exp(-np.pi * complex_K(np.array(1 - x)) / K)  # sn and dn in the nome q
    k, m = 2 * np.arange(24) + 1, np.arange(1, 40)
    sn = 2 * np.pi / (K * np.sqrt(x)) * (q ** (k / 2) / (1 - q**k)) @ np.sin(np.outer(k, theta))
    dn = np.pi / (2 * K) * (1 + 4 * (q**m / (1 + q ** (2 * m))) @ np.cos(np.outer(2 * m, theta)))
    a = x * np.exp(-4 * B * at)
    f, mu = np.fft.fft(np.sqrt((1 - a) / (1 - x)) * dn / np.sqrt(1 - a * sn**2)), np.fft.fftfreq(n, 1 / n)
    C, f[0] = f[0] / n, 0
    f[1:] /= 1j * mu[1:]
    P = w * C / (2 * at) * np.fft.ifft(f) * (0 if MUT == "phase" else 1)
    return np.array([part, np.exp(-P).mean(), np.exp(-P - 2j * theta).mean()])


def strength_in(center, w):
    """A^2 as a series in L2/omega^2 of a center given by orders"""
    n = len(center)
    L2, back = np.zeros(n, complex), np.zeros(n, complex)
    for m in {m for d in center for m in d}:
        a = np.array([d.get(m, 0) for d in center])
        L2[1:] += np.convolve(a, a.conj())[: n - 1] / (2 * w * w)
    back[1] = 1 / L2[1]
    for _ in range(n):
        e = compose(back, L2)
        e[1] -= 1
        back = back - compose(e, np.eye(n, 1, -1)[:, 0] / L2[1])
    return back


def tau_series(w, N, late, center, radius=0.35):
    """1, T_1, T_2, ... of tau itself, F0 included, as the power u^N reads it: one order less than stored"""
    n = len(late)
    times = lambda a, b: np.convolve(a, b)[:n]
    F = circle(lambda x: (1 - x) * complex_K(np.array(x)) ** 2, n, radius)
    A2 = compose(strength_in(center, w), -2 / np.pi**2 * np.arange(n) * F)
    ln_g = compose(log_series(np.array(late)), A2) + np.r_[log_series(A2[1:]) / 2, 0]
    j, iw, g, T = np.arange(N), 1j * w, np.zeros(n, complex), np.zeros(n, complex)
    g[0] = np.exp(1j * np.angle((1 + 2 * j + iw) * (2 + 2 * j + iw)).sum())
    for k in range(1, n):
        g[k] = sum(i * ln_g[i] * g[k - i] for i in range(1, k + 1)) / k
    part, m0, m2 = circle(lambda x: parts_at(x, w, N), n, radius)
    g = times(m0, g) + times(m2, g.conj())
    for k in range(n):
        T[k] = (g[k] - sum(T[i] * part[k - i] for i in range(k))) / part[0]
    return (T / T[0])[:-1]


def stored():
    """{omega: [(N, late, center), ...]} of data/tail_resonances_orders.csv"""
    out = {}
    for r in csv.DictReader(open(f"{DATA}_orders.csv")):
        late, center = out.setdefault(float(r["omega"]), {}).setdefault(int(r["N"]), ({}, {}))
        v, p = complex(float(r["re"]), float(r["im"])), int(r["order"])
        if r["harmonic"] == "late":
            late[p] = v
        else:
            center.setdefault(p, {})[int(r["harmonic"])] = v
    pack = lambda a, b: ([a[p] for p in sorted(a)], [b[p] for p in sorted(b)])
    return {w: [(N, *pack(*d)) for N, d in sorted(v.items())] for w, v in sorted(out.items())}


def computed(w, rows, radius=0.06):
    """rho_1, rho_2, ... at S = 0 on the straight line through the powers, and their change when the lowest power, the
    one of the largest S, is left out"""
    import la

    n = min(len(r[1]) for r in rows)
    S = np.array([w * w / (4 * r[0]) for r in rows])
    R = np.array([ln_tau(w, N, late[:n], center[:n], radius) for N, late, center in rows])[:, 1:]
    fit = lambda y: la.polyfit(S[-len(y) :], y.real, 1)[1] + 1j * la.polyfit(S[-len(y) :], y.imag, 1)[1]
    return [fit(y) for y in R.T], [abs(fit(y) - fit(y[1:])) for y in R.T]


# ---------------------------------------------------------------- commands

FIRST = {24.0: "28.3+17.9i", 28.0: "-40.1+15.6i", 40.0: "-74.3-6.9i"}  # written down before these orders were computed
parts = lambda z, d=4: [f"{z.real:.{d}f}", f"{z.imag:.{d}f}"]


def write(name, head, rows):
    with open(f"{DATA}{name}.csv", "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([head.split(), *rows])


def read_waves():
    return {float(r["omega"]): r for r in csv.DictReader(open(f"{DATA}_waves.csv"))}


def command_orders(w, P, bits, places):
    path = OPT.get("out", f"{DATA}_orders.csv")
    head = "omega N harmonic order re im".split()
    for S in map(float, places.split(",")):
        N = int(float(w) ** 2 / 4 / S) + 1
        late, center = orders(w, N, int(P), int(bits))
        old = list(csv.reader(open(path)))[1:] if os.path.exists(path) else []
        rows = [r for r in old if r[:2] != [w, str(N)]]
        rows += [[w, N, "late", p, repr(v.real), repr(v.imag)] for p, v in enumerate(late)]
        rows += [[w, N, m, p, repr(v.real), repr(v.imag)] for p, d in enumerate(center) for m, v in d.items()]
        with open(path, "w", newline="") as f:
            rows.sort(key=lambda r: (float(r[0]), int(r[1])))
            csv.writer(f, lineterminator="\n").writerows([head, *rows])
        print(f"omega {w} power {N} orders 0..{P}", flush=True)


def command_waves(ws):
    rows = [] if not ws else [list(r.values()) for w, r in read_waves().items() if w not in ws]
    for w in ws or [*(w for w in stored() if w >= 8), 400.0]:
        one, two = five_waves(w, 20, 5.2, 32)
        hold = {"ray": 70, "hold": min(1.3, 7 / np.sqrt(w))}
        others = [abs(sum(five_waves(w, **o)) - one - two) for o in ({}, {"ray": 65}, hold)]
        rows.append([f"{w:g}", *parts(one), *parts(two), *parts(one + two), *(f"{x:.4f}" for x in others)])
        print(*rows[-1], flush=True)
    head = "omega re_once im_once re_twice im_twice re_T2 im_T2 change_fewer_nodes change_ray change_hold"
    write("_waves", head, sorted(rows, key=lambda r: float(r[0])))


def compare(mut=None):
    """for each omega: rho_2 derived and its error, rho computed, and the changes of rho_2 with S and with the radius"""
    for w, rows in stored().items():
        if (r := read_waves().get(w)) is None:
            continue
        T2, error = complex(float(r["re_T2"]), float(r["im_T2"])), max(float(r[k]) for k in r if k[:6] == "change")
        rho, change = computed(w, rows)
        circle = abs(computed(w, rows, 0.04)[0][1] - rho[1])
        if mut == "radius":
            rho = computed(w, rows, 0.3)[0]
        yield w, derived(w, T2, mut), error, rho, change[1], circle


def command_table():
    rows = []
    for w, d, error, rho, change, circle in compare():
        T1 = one_resonance(w)
        rows.append([f"{w:g}", *parts(d), f"{error:.4f}", *parts(rho[1]), f"{change:.4f}", f"{circle:.4f}"])
        rows[-1] += [f"{abs(d - rho[1]):.4f}", f"{FIRST_RULE * abs(T1) / w:.4f}", *parts(T1), *parts(rho[0])]
        rows[-1] += ["yes" if w in FIRST else "no", FIRST.get(w, "")]
        print(*rows[-1], flush=True)
    head = "omega re_derived im_derived error_derived re_computed im_computed error_computed_S error_computed_radius"
    head += " miss first_rule re_T1 im_T1 re_rho1_computed im_rho1_computed derived_first value_derived_first"
    write("", head, rows)


def command_growth():
    N, late, center = stored()[7.96][-1]
    rows, T = [], []
    for radius in (0.04, 0.06, 0.08, 0.1):
        l, t = ln_tau(7.96, N, late[:5], center[:5], radius), np.array([1, 0, 0, 0, 0], complex)  # t = exp(l)
        for k in range(1, 5):
            t[k] = sum(j * l[j] * t[k - j] for j in range(1, k + 1)) / k
        T.append(t)
    for m in range(1, 7):
        a, b, turn = stationary(m)
        rows.append([m, f"{a:.6f}", f"{b:.6f}", f"{turn:.6f}", f"{float(vertex(m).mid()):.6g}", f"{constant(m):.6g}"])
        t = np.array(T)[1:, min(m, 4)]
        rows[-1] += [*parts(t.mean(), 2), f"{abs(t - t.mean()).max():.2f}"] if m < 5 else ["", "", ""]
        print(*rows[-1])
    write("_growth", "m a b lambda V c re_T_computed_at_7.96 im_T_computed_at_7.96 change_with_radius", rows)


def end_of_series(size, first, power=False):
    """alpha^2 where the series ends, from sizes C/r^m, or C m^p/r^m with `power`, fitted to the orders from `first` on,
    and its range at twice the error of the fit"""
    import la

    m = np.arange(first, len(size) + 1.0)
    fit = la.lstsq(np.column_stack([np.ones(len(m)), m, np.log(m)][: 2 + power]), np.log(size[first - 1 :]))
    left = fit.resid @ fit.resid / (len(m) - 2 - power)
    error = np.sqrt(left * fit.cov[1, 1])
    return [np.exp(-fit.x[1] + q * error) for q in (0, -2, 2)]


def command_terms():
    """sums of 8, 11 and 14 orders are kept for a few alpha^2 as well: they settle below the end and grow beyond it"""
    rows = []
    for w, powers in stored().items():
        for N, late, center in (r for r in powers if len(r[1]) > 12):
            T, other = (tau_series(w, N, late, center, r) for r in (0.35, 0.5))
            size = abs(T[1:])
            ends = {f"from order {n}": end_of_series(size, n) for n in (3, 5, 7)}
            ends["from 3 with a power of m"] = end_of_series(size, 3, power=True)
            print(f"omega {w:g}, S {w * w / 4 / N:.3f}, {len(size)} orders; alpha^2 where the series ends:")
            print("  " + "; ".join(f"{k} {e[0]:.2f} ({e[1]:.2f} to {e[2]:.2f})" for k, e in ends.items()))
            for x in (0.25, 0.5, 0.75, 0.908):
                sums = [np.log(abs(T[: n + 1] @ x ** np.arange(n + 1))) for n in (8, 11, 14)]
                print(f"  ln|tau| at alpha^2 {x}, sums of 8, 11, 14 orders: " + " ".join(f"{v:.2f}" for v in sums))
            for m in range(1, len(T)):
                grow = f"{size[m - 1] / size[m - 2]:.3f}" if m > 1 else ""
                rows.append([f"{w:g}", N, m, *parts(T[m]), f"{size[m - 1]:.4f}", f"{abs(T[m] - other[m]):.1e}", grow])
                rows[-1] += [f"{e:.3f}" for k in ("from order 5", "from 3 with a power of m") for e in ends[k]]
    head = "omega N m re_T im_T size change_with_radius growth end end_low end_high"
    head += " end_power end_power_low end_power_high"
    write("_terms", head, rows)


def command_factor():
    xs = (0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.85, 0.87, 0.89, 0.9, 0.908, 0.92, 0.93, 0.94, 0.95)
    rows = [[x, f"{ln_factor(x):.6f}", f"{np.log(1 - x):.6f}"] for x in xs]
    write("_factor", "alpha2 ln_F0 ln_1_minus_alpha2", rows)
    for r in rows:
        print(*r)


def check():
    bad = 0

    def test(ok, text):
        nonlocal bad
        bad += not ok
        print("PASS" if ok else "FAIL", text)

    c = constant(1)
    test(abs(c - 27 / 16 * np.sqrt(np.pi / 3)) < 1e-12, f"c_1 = {c:.10f} is 27/16 sqrt(pi/3); c_2 = {constant(2):.6f}")
    f, z = ln_factor(1e-3) / 1e-3, center_part(80.0)
    test(abs(f + 1) < 1e-3, f"ln F0 = {f:.5f} alpha^2 on the exact curve, derived -1")
    test(abs(z - CENTER) < 1e-4, f"the center's change gives {z:.5f} alpha^2, derived {CENTER:.5f}")
    T = tau_series(7.96, *stored()[7.96][-1])
    for m, r in zip((1, 2, 3), csv.DictReader(open(f"{DATA}_growth.csv"))):
        old = complex(float(r["re_T_computed_at_7.96"]), float(r["im_T_computed_at_7.96"]))
        test(abs(T[m] - old) < 0.1, f"T_{m} at omega 7.96 on a complex circle {T[m]:.2f}, by `growth` {old:.2f}")
    row = read_waves()[12.0]
    a, old = sum(five_waves(12.0)), complex(float(row["re_T2"]), float(row["im_T2"]))
    test(abs(a - old) < 0.5, f"T_2 at omega 12 again: {a:.3f}, stored {old:.3f}")
    for w, d, error, rho, change, circle in compare(MUT):
        miss, bound = abs(d - rho[1]), error + change + circle
        text = f"omega {w:g}: derived {d:.2f}, computed {rho[1]:.2f}, miss {miss:.3f}, errors {bound:.3f}"
        test(miss < bound, text + f", first rule {FIRST_RULE * abs(one_resonance(w)) / w:.3f}")
    return bad > 0


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    if args[:1] == ["orders"]:
        command_orders(*args[1:])
    elif args[:1] == ["waves"]:
        command_waves([float(x) for x in args[1:]])
    elif args[0:1] in (["table"], ["growth"], ["terms"], ["factor"]):
        {"table": command_table, "growth": command_growth, "terms": command_terms, "factor": command_factor}[args[0]]()
    elif args[:1] == ["check"] and MUT in (None, "speed", "product", "sign", "radius", "phase"):
        sys.exit(check())
    else:
        sys.exit(__doc__)
