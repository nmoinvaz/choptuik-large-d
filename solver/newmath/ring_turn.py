#!/usr/bin/env python3
"""ring_turn.py: the boost omega of the curve K = 0 and the parts of it, from the metric tables of flow_rings.py (#1335; notes/RING_TURN.md)

Light sees the two-dimensional metric h = ds^2 / r^2 of the (u, r) plane. In the variables of the flow (s = -ln R, R the radius of the past light cone,
x = ln X, X = r / R) it is

    h = 4 A / X^2 ds^2 - 4 B / X ds dx,   A = G (X g1 - gb) / g1^2,   B = G / g1,

G, gb and g1 being the functions of flow_rings.py. K is its curvature (J'' = K J along a timelike geodesic; K = -1 at the center) and omega of a closed
timelike curve is minus the integral of its proper acceleration, counted outward, over its proper time: zero on a light ring.

    ring_turn.py selftest [--mutate=sign|null]           the readers on Minkowski space (K = -1, a static observer has a = -1), and Gauss-Bonnet on a table
    ring_turn.py omega TABLE.npz ... [--csv=FILE]        K = 0 curve, its omega and second-order estimate, each table by each margin
    ring_turn.py est --raw2=DIR --sol=4|5|6              the fixed table lists of solutions 4, 5 and 6 -> ring_turn_est_s4.csv, ring_turn_est_s5.csv,
                                                         ring_turn_est_s6.csv (--csv=FILE for the name; the three are written by
                                                         est --raw2=<raw2 clone> --sol=N --csv=ring_turn_est_sN.csv)
    ring_turn.py parts --raw2=DIR --track=DIR            omega and its second-order cost in the four parts of the half period of solutions 4,
                                                         5 and 6 at their ends -> ring_turn_parts.csv (--csv=ring_turn_parts.csv; the tracks
                                                         are those of `flow_period track`, in the raw folder I1335-ringturn-dh170/track)
    ring_turn.py check [--raw2=DIR --track=DIR] [--mutate=sign|planted|rate]   the verdicts of the note from the CSVs above
    ring_turn.py plot [--check] [--mutate=drop]          ring_turn.svg from the CSVs above

Float64 only; no np.longdouble. Needs numpy, scipy and sympy. Every command exits 1 when a check fails, and each --mutate= must exit 1."""
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.interpolate import make_interp_spline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
MUT = KW.get("mutate", "")

JETS = [f"{f}_{i}{j}" for f in ("G", "b") for i in range(3) for j in range(3 - i)] + ["g_0", "g_1", "g_2"]
_SYM = {}


def symbols():
    """Generic 2D metric [[p, q], [q, 0]] in (s, x): K and the Christoffel symbols from the jets of p and q (P_ij = d^i/ds^i d^j/dx^j p), and
    p, q with their jets from the jets of G, gb, g1 and X (sympy differentiation only, once)"""
    if _SYM:
        return _SYM
    import sympy as sp
    s, x = sp.symbols("s x")
    p, q = sp.Function("p")(s, x), sp.Function("q")(s, x)
    g = sp.Matrix([[p, q], [q, 0]])
    gi = g.inv()
    co = (s, x)
    Gam = [[[sum(gi[b, d] * (sp.diff(g[d, a], co[c]) + sp.diff(g[d, c], co[a]) - sp.diff(g[a, c], co[d])) for d in range(2)) / 2 for c in range(2)]
            for a in range(2)] for b in range(2)]
    Ric = sp.Matrix(2, 2, lambda a, c: sum(sp.diff(Gam[b][a][c], co[b]) - sp.diff(Gam[b][a][b], co[c]) +
                                           sum(Gam[b][b][d] * Gam[d][a][c] - Gam[b][c][d] * Gam[d][a][b] for d in range(2)) for b in range(2)))
    Rs = sum(gi[a, c] * Ric[a, c] for a in range(2) for c in range(2))
    PQ = {(nm, i, j): sp.Symbol(f"{nm}_{i}{j}") for nm in "PQ" for i in range(3) for j in range(3 - i)}

    def sub(e):
        e = sp.sympify(e)
        m = {}
        for d in e.atoms(sp.Derivative):
            cnt = dict(d.variable_count)
            m[d] = PQ[("P" if d.expr == p else "Q", int(cnt.get(s, 0)), int(cnt.get(x, 0)))]
        e = e.xreplace(m)
        return e.xreplace({p: PQ[("P", 0, 0)], q: PQ[("Q", 0, 0)]})
    psyms = [PQ[(n, i, j)] for n in "PQ" for i in range(3) for j in range(3 - i)]
    _SYM["K"] = sp.lambdify(psyms, sub(Rs / 2), "numpy")
    _SYM["Gam"] = sp.lambdify(psyms, [sub(Gam[b][a][c]) for b in range(2) for a in range(2) for c in range(2)], "numpy")
    J = {n: sp.Symbol(n) for n in JETS}
    X0, e = sp.symbols("X0 e")

    def jet(f):
        return sum(J[f"{f}_{i}{j}"] * s**i * e**j / (sp.factorial(i) * sp.factorial(j)) for i in range(3) for j in range(3 - i))
    Gt, bt = jet("G"), jet("b")
    g1 = J["g_0"] + J["g_1"] * s + J["g_2"] * s**2 / 2
    X = X0 * sp.exp(e)
    pe = 4 * Gt * (X * g1 - bt) / (g1**2 * X**2)
    qe = -2 * Gt / g1 / X
    out = [sp.diff(f, *([s] * i + [e] * j)).subs({s: 0, e: 0}) if i + j else f.subs({s: 0, e: 0}) for f in (pe, qe) for i in range(3) for j in range(3 - i)]
    _SYM["pq"] = sp.lambdify([J[n] for n in JETS] + [X0], out, "numpy")
    return _SYM


def pq(jets, X):
    """the jets (P_00, P_10, P_01, P_20, P_11, P_02, Q_...) of the metric at the points"""
    v = _SYM["pq"](*[jets[n] for n in JETS], X) if _SYM else symbols()["pq"](*[jets[n] for n in JETS], X)
    return [np.broadcast_to(np.asarray(z, float), np.shape(X)) for z in v]


def curvature(jets, X):
    P = pq(jets, X)
    return np.asarray(_SYM["K"](*P), float)


def christoffel(jets, X):
    P = pq(jets, X)
    return np.array([np.broadcast_to(np.asarray(z, float), np.shape(X)) for z in _SYM["Gam"](*P)]).reshape(2, 2, 2, *np.shape(X))


class Table:
    """G, gb, g1 of a table of flow_rings.py with their derivatives in s and x = ln X, at points or on a grid"""

    def __init__(self, path, nc=None):
        z = np.load(path)
        self.D, self.h = float(z["D"]), float(z["h"])
        self.nc = z["cG"].shape[1] if nc is None else nc
        self.w0 = float(z["w0"]) if "w0" in z else -7.5
        s = z["s"]
        ext = np.r_[s - self.h, s, s + self.h]
        a = np.tile(np.c_[z["cG"][:, :self.nc], z["cb"][:, :self.nc], z["g1"]], (3, 1))
        self.spl = [make_interp_spline(ext, a, k=5, axis=0)]
        self.spl += [self.spl[0].derivative(1), self.spl[0].derivative(2)]
        self.kappa = 2 / (0 - self.w0)

    def jets(self, s, w, grid=False):
        """the jets at the points (s_i, w_i), or on the grid s x w"""
        s, w = np.asarray(s, float), np.asarray(w, float)
        z = np.clip(2 * (w - self.w0) / (0 - self.w0) - 1, -1, 1)
        nc, out = self.nc, {}
        T = np.cos(np.outer(np.arccos(z), np.arange(nc)))
        for i in range(3):
            c = self.spl[i](s % self.h + self.h)
            for f, blk in (("G", c[:, :nc]), ("b", c[:, nc:2 * nc])):
                d = blk
                for j in range(3 - i):
                    if j:
                        d = C.chebder(d, 1, scl=self.kappa, axis=1)
                    Tj = T[:, :d.shape[1]]
                    out[f"{f}_{i}{j}"] = d @ Tj.T if grid else np.einsum("ik,ik->i", d, Tj)
            out[f"g_{i}"] = c[:, 2 * nc] if not grid else c[:, 2 * nc][:, None] * np.ones((1, len(w)))
        if grid:
            for n in JETS:
                if n.startswith("g_"):
                    continue
        return out

    def K(self, s, w, grid=False):
        j = self.jets(s, w, grid)
        X = np.exp(w)[None, :] if grid else np.exp(w)
        return curvature(j, X * np.ones_like(j["G_00"]))


# ---------------------------------------------------------------------------------------------- a curve
def acceleration(M, s, x, dx, ddx):
    """outward proper acceleration alpha and proper-time element N ds of the curve x(s) at the points s (dx, ddx its derivatives in s), and
    the largest |g(a, t)| / (|alpha| N) as a check that a is normal to the curve"""
    j = M.jets(s, x)
    X = np.exp(x)
    P = pq(j, X)
    gss, gsx = P[0], P[6]
    dgss_s, dgss_x, dgsx_s, dgsx_x = P[3], P[1], P[9], P[7]
    Gam = christoffel(j, X)
    t = np.array([np.ones_like(x), dx])
    N2 = -(gss + 2 * gsx * dx)
    dN2 = -(dgss_s + dx * dgss_x + 2 * (dgsx_s + dx * dgsx_x) * dx + 2 * gsx * ddx)
    N = np.sqrt(N2)
    Nd = dN2 / (2 * N)
    a = (np.array([np.zeros_like(x), ddx]) + np.einsum("bacx,ax,cx->bx", Gam, t, t)) / N2 - t * Nd / N**3
    c = -gsx / (gss + gsx * dx)
    nx = 1 / np.sqrt(np.abs(2 * gsx * c + gss * c * c))
    n = np.array([c * nx, nx])
    alpha = a[1] / nx
    gat = gss * a[0] * t[0] + gsx * (a[0] * t[1] + a[1] * t[0])
    return alpha, N, np.abs(gat) / (np.abs(alpha) * N + 1e-300)


def omega_x(M, x, n=2048):
    """omega of the curve X = e^x over one half period: minus the integral of alpha dtau, and the worst normality check"""
    s = (np.arange(n) + 0.5) * M.h / n
    z = np.zeros(n)
    alpha, N, chk = acceleration(M, s, z + x, z, z)
    return -float(np.sum(alpha * N)) * M.h / n, float(np.max(chk))


def area_K(M, x1, x2, n=1024, m=48):
    """the integral of K dA over the strip x1 < x < x2 of one half period"""
    s = (np.arange(n) + 0.5) * M.h / n
    gx, gw = np.polynomial.legendre.leggauss(m)
    xs = 0.5 * (x2 - x1) * gx + 0.5 * (x2 + x1)
    S, XX = np.meshgrid(s, xs, indexing="ij")
    j = M.jets(S.ravel(), XX.ravel())
    X = np.exp(XX.ravel())
    K = curvature(j, X)
    dA = np.abs(pq(j, X)[6])
    return float(np.sum((K * dA).reshape(n, m) * gw) * 0.5 * (x2 - x1) * M.h / n)


def planted(amp=0.2, nc=12, S=400, h=3.0, w0=-7.5):
    """a smooth periodic Table: G, gb, g1 of Minkowski space plus a planted periodic, x-dependent deformation"""
    T = Table.__new__(Table)
    T.D, T.h, T.nc, T.w0 = 3.0, h, nc, w0
    s = (np.arange(S) + 0.5) * h / S
    cG = np.zeros((S, nc))
    cb = np.zeros((S, nc))
    cG[:, 0] = 1 + amp * np.cos(2 * np.pi * s / h)
    cG[:, 1] = 0.3 * amp * np.sin(2 * np.pi * s / h)
    cb[:, 0] = 1 + 0.5 * amp * np.sin(2 * np.pi * s / h)
    cb[:, 1] = 0.2 * amp * np.cos(4 * np.pi * s / h)
    g1 = 1 + 0.4 * amp * np.cos(2 * np.pi * s / h)
    ext = np.r_[s - h, s, s + h]
    a = np.tile(np.c_[cG, cb, g1], (3, 1))
    T.spl = [make_interp_spline(ext, a, k=5, axis=0)]
    T.spl += [T.spl[0].derivative(1), T.spl[0].derivative(2)]
    T.kappa = 2 / (0 - w0)
    return T


def fdiff(v, h):
    """derivative of a periodic sample by Fourier"""
    k = np.fft.fftfreq(len(v), 1 / len(v)) * (2 * np.pi / h)
    return np.fft.ifft(1j * k * np.fft.fft(v)).real


def flat_curve(M, n=256, lo=None, m=500, top=-0.05, kmax=40, which=0):
    """the curve K = 0 where K turns positive going out from the table's lower end, at n even steps of s: x(s), or None. which = 0 is the first
    such place, 1 the second"""
    lo = M.w0 + 0.02 if lo is None else lo
    s = (np.arange(n) + 0.5) * M.h / n
    g = np.linspace(lo, top, m)
    K = M.K(s, g, grid=True)
    if (K[:, 0] >= 0).any():
        return s, None
    first = np.array([np.where((r[:-1] < 0) & (r[1:] >= 0))[0][which:which + 1] for r in K], dtype=object)
    if any(len(f) == 0 for f in first):
        return s, None
    i = np.array([f[0] for f in first])
    a, b = g[i].copy(), g[i + 1].copy()
    for _ in range(60):
        c = 0.5 * (a + b)
        neg = M.K(s, c) < 0
        a, b = np.where(neg, c, a), np.where(neg, b, c)
    f = np.fft.rfft(0.5 * (a + b))
    f[kmax + 1:] = 0
    return s, np.fft.irfft(f, n)


def omega_null(M, s, x, dx):
    """omega of the closed curve x(s) from the null frame d/dx, which is parallel up to a scale: minus the integral of Gamma^x_sx +
    Gamma^x_xx x' ds. It needs no timelike curve."""
    j = M.jets(s, x)
    G = christoffel(j, np.exp(x))
    return -float(np.sum(G[1, 0, 1] + G[1, 1, 1] * dx)) * M.h / len(s)


def on_curve(M, s, x):
    """omega of the closed curve x(s) sampled at even s, whether it is timelike everywhere, alpha, N, the normalised outward normal
    derivative of K and the outward normal"""
    h = M.h
    n = len(s)
    dx = fdiff(x, h)
    ddx = fdiff(dx, h)
    alpha, N, chk = acceleration(M, s, x, dx, ddx)
    tl = bool(np.all(np.isfinite(N)))
    return omega_null(M, s, x, dx), tl, alpha, N, chk, dx, ddx


def normal_slope(M, s, x, dx, e=5e-3):
    """dK/dy along the outward unit normal (y proper length in h) at the points of the curve, by central differences of step e in x and s"""
    j = M.jets(s, x)
    X = np.exp(x)
    P = pq(j, X)
    gss, gsx = P[0], P[6]
    c = -gsx / (gss + gsx * dx)
    nx = 1 / np.sqrt(np.abs(2 * gsx * c + gss * c * c))
    ns = c * nx
    Ks = (M.K(s + e, x) - M.K(s - e, x)) / (2 * e)
    Kx = (M.K(s, x + e) - M.K(s, x - e)) / (2 * e)
    return ns * Ks + nx * Kx


def pieces(M, s, x, e=5e-3):
    """per point of the closed timelike curve x(s): the integrands (per unit s) of omega, -alpha N, and of its second-order change,
    (K y + K_y y^2 / 2) N with y the displacement v + lam of the constant-acceleration curve of least omega, and the proper time element N"""
    h, n = M.h, len(s)
    om, tl, alpha, N, chk, dx, ddx = on_curve(M, s, x)
    ky = normal_slope(M, s, x, dx, e)
    Kc = M.K(s, x)
    ds = N * h / n
    L = ds.sum()
    mean = lambda v: float((v * ds).sum() / L)
    k = np.fft.fftfreq(n, 1 / n) * (2 * np.pi / h)

    def back(v):
        f = np.fft.fft(v * N)
        f = np.where(k == 0, 0, f / np.where(k == 0, 1, 1j * k))
        return np.fft.ifft(f).real
    first = back(-(alpha - mean(alpha)))
    first -= mean(first)
    v = back(first)
    v -= mean(v)
    lam = -(mean(Kc) + mean(ky * v)) / mean(ky)
    y = v + lam
    return dict(omega=om, alpha=alpha, N=N, first=-alpha * N, second=(Kc * y + ky * y * y / 2) * N, y=y, L=L, chk=chk)


def second_order(M, s, x, e=5e-3):
    """omega of the closed timelike curve x(s), its estimate of the least omega of the constant-acceleration curves near it (the second-order
    formula of F1390, with the first-order term K y kept, which is 0 on the curve K = 0), the proper length, alpha, N and the check"""
    om, tl, alpha, N, chk, dx, ddx = on_curve(M, s, x)
    if not tl:
        return om, float("nan"), float("nan"), alpha, N, chk
    p = pieces(M, s, x, e)
    return om, om + float(p["second"].sum()) * M.h / len(s), p["L"], alpha, N, chk


def timelike_hull(M, s, x, margin=0.05, kmax=40):
    """the lowest closed curve on or above x(s) whose slope stays above the null slope by margin: it may not fall faster than light"""
    from scipy.interpolate import RectBivariateSpline
    n, h = len(s), M.h
    ds = h / n
    g = np.linspace(x.min() - 0.3, min(x.max() + 1.5, -0.1), 160)
    j = M.jets(s, g, grid=True)
    lim = 1 - j["b_00"] / (np.exp(g)[None, :] * j["g_0"]) + margin
    ext = np.r_[s - h, s, s + h]
    f = RectBivariateSpline(ext, g, np.tile(lim, (3, 1)), kx=3, ky=3)
    y = x.copy()
    for lap in range(3):
        for i in range(1, 2 * n + 1):
            a, b = (i - 1) % n, i % n
            y[b] = max(x[b], y[a] + float(f(s[a], min(y[a], g[-1]))[0, 0]) * ds)
    c = np.fft.rfft(y)
    c[kmax + 1:] = 0
    return np.fft.irfft(c, n)


def normal_dx(M, s, x, dx):
    """how far the curve x(s) moves in x at a fixed s when it is shifted by proper distance y along its unit normal: y times this"""
    P = pq(M.jets(s, x), np.exp(x))
    gss, gsx = P[0], P[6]
    c = -gsx / (gss + gsx * dx)
    return (1 - c * dx) / np.sqrt(np.abs(2 * gsx * c + gss * c * c))


def strip_area(M, s, x0, y, m=32):
    """the integral of K dA over the strip between the closed curve x0(s) and x0(s) + y(s), on the points s, for any y and any sign of it"""
    gx, gw = np.polynomial.legendre.leggauss(m)
    u = 0.5 * y[:, None] * (gx[None, :] + 1)
    XX = x0[:, None] + u
    S = np.repeat(s, m)
    j = M.jets(S, XX.ravel())
    X = np.exp(XX.ravel())
    f = (curvature(j, X) * np.abs(pq(j, X)[6])).reshape(len(s), m)
    return float(np.sum(f * gw * 0.5 * y[:, None]) * M.h / len(s))


def exact_family(M, s, x0, y0, lams, mus=(1.0,)):
    """omega of the curves shifted along the normal of x0 by the proper distance mu y0 + lam, by omega(C0) plus the area of K between: no expansion in y. Returns omega on the grid (mu, lam)
    and the fraction of points that are not timelike"""
    dx0 = fdiff(x0, M.h)
    om0 = omega_null(M, s, x0, dx0)
    vert = normal_dx(M, s, x0, dx0)
    out = np.zeros((len(mus), len(lams)))
    bad = np.zeros_like(out)
    for i, mu in enumerate(mus):
        for j, lam in enumerate(lams):
            y = (mu * y0 + lam) * vert
            out[i, j] = om0 + strip_area(M, s, x0, y)
            xc = x0 + y
            dx = fdiff(xc, M.h)
            ddx = fdiff(dx, M.h)
            bad[i, j] = float(np.mean(~(acceleration(M, s, xc, dx, ddx)[1] > 0)))
    return out, bad


def rate(trk, h, every=4):
    """the rate of the center's field F = sqrt(2) |p0| T / R against s, from a `flow_period track` file (columns s, p0 = phi_X at the center,
    g1 on the cone, q^2), with T / R = integral over sigma >= 0 of 2 e^-sigma / g1(s + sigma), g1 periodic in s with period h"""
    from scipy.integrate import quad
    from scipy.interpolate import CubicSpline
    a = np.loadtxt(trk)
    s, p0, g1 = a[:, 0], a[:, 1], a[:, 2]
    cs = CubicSpline(np.r_[s, h], np.r_[g1, g1[0]], bc_type="periodic")
    S = s[::every]

    def tr(x):
        f = lambda sig: 2 * np.exp(-sig) / cs((x + sig) % h)
        return sum(quad(f, k * h, (k + 1) * h, limit=200)[0] for k in range(int(40 / h) + 2))
    T = np.array([tr(x) for x in S])
    return S, np.sqrt(2) * np.abs(p0[::every]) * T, T


def phases(S, F):
    """s of the reversal (the least F), the first peak after it, the least after that, the second peak, then the reversal again
    one half period later"""
    n = len(S)
    i0 = int(np.argmin(F))
    G = np.roll(F, -i0)
    Sg = np.roll(S, -i0)
    half = np.arange(n)
    m = int(0.5 * n)
    i1 = int(np.argmax(G[:m]))
    i2 = i1 + int(np.argmin(G[i1:int(0.9 * n)]))
    i3 = i2 + int(np.argmax(G[i2:]))
    return [Sg[0]] + [Sg[i] for i in (i1, i2, i3)], [G[0]] + [G[i] for i in (i1, i2, i3)]


def selftest():
    ok = True
    T = planted(0.0)
    K = T.K(np.array([0.3, 1.1]), np.array([-2.0, -0.5]))
    r = np.max(np.abs(K + 1))
    print(f"flat: max |K + 1| = {r:.2e}")
    ok &= r < 1e-12
    T = planted(0.2)
    x1, x2 = -3.0, -1.0
    w1, c1 = omega_x(T, x1)
    w2, c2 = omega_x(T, x2)
    A = area_K(T, x1, x2)
    sg = -1.0 if MUT == "sign" else 1.0
    d = (w2 - w1) - sg * A
    print(f"planted: omega {w1:.10f} {w2:.10f}, diff {w2 - w1:.10f}, int K dA {A:.10f}, miss {d:.2e}, normality {max(c1, c2):.1e}")
    ok &= abs(d) < 1e-6 and max(c1, c2) < 1e-8
    n = 2048
    sx = (np.arange(n) + 0.5) * T.h / n
    on = omega_null(T, sx, np.zeros(n) + x2, np.zeros(n))
    on *= -1.0 if MUT == "null" else 1.0
    print(f"null frame: omega {on:.10f} against timelike {w2:.10f}")
    ok &= abs(on - w2) < 1e-8
    print("selftest:", "ok" if ok else "FAILED")
    return ok


def omega_rows(paths, margins=None):
    """rows of omega and of the estimate for the K = 0 curve of each table, pushed up to be timelike by each margin"""
    margins = margins or [float(v) for v in KW.get("margins", "0.2,0.3").split(",")]
    rows = []
    for p in paths:
        M = Table(p)
        name = os.path.basename(p)
        sol = int(name.split("_")[0][1:])
        s, x = flat_curve(M)
        if x is None:
            print(name, "no K = 0 curve")
            continue
        base = second_order(M, s, x)
        bad0 = int(np.sum(~np.isfinite(base[4])))
        for mg in margins:
            y = timelike_hull(M, s, x, margin=mg)
            om, est, L, al, N, chk = second_order(M, s, y)
            lo = second_order(M, s, y, e=2e-3)[1]
            hi = second_order(M, s, y, e=1e-2)[1]
            rows.append(dict(solution=sol, D=round(M.D, 6), h=M.h, margin=mg, bad_points=bad0, push=float(np.max(y - x)), omega=om, estimate=est,
                             est_e2=lo, est_e10=hi, length=L, max_alpha=float(np.nanmax(np.abs(al)))))
            print(name, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)
    return rows


BAR = 0.012
ENDS = {4: 3.92746, 5: 3.94036, 6: 3.93628}
F1390_S4 = 3.9346
LISTS = {4: ("I1326-five_low-dh370/met", ["3.8", "3.85", "3.9", "3.93"]),
         5: ("I1326-five_low-dh370/met", ["3.7", "3.78", "3.81", "3.84", "3.87", "3.9", "3.93", "3.9405", "3.99"]),
         6: ("I1326-six_low-dh170/rings", ["3.9", "3.92", "3.93", "3.936", "3.94", "3.96"])}
TRACKS = {4: ("3.93", "s4_3.93.trk"), 5: ("3.9405", "s5_3.9405.trk"), 6: ("3.936", "s6_3.936.trk")}
PART_NAMES = ["reversal to first peak", "first peak to least (the long fall)", "least to second peak", "second peak to reversal"]
BAD = []


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    if not ok:
        BAD.append(text)


def write_csv(path, rows):
    import csv
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: f"{v:.8g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows])
    print(f"{len(rows)} rows into {path}")


def read_csv(name):
    import csv
    with open(os.path.join(HERE, name)) as f:
        return [{k: (v if k == "part" else float(v)) for k, v in r.items()} for r in csv.DictReader(f)]


def table_path(raw2, sol, D):
    d, ds = LISTS[sol]
    return os.path.join(raw2, d, f"s{sol}_{D}_G1.npz")


def part_rows(raw2, track):
    """omega and the second-order cost of the timelike hull of K = 0 in the four parts of the half period, cut at the reversal, the first peak, the least
    and the second peak of the center's rate F (from the track of the same state)"""
    rows = []
    for sol, (D, trk) in TRACKS.items():
        M = Table(table_path(raw2, sol, D))
        h = M.h
        S, F, T = rate(os.path.join(track, trk), h, every=1)
        ph, fv = phases(S, F)
        a = np.loadtxt(os.path.join(track, trk))
        i = np.where(a[:-1, 1] * a[1:, 1] < 0)[0]
        r0 = ph[0]
        off = lambda v: (v - r0) % h
        edges = [0, off(ph[1]), off(ph[2]), off(ph[3]), h]
        s, x = flat_curve(M)
        for mg in (0.2, 0.3):
            y = timelike_hull(M, s, x, margin=mg)
            p = pieces(M, s, y)
            so, w = off(s), h / len(s)
            for j in range(4):
                m = (so >= edges[j]) & (so < edges[j + 1])
                rows.append(dict(solution=sol, D=float(D), margin=mg, part=PART_NAMES[j], s_length=edges[j + 1] - edges[j], tau=float(p["N"][m].sum() * w),
                                 omega_part=float(p["first"][m].sum() * w), second_order=float(p["second"][m].sum() * w),
                                 net=float((p["first"][m].sum() + p["second"][m].sum()) * w), y_max=float(np.abs(p["y"][m]).max())))
            print(sol, mg, "phases", np.round(ph, 3), flush=True)
    return rows


def crossing(rows, sol, margin=0.2, sign=1.0):
    """D where the linear extrapolation of the estimate (omega + sign * second-order term is est itself when sign = 1) through the two tables of
    largest D reaches zero"""
    r = sorted((r for r in rows if r["solution"] == sol and r["margin"] == margin), key=lambda r: r["D"])
    est = lambda q: q["omega"] + sign * (q["estimate"] - q["omega"])
    a, b = r[-2], r[-1]
    ea, eb = est(a), est(b)
    return b["D"] - eb * (b["D"] - a["D"]) / (eb - ea)


def cmd_check():
    if MUT == "rate" and "track" not in KW:
        sys.exit("--mutate=rate changes only what is read with --track=DIR: give it")
    ok = selftest()
    verdict(ok, "selftest")
    sg = -1.0 if MUT == "sign" else 1.0
    est = {k: read_csv(f"ring_turn_est_s{k}.csv") for k in (4, 5, 6)}
    at = lambda sol, D, m=0.2: [r for r in est[sol] if abs(r["D"] - D) < 1e-9 and r["margin"] == m][0]
    E = lambda r: r["omega"] + sg * (r["estimate"] - r["omega"])
    c4 = crossing(est[4], 4, sign=sg)
    verdict(abs(c4 - F1390_S4) < 0.002, f"solution 4: the estimate reaches 0 at D {c4:.5f}, the value of F1390 {F1390_S4} to 0.002")
    verdict(abs(c4 - ENDS[4]) < BAR, f"solution 4: the crossing is {c4 - ENDS[4]:+.5f} from the end, bar {BAR}")
    e4 = E(at(4, 3.93))
    verdict(abs(e4) < 0.02, f"solution 4: the estimate at the table of D 3.93 is {e4:+.4f}, within 0.02 of 0")
    ctrl = E(at(4, 3.9)) if MUT != "planted" else E(at(4, 3.93))
    verdict(abs(ctrl) > 0.02, f"control, a planted D 3.9 for the end of solution 4: the estimate is {ctrl:+.4f}, outside 0.02")
    for sol, D in ((5, 3.9405), (6, 3.936)):
        e = E(at(sol, D))
        allpos = all(E(r) > 0 for r in est[sol] if r["margin"] == 0.2)
        verdict(e > BAR and allpos, f"solution {sol}: the estimate at the end's table (D {D}) is {e:+.4f}, and positive at all {sum(r['margin'] == 0.2 for r in est[sol])} tables")
    parts = read_csv("ring_turn_parts.csv")
    net = lambda sol, j: [r for r in parts if r["solution"] == sol and r["margin"] == 0.2][j]
    netv = lambda sol, j: net(sol, j)["omega_part"] + sg * net(sol, j)["second_order"]
    fall = [netv(k, 1) for k in (4, 5, 6)]
    rest = [sum(netv(k, j) for j in (0, 2, 3)) for k in (4, 5, 6)]
    verdict(fall[0] < fall[1] < fall[2] and fall[1] > 0 and fall[2] > 0.5, f"the long fall: net {fall[0]:+.4f}, {fall[1]:+.4f}, {fall[2]:+.4f} for solutions 4, 5, 6")
    verdict(max(abs(r) for r in rest) < 0.1, f"the other three parts together: {rest[0]:+.4f}, {rest[1]:+.4f}, {rest[2]:+.4f}")
    tot = [sum(netv(k, j) for j in range(4)) for k in (4, 5, 6)]
    verdict(all(abs(t - r["estimate"]) < 2e-2 for t, r in zip(tot, [at(4, 3.93), at(5, 3.9405), at(6, 3.936)])),
            f"the four parts add to the estimate: {tot[0]:+.4f}, {tot[1]:+.4f}, {tot[2]:+.4f}")
    if "track" in KW:
        cr = {int(r["solution"]): r for r in __import__("csv").DictReader(open(os.path.join(HERE, "center_rate.csv")))}[4]
        a = np.loadtxt(os.path.join(KW["track"], "s4_4_G1.trk"))
        S, F, T = rate(os.path.join(KW["track"], "s4_4_G1.trk"), float(cr["half_period"]), every=1)
        ph, fv = phases(S, F)
        f0 = 0.0 if MUT == "rate" else 1.0
        got, want = np.array(fv[1:]) * f0, [float(cr["first_peak"]), float(cr["least_rate"]), float(cr["second_peak"])]
        verdict(np.max(np.abs(got - want)) < 0.02, f"rate at D 4 of solution 4: peak, least, peak {np.round(got, 4).tolist()} against center_rate.csv {want}")
    else:
        print("not checked without --track=DIR: the rate of the center at D 4 against center_rate.csv")


def cmd_est():
    sol = int(KW["sol"])
    d, ds = LISTS[sol]
    rows = omega_rows([table_path(KW["raw2"], sol, D) for D in ds], margins=[0.2, 0.3])
    write_csv(KW["csv"], rows)


def cmd_parts():
    write_csv(KW["csv"], part_rows(KW["raw2"], KW["track"]))


def cmd_plot():
    import data_graphs as G
    import solution_colors
    C, svgfile = solution_colors.ramp([1, 2, 3, 4, 5, 6]), os.path.join(HERE, "ring_turn.svg")
    est = {k: [r for r in read_csv(f"ring_turn_est_s{k}.csv") if r["margin"] == 0.2] for k in (4, 5, 6)}
    parts = [r for r in read_csv("ring_turn_parts.csv") if r["margin"] == 0.2]
    if MUT == "drop":
        est.pop(6)
    if "check" in KW and not MUT:
        text = open(svgfile).read()
    else:
        svg = G.Svg(1000, surface="#ffffff")
        svg.text(16, 32, "The second-order estimate finds the end of solution 4, not those of 5 and 6", size=20, fill=G.INK, weight=700)
        svg.text(16, 54, "Least boost omega of the curves near K = 0 by the second-order formula, against D; it should reach 0 at the end of the last pair of rings.", size=13.5, fill=G.INK)
        top = 108
        svg.text(76, top - 14, "1. The estimate against D", size=16, fill=G.INK, weight=700)
        X, Y = G.axes(svg, 76, top, 880, 260, (3.6, 4.0), (-0.4, 1.3), "D", "estimate of the least omega")
        svg.line(X(3.6), Y(0), X(4.0), Y(0), G.INK_SOFT, 1.5)
        for k, rr in sorted(est.items()):
            rr = sorted(rr, key=lambda r: r["D"])
            for a, b in zip(rr, rr[1:]):
                svg.line(X(a["D"]), Y(a["estimate"]), X(b["D"]), Y(b["estimate"]), C[k], 2)
            for r in rr:
                G.marker(svg, "circle", X(r["D"]), Y(r["estimate"]), C[k], f"solution {k}: estimate {r['estimate']:+.4f} at D {r['D']:g}")
            svg.line(X(ENDS[k]), Y(0) - 7, X(ENDS[k]), Y(0) + 7, C[k], 3)
            if k == 4:
                svg.text(X(rr[0]["D"]) - 10, Y(rr[0]["estimate"]) + 4, f"solution {k}", size=12, fill=G.INK, anchor="end")
            else:
                svg.text(X(rr[-1]["D"]) + 10, Y(rr[-1]["estimate"]) + 4, f"solution {k}", size=12, fill=G.INK)
        top += 260 + 80
        svg.text(76, top - 14, "2. Where omega is gained and lost along the half period, at the end of each solution", size=16, fill=G.INK, weight=700)
        X, Y = G.axes(svg, 76, top, 880, 240, (0.5, 4.5), (-0.8, 1.0), "part of the half period", "omega of the part plus its second-order cost",
                      xfmt=lambda v: {1: "reversal to peak", 2: "the long fall", 3: "least to peak", 4: "peak to reversal"}.get(round(v), "") if abs(v - round(v)) < 1e-9 else "")
        svg.line(X(0.5), Y(0), X(4.5), Y(0), G.INK_SOFT, 1.5)
        G.legend(svg, 956, top - 18, [(f"solution {k}", C[k]) for k in (4, 5, 6)])
        for k, off in ((4, -0.18), (5, 0), (6, 0.18)):
            for j in range(4):
                r = [q for q in parts if q["solution"] == k][j]
                G.marker(svg, "circle", X(j + 1 + off), Y(r["net"]), C[k], f"solution {k}, {r['part']}: {r['net']:+.4f}")
        y0 = top + 240 + 64
        h = G.footnote(svg, ["solver/newmath/ring_turn.py, ring_turn_est_s4.csv, ring_turn_est_s5.csv, ring_turn_est_s6.csv, ring_turn_parts.csv, #1335"], None,
                       ["hull margin 0.2; the ticks on the zero line are the ends of the last pairs of rings of solutions 4, 5 and 6"], y0,
                       "https://github.com/nmoinvaz/choptuik-large-d")
        text = svg.finish(h)
    if "check" in KW or MUT:
        import re
        n = len(re.findall(r"<title>solution \d: estimate", text))
        have = len(set(re.findall(r"<title>solution (\d): estimate", text)))
        verdict(have == 3, f"{have} of 3 solutions in the picture, {n} points")
        return
    with open(svgfile, "w") as f:
        f.write(text)
    print(svgfile)


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else "selftest"
    if cmd == "selftest":
        sys.exit(0 if selftest() else 1)
    if cmd == "omega":
        rows = omega_rows(ARGS[1:])
        if "csv" in KW and rows:
            write_csv(KW["csv"], rows)
        sys.exit(0)
    if "cmd_" + cmd not in globals():
        sys.exit(__doc__)
    globals()["cmd_" + cmd]()
    print("FAILED" if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
