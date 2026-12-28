#!/usr/bin/env python3
"""ball_slice.py: slices of constant time of a stored echoing solution, against the static ball of static_ball.py (#1326, notes/STATIC_BALL.md).

Gauge of the center series (conv_v.py): c = 1 at the center, so t is the proper time of the central observer, tau = -ln(-t), theta = omega tau, x = r e^tau,
u = x^2/n, e = 1/n, y = xi Y = p - m = 2 r Pi, sigma = u Z, p + m = sigma/sqrt n = 2 r Phi, a^2 = 1 + u E/(n - 1), c = alpha/a.  With Pi(0) = e^tau Y(0, theta)/(2 sqrt n)
the ball of the slice has r_c = 1/Pi(0), s = r Pi(0) = sqrt(u) |Y(0)| / 2 (no n in it), and x_c = 2 sqrt n/|Y(0)| is the ball's size in units of the light cone.

State sources (read only): a text state of the center series (M J a omega, then per power of v the harmonics of Y and of Z: center_ladder.read_state), or an
npz of log_colloc.py.  Both give, on G lines theta_g = pi g/G of a half echo, Y, Z, E, c as functions of u.

usage: ball_slice.py check STATE.txt.gz|STATE.npz D SOLUTION [--mutate=omega|cone]   the period against hp/data/solutions_all_D.csv, the Y and Z equations at points of the
                                         lines, the cone's d = 1 - 2 m^2 against data/plateau.csv; exit 1 when one fails
       ball_slice.py study STATE D SOLUTION                 every line of two half echoes against the ball, then the plateau's and the control's middle third (step 2)
       ball_slice.py selftest [--mutate=planted]            planted balls with known answers through the same code: r_c fixed passes, r_c tracking e^-tau and a wrong ball fail
       ball_slice.py table solver/cauchy/data/static_ball.csv INSTAR_DIR LOGDIR   the four states' windows and the ball table (step 1 and 2 rows)
Exit 1 when a check fails."""
import csv
import gzip
import math
import os
import sys

import numpy as np
from numpy.polynomial import chebyshev as C

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
bad = 0


def say(ok, text):
    global bad
    bad += not ok
    print("ok  " if ok else "FAIL", text, flush=True)


def cheb_nodes(N, lo, hi):
    return lo + (hi - lo) * (np.cos(np.pi * np.arange(N + 1) / N) + 1) / 2        # from hi down to lo


def cheb_diff(N):
    """the differentiation matrix on cos(pi i/N), i = 0..N"""
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.r_[2, np.ones(N - 1), 2] * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    Dm = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    return Dm - np.diag(Dm.sum(1))


class Lines:
    """G lines theta_g = pi g / G over a half echo; per line the series of Y, Z and the solved E, c on Chebyshev nodes of 0 <= u <= umax"""

    def __init__(s, path, D, G=64, N=400, vmax=None):
        s.D, s.n = float(D), float(D) - 2
        s.e, s.G, s.N = 1 / s.n, G, N
        t = (gzip.open(path, "rt") if path.endswith(".gz") else open(path)).read().split()
        M, J, a = int(t[0]), int(t[1]), float(t[2])
        s.w = float(t[3]) * (1.01 if mutate == "omega" else 1.0)
        s.Delta = 2 * math.pi / float(t[3])
        K = (M + 1) // 2
        assert len(t) == 4 + (J + 1) * 4 * K
        x = np.array(t[4:], float).reshape(J + 1, 2, K, 2)
        s.Yc, s.Zc = (x[:, k, :, 0] + 1j * x[:, k, :, 1] for k in (0, 1))       # coefficient of v^j e^(i mu theta), mu = 1, 3, ..., half of the real field
        s.mu = 2 * np.arange(K) + 1
        s.a, s.J, s.K = a, J, K
        s.vmax = vmax or 1 - 25.0 / J
        vmax = s.vmax
        s.theta = np.pi * np.arange(G) / G
        s.v = cheb_nodes(N, 0.0, vmax)                                              # nodes in v = u/(u + a), from vmax down to 0
        s.u = s.a * s.v / (1 - s.v)
        s.umax = s.u[0]
        s.Dm = cheb_diff(N) * (2 / vmax) * ((1 - s.v) ** 2 / s.a)[:, None]         # d/du on the nodes
        s.solve()

    def series(s, u, theta):
        """Y, Z at u (array) and theta (array of the same shape or scalar), by Horner in v = u/(u + a)"""
        v = u / (u + s.a)
        out = []
        for c in (s.Yc, s.Zc):
            acc = np.zeros(np.broadcast(u, theta).shape + (s.K,), complex)
            for j in range(s.J, -1, -1):
                acc = acc * v[..., None] + c[j]
            out.append(2 * (acc * np.exp(1j * s.mu * np.asarray(theta)[..., None])).real.sum(-1))
        return out

    def solve(s):
        G, N, e = s.G, s.N, s.e
        e1 = e / (1 - e)
        u = s.u
        s.Y, s.Z, s.E, s.c, s.F = (np.zeros((G, N + 1)) for _ in range(5))
        s.Y0 = np.zeros(G)
        for g in range(G):
            Y, Z = s.series(u, np.full(N + 1, s.theta[g]))
            Q = Y * Y + e * u * Z * Z
            A = 2 * e1 * u[:, None] * s.Dm + np.diag(1 + 2 * e1 + e1 * u * Q / 2)
            F = np.linalg.solve(A, Q / 2)
            E = F / (1 - e1 * u * F)
            co = C.chebfit(2 * s.v / s.vmax - 1, E * s.a / (1 - s.v) ** 2, N)       # E du/dv on x = 2v/vmax - 1
            ic = C.chebint(co, lbnd=-1) * s.vmax / 2                                 # integral of E du from u = 0
            s.Y[g], s.Z[g], s.E[g], s.F[g] = Y, Z, E, F
            s.c[g] = np.exp(0.5 * C.chebval(2 * s.v / s.vmax - 1, ic))
            s.Y0[g] = Y[-1]                                                           # the node u = 0
        assert s.u[-1] == 0.0

    def at(s, g, u, name):
        """the field `name` on line g (any integer: theta = pi g / G, and Y, Z change sign each half echo) at u (array)"""
        sg = -1.0 if (g // s.G) % 2 and name in ("Y", "Z") else 1.0
        return sg * s.at0(g % s.G, u, name)

    def at0(s, g, u, name):
        """the field `name` on line g of the first half echo at u (array): Chebyshev interpolation"""
        if not hasattr(s, "_co"):
            s._co = {}
        if (name, g) not in s._co:
            s._co[name, g] = C.chebfit(2 * s.v / s.vmax - 1, getattr(s, name)[g], s.N)
        co = s._co[name, g]
        u = np.asarray(u)
        return C.chebval(2 * (u / (u + s.a)) / s.vmax - 1, co)

    def cone(s, tol=1e-13):
        """x_h(theta_g) with w x_h' = x_h - c(theta, x_h), periodic of period pi (even fields), by Newton on the lines; returns x_h"""
        G = s.G
        k = np.fft.fftfreq(G, 1 / G) * 2                                           # a function of period pi has the harmonics e^(2 i k theta)

        def ddth(f):
            return np.fft.ifft(1j * k * np.fft.fft(f)).real

        def resid(x):
            c = np.array([s.at(g, x[g] ** 2 / s.n, "c") for g in range(G)])
            return s.w * ddth(x) - (x - (c if mutate != "cone" else 0.9 * c))
        x = s.cone_start()
        lim = math.sqrt(0.97 * s.umax * s.n)
        for it in range(60):
            f = resid(x)
            if np.abs(f).max() < tol:
                break
            Jm = np.zeros((G, G))
            h = 1e-7
            for g in range(G):
                d = np.zeros(G)
                d[g] = h
                Jm[:, g] = (resid(x + d) - f) / h
            dx = np.linalg.solve(Jm, f)
            lam = 1.0
            while lam > 1e-4:
                y = np.clip(x - lam * dx, 0.3, lim)
                if np.abs(resid(y)).max() < np.abs(f).max():
                    break
                lam /= 2
            x = y
        s.xh = x
        s.cone_resid = np.abs(resid(x)).max()
        return x

    def cone_start(s, periods=10, sub=4):
        """x_h at the lines by RK4 of w x' = x - c backward over `periods` half echoes (the backward direction contracts), c between lines by its harmonics in theta"""
        G = s.G
        xs = np.linspace(0.3, math.sqrt(0.97 * s.umax * s.n), 500)
        cg = np.array([s.at(g, xs ** 2 / s.n, "c") for g in range(G)])
        ch = np.fft.rfft(cg, axis=0) / G
        k = np.arange(ch.shape[0])
        wgt = np.where((k == 0) | (2 * k == G), 1.0, 2.0)

        def c_of(th, x):
            i = np.interp(x, xs, np.arange(len(xs)))
            i0 = int(min(max(math.floor(i), 0), len(xs) - 2))
            f = i - i0
            h = ch[:, i0] * (1 - f) + ch[:, i0 + 1] * f
            return float((wgt * h * np.exp(2j * k * th)).sum().real)

        def rhs(t, x):
            return (x - c_of(t, x)) / s.w
        x, th, dth = 2.0, periods * math.pi, -math.pi / G / sub
        out = np.zeros(G)
        for i in range(periods * G * sub):
            k1 = rhs(th, x)
            k2 = rhs(th + dth / 2, x + dth / 2 * k1)
            k3 = rhs(th + dth / 2, x + dth / 2 * k2)
            k4 = rhs(th + dth, x + dth * k3)
            x += dth / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            th += dth
            if i >= (periods - 1) * G * sub and (i + 1) % sub == 0:
                out[int(round((th % math.pi) / math.pi * G)) % G] = x
        return out

    def derived(s):
        """at the cone: m = (sigma/sqrt n - y)/2, d = 1 - 2 m^2 (the plateau's measure); needs cone() first"""
        out = []
        for g in range(s.G):
            u = s.xh[g] ** 2 / s.n
            y = math.sqrt(u) * float(s.at(g, u, "Y"))
            sg = u * float(s.at(g, u, "Z"))
            out.append((sg / math.sqrt(s.n) - y) / 2)
        s.m_cone = np.array(out)
        s.d_cone = 1 - 2 * s.m_cone ** 2
        return s.d_cone


class LogLines(Lines):
    """the same lines from an npz of log_colloc.py (Chebyshev points of s = ln(1 + U/u0), one line per theta_g = pi g/G, G = 2 M)"""

    def __init__(s, path, D):
        import log_colloc as LC
        t, x = LC.load(path)
        assert str(t.D) == str(D) or float(t.D) == float(D), "D of the state"
        y, z, l, w = t.unpack(x)
        Y, Z, Q, Li, A, F, E, c, h, u, g, h0, H, rho = t.fields(y, z, l)
        s.D, s.n, s.e, s.G, s.N = float(t.D), float(t.D) - 2, 1 / (float(t.D) - 2), t.G, t.N
        s.w, s.Delta = float(w.h[0]), 2 * math.pi / float(w.h[0])
        s.theta = np.pi * np.arange(s.G) / s.G
        s.u, s.Y, s.Z, s.E, s.c = (np.asarray(v.h, float) for v in (u, Y, Z, E, c))
        s.Y0 = s.Y[:, 0].copy()
        s.xh = np.sqrt(s.n * np.asarray(h.h, float)[:, 0])
        s.umax = s.u.max()
        assert np.all(s.u[:, 0] == 0.0)
        xi = (1 + np.cos(np.pi * np.arange(s.N, -1, -1) / s.N)) / 2                  # the Chebyshev points of 0..1, increasing
        s._xi = xi
        s._wt = (-1.0) ** np.arange(s.N + 1) * np.where((np.arange(s.N + 1) == 0) | (np.arange(s.N + 1) == s.N), 0.5, 1.0)
        s._map = {}

    def at0(s, g, u, name):
        from scipy.interpolate import CubicSpline
        if g not in s._map:
            s._map[g] = CubicSpline(s.u[g], s._xi)
        scalar = np.ndim(u) == 0
        u = np.atleast_1d(np.asarray(u, float))
        x = s._map[g](u)
        f = getattr(s, name)[g]
        d = x[:, None] - s._xi[None, :]
        hit = np.abs(d) < 1e-14
        d = np.where(hit, 1.0, d)
        wq = s._wt[None, :] / d
        out = (wq * f[None, :]).sum(1) / wq.sum(1)
        i = hit.any(1)
        if i.any():
            out[i] = f[hit[i].argmax(1)]
        return out[0] if scalar else out

    def cone(s, tol=None):
        s.cone_resid = None
        k = np.fft.fftfreq(s.G, 1 / s.G) * 2
        dx = np.fft.ifft(1j * k * np.fft.fft(s.xh)).real
        c = np.array([s.at(g, s.xh[g] ** 2 / s.n, "c") for g in range(s.G)])
        s.cone_resid = float(np.abs(s.w * dx - (s.xh - (c if mutate != "cone" else 0.9 * c))).max())
        return s.xh

    def solve(s):
        pass


def residual_check(L, n_pts=5):
    """the Y and Z equations of conv_v.py at points of u, with delta = u d/du by the Chebyshev matrix and d/dtheta from the harmonics"""
    e = L.e
    worst = 0.0
    inner = (L.u > 0.005) & (L.u < 0.9 * L.umax)
    inner = inner & (L.u < 1.0)
    for g in range(0, L.G, max(1, L.G // 6)):
        u = L.u
        Y, Z, E, c = (getattr(L, k)[g] for k in ("Y", "Z", "E", "c"))
        h = 1e-5
        tp, tm = (L.series(u, np.full(len(u), L.theta[g] + d)) for d in (h, -h))
        Yt, Zt = [(a - b) / (2 * h) for a, b in zip(tp, tm)]
        dY, dZ = u * (L.Dm @ Y), u * (L.Dm @ Z)
        r1 = Y + 2 * dY + L.w * Yt - c * (Z + e * (Z + 2 * dZ + u * E * Z))
        r2 = 2 * Z + 2 * dZ + L.w * Zt - c * (2 * (L.Dm @ Y) + E * Y)
        worst = max(worst, np.abs(r1[inner]).max(), np.abs(r2[inner]).max())
    return worst


BALL = {}


def ball_curves(n, s):
    """a(s), psi(s) of the static ball at n"""
    import static_ball as SB
    if n not in BALL:
        from scipy.interpolate import CubicSpline
        S, A, P = SB.ball_solution(n, s_end=60.0)
        BALL[n] = (CubicSpline(np.log(S), A), CubicSpline(np.log(S), P))
    a, p = BALL[n]
    s = np.asarray(s, float)
    small = s < 1e-3
    k = 1 / (n + 1)
    return (np.where(small, 1 + k * s * s, a(np.log(np.maximum(s, 1e-3)))), np.where(small, 1 - (n - 1) * k * s * s, p(np.log(np.maximum(s, 1e-3)))))


def compare(L, g, smax=5.0, count=300):
    """the line g against the ball whose Pi(0) is the line's: relative errors of psi = Pi/Pi(0), of the mass function h = 1 - 1/a^2, of phi_t/phi_t(0) = c psi (1 for the
    ball) and Phi/Pi (0 for the ball), as maxima over 0.02 <= s <= min(smax, s_cone); also s_cone, x_c = 2 sqrt n/|Y(0)|"""
    n = L.n
    xh = L.xh[g % L.G]
    Y0 = float(L.at(g, 0.0, "Y"))
    s_cone = math.sqrt(xh ** 2 / n) * abs(Y0) / 2
    top = min(smax, s_cone)
    s = np.geomspace(0.02, top, count)
    u = (2 * s / abs(Y0)) ** 2
    Y, Z, E, c = (L.at(g, u, k) for k in ("Y", "Z", "E", "c"))
    psi = Y / Y0
    hd = 1 - 1 / (1 + u * E / (n - 1))
    phi = np.sqrt(u) * Z / (math.sqrt(n) * Y0)
    ab, pb = ball_curves(n, s)
    hb = 1 - 1 / ab ** 2
    return dict(s_cone=s_cone, x_c=2 * math.sqrt(n) / abs(Y0), Y0=Y0,
                psi=float(np.abs(psi / pb - 1).max()), h=float(np.abs(hd / hb - 1).max()), t=float(np.abs(c * psi - 1).max()),
                phi=float(np.abs(phi / psi).max()), s=s, hd=hd, hb=hb, psid=psi, psib=pb)


def window(L, d, level, around, third=True, below=True):
    """the lines (integers, continued over the half echoes) of the contiguous stretch with d below `level` (above, when below is False) around line `around`; its middle third"""
    G = L.G
    ok = (lambda g: d[g % G] < level) if below else (lambda g: d[g % G] > level)
    a = b = around
    while ok(a - 1) and a > around - G:
        a -= 1
    while ok(b + 1) and b < around + G:
        b += 1
    k = (b - a + 1) // 3
    return (a, b), (a + k, b - k) if third else (a, b)


def study(L, solution, log=print):
    """steps 2 of the task: the plateau's and the control's middle third against the ball; returns the rows of the table"""
    n, G, w = L.n, L.G, L.w
    L.cone()
    d = L.derived()
    log(f"solution {solution} D {L.D}: Delta {L.Delta:.9f}, least d on the cone {d.min():.5f}, x_h from {L.xh.min():.3f} to {L.xh.max():.3f}, n {n}")
    log("  line  theta   tau     d_cone    Y(0)   x_c=2sqrt(n)/Y0  ln r_c   s_cone   eps_psi  eps_h  eps_phi_t  Phi/Pi")
    rows = []
    for g in range(2 * G):
        r = compare(L, g)
        tau = math.pi * g / G / w
        r.update(g=g, tau=tau, d=float(d[g % G]), ln_rc=math.log(r["x_c"]) - tau)
        rows.append(r)
        log(f"  {g:4d} {math.pi * g / G:6.3f} {tau:6.3f} {r['d']:9.5f} {r['Y0']:8.3f} {r['x_c']:10.3f} {r['ln_rc']:9.3f} {r['s_cone']:7.2f} {r['psi']:9.4f} {r['h']:9.4f} {r['t']:9.4f} {r['phi']:9.4f}")
    y0 = np.array([float(L.at(g, 0.0, "Y")) for g in range(2 * G)])
    kf = np.fft.fftfreq(2 * G, 1 / (2 * G))
    dy0 = np.fft.ifft(1j * kf * np.fft.fft(y0)).real * w
    kappa = 1 + dy0 / y0                                                            # 1 + d ln Y(0)/d tau: 0 for a ball of fixed r_c, 1 for r_c proportional to e^-tau
    out = {}
    gmin, gmax = int(np.argmin(d)), int(np.argmax(d))
    for name, (lo, hi), level, around, below in (("plateau", (None, None), 0.1, gmin, True), ("control", (None, None), 0.5, gmax, False)):
        (a, b), (m0, m1) = window(L, d, level, around, below=below)
        win = [rows[g % (2 * G)] if g >= 0 else rows[g % (2 * G)] for g in range(m0, m1 + 1)]
        # rows are indexed by g mod 2G over two half echoes; tau of a continued line is its own
        for r in win:
            r["tau_c"] = None
        ws = [compare(L, g) | dict(g=g, tau=math.pi * g / G / w) for g in range(m0, m1 + 1)]
        rc0, rc1 = (math.log(x["x_c"]) - x["tau"] for x in (ws[0], ws[-1]))
        out[name] = dict(lines=(a, b), mid=(m0, m1), tau=(math.pi * a / G / w, math.pi * b / G / w), eps_psi=max(x["psi"] for x in ws),
                         eps_h=max(x["h"] for x in ws), eps_t=max(x["t"] for x in ws), eps_phi=max(x["phi"] for x in ws),
                         rc_change=math.exp(rc1 - rc0) - 1, xc_range=(min(x["x_c"] for x in ws), max(x["x_c"] for x in ws)),
                         s_cone=min(x["s_cone"] for x in ws), width=(b - a + 1) * math.pi / G / w, mid_width=(m1 - m0) * math.pi / G / w,
                         kappa=float(np.mean(kappa[[g % (2 * G) for g in range(m0, m1 + 1)]])))
        o = out[name]
        log(f"{name}: lines {a}..{b} (tau {o['tau'][0]:.3f} to {o['tau'][1]:.3f}), middle third lines {m0}..{m1} (width {o['mid_width']:.3f} in tau): worst over s <= min(5, s_cone) "
            f"eps_psi {o['eps_psi']:.4f}, eps_h {o['eps_h']:.4f}, eps_phi_t {o['eps_t']:.4f}, Phi/Pi {o['eps_phi']:.4f}; r_c changes by {100 * o['rc_change']:+.1f}% across it (1 + d ln Y(0)/d tau = {o['kappa']:.3f}), "
            f"x_c from {o['xc_range'][0]:.3f} to {o['xc_range'][1]:.3f}, s_cone >= {o['s_cone']:.2f}")
    return rows, out


class Planted(Lines):
    """lines made from the ball itself, with known answers (the planted truth of the comparison).  mode "fixed": Pi(0) is the same at every time, so r_c is
    constant (Y(0) = Y00 e^-tau); "tracking": Y(0) is constant, so r_c shrinks like e^-tau (what the stored solutions do); "wrong": fixed, but the mass function is
    that of the ball at n + 2.  The cone is at x_h = 3.5 and d_cone dips to 0.01 at theta = pi/2 and rises to 0.99 at 0."""

    def __init__(s, n, mode, G=64, w=1.1534, Y00=4.8):
        s.n, s.D, s.e, s.G, s.w, s.mode, s.Y00 = float(n), float(n) + 2, 1 / float(n), G, w, mode, Y00
        s.theta = np.pi * np.arange(G) / G
        s.xh = np.full(G, 3.5)
        s.umax = 3.0
        s.Delta = 2 * math.pi / w

    def Y0_at(s, g):
        tau = math.pi * g / s.G / s.w
        return s.Y00 * (math.exp(-tau) if s.mode in ("fixed", "wrong") else 1.0) * (-1.0 if (g // s.G) % 2 else 1.0)

    def at(s, g, u, name):
        u = np.asarray(u, float)
        Y0 = s.Y0_at(g)
        sv = np.sqrt(u) * abs(Y0) / 2
        n = s.n if s.mode != "wrong" else s.n + 2
        ab, pb = ball_curves(n, np.maximum(sv, 1e-9))
        if name == "Y":
            return Y0 * pb
        if name == "Z":
            return 0 * u
        if name == "E":
            return np.where(u > 0, (s.n - 1) * (ab ** 2 - 1) / np.maximum(u, 1e-300), 0.0)
        return 1 / pb

    def cone(s, tol=None):
        s.cone_resid = 0.0
        return s.xh

    def derived(s):
        s.d_cone = 0.5 + 0.49 * np.cos(2 * s.theta)
        s.m_cone = np.sqrt((1 - s.d_cone) / 2)
        return s.d_cone


def verdict(o):
    """the pass criterion of the task: every profile within 2% and r_c within 5% over the middle third"""
    return max(o["eps_psi"], o["eps_h"], o["eps_t"], o["eps_phi"]) <= 0.02 and abs(o["rc_change"]) < 0.05


def selftest():
    for mode, want in (("fixed", True), ("tracking", False), ("wrong", False)):
        L = Planted(6.5, mode)
        rows, out = study(L, f"planted {mode}", log=lambda *a: None)
        o = out["plateau"]
        say(verdict(o) == want, f"planted {mode}: pass is {verdict(o)} as it must be ({want}); worst eps {max(o['eps_psi'], o['eps_h'], o['eps_t'], o['eps_phi']):.1e}, r_c change {100 * o['rc_change']:+.1f}%")
    L = Planted(6.5, "fixed" if mutate != "planted" else "tracking")
    rows, out = study(L, "control", log=lambda *a: None)
    say(verdict(out["plateau"]), "the fixed-ball plant passes the criterion")


STATES = (("s3_D8.5_M41_J1100.txt.gz", "8.5", 3), ("s4_D8.5_M57_J2800.txt.gz", "8.5", 4), ("s5_D9.5m65_D9.5_M65_N124_1.3_0.022_n1.npz", "9.5", 5),
          ("s5_D10_n112_D10_M57_N112_1.3_0.0276_n1.npz", "10", 5))


def table(out, folder, logdir):
    """data/static_ball.csv, long format: step, solution, D, item, value, detail.  Step 1 rows: the ball at n (static_ball.py); step 2 rows: the plateau window and the
    control window of each state in `folder` (read only); the line-by-line logs go to `logdir`"""
    import static_ball as SB
    SB.QUIET = True
    rows = []
    for r in SB.ball(quiet=True):
        for k, v in r.items():
            if k != "n":
                rows.append((1, "", f"{r['n'] + 2:g}", k, v, "the ball at n = D - 2; fit_rel_rms is the rms of the fit of the deviation by the two modes s^mu over |x| < 1e-3 relative to the rms of x"))
    for name, D, sol in STATES:
        L = open_state(os.path.join(folder, name), D)
        lines, o = study(L, sol, log=lambda *a: None)
        with open(os.path.join(logdir, f"lines_s{sol}_D{D}.csv"), "w", newline="") as f:
            wr = csv.writer(f)
            wr.writerow(["line", "tau", "d_cone", "Y0", "x_c", "ln_r_c", "s_cone", "eps_psi", "eps_h", "eps_phi_t", "phi_over_pi"])
            for r in lines:
                wr.writerow([r["g"], f"{r['tau']:.6f}", f"{r['d']:.6g}", f"{r['Y0']:.6g}", f"{r['x_c']:.6g}", f"{r['ln_rc']:.6g}", f"{r['s_cone']:.6g}", f"{r['psi']:.5g}", f"{r['h']:.5g}", f"{r['t']:.5g}", f"{r['phi']:.5g}"])
        for kind, v in o.items():
            for item in ("eps_psi", "eps_h", "eps_t", "eps_phi", "rc_change", "kappa", "s_cone", "width", "mid_width"):
                rows.append((2, sol, D, f"{kind}_{item}", f"{v[item]:.5g}", "worst over the middle third of the window and over 0.02 <= s <= min(5, s_cone); rc_change is r_c(end)/r_c(start) - 1; kappa is the mean of 1 + d ln Y(0)/d tau"))
            rows.append((2, sol, D, f"{kind}_xc_min", f"{v['xc_range'][0]:.5g}", "x_c = 2 sqrt(n)/|Y(0)|, the ball's size in units of -t"))
            rows.append((2, sol, D, f"{kind}_xc_max", f"{v['xc_range'][1]:.5g}", "x_c = 2 sqrt(n)/|Y(0)|, the ball's size in units of -t"))
            rows.append((2, sol, D, f"{kind}_passes", int(verdict(v)), "every profile within 2% and r_c within 5% over the middle third"))
    with open(out, "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["step", "solution", "D", "item", "value", "detail"])
        wr.writerows(rows)
    return rows


def reference_delta(D, solution):
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["best"] == "1" and float(r["D"]) == float(D) and int(r["solution"]) == int(solution):
            return float(r["Delta"])


def plateau_row(D, solution):
    for r in csv.DictReader(open(os.path.join(HERE, "data", "plateau.csv"))):
        if float(r["D"]) == float(D) and int(r["solution"]) == int(solution):
            return r


def open_state(path, D, **kw):
    return LogLines(path, D) if path.endswith(".npz") else Lines(path, D, **kw)


def check(path, D, solution):
    L = open_state(path, D)
    ref = reference_delta(D, solution)
    say(abs(L.Delta - ref) < 1e-5, f"period {L.Delta:.9f} against solutions_all_D.csv {ref:.9f}: {L.Delta - ref:+.1e}")
    r = residual_check(L) if isinstance(L, Lines) and not isinstance(L, LogLines) else 0.0
    if isinstance(L, LogLines):
        print("note the equations of the lines are not re-evaluated for an npz state (no theta derivative on its grid); the cone and d are checked")
    else:
        say(r < 1e-4, f"the Y and Z equations of conv_v.py at points of 7 lines, 0.005 < u < 1: largest residual {r:.1e} (|Y| up to 5.4)")
    L.cone()
    say(L.cone_resid < (1e-9 if not isinstance(L, LogLines) else 1e-7), f"the cone w x' = x - c: residual {L.cone_resid:.1e}, x_h from {L.xh.min():.4f} to {L.xh.max():.4f}")
    d = L.derived()
    row = plateau_row(D, solution)
    if row:
        say(abs(d.min() - float(row["dmin"])) < 2e-4, f"least d on the cone {d.min():.5f} against plateau.csv {float(row['dmin']):.5f}")
    return L


if __name__ == "__main__":
    cmd = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
    args = [a for a in sys.argv[1:] if not a.startswith("--")][1:]
    if cmd == "check":
        check(args[0], args[1], args[2])
    elif cmd == "table":
        table(args[0], args[1], args[2])
    elif cmd == "selftest":
        selftest()
    elif cmd == "study":
        L = open_state(args[0], args[1])
        study(L, args[2])
    else:
        sys.exit(__doc__)
    print("PASS" if not bad else f"{bad} FAILED")
    sys.exit(bad > 0)
