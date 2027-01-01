#!/usr/bin/env python3
"""flow_polar.py: a and c = alpha / a of a solution of flow_period in the polar gauge of ring_waves.py and ring_map.py (#1335; notes/WAVES_HIGHER.md).

The flow gives the metric in Bondi coordinates, ds^2 = -G gb du^2 - 2 G du dr + r^2 dOmega_n, with r = e^(-s) X and du / ds = 2 e^(-s) / g1 (flow_rings.py).
Completing the square, ds^2 = -G gb (du + dr / gb)^2 + (G / gb) dr^2, so a^2 = G / gb, and a slice of constant polar time t has du = -dr / gb.  The light cone
X = 1 is x = r / (-t) = 1, so on the slice through s = s_c at the cone -t = e^(-s_c), tau = s_c, x = X e^(-y) with y = s - s_c, and
    dy / dx = -g1(s) e^y / (2 gb(X, s)),    X = x e^y,    y(1) = 0,
which is regular at the center.  tau needs no time map: its period is the half period h of the flow.  c is the integral of x c_x = (n - 1) c (a^2 - 1), c(1) = 1.
The same c follows from the lapse, without that equation: c = e^(-y) (2 gb (1 + d y / d s_c) / g1 - X).

    flow_polar.py sample TABLE.npz ... --out=DIR [--Nq=3600] [--Nt=1536] [--mutate=g1|a]      the sample ring_waves.py reads, on x in [0, 1]
    flow_polar.py window TABLE.npz ... --out=DIR [--Nq=200] [--Nt=1024] [--lo=0.06] [--X=0.45]   the window sample ring_map.py reads
    flow_polar.py rt TABLE.npz ... --out=DIR [--Nq=160] [--Nt=2048] [--nf=1024] [--floor=2e-11] [--lo=0.06] [--X=0.45] [--mutate=G]    the window sample in a double-null frame, for the
        complex rings (below)
    flow_polar.py rings RT_SAMPLE.npz ... [--csv=OUT] [--terms=18]    the closed complex rays of rt samples, by multiple shooting, and the one with the smallest
        |Im turns| (rank 0, the largest ring-formula rate) again with 4 fewer radial terms: turns to 1e-3, ln |trace| to 0.15; for solution 4 at the D of
        waves_higher_rings4.csv also against its stored complex ring, turns to 1e-4.  Exit 1 when one fails
    flow_polar.py compare FLOW_SAMPLE.npz STATE_SAMPLE.npz        a and c of a flow sample against a sample of waves_higher.py from a state, the phase of tau
        fitted, to 1e-4

Rays need the metric only up to a factor, and the rt states of solver/rt use coordinates in which the radial part is (d xi - (xi + 1) dt) (d xi - (xi - 1) dt)
times a factor, that is, A = e^(-t) (1 + xi) and B = e^(-t) (1 - xi) are null.  The polar x is much rougher near the center at complex x, so the rings are
followed in such a frame, built from the flow.  Next to the cone an ingoing ray has d ln(1 - X) / ds = lambda(s) = 1 - d gb / dX (1, s) / g1, so on the ray
that reaches the center at sigma, 1 - X -> C(sigma) e^(Lambda(s) - Lambda(sigma)) far back, Lambda the integral of lambda.  f = Lambda - ln C gives null
coordinates that are smooth at the center and on the cone: A = e^(-f(s)) on the outgoing ray that left the center at s, B = e^(-f(sigma)) on the ingoing ray
that reaches it at sigma.  Then t = tb + ln(1 - xi), tb = f(sigma) constant on an ingoing ray, and along that ray from the center
    ds / dxi = -2 / (f'(s) (1 - xi^2)),   dX / dxi = (X - gb / g1) ds / dxi,   dK / dxi = (1 - d gb / dX / g1) K ds / dxi,   X(0) = 0, K(0) = 1,
and the rays' a = alpha = rho is
    rho = (xi / X) sqrt(4 G K / (g1(s) g1(sigma) f'(s) f'(sigma) (1 - xi^2))),
1 at the center.  The half period in t is f(s + h) - f(s).  rt --mutate=G (G - 1 times 1.001 in the table) must fail, and `rings` on its sample must miss the stored
ring of solution 4.  Turns and traces of closed rays do not depend on the frame.

TABLE is `flow_rings.py table`'s.  A sample is checked: c from the slicing equation against c from the lapse to 1e-4 on 192 slices, at about 100 nodes and the
innermost ones, with d y / d s_c from slices 1e-4 and 2e-4 to each side; the series through the nodes
against the slices between them, to 1e-4; the top eighth of the harmonics of a and c in tau below 1e-4 of the largest.  Exit 1 when one fails.  --mutate=g1
(g1 times 1.001 in the slices) and --mutate=a (a^2 - 1 times 1.01) must fail.  The names are TABLE's with _nqNN.  Needs numpy and scipy; float64 only, no 80-bit
longdouble.
"""
import csv
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from numpy.polynomial import chebyshev as C
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
BAR = 1e-4


def say(*v):
    print(*v, flush=True)


FLOOR = 2e-11               # where f's Fourier series is cut


def metric(path):
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import flow_rings as F
    sys.argv = argv
    M = F.Metric(path)
    return M, F.W0


class Slices:
    """y(x) = s - s_c and I(x) = int_1^x (a^2 - 1) d ln x on the nt slices s_c = h j / nt, or on those given"""

    def __init__(s, path, nt, sc=None, rtol=1e-11):
        s.M, s.W0 = path if isinstance(path, tuple) else metric(path)
        s.h, s.n, s.D, s.nt = s.M.h, s.M.n, s.M.D, nt if sc is None else len(sc)
        s.sc = s.h * np.arange(nt) / nt if sc is None else sc
        nt = s.nt
        s.X0 = np.exp(s.W0)
        sol = solve_ivp(s.rhs, (1.0, 0.0), np.zeros(2 * nt), method="DOP853", rtol=rtol, atol=rtol, dense_output=True)
        assert sol.status == 0, sol.message
        s.sol = sol.sol

    def fields(s, t, X):
        """G, gb and g1 at (t[j], X[j])"""
        v = s.M.spl(t % s.h + s.h)
        nc = s.M.nc
        inner = X < s.X0                                    # below the table G - 1 and gb - 1 go as X^2
        Xc = np.clip(X, s.X0, 1.0)
        z = 2 * (np.log(Xc) - s.W0) / (0 - s.W0) - 1
        B = np.cos(np.outer(np.arccos(np.clip(z, -1, 1)), np.arange(nc)))
        G = np.einsum("jk,jk->j", B, v[:, :nc])
        gb = np.einsum("jk,jk->j", B, v[:, nc:2 * nc])
        if inner.any():
            f = (X[inner] / s.X0) ** 2
            G[inner] = 1 + (G[inner] - 1) * f
            gb[inner] = 1 + (gb[inner] - 1) * f
        g1 = v[:, 2 * nc] * (1.001 if MUT == "g1" else 1.0)
        return G, gb, g1

    def a2(s, x, y):
        G, gb, g1 = s.fields(s.sc + y, x * np.exp(y))
        a2 = G / gb
        if MUT == "a":
            a2 = 1 + 1.01 * (a2 - 1)
        return a2, gb, g1

    def rhs(s, x, u):
        y = u[:s.nt]
        a2, gb, g1 = s.a2(x, y)
        return np.concatenate([-g1 * np.exp(y) / (2 * gb), (a2 - 1) / x if x > 0 else 0 * y])

    def at(s, xs):
        """a, c, and y, gb and g1 at the points xs of [0, 1] on every slice: (len(xs), nt) each"""
        a, c, y_, gb_, g1_ = (np.empty((len(xs), s.nt)) for _ in range(5))
        for i, x in enumerate(xs):
            u = s.sol(float(x))
            y = y_[i] = u[:s.nt]
            a2, gb_[i], g1_[i] = s.a2(float(x), y)
            a[i] = np.sqrt(a2)
            c[i] = np.exp((s.n - 1) * u[s.nt:])
        return a, c, y_, gb_, g1_


def lapse_miss(M, xs, ns=192, d=1e-4):
    """the largest relative difference of c by the slicing equation from c by the lapse, at xs on ns slices; d y / d s_c from slices d and 2 d to each side"""
    mid = M[0].h * (np.arange(ns) + 0.5) / ns
    sl = Slices(M, 0, sc=np.concatenate([mid + k * d for k in (0, 1, -1, 2, -2)]))
    a, c, y, gb, g1 = sl.at(xs)
    n = len(xs)
    y = y.reshape(n, 5, ns)
    ys = (8 * (y[:, 1] - y[:, 2]) - (y[:, 3] - y[:, 4])) / (12 * d)
    y0, gb0, g10, c0 = y[:, 0], gb[:, :ns], g1[:, :ns], c[:, :ns]
    cl = (2 * gb0 / g10 * (1 + ys) - np.asarray(xs)[:, None] * np.exp(y0)) * np.exp(-y0)
    return float(np.abs(c0 / cl - 1).max())


def tau_tail(v):
    F = np.abs(np.fft.rfft(v, axis=1))[:, 1:]
    return float(F[:, -F.shape[1] // 8:].max() / F.max())


def build(path, out, nq, nt, lo=0.0, X=1.0):
    sl = Slices(path, nt)
    u = np.cos(np.pi * np.arange(nq + 1) / nq)
    q = (1 - u) / 2
    xs = lo + (X - lo) * q if lo else X * np.sqrt(q)
    a, c = sl.at(xs)[:2]
    miss = lapse_miss((sl.M, sl.W0), np.concatenate([xs[::max(1, nq // 100)], xs[1:8], xs[-1:]]))
    off = 37
    xm = np.sin(np.pi * (np.arange(off) + 0.5) / (2 * off)) ** 2 * 0.98 + 0.001          # crowded toward the center
    xm[:8] = np.linspace(0.0015, 0.02, 8)
    if lo:
        xm = lo + (X - lo) * (np.arange(off) + 0.37) / off
    ad, cd = sl.at(xm)[:2]
    qm = (xm - lo) / (X - lo) if lo else (xm / X) ** 2
    V = C.chebvander(u, nq)
    W = C.chebvander(1 - 2 * qm, nq)
    between = float(max(np.abs(W @ np.linalg.solve(V, a) - ad).max(), np.abs(W @ np.linalg.solve(V, c) - cd).max()))
    tail = max(tau_tail(a[1 if not lo else 0:]), tau_tail(c))
    F = np.zeros((5, nq + 1, 2 * nt))
    F[2] = np.tile(a, 2)
    F[3] = np.tile(c, 2)
    om = np.pi / sl.h                                       # Delta = 2 h = 2 pi / om
    more = dict(lo=lo, X=X, join=0.0) if lo else {}
    np.savez(out, F=F, om=om, n=sl.n, gauge="polar", D=sl.D, c0_miss=miss, x_miss=between, source=os.path.basename(path)[:-4], **more)
    ok = miss < BAR and between < BAR and tail < BAR
    say("%s %s D %.6g: Delta %.12f, a in %.6f..%.6f, c(%g) %.6f..%.6f, c slicing against lapse %.1e, between the x nodes %.1e, tau-series tail %.1e (bars %.0e)"
        % ("ok  " if ok else "FAIL", out, sl.D, 2 * sl.h, a.min(), a.max(), lo, c[0].min(), c[0].max(), miss, between, tail, BAR))
    return ok


def cmd_sample(window):
    nq = int(KW.get("Nq", 200 if window else 3600))
    nt = int(KW.get("Nt", 1024 if window else 1536))
    lo, X = (float(KW.get("lo", 0.06)), float(KW.get("X", 0.45))) if window else (0.0, 1.0)
    os.makedirs(KW["out"], exist_ok=True)
    good = True
    for path in ARGS[1:]:
        tag = "_nq%d_lo%g_X%g" % (nq, lo, X) if window else "_nq%d" % nq
        out = os.path.join(KW["out"], os.path.basename(path)[:-4] + ("_" + MUT if MUT else "") + tag + ".npz")
        good &= build(path, out, nq, nt, lo, X)
    return 0 if good else 1


class Tabled:
    """G, gb and g1 from one table, uniform in s and in theta = arccos of the Chebyshev variable of ln X, read by quintic splines"""

    def __init__(s, slices, ns=4096, nth=4097):
        from scipy import ndimage
        s.S, s.nd = slices, ndimage
        M = slices.M
        s.ns, s.nth = ns, nth
        v = M.spl(M.h * np.arange(ns) / ns + M.h)
        th = np.pi * np.arange(nth) / (nth - 1)
        B = np.cos(np.outer(th, np.arange(M.nc)))
        # G, gb periodic in s and even about both ends of theta: extended to a period of 2 (nth - 1) in theta, so that one periodic spline serves
        full = lambda t: np.concatenate([t, t[:, -2:0:-1]], axis=1)
        s.co = [ndimage.spline_filter(full(v[:, k * M.nc:(k + 1) * M.nc] @ B.T), order=5, mode="grid-wrap") for k in (0, 1)]
        s.co.append(ndimage.spline_filter1d(v[:, 2 * M.nc], order=5, mode="grid-wrap"))

    def __call__(s, t, X):
        """G, gb, g1 at (t[j], X[j])"""
        S = s.S
        i = t / S.h % 1 * s.ns
        inner = X < S.X0
        Xc = np.clip(X, S.X0, 1.0)
        z = 2 * (np.log(Xc) - S.W0) / (0 - S.W0) - 1
        j = np.arccos(np.clip(z, -1, 1)) / np.pi * (s.nth - 1)
        G, gb = (s.nd.map_coordinates(c, [i, j], order=5, mode="grid-wrap", prefilter=False) for c in s.co[:2])
        if inner.any():
            f = (X[inner] / S.X0) ** 2
            G[inner] = 1 + (G[inner] - 1) * f
            gb[inner] = 1 + (gb[inner] - 1) * f
        if MUT == "G":
            G = 1 + (G - 1) * 1.001
        return G, gb, s.g1(t)

    def g1(s, t):
        return s.nd.map_coordinates(s.co[2], [t / s.S.h % 1 * s.ns], order=5, mode="grid-wrap", prefilter=False)


def antiderivative(v, h):
    """the integral from 0 of v - mean(v), v on equal steps of the period h"""
    n = len(v)
    k = np.fft.rfftfreq(n, d=h / n) * 2 * np.pi
    c = np.fft.rfft(v)
    c[0] = 0
    c[1:] /= 1j * k[1:]
    c[-1] = 0
    out = np.fft.irfft(c, n=n)
    return out - out[0]


class NullFrame:
    """rho on the ingoing rays tb = period j / nt, against xi from 0 to X"""

    def __init__(s, path, nt, xis):
        s.S = Slices.__new__(Slices)
        s.S.M, s.S.W0 = metric(path)
        M = s.S.M
        s.S.X0, s.S.h = np.exp(s.S.W0), M.h
        s.h, s.n, s.D, s.nt = M.h, M.n, M.D, nt
        s.T = Tabled(s.S)
        rng = np.random.default_rng(1)
        t, x = s.h * rng.random(400), np.exp(rng.uniform(s.S.W0, 0, 400))
        s.table_miss = float(max(np.abs(a - b).max() for a, b in zip(s.T(t, x)[:2], s.S.fields(t, x)[:2])))
        n = int(KW.get("nf", 1024))
        sg = s.h * np.arange(n) / n
        lam = s.lam_at(sg)
        s.mean = float(lam.mean())
        s.period = s.mean * s.h
        assert s.mean > 0, "the cone's rate is not positive on average"
        s.w = 2 * np.pi / s.h * np.arange(n // 2 + 1)
        Lam = s.mean * sg + antiderivative(lam, s.h)
        f = Lam - s.lnC(sg, Lam)
        s.fk = np.fft.rfft(f - s.mean * sg) / n
        s.fk[1:-1] *= 2
        # the integration leaves noise of a few 1e-12 under f's falling harmonics, which the rays' complex x amplify: the series stops where it reaches that
        floor = float(KW.get("floor", FLOOR))
        cut = int(np.nonzero(np.abs(s.fk) > floor)[0].max()) + 1
        assert cut < n // 4, "f's harmonics do not fall below %.0e; raise --floor" % floor
        s.tail, s.cut = float(np.abs(s.fk[cut:]).max()), cut
        s.fk[cut:] = 0
        fine = s.h * np.arange(16385) / 16384
        F, dF = s.f(fine), s.df(fine)
        assert dF.min() > 0, "f does not rise"
        s.range = float(dF.min()), float(dF.max())
        from scipy.interpolate import make_interp_spline            # degree 7: a cubic between the points is rough to 3e-11, which the rays' complex x amplify
        s.inv = make_interp_spline(F, fine, k=7)
        s.slope = make_interp_spline(fine, dF, k=7)
        s.f0 = F[0]
        tb = F[0] + s.period * np.arange(nt) / nt
        s.tb = tb
        s.sc = s.of(tb)
        assert np.abs(s.f(s.sc) - tb).max() < 1e-8, "f is not inverted"
        # stepped from node to node: the integrator's dense output is too rough (1e-8) for the complex x of the rays
        s.u = {0.0: np.concatenate([np.zeros(nt), np.ones(nt)])}
        u, last, h = s.u[0.0], 0.0, None
        for xi in sorted(set(float(v) for v in xis) - {0.0}):
            sol = solve_ivp(s.rhs, (last, xi), u, method="DOP853", rtol=3e-14, atol=1e-14, first_step=None if h is None else min(h, xi - last))
            assert sol.status == 0, sol.message
            if len(sol.t) > 2:
                h = float(np.diff(sol.t)[:-1].max())
            u, last = sol.y[:, -1], xi
            s.u[xi] = u

    def f(s, v):
        return s.mean * v + (np.exp(1j * np.outer(v, s.w)) @ s.fk).real

    def df(s, v):
        return s.mean + (np.exp(1j * np.outer(v, s.w)) @ (s.fk * 1j * s.w)).real

    def of(s, L):
        """the s with f(s) = L"""
        k = np.floor((L - s.f0) / s.period)
        return s.inv(L - k * s.period) + k * s.h

    def lnC(s, sg, Lam):
        """ln C on the ingoing rays that reach the center at sg: each followed back to the cone"""
        n = len(sg)
        nm = s.n - 1
        lk = np.fft.rfft(s.lam_at(sg)) / n
        lk[1:-1] *= 2
        w = 2 * np.pi / s.h * np.arange(len(lk))
        lk[-1] = 0

        def back(tau, z):
            v = sg - tau
            X = -np.expm1(z)
            G, gb, g1 = s.T(v, X)
            out = -(gb / g1 - X) * np.exp(-z)
            near = z < np.log(1e-2)
            if near.any():                                   # the mean of d gb / dX from X to 1 by three Gauss points, which has no subtraction
                m = np.zeros(near.sum())
                for at, wt in ((0.5 - 0.15 ** 0.5, 5 / 18), (0.5, 4 / 9), (0.5 + 0.15 ** 0.5, 5 / 18)):
                    Xm = X[near] + at * (1 - X[near])
                    Gm, gm, _ = s.T(v[near], Xm)
                    m += wt * nm * (Gm - gm) / Xm
                out[near] = -(1 - m / g1[near])
            return out

        def Lambda(v):
            return s.mean * v + ((np.exp(1j * np.outer(v, w[1:])) - 1) @ (lk[1:] / (1j * w[1:]))).real

        far = s.h * np.ceil(20 / (s.mean * s.h))
        sol = solve_ivp(back, (0.0, far), np.zeros(n), method="DOP853", rtol=1e-13, atol=1e-13)
        assert sol.status == 0, sol.message
        z = sol.y[:, -1]
        return z + Lambda(sg) - Lambda(sg - far)

    def point(s, xi, X):
        """s, lambda, G, gb, g1 and 1 / lambda at (xi, X) on every ray"""
        v = s.of(s.tb - 2 * np.arctanh(xi))
        lam = s.slope(v % s.h)
        G, gb, g1 = s.T(v, X)
        return v, lam, G, gb, g1

    def lam_at(s, v):
        G, gb, g1 = s.T(v, np.ones_like(v))
        return 1 - (s.n - 1) * (G - gb) / g1

    def rhs(s, xi, u):
        nt = s.nt
        X, K = u[:nt], u[nt:]
        v, lam, G, gb, g1 = s.point(xi, X)
        dgb = (s.n - 1) * (G - gb) / np.maximum(X, 1e-12)
        dgb[X < 1e-9] = 0
        ds = -2 / (lam * (1 - xi * xi))
        return np.concatenate([(X - gb / g1) * ds, (1 - dgb / g1) * K * ds])

    def at(s, xis):
        """rho at the points xis and the times t = period j / nt: (len(xis), nt)"""
        nt = s.nt
        out = np.empty((len(xis), nt))
        k = 2j * np.pi * np.fft.rfftfreq(nt, d=s.period / nt)
        end = s.T.g1(s.sc) * s.slope(s.sc % s.h)
        for i, xi in enumerate(xis):
            if xi == 0:
                out[i] = 1
                continue
            u = s.u[float(xi)]
            X, K = u[:nt], u[nt:]
            v, lam, G, gb, g1 = s.point(float(xi), X)
            ray = xi / X * np.sqrt(4 * G * K / (g1 * lam * end * (1 - xi * xi)))
            out[i] = np.fft.irfft(np.fft.rfft(ray) * np.exp(-k * np.log1p(-xi)), n=nt)          # t = tb + ln(1 - xi)
        return out


def cmd_rt():
    nq, nt = int(KW.get("Nq", 160)), int(KW.get("Nt", 2048))
    lo, X = float(KW.get("lo", 0.06)), float(KW.get("X", 0.45))
    os.makedirs(KW["out"], exist_ok=True)
    good = True
    for path in ARGS[1:]:
        u = np.cos(np.pi * np.arange(nq + 1) / nq)
        off = (np.arange(13) + 0.37) / 13
        nodes = lo + (X - lo) * (1 - u) / 2
        nf = NullFrame(path, nt, np.concatenate([nodes, lo + (X - lo) * off]))
        a = nf.at(nodes)
        V = C.chebvander(u, nq)
        between = float(np.abs(C.chebvander(1 - 2 * off, nq) @ np.linalg.solve(V, a) - nf.at(lo + (X - lo) * off)).max())
        tail = tau_tail(a)
        table = nf.table_miss
        F = np.zeros((5, nq + 1, 2 * nt))
        F[2] = np.tile(a, 2)
        F[3] = 1
        name = os.path.basename(path)[:-4] + ("_" + MUT if MUT else "")
        out = os.path.join(KW["out"], "%s_rt_nq%d_lo%g_X%g.npz" % (name, nq, lo, X))
        np.savez(out, F=F, om=np.pi / nf.period, n=nf.n, gauge="rt", rt=True, D=nf.D, X=X, lo=lo, join=0.0, source=name, h=nf.h)
        ok = between < BAR and tail < BAR and table < 1e-8
        good &= ok
        say("%s %s D %.6g: rho in %.6f..%.6f, between the x nodes %.1e, tau-series tail %.1e (bars %.0e), metric table %.1e (bar 1e-8), cone rate %.9f, f' in %.4f..%.4f, f cut at harmonic %d with %.1e beyond"
            % ("ok  " if ok else "FAIL", out, nf.D, a.min(), a.max(), between, tail, BAR, table, nf.mean, *nf.range, nf.cut, nf.tail))
    return 0 if good else 1


def shoot(lr, bg, starts, S=8, per=25, it=40):
    """multiple shooting for closed rays over the sample's period: the paths start as constants at the starts (2, B) of (x, y), S pieces of per RK4 steps.
    No phase has to be guessed, unlike ring_map.newton's single shot.  Returns (the points at the S times, turns, trace of the transverse map, residual)"""
    def flow(t0, T, z):
        P = np.zeros((2, 2, z.shape[1]), complex)
        P[0, 0] = P[1, 1] = 1
        ang = np.zeros(z.shape[1], complex)
        h = T / per

        def f(t, z, P):
            dx, dy, turn, J = lr.field_y(bg, t, z[0], z[1])
            return np.stack([dx, dy]), np.einsum("ijb,jkb->ikb", J, P), turn
        for k in range(per):
            t = t0 + k * h
            a = f(t, z, P)
            b = f(t + h / 2, z + h / 2 * a[0], P + h / 2 * a[1])
            c = f(t + h / 2, z + h / 2 * b[0], P + h / 2 * b[1])
            d = f(t + h, z + h * c[0], P + h * c[1])
            z = z + h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
            P = P + h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
            ang = ang + h / 6 * (a[2] + 2 * b[2] + 2 * c[2] + d[2])
        return z, P, ang

    B, T = starts.shape[1], bg.Delta / 2
    Z = np.repeat(starts[None, :, :], S, 0).astype(complex)
    for i in range(it):
        E, J, ang = np.empty_like(Z), np.empty((S, 2, 2, B), complex), 0
        for j in range(S):
            E[j], J[j], a = flow(j * T / S, T / S, Z[j])
            ang = ang + a
        F = E - np.roll(Z, -1, 0)
        res = np.abs(F).max((0, 1))
        done = res < 1e-10
        if done.sum() > 4 and i > 12:
            break
        A = np.zeros((B, 2 * S, 2 * S), complex)
        for j in range(S):
            A[:, 2 * j:2 * j + 2, 2 * j:2 * j + 2] = np.moveaxis(J[j], 2, 0)
            k = (j + 1) % S
            A[:, 2 * j:2 * j + 2, 2 * k:2 * k + 2] -= np.eye(2)
        ok = np.isfinite(A).all((1, 2)) & np.isfinite(F).all((0, 1))
        step = np.zeros((S, 2, B), complex)
        for b in np.nonzero(ok & ~done)[0]:
            try:
                d = -np.linalg.solve(A[b], F[:, :, b].ravel()).reshape(S, 2)
            except np.linalg.LinAlgError:
                continue
            size = max((np.abs(d[:, 0]) / np.maximum(np.abs(Z[:, 0, b]), 0.02)).max() / 0.15, np.abs(d[:, 1]).max() / 0.25)
            step[:, :, b] = d / max(1.0, size)
        Z = Z + step
    Phi = np.repeat(np.eye(2, dtype=complex)[:, :, None], B, 2)
    for j in range(S):
        Phi = np.einsum("ijb,jkb->ikb", J[j], Phi)
    return Z, ang / (2 * np.pi), Phi[0, 0] + Phi[1, 1], res


RING_COLUMNS = ["solution", "D", "half_echo", "sample", "radial_terms", "rank", "x_re", "x_im", "y_re", "y_im", "turns_re", "turns_im", "trace_re", "trace_im",
                "det_minus_1", "x_path_min", "x_path_max", "turns_miss_fewer_terms", "log_trace_miss_fewer_terms"]


def cmd_rings():
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import ring_map as M
    import light_rays as lr
    sys.argv = argv
    np.seterr(all="ignore")
    terms = int(KW.get("terms", 18))
    with open(os.path.join(HERE, "waves_higher_rings4.csv")) as fh:
        known = {float(r["D"]): complex(float(r["turns_re"]), float(r["turns_im"])) for r in csv.DictReader(fh)
                 if r["radial_terms"] == "45" and r["kind"] == "complex"}
    x, y = np.meshgrid(np.linspace(0.15, 0.25, 5), np.linspace(-0.7, 0.1, 5), indexing="ij")
    x, y = x.ravel(), y.ravel()
    starts = np.concatenate([np.stack([x * (1 + s * i * 1j), y - s * j * 1j]) for s in (1, -1) for i, j in ((0.15, 0.3), (0.3, 0.8))], 1)
    rows, good = [], True
    for path in ARGS[1:]:
        z = np.load(path)
        D, h, name = float(z["D"]), float(z["h"]), str(z["source"])
        bg, fewer = M.Bg(path, terms=terms), M.Bg(path, terms=terms - 4)
        Z, turns, trace, res = shoot(lr, bg, starts)
        rays = []
        for b in np.nonzero(res < 1e-8)[0]:
            size = np.abs(Z[:, 0, b])
            if size.min() < bg.lo or size.max() > bg.X:
                continue
            if all(abs(turns[b].real - turns[q].real) > 1e-5 or abs(abs(turns[b].imag) - abs(turns[q].imag)) > 1e-5 for q in rays):
                rays.append(b)
        rays.sort(key=lambda b: abs(turns[b].imag))             # the ray with the largest rate at large l is first
        miss = (None, None)
        for rank, b in enumerate(rays):
            r = M.newton(bg, Z[0, :, b], 0.0, 200, it=30)
            if r is None:
                continue
            m = ("", "")
            if rank == 0:
                q = M.newton(fewer, Z[0, :, b], 0.0, 200, it=30)
                miss = (np.inf, np.inf) if q is None else (abs(q["turns"] - r["turns"]), abs(np.log(abs(q["trace"]) / abs(r["trace"]))))
                m = tuple("%.3g" % v for v in miss)
            rows.append([int(name[1]), "%.6g" % D, "%.12f" % h, name, terms, rank, "%.10g" % r["x"].real, "%.10g" % r["x"].imag, "%.10g" % r["y"].real,
                         "%.10g" % r["y"].imag, "%.9f" % r["turns"].real, "%.9f" % r["turns"].imag, "%.8g" % r["trace"].real, "%.8g" % r["trace"].imag,
                         "%.1g" % abs(r["det"] - 1), "%.4f" % r["xmin"], "%.4f" % r["xmax"], *m])
        first = next((r for r in rows if r[3] == name and r[5] == 0), None)
        ok = first is not None and miss[0] is not None and miss[0] < 1e-3 and miss[1] < 0.15
        note = ""
        if ok and int(name[1]) == 4 and D in known:             # solution 4's stored ring is the known case
            off = abs(complex(float(first[10]), float(first[11])) - known[D])
            ok = off < 1e-4
            note = ", stored ring of solution 4 matched to %.1e (bar 1e-4)" % off
        good &= ok
        say("%s %s D %.6g: %d rays; %s%s" % ("ok  " if ok else "FAIL", name, D, len(rays),
            "no ray" if first is None else "leading turns %s %si, |trace| %.1f, %d terms against %d: turns %.1e, ln|trace| %.2f"
            % (first[10], first[11], abs(complex(float(first[12]), float(first[13]))), terms, terms - 4, *miss), note))
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(RING_COLUMNS)
            w.writerows(sorted(rows, key=lambda r: (r[0], float(r[1]), r[5])))
    return 0 if good else 1


def cmd_compare():
    """the flow sample against a state's sample: both on x = sqrt(q) nodes, compared at 41 x and 256 tau after the shift of tau that fits a at x = 0.5"""
    def series(path):
        z = np.load(path)
        F, om = z["F"], float(z["om"])
        nq, N = F.shape[1] - 1, F.shape[2]
        xs = np.linspace(0.02, 0.98, 41)
        W = C.chebvander(1 - 2 * xs ** 2, nq)
        V = C.chebvander(np.cos(np.pi * np.arange(nq + 1) / nq), nq)
        fk = np.fft.rfft(F[2:4], axis=-1) / N
        v = np.stack([W @ np.linalg.solve(V, fk[i]) for i in range(2)])          # (2, 41, harmonics of Delta)
        k = np.arange(v.shape[2])
        v = v[:, :, k % 2 == 0][:, :, :min(400, (len(k) + 1) // 2)]
        return v, om, 2 * np.arange(v.shape[2])

    def at(v, om, k, tau):
        w = np.where(k == 0, 1.0, 2.0)
        E = np.exp(1j * om * np.outer(tau, k))
        return np.einsum("fxk,tk->fxt", v * w, E).real

    (va, oa, ka), (vb, ob, kb) = series(ARGS[1]), series(ARGS[2])
    period = abs(oa / ob - 1)
    tau = np.pi / oa * np.arange(256) / 256
    A = at(va, oa, ka, tau)
    T = np.pi / ob
    mid = 20

    def miss(shift):
        return float(np.abs(at(vb, ob, kb, tau * oa / ob + shift)[0, mid] - A[0, mid]).max())

    shifts = T * np.arange(2000) / 2000
    best = shifts[int(np.argmin([miss(t) for t in shifts]))]
    for step in (T / 2000, T / 40000, T / 800000):
        near = best + step * np.linspace(-1, 1, 41)
        best = near[int(np.argmin([miss(t) for t in near]))]
    B = at(vb, ob, kb, tau * oa / ob + best)
    d = [float(np.abs(A[i] - B[i]).max()) for i in range(2)]
    ok = max(d) < BAR and period < 1e-5
    say("%s %s against %s: a differs by %.1e, c by %.1e, the period by %.1e (shift of tau %.6f)"
        % ("ok  " if ok else "FAIL", os.path.basename(ARGS[1]), os.path.basename(ARGS[2]), d[0], d[1], period, best))
    return 0 if ok else 1


if __name__ == "__main__":
    cmd = ARGS[0]
    sys.exit(cmd_rings() if cmd == "rings" else cmd_compare() if cmd == "compare" else cmd_rt() if cmd == "rt" else cmd_sample(cmd == "window"))
