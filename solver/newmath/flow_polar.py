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
    flow_polar.py rt TABLE.npz ... --out=DIR [--Nq=200] [--Nt=1024] [--lo=0.06] [--X=0.45] [--mutate=g1]    the window sample in a double-null frame, for the
        complex rings (below)
    flow_polar.py compare FLOW_SAMPLE.npz STATE_SAMPLE.npz        a and c of a flow sample against a sample of waves_higher.py from a state, the phase of tau
        fitted, to 1e-4

Rays need the metric only up to a factor, and the rt states of solver/rt use coordinates in which the radial part is (d xi - (xi + 1) dt) (d xi - (xi - 1) dt)
times a factor, that is, A = e^(-t) (1 + xi) and B = e^(-t) (1 - xi) are null.  The polar x is much rougher near the center at complex x, so the rings are
followed in such a frame, built from the flow.  Next to the cone an ingoing ray has d ln(1 - X) / ds = lambda(s) = 1 - d gb / dX (1, s) / g1, and Lambda(s),
the integral of lambda, gives null coordinates that are smooth there: A = e^(-Lambda(s)) on the outgoing ray that left the center at s, B = e^(-Lambda(sigma))
on the ingoing ray that reaches it at sigma.  Then t = tb + ln(1 - xi), tb = Lambda(sigma) constant on an ingoing ray, and along that ray from the center
    ds / dxi = -2 / (lambda(s) (1 - xi^2)),   dX / dxi = (X - gb / g1) ds / dxi,   dK / dxi = (1 - d gb / dX / g1) K ds / dxi,   X(0) = 0, K(0) = 1,
and the rays' a = alpha = rho is
    rho = (xi / X) sqrt(4 G K / (g1(s) g1(sigma) lambda(s) lambda(sigma) (1 - xi^2))),
1 at the center.  The half period in t is Lambda(s + h) - Lambda(s).  Turns and traces of closed rays do not depend on the frame.

TABLE is `flow_rings.py table`'s.  A sample is checked: c from the slicing equation against c from the lapse to 1e-4 on 192 slices, at about 100 nodes and the
innermost ones, with d y / d s_c from slices 1e-4 and 2e-4 to each side; the series through the nodes
against the slices between them, to 1e-4; the top eighth of the harmonics of a and c in tau below 1e-4 of the largest.  Exit 1 when one fails.  --mutate=g1
(g1 times 1.001 in the slices) and --mutate=a (a^2 - 1 times 1.01) must fail.  The names are TABLE's with _nqNN.  Needs numpy and scipy; float64 only, no 80-bit
longdouble.
"""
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


def metric(path):
    argv, sys.argv = sys.argv, sys.argv[:1]
    sys.path.insert(0, HERE)
    import flow_rings as F
    sys.argv = argv
    return F.Metric(path), F.W0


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


class NullFrame:
    """rho on the ingoing rays tb = period j / nt, against xi from 0 to X"""

    def __init__(s, path, nt, X, rtol=1e-11):
        s.S = Slices.__new__(Slices)
        s.S.M, s.S.W0 = metric(path)
        M = s.S.M
        s.S.X0, s.S.h = np.exp(s.S.W0), M.h
        s.h, s.n, s.D, s.nt = M.h, M.n, M.D, nt
        n = 2048
        sg = s.h * np.arange(n) / n
        one = np.ones(n)
        v = M.spl(sg + s.h)
        g1 = v[:, 2 * M.nc]
        a2 = s.S.fields(sg, one)[0] / g1
        gb_x = (M.n - 1) * (a2 - 1) * g1                    # d gb / dX = (n - 1) (G - gb) / X at X = 1, where gb = g1
        lam = 1 - gb_x / g1
        assert lam.min() > 0, "the cone's rate changes sign"
        s.lk = np.fft.rfft(lam) / n
        s.lk[1:-1] *= 2
        s.mean = float(s.lk[0].real)
        s.period = s.mean * s.h
        s.w = 2 * np.pi / s.h * np.arange(len(s.lk))
        tb = s.period * np.arange(nt) / nt
        fine = s.h * np.arange(-2048, 4097) / 2048                 # Lambda rises, so a table gives Newton its start
        sc = np.interp(tb, s.Lam(fine), fine)
        for _ in range(40):
            miss = s.Lam(sc) - tb
            sc = sc - miss / s.lam(sc)
            if np.abs(miss).max() < 1e-12:
                break
        assert np.abs(miss).max() < 1e-10, "Lambda is not inverted"
        s.sc = sc
        sol = solve_ivp(s.rhs, (0.0, X), np.concatenate([sc, np.zeros(nt), np.ones(nt)]), method="DOP853", rtol=rtol, atol=rtol, dense_output=True)
        assert sol.status == 0, sol.message
        s.sol = sol.sol

    def lam(s, v):
        return (np.exp(1j * np.outer(v, s.w)) @ s.lk).real

    def Lam(s, v):
        E = np.exp(1j * np.outer(v, s.w[1:]))
        return s.mean * v + ((E - 1) @ (s.lk[1:] / (1j * s.w[1:]))).real

    def g1(s, v):
        return s.S.M.spl(v % s.h + s.h)[:, 2 * s.S.M.nc] * (1.001 if MUT == "g1" else 1.0)

    def rhs(s, xi, u):
        nt = s.nt
        v, X, K = u[:nt], u[nt:2 * nt], u[2 * nt:]
        gb = s.S.fields(v, X)[1]
        d = 1e-6
        lo = np.maximum(X - d, 0)
        dgb = (s.S.fields(v, X + d)[1] - s.S.fields(v, lo)[1]) / (X + d - lo)
        g1 = s.g1(v)
        ds = -2 / (s.lam(v) * (1 - xi * xi))
        return np.concatenate([ds, (X - gb / g1) * ds, (1 - dgb / g1) * K * ds])

    def at(s, xis):
        """rho at the points xis and the times t = period j / nt: (len(xis), nt)"""
        nt = s.nt
        out = np.empty((len(xis), nt))
        k = 2j * np.pi * np.fft.rfftfreq(nt, d=s.period / nt)
        end = s.g1(s.sc) * s.lam(s.sc)
        for i, xi in enumerate(xis):
            if xi == 0:
                out[i] = 1
                continue
            u = s.sol(float(xi))
            v, X, K = u[:nt], u[nt:2 * nt], u[2 * nt:]
            G = s.S.fields(v, X)[0]
            ray = xi / X * np.sqrt(4 * G * K / (s.g1(v) * s.lam(v) * end * (1 - xi * xi)))
            out[i] = np.fft.irfft(np.fft.rfft(ray) * np.exp(-k * np.log1p(-xi)), n=nt)          # t = tb + ln(1 - xi)
        return out


def cmd_rt():
    nq, nt = int(KW.get("Nq", 200)), int(KW.get("Nt", 1024))
    lo, X = float(KW.get("lo", 0.06)), float(KW.get("X", 0.45))
    os.makedirs(KW["out"], exist_ok=True)
    good = True
    for path in ARGS[1:]:
        nf = NullFrame(path, nt, X)
        u = np.cos(np.pi * np.arange(nq + 1) / nq)
        a = nf.at(lo + (X - lo) * (1 - u) / 2)
        off = (np.arange(13) + 0.37) / 13
        V = C.chebvander(u, nq)
        between = float(np.abs(C.chebvander(1 - 2 * off, nq) @ np.linalg.solve(V, a) - nf.at(lo + (X - lo) * off)).max())
        tail = tau_tail(a)
        F = np.zeros((5, nq + 1, 2 * nt))
        F[2] = np.tile(a, 2)
        F[3] = 1
        name = os.path.basename(path)[:-4] + ("_" + MUT if MUT else "")
        out = os.path.join(KW["out"], "%s_rt_nq%d_lo%g_X%g.npz" % (name, nq, lo, X))
        np.savez(out, F=F, om=np.pi / nf.period, n=nf.n, gauge="rt", rt=True, D=nf.D, X=X, lo=lo, join=0.0, source=name)
        ok = between < BAR and tail < BAR
        good &= ok
        say("%s %s D %.6g: rho in %.6f..%.6f, between the x nodes %.1e, tau-series tail %.1e (bars %.0e)" % ("ok  " if ok else "FAIL", out, nf.D, a.min(), a.max(), between, tail, BAR))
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
    sys.exit(cmd_compare() if cmd == "compare" else cmd_rt() if cmd == "rt" else cmd_sample(cmd == "window"))
