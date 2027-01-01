"""All growth rates of a DSS solution at once, and the half-turn rule for them (notes/GROWTH_LOW_D.md, #1326).

    python3 solver/newmath/growth_low_d.py selftest [--mutate=source|sign]
    python3 solver/newmath/growth_low_d.py forecast LISTING DIR
    python3 solver/newmath/growth_low_d.py rates STATE K [--grid=a|b|c|d|e] [--shift=1e-3] [--real=long --kinks=2] [--out=FILE.csv]
    python3 solver/newmath/growth_low_d.py collect FILE.csv ...
    python3 solver/newmath/growth_low_d.py slope BASE.csv SHIFT SHIFTED.csv [SHIFT SHIFTED.csv ...] [--herr=1e-12] [--mutate=rate]
    python3 solver/newmath/growth_low_d.py table [--mutate=grid] [--bar=2e-3]
    python3 solver/newmath/growth_low_d.py versus DIR [--mutate=other]
    python3 solver/newmath/growth_low_d.py sink RUN.log [RUN.log ...] [--lam=RATE,...] [--mutate=joint]
    python3 solver/newmath/growth_low_d.py rule [--mutate=mass|turn|boost]
    python3 solver/newmath/growth_low_d.py core [--mutate=mass]
    python3 solver/newmath/growth_low_d.py passage
    python3 solver/newmath/growth_low_d.py wall [--mutate=static]
    python3 solver/newmath/growth_low_d.py path STATE K
    python3 solver/newmath/growth_low_d.py plot [--check]

The flow. Inside the past light cone of the singularity the field equations are a flow of one function H(X),
H = phi + (2/n) r phi_r on an outgoing cone, X = r/R, R the radius of the past light cone, s = -ln R, n = D - 2
(Christodoulou's form of the equations). A DSS solution comes back as -H after half a period h. `rates` takes H from a
stored state (.rts) or from a solution of solver/newmath/flow_period (.txt), joins the pieces of the half period to about 1e-10 by one least-squares step that leaves h where
the state has it, and gives the eigenvalues e^(rate h) of the linearized map, minus sign included.

A rate is a mode when two grids give it within GRID_BAR. Grid a and b differ in every number of points, in the number
of pieces and in the number of coefficients kept at the light cone. Rates are per unit of -ln T, as lambda in
solver/rt/data/rt_modes.csv.
"""
import csv
import glob
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CSV = os.path.join(ROOT, "solver", "newmath", "growth_low_d.csv")
FORECAST = os.path.join(ROOT, "solver", "newmath", "growth_low_d_forecast.csv")
SVG = os.path.join(ROOT, "solver", "newmath", "growth_low_d.svg")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
RATIO, FINE, OUTER = 1.5, 0.45, float(KW.get("outer", 0.4))  # domains grow by RATIO, the inner one ends at FINE x the core, the outer one is OUTER wide in ln X
#        pieces, points per domain, points in the outer domain, highest coefficient kept there, rtol
GRIDS = {"a": (20, 24, 24, 23, 1e-12), "b": (14, 20, 28, 20, 1e-12), "c": (12, 18, 24, 16, 1e-11), "d": (10, 20, 28, 20, 1e-12), "e": (16, 22, 28, 18, 1e-12)}
STEP = float(KW.get("step", 1))  # longest time step
KINKS = int(KW.get("kinks", 0))  # derivatives made continuous at the joints of the domains
GRID_BAR = float(KW.get("bar", 2e-3))  # two grids give the same rate, relative above 1
ODD, EVEN = 0.726, 0.639  # the two constants of the half-turn rule, read at D 4 on 31 December 2026, 20:41 UTC


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


# the grid


LONG = np.longdouble  # 19 digits on x86, no gain on ARM


def times(A, B):
    """A B; numpy has no fast product for long double"""
    return np.einsum("ij,jk->ik", A, B) if B.ndim == 2 and B.dtype.char == "g" else A @ B


def inverse(A):
    X = np.linalg.inv(A.astype(float)).astype(A.dtype)
    if A.dtype.char == "g":
        for _ in range(3):
            X = times(X, 2 * np.eye(len(A), dtype=LONG) - times(A, X))
    return X


def cheb(N, real=float):
    x = -np.cos(4 * np.arctan(real(1)) * np.arange(N) / (N - 1))
    w = (real(-1)) ** np.arange(N)
    w[0] /= 2
    w[-1] /= 2
    d = x[:, None] - x[None, :] + np.eye(N, dtype=real)
    D = (w[None, :] / w[:, None]) / d
    return x, w, D - np.diag(D.sum(1))


def integral(D):
    """the inverse of d/dx with value 0 at the first point"""
    B = D.copy()
    B[0] = 0
    B[0, 0] = 1
    I = inverse(B)
    I[:, 0] = 0
    return I


def bary(z, zs, w, f):
    """interpolates f from the points zs to z"""
    d = np.asarray(z)[:, None] - zs[None, :]
    hit = np.abs(d) < (2e-15 if d.dtype == float else 4e-18)
    d[hit] = 1
    C = w / d
    v = times(C, f) / (C.sum(1) if f.ndim == 1 else C.sum(1)[:, None])
    i, k = np.where(hit)
    v[i] = f[k]
    return v


class Flow:
    """dH/ds on [0, 1]: Chebyshev points in X up to X1, then domains in ln X. The operators act on H as matrices."""

    def __init__(f, n, X1, N, outer, real=float):
        n, X1 = real(n), real(X1)
        f.n, f.X1, f.real = n, X1, real
        L = -np.log(X1)
        o = min(real(OUTER), L)
        m = math.ceil((L - o) / math.log(RATIO) - 1e-9)
        f.edges = np.array([-L] + [-L + (L - o) * (j + 1) / m for j in range(m)] + [real(0)])
        f.N = [N] * (m + 1) + [outer]
        c = f.c = [cheb(k, real) for k in f.N]
        X, f.idx, at = [X1 * (c[0][0] + 1) / 2], [slice(0, N)], N - 1
        for a, b, (x, _, _) in zip(f.edges[:-1], f.edges[1:], c[1:]):
            X.append(np.exp(a + (b - a) * (x + 1) / 2)[1:])
            f.idx.append(slice(at, at + len(x)))
            at += len(x) - 1
        X = f.X = np.concatenate(X)
        X[-1] = 1.0
        M = f.M = X.size
        Dl = [c[0][2] * 2 / X1] + [q[2] * 2 / (b - a) for q, a, b in zip(c[1:], f.edges[:-1], f.edges[1:])]
        f.dlog = [X[:N, None] * Dl[0]] + Dl[1:]  # d/d ln X in each domain
        A = np.zeros((M, M), real)
        for j, s in enumerate(f.idx):
            A[s] = 0
            A[s, s] = Dl[j] if j == 0 else Dl[j] / X[s][:, None]
        f.DX = A
        f.shared = np.array([s.start for s in f.idx[1:]])
        f.DXi = np.zeros((len(f.shared), M), real)  # the derivative from the inner side, where the flow goes outward
        for j, s in enumerate(f.idx[:-1]):
            f.DXi[j, s] = Dl[j][-1] if j == 0 else Dl[j][-1] / X[s][-1]

        def mean(e):
            """the regular solution y of (1 + e X d/dX) y = f"""
            P = np.zeros((M, M), real)
            P[:N, :N] = inverse(np.eye(N, dtype=real) + e * X[:N, None] * Dl[0])
            for j, s in enumerate(f.idx[1:], 1):
                k = f.N[j]
                B = np.eye(k, dtype=real) + e * Dl[j]
                B[0] = 0
                B[0, 0] = 1
                H = np.zeros((k, M), real)
                H[1:, s] = np.eye(k)[1:]
                H[0] = P[s.start]
                P[s] = times(inverse(B), H)
            return P

        f.phi, f.avg = mean(2 / n), mean(1 / (n - 1))
        f.p = np.zeros((M, M), real)  # phi_X
        f.p[:N] = times(Dl[0], f.phi[:N])
        f.p[N:] = ((n / 2) * (np.eye(M, dtype=real) - f.phi))[N:] / X[N:, None]
        f.lnG = np.zeros((M, M), real)  # ln G = 2 int X phi_X^2 dX, acting on phi_X^2
        f.lnG[:N, :N] = 2 * integral(Dl[0]) * X[None, :N]
        f.lnG[N:, :N] = f.lnG[N - 1, :N]
        out = np.zeros((M, M), real)
        for j, s in enumerate(f.idx[1:], 1):
            T = np.zeros((f.N[j], M), real)
            T[:, s] = integral(Dl[j])
            out[s] = T + out[s.start]
        f.lnG[:, N - 1:] += 2 * out[:, N - 1:] * X[None, N - 1:] ** 2
        k = f.N[-1]
        f.cv = np.polynomial.chebyshev.chebvander(c[-1][0], k - 1)
        f.cw = inverse(f.cv)
        f.rough = f.joined = None

    def rhs(f, Z):
        """Z: H, or H and tangents in columns"""
        n, one = f.n, Z.ndim == 1
        Z = Z[:, None] if one else Z
        p = times(f.p, Z)
        p0 = p[:, 0]
        G = np.exp(f.lnG @ (p0 * p0))
        g = f.avg @ G
        a = (g - f.X * g[-1]) / 2
        d = times(f.DX, Z)
        m = a[f.shared] < 0
        d[f.shared[m]] = times(f.DXi, Z)[m]
        b = (n - 1) * G - n / 2 * g
        N0 = p0 * b / n + a * d[:, 0]
        out = 2 * N0 / g[-1]
        if one:
            return out
        dp = p[:, 1:]
        dG = G[:, None] * times(f.lnG, 2 * p0[:, None] * dp)
        dg = times(f.avg, dG)
        da = (dg - f.X[:, None] * dg[-1]) / 2
        source = 0.0 if MUT == "source" else p0[:, None] * ((n - 1) * dG - n / 2 * dg) / n
        dN = dp * b[:, None] / n + source + da * d[:, :1] + a[:, None] * d[:, 1:]
        return np.c_[out, 2 * dN / g[-1] - (2 * N0 / g[-1] ** 2)[:, None] * dg[-1]]

    def cone(f, H):
        """the average rate at which neighbors of the light cone leave it, now: 1 - (n - 1)(G/g - 1) at X = 1"""
        G = np.exp(f.lnG @ (f.p @ H) ** 2)
        return f.n - (f.n - 1) * G[-1] / (f.avg @ G)[-1]

    def core(f, H):
        w = np.abs(f.p @ H * f.X)
        i = np.argmax(w > 0.25)
        return f.X[i] if w[i] > 0.25 else 1.0

    def interp(f, H, X):
        """H (or columns) at the points X"""
        out = np.empty((len(X),) + H.shape[1:], np.result_type(H, X))
        for j, s in enumerate(f.idx):
            m = (X <= f.X[s][-1] * (1 + 1e-14)) & ((X > f.X[s][0]) if j else True)
            if m.any():
                a, b = (0.0, f.X1) if j == 0 else f.edges[j - 1:j + 1]
                z = ((X[m] if j == 0 else np.log(X[m])) - a) / (b - a) * 2 - 1
                out[m] = bary(z, f.c[j][0], f.c[j][1], H[s])
        return out

    def weight(f):
        """a quadratic form that is large on rough functions only: (k/(N-1))^6 on each domain's coefficients"""
        if f.rough is None:
            W, at = np.zeros((sum(f.N), f.M)), 0
            for s, N, (x, _, _) in zip(f.idx, f.N, f.c):
                W[at:at + N, s] = (np.arange(N) / (N - 1.0))[:, None] ** 6 * np.linalg.inv(np.polynomial.chebyshev.chebvander(x.astype(float), N - 1))
                at += N
            f.rough = W.T @ W
        return f.rough


    def smooth(f, orders=3):
        """takes the jumps of the first derivatives at the joints of the domains out of a function, by the least change of its
        coefficients, high ones first. Domains are joined continuously only, and where light rays stand still in X a kink at a
        joint stays and grows: a false mode."""
        if f.joined is None:
            real = f.real
            C, Q, powers = np.zeros((orders * len(f.shared), f.M), real), np.zeros((f.M, f.M), real), []
            for s, N, (x, _, _), L in zip(f.idx, f.N, f.c, f.dlog):
                P = [L]
                while len(P) < orders:
                    P.append(times(L, P[-1]))
                powers.append(P)
                W = inverse(np.polynomial.chebyshev.chebvander(x, N - 1)) / (real(1) + np.arange(N))[:, None] ** 4
                Q[s, s] += times(W.T, W)
            for j, s in enumerate(f.idx[1:], 1):
                for r in range(orders):
                    row = C[orders * (j - 1) + r]
                    row[f.idx[j - 1]] += powers[j - 1][r][-1]
                    row[s] -= powers[j][r][0]
                    row /= np.abs(row).max()
            K = times(inverse(Q), C.T)
            f.joined = np.eye(f.M, dtype=real) - times(times(K, inverse(times(C, K))), C)
        return f.joined


FLOWS = {}


def flow(n, X1, N, outer, real=float):
    X1 = min(0.5, math.exp(round(math.log(X1) * 4) / 4))
    key = (n, X1, N, outer, real)
    if key not in FLOWS:
        FLOWS[key] = Flow(*key)
    return FLOWS[key]


def tableau():
    from scipy.integrate._ivp import dop853_coefficients as dc
    return dc.A[:12, :12], dc.B, dc.E3, dc.E5


def evolve(f, H, S, rtol):
    """H after the time S, and the steps taken (Dormand and Prince, order 8)"""
    A, B, E3, E5 = tableau()
    t, dt, steps, y = 0.0, min(S, 0.01), [], H.astype(f.real)
    K = np.empty((13, f.M), f.real)
    K[0] = f.rhs(y)
    for _ in range(20000):
        if t >= S * (1 - 1e-13):
            return y, steps
        dt = min(float(dt), S - t, STEP)
        for i in range(1, 12):
            K[i] = f.rhs(y + dt * (A[i, :i] @ K[:i]))
        new = y + dt * (B @ K[:12])
        K[12] = f.rhs(new)
        scale = rtol / 100 + rtol * np.maximum(np.abs(y), np.abs(new))
        a, b = (((E @ K) / scale) ** 2 for E in (E5, E3))
        err = dt * a.sum() / math.sqrt((a.sum() + 0.01 * b.sum()) * f.M) if a.any() or b.any() else 0.0
        if not np.isfinite(err) or np.abs(y).max() > 1e3:
            dt *= 0.2
            if dt < 1e-9:
                break
            continue
        if err < 1:
            t += dt
            steps.append(dt)
            y = new
            K[0] = K[12]
        dt *= min(4, max(0.2, 0.9 * err ** (-1 / 8))) if err > 0 else 4
    raise RuntimeError("the flow stopped")


def tangent(f, H, steps):
    """H and the derivative of the discrete map along the given steps"""
    A, B, _, _ = tableau()
    Z = np.c_[H.astype(f.real), np.eye(f.M, dtype=f.real)]
    for dt in steps:
        K = []
        for i in range(12):
            K.append(f.rhs(Z + dt * sum(A[i, j] * K[j] for j in range(i) if A[i, j]) if i else Z))
        Z = Z + dt * sum(B[j] * K[j] for j in range(12) if B[j])
    return Z[:, 0], Z[:, 1:]


# a stored state on outgoing cones


class Rays:
    """H(s, X) of a stored state for X in [0, 1]. The state's own nodes end short of the light cone: its equations carry the
    fields to xi = 0.988, and polynomials in xi from there to the light cone at xi = 1."""

    POINTS, END = 24, 0.988

    def __init__(o, path):
        import reversal_core as rc
        from scipy.integrate import solve_ivp
        from scipy.interpolate import CubicSpline
        Q, rt_limit, rs, _ = rc.readers()
        from rt_shoot_check import Eqs, unpack_z
        st = rt_limit.load_state(path)
        o.D, o.n, o.mu, o.Delta, o.M = st["D"], st["D"] - 2, st["mu"], st["Delta"], st["M"]
        o.h, o.a, o.fourier = o.Delta / 2, o.Delta / (4 * np.pi), rs.fourier
        o.size = float(np.abs(chain().anti(rs.fourier(st["f"]["d4"][0.0], 2 * np.pi * np.arange(chain().NQ) / chain().NQ, True) / 2)).max())
        t = 2 * np.pi * np.arange(Q.NQ) / Q.NQ
        k = o.k = np.fft.fftfreq(Q.NQ, 1 / Q.NQ)
        lapse = np.exp(-0.5 * Q.trig(Q.antiderivative(st["f"]["d3"][0.0]), t, 2 * np.pi))
        o.lapse = np.fft.fft(lapse) / Q.NQ
        T = np.fft.ifft(o.lapse / (o.a - 1j * k)).real * Q.NQ
        dlnT = -lapse / T  # d ln T / dt
        F = -rs.fourier(st["f"]["d4"][0.0], t, True) / 2 * T / lapse
        c = np.fft.fft(F * dlnT / math.sqrt(2) * np.exp(-0.5j * t)) / Q.NQ
        o.cphi = c / (1j * (k + 0.5))
        x, o.w, o.Dz = cheb(o.POINTS)
        o.z, o.I = x, integral(o.Dz)
        z = (x + 1) / 2
        head, parts = rs.read(path)
        cen, node, _, mu = unpack_z(head, parts)
        eq = Eqs(head["D"], mu, head["M"])
        ends = [0.0] + list(head["nodes"]) + [o.END]
        o.seg = []
        for i, (a, b) in enumerate(zip(ends[:-1], ends[1:])):
            xs = a + (b - a) * z
            if i == 0:
                y = np.array([np.zeros((7, o.M))] + [eq.centre(cen, v)[0].reshape(7, -1) for v in xs[1:]])
            else:
                sol = solve_ivp(eq.rhs, (a, b), node[i - 1].ravel(), method="DOP853", rtol=1e-12, atol=1e-13, t_eval=xs)
                y = sol.y.T.reshape(-1, 7, o.M)
            o.seg.append((xs, y))
        u = Q.cone_rt(st)
        t = 2 * np.pi * np.arange(-Q.NQ, 3 * Q.NQ) / Q.NQ
        s = -np.concatenate([u.u + i * o.h for i in (1, 0, -1, -2)])
        o.clock = CubicSpline(s - s[Q.NQ], t)  # the time at which the light cone has the radius e^-s

    def start(o, t0):
        """lapse at the center and phi there"""
        return float((np.exp(1j * t0 * o.k) @ o.lapse).real) * math.exp(-o.a * t0), float((np.exp(1j * t0 * (o.k + 0.5)) @ o.cphi).real)

    def ray(o, t0):
        """segments of ln r (r in the first) and H on the outgoing cone that leaves the center at t0"""
        mu, n = o.mu, o.n
        lapse, phi = o.start(t0)
        L, seg = math.log(lapse / mu), []
        for i, (xs, y) in enumerate(o.seg):
            c = (xs[-1] - xs[0]) / 2
            plus, qv = np.empty(len(xs)), np.zeros(len(xs))
            for j, x in enumerate(xs):
                if x == 0:
                    plus[j] = mu
                    continue
                at = np.array([(t0 + math.log1p(x) / mu) % (4 * np.pi)])
                plus[j] = mu - x * o.fourier(y[j][1], at, False)[0]
                qv[j] = x * o.fourier(y[j][5], at, True)[0] / plus[j]
            if i == 0:
                g = np.zeros(len(xs))
                g[1:] = (plus[1:] / (mu * (1 + xs[1:])) - 1) / xs[1:]
                g[0] = np.polyfit(xs[1:7], g[1:7], 5)[-1]
                with np.errstate(divide="ignore"):
                    lr = L + np.log(xs) + o.I @ (g * c)
            else:
                lr = L + o.I @ (plus / (xs * mu * (1 + xs)) * c)
            L = lr[-1]
            seg.append((xs, lr, qv / math.sqrt(2)))
        xs, lr, w = seg[-1]
        fit = np.polynomial.chebyshev
        x1 = xs[-1] + (1 - xs[-1]) * (o.z + 1) / 2
        z1 = 2 * (x1 - xs[0]) / (xs[-1] - xs[0]) - 1
        seg.append((x1, fit.chebval(z1, fit.chebfit(o.z, lr, 14)), fit.chebval(z1, fit.chebfit(o.z, w, 14))))
        cone, out = seg[-1][1][-1], []
        for i, (xs, lr, w) in enumerate(seg):
            key = lr - cone
            if i == 0:
                key = np.r_[0.0, np.exp(key[1:])]
                p = np.r_[0.0, w[1:] / key[1:]]
                p[0] = np.polyfit(key[1:8], p[1:8], 6)[-1]
                f = phi + o.I @ (p * (o.Dz @ key))
            else:
                f = phi + o.I @ (w * (o.Dz @ key))
            phi = f[-1]
            out.append((key, f + 2 / n * w))
        o.end = cone, phi  # ln r and phi on the light cone
        return out

    def __call__(o, s, X):
        """H at the clock s, at the points X"""
        seg = o.ray(float(o.clock(s)) - math.log(2) / o.mu)
        out, lx = np.empty(len(X)), np.log(np.maximum(X, 1e-300))
        for i, (key, H) in enumerate(seg):
            lo, hi = key[0], key[-1]
            q = X if i == 0 else lx
            m = (q <= hi) if i == 0 else (lx > lo) & (lx <= hi)
            if i == 1:
                m |= (X > seg[0][0][-1]) & (lx <= hi)
            if i == len(seg) - 1:
                m |= lx > hi
            if m.any():
                out[m] = bary(invert(o.z, o.w, o.Dz, key, np.clip(q[m], lo, hi)), o.z, o.w, H)
        return out


class Saved:
    """H(s, X) of a solution of solver/newmath/flow_period: H at Chebyshev points inside ln X = -x1 and its Taylor coefficients in
    ln X at the light cone, on S pieces of the half period. Between the starts of the pieces the flow carries it on."""

    M = ""
    FINE_GRID = (24, 24)

    def __init__(o, path):
        words = iter(open(path).read().split())
        take = lambda kind=float: kind(next(words))
        assert take(str) == "flow" and take(int) == 1, path
        o.n = take() + take()
        o.h, S = take() + take(), take(int)
        n0, nn, nf, jn = (take(int) for _ in range(4))
        wn, wf, o.x1, o.xs, k = take(), take(), take(), take(), take(int)
        o.D, o.seg = o.n + 2, []
        for _ in range(S):
            j, mm = take(int), take(int)
            u = np.array([take() + take() for _ in range(mm)])
            edge = -o.x1 - np.concatenate([[0.0], np.cumsum([wn if i < jn else wf for i in range(j)])])
            inner, cone = np.r_[u[:-k - 1], np.polynomial.polynomial.polyval(-o.x1 / o.xs, u[-k - 1:])], u[-k - 1:]
            doms, at = [(None, math.exp(edge[j]), inner[:n0])], n0 - 1
            for i in range(j - 1, -1, -1):
                N = nn if i < jn else nf
                doms.append((edge[i + 1], edge[i], inner[at:at + N]))
                at += N - 1
            assert at == len(inner) - 1, path
            o.seg.append((doms, cone))
        c = o.trace()
        from scipy.interpolate import CubicSpline
        around = CubicSpline(np.r_[c["s"], c["s"] + o.h, 2 * o.h], np.r_[c["center"], -c["center"], c["center"][0]])
        o.size = float(np.abs(around(np.linspace(0, 2 * o.h, 200001))).max())

    def piece(o, j, X):
        """H at the start of piece j"""
        doms, cone = o.seg[j]
        out, l = np.empty(len(X)), np.log(np.maximum(X, 1e-300))
        for a, b, H in doms:
            m = (X <= b) if a is None else (l > a) & (l <= b + 1e-14)
            if m.any():
                x, w, _ = cheb(len(H))
                out[m] = bary(X[m] / b * 2 - 1 if a is None else (l[m] - a) / (b - a) * 2 - 1, x, w, H)
        m = l > -o.x1
        out[m] = np.polynomial.polynomial.polyval(l[m] / o.xs, cone)
        return out

    def own(o, j):
        """a grid of this program that fits piece j, and H on it"""
        g = flow(o.n, 0.02, *o.FINE_GRID)
        for _ in range(6):
            g2 = flow(o.n, g.core(o.piece(j, g.X)) * FINE, *o.FINE_GRID)
            if g2 is g:
                break
            g = g2
        return g, o.piece(j, g.X)

    def __call__(o, s, X):
        S, turn = len(o.seg), math.floor(s / o.h + 1e-12)
        t = (s - turn * o.h) / (o.h / S)
        j = min(S - 1, math.floor(t + 1e-9))
        if abs(t - j) < 1e-9:
            H = o.piece(j, X)
        else:
            g, H = o.own(j)
            H = g.interp(evolve(g, H, (t - j) * o.h / S, 1e-12)[0], X)
        return H * (-1) ** turn

    def trace(o, sub=16):
        """along half a period: the clock, sqrt2 phi at the center and on the light cone, and d(time at the center)/ds times e^s"""
        S, rows = len(o.seg), []
        for j in range(S):
            g, H = o.own(j)
            for i in range(sub):
                G = np.exp(g.lnG @ (g.p @ H) ** 2)
                rows.append(((j + i / sub) * o.h / S, math.sqrt(2) * H[0], math.sqrt(2) * (g.phi @ H)[-1], 2 / (g.avg @ G)[-1]))
                if i < sub - 1:
                    H = evolve(g, H, o.h / S / sub, 1e-11)[0]
        o.along = dict(zip(("s", "center", "cone", "time"), np.array(rows).T))
        return o.along


def invert(z, w, D, key, q):
    """where the increasing function key on the points z has the values q"""
    x, d = np.interp(q, key, z), D @ key
    for _ in range(50):
        step = (bary(x, z, w, key) - q) / bary(x, z, w, d)
        x = np.clip(x - step, -1, 1)
        if np.abs(step).max() < 1e-14:
            break
    return x


def solution(path):
    return Rays(path) if path.endswith(".rts") else Saved(path)


def chain():
    import reversal_chain
    return reversal_chain


# the map of half a period


def pieces(n, h, start, grid):
    """the grids and H at the starts of the pieces"""
    S, N, outer, _, _ = grid
    f, H = [], []
    for j in range(S):
        g = flow(n, 0.02, N, outer)
        for _ in range(6):
            y = start(j * h / S, g.X)
            g2 = flow(n, g.core(y) * FINE, N, outer)
            if g2 is g:
                break
            g = g2
        f.append(g)
        H.append(start(j * h / S, g.X))
    return f, H


def factors(f, H, h, grid):
    """the linearized maps from piece to piece with the sign of the DSS symmetry, the misses at the joints, dH/ds at the ends"""
    S, _, _, keep, rtol = grid
    Zs, miss, end = [], [], []
    for j in range(S):
        k = (j + 1) % S
        sign = 1.0 if k or MUT == "sign" else -1.0
        _, steps = evolve(f[j], H[j], h / S, rtol)
        y, Z = tangent(f[j], H[j], steps)
        J = f[j].interp(np.c_[y, f[j].rhs(y), Z], f[k].X) if f[j] is not f[k] else np.c_[y, f[j].rhs(y), Z]
        Zs.append(sign * J[:, 2:])
        miss.append(sign * J[:, 0] - H[k])
        end.append(sign * J[:, 1])
    return Zs, miss, end


def closing(f, H, h, Zs, end, hold=False, eps=1e-3, ridge=1e-15):
    """the least-squares step for H on all pieces and h as a function of the misses, with a small weight on rough functions. It
    joins the pieces and leaves h close to where it was: the joints hardly depend on h. hold keeps h exactly."""
    from scipy.linalg import cho_factor, cho_solve
    at = np.cumsum([0] + [g.M for g in f])
    T, S = at[-1], len(f)
    A = np.zeros((T + 1, T + 1))
    for j in range(S):
        k = (j + 1) % S
        J, K = slice(at[j], at[j + 1]), slice(at[k], at[k + 1])
        A[K, J] += Zs[j]
        A[K, K] -= np.eye(f[k].M)
        A[K, T] = 0 if hold else end[j] / S
    A[T, :at[1]] = f[0].rhs(H[0]) * np.gradient(np.log(f[0].X + 0.02))
    C = A.T @ A
    for j in range(S):
        J = slice(at[j], at[j + 1])
        C[J, J] += eps ** 2 * f[j].weight()
    C[np.diag_indices(T + 1)] += ridge * C.diagonal().max()
    c = cho_factor(C, overwrite_a=True, check_finite=False)

    def step(H, h, miss):
        b = np.zeros(T + 1)
        for j in range(S):
            k = (j + 1) % S
            b[at[k]:at[k + 1]] = -miss[j]
        x = cho_solve(c, A.T @ b)
        return [y + x[at[j]:at[j + 1]] for j, y in enumerate(H)], h + x[T]

    return step


def misses(f, H, h, rtol):
    S, out = len(f), []
    for j in range(S):
        k = (j + 1) % S
        y, _ = evolve(f[j], H[j], h / S, rtol)
        out.append((1 if k else -1) * (y if f[j] is f[k] else f[j].interp(y, f[k].X)) - H[k])
    return out


def qr(A):
    if A.dtype.char != "g":
        return np.linalg.qr(A)
    Q, R = np.linalg.qr(A.astype(float))
    Q = Q.astype(A.dtype)
    for _ in range(3):  # Gram-Schmidt from the double result
        for j in range(Q.shape[1]):
            for _ in range(2):
                Q[:, j] -= Q[:, :j] @ (Q[:, :j].T @ Q[:, j])
            Q[:, j] /= np.sqrt(Q[:, j] @ Q[:, j])
        R = np.triu(times(Q.T, A))
        Q = solve_upper(A, R)
    return Q, R


def solve_upper(A, R):
    """A R^-1"""
    Q = np.zeros_like(A)
    for j in range(R.shape[1]):
        Q[:, j] = (A[:, j] - Q[:, :j] @ R[:j, j]) / R[j, j]
    return Q


def spectrum(f, Zs, h, keep, count, size=30, turns=12, seed=0):
    """(rate, phase) of the largest multipliers of the product of the factors. The product is never formed: its norm is 1e10
    times the wanted ones. A subspace is carried round, and its small matrix is solved with 50 digits. In the outer domain
    coefficients up to `keep` count, weighted by 3^k: functions that are analytic beyond the light cone."""
    import mpmath as mp
    w, A = f[0].real(3) ** np.arange(keep + 1), []
    for j, Z in enumerate(Zs):
        a, b = f[j].idx[-1].start, f[(j + 1) % len(f)].idx[-1].start
        if KINKS:
            Z = times(f[(j + 1) % len(f)].smooth(KINKS), Z)
        Y = np.c_[Z[:, :a], times(Z[:, a:], f[j].cv[:, :keep + 1]) / w]
        A.append(np.r_[Y[:b], times(w[:, None] * f[(j + 1) % len(f)].cw[:keep + 1], Y[b:])])
    Q = qr(np.random.default_rng(seed).standard_normal((A[0].shape[1], size)).astype(f[0].real))[0]
    for _ in range(turns):
        Q0, Rs = Q, []
        for Z in A:
            Q, R = qr(times(Z, Q))
            Rs.append(R)
    with mp.workdps(50):
        exact = lambda A: mp.matrix([[mp.mpf(float(v)) + mp.mpf(float(v - f[0].real(float(v)))) for v in r] for r in A])
        T = mp.eye(size)
        for R in Rs:
            T = exact(np.triu(R)) * T
        E = mp.eig(exact(times(Q0.T, Q)) * T, left=False, right=False)
        out = sorted(((float(mp.log(abs(v))) / h, float(mp.arg(v))) for v in E if v != 0), reverse=True)
    if "norm" in KW:
        print(f"   norm: log10 of the largest singular value of the half-period map {norm(A) / math.log(10):.3f}, of the largest multiplier {out[0][0] * h / math.log(10):.3f} (K = the ratio)", flush=True)
    return out[:count]


def norm(A, turns=40):
    """ln of the largest singular value of the product of the matrices A (the first one applied first), by the power method with
    the size carried in a logarithm"""
    v = np.random.default_rng(1).standard_normal(A[0].shape[1]).astype(float)
    for _ in range(turns):
        v /= np.linalg.norm(v)
        x, size = v, 0.0
        for Z in A:
            x = np.asarray(Z, float) @ x
            size += math.log(np.linalg.norm(x))
            x /= np.linalg.norm(x)
        for Z in reversed(A):
            x = np.asarray(Z, float).T @ x
            x /= np.linalg.norm(x)
        v = x
    return size


def show(E, h):
    return " ".join(f"{r:.4f}" + ("" if abs(p) < 1e-6 else "-" if abs(abs(p) - math.pi) < 1e-6 else f"({p / h:+.3f}i)") for r, p in E)


def solve(path, grid, shift=0.0, seed=0):
    """the state, h, the joints before and after closing, the light cone's rate, the spectrum. --real=long repeats the closed
    orbit, its linearization and the spectrum with 19 digits."""
    o = solution(path)
    f, H = pieces(o.n, o.h, o, grid)
    h, rtol = o.h + shift, grid[4]
    Zs, miss, end = factors(f, H, h, grid)
    joint = max(np.abs(v).max() for v in miss)
    step = closing(f, H, h, Zs, end, hold=shift != 0)
    H, h = step(H, h, miss)
    for _ in range(3 if shift else 0):  # a moved h needs more than one step
        Zs, miss, end = factors(f, H, h, grid)
        H, h = closing(f, H, h, Zs, end, hold=True)(H, h, miss)
    if KW.get("real") == "long":
        X1 = [float(g.X1) for g in f]
        f = [flow(o.n, v, grid[1], grid[2], LONG) for v in X1]
        H, grid = [y.astype(LONG) for y in H], grid[:4] + (float(KW.get("rtol", 1e-15)),)
        for i in range(4):
            miss = misses(f, H, h, grid[4])
            print(f"   long double, joints {max(np.abs(v).max() for v in miss):.1e}, h moved by {float(h - o.h):.1e}", flush=True)
            H, h = step(H, h, miss)
    Zs, miss, end = factors(f, H, h, grid)
    after = max(np.abs(v).max() for v in miss)
    cone = float(np.mean([g.cone(y) for g, y in zip(f, H)]))
    if "save" in KW:
        np.savez(KW["save"], Z=np.array(Zs + [None], dtype=object)[:-1], H=np.array(list(H) + [None], dtype=object)[:-1], X1=[float(g.X1) for g in f], h=h, par=[o.D, grid[1], grid[2]])
    for keep in KW.get("keep", "").split(","):
        if keep:
            print("   keep", keep, show(spectrum(f, Zs, h, int(keep), 16, seed=seed), h), flush=True)
    return o, float(h), float(joint), float(after), cone, spectrum(f, Zs, h, grid[3], 24, seed=seed)


FIELDS = ["solution", "D", "grid", "rank", "rate", "phase", "period", "size", "harmonics", "cone_rate", "joint_before", "joint_after", "h_shift"]


def rates(path, k):
    name = KW.get("grid", "a")
    grid = GRIDS[name] if name in GRIDS else tuple(int(v) for v in name.split(",")[:4]) + (float(name.split(",")[4]),)
    shift, t = float(KW.get("shift", 0)), time.time()
    o, h, before, after, cone, E = solve(path, grid, shift)
    rows = [dict(zip(FIELDS, (k, f"{o.D:.10g}", name, i, f"{r:.6f}", f"{p:.6f}", f"{2 * o.h:.10g}", f"{o.size:.8g}", o.M, f"{cone:.6f}", f"{before:.1e}", f"{after:.1e}", f"{h - o.h:.2e}")))
            for i, (r, p) in enumerate(E, 1)]
    if "out" in KW:
        with open(KW["out"], "w", newline="") as g:
            w = csv.DictWriter(g, FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"solution {k} D {o.D:.6g} grid {name} period {2 * o.h:.8f} (h moved by {h - o.h:.1e}) joints {before:.0e} to {after:.0e}, light cone's rate {cone:.4f}, {time.time() - t:.0f} s")
    print("  ", show(E, h), flush=True)
    return 0


# the half-turn rule


def phase(nu, z):
    """arg H1_nu(z) + pi nu, continuous in nu and going to -pi/2 as nu -> -infinity: the phase of J_-nu at z"""
    from scipy.special import jv, yv
    a = abs(nu)
    if a > 1.8 * z + 4:
        arg = -math.pi / 2
    else:
        x = np.linspace(max(1e-3, 0.05 * min(a, z)), z, 1500)
        q = np.unwrap(np.arctan2(yv(a, x), jv(a, x)))
        arg = q[-1]
    return arg + math.pi * max(nu, 0.0)


class Wave:
    """the wave on the static region for a solution with this period and this size at the center"""

    def __init__(o, D, period, size):
        n, o.h = D - 2, period / 2
        o.w0 = 2 * math.atanh(1 / math.sqrt(D - (1.5 if MUT == "boost" else 1)))
        o.z = math.sqrt(2.0 if MUT == "mass" else 2 - n / 4) * chain().distance(size, period, D)
        o.mu = n * o.h / (2 * o.w0)
        o.at0 = phase(o.mu, o.z)

    def turns(o, rate):
        """half turns by which the wave of a perturbation with this rate lags behind the solution's own"""
        return (o.at0 - phase(o.mu - rate * o.h / o.w0, o.z)) / math.pi

    def rate(o, target):
        """the rate at which the lag is target(rate)"""
        from scipy.optimize import brentq
        lo, hi = 0.02, (o.mu + 1.2 * o.z) * o.w0 / o.h
        g = lambda v: o.turns(v) - target(v)
        return brentq(g, lo, hi) if g(lo) * g(hi) < 0 else math.nan


def ruled(o, k):
    """the rule's rates of the growing modes of solution k. The top mode has the extra turn read off at D 4."""
    if MUT == "turn":  # a whole turn per mode
        return [o.rate(lambda v: 2 * j - 1 + ODD) for j in range(1, 2 * k)]
    return [o.rate(lambda v: j + (ODD if j % 2 else EVEN) + (0.32 * max(v - 2.455, 0) if j == 2 * k - 1 else 0)) for j in range(1, 2 * k)]


def size_period(path):
    if not path.endswith(".rts"):
        o = Saved(path)
        return o.D, 2 * o.h, o.size
    Q, rt_limit, rs = chain().modules()
    st = rt_limit.load_state(path)
    f = rs.fourier(st["f"]["d4"][0.0], 2 * np.pi * np.arange(chain().NQ) / chain().NQ, True) / 2
    return st["D"], st["Delta"], float(np.abs(chain().anti(f)).max())


def forecast(listing, directory):
    """the rule's rates for the states of a listing (lines: solution path), written before their rates are computed. The rows of
    other states in the file stay."""
    rows = []
    for line in open(listing):
        k, path = line.split()
        D, period, size = size_period(os.path.join(directory, path))
        L = ruled(Wave(D, period, size), int(k))
        rows += [(k, f"{D:.10g}", f"{period:.10g}", f"{size:.8g}", j, f"{v:.4f}") for j, v in enumerate(L, 1)]
        print(f"solution {k} D {D:.6g}: " + " ".join(f"{v:.3f}" for v in L), flush=True)
    new = {r[:2] for r in rows}
    old = [r for r in csv.reader(open(FORECAST))][1:] if os.path.exists(FORECAST) else []
    with open(FORECAST, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "D", "period", "size", "j", "rate"])
        w.writerows([r for r in old if tuple(r[:2]) not in new] + rows)
    return 0


# the core: the self-similar solution of a constant rate with a regular center, and its perturbations


def exponent(n, F, rate):
    """gamma of the tail (r/T)^gamma of a perturbation e^(rate tau), None where it no longer oscillates"""
    a, b, c = F * F - 1, n * F * F - 2 * rate, 2 * n * F * F - rate * rate
    d = b * b - 4 * a * c
    return complex(-b / 2 / a, math.sqrt(-d) / 2 / a) if d < 0 else None


def core_tail(n, F, rate, x1=6.0):
    """complex amplitudes A and B of the tails of y - 1 and of its perturbation against ln(r/T_c), T_c the time at which the center had the
    field of the point, and what the fits miss. The perturbation is taken at fixed r and phi."""
    from scipy.integrate import solve_ivp

    def rhs(l, Y):
        x = math.exp(l)
        P, L, g, psi, chi, M, dg, _ = Y
        G = math.exp(L)
        c, v = (n - 1) * G - n / 2 * g, x - g / 2
        hp = (F / math.sqrt(2) + P * c / n) / v
        e = (-rate * (psi + 2 / n * x * chi) + 0.5 * dg * hp + chi * c / n + P * ((n - 1) * G * M - n / 2 * dg) / n) / v
        return [n / 2 * (hp - (n + 2) / n * P), 2 * x * x * P * P, (n - 1) * (G - g), x * chi, n / 2 * (e - (n + 2) / n * chi),
                4 * x * x * P * chi, (n - 1) * (G * M - dg), x * P]

    x0 = math.log(1e-6)
    s = solve_ivp(rhs, (x0, x1), [-F / math.sqrt(2), 0, 1, 1, rate, 0, 0, 0], method="DOP853", rtol=1e-12, atol=1e-15, dense_output=True)
    l = np.linspace(x0, x1, 8000)
    P, L, g, psi, chi, M, dg, f = s.sol(l)
    G, T = np.exp(L), math.sqrt(2) * f / F
    y, z = (n - 1) * (G / g - 1), l - T
    dy = ((n - 1) * G / g * (M - dg / g) + np.gradient(y, z) * math.sqrt(2) * psi / F) * np.exp(rate * T)
    hi = min(8.0, z[-1] - 0.5, 16 / abs(exponent(n, F, 0.0).real))  # further out the tail sinks under the rounding
    m = (z > hi - 2) & (z < hi)

    def amplitude(q, e):
        C, v = np.c_[np.cos(e.imag * z[m]), -np.sin(e.imag * z[m])], q[m] * np.exp(-e.real * z[m])
        c = np.linalg.solve(C.T @ C, C.T @ v)
        return complex(*c), float(np.sqrt(np.mean((C @ c - v) ** 2)))

    e = exponent(n, F, rate)
    A, miss = amplitude(y - 1, exponent(n, F, 0.0))
    B, miss_b = amplitude(dy, e) if e else (None, math.nan)
    return A, B, miss / abs(A), miss_b


SHIFTS = {}


def shift(n, F):
    """[arg B(rate) - arg A]/pi in half turns as a function of the rate, and arg A. At rate 1 B is 0 and changes sign: that is a
    shift of the time of the singularity. Beyond the last rate the tail does not oscillate."""
    if (n, F) not in SHIFTS:
        from scipy.interpolate import CubicSpline
        v, q = [], []
        for rate in np.r_[0.05, np.arange(0.15, 6, 0.1)]:
            A, B, _, _ = core_tail(n, F, rate)
            if B is None:
                break
            t = math.remainder(np.angle(B) - np.angle(A), 2 * math.pi) / math.pi
            v.append(rate)
            q.append(t % 1 if not q else t + round(q[-1] - t))
        SHIFTS[n, F] = CubicSpline(v, q), v[-1], float(np.angle(A))
    return SHIFTS[n, F]


class Wall:
    """the wave at the center's own distance rho0 from the origin of the boost, where the solution's wave is steady"""

    def __init__(o, D, period, rho0):
        o.n, o.h, o.w0 = D - 2, period / 2, 2 * math.atanh(1 / math.sqrt(D - 1))
        o.eta = math.asinh(math.sqrt(o.n) * o.h / (o.w0 * rho0))
        o.F = 1 / math.tanh(o.eta)
        o.mu, o.z = o.n * o.h / 2 / o.w0, math.sqrt(2.0 if MUT == "mass" else 2 - o.n / 4) * rho0
        o.shift, o.top, o.A = shift(o.n, o.F)
        o.at0 = phase(o.mu, o.z)
        o.gap = ((o.at0 + o.A) / 2 / math.pi + 0.5) % 1 - 0.5  # turns

    def turns(o, rate):
        return (o.at0 - phase(o.mu - rate * o.h / o.w0, o.z)) / math.pi

    def rates(o):
        """every rate at which the wave's lag is the core's shift modulo half a turn"""
        from scipy.optimize import brentq
        v = np.linspace(0.05, o.top, 400)
        q = np.array([o.turns(u) - o.shift(u) for u in v])
        return [(j, brentq(lambda u: o.turns(u) - o.shift(u) - j, v[i], v[i + 1])) for i in range(len(v) - 1)
                for j in range(1, 30) if (q[i] - j) * (q[i + 1] - j) < 0]


def center_path(o):
    """the center during one rest: its distance and boost angle from the origin that the light cone fixes, and its rate"""
    n, s = o.n, math.sqrt(o.n + 1)
    d = n * o.h / 2
    t, lT, f, ray, half = along_saved(o) if isinstance(o, Saved) else along_state(o)
    F = np.gradient(f, t) / np.gradient(lT, t)
    i = np.where(F[:-1] * F[1:] < 0)[0]
    i = i[t[i] > half / (2 * np.pi)]
    a, b = i[0] + 1, i[1] + 1
    up = np.sign(f[b] - f[a])
    u, lr, fc = ray(t[a] - half, t[b])
    fc = up * fc
    g = -np.gradient(fc, lr)
    rest = (g > 0.97) & (u > t[a] - half / 2)
    origin = np.median((lr + fc)[rest]) + d * s / n
    X, Y = math.sqrt(n) * (lT[a:b] - origin), math.sqrt(n) * up * f[a:b] + d * s / math.sqrt(n)
    return (lT[a] - lT[a:b]) / (lT[a] - lT[b - 1]), np.sqrt(np.maximum(X * X - Y * Y, 0)), np.arctanh(np.clip(-Y / X, -1 + 1e-9, 1 - 1e-9)), np.abs(F[a:b]), g.max()


def along_state(o):
    """of a stored state, over three half periods: a clock, ln T and sqrt2 phi at the center, the same rays' ln r and sqrt2 phi on
    the light cone, and the length of half a period on that clock"""
    Q = len(o.k)
    t0 = 2 * np.pi * np.arange(Q) / Q
    T = np.fft.ifft(o.lapse / (o.a - 1j * o.k)).real * Q
    ph = math.sqrt(2) * (np.fft.ifft(o.cphi) * Q * np.exp(0.5j * t0)).real

    def ray(first, last):
        rows = []
        for u in np.linspace(first, last, 50):
            o.ray(u)
            rows.append((u, o.end[0], math.sqrt(2) * o.end[1]))
        return np.array(rows).T

    return (np.concatenate([t0 + 2 * np.pi * j for j in range(3)]), np.concatenate([np.log(T) - o.a * t0 - o.h * j for j in range(3)]),
            np.concatenate([ph * (-1) ** j for j in range(3)]), ray, 2 * np.pi)


def along_saved(o):
    """the same for a solution of flow_period, whose clock is s = -ln r on the light cone"""
    from scipy.interpolate import CubicSpline
    c = o.along
    s = np.concatenate([c["s"] + o.h * j for j in range(-2, 5)])
    sign = np.repeat([(-1.0) ** j for j in range(-2, 5)], len(c["s"]))
    center, cone, time = (CubicSpline(s, q) for q in (np.tile(c["center"], 7) * sign, np.tile(c["cone"], 7) * sign, np.tile(c["time"], 7)))
    t = np.arange(0, 3 * o.h, o.h / 4096)
    fine = np.arange(0, 4 * o.h + 1e-9, o.h / 4096)  # T = integral of time e^-s from s on, and T(s + h) = e^-h T(s)
    y = time(fine) * np.exp(-fine)
    I = np.concatenate([[0.0], np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(fine) - np.diff(np.gradient(y, fine)) * np.diff(fine) ** 2 / 12)])
    whole = I[4096] / (1 - math.exp(-o.h))

    def ray(first, last):
        u = np.linspace(first, last, 200)
        return u, -u, cone(u)

    return t, np.log(whole - I[:len(t)]), center(t), ray, o.h


PATH_FIELDS = ["solution", "D", "period", "size", "rho0", "spread", "cone_rate_max", "eta", "F", "F_solved", "gap"]


def path(state, k):
    """one row of the center's path, printed as CSV"""
    o = solution(state)
    at, rho, eta, F, g = center_path(o)
    mid = (at > 0.25) & (at < 0.75)
    r0 = float(np.median(rho[mid]))
    w = Wall(o.D, 2 * o.h, r0)
    i = int(np.argmin(np.where((at > 0.05) & (at < 0.95), np.abs(eta - w.eta), 9)))
    print(",".join([k, f"{o.D:.10g}", f"{2 * o.h:.10g}", f"{o.size:.8g}", f"{r0:.6f}", f"{np.ptp(rho[mid]) / r0:.4f}", f"{g:.4f}", f"{w.eta:.5f}", f"{w.F:.5f}", f"{F[i]:.5f}", f"{w.gap:.4f}"]), flush=True)
    return 0


# tables

PATHS = os.path.join(ROOT, "solver", "newmath", "growth_low_d_path.csv")
CORE = os.path.join(ROOT, "solver", "newmath", "growth_low_d_core.csv")


def read(name):
    return list(csv.DictReader(open(name)))


def collect(*files):
    """the runs of `rates` into the table: every number from -0.02 up, true or false. Rows of states that the files do not
    hold stay."""
    rows = []
    for name in sorted(files):
        for r in read(name):
            if float(r["rate"]) > -0.02:
                r["D"], r["solution"] = f"{float(r['D']):.6g}", int(r["solution"])
                rows.append(r)
    new = {(r["solution"], r["D"]) for r in rows}
    for r in read(CSV) if os.path.exists(CSV) else []:
        r["solution"] = int(r["solution"])
        if (r["solution"], f"{float(r['D']):.6g}") not in new:
            rows.append(r)
    rows.sort(key=lambda r: (r["solution"], float(r["D"]), r["grid"], int(r["rank"])))
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows")
    return 0


def slope(base, *pairs):
    """how each growing rate moves with the half period h: the slope of the rate against h from runs with --shift, and the
    rate's error that the error of h (--herr) leaves, slope times herr"""
    herr = float(KW.get("herr", 1e-12))

    def top(name):
        rows = [r for r in read(name) if abs(float(r["phase"])) < 1e-6]
        k = int(rows[0]["solution"])
        return sorted((float(r["rate"]) for r in rows), reverse=True)[:2 * k - 1]

    first = top(base)
    worst, ok = 0.0, True
    for shift, name in zip(pairs[::2], pairs[1::2]):
        other = top(name)
        if MUT == "rate":
            other[-1] += 10.0
        d = [(b - a) / float(shift) for a, b in zip(first, other)]
        print(f"shift {float(shift):.0e}: slope of each rate against h " + " ".join(f"{v:+.2f}" for v in d))
        worst = max(worst, max(abs(v) for v in d))
    err = worst * herr
    return 0 if verdict(err < 1e-9, f"the largest slope {worst:.2f} times the error of h {herr:.0e} leaves an error of {err:.1e} in a rate (bar 1e-9)") else 1


def modes():
    """for each state: the numbers that two grids give alike as (rate, phase, difference), without the choice of the light
    cone's ray, and what only one grid gives above the slowest of them"""
    runs = {}
    for r in read(CSV):
        runs.setdefault((r["solution"], float(r["D"])), {}).setdefault(r["grid"], []).append(r)
    out = {}
    for key, grids in runs.items():
        if len(grids) < 2:
            continue
        grids = dict(sorted(grids.items(), key=lambda g: "abedc".index(g[0]) if g[0] in "abcde" else 9))  # the two finest
        a, b = [[(float(r["rate"]), float(r["phase"])) for r in g] for g in list(grids.values())[:2]]
        if MUT == "grid":
            b = [(v * 1.004, q) for v, q in b]
        first = list(grids.values())[0][0]
        gauge, both, alone = float(first["cone_rate"]), [], []
        for v, q in a:
            near = [abs(v - u) for u, t in b if abs(math.remainder(q - t, 2 * math.pi)) < 0.02 and abs(v - u) < GRID_BAR * max(1, v)]
            (both if near else alone).append((v, q, min(near) if near else math.nan))
        real = [v for v in both if abs(v[1]) < 1e-6 and v[0] > 0.02 and abs(v[0] - gauge) > 3 * GRID_BAR]
        # the clock's shift and the field's constant have the rate 0, the choice of the ray the light cone's rate
        out[key] = dict(real=real, other=[v for v in both if abs(v[1]) > 1e-6 and v[0] > 0.02], alone=alone, gauge=gauge,
                        found=min((abs(v[0] - gauge) for v in both), default=9), row=first)
    return out


def table():
    ok, full, short, worst = True, 0, [], 0.0
    M = modes()
    for (k, D), m in sorted(M.items()):
        want = 2 * int(k) - 1
        L = sorted(v[0] for v in m["real"])
        worst = max([worst] + [v[2] for v in m["real"]])
        full += len(L) == want
        if len(L) != want:
            short.append((k, D, len(L)))
        ok &= len(L) <= want
        print(f"solution {k} D {D:<8g} {len(L)} of {want}  light cone {m['gauge']:.4f}{' (found)' if m['found'] < 3 * GRID_BAR else ''}  " + " ".join(f"{v:.4f}" for v in L)
              + (f"   repeated but not real and positive: {len(m['other'])}" if m["other"] else ""))
    print(f"{full} of {len(M)} states have all 2k - 1 real growing modes on two grids; fewer: " + ", ".join(f"solution {k} D {D:g} ({c})" for k, D, c in short))
    stored = [(r["solution"], float(r["D"]), float(r["lambda"])) for r in read(os.path.join(ROOT, "solver", "rt", "data", "rt_modes.csv")) if r["kind"] == "physical" and float(r["lambda"]) > 0]
    miss = [(min((abs(v[0] - l) for v in M[k, d]["real"]), default=9), k, d, l) for k, D, l in stored for d in [round(D, 5)] if (k, d) in M]
    ok &= verdict(bool(miss) and max(miss)[0] < 5e-4, f"{len(miss)} rates of rt_modes.csv, another program, are met within {max(miss)[0] if miss else 9:.1e} (bar 5e-4)")
    ok &= verdict(full >= 0.7 * len(M), f"at least 7 of 10 states show 2k - 1 modes, none more; the two grids differ by at most {worst:.1e}")
    return 0 if ok else 1


STATES = ((5, 4.0, "s5_4", ("s5_4_G2", "s5_4_G3")), (6, 7.0, "s6_7", ("s6_7", "s6_7_G2")), (6, 6.0, "s6_6", ("s6_6", "s6_6_G2")))


def other_rates(path):
    """the real rates of a .out file of the other program (multishoot's multipliers, double-double): phase 0, positive"""
    import re
    out = []
    for line in open(path):
        m = re.match(r"\s*rate ([+-][\d.]+) phase ([+-][\d.]+)", line)
        if m and abs(float(m[2])) < 1e-6 and float(m[1]) > 0.02:
            out.append(float(m[1]))
    return out


def versus(directory):
    """the settled rates of the table against the other program's rates of the same states, which a rate counts in when its
    two files (two solutions, two grids) give it within 1e-6. The lowest positive one is the light cone's own rate."""
    ok, M = True, modes()
    for k, D, name, files in STATES:
        a, b = (other_rates(os.path.join(directory, f + ".out")) for f in files)
        both = [x for x in a if any(abs(x - y) < 1e-6 for y in b)]
        if MUT == "other":
            both = [x + (1e-2 if i == 2 else 0) for i, x in enumerate(both)]
        cone, both = both[-1], both[:-1]
        mine = sorted((v[0] for v in M[str(k), D]["real"]), reverse=True)
        diff = [min((abs(v - x), x) for x in both) for v in mine]
        print(f"solution {k} D {D:g}: other program {len(both)} modes and the light cone's rate {cone:.6f}; table {len(mine)} settled")
        print("   other  " + " ".join(f"{x:.6f}" for x in both))
        print("   table  " + " ".join(f"{next((v for v, (d, x) in zip(mine, diff) if x == y), float('nan')):.6f}" for y in both))
        print("   miss   " + " ".join(f"{next((d for d, x in diff if x == y), float('nan')):.0e}" for y in both))
        print("   p      " + " ".join(f"{(D - 2) / 2 / cone - y / cone - 1:.1f}" for y in both))
        rule = sorted((float(r["rate"]) for r in read(FORECAST) if int(r["solution"]) == k and float(r["D"]) == D), reverse=True)
        if len(rule) == len(both):
            print("   rule   " + " ".join(f"{v:.4f}" for v in rule))
            print("   rule miss % " + " ".join(f"{100 * (v / y - 1):+.1f}" for v, y in zip(rule, both)))
        worst = max(d for d, _ in diff)
        ok &= verdict(worst < 1e-3 and len(mine) <= len(both), f"solution {k} D {D:g}: the {len(mine)} settled rates are the other program's, the largest difference {worst:.1e} (bar 1e-3)")
    return 0 if ok else 1


def sink(*logs):
    """the rate below which a run cannot settle: the factors carry the error of the joints (joint_after), so the multipliers move
    by N = joint_after * sigma_1, a rate by N / (exp(lam h) h), and the sink is the rate where that is 1e-3. A log of `rates
    --norm=1` gives sigma_1, the largest multiplier and the joints; the table gives the settled rates, which must lie above. p is the
    number of derivatives at the light cone that a rate needs (section 3 of the note)."""
    import re
    ok = True
    for path in logs:
        text = open(path).read()
        m = re.search(r"norm: log10 of the largest singular value of the half-period map ([\d.]+), of the largest multiplier ([\d.]+)", text)
        r = re.search(r"solution (\d+) D ([\d.]+) grid (\w) period ([\d.]+) .*joints [\d.e+-]+ to ([\d.e+-]+)", text)
        k, D, grid, period, joint = int(r[1]), float(r[2]), r[3], float(r[4]), float(r[5])
        h = period / 2
        N = joint * 10 ** float(m[1]) * (1e4 if MUT == "joint" else 1)
        lam = math.log(N / (1e-3 * h)) / h
        low = min(v[0] for v in modes()[str(k), D]["real"])
        print(f"solution {k} D {D:g} grid {grid}: sigma_1 1e{float(m[1]):.2f}, largest multiplier 1e{float(m[2]):.2f}, joints {joint:.0e}, h {h:.4f}, "
              f"noise {N:.2g}, sink {lam:.3f}, lowest settled rate {low:.4f}")
        lg = float(re.search(r"light cone's rate ([\d.]+)", text)[1])
        p = lambda v: (D - 2) / 2 / lg - v / lg - 1
        print(f"   p of the lowest settled rate {p(low):.1f}" + "".join(f", of {v} {p(float(v)):.1f}" for v in KW.get("lam", "").split(",") if v))
        ok &= verdict(lam < low, f"{os.path.basename(path)}: every settled rate is above the sink")
    return 0 if ok else 1


def score(given, name):
    """prints how far the given rates are from the solved ones, by D"""
    groups = {}
    for (k, D), m in sorted(modes().items()):
        want, solved = 2 * int(k) - 1, sorted(v[0] for v in m["real"])
        for j, v in given.get((k, D), {}).items():
            at = j - 1 - (want - len(solved))  # the slowest ones may be missing
            if 0 <= at < len(solved) and v == v:
                part = "3.25 to 3.4" if D < 3.41 else "3.4 to 5.4" if D < 5.45 else "5.45 to 7"
                groups.setdefault(("top" if j == want else "below", part), []).append((v / solved[at] - 1, k, D, j))
    for g, v in sorted(groups.items()):
        e = np.array([q[0] for q in v])
        far = max(v, key=lambda q: abs(q[0]))
        print(f"{name}, {g[0]} mode{'s below it' if g[0] == 'below' else ''}, D {g[1]}: {len(v)} rates, median miss {100 * np.median(np.abs(e)):.1f} %, largest {100 * far[0]:+.1f} % (solution {far[1]} D {far[2]:g} j {far[3]})")
    return groups


def lags(states):
    """what the solved lags have beyond j half turns, for odd, even and top modes by D"""
    at = {(r["solution"], float(f"{float(r['D']):.6g}")): (float(r["D"]), float(r["period"]), float(r["size"])) for r in read(FORECAST)}
    out = {}
    for (k, D), m in modes().items():
        L, want = sorted(v[0] for v in m["real"]), 2 * int(k) - 1
        for i, v in enumerate(L if (k, D) in at else []):
            j = i + 1 + want - len(L)
            part = next(name for top, name in ((3.45, "3.3 to 3.43"), (4.05, "3.5 to 4"), (4.6, "4.1 to 4.6"), (5.45, "4.7 to 5.4"), (9, "5.45 to 7")) if D < top)
            out.setdefault((part, "top" if j == want else "odd" if j % 2 else "even"), []).append(Wave(*at[k, D]).turns(v) - j)
    for (part, kind), v in sorted(out.items()):
        print(f"lag less j, D {part}, {kind} modes: {np.mean(v):.3f} ({min(v):.3f} to {max(v):.3f}, {len(v)})")


def rule():
    """the half-turn rule with its two constants against the solved rates"""
    given = {}
    for r in read(FORECAST):
        key = r["solution"], float(f"{float(r['D']):.6g}")
        given.setdefault(key, {})[int(r["j"])] = float(r["rate"])
        given[key]["at"] = (float(r["D"]), float(r["period"]), float(r["size"]))
    for key, g in given.items():
        w = g.pop("at")
        if MUT in ("mass", "turn", "boost"):
            g.update(enumerate(ruled(Wave(*w), int(key[0])), 1))
    groups = score(given, "the rule")
    lags(given)
    e = [(abs(q[0]), q[1], q[2], q[3]) for g, v in groups.items() if g[0] == "below" for q in v if 3.4 <= q[2] <= 6.5]
    far = [q for q in e if q[0] > 0.02]
    print(f"from D 3.4 to 6.5, modes below the top one: {len(e) - len(far)} of {len(e)} within 2 %; the others: " + ", ".join(f"solution {k} D {D:g} j {j} ({100 * v:.1f} %)" for v, k, D, j in sorted(far, key=lambda q: (q[1], q[2], q[3]))))
    print("forecast written before the runs, all of these within 2 %: " + ("MISSED" if far else "HELD"))
    low = [q[0] for q in e if q[2] <= 5]
    return 0 if verdict(max(low) < 0.03, f"from D 3.4 to 5 every mode below the top one is within 3 % of the rule (bar set after the table): largest miss {100 * max(low):.1f} % of {len(low)}") else 1


def core():
    """the rates from the period, the center's distance and the core's phase shift: no constant"""
    given, rows, gaps = {}, [], []
    P = read(PATHS)
    for name, ks in (("2", "2"), ("3 to 5", "345")):
        spread, rate = [float(r["spread"]) for r in P if r["solution"] in ks], [float(r["F_solved"]) / float(r["F"]) - 1 for r in P if r["solution"] in ks]
        print(f"solutions {name}: distance of the center constant within {100 * min(spread):.1f} to {100 * max(spread):.1f} % over the middle half of the rest; its rate at eta* against coth eta* {100 * min(rate):+.1f} to {100 * max(rate):+.1f} %")
    for D, F, what in ((4, 1.42, "least rate of solution 4"), (4, 1.925, "F*"), (4, 2.05, "its mean rate"), (3.5, 2.216, "mean rate added"), (4, 1.954, "mean rate added"), (5, 1.631, "mean rate added"), (6, 1.463, "mean rate added")):
        f, _, A = shift(D - 2.0, F)
        print(f"D {D:g} F {F} ({what}): shift at the rates 0.5 1.2 1.6 2.0 2.44 " + " ".join(f"{float(f(v)):.3f}" for v in (0.5, 1.2, 1.6, 2.0, 2.44)) + f"; -arg A/2 pi {(-A / 2 / math.pi) % 1:.3f}")
    for r in P:
        D, period, rho0 = (float(r[c]) for c in ("D", "period", "rho0"))
        w = Wall(D, period, rho0)
        gaps.append((w.gap, r["solution"], D))
        key = r["solution"], float(f"{D:.6g}")
        given[key] = {}
        for j, v in w.rates():
            given[key].setdefault(j, v)
            rows.append((r["solution"], f"{D:.6g}", f"{w.F:.4f}", f"{w.gap:.4f}", j, f"{v:.4f}"))
    if MUT is None:
        with open(CORE, "w", newline="") as f:
            c = csv.writer(f, lineterminator="\n")
            c.writerow(["solution", "D", "F", "gap", "j", "rate"])
            c.writerows(rows)
    g = [v[0] for v in gaps if 3.4 <= v[2] <= 6]
    print(f"gap of the solution's own wave, all {len(gaps)} states: {min(gaps)[0]:+.3f} (solution {min(gaps)[1]} D {min(gaps)[2]:g}) to {max(gaps)[0]:+.3f} (solution {max(gaps)[1]} D {max(gaps)[2]:g})")
    ok = verdict(max(abs(v + 0.25) for v in g) < 0.05, f"from D 3.4 to 6 the gap is near a quarter turn: {min(g):+.3f} to {max(g):+.3f} at {len(g)} states (bar 0.05)")
    if not os.path.exists(CSV):
        return 0 if ok else 1
    count = [max(L, default=0) - 2 * int(k) + 1 for (k, _), L in given.items()]
    print(f"modes the formula gives beyond 2k - 1: " + ", ".join(f"{c:+d} at {count.count(c)} states" for c in sorted(set(count))))
    groups = score(given, "the core's shift")
    e = [abs(q[0]) for a, v in groups.items() if a == ("below", "3.4 to 5.4") for q in v]
    return 0 if verdict(max(e) < 0.08, f"from D 3.4 to 5.4 every mode but the top one is within 8 % with no constant: largest miss {100 * max(e):.1f} %") and ok else 1


# the reversals: waves between the light cone and the core with the potential of REST_WAVE.md section 1

WALL = os.path.join(ROOT, "solver", "newmath", "growth_low_d_wall.csv")
BITS, MAP = 300, 3  # the points are dense at the light cone: x = (e^(MAP y) - 1)/(e^MAP - 1)
WAVES = {}


def wave_grid(N, hard):
    """on x = U/U_wall in [0, 1]: x, the operator of the free wave but for the mass, the integral from x to 1"""
    from flint import arb, arb_mat
    if (N, hard) not in WAVES:
        y = [(1 - (arb.pi() * i / (N - 1)).cos()) / 2 for i in range(N)]
        w = [arb((-1) ** i) / (2 if i in (0, N - 1) else 1) for i in range(N)]
        D = [[arb(0) if i == j else w[j] / w[i] / (y[i] - y[j]) for j in range(N)] for i in range(N)]
        for i in range(N):
            D[i][i] = -sum(D[i], arb(0))
        K = arb(MAP).exp() - 1
        x, dx = [((MAP * v).exp() - 1) / K for v in y], [MAP * (MAP * v).exp() / K for v in y]
        x[0], x[-1] = arb(0), arb(1)
        I = arb_mat([[arb(1 if j == 0 else 0) for j in range(N)]] + D[1:]).inv()
        I = [[arb(0) if j == 0 else I[i, j] * dx[j] for j in range(N)] for i in range(N)]
        D = [[v / dx[i] for v in D[i]] for i in range(N)]
        sign = 1 if hard else -1
        WAVES[N, hard] = (x, arb_mat([[(sign * D[-1][j] - x[i] * D[i][j]).mid() for j in range(N)] for i in range(N)]),
                          arb_mat([[(I[-1][j] - I[i][j]).mid() for j in range(N)] for i in range(N)]))
    return WAVES[N, hard]


def potential(c):
    """V(chi) = 1/(4 cosh^2 chi) - 2 (ln u)'', u = sqrt(cosh chi)(1 + sinh chi arctan sinh chi)"""
    from flint import arb
    if abs(float(c)) > 40:
        return arb(0)
    S, C = c.sinh_cosh()
    a = S.atan()
    u = 1 + S * a
    return 1 / (4 * C * C) - 2 * (1 / (2 * C * C) + (S * a + 1 + 1 / C**2) / u - ((C * a + S / C) / u) ** 2)


def waves(D, h, rho, slope=None, N=64, steps=240):
    """(index, sign of the multiplier) of the waves that repeat after the boost by w0 and are regular at the light cone. At the
    distance rho they vanish, or have the logarithmic derivative `slope`. U falls and V grows along a rest, U V = rho^2."""
    from flint import acb_mat, arb, arb_mat, ctx
    ctx.prec = BITS
    n, s, rho = arb(D) - 2, (arb(D) - 1).sqrt(), arb(rho)
    w0, d = ((s + 1) / (s - 1)).log(), n * arb(h) / 2
    x, free, J = wave_grid(N, slope is None)
    J = J * (rho * rho / 4)
    if slope is not None:
        free = free + arb_mat([[rho * slope if j == N - 1 else 0 for j in range(N)] for _ in range(N)])

    def L(t):
        V, Q = rho * t.exp(), arb_mat(N, N)
        for i in range(N):
            U, q = x[i] * rho * rho / V, 2 - n / 4
            for j in range(-3, 5):
                e = (w0 / 2 - j * w0).exp()
                q += 0 if MUT == "static" else potential((V * e - U / e) / 2 - d)
            Q[i, i] = q.mid()
        return (free + J * Q).mid()

    Z, dt = arb_mat(N, N, [int(i == j) for i in range(N) for j in range(N)]), w0 / steps
    now = L(arb(0))
    for i in range(steps):
        mid, new = L(dt * i + dt / 2), L(dt * (i + 1))
        k1 = now * Z
        k2 = mid * (Z + k1 * (dt / 2))
        k3 = mid * (Z + k2 * (dt / 2))
        Z = (Z + (k1 + 2 * k2 + 2 * k3 + new * (Z + k3 * dt)) * (dt / 6)).mid()
        now = new
    m = N - (slope is None)  # the value at a hard wall is 0
    E = acb_mat(arb_mat([[Z[i, j] for j in range(m)] for i in range(m)])).eig(algorithm="approx")
    real = [(float(e.real.mid()), -float(abs(e).log().mid()) / float(w0)) for e in E if float(abs(e).mid()) > 1e-30 and abs(float(e.imag.mid())) < 1e-9 * float(abs(e).mid())]
    return sorted((nu, 1 if r > 0 else -1) for r, nu in real)


def own_gap(D, period, rho0, N=76):
    """what is left of the gap between the solution's own wave and the core's tail when the waves pass the reversals, in turns:
    with the core's condition as a moved wall, and as a logarithmic derivative at rho0"""
    from scipy.optimize import brentq
    from scipy.special import jv, yv
    w = Wall(D, period, rho0)
    m, out = w.z / rho0, []
    to_zero = (0.5 + w.A / math.pi) % 1 - 1  # half turns from the core's phase at rho0 to the next zero inside
    lag = [(phase(w.mu, m * v) - w.at0) / math.pi - to_zero for v in np.linspace(0.2, 1, 81) * rho0]
    i = max(i for i in range(80) if lag[i] * lag[i + 1] <= 0)
    r = brentq(lambda r: (phase(w.mu, m * r) - w.at0) / math.pi - to_zero, *(rho0 * (0.2 + 0.01 * np.array([i, i + 1]))))
    e, size = 1e-4, lambda z: math.log(math.hypot(jv(w.mu, z), yv(w.mu, z)))
    slope = m * (size(w.z + e) - size(w.z - e) + math.tan(w.A) * (phase(w.mu, w.z + e) - phase(w.mu, w.z - e))) / 2 / e
    for at, c in ((r, None), (rho0, slope)):
        nu = min((v for v, sign in waves(D, w.h, at, c, N) if sign == (1 if MUT == "static" else -1)), key=lambda v: abs(v - w.mu))
        out.append((phase(nu, m * at) - phase(w.mu, m * at)) / 2 / math.pi)
    return w.gap, out


def passage():
    """phase and size of what passes a reversal and of what it reflects (PERIOD_CLOSURE.md section 3), at the frequency that the
    waves have where the reversal's line meets the wall"""
    import cmath
    from mpmath import gamma
    M, own, bad = modes(), [], False
    for r in read(PATHS):
        k, D, h, rho0 = r["solution"], float(r["D"]), float(r["period"]) / 2, float(r["rho0"])
        n = D - 2
        w0, d, m = 2 * math.atanh(1 / math.sqrt(D - 1)), n * h / 2 / rho0, math.sqrt(2 - n / 4)
        mu = n * h / 2 / w0

        def at(nu):
            O = cmath.sqrt(m * m - (nu / rho0) ** 2) * d - 1j * nu / rho0 * math.sqrt(1 + d * d)
            T = complex(gamma(1 - 1j * O) * gamma(-1j * O) / gamma(0.5 - 1j * O) ** 2 * (1.5 + 1j * O) / (1.5 - 1j * O))
            return cmath.phase(-T) / math.pi, abs(1 / cmath.sinh(math.pi * O))

        if 3.4 <= D <= 6:
            own.append((at(mu)[0] / 2, float(r["gap"]), k, D))
        key = (k, float(f"{D:.6g}"))
        if key in M and D in (3.5, 4.0, 5.0) and k in "34":
            q = [at(mu - v[0] * h / w0) for v in sorted(M[key]["real"])]
            print(f"solution {k} D {D:g}, modes 1 to {len(q)}: phase of what passes, half turns " + " ".join(f"{a:+.2f}" for a, _ in q) + "; size of what comes back " + " ".join(f"{b:.2f}" for _, b in q))
            steps = np.diff([a for a, _ in q[:-1]])
            bad |= bool(np.all(steps[:-1] * steps[1:] < 0))
    off = [a - g for a, g, _, _ in own]
    print(f"the solution's own wave, D 3.4 to 6, {len(own)} states: {min(own)[0]:+.3f} to {max(own)[0]:+.3f} of a turn; less the gap {min(off):+.3f} to {max(off):+.3f}")
    return 0 if verdict(not bad, "the phase of what passes does not alternate with the number of the mode") else 1


def wall():
    """the solution's own gap with the reversals, and the phases of the waves at a hard wall. At D 5 and above the two conditions
    at the core no longer agree, so these states are left out."""
    rows, ok = [], True
    for r in read(PATHS):
        k, D = int(r["solution"]), float(r["D"])
        if (k, D) not in ((3, 3.5), (4, 3.5), (2, 4), (3, 4), (4, 4)):
            continue
        gap, left = own_gap(D, float(r["period"]), float(r["rho0"]))
        rows += [(k, f"{D:g}", "gap", "", f"{gap:.4f}"), (k, f"{D:g}", "left_moved_wall", "", f"{left[0]:.4f}"), (k, f"{D:g}", "left_slope", "", f"{left[1]:.4f}")]
        print(f"solution {k} D {D:g}: gap {gap:+.3f} of a turn without the reversals, {left[0]:+.3f} and {left[1]:+.3f} left with them", flush=True)
        ok &= k == 2 or max(map(abs, left)) < 0.1
        if (k, D) == (4, 4):
            z = float(r["rho0"]) * math.sqrt(1.5)
            L = [(nu, phase(nu, z) / math.pi) for nu, sign in waves(D, float(r["period"]) / 2, float(r["rho0"])) if sign == (1 if MUT == "static" else -1) and nu < 6]
            rows += [(k, f"{D:g}", "hard_wall_phase", f"{nu:.4f}", f"{p:.4f}") for nu, p in L]
            print("   hard wall at rho0, phases in half turns (0.5, 1.5, 2.5, ... without the reversals): " + " ".join(f"{p:.4f}" for _, p in L))
    if MUT is None:
        with open(WALL, "w", newline="") as f:
            c = csv.writer(f, lineterminator="\n")
            c.writerow(["solution", "D", "name", "index", "value"])
            c.writerows(rows)
    return 0 if verdict(ok, "for solutions 3 and 4 at D 3.5 and 4 the reversals take the gap away but for 0.1 of a turn, with both conditions at the core") else 1


def selftest():
    global STEP
    ok, STEP = True, 0.01  # H = 0 sets no step
    for D in (4.0, 5.0, 6.0):  # flat space: phi = homogeneous polynomials in t and r, rates 0, -1, -2, ...
        grid = (3, 14, 14, 13, 1e-10)
        f, H = pieces(D - 2, 1.2, lambda s, X: 0 * X, grid)
        E = spectrum(f, factors(f, H, 1.2, grid)[0], 1.2, 13, 4, size=12)
        ok &= verdict(max(abs(r + i) for i, (r, _) in enumerate(E)) < 1e-6 and all(abs(abs(p) - math.pi) < 1e-6 for _, p in E), f"flat space D {D:g}: rates " + " ".join(f"{r:.7f}" for r, _ in E) + ", every multiplier negative")
    STEP = 1
    f = flow(2.0, 0.2, 18, 18)
    H, v, e = 0.8 * np.sin(4 * f.X) * np.exp(-f.X), np.cos(3 * f.X), 1e-5
    exact = f.rhs(np.c_[H, v])[:, 1]
    miss = np.abs((f.rhs(H + e * v) - f.rhs(H - e * v)) / 2 / e - exact).max() / np.abs(exact).max()
    ok &= verdict(miss < 1e-7, f"the linearized flow is the derivative of the flow: {miss:.1e}")
    for D, F in ((6.0, 1.5), (4.0, 1.95)):
        A, B, miss, miss_b = core_tail(D - 2, F, 1.2)
        ok &= verdict(miss < 2e-3 and miss_b < 2e-3 * abs(B), f"D {D:g}: the core's tails have the exponents of the formula: misfits {miss:.0e} and {miss_b / abs(B):.0e}")
    _, B1, _, _ = core_tail(2.0, 1.95, 1.0)
    ok &= verdict(abs(B1) < 1e-3 * abs(B), f"a shift of the singularity's time leaves no tail: |B(1)|/|B(1.2)| = {abs(B1) / abs(B):.0e}")
    from scipy.special import jv, yv
    worst = 0.0
    for nu in (-7.3, -0.4, 0.02, 2.6, 5.7):
        a = abs(nu)
        J = jv(a, 16.0) if nu < 0 else math.cos(math.pi * nu) * jv(nu, 16.0) - math.sin(math.pi * nu) * yv(nu, 16.0)
        worst = max(worst, abs(J / math.hypot(jv(a, 16.0), yv(a, 16.0)) - math.cos(phase(nu, 16.0))))
    ok &= verdict(worst < 1e-9, f"the phase is that of J_-nu: {worst:.0e}")
    return 0 if ok else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    color = ramp([1, 2, 3, 4, 5])
    color[6] = G.SERIES[4]
    M = modes()
    given, waves = {}, {}
    for r in read(FORECAST):
        key = r["solution"], float(f"{float(r['D']):.6g}")
        given.setdefault((r["solution"], int(r["j"])), []).append((key[1], float(r["rate"])))
        waves[key] = (float(r["D"]), float(r["period"]), float(r["size"]))
    svg = G.Svg(1180)
    y0 = G.caption(svg, 16, 26, "The growing modes of the higher solutions come half a turn of a wave apart, and solution k has 2k \u2212 1 of them",
                   "Dots: solved, the same on two grids. Left: every growth rate against the dimension D. Right: the dots up to D = 5.5, each as the turn of its wave inside the light cone.")
    x = 22
    for k in "23456":
        svg.add(f'<circle cx="{x + 6}" cy="{y0 + 18}" r="7" fill="{color[int(k)]}"/>')
        svg.text(x + 19, y0 + 23, f"solution {k}", size=14, fill=G.INK)
        x += 110
    svg.line(x + 4, y0 + 18, x + 34, y0 + 18, G.INK_SOFT, 2)
    svg.text(x + 42, y0 + 23, "line in the color of its solution: the half-turn rule, written down before", size=14, fill=G.INK)
    t, H = y0 + 74, 520
    svg.text(66, t - 14, "How fast each mode grows", size=15, fill=G.INK, weight=700)
    svg.text(700, t - 14, "The same modes in half turns (D 3.3 to 5.5)", size=15, fill=G.INK, weight=700)
    X1, Y1 = G.axes(svg, 66, t, 540, H, (3.1, 7.2), (0, 3.6), "dimension D", "growth rate, per unit of \u2212ln T", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    X2, Y2 = G.axes(svg, 700, t, 440, H, (0, 9.6), (0, 11), "number of the mode, slowest first", "half turns of the wave", xfmt=lambda v: f"{v:g}" if 0 < v < 9.5 else "", yfmt=lambda v: f"{v:g}")
    for (k, j), v in sorted(given.items()):
        v.sort()
        svg.add(f'<polyline fill="none" stroke="{color[int(k)]}" stroke-width="1.5" stroke-opacity=".75" points="' + " ".join(f"{X1(D):.1f},{Y1(q):.1f}" for D, q in v) + '"/>')
    svg.line(X2(0.3), Y2(0.3 + 0.68), X2(9.4), Y2(9.4 + 0.68), G.INK, 1.6)
    svg.text(X2(5.4), Y2(7.9), "one half turn per mode", size=13, fill=G.INK, anchor="end")
    for (k, D), m in sorted(M.items(), reverse=True):
        L, want = sorted(v[0] for v in m["real"]), 2 * int(k) - 1
        w = Wave(*waves[k, D]) if (k, D) in waves else None
        for i, v in enumerate(L):
            j = i + 1 + want - len(L)
            svg.add(f'<circle cx="{X1(D):.1f}" cy="{Y1(v):.1f}" r="4.6" fill="{color[int(k)]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {D:g}, mode {j}: {v:.4f}</title></circle>')
            if w and D < 5.6:
                q = w.turns(v)
                svg.add(f'<circle cx="{X2(j + (int(k) - 3.5) * 0.13):.1f}" cy="{Y2(q):.1f}" r="4.6" fill="{color[int(k)]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {D:g}, mode {j}: {q:.3f} half turns</title></circle>')
    svg.text(X2(6.6), Y2(3.3), "The fastest mode of each solution", size=13, fill=G.INK, anchor="middle")
    svg.text(X2(6.6), Y2(3.3) + 17, "sits 0.2 to 0.5 above the line.", size=13, fill=G.INK, anchor="middle")
    end = G.footnote(svg, ["solver/newmath/growth_low_d.csv, #1326"], None, ["numerical evidence; the slowest modes of solution 5 from D 5 up, of solution 4 and 6 from D 6 up did not all settle and are left out; above D 5.5 the rule fails"], t + H + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("growth_low_d.svg matches the CSV" if same else "growth_low_d.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    sys.path[:0] = [os.path.join(ROOT, "solver", "newmath")]
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.argv = sys.argv[:1]
    sys.exit(globals()[args[0]](*args[1:]))
