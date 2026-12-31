"""All growth rates of a DSS solution at once, and the half-turn rule for them (notes/GROWTH_LOW_D.md, #1326).

    python3 solver/newmath/growth_low_d.py selftest [--mutate=source|sign]
    python3 solver/newmath/growth_low_d.py forecast LISTING DIR
    python3 solver/newmath/growth_low_d.py rates STATE.rts K [--grid=a|b|c] [--shift=1e-3] [--out=FILE.csv]
    python3 solver/newmath/growth_low_d.py collect FILE.csv ...
    python3 solver/newmath/growth_low_d.py table [--mutate=grid]
    python3 solver/newmath/growth_low_d.py rule [--mutate=mass|turn|boost]
    python3 solver/newmath/growth_low_d.py plot [--check]

The flow. Inside the past light cone of the singularity the field equations are a flow of one function H(X),
H = phi + (2/n) r phi_r on an outgoing cone, X = r/R, R the radius of the past light cone, s = -ln R, n = D - 2
(Christodoulou's form of the equations). A DSS solution comes back as -H after half a period h. `rates` takes H from a
stored state (.rts), joins the pieces of the half period to about 1e-10 by one least-squares step that leaves h where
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
GRIDS = {"a": (20, 24, 24, 23, 1e-12), "b": (14, 20, 28, 20, 1e-12), "c": (12, 18, 24, 16, 1e-11)}
STEP = float(KW.get("step", 1))  # longest time step
GRID_BAR = 2e-3  # two grids give the same rate
ODD, EVEN = 0.726, 0.639  # the two constants of the half-turn rule, read at D 4 on 31 December 2026, 20:41 UTC


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


# the grid


def cheb(N):
    x = -np.cos(np.pi * np.arange(N) / (N - 1))
    w = (-1.0) ** np.arange(N)
    w[0] /= 2
    w[-1] /= 2
    d = x[:, None] - x[None, :] + np.eye(N)
    D = (w[None, :] / w[:, None]) / d
    return x, w, D - np.diag(D.sum(1))


def integral(D):
    """the inverse of d/dx with value 0 at the first point"""
    B = D.copy()
    B[0] = 0
    B[0, 0] = 1
    I = np.linalg.inv(B)
    I[:, 0] = 0
    return I


def bary(z, zs, w, f):
    """interpolates f from the points zs to z"""
    d = np.asarray(z)[:, None] - zs[None, :]
    hit = np.abs(d) < 2e-15
    d[hit] = 1
    C = w / d
    v = (C @ f) / (C.sum(1) if f.ndim == 1 else C.sum(1)[:, None])
    i, k = np.where(hit)
    v[i] = f[k]
    return v


class Flow:
    """dH/ds on [0, 1]: Chebyshev points in X up to X1, then domains in ln X. The operators act on H as matrices."""

    def __init__(f, n, X1, N, outer):
        f.n, f.X1 = n, X1
        L = -math.log(X1)
        o = min(OUTER, L)
        m = math.ceil((L - o) / math.log(RATIO) - 1e-9)
        f.edges = np.array([-L] + [-L + (L - o) * (j + 1) / m for j in range(m)] + [0.0])
        f.N = [N] * (m + 1) + [outer]
        c = f.c = [cheb(k) for k in f.N]
        X, f.idx, at = [X1 * (c[0][0] + 1) / 2], [slice(0, N)], N - 1
        for a, b, (x, _, _) in zip(f.edges[:-1], f.edges[1:], c[1:]):
            X.append(np.exp(a + (b - a) * (x + 1) / 2)[1:])
            f.idx.append(slice(at, at + len(x)))
            at += len(x) - 1
        X = f.X = np.concatenate(X)
        X[-1] = 1.0
        M = f.M = X.size
        Dl = [c[0][2] * 2 / X1] + [q[2] * 2 / (b - a) for q, a, b in zip(c[1:], f.edges[:-1], f.edges[1:])]
        A = np.zeros((M, M))
        for j, s in enumerate(f.idx):
            A[s] = 0
            A[s, s] = Dl[j] if j == 0 else Dl[j] / X[s][:, None]
        f.DX = A
        f.shared = np.array([s.start for s in f.idx[1:]])
        f.DXi = np.zeros((len(f.shared), M))  # the derivative from the inner side, where the flow goes outward
        for j, s in enumerate(f.idx[:-1]):
            f.DXi[j, s] = Dl[j][-1] if j == 0 else Dl[j][-1] / X[s][-1]

        def mean(e):
            """the regular solution y of (1 + e X d/dX) y = f"""
            P = np.zeros((M, M))
            P[:N, :N] = np.linalg.inv(np.eye(N) + e * X[:N, None] * Dl[0])
            for j, s in enumerate(f.idx[1:], 1):
                k = f.N[j]
                B = np.eye(k) + e * Dl[j]
                B[0] = 0
                B[0, 0] = 1
                H = np.zeros((k, M))
                H[1:, s] = np.eye(k)[1:]
                H[0] = P[s.start]
                P[s] = np.linalg.inv(B) @ H
            return P

        f.phi, f.avg = mean(2 / n), mean(1 / (n - 1))
        f.p = np.zeros((M, M))  # phi_X
        f.p[:N] = Dl[0] @ f.phi[:N]
        f.p[N:] = ((n / 2) * (np.eye(M) - f.phi))[N:] / X[N:, None]
        f.lnG = np.zeros((M, M))  # ln G = 2 int X phi_X^2 dX, acting on phi_X^2
        f.lnG[:N, :N] = 2 * integral(Dl[0]) * X[None, :N]
        f.lnG[N:, :N] = f.lnG[N - 1, :N]
        out = np.zeros((M, M))
        for j, s in enumerate(f.idx[1:], 1):
            T = np.zeros((f.N[j], M))
            T[:, s] = integral(Dl[j])
            out[s] = T + out[s.start]
        f.lnG[:, N - 1:] += 2 * out[:, N - 1:] * X[None, N - 1:] ** 2
        k = f.N[-1]
        f.cv = np.polynomial.chebyshev.chebvander(c[-1][0], k - 1)
        f.cw = np.linalg.inv(f.cv)
        f.rough = None

    def rhs(f, Z):
        """Z: H, or H and tangents in columns"""
        n, one = f.n, Z.ndim == 1
        Z = Z[:, None] if one else Z
        p = f.p @ Z
        p0 = p[:, 0]
        G = np.exp(f.lnG @ (p0 * p0))
        g = f.avg @ G
        a = (g - f.X * g[-1]) / 2
        d = f.DX @ Z
        m = a[f.shared] < 0
        d[f.shared[m]] = (f.DXi @ Z)[m]
        b = (n - 1) * G - n / 2 * g
        N0 = p0 * b / n + a * d[:, 0]
        out = 2 * N0 / g[-1]
        if one:
            return out
        dp = p[:, 1:]
        dG = G[:, None] * (f.lnG @ (2 * p0[:, None] * dp))
        dg = f.avg @ dG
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
        out = np.empty((len(X),) + H.shape[1:])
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
                W[at:at + N, s] = (np.arange(N) / (N - 1.0))[:, None] ** 6 * np.linalg.inv(np.polynomial.chebyshev.chebvander(x, N - 1))
                at += N
            f.rough = W.T @ W
        return f.rough


FLOWS = {}


def flow(n, X1, N, outer):
    X1 = min(0.5, math.exp(round(math.log(X1) * 4) / 4))
    key = (n, X1, N, outer)
    if key not in FLOWS:
        FLOWS[key] = Flow(*key)
    return FLOWS[key]


def tableau():
    from scipy.integrate._ivp import dop853_coefficients as dc
    return dc.A[:12, :12], dc.B, dc.E3, dc.E5


def evolve(f, H, S, rtol):
    """H after the time S, and the steps taken (Dormand and Prince, order 8)"""
    A, B, E3, E5 = tableau()
    t, dt, steps, y = 0.0, min(S, 0.01), [], H.copy()
    K = np.empty((13, f.M))
    K[0] = f.rhs(y)
    for _ in range(20000):
        if t >= S * (1 - 1e-13):
            return y, steps
        dt = min(dt, S - t, STEP)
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
    Z = np.c_[H, np.eye(f.M)]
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


def invert(z, w, D, key, q):
    """where the increasing function key on the points z has the values q"""
    x, d = np.interp(q, key, z), D @ key
    for _ in range(50):
        step = (bary(x, z, w, key) - q) / bary(x, z, w, d)
        x = np.clip(x - step, -1, 1)
        if np.abs(step).max() < 1e-14:
            break
    return x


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


def close(f, H, h, Zs, miss, end, eps=1e-3, ridge=1e-15):
    """one least-squares step for H on all pieces and h, with a small weight on rough functions. It joins the pieces and
    leaves h where it was: the joints hardly depend on h."""
    from scipy.linalg import cho_factor, cho_solve
    at = np.cumsum([0] + [g.M for g in f])
    T, S = at[-1], len(f)
    A, b = np.zeros((T + 1, T + 1)), np.zeros(T + 1)
    for j in range(S):
        k = (j + 1) % S
        J, K = slice(at[j], at[j + 1]), slice(at[k], at[k + 1])
        A[K, J] += Zs[j]
        A[K, K] -= np.eye(f[k].M)
        A[K, T] = end[j] / S
        b[K] = -miss[j]
    A[T, :at[1]] = f[0].rhs(H[0]) * np.gradient(np.log(f[0].X + 0.02))
    C = A.T @ A
    for j in range(S):
        J = slice(at[j], at[j + 1])
        C[J, J] += eps ** 2 * f[j].weight()
    C[np.diag_indices(T + 1)] += ridge * C.diagonal().max()
    x = cho_solve(cho_factor(C, overwrite_a=True, check_finite=False), A.T @ b)
    return [y + x[at[j]:at[j + 1]] for j, y in enumerate(H)], h + x[T]


def spectrum(f, Zs, h, keep, count, size=30, turns=12, seed=0):
    """(rate, phase) of the largest multipliers of the product of the factors. The product is never formed: its norm is 1e10
    times the wanted ones. A subspace is carried round, and its small matrix is solved with 50 digits. In the outer domain
    coefficients up to `keep` count, weighted by 3^k: functions that are analytic beyond the light cone."""
    import mpmath as mp
    w, A = 3.0 ** np.arange(keep + 1), []
    for j, Z in enumerate(Zs):
        a, b = f[j].idx[-1].start, f[(j + 1) % len(f)].idx[-1].start
        Y = np.c_[Z[:, :a], Z[:, a:] @ f[j].cv[:, :keep + 1] / w]
        A.append(np.r_[Y[:b], (w[:, None] * f[(j + 1) % len(f)].cw[:keep + 1]) @ Y[b:]])
    Q = np.linalg.qr(np.random.default_rng(seed).standard_normal((A[0].shape[1], size)))[0]
    for _ in range(turns):
        Q0, Rs = Q, []
        for Z in A:
            Q, R = np.linalg.qr(Z @ Q)
            Rs.append(R)
    with mp.workdps(50):
        T = mp.eye(size)
        for R in Rs:
            T = mp.matrix(np.triu(R).tolist()) * T
        E = mp.eig(mp.matrix((Q0.T @ Q).tolist()) * T, left=False, right=False)
        out = sorted(((float(mp.log(abs(v))) / h, float(mp.arg(v))) for v in E if v != 0), reverse=True)
    return out[:count]


def show(E, h):
    return " ".join(f"{r:.4f}" + ("" if abs(p) < 1e-6 else "-" if abs(abs(p) - math.pi) < 1e-6 else f"({p / h:+.3f}i)") for r, p in E)


def solve(path, grid, shift=0.0, seed=0, steps=1):
    o = Rays(path)
    f, H = pieces(o.n, o.h, o, grid)
    h = o.h + shift
    Zs, miss, end = factors(f, H, h, grid)
    joint = max(np.abs(v).max() for v in miss)
    for _ in range(steps):
        H, h = close(f, H, h, Zs, miss, end)
        Zs, miss, end = factors(f, H, h, grid)
    after = max(np.abs(v).max() for v in miss)
    cone = np.mean([g.cone(y) for g, y in zip(f, H)])
    for keep in KW.get("keep", "").split(","):
        if keep:
            print("   keep", keep, show(spectrum(f, Zs, h, int(keep), 16, seed=seed), h), flush=True)
    return o, h, joint, after, cone, spectrum(f, Zs, h, grid[3], 24, seed=seed)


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
    Q, rt_limit, rs = chain().modules()
    st = rt_limit.load_state(path)
    f = rs.fourier(st["f"]["d4"][0.0], 2 * np.pi * np.arange(chain().NQ) / chain().NQ, True) / 2
    return st["D"], st["Delta"], float(np.abs(chain().anti(f)).max())


def forecast(listing, directory):
    """the rule's rates for the states of a listing (lines: solution path), written before their rates are computed"""
    rows = []
    for line in open(listing):
        k, path = line.split()
        D, period, size = size_period(os.path.join(directory, path))
        L = ruled(Wave(D, period, size), int(k))
        rows += [(k, f"{D:.10g}", f"{period:.10g}", f"{size:.8g}", j, f"{v:.4f}") for j, v in enumerate(L, 1)]
        print(f"solution {k} D {D:.6g}: " + " ".join(f"{v:.3f}" for v in L), flush=True)
    with open(FORECAST, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "D", "period", "size", "j", "rate"])
        w.writerows(rows)
    return 0


# the core: the self-similar solution of a constant rate with a regular center, and its perturbations


def exponent(n, F, rate):
    """gamma of the tail (r/T)^gamma of a perturbation e^(rate tau), None where it no longer oscillates"""
    a, b, c = F * F - 1, n * F * F - 2 * rate, 2 * n * F * F - rate * rate
    d = b * b - 4 * a * c
    return complex(-b / 2 / a, math.sqrt(-d) / 2 / a) if d < 0 else None


def core_tail(n, F, rate, x1=6.0):
    """phases of the tails of y - 1 and of its perturbation against ln(r/T_c), T_c the time at which the center had the
    field of the point. The perturbation is taken at fixed r and phi."""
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
    hi = min(8.0, z[-1] - 0.5)
    m = (z > hi - 4) & (z < hi)

    def arg(q, e):
        C = np.c_[np.cos(e.imag * z[m]), -np.sin(e.imag * z[m])]
        c = np.linalg.solve(C.T @ C, C.T @ (q[m] * np.exp(-e.real * z[m])))
        return math.atan2(c[1], c[0])

    own, e = exponent(n, F, 0.0), exponent(n, F, rate)
    return arg(y - 1, own), arg(dy, e) if e else math.nan


SHIFTS = {}


def shift(n, F):
    """[arg B(rate) - arg A]/pi in half turns as a function of the rate, and arg A. At rate 1 B is 0 and changes sign: that is a
    shift of the time of the singularity. Beyond the last rate the tail does not oscillate."""
    if (n, F) not in SHIFTS:
        from scipy.interpolate import CubicSpline
        v, q = [], []
        for rate in np.r_[0.05, np.arange(0.15, 6, 0.1)]:
            A, B = core_tail(n, F, rate)
            if math.isnan(B):
                break
            t = (B - A) / math.pi
            v.append(rate)
            q.append(t % 1 if not q else t + round(q[-1] - t))
        SHIFTS[n, F] = CubicSpline(v, q), v[-1], A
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
    n, s, Q = o.n, math.sqrt(o.n + 1), len(o.k)
    d, t0 = n * o.h / 2, 2 * np.pi * np.arange(Q) / Q
    T = np.fft.ifft(o.lapse / (o.a - 1j * o.k)).real * Q
    ph = math.sqrt(2) * (np.fft.ifft(o.cphi) * Q * np.exp(0.5j * t0)).real
    t = np.concatenate([t0 + 2 * np.pi * j for j in range(3)])
    f = np.concatenate([ph * (-1) ** j for j in range(3)])
    lT = np.concatenate([np.log(T) - o.a * t0 - o.h * j for j in range(3)])
    F = np.gradient(f, t) / np.gradient(lT, t)
    i = np.where(F[:-1] * F[1:] < 0)[0]
    i = i[t[i] > 1]
    a, b = i[0] + 1, i[1] + 1
    up = np.sign(f[b] - f[a])
    cone = []
    for u in np.linspace(t[a] - 2 * np.pi, t[b], 50):
        o.ray(u)
        cone.append((u, o.end[0], up * math.sqrt(2) * o.end[1]))
    u, lr, fc = np.array(cone).T
    g = -np.gradient(fc, lr)
    rest = (g > 0.97) & (u > t[a] - np.pi)
    origin = np.median((lr + fc)[rest]) + d * s / n
    X, Y = math.sqrt(n) * (lT[a:b] - origin), math.sqrt(n) * up * f[a:b] + d * s / math.sqrt(n)
    return (lT[a] - lT[a:b]) / (lT[a] - lT[b - 1]), np.sqrt(np.maximum(X * X - Y * Y, 0)), np.arctanh(np.clip(-Y / X, -1 + 1e-9, 1 - 1e-9)), np.abs(F[a:b]), g.max()


PATH_FIELDS = ["solution", "D", "period", "size", "rho0", "spread", "cone_rate_max", "eta", "F", "F_solved", "gap"]


def path(state, k):
    """one row of the center's path, printed as CSV"""
    o = Rays(state)
    at, rho, eta, F, g = center_path(o)
    mid = (at > 0.25) & (at < 0.75)
    r0 = float(np.median(rho[mid]))
    w = Wall(o.D, 2 * o.h, r0)
    i = int(np.argmin(np.where((at > 0.05) & (at < 0.95), np.abs(eta - w.eta), 9)))
    print(",".join([k, f"{o.D:.10g}", f"{2 * o.h:.10g}", f"{o.size:.8g}", f"{r0:.6f}", f"{np.ptp(rho[mid]) / r0:.4f}", f"{g:.4f}", f"{w.eta:.5f}", f"{w.F:.5f}", f"{F[i]:.5f}", f"{w.gap:.4f}"]), flush=True)
    return 0


if __name__ == "__main__":
    sys.path[:0] = [os.path.join(ROOT, "solver", "newmath")]
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.argv = sys.argv[:1]
    sys.exit(globals()[args[0]](*args[1:]))
