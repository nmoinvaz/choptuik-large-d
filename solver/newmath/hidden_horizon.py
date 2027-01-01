#!/usr/bin/env python3
"""hidden_horizon.py: the horizon at complex distance of the discretely self-similar solutions and the light rings beside it, in
quantities that depend on no coordinates; the end of the light rings from the curvature alone (#1335; notes/HIDDEN_HORIZON.md)

The metric is r^2 (h + dOmega_n), n = D - 2, with h two-dimensional. A light ray is a timelike geodesic of h and its proper length is the
angle it turns through. W = |grad r|^2, psi = sqrt2 phi, ' = d/d(angle), K the curvature of h in the sense J'' = K J.

    hidden_horizon.py derive [--mutate=sign|slope]        sympy: the identities along a ray, K, the connection 1-form whose closed integral is
                                                          omega, and the slope with which the horizon leaves a singular time of the center
    hidden_horizon.py planted [--mutate=zero|time|pair]   the readers on functions with known answers: a zero, a pole, a ring of a static metric
    hidden_horizon.py sample --raw2=DIR --out=BG [--solution=k]     the stored states on BG/s{k}_{D}.npz (DIR: choptuik-large-d-raw2)
    hidden_horizon.py rings  --bg=BG --solution=k         the last pair of rings against D with its averages over the angle -> hidden_horizon_rings.csv
    hidden_horizon.py omega  --bg=BG --solution=k         omega of the curve K = 0, its second-order term -> hidden_horizon_omega.csv
    hidden_horizon.py pole   --bg=BG [--mutate=zero]      the horizon followed to the singular time of the center -> hidden_horizon_pole.csv
    hidden_horizon.py gauge  --bg=BG --raw=DIR --out=DIR  the averages again from states in the polar gauge (DIR: choptuik-large-d-raw)
    hidden_horizon.py check  [--mutate=matter|end|bound|pole|shift]      the statements of the note against the four tables

`rings`, `omega` and `pole` replace their own rows. Every command exits 1 when a bar is missed, and each --mutate= must exit 1.
Float64 only; no np.longdouble. Needs numpy, scipy, multidouble (the state readers) and sympy (derive).
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "rt")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
cheb = np.polynomial.chebyshev
SOLUTIONS = (1, 2, 3, 4)
W2 = "I1335-waves2-surface"
STATES = {                                                # solution: {folder in choptuik-large-d-raw2: {D: file}}
    1: {"I1335-lightpage/states": {D: f"s1_{D}.rts" for D in (3.2, 3.3, 3.39970703125, 3.42470703125, 3.44970703125, 3.45751953125, 3.45986328125,
                                                              3.46220703125, 3.475, 3.49, 3.5)},
        "I1335-hidring-macm3/states/rt": {**{D: f"D{D}.rts" for D in (3.525, 3.625, 3.725, 3.825, 3.85, 3.9)}, 6.0: "s6_64.rts", 10.0: "s10.rts"},
        "I1335-atend-dh370/r1/w_dn": {D: f"D{D}.rts" for D in (3.45, 3.46268, 3.4645)}, "I1326-quiet-mm5": {4.0: "s1_D4_M48.rts"}},
    2: {"I1335-lightpage/states": {D: f"s2_{D}.rts" for D in (3.2975, 3.334375, 3.3375, 3.34375, 3.35625, 3.38125, 3.53125, 3.73125, 3.78125, 3.85625,
                                                              3.88125, 3.93125)},
        W2 + "/s2D343": {3.43125: "s2_D3.431250000000008_solved.rts"}, "I1335-waves3-surface/s2": {3.80625: "s2_D3.806250000000008_solved.rts"},
        W2 + "/s2new": {D: f"s2_D{D:.6f}000000008_solved.rts" for D in (3.98125, 4.03125, 4.23125)},
        "I1335-hidring-macm3/states/rt": {4.13125: "s2_D4.1312500000000085.rts"}, "I1326-quiet-mm5": {4.0: "s2_D4_M96.rts"},
        W2 + "/in/s2rt": {4.53125: "D4.531250000000008.rts", 5.03125: "D5.031250000000006.rts", 5.93125: "D5.931250000000003.rts"}},
    3: {"I1335-lightpage/states": {D: f"s3_{D}.rts" for D in (3.35, 3.4, 3.45, 3.5, 3.55, 3.6, 3.65, 3.7, 3.75, 3.8, 3.85, 3.9, 3.95)},
        W2 + "/in/s3rt": {4.1: "4.1.rts", 4.22: "4.22.rts", 4.5: "4.5.rts", 5.0: "5.rts", 6.0: "6.rts"}, "I1326-quiet-mm5": {4.0: "s3_D4_M128.rts"}},
    4: {"I1326-s4low-win2/walk/M160": {D: f"{D}.rts" for D in (3.5, 3.6, 3.7)}, "I1326-low4-mm5/s4walk/fine128b": {D: f"{D}.rts" for D in (3.8, 3.9, 4.1)},
        "I1326-quiet-mm5": {4.0: "s4_D4_M192.rts"}, "I1326-low4-mm5/s4walk/M128": {4.6: "4.6.rts", 5.0: "5.rts", 6.0: "6.rts"}},
    5: {"I1326-low5-mm5/two128": {6.0: "6.a.rts"}},
}
# starts (D, (x, y) of one ring, of the other; x = xi and y = xi pi of light_rays.py at t = 0), from ring_end_rings.csv, ring_map_above.csv, ring_static.csv
STARTS = {
    1: [(3.44970703125, (0.34074, -0.71814), (0.39662, -1.12281)), (3.45751953125, (0.35182, -0.80), (0.38706, -1.05))],
    2: [(3.738, (0.2957646, -0.6000722), (0.3152222, -0.7557375)), (3.746, (0.3059381 - 0.0146770j, -0.6738734 + 0.1158536j), None),
        (3.76, (0.3067010 - 0.0276611j, -0.6665097 + 0.2134086j), None)],
    3: [(3.866, (0.2086402, -0.2936514), (0.2254891, -0.4643670)), (3.876, (0.2173336 - 0.0093960j, -0.3797424 + 0.0937884j), None),
        (3.89, (0.2177378 - 0.0179468j, -0.3807739 + 0.1754158j), None)],
    4: [(3.6, (0.12670937, 0.59192658), (0.20661568, -1.13040741))],
}
MORE = {1: (3.46, 3.4624), 2: (3.74,), 3: (3.87,), 4: (3.65, 3.75, 3.85, 3.88, 3.91, 3.92, 3.926, 3.927, 3.929, 3.932, 3.95)}      # D between the states
END = {1: 3.46268, 2: 3.7412, 3: 3.87042}                 # where the last pair ends: RING_MAP.md, RING_END.md, RING_MAP.md
BAD = []


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    if not ok:
        BAD.append(text)


def table(name):
    return os.path.join(HERE, f"hidden_horizon_{name}.csv")


def rows(name):
    with open(table(name)) as f:
        return list(csv.DictReader(f))


def store(name, new, mine):
    """Replace the rows for which mine(row) holds by the new ones; the table stays sorted by solution, D and its last key."""
    old = [r for r in rows(name) if not mine(r)] if os.path.exists(table(name)) else []
    new = [{k: (f"{v:.10g}" if isinstance(v, float) else str(v)) for k, v in r.items()} for r in new]
    q = sorted(old + new, key=lambda r: (int(r["solution"]), float(r["D"]), float(r.get("share", 0)), r.get("ring", "")))
    with open(table(name), "w", newline="") as f:
        w = csv.DictWriter(f, list(new[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(q)
    print(f"{len(new)} rows into {os.path.relpath(table(name))}", flush=True)


# ---------------------------------------------------------------------------------------------- the fields of a state
def sample(path, out, X=0.8, N=96):
    """The fields of a state on the double-null coordinates (t, xi), analytic in xi through the center: P = mu - xi w2+ (r times
    the outgoing derivative of ln r is P / xi), Q = w4+ (the outgoing derivative of psi), rho, and s2. The ingoing ones are the
    same functions at -xi. Chebyshev series in xi on [-X, X], Fourier series in t."""
    from scipy.integrate import solve_ivp
    from rt_shoot_check import Eqs, unpack
    D, mu, M, nodes, cen, st, cone = unpack(path)
    eq, nodes = Eqs(D, mu, M), list(nodes)
    xi = X * np.sin(np.pi * (N - 2 * np.arange(N + 1)) / (2 * N))         # the Chebyshev points, exactly symmetric
    half = [i for i in range(N + 1) if xi[i] > 1e-12]
    Y = {}
    fc = eq.centre(cen, nodes[0])[1]
    pv = np.polynomial.polynomial.polyval
    xc = max(nodes[-1], 0.95)
    st = [s for s in st]
    worst = 0.0
    for k, a in enumerate(nodes):
        b = nodes[k + 1] if k + 1 < len(nodes) else xc
        todo = sorted({xi[i] for i in half if a < xi[i] <= b})
        if not todo:
            continue
        s = solve_ivp(eq.rhs, (a, b), st[k].ravel(), method="DOP853", rtol=1e-13, atol=1e-13, t_eval=todo + ([b] if b != todo[-1] else []))
        for j, x in enumerate(todo):
            Y[x] = s.y[:, j].reshape(7, M)
        if k + 1 < len(nodes):
            worst = max(worst, float(np.abs(s.y[:, -1].reshape(7, M) - st[k + 1]).max()))
    P, Q, R, S = (np.zeros((N + 1, M)) for _ in range(4))
    for i in range(N + 1):
        x = abs(xi[i])
        if x < 1e-12:
            d = np.asarray(cen)
            P[i], R[i], Q[i] = mu, mu, d[2] / 2
            continue
        y = Y[x] if x in Y else np.array([pv(x, fc[j, :, 0]) for j in range(7)])
        w, p2, m2, _, _, p4, m4 = y
        up = xi[i] > 0
        P[i], Q[i] = mu - x * (p2 if up else m2), (p4 if up else -m4)
        R[i] = mu + x * (w - p2 - m2) / 2
        S[i] = (p2 + m2) * (1 if up else -1)
    F = {nm: cheb_t(v, nm == "Q") for nm, v in (("P", P), ("Q", Q), ("R", R), ("S", S))}
    np.savez(out, D=D, mu=mu, M=M, X=X, N=N, d3=np.asarray(cen)[1], d4=np.asarray(cen)[2], **F)
    print(f"{out}: D {D:g} M {M} mu {mu:.9g}, integration meets the stored nodes within {worst:.1e}", flush=True)


def cheb_t(v, anti):
    """values on the Chebyshev points (rows) and on t_j = 2 pi j / M (columns) -> coefficients (order in xi, harmonic of t)"""
    from scipy.fft import dct
    N, M = v.shape[0] - 1, v.shape[1]
    c = dct(v, type=1, axis=0) / N
    c[0] /= 2
    c[N] /= 2
    t = 2 * np.pi * np.arange(M) / M
    return np.fft.fft(c * (np.exp(-0.5j * t) if anti else 1), axis=1) / M


def floor_cut(c):
    """The Chebyshev series without the terms that hold rounding only: they grow at complex xi."""
    size = np.abs(c).max(axis=1)
    level = 5 * np.median(size[-16:])
    top = next((k for k in range(len(size) - 6) if np.median(size[k:k + 6]) < level), len(size))
    c = c.copy()
    c[top:] = 0
    return c


class BG:
    """The state as an analytic function of complex t and xi."""

    def __init__(self, path):
        z = np.load(path)
        self.path, self.D, self.mu, self.M, self.X = path, float(z["D"]), float(z["mu"]), int(z["M"]), float(z["X"])
        self.n, k = self.D - 2, np.fft.fftfreq(self.M, 1 / self.M)
        self.k = k
        self.F = {nm: floor_cut(z[nm] * (np.abs(k) < self.M // 2)) for nm in "PQRS"}
        self.kf = {"P": k, "R": k, "S": k, "Q": k + 0.5}
        self.d3 = np.fft.fft(z["d3"]) / self.M
        self.clock()

    def clock(self):
        """The rate a at which ln r falls per unit of t; the lapse at the center N = e^(-a t) p; the proper time left there
        T = e^(-a t) q; p and q as Fourier series."""
        k = self.k
        self.a = self.mu + self.d3[0].real / 2
        self.Delta = 4 * np.pi * self.a
        m = 4096
        tt = 2 * np.pi * np.arange(m) / m
        kk = np.where(np.abs(k) > 0, k, 1)
        ad = np.where(np.abs(k) > 0, self.d3 / (1j * kk), 0)
        p = np.exp(-0.5 * (np.exp(1j * np.outer(tt, k)) @ ad).real)
        self.ph, self.kp = np.fft.fft(p) / m, np.fft.fftfreq(m, 1 / m)
        small = [j for j in range(1, m // 2) if max(abs(self.ph[j]), abs(self.ph[-j])) < 1e-13 * abs(self.ph[0])]
        big = np.abs(self.kp) < small[0]                        # rounding in the far harmonics would grow at complex times
        self.ph, self.kp = self.ph[big], self.kp[big]
        self.qh = self.ph / (self.a - 1j * self.kp)
        self.memo = {}

    def line(self, t, names="PQRS"):
        """The series in xi / X at one (complex) time."""
        return {nm: self.F[nm] @ np.exp(1j * self.kf[nm] * t) for nm in names}

    def at(self, t, xi, names="PQRS"):
        """The fields at (t, xi) and at (t, -xi)."""
        c = self.line(t, names)
        u = np.asarray(xi) / self.X
        return {nm: (cheb.chebval(u, v), cheb.chebval(-u, v)) for nm, v in c.items()}

    def lnT(self, t):
        t = np.asarray(t)
        return -self.a * t + np.log(np.exp(1j * np.multiply.outer(t, self.kp)) @ self.qh)

    def lnN(self, t):
        t = np.asarray(t)
        return -self.a * t + np.log(np.exp(1j * np.multiply.outer(t, self.kp)) @ self.ph)

    def lnr(self, t, xi):
        """ln r = ln(xi N / mu) - (1 / 2 mu) int_0^xi s2"""
        c = cheb.chebint(self.line(t, "S")["S"]) * self.X
        return np.log(xi + 0j) - math.log(self.mu) + self.lnN(t) - (cheb.chebval(np.asarray(xi) / self.X, c) - cheb.chebval(0.0, c)) / 2 / self.mu

    def flip(self):
        """The time of the reversal at the center, where the field's rate w4+ passes through zero, in [0, 2 pi)."""
        f = lambda t: self.at(t, 0.0, "Q")["Q"][0].real
        g = np.linspace(0, 2 * np.pi, 721)
        v = np.array([f(t) for t in g])
        i = np.where(v[:-1] * v[1:] < 0)[0]
        from scipy.optimize import brentq
        return [brentq(f, g[j], g[j + 1], xtol=1e-13) for j in i]


# ---------------------------------------------------------------------------------------------- light rays
def tables(bg, t0, steps):
    """The series of a = rho / mu in xi and of its derivative at the times a Runge-Kutta run needs."""
    key = (t0, steps)
    if key not in bg.memo:
        t = t0 + np.pi * np.arange(2 * steps + 1) / steps
        c = bg.F["R"] @ np.exp(1j * np.multiply.outer(bg.kf["R"], t)) / bg.mu
        bg.memo[key] = c, cheb.chebder(c, axis=0) / bg.X
    return bg.memo[key]


def run(bg, z, t0=0.0, steps=200, path=None):
    """Rays (x, y = x pi) over a half echo from the time t0; z has the shape (2, rays). Returns x, y and the angle."""
    A, B = tables(bg, t0, steps)
    x, y = np.array(z, complex)
    f = np.zeros_like(x)
    h = 2 * np.pi * bg.mu / steps

    def rhs(j, x, y):
        a, ax = cheb.chebval(x / bg.X, A[:, j]), cheb.chebval(x / bg.X, B[:, j])
        v = np.sqrt(y * y + a * a)
        return x + y / v, v / x * (1 - x * a * ax / v**2), a * a / (x * v)

    for i in range(steps):
        if path is not None:
            path.append((t0 + 2 * np.pi * i / steps, x.copy(), y.copy(), f.copy()))
        k1 = rhs(2 * i, x, y)
        k2 = rhs(2 * i + 1, x + h / 2 * k1[0], y + h / 2 * k1[1])
        k3 = rhs(2 * i + 1, x + h / 2 * k2[0], y + h / 2 * k2[1])
        k4 = rhs(2 * i + 2, x + h * k3[0], y + h * k3[1])
        x, y, f = (v + h / 6 * (k1[m] + 2 * k2[m] + 2 * k3[m] + k4[m]) for m, v in enumerate((x, y, f)))
        if not np.all(np.abs(x) < 1.2):
            return None
    return x, y, f


def ring(bg, z, t0=0.0, steps=200, tol=1e-12):
    """The closed ray near z = (x, y) by Newton's method, a step halved until the miss falls: dict with x, y, the angle and the
    trace of the return map, or None."""
    z, e, last = np.array(z, complex), 1e-6, None
    for it in range(40):
        s = np.array([[z[0], z[0] + e, z[0] - e, z[0], z[0]], [z[1], z[1], z[1], z[1] + e, z[1] - e]])
        r = run(bg, s, t0, steps)
        F = np.array([r[0][0], r[1][0]]) - z if r is not None else np.array([np.inf, np.inf])
        miss = np.abs(F).max()
        if last is not None and not miss < last[1] * (1 - 0.1 * last[3]):
            if last[1] < 1e-11 * max(1, abs(last[4]["trace"])):
                return last[4]
            f = last[3] / 2
            if f < 1e-3:
                return None
            last = last[:3] + (f,) + last[4:]
            z = last[0] + f * last[2]
            continue
        if not np.isfinite(miss):
            return None
        J = np.array([[(r[i][1] - r[i][2]) / 2 / e, (r[i][3] - r[i][4]) / 2 / e] for i in (0, 1)])
        d = np.linalg.solve(J - np.eye(2), -F)
        o = dict(x=z[0], y=z[1], angle=r[2][0], trace=np.trace(J), det=np.linalg.det(J), miss=miss)
        if np.abs(d).max() < tol:
            return o
        f = min(1, 0.03 / np.abs(d).max())
        last = (z, miss, d, f, o)
        z = z + f * d
    return None


def along(bg, w, t0=0.0, steps=200):
    """What happens along a closed ray: at every step the angle, W = |grad r|^2, p = (ln r)', the field's rates psi' along the ray
    and psi_s across it, and K, all from the fields at the ray. ' is d/d(angle)."""
    path = []
    run(bg, np.array([[w["x"]], [w["y"]]]), t0, steps, path)
    n, rows = bg.n, []
    for t, x, y, f in path:
        x, y = x[0], y[0]
        v = bg.at(t, x, "PQR")
        P, M_, R = v["P"][0], v["P"][1], v["R"][0]
        Qp, Qm = v["Q"][0], -v["Q"][1]
        a = R / bg.mu
        s = y / np.sqrt(y * y + a * a)
        b = np.sqrt((1 + s) / (1 - s))
        W = P * M_ / R**2
        p, q = (b * P - M_ / b) / (2 * R), (b * P + M_ / b) / (2 * R)
        pe, ps = x / (2 * R) * (b * Qp - Qm / b), x / (2 * R) * (b * Qp + Qm / b)
        r2 = p * p + ((n + 1) * W - (n - 1) - (pe**2 + ps**2)) / 2
        K = n - 1 + n * (p * p - pe * pe - r2)
        rate = a * a / (x * np.sqrt(y * y + a * a)) * bg.mu           # d(angle)/dt
        rows.append((t, x, f[0], rate, W, p, q, pe, ps, r2, K, P, M_, R))
    return np.array(rows).T


def scalars(bg, t, x):
    """W, K, and the parts of the frame's connection at the points (t, x): D+ and D- of ln r and psi, and rho."""
    v = bg.at(t, x, "PQR")
    P, M, R, Qp, Qm = v["P"][0], v["P"][1], v["R"][0], v["Q"][0], -v["Q"][1]
    W, dd, n = P * M / R**2, x * x * Qp * Qm / R**2, bg.n
    return W, ((n + 2) * (n - 1) - n * (n + 1) * W + n * dd) / 2, P, M, R, Qp, Qm


def connection(bg, t, x, dx):
    """The rate at which a direction carried along the curve x(t) turns against grad r, per unit of t; dx = dx/dt. Its closed
    integral is omega, the boost of one turn. Simple poles where r_v = 0 or r_u = 0."""
    W, _, P, M, R, Qp, Qm = scalars(bg, t, x)
    n, Vp, Vm = bg.n, (dx / bg.mu + 1 - x) / 2, (dx / bg.mu - 1 - x) / 2
    across, along_ = Vp / M - Vm / P, Vp / M + Vm / P
    a, b = M / P * Qp**2, P / M * Qm**2
    return R**2 / x * ((((n + 1) * W - (n - 1)) / 2 - x * x / 4 / R**2 * (a + b)) * across - x * x / 4 / R**2 * (a - b) * along_)


def closed_integral(bg, t, x):
    """omega of the closed curve x(t), t evenly spaced over a half echo"""
    N = len(t)
    k = np.fft.fftfreq(N, 1 / N)
    dx = np.fft.ifft(1j * k * np.fft.fft(x))
    return sum(connection(bg, a, b, c) for a, b, c in zip(t, x, dx)) * 2 * np.pi / N


def flat_curve(bg, N=256, lo=0.03, hi=0.75, shift=0.0):
    """The closed curve K = 0 where K first turns positive going out from the center, at N times: x(t), or None."""
    g, t, out = np.linspace(lo, hi, 145), 2 * np.pi * np.arange(N) / N, []
    from scipy.optimize import brentq
    for a in t:
        v = scalars(bg, a, g)[1].real - shift
        i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
        if not len(i):
            return t, None
        out.append(brentq(lambda x: scalars(bg, a, x)[1].real - shift, g[i[0]], g[i[0] + 1], xtol=1e-13))
    return t, np.array(out)


def least_omega(bg, N=128, ref=0.3, top=0.8, points=1500):
    """A lower bound for omega of every closed curve t -> x(t) <= top: omega of the curve x = ref, plus in each column of t the least
    sum of K times the area from there to x. It is omega of the curve K = 0 where that one closes and nothing lies lower. Also: is K
    negative all the way from xi = 0.02 to the place of the least sum?"""
    t, g = 2 * np.pi * np.arange(N) / N, np.linspace(0.02, min(top, bg.X), points)
    k, low, clean = int(np.argmin(np.abs(g - ref))), [], True
    for a in t:
        s = scalars(bg, a, g)
        d = s[1].real * s[4].real**2 / bg.mu / g**2
        sums = np.r_[0, np.cumsum((d[1:] + d[:-1]) / 2 * np.diff(g))]
        j = int(np.argmin(sums))
        low.append(sums[j] - sums[k])
        clean &= bool((d[:j] < 0).all())
    base = sum(connection(bg, a, g[k], 0.0) for a in t).real * 2 * np.pi / N
    return float(base + np.mean(low) * 2 * np.pi), clean


def second_order(bg, t, x):
    """For the closed curve K = 0: omega, and the second-order term that must be added before it is compared with 0. A geodesic at
    the distance y outside the curve obeys y'' = -a + K_y y^2 / 2, a the curve's own acceleration."""
    N, k = len(t), np.fft.fftfreq(len(t), 1 / len(t))
    ddt = lambda v: np.fft.ifft(1j * k * np.fft.fft(v)).real
    dx, rows = ddt(x), []
    for a, b, c in zip(t, x, dx):
        W, _, P, M, R, _, _ = scalars(bg, a, b)
        Vp, Vm, g = (c / bg.mu + 1 - b) / 2, (c / bg.mu - 1 - b) / 2, math.sqrt((M / P).real)
        if not Vp > 0 > Vm:                                          # not timelike: omega stands, the estimate does not
            nan = float("nan")
            return closed_integral(bg, t, x).real, nan, nan, nan, nan
        length = 2 * R.real / b * math.sqrt(-Vp * Vm)
        chi = math.atanh((Vp / g + Vm * g) / (Vp / g - Vm * g))
        up = math.sqrt(-Vp / Vm)
        Kx = (scalars(bg, a, b + 1e-4)[1] - scalars(bg, a, b - 1e-4)[1]).real / 2e-4
        slope = b / 2 / R.real * Kx * (up * (bg.mu * (1 + b) - c) + (c + bg.mu * (1 - b)) / up)
        rows.append((length, chi, connection(bg, a, b, c).real, slope))
    ds, chi, om, slope = np.array(rows).T
    L, h = ds.mean() * 2 * np.pi, 2 * np.pi / N
    acc = (ddt(chi) - om) / ds                                       # outward proper acceleration of the curve
    mean = lambda v: (v * ds).mean() / ds.mean()
    # v'' = -(acc - mean) in proper length, solved in t
    back = lambda v: np.fft.ifft(np.where(k == 0, 0, np.fft.fft(v) / np.where(k == 0, 1, 1j * k))).real
    first = back(-(acc - mean(acc)) * ds)
    first -= mean(first)
    v = back(first * ds)
    v -= mean(v)
    return om.sum() * h, L * (mean(slope * v * v) / 2 - mean(slope * v)**2 / 2 / mean(slope)), L, np.abs(acc).max(), np.abs(v).max()


def average(p, v):
    """Mean over the angle of a closed ray (a periodic integrand on even steps of t)."""
    return (v * p[3]).sum() / p[3].sum()


def jacobi_trace(bg, w, t0=0.0, steps=200):
    """Trace of J'' = K J over the closed ray, from the invariants alone (steps / 2 Runge-Kutta steps)."""
    p = along(bg, w, t0, steps)
    r, K = np.r_[p[3], p[3][0]], np.r_[p[10], p[10][0]]
    h, Y = 4 * np.pi / steps, np.eye(2, dtype=complex)
    A = lambda j: r[j] * np.array([[0, 1], [K[j], 0]])
    for j in range(0, steps, 2):
        a, b, c = A(j), A(j + 1), A(j + 2)
        k1 = a @ Y
        k2 = b @ (Y + h / 2 * k1)
        k3 = b @ (Y + h / 2 * k2)
        k4 = c @ (Y + h * k3)
        Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return np.trace(Y)


def numbers(bg, w, t0=0.0, steps=200):
    """The averages over the angle of one closed ray, and by how much the identities miss."""
    p, n = along(bg, w, t0, steps), bg.n
    av = lambda v: average(p, v)
    W, pp, q, pe, ps, r2, K = p[4:11]
    T, f = bg.Delta / 2, w["angle"]
    o = dict(T=T, angle=f, trace=w["trace"], W=av(W), p2=av(pp**2), e2=av(pe**2), s2=av(ps**2), K=av(K), W_time=W.mean())
    o["miss_shrink"] = abs(av(pp) + T / f)
    o["miss_1"] = abs(av(r2))
    o["miss_3"] = abs(av(pe * ps / q) + T / f)
    o["miss_5"] = abs(o["W"] - ((n - 1) / n - (o["K"] / n + o["p2"] - o["s2"]) / (n + 1)))
    o["miss_trace"] = abs(jacobi_trace(bg, w, t0, 2 * steps) - w["trace"]) / max(1, abs(w["trace"]))
    return o


def rational(z, f, tol, most=40):
    """The rational function through some of the points that fits the rest to tol (AAA, Nakatsukasa, Sete and Trefethen 2018):
    its poles, their residues, its zeros and the function."""
    import scipy.linalg as sl
    J, zz, ff = np.arange(len(z)), [], []
    f, r = f.astype(complex), np.full(len(z), f.mean(), complex)
    for _ in range(most):
        j = J[np.argmax(np.abs(f - r)[J])]
        zz.append(z[j])
        ff.append(f[j])
        J = J[J != j]
        C = 1 / (z[J, None] - np.array(zz))
        w = np.linalg.svd((f[J, None] - np.array(ff)) * C, full_matrices=False)[2][-1].conj()
        r = f.copy()
        r[J] = (C @ (w * np.array(ff))) / (C @ w)
        if np.abs(f - r).max() < tol * np.abs(f).max() or len(J) < len(zz) + 4:
            break
    zz, ff = np.array(zz), np.array(ff)

    def eig(c):
        m = len(zz)
        E, B = np.zeros((m + 1, m + 1), complex), np.eye(m + 1)
        E[0, 1:], E[1:, 0], E[1:, 1:], B[0, 0] = c, 1, np.diag(zz), 0
        p = sl.eigvals(E, B)
        return p[np.isfinite(p) & (np.abs(p) < 1e4)]

    def val(v):
        hit = np.abs(v - zz) < 1e-15
        return ff[hit][0] if hit.any() else (w * ff / (v - zz)).sum() / (w / (v - zz)).sum()

    p, e = eig(w), 1e-6 * np.exp(2j * np.pi * np.arange(8) / 8)
    return p, np.array([np.mean([val(v + a) * a for a in e]) for v in p]), eig(w * ff), val


def center_pole(bg, tol=1e-9):
    """The singular time t* of the center nearest to its reversal (upper half plane) and the residue of psi_t there."""
    t = 2 * np.pi * np.arange(512) / 512
    g = np.array([bg.at(a, 0.0, "Q")["Q"][0] for a in t]) * np.exp(0.5j * t)
    p, r, _, _ = rational(np.exp(1j * t), g, tol)
    tf, best = bg.flip()[0], None
    for a, c in zip(p, r):
        ts = np.log(a) / 1j
        ts += 2 * np.pi * round((tf - ts.real) / 2 / np.pi)
        c = c / (1j * a) * np.exp(-0.5j * ts)
        if ts.imag > 0.02 and abs(c) > 0.2 and (best is None or ts.imag < best[0].imag):
            best = ts, c
    return best


def times(bg, field="P", tol=1e-9, count=61):
    """r_v (field P) or r_u (M) at real xi in [-X, X] as rational functions of e^(i t), so that they hold up to and past the
    singular times: the points and the functions."""
    x = bg.X * np.sin(np.pi * np.arange(-(count // 2), count // 2 + 1) / (count - 1))
    t = 2 * np.pi * np.arange(256) / 256
    F = np.exp(1j * np.multiply.outer(t, bg.kf["P"])) @ bg.F["P"].T @ cheb.chebvander(x / bg.X, bg.F["P"].shape[0] - 1).T
    if field == "M":
        F = F[:, ::-1]
    return x, [rational(np.exp(1j * t), F[:, j].real, tol)[3] for j in range(len(x))]


def horizon_at(lines, t, near=None, tol=1e-6):
    """The zero in xi of r_v at the complex time t nearest to `near`, by two rational fits of the values at real xi, and by how
    much the two differ; or all zeros with |xi| < 1.2 that both fits have."""
    x, F = lines
    f = np.array([v(np.exp(1j * t)) for v in F])
    a, b = rational(x, f, tol)[2], rational(x, f, tol * 30)[2]
    good = [(v, np.abs(b - v).min()) for v in a if len(b) and np.abs(b - v).min() < 0.01 and abs(v) < 1.2]
    if near is None:
        return good
    return min(good, key=lambda q: abs(q[0] - near)) if good else None


def lapse(bg, tol=1e-8):
    """N at the center at complex times up to the singular one. There N goes like (t - t*)^(1/n), so N^n e^(n a t) is fitted, by a
    rational function of e^(i t)."""
    t = 2 * np.pi * np.arange(256) / 256
    p = np.exp(1j * np.multiply.outer(t, bg.kp)) @ bg.ph
    fit = rational(np.exp(1j * t), p.real**bg.n, tol)[3]
    return lambda t: np.exp(-bg.a * t) * fit(np.exp(1j * t))**(1 / bg.n)


def radius_at(bg, lines, N, t, xi, tol=1e-6):
    """r at complex (t, xi) near the center: r = (xi N / mu) exp(int_0^xi (r_v and r_u parts / mu - 1) dxi / xi)."""
    x, F = lines
    P = rational(x, np.array([v(np.exp(1j * t)) for v in F]), tol)[3]
    g, w = np.polynomial.legendre.leggauss(16)
    u = xi * (g + 1) / 2
    part = sum(c * ((P(a) + P(-a)) / 2 / bg.mu - 1) / a for a, c in zip(u, w)) * xi / 2
    return xi / bg.mu * N(t) * np.exp(part)


def time_from(bg, N, ts, t):
    """Proper time at the center from the singular time t* to t: the integral of N with t' = t* + (t - t*) u^n."""
    g, w = np.polynomial.legendre.leggauss(24)
    u = (g + 1) / 2
    return sum(c * N(ts + (t - ts) * v**bg.n) * bg.n * v**(bg.n - 1) for v, c in zip(u, w)) / 2 * (t - ts)


def own_gap(bg, w, t0=0.0, steps=256, tol=1e-7):
    """Where |grad r|^2 vanishes on the ring's own line continued to complex angles: the angle there in units of the ring's whole
    angle, s, for the zero nearest to the ring, and |Im s| |angle|, a distance in radians that needs no coordinates."""
    p = along(bg, w, t0, steps)
    z = np.exp(1j * (p[0] - t0))
    fits = [rational(z, p[4], f) for f in (tol, 30 * tol)]
    zeros = [q[2] for q in fits]
    rate = rational(z, p[3], tol)[3]
    out = []
    for v in zeros[0]:
        if not 0.02 < abs(v) < 50 or np.abs(zeros[1] - v).min() > 0.02 * abs(v) or np.abs(fits[0][0] - v).min() < 1e-3 * abs(v):
            continue                                             # not in both fits, or cancelled by a pole
        t = np.log(v) / 1j
        a = t.real % (2 * np.pi)
        real = np.interp(a, np.r_[p[0].real - t0, 2 * np.pi], np.r_[p[2].real, w["angle"].real]) + 1j * np.interp(a, np.r_[p[0].real - t0, 2 * np.pi], np.r_[p[2].imag, w["angle"].imag])
        x, g = np.polynomial.legendre.leggauss(20)
        up = sum(c * rate(np.exp(1j * (a + 1j * t.imag * (u + 1) / 2))) for u, c in zip(x, g)) * 1j * t.imag / 2
        s = (real + up) / w["angle"]
        out.append((abs(s.imag) * abs(w["angle"]), s))
    return sorted(out, key=lambda q: q[0])


def polar_foot(bg, t, x, steps=60):
    """The time at the center of the curve through (t, x) that runs along grad r: the slice of constant polar time."""
    h, u = -x / steps, x

    def rhs(u, t):
        if abs(u) < 1e-12:
            return 0.0
        v = bg.at(t, u, "P")["P"]
        return (v[1] - v[0]) / (bg.mu * (v[1] + v[0] + u * (v[1] - v[0])))

    for _ in range(steps):
        k1 = rhs(u, t)
        k2 = rhs(u + h / 2, t + h / 2 * k1)
        k3 = rhs(u + h / 2, t + h / 2 * k2)
        k4 = rhs(u + h, t + h * k3)
        t, u = t + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), u + h
    return t


CLOCKS = ("slice", "polar", "radar", "leaves", "returns")


def clock_time(bg, name, t, x):
    """ln T at the center that one of five clocks gives to the point (t, x)."""
    if name == "slice":
        return bg.lnT(t)
    if name == "polar":
        return bg.lnT(polar_foot(bg, t, x))
    u, v = bg.lnT(t - np.log(1 + x) / bg.mu), bg.lnT(t - np.log(1 - x) / bg.mu)
    return {"leaves": u, "returns": v, "radar": np.log((np.exp(u) + np.exp(v)) / 2)}[name]


def carry(bg, t, x, y, to, steps=24):
    """A ray carried from the time t to the (complex) time `to` on a straight path."""
    h = (to - t) / steps

    def rhs(t, x, y):
        c = bg.line(t, "R")["R"] / bg.mu
        a, ax = cheb.chebval(x / bg.X, c), cheb.chebval(x / bg.X, cheb.chebder(c)) / bg.X
        v = np.sqrt(y * y + a * a)
        return bg.mu * (x + y / v), bg.mu * v / x * (1 - x * a * ax / v**2)

    for _ in range(steps):
        k1 = rhs(t, x, y)
        k2 = rhs(t + h / 2, x + h / 2 * k1[0], y + h / 2 * k1[1])
        k3 = rhs(t + h / 2, x + h / 2 * k2[0], y + h / 2 * k2[1])
        k4 = rhs(t + h, x + h * k3[0], y + h * k3[1])
        x, y, t = x + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), y + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]), t + h
    return x, y


def at_reversal(bg, w, name, steps=200):
    """r/T of the ring at the moment when the clock shows the reversal of the center (a complex time of the double-null slices when
    the ring is complex): (r/T, the time, the clock's miss). The clock is led from its reading at the slice of the reversal to
    the reversal itself in small steps."""
    tf = bg.flip()[0]
    path = []
    run(bg, np.array([[w["x"]], [w["y"]]]), 0.0, steps, path)
    k = int(np.argmin([abs(p[0] - tf) for p in path]))
    t, L = tf + 0j, bg.lnT(tf)
    x, y = carry(bg, path[k][0], path[k][1][0], path[k][2][0], t, 8)
    start = clock_time(bg, name, t, x) - L
    for lam in np.linspace(0, 1, 17)[1:]:
        for _ in range(12):
            f = clock_time(bg, name, t, x) - L - (1 - lam) * start
            if abs(f) < 1e-11:
                break
            e = 1e-5
            xe, _ = carry(bg, t, x, y, t + e, 1)
            d = -f * e / (clock_time(bg, name, t + e, xe) - L - (1 - lam) * start - f)
            x, y = carry(bg, t, x, y, t + d, 6)
            t = t + d
    return np.exp(bg.lnr(t, x) - L), t, abs(clock_time(bg, name, t, x) - L)


def mix(bgs, D):
    """The state at D as the polynomial in D through the given ones, coefficient by coefficient (t has the same origin in all)."""
    if len(bgs) == 1:
        return bgs[0]
    w = [math.prod((D - b.D) / (a.D - b.D) for b in bgs if b is not a) for a in bgs]
    o, M = object.__new__(BG), min(b.M for b in bgs)
    k = np.fft.fftfreq(M, 1 / M).astype(int)
    o.path, o.D, o.M, o.X, o.n, o.k = "+".join(os.path.basename(b.path)[:-4] for b in bgs), D, M, bgs[0].X, D - 2, k.astype(float)
    o.mu = sum(c * b.mu for c, b in zip(w, bgs))
    o.F = {nm: sum(c * b.F[nm][:, k] for c, b in zip(w, bgs)) for nm in "PQRS"}
    o.kf = {"P": o.k, "R": o.k, "S": o.k, "Q": o.k + 0.5}
    o.d3 = sum(c * b.d3[k] for c, b in zip(w, bgs))
    o.clock()
    return o


def near(B, D, m=4):
    """The state at D: a stored one, or the polynomial through the m nearest."""
    hit = [b for b in B if abs(b.D - D) < 1e-9]
    return hit[0] if hit else mix(sorted(sorted(B, key=lambda b: abs(b.D - D))[:m], key=lambda b: b.D), D)


class Pair:
    """Two rings that meet: their mean, the square of half their distance in x and the slope dy/dx between them are smooth
    functions of D through the meeting, so they give the next start on either side of it."""

    def __init__(self):
        self.at = {}

    def add(self, D, z1, z2):
        z1, z2 = np.array(z1, complex), np.array(z2, complex)
        d = z1 - z2
        self.at[D] = np.array([(z1[0] + z2[0]) / 2, (z1[1] + z2[1]) / 2, (d[0] / 2)**2, d[1] / d[0]]).real

    def guess(self, D, deg=3):
        q = sorted(self.at, key=lambda a: abs(a - D))[:deg + 1]
        v = sum(self.at[a] * math.prod((D - b) / (a - b) for b in q if b != a) for a in q)
        h = np.sqrt(complex(v[2]))
        if v[2] < 0:
            h = -1j * abs(h)
        return [np.array([v[0] + g * h, v[1] + g * h * v[3]]) for g in (1, -1)]

    def step(self, bg, steps=200):
        """Both rings at the D of bg, or None."""
        z1, z2 = self.guess(bg.D)
        a = ring(bg, z1, steps=steps)
        if a is None:
            return None
        if abs(z1[0].imag) > 0:
            if abs(a["x"].imag) < 1e-9:
                return None
            b = {k: np.conj(v) for k, v in a.items()}
        else:
            b = ring(bg, z2, steps=steps)
        if b is None or abs(a["x"] - b["x"]) < 1e-7:
            return None
        self.add(bg.D, (a["x"], a["y"]), (b["x"], b["y"]))
        return a, b


def fit_end(at, width=0.06, count=5, deg=2):
    """The D where the square of half the distance of the pair is zero: a polynomial through the nearest points on both sides."""
    D = np.array(sorted(at))
    v = np.array([at[d][2] for d in D])
    cross = [i for i in range(len(D) - 1) if v[i] > 0 >= v[i + 1]]
    if not cross:
        return float("nan")
    mid = (D[cross[0]] + D[cross[0] + 1]) / 2
    near_ = np.argsort(np.abs(D - mid))[:count]
    near_ = near_[np.abs(D[near_] - mid) < width]
    r = np.roots(np.polyfit(D[near_] - mid, v[near_], min(deg, len(near_) - 1)))
    r = r[np.abs(r.imag) < 1e-12].real
    return float(mid + r[np.argmin(np.abs(r))])


def load(k):
    if "bg" not in KW:
        sys.exit("give --bg=DIR, the folder that `sample` filled")
    d = {D: os.path.join(KW["bg"], f"s{k}_{D:g}.npz" if len(f"{D:g}") > 5 else f"s{k}_{D}.npz") for q in STATES[k].values() for D in q}
    miss = [f for f in d.values() if not os.path.exists(f)]
    if miss:
        sys.exit(f"{miss[0]} is missing: run `sample`")
    return sorted((BG(f) for f in d.values()), key=lambda b: b.D)


# ---------------------------------------------------------------------------------------------- commands
def cmd_derive():
    import sympy as sp
    n, H, Hu, Hv, au, av, bu, bv, eta = sp.symbols("n H H_u H_v rho_u rho_v psi_u psi_v eta")
    sg = -1 if MUT == "sign" else 1

    # the field equations of g = r^2 (-H du dv + dOmega_n), R_ab = n psi_a psi_b, r = e^rho; Hu, Hv are the derivatives of ln H
    ok = True
    u, v = sp.symbols("u v")
    f, r, q = (sp.Function(c)(u, v) for c in "frq")
    for N in (2, 3):
        x = (u, v) + sp.symbols(f"a0:{N}")
        g, w = sp.zeros(N + 2), r**2
        g[0, 1] = g[1, 0] = -f / 2
        for i in range(N):
            g[i + 2, i + 2] = w
            w = w * sp.sin(x[i + 2])**2
        gi, R_ = g.inv(), range(N + 2)
        G = [[[sum(gi[a, d] * (g[d, b].diff(x[c]) + g[d, c].diff(x[b]) - g[b, c].diff(x[d])) for d in R_) / 2 for c in R_] for b in R_] for a in R_]

        def ricci(b, c):
            return sum(G[a][b][c].diff(x[a]) - G[a][b][a].diff(x[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in R_) for a in R_)

        e = [ricci(0, 0) + N * (r.diff(u, 2) - f.diff(u) / f * r.diff(u)) / r, ricci(0, 1) + sp.log(f).diff(u, v) + N * r.diff(u, v) / r,
             ricci(2, 2) - (N - 1 + 4 / f * (r * r.diff(u, v) + (N - 1) * r.diff(u) * r.diff(v)))]
        ok &= all(sp.simplify(c) == 0 for c in e)
    verdict(ok, "Ricci tensor of r^2 h + r^2 dOmega_n for n = 2, 3 in double-null form (uu, uv, angle)")

    auv = -n * au * av - (n - 1) * H / 4
    buv = -n * (au * bv + av * bu) / 2
    Huv = -n * (auv + au * av) - n * bu * bv - 2 * auv                          # d_u d_v ln H
    auu, avv = Hu * au + au**2 - sg * bu**2, Hv * av + av**2 - sg * bv**2
    W = -4 * au * av / H
    K = 2 * Huv / H
    eu, ev = sp.exp(-eta) / sp.sqrt(H), sp.exp(eta) / sp.sqrt(H)
    su, sv = -eu, ev
    along_ = lambda a, b: a * eu + b * ev
    p1, q1, pe, ps = along_(au, av), au * su + av * sv, along_(bu, bv), bu * su + bv * sv
    hess = {"uu": auu - Hu * au, "vv": avv - Hv * av, "uv": auv}
    p2 = eu**2 * hess["uu"] + ev**2 * hess["vv"] + 2 * eu * ev * hess["uv"]
    q2 = eu * su * hess["uu"] + ev * sv * hess["vv"] + (eu * sv + ev * su) * hess["uv"]
    z = lambda c: sp.simplify(sp.expand(sp.simplify(c.rewrite(sp.exp)))) == 0
    verdict(z(p2 - (p1**2 + ((n + 1) * W - (n - 1) - pe**2 - ps**2) / 2)), "(1) rho'' = rho'^2 + [(n+1) W - (n-1) - psi'^2 - (s psi)^2] / 2 on every light ray")
    verdict(z(K - (n - 1 + n * (p1**2 - pe**2 - p2))), "(2) K = n - 1 + n (rho'^2 - psi'^2 - rho'')")
    verdict(z(q2 - (p1 * q1 - pe * ps)), "(3) (s rho)' = rho' (s rho) - psi' (s psi)")
    flat = {H: 4 / (v - u)**2, bu: 0, bv: 0, au: -1 / (v - u), av: 1 / (v - u)}
    verdict(sp.simplify(K.subs(flat)) == -1 and sp.simplify(W.subs(flat)) == 1, "flat space: W = 1 and K = -1, so J = cos(angle): light turns by pi in all")

    # the connection of the frame along grad r, and that its curl is K times the area
    rt = sp.sqrt(W)
    Nu, Nv, Uu, Uv = -2 * av / H / rt, -2 * au / H / rt, 2 * av / H / rt, -2 * au / H / rt
    dot = lambda a, b, c, d: -H / 2 * (a * d + b * c)
    s0, s1 = Uu * bu + Uv * bv, Nu * bu + Nv * bv
    form = lambda a, b: (((n + 1) * W - (n - 1) - s0**2 - s1**2) / 2 * -dot(a, b, Uu, Uv) - s0 * s1 * dot(a, b, Nu, Nv)) / rt
    ou, ov = sp.simplify(form(1, 0)), sp.simplify(form(0, 1))
    Du = lambda c: c.diff(H) * H * Hu + c.diff(au) * auu + c.diff(av) * auv + c.diff(bu) * sp.Symbol("bb") + c.diff(bv) * buv
    Dv = lambda c: c.diff(H) * H * Hv + c.diff(au) * auv + c.diff(av) * avv + c.diff(bu) * buv + c.diff(bv) * sp.Symbol("cc")
    curl = sp.simplify(Du(ov) - Dv(ou))
    verdict(sp.simplify(curl - K * H / 2) == 0 or sp.simplify(curl + K * H / 2) == 0, "the 1-form omega has the curl K times the area: omega(C2) - omega(C1) = integral of K between")
    pole = [sp.simplify(sp.limit(c * av, av, 0)) for c in (ou, ov)]
    print("     at r_v = 0 the form is", pole, "/ rho_v")

    # the homogeneous collapse a = eta^(1/n): a solution, and its horizon
    t, chi, a = sp.symbols("t chi a", positive=True)
    ok = True
    for N in (2, 3, 4):
        A, S = t**sp.Rational(1, N), sp.sqrt(N + 1) / N * sp.log(t)
        rr = A * chi
        d = {"u": lambda c: (c.diff(t) - c.diff(chi)) / 2, "v": lambda c: (c.diff(t) + c.diff(chi)) / 2}       # u = t - chi, v = t + chi, f = A^2
        for c in "uv":
            ok &= sp.simplify(d[c](d[c](rr)) - d[c](sp.log(A**2)) * d[c](rr) + rr * d[c](S)**2) == 0
        ok &= sp.simplify(rr * d["u"](d["v"](rr)) + (N - 1) * (d["u"](rr) * d["v"](rr) + A**2 / 4)) == 0
        ok &= sp.simplify(2 * rr * d["u"](d["v"](S)) + N * (d["u"](rr) * d["v"](S) + d["v"](rr) * d["u"](S))) == 0
        slope = N + 1 if MUT == "slope" else N
        ok &= sp.simplify(d["v"](rr).subs(chi, -slope * t)) == 0 and sp.simplify(d["u"](rr).subs(chi, slope * t)) == 0
        ok &= sp.simplify((A * slope * t) - (N + 1) * sp.integrate(A, t)) == 0
    verdict(ok, "homogeneous collapse, n = 2, 3, 4: r_v = 0 at chi = -n eta, r_u = 0 at chi = +n eta, there r = (D - 1) times the proper time from the singularity")


def cmd_planted():
    # a function with a known zero and a known pole
    x = 0.8 * np.sin(np.pi * np.arange(-30, 31) / 60)
    zero, pol = 0.31 - 0.24j, 0.55 + 0.35j
    f = ((x - zero) * (x - np.conj(zero)) / ((x - pol) * (x - np.conj(pol)))).real * np.exp(x)
    p, r, zs, _ = rational(x, f, 1e-11)
    want = zero * (1.01 if MUT == "zero" else 1)
    a, b = np.abs(zs - want).min(), np.abs(p - pol).min()
    verdict(a < 1e-6 and b < 1e-6, f"planted zero off by {a:.1e}, planted pole off by {b:.1e} (bar 1e-6)")

    # a planted horizon that ends in a singular time: P = 1 + xi / (c g(t)), g = 1 - cos t / cosh d, zero at xi = -c g(t)
    class Plant:
        X, c, d = 0.8, 0.4, 0.6
    N, M, k = 40, 96, np.fft.fftfreq(96, 1 / 96)
    g = lambda t: 1 - np.cos(t) / np.cosh(Plant.d)
    xi = Plant.X * np.sin(np.pi * (N - 2 * np.arange(N + 1)) / (2 * N))
    tt = 2 * np.pi * np.arange(M) / M
    Plant.F, Plant.kf = {"P": cheb_t(1 + np.multiply.outer(xi, 1 / (Plant.c * g(tt))), False)}, {"P": k}
    L, off = times(Plant), []
    for share in (0, 0.5, 0.9, 0.98):
        t = 1j * Plant.d * share + (0.1 if MUT == "time" else 0)
        true = -Plant.c * g(1j * Plant.d * share)
        q = horizon_at(L, t, near=true)
        off.append(abs(q[0] - true) if q else 9)
    verdict(max(off) < 1e-5, f"planted horizon at 0, 0.5, 0.9 and 0.98 of the way to its singular time, off by {' '.join(f'{v:.0e}' for v in off)} (bar 1e-5)")

    # a planted pair that meets at D = 3.7
    P = Pair()
    for D in (3.64, 3.66, 3.68, 3.72, 3.74):
        h = np.sqrt(complex((3.7 - D) * (0.02 + 0.03 * (3.7 - D)))) * (1j if MUT == "pair" else 1)
        P.add(D, (0.3 + 0.1 * (D - 3.7) + h, -0.5 - 9 * h), (0.3 + 0.1 * (D - 3.7) - h, -0.5 + 9 * h))
    e = fit_end(P.at)
    verdict(abs(e - 3.7) < 1e-9, f"planted meeting at 3.7 found at {e:.10f}")


def cmd_sample():
    os.makedirs(KW["out"], exist_ok=True)
    for k in STATES:
        if str(k) != KW.get("solution", str(k)):
            continue
        for folder, files in STATES[k].items():
            for D, f in files.items():
                name = f"s{k}_{D:g}.npz" if len(f"{D:g}") > 5 else f"s{k}_{D}.npz"
                o = os.path.join(KW["out"], name)
                if not os.path.exists(o):
                    sample(os.path.join(KW["raw2"], folder, f), o)


def follow(k, B, steps):
    """The last pair of rings of solution k at every stored D and at those of MORE: {D: (state, ring, ring)} and the Pair."""
    P, out, many = Pair(), {}, 7 if k == 4 else 4
    for D, z1, z2 in STARTS[k]:
        bg = near(B, D, many)
        a = ring(bg, z1, steps=steps)
        b = ring(bg, z2, steps=steps) if z2 else {m: np.conj(q) for m, q in a.items()}
        P.add(D, (a["x"], a["y"]), (b["x"], b["y"]))
        out[D] = bg, a, b
    want = sorted({b.D for b in B if b.D < 4.3} | set(MORE[k]))
    for sign in (1, -1):
        D = max(P.at) if sign > 0 else min(P.at)
        h = 0.001 if k == 4 else 0.03
        for t in want[::sign]:
            while (t - D) * sign > 1e-10:
                q = D + sign * min(h, abs(t - D))
                bg = near(B, q, many)
                w = P.step(bg, steps)
                if w is None:
                    h /= 2
                    if h < 1e-5:
                        print(f"solution {k}: the pair is lost at D {D:.5f} on the way to {t:.5f}")
                        return out, P
                    continue
                if abs(q - t) < 1e-10:
                    out[t] = (bg,) + w
                D, h = q, min(h * 1.5, 0.05)
    return out, P


def cmd_rings():
    k, new = int(KW["solution"]), []
    B, steps = load(k), 300 if k == 4 else 200
    out, P = follow(k, [b for b in B if b.D < 4.3], steps)
    worst = 0.0
    for D in sorted(out):
        bg, a, b = out[D]
        real = abs(a["x"].imag) < 1e-9
        for name, w in zip(("inner", "outer"), sorted((a, b), key=lambda q: q["x"].real)) if real else (("complex", a),):
            q = numbers(bg, w, steps=steps)
            om = closed_integral(bg, *(lambda p: (p[0].real, p[1]))(along(bg, w, 0.0, steps)))
            om -= 1j * np.pi * round(om.imag / np.pi)
            gap = own_gap(bg, w)
            row = dict(solution=k, D=D, ring=name, stored=int(any(abs(c.D - D) < 1e-9 for c in B)))
            for key, val in (("x", w["x"]), ("y", w["y"]), ("turns", w["angle"] / 2 / np.pi), ("trace", w["trace"])):
                row[key + "_re"], row[key + "_im"] = float(val.real), float(val.imag)
            row["T"] = q["T"]
            for key in ("W", "p2", "e2", "s2", "K"):
                row[key + "_re"], row[key + "_im"] = float(q[key].real), float(q[key].imag)
            row["W_time_re"] = float(q["W_time"].real)
            row["miss"] = f"{max(q['miss_shrink'], q['miss_1'], q['miss_3'], q['miss_5']):.0e}"
            row["miss_trace"], row["omega_abs"] = f"{q['miss_trace']:.0e}", f"{abs(om):.0e}"
            row["gap"] = f"{gap[0][0]:.4f}" if gap else ""
            for c in ("polar", "radar", "leaves"):
                v = at_reversal(bg, w, c, steps)
                good = v[2] < 1e-8 and abs(v[0]) < 5
                row[c + "_re"], row[c + "_im"] = (f"{v[0].real:.5f}", f"{v[0].imag:.5f}") if good else ("", "")
            new.append(row)
            worst = max(worst, q["miss_1"], q["miss_3"], abs(om))
            print(f"S{k} D {D:.5f} {name:7s} turns {row['turns_re']:.4f}{row['turns_im']:+.4f}i trace {row['trace_re']:.3f}{row['trace_im']:+.3f}i <W> {row['W_re']:.4f}{row['W_im']:+.4f}i "
                  f"<K> {row['K_re']:+.4f}{row['K_im']:+.4f}i omega {abs(om):.0e} miss {row['miss']} trace {row['miss_trace']} gap {row['gap']} polar r/T {row['polar_re']} {row['polar_im']}", flush=True)
    store("rings", new, lambda r: r["solution"] == str(k))
    e = fit_end(P.at)
    print(f"solution {k}: the pair meets at D = {e:.5f}")
    verdict(worst < 1e-3, f"largest miss of the identities and of omega = 0 over the rings of solution {k}: {worst:.1e} (bar 1e-3)")
    if k in END:
        verdict(abs(e - END[k]) < 2e-3, f"the meeting agrees with the stored end {END[k]} within 0.002")


def cmd_omega():
    k, new, good = int(KW["solution"]), [], True
    for bg in load(k):
        t, x = flat_curve(bg)
        least, clean = least_omega(bg)
        far = sum(connection(bg, a, 0.8, 0.0) for a in t[::2]).real * 4 * np.pi / len(t)
        nan = float("nan")
        om = second = length = acc = v = low = high = nan
        if x is not None and np.abs(np.diff(np.r_[x, x[0]])).max() < 0.02:
            om, second, length, acc, v = second_order(bg, t, x)
            low, high = float(x.min()), float(x.max())
            good &= least < om + 1e-3
        u = 2 * np.pi * np.arange(4096) / 4096
        psi = (np.exp(1j * np.multiply.outer(u, bg.kf["Q"])) @ (bg.F["Q"].T @ cheb.chebvander(0.0, bg.F["Q"].shape[0] - 1)[0])).real
        new.append(dict(solution=k, D=bg.D, half_period=bg.Delta / 2, mean_rate=float(np.abs(psi).mean() * 4 * np.pi / bg.Delta), omega_least=least, omega=float(om), second=float(second), estimate=float(om + second),
                        x_min=low, x_max=high, length=float(length), largest_acc=float(acc), largest_v=float(v), omega_far=float(far), w0=2 * math.atanh(1 / math.sqrt(bg.D - 1))))
        print(f"S{k} D {bg.D:.5f} half period {bg.Delta / 2:.4f}: no closed curve has omega below {least:+.5f}; K = 0 at xi {low:.3f} to {high:.3f}, omega {om:+.5f}, second order {second:.5f}, "
              f"sum {om + second:+.5f}; at xi 0.8 {far:.4f}, w0 {new[-1]['w0']:.4f}{'' if clean else '; K > 0 somewhere inside'}", flush=True)
    store("omega", new, lambda r: r["solution"] == str(k))
    if any(float(r["omega_least"]) < 0 for r in new):
        e = {key: crossing(new, key) for key in ("omega", "omega_least", "estimate")}
        print(f"solution {k}: omega of the curve K = 0 is zero at D {e['omega']:.5f}, the least omega at {e['omega_least']:.5f}; estimate of the end of the rings {e['estimate']:.5f}")
        good &= e["omega_least"] > e["estimate"]
    verdict(good, f"solution {k}: the least omega is at most that of the curve K = 0 at every D, and the bound lies above the estimate")


def crossing(q, key):
    """The D where a column changes sign, by a cubic through the two rows on either side."""
    q = sorted((r for r in q if float(r[key]) == float(r[key])), key=lambda r: float(r["D"]))
    D, v = np.array([float(r["D"]) for r in q]), np.array([float(r[key]) for r in q])
    i = next(i for i in range(len(D) - 1) if v[i] < 0 <= v[i + 1])
    j = slice(max(0, i - 1), i + 3)
    return float(sum(D[a] * math.prod((0 - v[b]) / (v[a] - v[b]) for b in range(*j.indices(len(D))) if b != a) for a in range(*j.indices(len(D)))))


SHARES = (0, 0.25, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98)
POLES = {1: (3.475, 3.5, 3.9, 4.0, 6.0), 2: (3.53125, 3.93125, 4.0), 3: (3.5, 3.75, 4.0), 4: (3.8, 4.0)}
TRACK = (0.7, 0.8, 0.9, 0.95)


def cmd_pole():
    new = []
    for k in SOLUTIONS:
        for bg in load(k):
            if all(abs(bg.D - D) > 1e-9 for D in POLES[k]):
                continue
            mine = []
            if MUT == "zero":                                        # the place where |grad r|^2 is not 0 but a little off it
                one = np.zeros_like(bg.F["P"])
                one[0, 0] = 0.1 * bg.mu
                bg.F["P"] = bg.F["P"] + one
            n, tf, (ts, res), L = bg.n, bg.flip()[0], center_pole(bg), times(bg)
            z, d, N = None, bg.lnT(ts) - bg.lnT(tf), lapse(bg)
            for f in SHARES:
                t = tf + (ts - tf) * f
                line = -n * bg.mu * (t - ts)
                q = horizon_at(L, t, near=line if z is None else z)
                if q is None or q[1] > 5e-3:
                    print(f"S{k} D {bg.D:g} at {f}: no zero that both fits have")
                    continue
                z = q[0]
                r = radius_at(bg, L, N, t, z) * np.exp(-bg.lnT(tf))
                away = (n + 1) * abs(time_from(bg, N, ts, t) * np.exp(-bg.lnT(tf)))      # (D - 1) |T - T*| / T(reversal)
                mine.append(dict(solution=k, D=bg.D, share=f, t_star_re=float((ts - tf).real), t_star_im=float(ts.imag), lnT_star_re=float(d.real), lnT_star_im=float(d.imag),
                                 residue=float(abs(res)), xi_re=float(z.real), xi_im=float(z.imag), ratio_re=float((z / line).real), ratio_im=float((z / line).imag),
                                 r_over_T=float(abs(r)), derived_r_over_T=float(away), fits=f"{q[1]:.0e}"))
            # the track's own meeting with the center: a cubic in the share through its points at TRACK
            u = {r["share"]: complex(r["xi_re"], r["xi_im"]) / (n * bg.mu * (ts - tf)) for r in mine if r["share"] in TRACK}
            want = math.sqrt(n + 1) / n
            if len(u) == len(TRACK):
                c = np.polyfit(list(u), list(u.values()), len(TRACK) - 1)
                z = min(np.roots(c), key=lambda v: abs(v - 1))
                slope = -np.polyval(np.polyder(c), z)
            else:
                z = slope = complex("nan")
            for r in mine:
                r.update(meets_re=float(z.real), meets_im=float(z.imag), slope_re=float(slope.real), slope_im=float(slope.imag))
            new += mine
            verdict(abs(abs(res) / want - 1) < 0.015 and abs(z - 1) < 0.01 and abs(slope - 1) < 0.05,
                    f"solution {k}, D {bg.D:g}: singular time {ts - tf:.5f}, residue {abs(res):.4f} (derived {want:.4f}); the horizon meets the center at {z:.4f} of the way there, "
                    f"with {slope:.4f} of the derived slope (bars 1.5 %, 1 %, 5 %)")
    if not MUT:
        store("pole", new, lambda r: True)


def cmd_gauge():
    import ring_map as rm
    rm.KW["terms"] = "90"
    starts = {3.45: ((0.0795, -0.8582), (0.09477, -0.90298)), 3.5: ((0.094619 - 0.014231j, -0.896872 + 0.044495j),)}
    mine = {3.45: ((0.3408, -0.7185), (0.3965, -1.1220)), 3.5: ((0.37337 - 0.04791j, -0.8895 + 0.36j),)}
    bgs, worst, apart = load(1), 0.0, 9.0
    for D in starts:
        f = os.path.join(KW["raw"], "I1231-macm3", "states", f"lift1231_D{D:.4f}_M256")
        os.makedirs(KW["out"], exist_ok=True)
        polar, bg, got = rm.load(rm.window_file(f, KW["out"], 0.18, 160, 0.02)), near(bgs, D), []
        for z in starts[D]:
            r = rm.newton(polar, np.array(z, complex), 0.0, 200)
            path, q = [], []
            rm.half(polar, np.array([r["x"], r["y"]]), 0.0, 200, path)
            for t, x, y in path:
                a, _, _, al, _, _ = (complex(c[0]) for c in polar.eval(np.real(t), np.array([x])))
                S = np.sqrt(y * y / a / a + 1)
                q.append((a**-2, al / x / S, y / a / S * al / a / x))
            w, rate, lost = np.array(q).T
            av = lambda c: (c * rate).sum() / rate.sum()
            got.append((r["turns"], r["trace"], av(w), av((lost / rate)**2), w.mean()))
        for z, p in zip(mine[D], got):
            w = ring(bg, z)
            q = numbers(bg, w)
            me = (w["angle"] / 2 / np.pi, w["trace"], q["W"], q["p2"], q["W_time"])
            for name, a, b in zip(("turns", "trace", "<W>", "<rho'^2>", "time mean of W"), p, me):
                print(f"D {D}: {name:15s} polar {a:.6f}, double-null {b:.6f}")
            worst, apart = max([worst] + [abs(a - b) for a, b in zip(p[:4], me[:4])]), min(apart, abs(p[4] - me[4]))
    verdict(worst < 1e-3, f"turns, trace and the averages over the angle agree in the two gauges: largest difference {worst:.1e} (bar 1e-3)")
    verdict(apart > 0.01, f"the means over the slices' own times do not: at least {apart:.4f} apart (bar 0.01)")


def cmd_check():
    R, O, P = rows("rings"), rows("omega"), rows("pole")
    F = lambda r, k: float(r[k])
    # (5) from the table's own columns
    worst = 0.0
    for r in R:
        n = F(r, "D") - 2
        c = lambda k: complex(F(r, k + "_re"), F(r, k + "_im"))
        worst = max(worst, abs(c("W") - (n - 1) / n + (c("K") / n + c("p2") - (0 if MUT == "matter" else c("s2"))) / (n + 1)))
        worst = max(worst, abs(c("K") - (n - 1 + n * (c("p2") - c("e2")))))
    verdict(worst < 1e-3, f"(5) and (6) on {len(R)} rings from the stored averages: largest miss {worst:.1e} (bar 1e-3)")
    miss = max(F(r, "omega_abs") for r in R)
    verdict(miss < 1e-3, f"omega = 0 on every ring: largest {miss:.0e} (bar 1e-3)")
    ends = {}
    for k in SOLUTIONS:
        at = {}
        for r in R:
            if int(r["solution"]) == k and F(r, "D") < 4.3:
                at.setdefault(F(r, "D"), []).append(complex(F(r, "x_re"), F(r, "x_im")))
        q = {D: (0, 0, ((v[0] - v[1]) / 2 if len(v) == 2 else 1j * v[0].imag)**2) for D, v in at.items()}
        ends[k] = fit_end({D: (0, 0, v[2].real) for D, v in q.items()}) + (0.05 if MUT == "end" else 0)
    for k in SOLUTIONS:
        mine = [r for r in O if int(r["solution"]) == k]
        if MUT == "bound":
            mine = [{**r, "omega_least": str(F(r, "omega_least") + 0.6)} for r in mine]
        b, e, known = crossing(mine, "omega_least"), crossing(mine, "estimate"), END.get(k, ends[k])
        verdict(abs(ends[k] - known) < 2e-3 and b > known and abs(e - known) < 0.012,
                f"solution {k}: rings end at {ends[k]:.5f} (stored {END.get(k, 'none')}), bound {b:.5f}, estimate {e:.5f} ({e - known:+.5f}, bar 0.012)")
    for r in O:
        if r is O[0]:
            worst = 0.0
        if 3.35 <= F(r, "D") <= 5 and int(r["solution"]) >= 3:
            worst = max(worst, abs(F(r, "omega_far") / F(r, "w0") - 1))
    verdict(worst < 0.01, f"solutions 3 and 4 from D 3.35 to 5: omega at xi 0.8 is 2 arcoth sqrt(D-1) within {worst:.1e} (bar 0.01)")
    last = [r for r in P if F(r, "share") == 0]
    z = max(abs(complex(F(r, "meets_re"), F(r, "meets_im")) * (1.02 if MUT == "pole" else 1) - 1) for r in last)
    c = max(abs(complex(F(r, "slope_re"), F(r, "slope_im")) - 1) for r in last)
    verdict(len(last) == sum(map(len, POLES.values())) and z < 0.01 and c < 0.05, f"the horizon meets the center at its singular time, {len(last)} states: within {z:.4f} of the way, slope within {c:.3f} of the derived one (bars 0.01, 0.05)")
    # the same rings in the tables of two other programs (double-null gauge, t = 0)
    theirs = [(1, r["D"], r["x"], "0", r["trace"], "0") for r in csv.DictReader(open(os.path.join(HERE, "ring_end_rings.csv"))) if r["sampling"] == "nq160"]
    theirs += [(int(r["solution"]), r["D"], r["x_re"], r["x_im"], r["trace_re"], r["trace_im"]) for r in csv.DictReader(open(os.path.join(HERE, "ring_map_above.csv")))]
    theirs += [(1, r["D"], r["x_re"], r["x_im"], r["trace_re"], r["trace_im"]) for r in csv.DictReader(open(os.path.join(HERE, "ring_map_complex.csv")))
               if r["gauge"] == "rt" and float(r["tau0"]) == 0 and float(r["D"]) < 4.3]
    off, count = [], 0
    for r in R:
        if r["stored"] != "1":
            continue
        x, tr = complex(F(r, "x_re"), F(r, "x_im")), complex(F(r, "trace_re"), F(r, "trace_im"))
        q = [(abs(complex(float(a[2]), float(a[3])) - x), abs(complex(float(a[4]), float(a[5])) - tr) / max(1, abs(tr))) for a in theirs
             if a[0] == int(r["solution"]) and abs(float(a[1]) - F(r, "D")) < 1e-6]
        if q and min(q)[0] < 0.01:
            off.append(min(q))
            count += 1
    dx, dt = max(a[0] for a in off), max(a[1] for a in off)
    verdict(count > 20 and dx < 1e-4 and dt < 0.02, f"{count} rings stand in ring_end_rings.csv, ring_map_above.csv or ring_map_complex.csv too: largest difference {dx:.1e} in xi and {dt:.1e} of the trace (bars 1e-4, 0.02)")
    # the reversal's r / T is no law: spread over the solutions at the end of their rings
    v = {}
    for k in SOLUTIONS:
        q = sorted((abs(F(r, "D") - ends[k]), F(r, "polar_re")) for r in R if int(r["solution"]) == k and r["ring"] == "complex" and r["polar_re"])
        v[k] = q[0][1] if MUT != "shift" else 0.58
    verdict(max(v.values()) / min(v.values()) > 1.2, "r/T of the ring at the reversal, polar slice, just above the end: " + ", ".join(f"{a:.3f}" for a in v.values()) + " (no common value: spread above 20 %)")


if __name__ == "__main__":
    known = {"derive": ("sign", "slope"), "planted": ("zero", "time", "pair"), "pole": ("zero",), "check": ("matter", "end", "bound", "pole", "shift")}
    if MUT and MUT not in known.get(sys.argv[1] if len(sys.argv) > 1 else "", ()):
        sys.exit(f"--mutate={MUT} does not belong to this command")
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if "cmd_" + cmd not in globals():
        sys.exit(__doc__)
    globals()["cmd_" + cmd]()
    print("FAILED" if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
