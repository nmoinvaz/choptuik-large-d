#!/usr/bin/env python3
"""The momentum and field equations of a finite-D state of the series solver ladder/, in float64 (#1326).

    python3 series_low_fields.py STATE D [--mutate=lapse|omega] [--tol=1e-6]

The series of E and ln c in v = u/(u + a) stop converging before the light cone at low D: g = 1 - 2m/r obeys a linear
equation in u, so E = 2c'/c has poles where g vanishes at complex u.  So the series of E and ln c are used only up to
v = V0.  From there, at each time theta, g, dg/dtheta and ln c are integrated in v from the series of Y and Z:

    g_u = ((n - 1)(1 - g) - u g P) / 2u,   (ln c)_u = (n - 1)(1 - g) / 2ug,   P = (Y^2 + u Z^2 / n) / 2.

The Hamiltonian and slicing equations hold by construction.  The momentum, wave and dphi equations are evaluated at
u = e (s x)^2, with x on the ray w x' = x - c(e x^2, theta) and s the fraction of the way to the cone, and are relative
to their largest term.  Exit 1 when one passes --tol.  --mutate=lapse raises (ln c)_u by 1 part in 1000 and
--mutate=omega moves omega by 1 part in 1e4."""
import argparse, json, math, sys
from fractions import Fraction
import numpy as np
import ladder_n as L

NAMES = ("momentum", "wave", "dphi")
V0, V1, STEPS = 0.2, 0.975, 1600


def fields(M, J, a, Y, Z, e, extra=40):
    """the coefficients of Y, Z, E, ln c: [power of v, harmonic 0..Lc]"""
    Lc = 2 * M + 8
    N = 4 * Lc
    Jx = J + extra
    e1 = e / (1 - e)

    def grid(F):
        spec = np.zeros((Jx + 1, N // 2 + 1), complex)
        spec[:J + 1, 1:M + 1:2] = F
        return np.fft.irfft(spec, N, axis=1) * N

    def cut(g):
        s = np.fft.rfft(g) / N
        s[Lc + 1:] = 0
        return np.fft.irfft(s, N) * N

    def product(f, g, j):
        return cut(np.einsum("ij,ij->j", f[:j + 1], g[j::-1]))

    y, z = grid(Y), grid(Z)
    E, P, G, lnc = (np.zeros((Jx + 1, N)) for _ in range(4))
    R = np.zeros(N)
    Q = np.zeros(N)
    for j in range(Jx + 1):
        if j:
            R = R + a * product(z, z, j - 1)
        P[j] = product(y, y, j) / 2 + e / 2 * R
        if j:
            G[j - 1] = P[j - 1] - E[j - 1]
            Q = Q + a * product(E, G, j - 1)
        rhs = P[j] + e1 * Q
        if j >= 2:
            rhs = rhs + 2 * e1 * (j - 1) * E[j - 1]
        E[j] = rhs / (1 + e1 * (2 * j + 2))
        if j < Jx:
            rhs = a / 2 * E[j]
            if j >= 1:
                rhs = rhs + 2 * j * lnc[j]
            if j >= 2:
                rhs = rhs - (j - 1) * lnc[j - 1]
            lnc[j + 1] = rhs / (j + 1)
    return {k: (np.fft.rfft(f, axis=1) / N)[:, :Lc + 1] for k, f in (("Y", y), ("Z", z), ("E", E), ("L", lnc))}


def waves(th, Lc):
    w = np.exp(1j * np.outer(th, np.arange(Lc + 1)))
    w[:, 1:] *= 2
    return w


class Radial:
    """g, dg/dtheta and ln c on the times theta = -pi k / RAY, k = 0 .. 2 RAY - 1"""

    def __init__(self, M, J, a, Y, Z, n, mutate=None, ray=400):
        self.a, self.n, self.ray = a, n, ray
        self.lapse = 1.001 if mutate == "lapse" else 1.0
        self.j = np.arange(J + 1)
        k = np.arange(1, M + 1, 2)
        self.th = -math.pi / ray * np.arange(2 * ray)
        self.W = np.exp(1j * np.outer(self.th, k))
        self.Y, self.Z, self.ik = Y, Z, 1j * k
        F = fields(M, J, a, Y, Z, 1 / n)
        u, p = a * V0 / (1 - V0), V0 ** np.arange(F["E"].shape[0])
        Lc = F["E"].shape[1] - 1
        T = waves(self.th, Lc)
        E = (T @ (p @ F["E"])).real
        Et = (T @ (p @ F["E"] * 1j * np.arange(Lc + 1))).real
        g = 1 / (1 + u * E / (n - 1))
        state = np.array([g, -g * g * u * Et / (n - 1), (T @ (p @ F["L"])).real])
        self.h = (V1 - V0) / STEPS
        self.grid = [state]
        here = self.sources(V0)
        for i in range(STEPS):
            mid, end = self.sources(V0 + (i + 0.5) * self.h), self.sources(V0 + (i + 1) * self.h)
            state = self.step(state, V0 + i * self.h, self.h, here, mid, end)
            self.grid.append(state)
            here = end

    def sources(self, v, k=slice(None)):
        """Y, Z and their theta derivatives"""
        p, W = v ** self.j, self.W[k]
        y, z = p @ self.Y, p @ self.Z
        return [2 * (W @ c).real for c in (y, y * self.ik, z, z * self.ik)]

    def rate(self, s, v, src):
        g, gt, _ = s
        n, u = self.n, self.a * v / (1 - v)
        y, yt, z, zt = src
        P, Pt = (y * y + u * z * z / n) / 2, y * yt + u * z * zt / n
        d = 2 * v * (1 - v)
        return np.array([((n - 1) * (1 - g) - u * g * P) / d, (-(n - 1) * gt - u * (Pt * g + P * gt)) / d,
                         self.lapse * (n - 1) * (1 - g) / (g * d)])

    def step(self, s, v, h, here, mid, end):
        k1 = self.rate(s, v, here)
        k2 = self.rate(s + h / 2 * k1, v + h / 2, mid)
        k3 = self.rate(s + h / 2 * k2, v + h / 2, mid)
        k4 = self.rate(s + h * k3, v + h, end)
        return s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    def at(self, u, k):
        """g, dg/dtheta, ln c at radius u and time k, V0 <= v <= V1"""
        v = u / (u + self.a)
        if not V0 <= v <= V1:
            raise ValueError(f"v = {v} is outside [{V0}, {V1}]")
        i = min(int((v - V0) / self.h), STEPS - 1)
        v0, k = V0 + i * self.h, [k]
        h = v - v0
        src = [self.sources(x, k) for x in (v0, v0 + h / 2, v)]
        return self.step(self.grid[i][:, k], v0, h, *src)[:, 0]


def cone(R, w, periods=12):
    """the periodic ray w x' = x - c(e x^2, theta), integrated backward in theta, where it attracts"""
    h, m = -2 * math.pi / R.ray, 2 * R.ray

    def f(x, k):
        return (x - math.exp(R.at(x * x / R.n, k % m)[2])) / w

    x, path = 1.3, []
    for i in range(R.ray * periods):
        k = 2 * i
        k1 = f(x, k)
        k2 = f(x + h / 2 * k1, k + 1)
        k3 = f(x + h / 2 * k2, k + 1)
        k4 = f(x + h * k3, k + 2)
        x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if i >= R.ray * (periods - 1) - 1:
            path.append(((k + 2) % m, x))
    return path


def value(F, j, v, dvdu, th):
    """F, dF/du, dF/dtheta of a series in v with odd harmonics"""
    k = np.arange(1, 2 * F.shape[1], 2)
    p, W = v ** j, np.exp(1j * th * k)
    row = 2 * (F @ W).real
    return p @ row, (j[1:] * p[:-1]) @ row[1:] * dvdu, p @ (2 * (F @ (W * 1j * k)).real)


def equations(R, w, u, k):
    n, a, v = R.n, R.a, u / (u + R.a)
    (Y, Yu, Yt), (Z, Zu, Zt) = (value(F, R.j, v, a / (u + a) ** 2, R.th[k]) for F in (R.Y, R.Z))
    g, gt, lnc = R.at(u, k)
    P = (Y * Y + u * Z * Z / n) / 2
    gu = ((n - 1) * (1 - g) - u * g * P) / (2 * u)
    lnu = (n - 1) * (1 - g) / (2 * u * g)
    A, Au, At = g ** -0.5, -gu * g ** -1.5 / 2, -gt * g ** -1.5 / 2
    c, r, sn = math.exp(lnc), math.sqrt(n * u), math.sqrt(n)
    pt, pr = c * Y / (2 * sn), math.sqrt(u) * Z / (2 * n)
    flux = c * pr
    flux_u = math.sqrt(u) / (2 * n) * c * (lnu * Z + Zu) + c * Z / (4 * n * math.sqrt(u))
    terms = {"momentum": [(2 * u * Au + w * At) / (r * A), -2 * pt * pr],
             "wave": [(2 * u * Yu + w * Yt + Y) / (2 * sn), -2 * u / r * flux_u, -flux * n / r],
             "dphi": [2 * u / r * c * (lnu * Y + Yu) / (2 * sn),
                      -math.sqrt(u) * (2 * Z + 2 * u * Zu + w * Zt) / (2 * n)]}
    return {name: (abs(sum(t)), max(map(abs, t))) for name, t in terms.items()}, c, g


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("state")
    ap.add_argument("D")
    ap.add_argument("--mutate", choices=["lapse", "omega"])
    ap.add_argument("--tol", type=float, default=1e-6)
    args = ap.parse_args()
    M, J, a, w, Y, Z = L.read(args.state)
    n = float(Fraction(args.D) - 2)
    if args.mutate == "omega":
        w *= 1.0001
    R = Radial(M, J, a, Y, Z, n, args.mutate)
    path = cone(R, w)
    xs = [x for _, x in path]
    rows, min_g = {}, 1.0
    for s in (0.5, 0.7, 0.85, 1.0, 1.05):
        res = {name: [0.0, 0.0] for name in NAMES}
        v_max = 0.0
        for i in range(0, R.ray, R.ray // 40):
            k, x = path[i]
            u = (s * x) ** 2 / n
            if u < a * V0 / (1 - V0):
                continue
            r, c, g = equations(R, w, u, k)
            for name, (miss, size) in r.items():
                res[name] = [max(res[name][0], miss), max(res[name][1], size)]
            v_max, min_g = max(v_max, u / (u + a)), min(min_g, g)
        rows[s] = {name: miss / size for name, (miss, size) in res.items()}
        print(f"s {s:4}  v <= {v_max:.3f}  " + "  ".join(f"{name} {rows[s][name]:.1e}" for name in NAMES))
    bad = sorted({name for r in rows.values() for name in NAMES if not r[name] < args.tol})
    print(json.dumps(dict(M=M, J=J, a=a, D=args.D, x_cone_min=min(xs), x_cone_max=max(xs),
                          cone_closes=abs(path[-1][1] - path[0][1]), min_1_minus_2m_over_r=min_g, tol=args.tol,
                          worst=max(r[name] for r in rows.values() for name in NAMES), failed=bad)))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
