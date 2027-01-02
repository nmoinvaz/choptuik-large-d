#!/usr/bin/env python3
"""wave_second.py: a second program for test waves on solution 1, and their energy balance (#1335; notes/RING_WAVES_SECOND.md).

The wave box phi = 0 of angular number l on ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n, in x = r/(-t), tau = -ln(-t), with
W = phi = x^l f, Pi = (d_tau + x d_x) W / c = x^l g, c = alpha/a.  f and g are polynomials in y^2, x = sinh(3.5 y)/sinh 3.5,
orthonormalized by the Arnoldi recurrence and projected (Galerkin) in the inner products of the weight x^(2l+n) dx, so that the
energy estimate of the equations holds for the discrete system; nothing is imposed at x = 1, the light cone.  Time is Radau IIA
(3 stages), and the rates are the eigenvalues of the matrix of the map over half an echo.  The cone x = 1 lets non-smooth
solutions of every rate below (n-1)/2 into the energy space, so a mode counts only when its eigenvector is smooth (its last
quarter of coefficients below 1e-3) and a higher degree has one within 1e-3 of it.  Nothing is shared with ring_waves.py: the
background is read here from the stored state and integrated between its nodes by this file's own equations and its own
series at x = 1.  Float64 only.

    wave_second.py derive  [--mutate=drop_a|flux|vector]         the wave equations from the metric and the energy identity (sympy)
    wave_second.py check   [--mutate=dtau|flat|field] [--out=CSV]  planted truths: the reading of a state, flat space, the field of solution 1
    wave_second.py constraint [--raw=DIR] [--mutate=planted|harmonic] [--out=CSV]  the momentum constraint of stored states
    wave_second.py rates   --out=CSV [--procs=4] [--mutate=speed|degree]  leading rates at D = 3.4 to 3.6, l = 2, 4, 8, 16
    wave_second.py rates   --field=vector --out=CSV [--procs=2] [--mutate=term]  the vector type beside the test wave, and
        where each stops growing (also writes _ends.csv)
    wave_second.py balance --out=CSV [--procs=4] [--mutate=source] the energy balance of the leading wave, three energies
    wave_second.py states  --bg=BG --out=CSV [--procs=4] [--mutate=c]  compactness, c at the centre, light times, D = 3.2 to 4

The CSV files and the commands that write them, from the repository root:
    python3 solver/newmath/wave_second.py check   --out=solver/newmath/wave_second_checks.csv
    python3 solver/newmath/wave_second.py constraint --raw=../choptuik-large-d-raw/I1231-macm3/states --out=solver/newmath/wave_second_constraint.csv
        (also writes wave_second_constraint_x.csv and wave_second_constraint_k.csv; the clone is
        git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw)
    python3 solver/newmath/wave_second.py rates   --out=solver/newmath/wave_second_rates.csv
    python3 solver/newmath/wave_second.py rates   --field=vector --out=solver/newmath/wave_second_vector.csv --procs=2
        (also writes wave_second_vector_ends.csv)
    python3 solver/newmath/wave_second.py balance --out=solver/newmath/wave_second_balance.csv
    python3 solver/newmath/wave_second.py states  --bg=BG --out=solver/newmath/wave_second_states.csv
    python3 solver/newmath/wave_second.py compare --out=solver/newmath/wave_second_compare.csv [--theirs=DIR] [--mutate=weight]
compare reads ring_waves_cause_energy.csv and ring_waves_cause_rates.csv (of ring_waves_cause.py, a separate program) from DIR,
by default this folder.
BG holds the samples of the states, made by light_rays.py (S = hp/data/lowD_states):
    light_rays.py sample S/STATE.npz --out=BG --Nq=400 --refine=20     (D = 3.4 to 3.475; Nq = 240 to D = 3.7, 160 at D = 4)
    light_rays.py rings BG/*.npz --out=CSV     (one run for each of D = 3.4, 3.425, 3.45, 3.475; the rows together, by D and x,
        are solver/newmath/wave_second_rings.csv)
"""
import argparse
import csv
import json
import math
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import lu_factor, lu_solve

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
STATES = os.path.join(ROOT, "hp", "data", "lowD_states")
RING = os.path.join(ROOT, "solver", "newmath", "ring_waves_rates.csv")
STATE_OF_D = {
    "3.4": "lowDmac_D3.4000_M160",
    "3.45": "lowDmac15_D3.4500_M160",
    "3.5": "lowDmac15_D3.5000_M160",
    "3.55": "lowDmac15_D3.5500_M160",
    "3.6": "lowDhm_D3.6000_M96",
}
LS = (2, 4, 8, 16)
X_SERIES = 0.9   # beyond this x the background is the series in 1 - x
NBASE = 96       # degree of the field of solution 1's polynomials in y^2
KAPPA = 3.5      # x = sinh(KAPPA y) / sinh(KAPPA): the points crowd at the centre, where the background varies on x ~ 0.05
TAIL = 1e-3      # a mode counts as smooth when the last quarter of its coefficients is this small
SAME = 1e-3      # and as found again when the higher degree has one this close in Re plus |Im|


def degrees(l):
    """degree of the wave's polynomials in y^2, and the higher one: l = 16 is not resolved below 160."""
    return (96, 128) if l <= 8 else (160, 192)


def steps(l):
    """time steps in half an echo: at l = 16, 200 steps leave an error of 6e-3 in Re lambda."""
    return 200 if l <= 4 else 400 if l <= 8 else 800


# ---------------------------------------------------------------- the background
class Background:
    """c, a, p, m of a stored state at any x in [0, 1], on the half grid theta_j = pi j / M of one echo."""

    def __init__(self, name, sign=1.0):
        z = np.load(os.path.join(STATES, name + ".npz"))
        meta = json.loads(str(z["meta"]))
        Z = z["zh"] + z["zl"]
        M, K = meta["M"], len(meta["nodes"])
        self.name, self.M, self.D = name, M, meta["D"]
        self.n = meta["D"] - 2.0
        self.nodes = np.array(meta["nodes"])
        self.c0 = Z[M:2 * M]
        self.p1 = Z[:M]
        self.st = Z[2 * M:2 * M + 4 * M * K].reshape(K, 4, M)   # p, m, a, c
        self.mh, self.ah = Z[-2 * M - 1:-M - 1], Z[-M - 1:-1]
        self.Delta = Z[-1]
        self.omega = sign * 2.0 * math.pi / self.Delta
        self.T = self.Delta / 2.0
        self._k = np.arange(M + 1)
        self._series = None

    def dtheta(self, h, parity):
        """d/dtheta of a half-grid field with h(theta + pi) = parity h(theta)."""
        F = np.fft.rfft(np.concatenate([h, parity * h], axis=-1), axis=-1) * (1j * self._k)
        F[..., -1] = 0.0
        return np.fft.irfft(F, n=2 * self.M, axis=-1)[..., :self.M]

    def rhs(self, x, s):
        p, m, a, c = s
        n, om = self.n, self.omega
        g = (n - 1.0) * (a * a - 1.0)
        src = n * c * (p + m) / (2.0 * x)
        pt, mt = om * self.dtheta(np.array([p, m]), -1.0)
        return np.array([
            (c * g * p / x - c * p / x + src - pt) / (x - c),
            (-c * g * m / x + c * m / x - src - mt) / (x + c),
            a * (p * p + m * m - g) / (2.0 * x),
            c * g / x,
        ])

    def step_size(self, x, s):
        gap = np.min(np.abs(x - s[3]))
        return min(gap / (abs(self.omega) * self.M), 0.1 * x / (self.n + 1.0), 0.002)

    def march(self, x, s, x1):
        """RK4 in x from x to x1 >= x."""
        while x1 - x > 1e-14:
            h = min(self.step_size(x, s), x1 - x)
            k1 = self.rhs(x, s)
            k2 = self.rhs(x + h / 2, s + h / 2 * k1)
            k3 = self.rhs(x + h / 2, s + h / 2 * k2)
            k4 = self.rhs(x + h, s + h * k3)
            s = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            x += h
        return s

    def series(self, kmax=120):
        """coefficients in u = 1 - x of p, m, a, c at the cone x = 1, where c = 1."""
        if self._series is not None:
            return self._series
        M, n, om = self.M, self.n, self.omega
        eye = np.eye(M)
        Dodd = self.dtheta(eye, -1.0).T
        P, Q, A, C = (np.zeros((kmax + 2, M)) for _ in range(4))
        C[0], A[0], Q[0] = 1.0, self.ah, self.mh

        def mul(X, Y, k):
            return np.einsum("jt,jt->t", X[:k + 1], Y[k::-1]) if k >= 0 else np.zeros(M)

        def series_of(X, Y, k):
            return np.array([mul(X, Y, j) for j in range(k + 1)])

        def gee(k):
            a2 = series_of(A, A, k)
            a2[0] -= 1.0
            return (n - 1.0) * a2

        g0 = gee(0)[0]
        P[0] = np.linalg.solve(om * Dodd + np.diag(1.0 - g0 - n / 2.0), n / 2.0 * Q[0])
        small = 0
        for k in range(1, kmax + 1):
            a2 = series_of(A, A, k - 1)
            sq = series_of(P, P, k - 1) + series_of(Q, Q, k - 1)
            Ra = mul(A, sq, k - 1) + (n - 1.0) * (A[k - 1] - mul(A, a2, k - 1))
            A[k] = ((k - 1) * A[k - 1] - Ra / 2.0) / k
            C[k] = ((k - 1) * C[k - 1] - mul(C, gee(k - 1), k - 1)) / k
            # the m equation at order k - 1, linear in m_k with coefficient -2k
            qm = om * self.dtheta(Q[k - 1], -1.0) - (om * self.dtheta(Q[k - 2], -1.0) if k >= 2 else 0.0)
            W = np.array([(j + 1) * Q[j + 1] - j * Q[j] for j in range(k)])   # (1 - u) d_u m, with m_k = 0
            F = C[:k].copy()
            F[0] += 1.0
            if k >= 2:
                F[1] -= 1.0
            gm = gee(k - 1)
            gm[0] -= 1.0
            E = qm - mul(F, W, k - 1) + mul(series_of(C, gm, k - 1), Q, k - 1) + n / 2.0 * mul(C, P[:k] + Q[:k], k - 1)
            Q[k] = E / (2.0 * k)
            # the p equation at order k, linear in p_k through (1 + c_1) k + omega d_theta + 1 - g_0 - n/2
            g = gee(k)
            G = -g
            G[0] += 1.0
            F = -C[:k + 1].copy()
            F[0] = 0.0
            F[1] -= 1.0
            W = np.array([(j + 1) * P[j + 1] - j * P[j] for j in range(k)] + [-k * P[k]])
            E = (-om * self.dtheta(P[k - 1], -1.0) - mul(F, W, k) + mul(series_of(C, G, k), P, k)
                 - n / 2.0 * mul(C, P[:k + 1] + Q[:k + 1], k))
            L = om * Dodd + np.diag((1.0 + C[1]) * k + 1.0 - g0 - n / 2.0)
            P[k] = np.linalg.solve(L, -E)
            tail = max(np.abs(X[k]).max() for X in (P, Q, A, C)) * (1.0 - X_SERIES + 0.005) ** k
            small = small + 1 if tail < 1e-13 else 0
            if small >= 3:
                break
        else:
            raise RuntimeError("series at x = 1 did not converge: last term %.1e" % tail)
        self._series = np.stack([P[:k + 1], Q[:k + 1], A[:k + 1], C[:k + 1]], axis=1)
        return self._series

    def at_cone(self, x):
        S = self.series()
        u = 1.0 - x
        out = S[-1].copy()
        for k in range(len(S) - 2, -1, -1):
            out = out * u + S[k]
        return out

    def node_state_at_centre(self, x):
        """below the first node: c and a - 1 even in x, p and m odd, from the centre data and that node."""
        x0 = self.nodes[0]
        p0, m0, a0, c0 = self.st[0]
        q = (x / x0) ** 2
        r = x / x0
        return np.array([r * ((1 - q) * self.p1 * x0 + q * p0), r * (-(1 - q) * self.p1 * x0 + q * m0),
                         1.0 + q * (a0 - 1.0), self.c0 + q * (c0 - self.c0)])

    def table(self, xs):
        """p, m, a, c at the points xs, shape (len(xs), 4, M), and the mismatch at each node passed."""
        xs = np.asarray(xs, float)
        out = np.empty((len(xs), 4, self.M))
        order = np.argsort(xs)
        node, x, s = -1, 0.0, None
        miss = {}
        for i in order:
            t = xs[i]
            if t < self.nodes[0]:
                out[i] = self.node_state_at_centre(t)
                continue
            if t > X_SERIES:
                out[i] = self.at_cone(t)
                continue
            j = int(np.searchsorted(self.nodes, t, side="right") - 1)
            if j != node:
                node, x, s = j, self.nodes[j], self.st[j].copy()
            s = self.march(x, s, t)
            x = t
            out[i] = s
        return out

    def reading_errors(self):
        """node to node in x, and the series against the last node."""
        march = max(np.abs(self.march(self.nodes[i], self.st[i].copy(), self.nodes[i + 1]) - self.st[i + 1]).max()
                    for i in range(len(self.nodes) - 1))
        cone = np.abs(self.at_cone(self.nodes[-1]) - self.st[-1]).max()
        return march, cone


def trig(samples, theta, parity, deriv=0):
    """trigonometric interpolation in theta of half-grid samples along the last axis; shape (..., len(theta))."""
    M = samples.shape[-1]
    F = np.fft.rfft(np.concatenate([samples, parity * samples], axis=-1), axis=-1) / (2 * M)
    k = np.arange(M + 1)
    E = np.exp(1j * np.outer(k, theta)) * 2.0
    E[0] = 1.0
    E[M] = E[M].real / 2.0
    return np.real(F @ (E * (1j * k[:, None]) ** deriv))


# ---------------------------------------------------------------- the wave
def x_of_y(y):
    """x, dx/dy, d2x/dy2."""
    sh = math.sinh(KAPPA)
    return np.sinh(KAPPA * y) / sh, KAPPA * np.cosh(KAPPA * y) / sh, KAPPA ** 2 * np.sinh(KAPPA * y) / sh


class Basis:
    """two sets of polynomials of degree N in y^2: orthonormal in int x^d u v dx (for g), and in int x^d (u' v' + u v) dx
    (for f), d = 2 l + n."""

    def __init__(self, l, n, N):
        Q = 3 * N + 80
        t, wt = leggauss(Q)
        self.y = (t + 1.0) / 2.0
        self.x, self.xy, self.xyy = x_of_y(self.y)
        self.w = wt / 2.0 * self.xy * self.x ** (2 * l + n)     # int_0^1 x^d F dx = sum w F(x)
        self.N = N
        self.Gv, self.Gy, _, self.HG = self.arnoldi(energy=False)
        self.Fv, self.Fy, self.Fyy, self.HF = self.arnoldi(energy=True)

    def arnoldi(self, energy):
        y, N = self.y, self.N
        V = np.zeros((3, len(y), N + 1))       # value, d/dy, d2/dy2
        H = np.zeros((N + 1, N + 1))

        def inner(u, uy, B, By):
            out = B.T @ (self.w * u)
            if energy:
                out = out + By.T @ (self.w * uy / self.xy ** 2)
            return out

        one, zero = np.ones(len(y)), np.zeros(len(y))
        H[0, 0] = math.sqrt(float(inner(one, zero, one, zero)))
        V[0, :, 0] = 1.0 / H[0, 0]
        z = 2.0 * y * y - 1.0
        for k in range(N):
            q, qy, qyy = V[0, :, k], V[1, :, k], V[2, :, k]
            u, uy, uyy = z * q, 4.0 * y * q + z * qy, 4.0 * q + 8.0 * y * qy + z * qyy
            for _ in range(2):
                co = inner(u, uy, V[0, :, :k + 1], V[1, :, :k + 1])
                u, uy, uyy = u - V[0, :, :k + 1] @ co, uy - V[1, :, :k + 1] @ co, uyy - V[2, :, :k + 1] @ co
                H[:k + 1, k + 1] += co
            H[k + 1, k + 1] = math.sqrt(float(inner(u, uy, u, uy)))
            V[0, :, k + 1], V[1, :, k + 1], V[2, :, k + 1] = u / H[k + 1, k + 1], uy / H[k + 1, k + 1], uyy / H[k + 1, k + 1]
        return V[0], V[1], V[2], H

    def at(self, H, xs):
        """values and x derivatives of the basis of recurrence H at the points xs, each (len(xs), N + 1)."""
        y = np.arcsinh(np.asarray(xs, float) * math.sinh(KAPPA)) / KAPPA
        V = np.zeros((2, len(y), self.N + 1))
        V[0, :, 0] = 1.0 / H[0, 0]
        z = 2.0 * y * y - 1.0
        for k in range(self.N):
            q, qy = V[0, :, k], V[1, :, k]
            u = z * q - V[0, :, :k + 1] @ H[:k + 1, k + 1]
            uy = 4.0 * y * q + z * qy - V[1, :, :k + 1] @ H[:k + 1, k + 1]
            V[0, :, k + 1], V[1, :, k + 1] = u / H[k + 1, k + 1], uy / H[k + 1, k + 1]
        return V[0], V[1] / x_of_y(y)[1][:, None]


class Wave:
    """the unknowns are the coefficients of f and of g = Pi / x^l:
        d_tau f = -x f_x - l f + c g                                   projected in int x^d (u' v' + u v),
        d_tau g = -x g_x - (l+1) g - c l^2 (a^2-1) f / x^2 + c x^-d (x^d f_x)_x + c_x f_x    projected in int x^d u v,
    the last two terms integrated by parts to -int x^d c v' f_x + v(1) f_x(1).  Nothing is imposed at x = 1."""

    def __init__(self, basis, l, n, c, a, k, T, omega, speed=1.0, shift=0.0):
        """c, a, k = (a^2 - 1)/x^2: callables of theta returning values at basis.x; l^2 - shift multiplies k in the g equation."""
        self.basis, self.l, self.n, self.c, self.a, self.k = basis, l, n, c, a, k
        self.T, self.omega, self.speed, self.shift = T, omega, speed, shift
        self.size = 2 * (basis.N + 1)

    def operators(self, taus):
        b, l, n, speed = self.basis, self.l, self.n, self.speed
        th = self.omega * np.asarray(taus)
        C, A, K = self.c(th), self.a(th), self.k(th)
        x, w, m = b.x, b.w, b.N + 1
        Fv, Gv = b.Fv, b.Gv
        Fx = b.Fy / b.xy[:, None]
        Fxx = b.Fyy / b.xy[:, None] ** 2 - (b.xyy / b.xy ** 3)[:, None] * b.Fy
        Gx = b.Gy / b.xy[:, None]
        edge = np.outer(b.at(b.HG, [1.0])[0][0], b.at(b.HF, [1.0])[1][0])
        Rf = -speed * x[:, None] * Fx - l * Fv                   # the f equation without c g, and its x derivative
        Rfx = -speed * x[:, None] * Fxx - (l + speed) * Fx
        Off = Fx.T @ (w[:, None] * Rfx) + Fv.T @ (w[:, None] * Rf)
        Ogg = Gv.T @ (w[:, None] * (-speed * x[:, None] * Gx - (l + 1) * Gv))
        out = []
        for t in range(len(th)):
            c, a, k = C[:, t], A[:, t], K[:, t]
            cx = c * (n - 1.0) * (a * a - 1.0) / x
            O = np.empty((self.size, self.size))
            O[:m, :m] = Off
            O[:m, m:] = Fx.T @ ((w * cx)[:, None] * Gv + (w * c)[:, None] * Gx) + Fv.T @ ((w * c)[:, None] * Gv)
            O[m:, :m] = edge - Gx.T @ ((w * c)[:, None] * Fx) - Gv.T @ ((w * c * (l * l - self.shift) * k)[:, None] * Fv)
            O[m:, m:] = Ogg
            out.append(O)
        return out


S6 = math.sqrt(6.0)
RADAU_A = np.array([[(88 - 7 * S6) / 360, (296 - 169 * S6) / 1800, (-2 + 3 * S6) / 225],
                    [(296 + 169 * S6) / 1800, (88 + 7 * S6) / 360, (-2 - 3 * S6) / 225],
                    [(16 - S6) / 36, (16 + S6) / 36, 1 / 9]])
RADAU_C = np.array([(4 - S6) / 10, (4 + S6) / 10, 1.0])


def evolve(wave, Y, nt, keep=False):
    """Y over one half echo in nt steps of Radau IIA; with keep, the values after every step."""
    dt = wave.T / nt
    N = wave.size
    traj = [Y]
    for step in range(nt):
        ops = wave.operators((step + RADAU_C) * dt)
        B = np.eye(3 * N)
        for i in range(3):
            for j in range(3):
                B[i * N:(i + 1) * N, j * N:(j + 1) * N] -= dt * RADAU_A[i, j] * ops[j]
        rhs = np.concatenate([Y, Y, Y])
        Y = lu_solve(lu_factor(B, overwrite_a=True, check_finite=False), rhs, check_finite=False)[2 * N:]
        if keep:
            traj.append(Y)
    return traj if keep else Y


def smooth_modes(wave, nt, count=None):
    """the smooth modes from the right: (Re lambda, |Im lambda| in [0, pi/T], eigenvector, tail, rough modes above it)."""
    mu, V = np.linalg.eig(evolve(wave, np.eye(wave.size), nt))
    out, rough, m = [], 0, wave.size // 2
    for i in np.argsort(-np.abs(mu)):
        if mu[i].imag < -1e-9 * abs(mu[i]) or mu[i] == 0:
            continue
        v = V[:, i]
        q = 3 * (m - 1) // 4
        tail = max(np.linalg.norm(v[:m][q:]), np.linalg.norm(v[m:][q:])) / np.linalg.norm(v)
        if tail > TAIL:
            rough += 1
            continue
        lam = np.log(mu[i]) / wave.T
        out.append((lam.real, abs(lam.imag), v, tail, rough))
        if len(out) == count:
            break
    return out


def partner(mode, others):
    """the mode of another run nearest in (Re, |Im|), and its distance."""
    dist = [abs(mode[0] - o[0]) + abs(mode[1] - o[1]) for o in others]
    i = int(np.argmin(dist))
    return others[i], dist[i]


def modes_of(make, l, nt, count):
    """the leading modes of make(degree) that are smooth and found again at the higher degree:
    (Re, |Im|, eigenvector, tail, modes above it that were turned down, Re at the higher degree)."""
    base = smooth_modes(make(degrees(l)[0]), nt)
    fine = smooth_modes(make(degrees(l)[1]), nt)
    out = []
    for i, (re, im, v, tail, rough) in enumerate(base):
        other, dist = partner((re, im), fine)
        if dist <= SAME:
            out.append((re, im, v, tail, rough + i - len(out), other[0]))
            if len(out) == count:
                break
    return out


def make_wave(bg, l, N, speed=1.0, n=None, shift=0.0):
    n = bg.n if n is None else n
    basis = Basis(l, n, N)
    table = bg.table(basis.x)
    cs, as_ = table[:, 3], table[:, 2]
    ks = (as_ ** 2 - 1.0) / basis.x[:, None] ** 2
    return Wave(basis, l, n, lambda th: trig(cs, th, 1.0), lambda th: trig(as_, th, 1.0), lambda th: trig(ks, th, 1.0),
                bg.T, bg.omega, speed=speed, shift=shift)


def flat_wave(l, n, N, T=0.5):
    basis = Basis(l, n, N)
    one = lambda th: np.ones((len(basis.x), len(th)))
    return Wave(basis, l, n, one, one, lambda th: 0.0 * one(th), T, 1.0)


# ---------------------------------------------------------------- checks
def report(rows, name, value, bar, ok):
    rows.append({"check": name, "value": "%.3e" % value, "bar": "" if bar is None else "%.0e" % bar,
                 "pass": "" if bar is None else "yes" if ok else "no"})
    print("%-4s %-52s %10.3e%s" % ("info" if bar is None else "ok" if ok else "FAIL", name, value,
                                   "" if bar is None else " (bar %.0e)" % bar), flush=True)
    return ok


def cmd_check(args):
    rows, good = [], True
    mut = args.mutate
    if mut in (None, "flat"):
        for l in (0, 2, 4, 8, 16):
            def make(N, l=l):
                w = flat_wave(l, 1.5, N)
                if mut == "flat":
                    w.l = l + 0.001      # the damping of f and g, not the weight
                return w

            got = modes_of(make, l, 100, 2)
            while len(got) < 2:
                got.append((math.inf, math.inf))
            for k in (0, 1):
                err = abs(got[k][0] + l + k) + got[k][1]
                good &= report(rows, "flat l=%d rate %d" % (l, -l - k), err, 1e-6, err <= 1e-6)
    if mut in (None, "dtau", "field"):
        for D in ("3.4", "3.5", "3.6") if mut is None else ("3.5",):
            bg = Background(STATE_OF_D[D], sign=-1.0 if mut == "dtau" else 1.0)
            if mut in (None, "dtau"):
                if mut == "dtau":
                    bg._series = None
                march, cone = bg.reading_errors() if mut is None else (
                    np.abs(bg.march(bg.nodes[6], bg.st[6].copy(), bg.nodes[7]) - bg.st[7]).max(), 0.0)
                good &= report(rows, "D=%s node to node in x" % D, march, 1e-8, march <= 1e-8)
                if mut is None:
                    good &= report(rows, "D=%s series at x=1 against the node at 0.9" % D, cone, 1e-8, cone <= 1e-8)
            if mut in (None, "field"):
                n = bg.n + 0.01 if mut == "field" else None
                w = make_wave(bg, 0, NBASE, n=n)
                got = modes_of(lambda N: make_wave(bg, 0, N, n=n), 0, 200, None)
                # the field of solution 1 flips sign over half an echo: Im = pi / T
                lam = min(got, key=lambda g: abs(g[1] - math.pi / bg.T) + abs(g[0]))
                good &= report(rows, "D=%s field of solution 1: |Re lambda|" % D, abs(lam[0]), 1e-3, abs(lam[0]) <= 1e-3)
                dim = abs(lam[1] - math.pi / bg.T)
                good &= report(rows, "D=%s field of solution 1: |Im - pi/T|" % D, dim, 1e-3, dim <= 1e-3)
                xp = np.linspace(0.02, 1.0, 50)
                tab = bg.table(xp)
                pt, mt = trig(tab[:, 0], [0.0], -1.0)[:, 0], trig(tab[:, 1], [0.0], -1.0)[:, 0]
                truth = np.concatenate([pt / xp, -mt / xp])      # Pi + W_x and Pi - W_x
                m = w.basis.N + 1
                g, fx = w.basis.at(w.basis.HG, xp)[0] @ lam[2][m:], w.basis.at(w.basis.HF, xp)[1] @ lam[2][:m]
                v = np.concatenate([g + fx, g - fx])
                sc = np.vdot(v, truth) / np.vdot(v, v)
                err = np.abs(sc * v - truth).max() / np.abs(truth).max()
                good &= report(rows, "D=%s field of solution 1: Pi +- W_x against p/x, -m/x" % D, err, 1e-3, err <= 1e-3)
    if args.out:
        write_csv(args.out, rows)
    return 0 if good else 1


# ---------------------------------------------------------------- the momentum constraint
# The stored state does not solve d_t a + x d_x a = c a (p^2 - m^2) / 2x, which its equations imply in the continuum.
STORED = ("lowDhm_D3.5000_M80", "lowDhm_D3.5000_M96", "lowDhm_D3.5000_M128", "lowDmac15_D3.5000_M160", "lowDmac_D3.4000_M160",
          "lowDmac15_D3.4500_M160", "lowDhm_D3.6000_M96")
LIFTS = ("lift1231_D3.4000_M192", "lift1231_D3.4000_M256", "lift1231_D3.5000_M192", "lift1231_D3.5000_M256")


def amplitudes(f, parity):
    """|f_k|, k = 0..M, of half-grid samples with f(theta + pi) = parity f(theta)."""
    M = f.shape[-1]
    F = np.abs(np.fft.rfft(np.concatenate([f, parity * f]))) / M
    F[0] /= 2.0
    F[M] /= 2.0
    return F


def constraint_of(bg, mutate=False):
    """per node: the residual in theta, its bar from the last harmonics of a, p, m, and the harmonics.  The bar is the
    largest local estimate at this x or a smaller one: a is integrated out from the centre, and the miss goes with it."""
    M, om = bg.M, abs(bg.omega)
    out, bar = [], 0.0
    for i, x in enumerate(bg.nodes):
        p, m, a, c = bg.st[i]
        Ta, Tp, Tm = (amplitudes(f, par)[M - M // 8 + 1:].sum() for f, par in ((a, 1.0), (p, -1.0), (m, -1.0)))
        bar = max(bar, om * M * Ta + np.abs(c * a).max() / x * (np.abs(p).max() * Tp + np.abs(m).max() * Tm))
        if mutate and i == len(bg.nodes) // 2:
            a = a + 10.0 * bar / (2.0 * om) * np.cos(2.0 * math.pi * np.arange(M) / M)     # not an error of truncation
        r = bg.omega * bg.dtheta(a, 1.0) + x * bg.rhs(x, np.array([p, m, a, c]))[2] - c * a * (p * p - m * m) / (2.0 * x)
        out.append({"x": x, "res": np.abs(r).max(), "bar": bar, "tail_a": Ta, "tail_p": Tp, "tail_m": Tm,
                    "r_k": amplitudes(r, 1.0), "a_k": amplitudes(a, 1.0), "p_k": amplitudes(p, -1.0), "m_k": amplitudes(m, -1.0)})
    return out


def planted_constraint(M, factor):
    """a = 1 + x^2 / (2 (1.3 - cos 2 theta)): the error of the M point derivative, and its bar M T_a."""
    bg = Background(STATE_OF_D["3.5"])
    bg.M, bg._k = M, np.arange(M + 1)
    th = math.pi * np.arange(M) / M
    res, bar, ratio = 0.0, 0.0, 0.0
    for x in bg.nodes:
        a = 1.0 + 0.5 * x * x / (1.3 - np.cos(2 * th))
        truth = -x * x * np.sin(2 * th) / (1.3 - np.cos(2 * th)) ** 2 * factor
        r = np.abs(bg.dtheta(a, 1.0) - truth).max()
        b = M * amplitudes(a, 1.0)[M - M // 8 + 1:].sum()
        res, bar, ratio = max(res, r), max(bar, b), max(ratio, r / b)
    return res, bar, ratio


def cmd_constraint(args):
    mut = args.mutate
    rows, per_x, per_k, good = [], [], [], True
    last = math.inf
    for M in (32, 64):
        res, bar, ratio = planted_constraint(M, 1.001 if mut == "planted" else 1.0)
        ok = ratio <= 1.0 and res < last
        last = res
        good &= ok
        rows.append({"state": "planted", "D": "", "M": M, "residual": "%.3e" % res, "bar": "%.3e" % bar,
                     "largest_residual_over_bar": "%.3f" % ratio, "power_in_top_quarter": "", "tail_a": "", "tail_p": "",
                     "tail_m": "", "ok": "yes" if ok else "no"})
    names = [os.path.join(STATES, n) for n in STORED]
    if args.raw:
        names += [os.path.join(os.path.expanduser(args.raw), n) for n in LIFTS]
    if mut:
        names = [os.path.join(STATES, "lowDmac15_D3.5000_M160")] if mut == "harmonic" else []
    for path in names:
        bg = Background(path)
        bg.name = os.path.basename(path)
        got = constraint_of(bg, mut == "harmonic")
        ratio = max(g["res"] / g["bar"] for g in got)
        power = sum(g["r_k"] ** 2 for g in got)
        top = power[3 * bg.M // 4 + 1:].sum() / power.sum()
        ok = ratio <= 1.0
        good &= ok
        rows.append({"state": bg.name, "D": "%g" % bg.D, "M": bg.M, "residual": "%.3e" % max(g["res"] for g in got),
                     "bar": "%.3e" % max(g["bar"] for g in got), "largest_residual_over_bar": "%.3f" % ratio,
                     "power_in_top_quarter": "%.3f" % top, "tail_a": "%.2e" % max(g["tail_a"] for g in got),
                     "tail_p": "%.2e" % max(g["tail_p"] for g in got), "tail_m": "%.2e" % max(g["tail_m"] for g in got),
                     "ok": "yes" if ok else "no"})
        per_x += [{"state": bg.name, "x": "%.6f" % g["x"], "residual": "%.3e" % g["res"], "bar": "%.3e" % g["bar"]} for g in got]
        per_k += [{"state": bg.name, "k": k, "residual": "%.3e" % max(g["r_k"][k] for g in got),
                   "a": "%.3e" % max(g["a_k"][k] for g in got), "p": "%.3e" % max(g["p_k"][k] for g in got),
                   "m": "%.3e" % max(g["m_k"][k] for g in got)} for k in range(bg.M + 1)]
    for r in rows:
        print("%s %-26s M %-3s residual %s bar %s ratio %s top quarter %s" %
              ("ok  " if r["ok"] == "yes" else "FAIL", r["state"], r["M"], r["residual"], r["bar"],
               r["largest_residual_over_bar"], r["power_in_top_quarter"] or "-"))
    # the same D at more harmonics: the residual must fall
    if not mut:
        for D in ("3.4", "3.5"):
            seq = sorted((r["M"], float(r["residual"])) for r in rows if r["D"] == D and r["state"].startswith(("lowDmac", "lift")))
            if len(seq) > 1:
                ok = all(b[1] < a[1] for a, b in zip(seq, seq[1:])) and seq[-1][1] * 3 <= seq[0][1]
                good &= ok
                print("%s D = %s: residual %s" % ("ok  " if ok else "FAIL", D, ", ".join("%.2e at M %d" % (r, M) for M, r in seq)))
    if args.out:
        write_csv(args.out, rows)
        write_csv(args.out.replace(".csv", "_x.csv"), per_x)
        write_csv(args.out.replace(".csv", "_k.csv"), per_k)
    return 0 if good else 1


# ---------------------------------------------------------------- rates
def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def ring_rates():
    with open(RING) as f:
        return {(float(r["D"]), int(r["l"])): (float(r["re"]), float(r["im_folded"]))
                for r in csv.DictReader(f) if r["rank"] == "1" and r["mutate"] in ("", "none")}


def rates_job(job):
    D, l, speed, low = job
    if low:
        globals()["degrees"] = lambda l: (96, 128)
    bg = Background(STATE_OF_D[D])
    got = modes_of(lambda N: make_wave(bg, l, N, speed=speed), l, steps(l), 3)
    half = smooth_modes(make_wave(bg, l, degrees(l)[0], speed=speed), 2 * steps(l))
    rows = [(re, im, tail, out, finer, partner((re, im), half)[0][0]) for re, im, _, tail, out, finer in got]
    return D, l, bg.name, rows


def cmd_rates(args):
    if args.field == "vector":
        return cmd_vector(args)
    speed = 1.02 if args.mutate == "speed" else 1.0
    low = args.mutate == "degree"
    jobs = [(D, l, speed, low) for D in STATE_OF_D for l in LS]
    if args.mutate:
        jobs = [("3.5", l, speed, low) for l in ((16,) if low else LS)]
    ring = ring_rates()
    rows, worst, res = [], 0.0, 0.0
    for D, l, name, got in run(rates_job, jobs, args.procs):
        for rank, (re, im, tail, out, finer, half) in enumerate(got, 1):
            r = {"D": D, "l": l, "rank": rank, "re": "%.6f" % re, "im_folded": "%.6f" % im, "state": name, "N": degrees(l)[0],
                 "Nt": steps(l), "N_high": degrees(l)[1], "re_N_high": "%.6f" % finer, "re_2Nt": "%.6f" % half, "tail": "%.1e" % tail,
                 "turned_down_above": out, "ring_re": "", "diff": ""}
            if rank == 1:
                res = max(res, abs(finer - re), abs(half - re))
                if (float(D), l) in ring:
                    r["ring_re"] = "%.6f" % ring[float(D), l][0]
                    r["diff"] = "%+.6f" % (re - ring[float(D), l][0])
                    worst = max(worst, abs(re - ring[float(D), l][0]))
                print("D=%-4s l=%-2d re %+.6f im %.6f  finer %+.1e  dt/2 %+.1e  ring %s  turned down above %d" %
                      (D, l, re, im, finer - re, half - re, r["diff"] or "-", out), flush=True)
            rows.append(r)
    if args.out:
        write_csv(args.out, rows)
    found = {(r["D"], r["l"]) for r in rows}
    missing = [(D, l) for D, l, _, _ in jobs if (D, l) not in found]
    for D, l in missing:
        print("FAIL no smooth mode found twice at D = %s, l = %d" % (D, l))
    print("worst |difference| from ring_waves_rates.csv %.2e (bar 5e-3); worst change with resolution %.2e (bar 2e-3)"
          % (worst, res))
    return 0 if not missing and worst <= 5e-3 and res <= 2e-3 else 1


# ---------------------------------------------------------------- the vector type of gravity's own waves
# Its equation (derive) is the test wave's with c n^2 (a^2 - 1) psi / x^2 added to d_tau Pi, so l^2 (a^2 - 1) becomes
# (l^2 - n^2)(a^2 - 1) in the g equation.  psi = x^n at l = n, rate -n, solves it on any background with this a and c.
VECTOR_D = ("3.45", "3.475", "3.5", "3.55")
VECTOR_LS = (2, 3, 4, 6, 8, 12, 16)
STATE_OF_VECTOR_D = dict(STATE_OF_D, **{"3.475": "lowDmac15_D3.4750_M160"})
RATES_TABLE = os.path.join(ROOT, "solver", "newmath", "wave_second_rates.csv")


def exact_job(job):
    """distance of the nearest smooth mode from rate -n, at l = n."""
    D, keep = job
    bg = Background(STATE_OF_VECTOR_D[D])
    wave = make_wave(bg, bg.n, degrees(bg.n)[0], shift=keep * bg.n ** 2)
    modes = smooth_modes(wave, steps(bg.n))
    return D, bg.n, min(abs(m[0] + bg.n) + abs(m[1]) for m in modes)


def vector_job(job):
    D, l, field = job
    bg = Background(STATE_OF_VECTOR_D[D])
    shift = bg.n ** 2 if field == "vector" else 0.0
    got = modes_of(lambda N: make_wave(bg, l, N, shift=shift), l, steps(l), 1)
    half = smooth_modes(make_wave(bg, l, degrees(l)[0], shift=shift), 2 * steps(l))
    row = None
    for re, im, _, tail, out, finer in got:
        row = (re, im, tail, out, finer, partner((re, im), half)[0][0])
    return D, l, field, bg.name, row


def end_of_growth(Ds, res):
    """the zero in D of the cubic through the four rates, and its distance from the zero of the parabola through the three
    D nearest to it."""
    def zero(x, y, near):
        roots = np.roots(np.polyfit(x, y, len(x) - 1))
        roots = roots[np.abs(roots.imag) < 1e-12].real
        return float(roots[np.argmin(np.abs(roots - near))])

    i = next(i for i in range(len(Ds) - 1) if res[i] > 0.0 >= res[i + 1]) if res[-1] <= 0.0 else len(Ds) - 2
    near = Ds[i] - res[i] * (Ds[i + 1] - Ds[i]) / (res[i + 1] - res[i])
    cubic = zero(Ds, res, near)
    three = sorted(np.argsort(np.abs(np.array(Ds) - cubic))[:3])
    return cubic, abs(cubic - zero([Ds[j] for j in three], [res[j] for j in three], cubic))


def cmd_vector(args):
    keep = 0.0 if args.mutate == "term" else 1.0
    good, rows, ends = True, [], []
    for D, n, dist in run(exact_job, [(D, keep) for D in VECTOR_D], args.procs):
        ok = dist <= 1e-6
        good &= ok
        print("%-4s D=%-5s psi = x^n at l = n = %g: nearest rate to -n is off by %.3e (bar 1e-06)" %
              ("ok" if ok else "FAIL", D, n, dist), flush=True)
    if args.mutate:
        return 0 if good else 1
    with open(RATES_TABLE) as f:
        known = {(r["D"], int(r["l"])): float(r["re"]) for r in csv.DictReader(f) if r["rank"] == "1"}
    jobs = [(D, l, field) for field in ("test", "vector") for l in VECTOR_LS for D in VECTOR_D]
    res, worst, same = 0.0, 0.0, 0.0
    for D, l, field, name, got in run(vector_job, jobs, args.procs):
        if got is None:
            print("FAIL no smooth mode found twice at D = %s, l = %d, %s" % (D, l, field))
            good = False
            continue
        re, im, tail, out, finer, half = got
        res = max(res, abs(finer - re), abs(half - re))
        if field == "test" and (D, l) in known:
            same = max(same, abs(re - known[D, l]))
        rows.append({"field": field, "D": D, "l": l, "re": "%.6f" % re, "im_folded": "%.6f" % im, "state": name,
                     "N": degrees(l)[0], "Nt": steps(l), "N_high": degrees(l)[1], "re_N_high": "%.6f" % finer,
                     "re_2Nt": "%.6f" % half, "tail": "%.1e" % tail, "turned_down_above": out})
        print("%-6s D=%-5s l=%-2d re %+.6f im %.6f  finer %+.1e  dt/2 %+.1e  turned down above %d" %
              (field, D, l, re, im, finer - re, half - re, out), flush=True)
    for field in ("test", "vector"):
        for l in VECTOR_LS:
            got = [(float(r["D"]), float(r["re"])) for r in rows if r["field"] == field and r["l"] == l]
            if len(got) != len(VECTOR_D):
                continue
            end, spread = end_of_growth([g[0] for g in got], [g[1] for g in got])
            worst = max(worst, spread)
            ends.append({"field": field, "l": l, "growth_ends": "%.4f" % end, "cubic_against_parabola": "%.4f" % spread,
                         "beyond_the_last_D": "yes" if end > float(VECTOR_D[-1]) else "no"})
            print("%-6s l=%-2d growth ends at D = %.4f (parabola differs by %.4f)" % (field, l, end, spread))
    if args.out:
        write_csv(args.out, rows)
        write_csv(args.out.replace(".csv", "_ends.csv"), ends)
    print("worst change with resolution %.2e (bar 2e-3); test wave against wave_second_rates.csv %.2e (bar 1e-5)" % (res, same))
    return 0 if good and res <= 2e-3 and same <= 1e-5 else 1


def run(fn, jobs, procs):
    if procs <= 1:
        for j in jobs:
            yield fn(j)
        return
    from multiprocessing import get_context
    with get_context("spawn").Pool(procs) as pool:
        yield from pool.imap(fn, jobs)


# ---------------------------------------------------------------- the energy balance
ENERGIES = ("kodama", "flat", "novolume")


def balance_of(bg, l, nt, mutate=None, powers=()):
    """the split of 2 Re lambda of the leading smooth wave, for three energies.  For each p of powers also the flux
    through x = 1 over the energy of weight c x^p."""
    n, T = bg.n, bg.T
    Lam = l * (l + n - 1.0)
    low = degrees(l)[0]
    wave = make_wave(bg, l, low)
    re, im, v = modes_of(lambda N: wave if N == low else make_wave(bg, l, N), l, nt, 1)[0][:3]
    traj = evolve(wave, v[:, None].astype(complex), nt, keep=True)
    b, N = wave.basis, low
    m = N + 1
    # int_0^1 x^power F dx, F = the energy density over x^(2l-2), with the points of the basis
    t_, wt = leggauss(3 * N + 80)
    x, xy, _ = x_of_y((t_ + 1.0) / 2.0)
    Fv, Fx = b.at(b.HF, x)
    Gv = b.at(b.HG, x)[0]
    F1, F1x = b.at(b.HF, [1.0])
    G1 = b.at(b.HG, [1.0])[0]
    tab = bg.table(np.append(x, 1.0))
    taus = np.arange(nt) * T / nt
    th = bg.omega * taus
    pp_, mm_, aa_, cc_ = (trig(tab[:, i], th, -1.0 if i < 2 else 1.0) for i in range(4))
    out = {}
    for name in ENERGIES:
        w = wt / 2.0 * xy * x ** (2 * l - 2 + (0.0 if name == "novolume" else n))
        terms = np.zeros((nt, 5))   # E, scaling, weight, gravity, flux
        for t in range(nt):
            y = traj[t][:, 0]
            f, fx, g = Fv @ y[:m], Fx @ y[:m], Gv @ y[m:]
            a, c, pp, mm = aa_[:-1, t], cc_[:-1, t], pp_[:-1, t], mm_[:-1, t]
            Pi, V = x * g, x * fx + l * f                      # over x^(l - 1)
            F = np.abs(Pi) ** 2 + np.abs(V) ** 2 + a * a * Lam * np.abs(f) ** 2
            PV = np.real(Pi * np.conj(V))
            if name == "kodama":
                rho = 1.0 / a ** 2
                E = np.sum(w * rho * F)
                scaling = (n - 1.0) * E
                weight = 0.0
                gravity = np.sum(w * rho * c / x * (mm ** 2 * np.abs(Pi + V) ** 2 - pp ** 2 * np.abs(Pi - V) ** 2))
            else:
                E = np.sum(w * F)
                extra = n if name == "novolume" else 0.0
                scaling = (n - 1.0) * E
                weight = -extra * E + np.sum(w * 2 * PV * c * extra / x)
                gravity = np.sum(w * (Lam * np.abs(f) ** 2 * c * a * a * (pp ** 2 - mm ** 2) / x
                                      + 2 * PV * c * (n - 1.0) * (a * a - 1.0) / x))
            if mutate == "source":
                gravity *= 0.9
            # at x = 1: W = f, W_x = f_x + l f, Pi = g
            f1, fx1, g1 = F1[0] @ y[:m], F1x[0] @ y[:m], G1[0] @ y[m:]
            a1 = aa_[-1, t]
            r1 = 1.0 / a1 ** 2 if name == "kodama" else 1.0
            flux = r1 * (abs(g1 - fx1 - l * f1) ** 2 + a1 * a1 * Lam * abs(f1) ** 2)
            terms[t] = E, scaling, weight, gravity, flux
        E = terms[:, 0]
        parts = {k: float(np.mean(terms[:, i] / E)) for i, k in ((1, "scaling"), (2, "weight"), (3, "gravity"),
                                                                 (4, "flux"))}
        parts["sum"] = parts["scaling"] + parts["weight"] + parts["gravity"] - parts["flux"]
        out[name] = parts
    for p in powers:
        w = wt / 2.0 * xy * x ** (2 * l - 2 + n + p)
        ratio = np.zeros(nt)
        for t in range(nt):
            y = traj[t][:, 0]
            f, fx, g = Fv @ y[:m], Fx @ y[:m], Gv @ y[m:]
            a, c = aa_[:-1, t], cc_[:-1, t]
            F = np.abs(x * g) ** 2 + np.abs(x * fx + l * f) ** 2 + a * a * Lam * np.abs(f) ** 2
            f1, fx1, g1 = F1[0] @ y[:m], F1x[0] @ y[:m], G1[0] @ y[m:]
            flux = abs(g1 - fx1 - l * f1) ** 2 + aa_[-1, t] ** 2 * Lam * abs(f1) ** 2
            ratio[t] = flux / np.sum(w * (1.0 if mutate == "weight" else c) * F)
        out[p] = float(np.mean(ratio))
    return re, im, out


def balance_job(job):
    D, l, mutate = job
    bg = Background(STATE_OF_D[D])
    return (D, l, bg.n) + balance_of(bg, l, steps(l), mutate)


def cmd_balance(args):
    jobs = [(D, l, args.mutate) for D in STATE_OF_D for l in LS]
    if args.mutate:
        jobs = [("3.5", 4, args.mutate)]
    rows, worst = [], 0.0
    for D, l, n, re, im, out in run(balance_job, jobs, args.procs):
        for name in ENERGIES:
            r = out[name]
            miss = r["sum"] - 2 * re
            worst = max(worst, abs(miss))
            rows.append({"D": D, "l": l, "energy": name, "two_re": "%.6f" % (2 * re), "scaling": "%.6f" % r["scaling"],
                         "weight": "%.6f" % r["weight"], "gravity": "%.6f" % r["gravity"], "flux": "%.6f" % r["flux"],
                         "closure": "%+.2e" % miss})
            print("D=%-4s l=%-2d %-8s 2Re %+.5f = scaling %+.5f + weight %+.5f + gravity %+.5f - flux %.5f  (%+.1e)"
                  % (D, l, name, 2 * re, r["scaling"], r["weight"], r["gravity"], r["flux"], miss), flush=True)
    if args.out:
        write_csv(args.out, rows)
    print("worst |sum of the parts - 2 Re lambda| %.2e (bar 1e-3)" % worst)
    return 0 if worst <= 1e-3 else 1


# ---------------------------------------------------------------- against ring_waves_cause.py, after both were run
def compare_job(job):
    D, l, powers, mutate = job
    bg = Background(STATE_OF_D[D])
    re, im, out = balance_of(bg, l, steps(l), mutate, powers)
    return D, l, re, {p: out[p] for p in powers}


def cmd_compare(args):
    """their tables against this program: the flux over the energy of weight c x^p, and the leading Re lambda."""
    def table(folder, name):
        with open(os.path.join(folder, name), newline="") as f:
            return list(csv.DictReader(f))
    here = os.path.dirname(os.path.abspath(__file__))
    ds = {float(k): k for k in STATE_OF_D}
    theirs = {(ds[float(r["D"])], int(r["l"]), int(r["p"])): r
              for r in table(args.theirs or here, "ring_waves_cause_energy.csv") if float(r["D"]) in ds}
    wanted = {}
    for D, l, p in theirs:
        wanted.setdefault((D, l), []).append(p)
    if args.mutate:
        wanted = {("3.5", 4): wanted[("3.5", 4)]}
    rows, bad = [], 0
    for D, l, re, out in run(compare_job, [(D, l, tuple(sorted(ps)), args.mutate) for (D, l), ps in sorted(wanted.items())],
                             args.procs):
        for p in out:
            r = theirs[(D, l, p)]
            rows.append(("flux", D, l, p, -float(r["flux"]), out[p], 0.01))
            if p == 0:
                rows.append(("two_re", D, l, p, float(r["two_re"]), 2 * re, 0.01))
    if not args.mutate:
        mine = {(float(r["D"]), int(r["l"])): float(r["re"]) for r in table(here, "wave_second_rates.csv") if r["rank"] == "1"}
        for r in table(args.theirs or here, "ring_waves_cause_rates.csv"):
            key = (float(r["D"]), int(r["l"]))
            if r["rank"] == "1" and key in mine:
                rows.append(("rate", "%g" % key[0], key[1], "", float(r["re"]), mine[key], 0.005))
    # the part of the change of 2 Re lambda from D = 3.4 to 3.6 that the input 2 Re lambda + flux carries, weight c
    at = {(k, D, l): (a, b) for k, D, l, p, a, b, bar in rows if p == 0}
    for l in sorted({l for (k, D, l) in at if D == "3.6"}):
        if ("flux", "3.4", l) in at:
            share = [(at["two_re", "3.6", l][i] + at["flux", "3.6", l][i] - at["two_re", "3.4", l][i] - at["flux", "3.4", l][i])
                     / (at["two_re", "3.6", l][i] - at["two_re", "3.4", l][i]) for i in (0, 1)]
            rows.append(("share_of_in", "3.4-3.6", l, 0, share[0], share[1], 0.01))
    worst = {}
    for kind, D, l, p, a, b, bar in rows:
        bad += abs(b - a) > bar
        worst[kind] = max(worst.get(kind, 0.0), abs(b - a))
        print("%-6s D=%-4s l=%-2d p=%-1s theirs %+.6f mine %+.6f diff %+.1e %s"
              % (kind, D, l, p, a, b, b - a, "" if abs(b - a) <= bar else "FAIL"))
    if args.out:
        write_csv(args.out, [{"quantity": k, "D": D, "l": l, "p": p, "theirs": "%.6f" % a, "mine": "%.6f" % b,
                              "diff": "%+.2e" % (b - a)} for k, D, l, p, a, b, bar in rows])
    print("worst differences: " + ", ".join("%s %.2e" % kv for kv in sorted(worst.items())) +
          "; %d of %d rows over the bar" % (bad, len(rows)))
    return 1 if bad else 0


# ---------------------------------------------------------------- what else changes in solution 1 (no new solve)
STATES_OF_TABLE = (
    ("3.2", "lowDhm_x0.000625-0.95_D3.2000_M192_rn"), ("3.25", "lowDhm_x0.000625-0.95_D3.2500_M192_rn"),
    ("3.3", "lowDhm_D3.3000_M160"), ("3.35", "lowDhm_D3.3500_M160"), ("3.4", "lowDmac_D3.4000_M160"),
    ("3.425", "lowDmac15_D3.4250_M160"), ("3.45", "lowDmac15_D3.4500_M160"), ("3.475", "lowDmac15_D3.4750_M160"),
    ("3.5", "lowDmac15_D3.5000_M160"), ("3.55", "lowDmac15_D3.5500_M160"), ("3.6", "lowDhm_D3.6000_M96"),
    ("3.65", "lowDmac15_D3.6500_M128"), ("3.7", "highm15_D3.7000_M256"), ("4.0", "d4hm_D4.0000_M96"),
)
PUBLISHED_TURNS = {"3.5": 4.1037, "4.0": 1.3699}   # light_rays_turns.csv, from other stored states at D = 3.5


def crossing_times(c_of, T, phases=64, per=400):
    """half echoes an outgoing radial ray takes from x = 0 to the cone, dx/dtau = x + c, over the starting phase."""
    t = np.arange(phases) * T / phases
    x = np.zeros(phases)
    out = np.full(phases, np.nan)
    h = T / per
    for k in range(40 * per):
        k1 = x + c_of(x, t)
        k2 = x + h / 2 * k1 + c_of(x + h / 2 * k1, t + h / 2)
        k3 = x + h / 2 * k2 + c_of(x + h / 2 * k2, t + h / 2)
        k4 = x + h * k3 + c_of(x + h * k3, t + h)
        new = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        hit = np.isnan(out) & (new >= 1.0)
        out[hit] = (k + (1.0 - x[hit]) / (new[hit] - x[hit])) / per
        x, t = np.minimum(new, 2.0), t + h
        if not np.isnan(out).any():
            break
    return out


def c_reader(xs, c, T, scale=1.0):
    """c(x, tau) from a table (len(xs), M) over half an echo."""
    from scipy.interpolate import RectBivariateSpline
    M = c.shape[1]
    wrap = np.concatenate([c[:, -6:], c, c[:, :7]], axis=1) * scale
    tg = np.arange(-6, M + 7) * T / M
    sp = RectBivariateSpline(xs, tg, wrap, kx=5, ky=5)
    return lambda x, t: sp.ev(np.minimum(x, 1.0), t % T)


def ray_values(rays, b, x0, th, t, halves, steps=100):
    """for each ray from x0: half echoes spent at x < 0.5, turns around the centre, and whether it is still inside."""
    X = np.stack([x0, 0 * x0])
    p = np.stack([np.cos(th) * b["a"].ev(x0, t % (2 * b["T"])), np.sin(th)])
    i = np.arange(x0.size)
    inner, angle, left = np.zeros(x0.size), np.zeros(x0.size), np.zeros(x0.size, bool)
    dt = b["T"] / steps
    for _ in range(halves * steps):
        k1 = rays.flow(b, t, X, p)
        k2 = rays.flow(b, t + dt / 2, X + dt / 2 * k1[0], p + dt / 2 * k1[1])
        k3 = rays.flow(b, t + dt / 2, X + dt / 2 * k2[0], p + dt / 2 * k2[1])
        k4 = rays.flow(b, t + dt, X + dt * k3[0], p + dt * k3[1])
        Y = X + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        p = p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        p, t = p / np.sqrt((p ** 2).sum(0)), t + dt
        angle[i] += np.arctan2(X[0] * Y[1] - X[1] * Y[0], (X * Y).sum(0))
        r = np.sqrt((Y ** 2).sum(0))
        inner[i] += (r < 0.5) / steps
        ok = r < 1
        X, p, t, i = Y[:, ok], p[:, ok], t[ok], i[ok]
        if not i.size:
            break
    left[i] = True
    return inner, np.abs(angle) / (2 * math.pi), left


def ray_max(rays, b, which, halves=30, x0=0.995, naim=121, nphase=24, levels=7):
    """the largest value (which: 0 time inside, 1 turns) over aim and echo phase of rays from x0, refined around the
    largest as light_rays_check.most_turns does; and whether that ray was still inside at the end."""
    lo, hi, tc, tw = math.log(1e-6), math.log(math.pi / 2), b["T"], b["T"]
    best = (-1.0, False)
    for _ in range(levels):
        q, t = (v.ravel() for v in np.meshgrid(np.linspace(lo, hi, naim), np.linspace(tc - tw, tc + tw, nphase)))
        got = ray_values(rays, b, np.full(q.size, x0), math.pi - np.exp(q), t, halves)
        j = int(np.argmax(got[which]))
        if got[which][j] > best[0]:
            best = (float(got[which][j]), bool(got[2][j]))
        w = (hi - lo) / 20
        lo, hi = max(math.log(1e-6), q[j] - w), min(math.log(math.pi / 2), q[j] + w)
        tc, tw, naim, nphase = t[j], tw / 4, 61, 12
    return best


def states_job(job):
    D, name, sample, ringed, mutate = job
    sys.path.insert(0, os.path.join(ROOT, "solver", "newmath"))
    import light_rays_check as rays
    bg = Background(name)
    xs = np.concatenate([np.linspace(0.0, 1.0, 1001)])
    tab = bg.table(xs)
    a, c = tab[:, 2], tab[:, 3]
    comp = 1.0 - 1.0 / a ** 2
    i, j = np.unravel_index(int(np.argmax(comp)), comp.shape)
    cross = crossing_times(c_reader(xs, c, bg.T, 1.02 if mutate == "c" else 1.0), bg.T)
    row = {"D": D, "state": name, "M": bg.M, "momentum": "%.1e" % max(g["res"] for g in constraint_of(bg)), "echo": "%.6f" % bg.Delta,
           "compact_max": "%.5f" % comp[i, j], "compact_x": "%.3f" % xs[i], "compact_tau_over_echo": "%.3f" % (j / (2 * bg.M)),
           "c0_min": "%.6f" % c[0].min(), "c0_max": "%.6f" % c[0].max(), "c0_swing": "%.4f" % (c[0].max() / c[0].min()),
           "cross_min": "%.4f" % cross.min(), "cross_max": "%.4f" % cross.max(), "ring": ringed,
           "turns": "", "turns_cut": "", "inside": "", "inside_cut": ""}
    if sample:
        b = rays.state(sample)
        if mutate == "c":
            al = b["al"]
            b["al"] = type("Scaled", (), {"ev": staticmethod(lambda x, t, dx=0: 1.02 * al.ev(x, t, dx=dx))})
        for key, which in (("inside", 0), ("turns", 1)):
            value, cut = ray_max(rays, b, which)
            row[key], row[key + "_cut"] = "%.4f" % value, "yes" if cut else "no"
    return row


def cmd_states(args):
    sys.path.insert(0, os.path.join(ROOT, "solver", "newmath"))
    import light_rays_check as rays
    scale = 1.02 if args.mutate == "c" else 1.0
    bad = False

    def check(name, got, want, bar):
        nonlocal bad
        ok = abs(got - want) <= bar
        bad |= not ok
        print("%-4s %-52s %.5f against %.5f (bar %g)" % ("ok" if ok else "FAIL", name, got, want, bar), flush=True)

    xs, tg = np.linspace(0, 1, 50), np.linspace(-1, 4, 40)
    flat = rays.flat()
    flat["al"] = rays.spline(xs, tg, np.full((50, 40), scale))
    check("flat space: radial crossing time", float(crossing_times(lambda x, t: scale * np.ones_like(x), 1.0)[0]),
          math.log(2.0), 1e-6)
    check("flat space: longest time at x < 0.5", ray_max(rays, flat, 0)[0], math.log(3.0), 0.015)
    ringed = {}
    for path in ("light_rays_rings.csv", "wave_second_rings.csv"):
        for r in csv.DictReader(open(os.path.join(ROOT, "solver", "newmath", path))):
            ringed["%g" % float(r["D"])] = "yes" if r["x"] else "no"
    jobs = []
    for D, name in STATES_OF_TABLE:
        found = [f for f in sorted(os.listdir(args.bg)) if f.startswith(name + "_nq") and f.endswith(".npz")]
        sample = os.path.join(args.bg, found[0]) if found and float(D) >= 3.45 else None
        jobs.append((D, name, sample, ringed.get("%g" % float(D), ""), args.mutate))
    rows = []
    for row in run(states_job, jobs, args.procs):
        rows.append(row)
        print("D=%-5s compactness %s at x %s  c0 %s..%s  crossing %s..%s  ring %-3s turns %s%s  inside %s%s" %
              (row["D"], row["compact_max"], row["compact_x"], row["c0_min"], row["c0_max"], row["cross_min"],
               row["cross_max"], row["ring"] or "-", row["turns"] or "-", " (cut)" if row["turns_cut"] == "yes" else "",
               row["inside"] or "-", " (cut)" if row["inside_cut"] == "yes" else ""), flush=True)
        if row["D"] in PUBLISHED_TURNS and row["turns"]:
            check("D = %s: most turns against light_rays_turns.csv" % row["D"], float(row["turns"]),
                  PUBLISHED_TURNS[row["D"]], 0.01)
    if args.out:
        write_csv(args.out, rows)
    return 1 if bad else 0


# ---------------------------------------------------------------- the derivation
def cmd_derive(args):
    import sympy as sp
    x, sc = sp.symbols("x s", positive=True)     # s = -t = e^(-tau)
    tau = sp.symbols("tau", real=True)
    n, Lam = sp.symbols("n Lambda", positive=True)
    good = True

    def say(name, expr):
        nonlocal good
        zero = sp.simplify(expr) == 0
        good &= zero
        print("%-4s %s" % ("ok" if zero else "FAIL", name))

    aa, c, w = (sp.Function(s)(x, tau) for s in ("a", "c", "W"))
    # 1. box phi = 0 for phi Y_l, from the metric with alpha = c a, in x = r / (-t), tau = -ln(-t)
    t, rr = sp.symbols("t r")
    for name, val, want in (("d x / d t", sp.diff(rr / (-t), t), rr / t ** 2), ("d x / d r", sp.diff(rr / (-t), rr), -1 / t),
                            ("d tau / d t", sp.diff(-sp.log(-t), t), -1 / t)):
        say(name, val - want)
    Dt = lambda f: (sp.diff(f, tau) + x * sp.diff(f, x)) / sc - sp.diff(f, sc)
    Dr = lambda f: sp.diff(f, x) / sc
    r = x * sc
    al = c * aa
    say("r does not change at fixed r", Dt(r))
    box = (-Dt(aa * r ** n / al * Dt(w)) + Dr(al * r ** n / aa * Dr(w))) / (al * aa * r ** n) - Lam * w / r ** 2
    Pi = sp.Function("Pi")(x, tau)
    mine = -sp.diff(Pi, tau) - x * sp.diff(Pi, x) - Pi + c * (
        sp.diff(w, x, 2) + (n / x + sp.diff(c, x) / c) * sp.diff(w, x) - aa ** 2 * Lam * w / x ** 2)
    mine = mine.subs(Pi, (sp.diff(w, tau) + x * sp.diff(w, x)) / c).doit()
    say("box phi = 0 is d_tau Pi = -x d_x Pi - Pi + c (W_xx + (n/x + c_x/c) W_x - a^2 Lambda W / x^2)",
        box * c * aa ** 2 * sc ** 2 - mine)

    # 2. the energy identity, for any weight rho and any a, c
    rho = sp.Function("rho")(x, tau)
    Wf = sp.Function("W")(x, tau)
    P = sp.Function("Pi")(x, tau)
    V = sp.diff(Wf, x)
    dW = -x * V + c * P
    cx_eq = c * (1 + (n - 1) * aa ** 2) / x
    dP = -x * sp.diff(P, x) - P + c * sp.diff(V, x) + cx_eq * V - c * aa ** 2 * Lam * Wf / x ** 2
    dV = sp.diff(dW, x)
    Q = aa ** 2 * Lam * Wf ** 2 / x ** 2
    e = P ** 2 + V ** 2 + Q
    dte = (sp.diff(rho, tau) * e + rho * (2 * P * dP + 2 * V * dV + sp.diff(aa ** 2, tau) * Lam * Wf ** 2 / x ** 2
                                          + aa ** 2 * Lam * 2 * Wf * dW / x ** 2)) * x ** n
    def flux_of(rho, x, c, P, V, e):
        return rho * x ** n * (-x * e + 2 * c * P * V)

    flux = flux_of(rho, x, c, P, V, e)
    geom = (sp.diff(aa ** 2, tau) + x * sp.diff(aa ** 2, x)) * Lam * Wf ** 2 / x ** 2
    if args.mutate == "drop_a":
        geom = 0
    source = rho * x ** n * ((n - 1 + (sp.diff(rho, tau) + x * sp.diff(rho, x)) / rho) * e + geom
                             + 2 * P * V * c * ((n - 1) * (aa ** 2 - 1) / x - sp.diff(rho, x) / rho))
    say("d_tau (rho x^n e) = d_x (flux) + rho x^n (source), e = Pi^2 + W_x^2 + a^2 Lambda W^2/x^2",
        sp.expand(dte - sp.diff(flux, x) - source))
    Ps, Vs, Ws, a1 = sp.symbols("P V W a1")
    f1 = flux_of(1, 1, 1, Ps, Vs, Ps ** 2 + Vs ** 2 + a1 ** 2 * Lam * Ws ** 2)
    out = -((Ps - Vs) ** 2 + a1 ** 2 * Lam * Ws ** 2)
    if args.mutate == "flux":
        out = -((Ps + Vs) ** 2 + a1 ** 2 * Lam * Ws ** 2)
    say("at x = c = 1 the flux is -rho ((Pi - W_x)^2 + a^2 Lambda W^2), never positive", f1 - out)

    # 3. the Kodama weight rho = a^-2 with the two constraints of the background
    pf, mf = sp.Function("p")(x, tau), sp.Function("m")(x, tau)
    ax = aa * (pf ** 2 + mf ** 2 + (n - 1) * (1 - aa ** 2)) / (2 * x)
    at = c * aa * (pf ** 2 - mf ** 2) / (2 * x) - x * ax
    Ps, Vs, Ws = sp.symbols("P V W")
    k = aa ** -2
    rx, rt = sp.diff(k, x).subs(sp.diff(aa, x), ax), sp.diff(k, tau).subs(sp.diff(aa, tau), at)
    ee = Ps ** 2 + Vs ** 2 + aa ** 2 * Lam * Ws ** 2 / x ** 2
    geo = (2 * aa * at + x * 2 * aa * ax) * Lam * Ws ** 2 / x ** 2
    full = k * ((n - 1 + (rt + x * rx) / k) * ee + geo + 2 * Ps * Vs * c * ((n - 1) * (aa ** 2 - 1) / x - rx / k))
    short = k * ((n - 1) * ee + c / x * (mf ** 2 * (Ps + Vs) ** 2 - pf ** 2 * (Ps - Vs) ** 2))
    say("with rho = a^-2 the source is a^-2 ((n-1) e + (c/x)(m^2 (Pi+W_x)^2 - p^2 (Pi-W_x)^2))",
        sp.together(full - short))

    # 4. the vector type of gravity's own waves: r^n D_a(r^-n D^a Omega) = (l - 1)(l + n) Omega / r^2, Omega = r^n psi
    l = sp.symbols("l", positive=True)
    cx = c * (n - 1) * (aa ** 2 - 1) / x                       # the background's equation for c = alpha / a
    box_r = (-Dt(aa / al * Dt(r)) + Dr(al / aa * Dr(r))) / (al * aa)
    say("the background has r box r = (n - 1)(1 - (Dr)^2)",
        (r * box_r - (n - 1) * (1 - Dr(r) ** 2 / aa ** 2)).subs(sp.diff(c, x), cx).doit())
    Omega = r ** n * w
    eigen = (l - 1) * (l + n)
    if args.mutate == "vector":
        eigen = l * (l + n - 1) - 1
    theirs = r ** n * (-Dt(aa / al * r ** -n * Dt(Omega)) + Dr(al / aa * r ** -n * Dr(Omega))) / (al * aa) - eigen * Omega / r ** 2
    Pi = sp.Function("Pi")(x, tau)
    vector = -sp.diff(Pi, tau) - x * sp.diff(Pi, x) - Pi + c * (
        sp.diff(w, x, 2) + (n / x + sp.diff(c, x) / c) * sp.diff(w, x) - aa ** 2 * l * (l + n - 1) * w / x ** 2
        + n ** 2 * (aa ** 2 - 1) * w / x ** 2)
    vector = vector.subs(Pi, (sp.diff(w, tau) + x * sp.diff(w, x)) / c).doit()
    say("the vector type is d_tau Pi = (the test wave's) + c n^2 (a^2 - 1) psi / x^2",
        sp.powsimp(sp.expand((theirs / r ** n * c * aa ** 2 * sc ** 2 - vector).subs(sp.diff(c, x), cx).doit()), force=True))
    return 0 if good else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("derive", "check", "constraint", "rates", "balance", "states", "compare"))
    ap.add_argument("--bg", help="folder of the samples that light_rays.py sample writes")
    ap.add_argument("--out")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--mutate")
    ap.add_argument("--field", choices=("test", "vector"), default="test", help="rates of the test wave, or of both kinds")
    ap.add_argument("--raw", help="folder of the lift1231 states of the raw-data repository (constraint)")
    ap.add_argument("--theirs", help="folder of the tables of ring_waves_cause.py (default: beside this file)")
    args = ap.parse_args()
    return {"derive": cmd_derive, "check": cmd_check, "constraint": cmd_constraint, "rates": cmd_rates, "balance": cmd_balance,
            "states": cmd_states, "compare": cmd_compare}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
