"""Massless scalar collapse on outgoing null cones in D = n + 2 (n real): equations, data and analysis for the Rust
program in null_collapse/.

    python3 near_null.py eqs [--mutate=NAME]       the equations against the covariant ones (sympy, about a minute)

Metric (Garfinkle, PRD 51, 5558 (1995), after Goldwirth and Piran, PRD 36, 3575 (1987)), u = const the outgoing cones,
r the areal radius:
    ds^2 = -g e^{-2 d} du^2 - 2 e^{-d} du dr + r^2 dOmega_n^2,      d(u, 0) = 0,  g(u, 0) = 1,
so u is the proper time at the center. Einstein's equations G_ab = 2 n T_ab (the project's normalization), T_ab = d_a f
d_b f - 1/2 g_ab (d f)^2, are R_ab = 2 n d_a f d_b f. With w = g e^{-d} / 2 (the ingoing null rays are dr/du = -w) and
fdot = f_u - w f_r, the derivative along them:
    d_r     = -2 r f_r^2                                     (R_rr)
    g_r     = (n - 1)(1 - g) / r - 2 r g f_r^2               (R_thth)
    2 fdot_r + n fdot / r = n w f_r / r                      (the wave equation)
    g_u     = 4 r e^d (fdot^2 - w^2 f_r^2)                   (R_uu, given R_ur)
R_ur is then the wave equation times f_r. On a cone the first three are ordinary differential equations in r from the
center, with no boundary condition, so the cone's inner part does not depend on the data outside it.
"""
import os
import sys
import numpy as np
import sympy as sp
from struct_common import sphere, report

u, r = sp.symbols("u r", positive=True)
KAPPA = lambda n: 2 * n


def metric_functions():
    g = sp.Function("g")(u, r)
    d = sp.Function("d")(u, r)
    f = sp.Function("f")(u, r)
    return g, d, f


def brute_ricci(n, g, d):
    """R_rr, R_ur, R_uu and R_thth / h_1 of the null metric by brute force."""
    th, h, nv = sphere(n)
    X = [u, r] + list(th)
    D = n + 2
    G = sp.zeros(D, D)
    G[0, 0] = -g * sp.exp(-2 * d)
    G[0, 1] = G[1, 0] = -sp.exp(-d)
    for i in range(n):
        G[2 + i, 2 + i] = r ** 2 * h[i]
    Gi = G.inv()
    Gam = [[[sp.simplify(sum(Gi[a, e] * (sp.diff(G[e, b], X[c]) + sp.diff(G[e, c], X[b]) - sp.diff(G[b, c], X[e]))
                             for e in range(D)) / 2) for c in range(D)] for b in range(D)] for a in range(D)]

    def ric(b, c):
        s = 0
        for a in range(D):
            s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
            for e in range(D):
                s += Gam[a][a][e] * Gam[e][b][c] - Gam[a][c][e] * Gam[e][b][a]
        return sp.simplify(s)
    return ric(1, 1), ric(0, 1), ric(0, 0), ric(2, 2) / h[0]


def formulas(n, g, d, mutate=None):
    """The general-n Ricci components claimed above (R_ur and R_uu in terms of g_u, d_ru)."""
    dr, gr = sp.diff(d, r), sp.diff(g, r)
    sg = -1 if mutate == "ricci" else 1
    Rrr = -n * dr / r
    Rth = r * g * dr - r * gr - (n - 1) * (g - 1)
    N = (r * g * dr ** 2 - r * g * sp.diff(d, r, 2) + r * sp.exp(d) * sp.diff(d, r, u) - sp.Rational(3, 2) * r * dr * gr
         + r * sp.diff(g, r, 2) / 2 - sg * n * g * dr + n * gr / 2)
    Rur = sp.exp(-d) * N / r
    Ruu = g * sp.exp(-d) * Rur + n * sp.exp(-d) * sp.diff(g, u) / (2 * r)
    return Rrr, Rur, Ruu, Rth


def reduced(n, g, d, f, mutate=None):
    """The reduced equations as substitution rules for d_r, g_r and the derivatives that follow from them."""
    fr = sp.diff(f, r)
    sd = 1 if mutate == "dr" else -1
    dr = sd * 2 * r * fr ** 2
    gr = (n - 1) * (1 - g) / r - 2 * r * g * fr ** 2
    if mutate == "gr":
        gr = (n - 1) * (1 - g) / r + 2 * r * g * fr ** 2
    return dr, gr


def check_eqs(mutate=None):
    res = []

    def ck(label, expr, simp=sp.simplify):
        res.append(report(label, expr, simp))

    g, d, f = metric_functions()
    n = sp.Symbol("n", positive=True)

    print("1. Ricci tensor of the null metric: the general-n formulas against brute force")
    for nn in (2, 3, 4):
        bf = brute_ricci(nn, g, d)
        fm = formulas(nn, g, d, mutate)
        for name, a, b in zip(("R_rr", "R_ur", "R_uu", "R_thth/h"), bf, fm):
            ck(f"n = {nn}: {name}", a - b)

    print("2. The field equation: covariant box against the form used in the program")
    for nn in (2, 3):
        th, h, nv = sphere(nn)
        X = [u, r] + list(th)
        D = nn + 2
        G = sp.zeros(D, D)
        G[0, 0] = -g * sp.exp(-2 * d)
        G[0, 1] = G[1, 0] = -sp.exp(-d)
        for i in range(nn):
            G[2 + i, 2 + i] = r ** 2 * h[i]
        Gi = G.inv()
        sq = sp.exp(-d) * r ** nn * sp.sqrt(sp.prod(h))
        box = sum(sp.diff(sq * Gi[a, b] * sp.diff(f, X[b]), X[a]) for a in range(2) for b in range(2)) / sq
        w = g * sp.exp(-d) / 2
        fd = sp.diff(f, u) - w * sp.diff(f, r)
        sgn = -1 if mutate == "wave" else 1
        mine = sp.exp(d) * (-2 * sp.diff(f, u, r) - nn * sp.diff(f, u) / r
                            + r ** (-nn) * sp.diff(r ** nn * g * sp.exp(-d) * sp.diff(f, r), r))
        ck(f"n = {nn}: box f", box - mine)
        # 2 fdot_r + n fdot / r - n w f_r / r times -e^d is the box
        ode = 2 * sp.diff(fd, r) + nn * fd / r - sgn * nn * w * sp.diff(f, r) / r
        ck(f"n = {nn}: box f = -e^d (2 fdot_r + n fdot / r - n w f_r / r)", box + sp.exp(d) * ode)

    print("3. The reduced equations imply R_ur and R_uu")
    dr, gr = reduced(n, g, d, f, mutate)
    fr = sp.diff(f, r)
    kap = KAPPA(n)
    Rrr, Rur, Ruu, Rth = formulas(n, g, d)

    def sub(e):
        """Replace d_r, g_r and the derivatives of d_r and g_r that appear by the reduced equations."""
        grr = sp.diff(gr, r).subs(sp.Derivative(g, r), gr)
        drr = sp.diff(dr, r)
        dru = sp.diff(dr, u)
        e = e.subs(sp.Derivative(d, r, u), dru).subs(sp.Derivative(d, (r, 2)), drr)
        e = e.subs(sp.Derivative(g, (r, 2)), grr)
        e = e.subs(sp.Derivative(d, r), dr).subs(sp.Derivative(g, r), gr)
        return e

    ck("R_rr = 2 n f_r^2", sub(Rrr) - kap * fr ** 2)
    ck("R_thth / h = 0", sub(Rth))
    w = g * sp.exp(-d) / 2
    wave = (-2 * sp.diff(f, u, r) - n * sp.diff(f, u) / r
            + r ** (-n) * sp.diff(r ** n * g * sp.exp(-d) * fr, r))
    wave = sub(wave.doit())
    e_ur = sub(Rur) - kap * sp.diff(f, u) * fr
    ck("R_ur - 2 n f_u f_r = 2 r f_r (wave operator)", e_ur - 2 * r * fr * wave)
    gu = 4 * r * sp.exp(d) * ((sp.diff(f, u) - w * fr) ** 2 - w ** 2 * fr ** 2)
    e_uu = Ruu - kap * sp.diff(f, u) ** 2
    e_uu = sub(e_uu.subs(sp.Derivative(g, u), gu))
    ck("R_uu - 2 n f_u^2 = 2 w (R_ur - 2 n f_u f_r) once g_u is the program's", e_uu - 2 * w * e_ur)
    return all(res)


N_X = 256   # the stored profile's x spacing is 1 / N_X


class Profile:
    """p, m, a, c of a series state at any tau and x <= xmax: the half-period grid of near_start.SeriesProfile (M = 128
    points over Delta / 2, tau_j = j Delta / (2 M)), a trigonometric interpolant in tau over the full period (p and m
    change sign over a half period, a and c do not) and 8-point Lagrange in x"""

    def __init__(self, state, like, xmax=1.4, M=128, cache=None):
        self.M = M
        if cache and os.path.exists(cache):
            z = np.load(cache)
            self.delta, self.x, self.G = float(z["delta"]), z["x"], z["G"]
        else:
            import near_start as ns
            truth = ns.SeriesProfile(state, like, M)
            self.delta = float(truth.delta)
            self.x = np.arange(int(round(xmax * N_X)) + 1) / N_X
            F = sum(truth(self.x, range(M)))                 # (x, p m a c, tau)
            odd = np.concatenate([F[:, :2, :], -F[:, :2, :]], axis=2)
            even = np.concatenate([F[:, 2:, :], F[:, 2:, :]], axis=2)
            self.G = np.concatenate([np.fft.fft(odd, axis=2), np.fft.fft(even, axis=2)], axis=1) / (2 * M)
            if cache:
                np.savez(cache, delta=self.delta, x=self.x, G=self.G)
        self.k = np.fft.fftfreq(2 * M, 1.0 / (2 * M))
        self.G[:, 0:2, np.abs(self.k) % 2 == 0] = 0
        self.G[:, 2:4, np.abs(self.k) % 2 == 1] = 0

    def at(self, tau, x):
        """(p, m, a, c) at one tau and the points x (array)"""
        e = np.exp(1j * self.k * (2 * np.pi * tau / self.delta))
        x = np.atleast_1d(x)
        i0 = np.clip(np.floor(x * N_X).astype(int) - 3, 0, self.x.size - 8)
        out = np.zeros((4, x.size))
        for q in range(x.size):
            nodes = self.x[i0[q]:i0[q] + 8]
            w = np.ones(8)
            for a_ in range(8):
                for b_ in range(8):
                    if a_ != b_:
                        w[a_] *= (x[q] - nodes[b_]) / (nodes[a_] - nodes[b_])
            out[:, q] = (np.einsum("i,ijk,k->j", w, self.G[i0[q]:i0[q] + 8], e)).real
        return out


class ConeData:
    """The outgoing cone from the centre at tau0 of a Profile: tau(r) from dr/dtau = c e^{-(tau - tau0)} (so r = x
    e^{-(tau - tau0)} and the units are those of the slice at tau0, x = r there), and f_r = p / r on it"""

    def __init__(self, prof, tau0, sub=6):
        self.prof, self.tau0, self.sub = prof, tau0, sub

    def rhs(self, r, tau):
        s = np.exp(tau - self.tau0)
        return s / self.prof.at(tau, np.array([r * s]))[3, 0]

    def march(self, rs):
        """tau at the radii rs (increasing, rs[0] = 0), RK4 with self.sub steps per interval"""
        tau = np.zeros(rs.size)
        tau[0] = self.tau0
        for k in range(1, rs.size):
            h = (rs[k] - rs[k - 1]) / self.sub
            t, r = tau[k - 1], rs[k - 1]
            for _ in range(self.sub):
                k1 = self.rhs(r, t)
                k2 = self.rhs(r + h / 2, t + h / 2 * k1)
                k3 = self.rhs(r + h / 2, t + h / 2 * k2)
                k4 = self.rhs(r + h, t + h * k3)
                t += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                r += h
            tau[k] = t
        return tau

    def reach(self, xmax, step=0.01):
        """the radius at which the cone is at x = xmax"""
        r, t = 0.0, self.tau0
        while True:
            tau = self.march(np.array([0.0, step]))[1] if r == 0 else None
            if tau is not None:
                break
        rs = np.arange(0.0, 3.0, step)
        taus = self.march(rs)
        xs = rs * np.exp(taus - self.tau0)
        j = int(np.nonzero(xs >= xmax)[0][0])
        lo, hi = rs[j - 1], rs[j]
        for _ in range(60):
            mid = (lo + hi) / 2
            tm = self.march(np.array([0.0, mid]))[1]
            if mid * np.exp(tm - self.tau0) < xmax:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    def fields(self, rs):
        """tau, x, p, m, a, c, f_r = p / r on the cone at rs (rs[0] = 0 allowed: p / r there is dp/dx)"""
        tau = self.march(rs)
        x = rs * np.exp(tau - self.tau0)
        pm = np.array([self.prof.at(tau[k], x[k:k + 1])[:, 0] for k in range(rs.size)])
        fr = np.zeros(rs.size)
        nz = rs > 0
        fr[nz] = pm[nz, 0] / rs[nz]
        h = 1.0 / N_X
        x6 = np.arange(8) * h
        d0 = np.array([self.prof.at(tau[0], np.array([xi]))[0, 0] for xi in x6])
        w = np.zeros(8)
        for a_ in range(8):
            num = np.poly1d([1.0])
            den = 1.0
            for b_ in range(8):
                if b_ != a_:
                    num = num * np.poly1d([1.0, -x6[b_]])
                    den *= x6[a_] - x6[b_]
            w[a_] = np.polyder(num)(0.0) / den
        fr[0] = float(w @ d0)
        return tau, x, pm, fr


if __name__ == "__main__":
    args = sys.argv[1:]
    mut = None
    for a in list(args):
        if a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
            args.remove(a)
    if args[:1] == ["eqs"]:
        ok = check_eqs(mut)
        print("all checks passed" if ok else "CHECK FAILED")
        sys.exit(0 if ok else 1)
    print(__doc__)
    sys.exit(2)
