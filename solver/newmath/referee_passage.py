#!/usr/bin/env python3
"""The passage of a small wave through one exact reversal, on a route of its own (notes/LADDER_REFEREE.md).

potential: the one equation for E(ln r, sqrt(2) phi) is linearized about Kol's reversal and compared with the claimed
potential at three n, points and wave numbers. passage: that equation integrated round the pole at chi = 0 on both sides,
against the closed T and R. write: the same into referee_passage.csv. --mutate=pot (3/5 for 3/4) makes each fail."""
import csv
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "referee_passage.csv")
MUT = "pot" if "--mutate=pot" in sys.argv else ""
mp.mp.dps = 30


def potential():
    """Linearize the one equation for E(L, s) about Kol's reversal, as functions of (chi, theta), at random n and points."""
    n, c, t, k2 = sp.symbols("n chi theta k2", positive=True)
    S = sp.sqrt(n + 1)
    f = sp.Function("f")(c)
    L, s = (sp.log(sp.cosh(c)) + S * t) / n, -(t + S * sp.log(sp.cosh(c))) / n
    J = sp.Matrix([[L.diff(c), s.diff(c)], [L.diff(t), s.diff(t)]]).inv()

    def dL(u):
        return J[0, 0] * u.diff(c) + J[0, 1] * u.diff(t)

    def ds(u):
        return J[1, 0] * u.diff(c) + J[1, 1] * u.diff(t)

    E0 = -sp.log((1 - 1 / n) * (1 + sp.sech(c) ** 2 / n))
    k = sp.symbols("k")
    e = f * sp.exp(sp.I * k * t) * sp.exp(-n * L / 2) * sp.tanh(c) / (1 + sp.sech(c) ** 2 / n)
    y0, y1 = (n - 1) * (sp.exp(E0) - 1), (n - 1) * sp.exp(E0) * e

    def full(E, y):
        El, Es = dL(E), ds(E)
        return (El + y) * ds(Es) - Es * dL(Es) - dL(El) - 2 * (y - 1) * (El + Es ** 2 / 4 + y) - (y + n - 1) * (El + Es ** 2 / 2)

    zero = full(E0, y0)
    E1, Y1 = dL(e), y1
    Es0, El0 = ds(E0), dL(E0)
    lin = ((E1 + Y1) * ds(Es0) + (El0 + y0) * ds(ds(e)) - ds(e) * dL(Es0) - Es0 * dL(ds(e)) - dL(E1)
           - 2 * Y1 * (El0 + Es0 ** 2 / 4 + y0) - 2 * (y0 - 1) * (E1 + Es0 * ds(e) / 2 + Y1)
           - Y1 * (El0 + Es0 ** 2 / 2) - (y0 + n - 1) * (E1 + Es0 * ds(e)))
    V = 2 - n / 4 - k ** 2 + 2 / sp.sinh(c) ** 2 - sp.Rational(3, 5 if MUT else 4) / sp.cosh(c) ** 2
    F2 = V * f
    worst = worst0 = 0
    for nv, cv, tv, kv in ((sp.Rational(7, 5), 0.83, 0.3, 0.71), (2, 1.37, -0.4, 1.9), (sp.Rational(17, 5), 0.41, 0.2, 2.3)):
        at = {n: sp.Float(nv, 40), c: sp.Float(cv, 40), t: sp.Float(tv, 40), k: sp.Float(kv, 40)}
        worst0 = max(worst0, abs(sp.N(zero.subs(at), 25)))
        # two independent initial values of f: the second derivative is replaced by the claimed V f
        for f0, f1 in ((1, 0), (0, 1)):
            r = lin.doit().subs(f.diff(c, 2), F2).subs(f.diff(c), f1).subs(f, f0)
            scale = abs(sp.N(lin.doit().subs(f.diff(c, 2), 1).subs(f.diff(c), 0).subs(f, 0).subs(at), 25))
            worst = max(worst, abs(sp.N(r.subs(at), 25)) / scale)
    print(f"Kol's reversal solves the equation within {float(worst0):.1e}; the linear equation is the claimed one within {float(worst):.1e}")
    return worst < 1e-18 and worst0 < 1e-18


def T_closed(k):
    return (k - 1.5) / (k + mp.mpf(3) / 2) * mp.gamma(k) * mp.gamma(k + 1) / mp.gamma(k + mp.mpf(1) / 2) ** 2


def integrate(k, side, X=16):
    """e^(k chi) before the reversal, carried round the pole at chi = 0 on the half circle above or below it, by RK4 extrapolated twice"""
    c0 = mp.mpf(3) / (5 if MUT else 4)
    k = mp.mpc(k)

    def V(z):
        return k * k + 2 / mp.sinh(z) ** 2 - c0 / mp.cosh(z) ** 2

    def rhs(z, u):
        return [u[1], V(z) * u[0]]

    def leg(z0, z1, u, N):
        def rk(u, N):
            h = (z1 - z0) / N
            z = z0
            for _ in range(N):
                a = rhs(z, u)
                b = rhs(z + h / 2, [u[i] + h / 2 * a[i] for i in (0, 1)])
                c = rhs(z + h / 2, [u[i] + h / 2 * b[i] for i in (0, 1)])
                d = rhs(z + h, [u[i] + h * c[i] for i in (0, 1)])
                u = [u[i] + h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]) for i in (0, 1)]
                z += h
            return u
        p, q, r = rk(u, N), rk(u, 2 * N), rk(u, 4 * N)
        q1 = [(16 * q[i] - p[i]) / 15 for i in (0, 1)]
        r1 = [(16 * r[i] - q[i]) / 15 for i in (0, 1)]
        return [(32 * r1[i] - q1[i]) / 31 for i in (0, 1)]

    # start on the series e^(k chi)(1 + A e^(2 chi)) with V = k^2 + (8 - 4 c0) e^(2 chi) + ...
    z = mp.mpc(-X)
    A = (8 - 4 * c0) / (4 * k + 4)
    g = mp.exp(k * z)
    u = [g * (1 + A * mp.exp(2 * z)), g * (k + (k + 2) * A * mp.exp(2 * z))]
    i = mp.mpc(0, 0.8 * side)
    for z0, z1, N in ((z, z + i, 40), (z + i, -3 + i, 300), (-3 + i, 3 + i, 300), (3 + i, X + i, 300), (X + i, mp.mpc(X), 40)):
        u = leg(z0, z1, u, N)
    z = mp.mpc(X)
    return (u[0] + u[1] / k) / 2 * mp.exp(-k * z), (u[0] - u[1] / k) / 2 * mp.exp(k * z)


def passage(write=False):
    rows, bad = [], 0
    for k in (0.4j, 0.8j, 1.3j, 0.35, 0.6 + 0.9j, 1.6 + 0.4j):
        up, down = integrate(k, 1), integrate(k, -1)
        T, R = T_closed(mp.mpc(k)), 1 / mp.sin(mp.pi * mp.mpc(k))
        e = float(max(abs(up[0] / T - 1), abs(down[0] / T - 1)))
        r = float(abs(up[1] / R - 1)) if mp.re(k) < 0.5 else None
        bad += e > 1e-6 or (r is not None and r > 1e-4)
        W = mp.im(k)
        flux = float(abs(up[0]) ** 2 - abs(up[1]) ** 2) if mp.re(k) == 0 else None
        rows.append(dict(kappa=str(k), T=mp.nstr(up[0], 10), T_closed=mp.nstr(T, 10), T_miss=f"{e:.1e}", R_miss="" if r is None else f"{r:.1e}",
                         coth=mp.nstr(mp.coth(mp.pi * W), 8) if flux is not None else "", size_T=mp.nstr(abs(up[0]), 8),
                         T2_minus_R2="" if flux is None else f"{flux:.8f}", standard_transmission="" if flux is None else mp.nstr(1 / abs(up[0]) ** 2, 8)))
        print(rows[-1], flush=True)
    if write:
        with open(CSV, "w", newline="") as f:
            w = csv.DictWriter(f, rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    return not bad


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "passage"
    good = {"potential": potential, "passage": passage, "write": lambda: passage(True)}[what]()
    print("OK" if good else "FAIL")
    sys.exit(not good)
