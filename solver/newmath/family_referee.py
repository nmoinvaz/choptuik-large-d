#!/usr/bin/env python3
"""Checks of the paper on the family of solutions by programs of their own (notes/FAMILY_REFEREE.md, #1326).

    family_referee.py equations [--mutate=epsilon]     Eqs. (5) to (8) of paper/family/main.tex follow from R_ab = 2n d_a phi d_b phi, by the Ricci tensor at n = 2 and 3
    family_referee.py law [--mutate=pole]              the function F of the scaling law from the formulas of App. A, and its step between neighbors against the solved ones
    family_referee.py forecasts [--mutate=harmonic]    Table III from the next-to-leading conditions in the paper's own symbols (notes/FAMILY_REFEREE.md, section 5)
    family_referee.py static [--mutate=mass]           the static scale-invariant solution: its value of d phi/d ln r and the period of its static perturbation in D dimensions
    family_referee.py close SOLUTION.txt [--N=12,16,20] [--mutate=source|period]    a stored solution at D = 4 put into the field equations
    family_referee.py modes SOLUTION.txt [--N=18 --m=11 --turns=4 --expect=3 --split=1e-4]       all growing spherical modes of a stored solution at D = 4

SOLUTION.txt is a file of solver/newmath/flow_period (raw I1326-flow-mm5/sol and I1326-flow-low-mm5/sol). `close` evolves h = d_r(r phi) on outgoing cones
(Christodoulou 1986) in X = r/R, s = -ln R, R the past light cone, from each stored piece to the next, and from the last one to minus the first. It exits 1 unless
the miss falls by 3 at every step of N and ends below 1e-4. `modes` carries perturbations round the half period. A name after a rate: - changes sign after half a
period, as the field does, + does not. The three numbers that are no modes are the rate 0 twice and the rate at which rays leave the cone. Exit 1 on any failure.
"""
import csv
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
CHEB = np.polynomial.chebyshev


def equations():
    import sympy as sp
    ok = True
    for n in (2, 3):
        t, r = sp.symbols("t r", real=True)
        an, N = sp.symbols(f"a1:{n + 1}", real=True), n + 2
        c, b, f = (sp.Function(s)(t, r) for s in "cbf")
        X, g, w = (t, r) + an, sp.zeros(N), r**2
        g[0, 0], g[1, 1] = -c**2 * b, b
        for i in range(n):
            g[i + 2, i + 2], w = w, w * sp.sin(an[i])**2
        inv, R = g.inv(), range(N)
        G = [[[sum(inv[a, d] * (sp.diff(g[d, e], X[h]) + sp.diff(g[d, h], X[e]) - sp.diff(g[e, h], X[d])) for d in R) / 2 for h in R] for e in R] for a in R]

        def ric(i, j):
            return sp.simplify(sum(sp.diff(G[a][i][j], X[a]) - sp.diff(G[a][i][a], X[j]) + sum(G[a][a][d] * G[d][i][j] - G[a][j][d] * G[d][i][a] for d in R) for a in R))
        ft, fr, br, cr = sp.diff(f, t), sp.diff(f, r), sp.diff(b, r), sp.diff(c, r)
        q = sp.symbols("q1 q2")
        two = [e.subs({br: q[0], cr: q[1]}) for e in ((ric(0, 0) - 2 * n * ft**2) / c**2 + ric(1, 1) - 2 * n * fr**2, ric(2, 2))]
        s = sp.solve(two, q, dict=True)[0]
        u, a, e1 = r**2 / (n * t**2), -t, sp.Rational(1, n - 1) if MUT != "epsilon" else sp.Rational(1, n)
        E, Y, Z = (b - 1) * (n - 1) / u, 2 * sp.sqrt(n) * a * ft / c, 2 * n * sp.sqrt(n) * a**2 * fr / r
        P, T, L = (Y**2 + u * Z**2 / n) / 2, lambda F: r * sp.diff(F, r) / 2, lambda F: -t * sp.diff(F, t) - r * sp.diff(F, r)
        ftt = sp.solve(sp.diff(r**n * c * fr, r) / r**n - sp.diff(ft / c, t), sp.diff(f, t, 2))[0]
        left = [2 * T(Y) + Y + L(Y) - c * Z - (2 * T(c * Z) + c * Z) / n, u * (2 * T(Z) + 2 * Z + L(Z)) - 2 * T(c * Y),
                E + e1 * (2 * T(E) + 2 * E) - P - e1 * u * E * (P - E), T(c) - u * c * E / 2]
        left = [sp.simplify(e.doit().subs(sp.diff(f, t, 2), ftt).subs({br: s[q[0]], cr: s[q[1]]})) for e in left]
        good = [e == 0 for e in left]
        print(f"n = {n}: Eqs. (5) to (8) hold: {good}")
        ok &= all(good)
    return ok


# the scaling law, from App. A alone

def shape(q):
    """C^2(S) and S_0 for the product 2 B S_0 = q"""
    from scipy.special import ellipk
    f = lambda y: ellipk(-1 / np.expm1(np.minimum(2 * y, 600)))**2
    B = 2 / np.pi**2 * f(q)
    return (lambda S: 2 / (np.pi**2 * B) * f(2 * B * S + q)), q / (2 * B)


def integral(m, C2, S0):
    """real part of I (principal value, both poles taken out, Gauss panels) and the sum of the residues"""
    from scipy.optimize import brentq
    x, w = np.polynomial.legendre.leggauss(24)
    hi = 1.0
    while hi < m * C2(hi):
        hi *= 2
    c = brentq(lambda S: S - m * C2(S), 0, hi, xtol=1e-15)
    h = 1e-5 * (1 + c)
    r0, rc, L = -1 / (4 * m), 1 / (4 * m) / (1 - m * (C2(c + h) - C2(c - h)) / (2 * h)), 40 * max(c, S0)
    if MUT == "pole":
        rc *= 1.05
    e = np.unique(np.r_[-S0 + S0 * np.geomspace(1e-9, 1, 30), S0 * np.linspace(0, 1, 12)[1:], c + (c + S0) * np.linspace(-.9, .9, 20), np.geomspace(min(S0, c), L, 60)])
    S, W = (e[:-1, None] + e[1:, None]) / 2 + (e[1:, None] - e[:-1, None]) / 2 * x, (e[1:, None] - e[:-1, None]) / 2 * w
    tail = L / ((x + 1) / 2)
    return (((C2(S) / (4 * S * (S - m * C2(S))) - r0 / S - rc / (S - c)) * W).sum() + r0 * np.log(L / S0) + rc * np.log((L - c) / (c + S0))
            + (w / 2 * C2(tail) / (4 * (tail - m * C2(tail))) * tail / L).sum()), r0 + rc


def law():
    from scipy.optimize import brentq
    pts, ms = [], np.geomspace(1e-3, 300, 40)
    for q in np.geomspace(1e-20, 0.05, 160):
        C2, S0 = shape(q)
        v = [integral(m, C2, S0)[0] for m in ms]
        for a, b, x, y in zip(ms[:-1], ms[1:], v[:-1], v[1:]):
            if x * y < 0:
                m = brentq(lambda m: integral(m, C2, S0)[0], a, b, rtol=1e-10)
                pts.append((m * integral(m, C2, S0)[1], 2 * np.pi / np.sqrt(2 * m)))
    x, F = np.array(sorted(pts)).T
    i = F.argmin()
    print(f"least value of F: {F[i]:.2f} at k/n = {x[i]:.3f} (the paper: 17.58 at 0.24); F(2.5) = {np.interp(2.5, x, F):.2f}")
    per = {(r["solution"], float(r["D"])): float(r["Delta"]) for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv")) if r["best"] == "1"}
    print("  D | solved steps 2-3, 3-4, 4-5 | steps of F | limit 16/n^1.5, over the last step by | solution 5: solved, from F")
    for D in (4.0, 5.0, 6.0, 7.0, 10.0, 12.0):
        n, at = D - 2, lambda k: np.interp(k / (D - 2), x, F) / math.sqrt(D - 2)
        st = [per[str(k + 1), D] - per[str(k), D] for k in (2, 3, 4)]
        print(f" {D:3g} | " + " ".join(f"{v:.3f}" for v in st) + " | " + " ".join(f"{at(k + 1) - at(k):.2f}" for k in (2, 3, 4))
              + f" | {16 / n**1.5:.3f} {100 * (16 / n**1.5 / st[-1] - 1):+.0f}% | {per['5', D]:.2f} {at(5):.2f}")
    return abs(F[i] - 17.58) < 0.01 and abs(x[i] - 0.24) < 0.006


def panels(edges):
    x, w = np.polynomial.legendre.leggauss(24)
    a, b = np.asarray(edges)[:-1, None], np.asarray(edges)[1:, None]
    return (a + b) / 2 + (b - a) / 2 * x, (b - a) / 2 * w


def conditions(w, n, q):
    """L = -omega^2 I - i omega J + pi omega/2 + i Im ln[Gamma(n/2)/(Gamma(n/2 + 1/2 + i omega) 2^(i omega) Gamma(-i omega))], n = None: D = infinity.
    I = int C^2/(4S(S - m C^2)) dS, J = lim int dS/(S - m C^2) - ln(R/(m C_inf^2)), from -S_0 to infinity (R), on a path above the poles"""
    from scipy.optimize import brentq
    from scipy.special import ellipk, loggamma
    C2, S0 = shape(q)
    Ci = np.pi**2 / 4 / ellipk(-1 / np.expm1(2 * q))**2  # C^2 at infinity, 1/(2B)
    end = -loggamma(-1j * w).imag
    if n is None:
        h = 1e-4 * S0
        d = (8 * (C2(h) - C2(-h)) - (C2(2 * h) - C2(-2 * h))) / (12 * h)
        S, W = panels(np.r_[-S0 + S0 * np.geomspace(1e-12, 1, 50)[:-1], np.linspace(-S0, S0, 41)[1:]])
        T, V = panels(S0 * np.geomspace(1, 1e4, 80))
        I = ((C2(S) - 1 - d * S) / (4 * S * S) * W).sum() - 1 / (2 * S0) + (C2(T) / (4 * T * T) * V).sum() + Ci / (4e4 * S0) - 1j * np.pi * d / 4
        J = math.log(w * w * Ci / 2 / S0) - 1j * np.pi  # with the ln n of the Gamma functions, which cancels
    else:
        m, hi = w * w / (2 * n), 1.0
        while hi < m * C2(hi):
            hi *= 2
        c = brentq(lambda S: S - m * C2(S), 0, hi, xtol=1e-300, rtol=1e-15)
        h = 1e-4 * max(c, 1e-3 * S0)
        rho = 1 / (1 - m * (C2(c + h) - C2(c - h)) / (2 * h))
        r0, rc, L, s = -1 / (4 * m), rho / (4 * m), 1e3 * max(c, S0), min(c, S0)
        S, W = panels(np.unique(np.r_[-S0 + S0 * np.geomspace(1e-12, 1, 50), -np.geomspace(1e-4 * s, S0 * .999, 60), np.geomspace(1e-4 * s, L, 160), c * np.linspace(.05, 1.95, 41)]))
        t, V = panels([0.0, 1.0])
        T, D = L / t, S - m * C2(S)
        I = ((C2(S) / (4 * S * D) - r0 / S - rc / (S - c)) * W).sum() + r0 * np.log(L / S0) + rc * np.log((L - c) / (c + S0)) + (V * C2(T) / (4 * (T - m * C2(T))) * T / L).sum() - 1j * np.pi * (r0 + rc)
        J = ((1 / D - rho / (S - c)) * W).sum() + rho * np.log((L - c) / (c + S0)) - np.log(L / (m * Ci)) + (V * (1 / (T - m * C2(T)) - 1 / T) * T**2 / L).sum() - 1j * np.pi * rho
        end += (loggamma(n / 2) - loggamma(n / 2 + .5 + 1j * w)).imag - w * math.log(2)
    return -w * w * I - (0 if MUT == "harmonic" and n else 1j * w * J) + 1j * end + math.pi * w / 2


def forecasts():
    from scipy.interpolate import CubicSpline
    from scipy.optimize import fsolve
    st = {int(r["solution"]): (float(r["omega"]), math.atanh(float(r["k"]))) for r in csv.DictReader(open(ROOT / "solver/inner_conv/data/ladder_law_states.csv"))}
    left = {k: conditions(w, None, q) for k, (w, q) in sorted(st.items())}
    b = CubicSpline([st[k][0] for k in left], [v.imag / 2 / np.pi - k for k, v in left.items()])
    text, good = (ROOT / "paper/family/values.tex").read_text(), True
    for row in text.split("\\tabblind}{%")[1].split("}\n")[0].split("\\\\"):
        cell = [c.strip(" $%\n") for c in row.split("&")]
        if len(cell) < 5:
            continue
        k, D, solved, said = int(cell[0]), int(cell[1]), float(cell[3]), float(cell[4])
        x = np.log(st[k])
        for n in np.geomspace(1e5, D - 2, 14):
            def miss(x):
                v = conditions(math.exp(x[0]), n, math.exp(x[1]))
                return [v.real - left[k].real, v.imag / 2 / np.pi - k - float(b(math.exp(x[0])))]
            x = fsolve(miss, x, xtol=1e-11)
        p = 2 * np.pi / math.exp(x[0])
        dev = 100 * (p / solved - 1)
        good &= abs(dev - said) < 0.015
        print(f"solution {k:2d} D {D:4d}: from the formula {p:.5f}, solved {solved}, deviation {dev:+.2f}% (Table III {said:+.2f}%)")
    return good


def static():
    """r b' = (n-1) b (1-b) + 2 b S and r S' = 2 S (1 - (n-1)(b-1)), S = (r phi_t/c)^2, for phi linear in the static time"""
    good = True
    for n in range(2, 8):
        F = lambda v: np.array([(n - 1) * v[0] * (1 - v[0]) + 2 * v[0] * v[1], 2 * v[1] * (1 - (n - 1) * (v[0] - 1))])
        p = np.array([n / (n - 1), 0.5])
        J = np.array([(F(p + d) - F(p - d)) / 2e-6 for d in 1e-6 * np.eye(2)]).T
        rate = abs(np.linalg.eigvals(J).imag.max())
        want = 4 * math.pi / math.sqrt(n * (8 - n) * (1.1 if MUT == "mass" else 1))
        good &= abs(F(p)).max() < 1e-14 and abs(2 * math.pi / rate - want) < 1e-6
        print(f"D = {n + 2}: d phi/d ln r = 1/sqrt(2), static perturbations r^(-k) have the period {2 * math.pi / rate:.4f} in ln r" + (" = 2 pi/sqrt(3), Hayward's" if n == 2 else ""))
    return good


# evolution on outgoing cones at D = 4

def cheb(N):
    x = -np.cos(np.pi * np.arange(N) / (N - 1))
    c = np.r_[2, np.ones(N - 2), 2] * (-1.0)**np.arange(N)
    D = np.outer(c, 1 / c) / (x[:, None] - x[None] + np.eye(N))
    return x, D - np.diag(D.sum(1))


def bary(z, x, f):
    w = (-1.0)**np.arange(len(x))
    w[[0, -1]] /= 2
    d = z[:, None] - x
    hit = d == 0
    d[hit] = 1
    c = w / d
    v = ((c @ f).T / c.sum(1)).T
    i, k = np.where(hit)
    v[i] = f[k]
    return v


class Grid:
    """Chebyshev domains [0, a], growing ones up to exp(-last), and one that ends on the light cone. All rays move inward, so each domain is fed by the next."""

    def __init__(s, a, ratio, N, last, Nc):
        e = math.exp(-last)
        K = max(1, round(math.log(e / a) / math.log(ratio)))
        s.ed, s.n = [0.0] + [a * (e / a)**(k / K) for k in range(K + 1)] + [1.0], [N] * (K + 1) + [Nc]
        s.T, s.lo, X = sum(s.n), list(np.cumsum([0] + s.n[:-1])), []
        s.D, s.C = np.zeros((s.T, s.T)), np.zeros((s.T, s.T))
        for d, (n, at) in enumerate(zip(s.n, s.lo)):
            x, D = cheb(n)
            w, q = s.ed[d + 1] - s.ed[d], slice(at, at + n)
            A = s.D[q, q] = D * 2 / w
            A = A.copy()
            A[0] = np.eye(n)[0]
            s.C[q, q] = np.linalg.inv(A)
            s.C[q, at] = 0
            if d:
                s.C[q] += s.C[at - 1]
            X.append(s.ed[d] + w * (x + 1) / 2)
        s.X, n0 = np.concatenate(X), s.n[0]
        s.B = s.C / np.where(s.X > 0, s.X, 1)[:, None]  # the mean over [0, X]
        s.B[:n0] = 0
        s.B[:n0, :n0] = np.linalg.inv(np.eye(n0) + s.X[:n0, None] * s.D[:n0, :n0])
        s.DB, s.inn, s.out = s.D @ s.B, np.array(s.lo[1:]) - 1, np.array(s.lo[1:])

    def at(s, H, Z):
        out = np.empty((len(Z),) + H.shape[1:])
        d = np.clip(np.searchsorted(s.ed, Z, side="right") - 1, 0, len(s.n) - 1)
        for i in np.unique(d):
            m = d == i
            out[m] = bary((Z[m] - s.ed[i]) / (s.ed[i + 1] - s.ed[i]) * 2 - 1, cheb(s.n[i])[0], H[s.lo[i]:s.lo[i] + s.n[i]])
        return out

    def rhs(s, U, source=1.0):
        """U[:, 0] the field, the other columns perturbations. dr/du = -gm/2, dh/du = (g - gm)(h - hm)/(2r), ln g = 2 int (h - hm)^2/r, m: mean over the cone"""
        X, dU, P = s.X, s.D @ U, s.DB @ U
        p = P[:, 0]
        g = np.exp(2 * s.C @ (X * p * p))
        gm, gp = s.B @ g, s.DB @ g
        v, f, out = X - gm / gm[-1], X * gp * p / gm[-1], np.empty_like(U)
        out[:, 0] = -v * dU[:, 0] + source * f
        if U.shape[1] > 1:
            Q = P[:, 1:]
            dg = g[:, None] * (4 * s.C @ ((X * p)[:, None] * Q))
            dm, dp = s.B @ dg, s.DB @ dg
            dv = -dm / gm[-1] + np.outer(gm, dm[-1]) / gm[-1]**2
            out[:, 1:] = -v[:, None] * dU[:, 1:] - dv * dU[:, :1] + X[:, None] * (dp * p[:, None] + gp[:, None] * Q) / gm[-1] - np.outer(f, dm[-1]) / gm[-1]
        out[s.inn] = out[s.out]
        return out

    def evolve(s, U, t, source=1.0):
        H = U[:, 0]
        gm = s.B @ np.exp(2 * s.C @ (s.X * (s.DB @ H)**2))
        w = np.concatenate([[(b - a) / 2 / (n - 1)**2] * n for a, b, n in zip(s.ed, s.ed[1:], s.n)])
        m = math.ceil(t * (abs(s.X - gm / gm[-1]) / w).max() / float(KW.get("cfl", 1)))
        h = t / m
        for _ in range(m):
            k1 = s.rhs(U, source)
            k2 = s.rhs(U + h / 2 * k1, source)
            k3 = s.rhs(U + h / 2 * k2, source)
            U = U + h / 6 * (k1 + 2 * k2 + 2 * k3 + s.rhs(U + h * k3, source))
            U[s.inn] = U[s.out]
        return U


class Saved:
    """H on S pieces of the half period h, each on Chebyshev domains in ln X with a power series in ln X at the cone"""

    def __init__(o, path):
        w = iter(open(path).read().split()[2:])
        t = lambda kind=float: kind(next(w))
        two = lambda: t() + t()
        n, o.h, o.S = two(), two(), t(int)
        assert abs(n - 2) < 1e-12, "D = 4 only"
        n0, nn, nf, jn = (t(int) for _ in range(4))
        wn, wf, o.x1, o.xs, k = t(), t(), t(), t(), t(int)
        o.p = []
        for _ in range(o.S):
            j, mm = t(int), t(int)
            u = np.array([two() for _ in range(mm)])
            ed = -o.x1 - np.cumsum([0] + [wn if i < jn else wf for i in range(j)])
            f = np.r_[u[:-k - 1], np.polynomial.polynomial.polyval(-o.x1 / o.xs, u[-k - 1:])]
            doms, at = [(None, math.exp(ed[j]), f[:n0])], n0 - 1
            for i in range(j - 1, -1, -1):
                N = nn if i < jn else nf
                doms.append((ed[i + 1], ed[i], f[at:at + N]))
                at += N - 1
            o.p.append((doms, u[-k - 1:]))

    def __call__(o, j, X):
        doms, series = o.p[j]
        out, l = np.empty(len(X)), np.log(np.maximum(X, 1e-300))
        for a, b, f in doms:
            m = X <= b if a is None else (l > a) & (l <= b)
            if m.any():
                out[m] = bary(X[m] / b * 2 - 1 if a is None else (l[m] - a) / (b - a) * 2 - 1, cheb(len(f))[0], f)
        m = l > -o.x1
        out[m] = np.polynomial.polynomial.polyval(l[m] / o.xs, series)
        return out

    def grids(o, N, ratio=2.0, last=0.5, Nc=None):
        X = np.r_[0, np.geomspace(1e-7, 1, 3000)]
        core = [1 / np.abs(np.gradient(o(j, X), X)).max() for j in range(o.S)]
        return [Grid(0.5 * min(core[j], core[(j + 1) % o.S]), ratio, N, last, Nc or N + 4) for j in range(o.S)]


def close(path):
    o, big = Saved(path), []
    for N in (int(v) for v in KW.get("N", "12,16,20").split(",")):
        t0, miss = time.time(), []
        for j, g in enumerate(o.grids(N)):
            t = (o.h + (1e-3 if MUT == "period" else 0)) / o.S
            end = g.evolve(o(j, g.X)[:, None], t, 1.0001 if MUT == "source" else 1.0)[:, 0]
            miss.append(abs(end - o((j + 1) % o.S, g.X) * (-1 if j == o.S - 1 else 1)).max())
        big.append(np.median(miss))
        print(f"N {N}: largest miss of a piece {max(miss):.1e}, median {np.median(miss):.1e}  ({time.time() - t0:.0f} s)", flush=True)
    return max(miss) < 1e-4 and all(b < a / 3 for a, b in zip(big, big[1:]))


def modes(path):
    import mpmath as mp
    mp.mp.dps = 80
    o, m = Saved(path), int(KW.get("m", 11))
    G = o.grids(int(KW.get("N", 18)), float(KW.get("ratio", 2)), float(KW.get("last", 0.5)), int(KW.get("Nc", 22)))
    V = np.linalg.qr(CHEB.chebvander(2 * G[0].X - 1, m - 1))[0]
    for turn in range(int(KW.get("turns", 4))):
        V0, R, t0 = V.copy(), mp.eye(m), time.time()
        for j, g in enumerate(G):
            V, r = np.linalg.qr(g.at(g.evolve(np.c_[o(j, g.X), V], o.h / o.S)[:, 1:], G[(j + 1) % o.S].X))
            R = mp.matrix(r.tolist()) * R
        B, low = V0.T @ V, ""
        if "split" in KW:  # entries below the diagonal that are this small are set to 0: times the largest multiplier their rounding drowns the slow modes
            low = f"  largest entry below the diagonal set to 0: {max(abs(np.tril(B, -1)[abs(np.tril(B, -1)) < float(KW['split'])]), default=0):.0e}"
            B[(abs(B) < float(KW["split"])) & (np.tril(np.ones((m, m)), -1) > 0)] = 0
        ev = [mp.log(e) for e in mp.eig(mp.matrix(B.tolist()) * R, left=False, right=False)]
        ev = sorted(((float(mp.re(e)) / o.h, float(mp.im(e))) for e in ev), reverse=True)
        name = lambda a: "-" if abs(abs(a) - math.pi) < 1e-3 else "+" if abs(a) < 1e-3 else f"(angle {a:+.2f})"
        print(f"turn {turn + 1}: " + " ".join(f"{r:.4f}{name(a)}" for r, a in ev) + f"  ({time.time() - t0:.0f} s)" + low, flush=True)
    grow = [r for r, _ in ev if r > 0.05]
    return "expect" not in KW or len(grow) == int(KW["expect"]) + 1  # one more: the rate at which rays leave the cone


if __name__ == "__main__":
    do = {"equations": equations, "law": law, "forecasts": forecasts, "static": static, "close": close, "modes": modes}
    if not ARGS or ARGS[0] not in do:
        sys.exit(__doc__)
    np.seterr(all="ignore")
    good = do[ARGS[0]](*ARGS[1:])
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
