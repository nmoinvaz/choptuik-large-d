#!/usr/bin/env python3
"""Checks of the paper on the family of solutions by programs of their own (notes/FAMILY_REFEREE.md, #1326).

    family_referee.py equations [--mutate=epsilon]     Eqs. (5) to (8) of paper/family/main.tex follow from R_ab = 2n d_a phi d_b phi, by the Ricci tensor at n = 2 and 3
    family_referee.py law [--mutate=pole]              the function F of the scaling law from the formulas of App. A, and its step between neighbors against the solved ones
    family_referee.py forecasts [--mutate=harmonic]    Table III from the next-to-leading conditions in the paper's own symbols (notes/FAMILY_REFEREE.md, section 5)
    family_referee.py static [--mutate=mass]           the static scale-invariant solution: its value of d phi/d ln r and the period of its static perturbation in D dimensions
    family_referee.py close SOLUTION.txt [--N=12,16,20] [--mutate=source|period]    a stored solution at D = 4 put into the field equations
    family_referee.py modes SOLUTION.txt [--N=18 --m=11 --turns=4 --expect=3 --split=1e-4]       all growing spherical modes of a stored solution at D = 4
    family_referee.py kernel [--mutate=source]         the arithmetic, the evolution and the linearization of family_referee_kernel against mpmath, numpy and a difference
    family_referee.py solve SOLUTION.txt --out=DIR [--N=32 --Nc=32 --cap=1e-6 --ratio=2 --first=0.5 --last=0.5 --cfl=4 --move=0,... --bump=0 --solution=K
                      --from=END.state.npz --resume --mutate=source --block=N --tau=1e-7]    solve for a period at D = 4, from each moved start in turn
    family_referee.py spectrum SOLUTION.txt [--piece=9 --N=28,40,52] [--mutate=inward]    growth rates of one linearized piece under the two couplings
    family_referee.py table DIR... [--mutate=target]   family_referee_solve.csv from the records of solve, and which periods count (raw I1326-secondsix-win2, I1326-secondfive-win2); a start that took another start's factorization does not

SOLUTION.txt is a file of solver/newmath/flow_period (raw I1326-flow-mm5/sol and I1326-flow-low-mm5/sol). `close` evolves h = d_r(r phi) on outgoing cones
(Christodoulou 1986) in X = r/R, s = -ln R, R the past light cone, from each stored piece to the next, and from the last one to minus the first. It exits 1 unless
the miss falls by 3 at every step of N and ends below 1e-4. `modes` carries perturbations round the half period. A name after a rate: - changes sign after half a
period, as the field does, + does not. The three numbers that are no modes are the rate 0 twice and the rate at which rays leave the cone. Exit 1 on any failure.

With --from the starting state is the end of an earlier solve of the same file, read on that solve's grid (its .json beside it) and carried to this one.

`solve` is Newton on the pieces and the half period h (period 2 h), started from SOLUTION.txt with h moved by --move (relative) and h times --bump times its largest
value added to the field at X = 0.3. The first domain is --first times the stored field's smallest length and each next one --ratio times wider. Two domains
share a point, and it takes the value of the side the rays come from: on strongly redshifted pieces they move outward, v = X - gm/gm(1) > 0, in part of the cone
region, and taking the outer domain's value there (`close`, `modes`) feeds a domain from downwind. It takes from flow_period the equation and that starting state; grid, evolution, linearization and arithmetic are its own.
Kernel: cargo build --release --manifest-path solver/newmath/family_referee_kernel/Cargo.toml. It exits 1 unless the period found is within 1e-9 of solution K's
(K from the file name, or --solution). The residual is in double-double; directions with a singular value below 1e-7 take their column from the linearization in
double-double: the rounding of the float64 Jacobian is larger than the weakest singular values. The drift is the most h moves per unit of residual.
"""
import csv
import json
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
    """Chebyshev domains [0, a], growing ones up to exp(-last), and one that ends on the light cone. `close` and `modes` feed each domain from the next, which takes
    all rays to move inward; `solve` asks their direction at each interface."""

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

    def grids(o, N, ratio=2.0, last=0.5, Nc=None, first=0.5):
        X = np.r_[0, np.geomspace(1e-7, 1, 3000)]
        core = [1 / np.abs(np.gradient(o(j, X), X)).max() for j in range(o.S)]
        return [Grid(first * min(core[j], core[(j + 1) % o.S]), ratio, N, last, Nc or N + 4) for j in range(o.S)]


class Carried(Saved):
    """the end of a solve as the starting state on another grid: its h, and H from its own polynomials. Of the stored file it takes the number of pieces"""

    def __init__(o, path, state):
        o.rec = json.loads(Path(state.removesuffix(".state.npz") + ".json").read_text())
        assert o.rec["file"] == Path(path).name and o.rec["status"] in ("converged", "floor"), "the state is no end of a solve of this file"
        old = Saved(path)
        o.S, o.H, outward = old.S, [], 0
        o.g = old.grids(o.rec["N"], o.rec["ratio"], o.rec["last"], o.rec["Nc"], o.rec["first"])
        with np.load(state) as z:
            o.h = float(z["h"][0] + z["h"][1])
            for j, g in enumerate(o.g):
                # the free points are those of the solve that saved it, which took its directions from the stored state
                gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ old(j, g.X))**2))
                up = (g.X - gm / gm[-1])[g.inn] > 0
                outward += int(up.sum())
                o.H.append(Domains(g, up).lift(z[f"u{j}"].sum(axis=1)))
        assert outward == o.rec["outward"] and [len(h) for h in o.H] == o.rec["points"], "the grid of the state is not rebuilt"

    def __call__(o, j, X):
        return o.g[j].at(o.H[j], X)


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


# solving at D = 4: Newton on the pieces and the half period, with the evolution of family_referee_kernel in double-double

KERNEL = Path(__file__).with_name("family_referee_kernel")
TARGET = {1: 3.445452402227820, 2: 7.696308522514, 3: 11.32497234544, 4: 15.01151905188, 5: 18.6881664279010, 6: 22.3917254830072}


def kernel():
    import ctypes
    if not hasattr(kernel, "lib"):
        name = {"win32": "family_referee_kernel.dll", "darwin": "libfamily_referee_kernel.dylib"}.get(sys.platform, "libfamily_referee_kernel.so")
        path = KERNEL / "target/release" / name
        if not path.exists():
            sys.exit(f"build the kernel first: cargo build --release --manifest-path {KERNEL.relative_to(ROOT).as_posix()}/Cargo.toml")
        kernel.lib = ctypes.CDLL(str(path))
    return kernel.lib


def ptr(a):
    import ctypes
    return a.ctypes.data_as(ctypes.c_void_p)


# double-double arrays: a last axis of two, the value and its correction

def two_sum(a, b):
    s = a + b
    v = s - a
    return s, (a - (s - v)) + (b - v)


def two_prod(a, b):
    p = a * b
    t = 134217729.0 * a
    ah = t - (t - a)
    t = 134217729.0 * b
    bh = t - (t - b)
    al, bl = a - ah, b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def dd_add(a, b):
    s, e = two_sum(a[..., 0], b[..., 0])
    t, f = two_sum(a[..., 1], b[..., 1])
    e = e + t
    v = s + e
    e = e - (v - s) + f
    w = v + e
    return np.stack([w, e - (w - v)], -1)


def dd(x):
    return np.stack([x, np.zeros_like(x)], -1)


def dd_matvec(M, v):
    """M (r, c, 2) times v (c, 2) or (c, k, 2)"""
    out = np.zeros(M.shape[:1] + v.shape[1:])
    up = (slice(None),) + (None,) * (v.ndim - 2)
    for j in range(M.shape[1]):
        a, b = M[:, j, 0][up], M[:, j, 1][up]
        p, e = two_prod(a, v[j, ..., 0])
        e = e + a * v[j, ..., 1] + b * v[j, ..., 0]
        w = p + e
        out = dd_add(out, np.stack([w, e - (w - p)], -1))
    return out


def dd_interp(M, blocks, v):
    """dd_matvec for an interpolation, each row of which reads one domain only"""
    out = np.zeros(M.shape[:1] + v.shape[1:])
    for rows, lo, n in blocks:
        out[rows] = dd_matvec(M[rows, lo:lo + n], v[lo:lo + n])
    return out


def split(values):
    """mpmath numbers to double-double"""
    import mpmath as mp
    out = np.empty((len(values), 2))
    for i, v in enumerate(values):
        hi = float(v)
        out[i] = hi, float(v - mp.mpf(hi))
    return out


def unit(n, cache={}):
    """nodes, d/dx, the integral from the first node and (1 + (x + 1) d/dx)^-1 on n Chebyshev points of [-1, 1], in mpmath"""
    import mpmath as mp
    if n not in cache:
        x = [-mp.cos(mp.pi * i / (n - 1)) for i in range(n)]
        c = [(2 if i in (0, n - 1) else 1) * (-1)**i for i in range(n)]
        D = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                if i != j:
                    D[i, j] = mp.mpf(c[i]) / c[j] / (x[i] - x[j])
            D[i, i] = -sum(D[i, j] for j in range(n) if j != i)
        A = D.copy()
        for j in range(n):
            A[0, j] = 1 if j == 0 else 0
        C = A**-1
        for i in range(n):
            C[i, 0] = 0
        E = mp.eye(n)
        for i in range(n):
            for j in range(n):
                E[i, j] += (x[i] + 1) * D[i, j]
        cache[n] = x, D, C, E**-1
    return cache[n]


class Domains:
    """The operators of a Grid in double-double, and its points without the doubled ones"""

    def __init__(s, g, up=None):
        import mpmath as mp
        mp.mp.dps = 40
        s.g, s.n, s.t = g, np.array(g.n, np.uint32), g.T
        X, der, integ = [], [], []
        for d, n in enumerate(g.n):
            x, D, C, E = unit(n)
            a, w = mp.mpf(g.ed[d]), mp.mpf(g.ed[d + 1]) - mp.mpf(g.ed[d])
            X += [a + w * (v + 1) / 2 for v in x]
            der += [D[i, j] * 2 / w for i in range(n) for j in range(n)]
            integ += [C[i, j] * w / 2 for i in range(n) for j in range(n)]
        E = unit(g.n[0])[3]
        s.mp = X
        s.x, s.der, s.int = split(X), split(der), split(integ)
        s.rx = split([1 / v if v else mp.mpf(0) for v in X])
        s.first = split([E[i, j] for i in range(g.n[0]) for j in range(g.n[0])])
        s.fx = s.x[:, 0]
        # the point that copies and the one it copies: the inner domain's end from the outer one where rays move inward, the reverse where outward (up)
        up = np.zeros(len(g.inn), bool) if up is None else up
        s.inn, s.out = np.where(up, g.out, g.inn), np.where(up, g.inn, g.out)
        mask = np.ones(g.T, bool)
        mask[s.inn] = False
        s.free = np.flatnonzero(mask)

    def lift(s, v):
        out = np.zeros((s.t,) + v.shape[1:])
        out[s.free] = v
        out[s.inn] = out[s.out]
        return out

    def head(s):
        return len(s.n), ptr(s.n), ptr(s.x), ptr(s.rx), ptr(s.der), ptr(s.int), ptr(s.first)

    def interp(s, other):
        """interpolation from this grid to the free points of another, in double-double"""
        import mpmath as mp
        out = np.zeros((len(other.free), s.t, 2))
        for r, i in enumerate(other.free):
            z = other.mp[i]
            d = min(max(np.searchsorted(s.g.ed, float(z), side="right") - 1, 0), len(s.g.n) - 1)
            n, lo = s.g.n[d], s.g.lo[d]
            a, b = mp.mpf(s.g.ed[d]), mp.mpf(s.g.ed[d + 1])
            t, x = (z - a) / (b - a) * 2 - 1, unit(n)[0]
            hit = [k for k in range(n) if abs(t - x[k]) < mp.mpf(10)**-30]
            if hit:
                out[r, lo + hit[0], 0] = 1
                continue
            c = [(-1)**k * (mp.mpf(1) / 2 if k in (0, n - 1) else 1) / (t - x[k]) for k in range(n)]
            tot = sum(c)
            out[r, lo:lo + n] = split([v / tot for v in c])
        return out


def evolve(dom, U, time, steps, source=(1.0, 0.0), clock=0):
    """U: columns by points, f64 (c, t) or double-double (c, t, 2); returns its value a time later. Column clock, given zero, returns the derivative of
    the steps taken with respect to the time"""
    import ctypes
    U = np.array(U, order="C")
    f = kernel().referee_evolve_dd if U.ndim == 3 else kernel().referee_evolve_f64
    t, src = np.array(time, float), np.array(source, float)
    f(*dom.head(), ptr(U), ctypes.c_size_t(len(U)), ptr(t), ctypes.c_size_t(steps), ptr(src), ctypes.c_size_t(clock))
    return U


def rate(dom, U, source=(1.0, 0.0)):
    import ctypes
    U = np.array(U, order="C")
    out, src = np.empty_like(U), np.array(source, float)
    f = kernel().referee_rhs_dd if U.ndim == 3 else kernel().referee_rhs_f64
    f(*dom.head(), ptr(U), ctypes.c_size_t(len(U)), ptr(out), ptr(src))
    return out


def dd_div(a, n):
    q = a[0] / n
    p, e = two_prod(q, float(n))
    return np.array([q, ((a[0] - p) - e + a[1]) / n])


class Shooting:
    def __init__(s, o, N, Nc, ratio, last, first, cfl, source, pool):
        grids = o.grids(N, ratio, last, Nc, first)
        s.o, s.S, s.pool = o, o.S, pool
        # which way rays cross each interface, from the stored state; the evolution takes it from the state it is at
        up = []
        for j, g in enumerate(grids):
            gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ o(j, g.X))**2))
            up.append((g.X - gm / gm[-1])[g.inn] > 0)
        s.outward = int(sum(v.sum() for v in up))
        s.dom = [Domains(g, v) for g, v in zip(grids, up)]
        s.into = [s.dom[j].interp(s.dom[(j + 1) % s.S]) for j in range(s.S)]
        s.blocks = []
        for d, M in zip(s.dom, s.into):
            rows = [(np.flatnonzero(M[:, lo:lo + n, 0].any(axis=1)), lo, n) for lo, n in zip(d.g.lo, d.g.n)]
            s.blocks.append([r for r in rows if len(r[0])])
        s.size = [len(d.free) for d in s.dom]
        s.at = np.cumsum([0] + s.size)
        s.row = np.cumsum([0] + [s.size[(j + 1) % s.S] for j in range(s.S)])
        s.n = int(s.at[-1]) + 1
        s.sign = [1] * (s.S - 1) + [-1]
        s.source = np.array([source, 0.0])
        s.start = [dd(o(j, d.fx)[d.free]) for j, d in enumerate(s.dom)]
        s.steps = []
        for j, d in enumerate(s.dom):
            g, H = d.g, d.lift(s.start[j][:, 0])
            gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
            w = np.concatenate([[(b - a) / 2 / (n - 1)**2] * n for a, b, n in zip(g.ed, g.ed[1:], g.n)])
            s.steps.append(math.ceil(o.h / s.S * (abs(g.X - gm / gm[-1]) / w).max() / cfl))
        d = s.dom[0]
        s.ref = s.start[0][:, 0].copy()
        tan = rate(d, d.lift(s.ref)[None])[0, d.free]
        s.tan = tan / np.linalg.norm(tan)

    def each(s, f, tasks=None):
        """f over the pieces (or the tasks, which start with their piece) in the pool, the costliest first"""
        tasks = list(range(s.S)) if tasks is None else tasks
        cost = lambda t: s.steps[t] * s.dom[t].t**2 if isinstance(t, int) else s.steps[t[0]] * s.dom[t[0]].t**2 * (t[2] - t[1] + 1)
        order = sorted(range(len(tasks)), key=lambda i: -cost(tasks[i]))
        out = dict(zip(order, s.pool.map(f, [tasks[i] for i in order])))
        return [out[i] for i in range(len(tasks))]

    def field(s, j, u):
        d = s.dom[j]
        return np.stack([d.lift(u[:, 0]), d.lift(u[:, 1])], -1)

    def residual(s, u, h, exact=True):
        """E of every piece, Phi(H_j) - H_(j+1) (with the sign), and the phase condition; also the ends"""
        def piece(j):
            k = (j + 1) % s.S
            t = dd_div(h, s.S)
            if exact:
                end = evolve(s.dom[j], s.field(j, u[j])[None], t, s.steps[j], s.source)[0]
            else:
                end = dd(evolve(s.dom[j], s.dom[j].lift(u[j][:, 0])[None], t, s.steps[j], s.source)[0])
            return end, dd_add(dd_interp(s.into[j], s.blocks[j], end), -s.sign[j] * u[k])
        out = s.each(piece)
        off = dd_add(u[0], -dd(s.ref))
        phase = math.fsum(np.concatenate([*two_prod(s.tan, off[:, 0]), s.tan * off[:, 1]]))
        E = np.concatenate([e[:, 0] for _, e in out] + [[phase]])
        return E, [end for end, _ in out]

    def jacobian(s, u, h):
        J = np.zeros((s.n, s.n), order="F")

        def columns(task):
            j, c0, c1 = task
            d, k = s.dom[j], (j + 1) % s.S
            one = np.zeros((s.size[j], c1 - c0))
            one[c0:c1] = np.eye(c1 - c0)
            U = np.vstack([d.lift(u[j][:, 0]), d.lift(one).T] + [np.zeros(d.t)] * (c0 == 0))
            end = evolve(d, U, dd_div(h, s.S), s.steps[j], s.source, len(U) - 1 if c0 == 0 else 0)
            M = s.into[j][..., 0]
            r = slice(s.row[j], s.row[j + 1])
            J[r, s.at[j] + c0:s.at[j] + c1] = M @ end[1:1 + c1 - c0].T
            if c0 == 0:
                J[r, s.at[k]:s.at[k + 1]] -= s.sign[j] * np.eye(s.size[k])
                J[r, -1] = M @ end[-1] / s.S
        s.each(columns, [(j, c, min(c + 48, s.size[j])) for j in range(s.S) for c in range(0, s.size[j], 48)])
        J[-1, :s.at[1]] = s.tan
        return J

    def along(s, u, h, V):
        """J V in double-double, for the columns of V"""
        k = V.shape[1]
        Z = np.zeros((s.n, k, 2))

        def piece(j):
            d, nxt = s.dom[j], (j + 1) % s.S
            U = np.zeros((k + 2, d.t, 2))
            U[0] = s.field(j, u[j])
            U[1:k + 1] = dd(d.lift(V[s.at[j]:s.at[j + 1]]).T)
            end = evolve(d, U, dd_div(h, s.S), s.steps[j], s.source, k + 1)
            dt = dd_interp(s.into[j], s.blocks[j], end[-1])
            r = slice(s.row[j], s.row[j + 1])
            col = dd_interp(s.into[j], s.blocks[j], end[1:k + 1].transpose(1, 0, 2))
            col = dd_add(col, -s.sign[j] * dd(V[s.at[nxt]:s.at[nxt + 1]]))
            p, e = two_prod(dt[:, 0, None], V[-1] / s.S)
            Z[r] = dd_add(col, np.stack([p, e + dt[:, 1, None] * V[-1] / s.S], -1))
        s.each(piece)
        Z[-1, :, 0] = s.tan @ V[:s.at[1]]
        return Z[..., 0]


def weak(J, lu, tau, k=16):
    """right singular vectors of J with singular values below tau, by inverse iteration, and the smallest values found. The block
    doubles while all of it is below tau."""
    from scipy.linalg import lu_solve
    while True:
        V = np.linalg.qr(np.random.default_rng(1).standard_normal((len(J), k)))[0]
        for _ in range(4):
            V = np.linalg.qr(lu_solve(lu, lu_solve(lu, V, trans=1)))[0]
        _, sv, wt = np.linalg.svd(J @ V, full_matrices=False)
        order = np.argsort(sv)
        V, sv = V @ wt.T[:, order], sv[order]
        low = int((sv < tau).sum())
        if low < k or k >= 64:
            return V[:, :low], sv
        k *= 2


def peak_gb():
    """the largest memory this process has held"""
    if sys.platform != "win32":
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**30 if sys.platform == "darwin" else 2**20)
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [(n, ctypes.c_size_t) for n in ("peak", "now", "a", "b", "c", "d", "e", "f")]
    c = Counters()
    c.cb = ctypes.sizeof(c)
    me = ctypes.windll.kernel32.GetCurrentProcess
    me.restype = wintypes.HANDLE
    ctypes.windll.psapi.GetProcessMemoryInfo(wintypes.HANDLE(me()), ctypes.byref(c), c.cb)
    return c.peak / 2**30


class Factors:
    """the Jacobian with the columns of its weak directions from the double-double linearization, factored, and the drift"""

    def __init__(s, P, u, h, tau, k):
        from scipy.linalg import lu_factor, lu_solve
        J = P.jacobian(u, h)
        s.V, sv = weak(J, lu_factor(J), tau, k)
        s.smallest = [float(v) for v in sv[:8]]
        if s.V.shape[1]:
            Q, s.R = np.linalg.qr(P.along(u, h, s.V))
            s.parts = np.linalg.svd(s.R)
            J += (Q - J @ s.V) @ s.V.T
        s.lu = lu_factor(J, overwrite_a=True)
        # the drift: the most h moves per unit of residual, the row of the inverse Jacobian for h
        row = np.zeros(P.n)
        row[-1] = 1
        if s.V.shape[1]:
            c = s.V.T @ row
            row = row - s.V @ c + s.V @ np.linalg.solve(s.R.T, c)
        s.drift = float(abs(lu_solve(s.lu, row, trans=1)).sum())

    def newton(s, E, cap=np.inf, mu=None):
        """the step and its damping mu: Tikhonov's, on the part along the weak directions alone, which leaves the root where it is. Without mu, the least
        that holds that part to cap in the fields, 0 if the whole step does"""
        from scipy.linalg import lu_solve
        y = lu_solve(s.lu, -E)
        if not s.V.shape[1]:
            return y, 0.0
        c = s.V.T @ y
        U, sv, Wt = s.parts
        d = U.T @ c

        def along(mu):
            return s.V @ (Wt.T @ (sv * d / (sv**2 + mu**2)))
        if mu is None:
            mu = 0.0
            if abs(along(0.0)).max() > cap:
                lo, mu = sv[-1] * 1e-3, sv[0] * 1e6
                for _ in range(60):
                    mid = math.sqrt(lo * mu)
                    lo, mu = (mid, mu) if abs(along(mid)).max() > cap else (lo, mid)
        return y - s.V @ c + along(mu), mu


def newton_run(P, u, h, rec, tau, save):
    """Newton from u, h. A step is held to a trust radius along the weak directions, then the strong directions
    are solved again, which brings the state back to the floor of the weak valley. Fills rec"""
    def move(u, h, step):
        return [dd_add(u[j], dd(step[P.at[j]:P.at[j + 1]])) for j in range(P.S)], dd_add(h, np.array([step[-1], 0.0]))
    t0 = time.time() - rec.get("seconds", 0)
    E, ends = P.residual(u, h)
    F, fresh, cap = None, True, float(KW.get("cap", 1e-6))
    for it in range(len(rec["history"]), int(KW.get("its", 60))):
        t1 = time.time()
        norm = abs(E).max()
        if fresh:
            # a resumed run starts from the last count, as an unbroken one does: a smaller block can miss a direction near tau
            last = F.V.shape[1] if F else rec["history"][-1]["weak"] if rec["history"] else 14
            F = Factors(P, u, h, tau, max(int(KW.get("block", 16)), last + 2))
            cap = max(cap, float(KW.get("cap", 1e-6)))
        while True:
            step, mu = F.newton(E, cap)
            full = F.newton(E, mu=0.0)[0]
            size = np.linalg.norm(full)
            trial, ht = move(u, h, step)
            Et, endt = P.residual(trial, ht)
            back, before, parts = 0, np.inf, []
            while F.V.shape[1] and back < 16 and np.isfinite(Et).all():
                strong = F.newton(Et, mu=1e30)[0]
                part = np.linalg.norm(strong)
                parts.append(float(part))
                # what is left of the strong part counts through its square over the weakest singular value, so it goes to the floor
                if not part < 0.9 * before or part < 1e-13:
                    break
                trial, ht = move(trial, ht, strong)
                Et, endt = P.residual(trial, ht)
                back, before = back + 1, part
            new = abs(Et).max()
            # the natural test: the next whole step with the same matrix has to be shorter
            ratio_ = np.linalg.norm(F.newton(Et, mu=0.0)[0]) / size if np.isfinite(new) else np.inf
            # on a kept matrix the next step has to halve. On a fresh one it has to shrink; far from the root, what is left of the strong part can swamp that
            # test, and a residual cut a hundredfold is taken too
            good = ratio_ < 1 or new < 1e-19 or new < 1e-2 * norm if fresh else ratio_ < 0.5
            if good or not fresh or cap < 1e-7:
                break
            cap = min(cap, abs(step).max()) / 4
        if not good and not fresh:
            fresh = True
            continue
        u, h, E, ends = trial, ht, Et, endt
        left, held = float(F.newton(E)[0][-1]), mu > 0
        # the gain against the linear model's
        gain = (1 - ratio_) / max(1 - np.linalg.norm(full - step) / size, 1e-12) if good and size else 0.0
        if gain > 0.4:
            cap = max(cap, abs(step).max()) * 4
        elif fresh and gain < 0.1 and ratio_ < 1:
            cap = min(cap, abs(step).max()) / 2
        entry = {"residual": float(norm), "next": float(new), "step": float(abs(step).max()), "held": bool(held), "damping": float(mu), "cap": float(cap), "correctors": back, "parts": parts, "dh": float(step[-1]), "contraction": float(ratio_),
                 "h": [float(h[0]), float(h[1])], "weak": int(F.V.shape[1]), "jacobian": bool(fresh), "drift": F.drift, "seconds": round(time.time() - t1, 1)}
        rec["history"].append(entry)
        print(f"  it {it} residual {norm:.2e} -> {new:.2e} step {entry['step']:.1e}{' held' if held else ''} corrected {back}x next/this {ratio_:.1e} dh {entry['dh']:+.2e} period {2 * h[0]:.13f} "
              f"drift {F.drift:.1e} weak {F.V.shape[1]} smallest {F.smallest[0]:.1e}{' J' if fresh else ''} {entry['seconds']:.0f} s", flush=True)
        done = not held and ratio_ < 0.3 and abs(left) < 1e-11 and F.drift * new < 1e-10
        # a small residual alone is no floor: at a drift of 1e16 the next step can still move h by far more than the period allows
        stuck = not held and new < 1e-18 and ratio_ > 0.5 and abs(left) < 1e-11
        fresh = not ratio_ < 0.3
        rec.update(period=repr(float(2 * h[0])), period_low=float(2 * h[1]), residual=float(new), left_dh=left, drift=F.drift, smallest=F.smallest,
                   seconds=round(time.time() - t0), peak_gb=round(peak_gb(), 2), status="converged" if done else "floor" if stuck else "running")
        save(u, h)
        if done or stuck or not np.isfinite(new) or not good:
            break
    if rec["status"] == "running":
        rec["status"] = "failed"


def solve(path):
    from concurrent.futures import ThreadPoolExecutor
    start = KW.get("from")
    o = Carried(path, start) if start else Saved(path)
    N = int(KW.get("N", 32))
    Nc = int(KW.get("Nc", 32))
    ratio, last, first, cfl = float(KW.get("ratio", 2)), float(KW.get("last", 0.5)), float(KW.get("first", 0.5)), float(KW.get("cfl", 4))
    bump, tau = float(KW.get("bump", 0)), float(KW.get("tau", 1e-7))
    source = 1.0001 if MUT == "source" else 1.0
    t0 = time.time()
    out = Path(KW["out"])
    out.mkdir(parents=True, exist_ok=True)
    good = True
    with ThreadPoolExecutor(int(KW.get("procs", 8))) as pool:
        P = Shooting(o, N, Nc, ratio, last, first, cfl, source, pool)
        print(f"{Path(path).stem} N {N}: S {P.S} h {o.h:.13f} unknowns {P.n} points {min(d.t for d in P.dom)}..{max(d.t for d in P.dom)} steps {min(P.steps)}..{max(P.steps)}, "
              f"rays outward at {P.outward} interfaces ({time.time() - t0:.0f} s to set up)", flush=True)
        for move in (float(v) for v in KW.get("move", "0").split(",")):
            tag = (f"{Path(path).stem}_N{N}c{Nc}_m{move:g}_b{bump:g}" + (f"_from{o.rec['N']}c{o.rec['Nc']}m{o.rec['move']:g}" if start else "")
                   + (f"_{MUT}" if MUT else "") + KW.get("tag", ""))
            u = [v.copy() for v in P.start]
            if bump:
                for j, d in enumerate(P.dom):
                    u[j][:, 0] += bump * abs(u[j][:, 0]).max() * np.exp(-((d.fx[d.free] - .3) / .08)**2)
            h = dd_add(np.array([o.h, 0.0]), np.array([o.h * move, 0.0]))
            record, state = out / f"{tag}.json", out / f"{tag}.state.npz"
            rec = {"file": Path(path).name, "S": P.S, "unknowns": P.n, "points": [d.t for d in P.dom], "steps": P.steps, "outward": P.outward, "N": N,
                   "Nc": Nc, "ratio": ratio, "last": last, "first": first, "cfl": cfl, "move": move, "bump": bump, "mutate": MUT, "h_file": repr(o.h),
                   "cap": float(KW.get("cap", 1e-6)), "history": [], "status": "running"}
            if start:
                state_of = Path(start)
                rec.update(guess=f"{state_of.parent.name}/{state_of.name.removesuffix('.state.npz')}", from_move=o.rec["move"])
            if "resume" in KW and state.exists():
                rec = json.loads(record.read_text())
                with np.load(state) as z:
                    u, h = [z[f"u{j}"] for j in range(P.S)], z["h"]
                rec["status"] = "running"
                print(f"{tag}: resumed after {len(rec['history'])} steps", flush=True)
            else:
                print(f"{tag}:", flush=True)

            def save(u, h):
                np.savez(state, h=h, **{f"u{j}": v for j, v in enumerate(u)})
                record.write_text(json.dumps(rec, indent=1))
            newton_run(P, u, h, rec, tau, save)
            period = float(rec.get("period", "nan"))
            near = min(TARGET, key=lambda k: abs(TARGET[k] - period))
            want = int(KW.get("solution", near))
            rec["asked"] = int(KW.get("solution", int(Path(path).name[1])))
            record.write_text(json.dumps(rec, indent=1))
            this = rec["status"] in ("converged", "floor") and abs(period - TARGET[want]) < 1e-9
            print(f"  drift {rec['drift']:.1e} in h per unit of residual; times the last residual {rec['residual']:.1e}: {rec['drift'] * rec['residual']:.1e}; "
                  f"the next step would move h by {rec['left_dh']:.1e}; {rec['peak_gb']} GB at most")
            print(f"{rec['status']}: period {period:.13f}; nearest stored solution {near} ({TARGET[near]:.13f}), {period - TARGET[near]:+.2e}"
                  + ("" if near == want else f"; asked for solution {want}: this is not it") + f"  ({rec['seconds']} s)", flush=True)
            good &= this
    return good


def table(*runs):
    """family_referee_solve.csv from the records of solve. A solution counts if its period is met on two grids from both moved starts, or on one grid from both
    moved starts and on a finer one from their two ends. A run is counted at its floor, or settled: the period still wandering, within 5e-10"""
    recs = [{**json.loads(f.read_text()), "run": f"{f.parent.name}/{f.stem}"} for d in runs for f in sorted(Path(d).glob("*.json"))]
    rows = []
    for r in recs:
        k = int(r["file"][1])
        target = TARGET[k] + (2e-9 if MUT == "target" else 0)
        control = "source" if r["mutate"] == "source" else "H moved" if r["bump"] else "neighbor" if r.get("asked", k) != k else ""
        # a run that never reached its floor is settled if its last five free steps left the period within 5e-10 and the next would move h by under 5e-11
        last = [2 * e["h"][0] for e in r["history"] if not e["held"]][-5:]
        spread = max(last) - min(last) if len(last) == 5 else math.inf
        status = "stopped" if r["status"] == "running" else r["status"]
        if status not in ("converged", "floor") and spread < 5e-10 and abs(r["left_dh"]) < 5e-11:
            status = "settled"
        rows.append({"run": r["run"], "solution": k, "asked": r.get("asked", k), "start": r["file"], "guess": r.get("guess", "stored"), "from_move": r.get("from_move", ""), "N": r["N"], "Nc": r["Nc"], "ratio": r["ratio"], "first": r["first"], "last": r["last"], "cfl": r["cfl"],
                     "h_moved": r["move"], "H_moved": r["bump"], "control": control, "status": status, "spread": f"{spread:.1e}", "shared_factors": int(r.get("shared_factors", False)), "unknowns": r["unknowns"], "outward_interfaces": r["outward"], "iterations": len(r["history"]),
                     "next_dh": f"{r['left_dh']:.1e}", "period": r["period"], "miss": f"{float(r['period']) - target:+.2e}", "residual": f"{r['residual']:.1e}", "drift": f"{r['drift']:.1e}",
                     "smallest_singular_value": f"{r['smallest'][0]:.1e}", "weak": r["history"][-1]["weak"], "seconds": r["seconds"], "peak_gb": r["peak_gb"]})
    rows.sort(key=lambda r: (r["solution"], r["control"], r["N"], r["last"], r["Nc"], r["cfl"], r["h_moved"], r["H_moved"]))
    path = Path(__file__).with_name("family_referee_solve.csv")
    if not MUT:
        with open(path, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{path.name}: {len(rows)} runs")
    good = True
    counted = [r for r in rows if not r["control"] and r["status"] in ("converged", "floor", "settled") and not r["shared_factors"] and abs(float(r["next_dh"])) < 5e-11]
    for k in sorted({r["solution"] for r in rows}):
        # grid: {side of the start: run}; a side is the sign of the move, its own or that of the run its guess ended
        direct, carried = {}, {}
        for r in counted:
            if r["solution"] == k:
                grid = (r["N"], r["Nc"], r["ratio"], r["first"], r["last"], r["cfl"])
                if r["guess"] == "stored" and r["h_moved"]:
                    direct.setdefault(grid, {})[r["h_moved"] > 0] = r
                elif r["guess"] != "stored" and not r["h_moved"]:
                    carried.setdefault(grid, {})[r["from_move"] > 0] = r

        def met(m):
            return len(m) == 2 and max(abs(float(r["miss"])) for r in m.values()) < 1e-9

        def agree(m):
            return len(m) == 2 and abs(float(m[True]["period"]) - float(m[False]["period"])) < 1e-9
        both = [g for g, m in direct.items() if met(m)]
        on = []
        for grid, m in carried.items():
            sources = {side: next((q for q in counted if q["run"] == r["guess"] and q["guess"] == "stored"), None) for side, r in m.items()}
            if met(m) and agree(m) and all(sources.values()) and agree(sources):
                of = sources[True]
                if (of["N"], of["Nc"]) != grid[:2]:
                    on.append(f"grid ({grid[0]}, {grid[1]}) meets it from both ends of grid ({of['N']}, {of['Nc']})'s moved starts")
        counts = len(both) >= 2 or bool(on)
        print(f"solution {k}: {len(both)} grids meet the period within 1e-9 from both moved starts" + "".join(f"; {v}" for v in on)
              + ("" if counts else ": does not count"))
        good &= counts
    return good


def spectrum(path):
    """the largest growth rate of the right-hand side linearized at one stored piece, at each N, with each shared point taken from the outer domain (as `close` does) and
    from upwind (as `solve` does): it passes if the first rises with N and the second stays. --mutate=inward takes the outer domain in both"""
    o, j = Saved(path), int(KW.get("piece", 9))
    top = {"outer": [], "upwind": []}
    for N in (int(v) for v in KW.get("N", "28,40,52").split(",")):
        g = o.grids(N, 2.0, 0.5, 32)[j]
        H = o(j, g.X)
        gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
        v = g.X - gm / gm[-1]
        for name in top:
            d = Domains(g, None if name == "outer" or MUT == "inward" else v[g.inn] > 0)
            U = np.vstack([d.lift(H[d.free]), d.lift(np.eye(len(d.free))).T])
            if name == "outer" or MUT == "inward":
                A = g.rhs(U.T)[:, 1:][d.free]
            else:
                A = rate(d, U)[1:][:, d.free].T
            ev = np.linalg.eigvals(A).real
            top[name].append(float(ev.max()))
            print(f"{Path(path).stem} piece {j} N {N}, shared points from {name}: unknowns {len(d.free)}, rays outward up to {v.max():.4f}, largest rate {ev.max():.2f}, "
                  f"rates above 3: {(ev > 3).sum()}", flush=True)
    return all(b > 1.2 * a > 0 for a, b in zip(top["outer"], top["outer"][1:])) and max(top["upwind"]) < 1.05 * min(top["upwind"])


def kerneltest():
    """the kernel's arithmetic against mpmath, and its evolution and linearization against the numpy ones and a difference quotient"""
    import mpmath as mp
    mp.mp.dps = 50
    rng = np.random.default_rng(3)
    a = np.stack([rng.uniform(-3, 8, 200), rng.uniform(-1, 1, 200) * 1e-17], -1)
    b = np.stack([rng.uniform(0.1, 9, 200), rng.uniform(-1, 1, 200) * 1e-17], -1)
    val = lambda v: mp.mpf(float(v[0])) + mp.mpf(float(v[1]))
    good = True
    for kind, name, true in ((0, "exp", lambda i: mp.exp(val(a[i]))), (1, "a * b", lambda i: val(a[i]) * val(b[i])), (2, "a + b", lambda i: val(a[i]) + val(b[i])), (3, "1 / b", lambda i: 1 / val(b[i]))):
        out = np.empty_like(a)
        x = b if kind == 3 else a
        kernel().referee_op(kind, len(a), ptr(x), ptr(b), ptr(out))
        err = max(float(abs(val(out[i]) / true(i) - 1)) for i in range(len(a)))
        print(f"double-double {name}: largest relative error {err:.1e}")
        good &= err < 2e-30
    # one smooth field on one grid: kernel against numpy at the same steps, double-double against f64, tangent against a difference
    g = Grid(0.02, 2.0, 16, 0.5, 20)
    d = Domains(g)
    H = np.exp(-g.X**2) * np.cos(3 * g.X) * 0.3
    H = d.lift(H[d.free])
    steps, t = 400, 0.2
    U = H[:, None].copy()
    for _ in range(steps):
        dt = t / steps
        k1 = g.rhs(U)
        k2 = g.rhs(U + dt / 2 * k1)
        k3 = g.rhs(U + dt / 2 * k2)
        U = U + dt / 6 * (k1 + 2 * k2 + 2 * k3 + g.rhs(U + dt * k3))
        U[g.inn] = U[g.out]
    v = d.lift(np.cos(2 * g.X[d.free]) * 1e0)
    src = (1.0001, 0.0) if MUT == "source" else (1.0, 0.0)
    plain = evolve(d, np.vstack([H, v]), (t, 0.0), steps, src)
    exact = evolve(d, np.stack([dd(H), dd(v)]), (t, 0.0), steps, src)
    e = 1e-18
    shifted = evolve(d, np.stack([dd_add(dd(H), dd(e * v))]), (t, 0.0), steps, src)
    quotient = dd_add(shifted[0], -exact[0])[:, 0] / e
    # seven perturbations fill two lane groups: each column against its own run
    many = np.stack([d.lift(np.cos(k * g.X[d.free])) for k in range(1, 8)])
    lanes = 0.0
    for form in (lambda a: a, dd):
        V = form(np.vstack([H, many]))
        together = evolve(d, V, (t, 0.0), steps, src)
        lanes = max(lanes, max(abs(evolve(d, V[[0, c]], (t, 0.0), steps, src)[1] - together[c]).max() for c in range(1, 8)))
    # a strong field, on which rays move outward at some interfaces: the linearization with the copies going both ways
    g = Grid(0.02, 2.0, 24, 0.5, 24)
    H = 1.9 * np.exp(-g.X**2) * np.cos(3 * g.X)
    gm = g.B @ np.exp(2 * g.C @ (g.X * (g.DB @ H)**2))
    up = (g.X - gm / gm[-1])[g.inn] > 0
    d = Domains(g, up=up)
    H = d.lift(H[d.free])
    v = d.lift(np.cos(2 * d.fx[d.free]))
    both = evolve(d, np.stack([dd(H), dd(v)]), (t, 0.0), steps, src)
    moved = evolve(d, np.stack([dd_add(dd(H), dd(e * v))]), (t, 0.0), steps, src)
    strong = abs(dd_add(moved[0], -both[0])[:, 0] / e - both[1][:, 0]).max()
    print(f"strong field: rays outward at {up.sum()} of {len(up)} interfaces")
    good &= bool(up.any())
    # the derivative with respect to the time of the steps themselves, which differs from the rate at the end by their error
    d2 = Domains(g, up=up)
    few = 150
    got = evolve(d2, np.stack([dd(H), 0 * dd(H)]), (t, 0.0), few, src, 1)
    later = evolve(d2, np.stack([dd(H)]), (t, 1e-15), few, src)
    now = evolve(d2, np.stack([dd(H)]), (t, 0.0), few, src)
    clocked = abs(dd_add(later[0], -now[0])[:, 0] / 1e-15 - got[1][:, 0]).max()
    rates = abs(rate(d2, now, src)[0][:, 0] - got[1][:, 0]).max()
    print(f"the rate at the end differs from the steps' derivative by {rates:.1e}")
    for name, x, limit in (("f64 kernel against numpy", abs(plain[0] - U[:, 0]).max(), 1e-11), ("double-double against f64", abs(exact[0][:, 0] - plain[0]).max(), 1e-11),
                           ("f64 tangent against double-double", abs(plain[1] - exact[1][:, 0]).max(), 1e-10), ("tangent against a difference of double-double runs", abs(quotient - exact[1][:, 0]).max(), 1e-10),
                           ("seven tangents in lanes against one at a time", lanes, 1e-14), ("tangent against a difference, rays both ways", strong, 1e-9), ("time derivative against a difference", clocked, 1e-9)):
        print(f"{name}: {x:.1e} (at most {limit:.0e})")
        good &= x < limit
    return good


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
    do = {"equations": equations, "law": law, "forecasts": forecasts, "static": static, "close": close, "modes": modes, "kernel": kerneltest, "solve": solve, "table": table, "spectrum": spectrum}
    if not ARGS or ARGS[0] not in do:
        sys.exit(__doc__)
    np.seterr(all="ignore")
    good = do[ARGS[0]](*ARGS[1:])
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
