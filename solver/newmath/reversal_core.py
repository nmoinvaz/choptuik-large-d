#!/usr/bin/env python3
"""The core of the echoing solutions against the regular self-similar solution (notes/REVERSAL_CORE.md, #1326).

q_u = sqrt2 r phi_u / r_u and q_v = sqrt2 r phi_v / r_v along the two null directions, y = (n-1)(P-1), P = 1/(1 - 2m/r^(n-1)),
F = sqrt2 dphi/dln T at the center, T the proper time left there, z = T_v / T_u for the ray that leaves the center at T_u and
returns at T_v. A self-similar solution has F = k constant.

Run from the repository's root as `python3 solver/newmath/reversal_core.py CMD`. Each CMD exits 1 when a bar is missed, and each
--mutate= must exit 1.

  exact   [--mutate=sqrtn|sign]          sympy: field equations -> the two ODEs, their first integral, the static point, uniform collapse
  ends    [--mutate=sign]                where the regular self-similar solution with rate k ends
  planted [--mutate=frozen]              planted static, steady and drifting cores through the classifier that `core` uses
  rate    DIR [--mutate=sqrtn|period|level]  F over one half echo of each state
  core    DIR [--mutate=rate]            the states' fields near the center against the self-similar solution with rate F(T)
  turns   DIR [--mutate=period|angle]    light's turns per half echo along fixed xi: solved states against the self-similar core
  sides   [--mutate=swap]                F of successive solutions before and after a reversal, from the rows of `rate`
  clock   DIR [--mutate=poly]            v, the center's clock on the light cone's plane, from `levels` against two readings
                                         that share nothing with it: solution_harmonics.csv at D 4, flow states elsewhere
  plot    [--check]                      reversal_core.svg from reversal_core.csv

`ends`, `rate`, `core`, `turns` and `sides` write their own rows of reversal_core.csv and keep the others. DIR holds the raw folders:
  git -C ../choptuik-large-d-raw2 archive 704dd028 I1326-quiet-mm5 I1326-low4-mm5 I1326-s4low-win2 I1326-low5-mm5 | tar -x -C DIR
  git -C ../choptuik-large-d-raw archive c88f06e8e I1326-lowd-mm5 | tar -x -C DIR
`clock` also needs the flow states of CLOCKS and the program solver/newmath/flow_period (its path in FLOW_PERIOD_BIN):
  git -C ../choptuik-large-d-raw2 archive 9136100a I1326-five_max-dh370/sol/s4_3.5_G2.txt | tar -x -C DIR
  git -C ../choptuik-large-d-raw2 archive d2ec0fb7 I1326-flow-mm5/sol/s4_4.5_G2.txt I1326-flow-mm5/sol/s4_5_G2.txt | tar -x -C DIR
  git -C ../choptuik-large-d-raw3 archive 7719c34 I1326-timing-rpi5/sol/s3_3.5_G1.txt I1326-timing-rpi5/sol/s3_5_G1.txt | tar -x -C DIR
Float64; no np.longdouble. Needs numpy, scipy, mpmath, gmpy2 and
multidouble (the state readers) and sympy.
"""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV = os.path.join(HERE, "reversal_core.csv")
SVG = os.path.join(HERE, "reversal_core.svg")
CHAIN = os.path.join(HERE, "reversal_chain.csv")
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")

STATES = {
    (1, 4.0): "I1326-quiet-mm5/s1_D4_M48.rts",
    (2, 4.0): "I1326-quiet-mm5/s2_D4_M96.rts",
    (3, 4.0): "I1326-quiet-mm5/s3_D4_M128.rts",
    (4, 4.0): "I1326-quiet-mm5/s4_D4_M192.rts",
    (3, 3.5): "I1326-lowd-mm5/rt/rtwalk/M192_oldnodes/3.5.rts",
    (4, 3.5): "I1326-s4low-win2/walk/nodes160/3.5.rts",
    (3, 5.0): "I1326-lowd-mm5/rt/rtwalk/s3/M96/5.rts",
    (4, 5.0): "I1326-low4-mm5/s4walk/M128/5.rts",
    (3, 6.0): "I1326-lowd-mm5/rt/rtwalk/s3/M96/6.rts",
    (4, 6.0): "I1326-low4-mm5/s4walk/M128/6.rts",
    (5, 6.0): "I1326-low5-mm5/two128/6.a.rts",
}
TURN_STATES = {
    (4, 3.4): "I1326-s4low-win2/walk/nodes160/3.4.rts",
    (4, 3.6): "I1326-s4low-win2/walk/nodes160/3.6.rts",
    (4, 4.6): "I1326-low4-mm5/s4walk/M128/4.6.rts",
}
# (solution, D) and the flow state read for it; None: solution_harmonics.csv
CLOCKS = {
    (3, 4.0): None,
    (4, 4.0): None,
    (3, 3.5): "I1326-timing-rpi5/sol/s3_3.5_G1.txt",
    (4, 3.5): "I1326-five_max-dh370/sol/s4_3.5_G2.txt",
    (4, 4.5): "I1326-flow-mm5/sol/s4_4.5_G2.txt",
    (3, 5.0): "I1326-timing-rpi5/sol/s3_5_G1.txt",
    (4, 5.0): "I1326-flow-mm5/sol/s4_5_G2.txt",
}
SAME = 3e-3  # largest difference of two readings of v
DEPTHS = np.arange(0.04, 0.501, 0.02)  # xi of the points near the center
WINDOW = (0.3, 0.8)  # part of a half echo, counted in ln T from the flip, that is called mid-rest
STILL = 8e-3  # rms in q below which the planted cores count as unchanged
EVEN = 1.3  # largest ratio allowed between miss x (half echo) of the solutions at one D


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


def save(table, rows):
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] != table] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, ["table", "D", "solution", "at", "name", "value"], lineterminator="\n")
        w.writeheader()
        new = [dict(zip(w.fieldnames, (table,) + r)) for r in rows]
        w.writerows(sorted(old + new, key=lambda r: ("ends", "rate", "core", "profile", "turns", "sides").index(r["table"])))


def rows_of(table):
    return [r for r in csv.DictReader(open(CSV)) if r["table"] == table]


# the regular self-similar solution

def orbit(n, k, lmax=60.0, hmax=0.02, sign=1.0):
    """Columns -ln z, ln(r/T_u), q_u, q_v from the regular center, for a rate k > 0."""
    def f(q1, q2):
        y = k * (q1 + q2) - q1 * q2
        b = (k - q1) / (q2 - q1)
        c = y + n / 2 - 1
        return b * (sign * n / 2 * q2 + c * q1), -(1 - b) * (n / 2 * q1 + c * q2), -b

    x = 1e-5
    q1, q2, s, l = k * x, -k * x, math.log(x), 2 * x
    out = [(l, s, q1, q2)]
    while l < lmax:
        h = min(hmax, 0.02 * l)
        a = f(q1, q2)
        b = f(q1 + h / 2 * a[0], q2 + h / 2 * a[1])
        c = f(q1 + h / 2 * b[0], q2 + h / 2 * b[1])
        d = f(q1 + h * c[0], q2 + h * c[1])
        q1, q2, s = (v + h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i]) for i, v in enumerate((q1, q2, s)))
        l += h
        out.append((l, s, q1, q2))
        if not (abs(q1) < 50 and abs(q2) < 50):
            break
    return np.array(out).T


CACHE = {}


def member(n, k):
    key = n, max(1, round(k / 0.002))
    if key not in CACHE:
        CACHE[key] = orbit(n, key[1] * 0.002)
    return CACHE[key]


def at(n, rate, z):
    """q_u, q_v and ln(r/T_u) of the self-similar solution with this rate, sign included, at each z."""
    z = np.atleast_1d(z)
    rate = np.broadcast_to(np.atleast_1d(rate), z.shape)
    out = np.empty((3, z.size))
    for i, (k, zi) in enumerate(zip(rate, z)):
        l, s, q1, q2 = member(n, abs(k))
        x = -math.log(zi)
        out[:, i] = (np.sign(k) * np.interp(x, l, q1), np.sign(k) * np.interp(x, l, q2), np.interp(x, l, s))
    return out


# exact

def exact():
    import sympy as sp
    ok = True
    u, v = sp.symbols("u v")
    f = sp.Function("f")(u, v)
    r = sp.Function("r")(u, v)
    p = sp.Function("p")(u, v)
    for n in (2, 3):
        angles = sp.symbols(f"a0:{n}")
        x = (u, v) + angles
        g = sp.zeros(n + 2)
        g[0, 1] = g[1, 0] = -f / 2
        w = r**2
        for i, a in enumerate(angles):
            g[i + 2, i + 2] = w
            w = w * sp.sin(a)**2
        gi = g.inv()
        N = range(n + 2)
        G = [[[sum(gi[a, d] * (g[d, b].diff(x[c]) + g[d, c].diff(x[b]) - g[b, c].diff(x[d])) for d in N) / 2 for c in N] for b in N] for a in N]

        def ricci(b, c):
            return sum(G[a][b][c].diff(x[a]) - G[a][b][a].diff(x[c]) + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in N) for a in N)

        E = {
            "angle": sp.simplify(ricci(2, 2) - (n - 1 + 4 / f * (r * r.diff(u, v) + (n - 1) * r.diff(u) * r.diff(v)))),
            "vv": sp.simplify(ricci(1, 1) + n * (r.diff(v, 2) - f.diff(v) / f * r.diff(v)) / r),
            "wave": sp.simplify(sum(gi[a, b] * (p.diff(x[a], x[b]) - sum(G[c][a][b] * p.diff(x[c]) for c in N)) for a in N for b in N)
                                + 2 / f * (2 * p.diff(u, v) + n * (r.diff(u) * p.diff(v) + r.diff(v) * p.diff(u)) / r)),
        }
        ok &= verdict(all(e == 0 for e in E.values()), f"n = {n}: angle, vv and wave equations in double null form: {[str(e) for e in E.values()]}")

    # the two equations along v, from r r_uv = -(n-1)(r_u r_v + f/4), the wave equation and the vv constraint
    n = sp.Symbol("n", positive=True)
    R, Ru, Rv, Rvv, Pu, Pv, Pvv, F, Fv = sp.symbols("R Ru Rv Rvv Pu Pv Pvv F Fv")
    Ruv = -(n - 1) * (Ru * Rv + F / 4) / R
    Puv = -n * (Ru * Pv + Rv * Pu) / (2 * R)
    Fv_ = F * (Rvv + 2 * R * Pv**2) / Rv
    q1, q2 = sp.sqrt(2) * R * Pu / Ru, sp.sqrt(2) * R * Pv / Rv
    y = (n - 1) * (-F / (4 * Ru * Rv) - 1)

    def dv(e):
        d = {R: Rv, Ru: Ruv, Rv: Rvv, Pu: Puv, Pv: Pvv, F: Fv}
        return sum(e.diff(a) * b for a, b in d.items()).subs(Fv, Fv_)

    sign = -1 if MUT == "sign" else 1
    e1 = sp.simplify(R / Rv * dv(q1) + sign * n / 2 * q2 + (y + n / 2 - 1) * q1)
    e2 = sp.simplify(R / Rv * dv(y) - (n - 1 + y) * (q2**2 - y))
    ok &= verdict(e1 == 0 and e2 == 0, f"dq_u/dln r = -(n/2) q_v - (y+n/2-1) q_u and dy/dln r = (n-1+y)(q_v^2 - y): remainders {e1}, {e2}")

    # self-similarity: a q_u + (1 - a) q_v = k with a = u r_u / r, so d/dln r at fixed v is -(1-a)/a times that at fixed u
    Q1, Q2, k = sp.symbols("q_u q_v k")
    a, b = (Q2 - k) / (Q2 - Q1), (k - Q1) / (Q2 - Q1)
    Y = k * (Q1 + Q2) - Q1 * Q2
    d1 = -sign * n / 2 * Q2 - (Y + n / 2 - 1) * Q1
    d2 = a / b * (n / 2 * Q1 + (Y + n / 2 - 1) * Q2)
    e3 = sp.simplify(Y.diff(Q1) * d1 + Y.diff(Q2) * d2 - (n - 1 + Y) * (Q2**2 - Y))
    ok &= verdict(e3 == 0, f"y = k(q_u+q_v) - q_u q_v is carried by the flow: remainder {e3}")

    # the static point (1, -1) for k > 0
    J = sp.Matrix([d1, d2]).jacobian([Q1, Q2]).subs({Q1: 1, Q2: -1})
    det, tr = sp.factor(J.det()), sp.factor(J.trace())
    e4 = sp.simplify(det - 2 * n * (k + 1) / (k - 1)), sp.simplify(tr + n * k / (k - 1))
    ok &= verdict(e4 == (0, 0) and [d1.subs({Q1: 1, Q2: -1}), sp.simplify(d2.subs({Q1: 1, Q2: -1}))] == [0, 0],
                  f"static point (1,-1): det = {det}, trace = {tr}: attracting for k > 1, a saddle for k < 1")

    # uniform flat collapse is the member k = 1/s
    h = sp.Symbol("h", positive=True)
    s = sp.sqrt(n) if MUT == "sqrtn" else sp.sqrt(n + 1)
    q = {Q1: s * h / (1 + h), Q2: -s * h / (1 - h), k: 1 / s}
    yc = (n - 1) * h**2 / (1 - h**2)
    dh = h * (1 + n * h) / (1 - h)
    res = [sp.simplify(Y.subs(q) - yc), sp.simplify(q[Q1].diff(h) * dh - d1.subs(q)), sp.simplify(q[Q2].diff(h) * dh - d2.subs(q))]
    ok &= verdict(res == [0, 0, 0], f"uniform collapse, q = +-s h/(1 +- h), s = {s}: remainders {res}")
    return 0 if ok else 1


# ends

def ends():
    rows, ok = [], True
    for D in (3.5, 4.0, 5.0, 6.0):
        n = D - 2
        for k in (1 / math.sqrt(n + 1), 0.7, 0.85, 0.95, 0.99, 1.01, 1.1, 1.4, 2.0, 3.0, 5.0):
            l, s, q1, q2 = orbit(n, k, lmax=3000.0, sign=-1.0 if MUT == "sign" else 1.0)
            static = bool(abs(q1[-1] - 1) < 1e-5 and abs(q2[-1] + 1) < 1e-5)
            cone = bool(abs(q1[-1] - k) < 1e-3 and abs(q2[-1] + (n / 2) * k / (k * k + n / 2 - 1)) < 1e-3)
            end = "static" if static else "cone" if cone else "neither"
            y = k * (q1[-1] + q2[-1]) - q1[-1] * q2[-1]
            rows += [(D, "", f"{k:.6f}", nm, f"{val:.6g}") for nm, val in
                     (("q_u", q1[-1]), ("q_v", q2[-1]), ("y", y), ("ln_r_over_T", s[-1]), ("static", static), ("cone", cone))]
            print(f"D {D} k {k:.4f}: ends {end:7s} q_u {q1[-1]:8.4f} q_v {q2[-1]:8.4f} y {y:.4f} at ln(r/T_u) {s[-1]:.2f}")
            ok &= static if k > 1 else cone
    if MUT is None:
        save("ends", rows)
    return 0 if verdict(ok, "every rate above 1 ends on the static solution, every rate below 1 on the similarity cone away from it") else 1


# states

def mean_lnr(nodes, means, mu, fit=None):
    """x -> mean of ln r at depth x, from the mean of (ln r)_x / x at each node and on the light cone"""
    from scipy.interpolate import CubicSpline
    x2 = np.append(nodes, 1.0)**2
    area = CubicSpline(x2, means).antiderivative() if fit is None else np.polynomial.Polynomial(fit(x2, means, min(7, len(nodes) - 1))[::-1]).integ()
    return lambda x: math.log(x) - float(area(x * x) - area(0)) / 4 / mu


def readers():
    sys.path[:0] = [os.path.join(ROOT, p) for p in ("solver/newmath", "solver/rt", "solver/proof", "hp")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import la
    import quiet_interval as Q
    import rt_limit
    import rt_shoot as rs
    sys.argv = argv
    Q.NQ = 8192
    return Q, rt_limit, rs, la


class State:
    def __init__(s, directory, key):
        Q, rt_limit, rs, s.la = readers()
        path = os.path.join(directory, STATES[key] if key in STATES else TURN_STATES[key])
        if not os.path.exists(path):
            sys.exit(f"{path} is missing: see the commands at the top of this script")
        s.rs, s.k, s.D, s.path = rs, key[0], key[1], path
        st = s.st = rt_limit.load_state(path)
        s.n, s.mu, s.Delta, s.h = s.D - 2, st["mu"], st["Delta"], st["Delta"] / 2
        c = Q.center_rt(st)
        N = c.V.size
        t = 2 * np.pi * np.arange(3 * N) / N - 2 * np.pi
        F = math.sqrt(2) * np.concatenate([-c.V, c.V, -c.V])
        u = np.concatenate([c.u + s.h, c.u, c.u - s.h])
        i = np.where((np.sign(F[:-1]) != np.sign(F[1:])) & (t[:-1] >= 0))[0][0]
        w = F[i] / (F[i] - F[i + 1])
        s.t, s.F, s.lnT, s.flip = t, F, u, u[i] + w * (u[i + 1] - u[i])
        s.up = np.sign(F[i + 2])
        s.levels()

    def levels(s):
        """ln r(t, x), as solver/newmath/reversal_chain.py builds it."""
        t = 2 * np.pi * np.arange(8192) / 8192
        xs = np.array(s.st["nodes"])
        means = [s.rs.fourier(s.st["f"]["s2"][x], t, False).mean() / x for x in xs] + [(s.st["p"] + s.st["m"]).mean()]
        s.level = mean_lnr(xs, means, s.mu, s.la.polyfit if MUT == "poly" else None)  # poly misses its own nodes
        s.grid, s.waves = t, {}

    def lnr(s, t, x):
        if x not in s.waves:
            s2, d2 = (s.rs.fourier(s.st["f"][nm][x], s.grid, False) for nm in ("s2", "d2"))
            rate = -s.mu - d2 / 2 + x * s2 / 2
            k = np.fft.fftfreq(rate.size, 1 / rate.size)
            f = np.fft.fft(rate)
            f[0] = 0
            f[1:] /= 1j * k[1:]
            s.waves[x] = np.fft.ifft(f).real
        return -s.Delta / (4 * math.pi) * t + np.interp(t, s.grid, s.waves[x], period=2 * np.pi) + s.level(x)

    def deepen(s, depths):
        """The fields at more depths: rt_shoot_check's ODE in x, started at the centre's series or at the node below. Returns the
        largest difference from the state at a node that the integration passes."""
        from scipy.integrate import solve_ivp
        from rt_shoot_check import Eqs, unpack_z
        head, parts = s.rs.read(s.path)
        cen, at_node, _, mu = unpack_z(head, parts)
        eq, nodes, worst = Eqs(head["D"], mu, head["M"]), head["nodes"], 0.0
        found = {x: eq.centre(cen, x)[0] for x in depths if x < nodes[0]}
        for i, x0 in enumerate(nodes[:-1]):
            inside = [x for x in depths if x0 < x < nodes[i + 1]]
            if x0 >= max(depths):
                break
            sol = solve_ivp(eq.rhs, (x0, nodes[i + 1]), at_node[i].ravel(), method="DOP853", rtol=1e-11, atol=1e-12, t_eval=inside + [nodes[i + 1]])
            ys = sol.y.T.reshape(-1, 7, head["M"])
            found.update(zip(inside, ys[:-1]))
            worst = max(worst, float(np.max(np.abs(ys[-1] - at_node[i + 1]))))
        for x in depths:
            if x not in nodes:
                y = found[x]
                for nm, v in zip(("w", "s2", "d2", "s4", "d4"), (y[0], y[1] + y[2], y[1] - y[2], y[5] + y[6], y[5] - y[6])):
                    s.st["f"][nm][x] = v
        return worst

    def T(s, t):
        """ln T at the center at similarity time t."""
        return np.interp(t, s.t, s.lnT)

    def time(s, lnT):
        return np.interp(-lnT, -s.lnT, s.t)

    def rate(s, lnT):
        return np.interp(-lnT, -s.lnT, s.F)

    def moment(s, L, xi):
        """t of the point at depth xi whose ray left the center at T_u and returns at T_v with sqrt(T_u T_v) at L below the flip."""
        target = s.flip - L
        lo, hi = s.time(target) - 8.0, s.time(target) + 8.0
        for _ in range(60):
            t = (lo + hi) / 2
            mid = (s.T(t - math.log1p(xi) / s.mu) + s.T(t - math.log1p(-xi) / s.mu)) / 2
            lo, hi = (t, hi) if mid > target else (lo, t)
        return t

    def fields(s, t, x):
        """q_u, q_v, y, T_u, T_v and ln r at the node x."""
        tt = np.atleast_1d(t)
        s2, d2, s4, d4, w = (s.rs.fourier(s.st["f"][nm][x], tt % (4 * np.pi), nm in ("s4", "d4")) for nm in ("s2", "d2", "s4", "d4", "w"))
        plus, minus = s.mu - x * (s2 + d2) / 2, s.mu - x * (s2 - d2) / 2
        qu = x * (s4 - d4) / 2 / minus
        qv = x * (s4 + d4) / 2 / plus
        y = (s.n - 1) * ((s.mu + x * (w - s2) / 2)**2 / (plus * minus) - 1)
        return qu[0], qv[0], y[0], s.T(tt - math.log1p(x) / s.mu)[0], s.T(tt - math.log1p(-x) / s.mu)[0]


def rate(directory):
    rows, ok, chain = [], True, {(int(r["solution"]), float(r["D"])): r for r in csv.DictReader(open(CHAIN))}
    for key in STATES:
        S = State(directory, key)
        h, n = S.h * (1.01 if MUT == "period" else 1.0), S.n
        L = np.linspace(0, S.h, 4001)
        F = S.up * S.rate(S.flip - L)
        if MUT == "level":
            F = np.full(F.size, F.mean())
        mid = (L > S.h / 4) & (L < 3 * S.h / 4)
        inner = (L > 0.15 * S.h) & (L < 0.95 * S.h)
        i = np.where(inner)[0][F[inner].argmin()]
        mean = np.sum((F[1:] + F[:-1]) / 2 * np.diff(L)) / S.h
        size = h * mean / 2
        vals = [("half", S.h), ("max_after", F[L < S.h / 3].max()), ("least", F[i]), ("least_at", L[i] / S.h), ("max_before", F[L > 2 * S.h / 3].max()),
                ("mean", mean), ("middle_spread", F[mid].max() / F[mid].min()), ("size_center", size)]
        line = f"s {key[0]} D {key[1]}: half {S.h:.3f}  F max {vals[1][1]:.3f}, least {F[i]:.4f} at {L[i] / S.h:.2f}, max {vals[4][1]:.3f}; mean {mean:.4f}; middle max/min {vals[6][1]:.3f}"
        if key in chain:
            # the chain's formula for the size on the orbit at distance b from O, solved for b
            s = math.sqrt(n if MUT == "sqrtn" else n + 1)
            d = n * h / 2
            a, b = 1e-6, 100 * d
            for _ in range(100):
                m = (a + b) / 2
                v = d / math.hypot(m, d)
                nA = math.hypot(m, d) - s * math.log(2) + v * math.atanh(v / s) + s / 2 * math.log1p(-(v / s)**2)
                a, b = (m, b) if nA < n * size else (a, m)
            bd, stored = m / d, float(chain[key]["center_b_over_d"])
            vals += [("b_over_d", bd), ("b_over_d_chain", stored), ("size_miss", size - float(chain[key]["size_at_center"]))]
            ok &= abs(bd - stored) < 3e-3 and abs(size - float(chain[key]["size_at_center"])) < 3e-3
            line += f"; b/d {bd:.4f} (reversal_chain.csv {stored:.4f}), sqrt(mean^2-1) {math.sqrt(mean**2 - 1):.3f}"
        print(line)
        ok &= vals[6][1] > 1.05
        rows += [(key[1], key[0], "", nm, f"{val:.6f}") for nm, val in vals]
        rows += [(key[1], key[0], f"{Li:.4f}", "F", f"{Fi:.4f}") for Li, Fi in zip(L[10::20], F[10::20])]
    if MUT is None:
        save("rate", rows)
    return 0 if verdict(ok, "no state holds F within 5% over the middle half of a half echo, and h x mean F / 2 gives reversal_chain.csv's size and b/d") else 1


# the classifier: points on a grid of (moment in ln T, depth), NaN where a point is left out

def moved(x, q, m=5):
    """rms change of q_u and q_v at the same x between the moments j and j + m."""
    out = []
    for j in range(len(x) - m):
        a, b = (np.isfinite(x[i]) for i in (j, j + m))
        if a.sum() < 2 or b.sum() < 2:
            continue
        lo, hi = max(x[j][a].min(), x[j + m][b].min()), min(x[j][a].max(), x[j + m][b].max())
        if hi <= lo:
            continue
        common = np.linspace(lo, hi, 30)
        out += [PchipInterpolator(x[j][a], qi[j][a])(common) - PchipInterpolator(x[j + m][b], qi[j + m][b])(common) for qi in q]
    return float(np.sqrt(np.mean(np.square(out))))


def rms(n, z, q, F):
    """rms of q about the self-similar solution with rate F"""
    ok = np.isfinite(z)
    return float(np.sqrt(np.mean((q[:, ok] - at(n, F[ok], z[ok])[:2])**2)))


def classify(n, lnr, lnTu, z, q, F):
    """how much q moves at fixed r and at fixed r/T, and how far it is from the self-similar solution with rate F"""
    return {"static": moved(lnr, q), "steady": moved(lnr - lnTu, q), "self_similar_at_F": rms(n, z, q, F)}


def one_rate(n, z, q, sign):
    """The constant rate that fits best, and its rms miss."""
    ks = np.linspace(1.05, 4.0, 296)
    miss = [rms(n, z, q, np.full(z.shape, sign * k)) for k in ks]
    i = int(np.argmin(miss))
    return sign * ks[i], miss[i]


def planted():
    n, ok = 2.0, True
    L, z = np.meshgrid(np.linspace(2.2, 6.0, 25), np.exp(-np.linspace(0.22, 2.5, 16)), indexing="ij")
    Tu, Tv = np.exp(-L) / np.sqrt(z), np.exp(-L) * np.sqrt(z)
    drift = 1.9 - 0.45 * (L - 2.2) / 3.8

    def exactly(F):
        out = np.empty((3,) + z.shape)
        for k in np.unique(F):
            l, s, q1, q2 = orbit(n, float(k))
            out[:, F == k] = [np.interp(-np.log(z[F == k]), l, v) for v in (q1, q2, s)]
        return out

    for kind in ("static", "steady", "drifting"):
        F = drift if kind == "drifting" else np.full(z.shape, 1.6)
        q1, q2, s = exactly(F)
        q, lnr = np.array([q1, q2]), np.log(Tu) + s
        if kind == "static" and MUT != "frozen":
            lnr = np.log((Tu - Tv) / 2)
            bend = 1 / (1 + np.exp(-2 * (lnr - lnr.mean())))
            q = np.array([bend, -bend**0.7])
        miss = classify(n, lnr, np.log(Tu), z, q, F)
        print(f"planted {kind:8s}: rms change of q between two moments at fixed r {miss['static']:.2e}, at fixed r/T {miss['steady']:.2e};"
              f" rms from the self-similar solution at F {miss['self_similar_at_F']:.2e}")
        small = miss["static"] < STILL, miss["steady"] < STILL
        ok &= small == {"static": (True, False), "steady": (False, True), "drifting": (False, False)}[kind]
        if kind == "drifting":
            k1, m1 = one_rate(n, z, q, 1)
            print(f"                  best single rate {k1:.3f} misses by {m1:.2e}")
            ok &= miss["self_similar_at_F"] < 3e-3 and m1 > 1e-2
    return 0 if verdict(ok, f"the three planted cores are told apart at {STILL}") else 1


def core(directory):
    rows, shapes, misses, ok = [], [], {}, True
    for key in STATES:
        S = State(directory, key)
        n = S.n
        nodes = [round(float(x), 3) for x in DEPTHS]
        join = S.deepen(nodes)
        L = np.linspace(*WINDOW, 25) * S.h
        grid = np.full((len(L), len(nodes), 6), np.nan)
        for j, Lj in enumerate(L):
            for i, x in enumerate(nodes):
                t = S.moment(Lj, x)
                qu, qv, _, Tu, Tv = S.fields(t, x)
                if np.sign(S.rate(Tu)) == np.sign(S.rate(Tv)) == S.up:
                    grid[j, i] = Lj, qu, qv, Tu, Tv, S.lnr(t, x)
        Lm, qu, qv, Tu, Tv, lnr = np.moveaxis(grid, 2, 0)
        q, z = np.array([qu, qv]), np.exp(Tv - Tu)
        used = np.isfinite(z)
        scale = 1.1 if MUT == "rate" else 1.0
        F = {nm: scale * np.where(used, S.rate(when), np.nan) for nm, when in (("mid", S.flip - Lm), ("out", Tu), ("back", Tv))}
        miss = classify(n, lnr, Tu, z, q, F["mid"])
        worst = float(np.max(np.abs(q[:, used] - at(n, F["mid"][used], z[used])[:2])))
        out, back = rms(n, z, q, F["out"]), rms(n, z, q, F["back"])
        k1, m1 = one_rate(n, z, q, S.up)
        lo, hi = np.abs(F["mid"][used]).min(), np.abs(F["mid"][used]).max()
        ok &= join < 1e-6
        print(f"s {key[0]} D {key[1]}: {used.sum()} points (integration joins the nodes to {join:.0e}), F {hi:.3f} to {lo:.3f}; change at fixed r {miss['static']:.3f}, at fixed r/T {miss['steady']:.4f};"
              f" from self-similar at F(T) {miss['self_similar_at_F']:.4f} (largest {worst:.3f}; at F(T_u) {out:.4f}, F(T_v) {back:.4f}); best single rate {abs(k1):.3f}: {m1:.4f}")
        vals = [("points", used.sum()), ("static", miss["static"]), ("steady", miss["steady"]), ("at_F", miss["self_similar_at_F"]), ("at_F_largest", worst),
                ("at_F_out", out), ("at_F_back", back), ("one_rate", abs(k1)), ("one_rate_miss", m1), ("F_high", hi), ("F_low", lo), ("join", join), ("half", S.h)]
        rows += [(key[1], key[0], "", nm, f"{val:.6g}") for nm, val in vals]
        if key[0] > 1:
            misses.setdefault(key[1], []).append((key[0], miss["self_similar_at_F"], S.h, m1))
        if key == (4, 4.0):
            shapes = profile(S, {"early": 0.3 * S.h, "late": 0.65 * S.h}, k1)
    for D, of_D in sorted(misses.items()):
        of_D.sort()
        miss, scaled = [m for _, m, _, _ in of_D], [m * h for _, m, h, _ in of_D]
        falls = all(a > b for a, b in zip(miss, miss[1:]))
        below = all(m < one for k, m, _, one in of_D if k > 2)
        print(f"D {D}: miss from self-similar at F(T), solutions {', '.join(str(k) for k, *_ in of_D)}: {', '.join(f'{m:.4f}' for m in miss)};"
              f" times the half echo {', '.join(f'{v:.3f}' for v in scaled)}; falls {falls}, below the best single rate from solution 3 on {below}")
        ok &= falls and below and max(scaled) / min(scaled) < EVEN
    if MUT is None:
        save("core", rows)
        save("profile", shapes)
    return 0 if verdict(ok, "the core's miss from the self-similar solution at the center's rate of the moment falls as 1 / (half echo)") else 1


def profile(S, times, k1):
    """One state's q_u, q_v against x at two mid times: the data, the self-similar solution at F(T) and at the best single rate."""
    rows = []
    for tag, L in times.items():
        F = float(S.rate(S.flip - L))
        for x in (x for x in S.st["nodes"] if x > 0.0):
            qu, qv = S.fields(S.moment(L, x), x)[:2]
            rows += [(f"{x:.4f}", f"{tag}_data_{nm}", val) for nm, val in (("q_u", qu), ("q_v", qv))]
        for x in np.linspace(0.004, max(S.st["nodes"]), 120):
            t = S.moment(L, x)
            z = math.exp(S.T(t - math.log1p(-x) / S.mu) - S.T(t - math.log1p(x) / S.mu))
            for name, k in (("now", F), ("one", k1)):
                rows += [(f"{x:.4f}", f"{tag}_{name}_{nm}", val) for nm, val in zip(("q_u", "q_v"), at(S.n, k, z)[:2, 0])]
        rows += [("", f"{tag}_F", F), ("", f"{tag}_L", L)]
    rows.append(("", "F_one", k1))
    return [(S.D, S.k, where, name, f"{val:.5f}") for where, name, val in rows]


# light along fixed xi

def theta(n, k, z):
    """dtheta / dln|u| of light that stays at one r/T in the self-similar solution with rate k"""
    q1, q2, _ = at(n, k, z)
    y = k * (q1 + q2) - q1 * q2
    return 2 * np.sqrt(np.maximum((k * k - y) * (1 + y / (n if MUT == "angle" else n - 1)), 0)) / np.abs(q1 - q2)


def extrema(xs, W):
    d = np.sign(np.diff(W))
    return [("min" if d[i - 1] < 0 else "max", xs[i], W[i]) for i in np.where(d[1:] * d[:-1] < 0)[0] + 1]


def turns(directory):
    rows, ok = [], True
    for n, k in ((1.5, 2.5), (2.0, 2.0), (3.0, 1.5)):
        far, exact_static = float(theta(n, k, math.exp(-40))[0]), math.sqrt(n * (k * k - 1) / (n - 1))
        ok &= verdict(abs(far / exact_static - 1) < 1e-3, f"n = {n}, rate {k}: far out {far:.6f}, static solution's closed formula {exact_static:.6f}")
    xs = [round(float(x), 3) for x in np.arange(0.02, 0.501, 0.02)]
    t = 2 * np.pi * np.arange(1024) / 1024
    for key in [(4, D) for D in (3.4, 3.5, 3.6, 4.0, 4.6, 5.0)]:
        S = State(directory, key)
        join = S.deepen(xs)
        W = {nm: [] for nm in ("solved", "core", "core_out", "core_back")}
        for x in xs:
            s2, w = (S.rs.fourier(S.st["f"][nm][x], 4 * t, False) for nm in ("s2", "w"))
            W["solved"].append(math.sqrt(1 - x * x) / x * float((S.mu + x * (w - s2) / 2).mean()))
            (Tu, Tv), (Tu1, Tv1) = ((S.T(t + d - math.log1p(x) / S.mu), S.T(t + d - math.log1p(-x) / S.mu)) for d in (0.0, t[1]))
            dl = (Tu + Tv - Tu1 - Tv1) / 2 * (1.01 if MUT == "period" else 1.0)
            for nm, when in (("core", (Tu + Tv) / 2), ("core_out", Tu), ("core_back", Tv)):
                th = theta(S.n, np.maximum(np.abs(S.rate(when)), 0.002), np.exp(Tv - Tu))
                W[nm].append(float(np.sum(th * dl)) / (2 * np.pi))
        center = max(abs(W[nm][0] / W["solved"][0] - 1) for nm in ("core", "core_out", "core_back"))
        ok &= join < 1e-6 and center < 5e-3
        found = {nm: extrema(xs, v) for nm, v in W.items()}
        print(f"s {key[0]} D {key[1]}: at xi {xs[0]} core and solved differ by {center:.1e}; " + "; ".join(
            f"{nm}: " + (", ".join(f"{kind} {v:.3f} at {x:g}" for kind, x, v in e) or "monotone") for nm, e in found.items()))
        rows += [(key[1], key[0], f"{x:g}", nm, f"{v:.5f}") for nm in ("solved", "core") for x, v in zip(xs, W[nm])]
        rows += [(key[1], key[0], f"{x:g}", f"{nm}_{kind}", f"{v:.5f}") for nm, e in found.items() for kind, x, v in e]
        rows.append((key[1], key[0], "", "center_miss", f"{center:.2e}"))
    if MUT is None:
        save("turns", rows)
    return 0 if verdict(ok, "the static limit of the turns holds, and the core's turns meet the solved ones at the center") else 1


def sides():
    """Largest relative difference in F between successive solutions at the same ln T from a reversal."""
    of = {}
    for r in rows_of("rate"):
        if r["name"] in ("half", "F"):
            of.setdefault((float(r["D"]), int(r["solution"])), []).append((r["name"], r["at"], float(r["value"])))

    def curve(key):
        h = next(v for nm, _, v in of[key] if nm == "half")
        L, F = np.array([(float(at), v) for nm, at, v in of[key] if nm == "F"]).T
        return h, L, F

    tau = np.linspace(0.3, 1.5, 121)
    rows, befores, ok = [], {}, True
    for D, k in sorted(of):
        if k < 2 or (D, k + 1) not in of:
            continue
        (ha, La, Fa), (hb, Lb, Fb) = curve((D, k)), curve((D, k + 1))
        before = np.abs(np.interp(hb - tau, Lb, Fb) / np.interp(ha - tau, La, Fa) - 1).max()
        after = np.abs(np.interp(tau, Lb, Fb) / np.interp(tau, La, Fa) - 1).max()
        if MUT == "swap":
            before, after = after, before
        print(f"D {D:g}: solutions {k} and {k + 1} differ by at most {100 * before:.1f} % before a reversal, {100 * after:.1f} % after it")
        ok &= before < after
        befores.setdefault(D, []).append(before)
        rows += [(D, k + 1, "", nm, f"{val:.4f}") for nm, val in (("before", before), ("after", after))]
    ok &= all(a > b for v in befores.values() for a, b in zip(v, v[1:]))
    if MUT is None:
        save("sides", rows)
    return 0 if verdict(ok, "successive solutions agree better before a reversal than after it, and better with each solution") else 1


def clock(directory):
    sys.path.insert(0, HERE)
    import rest_gain as rg
    import rest_length as rl
    import rest_wave as rw
    rw.core.MUT = MUT  # rest_wave imports this file without the arguments

    def v(path, n_s, h):
        f, L, _ = path
        return L[0] + n_s * f[-1] - h / 2

    ok = True
    for key, flow in CLOCKS.items():
        R = rw.Rest(directory, key, rw.STATES[key])
        mine = v(R.path, R.s, R.h)
        if flow is None:
            c = rl.center(key[0])
            other, name = c["L"][0] + rl.S4 * c["A"] - c["h"] / 2, "harmonics"
        else:
            F = rg.FlowRest(os.path.join(directory, flow))
            other, name = v(F.path, F.s, F.h), "flow state"
        good = abs(mine - other) < SAME
        ok &= good
        print(f"solution {key[0]} D {key[1]:g}: v {mine:.4f} from the state, {other:.4f} from the {name}, difference {mine - other:+.4f}" + ("" if good else "   MISSED"), flush=True)
    return 0 if verdict(ok, f"v agrees with the readings that do not use `levels` within {SAME}") else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    RAMP = ramp([1, 2, 3, 4])
    rate_rows, core_rows, prof = (rows_of(t) for t in ("rate", "core", "profile"))
    svg = Svg(1000)

    def path(X, Y, pts, color, width, dash=""):
        d = "".join(("L" if i else "M") + f"{X(a):.1f} {Y(b):.1f}" for i, (a, b) in enumerate(pts))
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{extra}/>')

    def dot(x, y, color, r, title):
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}" stroke="{SURFACE}" stroke-width="1"><title>{title}</title></circle>')

    def key(x, y, items):
        for label, color, kind in items:
            if kind == "dot":
                svg.add(f'<circle cx="{x + 9}" cy="{y - 4}" r="4.5" fill="{color}"/>')
            else:
                dash = ' stroke-dasharray="6 4"' if kind == "dash" else ""
                svg.add(f'<line x1="{x}" y1="{y - 4}" x2="{x + 18}" y2="{y - 4}" stroke="{color}" stroke-width="2.4"{dash}/>')
            svg.text(x + 24, y, label, size=12, fill=INK)
            x += 40 + 6.6 * len(label)

    # the rate is not level
    top = caption(svg, 16, 26, "The center's rate is not level during a rest, so the core is not steady",
                  "D = 4. The rate √2 dφ/d ln T at the center over one half echo, between two reversals. A steady core would draw a flat line.")
    key(20, top + 22, [(f"solution {k}", RAMP[k], "line") for k in (1, 2, 3, 4)])
    t = top + 38
    X, Y = axes(svg, 70, t, 440, 300, (0.0, 1.0), (0.0, 4.6), "since the reversal, in half echoes of ln T", "center rate", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<rect x="{X(WINDOW[0]):.1f}" y="{t}" width="{X(WINDOW[1]) - X(WINDOW[0]):.1f}" height="300" fill="{INK_SOFT}" opacity="0.09"/>')
    svg.text(X(sum(WINDOW) / 2), t + 16, "mid-rest", size=11, fill=INK_SOFT, anchor="middle")
    for k in (1, 2, 3, 4):
        h = float(next(r["value"] for r in rate_rows if r["D"] == "4.0" and r["solution"] == str(k) and r["name"] == "half"))
        pts = [(float(r["at"]) / h, float(r["value"])) for r in rate_rows if r["D"] == "4.0" and r["solution"] == str(k) and r["name"] == "F"]
        path(X, Y, pts, RAMP[k], 2.2)

    # the miss falls with the rest length
    Ds = sorted({float(r["D"]) for r in core_rows})
    of = {(float(r["D"]), int(r["solution"]), r["name"]): float(r["value"]) for r in core_rows}
    X2, Y2 = axes(svg, 600, t, 370, 300, (0.0, 0.32), (0.0, 0.065), "1 / half echo (longer rests to the left)", "miss in q (rms)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.text(600, t - 22, "Miss from self-similar collapse at that rate", size=12, fill=INK)
    svg.text(600, t - 8, "dotted, per D: miss proportional to 1 / half echo", size=10)
    colors = dict(zip(Ds, SERIES))
    for i, D in enumerate(Ds):
        sols = sorted(k for d, k, nm in of if d == D and nm == "at_F" and k > 1)
        pts = [(1 / of[D, k, "half"], of[D, k, "at_F"]) for k in sols]
        slope = sum(y / x for x, y in pts) / len(pts)
        path(X2, Y2, [(0, 0), (min(0.32, 0.065 / slope), slope * min(0.32, 0.065 / slope))], colors[D], 1.2, "3 4")
        for k, (x, y) in zip(sols, pts):
            dot(X2(x), Y2(y), colors[D], 5.5, f"D {D:g}, solution {k}: miss {y:.4f}")
        svg.add(f'<circle cx="{616}" cy="{t + 18 + 17 * i}" r="4.5" fill="{colors[D]}"/>')
        svg.text(626, t + 22 + 17 * i, f"D = {D:g}", size=12, fill=INK)

    # the fields near the center
    val = {(r["at"], r["name"]): float(r["value"]) for r in prof}
    low = t + 300 + 66
    top = caption(svg, 16, low, "Near the center the fields follow self-similar collapse at the center's rate, with nothing fitted",
                  "Solution 4 at D = 4 at two moments of one rest. q = √2 r ∂φ/∂r along the two light rays through a point: one above zero, one below.")
    moments = [("early", SERIES[0]), ("late", SERIES[1])]
    key(20, top + 22, [(f"solver, rate {abs(val['', m + '_F']):.2f}", c, "dot") for m, c in moments]
        + [(f"self-similar, rate {abs(val['', m + '_F']):.2f}", c, "line") for m, c in moments] + [(f"a steady core, one rate {abs(val['', 'F_one']):.2f}", INK_SOFT, "dash")])
    t = top + 38
    xmax = max(float(r["at"]) for r in prof if r["at"])
    X3, Y3 = axes(svg, 70, t, 900, 320, (0.0, 1.0), (-1.5, 1.5), "depth ξ: 0 is the center, 1 the light cone", "q", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for m, color in moments:
        for q in ("q_u", "q_v"):
            curve = lambda tag: sorted((float(r["at"]), float(r["value"])) for r in prof if r["name"] == f"{m}_{tag}_{q}")
            path(X3, Y3, curve("one"), INK_SOFT, 1.3, "6 4")
            path(X3, Y3, curve("now"), color, 2.2)
            for x, y in curve("data"):
                if x <= xmax:
                    dot(X3(x), Y3(y), color, 5, f"{m}, depth {x:g}: {q} = {y:.3f}")
    svg.text(X3(0.97), Y3(1.0) - 8, "static patch: q = ±1", size=11, fill=INK_SOFT, anchor="end")
    svg.text(X3(0.7), Y3(0.05), "beyond depth 0.5 is outside the comparison (a reversal can sit there)", size=11, fill=INK_SOFT, anchor="middle")
    # light's turns
    turn = rows_of("turns")
    low = t + 320 + 66
    top = caption(svg, 16, low, "The core alone makes a least and a most in light's turns, but does not end them where the solver does",
                  "Solution 4. Turns of light per half echo along a fixed depth. A least and a most inside is where the pair of light rings sits.")
    key(20, top + 22, [("solver", SERIES[0], "dot"), ("self-similar core at the rate of the moment", SERIES[1], "line")])
    t = top + 52
    for left, D, note in ((70, "3.5", "D = 3.5: both have the least and the most"), (570, "4.6", "D = 4.6: only the core still has them")):
        X4, Y4 = axes(svg, left, t, 400, 280, (0.0, 0.5), (1.0, 6.0), "depth ξ", "turns per half echo", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(left, t - 8, note, size=12, fill=INK)
        of_D = {nm: [(float(r["at"]), float(r["value"])) for r in turn if r["D"] == D and r["name"] == nm] for nm in ("solved", "core")}
        path(X4, Y4, [(x, y) for x, y in of_D["core"] if y <= 6], SERIES[1], 2.2)
        for x, y in of_D["solved"]:
            if y <= 6:
                dot(X4(x), Y4(y), SERIES[0], 4, f"D {D}, depth {x:g}: {y:.3f} turns")
    end = footnote(svg, ["solver/newmath/reversal_core.csv, #1326"], None, ["numerical evidence; the self-similar curves are solved from the field equations, not fitted"],
                   t + 280 + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("reversal_core.svg matches the CSV" if same else "reversal_core.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = {"exact": exact, "ends": ends, "planted": planted, "rate": rate, "core": core, "turns": turns, "sides": sides, "clock": clock, "plot": plot}
    sys.exit(cmd[args[0]](*args[1:]))
