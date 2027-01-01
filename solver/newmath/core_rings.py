#!/usr/bin/env python3
"""core_rings.py: the light rings of a steady self-similar core, and how strong its ripples are where the light rings of the discretely
self-similar solutions end (#1335; notes/CORE_RINGS.md)

The core is the regular continuously self-similar solution whose field at the center has the constant rate kappa = sqrt2 dphi/dln T
(notes/REVERSAL_CORE.md). n = D - 2, x = r/T_u, T_u the proper time left at the center when the outgoing radial ray through the point leaves.
Light sees ds^2 / r^2, where the scaling field xi is a Killing field. A light ring is an extremum of V = -xi^2 / r^2.

    core_rings.py derive [--mutate=exponent|factor]    sympy: V in the fields of the core, its value far out, and the exponent of its ripples
    core_rings.py count  [--mutate=exponent]           rings against kappa and D; the ripples' ratio and spacing against the exponent
    core_rings.py rays   [--mutate=factor]             null geodesics of the core's metric, kappa 2, D 3.2: a ray stays on a dip of V, leaves a
                                                       hump, and turns back between them -> core_rings_rays.csv
    core_rings.py rates  --raw2=DIR                    mean and least rate of the solutions near the ends of their pairs -> core_rings_rates.csv
    core_rings.py place  --bg=DIR --raw2=DIR           where the solutions' rings really lie, r/T_u over a half period -> core_rings_place.csv
    core_rings.py ends                                 the ripple of the mean core at the 12 known ends -> core_rings_ends.csv
    core_rings.py slopes [--mutate=slope]              omega of hidden_horizon_omega.csv against the slope of the mean core -> core_rings_slopes.csv
    core_rings.py curve                                V along one core, kappa 2, D 4 -> core_rings_curve.csv (paper/light)
    core_rings.py plot [--check] [--mutate=drop]       core_rings.svg

Every command exits 1 when a bar is missed, and each --mutate= must exit 1. Float64 only; no np.longdouble. Needs numpy, scipy, sympy (derive) and
multidouble (rates: the state reader).
"""
import cmath
import csv
import math
import os
import re
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import make_interp_spline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "rt"), os.path.join(HERE, "..", "..", "hp")]
KW = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
BAD = []
# where pair m of solution k ends: RING_MAP.md, RING_END.md, RING_RESONANCES.md, HIDDEN_HORIZON.md
ENDS = {(1, 0): 3.46268, (2, 0): 3.7412, (3, 0): 3.87042, (4, 0): 3.92747, (2, 1): 3.33829, (3, 1): 3.5052, (4, 1): 3.6496, (2, 2): 3.0482, (3, 2): 3.2537,
        (4, 2): 3.3869, (3, 3): 3.0188, (4, 3): 3.2028}
STATES = {                                                # solution: {D: file in choptuik-large-d-raw2}, the states on both sides of its ends
    1: {D: f"I1335-lightpage/states/s1_{D}.rts" for D in (3.45986328125, 3.46220703125, 3.475)},
    2: {**{D: f"I1335-hidring-macm3/states/pairs/rts/s2_{D}.rts" for D in (3.02, 3.05, 3.0975)},
        **{D: f"I1335-lightpage/states/s2_{D}.rts" for D in (3.334375, 3.3375, 3.34375, 3.53125, 3.73125, 3.78125)}},
    3: {**{D: f"I1335-hidring-macm3/states/rt/s3_{D}.rts" for D in (3.01, 3.02, 3.05)},
        **{D: f"I1335-lightpage/states/s3_{D}.rts" for D in (3.22, 3.26, 3.3, 3.45, 3.5, 3.55, 3.8, 3.85, 3.9)}},
    4: {**{D: f"I1326-s4low-win2/walk/M192/{D}.rts" for D in (3.2, 3.25, 3.3)}, **{D: f"I1326-s4low-win2/walk/M160/{D}.rts" for D in (3.35, 3.4, 3.45, 3.6, 3.7)},
        3.8: "I1326-low4-mm5/s4walk/fine128b/3.8.rts", 3.9: "I1326-low4-mm5/s4walk/fine128b/3.9.rts", 4.0: "I1326-quiet-mm5/s4_D4_M192.rts"},
}


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    if not ok:
        BAD.append(text)


def rows(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def write(name, q):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, list(q[0]), lineterminator="\n")
        w.writeheader()
        w.writerows([{k: f"{v:.8g}" if isinstance(v, float) else v for k, v in r.items()} for r in q])
    print(f"{len(q)} rows into {name}")


# ------------------------------------------------------------------------------------------------ the core
def core(kappa, D, far=14.0, points=40001):
    """Along the outgoing ray T_u = 1 from the center: ln x, V, a = u r_u / r and the slope of sqrt V per unit of proper distance in
    ds^2 / r^2, outward. q_u = -q_v = kappa x near the center; the equations are those of reversal_core.py `exact`."""
    n, e = D - 2, 1e-4

    def rhs(l, q):
        qu, qv = q
        y = kappa * (qu + qv) - qu * qv
        a, c = (qv - kappa) / (qv - qu), y + n / 2 - 1
        return [-n / 2 * qv - c * qu, a / (1 - a) * (n / 2 * qu + c * qv)]

    s = solve_ivp(rhs, (math.log(e), far), [kappa * e, -kappa * e], method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    l = np.linspace(math.log(e), s.t[-1], points)
    qu, qv = s.sol(l)
    y = kappa * (qu + qv) - qu * qv
    a = (qv - kappa) / (qv - qu)
    V = 4 * np.abs(a * (1 - a)) * (1 if MUT == "factor" else 1 + y / (n - 1))
    slope = -(1 - a) * np.gradient(np.log(V), l)            # d sqrt(V) / d(distance) = -d ln V / d ln(v / u)
    return l, V, a, y, slope


def cmd_curve():
    kappa, D, far = 2.0, 4, far_value(2.0, 4)
    l, V, *_ = core(kappa, D)
    pairs = ripples(kappa, D)[:3]
    at = make_interp_spline(l, V, k=3)
    row = lambda kind, t: dict(D=D, kappa=2, kind=kind, x=float(f"{math.exp(t):.8g}"), V=f"{float(at(t)):.12g}", far=far)
    write("core_rings_curve.csv", [row("curve", t) for t in np.linspace(math.log(.25), pairs[2][1] + 1.0, 420)] + [row(k, t) for a, b, _ in pairs for t, k in ((a, "stable"), (b, "unstable"))])
    fall = [pairs[i + 1][2] / pairs[i][2] for i in range(2)]
    verdict(abs(float(at(math.log(4000))) / far - 1) < 1e-6 and abs(fall[1] / 0.01176 - 1) < 0.01, f"three pairs at x {' '.join(f'{math.exp(t):.4g}' for a, b, _ in pairs for t in (a, b))}, each {fall[0]:.5f} and {fall[1]:.5f} of the last; V runs out to {far:g}")


def far_value(kappa, D):
    return (kappa**2 - 1) * (D - 2) / (D - 3)


def ripples(kappa, D, far=14.0):
    """The rings of the core: pairs (ln x of the dip, ln x of the next hump, their difference in V over its value far out)."""
    l, V, *_ = core(kappa, D, far)
    lo = np.where((V[1:-1] < V[:-2]) & (V[1:-1] <= V[2:]))[0] + 1
    hi = np.where((V[1:-1] > V[:-2]) & (V[1:-1] >= V[2:]))[0] + 1
    step = l[1] - l[0]
    top = lambda i: l[i] + step / 2 * (V[i - 1] - V[i + 1]) / (V[i - 1] - 2 * V[i] + V[i + 1])      # by a parabola through three points
    out = []
    for i in lo:
        j = hi[hi > i]
        if len(j) and (V[j[0]] - V[i]) / far_value(kappa, D) > 1e-9:
            out.append((top(i), top(j[0]), (V[j[0]] - V[i]) / far_value(kappa, D)))
    return out


def exponent(kappa, D):
    """The root g of (kappa^2 - 1) g^2 + n kappa^2 g + 2 n kappa^2 = 0 with Im g >= 0: V goes to its value far out like r^g."""
    n, k = D - 2, kappa**2
    A, B, C = k - 1, n * k, (1 if MUT == "exponent" else 2) * n * k
    return (-B + cmath.sqrt(B * B - 4 * A * C)) / 2 / A


# ------------------------------------------------------------------------------------------------ commands
def cmd_derive():
    import sympy as sp
    n, k, g = sp.symbols("n kappa g", positive=True)
    au, av, H, u, v = sp.symbols("rho_u rho_v H u v")
    # ds^2 / r^2 = -H du dv + dOmega; xi = u d_u + v d_v, xi(r) = r, so u rho_u + v rho_v = 1; W = |grad r|^2 = 1 / P
    W = -4 * au * av / H
    V = H * u * v
    a = sp.Symbol("a")
    got = sp.simplify(V.subs(H, sp.solve(sp.Eq(W, 1 / sp.Symbol("P")), H)[0]).subs({au: a / u, av: (1 - a) / v}))
    verdict(sp.simplify(got + 4 * a * (1 - a) * sp.Symbol("P")) == 0, f"V = -xi^2 / r^2 = {got}, P = 1/|grad r|^2 = 1 + y/(n - 1)")

    q1, q2 = sp.symbols("q_u q_v")
    y = k * (q1 + q2) - q1 * q2
    A = (q2 - k) / (q2 - q1)
    c = y + n / 2 - 1
    d = sp.Matrix([-n / 2 * q2 - c * q1, A / (1 - A) * (n / 2 * q1 + c * q2)])
    static = {q1: 1, q2: -1}
    verdict(sp.simplify(d.subs(static)) == sp.zeros(2, 1), "the static solution q_u = 1, q_v = -1 is a fixed point")
    P = 1 if MUT == "factor" else 1 + y / (n - 1)
    limit = sp.simplify((-4 * A * (1 - A) * P).subs(static))
    verdict(sp.simplify(limit - (k**2 - 1) * n / (n - 1)) == 0, f"V far out: {sp.factor(limit)}")
    J = d.jacobian([q1, q2]).subs(static)
    # exponents along the outgoing ray, turned into powers of r on the static solution's own slices (the field constant): factor kappa / (kappa + 1)
    G = sp.Symbol("G")
    poly = sp.expand((G**2 - J.trace() * G + J.det()).subs(G, g * (k + 1) / k))
    want = (k**2 - 1) * g**2 + n * k**2 * g + (1 if MUT == "exponent" else 2) * n * k**2
    verdict(sp.simplify(poly * k**2 * (k - 1) / (k + 1) - want) == 0, f"exponent of the ripples: {want} = 0")
    a0 = A.subs(static)
    # on a slice of constant field a dln u = (1 - a) dln v; dln r = a dln u + (1 - a) dln v; along the ray dln r = (1 - a) dln v
    lu = (1 - a0) / a0
    ratio = sp.simplify((a0 * lu + (1 - a0)) / (1 - lu) / (1 - a0))
    verdict(sp.simplify(ratio - (k + 1) / k) == 0, "the same change of v/u takes (kappa + 1)/kappa times as much ln r on such a slice as on the ray")
    disc = sp.factor(sp.expand((n * k**2)**2 - 4 * (k**2 - 1) * 2 * n * k**2))
    verdict(sp.simplify(disc - n * k**2 * (8 - k**2 * (8 - n))) == 0, "discriminant n kappa^2 [8 - kappa^2 (8 - n)]: V ripples without end exactly when kappa^2 > 8/(10 - D)")


def cmd_count():
    worst, ok = 0.0, True
    for D in (3.05, 3.2, 3.5, 4.0, 6.0):
        kc = math.sqrt(8 / (10 - D))
        r = [ripples(kc * f, D) for f in (0.97, 1.2, 1.6)]
        c, below = [len(q) for q in r], exponent(kc * 0.97, D)
        ok &= c[0] <= 1 and abs(below.imag) < 1e-12 < abs(exponent(kc * 1.2, D).imag) and 2 <= c[1] <= c[2]
        print(f"D {D:g}: critical rate {kc:.4f}; pairs up to ln x = 14 at 0.97, 1.2 and 1.6 times it: {c}" + (f"; the one below it: x {math.exp(r[0][0][0]):.2f} and {math.exp(r[0][0][1]):.1f}, strength {r[0][0][2]:.1e}" if c[0] else ""))
    verdict(ok, "below the critical rate the exponent is real and at most one pair is left; above it several are found")
    for D, k in ((3.46268, 1.6), (3.46268, 2.5), (4.0, 2.0), (3.2, 1.3), (6.0, 2.5)):
        r, g = ripples(k, D), exponent(k, D)
        i = min(2, len(r) - 2)
        ratio, step = r[i + 1][2] / r[i][2], (r[i + 1][0] - r[i][0]) * (k + 1) / k
        f, s = math.exp(2 * math.pi * g.real / abs(g.imag)) if g.imag else 0.0, 2 * math.pi / abs(g.imag) if g.imag else 0.0
        worst = max(worst, abs(ratio / f - 1) if f else 9, abs(step / s - 1) if s else 9)
        print(f"D {D:g}, kappa {k}: {len(r)} pairs; ripple {i + 2} over ripple {i + 1} {ratio:.5f}, from the exponent {f:.5f}; spacing in ln r {step:.4f}, {s:.4f}")
    verdict(worst < 0.01, f"ratio and spacing of the ripples follow the exponent: largest miss {worst:.1e} (bar 0.01)")


class Metric:
    """-f du dv + r^2 dOmega of a core as functions of u, v > 0 (proper times left at the center): r = u X(ln(v/u)), f = 4 |r_u r_v| / |grad r|^2"""

    def __init__(self, kappa, D):
        n, (l, V, a, y, _) = D - 2, core(kappa, D, 9.0, 20001)
        # along the ray u = 1: d ln v = d ln r / (1 - a); near the center v = 1 - 2 r and more
        w = 1 / (1 - a)
        z = np.r_[0, np.cumsum((w[1:] + w[:-1]) / 2 * np.diff(l))]
        z += -2 * math.exp(l[0])
        i = slice(None, None, -1)
        self.lnX = make_interp_spline(z[i], l[i], k=5)
        self.lnf = make_interp_spline(z[i], (np.log(4 * np.abs(a * (1 - a)) * (1 + y / (n - 1))) + 2 * l - z)[i], k=5)
        self.range = z[-1], z[0]
        self.l, self.V = l, V

    def rhs(self, _, s):
        """A null geodesic with L = 1 by the Hamiltonian g^ab p_a p_b / 2; the parameter is the angle."""
        lu, lv, pu, pv = s
        z = lv - lu
        r = math.exp(lu + self.lnX(z))
        f, fz, xz = math.exp(self.lnf(z)), self.lnf(z, 1), self.lnX(z, 1)
        u, v = math.exp(lu), math.exp(lv)
        ru, rv = r / u * (1 - xz), r / v * xz
        k = 2 * pu * pv / f
        return [r * r * -2 * pv / f / u, r * r * -2 * pu / f / v, r * r * (k * fz / u + ru / r**3), r * r * (-k * fz / v + rv / r**3)]

    def start(self, l):
        """At rest in r/T at the place ln x = l of the ray u = 1: the direction is that of the scaling field, toward the collapse."""
        from scipy.optimize import brentq
        z = brentq(lambda z: self.lnX(z) - l, *self.range, xtol=1e-14)
        r, f, v = math.exp(l), math.exp(self.lnf(z)), math.exp(z)
        # du = -c, dv = -c v, f du dv = 1 / r^2, p_u = -f dv / 2, p_v = -f du / 2
        c = math.sqrt(1 / (r * r * f * v))
        return [0.0, z, f * c * v / 2, f * c / 2]

    def run(self, l, turns=12):
        stop = lambda t, s: min(s[1] - s[0] - self.range[0] - 0.05, self.range[1] - 1e-3 - (s[1] - s[0]))
        stop.terminal = True
        t = np.linspace(0, 2 * math.pi * turns, 200 * turns + 1)
        s = solve_ivp(self.rhs, (0, t[-1]), self.start(l), method="DOP853", rtol=1e-11, atol=1e-12, t_eval=t, events=stop)
        return s.t / 2 / math.pi, self.lnX(s.y[1] - s.y[0])


def cmd_rays():
    kappa, D = 2.0, 3.2
    M, (dip, hump, _), out = Metric(kappa, D), ripples(kappa, D)[0], []
    if MUT == "factor":
        print("V without the factor 1 + y/(n - 1) puts the first dip at x = %.4f and the first hump at %.4f" % (math.exp(dip), math.exp(hump)))
    print(f"kappa {kappa}, D {D}: first dip of V at x = {math.exp(dip):.5f}, first hump at {math.exp(hump):.5f}")
    ends = {}
    for name, l in (("dip", dip), ("hump, 1 % inside", hump + math.log(0.99)), ("hump, 1 % outside", hump + math.log(1.01)), ("between", (dip + 2 * hump) / 3), ("dip, 2 % outside", dip + math.log(1.02))):
        t, x = M.run(l)
        ends[name] = t, x
        out += [dict(ray=name, turns=float(a), x=float(math.exp(b))) for a, b in list(zip(t, x))[::20]]
        print(f"  start {name}: x = {math.exp(l):.4f}; after {t[-1]:.1f} turns x between {math.exp(x.min()):.5f} and {math.exp(x.max()):.5f}")
    stay = np.abs(ends["dip"][1] - dip).max()
    inside, outside = ends["hump, 1 % inside"][1], ends["hump, 1 % outside"][1]
    l0, V = M.l, M.V
    verdict(stay < 1e-6 and ends["dip"][0][-1] > 11.9, f"a ray on the dip stays there for 12 turns, within {stay:.1e} in ln x (bar 1e-6)")
    verdict(inside.min() < dip - 0.1 and outside.max() > hump + 0.5, "a ray 1 % inside the hump falls in past the dip, one 1 % outside it goes out")
    # energy: V + (dy/dtau)^2 V^-1... at a turning point V is what it was at the start
    t, x = ends["between"]
    turn = x.min()
    a, b = np.interp(x[0], l0, V), np.interp(turn, l0, V)
    verdict(abs(a / b - 1) < 1e-5 and x.max() < hump and abs(x.max() - x[0]) < 1e-5, f"a ray between them swings between two places of equal V: {a:.7f} and {b:.7f}")
    # small swings: the angle of one swing is 2 pi / sqrt(-K), K = -(sqrt V)'' / sqrt V
    t, x = ends["dip, 2 % outside"]
    s = make_interp_spline(t, x - dip, k=5)
    z = [q for q in s.derivative().roots() if 0.01 < q < t[-1] - 0.01] if hasattr(s, "roots") else None
    from scipy.interpolate import InterpolatedUnivariateSpline
    z = InterpolatedUnivariateSpline(t, x - dip, k=3).roots()
    period = 2 * (z[-1] - z[0]) / (len(z) - 1)
    l, V, a, _, slope = core(kappa, D, 9.0, 20001)
    i = np.argmin(np.abs(l - dip))
    dy = np.sqrt(V) / 2 / -(1 - a)                          # d(distance) / d ln x along the ray, over the slope's own convention
    K = -np.gradient(slope, l)[i] / dy[i] / math.sqrt(V[i])
    verdict(K < 0 and abs(period * math.sqrt(-K) - 1) < 0.01, f"a small swing takes {period:.4f} turns; the curvature at the dip, K = {K:.4f}, gives {1 / math.sqrt(-K) if K < 0 else float('nan'):.4f} (bar 1 %)")
    if not MUT:
        write("core_rings_rays.csv", out)


def cmd_rates():
    from rt_shoot_check import unpack
    out = []
    for k, q in STATES.items():
        for D, f in sorted(q.items()):
            D_, mu, M, _, cen, _, _ = unpack(os.path.join(KW["raw2"], f))
            assert abs(D_ - D) < 1e-9
            h = 2 * math.pi * (mu + np.mean(cen[1]) / 2)
            t = 2 * np.pi * np.arange(8192) / 8192
            c = np.fft.fft(cen[2] * np.exp(-1j * np.pi * np.arange(M) / M)) / M
            psi = (np.exp(1j * np.multiply.outer(t, np.fft.fftfreq(M, 1 / M) + 0.5)) @ c).real / 2
            out.append(dict(solution=k, D=D, half_period=h, mean_rate=float(np.abs(psi).mean() * 2 * math.pi / h)))
            print(f"S{k} D {D:.5f}: half period {h:.4f}, mean rate {out[-1]['mean_rate']:.4f}")
    write("core_rings_rates.csv", out)


def mean_rate(k, D):
    """Mean rate and half period of solution k at D, a polynomial through the nearest three states."""
    q = sorted((r for r in rows("core_rings_rates.csv") if int(r["solution"]) == k), key=lambda r: abs(float(r["D"]) - D))[:3]
    d = [float(r["D"]) for r in q]
    w = [math.prod((D - b) / (a - b) for b in d if b != a) for a in d]
    return sum(c * float(r["mean_rate"]) for c, r in zip(w, q)), sum(c * float(r["half_period"]) for c, r in zip(w, q))


def cmd_ends():
    out = []
    for (k, m), D in sorted(ENDS.items(), key=lambda a: (a[0][1], a[0][0])):
        kappa, h = mean_rate(k, D)
        r = ripples(kappa, D)
        out.append(dict(solution=k, pair=m, D=D, half_period=h, mean_rate=kappa, critical_rate=math.sqrt(8 / (10 - D)), rings_x=" ".join(f"{math.exp(q):.3f}" for q in r[m][:2]), strength=float(r[m][2])))
        print(f"solution {k}, pair {m}, D {D}: half period {h:.3f}, mean rate {kappa:.3f} (critical {out[-1]['critical_rate']:.3f}), ripple {m + 1} at x {out[-1]['rings_x']}, strength {r[m][2]:.4g}")
    fall = all(a["strength"] > b["strength"] for a, b in zip(out, out[1:]) if a["pair"] == b["pair"])
    verdict(all(r["mean_rate"] > r["critical_rate"] for r in out) and fall, "at every end the mean core has that ripple, and for each pair it is weaker the longer the period")
    write("core_rings_ends.csv", out)


# (solution, pair, D, file in choptuik-large-d-raw2, starts (xi, y) of its two rings at t = 0): ring_end_rings.csv, ring_map_above.csv,
# ring_map_above_lower.csv, ring_resonance_s4_pairs.csv, hidden_horizon_rings.csv
PLACES = (
    (1, 0, 3.44970703125, "I1335-lightpage/states/s1_3.44970703125.rts", ((0.34074, -0.71814), (0.39662, -1.12281))),
    (2, 0, 3.73125, "I1335-lightpage/states/s2_3.73125.rts", ((0.28630823, -0.52899931), (0.32392014, -0.83339548))),
    (3, 0, 3.85, "I1335-lightpage/states/s3_3.85.rts", ((0.19876157, -0.19177408), (0.23457373, -0.56372350))),
    (4, 0, 3.9, "I1326-low4-mm5/s4walk/fine128b/3.9.rts", None),
    (2, 1, 3.3375, "I1335-lightpage/states/s2_3.3375.rts", ((0.23405975, -1.18212353), (0.22424391, -1.02874356))),
    (3, 1, 3.45, "I1335-lightpage/states/s3_3.45.rts", None),
    (3, 2, 3.22, "I1335-lightpage/states/s3_3.22.rts", ((0.15892761, -1.68572624), (0.11943426, -0.49280244))),
    (4, 1, 3.3, "I1326-s4low-win2/walk/M192/3.3.rts", ((0.17897261, -2.26502242),)),
    (4, 2, 3.3, "I1326-s4low-win2/walk/M192/3.3.rts", ((0.14668772, -1.74624494), (0.09829960, -0.07538137))),
)


def cmd_place():
    import hidden_horizon as H
    os.makedirs(KW["bg"], exist_ok=True)
    out = []
    for k, m, D, f, starts in PLACES:
        p = os.path.join(KW["bg"], f"place_s{k}_{D:g}.npz")
        if not os.path.exists(p):
            H.sample(os.path.join(KW["raw2"], f), p)
        bg = H.BG(p)
        if starts is None and m == 0:
            starts = [(float(r["x_re"]), float(r["y_re"])) for r in rows("hidden_horizon_rings.csv") if int(r["solution"]) == k and abs(float(r["D"]) - D) < 1e-9]
        if starts is None:
            starts = sorted({(round(float(r["x_re"]), 8), round(float(r["y_re"]), 8)) for r in rows("ring_map_above_lower.csv") if int(r["solution"]) == k and abs(float(r["D"]) - D) < 1e-9})
        r = ripples(H_rate(bg), D)
        for z in starts:
            w = H.ring(bg, z, steps=400)
            if w is None or any(q["solution"] == k and q["pair"] == m and abs(q["trace"] - w["trace"].real) < 1e-3 * abs(w["trace"]) for q in out):
                continue
            path = []
            H.run(bg, np.array([[w["x"]], [w["y"]]]), 0.0, 400, path)
            t, x = np.array([q[0] for q in path]), np.array([q[1][0].real for q in path])
            u = np.array([(bg.lnr(a, b) - bg.lnT(a - math.log1p(b) / bg.mu)).real for a, b in zip(t, x)])
            out.append(dict(solution=k, pair=m, D=D, trace=float(w["trace"].real), least=float(math.exp(u.min())), mean=float(math.exp(u.mean())), largest=float(math.exp(u.max())),
                            dip=float(math.exp(r[0][0])), hump=float(math.exp(r[0][1])), own_ripple_dip=float(math.exp(r[m][0])),
                            ripples_x=" ".join(f"{math.exp(v):.4g}" for a in r[:3] for v in a[:2])))
            q = out[-1]
            print(f"solution {k}, pair {m}, D {D:g}, trace {q['trace']:.3f}: r/T_u {q['least']:.3f} to {q['largest']:.3f}, mean {q['mean']:.3f}; mean core: first ripple {q['dip']:.3f} to {q['hump']:.3f}, ripple {m + 1} from {q['own_ripple_dip']:.3g}", flush=True)
    verdict(all(q["dip"] * 0.9 < q["mean"] < q["hump"] for q in out), "the mean place of every ring lies between the first dip (less 10 %) and the first hump of the mean core")
    verdict(all(q["largest"] < q["own_ripple_dip"] for q in out if q["pair"]), "no ring of a further pair comes near the core's ripple of the same number")
    write("core_rings_place.csv", out)


def H_rate(bg):
    t = 2 * np.pi * np.arange(2048) / 2048
    return float(np.mean([abs(bg.at(a, 0.0, "Q")["Q"][0]) for a in t]) * 4 * np.pi / bg.Delta)


def cmd_slopes():
    out = []
    for r in rows("hidden_horizon_omega.csv"):
        D, h, k = float(r["D"]), float(r["half_period"]), float(r["mean_rate"])
        l, _, _, _, s = core(k, D, 8.0)
        s = np.where(l > -2.5, s, -np.inf)
        i = int(np.argmax(s))
        top = float(s[i]) * (0.5 if MUT == "slope" else 1)
        out.append(dict(solution=r["solution"], D=D, half_period=h, mean_rate=k, omega_least=float(r["omega_least"]), core_slope=top, place_x=float(math.exp(l[i])), reversal_adds=float(r["omega_least"]) + h * top, w0=float(r["w0"])))
    for q in out:
        print(f"S{q['solution']} D {q['D']:.5f}: half period {q['half_period']:.4f}, omega_least {q['omega_least']:+.4f}, half period x slope {q['half_period'] * q['core_slope']:.4f} at x {q['place_x']:.3f}, sum {q['reversal_adds']:.4f}")
    spread = {}
    for D in (4.0, 5.0, 6.0):
        near = {k: min((q for q in out if q["solution"] == k), key=lambda q: abs(q["D"] - D)) for k in "2345"}
        v = [q["reversal_adds"] for q in near.values() if abs(q["D"] - D) < 0.08]
        spread[D] = max(v) / min(v) - 1
        print(f"D {D:g}: what the reversal adds, solutions 2 and up: {', '.join(f'{a:.3f}' for a in v)}")
    verdict(max(spread.values()) < 0.08, f"at D 4, 5, 6 it agrees between solutions 2 and up within {max(spread.values()):.3f} (bar 0.08)")
    if not MUT:
        write("core_rings_slopes.csv", out)


def cmd_plot():
    import data_graphs as G
    import solution_colors
    C, svgfile = solution_colors.ramp([1, 2, 3, 4, 5]), os.path.join(HERE, "core_rings.svg")
    drop, kappa, D = MUT == "drop", 2.0, 3.2
    l, V, *_ = core(kappa, D, 12.0)
    rings, lie = ripples(kappa, D, 12.0), rows("core_rings_place.csv")
    dots = [(q, k) for a, b, _ in rings[:4] for q, k in ((a, 0), (b, 1))]
    marks = [(int(r["solution"]), int(r["pair"]), float(r["D"]), float(r["least"]), float(r["mean"]), float(r["largest"])) for r in lie]
    if "check" in KW and not drop:
        text = open(svgfile).read()
    else:
        svg = G.Svg(1000, surface="#ffffff")
        svg.text(16, 32, "A self-similar core that never reverses has light rings without end", size=20, fill=G.INK, weight=700)
        svg.text(16, 54, "Light circles where the curve is level. Each ripple holds a stable ring (dip) and an unstable one (hump), and is weaker than the last.", size=13.5, fill=G.INK)
        top = 108
        svg.text(76, top - 14, "1. The ripples, D = 3.2, field rate 2 at the center (height over the value far out)", size=16, fill=G.INK, weight=700)
        lo, hi, far = -1.6, 12.0, far_value(kappa, D)
        y = lambda v: math.copysign(math.log10(1 + abs(v) / 1e-7), v)      # both signs on one logarithmic axis, linear below 1e-7
        X, Y = G.axes(svg, 76, top, 880, 300, (lo, hi), (y(-1.2), y(1.2)), "distance from the center, ln (r / time left)", "V over its value far out, minus 1", xfmt=lambda v: f"{v:g}",
                      yfmt=lambda v: "0" if abs(v) < 1e-9 else f"{'−' if v < 0 else ''}1e{abs(v) - 7:.0f}")
        m = (l > lo) & (V / far - 1 < 1.2)
        q = np.flatnonzero(m)[::40]
        svg.add(f'<polyline fill="none" stroke="{G.INK}" stroke-width="2.4" points="{" ".join(f"{X(l[i]):.1f},{Y(y(V[i] / far - 1)):.1f}" for i in q)}"/>')
        for a, k in dots[1 if drop else 0:]:
            v = np.interp(a, l, V) / far - 1
            svg.add(f'<circle class="r" cx="{X(a):.1f}" cy="{Y(y(v)):.1f}" r="7" fill="{C[2] if k == 0 else C[4]}" stroke="{G.INK}" stroke-width="1.5"><title>{"dip" if k == 0 else "hump"} at x {math.exp(a):.3f}: {v:.3g}</title></circle>')
        svg.add(f'<circle cx="{X(6.6):.1f}" cy="{top + 24}" r="7" fill="{C[2]}" stroke="{G.INK}" stroke-width="1.5"/>')
        svg.text(X(6.6) + 14, top + 29, "stable light ring", size=14, fill=G.INK)
        svg.add(f'<circle cx="{X(9.1):.1f}" cy="{top + 24}" r="7" fill="{C[4]}" stroke="{G.INK}" stroke-width="1.5"/>')
        svg.text(X(9.1) + 14, top + 29, "unstable light ring", size=14, fill=G.INK)
        top += 300 + 104
        svg.text(76, top - 14, "2. The rings of solutions that reverse all lie in the first ripple", size=16, fill=G.INK, weight=700)
        groups = sorted({(m, k, d) for k, m, d, *_ in marks})
        X, _ = G.axes(svg, 232, top, 724, 26 * len(groups) + 40, (0.08, 300, "log"), (0, 1), "distance from the center, r / time left", "one row per pair of rings", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
        for i, (m, k, d) in enumerate(groups):
            y0 = top + 32 + 26 * i
            svg.text(40, y0 + 5, ("Choptuik's solution" if k == 1 else f"solution {k}") + f", D = {d:.2f}", size=13, fill=G.INK)
            q = [r for r in lie if (int(r["pair"]), int(r["solution"]), float(r["D"])) == (m, k, d)]
            for j, v in enumerate(map(float, q[0]["ripples_x"].split())):
                if v < 300:
                    svg.line(X(v), y0 - 9, X(v), y0 + 9, C[2] if j % 2 == 0 else C[4], 3)
            for r in q:
                svg.line(X(float(r["least"])), y0, X(float(r["largest"])), y0, G.INK_SOFT, 2)
            for r in q:
                svg.add(f'<circle class="e" cx="{X(float(r["mean"])):.1f}" cy="{y0}" r="5.5" fill="{G.INK}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, pair {m}, D {d:g}: {float(r["mean"]):.4f}</title></circle>')
        y0 = top + 26 * len(groups) + 40 + 62
        svg.add(f'<circle cx="46" cy="{y0}" r="5.5" fill="{G.INK}"/>')
        svg.text(58, y0 + 5, "a light ring of the solution: mean place, line from least to largest", size=13.5, fill=G.INK)
        svg.line(520, y0 - 9, 520, y0 + 9, C[2], 3)
        svg.line(528, y0 - 9, 528, y0 + 9, C[4], 3)
        svg.text(538, y0 + 5, "stable and unstable ring of a core that never reverses", size=13.5, fill=G.INK)
        h = G.footnote(svg, ["solver/newmath/core_rings.py, core_rings_place.csv, #1335"], None, ["panel 1: the core's equations, integrated; panel 2: numerical evidence, core at the solution's mean rate"], y0 + 36, "https://github.com/nmoinvaz/choptuik-large-d")
        text = svg.finish(h)
    if "check" in KW or drop:
        a, b = len(re.findall('class="r"', text)), len(re.findall('class="e"', text))
        named = sum(f"solution {k}, pair {m}, D {d:g}: {v:.4f}" in text for k, m, d, _, v, _ in marks)
        verdict(a == len(dots) and b == len(marks) and named == len(marks), f"{a} of {len(dots)} rings of the core and {b} of {len(marks)} rings of the solutions in the picture, {named} with their values")
        return
    with open(svgfile, "w") as f:
        f.write(text)
    print(svgfile)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if "cmd_" + cmd not in globals():
        sys.exit(__doc__)
    globals()["cmd_" + cmd]()
    print("FAILED" if BAD else "all checks passed")
    sys.exit(1 if BAD else 0)
