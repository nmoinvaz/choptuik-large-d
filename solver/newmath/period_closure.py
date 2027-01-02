#!/usr/bin/env python3
"""Linear perturbations of the static patches between the reversals, and what they say about the periods (notes/PERIOD_CLOSURE.md, #1326).

n = D - 2, s = sqrt(n+1), w0 = 2 arcoth s, h = half a period, mu = n h/(2 w0), m^2 = 2 - n/4. The core sits at the distance b from the
boost's fixed point at a reversal, read from the largest |sqrt2 phi| at the center (reversal_chain.py). The rule under test:
    [arg H1_mu(m b) + pi mu] / (2 pi) = k + c(D).

Run from the repository's root as `python3 solver/newmath/period_closure.py CMD`. A CMD exits 1 when a bar is missed.

  passage [--mutate=zero]            the closed form of a perturbation's passage through one exact reversal, against the linearized field equations
  slow    [--mutate=static]          sympy: a slow change of the core's rate dies outward
  states  DIR...                     period and center size of each accepted state of solutions 2 to 5, D 3.25 to 7.6, into period_closure.csv
  rule    [--mutate=mass|cone|boost|place]  the rule on those states, and the step it gives from the center's rate
  beyond  [--mutate=mass|cone]       the rule on solutions 5 to 7, new to it but for solution 5 at D 6 and 7 (center_size.csv, rest_least.csv), and the step of the
                                     period against 8 w0/n at D 6 and 7, with a forecast for solution 8
  forecast                           solution 5 at D 5 and 4, not solved yet: its size at the center from its period
  limit                              large D: the known law's rate at the center tends to f = coth f; what one solution adds above D 8
  spacing DIR [--mutate=mass]        the perturbation in the static region: are its zeros half a turn apart? Exits 1: at D 3.5 they miss the bar
  offset  DIR                        its phase against the wave that is regular at the light cone: is it the same for each solution, within 0.03 of a turn?
  corner                             a second condition that was tried. Exits 1: it fails
  plot    [--check]                  period_closure.svg from period_closure.csv

DIR holds the raw folders that reversal_core.py lists; `states` takes several. Float64. Needs numpy, scipy, sympy, and for the state readers
mpmath, gmpy2 and multidouble."""
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV, SVG = os.path.join(HERE, "period_closure.csv"), os.path.join(HERE, "period_closure.svg")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
FIELDS = ["table", "D", "solution", "at", "name", "value"]
TABLES = ("state", "rule", "step", "zero", "beyond")
LOW_BAR, HIGH_BAR, SPLIT = 0.025, 0.05, 5.5  # largest |step - 1| of the rule, below and above D = SPLIT

argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import reversal_chain as chain  # noqa: E402
sys.argv = argv


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


def rows_of(table):
    return [r for r in csv.DictReader(open(CSV)) if r["table"] == table]


def save(table, rows):
    old = [r for r in csv.DictReader(open(CSV)) if r["table"] != table] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(old + [dict(zip(FIELDS, (table,) + r)) for r in rows], key=lambda r: TABLES.index(r["table"])))


def patch(D):
    n = D - 2
    return n, math.sqrt(n + 1), 2 * math.atanh(1 / math.sqrt(n + (0.5 if MUT == "boost" else 1))), 2.0 if MUT == "mass" else 2 - n / 4


# one reversal

def scatter(n, K, X=8.0):
    """How a perturbation of y passes the exact reversal: the matrix on (e^(-i Om chi), e^(i Om chi)), from the linearized field equations.
    a = ln r^n, g = sqrt2 n phi and the conformal factor carry e^(ik theta), k = K + is/2; delta y = -(a'' + k^2 a) on a static patch."""
    from scipy.integrate import solve_ivp
    s = math.sqrt(n + 1)
    k, Om = K + 0.5j * s, np.sqrt(complex(K * K - 2 + n / 4))

    def rhs(c, z):
        T = math.tanh(c)
        a, a1, g, g1, v = z
        v1 = (1j * k * a1 - (1j * k * a * T + s * a1) / n - 1j * k * v * T + (-1j * k * g * s * T - g1) / n) / s
        a2 = k * k * a + 2 * (s * 1j * k * a + T * a1) / n + 2 * (1j * k * v * s + v1 * T) + 2 * (1j * k * g + s * T * g1) / n
        g2 = -k * k * g - 1j * k * a + s * 1j * k * g + s * T * a1 - T * g1
        return [a1, a2, g1, g2, v1]

    def ripple(c, z):
        return -(rhs(c, z)[1] + k * k * z[0])

    def constraint(z):
        return ripple(-X, z) + 2 * s * 1j * k * z[0] + 2 * math.tanh(X) * z[1] - 2 * n * z[4]

    def waves(z, middle, side):
        c = np.linspace(middle - 1.2, middle + 1.2, 25)
        y = np.array([ripple(ci, z(ci)) for ci in c])
        M = np.column_stack([np.exp(-side * c / 2 - 1j * Om * c), np.exp(-side * c / 2 + 1j * Om * c),
                             np.exp(-2 * side * c + 1j * k * c), np.exp(-2 * side * c - 1j * k * c)])  # the last two: change of coordinates
        size = np.abs(M).max(0)
        return (np.linalg.lstsq(M / size, y, rcond=None)[0] / size)[:2]

    rng, before, after = np.random.default_rng(1), [], []
    for _ in range(2):
        z = np.append(rng.normal(size=4) + 1j * rng.normal(size=4), 0)
        at0 = constraint(z)
        z[4] = -at0 / (constraint(z + np.array([0, 0, 0, 0, 1])) - at0)
        f = solve_ivp(rhs, (-X, X), z, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True).sol
        before.append(waves(f, 1.2 - X, -1))
        after.append(waves(f, X - 1.2, 1))
    return np.array(after).T @ np.linalg.inv(np.array(before).T), Om


def through(Om):
    from scipy.special import gamma
    c = 1.4 if MUT == "zero" else 1.5
    return gamma(1 - 1j * Om) * gamma(-1j * Om) / gamma(0.5 - 1j * Om)**2 * (c + 1j * Om) / (c - 1j * Om)


def passage():
    worst = 0.0
    for n in (1.4, 2.0, 3.0, 4.0):
        for K in (1.3, 1.5, 2.0, 1.0 + 0.5j):
            M, Om = scatter(n, K)
            miss = [abs(M[0, 0] / through(Om) - 1)]
            text = f"n {n:g} K {K}: frequency {complex(Om):.4f}, passes with {complex(M[0, 0]):.5f}, off the closed form by {miss[0]:.1e}"
            if K in (1.3, 1.5):  # the reflected part is too small to read at higher frequency
                miss.append(abs(M[0, 1] * np.sinh(np.pi * Om) / 1j - 1))
                text += f"; the reflected part off i/sinh(pi Om) by {miss[1]:.1e}"
            worst = max(worst, *miss)
            print(text)
    return 0 if verdict(worst < 0.02, f"the closed form holds within 0.02, worst {worst:.1e}") else 1


def slow():
    import sympy as sp
    g, lam, sig, n, F = sp.symbols("gamma lambda sigma n F")
    ripple = g**2 + n * g + 2 * n - sig**2  # e^(sigma |sqrt2 phi|) r^gamma on the static patch
    poly = sp.Poly(sp.expand((-F**2 * ripple).subs(sig, (lam + g) / F)), g)  # T^(-lambda) (r/T)^gamma, |sqrt2 phi| = -F ln T
    a, b, c = (-q for q in poly.all_coeffs())
    if MUT == "static":
        a = sp.expand(a + 2)
    ok = verdict(sp.expand(a - (F**2 - 1)) == 0 and sp.expand(b - (n * F**2 - 2 * lam)) == 0 and sp.expand(c - (2 * n * F**2 - lam**2)) == 0,
                 "gamma: (F^2-1) gamma^2 + (n F^2 - 2 lambda) gamma + 2 n F^2 - lambda^2 = 0. For F > 1 both real parts are negative when lambda^2 < 2 n F^2 and lambda < n F^2/2")
    disc = sp.factor(sp.expand(b**2 - 4 * a * c) / (4 * F**2))
    ok &= verdict(sp.expand(disc - ((lam - n / 2)**2 - (2 - n / 4) * n * (F**2 - 1))) == 0, f"discriminant/(4 F^2) = {disc}")
    return 0 if ok else 1


# the rule

def argument(mu, z):
    """arg H1_mu(z), continuous, -pi/2 at z = 0"""
    from scipy.special import jv, yv
    x = np.linspace(0.3 * min(mu, z), z, 4000)
    a = np.unwrap(np.arctan2(yv(mu, x), jv(mu, x)))
    return a[-1] - a[0] - math.pi / 2


def turns(D, h, size):
    n, s, w0, m2 = patch(D)
    mu, b = n * h / 2 / w0, chain.distance(size, 2 * h, D) * (s / math.sqrt(n) if MUT == "place" else 1)
    return (argument(mu, math.sqrt(m2) * b) + (0 if MUT == "cone" else math.pi * mu)) / (2 * math.pi)


def step_from_rate(D, f):
    """the step of h that the rule asks for between high solutions, when each adds the mean center rate f"""
    n, s, w0, m2 = patch(D)
    z = math.sqrt(m2 * (f * f - 1))
    if z * w0 <= 1:
        return 4 * w0 / n
    return 2 * math.pi / (n / 2 * (math.sqrt(z * z - 1 / w0**2) + (math.pi - math.acos(1 / w0 / z)) / w0))


def states(dirs):
    Q, rt_limit, rs = chain.modules()
    known = []
    for f in glob.glob(os.path.join(ROOT, "hp", "data", "points_rt_*.csv")) + [os.path.join(ROOT, "hp", "data", "solutions_all_D.csv")]:
        known += [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(f))]
    best = {}
    for path in sorted(p for d in dirs for p in glob.glob(os.path.join(d, "**", "*.rts"), recursive=True)):
        if os.path.basename(path).startswith(("start", "pre", "rough", "suspect")) or "/probe/" in path or "/controls/" in path:
            continue
        try:
            st = rt_limit.load_state(path)
        except (AssertionError, ValueError, IndexError, KeyError):
            continue
        ks = [k for k, D, De in known if abs(D - st["D"]) < 1e-6 and abs(De - st["Delta"]) < 2e-5]
        if not ks and ("/s4walk/" in path or "I1326-s4low-win2/" in path):
            ks = [4]
        key = (round(st["D"], 6), ks[0]) if ks else None
        if key and 2 <= key[1] <= 5 and 3.25 <= key[0] <= 7.6 and (key not in best or best[key]["M"] < st["M"]):
            best[key] = st
    rows = []
    for (D, k), st in sorted(best.items()):
        size = float(np.abs(chain.anti(rs.fourier(st["f"]["d4"][0.0], 2 * np.pi * np.arange(chain.NQ) / chain.NQ, True) / 2)).max())
        rows += [(f"{D:g}", k, "", "period", f"{st['Delta']:.10g}"), (f"{D:g}", k, "", "size", f"{size:.8g}"), (f"{D:g}", k, "", "harmonics", st["M"])]
    save("state", rows)
    print(f"{len(best)} states")
    return 0


def solved():
    out = {}
    for r in rows_of("state"):
        out.setdefault((float(r["D"]), int(r["solution"])), {})[r["name"]] = float(r["value"])
    return {key: (v["period"] / 2, v["size"]) for key, v in sorted(out.items())}


def rule():
    from scipy.optimize import brentq
    S, rows, steps, ok = solved(), [], [], {True: [], False: []}
    count = {key: turns(key[0], *v) for key, v in S.items()}
    rows = [(f"{D:g}", k, "", "turns_minus_k", f"{t - k:.5f}") for (D, k), t in count.items()]
    print("D       solution  one solution adds   step of h: solved, from the rate, from the size   size at the center: solved, from the period, from the mean rate of solution k   rate f")
    for (D, k), (h, size) in S.items():
        if (D, k + 1) not in S:
            continue
        h2, size2 = S[D, k + 1]
        one, f = count[D, k + 1] - count[D, k], 2 * (size2 - size) / (h2 - h)
        ok[D < SPLIT].append(abs(one - 1))
        given = step_from_rate(D, f)
        try:
            from_period = brentq(lambda a: turns(D, h2, a) - count[D, k] - 1, h2 / 2 * 1.0001, 40)
        except ValueError:
            from_period = math.nan
        try:
            from_size = brentq(lambda x: turns(D, x, size2) - count[D, k] - 1, 1.02 * h, 1.999 * size2) - h
        except ValueError:
            from_size = math.nan
        steps += [(f"{D:g}", k + 1, "", nm, f"{v:.6g}") for nm, v in
                  (("one_solution_adds", one), ("step_of_h", h2 - h), ("step_from_rate", given), ("size", size2), ("size_from_period", from_period), ("rate_added", f), ("step_from_size", from_size), ("size_from_mean_rate", size * h2 / h))]
        print(f"{D:<7g} {k} to {k + 1}    {one:.4f}              {h2 - h:.4f}  {given:.4f} ({100 * (given / (h2 - h) - 1):+.1f} %)  {from_size:.4f} ({100 * (from_size / (h2 - h) - 1):+.1f} %)         {size2:.4f}  {from_period:.4f} ({100 * (from_period / size2 - 1):+.2f} %)  ({100 * (size * h2 / h / size2 - 1):+.2f} %)              {f:.4f}")
    if MUT is None:
        save("rule", rows)
        save("step", steps)
    good = max(ok[True]) < LOW_BAR and max(ok[False]) < HIGH_BAR
    return 0 if verdict(good, f"each further solution adds one turn: largest miss {max(ok[True]):.3f} below D {SPLIT} (bar {LOW_BAR}), {max(ok[False]):.3f} from there to 7.6 (bar {HIGH_BAR})") else 1


def beyond():
    """turns added by solutions 5 to 7 and, where the rule gives the step alone, how the solved steps close in on it"""
    S, P, rows, miss = {}, {}, [], {True: [0.0], False: [0.0]}
    for r in csv.DictReader(open(os.path.join(HERE, "center_size.csv"))):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7:
            S[float(r["D"]), int(r["solution"])] = float(r["h"]), float(r["A"])
    for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))):
        h = float(r["half_period"])
        S.setdefault((float(r["D"]), int(r["solution"])), (h, h * float(r["mean_rate"]) / 2))
    for D in (4.0, 4.5, 5.0, 6.0, 7.0):
        for k in range(4, 7):
            if (D, k) in S and (D, k + 1) in S:
                one = turns(D, *S[D, k + 1]) - turns(D, *S[D, k])
                miss[D < SPLIT].append(abs(one - 1))
                rows.append((f"{D:g}", k + 1, "", "one_solution_adds", f"{one:.5f}"))
                print(f"D {D:g}, {k} to {k + 1}: {one:.5f} turns")
    for r in csv.DictReader(open(os.path.join(HERE, "flow_period.csv"))):
        P[float(r["D"]), int(r["solution"])] = float(r["period"])
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf":
            P.setdefault((float(r["D"]), int(r["solution"])), float(r["Delta"]))
    for r in csv.DictReader(open(os.path.join(HERE, "flow_seven.csv"))):
        P[float(r["D"]), 7] = float(r["period"])
    closer = True
    for D in (6.0, 7.0):
        n, s, w0, _ = patch(D)
        below = [8 * w0 / n - P[D, k + 1] + P[D, k] for k in range(2, 7)]
        closer = closer and all(0 < b < a for a, b in zip(below, below[1:]))
        rows += [(f"{D:g}", k, "", "step_below_formula", f"{b:.6f}") for k, b in zip(range(3, 8), below)]
        print(f"D {D:g}: 8 w0/n = {8 * w0 / n:.6f}, solved steps below it from 2 to 3 up to 6 to 7: " + " ".join(f"{b:.5f}" for b in below)
              + f"; solution 8 if the last factor stays: {P[D, 7] + 8 * w0 / n - below[-1]**2 / below[-2]:.4f}")
    if MUT is None:
        save("beyond", rows)
    a = verdict(max(miss[True]) < LOW_BAR and max(miss[False]) < HIGH_BAR, f"solutions 5 to 7 add one turn each: largest miss {max(miss[True]):.3f} below D {SPLIT} (bar {LOW_BAR}), {max(miss[False]):.3f} at D 6 and 7 (bar {HIGH_BAR})")
    return 0 if verdict(closer, "at D 6 and 7 every further step lies closer to 8 w0/n, from below") and a else 1


def forecast():
    """Solution 5 below D 6, before it is solved: the size at the center from the period P. The constants continue those of solutions 2 to 4 by eye."""
    from scipy.optimize import brentq
    S = solved()
    for D, c, dc, P in ((5.0, 0.426, 0.004, 13.80), (4.0, 0.310, 0.002, 18.81)):
        at = lambda p, c5: brentq(lambda a: turns(D, p / 2, a) - 5 - c5, p / 4 * 1.0001, 40)
        a, h4, a4 = at(P, c), *S[D, 4]
        print(f"D {D:g}: size {a:.4f} {at(P + 0.05, c) / 0.1 - at(P - 0.05, c) / 0.1:+.3f} (P - {P}), +- {at(P, c + dc) - a:.4f}; at that P solution 5 adds the rate {2 * (a - a4) / (P / 2 - h4):.4f}")
    return 0


def limit():
    """F and b0 of the law of notes/EVEN_SPACING.md section 7: the size at the center over the size on the cone is ln(2/b0)/(F/2)"""
    from scipy.optimize import brentq
    u = brentq(lambda x: x - 1 / math.tanh(x), 1.1, 1.3)
    law = [(float(r["x"]), float(r["F"]), math.log(2 / math.tanh(float(r["b0"])))) for r in csv.DictReader(open(os.path.join(ROOT, "solver", "inner_conv", "data", "limit_second.csv")))]
    for (xa, Fa, la), (x, F, big) in zip(law, law[1:]):
        if x > 1:
            print(f"k/n {x:.3f}: center over cone {2 * big / F:.4f}, added by one more solution {2 * (big - la) / (F - Fa):.4f}")
    known = {(float(r["D"]), int(r["solution"])): float(r["Delta"]) / 2 for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))) if r["best"] == "1"}
    for D in (8.5, 10.0, 20.0):
        n, s, w0, _ = patch(D)
        ks = [k for d, k in sorted(known) if d == D and k > 2 and (D, k + 1) in known]
        print(f"D {D:g}: pi mu alone, turns added by one solution: " + ", ".join(f"{n / w0 / 4 * (known[D, k + 1] - known[D, k]):.4f} ({k} to {k + 1})" for k in ks))
    last = 2 * (law[-1][2] - law[-2][2]) / (law[-1][1] - law[-2][1])
    return 0 if verdict(abs(last / u - 1) < 0.01, f"equal sizes of the two waves at the core give f = coth f = {u:.6f}; the law gives {last:.4f} at k/n = 5") else 1


def corner():
    """The perturbation's size at the core's reversal set equal to its size where two reversal lines meet, outside the light cone"""
    from scipy.optimize import brentq
    want, bad = {3.4: 2.2746, 4.0: 1.9539, 5.0: 1.6313, 6.0: 1.4628}, 0
    for D, solved_f in want.items():
        n, s, w0, m2 = patch(D)
        mu, m, z1 = 1 / w0, math.sqrt(m2), math.sqrt(m2 * n) / s

        def miss(B):
            eta, z = math.asinh(1 / B) - w0 / 2, m * B
            grow = mu * math.acosh(mu / z) - math.sqrt(mu * mu - z * z) if z < mu else 0
            return -mu * eta + math.sqrt(n) / 2 * B * math.cosh(eta) + grow - math.hypot(mu, z1) - mu * math.log(z1 / (mu + math.hypot(mu, z1)))
        B = brentq(miss, 0.5, 5)
        f = math.sqrt(1 + B * B)
        bad += abs(f / solved_f - 1) > 0.02
        print(f"D {D}: rate {f:.4f}, solved {solved_f}")
    return 0 if verdict(not bad, f"the corner condition gives the center's rate within 2 %: {bad} of {len(want)} D miss") else 1


# the perturbation in the states

def seen_zeros(directory, key):
    """zeros of y - 1 less the tails of the two neighboring reversals, along fixed rapidity in one rest: (rapidity, m rho, sign of the slope), mu"""
    argv, sys.argv = sys.argv, sys.argv[:1]
    import reversal_core as core
    sys.argv = argv
    S = core.State(directory, key)
    n, s, w0, m2 = patch(S.D)
    nodes = [round(float(x), 3) for x in np.arange(0.04, 0.501, 0.01)]
    S.deepen(nodes)
    nodes += [float(x) for x in S.st["nodes"] if x > 0.5]
    Q, _, rs, _ = core.readers()
    Q.NQ = chain.NQ
    d, mu, root = n * S.h / 2, n * S.h / 2 / w0, math.sqrt(n)
    phi, lnr, g = chain.on_cone(Q, S.st)
    i = int(np.argmax(np.abs(g)))
    up = np.sign(g[i])
    fixed = lnr[i] + S.level(1.0) - S.h / 2 - up * phi[i] + d * s / n  # ln r of the boost's fixed point; ln r falls by h over the grid, on_cone's has mean 0
    t = np.linspace(-2 * np.pi, 4 * np.pi, 1201)
    grid, lines = 2 * np.pi * np.arange(chain.NQ) / chain.NQ, []
    turn = np.floor(t / (2 * np.pi))
    for x in nodes:
        s2, d2, s4, d4, om = (rs.fourier(S.st["f"][nm][x], grid, nm in ("s4", "d4")) for nm in ("s2", "d2", "s4", "d4", "w"))
        field = chain.anti((d4 - x * s4) / 2)
        f = -up * (-1.0)**turn * np.interp(t - 2 * np.pi * turn, np.append(grid, 2 * np.pi), np.append(field, -field[0]))
        y = np.interp(t, grid, (n - 1) * ((S.mu + x * (om - s2) / 2)**2 / ((S.mu - x * (s2 + d2) / 2) * (S.mu - x * (s2 - d2) / 2)) - 1), period=2 * np.pi)
        X, T = root * (np.array([float(np.squeeze(S.lnr(ti, x))) for ti in t]) - fixed), root * f + d * s / root
        after, before = T * math.cosh(w0 / 2) - X * math.sinh(w0 / 2) - d, d - T * math.cosh(w0 / 2) - X * math.sinh(w0 / 2)
        ok = (after > 0) & (before > 0) & (X < 0) & (X * X > T * T) & (np.gradient(f) > 0)
        if ok.sum() > 2:
            eta = np.arctanh(-T[ok] / X[ok])
            order = np.argsort(eta)
            lines.append([v[order] for v in (eta, np.sqrt(2 - n / 4) * np.sqrt(X[ok]**2 - T[ok]**2), y[ok] - 1 + 4 * np.exp(-2 * after[ok]) + 4 * np.exp(-2 * before[ok]))])
    out = []
    for e in (0.35, 0.45, 0.55):
        at = [(np.interp(e, a, z), np.interp(e, a, r)) for a, z, r in lines if a[0] < e < a[-1]]
        for (za, ra), (zb, rb) in zip(at, at[1:]):
            if ra * rb < 0:
                out.append((e, za + ra / (ra - rb) * (zb - za), np.sign((rb - ra) / (zb - za))))
    return out, mu


def spacing(directory):
    ok, rows = True, []
    for key in ((3, 4.0), (4, 4.0), (4, 3.5)):
        found, mu = seen_zeros(directory, key)
        scale = math.sqrt(2 / (2 - (key[1] - 2) / 4)) if MUT == "mass" else 1
        for e in sorted({v[0] for v in found}):
            z = [v[1] for v in found if v[0] == e][:2]
            gap = (argument(mu, scale * z[0]) - argument(mu, scale * z[1])) / (2 * math.pi)
            rows += [(f"{key[1]:g}", key[0], f"{e:g}", f"zero_{i + 1}", f"{zi:.3f}") for i, zi in enumerate(z)]
            print(f"D {key[1]} solution {key[0]}, rapidity {e}: zeros at m rho {z[0]:.2f} and {z[1]:.2f}, {gap:.3f} turn apart")
            ok &= abs(gap - 0.5) < 0.06
    if MUT is None:
        save("zero", rows)
    return 0 if verdict(ok, "the two zeros nearest the core are half a turn apart within 0.06") else 1


def offset(directory):
    worst = 0.0
    for D in (3.5, 4.0):
        seen = {}
        for k in (2, 3, 4) if D == 4.0 else (3, 4):
            found, mu = seen_zeros(directory, (k, D))
            seen[k] = float(np.mean([((-0.25 * sign) - argument(mu, z) / (2 * math.pi) - mu / 2) % 1 for e, z, sign in found if z == max(v[1] for v in found if v[0] == e)]))
        moves = [(b - a + 0.5) % 1 - 0.5 for a, b in zip(seen.values(), list(seen.values())[1:])]
        worst = max([worst] + [abs(v) for v in moves])
        print(f"D {D}: phase against the wave regular at the light cone " + ", ".join(f"{v:.3f} (solution {k})" for k, v in seen.items()) + "; moves by " + ", ".join(f"{v:+.3f}" for v in moves))
    return 0 if verdict(worst < 0.03, f"the phase of the perturbation against that wave is the same for each solution: it moves by up to {worst:.2f} turn") else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from scipy.optimize import brentq
    from data_graphs import INK, INK_SOFT, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    S, color = solved(), ramp([1, 2, 3, 4, 5])
    svg = Svg(1000)
    top = caption(svg, 16, 26, "One relation between the period and the field at the center: every solved solution lies on its curve, but nothing yet says where on it",
                  "Each curve: the pairs allowed by the phase of the waves in the static regions, one more turn per solution. The constant is read from solution 3.")
    for i, k in enumerate((2, 3, 4, 5)):
        svg.add(f'<line x1="{22 + 150 * i}" y1="{top + 16}" x2="{44 + 150 * i}" y2="{top + 16}" stroke="{color[k]}" stroke-width="3"/>')
        svg.add(f'<circle cx="{33 + 150 * i}" cy="{top + 16}" r="6" fill="{color[k]}" stroke="{SURFACE}"/>')
        svg.text(52 + 150 * i, top + 20, f"solution {k}", size=13, fill=INK)
    svg.text(622, top + 20, "line: the rule      dot: solved", size=13, fill=INK)
    t, H = top + 62, 380
    for left, D, xr, yr in ((66, 4.0, (3.0, 10.4), (3.0, 11.0)), (400, 5.0, (2.4, 7.6), (2.0, 7.0)), (734, 6.0, (2.0, 5.8), (1.4, 5.0))):
        X, Y = axes(svg, left, t, 250, H, xr, yr, "half a period, ln T", "size at the center, √2 φ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(left, t - 10, f"D = {D:g}", size=14, fill=INK, weight=700)
        c = turns(D, *S[D, 3]) - 3
        for k in (2, 3, 4, 5):
            pts = []
            for h in np.linspace(*xr, 60):
                try:
                    a = brentq(lambda v: turns(D, h, v) - k - c, h / 2 * 1.001 + 0.05, 30)
                except ValueError:
                    continue
                if yr[0] <= a <= yr[1]:
                    pts.append((X(h), Y(a)))
            svg.add('<path d="' + "".join(("L" if i else "M") + f"{x:.1f} {y:.1f}" for i, (x, y) in enumerate(pts)) + f'" fill="none" stroke="{color[k]}" stroke-width="2.4"/>')
            if (D, k) in S:
                h, a = S[D, k]
                svg.add(f'<circle cx="{X(h):.1f}" cy="{Y(a):.1f}" r="7" fill="{color[k]}" stroke="{SURFACE}" stroke-width="1.4"><title>D {D:g}, solution {k}: half a period {h:.4f}, size {a:.4f}</title></circle>')
    svg.text(66, t + H + 58, "A second relation would cross the curves at the dots. It is not found: it has to come from the reversal inside the core.", size=13, fill=INK_SOFT)
    end = footnote(svg, ["solver/newmath/period_closure.csv, #1326"], None, ["numerical evidence; the formal argument for the rule has a gap"], t + H + 74, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("period_closure.svg matches the CSV" if same else "period_closure.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    assert MUT in (None, "zero", "static", "mass", "cone", "boost", "place"), MUT
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    cmd = {"passage": passage, "slow": slow, "states": lambda *d: states(d), "rule": rule, "beyond": beyond, "forecast": forecast, "limit": limit, "spacing": spacing, "offset": offset, "corner": corner, "plot": plot}
    sys.exit(cmd[args[0]](*args[1:]))
