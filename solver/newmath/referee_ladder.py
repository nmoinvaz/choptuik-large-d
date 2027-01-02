#!/usr/bin/env python3
"""The power on the light cone, the ladder of half periods and a null test of it, on a route of its own (notes/LADDER_REFEREE.md).

Rebuilt from the field equations without the project's programs: the steady center from its ordinary equation, the plane
wave of its tail, the fixed point of the boost of half a period, the passage factors. Only the solved periods are read.
  power    lambda from the change of the null coordinate over half a period
  ladder   roots (F, h) of the condition against the solved half periods, the miss in percent and in steps
  next     the same field at the next powers lambda_j: what a center of constant rate leaves there
  offsets  ladders without any condition, h = (k + o) times the closed step, and the step by itself
  null     the condition with other numbers in place of the physical ones; --planted: a right theory must stand out
  write    all of it into referee_ladder.csv;  plot [--check] draws referee_ladder.svg from it
--mutate=mass (m^2 = 2) makes ladder fail"""
import csv
import math
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import loggamma

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV = os.path.join(HERE, "referee_ladder.csv")
MASS = "--mutate=mass" in sys.argv
ROWS = []


def note(kind, **k):
    ROWS.append(dict(kind=kind, name=" ".join(f"{a}={b}" for a, b in k.items() if a not in ("value",)), value=k["value"]))


def solved(lo, hi):
    H = defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(ROOT, "hp", "data", "solutions_all_D.csv"))):
        if r["best"] == "1" and lo <= float(r["D"]) <= hi:
            H[round(float(r["D"]), 6)][int(r["solution"])] = float(r["Delta"]) / 2
    return H


def constants(D):
    n = D - 2
    s = math.sqrt(n + 1)
    return n, s, 2 * math.atanh(1 / s), 2.0 if MASS else 2 - n / 4


def core(n, F):
    """complex tail c of y - 1 = Re(c e^(g z)), z = ln(r/T), and g, of a center that runs at the constant rate F"""
    C2, s2 = 1 / F ** 2, n + 1

    def rhs(z, u):
        E, P = u
        y = (n - 1) * math.expm1(E)
        return [P, (2 * (y - 1) * (y + P + C2 / 4 * P * P) + (y + n - 1) * (P + C2 / 2 * P * P)) / (C2 * y - 1)]
    z0 = -9.0
    e0 = F * F / s2 * math.exp(2 * z0)
    a, b = 1 - C2, n
    disc = b * b - 8 * n * a
    g = (-b + np.sqrt(complex(disc))) / (2 * a)
    if disc >= 0:
        return None, None
    z1 = 14 / abs(g.real)
    q = solve_ivp(rhs, (z0, z1), [e0, 2 * e0], rtol=1e-11, atol=1e-15, method="DOP853", dense_output=True)
    z = np.linspace(0.75 * z1, 0.95 * z1, 40)
    dy = (n - 1) * np.exp(q.sol(z)[0]) - (n - 1) - 1
    X = np.exp(g * z)
    w = np.exp(-g.real * z)
    sol = np.linalg.lstsq(np.c_[X.real * w, -X.imag * w], dy * w, rcond=None)[0]
    return complex(sol[0], sol[1]), g


def log_T(k):
    return np.log((k - 1.5) / (k + 1.5) + 0j) + loggamma(k) + loggamma(k + 1) - 2 * loggamma(k + 0.5)


def log_product(m, w, q):
    """ln of the product over all later lines of 1/T, the first at the rapidity q + w/2"""
    t = 0
    for j in range(400):
        k = m * np.cosh(q + w / 2 + j * w)
        if abs(k) > 1e8:
            break
        t -= log_T(k)
    return t


def parts(D, F):
    """W(F, h) = alpha h + beta, the logarithm of (wave of the center)/(tails of the reversals) at lambda_0"""
    n, s, w, m2 = constants(D)
    m = math.sqrt(m2)
    c, g = core(n, F)
    if c is None:
        return None
    q = np.log((math.sqrt(n) / 2 + (1 + 1 / F) * g / math.sqrt(n)) / m)
    if q.imag > 0:
        q, c, g = q.conjugate(), c.conjugate(), g.conjugate()
    th = math.atanh(s / 3)
    qs = th + w / 2
    alpha = g * s / 2 * (F - 1 / F) + n + n / (2 * w) * (q - qs)
    lf, lt = log_product(m, w, q), log_product(m, w, qs)
    beta = 1j * math.pi / w * (q - qs) + np.log(c / 2) - math.log(4) + lf - lt
    return dict(alpha=alpha, beta=beta, q=q, qs=qs, lf=lf, lt=lt, c=c, g=g, w=w, n=n, s=s)


GRID = {}


def curves(D):
    """alpha and beta over the rates F at which the tail swings, on a fine grid from splines"""
    if D not in GRID:
        n = D - 2
        low = math.sqrt(8 / (8 - n))
        F = np.linspace(low * 1.003 + 0.002, 3.2, 160)
        P = [parts(D, f) for f in F]
        beta = np.array([p["beta"] for p in P])
        beta = beta.real + 1j * np.unwrap(beta.imag)
        fine = np.linspace(F[0], F[-1], 40001)
        GRID[D] = fine, CubicSpline(F, [p["alpha"] for p in P])(fine), CubicSpline(F, beta)(fine)
    return GRID[D]


def roots(F, alpha, beta, lo=1.5, hi=18):
    """every (h, F) with alpha h + beta = 2 pi i j; the size is right along h(F) and the turn picks the points"""
    with np.errstate(divide="ignore", invalid="ignore"):
        h = -beta.real / alpha.real
        turn = (alpha.imag * h + beta.imag) / (2 * math.pi)
        ok = (h[:-1] > lo) & (h[1:] > lo) & (h[:-1] < hi) & (h[1:] < hi) & (np.abs(np.diff(h)) < 1)
    hit = np.flatnonzero(ok & (np.floor(turn[:-1]) != np.floor(turn[1:])))
    out = []
    for a in hit:
        j = max(math.floor(turn[a]), math.floor(turn[a + 1]))
        u = (j - turn[a]) / (turn[a + 1] - turn[a])
        out.append((h[a] + u * (h[a + 1] - h[a]), F[a] + u * (F[a + 1] - F[a]), j))
    return sorted(out)


def step_formula(D):
    n, s, w, _ = constants(D)
    if 17 * n >= 64:
        return 4 * w / n
    d = math.acos(math.sqrt(n * (n + 1)) / (8 - n))
    return 2 * math.pi / ((8 - n) * math.sqrt(n) * math.sin(d) / 4 + n / (2 * w) * (math.pi - d))


def power():
    """v scales by e^(-kappa) over half a period, kappa = h - int g^2 dtau (Raychaudhuri on the cone), and r^(n/2) dphi is carried unchanged along it"""
    good = True
    for D in (3.5, 4, 5):
        n, s, w, _ = constants(D)
        # one period half of a chain: the exact reversal g' = (1 - g^2)(s + g) run from -1 + e to 1 - e
        for e in (1e-3, 1e-6):
            q = solve_ivp(lambda t, u: [(1 - u[0] ** 2) * (s + u[0]), 1 - u[0] ** 2, u[0] ** 2], (0, 60), [-1 + e, 0, 0], rtol=1e-11, atol=1e-13,
                          events=[type("E", (), {"terminal": True, "__call__": lambda self, t, u: u[0] - 1 + e})()])
            h, kappa = q.t[-1], q.t[-1] - q.y[2, -1]
        lam = (n * h / 2 + 1j * math.pi) / kappa
        shrink = np.exp(-lam * kappa) / -np.exp(-n * h / 2)
        good &= abs(kappa - w) < 1e-4 and abs(shrink - 1) < 1e-9
        print(f"D {D:g}: kappa {kappa:.6f}, 2 arcoth s {w:.6f}; h {h:.3f}: lambda {lam:.4f}")
        note("power", D=D, what="kappa", value=f"{kappa:.6f}")
    return good


def ladder():
    H, off, rel, worst = solved(3.4, 5.5), [], [], 0
    print("D  solution: miss of h in percent / in steps; F")
    for D in sorted(H):
        if not any(k > 3 for k in H[D]):
            continue
        F, a, b = curves(D)
        R = roots(F, a, b)
        S = step_formula(D)
        text = []
        for k, h in sorted(H[D].items()):
            if k < 3:
                continue
            u = min(R, key=lambda r: abs(r[0] - h))
            pc, st = 100 * (u[0] / h - 1), (u[0] - h) / S
            text.append(f"{k}: {pc:+.1f} % / {st:+.3f}; {u[1]:.3f}")
            note("ladder", D=D, solution=k, what="miss_percent", value=f"{pc:.3f}")
            note("ladder", D=D, solution=k, what="miss_steps", value=f"{st:.4f}")
            if k > 3:
                off.append(st)
                rel.append(pc)
                worst = max(worst, abs(pc))
        print(f"{D:<6g} roots {' '.join(f'{r[0]:.2f}' for r in R)} | " + "   ".join(text))
    off = np.array(off)
    spread = [max(50 * step_formula(D) / h for k, h in H[D].items() if k > 3) for D in H if any(k > 3 for k in H[D])]
    print(f"solutions 4 and up: {len(off)} values, miss {min(rel):+.2f} to {max(rel):+.2f} %, in steps {off.min():+.3f} to {off.max():+.3f}, rms {np.sqrt(np.mean(off ** 2)):.3f}")
    print(f"the nearest root of ANY ladder with this step lies within {max(spread):.1f} % of solution 4 at every D")
    return worst < 6.2


def next_power():
    for D in (3.5, 4, 4.5, 5):
        F, a, b = curves(D)
        S = solved(D, D)[D]
        h = S[4]
        u = min(roots(F, a, b), key=lambda r: abs(r[0] - h))
        p = parts(D, u[1])
        t = []
        for j in (0, 1, 2, 3, -1, -2):
            lam = (p["n"] * u[0] / 2 + 1j * math.pi * (2 * j + 1)) / p["w"]
            fac = np.exp((lam - (p["n"] * u[0] / 2 + 1j * math.pi) / p["w"]) * (p["q"] - p["qs"]))
            conj = np.exp(1j * 0)
            z = np.exp(p["alpha"] * u[0] + p["beta"]) * fac * conj
            # the other half of the real wave has the conjugate rapidity
            both = z + np.conj(np.exp(p["alpha"] * u[0] + p["beta"]) * np.exp((np.conj(lam) - (p["n"] * u[0] / 2 + 1j * math.pi) / p["w"]) * (p["q"] - p["qs"])))
            t.append((j, both))
            note("next", D=D, j=j, what="center_over_tails", value=f"{abs(both):.4g}")
        print(f"D {D:g}, solution 4, h {u[0]:.3f}, F {u[1]:.3f}: |center/tails| at lambda_j " + ", ".join(f"j {j}: {abs(z):.3g}" for j, z in t))
    return True


NULL_D = (3.45, 3.5, 3.7, 3.9, 4.0, 4.3, 4.5, 4.8, 5.0, 5.3)
BAR, RMS = 4.5, 0.125         # the true numbers give at most 4.4 percent and an rms of 0.121 of a step


def null(draws=400, seed=20270102):
    """Replace one input at a time, or all, by random numbers; the same draw serves every D. Written down before the run:
    offset     one turn u in [0, 1) added for all D
    amplitude  size of c times e^x, x in [-1, 1], and its phase uniform
    exponent   real and imaginary part of the tail's power times separate factors in [0.8, 1.25]
    mass       m^2 in [1, 3] in the rapidity and in the products
    products   ln(f/Theta) replaced: size e^x, x in [-2, 1], phase uniform
    all        the five together
    Score, solutions 4 and up at ten D: the share of draws whose largest miss is below BAR percent with the nearest root,
    and the share whose rms miss is below RMS of a step. "step" scores the mean distance of the roots from h 4 to 14."""
    rng = np.random.default_rng(seed)
    H = solved(3.4, 5.5)
    if "--planted" in sys.argv:                       # a theory that is right up to 0.3 percent must stand out
        for D in NULL_D:
            R = roots(*curves(D))
            H[D] = {k: min(R, key=lambda r: abs(r[0] - h))[0] * (1 + 0.003 * rng.standard_normal()) for k, h in H[D].items()}
    base = {}
    for D in NULL_D:
        n, s, w, m2 = constants(D)
        F = np.linspace(math.sqrt(8 / (8 - n)) * 1.003 + 0.002, 3.0, 60)
        P = [parts(D, f) for f in F]
        base[D] = (F, P, {k: h for k, h in H[D].items() if k > 3})

    def score(kind, u):
        miss, steps, want = [], [], []
        for D in NULL_D:
            F, P, hs = base[D]
            n, s, w, m2 = constants(D)
            if kind in ("exponent", "mass", "all"):
                a, b = [], []
                mm = u["m2"] if kind in ("mass", "all") else m2
                fx, fy = (u["fx"], u["fy"]) if kind in ("exponent", "all") else (1, 1)
                lt = log_product(math.sqrt(mm), w, P[0]["qs"])
                for f, p in zip(F, P):
                    g = complex(p["g"].real * fx, p["g"].imag * fy)
                    q = np.log((math.sqrt(n) / 2 + (1 + 1 / f) * g / math.sqrt(n)) / math.sqrt(mm))
                    if q.imag > 0:
                        q = q.conjugate()
                    a.append(g * s / 2 * (f - 1 / f) + n + n / (2 * w) * (q - p["qs"]))
                    lf = log_product(math.sqrt(mm), w, q) - lt if kind != "all" else complex(u["lp"], u["tp"])
                    b.append(1j * math.pi / w * (q - p["qs"]) + np.log(p["c"] / 2) - math.log(4) + lf)
                a, b = np.array(a), np.array(b)
            else:
                a, b = np.array([p["alpha"] for p in P]), np.array([p["beta"] for p in P])
                if kind == "products":
                    b = b - np.array([p["lf"] - p["lt"] for p in P]) + complex(u["lp"], u["tp"])
            if kind in ("offset", "all"):
                b = b + 2j * math.pi * u["turn"]
            if kind in ("amplitude", "all"):
                b = b + complex(u["lc"], u["tc"])
            b = b.real + 1j * np.unwrap(b.imag)
            fine = np.linspace(F[0], F[-1], 8001)
            R = np.array([r[0] for r in roots(fine, CubicSpline(F, a)(fine), CubicSpline(F, b)(fine))])
            S = step_formula(D)
            for h in hs.values():
                near = R[np.argmin(abs(R - h))] if len(R) else 1e9
                miss.append((100 * (near / h - 1), (near - h) / S))
            mid = R[(R > 4) & (R < 14)]
            if len(mid) > 2:
                steps.append(np.mean(np.diff(mid)))
                want.append(S)
        miss = np.array(miss)
        st = np.max(np.abs(np.array(steps) / np.array(want) - 1)) if len(steps) == len(NULL_D) else 9
        return np.max(abs(miss[:, 0])), np.sqrt(np.mean(miss[:, 1] ** 2)), st, np.std(miss[:, 1])

    zero = dict(turn=0, lc=0, tc=0, fx=1, fy=1, m2=None, lp=0, tp=0)
    big, rms, _, sd = score("offset", zero)
    print(f"the true numbers at these ten D: largest miss {big:.2f} %, rms {rms:.3f} of a step, spread about its mean {sd:.3f}")
    note("null", what="true_numbers_spread_steps", value=f"{sd:.4f}")
    note("null", what="true_numbers_rms_steps", value=f"{rms:.4f}")
    shares = []
    for kind in ("offset", "amplitude", "exponent", "mass", "products", "all"):
        N = draws if kind in ("offset", "amplitude", "products") else draws // 2
        out = []
        for _ in range(N):
            u = dict(turn=rng.uniform(), lc=rng.uniform(-1, 1), tc=rng.uniform(0, 2 * math.pi), fx=rng.uniform(0.8, 1.25), fy=rng.uniform(0.8, 1.25),
                     m2=rng.uniform(1, 3), lp=rng.uniform(-2, 1), tp=rng.uniform(0, 2 * math.pi))
            out.append(score(kind, u))
        out = np.array(out)
        a, b, c = np.mean(out[:, 0] < BAR), np.mean(out[:, 1] < RMS), np.mean(out[:, 2] < 0.043)
        print(f"{kind:<10} {N} draws: largest miss below {BAR} %: {100 * a:.1f} %; rms below {RMS} of a step: {100 * b:.1f} %; "
              f"better rms than the true numbers: {100 * np.mean(out[:, 1] < rms):.1f} %; median rms {np.median(out[:, 1]):.3f}; smaller spread than the true numbers: {100 * np.mean(out[:, 3] < sd):.1f} %; step within 4.3 % of the formula at every D: {100 * c:.1f} %", flush=True)
        shares.append(np.mean(out[:, 1] < rms))
        for name, v in (("draws", N), ("share_within_percent_bar", f"{a:.4f}"), ("share_within_rms_bar", f"{b:.4f}"), ("share_better_than_true", f"{np.mean(out[:, 1] < rms):.4f}"), ("median_rms_steps", f"{np.median(out[:, 1]):.4f}"), ("share_smaller_spread_than_true", f"{np.mean(out[:, 3] < sd):.4f}"), ("share_step_within_4.3_percent", f"{c:.4f}")):
            note("null", input=kind, what=name, value=v)
    return max(shares) < 0.05 if "--planted" in sys.argv else big < BAR


def offsets():
    """ladders h = (k + o) S with the closed step S and no condition at all, and the step against the solved ones"""
    H, X = solved(3.4, 5.5), []
    for D in H:
        for k, h in H[D].items():
            if k > 3:
                X.append((D, k, h, step_formula(D)))
    X = np.array(X)
    own = X[:, 2] / X[:, 3] - X[:, 1]
    print(f"{len(X)} solved h, solutions 4 and up, D 3.4 to 5.5: h/S - k runs from {own.min():+.3f} to {own.max():+.3f}, mean {own.mean():+.3f}")
    got = np.array([min(roots(*curves(D)), key=lambda r: abs(r[0] - h))[0] / S - k for D, k, h, S in X])
    print(f"the condition's own offsets run from {got.min():+.3f} to {got.max():+.3f}; correlation with the solved ones {np.corrcoef(own, got)[0, 1]:.3f}; spread of the solved ones {own.std():.3f}, of the difference {(own - got).std():.3f}, its mean {(got - own).mean():+.3f}")
    for (D, k, _, _), u, v in zip(X, own, got):
        note("offset", D=f"{D:g}", solution=int(k), what="solved", value=f"{u:.4f}")
        note("offset", D=f"{D:g}", solution=int(k), what="condition", value=f"{v:.4f}")
    for a, b in (("correlation", np.corrcoef(own, got)[0, 1]), ("spread_solved", own.std()), ("spread_difference", (own - got).std()), ("mean_difference", (got - own).mean())):
        note("offset", what=a, value=f"{b:.4f}")
    o = np.linspace(0, 1, 1001)
    d = (o[:, None] - own[None] + 0.5) % 1 - 0.5
    rms = np.sqrt(np.mean(d ** 2, axis=1))
    big = np.max(abs(d * X[:, 3] / X[:, 2]), axis=1) * 100
    for name, v in (("zero", 0.0), ("quarter", 0.25), ("best", o[np.argmin(rms)])):
        i = int(round(v * 1000))
        print(f"  h = (k + {v:.3f}) S: rms {rms[i]:.3f} of a step, largest miss {big[i]:.1f} %")
        note("offset", ladder=name, o=f"{v:.3f}", what="rms_steps", value=f"{rms[i]:.4f}")
        note("offset", ladder=name, o=f"{v:.3f}", what="largest_miss_percent", value=f"{big[i]:.2f}")
    print(f"  of all offsets in [0, 1): {100 * np.mean(rms < 0.121):.0f} % have a smaller rms than the condition's 0.121, {100 * np.mean(big < 4.4):.0f} % a smaller largest miss than its 4.4 %")
    note("offset", what="share_of_offsets_with_smaller_rms", value=f"{np.mean(rms < 0.121):.3f}")
    note("offset", what="share_of_offsets_with_smaller_largest_miss", value=f"{np.mean(big < 4.4):.3f}")
    G, r = solved(3.2, 12), []
    for D in sorted(G):
        ks = [k for k in sorted(G[D]) if k > 2 and k + 1 in G[D]]
        v = [100 * (step_formula(D) / (G[D][k + 1] - G[D][k]) - 1) for k in ks]
        r += [(D, k, x) for k, x in zip(ks, v)]
        if len(v) > 1:
            print(f"  D {D:g}: formula less solved, steps from {ks[0]} on: " + " ".join(f"{x:+.2f}" for x in v) + " %")
    r = np.array(r)
    print(f"{len(r)} steps, D 3.2 to 12: {r[:, 2].min():+.2f} to {r[:, 2].max():+.2f} %")
    for lo, hi in ((3.2, 4.3), (4.3, 5.3), (5.3, 12.01)):
        q = r[(r[:, 0] >= lo) & (r[:, 0] < hi)]
        print(f"  D {lo:g} to {hi:g}: {len(q)} steps, mean {q[:, 2].mean():+.2f} %, {np.sum(q[:, 2] > 0)} of them positive")
        note("step", D_from=lo, D_to=hi, what="mean_miss_percent", value=f"{q[:, 2].mean():.3f}")
        note("step", D_from=lo, D_to=hi, what="positive", value=f"{np.sum(q[:, 2] > 0)}/{len(q)}")
    above = np.sum(r[:, 0] >= 98 / 17)
    rank = np.corrcoef(np.argsort(np.argsort(r[:, 0])), np.argsort(np.argsort(r[:, 2])))[0, 1]
    print(f"  {above} of the {len(r)} steps lie at D >= 98/17, where the tail of the center no longer swings; rank correlation of the miss with D {rank:.2f}")
    note("step", what="steps_at_or_above_98/17", value=f"{above}/{len(r)}")
    note("step", what="rank_correlation_of_miss_with_D", value=f"{rank:.3f}")
    return len(r) >= 60


def write():
    good = power() & ladder() & next_power() & offsets() & null()
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, ["kind", "name", "value"], lineterminator="\n")
        w.writeheader()
        w.writerows(ROWS)
    return good


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    from solution_colors import ramp
    R = [(r["kind"], dict(a.split("=", 1) for a in r["name"].split(" ") if "=" in a), r["value"]) for r in csv.DictReader(open(CSV))]
    svg, color, tall, red = G.Svg(860), ramp([2, 3, 4, 5, 6, 7]), 320, "#b3261e"
    top = G.caption(svg, 16, 26, "What a center of constant rate does and does not give",
                    "Left: place of the half period h in the ladder h = (k + offset) x step. Right: what its wave leaves on the past light cone at D = 4.") + 46

    def frame(x0, side, x, y, xt, yt, xname, yname, yfmt=str):
        X, Y = (lambda v: x0 + side * (v - x[0]) / (x[1] - x[0])), (lambda v: top + tall * (y[1] - v) / (y[1] - y[0]))
        for v in xt:
            svg.text(X(v), top + tall + 20, f"{v:g}", size=13, anchor="middle")
        for v in yt:
            svg.line(x0, Y(v), x0 + side, Y(v), G.GRID, 1)
            svg.text(x0 - 8, Y(v) + 4, yfmt(v), size=13, anchor="end")
        svg.text(x0 + side / 2, top + tall + 44, xname, size=14, fill=G.INK, anchor="middle")
        svg.text(x0 - 34, top - 14, yname, size=14, fill=G.INK)
        return X, Y

    X, Y = frame(56, 400, (3.3, 5.6), (-0.5, 0.8), (3.5, 4, 4.5, 5, 5.5), (-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8), "dimension D", "offset, in steps", lambda v: f"{v:g}")
    got = {w: {(float(a["D"]), int(a["solution"])): float(v) for k, a, v in R if k == "offset" and a.get("what") == w and "D" in a} for w in ("solved", "condition")}
    Ds = sorted({d for d, k in got["solved"] if k == 4})
    edge = [(d, max(-0.5, got["solved"][d, 4] - 0.5), min(0.8, got["solved"][d, 4] + 0.5)) for d in Ds]
    svg.add('<polygon fill="#808890" fill-opacity="0.2" points="' + " ".join(f"{X(d):.1f},{Y(b):.1f}" for d, _, b in edge) + " " + " ".join(f"{X(d):.1f},{Y(a):.1f}" for d, a, _ in reversed(edge)) + '"/>')
    for k in (4, 5, 6):
        q = sorted((d, v) for (d, j), v in got["condition"].items() if j == k)
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="2.5" points="' + " ".join(f"{X(d):.1f},{Y(v):.1f}" for d, v in q) + '"/>')
        for (d, j), v in got["solved"].items():
            if j == k:
                svg.add(f'<circle cx="{X(d):.1f}" cy="{Y(v):.1f}" r="4.5" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1"/>')
        svg.text(150 + 100 * (k - 4), Y(-0.28), f"solution {k}", size=14, fill=color[k], weight="bold")
    svg.text(150, Y(0.5), "gray: where a ladder with any offset lands", size=13, fill=G.INK)
    svg.text(150, Y(0.33), "lines: from the condition", size=13, fill=G.INK)
    svg.text(200, Y(-0.02), "dots: solved", size=13, fill=G.INK)

    X, Y = frame(560, 270, (-0.5, 3.5), (-1, 13), (0, 1, 2, 3), (0, 3, 6, 9, 12), "number j of the power on the cone", "wave of the center over the tails", lambda v: "1" if v == 0 else f"1e{v}")
    for k, a, v in R:
        if k == "next" and float(a["D"]) == 4 and int(a["j"]) >= 0:
            j, u = int(a["j"]), math.log10(float(v))
            if j:
                svg.add(f'<rect x="{X(j) - 24:.1f}" y="{Y(u):.1f}" width="48" height="{Y(0) - Y(u):.1f}" fill="{red}"/>')
            svg.text(X(j), Y(max(u, 0)) - 8, f"{float(v):.0e}".replace("e+0", "e").replace("e+", "e") if j else "cancels", size=13, fill=red if j else G.INK, anchor="middle", weight="bold")
    svg.line(560, Y(0), 830, Y(0), G.INK, 2)
    svg.text(562, Y(0) + 16, "1: the tails alone", size=13, fill=G.INK)
    low = G.footnote(svg, ["referee_ladder.csv; notes/LADDER_REFEREE.md"], None, ["right: solution 4 at the length the condition allows; a smooth field has to cancel at every j"], top + tall + 64)
    text = svg.finish(low)
    if "--check" in sys.argv:
        return open(os.path.join(HERE, "referee_ladder.svg"), encoding="utf-8").read() == text
    open(os.path.join(HERE, "referee_ladder.svg"), "w", encoding="utf-8").write(text)
    return True


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "ladder"
    good = {"power": power, "ladder": ladder, "next": next_power, "offsets": offsets, "null": null, "write": write, "plot": plot}[what]()
    print("OK" if good else "FAIL")
    sys.exit(not good)
