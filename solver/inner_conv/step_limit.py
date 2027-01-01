#!/usr/bin/env python3
"""The limit of the step of omega^2 from one D = infinity solution to the next, extrapolated from the computed solutions alone.

The number k of a solution is fitted as k = w^2/step + p w ln w + q w + r ln w + s + ..., w = omega (relative corrections k^(-1/2) ln k), by least
squares over the solutions from k0 on.  The value 1.895 that the derivation gives is not used.  The result is the median of the fits: on the
hard lists below single fits with many powers run from -2 to 7, which no mean survives.

  fit                 the 15 fits (3 sets of powers, 5 starts) on the computed solutions: each step, their median, mean and range,
                      and the median with each omega moved by its last change in the data
  planted             writes data/step_limit_planted.csv, lists with a known limit: "easy" ones of the fitted form with one term no fit has,
                      and "hard" ones that solve the two conditions of the derivation with slow terms (limit 1.89506 by construction)
  --check [--mutate=power|noise|list]    the median on the stored lists (within 1% easy, 0.14 hard) and on the computed solutions (1.97 +- 0.03),
                      under a minute; exit 1 if any fails.  The mutations: no w ln w term; 1e-4 noise on omega; one solution missed

The two conditions are evaluated here from the center's curve, sharing nothing with ladder_law_tail.py."""
import csv
import math
import os
import random
import statistics
import sys

from mpmath import atanh, ellipk, exp, findroot, inf, log, loggamma, lu_solve, matrix, mp, mpc, mpf, pi, quad

mp.dps = 40
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
PLANTED = os.path.join(DATA, "step_limit_planted.csv")
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")

BASIS = {"w2": lambda w: w ** 2, "wl": lambda w: w * log(w), "w": lambda w: w, "l": lambda w: log(w), "1": lambda w: mpf(1),
         "1/w": lambda w: 1 / w, "l/w": lambda w: log(w) / w}
SETS = [("w2", "wl", "w", "l", "1"), ("w2", "wl", "w", "l", "1", "1/w"), ("w2", "wl", "w", "l", "1", "l/w", "1/w")]
NO_WLNW = [("w2", "w", "1"), ("w2", "w", "l", "1"), ("w2", "w", "1", "1/w")]  # --mutate=power
STARTS = (5, 10, 15, 20, 30)


def rows(name):
    with open(os.path.join(DATA, name)) as f:
        return list(csv.DictReader(line for line in f if line[0] != "#"))


def computed():
    """solution number -> omega"""
    return {int(r["solution"]): mpf(r["omega"]) for f in ("ladder_law_solutions.csv", "ladder_inf_high.csv") for r in rows(f)}


def fit(W, names, k0):
    """(step, largest residual in k, coefficients) of the least-squares fit of k over the solutions from k0 on"""
    K = [k for k in sorted(W) if k >= k0]
    n = len(names)
    A, b = matrix(n, n), matrix(n, 1)
    for k in K:
        v = [BASIS[s](W[k]) for s in names]
        for i in range(n):
            b[i] += v[i] * k
            for j in range(n):
                A[i, j] += v[i] * v[j]
    c = lu_solve(A, b)
    res = max(abs(sum(c[i] * BASIS[s](W[k]) for i, s in enumerate(names)) - k) for k in K)
    return 1 / c[0], res, c


def fits(W):
    sets = NO_WLNW if MUT == "power" else SETS
    return [(names, k0, *fit(W, names, k0)[:2]) for names in sets for k0 in STARTS]


def spread(W, draws=40):
    """the median when each omega moves up or down by its solution's last change of Delta in the data files: lowest and highest of the draws"""
    err = {}
    for f, cols in (("ladder_law_solutions.csv", ("Delta_change_at_last_M", "Delta_change_at_higher_J", "Delta_change_in_another_map")),
                    ("ladder_inf_high.csv", ("Delta_step_in_M", "Delta_step_in_J"))):
        for r in rows(f):
            k = int(r["solution"])
            err[k] = max(abs(float(r[c] or 0)) for c in cols) * W[k] / mpf(r["Delta"])
    medians = []
    for seed in range(draws):
        rng = random.Random(seed)
        moved = {k: w + rng.choice((-1, 1)) * err[k] for k, w in W.items()}
        medians.append(statistics.median(float(v) for _, _, v, _ in fits(moved)))
    return min(medians), max(medians)


def table(W):
    out = fits(W)
    for names in dict.fromkeys(f[0] for f in out):
        print("   ", "+".join(names).ljust(26), " ".join(f"{float(s):.4f}({float(r):.0e})" for n, _, s, r in out if n == names))
    steps = [float(f[2]) for f in out]
    median = statistics.median(steps)
    print(f"    median {median:.4f}, mean {statistics.mean(steps):.4f}, from {min(steps):.4f} to {max(steps):.4f}")
    return median


def easy_lists(W):
    """lists of the fitted form: the real fit's other coefficients moved by up to 40%, plus u ln w / w^2, plus 1e-9 noise"""
    c = fit(W, SETS[1], 10)[2]
    for step in (mpf("1.80"), mpf("1.95"), mpf("2.05")):
        for seed in (1, 2):
            random.seed(100 * seed + int(step * 100))
            p, q, r, s, t = [c[i] * (1 + random.uniform(-.4, .4)) for i in range(1, 6)]
            u = random.uniform(-1, 1)
            random.seed(seed)

            def f(w):
                return w * w / step + p * w * log(w) + q * w + r * log(w) + s + t / w + u * log(w) / w ** 2

            P = {}
            for k in W:
                w = W[k]
                for _ in range(60):
                    h = w * mpf(10) ** -12
                    w -= (f(w) - k) / ((f(w + h) - f(w)) / h)
                P[k] = w * (1 + mpf(10) ** -9 * random.gauss(0, 1))
            yield f"easy step {float(step):.2f} seed {seed}", step, P


# the two conditions of the derivation

def curve(b0):
    """C^2 of the center's curve with atanh k = b0, and B, S0"""
    def g(B, S):
        return 2 / (pi ** 2 * B) * ellipk(-1 / (exp(4 * B * S + 2 * b0) - 1)) ** 2
    B = 2 / pi ** 2 * ellipk(-1 / (exp(2 * b0) - 1)) ** 2  # C(0) = 1
    return (lambda S: g(B, S)), B, b0 / (2 * B)


def cone(C2, m):
    s = m
    for _ in range(60):
        s = (m * C2(s)).real
    return findroot(lambda q: (q - m * C2(q)).real, (s, s * mpf("1.0001")), solver="secant")


def action(b0, om, n):
    """the complex number whose real part is a(w) and imaginary part 2 pi (k + beta(w)) on a solution"""
    mu = om ** 2 / (2 * n)
    C2, B, S0 = curve(mpf(b0))
    Sc = cone(C2, mu) if mu < .2 else mpf(1)
    h, R = min(S0, mpf(1)), Sc + 3
    path = [-S0, -S0 / 2 + 1j * h / 2, 1j * h, Sc + 1j * h, R, 4 * R, 40 * R]  # above both poles
    i = quad(lambda s: C2(s) / (4 * s * (s - mu * C2(s))), path + [inf])
    ci = 2 / (pi ** 2 * B) * (pi / 2) ** 2
    j = quad(lambda s: 1 / (s - mu * C2(s)) - 1 / (s + 1), path + [400 * R, inf])
    j += -log(1 - S0) + log(mu * ci)
    g = loggamma(mpc((n + 1) / 2, om)) + loggamma(mpc(0, -om)) + 1j * om * log(2)
    return -om ** 2 * i - 1j * om * j + pi * om / 2 - 1j * g.imag


def hard_lists(W):
    import numpy as np
    from scipy.interpolate import CubicSpline
    from scipy.optimize import fsolve

    mp.dps = 18
    state = {int(r["solution"]): (float(r["omega"]), float(atanh(mpf(r["k"])))) for r in rows("ladder_law_states.csv")}
    mp.dps = 25
    th = [.0275, .0278, .029, .0305, .0325, .035, .038, .042, .048, .056, .07, .09, .13]
    n = mpf(10) ** 9  # stands for D = infinity; 10^7 gives a limit 7e-5 low

    def gam(w):
        return float((loggamma(mpc((float(n) + 1) / 2, w)) + loggamma(mpc(0, -w)) + 1j * w * log(2)).imag)

    # action = -w^2 I(b) - i w J(b) + pi w/2 - i gam, J holding ln w^2: tabulate I and J from two values of w
    IJ = []
    for b in th:
        r = [complex(action(mpf(b), mpf(w), n)) - math.pi * w / 2 + 1j * gam(w) + 2j * w * math.log(w) for w in (8., 4.)]
        IJ.append(np.linalg.solve(np.array([[-64, -8j], [-16, -4j]]), np.array(r)))
    IJ = np.array(IJ)
    x0 = np.log(np.array(th) - .025)
    sp = [CubicSpline(x0, f) for f in (IJ[:, 0].real, IJ[:, 0].imag, IJ[:, 1].real, IJ[:, 1].imag)]

    def IJ_at(x):
        return sp[0](x) + 1j * sp[1](x), sp[2](x) + 1j * sp[3](x)

    def LL(x, w):
        i, j = IJ_at(x)
        return -w * w * i - 1j * w * j - 2j * w * math.log(w) + math.pi * w / 2 - 1j * gam(w)

    w20, b20 = state[20]
    gap = abs(LL(math.log(b20 - .025), w20) - complex(action(b20, mpf(w20), n)))
    xs = fsolve(lambda x: [float(IJ_at(x[0])[0].real)], [math.log(.0275 - .025)], xtol=1e-13)[0]
    limit = 2 * math.pi / -float(IJ_at(xs)[0].imag)
    print(f"  interpolated conditions against the full formula at solution 20: {gap:.1e}")
    print(f"  the construction's limit, from Re I = 0: step {limit:.5f} at shape number {math.tanh(.025 + math.exp(xs)):.5f}")
    for name, a, beta in (("hard a 8.9, beta -1.6", lambda w: 8.9, lambda w: -1.6),
                          ("hard a 5+1.5 ln w, beta -0.6-0.4 ln w", lambda w: 5 + 1.5 * math.log(w), lambda w: -.6 - .4 * math.log(w))):
        P = {}
        for k in W:
            guess = math.log((.0335 if k > 100 else state.get(k, state[100])[1]) - .025)

            def miss(x):
                v = LL(x[0], x[1])
                return [v.real - a(x[1]), v.imag / (2 * math.pi) - k - beta(x[1])]

            s, _, ok, _ = fsolve(miss, [guess, float(W[k])], full_output=True, xtol=1e-13)
            if ok == 1:
                P[k] = mpf(float(s[1]))
        print(f"  {name}: {len(P)} of {len(W)} solutions")
        yield name, mpf(f"{limit:.5f}"), P
    mp.dps = 40


def planted():
    W = computed()
    lists = list(easy_lists(W)) + list(hard_lists(W))
    with open(PLANTED, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["list", "limit", "solution", "omega"])
        for name, limit, P in lists:
            for k in sorted(P):
                out.writerow([name, mp.nstr(limit, 6), k, mp.nstr(P[k], 17)])
    print(f"wrote {os.path.relpath(PLANTED)}: {len(lists)} lists")


def stored():
    out = {}
    for r in rows("step_limit_planted.csv"):
        out.setdefault((r["list"], mpf(r["limit"])), {})[int(r["solution"])] = mpf(r["omega"])
    return out


def spoiled(W, seed):
    if MUT == "noise":
        random.seed(seed)
        return {k: W[k] * (1 + mpf(10) ** -4 * random.gauss(0, 1)) for k in sorted(W)}
    if MUT == "list":  # one solution missed after the 25th
        return {k - (k > 25): W[k] for k in W if k != 26}
    return W


def check():
    ok = True

    def verdict(good, text):
        nonlocal ok
        ok &= bool(good)
        print(("ok   " if good else "FAIL ") + text)

    for seed, ((name, limit), P) in enumerate(stored().items()):
        print(name)
        off = table(spoiled(P, seed)) - float(limit)
        if name.startswith("easy"):
            verdict(abs(off) <= .01 * float(limit), f"{name}: median within 1% of {float(limit)}, off by {off / float(limit):+.2%}")
        else:
            verdict(abs(off) <= .14, f"{name}: median within 0.14 of {float(limit)}, off by {off:+.3f}")
    print("computed solutions")
    median = table(spoiled(computed(), 99))
    verdict(abs(median - 1.97) <= .03, f"computed solutions: median within 1.97 +- 0.03, it is {median:.4f}")
    print("ok   step limit" if ok else "FAIL step limit")
    return ok


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--mutate=")]
    if args == ["fit"]:
        W = computed()
        print(f"{len(W)} computed solutions")
        table(W)
        low, high = spread(W)
        print(f"each omega moved by its last change in the data, 40 draws: median from {low:.4f} to {high:.4f}")
    elif args == ["planted"]:
        planted()
    elif args == ["--check"]:
        sys.exit(0 if check() else 1)
    else:
        sys.exit(__doc__)
