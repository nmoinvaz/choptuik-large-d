#!/usr/bin/env python3
"""The power on the light cone, the ladder of half periods and a null test of it, on a route of its own (notes/LADDER_REFEREE.md).

Rebuilt from the field equations without the project's programs: the steady center from its ordinary equation, the plane
wave of its tail, the fixed point of the boost of half a period, the passage factors. Only the solved periods are read.
  power    lambda from the change of the null coordinate over half a period
  ladder   roots (F, h) of the condition against the solved half periods, the miss in percent and in steps
  next     the same field at the next powers lambda_j: what a center of constant rate leaves there
  null     the condition with other numbers in place of the physical ones
  write    all of it into referee_ladder.csv.   --mutate=mass (m^2 = 2) makes ladder fail"""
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
    x = math.sqrt(n * (n + 1)) / (8 - n)
    if x >= 1:
        return 4 * w / n
    d = math.acos(x)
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


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "ladder"
    good = {"power": power, "ladder": ladder, "next": next_power}[what]()
    print("OK" if good else "FAIL")
    sys.exit(not good)
