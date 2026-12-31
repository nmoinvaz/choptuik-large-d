#!/usr/bin/env python3
"""locked_pairs.py: how two modes of a pulsing background lock to its period and split (notes/LOCKED_PAIRS.md, #1335).

    locked_pairs.py check [--mutate=root|lock|coupling]   the formulas against random matrices and a planted pulsing oscillator; exit 1 on a miss
    locked_pairs.py data [--mutate=root]                  locked_pairs.csv: the split inside each lock from the points outside it, by a cubic; exit 1 on a miss

Two partners of a real linear system with period T (half an echoing period) have the multipliers mu of a real 2 x 2 block with trace t and determinant d.
With eps = 1 (the same after T) or -1 (flipped) their rates are m +- sqrt(Q), m = ln(d)/(2 T), Q = (arccosh(eps t/(2 sqrt d))/T)^2.
Q > 0: locked, two real rates; Q < 0: one pair that swings at sqrt(-Q) about the lock's own frequency.  Q is analytic in t and d where it is 0.
The planted system is x'' + 2 g x' + (a + 2 q cos 2 tau) x = 0, near a = 1 + g^2, where weakly pulsed Q = (q/2)^2 - (sqrt(a - g^2) - 1)^2.
--mutate=root fits the gap and not its square, lock takes the wrong eps, coupling takes q for q/2."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CSV = os.path.join(HERE, "locked_pairs.csv")
MUT = next((v[9:] for v in sys.argv if v.startswith("--mutate=")), ""); CMD = next((v for v in sys.argv[1:] if not v.startswith("--")), "check")


def square(t, d, T, eps):
    """Q of a block with trace t and determinant d"""
    z = eps * t / (2 * math.sqrt(d))
    if abs(z - 1) < 1e-3: w = z - 1; return (2 * w - w * w / 3 + 4 * w**3 / 45 - w**4 / 35) / T**2          # arccosh(1 + w)^2, one series on both sides of 0
    return (math.acosh(z) / T) ** 2 if z > 1 else -((math.acos(max(z, -1.0)) / T) ** 2)


def monodromy(a, q, g, n=400):
    """the map over one period pi of the pulsing, by the classical Runge-Kutta rule"""
    h = math.pi / n; y = np.eye(2)
    A = [np.array([[0, 1], [-(a + 2 * q * math.cos(2 * s)), -2 * g]]) for s in (h / 2) * np.arange(2 * n + 1)]
    for i in range(n):
        A0, A1, A2 = A[2 * i:2 * i + 3]; k1 = A0 @ y; k2 = A1 @ (y + h / 2 * k1); k3 = A1 @ (y + h / 2 * k2); k4 = A2 @ (y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


def inside(rows):
    """[(D, Q computed, Q from a cubic through the points with Q < 0)] for the points with Q > 0"""
    o = [r for r in rows if r[1] < 0]; m = np.mean([r[0] for r in o]); x = np.array([r[0] - m for r in o])
    if MUT == "root": c = np.polyfit(x, [math.sqrt(-r[1]) for r in o], 3); return [(D, Q, np.polyval(c, D - m) * abs(np.polyval(c, D - m))) for D, Q in rows if Q > 0]
    c = np.polyfit(x, [r[1] for r in o], 3); return [(D, Q, float(np.polyval(c, D - m))) for D, Q in rows if Q > 0]


def check():
    bad = []; rng = np.random.default_rng(3); T = 1.7; worst = 0.0; kinds = [0, 0]
    for _ in range(4000):                                       # 1. the formula against the eigenvalues
        M = rng.normal(size=(2, 2)); t, d = np.trace(M), np.linalg.det(M)
        if d < 1e-2: continue
        eps = 1 if t > 0 else -1; mu = np.linalg.eigvals(M).astype(complex); lam = np.log(eps * mu) / T; Q = square(t, d, T, -eps if MUT == "lock" and eps * t / 2 / math.sqrt(d) < 1 else eps)
        half = (lam[0] - lam[1]) / 2; kinds[int(Q > 0)] += 1; worst = max(worst, abs((half * half).real - Q), abs((lam.sum() / 2).real - math.log(d) / 2 / T))
    ok = worst < 1e-6 and min(kinds) > 500; bad += [] if ok else ["matrices"]; print("ok  " if ok else "FAIL", f"random blocks, {kinds[1]} locked and {kinds[0]} swinging: largest difference from the eigenvalues {worst:.1e}")
    g = 0.05; r = []
    for q in (0.02, 0.04, 0.08):                                # 2. the weak-pulsing law, errors of the next order in q
        e = 0.0
        for f in (-1.5, -0.6, 0.0, 0.6, 1.5):
            w = 1 + f * q / 2; M = monodromy(w * w + g * g, q, g); Q = square(np.trace(M), np.linalg.det(M), math.pi, -1); k = q if MUT == "coupling" else q / 2; e = max(e, abs(Q - (k * k - (w - 1) ** 2)) / (q / 2) ** 2)
        r.append(e)
    ok = r[0] < 0.03 and 1.6 < r[1] / r[0] < 2.6 and 1.6 < r[2] / r[1] < 2.6; bad += [] if ok else ["weak"]; print("ok  " if ok else "FAIL", "weak pulsing, Q against (q/2)^2 - detuning^2, relative to (q/2)^2, at q = 0.02, 0.04, 0.08: " + ", ".join(f"{e:.4f}" for e in r) + " (first order in q)")
    q = 0.25; rows = []                                         # 3. inside from outside, a strong pulsing
    for D in np.linspace(0.55, 1.45, 19): M = monodromy(D * D + g * g, q, g); rows.append((float(D), square(np.trace(M), np.linalg.det(M), math.pi, -1)))
    p = inside(rows); e = max(abs(b - a) for _, a, b in p) / max(a for _, a, _ in p); ok = len(p) >= 3 and e < 0.05; bad += [] if ok else ["inside"]
    print("ok  " if ok else "FAIL", f"planted lock at q = {q}: {len(p)} points inside from {len(rows) - len(p)} outside, largest error {100 * e:.1f} % of the peak")
    print("PASS" if not bad else "FAIL: " + ", ".join(bad)); return 1 if bad else 0


def data():
    by = {}; bad = 0
    for r in csv.DictReader(open(CSV)): by.setdefault(r["spot"], []).append((float(r["D"]), float(r["Q"])))
    print("| lock | edges from outside | D: half split from outside, computed |\n|---|---|---|")
    for s, rows in by.items():
        rows.sort(); o = [v for v in rows if v[1] < 0]
        if len(o) < 5: print(f"| {s} | too few points outside | |"); continue
        near = [v for v in inside(rows)][:3]; m = np.mean([v[0] for v in o]); z = sorted(v.real + m for v in np.roots(np.polyfit([v[0] - m for v in o], [v[1] for v in o], 3)) if abs(v.imag) < 1e-9 and rows[0][0] < v.real + m < rows[-1][0])
        miss = max(abs(math.sqrt(max(b, 0)) / math.sqrt(a) - 1) for _, a, b in near); bad += miss > 0.05
        print(f"| {s} | {', '.join(f'{v:.3f}' for v in z)} | " + "; ".join(f"{D:g}: {math.sqrt(max(b, 0)):.4f}, {math.sqrt(a):.4f}" for D, a, b in near) + f" (largest miss {100 * miss:.1f} %) |")
    print("PASS" if not bad else "FAIL"); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(data() if CMD == "data" else check())
