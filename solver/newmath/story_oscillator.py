#!/usr/bin/env python3
"""Equations of electronic oscillators against the higher solutions (notes/STORY_OSCILLATOR.md, #1326).

Run from the repository's root as `python3 solver/newmath/story_oscillator.py CMD`. A CMD exits 1 when its bar is missed.

  steps  [--mutate=same]         step of half the period against half a turn of the static solution, D 3 to 9.7
  rest   [--mutate=level]        closest approach to the static solution at D 4, on the light cone and at the center
  loop                           both conditions of a closed loop, gain and phase, with the closed-form slopes. Exits 1: the bar of 5 % is missed
  pulse  [--mutate=mass|tail]    shift of the next reversal per unit of a small pulse, D 4, nothing fitted, against the three values of notes/REST_KICK.md
  wave   [--mutate=mass]         the kernel of `pulse` against a march of the wave equation, and its start against the nonlinear equation of the mass
  write                          all numbers to story_oscillator.csv
  plot   [--check]               story_oscillator.svg

pulse: a = ln(r/r_cone), U = T - X, V = T + X = 2 sqrt(2) a on an outgoing cone. A pulse dphi makes dy = 4 sqrt2 (dphi - 2 int e^(-2(a-a')) dphi da'), Psi = r dy obeys
4 Psi_UV = m^2 Psi, m^2 = 3/2, and the unperturbed y nears the next reversal as 1 - 4 exp(-2(s-1) rem), rem the time left. Seen is what the plan of the experiment told."""
import csv
import math
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT, OUT = KW.get("mutate"), os.path.join(HERE, "story_oscillator.csv")
S4, GROW = math.sqrt(3), 2 * (math.sqrt(3) - 1)
PLACES, TIMES = (0.1, 0.5, 0.9), (0.05, 0.15, 0.25, 0.35, 0.45, 0.55)
SEEN = {0.1: -919.0, 0.5: 71.0, 0.9: 8.0}                       # solution 2, a quarter of the way through the rest


def verdict(ok, text):
    print(("pass: " if ok else "FAIL: ") + text)
    return ok


def halves():
    """{D: {solution: half the period}} from solutions_all_D.csv"""
    out = defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/solutions_all_D.csv"))):
        if r["best"] == "1":
            out[float(r["D"])][int(r["solution"])] = float(r["Delta"]) / 2
    return out


def static(D):
    """half a turn of the static solution's own oscillation r^(-n/2 +- i sqrt(2n - n^2/4)), in ln r; none from D 10 on"""
    a = 2 * (D - 2) - (D - 2) ** 2 / 4
    return math.pi / math.sqrt(a) if a > 0 else math.inf


def step_rows():
    H = halves()
    return [(D, k, H[D][k + 1] - H[D][k], static(D)) for D in sorted(H) if D < 10 for k in sorted(H[D]) if k > 1 and k + 1 in H[D]]


def steps():
    R = [(D, k, static(D) if MUT == "same" else a, b) for D, k, a, b in step_rows()]
    for D, k, a, b in R:
        print(f"D {D:<7g} {k} to {k + 1}: step {a:.4f}, half a static turn {b:.4f}, ratio {a / b:.3f}")
    near = [D for D, _, a, b in R if abs(a / b - 1) < 0.022]
    far = [a / b for D, _, a, b in R if D in (3.5, 5.0, 7.0)]
    beyond = {D: len(v) for D, v in halves().items() if 10 <= D < 21 and len(v) > 3}
    print(f"within 2.2 % at D {min(near)} to {max(near)} only; D 10 to 20 has {len(beyond)} dimensions with four solutions or more, where the static one does not turn")
    return verdict(3.9 <= min(near) and max(near) <= 4.1 and min(abs(v - 1) for v in far) > 0.1 and len(beyond) > 0, "the step is not half a static turn, the two cross near D 4.1")


def cone_least(k):
    Q = sorted((float(r["s"]), math.sqrt(2) * float(r["rate"]), float(r["half_period"])) for r in csv.DictReader(open(os.path.join(HERE, "cone_waves.csv"))) if r["D"] == "4" and r["solution"] == str(k))
    h = Q[0][2]
    return min(1 - abs(g) for _, g, _ in Q), h


def rest_rows():
    F = {int(r["solution"]): float(r["least_rate"]) for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))) if r["D"] == "4"}
    return {k: (cone_least(k)[0], F[k] - 1 if k in F else None) for k in range(2, 7)}


def rest():
    R = rest_rows()
    for k, (a, b) in R.items():
        print(f"solution {k}: least 1 - |g| on the cone {a:.2e}" + (f", least rate at the center less 1: {b:.4f}" if b else ""))
    c = [R[k][1] / R[k + 1][1] for k in (3, 4, 5)]
    c = [v * 7 for v in c] if MUT == "level" else c
    cone = [R[k][0] / R[k + 1][0] for k in (2, 3)]
    two = math.exp(-GROW * 1.844 * 5.464 / 6.928)
    print(f"falls per solution: cone {cone[0]:.1f}, {cone[1]:.1f}, then through zero; two real exponentials give {1 / two:.1f}. Center {c[0]:.2f}, {c[1]:.2f}, {c[2]:.2f}")
    return verdict(max(c) < 1.3 and min(cone) > 4, "the cone comes close to the static solution, the center does not")


def loop_rows():
    sys.argv, keep = sys.argv[:1], sys.argv
    sys.path.insert(0, HERE)
    import rest_length as rl
    sys.argv = keep
    S, out = rl.solved(), []
    for D in (4.0, 5.0):
        for k in (2, 3, 4, 5):
            (h0, A0), (h1, A1) = S[D, k][:2], S[D, k + 1][:2]
            Gh, GA = rl.slopes(D, (h0 + h1) / 2, (A0 + A1) / 2)
            dh, dA = np.linalg.solve([[Gh.real, GA.real], [Gh.imag, GA.imag]], [0, -2 * math.pi])
            drift = (rl.parts_ratio(D, h1, A1) - rl.parts_ratio(D, h0, A0))
            out.append((D, k, dh, h1 - h0, dA, A1 - A0, drift.real, -drift.imag / 2 / math.pi))
    return out


def loop():
    R = loop_rows()
    for D, k, dh, h, dA, A, g, t in R:
        print(f"D {D:g}, {k} to {k + 1}: step of h {dh:.4f}, solved {h:.4f} ({100 * (dh / h - 1):+.1f} %); of A {dA:.4f}, solved {A:.4f} ({100 * (dA / A - 1):+.1f} %); ln gain moves by {g:+.3f}, phase by {t:.3f} of a turn")
    return verdict(all(abs(r[2] / r[3] - 1) < 0.05 and abs(r[4] / r[5] - 1) < 0.05 for r in R if r[0] == 4 and r[1] > 3), "both steps within 5 % at D 4 from solution 4 on")


def start(x0, a, width=0.05):
    """Psi = r dy of the pulse on its outgoing cone, r_cone = 1"""
    f = np.exp(-((np.exp(a) - x0) / width) ** 2)
    v = np.exp(2 * a) * f
    inner = np.concatenate([[0], np.cumsum((v[1:] + v[:-1]) / 2 * np.diff(a))])
    return 4 * math.sqrt(2) * (np.exp(a) * f - (0 if MUT == "tail" else 2) * np.exp(-a) * inner)


def on_cone(x0, dU, m2=1.5, N=6000):
    """Psi on the light cone a distance dU in U later"""
    from scipy.special import i0
    a = np.linspace(math.log(1e-3), 0, N)
    return np.trapezoid(np.gradient(start(x0, a), a) * i0(np.sqrt(-m2 * dU * 2 * math.sqrt(2) * a)), a)


def shift(h, place, x0, rem=0.0):
    """d(shift)/d(amp) of the next reversal, positive for later if phi grows with r; read with the time rem left"""
    way = h * (1 - place) - rem
    if way <= 0:
        return math.nan
    return on_cone(x0, 2 * math.sqrt(2) * way, 1e-9 if MUT == "mass" else 1.5) * math.exp(way + GROW * rem) / (4 * GROW)


def solved_h(k):
    return halves()[4.0][k]


def pulse():
    for k in (2, 3):
        for x0 in PLACES:
            print(f"solution {k}, pulse at {x0}: " + "  ".join(f"{p:.2f}: {shift(solved_h(k), p, x0):.3g} ({shift(solved_h(k), p, x0, 0.5):.3g})" for p in TIMES))
    print("in brackets: read 0.5 before the reversal")
    got = {x0: shift(solved_h(2), 0.25, x0) for x0 in PLACES}
    for x0, v in got.items():
        print(f"pulse at {x0}: {v:.1f}, seen {SEEN[x0]:.1f}, size ratio {abs(v / SEEN[x0]):.2f}")
    for x0, v in SEEN.items():
        print(f"a pulse at {x0}: the rest has no end by a reversal at the amplitude {1 / GROW / v:+.1e}, and half of that moves it by {math.log(2) / GROW:.3f} instead of {0.5 / GROW:.3f}")
    return verdict(all(0.5 < abs(v / SEEN[x0]) < 2 for x0, v in got.items()) and got[0.5] * got[0.9] > 0, "sizes within a factor 2 of the three values seen")


def wave():
    a = np.linspace(-6, 0, 1501)
    V, P, dU, n = 2 * math.sqrt(2) * a, start(0.5, a), 6.0, 1500
    step, kick = dU / n, (1.0 if MUT == "mass" else 1.5) / 16 * (dU / n) * np.diff(V)
    for _ in range(n):
        Q = np.zeros_like(P)
        for i in range(1, len(P)):
            Q[i] = (Q[i - 1] * (1 + kick[i - 1]) + P[i] * (1 + kick[i - 1]) - P[i - 1] * (1 - kick[i - 1])) / (1 - kick[i - 1])
        P = Q
    want = on_cone(0.5, dU)
    eps, f = 1e-6, lambda u: np.exp(-((np.exp(u) - 0.5) / 0.05) ** 2)
    F, b, d = 0.5, np.linspace(-6, 0, 20001), 1e-5
    for u, v in zip(b, b[1:]):
        rate = lambda x, y: 1 - y - (1 + eps * math.sqrt(2) * (f(x + d) - f(x - d)) / 2 / d) ** 2 * y  # noqa: E731
        k1 = rate(u, F)
        F += (v - u) * rate((u + v) / 2, F + (v - u) / 2 * k1)
    got = (1 / F - 2) / eps
    flat = start(0.5, np.linspace(-6, 0, 20001))[-1]
    print(f"on the cone: kernel {want:.4f}, march {P[-1]:.4f}; start on the cone: linear {flat:.5f}, nonlinear {got:.5f}")
    return verdict(abs(P[-1] / want - 1) < 0.01 and abs(got / flat - 1) < 0.01, "both within 1 %")


def write():
    rows = [("steps", f"{D:g}", k, "ratio_to_half_static_turn", f"{a / b:.4f}") for D, k, a, b in step_rows()]
    rows += [("rest", 4, k, n, f"{v:.4g}") for k, t in rest_rows().items() for n, v in zip(("cone_least", "center_least_rate_less_1"), t) if v is not None]
    for D, k, dh, h, dA, A, g, t in loop_rows():
        rows += [("loop", f"{D:g}", k, n, f"{v:.4f}") for n, v in (("step_h", dh), ("step_h_solved", h), ("step_A", dA), ("step_A_solved", A), ("ln_gain_moves", g), ("turns", t))]
    rows += [("pulse", 4, k, f"x{x0}_phi{p:.2f}_rem{rem}", f"{shift(solved_h(k), p, x0, rem):.4g}") for k in (2, 3) for x0 in PLACES for p in TIMES for rem in (0, 0.5)]
    with open(OUT, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([("table", "D", "solution", "name", "value"), *rows])
    return True


if __name__ == "__main__":
    sys.exit(0 if {"steps": steps, "rest": rest, "loop": loop, "pulse": pulse, "wave": wave, "write": write}[next(a for a in sys.argv[1:] if not a.startswith("--"))]() else 1)
