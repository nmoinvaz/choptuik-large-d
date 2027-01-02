#!/usr/bin/env python3
"""Equations of electronic oscillators against the higher solutions (notes/STORY_OSCILLATOR.md, #1326).

Run from the repository's root as `python3 solver/newmath/story_oscillator.py CMD`. A CMD exits 1 when its bar is missed.

  steps  [--mutate=same]         step of half the period against half a turn of the static solution, D 3 to 9.7
  rest   [--mutate=level]        closest approach to the static solution at D 4, on the light cone and at the center
  loop                           both conditions of a closed loop, gain and phase, with the closed-form slopes. Exits 1: the bar of 5 % is missed
  pulse  [--mutate=mass|tail]    shift of the next reversal per unit of a small pulse, D 4, nothing fitted, against the three values of notes/REST_KICK.md
  wave   [--mutate=mass]         the kernel of `pulse` against a march of the wave equation, and its start against the nonlinear equation of the mass
  carry  [--mutate=well]         the same wave carried through the exact potential of a reversal; a planted shift must come back
  score  [--kick=DIR]            `pulse` against the measured shifts, rest_kick.csv and rest_kick_places.csv in DIR (solver/matter/data). Exits 1: 0.9 and 0.2 miss
  log    [--kick=DIR]            the second-order part of finite pulses against the law of a flip-flop. Exits 1: it fails near the center
  write  [--kick=DIR]            all numbers to story_oscillator.csv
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
KICK = KW.get("kick", os.path.join(ROOT, "solver/matter/data"))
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
    R, H = loop_rows(), halves()[4.0]
    print("D 4, steps of h: " + " ".join(f"{H[k + 1] - H[k]:.3f}" for k in range(2, 6)) + "; of 1/h, equal for a fixed delay: " + " ".join(f"{1 / H[k] - 1 / H[k + 1]:.3f}" for k in range(2, 6)))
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


def well(c):
    """potential of an exact reversal at the distance c (notes/REST_WAVE.md section 1) and the u of its shift, which is 1/u"""
    S, C = np.sinh(c), np.cosh(c)
    gd = np.arctan(S)
    f, f1, f2 = 1 + S * gd, C * gd + S / C, S * gd + 1 + 1 / C**2
    return 0.25 / C**2 - (0 if MUT == "well" else 2) * (0.5 / C**2 + f2 / f - (f1 / f) ** 2), np.sqrt(C) * f


def march(h, U0, V, P, before=True, left=None, n=500):
    """Psi on the light cone where it meets the line of the next reversal, from Psi on U = U0"""
    E = math.exp(math.atanh(1 / S4))
    dU, dV, mid = (2 * h * E - U0) / n, np.diff(V), (V[1:] + V[:-1]) / 2
    for j in range(n):
        U = U0 + (j + 0.5) * dU
        k = (1.5 + before * well((U * E + mid / E) / 2 - h)[0] + well((U / E + mid * E) / 2 - h)[0]) * dU * dV / 16
        C = np.cumprod((1 + k) / (1 - k))
        q = left(U0 + (j + 1) * dU) if left else 0.0
        P = np.concatenate([[q], C * (q + np.cumsum((P[1:] * (1 + k) - P[:-1] * (1 - k)) / (1 - k) / C))])
    return P[-1]


def carried(h, place, x0):
    """`shift` read on the line of the next reversal. The zero of g on the cone comes LATE before the time that the static region counts"""
    E, late = math.exp(math.atanh(1 / S4)), (S4 * math.atanh(1 / S4) - math.log(2) - math.log(1.5) / 2) / 2
    T, a = h / E + math.sqrt(2) * (place * h + late), np.linspace(-5, 0, 1501)
    end = march(h, 2 * T, 2 * math.sqrt(2) * a, start(x0, a) * math.exp(-T / math.sqrt(2)))
    return end * math.sqrt(2) / 2 / math.pi * math.exp((1 + S4) * h / 2) * E / math.sqrt(2)


def measured():
    """{(solution, x0): {phi0: shift per amp}} on the finest grid that has all places in time"""
    out = defaultdict(dict)
    for r in csv.reader(open(os.path.join(KICK, "rest_kick.csv"))):
        if r[1:3] in (["160", "linear"], ["240", "linear"]):
            out[int(r[0]), float(r[5])][float(r[4])] = float(r[13])
    for r in csv.reader(open(os.path.join(KICK, "rest_kick_places.csv"))):
        if r[1] == "120" and r[5] in ("0.2", "0.3") and r[7] == "x":
            out[2, float(r[5])][float(r[3])] = float(r[9])
    return out


def carry():
    h, V, E = solved_h(2), np.linspace(-14, 0, 1501), math.exp(math.atanh(1 / S4))
    moved = lambda U, v: -8 * math.pi / 4 / math.sqrt(2) / true((U / E + v * E) / 2 - h) * np.exp((S4 * (v * E - U / E) / 2 - h) / 2)  # noqa: E731
    true = lambda c: well(c)[1]  # noqa: E731
    back = -march(h, 8.0, V, moved(8.0, V), before=False, left=lambda U: moved(U, -14.0)) * math.sqrt(2) / 2 / math.pi * math.exp((1 + S4) * h / 2)
    print(f"a planted shift of the next reversal comes back as {back:.5f}")
    if not os.path.exists(os.path.join(KICK, "rest_kick.csv")):
        return verdict(abs(back - 1) < 1e-3, "planted within 0.1 %")
    M, r = measured(), []
    for k in (2, 3):
        r += [carried(solved_h(k), p, 0.5) / M[k, 0.5][p] for p in TIMES[1:]]
        print(f"solution {k}, pulse half way: carried over measured " + " ".join(f"{v:.3f}" for v in r[-5:]))
    mean = sum(r) / len(r)
    print(f"solution 4, pulse half way, carried over {mean:.3f}: " + "  ".join(f"{p:.2f}: {carried(solved_h(4), p, 0.5) / mean:.0f}" for p in TIMES[1:]))
    return verdict(abs(back - 1) < 1e-3 and max(r) / min(r) < 1.2, "planted within 0.1 %, one factor for both solutions within 20 %")


def score_rows():
    M = measured()
    return [(k, x0, p, shift(solved_h(k), p, x0), M[k, x0][p]) for k, x0 in sorted(M) for p in TIMES]


def score():
    good = defaultdict(list)
    for k, x0, p, a, b in score_rows():
        good[k, x0].append(0.5 < a / b < 2)
        print(f"solution {k}, pulse at {x0}, {p:.2f}: calculated {a:.4g}, measured {b:.4g}, ratio {a / b:.2f}")
    for (k, x0), v in good.items():
        print(f"solution {k}, pulse at {x0}: {sum(v)} of {len(v)} within a factor 2")
    M = measured()
    for k, fast in ((2, 2.877418), (3, 3.092527)):
        t, v = 0.4 * solved_h(k), M[k, 0.5]
        print(f"solution {k}, half way, fall from 0.15 to 0.55: measured {v[0.15] / v[0.55]:.0f}, calculated {shift(solved_h(k), 0.15, 0.5) / shift(solved_h(k), 0.55, 0.5):.0f}, "
              f"rate 1.464 {math.exp(GROW * t):.0f}, fastest mode {math.exp(fast * t):.0f}")
    return verdict(all(all(v) for v in good.values()), "every place and time within a factor 2")


def log_rows():
    first, rows = {}, defaultdict(dict)
    for r in csv.reader(open(os.path.join(KICK, "rest_kick.csv"))):
        key = (r[0], r[1], r[4], r[5])
        if r[2] == "linear":
            first[key] = float(r[13])
        elif r[2] == "pulse" and r[12]:
            rows[key][float(r[6])] = float(r[12])
    out = []
    for key, v in sorted(rows.items()):
        if key[1] in ("160", "240") and key in first:
            s, noise = first[key], 1e-9 if key[0] == "2" else 1e-6
            e = max(v, key=lambda a: abs(s * a))
            if (s * e) ** 2 > 20 * noise and abs(s * e) < 0.1:
                out.append((int(key[0]), float(key[3]), float(key[2]), e, (v[e] - s * e) / (s * e) ** 2))
    return out


def log():
    R = log_rows()
    for k, x0, p, e, q in R:
        print(f"solution {k}, pulse at {x0}, {p:.2f}, amp {e:.0e}: second-order part over the square of the first {q:+.2f}")
    return verdict(all(q > 0.7 for *_, q in R), f"at least 0.7 everywhere, a flip-flop has {GROW / 2:.3f}")


def write():
    rows = [("steps", f"{D:g}", k, "ratio_to_half_static_turn", f"{a / b:.4f}") for D, k, a, b in step_rows()]
    rows += [("rest", 4, k, n, f"{v:.4g}") for k, t in rest_rows().items() for n, v in zip(("cone_least", "center_least_rate_less_1"), t) if v is not None]
    for D, k, dh, h, dA, A, g, t in loop_rows():
        rows += [("loop", f"{D:g}", k, n, f"{v:.4f}") for n, v in (("step_h", dh), ("step_h_solved", h), ("step_A", dA), ("step_A_solved", A), ("ln_gain_moves", g), ("turns", t))]
    rows += [("pulse", 4, k, f"x{x0}_phi{p:.2f}_rem{rem}", f"{shift(solved_h(k), p, x0, rem):.4g}") for k in (2, 3) for x0 in PLACES for p in TIMES for rem in (0, 0.5)]
    if os.path.exists(os.path.join(KICK, "rest_kick.csv")):
        rows += [("score", 4, k, f"x{x0}_phi{p:.2f}", f"{a:.4g} {b:.4g}") for k, x0, p, a, b in score_rows()]
        rows += [("carry", 4, k, f"x0.5_phi{p:.2f}_over_measured", f"{carried(solved_h(k), p, 0.5) / measured()[k, 0.5][p]:.3f}") for k in (2, 3) for p in TIMES[1:]]
        rows += [("log", 4, k, f"x{x0}_phi{p:.2f}_amp{e:.0e}", f"{q:.3f}") for k, x0, p, e, q in log_rows()]
    with open(OUT, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([("table", "D", "solution", "name", "value"), *rows])
    return True


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    R = list(csv.DictReader(open(OUT)))
    svg, blue, orange = G.Svg(900), G.SERIES[0], G.SERIES[1]
    top = G.caption(svg, 16, 24, "How far a small pulse moves the next reversal: a wave that scatters on the static field gives it, one growth rate does not",
                    "Four dimensions. Pulse half way between center and light cone. Dots: measured. Lines: calculated, nothing fitted.") + 12
    for i, (k, color) in enumerate(((2, blue), (3, orange))):
        v = {float(r["name"][-4:]): tuple(map(float, r["value"].split())) for r in R if r["table"] == "score" and r["solution"] == str(k) and r["name"].startswith("x0.5_")}
        h = solved_h(k)
        x, y = G.axes(svg, 78 + 430 * i, top + 22, 340, 300, (0, 0.6), (1, 2e4, "log"), "when the pulse is put in, as a part of the rest", "shift of the next reversal per unit pulse", yfmt=lambda u: f"{u:g}")
        svg.text(78 + 430 * i, top + 10, f"solution {k}", size=13, fill=color)
        for rate, name in ((GROW, "rate 1.46, the part that ends a rest"), (2.877418 if k == 2 else 3.092527, "rate of the fastest growing mode")):
            q = [(p, v[0.25][1] * math.exp(-rate * h * (p - 0.25))) for p in np.linspace(0.05, 0.55, 21)]
            q = [(p, u) for p, u in q if 1 < u < 2e4]
            svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="1.5" stroke-dasharray="{"2 4" if rate == GROW else "7 4"}" points="' + " ".join(f"{x(p):.1f},{y(u):.1f}" for p, u in q) + f'"><title>{name}</title></polyline>')
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="2.5" points="' + " ".join(f"{x(p):.1f},{y(shift(h, p, 0.5)):.1f}" for p in np.linspace(0.05, 0.55, 41)) + '"/>')
        for p, (_, seen) in v.items():
            svg.add(f'<circle cx="{x(p):.1f}" cy="{y(seen):.1f}" r="6" fill="{color}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
    svg.text(78, top + 380, "Gray lines go through the dot at 0.25 and have one growth rate.", size=12)
    svg.text(78, top + 398, "Dotted: 1.46, that of the part that ends a rest. Dashed: that of the solution's fastest growing mode.", size=12)
    low = G.footnote(svg, ["story_oscillator.csv, rest_kick.csv; notes/STORY_OSCILLATOR.md"], None, ["the calculated size depends on where it is read, by up to a factor 2"], top + 406)
    out, path = svg.finish(low), os.path.join(HERE, "story_oscillator.svg")
    if "check" in KW:
        return verdict(open(path, encoding="utf-8").read() == out, "the picture is that of the table")
    open(path, "w", encoding="utf-8").write(out)
    return True


if __name__ == "__main__":
    sys.exit(0 if {"steps": steps, "rest": rest, "loop": loop, "pulse": pulse, "wave": wave, "carry": carry, "score": score, "log": log, "write": write, "plot": plot}[next(a for a in sys.argv[1:] if not a.startswith("--"))]() else 1)
