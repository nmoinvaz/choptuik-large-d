#!/usr/bin/env python3
"""Equations of electronic oscillators against the higher solutions (notes/STORY_OSCILLATOR.md, #1326).

Run from the repository's root as `python3 solver/newmath/story_oscillator.py CMD`. A CMD exits 1 when its bar is missed.

  steps  [--mutate=same]         step of half the period against half a turn of the static solution, D 3 to 9.7
  rest   [--mutate=level]        closest approach to the static solution at D 4, on the light cone and at the center
  gain   [--mutate=mass|sign|factor|period]  the gain L of the loop from the center's rate alone, no constant: size 1 and no turn at the solutions, D 4, 4.5 and 5
  next   [--mutate=back]         solutions 5 and 6 at D 4 from L = 1 and the courses of the two solutions before, and solution 7
  core                           the answer of the core to a changing rate against two identities
  zeros                          the points with L = 1 of free fits to the held fields of rest_held.csv, without those near solutions 2 and 3
  count                          growing numbers of the return map at D 4, and where the calculated phase of the loop ends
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
    rl, = near("rest_length")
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


def near(*names):
    """modules of this folder, which read the command line when they are loaded"""
    sys.argv, keep = sys.argv[:1], sys.argv
    sys.path.insert(0, HERE)
    out = [__import__(v) for v in names]
    sys.argv = keep
    return out


def answer(n, F, rate, zs):
    """a steady core of the rate F at ln(r/T) = zs, T the time at which the center had the field of the point: y - 1, its slope, and the change of y at fixed r and phi
    when the center's field sqrt2 phi moves by e^(rate tau). Equations of growth_low_d.core_tail"""
    from scipy.integrate import solve_ivp

    def rhs(l, Y):
        x = math.exp(l)
        P, L, g, psi, chi, M, dg, _ = Y
        G = math.exp(L)
        c, v = (n - 1) * G - n / 2 * g, x - g / 2
        hp = (F / math.sqrt(2) + P * c / n) / v
        e = (-rate * (psi + 2 / n * x * chi) + 0.5 * dg * hp + chi * c / n + P * ((n - 1) * G * M - n / 2 * dg) / n) / v
        return [n / 2 * (hp - (n + 2) / n * P), 2 * x * x * P * P, (n - 1) * (G - g), x * chi, n / 2 * (e - (n + 2) / n * chi), 4 * x * x * P * chi, (n - 1) * (G * M - dg), x * P]
    l = np.linspace(math.log(1e-6), 6.0, 6000)
    P, L, g, psi, chi, M, dg, f = solve_ivp(rhs, (l[0], l[-1]), [-F / math.sqrt(2), 0, 1, 1, rate, 0, 0, 0], method="DOP853", rtol=1e-11, atol=1e-14, dense_output=True).sol(l)
    G, T = np.exp(L), math.sqrt(2) * f / F
    y, z = (n - 1) * (G / g - 1), l - T
    slope = np.gradient(y, z)
    change = ((n - 1) * G / g * (M - dg / g) + slope * math.sqrt(2) * psi / F) * np.exp(rate * T) / math.sqrt(2)
    return np.interp(zs, z, y - 1), np.interp(zs, z, slope), np.interp(zs, z, change)


def turned(n, F, rate, zs):
    """the change against the tail of the center's own moment: E0 + rate E1 + rate^2 E2 + ..., E0 = 0 and E1 = -d(tail)/dF"""
    _, slope, change = answer(n, F, rate, zs)
    return change - slope / F


def core():
    rw, = near("rest_wave")
    zs, worst = np.array([0.0, 0.3, 0.6, 1.0]), 0.0
    for n, F in ((2.0, 1.6), (2.0, 2.0), (2.0, 2.6), (3.0, 1.7)):
        tail = lambda v: rw.phi_tail(n, np.full(len(zs), v), zs)  # noqa: B023, E731
        a, b = turned(n, F, 0.1, zs), turned(n, F, -0.1, zs)
        E1, E2, want = (a - b) / 0.2, (a + b) / 0.02, -(tail(F + 0.04) - tail(F - 0.04)) / 0.08
        E0 = turned(n, F, 1e-3, zs) - 1e-3 * E1
        worst = max(worst, np.abs(E0).max(), np.abs(E1 - want).max())
        print(f"D {n + 2:g}, F {F}: largest E0 {np.abs(E0).max():.1e}, E1 off by {np.abs(E1 - want).max():.1e}; tail {np.round(tail(F), 4)}, E2 {np.round(E2, 4)}")
    return verdict(worst < 2e-3, f"both identities within {worst:.1e}")


TOOLS = {}


def tools(D):
    """tail of the steady core, its E2, and the factor of its wave at the later reversals (notes/REST_LENGTH_REVIEW.md section 4), as functions of the rate"""
    if D not in TOOLS:
        import mpmath as mp
        from scipy.interpolate import RectBivariateSpline
        rl, rw = near("rest_length", "rest_wave")
        n, m, w0 = D - 2, math.sqrt(2 - (D - 2) / 4), 2 * math.atanh(1 / math.sqrt(D - 1))
        a, b, zg = np.round(np.arange(1.1, 8, 0.02), 2), np.linspace(-0.6, 4, 231), np.linspace(0, 1.6, 33)

        def factor(F):
            F = max(F, math.sqrt(8 / (8 - n)) + 0.005)                      # below it the tail does not oscillate
            q = next(q for g in np.roots([F * F - 1, n * F * F, 2 * n * F * F]) for q in [np.log(g / (math.sqrt(n) * F) / m + (n / 2 + g) / math.sqrt(n) / m + 0j)] if q.imag < 0)
            return rl.between(D, mp.mpc(q) - w0 / 2)
        Fg, Fe = np.linspace(1.16, 8, 60), np.round(np.arange(1.2, 8.01, 0.1), 3)
        v = np.array([factor(F) for F in Fg])
        size, turn = np.log(np.abs(v)), np.unwrap(np.angle(v))
        TOOLS[D] = (rl, RectBivariateSpline(a, b, np.array([rw.phi_tail(n, np.full(b.size, v), b) for v in a])),
                    RectBivariateSpline(Fe, zg, np.array([(turned(n, F, 0.1, zg) + turned(n, F, -0.1, zg)) / 0.02 for F in Fe])), lambda F: np.exp(np.interp(F, Fg, size) + 1j * np.interp(F, Fg, turn)))
    return TOOLS[D]


def rest_of(D, k, last=0.7):
    """the center during a rest: shares x up to `last`, field over A, rate times h over A, and the origin of ln(time left). D 4 from solution_harmonics.csv, else from the tabulated rate"""
    from scipy.interpolate import CubicSpline
    rl, *_ = tools(D)
    if D == 4:
        c, x = rl.center(k), np.linspace(0.04, last, 160)
        share = (c["L"][0] - c["L"]) / (c["L"][0] - c["L"][-1])
        return dict(D=D, h=c["h"], A=c["A"], x=x, g=np.interp(x, share, c["f"]) / c["A"], G=np.interp(x, share, c["F"]) * c["h"] / c["A"], v=c["L"][0] + S4 * c["A"] - c["h"] / 2)
    pick = lambda name: [r for r in csv.DictReader(open(os.path.join(HERE, name))) if float(r["D"]) == D and r["solution"] == str(k)]  # noqa: E731
    share, F = np.array([(float(r["share"]), float(r["rate"])) for r in pick("rest_shape.csv")]).T
    low = pick("rest_least.csv")[0]
    h, x, line = float(low["half_period"]), np.linspace(0.05, last, 160), CubicSpline(share, F)
    A, whole, edge = h * float(low["mean_rate"]) / 2, line.antiderivative(), rl.EDGE
    e = [h * 0.05 * F[i] * math.exp(np.interp(D, sorted(edge), [math.log(edge[q][i]) for q in sorted(edge)])) for i in (0, -1)]
    first = (2 * A - h * (whole(0.95) - whole(0.05))) / sum(e) * e[0] - A
    return dict(D=D, h=h, A=A, x=x, g=(first + h * (whole(x) - whole(0.05))) / A, G=line(x) * h / A, v=rl.OFFSET[D, k])


def gain_of(c, h=None, A=None, change=1, factor=True, depths=(0.6, 1.0)):
    """L: the core's wave over what cancels the tails of the later reversals, the relation of notes/REST_LENGTH.md section 1 with the constant left out"""
    rl, tail, E2, passed = tools(c["D"])
    h, A, n, s = h or c["h"], A or c["A"], c["D"] - 2, math.sqrt(c["D"] - 1)
    h *= 1.05 if MUT == "period" else 1
    change, factor = -change if MUT == "sign" else change, factor and MUT != "factor"
    F, f, lT, rn, out = A * c["G"] / h, A * c["g"], c["v"] - s * A + h / 2 - h * c["x"], math.sqrt(n), []
    faster = change * np.gradient(F, c["x"]) / h
    for z in depths:
        X, T = rn * (lT + z), rn * f + h * rn / 2 * s
        i = (X < 0) & (X * X > 1.02 * T * T + 1)
        Q, v = np.clip(F[i], 1.2, 7.9), faster[i]
        y, y1 = tail.ev(Q, z) - v * E2.ev(Q, z), tail.ev(Q, z, dy=1) - v * E2.ev(Q, z, dy=1)
        E = np.exp(rn * X[i] / 2)
        run = rl.flux(c["D"], h, X[i], T[i], y * E, (y1 / rn + y * rn / 2) * E, 2.0 if MUT == "mass" else None)
        out.append(np.sum(np.diff(np.r_[0, run]) * (passed(F[i]) if factor else 1)) / rl.target(c["D"], h))
    return complex(np.mean(out))


STATES = [(4.0, k) for k in (2, 3, 4, 5, 6)] + [(4.5, k) for k in (4, 5, 6)] + [(5.0, k) for k in (4, 5, 6, 7)]


def gain():
    size_turn, ok = lambda v: f"{abs(v):.3f} at {np.angle(v) / 2 / math.pi:+.3f}", True  # noqa: E731
    for D, k in STATES:
        c = rest_of(D, k)
        L = gain_of(c)
        good = abs(abs(L) - 1) < (0.2 if D == 5 else 0.1) and abs(np.angle(L)) < 2 * math.pi * (0.1 if D == 5 else 0.05)
        ok &= good
        print(f"D {D:g}, solution {k}: steady {size_turn(gain_of(c, change=0, factor=False))}, with the factor {size_turn(gain_of(c, change=0))}, with the change of the rate {size_turn(L)}" + ("" if good else "   over the bar"), flush=True)
    return verdict(ok, "size within 0.1 of 1 and 0.05 of a turn at D 4 and 4.5, 0.2 and 0.1 at D 5")


def reading_rows():
    """L at D 4 on other curves and with other ends of the integral"""
    out = [(k, f"depth_{z}", gain_of(rest_of(4.0, k), depths=(z,))) for k in (3, 4, 5, 6) for z in (0.4, 0.6, 0.8, 1.0, 1.3)]
    return out + [(k, f"end_{e}", gain_of(rest_of(4.0, k, e))) for k in (3, 4, 5, 6) for e in (0.5, 0.6, 0.7, 0.8)]


def period_rows():
    """h and A from L = 1 with the course of the rate of solution j, in percent off those of k, D 4"""
    from scipy.optimize import fsolve
    C, out = {k: rest_of(4.0, k) for k in (3, 4, 5, 6)}, []
    for j in (3, 4, 5, 6):
        for k in range(j, 7):
            u = fsolve(lambda u, j=j: (lambda q: (q.real, q.imag))(np.log(gain_of(C[j], *u))), (C[k]["h"], C[k]["A"]), xtol=1e-6, epsfcn=1e-6)
            out.append((j, k, 100 * (u[0] / C[k]["h"] - 1), 100 * (u[1] / C[k]["A"] - 1)))
    return out


def next_rows():
    """h and A of solution k from L = 1 with the course of k - 2 and k - 1 carried on linearly, in percent off; h from an equal step; and solution 7. D 4"""
    from scipy.optimize import fsolve
    C, out = {k: rest_of(4.0, k) for k in (3, 4, 5, 6)}, []
    for k in (5, 6, 7):
        a, b = C[k - 2], C[k - 1]
        t = -1 if MUT == "back" else 2
        c = dict(D=4.0, x=a["x"], **{q: a[q] + t * (b[q] - a[q]) for q in ("g", "G", "v")})
        step = 2 * b["h"] - a["h"], 2 * b["A"] - a["A"]
        u = fsolve(lambda u, c=c: (lambda q: (q.real, q.imag))(np.log(gain_of(c, *u))), step, xtol=1e-6, epsfcn=1e-6)
        out.append((k, *u, step[0]) if k == 7 else (k, 100 * (u[0] / C[k]["h"] - 1), 100 * (u[1] / C[k]["A"] - 1), 100 * (step[0] / C[k]["h"] - 1)))
    return out


def next_solution():
    R = next_rows()
    for k, h, A, step in R[:2]:
        print(f"D 4, solution {k} from the two before: h {h:+.3f} %, A {A:+.3f} %; an equal step of h {step:+.3f} %")
    print(f"D 4, solution 7, not solved: h {R[2][1]:.4f}, A {R[2][2]:.4f}, period {2 * R[2][1]:.3f}; an equal step gives the period {2 * R[2][3]:.3f}")
    return verdict(all(abs(h) < 0.1 and abs(A) < 1 for _, h, A, _ in R[:2]), "h within 0.1 % and A within 1 %")


def zero_rows():
    rh, = near("rest_held")
    from scipy.optimize import least_squares
    out = []
    for far in (0.0, 0.4, 0.6):
        Q = [r for r in rh.fields() if min(math.hypot(r["h"] - rh.SOLVED[k][0], r["A"] - rh.SOLVED[k][1]) for k in (2, 3)) > far]
        h, A, c = (np.array([r[x] for r in Q]) for x in ("h", "A", "c"))
        for order, box in ((1, (1.0, 9.0, 1.5, 9.5)), (2, (3.4, 6.1, 3.6, 6.4))):
            a, b, rms = rh.two_parts(h, A, c, (1, order), tries=12)
            found = []
            for x in np.linspace(*box[:2], 14):
                for y in np.linspace(*box[2:], 14):
                    o = least_squares(lambda u: (lambda v: (v.real, v.imag))(complex(1 - b(np.array(u[0]), np.array(u[1])) / a(np.array(u[0]), np.array(u[1])))), (x, y), max_nfev=60)  # noqa: B023
                    if o.cost < 1e-16 and box[0] < o.x[0] < box[1] and box[2] < o.x[1] < box[3] and all(math.hypot(*(o.x - q)) > 1e-3 for q in found):
                        found.append(o.x)
            out.append((far, len(Q), order, rms, sorted(map(tuple, found))))
    return out, rh.SOLVED


def zeros():
    R, S = zero_rows()
    ok = True
    for far, number, order, rms, found in R:
        named = {k: min(found, key=lambda q: math.hypot(q[0] - S[k][0], q[1] - S[k][1])) for k in ((2, 3, 4) if order == 1 else (2, 3))}
        off = {k: [100 * (q[i] - S[k][i]) / (S[max(k, 3)][i] - S[max(k, 3) - 1][i]) for i in (0, 1)] for k, q in named.items()}
        ok &= max(map(abs, off[2] + off[3])) < 10 and (order == 2 or max(map(abs, off[4])) < 25) and (order == 1 or len(found) == 2)
        print(f"{number} fields farther than {far} from both, exponents of order {order}, rms {rms:.4f}: {len(found)} points with L = 1, " + ", ".join(f"({h:.3f}, {A:.3f})" for h, A in found)
              + "; off in % of a step, h and A: " + ", ".join(f"{k} {v[0]:+.1f} {v[1]:+.1f}" for k, v in off.items()))
    return verdict(ok, "solutions 2 and 3 within 10 % of a step, 4 within 25 %, none besides 2 and 3 inside the fields")


def count_rows():
    gl, = near("growth_low_d")
    grow, cone = defaultdict(set), {}
    for r in csv.DictReader(open(os.path.join(HERE, "growth_low_d.csv"))):
        if r["D"] == "4" and r["solution"] in "234" and float(r["rate"]) > 0.1 and abs(float(r["phase"])) < 1e-3:
            grow[int(r["solution"]), r["grid"]].add(r["rank"])
        if r["D"] == "4":
            cone[r["solution"]] = float(r["cone_rate"])
    out = [("growing", 4.0, k, len(v)) for (k, _), v in sorted(grow.items())]
    for r in csv.DictReader(open(os.path.join(HERE, "growth_low_d_path.csv"))):
        D = float(f"{float(r['D']):.4g}")
        if D in (3.5, 4.0, 4.5, 5.0):
            w = gl.Wall(D, float(r["period"]), float(r["rho0"]))
            out.append(("end", D, int(r["solution"]), (w.at0 + math.pi / 3) / math.pi - float(w.shift(w.top)) - 2 * int(r["solution"])))
            if D == 4:
                out.append(("miss", D, int(r["solution"]), w.turns(cone[r["solution"]]) - float(w.shift(cone[r["solution"]]))))
    return out


def count():
    R = count_rows()
    for name, D, k, v in R:
        print(f"D {D:g}, solution {k}: " + (f"{v} growing numbers on one grid" if name == "growing" else f"the calculated phase ends {v:+.3f} of a half turn from {2 * k}" if name == "end" else f"it misses the rate of the light cone by {v:+.3f} of a half turn"))
    return verdict(all(v == 2 * k for name, _, k, v in R if name == "growing") and all(v < 0 for name, D, _, v in R if name == "end" and D <= 4), "2k growing numbers at D 4, and the phase has room for 2k up to there")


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
    for D, k in STATES:
        c = rest_of(D, k)
        rows += [("gain", f"{D:g}", k, n, f"{abs(v):.4f} {np.angle(v) / 2 / math.pi:+.4f}") for n, v in (("steady", gain_of(c, change=0, factor=False)), ("factor", gain_of(c, change=0)), ("change", gain_of(c)))]
    rows += [("reading", 4, k, n, f"{abs(v):.4f} {np.angle(v) / 2 / math.pi:+.4f}") for k, n, v in reading_rows()]
    rows += [("period", 4, k, f"course_of_{j}_h_A_off_percent", f"{a:+.2f} {b:+.2f}") for j, k, a, b in period_rows()]
    R = next_rows()
    rows += [("next", 4, k, name, f"{v:+.3f}") for k, *u in R[:2] for name, v in zip(("h_off_percent", "A_off_percent", "equal_step_h_off_percent"), u)]
    rows += [("next", 4, 7, name, f"{v:.3f}") for name, v in (("period", 2 * R[2][1]), ("A", R[2][2]), ("equal_step_period", 2 * R[2][3]))]
    rows += [("zeros", 4, "", f"far{far}_order{order}", " ".join(f"{h:.4f} {A:.4f}" for h, A in q)) for far, _, order, _, q in zero_rows()[0]]
    rows += [("count", f"{D:g}", k, name, v if name == "growing" else f"{v:.3f}") for name, D, k, v in count_rows()]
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
    R = [r for r in csv.DictReader(open(OUT)) if r["table"] == "gain" and r["D"] in ("4", "4.5")]
    svg, side, span, x0 = G.Svg(760), 430, 2.5, 60
    span_of = {D: "{:.2f} to {:.2f}".format(*(f(float(r["value"].split()[0]) for r in R if r["D"] == D and r["name"] == "change") for f in (min, max))) for D in ("4", "4.5")}
    top = G.caption(svg, 16, 26, "The gain of the loop closes at 1 at D = 4 and is too large at D = 4.5",
                    f"Calculated from the center alone. A solution needs gain 1 and no turn, the thick ring. Size: {span_of['4']} at D = 4, {span_of['4.5']} at D = 4.5.") + 16
    X, Y = lambda z: x0 + side * (z.real + 1.05) / span, lambda z: top + side * (1.25 - z.imag) / span
    for v in (-1, 0, 1):
        svg.line(X(v), top, X(v), top + side, G.GRID, 1)
        svg.line(x0, Y(1j * v), x0 + side, Y(1j * v), G.GRID, 1)
        svg.text(X(v), top + side + 20, str(v), size=13, anchor="middle")
        svg.text(x0 - 10, Y(1j * v) + 4, str(v), size=13, anchor="end")
    svg.add(f'<circle cx="{X(0):.1f}" cy="{Y(0):.1f}" r="{side / span:.1f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1.5" stroke-dasharray="4 5"/>')
    for name, color in (("steady", G.SERIES[1]), ("factor", G.SERIES[0]), ("change", G.SERIES[2])):
        for r in R:
            if r["name"] == name:
                size, turn = map(float, r["value"].split())
                v = size * np.exp(2j * math.pi * turn)
                svg.add(f'<circle cx="{X(v):.1f}" cy="{Y(v):.1f}" r="6" fill="{color}" stroke="{G.SURFACE}" stroke-width="1"><title>D {r["D"]}, solution {r["solution"]}: {size:.3f} at {turn:+.3f} of a turn</title></circle>')
    svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(0):.1f}" r="15" fill="none" stroke="{G.INK}" stroke-width="2.5"/>')
    svg.text(x0 + side / 2, top + side + 42, "gain, real part", size=13, anchor="middle")
    svg.text(x0 - 8, top - 8, "imaginary part", size=13)
    for i, (v, c) in enumerate((("orange: the center taken as", G.SERIES[1]), ("steady at each moment", G.SERIES[1]), ("", G.INK), ("blue: its wave also passes", G.SERIES[0]), ("the later reversals", G.SERIES[0]), ("", G.INK),
                                ("green: and the center's rate", G.SERIES[2]), ("changes during the rest", G.SERIES[2]), ("", G.INK), ("thick ring: what a", G.INK), ("solution needs", G.INK), ("", G.INK), ("dashed: size 1", G.INK_SOFT))):
        svg.text(x0 + side + 24, top + 24 + 22 * i, v, size=14, fill=c)
    low = G.footnote(svg, ["story_oscillator.csv; notes/STORY_OSCILLATOR.md"], None, ["no fitted number; the course of the center's rate is taken from the solved solutions"], top + side + 68)
    out, path = svg.finish(low), os.path.join(HERE, "story_oscillator.svg")
    if "check" in KW:
        return verdict(open(path, encoding="utf-8").read() == out, "the picture is that of the table")
    open(path, "w", encoding="utf-8").write(out)
    return True


if __name__ == "__main__":
    sys.exit(0 if {"steps": steps, "rest": rest, "gain": gain, "core": core, "next": next_solution, "zeros": zeros, "count": count, "loop": loop, "pulse": pulse, "wave": wave, "carry": carry, "score": score, "log": log, "write": write, "plot": plot}[next(a for a in sys.argv[1:] if not a.startswith("--"))]() else 1)
