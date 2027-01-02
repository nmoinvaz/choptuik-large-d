#!/usr/bin/env python3
"""Is there an equation for the rate F of the center during a rest (notes/CENTER_COURSE.md, #1326)?

n = D - 2, tau = -ln T, T the proper time left at the center, F = sqrt2 d|phi|/d tau, z = ln(r/T) with T read where the center has the same field, w+- and y as in notes/REST_GAIN_REVIEW.md section 1.

Run from the repository's root as `python3 solver/newmath/center_course.py CMD`. Each CMD exits 1 when a bar is missed.

  drift     [--mutate=order]   U = Phi_F + F' Y1 + F'' Y2 + F'^2 Y3 from the field equations: Y1 against rest_gain_held.py, all three against the powers of z by hand, and -W3/W2, the c1 of
                               F'' = c1 F'^2 + c2 (incoming wave), read at several places. order: the power z^3 of F'' by hand with the wrong factor
  spectrum  [--mutate=n]       disturbances e^(lambda tau) of a steady core with nothing coming in at Z: their number, and the fastest against n/2 + m sqrt(n (F^2 - 1)). n: that of n = 3 for
                               n = 2 and the reverse
  parts                        sizes of W1 F', W2 F'' and W3 F'^2 along the courses of solutions 3 to 6, D 4
  line      [--mutate=rate]    which k makes F'' = k F F'^2/(F^2 - 1) fit best, every solution of rest_shape.csv, and the same with -W3/W2 of the core in its place. rate: F 10 % too large
  powers    [--mutate=n|period]  the set I_q = T_q for q = 0, 1, 2 at solutions 3 to 6, D 4. n: the plane, the mass and the tail of n = 3 on the same course. period: h 5 % too long
  shape     [--mutate=period|mass|steady|index] [--q=1] [--D=4|4.5|5] [--start=cubic|solved] [--lo=0.05] [--hi=0.7] [--end=0.8] [--k=5,6] [--points=120] [--write]
                               the course between the shares lo and hi from I_q = 0 alone, with h, A, the place of the center and the course outside given. end: where the sum stops, not below hi. D 4 passes, D 4.5 and 5 miss. index: a power
                               between two that a solution allows. Two processes

  plot      [--check]          center_course.svg from center_course.csv, which `shape --write` fills

Float64, mpmath for the Bessel functions."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), os.environ.get("CENTER_COURSE_MUTATE", ""))
os.environ["CENTER_COURSE_MUTATE"] = MUT                     # for the processes that `shape` starts
COURSES, PICTURE = (os.path.join(HERE, "center_course." + e) for e in ("csv", "svg"))
ALL, ARGS = sys.argv[1:], [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = sys.argv[:1]
sys.path.insert(0, HERE)


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


# the slow expansion of the core. A quantity is the list of its coefficients of 1, F', F'', F'^2

def times(a, b):
    return [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[2] * b[0], a[0] * b[3] + a[3] * b[0] + a[1] * b[1]]


def over(a, b):
    """a/b"""
    c0 = a[0] / b[0]
    c1 = (a[1] - c0 * b[1]) / b[0]
    return [c0, c1, (a[2] - c0 * b[2]) / b[0], (a[3] - c0 * b[3] - c1 * b[1]) / b[0]]


def plus(*terms):
    return [sum(f * a[i] for f, a in terms) for i in range(4)]


class Core:
    """Phi, Y1, Y2, Y3 on z for the rates F, Chebyshev points between lo and hi"""
    def __init__(self, n, lo=1.25, hi=4.0, N=36, z0=-7.0, z1=8.0, step=0.005, keep=10):
        j = np.arange(N + 1)
        x, c = np.cos(np.pi * j / N), np.r_[2, np.ones(N - 1), 2] * (-1.0) ** j
        D = np.outer(c, 1 / c) / (x[:, None] - x[None] + np.eye(N + 1))
        self.n, self.F, self.D = n, lo + (hi - lo) * (x + 1) / 2, (D - np.diag(D.sum(1))) * 2 / (hi - lo)
        e, F, zero = math.exp(z0), self.F, 0 * self.F
        a = e * e / (n + 1)
        s = np.array([[F * e + F * a, zero + a, zero, zero], [F * e - F * a, zero - a, zero, zero]])
        self.z, U = [], []
        steps = round((z1 - z0) / step)
        for i in range(steps + 1):
            k1, y = self.slope(s)
            if i % keep == 0:
                self.z.append(z0 + i * step)
                U.append(np.array([s[0], s[1], y]))
            k2 = self.slope(s + step / 2 * k1)[0]
            k3 = self.slope(s + step / 2 * k2)[0]
            s = s + step / 6 * (k1 + 2 * k2 + 2 * k3 + self.slope(s + step * k3)[0])
        self.z, self.U = np.array(self.z), np.array(U)              # z, (w+, w-, y), order, F

    def late(self, a):
        """d/dtau of a"""
        return [0 * a[0], self.D @ a[0], a[1], self.D @ a[1]]

    def slope(self, s):
        n, F, p, m = self.n, self.F, list(s[0]), list(s[1])
        y = plus((1, times(p, m)), (-F, p), (F, m))
        E0 = np.log1p(y[0] / (n - 1))
        y[1] = y[1] + self.D @ E0
        E1 = y[1] / (n - 1 + y[0])
        y[2], y[3] = y[2] + E1, y[3] + self.D @ E1
        one = [1 + 0 * F, 0 * F, 0 * F, 0 * F]
        P, Q = plus((0.5, p), (0.5, m)), plus((0.5, p), (-0.5, m))
        a, b = times(plus((1, y), (-1, one)), P), times(plus((1, y), (n - 1, one)), Q)
        up = over(plus((1, a), (1, b), (-1 / F, times(m, self.late(p)))), plus((1 / F, m), (-1, one)))
        um = over(plus((1, b), (-1, a), (-1 / F, times(p, self.late(m)))), plus((1 / F, p), (1, one)))
        return np.array([up, um]), np.array(y)

    def at(self, F, z):
        """(w+, w-, y) by order at the rate F and the place z"""
        from scipy.interpolate import BarycentricInterpolator, CubicSpline
        return BarycentricInterpolator(self.F, CubicSpline(self.z, self.U)(z), axis=-1)(F)


def power(n, F):
    """g of the steady tail e^(g z), Im g < 0"""
    return (-n * F * F - 1j * F * np.sqrt(n * (8 - n) * (F * F - 1) - n * n + 0j)) / 2 / (F * F - 1)


def by_hand(n, F, e=1e-4):
    """beta, gamma, delta of S = g z + beta F' z^2 + (gamma F'' + delta F'^2) z^3, and alpha is left out"""
    def beta(F):
        g, g1 = power(n, F), (power(n, F + e) - power(n, F - e)) / 2 / e
        p = 2 * g / F**2 - 2 * g - n
        return -g * g1 / F**2 / p, g, g1, p
    b, g, g1, p = beta(F)
    b1 = (beta(F + e)[0] - beta(F - e)[0]) / 2 / e
    return b, -2 * g * b / 3 / F**2 / p * (1.5 if MUT == "order" else 1), -((2 * g * b1 + (2 * b + g1) ** 2) / F**2 - 4 * b * b) / 3 / p


def tails(core, F, lo, hi):
    """the complex polynomials in z that multiply c e^(g z) in y - 1 at the orders 1, F', F'', F'^2, lowest power first"""
    i = (core.z > lo) & (core.z < hi)
    z, g = core.z[i], power(core.n, F)
    y = np.array([core.at(F, v)[2] for v in z])
    y[:, 0] -= 1
    E, out = np.exp(g * z), []
    for q, deg in enumerate((0, 2, 3, 4)):
        B = np.stack([f for k in range(deg + 1) for f in ((E * z**k).real, -(E * z**k).imag)], 1) / abs(E)[:, None]
        a = np.linalg.lstsq(B, y[:, q] / abs(E), rcond=None)[0]
        out.append(a[::2] + 1j * a[1::2])
    return [out[0][0]] + [a / out[0][0] for a in out[1:]]


def drift():
    import rest_gain_held as held
    ok = True
    for n, lo, hi in ((2.0, 7.0, 12.0), (3.0, 5.0, 8.0)):       # far enough for the linear tail, and before it is lost in rounding
        core = Core(n, z1=hi)
        R = np.array([1.5, 2.0, 2.5])
        z, _, y1 = held.drifting_core(n, R, z1=3.0)
        far = max(abs(core.at(F, v)[2][1] - y1[round((v + 7) / 0.004), i]) for i, F in enumerate(R) for v in (0.6, 1.0, 2.0))
        ok &= verdict(far < 1e-4, f"n {n:g}: Y1 is that of rest_gain_held.py within {far:.0e} (bar 1e-4)")
        worst = 0
        for F in (1.6, 2.0, 2.5):
            c, a1, a2, a3 = tails(core, F, lo, hi)
            b, g3, d3 = by_hand(n, F)
            # exp of the exponent: z^3 of F'^2 holds delta, and alpha beta from the square
            pairs = (a1[2], b), (a2[3], g3), (a3[4], b * b / 2), (a3[3] - a1[1] * a1[2], d3)
            worst = max([worst] + [abs(u / v - 1) for u, v in pairs])
            print(f"  F {F}: integrated over by hand, z^2 of F' {pairs[0][0] / b:.3f}, z^3 of F'' {pairs[1][0] / g3:.3f}, z^4 of F'^2 {pairs[2][0] / pairs[2][1]:.3f}, z^3 of F'^2 {pairs[3][0] / d3:.3f}; -delta/gamma {-d3 / g3:.3f} for 2F/(F^2-1) = {2 * F / (F * F - 1):.3f}")
        ok &= verdict(worst < 0.1, f"n {n:g}: the powers of z by hand within {100 * worst:.1f} % (bar 10 %)")
        print(f"  c1 = -W3/W2 read at Z, over 2F/(F^2-1); and W1/W2\n      F  " + "".join(f"{'Z ' + str(Z):>18s}" for Z in (0, 0.6, 1, 2, 3, 4)))
        for F in (1.5, 1.75, 2.0, 2.5, 3.0):
            w = [core.at(F, Z)[0] for Z in (0, 0.6, 1, 2, 3, 4)]
            print(f"   {F:4.2f}  " + "".join(f"{-v[3] / v[2] / (2 * F / (F * F - 1)):9.2f}{v[1] / v[2]:9.2f}" for v in w))
    return ok


# disturbances of a steady core

def response(n, F, lam, places, z0=-7.0, step=0.01):
    """w+ of the disturbance e^(lam tau) with a regular center and the change 1 of F, at the places, one column per lam"""
    lam, out, e = np.asarray(lam, complex), [], math.exp(z0)
    a = e * e / (n + 1)

    def slope(s):
        p, m, E, p1, m1, E1 = s
        y, v = (n - 1) * np.expm1(E), np.exp(E)
        y1, P, Q, P1, Q1 = (n - 1) * v * E1, (p + m) / 2, (p - m) / 2, (p1 + m1) / 2, (p1 - m1) / 2
        A, B = (y - 1) * P, (y + n - 1) * Q
        A1, B1 = y1 * P + (y - 1) * P1, y1 * Q + (y + n - 1) * Q1
        u, w = (A + B) / (m / F - 1), (B - A) / (p / F + 1)
        u1 = (A1 + B1 - m / F * lam * p1 - (m1 / F - m / F**2) * u) / (m / F - 1)
        w1 = (B1 - A1 - p / F * lam * m1 - (p1 / F - p / F**2) * w) / (p / F + 1)
        return np.array([u, w, p * m - y, u1, w1, p1 * m + p * m1 - y1])
    o = 0 * lam + 1
    s = np.array([o * (F * e + F * a), o * (F * e - F * a), o * F * F * a, o * e + a * (1 + lam), o * e - a * (1 + lam), 2 * F * a * o])
    for i in range(round((max(places) - z0) / step) + 1):
        if any(abs(z0 + i * step - Z) < step / 2 for Z in places):
            out.append(s[3])
        k1 = slope(s)
        k2 = slope(s + step / 2 * k1)
        k3 = slope(s + step / 2 * k2)
        s = s + step / 6 * (k1 + 2 * k2 + 2 * k3 + slope(s + step * k3))
    return np.array(out)


def segment(n, F):
    half = math.sqrt((2 - n / 4) * n * (F * F - 1))
    return n / 2 - half, n / 2 + half


def spectrum():
    ok, places, rng = True, (2.0, 4.0, 6.0, 8.0), np.linspace(0, 1, 1501)
    for n, F in ((2.0, 1.6), (2.0, 2.0), (3.0, 1.6), (3.0, 2.0)):
        lo, hi = segment(5 - n if MUT == "n" else n, F)
        x = np.linspace(-2.9, 8, 2401)
        R = response(n, F, x, places).real
        box = np.concatenate([-2.9 + 10.9 * rng - 3j, 8 + 6j * rng - 3j, 8 - 10.9 * rng + 3j, -2.9 + 3j - 6j * rng])
        turn = np.diff(np.unwrap(np.angle(response(n, F, box, places)), axis=1)[:, [0, -1]], axis=1)[:, 0] / 2 / math.pi
        fast = [x[:-1][np.diff(np.sign(r)) != 0][-1] for r in R]
        end = np.polyfit([1 / Z**2 for Z in places[2:]], fast[2:], 1)[1]
        print(f"n {n:g}, F {F}: the two roots are alike from {lo:.2f} to {hi:.2f}; rates with |Im| < 3 in a box up to Z: " + ", ".join(f"Z {Z:g}: {t:.0f}, the fastest {u:.2f}" for Z, t, u in zip(places, turn, fast)) + f"; the fastest in a wide box {end:.2f}")
        ok &= verdict(abs(end - hi) < 0.05 and bool(np.all(np.diff(turn) > 1)) and lo < 0, "0 lies between the two ends, the number of rates rises with the box, and the fastest goes to the upper end within 0.05")
    return ok


# the courses

def course(k, N=400, lo=0.04, hi=0.9):
    """share, h and F, F', F'' of solution k at D 4, from solution_harmonics.csv"""
    from scipy.interpolate import CubicSpline
    import rest_length as rl
    c = rl.center(k)
    share, x = (c["L"][0] - c["L"]) / c["h"], np.linspace(lo, hi, N)
    F = CubicSpline(share, c["F"])
    return x, c, F(x), F(x, 1) / c["h"], F(x, 2) / c["h"] ** 2


def parts():
    core, ok = Core(2.0, z1=1.5), True
    for k in (3, 4, 5, 6):
        x, _, F, F1, F2 = course(k, 60, 0.2, 0.55)
        for Z in (0.6, 1.0):
            W = np.array([core.at(f, Z)[0] for f in F]).T
            a, b, c = (math.sqrt(np.mean(v**2)) for v in (W[1] * F1, W[2] * F2, W[3] * F1**2))
            print(f"solution {k}, Z {Z}: rms of w+ - 1 {math.sqrt(np.mean((W[0] - 1)**2)):.4f}, W1 F' {a:.4f}, W2 F'' {b:.4f}, W3 F'^2 {c:.4f}; F' from {F1[0]:.2f} to {F1[-1]:.2f}")
            ok &= Z > 0.6 or a > max(b, c)
    return verdict(ok, "W1 F' is the largest of the three at Z = 0.6")


def line():
    """best k of (integral of (F^2 - 1)^(-k/2) dF) straight in time, shares 0.15 to 0.6"""
    from scipy.integrate import quad
    from scipy.interpolate import CubicSpline
    from scipy.optimize import minimize_scalar
    R, K, own, f0 = {}, {}, {}, np.linspace(1.26, 3.0, 200)
    for D in (4.0, 4.5, 5.0, 6.0):
        core = Core(D - 2, z1=1.5)
        for Z in (0.6, 1.0):
            own[D, Z] = core.at(f0, Z)[0]
    for r in csv.DictReader(open(os.path.join(HERE, "rest_shape.csv"))):
        R.setdefault((float(r["D"]), int(r["solution"])), []).append((float(r["share"]), float(r["rate"])))

    def bend(k, x, F, D=None):
        if D:                                               # k is a place Z: F'' = -(W3/W2) F'^2 there
            c1 = CubicSpline(f0, -own[D, k][3] / own[D, k][2]).antiderivative()
            u = CubicSpline(f0, np.exp(-c1(f0))).antiderivative()(F)
        else:
            u = np.array([quad(lambda f: (f * f - 1) ** (-k / 2), v, F[0])[0] for v in F])
        return np.abs(np.polyval(np.polyfit(x, u, 1), x) - u).max() / np.ptp(u)
    for (D, s), q in sorted(R.items()):
        x, F = np.array([v for v in sorted(q) if 0.149 < v[0] < 0.601]).T
        F = F * (1.1 if MUT == "rate" else 1)
        best = minimize_scalar(lambda k: bend(k, x, F), bounds=(-2, 8), method="bounded")
        text, core = "", []
        if (D, 0.6) in own:
            core = [bend(Z, x, F, D) for Z in (0.6, 1.0)]
            text = f"; the core's own c1 at Z 0.6 {100 * core[0]:.2f} %, at Z 1 {100 * core[1]:.2f} %"
        print(f"D {D:g}, solution {s}: best k {best.x:.2f}, off a straight line by {100 * best.fun:.2f} % of its range; k 2 (artanh 1/F) {100 * bend(2, x, F):.2f} %, k 3 (constant distance) {100 * bend(3, x, F):.2f} %" + text)
        K[D, s] = best.x, bend(2, x, F), core
    five = [K[5.0, s][0] for s in (4, 5, 6, 7)]
    ok = verdict(max(K[4.0, s][1] for s in (5, 6)) < 0.01, "D 4, solutions 5 and 6: artanh(1/F) is straight within 1 % of its range")
    ok &= verdict(max(five) - min(five) > 0.3, f"D 5: no one k, from {max(five):.1f} to {min(five):.1f} for solutions 4 to 7")
    return ok


# the smooth light cone, power by power

TOOLS = {}


def tools(D):
    """c, u0, alpha, beta of the linear tail Re c e^(g z) [1 + F' (u0 + alpha z + beta z^2)] and the logarithm of the later reversals' factor, as splines in F"""
    if D not in TOOLS:
        import rest_length_review as review
        from scipy.interpolate import CubicSpline
        lo, hi = (7.0, 12.0) if D == 4 else (6.0, 10.0) if D == 4.5 else (5.0, 8.0)
        core = Core(D - 2, lo=1.2, hi=6.0, N=44, z1=hi)
        grid = np.linspace(max(1.25, 1.01 * math.sqrt(8 / (10 - D))), 5.5, 60)       # the tail oscillates above sqrt(8/(10 - D))
        T = [tails(core, f, lo, hi) for f in grid]
        f = np.array([review.core_factor(D, v) for v in grid])
        TOOLS[D] = CubicSpline(grid, np.array([[t[0], *t[1]] for t in T])), CubicSpline(grid, np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f)))
    return TOOLS[D]


def running(D, h, L, f, F, F1, z, q):
    """running sum of I_q along ln(r/T) = z for the course f, F, F' at the places L = ln T of the plane"""
    import rest_length as rl
    n, s, _, _ = rl.pc.patch(D)
    tail, factor = tools(D)
    X, T = math.sqrt(n) * (L + z), math.sqrt(n) * f + h * n * s / 2 / math.sqrt(n)
    i = (X < 0) & (X * X > 1.02 * T * T + 1) & (F < 5.4) & (F > tail.x[0])
    a, g, v = tail(F[i]), power(n, F[i]), F1[i] * (MUT != "steady")
    u, E = 1 + v * (a[:, 1] + a[:, 2] * z + a[:, 3] * z * z), a[:, 0] * np.exp(g * z + n * X[i] / 2 / math.sqrt(n)) / 2
    P, PX, w = E * u, E * ((g + n / 2) * u + v * (a[:, 2] + 2 * a[:, 3] * z)) / math.sqrt(n), factor(F[i])
    return i, sum(np.cumsum(np.diff(np.r_[0, rl.flux(D, h, X[i], T[i], p, px, 2.0 if MUT == "mass" else None, q=q)]) * np.exp(c)) for p, px, c in ((P, PX, w), (P.conj(), PX.conj(), w.conj())))


def powers():
    import rest_length as rl
    D = 5.0 if MUT == "n" else 4.0
    n, s, w0, _ = rl.pc.patch(D)
    th, ok = math.atanh(s / 3), True
    for k in (3, 4, 5, 6):
        x, c, F, F1, _ = course(k, 400, 0.04, 0.7)
        h, share = c["h"] * (1.05 if MUT == "period" else 1), (c["L"][0] - c["L"]) / c["h"]
        for q in (0, 1, 2):
            right, got = 8 * rl.between(D, th).real * np.exp(-n * h + complex(n * h / 2, math.pi * (2 * q + 1)) / w0 * (th + w0 / 2)), []
            for z in (0.6, 1.0):
                run = running(D, h, np.interp(x, share, c["L"]), np.interp(x, share, c["f"]), F, F1, z, q)[1]
                got.append((run[-1] / right, abs(run).max() / abs(right)))
            print(f"solution {k}, q {q}: I_q over T_q {rl.show(got[0][0])} and {rl.show(got[1][0])} of a turn; largest running sum {got[0][1]:.3g} and {got[1][1]:.3g}", flush=True)
            if q == 0:
                ok &= all(abs(abs(a) - 1) < 0.1 and abs(np.angle(a)) < 0.1 * math.pi for a, _ in got)
    return verdict(ok, "q 0: within 10 % and 0.05 of a turn")


def bumps(x, h, lo, hi, M):
    """sin^2(pi u) cos(j pi u), j < M, u from 0 to 1 between the shares lo and hi, and two slopes in time"""
    u, w, out = (x - lo) / (hi - lo), (hi - lo) * h, []
    on = (u > 0) & (u < 1)
    for j in range(M):
        parts = (0.5, j), (-0.25, j + 2), (-0.25, j - 2)
        b = [(a, k * math.pi, k * math.pi * u) for a, k in parts]
        out.append([on * sum(a * np.cos(v) for a, _, v in b), on * sum(-a * k * np.sin(v) for a, k, v in b) / w, on * sum(-a * k * k * np.cos(v) for a, k, v in b) / w**2])
    return np.array(out).transpose(1, 0, 2)


def given(D, k, x):
    """h and, at the shares x, ln T on the plane, f, F and F' of solution k: at D 4 from solution_harmonics.csv, else from the tabulated rate as in `table` of rest_length.py (x from 0.05)"""
    from scipy.interpolate import CubicSpline
    import rest_length as rl
    if D == 4:
        c = rl.center(k)
        h, share = c["h"], (c["L"][0] - c["L"]) / c["h"]
        f, F = CubicSpline(share[::20], c["f"][::20]), CubicSpline(share[::20], c["F"][::20])
        return h, np.interp(x, share, c["L"]), np.array([f(x), F(x), F(x, 1) / h])
    R = [r for r in csv.DictReader(open(os.path.join(HERE, "rest_shape.csv"))) if (float(r["D"]), int(r["solution"])) == (D, k)]
    low = next(r for r in csv.DictReader(open(os.path.join(HERE, "rest_least.csv"))) if (float(r["D"]), int(r["solution"])) == (D, k))
    h, share, F = float(low["half_period"]), *np.array([(float(r["share"]), float(r["rate"])) for r in R]).T
    A, rate, D0 = h * float(low["mean_rate"]) / 2, CubicSpline(share, F), sorted(rl.EDGE)
    e = [0.05 * h * F[i] * math.exp(np.interp(D, D0, [math.log(rl.EDGE[q][i]) for q in D0])) for i in (0, -1)]
    whole = rate.antiderivative()
    start = (2 * A - h * (whole(0.95) - whole(0.05))) / sum(e) * e[0] - A
    return h, rl.OFFSET[D, k] - math.sqrt(D - 1) * A + h / 2 - h * x, np.array([start + h * (whole(x) - whole(0.05)), rate(x), rate(x, 1) / h])


def solve(job):
    """the course between the shares lo and hi from I_q = 0, q in qs, with two shapes for each q. start: what stands there before, `solved` or `cubic`, the cubic through f and F at both ends"""
    from scipy.interpolate import CubicHermiteSpline
    D, k, z, qs, start, lo, hi, end, N = job
    x = np.linspace(min(lo, 0.05), end, N)
    h, L, old = given(D, k, x)
    i, y = (x > lo) & (x < hi), old.copy()
    if start == "cubic":
        p = CubicHermiteSpline([lo, hi], *[np.interp([lo, hi], x, v) * a for v, a in ((old[0], 1), (old[1], h))])
        y[:, i] = p(x[i]), p(x[i], 1) / h, p(x[i], 2) / h**2
    B, e = bumps(x, h, lo, hi, 2 * len(qs)), np.zeros(2 * len(qs))

    def left(e):
        v = [running(D, h * (1.05 if MUT == "period" else 1), L, *(y + np.einsum("j,mjx->mx", e, B)), z, q)[1] for q in qs]
        return np.array([p for r in v for p in ((r[-1] / abs(r).max()).real, (r[-1] / abs(r).max()).imag)])
    first = left(e)
    for _ in range(15):
        J = np.array([left(e + d) - left(e - d) for d in 1e-4 * np.eye(e.size)]).T / 2e-4
        step = np.linalg.solve(J, -left(e))
        e = e + step * min(1, 0.25 / abs(step).max())
        if abs(step).max() < 1e-6:
            break
    rms = lambda v: math.sqrt(np.mean((v[i] - old[1][i]) ** 2))  # noqa: E731
    best, _, _, _ = np.linalg.lstsq(B[1][:, i].T, (old[1] - y[1])[i], rcond=None)
    off = [math.sqrt(np.mean(((v - best) @ B[1][:, i]) ** 2)) for v in (0 * e, e)]
    return dict(D=D, solution=k, z=z, left=math.hypot(*first[:2]), end=abs(left(e)).max(), cubic=rms(y[1]), solved=rms(y[1] + e @ B[1]), best=rms(y[1] + best @ B[1]), far_cubic=off[0], far_solved=off[1], x=x, old=old[1], guess=y[1], new=y[1] + e @ B[1])


def shape():
    from concurrent.futures import ProcessPoolExecutor
    val = lambda name, other: next((a.split("=")[1] for a in OPTIONS if a.startswith(f"--{name}=")), other)  # noqa: E731
    qs, lo, hi, D = tuple(int(v) + 0.5 * (MUT == "index") for v in val("q", "1").split(",")), float(val("lo", "0.05")), float(val("hi", "0.7")), float(val("D", "4"))
    ks = [int(v) for v in val("k", {4.0: "3,4,5,6", 4.5: "4,5,6", 5.0: "4,5,6,7"}[D]).split(",")]
    jobs, ok = [(D, k, z, qs, val("start", "cubic"), lo, hi, float(val("end", "0.8")), int(val("points", "120"))) for k in ks for z in (0.6, 1.0)], True
    out = []
    with ProcessPoolExecutor(2) as pool:
        for r in pool.map(solve, jobs):
            at = [np.argmin(abs(r["x"] - v)) for v in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6)]
            show = lambda v: " ".join(f"{u:.3f}" for u in v[at])  # noqa: B023, E731
            good = r["end"] < 1e-6 and r["far_solved"] < r["far_cubic"] / 3
            print(f"D {D:g}, solution {r['solution']}, ln(r/T) {r['z']}: sum left over at the start {r['left']:.2f}, at the end {r['end']:.0e}; F off by {r['cubic']:.3f} at the start, {r['solved']:.3f} from I = 0, {r['best']:.3f} at best;"
                  f" from the best {r['far_cubic']:.3f} at the start, {r['far_solved']:.3f} from I = 0{'' if good else '  over the bar'}\n    F at 0.1 to 0.6: {show(r['new'])} for {show(r['old'])}, start {show(r['guess'])}", flush=True)
            ok &= good or r["solution"] < 5
            out += [dict(D=f"{D:g}", solution=r["solution"], z=r["z"], share=f"{a:.2f}", cubic=f"{b:.4f}", from_I1=f"{c:.4f}", solved=f"{d:.4f}") for a in np.arange(0.05, 0.701, 0.05) for b, c, d in [[np.interp(a, r["x"], r[q]) for q in ("guess", "new", "old")]]]
    if "--write" in OPTIONS and not MUT:
        keep = [r for r in csv.DictReader(open(COURSES)) if float(r["D"]) != D] if os.path.exists(COURSES) else []
        with open(COURSES, "w", newline="") as f:
            w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(sorted(keep + out, key=lambda r: (float(r["D"]), int(r["solution"]), float(r["z"]), float(r["share"]))))
    return verdict(ok, "solutions 5 and up: at most a third of the start's distance from the best course of these shapes")


def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    from scipy.interpolate import CubicHermiteSpline
    svg, core = G.Svg(800), Core(2.0, z1=3.2)
    top = G.caption(svg, 16, 26, "The core alone gives no equation for the rate F of the center during a rest",
                    "Four dimensions. Left: the factor in front of F'^2 depends on where it is read. Right: I = 0 on the light cone brings a cubic close to the solution.") + 36
    side, tall = 320, 300

    def frame(x0, x, y, xt, yt, xname, yname):
        X, Y = (lambda v: x0 + side * (v - x[0]) / (x[1] - x[0])), (lambda v: top + tall * (y[1] - v) / (y[1] - y[0]))
        for v in xt:
            svg.line(X(v), top, X(v), top + tall, G.GRID, 1)
            svg.text(X(v), top + tall + 20, f"{v:g}", size=13, anchor="middle")
        for v in yt:
            svg.line(x0, Y(v), x0 + side, Y(v), G.GRID, 1)
            svg.text(x0 - 8, Y(v) + 4, f"{v:g}", size=13, anchor="end")
        svg.text(x0 + side / 2, top + tall + 44, xname, size=14, fill=G.INK, anchor="middle")
        svg.text(x0 - 30, top - 12, yname, size=14, fill=G.INK)
        return X, Y

    def draw(X, Y, x, v, color, width=2.5, dash=""):
        pts = " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in zip(x, v))
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{dash} points="{pts}"/>')
    X, Y = frame(56, (0, 3), (-3, 4), (0, 1, 2, 3), (-2, -1, 0, 1, 2, 3), "place where the incoming wave is read, ln(r/T)", "factor of F'^2 over 2F/(F^2 - 1)")
    draw(X, Y, (0, 3), (1, 1), G.INK_SOFT, 2, ' stroke-dasharray="5 5"')
    svg.text(X(0.34), Y(1) - 26, "dashed: what makes", size=13)
    svg.text(X(0.34), Y(1) - 10, "artanh(1/F) straight", size=13)
    Z = np.linspace(0, 3, 601)
    for j, (F, color) in enumerate(((1.6, G.SERIES[0]), (2.0, G.SERIES[1]), (2.5, G.SERIES[2]))):
        w = np.array([core.at(F, z)[0] for z in Z])
        c, run = -w[:, 3] / w[:, 2] / (2 * F / (F * F - 1)), []
        for z, v in zip(Z, c):
            if -3 <= v <= 4:
                run.append((z, v))
            elif run:
                draw(X, Y, *zip(*run), color)
                run = []
        if run:
            draw(X, Y, *zip(*run), color)
        svg.text(X(0.6), top + 30 + 20 * j, f"F = {F:g}", size=14, fill=color, weight="bold")
    X, Y = frame(446, (0, 0.7), (1, 4.5), (0, 0.2, 0.4, 0.6), (1, 2, 3, 4), "share of the rest", "rate F of the center, solution 5")
    R = [r for r in csv.DictReader(open(COURSES)) if r["D"] == "4" and r["solution"] == "5"]
    x = np.linspace(0.05, 0.7, 261)
    h, _, old = given(4.0, 5, x)
    draw(X, Y, x, CubicHermiteSpline(x[[0, -1]], old[0][[0, -1]], old[1][[0, -1]] * h)(x, 1) / h, G.INK_SOFT, 2, ' stroke-dasharray="5 5"')
    draw(X, Y, x, old[1], G.INK, 3)
    for z, color in (("0.6", G.SERIES[1]), ("1.0", G.SERIES[0])):
        for r in R:
            if r["z"] == z:
                svg.add(f'<circle cx="{X(float(r["share"])):.1f}" cy="{Y(float(r["from_I1"])):.1f}" r="5" fill="{color}" stroke="{G.SURFACE}" stroke-width="1"/>')
    for j, (v, color) in enumerate((("solid: the solution", G.INK), ("dashed: a cubic with the same ends", G.INK_SOFT), ("dots: the cubic, changed until I = 0", G.INK), ("on ln(r/T) = 0.6", G.SERIES[1]), ("on ln(r/T) = 1", G.SERIES[0]))):
        svg.text(X(0.7) - 4, top + 22 + 20 * j, v, size=14, fill=color, anchor="end")
    low = G.footnote(svg, ["center_course.py, center_course.csv; notes/CENTER_COURSE.md"], None, ["the field's size, the period and the course outside 0.05 to 0.7 are given on the right"], top + tall + 64)
    text = svg.finish(low)
    if "--check" in OPTIONS:
        return verdict(open(PICTURE, encoding="utf-8").read() == text, "the picture is that of the table")
    open(PICTURE, "w", encoding="utf-8").write(text)
    return True


OPTIONS = []
if __name__ == "__main__":
    OPTIONS[:] = ALL
    todo = {"drift": drift, "spectrum": spectrum, "parts": parts, "line": line, "powers": powers, "shape": shape, "plot": plot}.get(ARGS[0] if ARGS else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
