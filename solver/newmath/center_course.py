#!/usr/bin/env python3
"""Is there an equation for the rate F of the center during a rest (notes/CENTER_COURSE.md, #1326)?

n = D - 2, tau = -ln T, T the proper time left at the center, F = sqrt2 d|phi|/d tau, z = ln(r/T) with T read where the center has the same field, w+- and y as in notes/REST_GAIN_REVIEW.md section 1.

Run from the repository's root as `python3 solver/newmath/center_course.py CMD`. Each CMD exits 1 when a bar is missed.

  drift     [--mutate=order]   U = Phi_F + F' Y1 + F'' Y2 + F'^2 Y3 from the field equations: Y1 against rest_gain_held.py, all three against the powers of z by hand, and -W3/W2, the c1 of
                               F'' = c1 F'^2 + c2 (incoming wave), read at several places. order: the power z^3 of F'' by hand with the wrong factor
  spectrum  [--mutate=n]       disturbances e^(lambda tau) of a steady core with nothing coming in at Z: their number, and that all lie in |lambda - n/2| < m sqrt(n (F^2 - 1)). n: the segment of n = 3
  parts                        sizes of W1 F', W2 F'' and W3 F'^2 along the courses of solutions 3 to 6, D 4
  line      [--mutate=rate]    which k makes F'' = k F F'^2/(F^2 - 1) fit best, every solution of rest_shape.csv. rate: F 10 % too large
  powers    [--mutate=n|period]  the set I_q = T_q for q = 0, 1, 2 at solutions 3 to 6, D 4. n: the plane, the mass and the tail of n = 3 on the same course. period: h 5 % too long

Float64, mpmath for the Bessel functions."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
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
    ok, places = True, (2.0, 4.0, 6.0, 8.0)
    for n, F in ((2.0, 1.6), (2.0, 2.0), (3.0, 1.6), (3.0, 2.0)):
        lo, hi = segment(5 - n if MUT == "n" else n, F)
        x, edge = np.linspace(-4, 8, 2401), np.linspace(0, 1, 1501)
        R = response(n, F, x, places).real
        box = np.concatenate([-4 + 12 * edge - 3j, 8 + 6j * edge - 3j, 8 - 12 * edge + 3j, -4 + 3j - 6j * edge])
        turn = np.diff(np.unwrap(np.angle(response(n, F, box, places)), axis=1)[:, [0, -1]], axis=1)[:, 0] / 2 / math.pi
        zeros = [x[:-1][np.diff(np.sign(r)) != 0] for r in R]
        most = F / (F * F - 1) * (hi - lo) / 2 * 2 / math.pi
        inside = all(lo - 0.01 < v < hi + 0.01 for u in zeros for v in u)
        top = [u[-1] for u in zeros]
        a, b = np.polyfit([1 / Z**2 for Z in places[2:]], top[2:], 1)
        grows = (len(zeros[3]) - len(zeros[1])) / (places[3] - places[1])
        print(f"n {n:g}, F {F}: segment {lo:.2f} to {hi:.2f}; real rates " + ", ".join(f"Z {Z:g}: {len(u)} (all rates {t:.2f}) up to {u[-1]:.2f}" for Z, u, t in zip(places, zeros, turn)) + f"; upper end for a wide box {b:.2f}; {grows:.2f} more per unit of Z, by hand {most:.2f}")
        ok &= verdict(inside and abs(b - hi) < 0.1 and all(abs(len(u) - t) < 0.1 for u, t in zip(zeros, turn)), "all rates are real and lie in the segment, and the fastest goes to its end within 0.1")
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
            ok &= a > max(b, c)
    return verdict(ok, "W1 F' is the largest of the three everywhere")


def line():
    """best k of (integral of (F^2 - 1)^(-k/2) dF) straight in time, shares 0.15 to 0.6"""
    from scipy.integrate import quad
    from scipy.optimize import minimize_scalar
    R, K = {}, {}
    for r in csv.DictReader(open(os.path.join(HERE, "rest_shape.csv"))):
        R.setdefault((float(r["D"]), int(r["solution"])), []).append((float(r["share"]), float(r["rate"])))

    def bend(k, x, F):
        u = np.array([quad(lambda f: (f * f - 1) ** (-k / 2), v, F[0])[0] for v in F])
        return np.abs(np.polyval(np.polyfit(x, u, 1), x) - u).max() / np.ptp(u)
    for (D, s), q in sorted(R.items()):
        x, F = np.array([v for v in sorted(q) if 0.149 < v[0] < 0.601]).T
        F = F * (1.1 if MUT == "rate" else 1)
        best = minimize_scalar(lambda k: bend(k, x, F), bounds=(-2, 8), method="bounded")
        K[D, s] = best.x
        print(f"D {D:g}, solution {s}: best k {best.x:.2f}, off a straight line by {100 * best.fun:.2f} % of its range; k 2 (artanh 1/F) {100 * bend(2, x, F):.2f} %, k 3 (constant distance) {100 * bend(3, x, F):.2f} %")
    return K


# the smooth light cone, power by power

def linear_tail(n, mutated=False):
    """c, u0, alpha, beta of the linear tail Re c e^(g z) [1 + F' (u0 + alpha z + beta z^2)], as splines in F"""
    from scipy.interpolate import CubicSpline
    lo, hi = (7.0, 12.0) if n == 2 else (5.0, 8.0)
    core, F = Core(n, lo=1.2, hi=6.0, N=44, z1=hi), np.linspace(1.25, 5.5, 60)
    T = [tails(core, f, lo, hi) for f in F]
    return CubicSpline(F, np.array([[t[0], *t[1]] for t in T]))


def powers():
    import rest_length as rl
    import rest_length_review as review
    from scipy.interpolate import CubicSpline
    D = 5.0 if MUT == "n" else 4.0
    n, s, w0, m2 = rl.pc.patch(D)
    tail, grid = linear_tail(D - 2), np.linspace(1.25, 5.5, 60)
    f = np.array([review.core_factor(D, v) for v in grid])
    factor, ok = CubicSpline(grid, np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f))), True
    for k in (3, 4, 5, 6):
        x, c, F, F1, _ = course(k, 400, 0.04, 0.9)
        h = c["h"] * (1.05 if MUT == "period" else 1)
        share = (c["L"][0] - c["L"]) / c["h"]
        L, v = np.interp(x, share, c["L"]), np.interp(x, share, c["f"])
        for q in (0, 1, 2):
            lam = complex(n * h / 2, math.pi * (2 * q + 1)) / w0
            right = 8 * rl.between(D, math.atanh(s / 3)).real * np.exp(-n * h + lam * (math.atanh(s / 3) + w0 / 2))
            text = []
            for z in (0.6, 1.0):
                X, T = math.sqrt(n) * (L + z), math.sqrt(n) * v + h * n * s / 2 / math.sqrt(n)
                i = (X < 0) & (X * X > 1.02 * T * T + 1) & (F < 5.4) & (F > 1.25)
                a, g = tail(F[i]), power(n, F[i])
                u, E = 1 + F1[i] * (a[:, 1] + a[:, 2] * z + a[:, 3] * z * z), a[:, 0] * np.exp(g * z + n * X[i] / 2 / math.sqrt(n)) / 2
                P, PX = E * u, E * ((g + n / 2) * u + F1[i] * (a[:, 2] + 2 * a[:, 3] * z)) / math.sqrt(n)
                run = sum(np.cumsum(np.diff(np.r_[0, rl.flux(D, h, X[i], T[i], p, px, q=q)]) * np.exp(w)) for p, px, w in ((P, PX, factor(F[i])), (P.conj(), PX.conj(), factor(F[i]).conj())))
                text.append([run[np.searchsorted(x[i], e)] / right for e in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8)])
            print(f"solution {k}, q {q}: " + "; ".join(f"to {e}: {rl.show(a)}, {rl.show(b)}" for e, a, b in zip((0.3, 0.4, 0.5, 0.6, 0.7, 0.8), *text)), flush=True)
    return ok


if __name__ == "__main__":
    todo = {"drift": drift, "spectrum": spectrum, "parts": parts, "line": line, "powers": powers}.get(ARGS[0] if ARGS else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
