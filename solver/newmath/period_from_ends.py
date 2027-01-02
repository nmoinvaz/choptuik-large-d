#!/usr/bin/env python3
"""Half periods h of the DSS solutions from one condition on the past light cone, with less and less of a solved solution put in (notes/PERIOD_FROM_ENDS.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, tau = -ln T since a reversal of the center, T its proper time left, F the center's rate, A the size of sqrt2 |phi| there. The condition is
I_0 = T_0 of notes/REST_LENGTH.md section 1: the core's wave has to cancel what the later reversals leave on the cone at the power lambda = (n h/2 + i pi)/w0.

    python3 solver/newmath/period_from_ends.py CMD       from the repository's root; exits 1 when a bar is missed

  check [--mutate=sign]             a planted rest of constant rate: the closed sum is the same for every stop. Two ways to take the finite part agree. sign: the cap subtracted
  none [--D=4,4.5] [--mutate=mass] [--write]    no solved solution: constant F, unknown h and F, every stored D from 3.4 to 5.5
  one [--mutate=mass|swap] [--write]  the first 1.0 and the last 0.5 of tau from one solution, unknown h and one number of the middle, D 4 and 5
  two                               both ends carried on from solutions 4 and 5, with I_1 = 0 as a second condition. Exits 1: an equal step of h is closer
  ends                              h when the two ends are changed by 1, 3 and 10 %
  roots [--kind=none|one]           all h from 3 to 14 that the condition allows at D 4, and whether their gain is the same on other curves and at other stops
  formula [--D=3.5,4] [--mutate=sign]  the condition of `none` in closed form, linear in h, and the step of h for long rests. sign: one exponent reversed
  derive [--mutate=three]           the identities behind it, by sympy, and the flux of a plane wave, by mpmath. three: F = 2.9/s
  step [--mutate=turn]              the closed step of h against every solved step of hp/data/solutions_all_D.csv. turn: 4 w0/n at every D
  ask [--D=5.3,5.5]                 what `none` gives at a D, without a look at solved values
  plot [--check]                    period_from_ends.svg from period_from_ends.csv

Float64, mpmath for the Gamma function. One process, some minutes for none, one, ends and roots each."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS, MUT = [a for a in sys.argv[1:] if not a.startswith("--")], OPT.get("mutate", "")
sys.argv = sys.argv[:1]
sys.path.insert(0, HERE)
import center_course as cc  # noqa: E402
import center_data as cd  # noqa: E402
import rest_length as rl  # noqa: E402
CSV, PICTURE = (os.path.join(HERE, "period_from_ends." + e) for e in ("csv", "svg"))
# distance in the plane between the center's reversal and the line of the exact reversal: v = ln T on the plane + s A - h/2, read from states with rest_gain.py (rest_wave.Rest, FlowRest)
PLACE = {(4.0, 4): 1.18247, (4.0, 5): 1.19986, (5.0, 4): 0.54876, (5.0, 5): 0.56542}
CURVES, STOP = (0.6, 1.0), 0.65                             # ln(r/T) of the curves, and the share of the rest at which the sum stops


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


# one rest: the flux of the core's wave against phi_q = e^(lam eta) J_(-lam)(m rho) = (-X - T)^(-lam) (m/2)^(-lam) entire(-m^2 rho^2/4)

def index(n, h, q):
    return complex(n * h / 2, math.pi * (2 * q + 1)) / (2 * math.atanh(1 / math.sqrt(n + 1)))


def mass2(n):
    return 2.0 if MUT == "mass" else 2 - n / 4


PASSED = {}


def right(D, h, q):
    """T_q, what the tails of the later reversals leave"""
    n, s, w0, _ = rl.pc.patch(D)
    th = math.atanh(s / 3)
    return 8 * PASSED.setdefault(D, rl.between(D, th).real) * np.exp(-n * h + index(n, h, q) * (th + w0 / 2))


def tools(D):
    """c, u0, alpha, beta of the core's linear tail Re c e^(g z) [1 + F' (u0 + alpha z + beta z^2)] and ln of its factor at the later reversals, as functions of F"""
    if D not in cc.TOOLS:
        import rest_length_review as review
        from scipy.interpolate import CubicSpline
        if D in (4.0, 5.0):
            return cc.tools(D)
        n, low = D - 2, max(1.2, 1.01 * math.sqrt(8 / (10 - D)))                    # the tail oscillates above sqrt(8/(10 - D))
        g = np.linspace(low, 5.5, 60)
        core = cc.Core(n, lo=low - 0.02, hi=6.0, N=44, z1=16 / (n / 2) + 0.3)
        T = [cc.tails(core, v, 9 / abs(cc.power(n, v).real), 16 / abs(cc.power(n, v).real)) for v in g]
        f = np.array([review.core_factor(D, v) for v in g])
        cc.TOOLS[D] = CubicSpline(g, np.array([[t[0], *t[1]] for t in T])), CubicSpline(g, np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f)))
    return cc.TOOLS[D]


def entire(w, lam, N=70):
    """sum of w^k/(k! Gamma(k + 1 - lam)) and its slope in w"""
    import mpmath as mp
    a = complex(mp.rgamma(1 - mp.mpc(lam))) * np.ones_like(np.asarray(w, complex))
    s, d = a.copy(), 0 * a
    for k in range(1, N):
        b = a / (k * (k - lam))
        d, a = d + k * b, b * w
        s = s + a
    return s, d


def wave(D, F, F1, z, conj=False):
    """half of the core's wave c e^(g z) [...] and its slope in z, or the other half, for real and complex z"""
    a, g, n = tools(D)[0](F), cc.power(D - 2, F), D - 2
    if conj:
        a, g = a.conj(), np.conj(g)
    u, e = 1 + F1 * (a[..., 1] + a[..., 2] * z + a[..., 3] * z * z), a[..., 0] * np.exp(g * z) / 2
    return e * u, e * ((g + n / 2) * u + F1 * (a[..., 2] + 2 * a[..., 3] * z))


def flux(D, h, X, T, P, PX, q):
    """steps of the flux of P along the curve"""
    n, m2 = D - 2, mass2(D - 2)
    lam, v = index(n, h, q), -X - T
    e, d = entire(-m2 / 4 * (X * X - T * T), lam)
    p = np.exp(-lam * np.log(math.sqrt(m2) / 2 * v))
    f, fX, fT = p * e, p * (lam / v * e - d * m2 / 2 * X), p * (lam / v * e + d * m2 / 2 * T)
    dT, dX = np.gradient(T), np.gradient(X)
    PT = (np.gradient(P) - PX * dX) / dT
    return -((P * fX - f * PX) * dT + (P * fT - f * PT) * dX)


def cap(D, h, L, T, F, F1, z, q, j, conj, N=200):
    """the wave that is between the curve and the light cone when the sum stops at the point j: finite part at the cone by a loop around it. With 64 points in place of 200 the loop is
    wrong by orders of magnitude for long rests and early stops, and roots appear that are none"""
    n, m2, lam, rn = D - 2, mass2(D - 2), index(D - 2, h, q), math.sqrt(D - 2)
    u, w = np.polynomial.legendre.leggauss(N)
    th, P1, i = math.pi * (u + 1), -rn * (L[j] + z) - T[j], np.array([j - 1, j, j + 1])
    P = P1 * np.exp(1j * th)
    X = -P - T[j]
    e, d = entire(-m2 / 4 * P * (P + 2 * T[j]), lam)
    p = np.exp(-lam * (np.log(math.sqrt(m2) / 2 * P1) + 1j * th))
    W = np.exp(rn * X / 2)[:, None] * wave(D, F[i][None], F1[i][None], X[:, None] / rn - L[i][None], conj)[0]
    WT = (W[:, 2] - W[:, 0]) / (T[j + 1] - T[j - 1])
    return -np.sum(math.pi * w * 1j * P * (W[:, 1] * p * (lam / P * e + d * m2 / 2 * T[j]) - p * e * WT)) / (np.exp(-2j * math.pi * lam) - 1)


def cap_line(D, h, L, T, F, F1, z, q, j, conj, K=20):
    """the same along the real line: a power series next to the cone, Gauss points beyond. Noisier at long rests, used as a check"""
    n, m2, lam, rn = D - 2, mass2(D - 2), index(D - 2, h, q), math.sqrt(D - 2)
    P1, i = -rn * (L[j] + z) - T[j], np.array([j - 1, j, j + 1])

    def smooth(v):
        X = -v - T[j]
        e, d = entire(-m2 / 4 * v * (v + 2 * T[j]), lam)
        W = np.exp(rn * X / 2)[:, None] * wave(D, F[i][None], F1[i][None], X[:, None] / rn - L[i][None], conj)[0]
        return W[:, 1] * (lam * e + v * d * m2 / 2 * T[j]) - v * e * (W[:, 2] - W[:, 0]) / (T[j + 1] - T[j - 1])
    v1, x = min(1.0, P1), (1 - np.cos(np.pi * (np.arange(K) + 0.5) / K)) / 2
    r = np.sum(np.linalg.solve(np.vander(x, K, increasing=True), smooth(x * v1)) / (np.arange(K) - lam)) * v1 ** (-lam)
    u, w = np.polynomial.legendre.leggauss(16)
    e = np.geomspace(v1, P1, int(2 * math.log2(P1 / v1)) + 2) if P1 > v1 * 1.0001 else []
    for lo, hi in zip(e, e[1:]):
        v = (lo + hi) / 2 + (hi - lo) / 2 * u
        r += (hi - lo) / 2 * np.sum(w * v ** (-lam - 1) * smooth(v))
    return -r * np.exp(-lam * math.log(math.sqrt(m2) / 2))


def gains(rest, D, h, m, q=0, stop=STOP, curves=CURVES, points=300, close=cap):
    """I_q over T_q on each curve for the course `rest` with the half period h and the numbers m, and the largest running sum"""
    t, I, F, F1, A = rest.course(h, m)
    x, rn, s, out = np.linspace(rest.first, stop + 0.01, points), math.sqrt(D - 2), math.sqrt(D - 1), []
    f, r, r1 = np.interp(x * h, t, I) - A, np.interp(x * h, t, F), np.interp(x * h, t, F1)
    L, T, j = rest.place(h) - s * A + h / 2 - x * h, rn * f + h * rn / 2 * s, points - 2
    k = np.exp(tools(D)[1](r))
    for z in curves:
        X, top, total = rn * (L + z), 0, 0
        E = np.exp(rn * X / 2)
        for conj, v in ((False, k), (True, k.conj())):
            P, PX = wave(D, r, r1, z, conj)
            d = flux(D, h, X, T, P * E, PX * E / rn, q) * v
            total = total + d[:j + 1].sum() - d[j] / 2 + (close(D, h, L, T, r, r1, z, q, j, conj) * v[j] * (-1 if MUT == "sign" else 1) if close else 0)
            top = top + np.cumsum(d)
        out.append((total / right(D, h, q), abs(top).max() / abs(right(D, h, q))))
    return out


def gain(rest, D, h, m, **k):
    return np.mean([g for g, _ in gains(rest, D, h, m, **k)])


# the courses

class Constant:
    """one constant rate m[0] during the whole rest; the center reverses at the distance v from the line of the exact reversal, and the sum starts there"""
    first = 0.002

    def __init__(self, v=0.0):
        self.v = v

    def place(self, h):
        return self.v

    def course(self, h, m, N=1601):
        t = np.linspace(0, h, N)
        return t, m[0] * t, np.full(N, float(m[0])), np.zeros(N), m[0] * h / 2


def turned(F):
    return np.arctanh(1 / F)


def finish(t, F):
    from scipy.interpolate import CubicSpline
    I = np.r_[0, np.cumsum((F[1:] + F[:-1]) / 2 * np.diff(t))]
    return t, I, F, CubicSpline(t, F)(t, 1), I[-1] / 2


def between(t, t1, t2, a, z, m, e=1e-4):
    """artanh(1/F) in the middle: the cubic that joins the rates a(t) and z(t) smoothly at t1 and t2, plus m_j sin^2(pi u) cos(j pi u)"""
    from scipy.interpolate import CubicHermiteSpline
    p, q = turned(a(np.array([t1 - e, t1 + e]))), turned(z(np.array([t2 - e, t2 + e])))
    y = CubicHermiteSpline([t1, t2], [p.mean(), q.mean()], [np.diff(p)[0] / 2 / e, np.diff(q)[0] / 2 / e])(t)
    return 1 / np.tanh(np.maximum(y + (np.asarray(m) @ cc.bumps(t, 1.0, t1, t2, len(m))[0] if len(m) else 0), 0.05))


class One:
    """the first t1 and the last t2 of tau and the place v from one solution b, whatever h. change: start and last stretch times (1 + r), and stretched in time by (1 + s)"""
    first = 0.04

    def __init__(self, b, t1=1.0, t2=0.5, swap=False, change=(0, 0, 0, 0)):
        self.b, self.t1, self.t2, self.swap, self.change = b, t1, t2, swap, change
        self.v = PLACE[b.D, b.k]

    def place(self, h):
        return self.v

    def start(self, t):
        r, s, _, _ = self.change
        return np.abs(self.b(np.maximum(t, 0) / (1 + s))) * (1 + r)

    def last(self, y):
        _, _, r, s = self.change
        return np.abs(self.b(self.b.h - np.maximum(y, 0) / (1 + s))) * (1 + r)

    def course(self, h, m, N=1601):
        t, t2 = np.linspace(0, h, N), h - self.t2
        a, z = (lambda q: self.start(q)), (lambda q: self.last(h - q))
        if self.swap:
            a, z = (lambda q: self.last(q)), (lambda q: self.start(h - q))
        F, k = np.where(t <= self.t1, a(np.minimum(t, self.t1)), z(np.maximum(t, t2))), (t > self.t1) & (t < t2)
        F[k] = between(t[k], self.t1, t2, a, z, m)
        return finish(t, F)


class Two:
    """both ends carried on from solutions a and b = a + 1: after a reversal ln of the rate per unit of x = ln(L/(L - u)) is G(x) + E(x - h/2), u the time over the reversal's length l, and the
    time left at the reversal is L - a e^(-h/2); before one F is taken at equal time in units of the next l"""
    first = 0.04

    def __init__(self, a, b):
        self.D, self.a, self.b, self.fall = a.D, a, b, lambda h: math.exp(-h / 2)
        t = [abs(R(0.0, 1)[0]) ** 0.5 for R in (a, b)]
        d = self.fall(a.h) - self.fall(b.h)
        self.loss = (t[1] - t[0]) / d
        self.end = t[1] + self.loss * self.fall(b.h)
        self.vb, self.vs = PLACE[b.D, b.k], (PLACE[b.D, b.k] - PLACE[a.D, a.k]) / d
        self.x = np.linspace(0, 12, 2401)
        self.ln = [self.toward(R) for R in (a, b)]

    def left(self, h):
        return self.end - self.loss * self.fall(h)

    def place(self, h):
        return self.vb + self.vs * (self.fall(self.b.h) - self.fall(h))

    def toward(self, R):
        u, out = self.end * np.exp(-self.x), np.full(self.x.size, np.nan)
        v = u - self.loss * self.fall(R.h)
        ok = v > self.left(R.h) * math.exp(-0.97 * R.h)
        t = np.log(self.left(R.h) / v[ok])
        out[ok] = np.log(np.abs(R(t)) * u[ok] / v[ok])
        out[0] = np.nan
        return out

    def apart(self, w):
        d = self.ln[0] - self.ln[1]
        ok, half, out = np.isfinite(d) & (self.x > 0.3), (self.b.h - self.a.h) / 2, np.zeros_like(w)
        for j in range(12):
            y = w + self.a.h / 2 - j * half
            out += np.where(y > 0.3, np.interp(y, self.x[ok], d[ok]), 0)
        return out

    def start(self, h, t):
        u = self.left(h) * np.exp(-t) + self.loss * self.fall(h)
        x = np.log(self.end / u)
        return np.exp(np.interp(x, self.x[1:], self.ln[1][1:]) - self.apart(x - self.b.h / 2) + self.apart(x - h / 2)) * (u - self.loss * self.fall(h)) / u

    def last(self, h, y):
        Fa, Fb = (np.abs(R(R.h - np.log1p(self.left(h) * np.expm1(y) / self.left(R.h)))) for R in (self.a, self.b))
        return Fb + (self.fall(self.b.h) - self.fall(h)) / (self.fall(self.a.h) - self.fall(self.b.h)) * (Fb - Fa)

    def course(self, h, m, N=1601):
        x1 = self.b.h / 2 - 1
        t, t1, t2 = np.linspace(0, h, N), math.log(self.left(h) / (self.end * math.exp(-x1) - self.loss * self.fall(h))), h - 1.0
        F, k = np.empty(N), (t > t1) & (t < t2)
        F[t <= t1], F[t >= t2] = self.start(h, np.maximum(t[t <= t1], 1e-9)), self.last(h, h - t[t >= t2])
        F[0], F[k] = 0, between(t[k], t1, t2, lambda q: self.start(h, q), lambda q: self.last(h, h - q), m)
        return finish(t, F)


# solving

def solve(rest, D, h, m, second=False, far=1.2, **k):
    """h and the numbers m from I_0 = T_0, and with `second` from I_1 = 0 too, by least squares. Slopes over steps of 0.002. nan without a root near the start"""
    u, d = np.r_[h, m].astype(float), 2e-3
    start, lost = u.copy(), np.full(u.size, np.nan)

    def left(u):
        g = np.log(gain(rest, D, u[0], u[1:], **k))
        out = [g.real, g.imag]
        if second:
            v = gains(rest, D, u[0], u[1:], q=1, stop=0.7)
            g = np.mean([a / b for a, b in v])
            out += [g.real, g.imag]
        return np.array(out)
    if second:
        from scipy.optimize import least_squares
        fit = least_squares(left, u, x_scale=np.r_[0.3, np.full(len(m), 0.1)], diff_step=1e-3, xtol=1e-7)
        return fit.x if fit.status > 0 else lost
    with np.errstate(all="ignore"):
        for _ in range(40):
            try:
                g = left(u)
                J = np.array([(left(u + e) - left(u - e)) / 2 / d for e in d * np.eye(u.size)]).T
                s = np.linalg.lstsq(J, -g, rcond=None)[0]
            except (ValueError, IndexError, np.linalg.LinAlgError):
                return lost
            if not np.all(np.isfinite(s)):
                return lost
            u = u + s * min(1, 0.15 / max(abs(s[0]), 1e-12), 0.08 / max(abs(s[1:]).max(), 1e-12))
            if abs(u[0] - start[0]) > far or abs(u[1:] - start[1:]).max() > 0.9:
                return lost
            if abs(s[0]) < 2e-4 and abs(s[1:]).max() < 1e-4:
                return u if abs(left(u)).max() < 0.01 else lost
    return lost


# the commands

def show(v):
    return f"{abs(v):.3f} at {np.angle(v) / 2 / math.pi:+.3f}"


def save(kind, rows):
    if "write" not in OPT or MUT:
        return
    old = [r for r in csv.DictReader(open(CSV)) if r["kind"] != kind] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="") as f:
        w = csv.DictWriter(f, ["kind", "D", "input", "solution", "h", "number", "solved_h"], lineterminator="\n")
        w.writeheader()
        w.writerows(old + rows)


def check():
    ok, D, h, F = True, 4.0, 7.5, 2.0
    rest = Constant(1.2)
    rest.first = 0.04
    for q in (0, 1):
        for i, z in enumerate(CURVES):
            g = [gains(rest, D, h, (F,), q=q, stop=e, points=1500)[i][0] for e in (0.2, 0.4, 0.6, 0.8)]
            a, b = gains(rest, D, h, (F,), q=q, points=1500)[i][0], gains(rest, D, h, (F,), q=q, points=1500, close=cap_line)[i][0]
            far, two = max(abs(v / g[0] - 1) for v in g), abs(a / b - 1)
            ok &= verdict(far < 1e-3 and two < 1e-3, f"power {q}, ln(r/T) {z}: I over T {show(g[0])} at stop 0.2, at 0.4 to 0.8 within {far:.0e}; the two ways to close differ by {two:.0e}")
    return ok


BARS = {4: 5.5, 5: 3.5, 6: 2.5}


def none():
    import story_oscillator as so
    H, rest, rows, bad, shown = so.halves(), Constant(), [], 0, []
    only = [float(v) for v in OPT["D"].split(",")] if "D" in OPT else None
    for D in sorted(d for d in H if (d in only if only else 3.4 <= d <= 5.5) and any(k > 3 for k in H[d])):
        text, off = [], []
        for k, h0 in sorted((k, h) for k, h in H[D].items() if k > 2):
            F0 = 1.757 - 0.212 * (D - 4)
            got = [u for a in (1.02, 1.04, 1.0) for u in [solve(rest, D, h0 * a, (F0,))] if np.isfinite(u[0])][:1]
            v = 100 * (got[0][0] / h0 - 1) if got else math.nan
            if k > 3:
                good = 0 < v < BARS.get(k, 2.0)
                bad += not good
                shown.append(v)
                off.append(v)
            text.append(f"{k}: {v:+.2f} % (F {got[0][1]:.3f})" if got else f"{k}: no root")
            if got:
                rows.append(dict(kind="none", D=f"{D:g}", input="", solution=k, h=f"{got[0][0]:.5f}", number=f"{got[0][1]:.4f}", solved_h=f"{h0:.9f}"))
        print(f"D {D:g}  " + "  ".join(text), flush=True)
    save("none", rows)
    return verdict(not bad, f"{len(shown) - bad} of {len(shown)} solutions from number 4 on are too long by less than the bar (5.5 % for 4, 3.5 % for 5, 2.5 % for 6, 2 % above); {np.nanmin(shown):+.2f} to {np.nanmax(shown):+.2f} %")


# D, input, solution, start
ASKED = ((4.0, 5, 3, 5.76, 0.25), (4.0, 5, 4, 7.55, 0.01), (4.0, 5, 6, 11.25, -0.38), (4.0, 4, 3, 5.75, 0.14), (4.0, 4, 5, 9.36, -0.31), (4.0, 4, 6, 11.22, -0.5),
         (5.0, 5, 3, 4.30, 0.15), (5.0, 5, 4, 5.58, 0.03), (5.0, 5, 6, 8.22, -0.25), (5.0, 5, 7, 9.56, -0.39))


def one():
    S, rows, ok = cd.solved(), [], True
    for D, b, k, h, m in ASKED:
        u = solve(One(S[D, b], swap=MUT == "swap"), D, h, (m,))
        v, bar = 100 * (u[0] / S[D, k].h - 1), 2 if k == 3 else 1 if D == 4 else 0.5
        ok &= abs(v) < bar
        rows.append(dict(kind="one", D=f"{D:g}", input=b, solution=k, h=f"{u[0]:.5f}", number=f"{u[1]:.4f}", solved_h=f"{S[D, k].h:.9f}"))
        print(f"D {D:g}, solution {k} from {b}: h {u[0]:.4f}, {v:+.2f} %; constant h/k {100 * (S[D, b].h * k / b / S[D, k].h - 1):+.2f} %; number of the middle {u[1]:+.3f}", flush=True)
    save("one", rows)
    return verdict(ok, "within 1 % at D 4 and 0.5 % at D 5, solution 3 within 2 %")


def two():
    S, better, number = cd.solved(), 0, 0
    for D, k in ((4.0, 6), (5.0, 6), (5.0, 7)):
        a, b, h = S[D, 4], S[D, 5], S[D, k].h
        step = b.h + (k - 5) * (b.h - a.h)
        u = solve(Two(a, b), D, step, (-0.06, 0.02), second=True)
        v, w = 100 * (u[0] / h - 1), 100 * (step / h - 1)
        better, number = better + (abs(v) < abs(w)), number + 1
        print(f"D {D:g}, solution {k} from 4 and 5: h {u[0]:.4f}, {v:+.2f} %; an equal step {w:+.2f} %", flush=True)
    return verdict(better > number / 2, f"closer than an equal step in {better} of {number}")


def ends():
    S = cd.solved()
    for D, k, h, m in ((4.0, 6, 11.2588, -0.38), (5.0, 7, 9.5596, -0.389)):
        base = solve(One(S[D, 5]), D, h, (m,))
        for i, name in enumerate(("start, rate", "start, time", "last, rate", "last, time")):
            out = []
            for e in (-0.1, -0.03, -0.01, 0.01, 0.03, 0.1):
                u = solve(One(S[D, 5], change=tuple(e * (i == j) for j in range(4))), D, *base[:1], base[1:])
                out.append(f"{100 * e:+.0f} %: {100 * (u[0] / base[0] - 1):+.2f}")
            print(f"D {D:g}, solution {k} from 5, {name:11s}  " + "  ".join(out), flush=True)
    return True


def every(rest, D, H, M):
    """roots (h, m) of I_0 = T_0: at each h the m with the right size, then where the turn passes zero from one h to the next"""
    from scipy.optimize import brentq
    rows = []
    with np.errstate(all="ignore"):
        for h in H:
            size = [math.log(abs(v)) if np.isfinite(v) and v != 0 else math.nan for m in M for v in [gain(rest, D, h, (m,))]]
            for a, b, x, y in zip(M, M[1:], size, size[1:]):
                if x * y < 0:
                    m = brentq(lambda v: math.log(abs(gain(rest, D, h, (v,)))), a, b, xtol=1e-6)  # noqa: B023
                    rows.append((h, m, np.angle(gain(rest, D, h, (m,))) / 2 / math.pi))
    found = []
    for h, m, t in rows:
        if abs(t) < 0.3:
            u = solve(rest, D, h, (m,), far=0.8)
            if np.isfinite(u[0]) and all(abs(u[0] - a[0]) + abs(u[1] - a[1]) > 2e-2 for a in found):
                found.append(u)
    return sorted(map(tuple, found)), rows


def roots():
    S, D, ok = cd.solved(), 4.0, True
    kinds = (("none", Constant(), np.linspace(1.3, 3.1, 19)), ("one", One(S[4.0, 5]), np.linspace(-0.9, 0.9, 19)))
    known = {k: R.h for (d, k), R in S.items() if d == D and k > 1} | {7: 2 * S[D, 6].h - S[D, 5].h}
    for kind, rest, M in kinds:
        if OPT.get("kind", kind) != kind:
            continue
        found, _ = every(rest, D, np.arange(3.5, 14.01, 0.25), M)
        kept = []
        for u in found:
            g = [v for e in (0.5, 0.6, 0.7) for v, _ in gains(rest, D, u[0], u[1:], stop=e)]
            spread = max(abs(a - b) for a in g for b in g)
            k = min(known, key=lambda q: abs(known[q] - u[0]))  # noqa: B023
            same = spread < 1
            kept += [k] if same else []
            print(f"{kind}: h {u[0]:.4f}, number {u[1]:+.3f}, A {rest.course(u[0], u[1:])[4]:.3f}; gain on two curves and three stops within {spread:.2g}{'' if same else ': no root'}; nearest solution {k}, {100 * (u[0] / known[k] - 1):+.1f} %", flush=True)
        ok &= verdict(sorted(kept) == [2, 3, 4, 5, 6, 7], f"{kind}: one root for each of solutions 2 to 7, 7 taken from an equal step, and none besides, among those whose gain is one number within 1")
    return ok


def closed(D, F):
    """alpha, beta of ln(I_0/T_0) = alpha h + beta for a core of the constant rate F, v = 0: its wave is one plane wave with the complex rapidity q (notes/PERIOD_FROM_ENDS.md section 2)"""
    import rest_length_review as review
    n, s, w0, _ = rl.pc.patch(D)
    th, g, a = math.atanh(s / 3), cc.power(n, F), tools(D)
    move = complex(review.core_rapidity(D, F)[1]) - th - w0 / 2
    return (-1 if MUT == "sign" else 1) * g * s / 2 * (F - 1 / F) + n + n * move / 2 / w0, 1j * math.pi * move / w0 + np.log(complex(a[0](F)[0]) / 8 / rl.between(D, th).real) + complex(a[1](F))


def formula():
    """h of every solution from alpha h + beta = 2 pi i j, and the step 2 pi/|Im alpha| where Re alpha = 0, the limit of long rests"""
    import story_oscillator as so
    from scipy.optimize import brentq
    H, rows, far = so.halves(), [], []
    for D in [float(v) for v in OPT.get("D", "3.5,4,4.5,5,5.5").split(",")]:
        x = np.linspace(tools(D)[0].x[0] + 0.02, 3.0, 400)
        ab = np.array([closed(D, v) for v in x])
        i = np.flatnonzero(np.diff(np.sign(ab[:, 0].real)))
        if not len(i):
            print(f"D {D:g}: no F with Re alpha = 0")
            far.append(math.inf)
            continue
        F0 = brentq(lambda v: closed(D, v)[0].real, x[i[0]], x[i[0] + 1])  # noqa: B023
        step, turn = 2 * math.pi / abs(closed(D, F0)[0].imag), np.unwrap(ab[:, 1].imag)
        h = -ab[:, 1].real / ab[:, 0].real                                          # the size is right along this curve
        t, text = (ab[:, 0].imag * h + turn) / 2 / math.pi, []
        known = {k: v for k, v in H[D].items() if k > 2}
        found = []
        for a in range(len(x) - 1):
            if 2 < h[a] < 16 and 2 < h[a + 1] < 16:
                for j in range(math.ceil(min(t[a], t[a + 1])), math.floor(max(t[a], t[a + 1])) + 1):
                    w = (j - t[a]) / (t[a + 1] - t[a])
                    found.append((h[a] + w * (h[a + 1] - h[a]), x[a] + w * (x[a + 1] - x[a])))
        for k, v in sorted(known.items()):
            u = min(found, key=lambda q: abs(q[0] - v)) if found else (math.nan, math.nan)  # noqa: B023
            text.append(f"{k}: {100 * (u[0] / v - 1):+.1f} %")
            far.append(abs(u[0] / v - 1))
        ks = sorted(known)
        steps = [known[b] - known[a] for a, b in zip(ks, ks[1:]) if b == a + 1]
        print(f"D {D:g}: {len(found)} roots for h from 2 to 16: " + " ".join(f"{u:.2f}" for u, _ in sorted(found)) + "; solution " + "  ".join(text) + f"; long rests: F {F0:.4f}, step {step:.4f}, solved steps " + " ".join(f"{v:.4f}" for v in steps), flush=True)
    return verdict(max(far) < 0.1, f"every solved h within 10 %, the largest miss {100 * max(far):.1f} %")


def step_of(n):
    """step of h from one solution to the next for a constant rate and long rests: 2 pi/|Im alpha| where Re alpha = 0 (notes/PERIOD_FROM_ENDS.md section 2)"""
    w0 = 2 * math.atanh(1 / math.sqrt(n + 1))
    if n >= 64 / 17 or MUT == "turn":
        return 4 * w0 / n
    return 2 * math.pi / (math.sqrt(n * (64 - 17 * n)) / 4 + n / 2 / w0 * math.acos(-math.sqrt(n * (n + 1)) / (8 - n)))


def step():
    import story_oscillator as so
    H = so.halves()
    R = [(D, k, 100 * (step_of(D - 2) / (H[D][k + 1] - H[D][k]) - 1)) for D in sorted(H) for k in sorted(H[D]) if k + 1 in H[D]]
    for lo, hi in ((3.0, 3.4), (3.4, 3.8), (3.8, 4.3), (4.3, 4.8), (4.8, 5.3), (5.3, 5.9), (5.9, 7.5), (7.5, 12.01), (12.01, 21), (21, 101)):
        for name, q in (("from solution 3 on", [v for D, k, v in R if lo <= D < hi and k > 2]), ("from 2 to 3", [v for D, k, v in R if lo <= D < hi and k == 2]), ("from 1 to 2", [v for D, k, v in R if lo <= D < hi and k == 1])):
            if q:
                print(f"D {lo:g} to {hi:g}, steps {name}: {len(q)}, formula less solved {min(q):+.1f} to {max(q):+.1f} %")
    a, b = [v for D, k, v in R if 3.2 <= D <= 12 and k > 2], [v for D, k, v in R if 4.3 <= D <= 5.3 and k > 2]
    rms = math.sqrt(np.mean(np.square(b)))
    ok = verdict(max(map(abs, a)) < 5, f"D 3.2 to 12, {len(a)} steps from solution 3 on: the largest miss {max(map(abs, a)):.1f} % (bar 5 %)")
    return verdict(rms < 0.6, f"D 4.3 to 5.3, {len(b)} steps: rms {rms:.2f} % (bar 0.6 %)") and ok


def derive():
    """the steps of section 2 that are identities: sympy, and the flux of a plane wave by mpmath"""
    import mpmath as mp
    import sympy as sp
    n, F, t = sp.symbols("n F t", positive=True)
    R = sp.sqrt(n * (8 - n) * (F**2 - 1) - n**2)                                     # real where the tail oscillates
    re, im = -n * F**2 / 2 / (F**2 - 1), F * R / 2 / (F**2 - 1)
    zero = lambda e: sp.simplify(sp.expand(e)) == 0  # noqa: E731
    three = (sp.Rational(29, 10) if MUT == "three" else 3) / sp.sqrt(n + 1)
    m2 = 2 - n / 4
    at = lambda e: sp.simplify(e.subs(F, three))  # noqa: E731
    ok = verdict(zero((F**2 - 1) * (re**2 - im**2) + n * F**2 * re + 2 * n * F**2) and zero(2 * (F**2 - 1) * re * im + n * F**2 * im), "g solves (F^2 - 1) g^2 + n F^2 g + 2 n F^2 = 0")
    ok &= verdict(zero((n / 2 + re) * F / re - 1 / F), "tanh(Re q) = 1/F, from the real parts as from the imaginary ones")
    ok &= verdict(zero(re**2 * (F**2 - 1) / (n * F**4) - n / 4 / (F**2 - 1)), "cos(Im q) = -sqrt(n)/(2 m sqrt(F^2 - 1))")
    size = re * sp.sqrt(n + 1) / 2 * (F - 1 / F) + n - n / 4
    ok &= verdict(zero(size - n / 4 * (3 - sp.sqrt(n + 1) * F)), "Re alpha = n (3 - s F)/4 + n (artanh(1/F) - artanh(s/3))/(2 w0)")
    ok &= verdict(zero(at(size)) and zero(at((8 - n) * (F**2 - 1) - n) * (n + 1) - (64 - 17 * n)), "it vanishes at F = 3/s, where n (8 - n)(F^2 - 1) - n^2 = n (64 - 17 n)/(n + 1)")
    ok &= verdict(zero(at((im * sp.sqrt(n + 1) / 2 * (F - 1 / F))**2) - n * (64 - 17 * n) / 16) and zero(at(n / 4 / m2 / (F**2 - 1)) - n * (n + 1) / (8 - n)**2), "Im alpha = sqrt(n (64 - 17 n))/4 + n arccos(-sqrt(n (n + 1))/(8 - n))/(2 w0)")
    mp.mp.dps, far = 20, 0
    for lam, q, eta in ((-1.5, 0.3, -1), (-0.7 + 2j, 0.4 - 0.6j, -1.2), (-2.2 - 1j, 0.2 + 0.5j, -1.5)):
        wave = lambda r: (lam - r * mp.cosh(eta - q)) * mp.exp(lam * eta + r * mp.sinh(eta - q)) * mp.besselj(-lam, r) / r  # noqa: B023, E731
        far = max(far, abs(mp.quad(wave, [0, 1, 4, 10, 30, 80]) / (-2 * mp.exp(lam * q)) - 1))
    return verdict(far < 1e-8, f"flux of exp(m rho sinh(eta - q)) against e^(lam eta) J_(-lam)(m rho) from rho 0 to infinity = -2 e^(lam q), within {float(far):.0e}") and ok


def ask():
    """h and F of `none` at D where nothing may be solved, from a search over h from 2.4 to 10.5"""
    for D in [float(v) for v in OPT.get("D", "5.3,5.5").split(",")]:
        found, _ = every(Constant(), D, np.arange(2.4, 10.51, 0.25), np.linspace(1.3, 2.6, 14))
        print(f"D {D:g}: step {step_of(D - 2):.4f}; roots h (F) " + "  ".join(f"{h:.4f} ({f:.3f})" for h, f in found), flush=True)
    return True


def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    from solution_colors import ramp
    R = [r for r in csv.DictReader(open(CSV)) if r["kind"] == "none"]
    svg, color = G.Svg(800), ramp([2, 3, 4, 5, 6, 7])
    top = G.caption(svg, 16, 26, "Half periods calculated from the dimension alone, with no solved solution put in",
                    "One constant rate of the center, and the field smooth on the past light cone at one power. Dots: calculated. Lines: solved.") + 36
    tall = 330

    def frame(x0, side, x, y, xt, yt, xname, yname):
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
    for x0, side, y, yt, name, value in ((56, 380, (2, 13), (2, 4, 6, 8, 10, 12), "half period h", lambda r: float(r["h"])),
                                         (500, 250, (0, 6), (0, 1, 2, 3, 4, 5, 6), "calculated too long by, %", lambda r: 100 * (float(r["h"]) / float(r["solved_h"]) - 1))):
        X, Y = frame(x0, side, (3.3, 5.6), y, (3.5, 4, 4.5, 5, 5.5), yt, "dimension D", name)
        for k in (3, 4, 5, 6):
            q = sorted((float(r["D"]), float(r["solved_h"]), value(r)) for r in R if r["solution"] == str(k))
            if "period" in name:
                pts = " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b, _ in q)
                svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="2.5" points="{pts}"/>')
            for a, _, c in q:
                svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(c):.1f}" r="4.5" fill="{color[k]}" stroke="{G.SURFACE}" stroke-width="1"/>')
            a, b, c = q[0] if k < 6 else q[-1]
            if "period" in name:
                svg.text(X(a) + (4 if k < 6 else 12), Y(c) - 14, f"solution {k}", size=14, fill=color[k], weight="bold")
            else:
                svg.text(X(q[-1][0]) + 10, Y(q[-1][2]) + 5, str(k), size=14, fill=color[k], weight="bold")
    low = G.footnote(svg, ["period_from_ends.csv; notes/PERIOD_FROM_ENDS.md"], None, ["solutions 4 and up outside D 4 and 5 were forecast; the size of the field is not reproduced, it is 12 to 14 % too small"], top + tall + 64)
    text = svg.finish(low)
    if "check" in OPT:
        return verdict(open(PICTURE, encoding="utf-8").read() == text, "the picture is that of the table")
    open(PICTURE, "w", encoding="utf-8").write(text)
    return True


if __name__ == "__main__":
    todo = {"check": check, "none": none, "one": one, "two": two, "ends": ends, "roots": roots, "formula": formula, "step": step, "derive": derive, "ask": ask, "plot": plot}.get(ARGS[0] if len(ARGS) == 1 else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
