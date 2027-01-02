#!/usr/bin/env python3
"""Half periods h of the DSS solutions, and the slope of the center's rate during a rest, from two conditions on the past light cone and no solved solution (notes/PERIOD_TILT.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, F the center's rate. During a rest arcoth F = y0 + b t. In the plane of notes/REST_LENGTH.md the center passes F = F0 at the place (T, X), t = 0 there. Four
unknown numbers: h, b, T, X. Four real equations: I_0 = T_0 and I_1 = 0, the powers lambda_q = (n h/2 + i pi (2q + 1))/w0 of the distance from the cone. Neither reversal of the center goes in.
The line begins where it enters the region between the two light cones of the point O, and the sum is closed at the cone from the time at which the closing part is least.

    python3 solver/newmath/period_tilt.py CMD       from the repository's root; exits 1 when a bar is missed

  ask --D=4,5 [--from=3 --to=12] [--more=6]   the roots next to those of the constant rate in closed form, nothing solved goes in or is printed. more: so many longer rests
  solve [--D=4,4.5] [--write] [--mutate=mass|power|slope]   h of every stored solution from number 3 on, D 3.15 to 5.5, against the solved one and the constant rate. mass: 2 in place of 2 - n/4.
                                    power: a power between two that a solution allows in place of lambda_1. slope: starts with a rising rate
  score                             h, b and the rate where the field is zero of period_tilt.csv against the solved ones, and the largest gap of the line to the solved course
  choices [--D=4,4.5]               h and b for other beginnings, stops, curves and families of the rate
  third [--D=4,4.5]                 how large I_2 is on the line that I_0 and I_1 give, and how well it is known
  check [--mutate=closing|half]       a constant rate against the closed form for both powers; planted numbers come back from the constant rate; where each power reads the center. closing: the closing
                                    part subtracted. half: half that time
  limit                             the step of h for long rests when b h is held, by the exponent alone
  plot [--check]                    period_tilt.svg from period_tilt.csv

Float64. One process, about 30 s for each D and 20 s for each solution, so give `solve` ten D at a time."""
import cmath
import csv
import math
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import period_from_ends as pe  # noqa: E402

CSV, PICTURE = (os.path.join(HERE, "period_tilt." + e) for e in ("csv", "svg"))
STOPS, SLOPES = (0.1, 0.15, 0.2, 0.25, 0.3, 0.35), (0.9, 1.2, 0.6)    # stops after the field's zero in units of h, and b h of the starts
verdict, MUT, OPT, cc = pe.verdict, pe.MUT, pe.OPT, pe.cc
if MUT == "slope":
    SLOPES = tuple(-v for v in SLOPES)


def highest(D):
    """end of the table in F: the line enters at 3 to 20 for D 3.4 to 5.5, higher below"""
    return 30.0 if D >= 3.4 else 100.0


def tools(D):
    """the core's tail and the factor of the later reversals up to F = highest(D); period_from_ends.py stops at 5.5"""
    if (D, "wide") not in cc.TOOLS:
        import rest_length_review as review
        from scipy.interpolate import CubicSpline
        n, low = D - 2, max(1.2, 1.01 * least(D))
        far, top = 16 / (n / 2) + 0.3, highest(D)
        a, b = cc.Core(n, lo=low - 0.02, hi=6.0, N=44, z1=far), cc.Core(n, lo=5.0, hi=top + 2, N=28 if top < 50 else 44, z0=-7.0 if top < 50 else -8.5, z1=far)
        g, T = np.r_[np.linspace(low, 5.5, 60), np.geomspace(5.7, top, 24)], []
        for v in g:
            r = abs(cc.power(n, v).real)
            T.append(cc.tails(a if v < 5.6 else b, v, 9 / r, 16 / r))
        f = np.array([review.core_factor(D, v) for v in g])
        tail, factor = CubicSpline(np.log(g), np.array([[t[0], *t[1]] for t in T])), CubicSpline(np.log(g), np.log(np.abs(f)) + 1j * np.unwrap(np.angle(f)))
        cc.TOOLS[D] = cc.TOOLS[D, "wide"] = (lambda F: tail(np.log(F))), (lambda F: factor(np.log(F)))
    return cc.TOOLS[D]


def least(D):
    """the rate below which the core's tail no longer oscillates"""
    return math.sqrt(8 / (10 - D))


class Line:
    """arcoth F = y0 + b t. u = h, b, T, X"""
    def __init__(self, D):
        self.D, self.s, self.F0 = D, math.sqrt(D - 1), max(3 / math.sqrt(D - 1), 1.15 * least(D))       # any F0 would do: it only says where t = 0 is
        self.y0 = math.atanh(1 / self.F0)

    def area(self, b, t):
        return np.log(np.sinh(self.y0 + b * t) / math.sinh(self.y0)) / b if abs(b) > 1e-7 else self.F0 * t

    def zero(self, u):
        """t where the field at the center is zero"""
        h, b, T, _ = u
        a = h * self.s / 2 - T
        return (math.asinh(math.sinh(self.y0) * math.exp(b * a)) - self.y0) / b if abs(b) > 1e-7 else a / self.F0

    def enter(self, u, top=None):
        """t where the line passes the other light cone of O, or the rate top"""
        from scipy.optimize import brentq
        h, b, T, X = u
        if b < 1e-3:
            return self.zero(u) - 0.75 * h
        if top:
            return (math.atanh(1 / top) - self.y0) / b
        y = math.exp(brentq(lambda v: T + math.log(math.sinh(math.exp(v)) / math.sinh(self.y0)) / b + X + (math.exp(v) - self.y0) / b, math.log(1e-9), math.log(self.y0)))
        return (max(y, math.atanh(1 / highest(self.D) / 0.97)) - self.y0) / b

    def rate(self, b, t):
        return 1 / math.tanh(self.y0 + b * t)

    def rates(self, b, t):
        """F and its slope"""
        F = 1 / np.tanh(self.y0 + b * t)
        return F, -b * (F * F - 1)

    def times(self, u, stop, top, N):
        """N times up to the stop, closer where arcoth F is small, and one behind"""
        b, begin = u[1], self.enter(u, top)
        if b < 1e-3:
            return np.linspace(begin, stop + (stop - begin) / (N - 1), N + 1)
        t = (np.geomspace(self.y0 + b * begin, self.y0 + b * stop, 4000) - self.y0) / b
        v = t + np.log(self.y0 + b * t) / 2 / b
        t = np.interp(np.linspace(v[0], v[-1], N), v, t)
        return np.r_[t, 2 * t[-1] - t[-2]]

    def begin(self, h, bh, F):
        """the line that has the rate F where the field is zero and lies there on the place of the constant rate"""
        b = bh / h
        t = (self.y0 - math.atanh(1 / F)) / b
        return np.array([h, b, h * self.s / 2 - self.area(b, -t), self.s * F * h / 2 + t])


class Bent(Line):
    """another family: the slope of y = arcoth F goes like (sinh y)^p and is b at F0. p = 0 is the line"""
    def __init__(self, D, p):
        super().__init__(D)
        y = np.geomspace(1e-3, 2.5, 20001)
        g = np.sinh(y) ** -p * math.sinh(self.y0) ** p
        add = lambda f: np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(y))]  # noqa: E731
        G, A = add(g), add(g / np.tanh(y))
        self.y, self.p, self.G, self.A = y, p, G - np.interp(self.y0, y, G), A - np.interp(self.y0, y, A)      # b t and b times the area

    def area(self, b, t):
        return np.interp(b * np.asarray(t), self.G, self.A) / b

    def rates(self, b, t):
        y = np.interp(b * np.asarray(t), self.G, self.y)
        F = 1 / np.tanh(y)
        return F, -b * (np.sinh(y) / math.sinh(self.y0)) ** self.p * (F * F - 1)

    def rate(self, b, t):
        return float(self.rates(b, t)[0])

    def zero(self, u):
        return float(np.interp(u[1] * (u[0] * self.s / 2 - u[2]), self.A, self.G)) / u[1]

    def enter(self, u, top=None):
        y = np.interp(0, (self.A + self.G) / u[1] + u[2] + u[3], self.y)
        return float(np.interp(max(y, math.atanh(1 / highest(self.D) / 0.97)), self.y, self.G)) / u[1]

    def times(self, u, stop, top, N):
        b = u[1]
        t = np.linspace(self.enter(u), stop, 4000)
        v = t + np.log(np.interp(b * t, self.G, self.y)) / 2 / b
        t = np.interp(np.linspace(v[0], v[-1], N), v, t)
        return np.r_[t, 2 * t[-1] - t[-2]]


def sums(line, u, powers=(0, 1), late=0.15, top=None, curves=pe.CURVES, N=400):
    """I_q/T_q as means over the curves, and the largest closing part, that of q = 0 over T_0 and that of q = 1 over its natural size"""
    D, (h, b, T0, X0) = line.D, u
    rn, j, (tail, factor) = math.sqrt(D - 2), N - 1, tools(D)
    t = line.times(u, line.zero(u) + late * h, top, N)
    F, F1 = line.rates(b, t)
    L, T, k, out, closing = -X0 - t, rn * (T0 + line.area(b, t)), np.exp(factor(F)), [], 0
    for q in powers:
        got = []
        for z in curves:
            X, total, end = rn * (L + z), 0, 0
            E = np.exp(rn * X / 2)
            for conj, w in ((False, k), (True, k.conj())):
                P, PX = pe.wave(D, F, F1, z, conj)
                d = pe.flux(D, h, X, T, P * E, PX * E / rn, q) * w
                total += d[:j + 1].sum() - d[j] / 2 - d[0] / 2
                end += pe.cap(D, h, L, T, F, F1, z, q, j, conj) * w[j] * (-1 if MUT == "closing" else 1)
            got.append((total + end) / pe.right(D, h, q))
            closing = max(closing, abs(end / pe.right(D, h, q)) / natural(D, line.F0, q))
        out.append(np.mean(got))
    return out, closing


def natural(D, F, q=1):
    """size of I_q/T_q where that of I_0/T_0 is 1, for a constant rate (by hand)"""
    n = D - 2
    return math.exp(2 * math.pi * q / 2 / math.atanh(1 / math.sqrt(D - 1)) * math.acos(-math.sqrt(n) / 2 / math.sqrt((2 - n / 4) * (F * F - 1))))


def root(line, u, goal=(1, 0), powers=(0, 0.5 if MUT == "power" else 1), **k):
    """h, b, T, X with I_0/T_0 and I_1/T_1 at the goal, by least squares from u. None without one"""
    from scipy.optimize import least_squares
    big = natural(line.D, line.F0) / 5

    def left(u):
        try:
            a, w = sums(line, u, powers, **k)[0]
            a, w = cmath.log(a / goal[0]), (w - goal[1]) / big
        except (ValueError, IndexError, OverflowError, ZeroDivisionError, np.linalg.LinAlgError):
            return np.full(4, 1e3)
        r = np.array([a.real, a.imag, w.real, w.imag])
        return np.where(np.isfinite(r), r, 1e3)
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        f = least_squares(left, u, x_scale=(0.2, 0.01, 0.2, 0.2), diff_step=1e-4, xtol=1e-10, max_nfev=60)
    return f.x if abs(f.fun).max() < 1e-6 else None


def near(line, h0, F, half):
    """the root within half a step of the constant rate's h: from the first start that finds one, then with the stop at which the closing part is least. Also that stop"""
    for bh in SLOPES:
        for h in (0.98 * h0, 0.95 * h0):
            u = root(line, line.begin(h, bh, F))
            if u is not None and abs(u[0] - h0) < half and u[1] > 0:
                best = []
                for late in STOPS:
                    v = root(line, u, late=late)
                    if v is not None and abs(v[0] - h0) < half:
                        best.append((sums(line, v, late=late)[1], late, v))
                return min(best, key=lambda a: a[0])[2:0:-1] if best else (None, None)
    return None, None


def constant(D, lo=2.0, hi=16.0):
    """h and F of the constant rate in closed form, one for each solution, without a solved value"""
    x = np.linspace(max(1.2, 1.01 * least(D)) + 0.02, 3.0, 400)
    tools(D)
    ab = np.array([pe.closed(D, v) for v in x])
    h, turn = -ab[:, 1].real / ab[:, 0].real, np.unwrap(ab[:, 1].imag)
    t, out = (ab[:, 0].imag * h + turn) / 2 / math.pi, []
    for a in range(len(x) - 1):
        if lo < h[a] < hi and lo < h[a + 1] < hi:
            for j in range(math.ceil(min(t[a], t[a + 1])), math.floor(max(t[a], t[a + 1])) + 1):
                w = (j - t[a]) / (t[a + 1] - t[a])
                out.append((h[a] + w * (h[a + 1] - h[a]), x[a] + w * (x[a + 1] - x[a])))
    return sorted(out)


def told(line, u, late):
    z = line.zero(u)
    return f"h {u[0]:.4f}, b {u[1]:.4f}, b h {u[0] * u[1]:.3f}, rate where the field is zero {line.rate(u[1], z):.3f}; from F {line.rate(u[1], line.enter(u)):.1f} to {line.rate(u[1], z + late * u[0]):.3f}, stop {late}"


def ask():
    for D in [float(v) for v in OPT.get("D", "4,5").split(",")]:
        line, R, last = Line(D), constant(D), None
        print(f"D {D:g}: constant rate h " + " ".join(f"{h:.3f}" for h, _ in R) + f"; its step for long rests {pe.step_of(D - 2):.4f}", flush=True)
        for h0, F in R:
            if float(OPT.get("from", 3)) < h0 < float(OPT.get("to", 12)):
                u, late = near(line, h0, F, pe.step_of(D - 2) / 2)
                print(f"  constant rate {h0:.4f}: " + (told(line, u, late) + (f", step {u[0] - last:.4f}" if last else "") if u is not None else "no root"), flush=True)
                last = u[0] if u is not None else None
        for _ in range(int(OPT.get("more", 0)) if last else 0):
            h, b, T, X = u
            new = h + pe.step_of(D - 2)
            v = root(line, np.array([new, b * h / new, T + line.s * (new - h) / 2, X * new / h]), late=late)
            if v is None or abs(v[0] - new) > 0.4 * (new - h):
                print("  no further root")
                break
            print(f"  next: h {v[0]:.4f}, step longer than that of the constant rate by {100 * ((v[0] - h) / (new - h) - 1):+.2f} %, b h {v[0] * v[1]:.4f}, rate where the field is zero {line.rate(v[1], line.zero(v)):.4f}", flush=True)
            u = v
    return True


def rivals(only=()):
    """{(D, solution): (h of a constant rate, its F, solved h)}: from period_from_ends.csv, and for D 3.15 to 3.35 and the two later solutions 5 (raw2 4c263bbd) from the closed form, whose roots
    are numbered from solution 1 up"""
    import story_oscillator as so
    later = {(D, k): v for D, q in so.halves().items() if 3.15 <= D < 3.4 for k, v in q.items() if k > 2} | {(3.4, 5): 23.2257302131 / 2, (3.45, 5): 22.7724090404 / 2}
    R = {D: constant(D, hi=20.0) for D in {D for D, _ in later} if D in only or not only}
    return {(D, k): (*R[D][k - 1], v) for (D, k), v in later.items() if D in R} | {(float(r["D"]), int(r["solution"])): (float(r["h"]), float(r["number"]), float(r["solved_h"])) for r in csv.DictReader(open(pe.CSV)) if r["kind"] == "none"}


def summary(rows):
    """rows of (solution, miss in %, miss of the constant rate in %, both in steps)"""
    v = np.array(rows, float)
    for k in (0, *sorted(set(v[:, 0]))):
        q = v[(v[:, 0] == k) | ((k == 0) & (v[:, 0] > 3))]
        if len(q):
            on = np.isfinite(q[:, 1])
            if not on.any():
                print(f"{len(q)} without a root")
                continue
            r = np.sqrt(np.nanmean(q[on] ** 2, axis=0))
            print(("solutions 4 and up" if not k else f"solution {k:g}") + f": {on.sum()} of {len(q)} roots, rms {r[1]:.2f} % and {r[3]:.3f} of a step, from {np.nanmin(q[:, 1]):+.2f} to {np.nanmax(q[:, 1]):+.2f} %; constant rate on the same rows {r[2]:.2f} % and {r[4]:.3f}")
    return v[v[:, 0] > 3]


def solve():
    """every stored solution from number 3 on; the start is the constant rate's h and F"""
    only, rows, off = [float(v) for v in OPT["D"].split(",")] if "D" in OPT else None, [], []
    for (D, k), (h0, F, solved) in sorted(rivals(only or ()).items()):
        if only and D not in only:
            continue
        line, step = Line(D), pe.step_of(D - 2)
        u, late = near(line, h0, F, step / 2)
        a, c = (100 * (u[0] / solved - 1) if u is not None else math.nan), 100 * (h0 / solved - 1)
        off.append((k, a, c, a * solved / step / 100, c * solved / step / 100))
        print(f"D {D:g}, solution {k}: " + (f"{a:+.2f} %, " if u is not None else "no root, ") + f"constant rate {c:+.2f} %" + ("; " + told(line, u, late) if u is not None else ""), flush=True)
        u = (math.nan,) * 4 if u is None else u
        rows.append(dict(D=f"{D:g}", solution=k, h=f"{u[0]:.5f}", b=f"{u[1]:.5f}", T=f"{u[2]:.4f}", X=f"{u[3]:.4f}", stop=late or "", constant_h=f"{h0:.5f}", solved_h=f"{solved:.9f}"))
    if "write" in OPT and not MUT:
        old = [r for r in csv.DictReader(open(CSV)) if only and float(r["D"]) not in only] if os.path.exists(CSV) else []
        with open(CSV, "w", newline="") as f:
            w = csv.DictWriter(f, ["D", "solution", "h", "b", "T", "X", "stop", "constant_h", "solved_h"], lineterminator="\n")
            w.writeheader()
            w.writerows(sorted(old + rows, key=lambda r: (float(r["D"]), int(r["solution"]))))
    v = summary(off)
    if not len(v):
        return True
    return verdict(np.all(np.abs(v[:, 1]) < 2) and math.sqrt(np.mean(v[:, 1] ** 2)) < 1.2, f"solutions from number 4 on: each within 2 %, 1.2 % rms, which is the forecast for D up to 4.9; {int(np.sum(np.abs(v[:, 1]) < 1))} of {len(v)} within 1 %")


def stored():
    """rows of period_tilt.csv with a root: (D, solution, the line, its four numbers, the stop, the constant rate's h, the solved h)"""
    return [(float(r["D"]), int(r["solution"]), Line(float(r["D"])), np.array([float(r[c]) for c in ("h", "b", "T", "X")]), float(r["stop"]), float(r["constant_h"]), float(r["solved_h"]))
            for r in csv.DictReader(open(CSV)) if r["stop"]]


WINDOWS = ((0.25, 0.6), (0.15, 0.6), (0.1, 0.5), (0.2, 0.5), (0.3, 0.6))


def course(R):
    """times, rate, the time where the field is zero and the slopes of arcoth F over the parts WINDOWS of the rest of a solved solution"""
    t = np.linspace(0, R.h, 40001)
    F = np.abs(R(t))
    I, parts = np.r_[0, np.cumsum((F[1:] + F[:-1]) / 2 * np.diff(t))], [(t > lo * R.h) & (t < hi * R.h) for lo, hi in WINDOWS]
    return t, F, np.interp(I[-1] / 2, I, t), [np.polyfit(t[on], np.arctanh(1 / F[on]), 1)[0] for on in parts]


def score():
    """line and solved course are laid on one another at the moment when the field at the center is zero, so that no place of a reversal goes in"""
    import center_data as cd
    S, off, far, slopes = cd.solved(), [], [], []
    for D, k, line, u, stop, h0, solved in stored():
        step = pe.step_of(D - 2)
        off.append((k, *(100 * (v / solved - 1) for v in (u[0], h0)), (u[0] - solved) / step, (h0 - solved) / step))
        if (D, k) not in S:
            continue
        t, F, x, many = course(S[D, k])
        b, z = many[0], line.zero(u)
        if k > 3:
            slopes.append([100 * (u[1] / v - 1) for v in many])
        on = (t > 1) & (t < x + stop * u[0])
        gap = np.abs(F[on] - 1 / np.tanh(line.y0 + u[1] * (t[on] - x + z)))
        late = t[on] > 0.2 * solved
        far.append((k, 100 * (u[1] / b - 1), line.rate(u[1], z) - np.interp(x, t, F), gap.max(), gap[late].max()))
        print(f"D {D:g}, solution {k}: h {off[-1][1]:+.2f} %, slope {u[1]:.4f}, solved {b:.4f}, {far[-1][1]:+.0f} %; rate at the field's zero {line.rate(u[1], z):.3f}, solved {np.interp(x, t, F):.3f}; "
              f"largest gap to the solved rate from 1.0 after the reversal to the stop {gap.max():.3f}, from 0.2 of the rest on {gap[late].max():.3f}; solved mean {2 * np.trapezoid(F[t <= x], t[t <= x]) / solved:.3f}, least {F[(t > 1) & (t < 0.9 * solved)].min():.3f}")
    rows = {(D, k): (u[0], solved) for D, k, _, u, _, _, solved in stored()}
    steps = [(D, k, rows[D, k + 1][0] - h, rows[D, k + 1][1] - v) for (D, k), (h, v) in sorted(rows.items()) if (D, k + 1) in rows]
    print("steps of h less the solved ones in %, and those of the closed formula for a constant rate: " + "; ".join(f"D {D:g}, {k} to {k + 1} {100 * (a / b - 1):+.1f} {100 * (pe.step_of(D - 2) / b - 1):+.1f}" for D, k, a, b in steps))
    print("all D")
    summary(off)
    print("D up to 3.35, and solution 5 at D 3.4 and 3.45, which no version had been compared with")
    summary([r for r, q in zip(off, stored()) if q[0] < 3.4 or q[:2] in ((3.4, 5), (3.45, 5))])
    print("D up to 4.9")
    v = summary([r for r, q in zip(off, stored()) if q[0] < 5])
    f = np.array([r for r in far if r[0] > 3])
    print(f"solutions 4 and up with a solved course: slope off by {np.median(abs(f[:, 1])):.0f} % in the median, {f[:, 1].min():+.0f} to {f[:, 1].max():+.0f} %; rate by {np.median(abs(f[:, 2])):.3f}, {f[:, 2].min():+.3f} to {f[:, 2].max():+.3f}; gap from 0.2 of the rest on {np.median(f[:, 4]):.3f}, at most {f[:, 4].max():.3f}")
    for (lo, hi), q in zip(WINDOWS, np.array(slopes).T):
        print(f"solved slope read from {lo} to {hi} of the rest: calculated off by {np.median(abs(q)):.0f} % in the median, {q.min():+.0f} to {q.max():+.0f} %")
    return verdict(math.sqrt(np.mean(v[:, 1] ** 2)) < 1.2 and np.median(abs(f[:, 1])) < 10, "D up to 4.9, solutions 4 and up: h within 1.2 % rms, slope within 10 % in the median")


def choices():
    """what was chosen, each changed alone from the values of `solve`"""
    only = [float(v) for v in OPT.get("D", "3.5,4,4.5").split(",")]
    for D, k, line, u, stop, _, solved in stored():
        if D not in only or k < 4:
            continue
        wide = (0.05, *STOPS, 0.4, 0.45)
        for name, kind in (("begun at F", [(f"{v}", line, dict(top=v)) for v in (4, 5, 6, 8)]), ("stop", [(f"{v}", line, dict(late=v)) for v in wide]), ("curve", [(f"{v}", line, dict(curves=(v,))) for v in (0.3, 0.6, 1.0, 1.5)]),
                           ("family p", [(f"{p}", Bent(D, p), {}) for p in (-0.5, -0.25, 0, 0.25, 0.5)]), ("times", [("800", line, dict(N=800))])):
            out = []
            for text, a, c in kind:
                v = root(a, u, **{"late": stop, **c})
                out.append(f"{text}: " + ("no root" if v is None else f"{100 * (v[0] / solved - 1):+.2f} {v[1]:.4f}" + (f" ({sums(a, v, late=c['late'])[1]:.2f})" if name == "stop" else "")))
            print(f"D {D:g}, solution {k}, {name}: h off in % and b" + (" (closing part)" if name == "stop" else "") + ", " + "; ".join(out), flush=True)
    return True


def place(D, q):
    """time before the middle of the rest at which the power q reads a center of the constant rate 3/s (by hand): 2 nu (2 q + 1)/R"""
    n = D - 2
    return 2 * math.pi * (2 * q + 1) / 2 / math.atanh(1 / math.sqrt(D - 1)) / math.sqrt(n * (64 - 17 * n) / (n + 1)) * (0.5 if MUT == "half" else 1)


def third():
    """I_2 on the line that the first two powers give"""
    only, ok = [float(v) for v in OPT.get("D", "4,4.5").split(",")], True
    for D, k, line, u, stop, *_ in stored():
        if D not in only or k < 4:
            continue
        v = [sums(line, u, (q,), late=stop, curves=(z,))[0][0] / natural(D, line.F0, q) for q in (1, 2) for z in (0.3, 0.6, 1.0)]
        ok &= max(map(abs, v[3:])) < 3 * max(abs(a - b) for a in v[3:] for b in v[3:])
        print(f"D {D:g}, solution {k}: over its natural size, on the curves 0.3, 0.6 and 1, I_1 " + " ".join(pe.show(a) for a in v[:3]) + ", I_2 " + " ".join(pe.show(a) for a in v[3:])
              + f"; the powers 0, 1, 2 read a constant rate {place(D, 0):.2f}, {place(D, 1):.2f}, {place(D, 2):.2f} before the middle, the reversal is {u[0] / 2:.2f} before it", flush=True)
    return verdict(ok, "I_2 on the line is no larger than three times its change from curve to curve: it says nothing more")


def still(D, h, q):
    """where the phase is stationary for a constant rate 3/s, v = 0, by Newton's method in complex time, less the middle of the rest"""
    n, s, F = D - 2, math.sqrt(D - 1), 3 / math.sqrt(D - 1)
    g, lam = complex(cc.power(n, F)), pe.index(n, h, q)
    t, slope = 0.1j, F * (n / 2 + g) - g / F
    for _ in range(3):
        t += (lam - ((F * t + h * s / 2) * (n / 2 + g) + (-s * F * h / 2 - t) * g / F)) / slope
    return t


def check():
    ok = True
    for D in (4.0, 4.5):
        far = max(abs(still(D, h, q).real + place(D, q)) for h in (8.0, 12.0) for q in (0, 1, 2))
        ok &= verdict(far < 1e-9, f"D {D:g}: a power reads a constant rate 2 nu (2 q + 1)/R before the middle, within {far:.0e}")
        line, n = Line(D), D - 2
        tools(D)
        F, h, w0 = 3 / line.s, 14.0, 2 * math.atanh(1 / line.s)
        import rest_length_review as review
        al, be = pe.closed(D, F)
        move = complex(review.core_rapidity(D, F)[1]) - math.atanh(line.s / 3) - w0 / 2
        u = np.array([h, 1e-6, h * line.s / 2, line.s * F * h / 2])
        for q in (0, 1):
            got = sums(line, u, (q,), late=0.3)[0][0] / cmath.exp(al * h + be + 2j * math.pi * q / w0 * move)
            ok &= verdict(abs(got - 1) < 0.1, f"D {D:g}, constant rate, power {q}: the sum over the closed form {pe.show(got)} (bar 10 %)")
        h0, F0, _ = rivals([D])[D, 5]
        u, v, first = near(line, h0, F0, pe.step_of(D - 2) / 2)[0], None, line.begin(0.98 * h0, SLOPES[0], F0)
        if u is None:
            ok &= verdict(False, f"D {D:g}: no root to plant beside")
            continue
        u = u + np.array([-0.06, -0.012, 0.2, -0.1])
        v = root(line, first, goal=sums(line, u)[0])
        ok &= verdict(v is not None and abs(v - u).max() < 1e-3, f"D {D:g}: planted h, b, T, X off a solution come back from the constant rate's start, {100 * (first[0] / u[0] - 1):+.1f} % off in h and {100 * (first[1] / u[1] - 1):+.0f} % in b" + ("" if v is None else f", within {abs(v - u).max():.0e}"))
    return ok


def limit():
    """long rests, arcoth F = y + b h (x - 1/2), x the share of the rest and b h held: the exponent of I_0/T_0 per unit of h (notes/PERIOD_TILT.md section 3). Its real part gives y, its imaginary part the step"""
    from scipy.optimize import brentq

    def exponent(D, F0, B, x):
        n, s = D - 2, math.sqrt(D - 1)
        w0, m, y = 2 * math.atanh(1 / s), math.sqrt(2 - n / 4), math.atanh(1 / F0)
        lam, area = n / 2 / w0, lambda x: cmath.log(cmath.sinh(y + B * (x - 0.5)) / cmath.sinh(y - B / 2)) / B if B else F0 * x
        A = area(1).real / 2

        def at(x):
            F = 1 / cmath.tanh(y + B * (x - 0.5))
            g = (-n * F * F - 1j * F * cmath.sqrt(n * (8 - n) * (F * F - 1) - n * n)) / 2 / (F * F - 1)
            return F, g, area(x) - A + s / 2, 0.5 - s * A - x
        left = lambda x: (lambda F, g, f, L: lam - f * (n / 2 + g) - L * g / F)(*at(x))  # noqa: E731
        for _ in range(100):
            d = left(x) / ((left(x + 1e-6) - left(x - 1e-6)) / 2e-6)
            x -= d if abs(d) < 0.05 else 0.05 * d / abs(d)
            if abs(d) < 1e-13:
                break
        F, g, f, L = at(x)
        q = cmath.log((g / math.sqrt(n) / F + (n / 2 + g) / math.sqrt(n)) / m)
        return lam * q + n * L / 2 - f * g / F - L * (n / 2 + g) + n - lam * (math.atanh(s / 3) + w0 / 2), x
    ok = True
    for D in [float(v) for v in OPT.get("D", "3.4,4,4.5,5").split(",")]:
        F, x, out = 3 / math.sqrt(D - 1), 0.5 + 0j, {}
        for B in np.arange(0, 1.61, 0.02):
            w = next(w for w in (0.005, 0.01, 0.02, 0.04, 0.08) if exponent(D, F - w, B, x)[0].real * exponent(D, F + w, B, x)[0].real < 0)  # noqa: B023
            F = brentq(lambda v: exponent(D, v, B, x)[0].real, F - w, F + w, xtol=1e-11)  # noqa: B023
            S, x = exponent(D, F, B, x)
            out[round(B, 2)] = 2 * math.pi / abs(S.imag), F
        ok &= abs(out[0][0] / pe.step_of(D - 2) - 1) < 1e-8
        print(f"D {D:g}: step for b h 0 {out[0][0]:.4f}; longer in % and rate at the middle for b h " + "; ".join(f"{B}: {100 * (out[B][0] / out[0][0] - 1):+.2f} {out[B][1]:.3f}" for B in (0.4, 0.8, 1.0, 1.2, 1.4, 1.6)))
    return verdict(ok, "for b h = 0 it is the closed step of PERIOD_FROM_ENDS.md")


def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import center_data as cd
    import data_graphs as G
    from solution_colors import ramp
    R, S, color = stored(), cd.solved(), ramp([2, 3, 4, 5, 6, 7])
    svg = G.Svg(900)
    top = G.caption(svg, 16, 26, "The slowing of the center during a rest, calculated from the dimension alone",
                    "Two conditions: the field is smooth on the past light cone at the two lowest powers. Nothing solved is put in.") + 44
    tall = 340

    def frame(x0, side, x, y, xt, yt, xname, yname):
        X, Y = (lambda v: x0 + side * (v - x[0]) / (x[1] - x[0])), (lambda v: top + tall * (y[1] - v) / (y[1] - y[0]))
        for v in xt:
            svg.line(X(v), top, X(v), top + tall, G.GRID, 1)
            svg.text(X(v), top + tall + 20, f"{v:g}", size=13, anchor="middle")
        for v in yt:
            svg.line(x0, Y(v), x0 + side, Y(v), G.INK_SOFT if v == 0 else G.GRID, 1)
            svg.text(x0 - 8, Y(v) + 4, f"{v:g}", size=13, anchor="end")
        svg.text(x0 + side / 2, top + tall + 44, xname, size=14, fill=G.INK, anchor="middle")
        svg.text(x0 - 30, top - 14, yname, size=14, fill=G.INK)
        return X, Y

    X, Y = frame(50, 400, (-5, 7.6), (1, 4.2), (-4, -2, 0, 2, 4, 6), (1, 1.5, 2, 2.5, 3, 3.5, 4), "time −ln T since the field at the center was zero", "rate F of the center, D = 4. Thin: solved. Thick, dashed: calculated")
    svg.add(f'<clipPath id="rates"><rect x="50" y="{top}" width="400" height="{tall}"/></clipPath><g clip-path="url(#rates)">')
    for D, k, line, u, stop, *_ in R:
        if D != 4 or k not in (4, 5, 6):
            continue
        t, F, x, _ = course(S[D, k])
        on = F < 9
        pts = " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in zip((t - x)[on][::60], F[on][::60]))
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="1.8" points="{pts}"/>')
        z = line.zero(u)
        v = np.linspace(-4.2, stop * u[0], 60)
        v = v[line.y0 + u[1] * (v + z) > 0.1]
        pts = " ".join(f"{X(a):.1f},{Y(1 / math.tanh(line.y0 + u[1] * (a + z))):.1f}" for a in v)
        svg.add(f'<polyline fill="none" stroke="{color[k]}" stroke-width="5" stroke-opacity="0.55" stroke-dasharray="9 7" points="{pts}"/>')
        late = t > 0.8 * t[-1]
        peak = np.argmax(F[late])
        svg.text(X((t - x)[late][peak]), Y(F[late][peak]) - 8, f"{k}", size=15, fill=color[k], weight="bold", anchor="middle")
    svg.add("</g>")
    low, high = -2.5, 6
    X, Y = frame(510, 360, (3.1, 5.6), (low, high), (3.5, 4, 4.5, 5, 5.5), (-2, 0, 2, 4, 6), "dimension D", "half period h calculated too long by, %")
    for D, k, _, u, _, h0, solved in R:
        for v, full in ((h0, False), (u[0], True)):
            a = 100 * (v / solved - 1)
            if low < a < high:
                svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(a):.1f}" r="{5 if full else 4}" fill="{color[k] if full else G.SURFACE}" stroke="{color[k]}" stroke-width="{1 if full else 2}"/>')
    for i, k in enumerate((3, 4, 5, 6)):
        svg.add(f'<circle cx="{530 + 92 * i}" cy="{top + tall + 72}" r="5" fill="{color[k]}"/>')
        svg.text(540 + 92 * i, top + tall + 77, f"solution {k}", size=13, fill=color[k], weight="bold")
    svg.text(510, top + tall + 100, "full: with the calculated slope. open: one constant rate", size=13)
    low = G.footnote(svg, ["period_tilt.csv, period_from_ends.csv, center_data_harmonics.csv; notes/PERIOD_TILT.md"], None, ["the derivation is formal; the program was changed after misses below D 4 were seen; three open dots of solution 3 lie above 6 %, two roots at D 5 and 5.08 are missing"], top + tall + 122)
    text = svg.finish(low)
    if "check" in OPT:
        return verdict(open(PICTURE, encoding="utf-8").read() == text, "the picture is that of the table")
    open(PICTURE, "w", encoding="utf-8").write(text)
    return True


if __name__ == "__main__":
    todo = {"ask": ask, "solve": solve, "score": score, "choices": choices, "third": third, "check": check, "limit": limit, "plot": plot}.get(pe.ARGS[0] if len(pe.ARGS) == 1 else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
