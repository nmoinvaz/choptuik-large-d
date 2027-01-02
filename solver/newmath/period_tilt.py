#!/usr/bin/env python3
"""Half periods h of the DSS solutions, and the slope of the center's rate during a rest, from two conditions on the past light cone and no solved solution (notes/PERIOD_TILT.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, F the center's rate. During a rest arcoth F = y0 + b t. In the plane of notes/REST_LENGTH.md the center passes F = F0 at the place (T, X), t = 0 there. Four
unknown numbers: h, b, T, X. Four real equations: I_0 = T_0 and I_1 = 0, the powers lambda_q = (n h/2 + i pi (2q + 1))/w0 of the distance from the cone. Neither reversal of the center goes in.
The line begins where it enters the region between the two light cones of the point O, and the sum is closed at the cone from the time at which the closing part is least.

    python3 solver/newmath/period_tilt.py CMD       from the repository's root; exits 1 when a bar is missed

  ask --D=4,5 [--from=3 --to=12]    the roots next to those of the constant rate in closed form, nothing solved goes in or is printed
  solve [--D=4,4.5] [--write] [--mutate=mass|power|slope]   h of every stored solution from number 3 on, D 3.4 to 5.5, against the solved one and the constant rate. mass: 2 in place of 2 - n/4.
                                    power: a power between two that a solution allows in place of lambda_1. slope: starts with a rising rate
  score                             h, b and the rate where the field is zero of period_tilt.csv against the solved ones, and the largest gap of the line to the solved course
  choices [--D=4,4.5]               h and b for other beginnings, stops and curves
  third [--D=4,4.5]                 how large I_2 is on the line that I_0 and I_1 give, and how well it is known
  check [--mutate=sign]             a constant rate against the closed form for both powers; planted numbers come back from the constant rate. sign: the closing part subtracted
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


def tools(D, top=30.0):
    """the core's tail and the factor of the later reversals up to F = top; period_from_ends.py stops at 5.5"""
    if (D, "wide") not in cc.TOOLS:
        import rest_length_review as review
        from scipy.interpolate import CubicSpline
        n, low = D - 2, max(1.2, 1.01 * least(D))
        far = 16 / (n / 2) + 0.3
        a, b = cc.Core(n, lo=low - 0.02, hi=6.0, N=44, z1=far), cc.Core(n, lo=5.0, hi=top + 2, N=28, z1=far)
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
        return (max(y, math.atanh(1 / 29)) - self.y0) / b

    def rate(self, b, t):
        return 1 / math.tanh(self.y0 + b * t)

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


def sums(line, u, powers=(0, 1), late=0.15, top=None, curves=pe.CURVES, N=400):
    """I_q/T_q as means over the curves, and the largest closing part, that of q = 0 over T_0 and that of q = 1 over its natural size"""
    D, (h, b, T0, X0) = line.D, u
    rn, j, (tail, factor) = math.sqrt(D - 2), N - 1, tools(D)
    t = line.times(u, line.zero(u) + late * h, top, N)
    F = 1 / np.tanh(line.y0 + b * t)
    F1, L, T, k, out, closing = -b * (F * F - 1), -X0 - t, rn * (T0 + line.area(b, t)), np.exp(factor(F)), [], 0
    for q in powers:
        got = []
        for z in curves:
            X, total, end = rn * (L + z), 0, 0
            E = np.exp(rn * X / 2)
            for conj, w in ((False, k), (True, k.conj())):
                P, PX = pe.wave(D, F, F1, z, conj)
                d = pe.flux(D, h, X, T, P * E, PX * E / rn, q) * w
                total += d[:j + 1].sum() - d[j] / 2 - d[0] / 2
                end += pe.cap(D, h, L, T, F, F1, z, q, j, conj) * w[j] * (-1 if MUT == "sign" else 1)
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
    return True


def rivals():
    """{(D, solution): (h of a constant rate, its F, solved h)} from period_from_ends.csv"""
    return {(float(r["D"]), int(r["solution"])): (float(r["h"]), float(r["number"]), float(r["solved_h"])) for r in csv.DictReader(open(pe.CSV)) if r["kind"] == "none"}


def summary(rows):
    """rows of (solution, miss in %, miss of the constant rate in %, both in steps)"""
    v = np.array(rows, float)
    for k in (0, *sorted(set(v[:, 0]))):
        q = v[(v[:, 0] == k) | ((k == 0) & (v[:, 0] > 3))]
        if len(q):
            on = np.isfinite(q[:, 1])
            r = np.sqrt(np.nanmean(q[on] ** 2, axis=0)) if on.any() else np.full(5, math.nan)
            print(("solutions 4 and up" if not k else f"solution {k:g}") + f": {on.sum()} of {len(q)} roots, rms {r[1]:.2f} % and {r[3]:.3f} of a step, from {np.nanmin(q[:, 1]):+.2f} to {np.nanmax(q[:, 1]):+.2f} %; constant rate on the same rows {r[2]:.2f} % and {r[4]:.3f}")
    return v[v[:, 0] > 3]


def solve():
    """every stored solution from number 3 on; the start is the constant rate's h and F"""
    only, rows, off = [float(v) for v in OPT["D"].split(",")] if "D" in OPT else None, [], []
    for (D, k), (h0, F, solved) in sorted(rivals().items()):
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
    good = int(np.sum(np.abs(v[:, 1]) < 1))
    return verdict(good > 0.6 * len(v), f"{good} of {len(v)} solutions from number 4 on within 1 % (bar 60 %); the constant rate has {int(np.sum(np.abs(v[:, 2]) < 1))}")


if __name__ == "__main__":
    todo = {"ask": ask, "solve": solve}.get(pe.ARGS[0] if len(pe.ARGS) == 1 else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
