#!/usr/bin/env python3
"""Half periods h of the DSS solutions, and the slope of the center's rate during a rest, from two conditions on the past light cone and no solved solution (notes/PERIOD_TILT.md, #1326).

n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, F the center's rate. During a rest arcoth F = y0 + b t. In the plane of notes/REST_LENGTH.md the center passes F = F0 at the place (T, X), t = 0 there. Four
unknown numbers: h, b, T, X. Four real equations: I_0 = T_0 and I_1 = 0, the powers lambda_q = (n h/2 + i pi (2q + 1))/w0 of the distance from the cone. Neither reversal of the center goes in.
The line is carried on before the reversal up to F = 5, and the sum ends 0.15 h after the field at the center has passed zero, which is the stop at 0.65 h of period_from_ends.py.

    python3 solver/newmath/period_tilt.py CMD       from the repository's root; exits 1 when a bar is missed

  ask --D=4,5 [--from=3 --to=12]    every root between two h, nothing solved goes in or is printed
  solve [--D=4,4.5] [--write] [--mutate=mass|power]   h of every stored solution from number 4 on, D 3.4 to 5.5, against the solved one and the constant rate. mass: 2 in place of 2 - n/4.
                                    power: a power between two that a solution allows in place of lambda_1
  shape                             slope and rate of the solved solutions against the calculated ones
  reading [--D=4.5]                 h and b on other curves, at other stops and with the line begun elsewhere
  check [--mutate=sign]             a constant rate against the closed form; planted numbers come back from the constant rate. sign: the cap subtracted
  derive [--mutate=half]            by hand against numbers: where each power reads the center, and what a slope does to the size of I_0. half: the slope's term halved
  plot [--check]                    period_tilt.svg from period_tilt.csv

Float64. One process, about 15 s for each D and 10 s for each solution."""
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
TOP, LATE, SLOPES = 5.0, 0.15, (0.9, 0.6, 1.2)              # F where the line begins, the stop after the field's zero in units of h, and b h of the starts
verdict, MUT, OPT = pe.verdict, pe.MUT, pe.OPT


class Line:
    """arcoth F = y0 + b t, and m = b, T, X"""
    def __init__(self, D, top=TOP):
        self.D, self.s, self.top = D, math.sqrt(D - 1), top
        self.F0 = max(3 / self.s, 1.15 * math.sqrt(8 / (10 - D)))                   # any rate would do: it only says where t = 0 is
        self.y0 = math.atanh(1 / self.F0)

    def area(self, b, t):
        return np.log(np.sinh(self.y0 + b * t) / math.sinh(self.y0)) / b if abs(b) > 1e-7 else self.F0 * t

    def zero(self, h, m):
        """t where the field at the center is zero"""
        b, T, _ = m
        a = h * self.s / 2 - T
        return (math.asinh(math.sinh(self.y0) * math.exp(b * a)) - self.y0) / b if abs(b) > 1e-7 else a / self.F0

    def rate(self, b, t):
        return 1 / math.tanh(self.y0 + b * t)

    def place(self, h):
        return -self.X - h / 2

    def course(self, h, m, N=2401):
        b, T, self.X = m
        begin = max((math.atanh(1 / self.top) - self.y0) / b, -0.75 * h) if b > 1e-3 else -0.75 * h
        self.first = begin / h
        t = np.linspace(begin, self.zero(h, m) + 0.35 * h, N)
        F = 1 / np.tanh(self.y0 + b * t)
        return t, T - h * self.s / 2 + self.area(b, t), F, -b * (F * F - 1), 0.0

    def begin(self, h, bh, F):
        """the four numbers of a line that has the rate F where the field is zero and lies there on the place of the constant rate"""
        b = bh / h
        t = (self.y0 - math.atanh(1 / F)) / b
        return np.array([h, b, h * self.s / 2 - self.area(b, -t), self.s * F * h / 2 + t])


def sums(line, u, second=1, late=LATE, curves=pe.CURVES, points=300):
    """I_0/T_0 and I_1/T_1, means over the curves"""
    h, m = u[0], u[1:]
    line.course(h, m)
    stop = line.zero(h, m) / h + late
    return [np.mean([a for a, _ in pe.gains(line, line.D, h, m, q=q, stop=stop, curves=curves, points=points)]) for q in (0, second)]


def natural(D, F, q=1):
    """size of I_q/T_q where that of I_0/T_0 is 1, for a constant rate: the closed form"""
    n = D - 2
    return math.exp(2 * math.pi * q / 2 / math.atanh(1 / math.sqrt(D - 1)) * math.acos(-math.sqrt(n) / 2 / math.sqrt((2 - n / 4) * (F * F - 1))))


def root(line, u, second=1, goal=(1, 0), **k):
    """h, b, T, X with I_0/T_0 and I_1/T_1 at the goal, by least squares from u. None without one"""
    from scipy.optimize import least_squares
    big = natural(line.D, line.F0) / 5

    def left(u):
        a, w = sums(line, u, second, **k)
        a, w = cmath.log(a / goal[0]) if a else math.nan, (w - goal[1]) / big
        r = np.array([a.real, a.imag, w.real, w.imag])
        return np.where(np.isfinite(r), r, 1e3)
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        try:
            f = least_squares(left, u, x_scale=(0.2, 0.01, 0.2, 0.2), diff_step=1e-4, xtol=1e-10, max_nfev=60)
        except (ValueError, IndexError, OverflowError, ZeroDivisionError, np.linalg.LinAlgError):
            return None
    return f.x if abs(f.fun).max() < 1e-6 else None


def constant(D, lo=2.0, hi=16.0):
    """h and F of the constant rate in closed form, one for each solution, without a solved value"""
    x = np.linspace(pe.tools(D)[0].x[0] + 0.02, 3.0, 400)
    ab = np.array([pe.closed(D, v) for v in x])
    h, turn = -ab[:, 1].real / ab[:, 0].real, np.unwrap(ab[:, 1].imag)
    t, out = (ab[:, 0].imag * h + turn) / 2 / math.pi, []
    for a in range(len(x) - 1):
        if lo < h[a] < hi and lo < h[a + 1] < hi:
            for j in range(math.ceil(min(t[a], t[a + 1])), math.floor(max(t[a], t[a + 1])) + 1):
                w = (j - t[a]) / (t[a + 1] - t[a])
                out.append((h[a] + w * (h[a + 1] - h[a]), x[a] + w * (x[a + 1] - x[a])))
    return sorted(out)


def near(line, h0, F, half, **k):
    """the root within half a step of the constant rate's h, from the first start that finds one"""
    for bh in SLOPES:
        for h in (0.98 * h0, 0.95 * h0):
            u = root(line, line.begin(h, bh, F), **k)
            if u is not None and abs(u[0] - h0) < half and u[1] > 0:
                return u
    return None


def told(line, u):
    z = line.zero(u[0], u[1:])
    return f"h {u[0]:.4f}, slope b {u[1]:.4f}, b h {u[0] * u[1]:.3f}, rate where the field is zero {line.rate(u[1], z):.3f}, 0.1 h before and after {line.rate(u[1], z - 0.1 * u[0]):.3f} {line.rate(u[1], z + 0.1 * u[0]):.3f}"


def ask():
    for D in [float(v) for v in OPT.get("D", "4,5").split(",")]:
        line, R = Line(D), constant(D)
        print(f"D {D:g}: constant rate h " + " ".join(f"{h:.3f}" for h, _ in R) + f"; its step for long rests {pe.step_of(D - 2):.4f}", flush=True)
        last = None
        for h0, F in R:
            if float(OPT.get("from", 3)) < h0 < float(OPT.get("to", 12)):
                u = near(line, h0, F, pe.step_of(D - 2) / 2)
                print(f"  constant rate {h0:.4f}: " + (told(line, u) + (f", step {u[0] - last:.4f}, over that of the constant rate {100 * ((u[0] - last) / pe.step_of(D - 2) - 1):+.2f} %" if last else "") if u is not None else "no root"), flush=True)
                last = u[0] if u is not None else None
    return True


def rivals():
    """{(D, solution): (h of a constant rate, its F, solved h)} from period_from_ends.csv"""
    return {(float(r["D"]), int(r["solution"])): (float(r["h"]), float(r["number"]), float(r["solved_h"])) for r in csv.DictReader(open(pe.CSV)) if r["kind"] == "none"}


def solve():
    """every stored solution from number 4 on; the start is the constant rate's h and F, the half step keeps the root next to it"""
    only, rows, off = [float(v) for v in OPT["D"].split(",")] if "D" in OPT else None, [], []
    for (D, k), (h0, F, solved) in sorted(rivals().items()):
        if k < 4 or only and D not in only:
            continue
        line, step = Line(D), pe.step_of(D - 2)
        u = near(line, h0, F, step / 2, **({"second": 0.5} if MUT == "power" else {}))
        a, c = (100 * (u[0] / solved - 1) if u is not None else math.nan), 100 * (h0 / solved - 1)
        off.append((a, c, a * solved / step / 100, c * solved / step / 100, k))
        print(f"D {D:g}, solution {k}: " + (f"{a:+.2f} % ({a * solved / step / 100:+.3f} of a step), " if u is not None else "no root, ") + f"constant rate {c:+.2f} %" + ("; " + told(line, u) if u is not None else ""), flush=True)
        if u is not None:
            rows.append(dict(D=f"{D:g}", solution=k, h=f"{u[0]:.5f}", b=f"{u[1]:.5f}", T=f"{u[2]:.4f}", X=f"{u[3]:.4f}", rate=f"{line.rate(u[1], line.zero(u[0], u[1:])):.4f}", constant_h=f"{h0:.5f}", solved_h=f"{solved:.9f}"))
    if "write" in OPT and not MUT:
        old = [r for r in csv.DictReader(open(CSV)) if only and float(r["D"]) not in only] if os.path.exists(CSV) else []
        with open(CSV, "w", newline="") as f:
            w = csv.DictWriter(f, ["D", "solution", "h", "b", "T", "X", "rate", "constant_h", "solved_h"], lineterminator="\n")
            w.writeheader()
            w.writerows(sorted(old + rows, key=lambda r: (float(r["D"]), int(r["solution"]))))
    v = np.array(off)
    for k in (0, *sorted(set(v[:, 4]))):
        q = v[(v[:, 4] == k) | (k == 0)]
        good = q[np.isfinite(q[:, 0])]
        print(("all" if not k else f"solution {k:g}") + f": {len(good)} of {len(q)} roots, rms {math.sqrt(np.mean(good[:, 0]**2)) if len(good) else math.nan:.2f} % and {math.sqrt(np.mean(good[:, 2]**2)) if len(good) else math.nan:.3f} of a step; constant rate {math.sqrt(np.mean(q[:, 1]**2)):.2f} % and {math.sqrt(np.mean(q[:, 3]**2)):.3f}")
    inside = int(np.sum(np.abs(v[:, 0]) < 1))
    return verdict(inside == len(v), f"{inside} of {len(v)} solutions within 1 %; the constant rate has {int(np.sum(np.abs(v[:, 1]) < 1))}")


def stored():
    return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(CSV))]


def shape():
    """the calculated slope and rate against the solved course, both at the moment when the field at the center is zero, so that no place of a reversal goes in"""
    import center_data as cd
    S, far = cd.solved(), []
    for r in stored():
        if (r["D"], int(r["solution"])) not in S:
            continue
        R = S[r["D"], int(r["solution"])]
        t = np.linspace(0, R.h, 40001)
        F = np.abs(R(t))
        I = np.r_[0, np.cumsum((F[1:] + F[:-1]) / 2 * np.diff(t))]
        x, mid = np.interp(I[-1] / 2, I, t), (t > 0.25 * R.h) & (t < 0.6 * R.h)
        b = np.polyfit(t[mid], np.arctanh(1 / F[mid]), 1)[0]
        a, m, z = R.marks()
        line, u = Line(r["D"]), (r["b"], r["T"], r["X"])
        on = (t > x - 0.15 * R.h) & (t < x + 0.15 * R.h)
        apart = np.sqrt(np.mean((F[on] - 1 / np.tanh(line.y0 + r["b"] * (t[on] - x + line.zero(r["h"], u))))**2))
        far.append((r["b"] / b - 1, r["rate"] - np.interp(x, t, F), apart))
        print(f"D {r['D']:g}, solution {r['solution']:g}: slope {r['b']:.4f}, solved {b:.4f} (0.25 to 0.6 of the rest); rate at the field's zero {r['rate']:.3f}, solved {np.interp(x, t, F):.3f} at {x / R.h:.3f} of the rest; rate apart by {apart:.3f} rms within 0.15 h; solved mean {I[-1] / R.h:.3f}, least {np.interp(m, t, F):.3f} at {m / R.h:.2f}", flush=True)
    b, f, a = np.array(far).T
    return verdict(np.median(abs(b)) < 0.15 and np.median(abs(f)) < 0.07, f"{len(b)} solutions: slope off by {100 * np.median(abs(b)):.0f} % in the median, from {100 * b.min():+.0f} to {100 * b.max():+.0f} %; rate at the field's zero by {np.median(abs(f)):.3f}, from {f.min():+.3f} to {f.max():+.3f}")


def reading():
    only, all_ = [float(v) for v in OPT.get("D", "4.5").split(",")], []
    for r in stored():
        if r["D"] not in only:
            continue
        u, out = np.array([r["h"], r["b"], r["T"], r["X"]]), []
        for name, top, k in (("curve 0.3", TOP, dict(curves=(0.3,))), ("curve 0.6", TOP, dict(curves=(0.6,))), ("curve 1", TOP, dict(curves=(1.0,))), ("stop 0.1", TOP, dict(late=0.1)), ("stop 0.2", TOP, dict(late=0.2)),
                             ("from F 4", 4.0, {}), ("600 points", TOP, dict(points=600))):
            v = root(Line(r["D"], top), u, **k)
            out.append((name, v))
        print(f"D {r['D']:g}, solution {r['solution']:g}, h and b against those of `solve`: " + "; ".join(f"{a} " + ("no root" if v is None else f"{100 * (v[0] / u[0] - 1):+.2f} {100 * (v[1] / u[1] - 1):+.0f} %") for a, v in out), flush=True)
        all_ += [100 * (v[0] / u[0] - 1) for _, v in out if v is not None]
    return verdict(max(map(abs, all_)) < 1.5, f"h moves by {min(all_):+.2f} to {max(all_):+.2f} %")


if __name__ == "__main__":
    todo = {"ask": ask, "solve": solve, "shape": shape, "reading": reading}.get(pe.ARGS[0] if len(pe.ARGS) == 1 else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
