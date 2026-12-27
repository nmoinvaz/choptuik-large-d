#!/usr/bin/env python3
"""plateau.py: the plateau of the wave on the past light cone, from data/cone_data.csv (#1326, notes/EVEN_SPACING.md).

m(tau) = r dphi along the ingoing ray is given at M points of half an echo, tau_k = k Delta/(2M), with m(tau + Delta/2) = -m(tau).
Its trigonometric interpolant has the odd harmonics below M. Take the upward zero of m as the start of a half echo and
d = 1 - 2 m^2 (zero on the static solution m = 1/sqrt 2). For each solution and D the table gives

  half      Delta/2
  dmin      the least d on the half echo, and tmin the time from the zero where it is reached
  twidth    the time m stays above half its peak
  rate_a_X  the arriving rate -d ln d/dtau where d first falls to X (X = 0.3, 0.1, 0.03), rate_l_X the leaving rate d ln d/dtau
            where d last rises through X, and tplat_X the time between the two (empty when dmin >= X)
  nzero     zeros of m in one echo (2 for a half echo with one swing)

usage: plateau.py run [--csv=OUT] [--dmax=30]   the table of every row of cone_data.csv with D <= dmax (larger M where a
                                                solution and D are given twice)
       plateau.py grids                        solutions and D given on two grids: the two tables agree
       plateau.py check [--mutate=grid|rate|window]   a planted wave m = q tanh(W sin(theta + c cos 2 theta)) with known
                                                least d, rates and width; the table gives them back to 1%
Exit 1 when a check fails. Needs numpy only (float64: the data's 32 digits are far beyond what the tables quote)."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CONE = os.path.join(HERE, "data", "cone_data.csv")
LEVELS = (0.3, 0.1, 0.03)
Q = 1 / math.sqrt(2)
mutate = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
FIELDS = (["solution", "D", "M", "Delta", "half", "dmin", "tmin", "twidth", "nzero"]
          + [f"{k}_{x}" for x in LEVELS for k in ("rate_a", "rate_l", "tplat")])


class Wave:
    """the interpolant of an antiperiodic m given on M points of half the period Delta"""

    def __init__(self, m, Delta):
        m = np.asarray(m, float)
        M = len(m)
        ext = np.concatenate([m, -m if mutate != "grid" else m])
        c = np.fft.fft(ext) / (2 * M)
        j = np.fft.fftfreq(2 * M, 1 / (2 * M))
        keep = np.abs(c) > 0
        self.c, self.w, self.M, self.Delta = c[keep], 2 * np.pi * j[keep] / Delta, M, Delta

    def __call__(self, t, der=0):
        t = np.atleast_1d(np.asarray(t, float))
        e = np.exp(1j * np.outer(t, self.w))
        return (e @ (self.c * (1j * self.w) ** der)).real

    def zeros(self):
        """the zeros of m on one period [0, Delta): (time, slope)"""
        N = 40 * self.M
        t = np.linspace(0, self.Delta, N, endpoint=False)
        y = self(t)
        out = []
        for i in np.nonzero(np.sign(y) != np.sign(np.roll(y, -1)))[0]:
            a, b = t[i], t[i] + self.Delta / N
            for _ in range(60):
                c = (a + b) / 2
                if np.sign(self(c)[0]) == np.sign(self(a)[0]):
                    a = c
                else:
                    b = c
            out.append(((a + b) / 2, self((a + b) / 2, 1)[0]))
        return out


def crossing(f, lo, hi, level, slope_up):
    """a time in [lo, hi] where f - level changes sign, by bisection; f(lo) and f(hi) lie on the two sides"""
    a, b = lo, hi
    for _ in range(70):
        c = (a + b) / 2
        if (f(c) > level) == slope_up:
            b = c
        else:
            a = c
    return (a + b) / 2


def table_row(m, Delta):
    """the row of the table for one wave, as a dict without solution, D and M"""
    w = Wave(m, Delta)
    zs = w.zeros()
    up = [t for t, s in zs if s > 0]
    t0 = up[0]
    half = Delta / 2
    N = 60 * len(m)
    s = np.linspace(0, half, N + 1)
    y = w(t0 + s)
    d = 1 - 2 * y ** 2
    imin = int(np.argmin(d[1:-1])) + 1
    row = {"half": half, "dmin": d[imin], "nzero": len(zs), "tmin": s[imin]}
    above = np.nonzero(y > y.max() / (2 if mutate != "window" else 1.5))[0]
    row["twidth"] = s[above[-1]] - s[above[0]]
    dd = lambda x: 1 - 2 * w(t0 + x)[0] ** 2  # noqa: E731
    for X in LEVELS:
        if d[imin] >= X:
            row.update({f"rate_a_{X}": "", f"rate_l_{X}": "", f"tplat_{X}": ""})
            continue
        below = np.nonzero(d < X)[0]
        ia, il = below[0], below[-1]
        ta = crossing(dd, s[ia - 1], s[ia], X, False)
        tl = crossing(dd, s[il], s[il + 1], X, True)
        rate = lambda x: w(t0 + x, 1)[0] * -4 * w(t0 + x)[0] / dd(x)  # noqa: E731  d ln d / dtau
        row[f"rate_a_{X}"] = -rate(ta) * (1.05 if mutate == "rate" else 1)
        row[f"rate_l_{X}"] = rate(tl)
        row[f"tplat_{X}"] = tl - ta
    return row


def load(dmax=30.0):
    """(solution, D, M) -> (Delta, m)"""
    out = {}
    for r in csv.DictReader(open(CONE)):
        if float(r["D"]) <= dmax:
            k = (int(r["solution"]), float(r["D"]), int(r["M"]))
            out.setdefault(k, [float(r["Delta"]), []])[1].append(float(r["m"]))
    return out


def fmt(v):
    return v if isinstance(v, (str, int)) else f"{v:.10g}"


def run(path, dmax):
    data = load(dmax)
    best = {}
    for (sol, D, M) in data:
        if (sol, D) not in best or M > best[(sol, D)]:
            best[(sol, D)] = M
    rows = []
    for (sol, D), M in sorted(best.items()):
        Delta, m = data[(sol, D, M)]
        r = table_row(m, Delta)
        rows.append({"solution": sol, "D": D, "M": M, "Delta": Delta, **r})
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(FIELDS)
        w.writerows([[fmt(r[k]) for k in FIELDS] for r in rows])
    print(len(rows), "rows ->", path)


def grids():
    data = load(1e9)
    pairs = {}
    for (sol, D, M) in data:
        pairs.setdefault((sol, D), []).append(M)
    bad, worst = 0, 0.0
    for (sol, D), Ms in sorted(pairs.items()):
        if len(Ms) < 2:
            continue
        Ms.sort()
        a, b = (table_row(data[(sol, D, M)][1], data[(sol, D, M)][0]) for M in (Ms[0], Ms[-1]))
        rel = {k: abs(a[k] - b[k]) / max(abs(b[k]), 1e-300) for k in a if a[k] != "" and b[k] != "" and k != "nzero"}
        k, v = max(rel.items(), key=lambda kv: kv[1])
        worst = max(worst, v)
        ok = v < 1e-3 and a["nzero"] == b["nzero"]
        bad += not ok
        print("ok  " if ok else "FAIL", f"solution {sol} D {D}: M {Ms[0]} and {Ms[-1]}, largest difference {v:.2e} in {k}")
    print(f"largest relative difference {worst:.2e}", "PASS" if not bad else f"{bad} FAILED")
    return bad


def planted(W=3.0, c=0.15, Delta=5.0, M=48):
    """m = q tanh(w), w = W sin(theta + c cos 2 theta), theta = 2 pi tau/Delta: d = sech^2 w, d ln d/dtau = -2 tanh(w) w'"""
    th = 2 * np.pi * np.arange(M) / (2 * M)
    return Q * np.tanh(W * np.sin(th + c * np.cos(2 * th))), (W, c, Delta)


def check():
    bad = 0
    for W, c, Delta, M in ((3.0, 0.15, 5.0, 48), (2.5, -0.2, 7.3, 64), (3.5, 0.1, 4.1, 96)):
        m, _ = planted(W, c, Delta, M)
        got = table_row(m, Delta)
        w = lambda t: W * math.sin(2 * math.pi * t / Delta + c * math.cos(4 * math.pi * t / Delta))  # noqa: E731
        wp = lambda t: (2 * math.pi / Delta) * W * math.cos(2 * math.pi * t / Delta + c * math.cos(4 * math.pi * t / Delta)) * (
            1 - 2 * c * math.sin(4 * math.pi * t / Delta))  # noqa: E731
        # the upward zero of w is at theta + c cos 2 theta = 0, found by bisection on the formula
        a, b = -0.5, 0.5
        for _ in range(80):
            x = (a + b) / 2
            a, b = (x, b) if w(x * Delta / (2 * math.pi)) < 0 else (a, x)
        t0 = (a + b) / 2 * Delta / (2 * math.pi)
        ts = np.linspace(t0, t0 + Delta / 2, 200001)
        ws = np.array([w(t) for t in ts])
        dmin = 1 / math.cosh(ws.max()) ** 2
        above = np.nonzero(Q * np.tanh(ws) > Q * math.tanh(ws.max()) / 2)[0]
        truth = {"dmin": dmin, "tmin": ts[int(np.argmax(ws))] - t0, "twidth": ts[above[-1]] - ts[above[0]]}
        for X in LEVELS:
            ds = 1 / np.cosh(ws) ** 2
            below = np.nonzero(ds < X)[0]
            ia, il = below[0], below[-1]
            ta, tl = ts[ia], ts[il]
            truth[f"rate_a_{X}"] = 2 * math.tanh(w(ta)) * wp(ta)
            truth[f"rate_l_{X}"] = -2 * math.tanh(w(tl)) * wp(tl)
            truth[f"tplat_{X}"] = tl - ta
        for k, v in truth.items():
            ok = abs(got[k] - v) <= 0.01 * abs(v)
            bad += not ok
            print("ok  " if ok else "FAIL", f"W {W} c {c} Delta {Delta}: {k} {got[k]:.5g}, planted {v:.5g}")
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = {a[2:].split("=")[0]: a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
    cmd = args[0] if args else ""
    if cmd == "run":
        run(opt.get("csv", os.path.join(HERE, "data", "plateau.csv")), float(opt.get("dmax", 30)))
    elif cmd == "grids":
        sys.exit(grids() > 0)
    elif cmd == "check":
        sys.exit(check() > 0)
    else:
        sys.exit(__doc__)
