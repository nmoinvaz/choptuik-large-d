#!/usr/bin/env python3
"""How the rate at the center arrives at the next reversal (notes/CENTER_ARRIVAL.md, #1326).

F = sqrt2 |d phi/d ln T| at the center, T the proper time left, t the time in ln T left before the next reversal, h half a
period, x = 1 - t/h the share of the rest. The fall is coth(c + b x), the straight line of arcoth F over a window of
shares (0.15 to 0.6 unless said), and what is left, F - fall, is the climb. The least rate is F_least at share_least.
l is the length of a reversal, the slope of F there being l^-2, s = sqrt(D - 1), w0 = 2 arcoth s, n = D - 2, and the
growth rate of a small change of a steady center with rate F is n/2 + sqrt(n(8 - n)(F^2 - 1))/2.
Inputs: center_course_table.csv (the used, sound rows) and the harmonics tables read with center_data.solved().

    center_arrival.py one [--mutate=shift]      1. the climb is one curve for the solutions at one D
    center_arrival.py scales [--mutate=level]   2. one time scale joins the climbs of D 4 to 8 away from the peak, not at it; D 10 is smooth
    center_arrival.py left [--mutate=rate]      3. what the fall leaves: how long it is one exponential, and its rate
    center_arrival.py begin [--mutate=slope]    4. where the climb begins: own fall plus the climb of a longer rest
    center_arrival.py planted [--mutate=bent]   3 and 4 on made-up rests with a known climb, through the same code
    center_arrival.py check                     all five; `check --mutate=X` is that command's control
    center_arrival.py write                     center_arrival.csv
    center_arrival.py plot [--check]            center_arrival.svg, from center_arrival.csv

A command exits 1 when a bar is missed, and each --mutate= must exit 1. A bar is the number quoted for the statement, to
one unit of its last digit. The spreads are over solutions, windows or dimensions; none is a statistical error. Numpy and
scipy, float64, about a minute."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "hp"))
sys.path.insert(0, os.path.join(ROOT, "solver", "rt"))
import center_data as CD  # noqa: E402
import center_ringing as CR  # noqa: E402
import center_size as CS  # noqa: E402
import data_graphs as G  # noqa: E402

TABLE = os.path.join(HERE, "center_course_table.csv")
OUT, SVG = os.path.join(HERE, "center_arrival.csv"), os.path.join(HERE, "center_arrival.svg")
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
T = np.round(np.arange(0.1, 4.001, 0.1), 2)
SHARES = np.round(np.arange(0.05, 0.951, 0.025), 3)
WINDOWS = ((0.15, 0.6), (0.2, 0.6), (0.15, 0.7), (0.1, 0.5))
BASE = WINDOWS[0]
TIMES = (0.3, 0.6, 1.0, 1.5, 2.0, 3.0)
LENGTHS = (*TIMES, 12.0)
verdict = CD.verdict


class Point:
    def __init__(self, D, k, h, before, rates, least, share, length=None):
        self.D, self.k, self.h, self.F, self.rates = D, k, h, before, rates
        self.least, self.share, self.l = least, share, length
        self.back = (1 - share) * h


def load():
    rows = [r for r in csv.DictReader(open(TABLE)) if r["used"] == "1" and not CS.weak(r) and r["F_least"]]
    out = {}
    for r in rows:
        cell = lambda name: float(r[name]) if r[name] else np.nan
        before = np.array([cell(f"before_{round(100 * t):03d}") for t in T])
        after = np.array([cell(f"after_{round(100 * t):03d}") for t in T[:3]])
        # the slope at the reversal from the differences over 0.1, 0.2 and 0.3, good to 1 % from D 7 up
        d = (before[:3] + after) / 2 / T[:3]
        length = ((15 * d[0] - 6 * d[1] + d[2]) / 10) ** -0.5
        D, k = float(r["D"]), int(r["solution"])
        out[D, k] = Point(D, k, float(r["half_period"]), before, np.array([cell(f"rate_{round(1000 * x):03d}") for x in SHARES]),
                          float(r["F_least"]), float(r["share_least"]), length)
    return out


P = load()
S = CD.solved()


def solutions(D, low=3, points=None):
    return sorted(k for d, k in (points or P) if d == D and k >= low)


def line(p, window=BASE):
    """slope and value at share 0 of arcoth F over the window, None where F <= 1 in it"""
    m = (SHARES >= window[0] - 1e-9) & (SHARES <= window[1] + 1e-9)
    if not (p.rates[m] > 1).all():
        return None
    return tuple(np.polyfit(SHARES[m], np.arctanh(1 / p.rates[m]), 1))


def fall(p, t, window=BASE, slope=1.0):
    b, c = line(p, window)
    return 1 / np.tanh(c + slope * b * (1 - np.asarray(t, float) / p.h))


def rest(p, window=BASE):
    """F less the fall, on the times of T inside the half period"""
    inside = (T < p.h) & ~np.isnan(p.F)
    out = np.full(T.shape, np.nan)
    out[inside] = p.F[inside] - fall(p, T[inside], window)
    return out


def at(values, t):
    m = ~np.isnan(values)
    return PchipInterpolator(T[m], values[m], extrapolate=False)(t)


def percent(values):
    return 100 * np.ptp(values) / abs(np.median(values))


# statement 1

DIMS_ONE = sorted({D for D, _ in P if 3.5 <= D <= 10 and len(solutions(D)) > 1})


def spreads(low, quantity, window=BASE):
    """{t: (largest spread in percent over D, its D, number of D)}: "F" and "rest" only where t is inside every compared
    climb ("rest" up to D 5), "anywhere" is F wherever t is inside every compared half period"""
    out = {}
    for t in TIMES:
        got = []
        for D in DIMS_ONE:
            ks = solutions(D, low)
            end = min((P[D, k].h if quantity == "anywhere" else P[D, k].back for k in ks), default=0)
            if len(ks) < 2 or t > end or (quantity == "anywhere" and t >= end) or (quantity == "rest" and D > 5):
                continue
            if quantity == "rest" and not all(line(P[D, k], window) for k in ks):
                continue
            curve = (lambda p: rest(p, window)) if quantity == "rest" else (lambda p: p.F)
            values = [at(curve(P[D, k]), t + (0.1 if MUT == "shift" and k == ks[-1] else 0)) for k in ks]
            got.append((percent(values), D))
        out[t] = (*max(got), len(got)) if got else (np.nan, np.nan, 0)
    return out


def in_l(D, k, u):
    """|F|/T times l at u lengths of l before the reversal"""
    return float(np.ravel(CR.in_l(S[D, k], -u))[0])


def spreads_in_l(low):
    """the same for |F|/T times l at u lengths of l before the reversal, from the harmonics (D 3.5 to 7)"""
    out = {}
    for u in LENGTHS:
        got = []
        for D in sorted({d for d, _ in S if 3.5 <= d <= 7}):
            ks = [k for k in solutions(D, low) if (D, k) in S]
            if len(ks) < 2:
                continue
            lengths = [CR.start(S[D, k])[1] for k in ks]
            if any(math.log1p(u * l) > P[D, k].back for k, l in zip(ks, lengths)):
                continue
            got.append((percent([in_l(D, k, u + (0.05 if MUT == "shift" and k == ks[-1] else 0)) for k in ks]), D))
        out[u] = (*max(got), len(got)) if got else (np.nan, np.nan, 0)
    return out


def length_miss():
    """largest relative difference between the table's l and the harmonics' l at D 7"""
    return max(abs(P[D, k].l / CR.start(S[D, k])[1] - 1) for D, k in S if D == 7 and (D, k) in P)


def one_rows():
    rows = {(q, low): spreads(low, q) for q in ("F", "anywhere", "rest") for low in (2, 3, 4)}
    rows.update({("in_l", low): spreads_in_l(low) for low in (2, 3, 4)})
    return rows


def show(rows):
    print("largest spread in percent over D 3.5 to 10 at time t (in_l: D 3.5 to 7, at t lengths of l); - where nothing reaches")
    print(f"{'':>16}" + "".join(f"{t:>7g}" for t in LENGTHS))
    for (q, low), row in rows.items():
        print(f"{q:>8} from {low:>2}" + "".join(f"{row[t][0]:7.1f}" if t in row and row[t][2] else f"{'-':>7}" for t in LENGTHS))


def bars(text, got, want, tol):
    got, want = np.asarray(got, float), np.asarray(want, float)
    miss = ~(np.abs(got - want) <= tol)
    shown = " ".join(f"{g:.3g}" + ("!" if m else "") for g, m in zip(got, miss))
    return verdict(not miss.any(), f"{text}: {shown} (quoted {' '.join(f'{w:g}' for w in want)}, bar {tol:g})")


def one():
    rows = one_rows()
    show(rows)
    near = lambda key: [rows[key][t][0] for t in TIMES[:5]]
    ok = bars("F from solution 2, t = 0.3 0.6 1 1.5 2", near(("F", 2)), QUOTED_F2, 0.1)
    ok &= bars("F from solution 3", near(("F", 3)), QUOTED_F3, 0.1)
    ok &= bars("F from solution 4", near(("F", 4)), QUOTED_F4, 0.1)
    ok &= bars("F anywhere in the rest from solution 4, t = 3", [rows["anywhere", 4][3.0][0]], [QUOTED_ANY3], 0.1)
    ok &= bars("F - fall from solution 4, D 3.5 to 5, t = 0.3 0.6 1 1.5", near(("rest", 4))[:4], QUOTED_REST4, 0.1)
    over = [max(spreads(4, "rest", w)[t][0] for w in WINDOWS) for t in TIMES[:4]]
    print("F - fall from solution 4, most over the four windows:", " ".join(f"{v:.1f}" for v in over))
    ok &= bars("the same over the four windows", over, QUOTED_REST4W, 0.1)
    for u in (3.0, 12.0):
        t = [math.log1p(u * CR.start(R)[1]) for (D, k), R in S.items() if 3.5 <= D <= 7 and k >= 3]
        print(f"{u:g} lengths of l are t = {min(t):.2f} to {max(t):.2f}")
    ok &= bars("F in units of l from solution 3, 0.3 1 3 12 lengths", [rows["in_l", 3][u][0] for u in (0.3, 1.0, 3.0, 12.0)], QUOTED_L3, 0.1)
    return ok


# statement 2

DIMS_SCALE = (3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0)
REFERENCES = (4.0, 5.0, 6.0)
RANGES = ((0.3, 2.0), (0.5, 2.0), (0.8, 2.0))
SCALES = ("none", "l", "w0 length", "w0 rate", "2(s-1)", "n/2", "growth")


def chosen(D):
    ks = solutions(D)
    return P[D, 5 if 5 in ks else ks[-1]]


def growth(D, F):
    n = D - 2
    return n / 2 + math.sqrt(max(0.0, n * (8 - n) * (F * F - 1))) / 2


def factor(name, p, q):
    """c in F_p(t) = F_q(c t) for the named scale"""
    s = lambda x: math.sqrt(x.D - 1)
    w = lambda x: 2 * math.atanh(1 / s(x))
    return {"none": lambda: 1.0, "l": lambda: q.l / p.l, "w0 length": lambda: w(q) / w(p), "w0 rate": lambda: w(p) / w(q),
            "2(s-1)": lambda: (s(p) - 1) / (s(q) - 1), "n/2": lambda: (p.D - 2) / (q.D - 2),
            "growth": lambda: growth(p.D, p.least) / growth(q.D, q.least)}[name]()


def apart(p, q, c, window):
    lo, hi = window
    top = min(hi, p.back, q.back / c)
    if top - lo < 0.5 or c * lo < T[0] or c * top > T[-1]:
        return np.nan
    t = np.linspace(lo, top, 60)
    reference = at(q.F, c * t) * (1.05 if MUT == "level" else 1)
    return 100 * np.max(np.abs(at(p.F, t) / reference - 1))


def best(p, q, window):
    grid = np.exp(np.linspace(math.log(0.2), math.log(6), 1500))
    misses = [apart(p, q, c, window) for c in grid]
    if np.isnan(misses).all():
        return np.nan, np.nan
    i = int(np.nanargmin(misses))
    return grid[i], misses[i]


def scale_rows():
    out = []
    for ref in REFERENCES:
        for window in RANGES:
            q = chosen(ref)
            for D in DIMS_SCALE:
                if D == ref:
                    continue
                p = chosen(D)
                c, miss = best(p, q, window)
                out.append((ref, window, D, c, miss, {n: apart(p, q, factor(n, p, q), window) for n in SCALES}))
    return out


def bend(D, k=5):
    """largest second difference in D of F at equal time, in percent: a jump or a corner at D shows here"""
    a, b, c = P[D - 1, k], P[D, k], P[D + 1, k]
    t = np.linspace(0.3, min(a.back, b.back, c.back), 40)
    return 100 * np.max(np.abs(at(b.F, t) - (at(a.F, t) + at(c.F, t)) / 2) / at(b.F, t))


def joined(rows, window, ref):
    """largest miss over D 4 to 8 of the free factor and of each named scale, nan where none has half a unit of t in common"""
    far = [r for r in rows if r[0] == ref and r[1] == window and 4 <= r[2] <= 8]
    worst = lambda values: max((v for v in values if v == v), default=np.nan)
    return [worst(r[4] for r in far)] + [worst(r[5][n] for r in far) for n in SCALES]


def scales():
    rows = scale_rows()
    for ref, window, D, c, miss, named in rows:
        if window == RANGES[0] and ref == 4:
            print(f"D {D:>4g} against {ref:g}: best factor {c:.3f} misses {miss:.1f} % | " +
                  " ".join(f"{n} {v:.0f}" if v == v else f"{n} -" for n, v in named.items()))
    print("largest miss in percent over D 4 to 8, for t from the first number to 2, against the reference D")
    print(f"{'from':>6}{'D':>3} {'free':>7} " + " ".join(f"{n:>9}" for n in SCALES))
    got = {}
    for window in RANGES:
        for ref in REFERENCES:
            got[window[0], ref] = joined(rows, window, ref)
            print(f"{window[0]:>6g}{ref:>3g} " + f"{got[window[0], ref][0]:7.1f} " + " ".join(f"{v:9.1f}" for v in got[window[0], ref][1:]))
    column = lambda lo, name: [got[lo, ref][0 if name == "free" else 1 + SCALES.index(name)] for ref in REFERENCES]
    ok = True
    for lo in (0.3, 0.5, 0.8):
        ok &= bars(f"from t = {lo:g}, free factor, against D 4 5 6", column(lo, "free"), QUOTED_FREE[lo], 0.1)
        ok &= bars(f"from t = {lo:g}, 2(s-1)", column(lo, "2(s-1)"), QUOTED_2S[lo], 0.1)
    ok &= bars("from t = 0.3 against D 4, each named scale, " + ", ".join(SCALES), got[0.3, 4.0][1:], QUOTED_NAMED, 0.1)
    factors = [r[3] for r in rows if r[0] == 4 and r[1] == RANGES[1] and r[2] in (5, 6, 7, 8)]
    ok &= bars("the factors against D 4 from t = 0.5 at D 5 6 7 8", factors, QUOTED_FACTORS, 0.01)
    peaks = [np.nanmax(chosen(D).F) for D in (3.5, 4.0, 5.0, 7.0, 8.0)]
    print("highest F on the way to the reversal, D 3.5 4 5 7 8:", " ".join(f"{v:.2f}" for v in peaks))
    ok &= bars("the same", peaks, QUOTED_PEAKS, 0.01)
    bends = [bend(D) for D in (9.0, 10.0, 11.0)]
    print("second difference in D, percent, at D 9 10 11:", " ".join(f"{b:.2f}" for b in bends))
    ok &= bars("the same", bends, QUOTED_BEND, 0.01)
    return ok


# statement 3

def longest(R, tol, start=0.3):
    """(length, from, rate) of the longest window of at least 0.4 in which ln R is within tol of a straight line"""
    out = (0.0, np.nan, np.nan)
    for i in np.where(T >= start - 1e-9)[0]:
        for j in range(i + 4, len(T)):
            part = R[i:j + 1]
            if not (part > 0).all():
                break
            slope, value = np.polyfit(T[i:j + 1], np.log(part), 1)
            if np.abs(slope * T[i:j + 1] + value - np.log(part)).max() <= tol and T[j] - T[i] > out[0] + 1e-9:
                out = (float(T[j] - T[i]), float(T[i]), float(-slope) * (1.1 if MUT == "rate" else 1))
    return out


def local(R, t, reach=0.2):
    """-d ln R / dt at t, from the values 0.2 on each side"""
    a, b = at(R, t - reach), at(R, t + reach)
    if not (a > 0 and b > 0):
        return np.nan
    return float(math.log(a / b) / (2 * reach)) * (1.1 if MUT == "rate" else 1)


def left_rows(points=None):
    points = points or P
    out = {}
    for (D, k), p in sorted(points.items()):
        for w in WINDOWS:
            if k >= 3 and line(p, w):
                R = rest(p, w)
                out[D, k, w] = {"long": longest(R, 0.1), "strict": longest(R, 0.05), "local": [local(R, t) for t in (0.5, 1.0, 1.5, 2.0)], "R": R}
    return out


def long_rests(rows, D, window=BASE):
    """rows of solutions from 4 at D with half period 6 or more, where t = 2 is still clear of the fitted window"""
    return [v for (d, k, w), v in rows.items() if d == D and w == window and k >= 4 and P[d, k].h >= LONG]


def at_rate(D, k, F, window=BASE):
    """local rate of the climb where the rate F is passed on the way up to the peak"""
    p = P[D, k]
    t = np.linspace(0.2, p.back, 2000)
    values = at(p.F, t)
    top = int(np.nanargmax(values))
    below = np.where(values[top:] <= F)[0]
    return local(rest(p, window), float(t[top + below[0]])) if values[top] > F and len(below) else np.nan


def left():
    rows = left_rows()
    print("D  solutions from 4: longest stretch with ln(climb) within 0.1 of a line, least and most over solutions and four windows")
    lengths = {}
    for D in sorted({D for D, _, _ in rows}):
        got = [v["long"][0] for (d, k, w), v in rows.items() if d == D and k >= 4]
        if got:
            rate = [v["long"][2] for (d, k, w), v in rows.items() if d == D and k >= 4 and v["long"][0] >= 2]
            strict = [v["strict"][0] for (d, k, w), v in rows.items() if d == D and k >= 4]
            lengths[D] = (min(got), max(got), min(strict), max(strict), min(rate, default=np.nan), max(rate, default=np.nan))
    for D in (3.25, 3.4, 3.5, 4.0, 4.1, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 16.0):
        a = lengths[D]
        print(f"{D:>6g}  {a[0]:.1f} to {a[1]:.1f}, within 0.05: {a[2]:.1f} to {a[3]:.1f}"
              + (f", rate of those of 2 or more {a[4]:.2f} to {a[5]:.2f}" if a[4] == a[4] else ""))
    low = [v for D, v in lengths.items() if D <= 4.05]
    ok = bars("D up to 4.05: shortest stretch; lowest and highest rate of those of 2 or more",
              [min(v[0] for v in low), np.nanmin([v[4] for v in low]), np.nanmax([v[5] for v in low])], QUOTED_TWO, 0.01)
    mid = [v for D, v in lengths.items() if 4.1 <= D <= 7]
    ok &= bars("D 4.1 to 7: shortest and longest", [min(v[0] for v in mid), max(v[1] for v in mid)], QUOTED_MIDLEN, 0.05)
    ok &= bars("D 8 and above: longest", [max(v[1] for D, v in lengths.items() if D >= 8)], [QUOTED_SHORT], 0.05)

    print(f"local rate -d ln(climb)/dt at t = 0.5, 1, 1.5, 2 (line 0.15 to 0.6, rests of h >= {LONG:g})  |  2(s-1), n/2, growth at the least rate")
    table = {D: np.array([v["local"] for v in long_rests(rows, D)]) for D in DIMS_RATE}
    for D, got in table.items():
        print(f"{D:>6g}  " + " ".join(f"{np.median(got[:, i]):.2f}" for i in range(4))
              + f"  |  {2 * (math.sqrt(D - 1) - 1):.2f} {(D - 2) / 2:.2f} {growth(D, chosen(D).least):.2f}   ({len(got)} rests)")
    for i, t in enumerate((0.5, 1.0, 1.5, 2.0)):
        all_ = np.concatenate([got[:, i] for got in table.values()])
        ok &= bars(f"rate at t = {t:g}, D 3.4 to 6, least and most", [np.nanmin(all_), np.nanmax(all_)], QUOTED_RATE[t], 0.01)
    ok &= bars("at t = 1: largest difference between solutions at one D", [max(np.ptp(g[:, 1]) for g in table.values())], [QUOTED_WITHIN], 0.01)
    moved = [np.ptp([long_rests(rows, D, w)[i]["local"][j] for w in WINDOWS]) for j in (1,) for D in DIMS_RATE
             for i in range(len(table[D]))]
    ok &= bars("at t = 1: largest change between the four windows", [max(moved)], [QUOTED_MOVED], 0.01)
    for F, dims in ((2.0, (3.4, 3.5, 4.0, 4.5, 5.0)),):
        got = [at_rate(D, k, F) for D in dims for k in solutions(D, 4) if P[D, k].h >= LONG]
        print(f"rate where F = {F:g}, D 3.4 to 5: " + " ".join(f"{v:.2f}" for v in got))
        ok &= bars(f"rate at F = {F:g}, least and most", [min(got), max(got)], QUOTED_ATF, 0.01)
    return ok


LONG = 6.0
DIMS_RATE = (3.4, 3.5, 4.0, 4.5, 5.0, 6.0)


# statement 4

def predicted(p, donor, window=BASE):
    """time and value of the least of p's own fall plus the donor's climb"""
    R = rest(donor, window)
    m = ~np.isnan(R)
    t = np.linspace(0.2, min(0.85 * p.h, T[m][-1]), 3000)
    F = fall(p, t, window, slope=1.2 if MUT == "slope" else 1.0) + PchipInterpolator(T[m], R[m])(t)
    i = int(np.argmin(F))
    return float(t[i]), float(F[i])


def begin_rows(window=BASE, points=None, dims=None):
    points = points or P
    out = []
    for D in dims or sorted({D for D, _ in points}):
        ks = [k for k in solutions(D, 3, points) if line(points[D, k], window)]
        if len(ks) < 3:
            continue
        donor = points[D, ks[-1]]
        for k in ks[:-1]:
            p = points[D, k]
            t, F = predicted(p, donor, window)
            out.append({"D": D, "k": k, "t": t, "F": F, "measured_t": p.back, "measured_F": p.least,
                        "time_rule": donor.back, "share_rule": (1 - donor.share) * p.h})
    return out


def sizes(D, window=BASE):
    """spread in percent over solutions from 3 of the least rate's time, share and F - fall"""
    ks = [k for k in solutions(D) if line(P[D, k], window)]
    if len(ks) < 3:
        return None
    pts = [P[D, k] for k in ks]
    return percent([p.back for p in pts]), percent([1 - p.share for p in pts]), percent([float(p.least - fall(p, p.back, window)) for p in pts])


def misses(rows, D, low=4, key="t"):
    got = [abs(r[key] - r["measured_" + key[-1]]) if key in ("t", "F") else abs(r[key] - r["measured_t"])
           for r in rows if r["D"] in D and r["k"] >= low]
    return max(got)


def begin():
    print("D  spread over solutions from 3 at the least rate: time back, share back, F - fall")
    low_d, high_d = [], []
    for D in sorted({D for D, _ in P}):
        got = sizes(D)
        if got:
            print(f"{D:>6g}  {got[0]:5.0f} % {got[1]:5.0f} % {got[2]:6.0f} %")
            (low_d if D <= 7 else high_d).append(got)
    ok = bars("least and most of each spread, D up to 7: time", [min(g[0] for g in low_d), max(g[0] for g in low_d)], QUOTED_TIME, 1)
    ok &= bars("share", [min(g[1] for g in low_d), max(g[1] for g in low_d)], QUOTED_SHARE, 1)
    ok &= bars("share at D 8 to 16, most", [max(g[1] for g in high_d)], [QUOTED_HIGH_SHARE], 1)
    size = [max(abs(sizes(D, w)[2]) for D in sorted({D for D, _ in P}) if D <= 7 and sizes(D, w)) for w in WINDOWS]
    print("F - fall at the least rate, largest spread up to D 7, by window of the line:", " ".join(f"{v:.0f} %" for v in size))
    ok &= bars("the same, least of the four", [min(size)], [QUOTED_SIZE], 1)
    rows = begin_rows()
    for r in rows:
        if r["D"] in DIMS_RATE + (7.0,):
            print(f"D {r['D']:>4g} solution {r['k']}: least rate predicted {r['F']:.3f} at {r['t']:.2f}, measured {r['measured_F']:.3f} at "
                  f"{r['measured_t']:.2f} (same time as the donor {r['time_rule']:.2f}, same share {r['share_rule']:.2f})")
    for name, dims, quoted in (("D 3.4 to 5", DIMS_RATE[:5], QUOTED_LOW), ("D 6 and 7", (6.0, 7.0), QUOTED_MID)):
        got = [misses(rows, dims, key=k) for k in ("t", "F", "time_rule", "share_rule")]
        ok &= bars(f"solutions from 4, {name}: largest miss of time, of F, of the fixed time, of the fixed share", got, quoted, 0.01)
    three = [misses(rows, DIMS_RATE[:5], 3, k) for k in ("t", "F")]
    ok &= bars("with solution 3, D 3.4 to 5: time, F", three, QUOTED_THREE, 0.01)
    over = [[misses(begin_rows(w), DIMS_RATE[:5], key=k) for w in WINDOWS] for k in ("t", "F")]
    ok &= bars("D 3.4 to 5 over the four windows, most: time, F", [max(over[0]), max(over[1])], QUOTED_WINDOWS, 0.01)
    return ok


# planted

def made(bent=0.0):
    """four rests with the fall coth(0.5 + 0.9 x) and one climb 2.5 e^(-1.6 t), bent by a factor e^(-bent t^2)"""
    out = {}
    for k, h in zip((3, 4, 5, 6), (5.6, 7.5, 9.4, 11.2)):
        course = lambda x: 1 / np.tanh(0.5 + 0.9 * x)
        climb = lambda t: 2.5 * np.exp(-1.6 * t - bent * t * t)
        rates = course(SHARES) + climb((1 - SHARES) * h)
        t = np.linspace(0.3, 0.9 * h, 200001)
        F = course(1 - t / h) + climb(t)
        i = int(np.argmin(F))
        out[4.0, k] = Point(4.0, k, h, np.where(T < h, course(1 - T / h) + climb(T), np.nan), rates, F[i], 1 - t[i] / h)
    return out


def planted():
    points = made(0.15 if MUT == "bent" else 0.0)
    exact = []
    for (D, k), p in points.items():
        R = p.F - 1 / np.tanh(0.5 + 0.9 * (1 - T / p.h))
        exact.append(longest(np.where((T < p.h) & (T <= 4), R, np.nan), 0.1))
    ok = verdict(min(g[0] for g in exact) >= 3 and max(abs(g[2] - 1.6) for g in exact) < 0.001,
                 "planted rate 1.6, the fall given: lengths " + " ".join(f"{g[0]:.1f}" for g in exact)
                 + ", rates " + " ".join(f"{g[2]:.3f}" for g in exact))
    rows = left_rows(points)
    got = [v["long"] for (D, k, w), v in rows.items() if w == BASE and k >= 4]
    ok &= verdict(min(g[0] for g in got) >= 2 and all(1.6 < g[2] < 1.72 for g in got),
                  "planted rate 1.6, the fall fitted (the climb leaks into its window, the rate reads high): lengths "
                  + " ".join(f"{g[0]:.1f}" for g in got) + ", rates " + " ".join(f"{g[2]:.3f}" for g in got))
    found = begin_rows(points=points, dims=(4.0,))
    worst = [max(abs(r[k] - r["measured_" + k]) for r in found if r["k"] >= 4) for k in ("t", "F")]
    ok &= verdict(worst[0] < 0.01 and worst[1] < 0.012, f"planted least rate: time within {worst[0]:.3f}, F within {worst[1]:.4f}")
    return ok


# table and picture

HEADER = ("statement", "quantity", "D", "solution", "x", "value")
PICTURED = ((3.4, 5), (4.0, 6), (5.0, 7), (6.0, 7), (7.0, 7))


def table():
    out = []
    add = lambda *r: out.append([f"{v:.6g}" if isinstance(v, float) else v for v in r])
    for (q, low), row in one_rows().items():
        for t, (v, D, n) in row.items():
            if n:
                add(1, f"spread_{q}_from_{low}", float(D), "", float(t), float(v))
    for k in (2, 3, 4, 5, 6):
        for t, v, w in zip(T, P[4.0, k].F, rest(P[4.0, k])):
            if t <= 3:
                add(1, "F", 4.0, k, float(t), float(v))
                if w > 0:
                    add(1, "rest", 4.0, k, float(t), float(w))
    for D in (4.0, 5.0, 6.0, 7.0, 8.0):
        p = chosen(D)
        for t, v in zip(T, p.F):
            if t <= min(3.5, p.back):
                add(2, "F_of_k5", D, p.k, float(t), float(v))
    for ref, window, D, c, miss, named in scale_rows():
        x = f"{window[0]:g}-{window[1]:g}"
        if c == c:
            add(2, f"best_factor_against_{ref:g}", D, "", x, float(c))
            add(2, f"best_miss_against_{ref:g}", D, "", x, float(miss))
        for n, v in named.items():
            if v == v:
                add(2, f"miss_{n}_against_{ref:g}", D, "", x, float(v))
    for (D, k, w), v in left_rows().items():
        x = f"{w[0]:g}-{w[1]:g}"
        add(3, "length", D, k, x, v["long"][0])
        if v["long"][0]:
            add(3, "rate_of_longest", D, k, x, v["long"][2])
        for t, r in zip((0.5, 1.0, 1.5, 2.0), v["local"]):
            if r == r:
                add(3, f"rate_at_{t:g}", D, k, x, float(r))
    for D, k in PICTURED:
        R = rest(P[D, k])
        for t in T[(T >= 0.3) & (T <= 2.5)]:
            if at(R, t) > 0.01:
                add(3, "rest", D, k, float(t), float(at(R, t)))
            r = local(R, t)
            if r == r and at(R, t + 0.2) > 0.03:
                add(3, "local_rate", D, k, float(t), r)
    for r in begin_rows():
        for q in ("t", "F", "measured_t", "measured_F", "time_rule", "share_rule"):
            add(4, q, r["D"], r["k"], "", float(r[q]))
    return out


def write():
    rows = table()
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        w.writerows(rows)
    print(f"{len(rows)} rows in {os.path.basename(OUT)}")


def picture(rows):
    dcol = {3.4: G.SERIES[4], 4.0: G.SERIES[0], 5.0: G.SERIES[1], 6.0: G.SERIES[2], 7.0: G.SERIES[3]}
    kcol = {2: G.SERIES[-1], 3: G.SERIES[3], 4: G.SERIES[2], 5: G.SERIES[1], 6: G.SERIES[0]}
    svg = G.Svg(860)
    top = G.caption(svg, 16, 26, "The climb of the center's rate before a reversal is one curve at one D, and across D only away from its peak",
                    "t = time in ln T left before the next reversal (read right to left for the course in time). "
                    "Climb: F less the straight fall of arcoth F.") + 6

    def sel(st, q, D=None, k=None):
        got = [r for r in rows if r["statement"] == str(st) and r["quantity"] == q and (D is None or float(r["D"]) == D)
               and (k is None or r["solution"] == str(k))]
        return np.array([float(r["x"]) if r["x"] else np.nan for r in got]), np.array([float(r["value"]) for r in got])

    def panel(x, y, xr, yr, xn, yn, title, items):
        svg.text(x - 50, y + 4, title, size=11, fill=G.INK)
        G.legend(svg, x + 330, y + 22, items)
        return CD.frame(svg, x, y + 34, 330, 180, xr, yr, xn, yn)

    def dot(X, Y, x, y, c, r=2.6):
        for a, b in zip(x, y):
            if X.lo <= a <= X.hi and Y.lo <= b <= Y.hi:
                svg.add(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="{r}" fill="{c}" fill-opacity="0.85"/>')

    scaled = {4.0: G.SERIES[0], 5.0: G.SERIES[1], 6.0: G.SERIES[2], 7.0: G.SERIES[3], 8.0: G.SERIES[4]}
    ks = [(f"sol. {k}", kcol[k]) for k in (2, 3, 4, 5, 6)]
    Ds = [(f"D {D:g}", c) for D, c in dcol.items()]
    X, Y = panel(66, top, (0, 3), (1, 3.5), "t", "F", "1. D 4: F itself, one color per solution", ks)
    for k in (2, 3, 4, 5, 6):
        CD.curve(svg, X, Y, *sel(1, "F", 4.0, k), kcol[k], 1.6)
    X, Y = panel(490, top, (0, 3), (-4, 1), "t", "ln of the climb", "2. D 4: the climb alone, solutions 4 to 6 on one another", ks)
    for k in (2, 3, 4, 5, 6):
        x, v = sel(1, "rest", 4.0, k)
        CD.curve(svg, X, Y, x, np.log(v), kcol[k], 1.6)

    y0 = top + 290
    X, Y = panel(66, y0, (0, 3.5), (1, 3), "t times (s - 1)/(s(4) - 1)", "F", "3. D 4 to 8: one curve after the scale 2(s - 1), except near the peak",
                 [(f"D {D:g}", c) for D, c in scaled.items()])
    for D, c in scaled.items():
        x, v = sel(2, "F_of_k5", D)
        CD.curve(svg, X, Y, x * (math.sqrt(D - 1) - 1) / (math.sqrt(3) - 1), v, c, 1.6)
    X, Y = panel(490, y0, (0, 2.5), (0, 3), "t", "-d ln(climb)/dt", "4. the climb's local rate: 1.6 to 1.8 at t = 1", Ds)
    for D, k in PICTURED:
        CD.curve(svg, X, Y, *sel(3, "local_rate", D, k), dcol[D], 1.6)
    svg.line(X(1), Y(Y.lo), X(1), Y(Y.hi), G.GRID, 1)

    y1 = y0 + 290
    items = [("own fall + longer rest's climb", G.SERIES[0]), ("same time", G.SERIES[2]), ("same share", G.SERIES[3])]
    X, Y = panel(66, y1, (1, 3), (1, 3), "measured time of the least rate", "predicted", "5. where the climb begins: three rules (D 3.4 to 7)", items)
    CD.curve(svg, X, Y, np.array([1.0, 3.0]), np.array([1.0, 3.0]), G.GRID, 1)
    keys = [(r["D"], r["solution"]) for r in rows if r["statement"] == "4" and r["quantity"] == "t" and float(r["D"]) <= 7]
    for D, k in keys:
        value = lambda q: sel(4, q, float(D), k)[1][0]
        for q, c in (("time_rule", G.SERIES[2]), ("share_rule", G.SERIES[3]), ("t", G.SERIES[0])):
            dot(X, Y, [value("measured_t")], [value(q)], c, 3)
    X, Y = panel(490, y1, (1.25, 1.6), (1.25, 1.6), "measured least rate", "predicted", "6. and the least rate itself", items[:1])
    CD.curve(svg, X, Y, np.array([1.25, 1.6]), np.array([1.25, 1.6]), G.GRID, 1)
    for D, k in keys:
        dot(X, Y, sel(4, "measured_F", float(D), k)[1], sel(4, "F", float(D), k)[1], G.SERIES[0], 3)
    return svg.finish(G.footnote(svg, ["center_course_table.csv and the harmonics tables; notes/CENTER_ARRIVAL.md; drawn from center_arrival.csv"],
                                 None, [], y1 + 262))


def plot():
    text = picture(list(csv.DictReader(open(OUT))))
    if "--check" in sys.argv:
        return verdict(open(SVG, encoding="utf-8").read() == text, "center_arrival.svg is that of center_arrival.csv")
    open(SVG, "w", encoding="utf-8").write(text)


def main_check():
    ok = True
    for f in (one, scales, left, begin, planted):
        ok &= f()
    return ok


QUOTED_F2 = (13.1, 5.3, 8.1, 14.7, 11.4)
QUOTED_F3 = (7.4, 3.0, 4.8, 7.9, 11.4)
QUOTED_F4 = (3.9, 1.7, 2.9, 4.3, 5.9)
QUOTED_ANY3 = 32.8
QUOTED_REST4 = (4.9, 3.1, 4.7, 10.6)
QUOTED_REST4W = (8.3, 7.6, 13.5, 32.2)
QUOTED_L3 = (0.5, 1.3, 2.3, 7.6)
QUOTED_FREE = {0.3: (10.9, 34.1, 59.8), 0.5: (3.1, 6.4, 24.7), 0.8: (2.3, 2.0, 3.2)}
QUOTED_2S = {0.3: (21.2, 36.7, 81.6), 0.5: (4.8, 7.7, 24.8), 0.8: (4.8, 4.6, 4.5)}
QUOTED_NAMED = (47.7, 52.7, 33.2, 52.9, 21.2, 11.5, 31.7)
QUOTED_FACTORS = (1.29, 1.61, 1.90, 2.19)
QUOTED_PEAKS = (5.99, 3.46, 2.31, 1.87, 1.71)
QUOTED_BEND = (0.68, 0.43, 0.29)
QUOTED_TWO = (1.9, 0.81, 1.71)
QUOTED_MIDLEN = (0.6, 3.3)
QUOTED_SHORT = 1.6
QUOTED_RATE = {0.5: (1.31, 2.53), 1.0: (1.61, 1.81), 1.5: (1.32, 1.84), 2.0: (1.18, 2.30)}
QUOTED_WITHIN, QUOTED_MOVED = 0.08, 0.36
QUOTED_ATF = (1.74, 1.93)
QUOTED_TIME, QUOTED_SHARE = (15, 43), (13, 53)
QUOTED_SIZE, QUOTED_HIGH_SHARE = 112, 12
QUOTED_LOW = (0.04, 0.01, 0.43, 0.58)
QUOTED_MID = (0.05, 0.08, 0.51, 0.44)
QUOTED_THREE = (0.07, 0.05)
QUOTED_WINDOWS = (0.04, 0.05)

if __name__ == "__main__":
    todo = {"one": one, "scales": scales, "left": left, "begin": begin, "planted": planted, "check": main_check,
            "write": write, "plot": plot}.get(ARGS[0] if ARGS else "")
    good = todo() if todo else sys.exit(__doc__)
    sys.exit(good is not None and not good)
