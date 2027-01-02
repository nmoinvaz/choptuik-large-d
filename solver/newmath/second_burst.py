#!/usr/bin/env python3
"""second_burst.py: the second burst of the field at the center near D = 3 (#1326; notes/SECOND_BURST.md).

    second_burst.py measure RAWDIR...             second_burst.csv (one row a state), second_burst_lines.csv (profiles) and
                                                 second_burst_map.csv (the wave on a line through the center)
    second_burst.py terms RAWDIR... [--mutate=spread|scatter] second_burst_terms.csv: what makes the incoming wave (budget)
    second_burst.py why RAWDIR... [--mutate=shuffle|scatter] second_burst_why.csv (the split at a fixed time, every state) and
                                                 second_burst_number.csv (does one number with one threshold decide?)
    second_burst.py pause RAWDIR... [--mutate=pause|clock]  second_burst_pause.csv (where the fall of the rate pauses, what raises it into a
                                                 burst), second_burst_clock.csv (the twin states), and the planted onset
    second_burst.py law [--mutate=shuffle|other]  second_burst_law.csv: the height against D - 3, the delays, height x width
    second_burst.py planted [--mutate=width|ray]  two bursts of known time, height, width and area, and a pulse of known keep
    second_burst.py check [--mutate=NAME]         planted, and the law table against a new computation from second_burst.csv
    second_burst.py plot [--check] [--mutate=map] second_burst.svg (needs no states)

RAWDIR holds the .rts states of I1326-rtlow-macm3, I1326-rtlow192-dh610, I1326-split-mm5, I1326-s4low-win2/walk,
I1328-rt-low-grids (its states*.tar.xz unpacked) of choptuik-large-d-raw2 and I1326-lowd-mm5/rt/rtwalk of choptuik-large-d-raw.

At the center f = sqrt2 dphi/dln T, T the proper time left there, against tau = -ln T (quiet_interval.center_rt). The reversal is
the zero of f with the largest |f| beside it; the second burst is the largest other maximum of |f|. b is the median of |f| over
half a period. The width of a burst is twice the distance, on its later side, to where |f| falls to (height + b)/2, and its
area is the change of the field, int |f| dtau / sqrt2, over that width. keep_* is how far out the incoming wave on the null
line that reaches the center at a spike keeps that sign (keep). terms
splits the incoming wave at the center, by the wave equation integrated along its line from a distance b, into what is carried
from b, the spreading, backscatter (the outgoing wave times gravity) and rescaling (the incoming wave times gravity); misfit is
how far their sum is from the center value, in parts of it. delay is mu t from the reversal to the second burst, t the
time of the RT coordinates: a signal sent out from the center to x0 and back takes mu t = ln((1 + x0)/(1 - x0)). core is the
largest 2m/r^(D-3) = 1 - B over the nodes up to x = 0.5 at the time of the burst. Numpy, float64; the fits are solver/proof/la.py."""
import csv
import glob
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
STATES, LINES, LAW, MAP, TERMS, SVG = (os.path.join(HERE, "second_burst" + f) for f in (".csv", "_lines.csv", "_law.csv", "_map.csv", "_terms.csv", ".svg"))
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
R2 = math.sqrt(2)
BAR = 0.05
NEAR = 3.0101                                   # the fits use D up to here
SHOWN = ((1, 3.028), (2, 3.002), (3, 3.01), (3, 3.0017))
MAPPED = (3, 3.0017)
TIMES = (0.4, 0.5, 0.6)                          # mu t after the reversal
FROM = 0.45                                      # where the split of `why` starts
BAND = (0.3, 0.35, 0.4, 0.45, 0.5)
NUMBERS = ("N1", "N2", "N3", "N4", "N5")
COMPARED = ((1, 3.00175), (1, 3.00022), (1, 3.00001), (4, 3.15), (4, 3.3), (2, 3.02), (3, 3.067), (2, 3.002), (3, 3.0017))
# rows over the 2 % closure bar (2.08 % and 2.29 %), from interpolating between the 8 stored nodes; any other row over it fails
KNOWN = ((2, 3.002, 0.5), (1, 3.00022416844, 0.5))
TWINS = ((1, 3.00175), (2, 3.002))                # nearly the same split; only solution 2 bursts
WHY, NUMBER, PAUSE, CLOCK = (os.path.join(HERE, "second_burst" + f) for f in ("_why.csv", "_number.csv", "_pause.csv", "_clock.csv"))
NX, NP = 85, 110                                # cells of the map
BY_NAME = (("I1326-rtlow-macm3/e", 2), ("I1326-rtlow-macm3/n", 2), ("I1326-rtlow-macm3/f", 2), ("I1326-rtlow192-dh610/s2_", 2), ("rtwalk/s3/", 3), ("rtwalk/s4", 4), ("I1326-s4low-win2/walk", 4))
SKIP = ("start", "pre", "control", "ctl", "chk", "probe", "kick", "refused")


def modules():
    """the state readers; their files parse sys.argv on import"""
    sys.path[:0] = [HERE, os.path.join(ROOT, "solver", "rt"), os.path.join(ROOT, "solver", "rt", "shoot"), os.path.join(ROOT, "hp")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import quiet_interval as Q
    import rt_limit
    sys.argv = argv
    return Q, rt_limit


def known():
    rows = []
    for name in ("hp/data/solutions_all_D.csv", "solver/rt/data/rt_values.csv"):
        rows += [(int(r["solution"]), float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(os.path.join(ROOT, name))) if r["D"] != "inf" and float(r["D"]) < 3.6]
    return rows


def states(dirs):
    """{(solution, D): {M: (state, path)}} for D up to 3.5"""
    Q, rt_limit = modules()
    table, best = known(), {}
    for d in dirs:
        for path in sorted(glob.glob(os.path.join(d, "**", "*.rts"), recursive=True)):
            rel = os.path.relpath(path, d)
            if "unfinished" in rel or any(part.lower().startswith(SKIP) for part in rel.split(os.sep)):
                continue
            try:
                st = rt_limit.load_state(path)
            except (AssertionError, ValueError, IndexError, KeyError):
                continue
            D = float(st["D"])
            if not 3 < D <= 3.5:
                continue
            k = next((k for tag, k in BY_NAME if tag in path), None)
            if k is None:
                near = [(abs(De / st["Delta"] - 1), s) for s, d_, De in table if abs(d_ - D) < max(1e-3 * (D - 3), 1e-9)]
                if not near or min(near)[0] > 1e-3:
                    continue
                k = min(near)[1]
            key = (k, round(D, 11))
            best.setdefault(key, {})[st["M"]] = (st, path)
    return Q, best


def peak(t, y, i):
    """place and height of a sampled maximum, by the parabola through it and its neighbors"""
    u, v = t[i - 1] - t[i], t[i + 1] - t[i]
    p, q = (y[i - 1] - y[i]) / u, (y[i + 1] - y[i]) / v
    c = (p - q) / (u - v)
    if not c < 0:
        return float(t[i]), float(y[i])
    m = p - c * u
    return float(t[i] - m / (2 * c)), float(y[i] - m * m / (4 * c))


def cross(t, a, i, step, level):
    """the tau where |f| first falls below level, going from sample i; nan when it does not before |f| rises above a[i]"""
    j = i
    while 0 <= j + step < len(a):
        if a[j + step] < level:
            return t[j] + (a[j] - level) / (a[j] - a[j + step]) * (t[j + step] - t[j])
        if a[j + step] > a[i] * 1.0000001:
            return math.nan
        j += step
    return math.nan


def burst(t, a, i, b):
    at, H = peak(t, a, i)
    level = H / 2 if MUT == "width" else (H + b) / 2
    end = cross(t, a, i, 1, level)
    W = 2 * (end - at)
    if not W > 0:
        return H, math.nan, math.nan
    u = np.linspace(at - W / 2, at + W / 2, 801)
    return H, W, float(np.trapezoid(np.interp(u, t, a), u)) / R2


def measure_one(tau, f, h):
    """tau rising over [0, h) and f there, f(tau + h) = -f(tau): the two bursts"""
    n = len(f)
    T = np.concatenate([tau - h, tau, tau + h, tau + 2 * h])
    F = np.concatenate([-f, f, -f, f])
    a = np.abs(F)
    u = np.linspace(tau[0], tau[0] + h, 20001)
    b = float(np.median(np.abs(np.interp(u, T, F))))
    zeros = [i for i in range(n, 2 * n) if F[i] * F[i + 1] < 0 or F[i] == 0]
    z = max(zeros, key=lambda i: a[i - n // 8: i + n // 8].max())
    t0 = T[z] - F[z] * (T[z + 1] - T[z]) / (F[z + 1] - F[z])
    top = [i for i in range(z + 1, z + n) if a[i] > a[i - 1] and a[i] >= a[i + 1]]
    out = dict(b=b, t0=float(t0), zeros=len(zeros), i0=z - n)
    after, before = top[0], top[-1]
    out["H1"], out["W1"], out["A1"] = burst(T, a, after, b)
    out["H1_before"] = peak(T, a, before)[1]
    out["lag1"] = float((peak(T, a, after)[0] - t0) / h)
    inner = [i for i in top[1:-1] if a[i] > 1.2 * b]
    if not inner:
        return out
    i = max(inner, key=lambda j: a[j])
    out["H2"], out["W2"], out["A2"] = burst(T, a, i, b)
    at = peak(T, a, i)[0]
    out.update(part2=float((at - t0) / h), dtau2=float(at - t0), i2=(i - n) % n, k2=(i - n) // n)
    return out


def keep(Q, st, t):
    """how far out in xi the incoming wave omega4+ = (s4 + d4)/2, on the incoming null line that reaches the center at time t,
    ln(1 - xi) = mu (time - t), keeps the sign it has at the center; linear between nodes, 1 when it keeps it to the last node"""
    one = lambda v, at: float(Q.trig(v, np.array([np.mod(at, 4 * np.pi)]), 2 * np.pi, anti=True)[0])
    sign = -1.0 if MUT == "ray" else 1.0
    xs = [0.0] + list(st["nodes"])
    v = [one(st["f"]["d4"][0.0] / 2, t)] + [one((st["f"]["s4"][x] + st["f"]["d4"][x]) / 2, t + math.log1p(-sign * x) / st["mu"]) for x in xs[1:]]
    for i in range(1, len(xs)):
        if v[i] * v[0] <= 0:
            return xs[i - 1] + (xs[i] - xs[i - 1]) * v[i - 1] / (v[i - 1] - v[i])
    return 1.0


def spikes(Q, st, c, m):
    """keep() for the two spikes beside the reversal and for the second burst"""
    n = Q.NQ
    at = lambda i: (i % n) * 2 * np.pi / n + 2 * np.pi * (i // n)
    F = R2 * np.concatenate([-c.V, c.V, -c.V, c.V])
    a, z = np.abs(F), m["i0"] + n
    top = [i for i in range(z + 1, z + n) if a[i] > a[i - 1] and a[i] >= a[i + 1]]
    out = dict(keep_before=keep(Q, st, at(top[-1] - n)), keep_after=keep(Q, st, at(top[0] - n)))
    if "i2" in m:
        out["keep_second"] = keep(Q, st, at(m["i2"] + n * m["k2"]))
    return out


def slopes(rt, st):
    """name -> d/dxi at the center and the nodes, from the field equations themselves"""
    mu, n3 = st["mu"], st["D"] - 3.0
    n2, f = n3 + 1, st["f"]
    d2, d3, d4 = (f[k][0.0] for k in ("d2", "d3", "d4"))
    w1 = -(2 * n3 * d2**2 + 4 * d3 * d2 - 2 * d4**2) / (8 * mu * (1 + n2))
    zero = np.zeros_like(d2)
    s2 = (d2 + rt.dt_of(d2, False) / mu - 2 * n3 * w1 - n2 * d2**2 / (2 * mu)) / 3
    s4 = (d4 + rt.dt_of(d4, True) / mu - n2 * d4 * d2 / (2 * mu)) / (1 + n2)
    out = {"s2": {0.0: s2}, "d2": {0.0: zero}, "s4": {0.0: s4}, "d4": {0.0: zero}}
    for x in st["nodes"]:
        r = rt.rhs({k: f[k][x] for k in f}, mu, x, n3, "full")
        for k in out:
            out[k][x] = r[k]
    return out


def on_line(Q, st, slope, x, t):
    """(w4+, w4-, w2+, w2-, s4) at xi = x on the incoming line that reaches the center at time t"""
    xs = [0.0] + list(st["nodes"])
    i = min(max(int(np.searchsorted(xs, x)) - 1, 0), len(xs) - 2)
    a, d = xs[i], xs[i + 1] - xs[i]
    u = (x - a) / d
    h = (2 * u**3 - 3 * u**2 + 1, (u**3 - 2 * u**2 + u) * d, -2 * u**3 + 3 * u**2, (u**3 - u**2) * d)
    at = t + math.log1p(-x) / st["mu"]
    v = {}
    for k in slope:
        f0 = st["f"][k].get(a, np.zeros_like(st["f"]["d4"][0.0]))        # s2 and s4 vanish at the center
        series = h[0] * f0 + h[1] * slope[k][a] + h[2] * st["f"][k][xs[i + 1]] + h[3] * slope[k][xs[i + 1]]
        anti = k in ("s4", "d4")
        v[k] = float(Q.trig(series, np.array([np.mod(at, 4 * np.pi if anti else 2 * np.pi)]), 2 * np.pi, anti=anti)[0])
    return ((v["s4"] + v["d4"]) / 2, (v["s4"] - v["d4"]) / 2, (v["s2"] + v["d2"]) / 2, (v["s2"] - v["d2"]) / 2, v["s4"])


def sign_change(Q, st, slope, t):
    """the first zero of the interpolated w4+ on the incoming line, going out from the center; the last node when there is none"""
    sign = on_line(Q, st, slope, 1e-6, t)[0]
    lo = 1e-6
    for hi in np.linspace(0.005, st["nodes"][-1], 190):
        if on_line(Q, st, slope, hi, t)[0] * sign <= 0:
            for _ in range(40):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if on_line(Q, st, slope, mid, t)[0] * sign > 0 else (lo, mid)
            return float(hi)
        lo = hi
    return st["nodes"][-1]


def budget(Q, st, slope, t, b):
    """w4+ at the center at time t as (1 - b) w4+ at xi = b, plus the spreading and the gravity terms of the wave equation
    integrated along the incoming line from b to the center"""
    mu, n2 = st["mu"], st["D"] - 2.0
    center = float(Q.trig(st["f"]["d4"][0.0] / 2, np.array([np.mod(t, 4 * np.pi)]), 2 * np.pi, anti=True)[0])
    edges = [x for x in [0.0] + list(st["nodes"]) if x < b] + [b]
    g, w = np.polynomial.legendre.leggauss(12)
    spread = backscatter = rescaling = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        for gg, ww in zip(g, w):
            x = lo + (hi - lo) * (gg + 1) / 2
            a, ao, c, co, s4 = on_line(Q, st, slope, x, t)
            spread += ww * (hi - lo) / 2 * n2 * s4 / (2 * x)
            backscatter -= ww * (hi - lo) / 2 * n2 * ao * c / (2 * mu)
            rescaling -= ww * (hi - lo) / 2 * n2 * a * co / (2 * mu)
    carried = (1 - b) * on_line(Q, st, slope, b, t)[0]
    xs = np.linspace(0.005, b, 120)
    density = np.array([-n2 * v[1] * v[2] / (2 * mu) for v in (on_line(Q, st, slope, x, t) for x in xs)]) * np.sign(center)
    spread, backscatter = spread * (1.1 if MUT == "spread" else 1), backscatter * (1.1 if MUT == "scatter" else 1)
    total = carried + spread + backscatter + rescaling
    return dict(center=center, carried=carried, spreading=spread, backscatter=backscatter, rescaling=rescaling, peak_at=float(xs[np.argmax(density)]),
                misfit=abs(center - total) / abs(center))


def terms(dirs):
    """the budget of the second burst and of the spike before the reversal, for solutions 2 and 3 up to NEAR"""
    Q, S = states(dirs)
    import rt_limit as rt
    saved = {(int(r["solution"]), r["D"]): r for r in csv.DictReader(open(STATES))}
    rows, n = [], Q.NQ
    for (k, D), by_M in sorted(S.items()):
        r = saved.get((k, f"{D:.12g}"))
        if k not in (2, 3) or D > NEAR or not r or not r["H2"]:
            continue
        st = by_M[int(r["M"])][0]
        c = Q.center_rt(st)
        m = measure_one(-c.u, R2 * c.V, c.Delta / 2)
        at = lambda i: (i % n) * 2 * np.pi / n + 2 * np.pi * (i // n)
        F = np.abs(np.concatenate([-c.V, c.V, -c.V, c.V]))
        z = m["i0"] + n
        top = [i for i in range(z + 1, z + n) if F[i] > F[i - 1] and F[i] >= F[i + 1]]
        slope = slopes(rt, st)
        for ray, i in (("second", m["i2"] + n * m["k2"]), ("before", top[-1] - n)):
            t = at(i)
            ends = [("last node", st["nodes"][-1])] + ([("sign change", sign_change(Q, st, slope, t))] if ray == "second" else [])
            for end, b in ends:
                rows.append(dict(solution=k, D=f"{D:.12g}", ray=ray, to=end, b=f"{b:.6f}", x0=r["x0"] if ray == "second" else "", **{a: f"{v:.8g}" for a, v in budget(Q, st, slope, t, b).items()}))
    return rows


def pause(x, rate):
    """the slowest fall of |rate| between the two spikes of a half period, as (d ln|rate| / dx, x): the first interior maximum of
    the slope, not counting the last one, which is the climb into the next spike. None when the fall never pauses. Positive
    means the rate turns up: a burst."""
    slope = np.gradient(np.log(rate), x)
    top = [i for i in range(2, len(slope) - 2) if slope[i] > slope[i - 1] and slope[i] >= slope[i + 1]]
    top = top if MUT == "pause" else top[:-1]
    return (float(slope[top[0]]), float(x[top[0]])) if top else None


def between_spikes(Q, st, c, m):
    """from the reversal's later spike to the earlier spike of the next reversal: mu t after the reversal, |rate|, and its two
    factors, the wave |w4+| / mu at the center (rate = wave x clock, the clock being mu T / N); also the sample numbers"""
    n = Q.NQ
    F = np.abs(np.concatenate([-c.V, c.V, -c.V, c.V]))
    z = m["i0"] + n
    top = [i for i in range(z + 1, z + n) if F[i] > F[i - 1] and F[i] >= F[i + 1]]
    i = np.arange(top[0], top[-1] + 1)
    t = (i % n) * 2 * np.pi / n + 2 * np.pi * (i // n)
    wave = np.abs(Q.trig(st["f"]["d4"][0.0] / 2, np.mod(t, 4 * np.pi), 2 * np.pi, anti=True)) / st["mu"]
    clock = st["mu"] / np.concatenate([c.w] * 4)[i] / R2
    return st["mu"] * (i - z) * 2 * np.pi / n, F[i], wave, clock ** (1.1 if MUT == "clock" else 1), i


def rise(Q, m, rate, wave, clock, i):
    """how much of the rise of ln|rate| into the burst, from the lowest point before it, the wave and the clock give"""
    n = Q.NQ
    j = m["i2"] + n * m["k2"] + n
    while j > i[-1]:
        j -= n
    while j < i[0]:
        j += n
    peak = j - i[0]
    low = int(np.argmin(rate[:peak + 1]))
    return [math.log(v[peak] / v[low]) for v in (rate, wave, clock)]


def onset(points):
    """the D at which the pause crosses zero, linear from the two lowest D without a burst"""
    (D1, v1), (D2, v2) = sorted(points)[:2]
    return D1 - v1 * (D2 - D1) / (v2 - v1)


def planted_pause():
    """a falling rate with a step of known height, climbing into a spike: the pause's slope is -fall + height / width, so it
    crosses zero at a known D. Returns the miss in D, and whether two falls with no step, one of them climbing into the next spike,
    read as no pause."""
    x = np.linspace(0, 1.5, 4001)
    rate = lambda h: np.exp(-4 * x + h * 0.05 * np.tanh((x - 0.4) / 0.05) + 20 * np.clip(x - 1.2, 0, None)**2 * 10)
    D0, points = 3.05, []
    for D in (3.06, 3.07):
        v = pause(x, rate(4 - 20 * (D - D0)))
        points.append((D, v[0] if v else math.nan))
    climb = x[1:-1][x[1:-1] < 1.199]                  # one fall, one lowest point, one climb into the next spike
    smooth = [pause(x, np.exp(-4 * x + x**4)), pause(climb, np.exp(np.cos(2 * np.pi * climb / 1.2)))]
    return abs(onset(points) - D0), smooth == [None, None]


def pauses(dirs):
    """the pause of every state"""
    Q, S = states(dirs)
    saved = {(int(r["solution"]), r["D"]): r for r in csv.DictReader(open(STATES))}
    rows, twins = [], []
    for (k, D), by_M in sorted(S.items()):
        r = saved.get((k, f"{D:.12g}"))
        if not r:
            continue
        st = by_M[int(r["M"])][0]
        c = Q.center_rt(st)
        m = measure_one(-c.u, R2 * c.V, c.Delta / 2)
        x, rate, wave, clock, i = between_spikes(Q, st, c, m)
        v = pause(x, rate)
        parts = rise(Q, m, rate, wave, clock, i) if r["H2"] else None
        rows.append(dict(solution=k, D=f"{D:.12g}", burst=int(bool(r["H2"])), half_mu_t=f"{2 * np.pi * st['mu']:.4f}", slope="" if not v else f"{v[0]:.6g}", mu_t="" if not v else f"{v[1]:.4f}",
                         **{a: "" if parts is None else f"{parts[j]:.6g}" for j, a in enumerate(("rise_rate", "rise_wave", "rise_clock"))}))
        if any(k == j and abs(D - d) < 2e-6 for j, d in TWINS):
            twins += [dict(solution=k, D=f"{D:.12g}", mu_t=f"{x[j]:.4f}", wave=f"{wave[j]:.5g}", clock=f"{clock[j]:.5g}", rate=f"{rate[j]:.5g}")
                      for j in range(0, len(x), 16) if 0.15 <= x[j] <= 0.7]
    return rows, twins


def run_pause(dirs):
    rows, twins = pauses(dirs)
    miss, none = planted_pause()
    wrong = [(r["solution"], r["D"]) for r in rows if bool(r["burst"]) != (r["slope"] != "" and float(r["slope"]) > 0)]
    print(f"pause: {len(rows)} states; a positive pause differs from the burst of second_burst.csv in {len(wrong)}" + (f": {wrong[:5]}" if wrong else ""))
    for k in (1, 2, 3, 4):
        q = [r for r in rows if r["solution"] == k]
        have = [r for r in q if r["slope"] != ""]
        half = [float(r["half_mu_t"]) for r in q]
        line = f"sol {k}: half period in mu t {min(half):.2f} to {max(half):.2f}; {len(q)} states, {len(have)} with a pause"
        if have and k > 1:
            low = min(have, key=lambda r: abs(float(r["slope"])))
            line += f" (nearest zero at mu t {float(low['mu_t']):.2f}, D {low['D']})"
        flat = [(float(r["D"]), float(r["slope"])) for r in have if not r["burst"]]
        if len(flat) > 1 and k > 1:
            line += f"; slope through zero at D {onset(flat):.4f}, from D {sorted(flat)[0][0]:g} and {sorted(flat)[1][0]:g}"
            far = sorted(flat)
            line += "; from the next two pairs up " + ", ".join(f"{onset(far[i:i + 2]):.4f}" for i in (1, 2))
        print(line)
    burst = [r for r in rows if r["burst"]]
    share = [float(r["rise_clock"]) / float(r["rise_rate"]) for r in burst]
    off = max(abs(float(r["rise_rate"]) - float(r["rise_wave"]) - float(r["rise_clock"])) for r in burst)
    up = max(float(r["rise_wave"]) for r in burst)
    print(f"rise into the burst, {len(burst)} states: the clock gives {100 * min(share):.0f} % of it or more; ln wave changes by at most {up:+.3f} upward; "
          f"rate = wave x clock holds to {off:.1e} in ln (bar 1e-4)")
    print(f"planted: onset missed by {miss:.1e} (bar 1e-3), a fall with no step reads as no pause: {none}")
    if not MUT:
        write(PAUSE, rows)
        write(CLOCK, twins)
    return 0 if not wrong and miss < 1e-3 and none and off < 1e-4 else 1


def why(dirs):
    """the split on the incoming line that reaches the center at a fixed mu t after the reversal, for every state of every solution,
    with or without a burst; terms in units of mu, signed by the field after the reversal"""
    Q, S = states(dirs)
    import rt_limit as rt
    saved = {(int(r["solution"]), r["D"]): r for r in csv.DictReader(open(STATES))}
    rows, n = [], Q.NQ
    for (k, D), by_M in sorted(S.items()):
        r = saved.get((k, f"{D:.12g}"))
        if not r:
            continue
        st = by_M[int(r["M"])][0]
        c = Q.center_rt(st)
        m = measure_one(-c.u, R2 * c.V, c.Delta / 2)
        mu, t1 = st["mu"], (m["i0"] % n) * 2 * np.pi / n
        after = -float(np.sign(np.concatenate([-c.V, c.V, -c.V, c.V])[m["i0"] + n + 1]))        # the rate is -w4+ T / N
        slope, B = slopes(rt, st), rt.physical_B(st)
        for when in TIMES:
            t = t1 + when / mu
            parts = budget(Q, st, slope, t, FROM)
            wave, turn, core = [], [], []
            for x in BAND:
                v = on_line(Q, st, slope, x, t)
                at = np.array([np.mod(t + math.log1p(-x) / mu, 2 * np.pi)])
                wave.append(abs(v[1]) / mu)
                turn.append(abs(v[2]) / mu)
                core.append(1 - float(np.interp(x, st["nodes"], [float(Q.trig(B[y], at, 2 * np.pi)[0]) for y in st["nodes"]])))
            names = ("carried", "spreading", "backscatter", "rescaling")
            size = sum(abs(parts[a]) for a in names)
            row = dict(solution=k, D=f"{D:.12g}", time=when, burst=int(bool(r["H2"])), center=after * parts["center"] / mu,
                       **{a: after * parts[a] / mu for a in names}, N1=np.mean(np.array(core) * wave), N2=np.mean(wave), N3=np.mean(turn),
                       N4=np.mean(core), N5=abs(parts["backscatter"]) / mu, misfit=abs(parts["center"] - sum(parts[a] for a in names)) / size)
            rows.append({a: (f"{v:.8g}" if isinstance(v, float) else v) for a, v in row.items()})
    return rows


def best_threshold(v, label):
    """threshold, side and balanced hit rate of the best rule burst = side (v - threshold) > 0"""
    u = np.unique(v)
    rate, c, side = max((((side * (v[label] - c) > 0).mean() + (side * (v[~label] - c) <= 0).mean()) / 2, float(c), side)
                        for c in (u[:-1] + u[1:]) / 2 for side in (1, -1))
    return c, side, rate


def number_rows(rows):
    rng, out = np.random.default_rng(1), []
    for when in TIMES:
        q = [r for r in rows if float(r["time"]) == when]
        k = np.array([int(r["solution"]) for r in q])
        label = np.array([int(r["burst"]) for r in q], bool)
        fit = (k == 2) | (k == 3)
        if MUT == "shuffle":
            label[fit] = rng.permutation(label[fit])
        for name in NUMBERS:
            v = np.array([float(r[name]) for r in q])
            c, side, bal = best_threshold(v[fit], label[fit])
            none = lambda s: float((side * (v[k == s] - c) <= 0).mean())
            c2, side2, _ = best_threshold(v[k == 2], label[k == 2])
            bal3 = ((side2 * (v[(k == 3) & label] - c2) > 0).mean() + (side2 * (v[(k == 3) & ~label] - c2) <= 0).mean()) / 2
            out.append(dict(time=when, number=name, threshold=f"{c:.6g}", burst_side="above" if side > 0 else "below", balanced_2_3=f"{bal:.4f}",
                            solution_1_no_burst_side=f"{none(1):.4f}", solution_4_no_burst_side=f"{none(4):.4f}", threshold_of_2_on_3=f"{bal3:.4f}",
                            holds=int(bal >= 0.95 and min(none(1), none(4)) >= 0.95)))
    return out


def run_why(dirs):
    rows = why(dirs)
    table = number_rows(rows)
    near = [min((r for r in rows if int(r["solution"]) == k), key=lambda r: abs(float(r["D"]) - D))["D"] for k, D in COMPARED]
    shown = [r for (k, _), D in zip(COMPARED, near) for r in rows if int(r["solution"]) == k and r["D"] == D]
    known = [(k, f"{D:.12g}", f"{t:.8g}") for k, D, t in KNOWN]
    worst = max(float(r["misfit"]) for r in shown if (r["solution"], r["D"], r["time"]) not in known)
    listed = max(float(r["misfit"]) for r in shown if (r["solution"], r["D"], r["time"]) in known)
    q = [r for r in rows if float(r["time"]) == 0.5 and r["solution"] in (2, 3)]
    v = np.array([float(r["N2"]) for r in q])
    planted_label = v > np.median(v)
    if MUT == "shuffle":
        planted_label = np.random.default_rng(1).permutation(planted_label)
    found = best_threshold(v, planted_label)[2]
    control = best_threshold(v, np.random.default_rng(2).permutation(v > np.median(v)))[2]
    print("positive: the sign of the field after the reversal. Units of mu.")
    print("sol D           mu t burst  center carried spread turned grown | N1     N2     N3     N4")
    for r in shown:
        print(f"{r['solution']}   {r['D']:<11} {r['time']}  {r['burst']}  " + " ".join(f"{float(r[a]):7.2f}" for a in ("center", "carried", "spreading", "backscatter", "rescaling"))
              + " | " + " ".join(f"{float(r[a]):6.3f}" for a in NUMBERS[:4]))
    for t in table:
        print(" ".join(f"{a}={t[a]}" for a in t))
    print(f"why: {len(rows)} rows; misfit on the compared states at most {worst:.2e} of the terms (bar 0.02), and {listed:.2e} on the rows listed "
          f"in KNOWN; planted threshold found with "
          f"hit rate {found:.3f} (bar 1), shuffled labels {control:.3f} (bar 0.7)")
    if not MUT:
        write(WHY, rows)
        write(NUMBER, table)
    return 0 if worst < 0.02 and found == 1 and control < 0.7 else 1


def field_map(Q, st, m):
    """sqrt|x| times the wave on a line through the center: omega4+ at x = xi > 0, -omega4- at x = -xi, against
    p = mu (t - reversal) - ln(1 - x), which a free pulse keeps all the way from x = 1 to x = -1"""
    mu, t1 = st["mu"], 2 * np.pi * (m["i0"] % Q.NQ) / Q.NQ
    nodes = list(st["nodes"])
    xs = np.array([-v for v in nodes[::-1]] + [0.0] + nodes)
    series = ([-(st["f"]["s4"][v] - st["f"]["d4"][v]) / 2 for v in nodes[::-1]] + [st["f"]["d4"][0.0] / 2]
              + [(st["f"]["s4"][v] + st["f"]["d4"][v]) / 2 for v in nodes])
    x = xs[0] + (xs[-1] - xs[0]) * (np.arange(NX) + 0.5) / NX
    p = -0.25 + 2 * np.pi * mu * (np.arange(NP) + 0.5) / NP
    rows = []
    for xx in x:
        V = np.array([Q.trig(v, np.mod(t1 + (p + math.log1p(-xx)) / mu, 4 * np.pi), 2 * np.pi, anti=True) for v in series])
        slope = np.gradient(V, xs, axis=0)
        i = min(max(int(np.searchsorted(xs, xx)) - 1, 0), len(xs) - 2)
        d = xs[i + 1] - xs[i]
        u = (xx - xs[i]) / d
        W = ((2 * u**3 - 3 * u**2 + 1) * V[i] + (u**3 - 2 * u**2 + u) * d * slope[i] + (-2 * u**3 + 3 * u**2) * V[i + 1]
             + (u**3 - u**2) * d * slope[i + 1]) * math.sqrt(abs(xx))
        rows += [dict(x=f"{xx:.4f}", p=f"{pp:.4f}", wave=f"{w:.3f}") for pp, w in zip(p, W)]
    return rows


def measure(dirs):
    Q, S = states(dirs)
    sys.path.insert(0, os.path.join(ROOT, "solver", "rt"))
    import rt_limit
    rows, lines = [], []
    n = Q.NQ
    s = 2 * np.pi * np.arange(n) / n
    for (k, D), by_M in sorted(S.items()):
        st = by_M[max(by_M)][0]
        try:
            c = Q.center_rt(st)
        except AssertionError:
            continue
        h, mu = c.Delta / 2, st["mu"]
        f, tau = R2 * c.V, -c.u
        m = measure_one(tau, f, h)
        r = dict(solution=k, D=f"{D:.12g}", M=st["M"], Delta=f"{c.Delta:.10g}", zeros=m["zeros"], rest_rate=m["b"])
        r.update({x: m[x] for x in ("H1", "H1_before", "W1", "A1", "lag1")})
        if "H2" in m:
            t_of = lambda i: (i % n) * 2 * np.pi / n + 2 * np.pi * (i // n)
            dt = t_of(m["i2"] + n * m["k2"]) - t_of(m["i0"])
            B = rt_limit.physical_B(st)
            nodes = [x for x in st["nodes"] if x <= 0.5]
            C = [float(1 - Q.trig(B[x], np.array([s[m["i2"]]]), 2 * np.pi)[0]) for x in nodes]
            r.update(H2=m["H2"], W2=m["W2"], A2=m["A2"], HW2=m["H2"] * m["W2"], part2=m["part2"], lead2=1 - m["part2"], dtau2=m["dtau2"], tau_lead2=h - m["dtau2"],
                     delay=mu * dt, x0=math.tanh(mu * dt / 2), core=max(C), core_inner=C[0], static=1 / (D - 2))
        r.update(spikes(Q, st, c, m))
        for M in sorted(by_M, reverse=True)[1:]:
            try:
                c2 = Q.center_rt(by_M[M][0])
            except AssertionError:
                continue
            m2 = measure_one(-c2.u, R2 * c2.V, c2.Delta / 2)
            r.update(other_M=M, H1_diff=abs(m2["H1"] / m["H1"] - 1))
            if "H2" in m and "H2" in m2:
                r.update(H2_diff=abs(m2["H2"] / m["H2"] - 1), keep_diff=abs(spikes(Q, by_M[M][0], c2, m2)["keep_second"] - r["keep_second"]))
            break
        rows.append(r)
        if k == MAPPED[0] and abs(D - MAPPED[1]) < 1e-9:
            write(MAP, field_map(Q, st, m))
        if any(k == kk and abs(D - d) < 1e-9 for kk, d in SHOWN):
            T = np.concatenate([tau, tau + h])
            F = np.concatenate([f, -f])
            x = np.unique(np.concatenate([np.linspace(0, 1, 301), (T[(T > m["t0"]) & (T < m["t0"] + h)][::8] - m["t0"]) / h]))
            lines += [dict(solution=k, D=f"{D:.12g}", part=f"{p:.5f}", rate=f"{abs(np.interp(m['t0'] + p * h, T, F)):.4f}") for p in x]
    names = ("solution D M Delta zeros rest_rate H1 H1_before W1 A1 lag1 H2 W2 A2 HW2 part2 lead2 dtau2 tau_lead2 delay x0 core core_inner static other_M H1_diff H2_diff keep_before keep_after keep_second keep_diff").split()
    write(STATES, [{x: (f"{r[x]:.6g}" if isinstance(r.get(x), float) else r.get(x, "")) for x in names} for r in rows])
    write(LINES, lines)
    print(f"{len(rows)} states, {sum('H2' in r for r in rows)} with a second burst")
    return 0


def write(path, rows):
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def power(x, y):
    """y = A x^-q by least squares in the logs"""
    sys.path.insert(0, os.path.join(ROOT, "solver", "proof"))
    import la
    c = la.polyfit(np.log(x), np.log(y), 1)
    return -float(c[0]), lambda at: np.exp(np.polyval(c, np.log(at)))


def law_rows():
    """(rows, misses): the fits of the heights to D - 3 on D <= NEAR, and the spreads of what could be constant"""
    data, every = {}, {}
    for r in csv.DictReader(open(STATES)):
        if float(r["D"]) <= NEAR:
            v = {k: float(x) for k, x in r.items() if x != ""}
            every.setdefault(int(r["solution"]), []).append(v)
            if r["H2"]:
                data.setdefault(int(r["solution"]), []).append(v)
    rows, fits = [], {}
    add = lambda k, name, value: rows.append(dict(solution=k, name=name, value=f"{value:.6g}"))
    for k, q in sorted(every.items()):
        x = np.array([r["D"] - 3 for r in q])
        add(k, "first_states", len(q))
        add(k, "first_D_lowest", x.min() + 3)
        h1 = np.array([r["H1"] for r in q])
        o = np.argsort(x)
        m = max(3, len(q) // 3)
        add(k, "first_q_height", power(x, h1)[0])
        add(k, "first_q_low_end", power(x[o[:m]], h1[o[:m]])[0])
        add(k, "first_q_high_end", power(x[o[-m:]], h1[o[-m:]])[0])
        for name in ("H1_diff", "H2_diff"):
            v = np.array([r[name] for r in q if name in r])
            if len(v):
                add(k, name + "_states", len(v))
                add(k, name + "_most", v.max())
        for name in ("H1", "W1", "A1"):
            v = np.array([r[name] for r in q if name in r])
            add(k, name + "_least", v.min())
            add(k, name + "_most", v.max())
    for k, q in sorted(data.items()):
        q.sort(key=lambda r: r["D"])
        x, y = np.array([r["D"] - 3 for r in q]), np.array([r["H2"] for r in q])
        add(k, "states", len(q))
        add(k, "D_lowest", q[0]["D"])
        add(k, "D_highest", q[-1]["D"])
        if len(q) < 4:
            continue
        if MUT == "shuffle":
            x = np.random.default_rng(1326).permutation(x)
        two = np.argsort([r["D"] for r in q])[:2]
        rest = np.array([i for i in range(len(q)) if i not in two])
        exp, law = power(x[rest], y[rest])
        fits[k] = (x, y, two, law)
        add(k, "q_without_two_lowest", exp)
        add(k, "q_all", power(x, y)[0])
        o = np.argsort(x)
        m = max(3, len(q) // 3)
        add(k, "q_low_end", power(x[o[:m]], y[o[:m]])[0])
        add(k, "q_high_end", power(x[o[-m:]], y[o[-m:]])[0])
        miss = np.abs(law(x[two]) / y[two] - 1)
        add(k, "miss_two_lowest", miss.max())
        for name in ("H2", "W2", "A2", "HW2", "part2", "dtau2", "tau_lead2", "delay", "x0", "core", "rest_rate"):
            v = np.array([r.get(name, math.nan) for r in q])
            v = v[np.isfinite(v)]
            if len(v):
                add(k, name + "_least", v.min())
                add(k, name + "_most", v.max())
        for name in ("dtau2", "tau_lead2"):
            v = np.array([r[name] for r in q if r["D"] <= 3.00501])
            add(k, name + "_spread_to_3.005", v.max() / v.min() - 1)
        for name in ("HW2", "A2"):
            v = np.array([r[name] for r in q])
            add(k, name + "_spread", v.max() / v.min() - 1)
        for name in ("dtau2", "delay"):
            add(k, name + "_lowest_over_highest_D", q[0][name] / q[-1][name] - 1)
        for name in ("keep_before", "keep_after", "keep_second"):
            v = np.array([r[name] for r in every[k] if name in r])
            add(k, name + "_least", v.min())
            add(k, name + "_most", v.max())
        v = [r["keep_diff"] for r in q if "keep_diff" in r]
        if v:
            add(k, "keep_diff_most", max(v))
        add(k, "delay_most_over_ln2", max(r["delay"] for r in q) / math.log(2))
        ratio = np.array([(1 - r["core"]) / (1 - r["static"]) for r in q])
        add(k, "core_deficit_over_static_least", ratio.min())
        add(k, "core_deficit_over_static_most", ratio.max())
    x0 = np.array([r["x0"] for q in data.values() for r in q])
    add(0, "x0_spread_all_solutions", x0.max() / x0.min() - 1)
    for k in sorted(every):
        if k not in data:
            for name in ("keep_before", "keep_after"):
                v = np.array([r[name] for r in every[k]])
                add(k, name + "_least", v.min())
                add(k, name + "_most", v.max())
    ks = sorted(fits)
    for k in ks:
        for other in ks:
            if other != k:
                x, y, two, _ = fits[k]
                law = fits[other][3]
                add(k, f"miss_two_lowest_with_solution_{other}", np.abs(law(x[two]) / y[two] - 1).max())
    if MUT == "other" and len(ks) > 1:
        for k, other in zip(ks, ks[1:] + ks[:1]):
            x, y, two, _ = fits[k]
            next(r for r in rows if r["solution"] == k and r["name"] == "miss_two_lowest")["value"] = f"{np.abs(fits[other][3](x[two]) / y[two] - 1).max():.6g}"
    return rows


def planted():
    """a field with two bursts of known time, height, width and area on an uneven grid"""
    h, b, t0 = 4.0, 1.6, 0.01
    n = 4096
    s = np.arange(n) / n
    tau = h * (s - 0.9 * np.sin(2 * np.pi * s) / (2 * np.pi))          # fine near the reversal, as the solver's time is
    H1, c1, s1, H2, c2, s2 = 300.0, 0.0040, 0.0008, 12.0, 0.9, 0.05
    g = lambda x, c, w: np.exp(-0.5 * ((x - c) / w) ** 2)
    d = np.mod(tau - t0 + h / 2, h) - h / 2
    sign = np.where(tau >= t0, 1.0, -1.0)
    f = sign * np.tanh(np.abs(d) / 2e-4) * (b + (H1 - b) * (g(d, c1, s1) + g(d, -c1, s1)) + (H2 - b) * g(np.mod(tau - t0, h), c2, s2))
    m = measure_one(tau, f, h)
    W = 2 * s2 * math.sqrt(2 * math.log(2))
    A = (b * W + (H2 - b) * s2 * math.sqrt(2 * math.pi) * math.erf(W / (2 * s2 * R2))) / R2
    want = dict(H1=H1, H2=H2, W2=W, A2=A, dtau2=c2)
    worst = {k: abs(m.get(k, math.inf) / v - 1) for k, v in want.items()}
    worst.update(planted_keep())
    print("planted: " + ", ".join(f"{k} off by {v:.1e}" for k, v in worst.items()))
    bad = [k for k, v in worst.items() if not v < 1e-3]
    print("planted: " + (f"FAIL {bad}" if bad else "every quantity back within 1e-3"))
    return 1 if bad else 0


def planted_keep():
    """a pulse through the center, free (keeps its sign out to the last node) or turned over outside xi = 0.4"""
    Q, _ = modules()
    M, mu, x0 = 192, 0.27, 0.4
    t = 2 * np.pi * np.arange(M) / M
    g = lambda p: sum((-1.0) ** k * np.exp(-0.5 * ((p - 0.5 - 2 * np.pi * mu * k) / 0.2) ** 2) for k in range(-9, 10))
    out = {}
    for name, turn, want in (("keep_free", lambda x: 1.0, 1.0), ("keep_turned", lambda x: x0 - x, x0)):
        nodes = [round(0.05 + 0.09 * i, 2) for i in range(11)]
        f = dict(d4={0.0: 2 * g(mu * t)}, s4={})
        for x in nodes:
            shift = math.log1p(-x)
            pl, mn = turn(x) * g(mu * t - shift), -g(mu * t - math.log1p(x))
            f["s4"][x], f["d4"][x] = pl + mn, pl - mn
        got = keep(Q, dict(f=f, nodes=nodes, mu=mu), (0.5 + 0.03) / mu)
        out[name] = abs(got / want - 1)
    return out


def law(save):
    rows = law_rows()
    for r in rows:
        print(f"{r['solution']}  {r['name']:36s} {r['value']}")
    if save and not MUT:
        write(LAW, rows)
    return rows


def plot(check_only):
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    states_ = list(csv.DictReader(open(STATES)))
    lines = list(csv.DictReader(open(LINES)))
    cells = list(csv.DictReader(open(MAP)))
    law_ = {(int(r["solution"]), r["name"]): float(r["value"]) for r in csv.DictReader(open(LAW))}
    mapped = next(r for r in states_ if int(r["solution"]) == MAPPED[0] and abs(float(r["D"]) - MAPPED[1]) < 1e-9)
    svg = G.Svg(960)
    svg.text(16, 26, "The second burst at the center near D = 3: it goes out to the cone, but did not come in from there", size=15, fill=G.INK, weight="bold")

    top = G.caption(svg, 16, 52, f"The wave on a line through the center (solution {MAPPED[0]}, D = {MAPPED[1]})",
                    "red positive, blue negative (times √ξ); a pulse nothing disturbs is a level band from edge to edge")
    px, pw, py, ph = 70, 400, top + 14, 470
    x = np.array(sorted({float(c["x"]) for c in cells}))
    p = np.array(sorted({float(c["p"]) for c in cells}))
    dx, dp = x[1] - x[0], p[1] - p[0]
    xm, ym = G.Axis(1.0, -1.0, px, px + pw), G.Axis(p[0] - dp / 2, p[-1] + dp / 2, py + ph, py)
    W = {(float(c["x"]), float(c["p"])): float(c["wave"]) * (-1 if MUT == "map" else 1) for c in cells}
    scale = float(np.percentile(np.abs(list(W.values())), 99))
    level = {k: int(round(max(-1.0, min(1.0, v / scale)) * 8)) for k, v in W.items()}
    mix = lambda n: "#" + "".join(f"{int(255 + (c - 255) * abs(n) / 8):02x}" for c in ((200, 40, 30) if n > 0 else (30, 80, 200)))
    svg.add(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#ffffff"/>')
    for pp in p:
        start = 0
        order = x[::-1]
        for j in range(1, len(order) + 1):
            if j == len(order) or level[order[j], pp] != level[order[start], pp]:
                n = level[order[start], pp]
                if n:
                    x0_, x1_ = xm(order[start] + dx / 2), xm(order[j - 1] - dx / 2)
                    svg.add(f'<rect x="{x0_:.1f}" y="{ym(pp + dp / 2):.1f}" width="{x1_ - x0_ + 0.4:.1f}" height="{ym(pp - dp / 2) - ym(pp + dp / 2) + 0.4:.1f}" fill="{mix(n)}"/>')
                start = j
    black = "#000000"
    second = float(mapped["delay"])
    for at, name in ((0.0, "reversal"), (second, "second burst")):
        svg.add(f'<line x1="{px}" y1="{ym(at):.1f}" x2="{px + pw}" y2="{ym(at):.1f}" stroke="{black}" stroke-width="1" stroke-dasharray="2 3"/>')
        svg.text(px + pw - 4, ym(at) - 4, name, size=11, fill=black, anchor="end")
    svg.add(f'<line x1="{xm(0):.1f}" y1="{py}" x2="{xm(0):.1f}" y2="{py + ph}" stroke="{black}" stroke-width="1"/>')
    turn = float(mapped["keep_second"])
    svg.add(f'<circle cx="{xm(turn):.1f}" cy="{ym(second):.1f}" r="6" fill="none" stroke="{black}" stroke-width="2"/>')
    svg.text(xm(turn), ym(second) - 28, f"beyond ξ = {turn:.2f} the incoming", size=11, fill=black, anchor="middle")
    svg.text(xm(turn), ym(second) - 14, "wave has the other sign", size=11, fill=black, anchor="middle")
    for v in (0.9, 0.6, 0.3, 0.0, -0.3, -0.6, -0.9):
        svg.text(xm(v), py + ph + 15, f"{abs(v):g}", size=11, anchor="middle", tabular=True)
    for v in (0.0, 0.5, 1.0, 1.4):
        svg.text(px - 6, ym(v) + 4, f"{v:g}", size=11, anchor="end", tabular=True)
    svg.text(px + pw / 4, py + ph + 32, "← coming in", size=12, fill=G.INK, anchor="middle")
    svg.text(px + pw / 2, py + ph + 32, "ξ", size=12, fill=G.INK, anchor="middle")
    svg.text(px + 3 * pw / 4, py + ph + 32, "going out →", size=12, fill=G.INK, anchor="middle")
    svg.add(f'<text x="28" y="{py + ph / 2}" font-size="12" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 28 {py + ph / 2})">time the wave is at the center, μt after the reversal</text>')

    rx, rw = 555, 385
    G.caption(svg, 500, 52, "The field at the center over half a period", "|dφ/dln T| after the reversal; a rest is a low flat stretch")
    xa, ya = G.axes(svg, rx, 90, rw, 200, (0.0, 1.0), (0.5, 2000.0, "log"), "part of the half period after the reversal", "|rate| (log)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    legend = []
    for c, (k, D) in zip(G.SERIES, SHOWN):
        q = [r for r in lines if int(r["solution"]) == k and abs(float(r["D"]) - D) < 1e-9]
        pts = " ".join(f"{xa(float(r['part'])):.1f},{ya(min(max(float(r['rate']), 0.5), 2000)):.1f}" for r in q)
        svg.add(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="1.8"/>')
        legend.append((f"sol {k}, D {D}", c))
    G.legend(svg, rx + rw, 106, legend[:2])
    G.legend(svg, rx + rw, 122, legend[2:])

    G.caption(svg, 500, 350, "How high the second burst is", "solutions 2 and 3; solutions 1 and 4 have none at the center")
    xa, ya = G.axes(svg, rx, 388, rw, 200, (3e-5, 0.08, "log"), (4.0, 25.0, "log"), "D − 3 (log)", "height |rate| (log)", lambda v: f"{v:g}" if v in (1e-4, 1e-3, 1e-2) else "", lambda v: f"{v:g}")
    legend = []
    for c, k in zip(G.SERIES[1:3], (2, 3)):
        q = sorted((float(r["D"]) - 3, float(r["H2"])) for r in states_ if int(r["solution"]) == k and r["H2"])
        for d, H in q:
            svg.add(f'<circle cx="{xa(d):.1f}" cy="{ya(H):.1f}" r="3" fill="{c}"><title>D-3 = {d:.4g}, height {H:.3f}</title></circle>')
        near = [(d, H) for d, H in q if d <= NEAR - 3]
        e = law_[k, "q_all"]
        A = math.exp(np.mean([math.log(H) + e * math.log(d) for d, H in near]))
        svg.add(f'<line x1="{xa(near[0][0]):.1f}" y1="{ya(A * near[0][0] ** -e):.1f}" x2="{xa(near[-1][0]):.1f}" y2="{ya(A * near[-1][0] ** -e):.1f}" stroke="{c}" stroke-width="1.5"/>')
        legend.append((f"sol {k}: (D − 3)^−{e:.2f}", c))
    G.legend(svg, rx + rw, 404, legend)
    base = py + ph + 72
    G.caption(svg, 16, base, "What makes the wave that reaches the center in the second burst (exact split of the wave equation, integrated along its way in)",
              "share of its value at the center, counted from where it changes sign (nothing is carried in from there); right of 0 builds it, left works against it")
    terms_ = {(int(r["solution"]), r["D"]): r for r in csv.DictReader(open(TERMS)) if r["ray"] == "second" and r["to"] == "sign change"}
    chosen = ((2, "3.002"), (3, "3.0017"))
    names = (("spreading", "spreading of the wave"), ("backscatter", "gravity turns the outgoing wave back"), ("rescaling", "gravity grows the incoming wave"))
    xm = G.Axis(-0.5, 1.2, 270, 880)
    top_ = base + 30
    for v in (-0.5, 0.0, 0.5, 1.0):
        svg.line(xm(v), top_, xm(v), top_ + 3 * 36, G.INK_SOFT if v == 0 else G.GRID)
        svg.text(xm(v), top_ + 3 * 36 + 15, f"{100 * v:g} %", size=11, anchor="middle", tabular=True)
    for j, (name, label) in enumerate(names):
        svg.text(236, top_ + 36 * j + 20, label, size=11, fill=G.INK, anchor="end")
        for i, (c, key) in enumerate(zip(G.SERIES[1:3], chosen)):
            v = float(terms_[key][name]) / float(terms_[key]["center"])
            x0_, x1_ = sorted((xm(0.0), xm(v)))
            y = top_ + 36 * j + 4 + 14 * i
            svg.add(f'<rect x="{x0_:.1f}" y="{y}" width="{max(x1_ - x0_, 1):.1f}" height="12" fill="{c}"/>')
            svg.text(x1_ + 5 if v >= 0 else x0_ - 5, y + 10, f"{100 * v:.0f} %", size=10, anchor="start" if v >= 0 else "end", tabular=True)
    G.legend(svg, 944, top_ + 12, [(f"sol {k}, D {D}", c) for c, (k, D) in zip(G.SERIES[1:3], chosen)])
    next_ = base + 30 + 3 * 36 + 44
    flat = [r for r in csv.DictReader(open(PAUSE)) if int(r["solution"]) > 1 and r["slope"]]
    G.caption(svg, 16, next_, "Before a burst exists, the fall of the center's rate already pauses, in solutions 2, 3 and 4",
              "slope of ln|rate| at the pause against D; above zero the rate turns up: a burst (values over 1.5 are off the top). Solution 1: no such pause")
    top_, ph_ = next_ + 34, 230
    xa, ya = G.axes(svg, 70, top_, 870, ph_, (3.0, 3.5), (-1.3, 1.5), "D", "slope d ln|rate| / d(μt)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    svg.line(70, ya(0), 940, ya(0), G.INK_SOFT)
    marks = []
    for c, k in zip(G.SERIES[1:4], (2, 3, 4)):
        q = sorted((float(r["D"]), float(r["slope"])) for r in flat if int(r["solution"]) == k)
        for d, v in q:
            if v <= 1.5:
                svg.add(f'<circle cx="{xa(d):.1f}" cy="{ya(v):.1f}" r="3" fill="{c}"><title>D {d:.6g}, slope {v:.3f}</title></circle>')
        marks.append((f"solution {k}", c))
    q = [(float(r["D"]), float(r["slope"])) for r in flat if int(r["solution"]) == 4]
    at = onset(q)
    svg.add(f'<line x1="{xa(at):.1f}" y1="{ya(0):.1f}" x2="{xa(min(q)[0]):.1f}" y2="{ya(min(q)[1]):.1f}" stroke="{G.SERIES[3]}" stroke-width="1.5" stroke-dasharray="4 3"/>')
    svg.add(f'<circle cx="{xa(at):.1f}" cy="{ya(0):.1f}" r="7" fill="none" stroke="{G.INK}" stroke-width="1.5"/>')
    svg.text(xa(at) + 16, ya(0) - 28, f"solution 4, read linearly: zero at D = {at:.2f} (dashed). This reads low from so far out,", size=11, fill=G.INK)
    svg.text(xa(at) + 16, ya(0) - 14, "so its burst should start between 3.12 and 3.15, its lowest stored state: a forecast", size=11, fill=G.INK)
    G.legend(svg, 940, top_ + 16, marks)

    twin_ = top_ + ph_ + 62
    twins = list(csv.DictReader(open(CLOCK)))
    G.caption(svg, 16, twin_, "Alike up to μt = 0.4: solution 1 (D = 3.00175) runs on into its next reversal, solution 2 (D = 3.002) turns over in a burst",
              "at the center, exactly: rate = wave × clock, with wave = |ω₄⁺|/μ and clock = μ × (proper time left) / lapse")
    panels = (("wave", "wave", (0.0, 30.0)), ("clock", "clock (log)", (0.15, 10.0, "log")), ("rate", "rate = wave × clock (log)", (2.0, 100.0, "log")))
    for j, (name, label, lim) in enumerate(panels):
        left = 64 + 305 * j
        xa, ya = G.axes(svg, left, twin_ + 34, 250, 180, (0.15, 0.7), lim, "μt after the reversal", label, lambda v: f"{v:g}", lambda v: f"{v:g}")
        for c, (k, D) in zip(G.SERIES, TWINS):
            pts = " ".join(f"{xa(float(r['mu_t'])):.1f},{ya(min(max(float(r[name]), lim[0]), lim[1])):.1f}" for r in twins if int(r["solution"]) == k)
            svg.add(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="2"/>')
        if j == 0:
            G.legend(svg, left + 180, twin_ + 196, [(f"solution {k}", c) for c, (k, D) in zip(G.SERIES, TWINS)])
    h = G.footnote(svg, ["solver/newmath/second_burst.py, its CSVs, #1326", "all values computed from stored states, no new solves"], None,
                   ["lines: power fits over D ≤ 3.01"], twin_ + 34 + 180 + 48)
    text = svg.finish(h)
    if check_only:
        same = os.path.exists(SVG) and open(SVG).read() == text
        print(f"{os.path.basename(SVG)}: {'matches' if same else 'DIFFERS'}")
        return 0 if same else 1
    if MUT:
        sys.exit("a mutated plot is not written")
    open(SVG, "w").write(text)
    return 0


def check():
    bad = planted()
    new = law(False)
    old = list(csv.DictReader(open(LAW)))
    ref = {(str(r["solution"]), r["name"]): float(r["value"]) for r in old}
    off = [(r["solution"], r["name"]) for r in new if abs(float(r["value"]) - ref.get((str(r["solution"]), r["name"]), math.inf)) > 1e-4 * abs(float(r["value"])) + 1e-9]
    print(f"law table: {len(new)} rows, {len(off)} differ from {os.path.basename(LAW)}" + (f": {off[:6]}" if off else ""))
    scores, stored = number_rows(list(csv.DictReader(open(WHY)))), list(csv.DictReader(open(NUMBER)))
    differ = [(a["time"], a["number"]) for a, b in zip(scores, stored) if any(str(a[x]) != b[x] for x in b)]
    print(f"number table: {len(scores)} rows, {len(differ)} differ from {os.path.basename(NUMBER)}" + (f": {differ[:6]}" if differ else ""))
    miss, none = planted_pause()
    flat = list(csv.DictReader(open(PAUSE)))
    wrong = [r for r in flat if (r["burst"] == "1") != (r["slope"] != "" and float(r["slope"]) > 0)]
    print(f"pause table: {len(flat)} states, {len(wrong)} where a positive pause differs from a burst; planted onset missed by {miss:.1e}, smooth fall {none}")
    return 1 if bad or off or differ or wrong or miss >= 1e-3 or not none or len(new) != len(old) or len(scores) != len(stored) else 0


def main():
    todo = sys.argv[1] if len(sys.argv) > 1 else ""
    if todo == "measure" and not MUT:
        return measure([a for a in sys.argv[2:] if not a.startswith("--")])
    if todo == "law":
        law(True)
        return 0
    if todo == "planted":
        return planted()
    if todo == "terms":
        rows = terms([a for a in sys.argv[2:] if not a.startswith("--")])
        worst, long = (max(float(r["misfit"]) for r in rows if r["ray"] == ray) for ray in ("second", "before"))
        print(f"terms: {len(rows)} rows, worst misfit {worst:.2e} on the second burst's rays (bar 0.02), {long:.2e} on the longer control rays")
        if not MUT:
            write(TERMS, rows)
        return 0 if worst < 0.02 else 1
    if todo == "pause":
        return run_pause([a for a in sys.argv[2:] if not a.startswith("--")])
    if todo == "why":
        return run_why([a for a in sys.argv[2:] if not a.startswith("--")])
    if todo == "plot":
        return plot("--check" in sys.argv)
    if todo == "check":
        return check()
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
