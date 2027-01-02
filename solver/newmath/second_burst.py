#!/usr/bin/env python3
"""second_burst.py: the second burst of the field at the center near D = 3 (#1326; notes/SECOND_BURST.md).

    second_burst.py measure RAWDIR...             second_burst.csv (one row a state) and second_burst_lines.csv (profiles)
    second_burst.py law [--mutate=shuffle|other]  second_burst_law.csv: the height against D - 3, the delays, height x width
    second_burst.py planted [--mutate=width|ray]  two bursts of known time, height, width and area, and a pulse of known keep
    second_burst.py check [--mutate=NAME]         planted, and the law table against a new computation from second_burst.csv
    second_burst.py plot [--check]                second_burst.svg

RAWDIR holds the .rts states of I1326-rtlow-macm3, I1326-rtlow192-dh610, I1326-split-mm5, I1326-s4low-win2/walk,
I1328-rt-low-grids (its states*.tar.xz unpacked) of choptuik-large-d-raw2 and I1326-lowd-mm5/rt/rtwalk of choptuik-large-d-raw.

At the center f = sqrt2 dphi/dln T, T the proper time left there, against tau = -ln T (quiet_interval.center_rt). The reversal is
the zero of f with the largest |f| beside it; the second burst is the largest other maximum of |f|. b is the median of |f| over
half a period. The width of a burst is twice the distance, on its later side, to where |f| falls to (height + b)/2, and its
area is the change of the field, int |f| dtau / sqrt2, over that width. keep_* is how far out the incoming wave on the null
line that reaches the center at a spike keeps that sign (keep). delay is mu t from the reversal to the second burst, t the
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
STATES, LINES, LAW, SVG = (os.path.join(HERE, f) for f in ("second_burst.csv", "second_burst_lines.csv", "second_burst_law.csv", "second_burst.svg"))
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
R2 = math.sqrt(2)
BAR = 0.05
NEAR = 3.0101                                   # the fits use D up to here
SHOWN = ((1, 3.028), (2, 3.002), (3, 3.01), (3, 3.0017))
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


def check():
    bad = planted()
    new = law(False)
    old = list(csv.DictReader(open(LAW)))
    ref = {(str(r["solution"]), r["name"]): float(r["value"]) for r in old}
    off = [(r["solution"], r["name"]) for r in new if abs(float(r["value"]) - ref.get((str(r["solution"]), r["name"]), math.inf)) > 1e-4 * abs(float(r["value"])) + 1e-9]
    print(f"law table: {len(new)} rows, {len(off)} differ from {os.path.basename(LAW)}" + (f": {off[:6]}" if off else ""))
    return 1 if bad or off or len(new) != len(old) else 0


def main():
    todo = sys.argv[1] if len(sys.argv) > 1 else ""
    if todo == "measure" and not MUT:
        return measure([a for a in sys.argv[2:] if not a.startswith("--")])
    if todo == "law":
        law(True)
        return 0
    if todo == "planted":
        return planted()
    if todo == "check":
        return check()
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
