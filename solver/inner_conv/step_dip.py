#!/usr/bin/env python3
"""step_dip.py: the step between the periods of neighboring solutions at one D, and the D where neighbors cross, against the law (#1326).

With n = D - 2 the step is t_k = (Delta_{k+1} - Delta_k) n^1.5.  Solved steps: data/step_fixed_D.csv; solved periods: hp/data/solutions_all_D.csv; the law:
limit_next.py, whose step tends to 16 for k -> infinity at every D (limit_curve.py).  The law's step less the solved one is the gap g = c (k + 1/2)^-p; c and p
are fitted at D 20 only (k 3 to 10) and tested at the other D.  notes/STEP_FIXED_D.md, section 1.2.

    step_dip.py table                       data/step_dip.csv (steps of the law and of the solves), data/step_dip_gap.csv (the gap and the miss of the step that the
                                            fit at D 20 gives), data/step_dip_crossings.csv and data/step_dip_forecast.csv (solutions 12 to 21 at D 20)
    step_dip.py check [--mutate=turn|limit|gap|corner]   exit 1 when a statement of the note fails: the solved steps at D 20 have their least value inside
                                            the list (turn: solution 11's period moved by -0.1 %), step_fixed_D.limit called on the law's steps at D 30 accepts a
                                            value far below 16 (limit: the law's steps replaced by 16 + 1/k^2), the fit at D 20 gives the steps from k = 4 at D 9 to 24
                                            within 1 % (gap: the solved steps at D 14 moved by 2 %), and the law's crossings come closer
                                            to the solved ones as k grows (corner: the law's phase term left out)
    step_dip.py plot [--out=FILE]           the graph data/step_dip.svg from the tables
One process, about a minute for table."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../../hp"]
o = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); MUT = o.get("mutate", "")
import limit_next as N  # noqa: E402  (reads --mutate=corner itself)
import step_fixed_D as S  # noqa: E402

DS, KS = [11, 14, 20, 28, 30], [*range(2, 22), 24, 25, 30, 31, 40, 41, 49, 50, 60, 65, 75, 80, 95, 100]
STEPS, GAP, CROSS, AHEAD = (HERE + f"/data/step_dip{v}.csv" for v in ("", "_gap", "_crossings", "_forecast"))
NEIGHBORS = [*range(2, 11), 15, 20, 30, 40, 49]


def rows(path): return list(csv.DictReader(open(path)))


def write(path, head, body):
    with open(path, "w", newline="") as f: q = csv.writer(f, lineterminator="\n"); q.writerow(head); q.writerows(body)
    print("wrote", os.path.relpath(path, HERE))


def law_steps(Ds=DS, ks=KS):
    T = {k: N.periods(k, [float(D) for D in Ds]) for k in ks}
    return {D: [((a + b) / 2, (T[b][D] - T[a][D]) / (b - a) * (D - 2) ** 1.5) for a, b in zip(ks, ks[1:]) if D in T[a] and D in T[b]] for D in Ds}


def solved_steps(mutate=""):
    out = {}
    for r in rows(HERE + "/data/step_fixed_D.csv"):
        t = [float(v) for v in r["steps_times_n15"].split()]; out[float(r["D"])] = list(zip([int(k) + 0.5 for k in r["ks"].split()], t))
    if mutate == "turn": k, t = out[20.0][-1]; out[20.0][-1] = (k, t - 1e-3 * 4.0 * 18 ** 1.5)
    if mutate == "gap": out[14.0] = [(k, 1.02 * t) for k, t in out[14.0]]
    return out


def gaps(mutate=""):
    """c, p of the fit at D 20 and the rows D, k + 1/2, the law's step, the solved one, the gap and the miss in percent of law less fit"""
    own = solved_steps(mutate); law = law_steps(sorted(own), list(range(2, 12))); t = dict(law[20.0])
    fit = [(k, t[k] - v) for k, v in own[20.0] if k > 3]; p, a = np.polyfit(*np.log(np.array(fit)).T, 1); c = math.exp(a)
    return c, -p, [(D, k, dict(law[D])[k], v, dict(law[D])[k] - v, 100 * ((dict(law[D])[k] - c * k ** p) / v - 1)) for D in sorted(own) for k, v in own[D]]


def crossing(f, g, lo, hi, count=300):
    """the D at which f and g, functions of ln n, are equal"""
    x = np.linspace(math.log(lo - 2), math.log(hi - 2), count); q = g(x) - f(x)
    return [2 + math.exp(brentq(lambda t: float(g(t) - f(t)), x[j], x[j + 1])) for j in range(count - 1) if q[j] * q[j + 1] < 0]


def crossings(ks=NEIGHBORS):
    solved, out = N.solved(), []
    spline = lambda T: CubicSpline(np.log(np.array(sorted(T)) - 2), [T[D] * math.sqrt(D - 2) for D in sorted(T)])
    for k in ks:
        grid = [2 + math.exp(v) for v in np.linspace(math.log((k + .5) / .3), math.log((k + .5) / .03), 25)]
        law = crossing(*(spline(N.periods(j, grid)) for j in (k, k + 1)), grid[0], grid[-1]); a, b = solved.get(k, {}), solved.get(k + 1, {}); own = []
        if min(len(a), len(b)) > 3: own = crossing(spline(a), spline(b), max(min(a), min(b), 12), min(max(a), max(b), 3000))
        out.append((k, own[0] if len(own) == 1 else None, law[0] if len(law) == 1 else None))
    return out


def table():
    law, own = law_steps(), solved_steps()
    write(STEPS, ["D", "k_mid", "step_times_n15", "from"], [[D, f"{k:g}", f"{t:.4f}", s] for s, d in (("law", law), ("solved", {D: own.get(float(D), []) for D in DS})) for D in DS for k, t in d[D]])
    c, p, body = gaps(); print(f"gap at D 20: {c:.3f} (k + 1/2)^-{p:.4f}")
    write(GAP, ["D", "k_mid", "law", "solved", "gap", "miss_percent_of_fit_at_D20"], [[f"{D:g}", f"{k:g}", f"{a:.4f}", f"{b:.4f}", f"{g:.4f}", f"{m:.2f}"] for D, k, a, b, g, m in body])
    period, ahead = N.solved()[11][20.0], []
    for k, t in law[20]:
        if 11 < k < 21: t -= c * k ** -p; period += t / 18 ** 1.5; ahead.append([20, f"{k + .5:g}", f"{t:.3f}", f"{period:.4f}"])
    write(AHEAD, ["D", "solution", "step_times_n15_from_the_one_before", "Delta"], ahead)
    write(CROSS, ["k", "D_solved", "D_law", "x_solved", "x_law", "law_miss_percent"],
          [[k, f"{a:.2f}" if a else "", f"{b:.2f}" if b else "", f"{(k + .5) / (a - 2):.4f}" if a else "", f"{(k + .5) / (b - 2):.4f}" if b else "", f"{100 * (b / a - 1):.1f}" if a and b else ""]
           for k, a, b in crossings()])


def check():
    bad = 0

    def say(ok, text): nonlocal bad; bad += not ok; print("ok  " if ok else "FAIL", text)
    t = solved_steps(MUT)[20.0]; i = min(range(len(t)), key=lambda j: t[j][1])
    say(0 < i < len(t) - 1, f"D 20, solved: the least step {t[i][1]:.4f} is that from solution {t[i][0] - .5:g} to the next, list {t[0][0] - .5:g} to {t[-1][0] - .5:g}")
    L = law_steps([30], list(range(2, 12)))[30]; L = [(k, 16 + k ** -2) for k, _ in L] if MUT == "limit" else L; v = S.limit([k for k, _ in L], [t for _, t in L])
    say(v[0] == "ok" and 16 - v[1] > 20 * v[2], f"D 30, the law's own steps 2 to 11: accepted limit {v[1]:.3f} +- {v[2]:.3f}, the law's limit is 16")
    c, p, body = gaps(MUT); far = max((abs(m), D, k) for D, k, *_, m in body if 9 <= D <= 24 and k > 4)
    say(far[0] < 1, f"gap {c:.2f} (k + 1/2)^-{p:.3f} fitted at D 20: the steps from k = 4 at D 9 to 24 within {far[0]:.2f} % (D {far[1]:g}, k {far[2] - .5:g})")
    P = sorted((float(r["k_over_n"]), float(r["F"])) for r in rows(HERE + "/data/limit_curve.csv")); s = float(CubicSpline(*zip(*P))(18.0, 1))
    say(abs(s - 16) < .05, f"slope of the limit curve at k/n = 18: {s:.3f}")
    m = [(k, 100 * (b / a - 1) if a and b else 99.0) for k, a, b in crossings([3, 5, 7, 10])]
    say(all(0 < q < p for (_, p), (_, q) in zip(m, m[1:])) and m[-1][1] < 5, "crossing of k and k + 1, the law's D less the solved one: " + ", ".join(f"k {k} {v:+.1f} %" for k, v in m))
    sys.exit(bool(bad))


def plot():
    import data_graphs as G
    color = {11: G.SERIES[1], 14: G.SERIES[3], 20: G.SERIES[2], 28: G.SERIES[0]}; R, Q = rows(STEPS), rows(GAP); W, x, w, h = 900, 84, 620, 300
    fit = [(math.log(float(r["k_mid"])), math.log(float(r["gap"]))) for r in Q if r["D"] == "20" and float(r["k_mid"]) > 3]; q, a = np.polyfit(*np.array(fit).T, 1); gap = lambda k: math.exp(a) * k ** q
    dot = lambda u, v, c, tip, r=5.5: svg.add(f'<circle cx="{u:.1f}" cy="{v:.1f}" r="{r}" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.5"><title>{tip}</title></circle>')

    def path(p, c, tip, dash=""):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        svg.add('<path d="M' + " L".join(f"{u:.1f},{v:.1f}" for u, v in p) + f'" fill="none" stroke="{c}" stroke-width="2"{d}><title>{tip}</title></path>')
    svg = G.Svg(W); svg.text(24, 30, "The step from one solution's period to the next heads for 16", size=17, weight="bold")
    svg.text(24, 52, "Dots: solved. Lines: the scaling law, less one curve that is fitted at D = 20 only. Dashed: forecast, not solved.", size=12.5)
    lo, hi, y = 13.0, 16.2, 84; xm, ym = G.axes(svg, x, y, w, h, (2, 100, "log"), (lo, hi), "solution's number k", "step from k to k + 1, times (D \u2212 2)^(3/2)")
    svg.line(x, ym(16), x + w, ym(16), G.INK, 1.6); svg.text(x + w + 12, ym(16) + 4, "16: limit of the scaling law", size=12)
    for D, c in color.items():
        p = [(k, t - gap(k)) for k, t in ((float(r["k_mid"]), float(r["step_times_n15"])) for r in R if r["from"] == "law" and int(r["D"]) == D) if k > 3]; own = [r for r in R if r["from"] == "solved" and int(r["D"]) == D]
        end = max(float(r["k_mid"]) for r in own); path([(xm(k), ym(t)) for k, t in p if k <= end and lo <= t <= hi], c, f"D {D}, law less the fitted curve"); path([(xm(k), ym(t)) for k, t in p if k >= end and lo <= t <= hi], c, f"D {D}, forecast", "6 5")
        for r in own:
            k, t = float(r["k_mid"]), float(r["step_times_n15"])
            if lo <= t <= hi: dot(xm(k), ym(t), c, f"D {D}, from solution {k - .5:g} to {k + .5:g}: {t}")
    for j, (D, c) in enumerate(color.items()):
        yy = y + 120 + 24 * j; svg.line(x + w + 12, yy, x + w + 36, yy, c, 2); dot(x + w + 24, yy, c, f"D = {D}"); svg.text(x + w + 44, yy + 4, f"D = {D}" + (" (fitted)" if D == 20 else ""), size=12.5)
    y2 = y + h + 104; svg.text(24, y2 - 28, "The scaling law's excess is nearly the same at D 11 to 28 and dies out", size=15, weight="bold")
    xm, ym = G.axes(svg, x, y2, w, 230, (2, 100, "log"), (0.05, 6, "log"), "solution's number k", "scaling law less solved step")
    for j, (D, c) in enumerate(color.items()):
        for r in Q:
            if r["D"] == str(D): dot(xm(float(r["k_mid"]) * (1 + .012 * (j - 1.5))), ym(float(r["gap"])), c, f"D {D}, k {float(r['k_mid']) - .5:g}: {r['gap']}", 4.5)
    path([(xm(k), ym(gap(k))) for k in (3.5, 10.5)], G.INK, "fit at D 20"); path([(xm(k), ym(gap(k))) for k in (10.5, 99.0)], G.INK, "fit at D 20, continued", "6 5")
    svg.text(x + w + 12, y2 + 100, f"line: {math.exp(a):.1f} / (k + \u00bd)^{-q:.2f}", size=12); svg.text(x + w + 12, y2 + 118, "fitted at D = 20", size=12)
    f = G.footnote(svg, ["step_dip.csv, step_dip_gap.csv (step_dip.py)"], None, ["numerical results; the scaling law is formal; the fitted curve is off by up to 1.2 % at D = 28 and 2.8 % at D = 34"], y2 + 230 + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    p = o.get("out", HERE + "/data/step_dip.svg"); open(p, "w").write(svg.finish(f)); print("wrote", p)


if __name__ == "__main__": {"table": table, "check": check, "plot": plot}[next((v for v in sys.argv[1:] if not v.startswith("--")), "check")]()
