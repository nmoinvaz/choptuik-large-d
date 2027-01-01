#!/usr/bin/env python3
"""phase_split.py: the phase that the scaling law leaves over at finite D is a sum of two logarithms (#1326, notes/PHASE_LEFT.md).

limit_next.py has the periods from two conditions, size and phase, and carries what is left of each from D = infinity to finite D: the size by the solution's
number k, the phase as a function b(omega).  Here the phase left over is read off the solved periods instead, with the size as before, and compared with
b = c0 + c1 ln(D - 2) + c2 ln k.

    phase_split.py table                    data/phase_split.csv: at each solved (k, D), k 3 to 11, D 4 to 50, the phase b that gives the solved period, the
                                            period's miss with limit_next.py's b(omega) and with the three numbers fitted at D 14 and 20 only
    phase_split.py check [--mutate=phase|swap|plant]   exit 1 unless the three numbers give the periods at the D that are not in the fit, 9 to 34, within 0.25 % for solutions 4 to 11 and 0.5 % for solution 3, and a
                                            planted sum of logarithms comes back.  phase: limit_next.py's own b; swap: ln k and ln(D - 2) exchanged; plant: the
                                            planted phase gets a term ln k ln(D - 2)
    phase_split.py size [--write] [--mutate=size]   is the size left over the one of D = infinity?  At a solved point omega is known, so a size a gives the shape
                                            and the shape the phase, with no march from D = infinity.  For a = f a_k, a_k + c and a_k + c ln((D - 2)/18) the scatter
                                            of the phase about c0 + c1 ln(D - 2) + c2 ln k, k 4 to 11, D 9 to 34: data/phase_split_size.csv.  Exits 1 unless the
                                            least scatter of each row is at the a_k of D = infinity, within 0.02, 0.1 and 0.05 (size: a_k taken 10 % too large)
    phase_split.py plot [--out=FILE]        the graph data/phase_split.svg
    phase_split.py plot_size [--out=FILE]   the graph data/phase_split_size.svg
Two minutes for table."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../../hp"]
o = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); MUT = o.get("mutate", "")
sys.argv = [v for v in sys.argv if not v.startswith("--mutate=")]
import limit_next as N  # noqa: E402

DS, KS, FIT = [4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 20, 24, 28, 34, 40, 50], range(3, 12), (14, 20)
TABLE = HERE + "/data/phase_split.csv"


def period_at(rows, k, D):
    near = min(rows[k], key=lambda v: abs(v - D)); return rows[k][near] if abs(near - D) < 1e-6 else None


def phase_of(k, D, want, guess):
    """the phase left over with which the law gives the period `want`"""
    a, fa, b = guess, None, guess + 0.02
    value = lambda p: N.periods(k, [float(D)], phase=lambda w: p).get(float(D), float("nan")) - want
    fa = value(a)
    for _ in range(8):
        fb = value(b)
        if not math.isfinite(fb) or fb == fa or abs(fb) < 1e-11 * want: break
        a, fa, b = b, fb, b - fb * (b - a) / (fb - fa)
    return b if math.isfinite(fb) and abs(fb) < 1e-8 * want else float("nan")


def fit(points):
    """c0, c1, c2 by least squares from (k, D, b)"""
    k, D, b = (np.array(v, float) for v in zip(*points)); A = np.column_stack([np.ones_like(k), np.log(D - 2), np.log(k)]); return np.linalg.lstsq(A, b, rcond=None)[0]


def formula(c, k, D): return c[0] + c[1] * math.log(k if MUT == "swap" else D - 2) + c[2] * math.log(D - 2 if MUT == "swap" else k)


def solved_points(Ds=DS):
    rows = N.solved(); return [(k, D, v) for D in Ds for k in KS if k in rows and (v := period_at(rows, k, D))]


def table():
    points = solved_points(); got = []
    for k, D, v in points: got.append((k, D, phase_of(k, D, v, -1.18 + .30 * math.log(D - 2) - .47 * math.log(k))))
    c = fit([p for p in got if p[1] in FIT]); print("fit at D 14 and 20:", " ".join(f"{v:+.4f}" for v in c))
    with open(TABLE, "w", newline="") as f:
        q = csv.writer(f, lineterminator="\n"); q.writerow(["k", "D", "period", "phase_left", "fit", "miss_percent_before", "miss_percent_fit"])
        for (k, D, v), (_, _, b) in zip(points, got):
            old = N.periods(k, [float(D)]).get(float(D)); new = N.periods(k, [float(D)], phase=lambda w: formula(c, k, D)).get(float(D))
            q.writerow([k, D, f"{v:.9f}", f"{b:.5f}", f"{formula(c, k, D):.5f}", f"{100 * (old / v - 1):.3f}" if old else "", f"{100 * (new / v - 1):.3f}" if new else ""])
    print("wrote data/phase_split.csv", len(points), "points")


def check():
    bad = 0
    R = list(csv.DictReader(open(TABLE))); got = [(int(r["k"]), int(r["D"]), float(r["phase_left"])) for r in R]
    plant = lambda k, D: -1 + .3 * math.log(D - 2) - .5 * math.log(k) + (.05 * math.log(k) * math.log(D - 2) if MUT == "plant" else 0)
    c = fit([(k, D, plant(k, D)) for k, D, _ in got if D in FIT]); far = max(abs(formula(c, k, D) - plant(k, D)) for k, D, _ in got)
    ok = far < 1e-9; bad += not ok; print("ok  " if ok else "FAIL", f"planted sum of logarithms comes back to {far:.1e}")
    c = fit([p for p in got if p[1] in FIT]); print("fitted at D 14 and 20:", " ".join(f"{v:+.4f}" for v in c)); worst = {True: (0, 0, 0), False: (0, 0, 0)}
    for k, D, v in solved_points([9, 11, 16, 24, 34]):
        new = N.periods(k, [float(D)], **({} if MUT == "phase" else {"phase": lambda w: formula(c, k, D)})).get(float(D), float("nan")); worst[k > 3] = max(worst[k > 3], (abs(100 * (new / v - 1)) if math.isfinite(new) else 1e9, k, D))
    for high, bar in ((True, .25), (False, .5)):
        m = worst[high]; ok = m[0] < bar; bad += not ok
        print("ok  " if ok else "FAIL", "solutions 4 to 11" if high else "solution 3", f"at D 9, 11, 16, 24 and 34, none of them fitted: largest miss of the period {m[0]:.3f} % (solution {m[1]}, D {m[2]}), bar {bar} %")
    sys.exit(bool(bad))


SIZES = HERE + "/data/phase_split_size.csv"
SCANS = {"factor": (1.0, .02, [.8, .85, .9, .925, .95, .975, 1, 1.025, 1.05, 1.075, 1.1, 1.15, 1.2]), "shift": (0.0, .1, [-.8, -.6, -.4, -.3, -.2, -.1, 0, .1, .2, .3, .4, .6, .8]),
         "drift": (0.0, .05, [-.4, -.3, -.2, -.15, -.1, -.05, 0, .05, .1, .15, .2, .3, .4])}


def size():
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    P = [(k, D, 2 * math.pi / v) for k, D, v in solved_points([9, 11, 14, 16, 20, 24, 28, 34]) if k > 3]; T = np.geomspace(1e-5, .3, 45); grid = []
    for k, D, w in P: grid.append([N.balance(w, D - 2., t).real for t in T])

    def phase(i, a):
        k, D, w = P[i]; y = np.array(grid[i]) - a; j = [j for j in range(len(T) - 1) if y[j] * y[j + 1] <= 0]
        if not j: return float("nan")
        j = min(j, key=lambda j: abs(math.log(T[j] / N.STATES[k][1]))); u = brentq(lambda u: N.balance(w, D - 2., math.exp(u)).real - a, math.log(T[j]), math.log(T[j + 1]))
        return N.balance(w, D - 2., math.exp(u)).imag / 2 / math.pi - k
    k, D = np.array([p[0] for p in P], float), np.array([p[1] for p in P], float); own = np.array([N.SIZE[p[0]] for p in P]) * (1.1 if MUT == "size" else 1); A = np.column_stack([np.ones_like(k), np.log(D - 2), np.log(k)])
    change = {"factor": lambda c: c * own, "shift": lambda c: own + c, "drift": lambda c: own + c * np.log((D - 2) / 18)}; out, bad = [], 0
    for name, (want, bar, values) in SCANS.items():
        rms = []
        for c in values:
            a = change[name](c); b = np.array([phase(i, a[i]) for i in range(len(P))]); m = np.isfinite(b); q = np.linalg.lstsq(A[m], b[m], rcond=None)[0]; r = b[m] - A[m] @ q; rms.append(float(np.sqrt((r * r).mean())))
            out.append([name, c, f"{rms[-1]:.5f}", int(m.sum()), f"{q[1]:+.3f}", f"{q[2]:+.3f}"])
        j = min(range(1, len(values) - 1), key=lambda j: rms[j]); s = CubicSpline(values, rms); x = np.linspace(values[j - 1], values[j + 1], 401); least = float(x[np.argmin(s(x))]); ok = abs(least - want) < bar; bad += not ok
        print("ok  " if ok else "FAIL", f"{name}: least scatter {s(least):.4f} at {least:+.3f}, the size of D = infinity is {want:+.0f}, bar {bar}; scatter at the ends {rms[0]:.3f} and {rms[-1]:.3f}")
    if "write" in o and not MUT:
        with open(SIZES, "w", newline="") as f: q = csv.writer(f, lineterminator="\n"); q.writerow(["change", "value", "scatter", "points", "factor_ln_n", "factor_ln_k"]); q.writerows(out)
    sys.exit(bool(bad))


def plot_size():
    import data_graphs as G
    R = list(csv.DictReader(open(SIZES))); svg = G.Svg(1000); svg.text(24, 30, "At D = 9 to 34 each solution still has the number that it has at D = infinity", size=17, weight="bold", fill=G.INK)
    svg.text(24, 52, "The size left over in the scaling law, changed on purpose in three ways. The lower the curve, the better the solved periods fit.", size=12.5)
    svg.text(24, 70, "White line: the value that the solution has at D = infinity. Nothing forces the lowest point to lie there.", size=12.5)
    label = {"factor": "size, multiplied by", "shift": "size, plus", "drift": "size, plus this times ln((D \u2212 2)/18)"}; y, w, h = 104, 252, 270
    for i, (name, (want, _, values)) in enumerate(SCANS.items()):
        x = 72 + 314 * i; c = G.SERIES[i]; q = [(float(r["value"]), float(r["scatter"])) for r in R if r["change"] == name]; top = .05
        xm, ym = G.axes(svg, x, y, w, h, (values[0], values[-1]), (0, top), label[name], "scatter of the phase, in turns" if i == 0 else "scatter", yfmt=lambda v: f"{v:.2f}")
        svg.line(xm(want), y, xm(want), y + h, G.INK, 1.6)
        q = [p for p in q if p[1] <= top]; svg.add('<path d="M' + " L".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in q) + f'" fill="none" stroke="{c}" stroke-width="2"/>')
        for a, b in q: svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(b):.1f}" r="5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.3"><title>{label[name]} {a:g}: scatter {b}</title></circle>')
    f = G.footnote(svg, ["phase_split_size.csv (phase_split.py size)"], None, ["solutions 4 to 11, D 9 to 34, numerical evidence; the scaling law is formal"], y + h + 58, "https://github.com/nmoinvaz/choptuik-large-d")
    p = o.get("out", HERE + "/data/phase_split_size.svg"); open(p, "w").write(svg.finish(f)); print("wrote", p)


def plot():
    import data_graphs as G
    from solution_colors import ramp
    R = [r for r in csv.DictReader(open(TABLE)) if r["phase_left"] != "nan"]; C = ramp(list(range(1, 12))); W, w, h = 1000, 400, 300; svg = G.Svg(W)
    svg.text(24, 30, "The phase missing from the scaling law is a sum of two logarithms", size=17, weight="bold", fill=G.INK)
    svg.text(24, 52, "Left: the phase that gives the solved period, one color for each solution. Lines: a + b ln(D \u2212 2) + c ln k, fitted at D = 14 and 20 only.", size=12.5)
    svg.text(24, 70, "Right: the law's miss of the period with these three numbers (dots) and before (crosses).", size=12.5)
    c = fit([(int(r["k"]), int(r["D"]), float(r["phase_left"])) for r in R if int(r["D"]) in FIT]); y = 128; x = 72
    for j, k in enumerate(KS): svg.add(f'<circle cx="{30 + 88 * j}" cy="96" r="6" fill="{C[k]}"/>'); svg.text(41 + 88 * j, 100, f"k = {k}", size=12.5)
    xm, ym = G.axes(svg, x, y, w, h, (1.8, 52, "log"), (-1.6, -0.5), "D \u2212 2", "phase left over, in turns")
    for D in FIT: svg.add(f'<path d="M{xm(D - 2):.1f},{y} L{xm(D - 2):.1f},{y + h}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="3 4"><title>D = {D}: fitted here</title></path>')
    for k in KS:
        own = [r for r in R if int(r["k"]) == k]; n = [int(r["D"]) - 2 for r in own]
        line = [(xm(v), ym(c[0] + c[1] * math.log(v) + c[2] * math.log(k))) for v in np.geomspace(min(n), max(n), 30)]; line = [p for p in line if y <= p[1] <= y + h]
        svg.add('<path d="M' + " L".join(f"{a:.1f},{b:.1f}" for a, b in line) + f'" fill="none" stroke="{C[k]}" stroke-width="1.6"/>')
        for r in own:
            b = float(r["phase_left"])
            if -1.6 <= b <= -.5: svg.add(f'<circle cx="{xm(int(r["D"]) - 2):.1f}" cy="{ym(b):.1f}" r="5" fill="{C[k]}" stroke="{G.SURFACE}" stroke-width="1.2"><title>solution {k}, D {r["D"]}: phase {b}</title></circle>')
    svg.text(xm(12) - 4, y + h - 8, "fitted", size=11.5, anchor="end")
    x = 568; xm, ym = G.axes(svg, x, y, w, h, (1.8, 52, "log"), (0.001, 100, "log"), "D \u2212 2", "miss of the period (%)")
    for r in R:
        k, n = int(r["k"]), int(r["D"]) - 2
        for name, mark in (("miss_percent_before", 0), ("miss_percent_fit", 1)):
            if not r[name]: continue
            v = max(abs(float(r[name])), .00101); u, t = xm(n), ym(v); tip = f"<title>solution {k}, D {r['D']}: {r[name]} %, {'three numbers' if mark else 'before'}</title>"
            if mark: svg.add(f'<circle cx="{u:.1f}" cy="{t:.1f}" r="5" fill="{C[k]}" stroke="{G.SURFACE}" stroke-width="1.2">{tip}</circle>')
            else: svg.add(f'<path d="M{u - 4:.1f},{t - 4:.1f} L{u + 4:.1f},{t + 4:.1f} M{u - 4:.1f},{t + 4:.1f} L{u + 4:.1f},{t - 4:.1f}" stroke="{C[k]}" stroke-width="1.8" fill="none">{tip}</path>')
    f = G.footnote(svg, ["phase_split.csv (phase_split.py)"], None, ["numerical evidence; the scaling law is formal, and the two logarithms are fitted, not derived"], y + h + 58, "https://github.com/nmoinvaz/choptuik-large-d")
    p = o.get("out", HERE + "/data/phase_split.svg"); open(p, "w").write(svg.finish(f)); print("wrote", p)


if __name__ == "__main__": {"table": table, "check": check, "size": size, "plot": plot, "plot_size": plot_size}[next((v for v in sys.argv[1:] if not v.startswith("--")), "check")]()
