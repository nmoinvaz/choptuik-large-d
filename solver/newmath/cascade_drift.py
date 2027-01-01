#!/usr/bin/env python3
"""cascade_drift.py: the state that data near solutions 2 and 3 reach on their threshold in cascade.py is the homogeneous collapse (#1331, notes/CASCADE.md section 3.7).

By hand.  The flat homogeneous collapse of a massless field in D = n + 2 has a ~ t^(1/(n+1)) and sqrt2 dphi/d ln t = 1/sqrt(n + 1).  On an outgoing light ray
from the center, with y the comoving radius over the conformal time left at the center (0 at the center, 1/2 on the past light cone of the end point),
    X = r/R = 2^(1+1/n) y (1 - y)^(1/n),   abs(r phi_r) = (c (n+1)/n) y/((1 - y) - y/n),   c = 1/sqrt(2 (n + 1)),   abs(grad r)^2 = 1 - (y/(n (1 - y)))^2.
So, in the clock s = -ln R, phi at the center grows with the slope c, the least abs(grad r)^2 is 1 - 1/n^2, on the cone, and the core of cascade.py (the first
grid point with abs(r phi_r) > 1/4) has one place.  A shifted end point grows like exp(n s/(n + 1)), and it is the only growing spherical mode.

    cascade_drift.py check [--mutate=slope|aim|dimension]   the four numbers against the stored ends of two bisections at D = 4, cascade_drift.csv (raw
                                          I1331-cascade-dh370, r2/x2_-1e-3.npz and r2/border_s3.npz, one record every 0.1 in s).  Exits 1 when one is off.
                                          slope: phi 2 % too steep; aim: the two ends from different runs; dimension: n = 3 in the formulas
    cascade_drift.py plot [--out=FILE]    cascade_drift.svg
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
MUT = OPT.get("mutate", "")
N = 3 if MUT == "dimension" else 2
STEADY = {"solution 2, x2 = -1e-3": (10.0, 14.0), "solution 3, threshold": (9.0, 13.5)}


def read():
    runs = {}
    with open(os.path.join(HERE, "cascade_drift.csv")) as f:
        for r in csv.DictReader(f):
            runs.setdefault((r["run"], r["side"]), []).append([float(r[k]) for k in ("s", "H0", "min_grad_r2", "core")])
    return {k: np.array(v).T for k, v in runs.items()}


def core_place(n):
    """X where abs(r phi_r) = 1/4 in the homogeneous collapse"""
    a = 0.25 / ((n + 1) / n / math.sqrt(2 * (n + 1)))
    y = a / (1 + a * (1 + 1 / n))
    return 2 ** (1 + 1 / n) * y * (1 - y) ** (1 / n)


def parting(runs, name, n_s=200):
    """growth rate of the difference of least abs(grad r)^2 between the two ends of a bisection"""
    lo, hi = runs[name, "lo"], runs[name if MUT != "aim" else next(k for k in STEADY if k != name), "hi"]
    s = np.linspace(*STEADY[name], n_s)
    d = np.abs(np.interp(s, lo[0], lo[2]) - np.interp(s, hi[0], hi[2]))
    return s, d, np.polyfit(s, np.log(d), 1)[0]


def check():
    runs, bad = read(), 0
    for name, (a, b) in STEADY.items():
        for side in ("lo", "hi"):
            s, h, g, core = runs[name, side]
            m = (s >= a) & (s <= b)
            slope = abs(np.polyfit(s[m], h[m], 1)[0]) * (1.02 if MUT == "slope" else 1)
            tests = [("slope of phi at the center", slope, 1 / math.sqrt(2 * (N + 1)), 2e-3), ("least |grad r|^2", float(g[m].mean()), 1 - 1 / N ** 2, 2e-3)]
            tests.append(("core, the next grid point", float(core[m].mean()), core_place(N), 2e-2))
            for what, got, want, bar in tests:
                ok = abs(got - want) < bar
                bad += not ok
                print("ok  " if ok else "FAIL", f"{name}, {side}: {what} {got:.5f}, homogeneous collapse {want:.5f}, bar {bar}")
        rate = parting(runs, name)[2]
        ok = abs(rate - N / (N + 1)) < 5e-3
        bad += not ok
        print("ok  " if ok else "FAIL", f"{name}: the two ends part at the rate {rate:.4f}, a shifted end point {N / (N + 1):.4f}, bar 0.005")
    print("FAIL" if bad else "PASS")
    return int(bool(bad))


def plot():
    sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
    import data_graphs as G
    from solution_colors import ramp
    runs, c = read(), ramp([1, 2, 3, 4, 5])
    color = {"solution 2, x2 = -1e-3": c[2], "solution 3, threshold": c[3]}
    label = {"solution 2, x2 = -1e-3": "started near solution 2", "solution 3, threshold": "started near solution 3"}
    svg = G.Svg(1000)
    svg.text(24, 30, "Tuned in one number, a collapse near solution 2 or 3 runs onto the homogeneous collapse", size=17, weight="bold", fill=G.INK)
    svg.text(24, 52, "D = 4. White lines: the homogeneous collapse, calculated, nothing fitted. The clock is \u2212ln of the light cone's radius.", size=12.5)
    x0 = 24
    for name in color:
        svg.add(f'<circle cx="{x0 + 6}" cy="74" r="6" fill="{color[name]}"/>')
        svg.text(x0 + 18, 78, label[name], size=12.5, fill=G.INK)
        x0 += 200
    y, w, h = 112, 250, 280

    def dots(xm, ym, s, v, col, lo, hi, tip):
        for a, b in zip(s, v):
            if lo <= b <= hi:
                svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(b):.1f}" r="3.6" fill="{col}" stroke="{G.SURFACE}" stroke-width="0.8"><title>{tip}: {a:.1f}, {b:.5g}</title></circle>')
    xm, ym = G.axes(svg, 72, y, w, h, (0, 16), (0.3, 1.0), "clock", "least |grad r|\u00b2 (0 at a horizon)")
    for name in color:
        s, _, g, _ = runs[name, "lo"]
        dots(xm, ym, s[(s < 16)][::2], g[(s < 16)][::2], color[name], .3, 1, label[name])
    svg.line(72, ym(.75), 72 + w, ym(.75), G.INK, 1.6)
    svg.text(72 + w - 4, ym(.75) - 8, "3/4", size=12.5, fill=G.INK, anchor="end")
    xm, ym = G.axes(svg, 400, y, w, h, (0, 16), (-5, 9), "clock", "field at the center")
    for name in color:
        s, v, _, _ = runs[name, "lo"]
        sign = 1 if v[(s > 9) & (s < 13)].mean() > v[(s > 5) & (s < 8)].mean() else -1
        m = s < 16
        dots(xm, ym, s[m][::2], sign * v[m][::2], color[name], -5, 9, label[name])
        q = (s > 9.5) & (s < 13.5)
        b = float((sign * v[q] - s[q] / math.sqrt(6)).mean())
        svg.line(xm(7), ym(7 / math.sqrt(6) + b), xm(16), ym(min(16 / math.sqrt(6) + b, 9)), G.INK, 1.6)
    svg.text(xm(15.6), ym(-3.9), "slope 1/\u221a6", size=12.5, fill=G.INK, anchor="end")
    xm, ym = G.axes(svg, 728, y, w, h, (8, 15), (2e-5, 1e-2, "log"), "clock", "gap between two nearly equal runs", yfmt=lambda v: f"{v:.0e}")
    for name in color:
        lo, hi = runs[name, "lo"], runs[name, "hi"]
        s = np.arange(8.2, 15, .2)
        d = np.abs(np.interp(s, lo[0], lo[2]) - np.interp(s, hi[0], hi[2]))
        dots(xm, ym, s, d, color[name], 2e-5, 1e-2, label[name])
        m = (s > 10) & (s < 13)
        b = float(np.mean(np.log(d[m]) - 2 / 3 * s[m]))
        svg.line(xm(8), ym(max(math.exp(2 / 3 * 8 + b), 2e-5)), xm(15), ym(min(math.exp(2 / 3 * 15 + b), 1e-2)), G.INK, 1.4)
    svg.text(xm(14.8), ym(3.4e-5), "slope 2/3", size=12.5, fill=G.INK, anchor="end")
    f = G.footnote(svg, ["cascade_drift.csv (cascade_drift.py), raw I1331-cascade-dh370"], None, ["numerical evidence, one program"], y + h + 58, "https://github.com/nmoinvaz/choptuik-large-d")
    p = OPT.get("out", os.path.join(HERE, "cascade_drift.svg"))
    with open(p, "w") as q:
        q.write(svg.finish(f))
    print("wrote", p)
    return 0


if __name__ == "__main__":
    sys.exit({"check": check, "plot": plot}[next((a for a in sys.argv[1:] if not a.startswith("--")), "check")]())
