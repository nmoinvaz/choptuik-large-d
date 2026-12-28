#!/usr/bin/env python3
"""step_scaling.py: do the periods follow Delta(k, D) = n^(-1/2) F(k/n), n = D - 2, up to a correction of relative size 1/sqrt(k)?  (notes/EVEN_SPACING.md, section 6)

    python3 solver/inner_conv/step_scaling.py [--out=FILE]      the graph data/step_scaling.svg and its table
    python3 solver/inner_conv/step_scaling.py misses [--rival=power|ratio]   misses of solutions 3 and 4 when F and the correction are fitted to 5-11.
        Exit 1 above 2%, the bar set before the first run.  Solution 3 misses it (3.4%).  Rivals: n^(-1/4) for n^(-1/2), k/sqrt(n) for k/n
Reads hp/data/solutions_all_D.csv (rows graded solved)."""
import csv
import math
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, f"{ROOT}/hp")
XS = (0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)


def periods():
    R, S = {}, {}
    for r in csv.DictReader(open(f"{ROOT}/hp/data/solutions_all_D.csv")):
        if r["best"] == "1" and r["D"] != "inf" and r["grade"] == "solved" and float(r["D"]) > 5: R.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r["Delta"])
    for k, d in R.items():
        keep = []
        for D in sorted(d):
            if not keep or math.log((D - 2) / (keep[-1] - 2)) > 0.02: keep.append(D)
        S[k] = (keep[0], keep[-1], CubicSpline(np.log(np.array(keep) - 2), [d[D] for D in keep]))
    return S


def at(S, k, D): return float(S[k][2](math.log(D - 2)))
def inside(S, k, D): return S[k][0] <= D <= S[k][1]


def misses(S, rival):
    p, r = (0.25 if rival == "power" else 0.5), (0.5 if rival == "ratio" else 1.0); worst = 0
    for x in XS:
        x = x * 8 ** (1 - r) if r != 1 else x                                            # the same dimension at solution 8
        v = {k: at(S, k, (k / x) ** (1 / r) + 2) * (k / x) ** (p / r) for k in range(3, 12) if inside(S, k, (k / x) ** (1 / r) + 2)}; use = [k for k in v if k >= 5]
        if len(use) < 4 or 4 not in v: print(f"k/n^{r:g} {x:.3f}: too few solutions in range"); continue
        (F, G), *_ = np.linalg.lstsq(np.array([[1, k ** -0.5] for k in use]), np.array([v[k] for k in use]), rcond=None); miss = {k: v[k] / (F + G * k ** -0.5) - 1 for k in v}
        worst = max(worst, *(abs(miss[k]) for k in miss if k < 5)); print(f"k/n^{r:g} {x:.3f}: F {F:7.3f} correction {G:+7.2f}/sqrt(k); misses " + " ".join(f"{k}: {100 * m:+.2f}%" for k, m in miss.items()))
    print(f"largest miss of solutions 3 and 4: {100 * worst:.2f}%"); return worst


def steps(S):
    out = {}
    for k in range(3, 11):
        lo, hi = max(S[k][0], S[k + 1][0]), min(S[k][1], S[k + 1][1]); row = []
        for n in np.exp(np.linspace(math.log(lo - 2), math.log(min(hi - 2, (k + .5) / 0.03)), 160)): row.append(((k + .5) / n, (at(S, k + 1, n + 2) - at(S, k, n + 2)) * n ** 1.5))
        out[k] = row
    return out


if __name__ == "__main__":
    S = periods(); o = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if "misses" in sys.argv: sys.exit(0 if misses(S, o.get("rival")) < 0.02 else 1)
    cross = [brentq(lambda D: at(S, k + 1, D) - at(S, k, D), 30, 130) for k in range(1, 11)]
    print("crossings D", [round(c, 1) for c in cross], "rise", [round(b - a, 2) for a, b in zip(cross, cross[1:])]); print("(k + 1/2)/n there", [round((k + .5) / (c - 2), 4) for k, c in zip(range(1, 11), cross)])
    st = steps(S)
    for x in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9): print(x, " ".join(f"{k}->{k + 1} {np.interp(x, [t[0] for t in r[::-1]], [t[1] for t in r[::-1]]):.2f}" for k, r in st.items() if r[-1][0] <= x <= r[0][0]))
    import data_graphs as G
    svg = G.Svg(860); svg.text(24, 30, "The steps between neighboring periods level off", size=17, weight="bold"); svg.text(24, 52, "Step from solution k to k + 1, times (D - 2)^1.5. It levels off near 15.3 here, and tends to 16 far to the right.", size=12.5, fill=G.INK_SOFT)
    svg.text(24, 70, "Below zero the higher solution has the shorter period: neighbors cross at the zero line.", size=12.5, fill=G.INK_SOFT)
    x, y, w, h = 78, 96, 700, 380; xm, ym = G.axes(svg, x, y, w, h, (0.03, 1.0, "log"), (-20, 20), "(k + 1/2) / (D - 2)", "step of the period \u00d7 (D \u2212 2)^1.5")
    svg.line(x, ym(0), x + w, ym(0), G.INK_SOFT, 1.2); svg.line(x, ym(15.3), x + w, ym(15.3), G.INK_SOFT, 1); svg.text(x + 8, ym(15.3) - 7, "15.3", size=12, fill=G.INK_SOFT)
    for i, (k, r) in enumerate(sorted(st.items())):
        pts = [(xm(a), ym(b)) for a, b in r if 0.03 <= a <= 1.0 and -20 <= b <= 20]; c = G.SERIES[i]
        svg.add('<path d="M' + " L".join(f"{a:.1f},{b:.1f}" for a, b in pts) + f'" fill="none" stroke="{c}" stroke-width="2"><title>solutions {k} and {k + 1}</title></path>')
        yy = ym(-16.6 + 1.9 * (7 - i)); svg.line(x + w - 118, yy - 4, x + w - 94, yy - 4, c, 2.5); svg.text(x + w - 88, yy, f"{k} to {k + 1}", size=12)
    f = G.footnote(svg, ["hp/data/solutions_all_D.csv, solved points; solver/inner_conv/step_scaling.py"], None, ["numerical results; the curves are splines through the solved points"], y + h + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    path = o.get("out", f"{HERE}/data/step_scaling.svg"); open(path, "w").write(svg.finish(f)); print("wrote", path)
