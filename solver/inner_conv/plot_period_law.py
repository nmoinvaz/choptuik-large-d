#!/usr/bin/env python3
"""plot_period_law.py: Delta sqrt(D - 2) against k/(D - 2) for the solved periods, the law of limit_next.py for the same solutions, and the curve of limit_curve.py that they
tend to for high solutions (notes/EVEN_SPACING.md, section 7).

    python3 solver/inner_conv/plot_period_law.py [--out=FILE] [--test=FILE]     the graph data/period_law.svg
Solved points: hp/data/solutions_all_D.csv; those of the solutions 15 to 50, solved after their forecasts were stored, data/limit_walk_points.csv."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../../hp"]
import data_graphs as G
import limit_curve as L
import limit_next as N

SHOW = {3: G.SERIES[1], 5: G.SERIES[0], 11: G.SERIES[6]}; TEST = {15: G.SERIES[7], 30: G.SERIES[4], 50: G.SERIES[5]}
X0, X1, Y0, Y1 = 0.005, 1.0, 5.0, 45.0
o = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))


def main():
    rows = N.solved(); test = {}
    for r in csv.DictReader(open(o.get("test", HERE + "/data/limit_walk_points.csv"))): test.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r["Delta"])
    svg = G.Svg(860); svg.text(24, 30, "The periods of high solutions tend to one curve", size=17, weight="bold")
    svg.text(24, 52, "Period times \u221a(D \u2212 2), against the solution's number over D \u2212 2. Dots are solved periods.", size=12.5, fill=G.INK_SOFT)
    svg.text(24, 70, "Thin lines are the law, which uses solves at infinite D only. The thick line is its limit for high solutions.", size=12.5, fill=G.INK_SOFT)
    x, y, w, h = 78, 96, 640, 420; xm, ym = G.axes(svg, x, y, w, h, (X0, X1, "log"), (Y0, Y1), "solution's number / (D \u2212 2)", "period \u00d7 \u221a(D \u2212 2)")

    def path(pts, c, width, tip):
        p = [(xm(a), ym(b)) for a, b in pts if X0 <= a <= X1 and Y0 <= b <= Y1]; svg.add('<path d="M' + " L".join(f"{a:.1f},{b:.1f}" for a, b in p) + f'" fill="none" stroke="{c}" stroke-width="{width}"><title>{tip}</title></path>'); return p
    P = L.spline(L.curve()); xs = [X0 * (X1 / X0) ** (i / 160) for i in range(161)]; path([(a, float(P(a))) for a in xs], G.INK, 3.5, "limit for high solutions")
    yy = y + 6; svg.line(x + w + 14, yy, x + w + 36, yy, G.INK, 3.5); svg.text(x + w + 42, yy + 4, "limit", size=12)
    for k, c in {**SHOW, **TEST}.items():
        T = N.periods(k, [k / a + 2 for a in xs[::4]]); path([(k / (D - 2), d * math.sqrt(D - 2)) for D, d in T.items()], c, 1.4, f"law, solution {k}")
        S = (rows if k in SHOW else test).get(k, {}); last = -9
        for D, d in sorted(S.items()):
            a, b = k / (D - 2), d * math.sqrt(D - 2)
            if X0 <= a <= X1 and Y0 <= b <= Y1 and abs(xm(a) - last) > 9: last = xm(a); svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(b):.1f}" r="4" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.2"><title>solution {k}, D {D:g}: period {d:.6f}</title></circle>')
        yy += 22; svg.line(x + w + 14, yy, x + w + 36, yy, c, 1.4); svg.add(f'<circle cx="{x + w + 25}" cy="{yy}" r="4" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.2"/>'); svg.text(x + w + 42, yy + 4, f"solution {k}", size=12)
    f = G.footnote(svg, ["solver/inner_conv/plot_period_law.py names the tables and programs"], None,
                   ["numerical results; the law is formal and takes two small terms from the solves at infinite D"], y + h + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    p = o.get("out", HERE + "/data/period_law.svg"); open(p, "w").write(svg.finish(f)); print("wrote", p)


if __name__ == "__main__": main()
