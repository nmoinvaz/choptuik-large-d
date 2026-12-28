#!/usr/bin/env python3
"""even_steps.svg: at a fixed low D the periods of the echoing solutions go up in even steps, and solution 1 leaves the line (#1326; notes/PERIOD_ALL.md 8).

    python3 solver/newmath/plot_even_steps.py [--mutate=shift]

Top: solved periods at eight dimensions against the solution number, with the straight line through solutions 2 and 3.  Bottom: solution 1 against
that line at every D where 1 is solved; 2 and 3 are read off their five nearest solved points where they are not solved at that D.
Exits 1 when a solution from 4 on lies more than 1.5% off the line at D 5 to 8.  --mutate=shift moves solution 5 by 3%.  Needs numpy."""
import csv, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "hp"))
MUT = "--mutate=shift" in sys.argv; sys.argv = sys.argv[:1]
import data_graphs as G
DS = ("4", "5", "6", "7", "8", "10", "13", "20"); BAR = 1.5
rows = lambda p: list(csv.DictReader(open(os.path.join(ROOT, p), newline="")))


def points():
    """{solution: {D: solved period}}"""
    p = {}
    for r in rows("hp/data/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] not in ("inf", ""): p.setdefault(int(r["solution"]), {})[float(r["D"])] = float(r["Delta"])
    for r in rows("solver/newmath/period_all_unseen.csv"): p.setdefault(int(r["solution"]), {}).setdefault(float(r["D"]), float(r["Delta_solved"]))
    return p


def value(p, k, D):
    """solved at this D, else read off the five nearest solved points of the solution (polynomial in ln(D - 3)); None below its lowest"""
    if D < min(p[k]) * (1 - 1e-12): return None
    v = p[k].get(D)
    if v is None:
        q = sorted(p[k], key=lambda d: abs(math.log((d - 3) / (D - 3))))[:5]; t = [math.log(d - 3) for d in q]; x = math.log(D - 3)
        v = sum(p[k][d] * math.prod((x - b) / (a - b) for b in t if b != a) for d, a in zip(q, t))
    return v * 1.03 if MUT and k == 5 else v


def main():
    p = points(); svg = G.Svg(1000, surface="#ffffff"); bad = 0
    cols = [G.SERIES[i] for i in (7, 1, 3, 5, 2, 0, 6, 8)]
    y = G.caption(svg, 16, 26, "At low D the solutions go up in even steps", "One row of dots per number of dimensions D. The lines go through solutions 2 and 3 and are carried on straight.")
    X, Y = G.axes(svg, 70, y + 24, 840, 470, (0.6, 9.4), (0, 14), "solution number", "echo period Δ", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "", yfmt=lambda v: f"{v:g}")
    print("| D | step from 2 to 3 | solution 1 off the line | solutions 4 up, farthest off the line |\n|---|---|---|---|")
    for D, c in zip(DS, cols):
        have = {k: v for k in range(1, 10) if (v := value(p, k, float(D)))}; s = have[3] - have[2]; line = lambda k: have[2] + (k - 2) * s
        end = min(max(have) + 0.35, 9.2); a, b = X(0.75), X(end)
        svg.add(f'<line x1="{a:.1f}" y1="{Y(line(0.75)):.1f}" x2="{b:.1f}" y2="{Y(line(end)):.1f}" stroke="{c}" stroke-width="1.6" stroke-opacity="0.55"/>')
        off = {k: 100 * (v / line(k) - 1) for k, v in have.items()}; far = max((abs(off[k]) for k in off if k > 3), default=0.0)
        if 5 <= float(D) <= 8 and far > BAR: bad += 1; print(f"FAIL D {D}: a solution is {far:.2f}% off the line")
        for k, v in have.items():
            if k > 9: continue
            svg.add(f'<circle cx="{X(k):.1f}" cy="{Y(v):.1f}" r="{6 if k == 1 else 5}" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.2"><title>D {D}, solution {k}: {v:.5f}, {off[k]:+.2f}% off the line</title></circle>')
        svg.text(b + 6, Y(line(end)) + 4, f"D = {D}", size=13, fill=c, weight="bold")
        print(f"| {D} | {s:.4f} | {off[1]:+.2f}% | {far:.2f}% |")
    svg.text(X(1) + 16, Y(0.55), "solution 1 falls below its line at D 4", size=13, fill=G.INK); svg.line(X(1) + 12, Y(0.75), X(1) + 3, Y(3.15), G.INK_SOFT, 1.2)
    y2 = G.caption(svg, 16, y + 600, "Solution 1 follows the steps down to about D 6, then goes its own way", "How far its period is from the line through solutions 2 and 3, in percent. Zero means on the line.")
    pts = [(d, 100 * (v / (2 * b - c) - 1)) for d, v in sorted(p[1].items()) if 3.0017 <= d <= 300 and (b := value(p, 2, d)) and (c := value(p, 3, d))]
    X2, Y2 = G.axes(svg, 70, y2 + 20, 840, 230, (3.05, 300, "log"), (-25, 10), "number of dimensions D", "off the line", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}%")
    svg.line(70, Y2(0), 910, Y2(0), G.INK_SOFT, 1.2); q = [(d, o) for d, o in pts if d >= 3.05 and -25 <= o <= 10]
    svg.add(f'<polyline fill="none" stroke="{G.SERIES[0]}" stroke-width="2.5" points="' + " ".join(f"{X2(d):.1f},{Y2(o):.1f}" for d, o in q) + '"/>')
    for D, c in zip(DS, cols):
        o = min(pts, key=lambda t: abs(t[0] - float(D))); svg.add(f'<circle cx="{X2(o[0]):.1f}" cy="{Y2(o[1]):.1f}" r="5" fill="{c}" stroke="{G.SURFACE}" stroke-width="1.2"><title>D {o[0]:g}: {o[1]:+.2f}%</title></circle>')
    low = min(pts, key=lambda t: t[1] if t[0] > 3.05 else 9); print(f"solution 1 is farthest below its line at D {low[0]:g}: {low[1]:+.1f}%")
    for d in (3.05, 3.2, 3.5, 4.5, 30, 100, 300):
        o = min(pts, key=lambda t: abs(t[0] - d)); print(f"D {o[0]:g}: {o[1]:+.2f}%", end="  ")
    print(); h = G.footnote(svg, ["Numerical; solver/newmath/plot_even_steps.py; hp/data/solutions_all_D.csv"], None, [], y2 + 316, "https://github.com/nmoinvaz/choptuik-large-d")
    if bad: return 1
    print("PASS"); open(os.path.join(HERE, "even_steps.svg"), "w").write(svg.finish(h)); print("wrote even_steps.svg, height", h); return 0


if __name__ == "__main__": sys.exit(main())
