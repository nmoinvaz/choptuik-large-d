#!/usr/bin/env python3
"""The echoing solutions near D 45 to 74: the echo period, the period less the first one's, and the strength at the center (#1326).

    python3 plot_ladder.py [TABLE.csv] [--out=data/ladder_solutions.svg]

It has no control of its own: the table it plots is checked by ladder_table.py cross --mutate=swap (exit 1). It prints the crossings and the
echo periods at D 45, 46 and 47, and writes the graph only.

TABLE.csv is ladder_table.py's table (data/ladder_solutions.csv by default). The first solution's period also comes from delta_all.csv,
and its strength and the second one's points above D 48 from second_solution_low.csv. The curves are polynomials in 1/(D - 2) through the five
nearest points, drawn between the lowest and the highest solved D. The table printed gives every pair's meeting point.
"""
import csv
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, SURFACE, Svg, axes, caption, footnote, host_specs, marker  # noqa: E402
from dd_parts import D_exact, total  # noqa: E402
from ladder_table import NAMES, TABLE  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
SHAPE = ["circle", "square", "diamond", "triangle", "cross", "triangle-down", "circle", "square"]
LO, HI, TOP = 44.0, 76.0, 140.0


def value(pts, D, n=5):
    """the polynomial in 1/(D - 2) through the n nearest points"""
    x = lambda d: 1 / (d - 2)  # noqa: E731
    near, out = sorted(pts, key=lambda d: abs(x(d) - x(D)))[:n], 0.0
    for a in near:
        w = pts[a]
        for b in near:
            if b != a:
                w *= (x(D) - x(b)) / (x(a) - x(b))
        out += w
    return out


def load(path):
    """{solution: {D: period}}, {solution: {D: strength}}, from each D's row with the most harmonics on the finest grid"""
    top, period, amp = {}, {}, {}
    for r in csv.DictReader(open(path, newline="")):
        k, v = (r["solution"], float(r["D"])), (int(r["M"]), int(r["released"]))
        if k not in top or v > top[k]:
            top[k] = v
            period.setdefault(k[0], {})[k[1]] = float(r["Delta"])
            amp.setdefault(k[0], {})[k[1]] = float(r["A"])
    for r in csv.DictReader(open(os.path.join(HERE, "data", "delta_all.csv"), newline="")):
        D = float(D_exact(r, r.get("kind") or "direct"))
        if 38 <= D <= TOP:
            period.setdefault("known", {}).setdefault(D, float(total(r)))
    for r in csv.DictReader(open(os.path.join(HERE, "data", "second_solution_low.csv"), newline="")):
        D = float(D_exact(r, r.get("kind") or "direct"))
        if 38 <= D <= TOP:
            period.setdefault("second", {}).setdefault(D, float(r["Delta"]))
            amp.setdefault("second", {}).setdefault(D, float(r["A"]))
            if r["A_known"]:
                amp.setdefault("known", {}).setdefault(D, float(r["A_known"]))
    return period, amp


def crossing(p, q):
    f = lambda D: value(p, D) - value(q, D)  # noqa: E731
    lo, hi = max(min(p), min(q)), min(max(p), max(q))
    grid = [lo + (hi - lo) * i / 120 for i in range(121)]
    for a, b in itertools.pairwise(grid):
        if f(a) * f(b) < 0:
            for _ in range(40):
                m = (a + b) / 2
                a, b = (a, m) if f(a) * f(m) <= 0 else (m, b)
            return a
    return None


def panel(svg, y, h, title, sub, ylabel, names, pts, f, pad, yfmt):
    """one panel: every solution's curve f(name, D) with its solved points; returns the scales and the bottom"""
    curves = {}
    for n in names:
        a, b = max(LO + 0.5, min(pts[n])), min(HI - 1, max(pts[n]))
        curves[n] = [(a + (b - a) * i / 80, f(n, a + (b - a) * i / 80)) for i in range(81)]
    ys = [v for c in curves.values() for _, v in c]
    y = caption(svg, 16, y, title, sub)
    xm, ym = axes(svg, 78, y, 740, h, (LO, HI), (min(ys) - pad, max(ys) + pad), "dimension D", ylabel, xfmt=lambda v: f"{v:g}", yfmt=yfmt)
    for n in names:
        i = NAMES.index(n)
        d = "M" + " L".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in curves[n])
        svg.add(f'<path d="{d}" fill="none" stroke="{SERIES[i]}" stroke-width="2.2"><title>solution {i + 1}</title></path>')
        shown = {min(pts[n], key=lambda d: abs(d - k)) for k in range(int(LO) + 1, int(HI), 3)} if len(pts[n]) > 60 else pts[n]
        for D in sorted(shown):
            if LO < D < HI:
                marker(svg, SHAPE[i], xm(D), ym(f(n, D)), SERIES[i], f"solution {i + 1}, D {D:g}: {f(n, D):.7g}")
    return xm, ym, y + h, curves


def ends(svg, xm, ym, curves, gap=15):
    """each curve's number at its right end, moved apart where two are close"""
    last = None
    for n, c in sorted(curves.items(), key=lambda q: ym(q[1][-1][1])):
        y = ym(c[-1][1]) + 4
        x = xm(c[-1][0]) + 10
        if last and x - last[0] < 12 and y - last[1] < gap:
            y = last[1] + gap
        svg.text(x, y, str(NAMES.index(n) + 1), size=14, weight="bold", fill=SERIES[NAMES.index(n)])
        last = x, y


def main(argv):
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    pos = [a for a in argv if not a.startswith("--")]
    period, amp = load(pos[0] if pos else TABLE)
    names = [n for n in NAMES if n in period]
    word = ["", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"][len(names)]
    svg = Svg(900)
    xm, ym, y, c = panel(svg, 26, 300, f"The {word} echoing solutions found so far: echo period",
                         "Each line is a different solution of the same equations. Marks are solved points (every third D for solution 1). Solution 7 is provisional.",
                         "echo period Δ", names, period, lambda n, D: value(period[n], D), 0.025, lambda v: f"{v:g}")
    ends(svg, xm, ym, c)
    less = lambda n, D: 1000 * (value(period[n], D) - value(period["known"], D))  # noqa: E731
    xm, ym, y, c = panel(svg, y + 84, 380, "The same, less solution 1's period",
                         "Rings mark where two solutions have the same period. The crossings are spread out: no D has them all equal.",
                         "Δ less solution 1's (thousandths)", names, period, less, 12, lambda v: f"{v:g}")
    ends(svg, xm, ym, c)
    print("| pair | D | echo period there |\n|---|---|---|")
    for a, b in itertools.combinations(names, 2):
        D = crossing(period[a], period[b])
        if D is None:
            continue
        i, j = NAMES.index(a) + 1, NAMES.index(b) + 1
        print(f"| {i} and {j} | {D:.3f} | {value(period[a], D):.6f} |")
        if LO < D < HI:
            for s, w in ((SURFACE, 4), (INK, 1.5)):
                svg.add(f'<circle cx="{xm(D):.1f}" cy="{ym(less(a, D)):.1f}" r="9" fill="none" stroke="{s}" stroke-width="{w}">'
                        f'<title>solutions {i} and {j} meet at D {D:.2f}</title></circle>')
    xm, ym, y, c = panel(svg, y + 84, 300, "Strength of the wave at the center",
                         "These lines never meet, so solutions with the same period are still different solutions.",
                         "strength at the center A", [n for n in names if n in amp], amp, lambda n, D: value(amp[n], D), 0.3, lambda v: f"{v:g}")
    ends(svg, xm, ym, c)
    print("\n| solution | D 45 | D 46 | D 47 | strength at D 46 |\n|---|---|---|---|---|")
    for n in names:
        v = [f"{value(period[n], D):.7f}" if min(period[n]) <= D else "not reached" for D in (45.0, 46.0, 47.0)]
        print(f"| {NAMES.index(n) + 1} | " + " | ".join(v) + f" | {f'{value(amp[n], 46.0):.3f}' if min(amp[n]) <= 46 else ''} |")
    height = footnote(svg, ["hp/data/ladder_solutions.csv (ladder_reduce.py), delta_all.csv, second_solution_low.csv"], host_specs(), [], y + 50, REPO)
    open(o.get("out", os.path.join(HERE, "data", "ladder_solutions.svg")), "w").write(svg.finish(height))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
