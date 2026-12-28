#!/usr/bin/env python3
"""
The rule of proof/A_all_modes_shift.md at D = infinity: a spherical disturbance of an echoing solution has the rate of a
weak field on it, plus 2 (#361, #1330).

    python3 solver/inner_conv/plot_shift_rule.py [--out=FILE]     data/shift_rule.svg and the rates as a table
    python3 solver/inner_conv/plot_shift_rule.py check [--mutate]  exit 1 when a computed pair is not 2 apart to 1e-6

The weak field: mode_field.csv (mode_field.py, solutions 1 to 11, its rates minus 2). The solution itself:
modes_by_solution.csv (the linearized equations with the metric, solutions 1 to 5). The programs share the background's
equations. Left out: the rates 0 and 1, the two shifts of time.
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{HERE}/../../hp")
import data_graphs as G

FIELD, OWN = G.SERIES[0], G.SERIES[7]


def field():
    out = {}
    for r in csv.DictReader(open(f"{HERE}/data/mode_field.csv")):
        if r["role"] == "spherical" and float(r["rate_re"]) > 1.5:
            out.setdefault(int(r["solution"]), []).append((float(r["rate_re"]) - 2, float(r["rate_im"])))
    return {n: sorted(v) for n, v in out.items()}


def own():
    """the rates above 1.5 of the largest block, in double-double where there is one"""
    blocks = {}
    for r in csv.DictReader(open(f"{HERE}/data/modes_by_solution.csv")):
        if float(r["re"]) > 1.5:
            key = r["precision"] == "dd", int(r["M"]), int(r["J"])
            blocks.setdefault(int(r["solution"]), {}).setdefault(key, []).append((float(r["re"]), float(r["im"])))
    return {n: sorted(b[max(b)]) for n, b in blocks.items()}


def misses(F, O):
    out = {}
    for n, rates in O.items():
        assert len(rates) == len(F[n]) == 2 * n - 1, (n, len(rates), len(F[n]))
        out[n] = max(min(math.hypot(a - 2 - c, b - d) for c, d in F[n]) for a, b in rates)
    return out


def dot(svg, x, y, color, tip, hole=False, r=5.5):
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{G.SURFACE if hole else color}" stroke="{color if hole else G.SURFACE}" stroke-width="2"><title>{G.esc(tip)}</title></circle>')


def arrow(svg, x0, x1, y):
    svg.add(f'<path d="M{x0:.1f},{y:.1f} H{x1:.1f} M{x1 - 6:.1f},{y - 4:.1f} L{x1:.1f},{y:.1f} L{x1 - 6:.1f},{y + 4:.1f}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1.4"/>')


def key(svg, y):
    x = 70
    for text, color, hole in (("weak field on the solution", FIELD, True), ("the solution itself", OWN, False)):
        dot(svg, x, y - 4, color, text, hole)
        svg.text(x + 11, y, text, size=13, fill=G.INK)
        x += 34 + G.text_width(text, 13)
    arrow(svg, x, x + 36, y - 4)
    svg.text(x + 44, y, "2 faster", size=13, fill=G.INK)


def planes(svg, y, F, O):
    w, h, xr, yr = 218, 250, (-0.9, 3.3), (-3, 3)
    for i, n in enumerate((1, 2, 3)):
        x0 = 70 + i * 272
        svg.text(x0, y, f"Solution {n}", size=14, fill=G.INK, weight="bold")
        svg.text(x0 + w, y, f"{2 * n - 1} growing" + (" disturbance" if n == 1 else " disturbances"), size=12, anchor="end")
        xm, ym = G.axes(svg, x0, y + 10, w, h, xr, yr, "rate of growth", "turning (imaginary part)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.line(xm(0), y + 10, xm(0), y + 10 + h, G.INK, 1.2)
        for a, b in F[n]:
            arrow(svg, xm(a) + 6, xm(a + 2) - 7, ym(b))
            dot(svg, xm(a), ym(b), FIELD, f"weak field on solution {n}: rate {a:.6f}, turning {b:+.6f}", True)
        for a, b in O[n]:
            dot(svg, xm(a), ym(b), OWN, f"solution {n} itself: rate {a:.6f}, turning {b:+.6f}")
    return y + 10 + h


def ladder(svg, y, F, O):
    x0, w, h = 70, 760, 380
    xm, ym = G.axes(svg, x0, y, w, h, (0.4, 11.6), (-0.6, 7.8), "solution number", "rate of growth", xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
    svg.line(x0, ym(0), x0 + w, ym(0), G.INK, 1.2)
    for n, rates in F.items():
        x = xm(n)
        svg.text(x, y + h + 16, str(n), size=12, anchor="middle")
        svg.text(x, ym(7.35), str(2 * n - 1), size=14, fill=G.INK, anchor="middle", weight="bold")
        for a in sorted({round(a, 6) for a, _ in rates}):
            dot(svg, x - 9, ym(a), FIELD, f"weak field on solution {n}: rate {a:.6f}", True, 4.5)
        top = max(a for a, _ in rates)
        svg.line(x - 7, ym(top) - 6, x + 7, ym(top + 2) + 7, G.INK_SOFT, 1.1)
        for a in sorted({round(a, 5) for a, _ in O.get(n, [])}):
            dot(svg, x + 9, ym(a), OWN, f"solution {n} itself: rate {a:.6f}", False, 4.5)
        if n not in O:
            for a in sorted({round(a, 6) for a, _ in rates}):
                svg.add(f'<circle cx="{x + 9:.1f}" cy="{ym(a + 2):.1f}" r="4" fill="none" stroke="{OWN}" stroke-width="1.4" stroke-dasharray="2 2"><title>solution {n}, by the rule: rate {a + 2:.6f}</title></circle>')
    svg.text(xm(0.5), ym(6.35), "number of growing disturbances: 1, 3, 5, …", size=12)
    return y + h


def head(svg, y, title, *subs):
    svg.text(16, y, title, size=16, fill=G.INK, weight="bold")
    for i, t in enumerate(subs):
        svg.text(16, y + 20 + 17 * i, t, size=13)
    return y + 20 + 17 * len(subs)


def main(argv):
    F, O = field(), own()
    if "check" in argv:
        if "--mutate" in argv:
            F[2] = [(a + 1e-5, b) for a, b in F[2]]
        m = misses(F, O)
        for n, v in m.items():
            print("ok  " if v < 1e-6 else "FAIL", f"solution {n}: {len(O[n])} pairs, 2 apart to {v:.1e}")
        return int(max(m.values()) >= 1e-6)
    out = next((a[6:] for a in argv if a.startswith("--out=")), f"{HERE}/data/shift_rule.svg")
    worst = max(misses(F, O).values())
    svg = G.Svg(860)
    y = head(svg, 30, "The shift by two, at infinite dimension", "Each hollow dot is a way a weak field on the solution can grow. Move it right by 2 and it lands on a disturbance of",
             f"the solution itself. Two programs computed the two kinds of dots, and they agree to within {math.ceil(worst * 1e9)} billionths.")
    key(svg, y + 22)
    y = planes(svg, y + 58, F, O)
    y = head(svg, y + 74, "The same for eleven solutions", "Up is faster growth. A dot off the axis of the graph above stands for two disturbances, one turning each way.",
             "Solutions 1 to 5: both kinds computed. Dashed circles: only the weak field was computed, and the rule gives the rest.")
    y = ladder(svg, y + 12, F, O)
    h = G.footnote(svg, ["solver/inner_conv/data/mode_field.csv, modes_by_solution.csv; proof/A_all_modes_shift.md"], None,
                   ["the rule is proved at infinite D; the rates and the counts are numerical; the two shifts of time (rates 0 and 1) are left out"], y + 44, "github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h))
    print("| solution | growing | weak field, fastest | solution itself, fastest |\n|---|---|---|---|")
    for n in F:
        print(f"| {n} | {2 * n - 1} | {F[n][-1][0]:.6f} | " + (f"{O[n][-1][0]:.6f}" if n in O else "") + " |")
    print("height", h)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
