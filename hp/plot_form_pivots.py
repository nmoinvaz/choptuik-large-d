#!/usr/bin/env python3
"""form_pivots.svg: the solver's largest amplification in the Choptuik form (A) and the Gundlach form (S) against D, from data/form_pivots.csv.

python3 plot_form_pivots.py [OUT.svg]"""
import csv, os, sys
from math import log10
from data_graphs import INK_SOFT, SERIES, SHAPES, Svg, axes, caption, footnote, legend, marker

HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "data", "form_pivots.csv"), encoding="utf-8")))
svg = Svg(860)
caption(svg, 24, 30, "At large D the Choptuik form loses its digits, the Gundlach form keeps them",
        "Measured in the solver: the digits by which it can magnify an error (largest pivot), at four solved dimensions.")
legend(svg, 836, 74, [("Choptuik form", SERIES[0]), ("Gundlach form", SERIES[1])])
xm, ym = axes(svg, 78, 94, 740, 330, (0, 260), (0, 50), "dimension of spacetime D", "digits lost (lower is better)",
              xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
for y, label in ((16, "all 16 digits of ordinary numbers"), (32, "all 32 digits of double-double numbers")):
    svg.line(xm(0), ym(y), xm(260), ym(y), INK_SOFT, 1)
    svg.text(xm(4), ym(y) - 6, label, 11, INK_SOFT)
for form, col, shape in (("A", SERIES[0], SHAPES[0]), ("S", SERIES[1], SHAPES[1])):
    pts = [(float(r["D"]), log10(float(r["pivot_max"]))) for r in rows if r["form"] == form]
    for (a, b), (c, d) in zip(pts, pts[1:]):
        svg.line(xm(a), ym(b), xm(c), ym(d), col, 2.5)
    for a, b in pts:
        marker(svg, shape, xm(a), ym(b), col, f"{'Choptuik' if form == 'A' else 'Gundlach'} form, D {a:g}: 10^{b:.1f}")
        print(f"{form} D {a:g} digits {b:.1f}")
h = footnote(svg, ["hp solver, 32 harmonics, same states and grid for both forms; horizon series to order 100, 130, 130 and 293"],
             "", [], 474, "https://github.com/nmoinvaz/choptuik-large-d")
open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data", "form_pivots.svg"), "w").write(svg.finish(h))
