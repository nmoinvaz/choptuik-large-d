#!/usr/bin/env python3
"""i1161_start_error.svg: the relative start error of h15 and h17 at D 32000, 50000 and 100000 with the patch and with the
1/n extrapolation, against the break-even error B / (G |c|) below which a stage takes no step (#1161, step 3).
Reads the table outers_saved.py writes with --out. Standard library only; primitives are data_graphs.py.

    python3 plot_start_error.py table.csv <dir of data_graphs.py> out.svg <raw commit>
"""
import csv
import math
import sys

CSV, HP, OUT, RAW_REV = sys.argv[1:5]
sys.path.insert(0, HP)
from data_graphs import GRID, INK, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH, X, W, H = 900, 96, 640, 330
rows = list(csv.DictReader(open(CSV)))
Ds = (32000, 50000, 100000)
xi = {D: i for i, D in enumerate(Ds)}
lg = lambda v: math.log10(float(v))
svg = Svg(WIDTH)
r15 = [float(r["e_ext"]) / float(r["break_even_e"]) for r in rows if int(r["k"]) == 15]
svg.text(16, 28, f"h15's extrapolated start is {min(r15):.2f}-{max(r15):.2f}× its break-even; h17's is under its own except in the D 50000 retro",
         size=15, fill=INK, weight="bold")
y = caption(svg, X, 58, "relative start error of h15 and h17 against the error that lets a stage skip its step",
            "D 50000: observed errors; D 32000 and 100000: the patch's distance to the prediction, and the extrapolation's ε.")
xm, ym = axes(svg, X, y, W, H, (-0.5, 2.5), (-8.2, -5.2), "far point D", "relative start error (log10 scale)",
              xfmt=lambda v: "", yfmt=lambda v: f"1e{int(round(v))}")
better_hint(svg, X, y, W, H, "right", label="smaller", reverse=True)
for D in Ds:
    svg.line(xm(xi[D]), y, xm(xi[D]), y + H, GRID)
    svg.text(xm(xi[D]), y + H + 15, f"D {D}", size=11, anchor="middle", tabular=True)
col = {15: SERIES[0], 17: SERIES[1]}
print(f"{'D':>6} {'k':>2} {'e patch':>9} {'e ext':>9} {'break-even':>11} {'ext / break-even':>17}")
for k in (15, 17):
    rk = [r for r in rows if int(r["k"]) == k]
    be = float(rk[0]["break_even_e"])
    svg.add(f'<line x1="{xm(-0.4):.1f}" y1="{ym(lg(be)):.1f}" x2="{xm(2.4):.1f}" y2="{ym(lg(be)):.1f}" stroke="{col[k]}" '
            f'stroke-width="1.5" stroke-dasharray="5 4"/>')
    svg.add(f'<title>h{k} break-even start error {be:.3e}</title>')
    svg.text(xm(2.4) - 4, ym(lg(be)) + (15 if k == 15 else -5), f"h{k} break-even {be:.1e}", size=11, fill=col[k], anchor="end")
    for r in rk:
        D = int(r["D"])
        marker(svg, "circle", xm(xi[D]) - 7, ym(lg(r["e_patch"])), col[k], f"h{k} D {D}, patch start: {float(r['e_patch']):.3e}")
        marker(svg, "diamond", xm(xi[D]) + 7, ym(lg(r["e_ext"])), col[k], f"h{k} D {D}, extrapolated start ({r['e_ext_kind']}): {float(r['e_ext']):.3e}")
        print(f"{D:>6} {k:>2} {float(r['e_patch']):9.2e} {float(r['e_ext']):9.2e} {be:11.2e} {float(r['e_ext']) / be:17.2f}")
r15 = [r for r in rows if int(r["k"]) == 15 and int(r["D"]) == 50000][0]
callout(svg, xm(xi[50000]) + 7, ym(lg(r15["e_ext"])), f"h15 at D 50000: {float(r15['e_ext']) / float(r15['break_even_e']):.2f}× break-even", dx=70, dy=-45)
legend(svg, WIDTH - 16, 96, [("h15", col[15]), ("h17", col[17])])
svg.text(WIDTH - 16, 140, "circle: patch start", size=11, fill=INK, anchor="end")
svg.text(WIDTH - 16, 156, "diamond: extrapolated start", size=11, fill=INK, anchor="end")
height = footnote(svg, [f"table from outers_saved.py (wip/i1161-extrap-start), raw I1161-mac {RAW_REV}"],
                  "stored data only; graph drawn on the Mac",
                  ["G_17 rests on one stage; the patch error at D 32000 and D 100000 is a proxy (distance to the prediction)"],
                  y + H + 46, repo_url=REPO)
open(OUT, "w").write(svg.finish(height))
