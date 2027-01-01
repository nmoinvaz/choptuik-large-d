#!/usr/bin/env python3
"""plot.py [--check] [--mutate]: polar_period.svg from polar_period.csv, the periods' errors against the flow program by
radial points and how far the residual moves each period, and from polar_probe.csv, how much of the Newton step holds.

With --check the file on disk is compared with what the table gives; exit 0 when they agree, 1 when they differ. --mutate
shifts one period of the table by 1e-6 before drawing, so that --check fails.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402
from table import OTHER  # noqa: E402

FLOOR = 2e-16


def main():
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "polar_period.csv"))) if r["status"] == "converged"]
    if "--mutate" in sys.argv:
        rows[0]["period"] = str(float(rows[0]["period"]) + 1e-6)
    col = ramp([1, 2, 3, 4, 5])
    probe = list(csv.DictReader(open(os.path.join(HERE, "polar_probe.csv"))))
    sols = sorted({int(r["solution"]) for r in rows})
    power = lambda e: f"1e{e:g}"  # the axes are linear in the exponent
    err = lambda r: max(abs(float(r["period"]) - OTHER[int(r["solution"])]), FLOOR)

    svg = G.Svg(900, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Solutions 1 and 2 close onto the flow program's periods",
                  "|this program's period - flow program's|, D = 4. Circles: grids (joined). Squares: starts moved by "
                  "0.1 % from a converged state. Values below 2e-16 drawn at 2e-16.")
    top, height = y + 14, 280
    X, Y = G.axes(svg, 90, top, 780, height, (40, 340), (-16, -4), "radial points M",
                  "difference of the periods", xfmt=lambda v: f"{v:g}", yfmt=power)
    for s in sols:
        mine = [r for r in rows if int(r["solution"]) == s]
        grids = sorted((int(r["M"]), err(r), r["run"]) for r in mine if float(r["move"]) == 0)
        svg.add(f'<polyline fill="none" stroke="{col[s]}" stroke-width="2" points="'
                + " ".join(f"{X(m):.1f},{Y(math.log10(e)):.1f}" for m, e, _ in grids) + '"/>')
        for m, e, run in grids:
            G.marker(svg, "circle", X(m), Y(math.log10(e)), col[s], f"{run}: {e:.1e}")
        for r in mine:
            if float(r["move"]) != 0:
                G.marker(svg, "square", X(int(r["M"]) + (5 if float(r["move"]) > 0 else -5)), Y(math.log10(err(r))), col[s],
                         f"{r['run']}: {err(r):.1e}")
    G.legend(svg, 860, top + 16, [(f"solution {s}", col[s]) for s in sols])

    top2 = top + height + 100
    y2 = G.caption(svg, 16, top2 - 34, "Solution 3 is not established: its residual does not fix the period",
                   "Change of the period. Circles: per unit of residual, at worst. Squares: by the state's own residual "
                   "(one more full Newton step, to first order).")
    X2, Y2 = G.axes(svg, 90, y2 + 8, 780, height, (0.5, 3.5), (-30, 15), "solution",
                    "change of the period", xfmt=lambda v: f"{v:g}" if v == int(v) else "",
                    yfmt=power)
    for s in sorted({int(r["solution"]) for r in rows + probe}):
        mine = [r for r in rows + probe if int(r["solution"]) == s and r["drift"]]
        if not mine:
            continue
        drift = max(float(r["drift"]) for r in mine)
        shift = max(abs(float(r["shift"])) for r in mine)
        for shape, v, what in (("circle", drift, "per unit residual"), ("square", shift, "own residual")):
            G.marker(svg, shape, X2(s), Y2(math.log10(v)), col[s], f"solution {s}, {what}: {v:.1e}")
            svg.text(X2(s) + 10, Y2(math.log10(v)) + 4, f"{v:.1e}", size=11, fill=G.INK, tabular=True)
    top3 = y2 + 8 + height + 90
    y3 = G.caption(svg, 16, top3 - 22, "Why: solution 3's Newton step helps only up to a fraction 1e-12 of itself",
                   "Nonlinear part of the residual's change over its linear part, for a fraction e of the step. Below "
                   "the dashed line the step helps.")
    X3, Y3 = G.axes(svg, 90, y3 + 8, 780, height, (-12.5, 0.5), (-16, 14), "fraction e of the Newton step",
                    "nonlinear part over linear change", xfmt=power, yfmt=power)
    svg.add(f'<line x1="90" y1="{Y3(0):.1f}" x2="870" y2="{Y3(0):.1f}" stroke="{G.INK}" stroke-dasharray="6 4"/>')
    for s in sorted({int(r["solution"]) for r in probe}):
        pts = sorted((math.log10(float(r["e"])),
                      math.log10(float(r["rest"]) / (float(r["e"]) * float(r["residual"]))))
                     for r in probe if int(r["solution"]) == s)
        svg.add(f'<polyline fill="none" stroke="{col[s]}" stroke-width="2" points="'
                + " ".join(f"{X3(x):.1f},{Y3(v):.1f}" for x, v in pts) + '"/>')
        for x, v in pts:
            G.marker(svg, "circle", X3(x), Y3(v), col[s], f"solution {s}, e = 1e{x:g}: {10 ** v:.1e}")
    G.legend(svg, 860, y3 + 24, [("solution 1 (first start, M 96)", col[1]), ("solution 3 (at 11.3249790, M 320)", col[3])])
    h = G.footnote(svg, ["solver/newmath/polar_period/polar_period.csv", "polar_probe.csv", "notes/FLOW_PERIOD.md"], None,
                   ["numerical evidence"], y3 + 8 + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "polar_period.svg")
    if "--check" in sys.argv:
        same = os.path.exists(out) and open(out).read() == text
        print(out, "agrees with the table" if same else "DIFFERS from the table")
        sys.exit(0 if same else 1)
    open(out, "w").write(text)
    print(out)


main()
