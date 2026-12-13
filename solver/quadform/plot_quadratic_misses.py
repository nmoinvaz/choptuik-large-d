#!/usr/bin/env python3
"""The 24-constant quadratic (data/formula_q24.json) against the points it was fitted to, on two tables: today's
(hp/data/delta_all.csv) and the table of 18 November it was fitted on (commit 459180e6), both through algfit.load_points.
Left: each point's miss over its err, |Delta_formula - Delta| / sigma. Right, at D <= 8: the miss and the err themselves,
so the reader sees that the err fell below the miss while the formula stayed where it was.

    cd solver/quadform && python3 plot_quadratic_misses.py [-o quadratic_misses.svg]

It reads the 18 November table with git show from this repository.
"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "hp"))
sys.argv[1:1] = ["plot"] if len(sys.argv) < 2 or sys.argv[1].startswith("-") else []     # algfit reads argv[2:] at import
import algfit as A  # noqa: E402
import formula as F  # noqa: E402
from data_graphs import Svg, axes, better_hint, callout, caption, footnote, legend, marker, SERIES, SHAPES, INK_SOFT  # noqa: E402
from data_stamp import data_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
OLD = "459180e6"
DFIT = 67.77


def points(table=None):
    """[(D, |miss|, sigma)] of the fitted points (D <= 67.77) on a table folder, or on hp/data's"""
    if table:
        A.ARGS["table"] = table
    else:
        A.ARGS.pop("table", None)
    Q = json.load(open(os.path.join(HERE, "data", "formula_q24.json")))
    return [(D, abs(F.f64_value(Q, D) - float(y)), s) for D, y, s, _ in A.load_points() if D <= DFIT + 1e-9]


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "quadratic_misses.svg")
    with tempfile.TemporaryDirectory() as tmp:
        for f in ("delta_all.csv", "delta_replaced.csv"):
            r = subprocess.run(["git", "-C", ROOT, "show", f"{OLD}:hp/data/{f}"], capture_output=True)
            if r.returncode == 0:
                open(os.path.join(tmp, f), "wb").write(r.stdout)
        old = points(tmp)
    new = points()
    print("| table | points | miss/err > 5 | largest miss/err | at D |")
    print("|---|---|---|---|---|")
    for name, p in (("18 November", old), ("today", new)):
        w = max(p, key=lambda t: t[1] / t[2])
        print(f"| {name} | {len(p)} | {sum(m / s > 5 for _, m, s in p)} | {w[1] / w[2]:.3g} | {w[0]:g} |")

    W = 1000
    svg = Svg(W)
    caption(svg, 16, 24, "The 24-constant quadratic against its points: the errors fell below the formula's misses",
            "miss = |formula - point|, err = the point's quoted error; the same formula, fitted on the table of 18 November")
    # left panel: miss over err, every fitted point
    x0, y0, w, h = 72, 104, 470, 360
    xm, ym = axes(svg, x0, y0, w, h, (3, 70, "log"), (1e-3, 1e5, "log"), "D", "miss / err",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    y5 = ym(5)
    svg.line(x0, y5, x0 + w, y5, INK_SOFT)
    svg.text(x0 + w - 4, y5 - 5, "5 err", size=10, anchor="end")
    series = [("18 November table", SERIES[-1], SHAPES[1], old), ("today's table", SERIES[0], SHAPES[0], new)]
    for name, color, shape, p in series:
        for D, m, s in p:
            marker(svg, shape, xm(D), ym(min(max(m / s, 1.1e-3), 0.9e5)), color,
                   f"D {D:g}: miss {m:.2e}, err {s:.2e}, {m / s:.3g} err ({name})")
    legend(svg, x0 + w, 90, [(s_[0], s_[1]) for s_ in series])
    better_hint(svg, x0, y0, w, h, where="inside", label="closer", reverse=True)
    wn = max(new, key=lambda t: t[1] / t[2])
    callout(svg, xm(wn[0]), ym(wn[1] / wn[2]), f"D {wn[0]:g}: {wn[1] / wn[2]:,.0f} err", dx=40, dy=10)
    # right panel: D <= 8, the miss and the err
    x1, w1 = 620, 340
    xm1, ym1 = axes(svg, x1, y0, w1, h, (3, 8, "log"), (1e-16, 1e-8, "log"), "D", "miss or err",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.0e}")
    low = [("formula's miss, today", SERIES[0], SHAPES[0], [(D, m) for D, m, s in new if D <= 8]),
           ("err, today", SERIES[1], SHAPES[2], [(D, s) for D, m, s in new if D <= 8]),
           ("err, 18 November", SERIES[-1], SHAPES[1], [(D, s) for D, m, s in old if D <= 8])]
    for name, color, shape, p in low:
        for D, v in p:
            marker(svg, shape, xm1(D), ym1(min(max(v, 1.01e-16), 0.99e-8)), color, f"D {D:g}: {v:.2e} ({name})")
    legend(svg, x1 + w1, 90, [(n, c) for n, c, _, _ in low])
    better_hint(svg, x1, y0, w1, h, where="inside", label="smaller", reverse=True)
    sources = [f"formula_q24.json, algfit.py, formula.py {data_stamp(os.path.join(HERE, 'data', 'formula_q24.json'), repo=ROOT)}",
               f"delta_all.csv today {data_stamp(os.path.join(ROOT, 'hp', 'data', 'delta_all.csv'), repo=ROOT)} and at {OLD}"]
    warn = ["the loader floors err at 1e-15, so miss / err there is a lower bound; values off an axis are drawn at its edge "
            "(a miss of 0 in float64 at the bottom)"]
    hgt = footnote(svg, sources, "", warn, y0 + h + 44, REPO)
    open(out, "w").write(svg.finish(hgt))
    print("wrote", out)


if __name__ == "__main__":
    main()
