#!/usr/bin/env python3
"""plot_flow_shell.py [--check]: flow_shell.svg, the reversal shell of solutions 3 to 6 at D 3.5 to 7 against the exact path (flow_shell_states.csv, made by flow_shell.py table;
notes/REVERSAL_FORMULA.md section 5).  Prints the plotted numbers.  --check compares the file with the one this would write; --check --mutate=stale must fail."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
import solution_colors  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
OUT = os.path.join(HERE, "flow_shell.svg")
COLOR = {**solution_colors.ramp([1, 2, 3, 4, 5]), 6: G.SERIES[4]}
GRID_RANK = {"G3": 3, "G2": 2, "G2w10": 2, "G1": 1}
W, H = 236, 270
X0 = (74, 384, 694)
DAXIS = (3.3, 7.3)


def states():
    """the states whose core the table saw, one row per solution and D (the finest grid)"""
    best = {}
    for r in csv.DictReader(open(os.path.join(HERE, "flow_shell_states.csv"))):
        if r["core_seen"] != "1":
            continue
        key = (int(r["solution"]), float(r["D"]))
        if key not in best or GRID_RANK[r["grid"]] > GRID_RANK[best[key]["grid"]]:
            best[key] = r
    return best


def num(r, k):
    return float(r[k]) if r[k] != "" else None


def line(svg, pts, color, dash=None):
    if len(pts) > 1:
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="2"' + (f' stroke-dasharray="{dash}"' if dash else "") + ' points="'
                + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')


def panel(svg, i, y0, title, sub, yaxis, ylabel, yfmt, key, shape="circle", extra=None):
    svg.text(X0[i], y0, title, size=12, fill=G.INK)
    svg.text(X0[i], y0 + 16, sub, size=10)
    xm, ym = G.axes(svg, X0[i], y0 + 30, W, H, DAXIS, yaxis, "D", ylabel, xfmt=lambda v: f"{v:g}", yfmt=yfmt)
    S = states()
    for k in (3, 4, 5, 6):
        pts = sorted((D, num(r, key)) for (s, D), r in S.items() if s == k and num(r, key) is not None)
        line(svg, [(xm(D), ym(v)) for D, v in pts], COLOR[k])
        for D, v in pts:
            G.marker(svg, shape, xm(D), ym(v), COLOR[k], f"solution {k}, D {D:g}: {v:.4g}")
    if extra:
        extra(svg, xm, ym, S)
    return xm, ym


def draw():
    S = states()
    svg = G.Svg(1000)
    G.legend(svg, 984, 22, [(f"solution {k}", COLOR[k]) for k in (3, 4, 5, 6)])
    y0 = 52

    def a(svg, xm, ym, S):
        svg.add(f'<line x1="{xm(DAXIS[0]):.1f}" y1="{ym(0.02):.1f}" x2="{xm(DAXIS[1]):.1f}" y2="{ym(0.02):.1f}" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 4"/>')
        svg.text(xm(DAXIS[1]) - 4, ym(0.02) - 5, "2 %", size=10, anchor="end")
        r = S[(4, 3.5)]
        G.callout(svg, xm(3.5), ym(float(r["max"])), "waves at D 3.5", dx=34, dy=6)
        svg.text(xm(7), ym(2e-3), "no ray", size=10, anchor="middle")
        svg.text(xm(7), ym(2e-3) + 12, "outside", size=10, anchor="middle")
        svg.text(xm(7), ym(2e-3) + 24, "the core", size=10, anchor="middle")

    panel(svg, 0, y0, "Miss of the exact path, X at 1.5 core sizes or more", "largest |ln X - ln X exact| over the rays", (1e-3, 0.2, "log"), "largest miss in ln(r/R)",
          lambda v: f"{v:g}", "max", extra=a)

    def b(svg, xm, ym, S):
        for v, t in ((1.5, "1.5: the claim ends"), (1.0, "1: the core radius")):
            svg.add(f'<line x1="{xm(DAXIS[0]):.1f}" y1="{ym(v):.1f}" x2="{xm(DAXIS[1]):.1f}" y2="{ym(v):.1f}" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 4"/>')
            svg.text(xm(DAXIS[1]) - 4, ym(v) + (-5 if v > 1 else 12), t, size=10, anchor="end")
        r = S[(5, 6.0)]
        G.callout(svg, xm(6), ym(float(r["break_over_core"])), "inside the core", dx=-30, dy=-36)

    panel(svg, 1, y0, "Where the miss first passes 2 %", "X of that ray, in core sizes, moving inward", (0.3, 15, "log"), "X over the core's X",
          lambda v: f"{v:g}", "break_over_core", shape="square", extra=b)

    def c(svg, xm, ym, S):
        r = S[(6, 7.0)]
        G.callout(svg, xm(7), ym(float(r["lag"])), "core at X 0.7 to 0.8", dx=-26, dy=6)

    panel(svg, 2, y0, "Peak of 2m/r behind the shell", "lag = delay less the shell's clock at the core's radius", (1.15, 1.6), "lag",
          lambda v: f"{v:g}", "lag", shape="diamond", extra=c)
    body = y0 + 30 + H + 42
    h = G.footnote(svg, ["solver/newmath/flow_shell_states.csv: flow_shell.py table over the metric of flow_period (flow_rings.py table), solutions from the I1326 walks"],
                   G.host_specs(), ["D 5.4 is solution 4 at 5.39; solution 5 at D 3.5 is read on a table down to X = e^-10"], body, REPO)
    return svg.finish(h)


def table():
    print("solution  D       max     median  break/core  lag     X_core")
    for (k, D), r in sorted(states().items()):
        f = lambda key, p=4: "-" if r[key] == "" else f"{float(r[key]):.{p}f}"
        print(f"{k:<9d} {D:<7g} {f('max', 5):<7} {f('median', 5):<7} {f('break_over_core'):<11} {f('lag'):<7} {float(r['X_core']):.3e}")


def main():
    text = draw()
    table()
    if "--mutate=stale" in sys.argv:
        text += " "
    if "--check" in sys.argv:
        try:
            same = open(OUT).read() == text
        except FileNotFoundError:
            same = False
        print("flow_shell.svg is current" if same else "flow_shell.svg DIFFERS")
        return 0 if same else 1
    open(OUT, "w").write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
