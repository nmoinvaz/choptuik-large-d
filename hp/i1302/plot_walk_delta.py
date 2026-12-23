#!/usr/bin/env python3
"""The echo period on the walk toward D = 3: the whole approach against D - 3, and the last points.

    python3 plot_walk_delta.py [--from_w=152] [--stall=3.00584375] [-o ../data/walk_delta_lowD.svg]

Points from W = from_w on are marked as new. --stall marks the D where the walk stopped.
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
sys.path.insert(0, os.path.join(HERE, ".."))
from data_graphs import INK, SERIES, Svg, axes, callout, caption, footnote, host_specs, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def rows(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def path(xm, ym, pts):
    return "M" + " L".join(f"{xm(x):.1f},{ym(y):.1f}" for x, y in pts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from_w", type=int, default=152)
    ap.add_argument("--stall", type=float, default=3.00584375)
    ap.add_argument("-o", default=os.path.join(DATA, "walk_delta_lowD.svg"))
    a = ap.parse_args()
    walk = {float(r["D"]): (float(r["Delta"]), int(r["W"])) for r in rows("stretched_walk.csv")}
    old = {float(r["D"]): float(r["Delta_hi"]) for r in rows("delta_tilted_lowD.csv") if r["best"] == "1"}
    old.update({float(r["D"]): float(r["Delta"]) for r in rows("delta_all.csv") if float(r["D"]) <= 4.0})
    new = sorted((D, dl) for D, (dl, w) in walk.items() if w >= a.from_w)
    before = sorted({**old, **{D: dl for D, (dl, w) in walk.items() if w < a.from_w}}.items())
    every = sorted(before + new)

    svg = Svg(900)
    X, W, H = 70, 780, 250
    svg.text(16, 24, "Walking the known solution toward D = 3", size=14, weight="bold")
    y = caption(svg, 16, 52, "a. The whole approach: the echo period keeps falling, with no sign of a floor yet",
                "The horizontal scale is the distance from D = 3, so D = 3 itself is infinitely far to the left.")
    xm, ym = axes(svg, X, y, W, H, (0.004, 1, "log"), (1.8, 3.6), "distance from D = 3 (log scale)", "echo period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<path d="{path(xm, ym, [(D - 3, d) for D, d in every])}" fill="none" stroke="{SERIES[0]}" stroke-width="2.4"/>')
    last = 0
    for D, d in before:
        if D - 3 > 1.09 * last:
            marker(svg, "circle", xm(D - 3), ym(d), SERIES[0], f"D {D:g}, Δ {d:.6f}")
            last = D - 3
    marker(svg, "diamond", xm(new[0][0] - 3), ym(new[0][1]), SERIES[1], f"D {new[0][0]:g}, Δ {new[0][1]:.6f}")
    callout(svg, xm(new[0][0] - 3), ym(new[0][1]), f"now: D {new[0][0]:.5f}, Δ {new[0][1]:.4f}", dx=34, dy=6)
    top = max(before, key=lambda p: p[1])
    callout(svg, xm(top[0] - 3), ym(top[1]), f"largest: Δ {top[1]:.3f} at D {top[0]:.2f}", dx=-24, dy=78)

    y2 = y + H + 78
    y3 = caption(svg, 16, y2, f"b. The last stretch: {len(new)} new points, then the stall",
                 "The dashed line is where the walk stopped. One more grid point near the horizon repairs the starting guess, and the re-solve is running.")
    lo, hi = 3.0055, 3.0075
    near = [p for p in every if lo <= p[0] <= hi]
    xm, ym = axes(svg, X, y3, W, H, (lo, hi), (1.985, 2.025), "dimension D", "echo period Δ", xfmt=lambda v: f"{v:.4f}", yfmt=lambda v: f"{v:.2f}")
    svg.add(f'<path d="{path(xm, ym, near)}" fill="none" stroke="{SERIES[0]}" stroke-width="2"/>')
    svg.add(f'<line x1="{xm(a.stall):.1f}" y1="{y3}" x2="{xm(a.stall):.1f}" y2="{y3 + H}" stroke="{INK}" stroke-width="1.4" stroke-dasharray="6 5"/>')
    svg.text(xm(a.stall) + 8, y3 + 18, f"stalled at D {a.stall:.5f}", size=11.5)
    for D, d in near:
        is_new = (D, d) in new
        marker(svg, "diamond" if is_new else "circle", xm(D), ym(d), SERIES[1 if is_new else 0], f"D {D:g}, Δ {d:.6f}")
    for lx, shape, color, text in ((X + 520, "circle", SERIES[0], "solved before"), (X + 640, "diamond", SERIES[1], "new overnight")):
        marker(svg, shape, lx, y3 - 14, color, text)
        svg.text(lx + 10, y3 - 10, text, size=11)
    height = footnote(svg, ["hp/data/stretched_walk.csv (D up to 3.0088), delta_tilted_lowD.csv, delta_all.csv"], host_specs(), [], y3 + H + 46, REPO)
    open(a.o, "w").write(svg.finish(height))
    print("| D | Δ | new |\n|---|---|---|")
    for D, d in near:
        print(f"| {D:.8f} | {d:.9f} | {'yes' if (D, d) in new else ''} |")
    print(f"{len(before)} points before, {len(new)} new")


if __name__ == "__main__":
    main()
