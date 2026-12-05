#!/usr/bin/env python3
"""Graph of #1163 step 2 from outback.py's CSVs: the second outer step against the first, per ladder run.

    python3 -I graph_outback.py OUTBACK.csv OUTBACK_ref.csv OUT.svg

Top panel: |dDelta at outer 1 / dDelta at outer 0| against D, with the S2b band [0.9, 1.1]. Bottom panel: the
start's target residual F against D. Ladder runs are the distinct ones of OUTBACK.csv.
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402


def main():
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["distinct"] == "True"]
    ref = list(csv.DictReader(open(sys.argv[2])))
    lad = sorted((int(r["D"]), abs(float(r["dDelta1"]) / float(r["dDelta0"])), float(r["F0"]),
                  float(r["dh0"]), r["file"]) for r in rows)
    far = [(int(r["D"]), abs(float(r["dDelta_ratio"])), float(r["dDelta0"]), float(r["dh0"]), r["pair"]) for r in ref]
    farF = {int(r["D"]): float(r["F0"]) for r in ref}
    print(f"{'D':>6} {'|dD1/dD0|':>12} {'F0':>10} {'dh0':>10}  source")
    for D, q, f0, dh, name in lad:
        print(f"{D:>6} {q:12.3e} {f0:10.2e} {dh:10.2e}  {name}")
    for D, q, dd, dh, name in far:
        print(f"{D:>6} {q:12.3e} {farF[D]:10.2e} {dh:10.2e}  {name}")

    lg = math.log10
    W, L, R = 760, 70, 28
    pw = W - L - R
    svg = Svg(W)
    xr = (400, 80000, "log")
    ph = 190
    y0 = caption(svg, 16, 26, "Second outer step against the first, h13 tails (dDelta0 and dDelta1: outer 0 and outer 1)",
                 f"the far points' ratio is {min(f[1] for f in far):.3f} and more, the ladder's is "
                 f"{max(l[1] for l in lad):.2f} and less; the far points' F at the start is "
                 f"{min(farF.values()) / max(l[2] for l in lad):.0e} to {max(farF.values()) / min(l[2] for l in lad):.0e} times the ladder's")
    y0 += 16
    ytick = lambda v: f"{v:g}"
    xm, ym = axes(svg, L, y0, pw, ph, xr, (-11, 1), "D", "log10 |dDelta1 / dDelta0|",
                  xfmt=lambda v: f"{v:g}", yfmt=ytick)
    svg.add(f'<rect x="{L}" y="{ym(lg(1.1)):.1f}" width="{pw}" height="{ym(lg(0.9)) - ym(lg(1.1)):.1f}" '
            f'fill="{SERIES[3]}" fill-opacity="0.35"/>')
    svg.text(L + 6, ym(lg(1.1)) - 5, "S2b band: ratio 0.9 to 1.1", size=10)
    for D, q, f0, dh, name in lad:
        marker(svg, "circle", xm(D), ym(lg(q)), SERIES[0], f"D {D}: {q:.3e}, {name}")
    for D, q, dd, dh, name in far:
        marker(svg, "diamond", xm(D), ym(lg(q)), SERIES[1], f"{name}: {q:.4f}")
    callout(svg, xm(50000), ym(lg(far[0][1])), "D 50000", dx=-30, dy=46)
    callout(svg, xm(20000), ym(lg(far[1][1])), "D 20000", dx=-30, dy=46)

    y1 = y0 + ph + 80
    svg.text(16, y1 - 16, "Target residual F at the start of outer 0", size=12, fill=INK)
    xm2, ym2 = axes(svg, L, y1, pw, ph, xr, (-24, -9), "D", "log10 max |F|",
                    xfmt=lambda v: f"{v:g}", yfmt=ytick)
    for D, q, f0, dh, name in lad:
        marker(svg, "circle", xm2(D), ym2(lg(f0)), SERIES[0], f"D {D}: F {f0:.3e}, {name}")
    for D, q, dd, dh, name in far:
        marker(svg, "diamond", xm2(D), ym2(lg(farF[D])), SERIES[1], f"{name}: F {farF[D]:.3e}")
    legend(svg, L + pw, y1 - 16, [("ladder runs, distinct", SERIES[0]), ("far points' tails", SERIES[1])])
    body = y1 + ph + 40
    h = footnote(svg, ["hp/i1163/outback.py"], host_specs(), [], body,
                 repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(sys.argv[3], "w").write(svg.finish(h))
    print("wrote", sys.argv[3])


if __name__ == "__main__":
    main()
