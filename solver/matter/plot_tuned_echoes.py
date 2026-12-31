#!/usr/bin/env python3
"""plot_tuned_echoes.py [--check] [--mutate=data]: solver/matter/tuned_echoes.svg, the length of each half echo against its
number for the tuned runs of one_strength.py (tuned_echoes.csv, made by one_strength_ends.py), with lines at the periods
of solutions 2 and 1.  --check compares the file on disk with the one the data give; --mutate=data changes one value first
and must make --check fail."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

P1, P2 = 2.38919, 2.90256
TOP = 4.0


def main():
    with open(os.path.join(HERE, "tuned_echoes.csv")) as fh:
        rows = [r for r in csv.DictReader(fh) if r["end"] == "lo"]
    fams = list(dict.fromkeys(r["family"] for r in rows))
    pts = {f: [(int(r["half_echo"]), float(r["length"])) for r in rows if r["family"] == f] for f in fams}
    if "--mutate=data" in sys.argv:
        pts[fams[0]][1] = (pts[fams[0]][1][0], pts[fams[0]][1][1] + .5)
    col = ramp([1, 2])
    nmax = max(n for f in fams for n, _ in pts[f])
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Half echo length of the tuned runs: they leave solution 2 for solution 1",
                  "One line per family of solution 2's data, fade end of the bisection at width 1e-20. Lines: period 2.90256 of solution 2 "
                  f"and 2.38919 of solution 1. Lengths above {TOP:g} (the last echo of a fade) are not drawn.")
    top, height = y + 30, 420
    X, Y = G.axes(svg, 90, top, 800, height, (0, nmax + 1), (1.5, TOP), "number of the half echo", "length of the half echo (period)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for p, k in ((P2, 2), (P1, 1)):
        svg.line(90, Y(p), 890, Y(p), col[k], 1.5)
        svg.text(894, Y(p) + 4, f"{p:g}", size=12, fill=G.INK)
    print("| family | half echoes | first length | last length shown |\n|---|---|---|---|")
    for i, f in enumerate(fams):
        shown = [(n, v) for n, v in pts[f] if v <= TOP]
        svg.add(f'<polyline fill="none" stroke="{G.SERIES[i]}" stroke-width="1.5" points="'
                + " ".join(f"{X(n):.1f},{Y(v):.1f}" for n, v in shown) + '"/>')
        for n, v in shown:
            G.marker(svg, G.SHAPES[i], X(n), Y(v), G.SERIES[i], f"{f}, half echo {n}: length {v:.4f}")
        print(f"| {f} | {len(pts[f])} | {pts[f][0][1]:.4f} | {shown[-1][1]:.4f} |")
    G.legend(svg, 890, top - 12, [(f, G.SERIES[i]) for i, f in enumerate(fams)])
    h = G.footnote(svg, ["solver/matter/tuned_echoes.csv (one_strength_ends.py)"], None, ["numerical evidence"],
                   top + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "tuned_echoes.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("tuned_echoes.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
