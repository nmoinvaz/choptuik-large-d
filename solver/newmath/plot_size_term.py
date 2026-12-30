#!/usr/bin/env python3
"""plot_size_term.py [--check]: solver/newmath/size_term.svg.  The size at which the growth of the l = 2 distortion stops,
A = k sqrt(|Re lam / Re c|) in the papers' measure (pole minus equator of the field), against D, from size_term_values.csv,
with the one-curve value 0.045 of OUT_OF_ROUND_PUZZLE.md at D = 4.  A point exists where Re lam and Re c have opposite
signs: an out-of-round solution below the D where Re lam changes sign, a threshold above it.  With --check the file on
disk is compared; --mutate=c changes Re c by one per cent first, so the check must fail."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

PUBLISHED_D4 = 0.045                                   # OUT_OF_ROUND_PUZZLE.md, 0.044 to 0.047
PUBLISHED_C = 8.5


def main():
    with open(os.path.join(HERE, "size_term_values.csv")) as h:
        rows = list(csv.DictReader(h))
    best = {}
    for r in rows:
        if float(r["D"]) not in best or int(r["J"]) > int(best[float(r["D"])]["J"]):
            best[float(r["D"])] = r
    rows = list(best.values())
    if "--mutate=c" in sys.argv:
        for r in rows:
            r["re_c_ell"] = str(float(r["re_c_ell"]) * 1.01)
    zero = next(float(r["D"]) for r in csv.DictReader(open(os.path.join(HERE, "amplitude_threshold.csv")))
                if float(r["lambda"]) == 0)
    pts = []
    for r in rows:
        lam, c, k = float(r["re_lam"]), float(r["re_c_ell"]), float(r["k_gm"])
        pts.append((float(r["D"]), lam, c, k, k * math.sqrt(-lam / c) if lam * c < 0 else float("nan")))
    pts.sort()
    finite = [p[4] for p in pts if p[4] == p[4]]
    top_size = 1.15 * max(finite + [PUBLISHED_D4])
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The size where a two-lobed distortion stops growing, from the equations",
                  "Scalar field collapse, l = 2 perturbation, third order amplitude equation. Each point is the size "
                  "A = k sqrt(|Re lam / Re c|) at the largest J run for each D.")
    top, left, width, height = y + 40, 90, 520, 380
    xlo, xhi = min(p[0] for p in pts) - 0.03, 4.04
    X, Y = G.axes(svg, left, top, width, height, (xlo, xhi), (0, top_size), "spacetime dimension D",
                  "size A (pole minus equator of the field)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    print("| D | Re lam | Re c | k | size A | kind |\n|---|---|---|---|---|---|")
    for D, lam, c, k, a in pts:
        kind = "out of round" if lam > 0 else "threshold"
        print(f"| {D:g} | {lam:+.6f} | {c:+.4g} | {k:.4f} | {a:.4g} | {kind if a == a else 'none (same signs)'} |")
        if a == a:
            G.marker(svg, "circle", X(D), Y(a), G.SERIES[0], f"D {D:g}: size {a:.4g} ({kind})")
    G.marker(svg, "diamond", X(4), Y(PUBLISHED_D4), G.SERIES[2], f"D 4, one-curve value {PUBLISHED_D4} (c = {PUBLISHED_C})")
    svg.add(f'<line x1="{X(zero):.1f}" y1="{Y(0):.1f}" x2="{X(zero):.1f}" y2="{Y(top_size):.1f}" stroke="{G.INK_SOFT}" '
            f'stroke-width="1.2" stroke-dasharray="5 4"/>')
    G.callout(svg, X(zero), Y(0), f"Re lam = 0 at D = {zero:.3f}", dx=-70, dy=-40)
    lx, ly = left + width - 250, top + height - 50
    G.marker(svg, "circle", lx, ly, G.SERIES[0], "this work")
    svg.text(lx + 12, ly + 4, "this work (matching with sources)", size=11, fill=G.INK)
    G.marker(svg, "diamond", lx, ly + 20, G.SERIES[2], "published curve")
    svg.text(lx + 12, ly + 24, "one published curve, D = 4", size=11, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/size_term_values.csv, amplitude_threshold.csv"], None,
                   ["numerical evidence", "no point at D = 3.99 and 4: Re lam and Re c are both negative there"],
                   top + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "size_term.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("size_term.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
