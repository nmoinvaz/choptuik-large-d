#!/usr/bin/env python3
"""#1154, PLAN_XI.md amendment 5 (a): the branch point s of B2's real solution against D, in xi = x / sqrt(D - 2), as
one SVG: |xi_s| (left) and arg xi_s (right), with the readout radius 0.10 and the ray's argument for reference.

Reads trackb2_sheet.csv (sheet_verdict.py --csv), writes the SVG, prints the same numbers as a table. Standard
library and hp/data_graphs.py only.

    python3 plot_sheet.py [trackb2_sheet.csv] [sheet_vs_D.svg] [--src="..."] [--machine="..."]
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, \
    marker  # noqa: E402

RAY = 5 * math.pi / 16


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    src = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "trackb2_sheet.csv")
    out = args[1] if len(args) > 1 else "sheet_vs_D.svg"
    rows = sorted((r for r in csv.DictReader(open(src)) if r["kind"] == "s"), key=lambda r: int(r["D"]))
    print("%-6s %-14s %9s %8s %7s %s" % ("D", "monodromy", "|xi_s|", "arg", "alpha", "decisive"))
    for r in rows:
        print("%-6s %-14s %9.5f %8.4f %7s %s" % (r["D"], r["verdict"], float(r["xi_abs"]), float(r["xi_arg"]),
                                                r["alpha"], r["decisive"]))
    Ds = [int(r["D"]) for r in rows]
    svg = Svg(900)
    y0 = caption(svg, 16, 22, "The branch point s of B₂'s real solution against D, in ξ = x/√(D − 2)",
                 "Half loops show monodromy about s at every D. Its distance stays at |ξ| ≈ 0.1796, far from the "
                 "readout ξ₁ 0.10; its argument settles below the ray's.")
    pw, ph = 320, 260
    xl, yt = 90, y0 + 8
    xm, ym = axes(svg, xl, yt, pw, ph, (700, 5000, "log"), (0.09, 0.19), "D (log scale)", "|ξ_s|",
                  xfmt=lambda v: "%g" % v, yfmt=lambda v: "%.2f" % v)
    svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (
        xl, ym(0.10), xl + pw, ym(0.10), INK_SOFT))
    svg.text(xl + pw - 4, ym(0.10) - 6, "readout ξ₁ 0.10", size=11, fill=INK, anchor="end")
    pts = [(int(r["D"]), float(r["xi_abs"])) for r in rows]
    svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
        " ".join("%.1f,%.1f" % (xm(a), ym(b)) for a, b in pts), SERIES[0]))
    for (D, v), r in zip(pts, rows):
        marker(svg, "circle", xm(D), ym(v), SERIES[0], "D %d: |ξ_s| %.5f, %s (m %s about s)" % (
            D, v, r["verdict"], r["m_around"]))
    callout(svg, xm(pts[-1][0]), ym(pts[-1][1]), "D 4·10³: %.5f" % pts[-1][1], dx=-40, dy=60)
    better_hint(svg, xl, yt, pw, ph, where="right", label="farther")
    xr = xl + pw + 120
    xm2, ym2 = axes(svg, xr, yt, pw, ph, (700, 5000, "log"), (0.90, 1.0), "D (log scale)", "arg ξ_s (rad)",
                    xfmt=lambda v: "%g" % v, yfmt=lambda v: "%.2f" % v)
    svg.add('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (
        xr, ym2(RAY), xr + pw, ym2(RAY), INK_SOFT))
    svg.text(xr + pw - 4, ym2(RAY) - 6, "B₂'s ray, 5π/16", size=11, fill=INK, anchor="end")
    pts2 = [(int(r["D"]), float(r["xi_arg"])) for r in rows]
    svg.add('<polyline points="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (
        " ".join("%.1f,%.1f" % (xm2(a), ym2(b)) for a, b in pts2), SERIES[1]))
    for D, v in pts2:
        marker(svg, "square", xm2(D), ym2(v), SERIES[1], "D %d: arg ξ_s %.4f" % (D, v))
    d1, d2 = pts2[1][1] - pts2[0][1], pts2[2][1] - pts2[1][1]
    callout(svg, xm2(pts2[-1][0]), ym2(pts2[-1][1]), "steps %.4f, %.4f per doubling" % (d1, d2), dx=-60, dy=60)
    by = yt + ph + 52
    svg.text(xl, by, "Every point: a branch point by half loops (m ≥ 2.1 about s, ≤ 4×10⁻⁶³ about nothing); its "
             "place from the Domb–Sykes ratios, last two estimates within 2×10⁻⁶ in ξ.", size=10)
    hgt = footnote(svg, [o.get("src", "loop_mono.py, sheet_verdict.py, trackb2_sheet.csv")],
                   o.get("machine", host_specs()), [], by + 12,
                   repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
