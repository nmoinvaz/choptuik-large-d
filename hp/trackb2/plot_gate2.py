#!/usr/bin/env python3
"""#1154 gate 2: each harmonic level's own Newton basin against the readout radius xi1, at D 1000, as one SVG.

Reads trackb2_gate2.csv (gate2_verdict.py --csv) and writes the SVG; prints the same numbers as a table. Standard
library and hp/data_graphs.py only.

    python3 plot_gate2.py [trackb2_gate2.csv] [gate2_basins.svg] [--b2=2e-4] [--src="probe commits"]
"""
import csv
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, host_specs, \
    legend, marker  # noqa: E402

LEVELS = ("P1", "P3", "P5", "P7", "Delta")
NAMES = dict(P1="P₁", P3="P₃", P5="P₅", P7="P₇", Delta="Δ")
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(v):
    e = 0
    while abs(v) >= 10 * 10 ** e:
        e += 1
    while abs(v) < 10 ** e:
        e -= 1
    m = round(v / 10 ** e)
    return ("10" if m == 1 else f"{m}×10") + str(e).translate(SUP)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    src = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "trackb2_gate2.csv")
    out = args[1] if len(args) > 1 else "gate2_basins.svg"
    b2 = float(o.get("b2", "2e-4"))
    rows = [r for r in csv.DictReader(open(src)) if r["group"] in LEVELS]
    xis = sorted({float(r["xi1"]) for r in rows})
    print("%-6s" % "xi1" + "".join("%11s" % g for g in LEVELS))
    for xi in xis:
        print("%-6g" % xi + "".join("%11.2e" % float(r["basin_own_rel"]) for g in LEVELS for r in rows
                                     if r["group"] == g and float(r["xi1"]) == xi))
    svg = Svg(760)
    y0 = caption(svg, 16, 22, "Each harmonic level's own Newton basin against the readout radius, D 1000, M 8",
                 "Offset in one level's unknowns, read on its own harmonic rows; basin σ_own/c_own relative to the "
                 "level's size. Above the dashed line is above B₂.")
    x, y, w, h = 96, y0 + 8, 560, 330
    xm, yl = axes(svg, x, y, w, h, (0.09, 0.21), (-20, 5), "readout radius ξ₁ (x₀ = ξ₁ √n)",
                  "own basin (relative, log scale)", xfmt=lambda v: "%g" % v,
                  yfmt=lambda v: "10" + str(int(v)).translate(SUP))
    ym = lambda v: yl(math.log10(v))
    by = ym(b2)
    svg.add(f'<line x1="{x}" y1="{by:.1f}" x2="{x + w}" y2="{by:.1f}" stroke="{INK_SOFT}" stroke-width="1.5" '
            f'stroke-dasharray="6 4"/>')
    svg.text(x + w - 4, by - 6, "B₂ = " + sci(b2), size=11, fill=INK, anchor="end")
    for i, g in enumerate(LEVELS):
        pts = sorted((float(r["xi1"]), float(r["basin_own_rel"]), r["valid"]) for r in rows if r["group"] == g)
        path = " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b, _ in pts)
        svg.add(f'<polyline points="{path}" fill="none" stroke="{SERIES[i]}" stroke-width="1.5"/>')
        for a, b, v in pts:
            shape = "circle" if v == "1" else "square"
            marker(svg, shape, xm(a), ym(b), SERIES[i], "%s at ξ₁ %g: %.2e%s" % (
                NAMES[g], a, b, "" if v == "1" else " (stored #1148 probe, validity not measured)"))
    p3 = [float(r["basin_own_rel"]) for r in rows if r["group"] == "P3" and float(r["xi1"]) == 0.10]
    if p3:
        callout(svg, xm(0.10), ym(p3[0]), "ξ₁ 0.10: all ≥ B₂", dx=30, dy=170)
    d2 = [float(r["basin_own_rel"]) for r in rows if r["group"] == "Delta" and float(r["xi1"]) == 0.2]
    if d2:
        callout(svg, xm(0.2), ym(d2[0]), "ξ₁ 0.2 (#1148): Δ %s" % sci(d2[0]), dx=-20, dy=-150)
    legend(svg, x + w, y - 10, [(NAMES[g], SERIES[i]) for i, g in enumerate(LEVELS)])
    better_hint(svg, x, y, w, h, where="right", label="wider")
    svg.text(x, y + h + 52, "circle: t2b_probe.py with the q(2s)/q(s) check (valid);  square: the stored #1148 probe "
             "(no validity check)", size=10)
    hgt = footnote(svg, [o.get("src", "t2b_probe.py, trackb2_gate2.csv")], host_specs(), [], y + h + 64,
                   repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(hgt))
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
