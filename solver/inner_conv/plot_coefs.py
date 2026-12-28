#!/usr/bin/env python3
"""The size of every coefficient of the center series at D = infinity, solved and with the echo period slightly wrong (#361).

    python3 plot_coefs.py [data/center_coefs.csv] [--out=data/center_coefs.svg]

The table is coef_table.py's: each term's size at u = 0.05. Prints the numbers of both panels.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import SERIES, Svg, axes, caption, footnote, host_specs, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
SHAPE = ["circle", "square", "diamond", "triangle", "cross", "triangle-down", "circle"]
CASES = [("solved", "solved together"), ("1e-6", "period wrong by 1 part in 10⁶"), ("1e-3", "period wrong by 1 part in 10³")]


def power(v):
    """the axis is linear in log10 of the size, so that its marks stay a few decades apart"""
    return "1" if v == 0 else "10" + f"{v:g}".translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


def panel(svg, y, h, title, sub, ylabel, lines, lo, hi):
    """one panel of lines {label: {power: size}} on a log axis; returns its bottom"""
    y = caption(svg, 16, y, title, sub)
    legend(svg, 818, y + 4, [(name, SERIES[i]) for i, name in enumerate(lines)])
    y += 26
    xm, ym = axes(svg, 78, y, 740, h, (0, 41), (math.log10(lo), math.log10(hi)), "power of u (distance from the center, squared)", ylabel, xfmt=lambda v: f"{v:g}", yfmt=power)
    for i, (name, pts) in enumerate(lines.items()):
        keep = [(j, v) for j, v in sorted(pts.items()) if lo <= v <= hi]
        svg.add(f'<path d="M{" L".join(f"{xm(j):.1f},{ym(math.log10(v)):.1f}" for j, v in keep)}" fill="none" stroke="{SERIES[i]}" stroke-width="2"/>')
        for j, v in keep[::2]:
            marker(svg, SHAPE[i], xm(j), ym(math.log10(v)), SERIES[i], f"{name}, power {j}: {v:.2g}")
    return y + h


def main(argv):
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    pos = [a for a in argv if not a.startswith("--")]
    size = {}
    for r in csv.DictReader(open(pos[0] if pos else os.path.join(HERE, "data", "center_coefs.csv"), newline="")):
        size.setdefault((r["case"], int(r["harmonic"])), {})[int(r["power"])] = float(r["size"])
    harm = sorted(m for c, m in size if c == "solved")
    top = {label: {j: max(size[c, m][j] for m in harm) for j in size[c, 1]} for c, label in CASES}
    svg = Svg(900)
    y = panel(svg, 26, 330, "The coefficients of the center series, at infinite dimension",
              "Each line is one harmonic of the wave, 1 to 13. Every coefficient is solved at once. Higher harmonics rise before they fall with the power, and all are falling at power 40.",
              "size of the term at u = 0.05", {f"harmonic {m}": size["solved", m] for m in harm}, 1e-10, 1e2)
    y = panel(svg, y + 84, 300, "The same first coefficients, with the echo period slightly wrong",
              "The largest harmonic at each power. Only the right period keeps the terms small. That is what picks out the solution.",
              "size of the term at u = 0.05", {name: v for name, v in top.items()}, 1e-8, 1e12)
    print("| power | " + " | ".join(f"harmonic {m}" for m in harm) + " | " + " | ".join(top) + " |\n" + "|---" * (len(harm) + len(top) + 1) + "|")
    for j in range(0, 41, 4):
        print(f"| {j} | " + " | ".join(f"{size['solved', m][j]:.1e}" for m in harm) + " | " + " | ".join(f"{v[j]:.1e}" for v in top.values()) + " |")
    height = footnote(svg, ["solver/inner_conv/data/center_coefs.csv (conv.py at 13 harmonics and 40 powers, coef_table.py)"], host_specs(), [], y + 50, REPO)
    open(o.get("out", os.path.join(HERE, "data", "center_coefs.svg")), "w").write(svg.finish(height))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
