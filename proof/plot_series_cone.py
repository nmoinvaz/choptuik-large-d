"""Draw series_cone.svg, the count of A_series_cone.md section 4 (#1329).

    python3 proof/plot_series_cone.py [--check]

What is free at the center, what is free at the cone, what must agree on the middle circle, and the one number left. Counts
only, no data. --check compares with the stored file. Standard library only.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "hp")]
import data_graphs as G  # noqa: E402

SVG = os.path.join(HERE, "series_cone.svg")


def box(svg, x, y, w, h, color, title, lines):
    svg.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{G.SURFACE}" stroke="{color}" stroke-width="2"/>')
    svg.text(x + 12, y + 24, title, size=13, fill=G.INK, weight="bold")
    for i, s in enumerate(lines):
        svg.text(x + 12, y + 48 + 17 * i, s, size=12, fill=G.INK)


def arrow(svg, x1, y, x2, label):
    svg.line(x1, y, x2, y, G.INK_SOFT, 1.5)
    d = 7 if x2 > x1 else -7
    svg.add(f'<path d="M{x2},{y} L{x2 - d},{y - 4} L{x2 - d},{y + 4} Z" fill="{G.INK_SOFT}"/>')
    svg.text((x1 + x2) / 2, y - 7, label, size=10, anchor="middle")


def picture():
    svg = G.Svg(860, surface="#ffffff")
    G.caption(svg, 24, 30, "Why the echo length comes out discrete: functions against functions, one number against one number",
              "Spherical collapse in D = n + 2 dimensions, solution near the center and near the light cone, joined on a middle circle.")
    y, w, h = 84, 236, 150
    xs = (24, 312, 600)
    box(svg, xs[0], y, w, h, G.SERIES[0], "Center, x = 0", ["Free: two periodic functions,", "p₁(θ) and c₀(θ).", "The rest follows from the series", "in x (convergent, proved).", "", "Any echo length is allowed here."])
    box(svg, xs[1], y, w, h, G.SERIES[2], "Middle circle, x = 0.4", ["Must agree from both sides:", "p, m and c, three functions.", "a then agrees, by the constraint", "(if the mean of A is not zero).", "", "Nothing is free here."])
    box(svg, xs[2], y, w, h, G.SERIES[1], "Light cone, x = 1", ["Free: one periodic function,", "m₀(θ). The clock keeps the", "cone at x = 1.", "The rest follows from the series", "in 1 − x (convergent, proved).", "Smoothness here picks the length."])
    arrow(svg, xs[0] + w, y + 75, xs[1], "in x")
    arrow(svg, xs[2], y + 75, xs[1] + w, "in x")
    ty = y + h + 40
    svg.text(24, ty, "The count", size=13, fill=G.INK, weight="bold")
    cols = (24, 250, 520)
    for x, s in zip(cols, ("", "unknowns", "conditions")):
        svg.text(x, ty + 26, s, size=12, fill=G.INK, weight="bold")
    rows = [("periodic functions", "3: p₁, c₀ at the center, m₀ at the cone", "3: p, m, c agree on the circle"),
            ("numbers", "1: the echo length Δ", "1: a phase, which removes the shift of τ"),
            ("what follows", "a square system: isolated solutions where its linear part is invertible", ""),
            ("what does not follow", "that a solution exists, that the linear part is invertible, or that it is unique", "")]
    for i, (a, b, c) in enumerate(rows):
        yy = ty + 52 + 24 * i
        svg.line(24, yy - 16, 836, yy - 16, G.GRID)
        svg.text(cols[0], yy, a, size=12, fill=G.INK)
        svg.text(cols[1], yy, b, size=12, fill=G.INK_SOFT)
        if c:
            svg.text(cols[2], yy, c, size=12, fill=G.INK_SOFT)
    yy = ty + 52 + 24 * 4
    svg.line(24, yy - 16, 836, yy - 16, G.GRID)
    svg.text(24, yy + 6, "One number left: Δ against the shift of τ. Fredholm index 0 is not shown (A_series_cone.md 4.4).", size=12, fill=G.INK, weight="bold")
    foot = G.footnote(svg, ["proof/A_series_cone.md sections 2 to 4, proof/check_series_cone.py"], None, [], yy + 24, "github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(foot)


def main():
    text = picture()
    if "--check" in sys.argv:
        ok = open(SVG, encoding="utf-8", newline="").read() == text; print("pass" if ok else "FAIL: series_cone.svg is not what this script draws"); return int(not ok)
    open(SVG, "w", encoding="utf-8", newline="\n").write(text); print("wrote", SVG); return 0


if __name__ == "__main__":
    sys.exit(main())
