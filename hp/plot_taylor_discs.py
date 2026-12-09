"""Draw the Taylor discs of #1233: circles in the complex D-plane, and the two sheets joined in s = sqrt(D - 3).

    python3 hp/plot_taylor_discs.py <raw>/I1233-mm5 [--out hp/taylor_discs.svg]

Reads method A's real-data radii from real/real_none.jsonl of the raw-data folder I1233-mm5 (hp/taylor_discs.py,
notes/TAYLOR_DISCS.md). The cut's lower end, D = -16.2, is the n_s = -18.2 of the cut formula (#1205, #1206). Prints
the radii it draws as a table.
"""
import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from data_graphs import (GRID, INK, INK_SOFT, SERIES, SURFACE, Svg, axes, better_hint, callout,  # noqa: E402
                         caption, esc, footnote, legend, marker)

CUT_LO, CUT_HI = -16.2, 3.0
CENTERS = [4, 6, 10, 20, 28, 40]  # circles drawn at their expected radius D_j - 3
PAIRS = [(5, 2), (20, 8)]  # the planted complex pairs of P2a and P2b
DATA_LO, DATA_HI = 3.02, 4.5  # the first dip window
PEAK_D = 3.7557

BLUE, ORANGE, GREEN, RED, GRAY = SERIES[0], SERIES[1], SERIES[2], SERIES[7], SERIES[9]


def real_radii(folder):
    """Method A's summary per center on the real rows; R_med only where it gave a radius."""
    out = {}
    with open(os.path.join(folder, "real", "real_none.jsonl")) as f:
        for line in f:
            rec = json.loads(line)
            if rec["method"] == "A":
                out[rec["center"]] = rec["summary"]
    return out


def circle(svg, cx, cy, r, stroke, width=1.5, dash=None, fill="none", fill_opacity=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    fo = f' fill-opacity="{fill_opacity}"' if fill_opacity is not None else ""
    svg.add(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{fill}"{fo} stroke="{stroke}" '
            f'stroke-width="{width}"{d}/>')


def thick(svg, x1, y1, x2, y2, color, width=4, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" '
            f'stroke-width="{width}" stroke-linecap="round"{d}/>')


def d_plane(svg, top, radii):
    """Panel 1: the stacked circles in the complex D-plane."""
    x, w = 70, 640
    re_lo, re_hi, im_hi = -20.0, 45.0, 25.0
    h = w * (2 * im_hi) / (re_hi - re_lo)  # equal scales, so circles stay round
    y = caption(svg, 16, top, "1. Circles stacked along the real axis of the complex D-plane",
                "A Taylor series at a center converges out to the nearest singularity. With only the branch point at "
                "D = 3, each radius is D_j − 3.")
    xm, ym = axes(svg, x, y, w, h, (re_lo, re_hi), (-im_hi, im_hi), "Re D (spacetime dimension)", "Im D",
                  yfmt=lambda v: f"{v:g}i" if v else "0")
    k = w / (re_hi - re_lo)
    svg.add(f'<clipPath id="dbox"><rect x="{x}" y="{y:.1f}" width="{w}" height="{h:.1f}"/></clipPath>')
    svg.add('<g clip-path="url(#dbox)">')
    for c in CENTERS:
        circle(svg, xm(c), ym(0), (c - CUT_HI) * k, BLUE, fill=BLUE, fill_opacity=0.05)
    for c, s in sorted(radii.items()):
        if s["verdict"] == "undetermined" and c >= 20:
            circle(svg, xm(c), ym(0), s["R_med"] * k, ORANGE, width=1.8, dash="6 4")
    svg.add("</g>")
    thick(svg, xm(CUT_LO), ym(0), xm(CUT_HI), ym(0), RED, width=5)
    for c in CENTERS:
        marker(svg, "circle", xm(c), ym(0), BLUE, f"center D_j = {c}, expected radius {c - CUT_HI:g}")
    for c, s in sorted(radii.items()):
        if c >= 20:
            left = c - s["R_med"]
            marker(svg, "square", xm(left), ym(0) + 14, ORANGE,
                   f"center {c}: real-data radius {s['R_med']:.3f} = {s['ratio_med']:.3f} x (D_j - 3), "
                   f"reaching D = {left:.2f}")
    marker(svg, "diamond", xm(CUT_HI), ym(0), RED, "branch point D = 3, where Delta ~ sqrt(D - 3)")
    marker(svg, "diamond", xm(CUT_LO), ym(0), RED, "the cut's lower end, D = -16.2 (#1205)")
    for re, im in PAIRS:
        for sgn in (1, -1):
            marker(svg, "cross", xm(re), ym(sgn * im), GRAY, f"planted pair {re} {'+' if sgn > 0 else '-'} {im}i")
    svg.text(xm(-6.6), ym(0) - 10, "cut", size=11, fill=RED, anchor="middle", weight="bold")
    callout(svg, xm(5), ym(2), "planted pair 5 ± 2i: not found", dx=-30, dy=-62)
    callout(svg, xm(20), ym(8), "planted 20 ± 8i: seen above 10⁻⁴, not placed", dx=14, dy=-52)
    s40 = radii.get(40)
    if s40:
        callout(svg, xm(40 - s40["R_med"]), ym(0) + 14, "real-data radii reach D ≈ 0", dx=-40, dy=60)
        svg.text(xm(-19), ym(0) + 96, "the cut formula, whose only singularities", size=10)
        svg.text(xm(-19), ym(0) + 109, "lie on the cut, gives the same radii", size=10)
    better_hint(svg, x, y, w, h, "axis", label="faster convergence")
    legend(svg, x + w, y - 12, [("expected circle, radius D_j − 3", BLUE), ("real-data radius", ORANGE),
                                ("cut [−16.2, 3]", RED), ("planted pair", GRAY)])
    return y + h + 72


def s_plane(svg, top):
    """Panel 2: the two sheets of sqrt(D - 3) joined into one disc."""
    x, w = 70, 380
    lim = 5.5
    rad = math.sqrt(CUT_HI - CUT_LO)
    y = caption(svg, 16, top, "2. Two circles joined: the s = √(D − 3) plane",
                "Above and below the cut, Δ takes the two signs of √(D − 3). In s, the two sheets are two half-discs "
                "glued along the old cut.")
    xm, ym = axes(svg, x, y, w, w, (-lim, lim), (-lim, lim), "Re s", "Im s",
                  yfmt=lambda v: f"{v:g}i" if v else "0")
    k = w / (2 * lim)
    cx, cy, r = xm(0), ym(0), rad * k
    svg.add(f'<path d="M {cx:.1f} {cy - r:.1f} A {r:.1f} {r:.1f} 0 0 1 {cx:.1f} {cy + r:.1f} Z" fill="{BLUE}" '
            f'fill-opacity="0.12" stroke="none"/>')
    svg.add(f'<path d="M {cx:.1f} {cy - r:.1f} A {r:.1f} {r:.1f} 0 0 0 {cx:.1f} {cy + r:.1f} Z" fill="{ORANGE}" '
            f'fill-opacity="0.12" stroke="none"/>')
    circle(svg, cx, cy, r, INK_SOFT, width=1.2, dash="4 3")
    thick(svg, cx, cy - r, cx, cy + r, RED, width=3, dash="7 5")
    thick(svg, xm(math.sqrt(DATA_LO - 3)), cy, xm(math.sqrt(DATA_HI - 3)), cy, GREEN, width=6)
    for sgn in (1, -1):
        marker(svg, "diamond", cx, ym(sgn * rad), RED, f"D = -16.2 maps to s = {'+' if sgn > 0 else '-'}{rad:.3f}i")
    marker(svg, "circle", cx, cy, INK, "D = 3 maps to s = 0, an ordinary point")
    sp = math.sqrt(PEAK_D - 3)
    marker(svg, "triangle", xm(sp), cy, GREEN, f"the peak, D = {PEAK_D}, s = {sp:.4f}")
    svg.text(xm(2.2), ym(2.3), "sheet 1", size=11, fill=BLUE, anchor="middle", weight="bold")
    svg.text(xm(2.2), ym(2.3) + 14, "our real D > 3", size=10, fill=INK_SOFT, anchor="middle")
    svg.text(xm(-2.2), ym(2.3), "sheet 2", size=11, fill=ORANGE, anchor="middle", weight="bold")
    svg.text(xm(-2.2), ym(2.3) + 14, "Δ continued around D = 3", size=10, fill=INK_SOFT, anchor="middle")
    callout(svg, cx, cy, "D = 3", dx=-36, dy=36)
    callout(svg, xm(sp), cy, "peak, D 3.7557", dx=30, dy=-40)
    callout(svg, cx, ym(rad), f"D = −16.2 at ±{rad:.2f}i", dx=34, dy=-14)

    # Notes beside the disc
    tx, ty = x + w + 40, y + 8
    lines = [
        ("What this picture says", INK, "bold"),
        ("The old cut, from −16.2 up to 3, becomes the seam", INK_SOFT, "normal"),
        ("(red dashes). D = 3 is no longer singular, so a series", INK_SOFT, "normal"),
        (f"in s converges in the whole dashed disc, radius {rad:.2f},", INK_SOFT, "normal"),
        ("if Δ has no other singularity within 19.2 of D = 3.", INK_SOFT, "normal"),
        ("", INK_SOFT, "normal"),
        ("The data (green), D 3.02 to 4.5, cover s = 0.14 to 1.22:", INK_SOFT, "normal"),
        ("a quarter of that radius.", INK_SOFT, "normal"),
        ("", INK_SOFT, "normal"),
        ("What #1233 found", INK, "bold"),
        ("Panel 1: from the real axis alone, the circles", INK_SOFT, "normal"),
        ("confirm the cut model but cannot place an off-axis pair.", INK_SOFT, "normal"),
        ("Panel 2: both registered fits in s failed their own", INK_SOFT, "normal"),
        ("planted tests, so the disc is still a hypothesis.", INK_SOFT, "normal"),
        ("", INK_SOFT, "normal"),
        ("What would settle it", INK, "bold"),
        ("Solve Δ on actual circles in the complex plane (#1232)", INK_SOFT, "normal"),
        ("and read the coefficients from the Cauchy integral.", INK_SOFT, "normal"),
    ]
    for i, (s, fill, weight) in enumerate(lines):
        svg.text(tx, ty + 17 * i, s, size=11, fill=fill, weight=weight)
    return y + w + 50


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("folder", help="the raw-data folder I1233-mm5")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "taylor_discs.svg"))
    a = ap.parse_args()
    radii = real_radii(a.folder)

    print(f"{'D_j':>4} {'expected R':>11} {'real R':>8} {'ratio':>6} {'reaches D':>10} verdict")
    for c in sorted(set(CENTERS) | set(radii)):
        s = radii.get(c, {})
        r = s.get("R_med")
        cols = ("-", "-", "-") if r is None else (f"{r:.3f}", f"{s['ratio_med']:.3f}", f"{c - r:.2f}")
        print(f"{c:>4} {c - CUT_HI:>11.3f} {cols[0]:>8} {cols[1]:>6} {cols[2]:>10} {s.get('verdict', 'not run')}")

    svg = Svg(980)
    bottom = d_plane(svg, 24, radii)
    bottom = s_plane(svg, bottom)
    height = footnote(svg, ["radii: hp/taylor_discs.py, method A, raw I1233-mm5, computed on mm5",
                            "cut end −16.2: the cut formula (#1205, #1206)"],
                      "", [], bottom, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    with open(a.out, "w") as f:
        f.write(svg.finish(math.ceil(height)))
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
