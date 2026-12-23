#!/usr/bin/env python3
"""The second zero of the truncated inner selection problem at M = 3, 5, 7 and 9, against the second zero of S1 from the
summed amplitude series, in the (A, w/w_inf) plane, with a close-up near S1's zero; and the known zero's moves at the
same scale of offsets.

    python3 solver/inner_stokes/plot_second_zero_by_M.py [-o OUT.svg]   (default data/second_zero_by_M.svg)

Data: solver/inner_stokes/data/second_zero_by_M.csv. Prints the plotted rows.
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
DATA = os.path.join(HERE, "data")
sys.path.insert(0, os.path.join(ROOT, "hp"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402,E501
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
CSV = os.path.join(DATA, "second_zero_by_M.csv")


def rows():
    with open(CSV, newline="") as f:
        return list(csv.DictReader(f))


def pick(R, zero, M, method_start):
    for r in R:
        if r["zero"] == zero and r["M"] == M and r["method"].startswith(method_start):
            return r
    raise KeyError((zero, M, method_start))


def rect(svg, xm, ym, a0, a1, w0, w1, color):
    x0, x1, y0, y1 = xm(a0), xm(a1), ym(w1), ym(w0)
    svg.add(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{x1 - x0:.1f}" height="{y1 - y0:.1f}" fill="none" '
            f'stroke="{color}" stroke-width="1.5" stroke-dasharray="4 3"/>')


def arrow(svg, x0, y0, x1, y1, color):
    svg.add(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="{color}" stroke-width="1.5"/>')


def draw(stamp):
    R = rows()
    print(f"{'zero':7} {'M':>3} {'A':>12} {'w/w_inf':>12}  method")
    for r in R:
        print(f"{r['zero']:7} {r['M']:>3} {float(r['A']):12.6f} {float(r['w_over_winf']):12.6f}  {r['method']}")
    s3 = pick(R, "second", "3", "hier.py")
    s5 = pick(R, "second", "5", "multiprecision Newton")
    s7 = pick(R, "second", "7", "multiprecision Newton")
    s9 = pick(R, "second", "9", "multiprecision Newton")
    si = pick(R, "second", "inf", "S1")
    k3 = pick(R, "known", "3", "hier.py")
    k5 = pick(R, "known", "5", "hier.py")
    k7 = pick(R, "known", "7", "multiprecision Newton")
    svg = Svg(1000)

    def pt(r, xm, ym):
        return xm(float(r["A"])), ym(float(r["w_over_winf"]))

    def cell(r, xm, ym, color):
        a0, a1 = (float(t) for t in r["cell_A"].split("-"))
        w0, w1 = (float(t) for t in r["cell_w"].split("-"))
        rect(svg, xm, ym, a0, a1, w0, w1, color)

    def off(r, ref):
        return f"({float(r['A']) - float(ref['A']):+.4f}, {float(r['w_over_winf']) - float(ref['w_over_winf']):+.4f})"

    def tip(name, r):
        return f"{name}: A {float(r['A']):.7f}, w/w_inf {float(r['w_over_winf']):.7f}"

    svg.text(16, 24, "From M = 3 to M = 9 the second zero closes in on S₁'s second zero", size=14, fill=INK,
             weight="bold")
    X, W, H = 90, 800, 260
    y = caption(svg, 16, 52, "a. Second zero",
                "M = 3 full solve and Newton zeros at M = 5, 7 and 9 (winding cells dashed), and S₁'s second zero from the summed amplitude series. "
                "The full solves' limit D → ∞ lies on S₁'s mark.")
    xm, ym = axes(svg, X, y, W, H, (3.64, 3.79), (1.09, 1.135), "A", "ω/ω∞",
                  xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:.3f}")
    cell(s5, xm, ym, SERIES[1])
    cell(s7, xm, ym, SERIES[2])
    p3, p5, p7, p9, pi = (pt(r, xm, ym) for r in (s3, s5, s7, s9, si))
    arrow(svg, *p3, *p5, INK_SOFT)
    arrow(svg, *p5, *p7, INK_SOFT)
    marker(svg, "circle", *p3, SERIES[0], tip("M 3", s3))
    marker(svg, "circle", *p5, SERIES[1], tip("M 5", s5))
    marker(svg, "circle", *p7, SERIES[2], tip("M 7", s7))
    marker(svg, "circle", *p9, SERIES[3], tip("M 9", s9))
    marker(svg, "square", *pi, SERIES[-1], f"S1: A ~{float(si['A']):.4f}, w/w_inf {float(si['w_over_winf']):.5f}")
    callout(svg, *p3, "M = 3", dx=-60, dy=-26)
    callout(svg, *p5, "M = 5", dx=60, dy=-40)
    callout(svg, *pi, "M = 7, M = 9 and S₁", dx=100, dy=34)
    legend(svg, X + W - 10, y + H - 14, [("M = 3", SERIES[0]), ("M = 5", SERIES[1]), ("M = 7", SERIES[2]),
                                         ("M = 9", SERIES[3]), ("S₁, summed series", SERIES[-1])])
    better_hint(svg, X, y, W, H, where="axis", label="larger A")

    H2 = 200
    y2 = caption(svg, 16, y + H + 62, "b. Near S₁'s zero",
                 f"Offsets from S₁: {off(s3, si)} at M = 3, {off(s5, si)} at M = 5, {off(s7, si)} at M = 7, "
                 f"{off(s9, si)} at M = 9.")
    xz, yz = axes(svg, X, y2, W, H2, (3.655, 3.680), (1.094, 1.106), "A", "ω/ω∞",
                  xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:.3f}")
    cell(s5, xz, yz, SERIES[1])
    cell(s7, xz, yz, SERIES[2])
    z5, z7, z9, zi = (pt(r, xz, yz) for r in (s5, s7, s9, si))
    arrow(svg, *z5, *z7, INK_SOFT)
    marker(svg, "circle", *z5, SERIES[1], tip("M 5", s5))
    marker(svg, "circle", *z7, SERIES[2], tip("M 7", s7))
    arrow(svg, *z7, *z9, INK_SOFT)
    marker(svg, "circle", *z9, SERIES[3], tip("M 9", s9))
    marker(svg, "square", *zi, SERIES[-1], f"S1: A ~{float(si['A']):.4f}, w/w_inf {float(si['w_over_winf']):.5f}")
    callout(svg, *z5, "M = 5", dx=-70, dy=-24)
    callout(svg, *z7, "M = 7", dx=-80, dy=28)
    callout(svg, *zi, "M = 9 and S₁", dx=90, dy=-30)
    better_hint(svg, X, y2, W, H2, where="axis", label="larger A")

    H3 = 160
    y3 = caption(svg, 16, y2 + H2 + 62, "c. Known zero, for scale",
                 f"Its moves in (A, ω/ω∞): {off(k5, k3)} from M = 3 to 5, {off(k7, k5)} from M = 5 to 7.")
    xm3, ym3 = axes(svg, X, y3, W, H3, (2.715, 2.73), (0.995, 1.02), "A", "ω/ω∞",
                    xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:.3f}")
    q3, q5, q7 = (pt(r, xm3, ym3) for r in (k3, k5, k7))
    arrow(svg, *q3, *q5, INK_SOFT)
    arrow(svg, *q5, *q7, INK_SOFT)
    marker(svg, "circle", *q3, SERIES[0], tip("known M 3", k3))
    marker(svg, "circle", *q5, SERIES[1], tip("known M 5", k5))
    marker(svg, "circle", *q7, SERIES[2], tip("known M 7", k7))
    better_hint(svg, X, y3, W, H3, where="axis", label="larger A")
    sources = [f"solver/inner_stokes/data/second_zero_by_M.csv at choptuik-large-d {stamp}"]
    machine = ("Solves on an Apple M5 Mac (raw I1272-mac, I1272-mac-mp), on a cloud machine for M = 7's zero (I1326-sprite-m7), on an M3 Mac for M = 9 (I1326-macm3/z9) and, for the M = 7 grids, an M5 Pro Mac mini "
               "(raw I1272-mm5-wind); S₁ from raw I82-win2 via notes/HARMONY.md")
    height = footnote(svg, sources, machine,
                      ["M = 7 and M = 9 second zeros: multiprecision Newton at radii 0.10 and 0.09; M = 7's lies inside the winding cell of the 5×5 grid at radius 0.12."], y3 + H3 + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(DATA, "second_zero_by_M.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(CSV)
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
