#!/usr/bin/env python3
"""The second zero of the truncated inner selection problem at M = 3 and M = 5, against the second zero of S1 from the
summed amplitude series, in the (A, w/w_inf) plane; and the known zero's M = 3 -> 5 move at the same scale of offsets.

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
    s5 = pick(R, "second", "5", "grid winding + bilinear zero (11x11)")
    si = pick(R, "second", "inf", "S1")
    k3 = pick(R, "known", "3", "hier.py")
    k5 = pick(R, "known", "5", "hier.py")

    svg = Svg(1000)
    svg.text(16, 24, "From M = 3 to M = 5 the second zero moves toward S₁'s second zero", size=14, fill=INK,
             weight="bold")
    X, W, H = 90, 800, 260
    y = caption(svg, 16, 52, "a. Second zero",
                "M = 3 full solve, M = 5 zero of r₁ (winding cell dashed, bilinear zero in it), and S₁'s second zero "
                "from the summed amplitude series.")
    xm, ym = axes(svg, X, y, W, H, (3.64, 3.79), (1.09, 1.135), "A", "ω/ω∞",
                  xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:.3f}")
    a0, a1 = (float(t) for t in s5["cell_A"].split("-"))
    w0, w1 = (float(t) for t in s5["cell_w"].split("-"))
    rect(svg, xm, ym, a0, a1, w0, w1, SERIES[1])
    p3 = (xm(float(s3["A"])), ym(float(s3["w_over_winf"])))
    p5 = (xm(float(s5["A"])), ym(float(s5["w_over_winf"])))
    pi = (xm(float(si["A"])), ym(float(si["w_over_winf"])))
    arrow(svg, *p3, *p5, INK_SOFT)
    marker(svg, "circle", *p3, SERIES[0], f"M 3: A {float(s3['A']):.6f}, w/w_inf {float(s3['w_over_winf']):.6f}")
    marker(svg, "circle", *p5, SERIES[1], f"M 5: A {float(s5['A']):.6f}, w/w_inf {float(s5['w_over_winf']):.6f}")
    marker(svg, "square", *pi, SERIES[-1], f"S1: A ~{float(si['A']):.4f}, w/w_inf {float(si['w_over_winf']):.5f}")
    callout(svg, *p3, "M = 3", dx=-60, dy=-26)
    callout(svg, *p5, "M = 5", dx=60, dy=-40)
    callout(svg, *pi, "S₁ (M → ∞)", dx=70, dy=24)
    legend(svg, X + W - 10, y + H - 14, [("M = 3", SERIES[0]), ("M = 5", SERIES[1]), ("S₁, summed series", SERIES[-1])])
    better_hint(svg, X, y, W, H, where="axis", label="larger A")

    d3 = (float(s3["A"]) - float(si["A"]), float(s3["w_over_winf"]) - float(si["w_over_winf"]))
    d5 = (float(s5["A"]) - float(si["A"]), float(s5["w_over_winf"]) - float(si["w_over_winf"]))
    y2 = caption(svg, 16, y + H + 62, "b. Known zero, for scale",
                 f"Its M = 3 → 5 move: {float(k5['A']) - float(k3['A']):+.4f} in A, "
                 f"{float(k5['w_over_winf']) - float(k3['w_over_winf']):+.4f} in ω/ω∞. The second zero's offsets from "
                 f"S₁: ({d3[0]:+.3f}, {d3[1]:+.4f}) at M = 3, ({d5[0]:+.3f}, {d5[1]:+.4f}) at M = 5.")
    xm2, ym2 = axes(svg, X, y2, W, 160, (2.715, 2.73), (0.995, 1.02), "A", "ω/ω∞",
                    xfmt=lambda v: f"{v:.3f}", yfmt=lambda v: f"{v:.3f}")
    q3 = (xm2(float(k3["A"])), ym2(float(k3["w_over_winf"])))
    q5 = (xm2(float(k5["A"])), ym2(float(k5["w_over_winf"])))
    arrow(svg, *q3, *q5, INK_SOFT)
    marker(svg, "circle", *q3, SERIES[0], f"known M 3: A {float(k3['A']):.6f}, w/w_inf {float(k3['w_over_winf']):.6f}")
    marker(svg, "circle", *q5, SERIES[1], f"known M 5: A {float(k5['A']):.6f}, w/w_inf {float(k5['w_over_winf']):.6f}")
    better_hint(svg, X, y2, W, 160, where="axis", label="larger A")
    sources = [f"solver/inner_stokes/data/second_zero_by_M.csv at choptuik-large-d {stamp}"]
    machine = "Solves on an Apple M5 Mac (raw I1272-mac); S₁ from raw I82-win2 via notes/HARMONY.md"
    height = footnote(svg, sources, machine,
                      ["M = 5 second zero: solves stop at r₃ 1e-4 to 1e-2 and r₁ is noisy to 30% next to the zero; "
                       "located to one cell"], y2 + 160 + 50, REPO)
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
