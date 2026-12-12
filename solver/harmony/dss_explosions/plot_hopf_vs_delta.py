#!/usr/bin/env python3
"""The period of the cycle born at the kappa-model's Hopf point against Choptuik's Delta/2, from D 4 to infinity, over
1/(D - 2) (notes/HARMONY.md item 6).

    python3 solver/harmony/dss_explosions/plot_hopf_vs_delta.py [-o OUT.svg]   (default data/hopf_vs_delta.svg)

Data: solver/harmony/dss_explosions/data/hopf_vs_delta.csv (hopf_vs_delta.py). Prints the plotted rows.
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
DATA = os.path.join(HERE, "data")
sys.path.insert(0, os.path.join(ROOT, "hp"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402,E501
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
CSV = os.path.join(DATA, "hopf_vs_delta.csv")


def polyline(svg, pts, color, width=2, dash=None):
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add('<polyline points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) +
            f'" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def draw(stamp):
    with open(CSV, newline="") as f:
        rows = list(csv.DictReader(f))
    pts = []
    for r in rows:
        u = 0.0 if r["D"] == "inf" else 1 / (float(r["D"]) - 2)
        pts.append((u, r["D"], float(r["period"]), float(r["half_delta"]), float(r["ratio"])))
    pts.sort()
    print(f"{'D':>5} {'1/(D-2)':>8} {'2pi/Im':>9} {'Delta/2':>9} {'ratio':>8}")
    for u, D, T, h, q in pts:
        print(f"{D:>5} {u:8.4f} {T:9.6f} {h:9.6f} {q:8.5f}")
    top = max(pts, key=lambda p: p[4])
    low = min(pts, key=lambda p: p[4])

    svg = Svg(1000)
    svg.text(16, 24, "κ-model Hopf cycle against Choptuik's echo: close periods, not equal ones", size=14, fill=INK,
             weight="bold")
    X, W, H = 90, 800, 240
    y = caption(svg, 16, 52, "a. The two periods in log-time",
                "2π/Im λ at the κ-model's Hopf point κ_c(D), and half of Choptuik's echoing period Δ(D). "
                "D = ∞ sits at 0.")
    xm, ym = axes(svg, X, y, W, H, (0.0, 0.5), (0.7, 1.8), "1/(D − 2)", "period in log-time",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
    polyline(svg, [(xm(u), ym(h)) for u, _, _, h, _ in pts], SERIES[-1], 1.5, dash="5 4")
    polyline(svg, [(xm(u), ym(T)) for u, _, T, _, _ in pts], SERIES[0], 1.5)
    for u, D, T, h, q in pts:
        marker(svg, "circle", xm(u), ym(T), SERIES[0], f"D {D}: 2pi/Im lambda {T:.6f}, Delta/2 {h:.6f}")
    legend(svg, X + W - 10, y + H - 14, [("2π/Im λ at κ_c (Hopf cycle)", SERIES[0]), ("Δ/2 (Choptuik), dashed", SERIES[-1])])
    better_hint(svg, X, y, W, H, where="axis", label="toward D = 4")

    y2 = caption(svg, 16, y + H + 62, "b. Their ratio",
                 f"{1 - top[4]:.1%} to {1 - low[4]:.1%} below 1 at every D, closest at D {top[1]} ({top[4]:.5f}), "
                 f"{pts[0][4]:.5f} at D = ∞: the ratio does not tend to 1.")
    xm2, ym2 = axes(svg, X, y2, W, H, (0.0, 0.5), (0.984, 1.002), "1/(D − 2)", "(2π/Im λ) / (Δ/2)",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.3f}")
    svg.line(X, ym2(1.0), X + W, ym2(1.0), INK_SOFT, 1)
    svg.text(X + W - 6, ym2(1.0) - 6, "equal periods", size=10, anchor="end")
    polyline(svg, [(xm2(u), ym2(q)) for u, _, _, _, q in pts], SERIES[1], 1.5)
    for u, D, T, h, q in pts:
        marker(svg, "circle", xm2(u), ym2(q), SERIES[1], f"D {D}: ratio {q:.6f}")
    callout(svg, xm2(0.0), ym2(pts[0][4]), f"D = ∞: {pts[0][4]:.5f}", dx=50, dy=20)
    callout(svg, xm2(top[0]), ym2(top[4]), f"D {top[1]}: {top[4]:.5f}", dx=30, dy=-22)
    better_hint(svg, X, y2, W, H, where="axis", label="toward D = 4")
    sources = [f"solver/harmony/dss_explosions/data/hopf_vs_delta.csv at choptuik-large-d {stamp}"]
    height = footnote(svg, sources, "Hopf points computed on an Apple M5 Mac (raw harmony-mac, I377-mac, I1275-mac)",
                      [], y2 + H + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(DATA, "hopf_vs_delta.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(CSV)
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
