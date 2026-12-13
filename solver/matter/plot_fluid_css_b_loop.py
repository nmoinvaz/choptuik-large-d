#!/usr/bin/env python3
"""Hunter's B branch of the relativistic fluid (p = k rho) as a loop: its three legs in (k, z_s/sqrt k) and the ratio of
the two sonic slopes along the third leg (notes/HARMONY.md, "Relativistic Hunter A and B, p = k rho").

    python3 solver/matter/plot_fluid_css_b_loop.py [-o solver/matter/data/fluid_css_b_loop.svg]

Data: solver/matter/data/fluid_css_b_branch.csv (legs 1 and 2), fluid_css_b_resonance_track.csv (leg 3 to k0, and the
original branch near k0) and fluid_css_hunterB.csv (the original branch at k = 0.05 and 0.1). Prints the plotted ends.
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
K0, Y0, R0 = 0.0847683, 1.115283, 1695  # where leg 3 meets the original branch (notes/HARMONY.md, estimates)
GRAY = SERIES[-1]
FILES = ("fluid_css_b_branch.csv", "fluid_css_b_resonance_track.csv", "fluid_css_hunterB.csv")


def rows(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def polyline(svg, pts, color, width=2, dash=None):
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add('<polyline points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) +
            f'" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')


def draw(stamp):
    br, tr = rows(FILES[0]), rows(FILES[1])
    hb = [r for r in rows(FILES[2]) if 0.04 <= float(r["k"]) <= 0.12]
    legs = {n: [(float(r["k"]), float(r["y"])) for r in br if r["leg"] == n] for n in ("leg1", "leg2")}
    leg3 = [(float(r["k"]), float(r["y"]), float(r["ratio"])) for r in tr if r["curve"] == "leg3"]
    orig = [(float(r["k"]), float(r["y"]), float(r["ratio"])) for r in tr if r["curve"] == "B_lam0"]
    orig_b = sorted([(float(r["k"]), float(r["y_z"])) for r in hb] + [(k, y) for k, y, _ in orig])
    print(f"{'curve':<11} {'points':>6} {'k from':>10} {'k to':>10} {'z_s/sqrt k':>11} {'last ratio':>11}")
    for name, pts in (("leg 1", legs["leg1"]), ("leg 2", legs["leg2"])):
        print(f"{name:<11} {len(pts):>6} {pts[0][0]:>10.6f} {pts[-1][0]:>10.6f} {pts[-1][1]:>11.6f} {'':>11}")
    print(f"{'leg 3':<11} {len(leg3):>6} {leg3[0][0]:>10.6f} {leg3[-1][0]:>10.7f} {leg3[-1][1]:>11.6f} "
          f"{leg3[-1][2]:>11.7f}")
    print(f"{'original B':<11} {len(orig_b):>6} {orig_b[0][0]:>10.6f} {orig_b[-1][0]:>10.6f} {orig_b[-1][1]:>11.6f}")

    svg = Svg(1000)
    svg.text(16, 24, "Perfect fluid, Hunter's B branch: the third leg closes the branch into a loop", size=14,
             fill=INK, weight="bold")
    X, W, H = 90, 800, 260
    y = caption(svg, 16, 52, "a. The branch in (k, z_s/√k)",
                "Leg 1 starts on the original B branch at k = 0.1 and folds at k = 0.10718; leg 2 folds back at "
                "k = 0.0560; leg 3 meets the original branch at k₀.")
    xm, ym = axes(svg, X, y, W, H, (0.05, 0.11), (1.11, 1.20), "k (equation of state, p = kρ)", "z_s / √k",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2f}")
    polyline(svg, [(xm(k), ym(v)) for k, v in legs["leg1"]], SERIES[0])
    polyline(svg, [(xm(k), ym(v)) for k, v in legs["leg2"]], SERIES[1])
    polyline(svg, [(xm(k), ym(v)) for k, v, _ in leg3], SERIES[2])
    polyline(svg, [(xm(k), ym(v)) for k, v in orig_b], GRAY, 1.5, dash="5 4")
    for r in hb:
        k, v = float(r["k"]), float(r["y_z"])
        marker(svg, "circle", xm(k), ym(v), GRAY, f"original B at k {r['k']}: z_s/√k {v:.6f}")
    callout(svg, xm(K0), ym(Y0), f"k₀ = {K0}, R₀ = {R0}", dx=50, dy=-22)
    legend(svg, X + W - 10, y + 18, [("leg 1", SERIES[0]), ("leg 2", SERIES[1]), ("leg 3", SERIES[2]),
                                     ("original B (dashed: joined between its points)", GRAY)])
    better_hint(svg, X, y, W, H, where="axis", label="larger k")

    y2 = caption(svg, 16, y + H + 62, "b. The ratio λ₀/λ₁ of the two sonic slopes",
                 "Leg 3 leaves the sonic point along λ₁ and touches ratio 2 at k₀ without crossing (ε = 2λ₁ − λ₀ ≈ "
                 "−c(k₀ − k)²); the original branch crosses 2 there.")
    xm2, ym2 = axes(svg, X, y2, W, H, (0.055, 0.087), (1.92, 2.04), "k (equation of state, p = kρ)", "λ₀ / λ₁",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2f}")
    svg.line(X, ym2(2.0), X + W, ym2(2.0), INK_SOFT, 1)
    svg.text(X + 6, ym2(2.0) - 6, "2:1 resonance", size=10, anchor="start")
    polyline(svg, [(xm2(k), ym2(r)) for k, _, r in leg3], SERIES[2])
    polyline(svg, [(xm2(k), ym2(r)) for k, _, r in orig], GRAY)
    callout(svg, xm2(K0), ym2(2.0), "touch at k₀", dx=-40, dy=30)
    legend(svg, xm2(0.08), y2 + 18, [("leg 3", SERIES[2]), ("original B", GRAY)])
    better_hint(svg, X, y2, W, H, where="axis", label="toward k₀")
    sources = [f"solver/matter/data/{', '.join(FILES)} at choptuik-large-d {stamp}"]
    height = footnote(svg, sources, "computed on Fly sprites (raw AC78b-sprite2 to AC78d-sprite2)", [],
                      y2 + H + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(DATA, "fluid_css_b_loop.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(*[os.path.join(DATA, f) for f in FILES])
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
