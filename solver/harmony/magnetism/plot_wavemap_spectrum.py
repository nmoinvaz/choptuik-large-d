#!/usr/bin/env python3
"""The l = 0 spectrum of the wave-map profile f0 = 2 arctan(r/sqrt(d - 2)) against 1/d: the Frobenius eigenvalues at
finite d and the series in eps = 1/d of four branches (notes/HARMONY.md, "Wave maps at large d").

    python3 solver/harmony/magnetism/plot_wavemap_spectrum.py [-o solver/harmony/magnetism/data/wavemap_spectrum.svg]

Data: data/wavemap_spectrum.csv and data/wavemap_hierarchy_lambda_k.csv (the eps form, lambda_0 to lambda_40). Each
series is drawn from eps = 0 to where its last term reaches 1e-4, well under a pixel. Prints, for each branch, that
range and the largest difference from the finite-d eigenvalues inside it (float64 sums).
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
DATA = os.path.join(HERE, "data")
sys.path.insert(0, os.path.join(ROOT, "hp"))
from data_graphs import INK, SERIES, Svg, axes, better_hint, callout, footnote, legend, marker  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
FILES = ("wavemap_spectrum.csv", "wavemap_hierarchy_lambda_k.csv")
GRAY = SERIES[-1]
COLORS = {"1": SERIES[0], "2": SERIES[1], "3": SERIES[2], "4": SERIES[3]}


def rows(name):
    with open(os.path.join(DATA, name), newline="") as f:
        return list(csv.DictReader(f))


def draw(stamp):
    spec = [r for r in rows(FILES[0]) if r["rank_below_0"] != "gauge"]
    series = {}
    for r in rows(FILES[1]):
        if r["form"] == "eps" and r["branch"] in COLORS:
            series.setdefault(r["branch"], []).append(float(r["lambda_k"]))

    def lam(b, e):
        return sum(c * e ** k for k, c in enumerate(series[b]))

    # Each curve stops where the series' last term reaches 1e-4
    emax = {b: min(0.25, (1e-4 / abs(c[-1])) ** (1 / (len(c) - 1))) for b, c in series.items()}
    print(f"{'branch':>6} {'d = inf':>14} {'drawn to d':>10} {'finite d inside':>15} {'largest diff':>12}")
    for b in COLORS:
        diffs = {}
        for r in spec:
            e = 1 / float(r["d"])
            if e <= emax[b]:
                g = abs(float(r["lambda"]) - lam(b, e))
                diffs[r["d"]] = min(g, diffs.get(r["d"], g))
        ds = sorted(diffs, key=float)
        print(f"{b:>6} {series[b][0]:>14.10f} {1 / emax[b]:>10.1f} {ds[0] + '-' + ds[-1]:>15} "
              f"{max(diffs.values()):>12.1e}")

    svg = Svg(1000)
    X, Y, W, H = 90, 96, 780, 440
    svg.text(16, 24, "Wave maps: the spectrum of the self-similar profile f₀ and its 1/d series", size=14,
             fill=INK, weight="bold")
    svg.text(16, 42, "Points: the ℓ = 0 eigenvalues at d = 3–12, 20, 50 and 100 (Frobenius solves). Lines: the "
             "series in ε = 1/d to order 40, each drawn where it converges.", size=11)
    svg.text(16, 58, "λ = 1 (time translation, every d) is off the chart. Two eigenvalues cross near d = 5–8, so the "
             "rank of a point does not name its branch.", size=11)
    xm, ym = axes(svg, X, Y, W, H, (0.0, 0.34), (-8.0, 0.0), "ε = 1/d", "eigenvalue λ",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for b, color in COLORS.items():
        pts = [(xm(e), ym(lam(b, e))) for e in [i * emax[b] / 200 for i in range(201)]]
        svg.add('<polyline points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) +
                f'" fill="none" stroke="{color}" stroke-width="2"/>')
        marker(svg, "diamond", xm(0), ym(series[b][0]), color, f"branch {b} at d = ∞: λ = {series[b][0]:.10f}")
    for r in spec:
        marker(svg, "circle", xm(1 / float(r["d"])), ym(float(r["lambda"])), GRAY,
               f"d {r['d']}, rank {r['rank_below_0']}: λ = {float(r['lambda']):.10f}")
    callout(svg, xm(0), ym(-5.0), "λ = −5 − 16/(5d) + …, exact", dx=50, dy=-28)
    callout(svg, xm(1 / 3), ym(-2.0), "d = 3: λ = −2", dx=-30, dy=30)
    legend(svg, X + W, Y - 14, [("branch 1", SERIES[0]), ("2", SERIES[1]), ("3", SERIES[2]), ("4", SERIES[3]),
                                ("finite d", GRAY)])
    better_hint(svg, X, Y, W, H, where="axis", label="toward d = 3")
    sources = [f"solver/harmony/magnetism/data/{', '.join(FILES)} at choptuik-large-d {stamp}"]
    height = footnote(svg, sources, "computed on a Fly sprite (raw AC65b-sprite1)", [], Y + H + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(DATA, "wavemap_spectrum.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(*[os.path.join(DATA, f) for f in FILES])
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
