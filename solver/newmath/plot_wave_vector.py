#!/usr/bin/env python3
"""plot_wave_vector.py [--check] [--mutate=ring]: the D where growth ends against l, for the test wave and the vector type (#1335).

Writes solver/newmath/wave_second_vector.svg from wave_second_vector_ends.csv (wave_second.py rates --field=vector).
--check writes nothing and exits 1 when the file differs from what the data give.  --mutate=ring puts the rings' end at 3.47,
so --check must fail.
"""
import csv
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402

MERGE, SPREAD = 3.4625, 0.0012
NAME = "wave_second_vector.svg"


def ends():
    with open(os.path.join(HERE, "wave_second_vector_ends.csv")) as f:
        rows = list(csv.DictReader(f))
    return {field: sorted((int(r["l"]), float(r["growth_ends"])) for r in rows if r["field"] == field)
            for field in ("test", "vector")}


def figure(data, merge):
    svg = G.Svg(900)
    y = G.caption(svg, 16, 26, "The vector type stops growing at a lower D than the test wave",
                  "The D where the growth rate of the leading wave on solution 1 changes sign, from rates at D = 3.45, 3.475, "
                  "3.5 and 3.55.")
    top, H = y + 16, 420
    X, Y = G.axes(svg, 76, top, 780, H, (1.7, 19.0, "log"), (3.45, 3.57), "angular number l (log scale)",
                  "D where growth ends", xfmt=lambda v: "%g" % v, yfmt=lambda v: "%.2f" % v)
    svg.add('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" opacity="0.18"/>'
            % (X(1.7), Y(MERGE + SPREAD), X(19) - X(1.7), Y(MERGE - SPREAD) - Y(MERGE + SPREAD), G.INK_SOFT))
    svg.add('<path d="M%.1f %.1fH%.1f" stroke="%s" stroke-width="1.6" stroke-dasharray="7 4"/>'
            % (X(1.7), Y(merge), X(19), G.INK_SOFT))
    svg.text(X(1.8), Y(merge) + 17, "the two light rings merge, D ≈ %.4f" % merge, size=12.5, fill=G.INK_SOFT)
    kinds = (("test", "circle", G.SERIES[0], -11, "test wave"), ("vector", "square", G.SERIES[1], 20, "vector type"))
    for field, shape, color, dy, label in kinds:
        svg.add('<polyline fill="none" stroke="%s" stroke-width="2" points="%s"/>'
                % (color, " ".join("%.1f,%.1f" % (X(l), Y(D)) for l, D in data[field])))
        for l, D in data[field]:
            G.marker(svg, shape, X(l), Y(D), color, "%s, l = %d: %.4f" % (label, l, D))
            shift = 10 if field == "vector" and l == 3 else 0      # clear of the line from l = 2
            svg.text(X(l) + shift, Y(D) + dy, "%.4f" % D, size=12, fill=G.INK, anchor="middle", tabular=True)
    ky = top + H + 58
    for k, (field, shape, color, dy, label) in enumerate(kinds):
        G.marker(svg, shape, 80 + k * 160, ky - 4, color, label)
        svg.text(94 + k * 160, ky, label, size=12.5, fill=G.INK)
    h = G.footnote(svg, ["wave_second_vector_ends.csv (wave_second.py)"], None,
                   ["numerical evidence; float64; linear waves on the fixed background"], ky + 6,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def main():
    mutate = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
    data = ends()
    for field, got in data.items():
        print(field, " ".join("l=%d %.4f" % g for g in got))
    want = figure(data, 3.47 if mutate == "ring" else MERGE)
    path = os.path.join(HERE, NAME)
    if "--check" in sys.argv:
        with open(path) as f:
            same = f.read() == want
        print(NAME, "is current" if same else "DIFFERS")
        return int(not same)
    with io.open(path, "w", newline="") as f:
        f.write(want)
    return 0


if __name__ == "__main__":
    sys.exit(main())
