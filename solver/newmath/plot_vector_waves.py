#!/usr/bin/env python3
"""plot_vector_waves.py [--check]: solver/newmath/vector_waves.svg, the leading rate of the waves on solution 1 against D: the metric's waves of vector type beside the test field, from vector_waves_rates.csv,
ring_waves_rates.csv and vector_waves_test.csv (vector_waves.py, ring_waves.py)"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402


def rows_of(files):
    import csv
    out = {}
    for f in files:
        for r in csv.DictReader(open(os.path.join(HERE, f))):
            if r["rank"] == "1" and not r["mutate"]:
                out[(float(r["D"]), int(r["l"]))] = r
    return out


def main():
    data = [("Vector type: the metric's own waves", rows_of(["vector_waves_rates.csv"])), ("Test field", rows_of(["ring_waves_rates.csv", "vector_waves_test.csv"]))]
    ls = [2, 3, 4, 6, 8, 12, 16, 24]
    col = ramp(ls)
    vals = [float(r["re"]) for _, rows in data for (D, l), r in rows.items() if l in ls]
    lo, hi = min(vals) - 0.1, max(vals) + 0.1
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Do waves grow on solution 1? The leading rate against the dimension D",
                  "Above the dark line the wave grows. Left: gravity's vector-type perturbations. Right: a weak extra field. D is a real number here.")
    top, H, W = y + 20, 420, 400
    for i, (title, rows) in enumerate(data):
        x0 = 80 + i * 480
        svg.text(x0, top - 8, title, size=13, fill=G.INK, weight=700)
        X, Y = G.axes(svg, x0, top, W, H, (3.15, 5.05), (lo, hi), "dimension D", "leading Re lambda (per unit tau)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.line(x0, Y(0), x0 + W, Y(0), G.INK, 1.6)
        for l in ls:
            pts = sorted((D, r) for (D, ll), r in rows.items() if ll == l)
            svg.add(f'<polyline fill="none" stroke="{col[l]}" stroke-width="1.6" points="' + " ".join(f"{X(D):.1f},{Y(float(r['re'])):.1f}" for D, r in pts) + '"/>')
            for D, r in pts:
                G.marker(svg, "circle" if r["converged"] == "1" else "cross", X(D), Y(float(r["re"])), col[l], f"D {D:g}, l {l}: Re lambda {float(r['re']):+.4f}" + ("" if r["converged"] == "1" else ", not converged"))
    G.legend(svg, 960, top + H + 56, [(f"l = {l}", col[l]) for l in ls])
    h = G.footnote(svg, ["solver/newmath/vector_waves.py, ring_waves.py and their CSVs"], None, ["numerical evidence; crosses: not converged to 0.01, not a mode"], top + H + 68, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "vector_waves.svg")
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as f:
            same = f.read() == text
        print("vector_waves.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
