#!/usr/bin/env python3
"""plot_scalar_waves.py [--check] [--mutate=rate, which moves one point and must make --check exit 1]: solver/newmath/scalar_waves.svg, the leading rate of the waves on solution 1 against D: a weak test field, the metric's waves of vector type and those of scalar type
(field and metric together), from ring_waves_rates.csv, vector_waves_test.csv, vector_waves_rates.csv and scalar_waves_rates.csv (ring_waves.py, vector_waves.py, scalar_waves.py).  For the scalar
type it draws the rightmost rate that keeps both constraints."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

LS = [2, 3, 4, 6, 8]


def rows_of(files, physical=False):
    """{(D, l): row}: rank 1, or with `physical` the rightmost row that keeps the constraints"""
    out = {}
    for f in files:
        for r in csv.DictReader(open(os.path.join(HERE, f), encoding="utf-8")):
            if r["mutate"] or (r["physical"] != "1" if physical else r["rank"] != "1"):
                continue
            key = (float(r["D"]), int(r["l"]))
            if key not in out or float(r["re"]) > float(out[key]["re"]):
                out[key] = r
    return out


def main():
    data = [("Test field", rows_of(["ring_waves_rates.csv", "vector_waves_test.csv"])), ("Vector type", rows_of(["vector_waves_rates.csv"])),
            ("Scalar type (field and metric)", rows_of(["scalar_waves_rates.csv"], physical=True))]
    if "--mutate=rate" in sys.argv:
        r = data[2][1][(4.0, 2)]
        r["re"] = str(float(r["re"]) + 0.05)
    col = ramp(LS)
    lo_D, hi_D = 3.35, 5.05
    vals = [float(r["re"]) for _, rows in data for (D, l), r in rows.items() if l in LS and lo_D <= D <= hi_D]
    lo, hi = min(vals) - 0.1, max(vals) + 0.1
    W, H, step = 270, 420, 325
    svg = G.Svg(1040, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Do waves grow on solution 1? The leading rate against the dimension D",
                  "Above the dark line the wave grows. No whole D lies between 3 and 4: D is a real number here.")
    top = y + 20
    for i, (title, rows) in enumerate(data):
        x0 = 70 + i * step
        svg.text(x0, top - 8, title, size=13, fill=G.INK, weight=700)
        X, Y = G.axes(svg, x0, top, W, H, (lo_D, hi_D), (lo, hi), "dimension D", "leading Re lambda (per unit tau)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.line(x0, Y(0), x0 + W, Y(0), G.INK, 1.6)
        for l in LS:
            pts = sorted((D, r) for (D, ll), r in rows.items() if ll == l and lo_D <= D <= hi_D)
            svg.add(f'<polyline fill="none" stroke="{col[l]}" stroke-width="1.6" points="' + " ".join(f"{X(D):.1f},{Y(float(r['re'])):.1f}" for D, r in pts) + '"/>')
            for D, r in pts:
                good = r["converged"] != "0"
                G.marker(svg, "circle" if good else "cross", X(D), Y(float(r["re"])), col[l], f"D {D:g}, l {l}: Re lambda {float(r['re']):+.4f}" + ("" if good else ", not converged"))
    G.legend(svg, 1000, top + H + 56, [(f"l = {l}", col[l]) for l in LS])
    h = G.footnote(svg, ["solver/newmath/scalar_waves.py, vector_waves.py, ring_waves.py and their CSVs"], None, ["numerical evidence; crosses: not converged to 0.01"], top + H + 68,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "scalar_waves.svg")
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as f:
            same = f.read() == text
        print("scalar_waves.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    assert not any(a.startswith("--mutate") for a in sys.argv), "a mutated graph is not written"
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
