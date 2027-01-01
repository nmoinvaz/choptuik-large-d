#!/usr/bin/env python3
"""plot_tune_three.py: the distance to solution 2 against time with one, two and three tuned numbers (notes/TUNE_THREE.md).

    python3 solver/newmath/plot_tune_three.py             writes solver/newmath/tune_three.svg and prints the table
    python3 solver/newmath/plot_tune_three.py --check     compares a fresh drawing with the stored one
    python3 solver/newmath/plot_tune_three.py --check --mutate=drop    leaves out each curve's last row: must exit 1

The rows are data/tune_three_distance.csv, written by `tune_three.py table`.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "hp"))
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote  # noqa: E402

CSV = os.path.join(ROOT, "data", "tune_three_distance.csv")
OUT = os.path.join(HERE, "tune_three.svg")
LABELS = {"3": "three tuned numbers", "2": "two tuned numbers", "1": "one tuned number", "w": "two tuned, third set for a wrong mode"}
COLORS = {"3": SERIES[0], "2": SERIES[1], "1": SERIES[2], "w": SERIES[3]}


def load(mutate):
    rows = {}
    for r in csv.DictReader(open(CSV)):
        rows.setdefault(r["tuned"], []).append((float(r["clock"]), float(r["distance"])))
    if mutate == "drop":
        rows = {k: v[:-1] for k, v in rows.items()}
    return rows


def draw(rows):
    svg = Svg(940)
    svg.text(16, 24, "Collapse data 1 % away from solution 2: how long each stays near it", size=15, fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "same smooth shape added to solution 2 in all three; only the number of tuned numbers differs "
             "(each also tunes where the collapse ends)", size=11)
    smax = math.ceil(max(s for v in rows.values() for s, _ in v))
    lo = min(d for v in rows.values() for _, d in v)
    x, y, w, h = 80, 70, 590, 360
    xm, ym = axes(svg, x, y, w, h, (0, smax), (10 ** math.floor(math.log10(lo)), 1.0, "log"), "clock s = −ln R (R: radius of the slice)",
                  "distance to solution 2 (share of its size)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for i, k in enumerate(k for k in LABELS if k in rows):
        pts = [(s, min(d, 1.0)) for s, d in rows[k]]
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xm(s):.1f},{ym(d):.1f}" for j, (s, d) in enumerate(pts))
                + f'" fill="none" stroke="{COLORS[k]}" stroke-width="1.8"/>')
        svg.text(x + w + 14, y + 16 + 20 * i, LABELS[k], size=12, fill=COLORS[k], weight="bold")
    height = footnote(svg, ["solver/newmath/tune_three.py over flow_cascade (double-double)", "rows: data/tune_three_distance.csv"], "", [],
                      y + h + 44, repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(height)


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
    rows = load(mutate)
    text = draw(rows)
    if "--check" in sys.argv:
        same = open(OUT).read() == text
        print("stored figure " + ("matches its rows" if same else "does NOT match its rows"))
        return 0 if same else 1
    open(OUT, "w").write(text)
    print("tuned  rows  clock at distance 0.1  smallest distance")
    for k, v in sorted(rows.items()):
        leave = next((s for s, d in v if d > 0.1), None)
        print(f"{k:5s}  {len(v):4d}  {'never' if leave is None else f'{leave:.3f}':>21}  {min(d for _, d in v):.3e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
