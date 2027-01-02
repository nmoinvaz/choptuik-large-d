#!/usr/bin/env python3
"""plot_tune_three.py: the distance to solution 2 against time, with one to three tuned numbers, on the same data and from data farther
and farther off (notes/TUNE_THREE.md).

    python3 solver/newmath/plot_tune_three.py             writes the four figures tune_three*.svg and prints the tables
    python3 solver/newmath/plot_tune_three.py --check     compares fresh drawings with the stored ones
    python3 solver/newmath/plot_tune_three.py --check --mutate=drop    leaves out each curve's last row: must exit 1

The rows are data/tune_three_same5.csv, data/tune_three_same.csv, data/tune_three_distance.csv and data/tune_three_far.csv, written
by `tune_three.py table`. How far off each run's data start, and how far it was tuned, are in data/tune_three_runs.csv, written by
`tune_three.py summary`.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "hp"))
from data_graphs import INK_SOFT, SERIES, Svg, axes, footnote  # noqa: E402

DATA = os.path.join(ROOT, "data")
HALF_PERIOD = 3.848154261257079
PIECES = 24


def load(name, mutate):
    rows = {}
    for r in csv.DictReader(open(os.path.join(DATA, name))):
        rows.setdefault(r["tuned" if name.endswith("distance.csv") else "case"], []).append((float(r["clock"]), float(r["distance"])))
    if mutate == "drop":
        rows = {k: v[:-1] for k, v in rows.items()}
    return rows


def near_labels(rows):
    names = {"3": "three tuned numbers", "2": "two tuned numbers", "1": "one tuned number", "w": "two tuned, third set for a wrong mode"}
    return {k: names[k] for k in names if k in rows}


def far_labels(rows):
    runs = {r["case"]: r for r in csv.DictReader(open(os.path.join(DATA, "tune_three_runs.csv")))}
    return {k: f"{100 * float(runs[k]['data_largest']):.2g} % off, tuned to s = {int(runs[k]['solved_to']) * HALF_PERIOD / PIECES:.1f}" for k in rows}


def same_labels(rows):
    runs = {r["case"]: r for r in csv.DictReader(open(os.path.join(DATA, "tune_three_runs.csv")))}
    names = {"b1": "one tuned number", "b2": "two tuned numbers", "b3": "three tuned numbers", "m1": "one tuned number", "m2": "two tuned numbers",
             "c1": "three tuned numbers", "tri": "three, other shapes"}
    return {k: f"{names[k]}: {100 * float(runs[k]['data_largest']):.2g} % off" for k in names if k in rows}


def draw(rows, labels, title, subtitle, sources):
    svg = Svg(940)
    svg.text(16, 24, title, size=15, fill=INK_SOFT, weight="bold")
    svg.text(16, 42, subtitle, size=11)
    smax = math.ceil(max(s for v in rows.values() for s, _ in v))
    lo = min(d for v in rows.values() for _, d in v)
    x, y, w, h = 80, 70, 590, 360
    xm, ym = axes(svg, x, y, w, h, (0, smax), (10 ** math.floor(math.log10(lo)), 1.0, "log"), "clock s = −ln R (R: radius of the slice)",
                  "distance to solution 2 (share of its size)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for i, (k, label) in enumerate(labels.items()):
        pts = [(s, min(d, 1.0)) for s, d in rows[k]]
        svg.add('<path d="' + " ".join(("M" if j == 0 else "L") + f"{xm(s):.1f},{ym(d):.1f}" for j, (s, d) in enumerate(pts))
                + f'" fill="none" stroke="{SERIES[i]}" stroke-width="1.8"/>')
        svg.text(x + w + 14, y + 16 + 20 * i, label, size=12, fill=SERIES[i], weight="bold")
    height = footnote(svg, ["solver/newmath/tune_three.py over flow_cascade (double-double)", sources], "", [], y + h + 44,
                      repo_url="https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(height)


FIGURES = [
    ("tune_three_same5.svg", "tune_three_same5.csv", same_labels, "The same data, larger shape: one, two and three numbers tuned",
     "same smooth shape added to solution 2 in all; percent: how far the tuned starting data are off (the curves are field distances, smaller)",
     "rows: data/tune_three_same5.csv, data/tune_three_runs.csv"),
    ("tune_three_same.svg", "tune_three_same.csv", same_labels, "The same data, smaller shape: one, two and three numbers tuned",
     "same smooth shape added to solution 2 in all; percent: how far the tuned starting data are off (the curves are field distances, smaller)",
     "rows: data/tune_three_same.csv, data/tune_three_runs.csv"),
    ("tune_three.svg", "tune_three_distance.csv", near_labels, "Collapse data near solution 2: how long each stays near it",
     "same smooth shape added to solution 2, tuned data 2.5 to 8 % off; each also tunes where the collapse ends",
     "rows: data/tune_three_distance.csv"),
    ("tune_three_far.svg", "tune_three_far.csv", far_labels, "Data farther from solution 2, three numbers tuned",
     "percent: how far the starting data are off (the curves are field distances, smaller); tuning farther from farther off takes more work",
     "rows: data/tune_three_far.csv, data/tune_three_runs.csv"),
]


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
    if mutate and "--check" not in sys.argv:
        sys.exit("--mutate needs --check: it must not write a picture")
    ok = True
    for figure, name, labels, title, subtitle, sources in FIGURES:
        rows = load(name, mutate)
        text = draw(rows, labels(rows), title, subtitle, sources)
        out = os.path.join(HERE, figure)
        if "--check" in sys.argv:
            same = open(out).read() == text
            ok &= same
            print(f"{figure}: " + ("matches its rows" if same else "does NOT match its rows"))
            continue
        open(out, "w").write(text)
        print(f"{figure}\ncurve  rows  first clock past distance 0.1  smallest distance")
        for k, v in sorted(rows.items()):
            leave = next((s for s, d in v if d > 0.1 and s > next((a for a, b in v if b < 0.1), 1e9)), None)
            print(f"{k:5s}  {len(v):4d}  {'never' if leave is None else f'{leave:.3f}':>29}  {min(d for _, d in v):.3e}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
