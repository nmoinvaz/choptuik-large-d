#!/usr/bin/env python3
"""Where the selection rule at infinite dimension has been searched for solutions, and the ones found (#1326).

    python3 plot_search_map.py collect OUT.csv --NAME=FILE[,FILE...] ...    the cells of 0.1 x 0.1 in (A, w/w_inf) holding a computed point
    python3 plot_search_map.py [data/search_map.csv] [--out=data/search_map.svg]

collect writes data/search_map.csv (columns A_low, w_low, kind, points: one row per cell). Neither collect nor the graph has a control.

FILE is a point list of argcount.py (keys A, wf, re) or third_zero.py (A, w, status), or lines "name A w". NAME is earlier (the counts of #1013,
#1020, #1021, #1326) or now (being computed). A cell holds a computed point; that alone does not exclude a zero in it: only a closed
winding count does. The boxes of the closed count below solution 1 are BOXES.
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, caption, footnote, host_specs, marker  # noqa: E402

DA, DW = 0.1, 0.1
BOXES = [(0.3, 1.7, 0.3, 1.05), (1.7, 2.9, 0.3, 1.1)]     # argcount.py at 3 harmonics: winding 0 with every cell closed; leaf sum 0 with 6 edge cells open, one of them solution 1's
KIND = {"earlier": (SERIES[9], 0.45, "searched in earlier counts"), "low": (SERIES[0], 0.45, "closed count: only solution 1, 5 edge cells open"),
        "now": (SERIES[3], 0.55, "being searched now, no answer yet")}
FOUND = [(2.719237742, 1.000025563), (3.668543, 1.0988427), (4.359122, 1.185592), (4.935217, 1.266926)]      # M = 7
WEAK = [(2.3388, 0.0962), (2.5986, 0.2218), (2.8448, 0.2180), (3.4968, 0.1987)]         # DIRECTION_REVIEW.md; x2_zero_by_M.csv at M = 7


def points(path):
    for line in open(path):
        if line[0] != "{":
            _, a, w = line.split()
            yield float(a), float(w)
            continue
        r = json.loads(line)
        if "wf" in r and r.get("re") is not None and math.isfinite(r["re"]) or r.get("status") == "converged":
            yield float(r["A"]), float(r.get("wf", r.get("w")))


def collect(out, groups):
    cells = {}
    for name, files in groups:
        for f in files.split(","):
            for a, w in points(f):
                if name == "now" and w < 1.05 - 1e-9:
                    continue
                k = math.floor(a / DA + 1e-6), math.floor(w / DW + 1e-6)
                if name == "earlier" or k not in cells or cells[k][0] != "earlier":
                    cells.setdefault(k, [name, 0])[1] += 1
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["A_low", "w_low", "kind", "points"])
        for (i, j), (name, n) in sorted(cells.items()):
            w.writerow([f"{i * DA:.2f}", f"{j * DW:.2f}", name, n])
    print({k: sum(1 for c in cells.values() if c[0] == k) for k in KIND}, "cells")


def main(argv):
    o = [a[2:].split("=", 1) for a in argv if a.startswith("--")]
    pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "collect":
        return collect(pos[1], o)
    svg = Svg(900)
    y = caption(svg, 16, 26, "Where we have looked, at infinite dimension",
                "Shaded cells hold computed points. Numbers mark solutions; crosses are candidates that did not settle as harmonics were added.")
    X, W, H = 78, 740, 470
    xm, ym = axes(svg, X, y + 26, W, H, (0, 6), (0, 3.1), "strength at the center A", "frequency (solution 1 = 1)", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: f"{v:g}")
    x = X
    for color, op, label in KIND.values():
        svg.add(f'<rect x="{x}" y="{y + 4}" width="12" height="12" fill="{color}" fill-opacity="{op}"/>')
        svg.text(x + 17, y + 14, label)
        x += 40 + 6.6 * len(label)
    for r in csv.DictReader(open(pos[0] if pos else os.path.join(HERE, "data", "search_map.csv"), newline="")):
        a, w, (color, op, label) = float(r["A_low"]), float(r["w_low"]), KIND[r["kind"]]
        if a < 6 and w < 3.1:
            svg.add(f'<rect x="{xm(a):.1f}" y="{ym(w + DW):.1f}" width="{xm(a + DA) - xm(a) - 0.6:.1f}" height="{ym(w) - ym(w + DW) - 0.6:.1f}" '
                    f'fill="{color}" fill-opacity="{op}"><title>A {a:g}, frequency {w:g}: {r["points"]} points, {label}</title></rect>')
    color, op, label = KIND["low"]
    for a0, a1, w0, w1 in BOXES:
        svg.add(f'<rect x="{xm(a0):.1f}" y="{ym(w1):.1f}" width="{xm(a1) - xm(a0):.1f}" height="{ym(w0) - ym(w1):.1f}" fill="{color}" '
                f'fill-opacity="{op}"><title>{label}</title></rect>')
    for a, w in WEAK:
        marker(svg, "cross", xm(a), ym(w), INK_SOFT, f"A {a:g}, frequency {w:g}: did not settle")
    for i, (a, w) in enumerate(FOUND):
        marker(svg, "circle", xm(a), ym(w), SERIES[7], f"solution {i + 1}: A {a:g}, frequency {w:g}")
        svg.text(xm(a) + 9, ym(w) - 8, str(i + 1), size=15, weight="bold", fill=INK)
    h = footnote(svg, ["argcount.py and third_zero.py at 3 harmonics; solutions 1 to 4 at 7 harmonics"], host_specs(), [], y + 26 + H + 50,
                 "https://github.com/nmoinvaz/choptuik-large-d")
    open(dict(o).get("out", os.path.join(HERE, "data", "search_map.svg")), "w").write(svg.finish(h))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
