#!/usr/bin/env python3
"""Where the selection rule at infinite dimension has been searched for solutions, and the ones found (#1326).

    python3 plot_search_map.py collect OUT.csv --NAME=FILE[,FILE...] ...    the cells of 0.1 x 0.1 in (A, w/w_inf) holding a computed point
    python3 plot_search_map.py [data/search_map.csv] [--out=data/search_map.svg]

The graph also draws the finished count of the eleven areas around those cells, solver/inner_stokes/data/gap_count_cells.csv (gap_count.py,
notes/OTHER_ZEROS.md), by each leaf's class, and prints its areas. It exits 1 when two leaves of one area overlap (--mutate=twice repeats one).

collect writes data/search_map.csv (columns A_low, w_low, kind, points: one row per cell).

FILE is a point list of argcount.py (keys A, wf, re) or third_zero.py (A, w, status), or lines "name A w". NAME is earlier (the counts of #1013,
#1020, #1021, #1326); the graph skips rows of any other kind. A cell holds a computed point; that alone does not exclude a zero in it: only a closed
winding count does. The boxes of the closed count below solution 1 are BOXES.
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote, host_specs, marker  # noqa: E402

DA, DW = 0.1, 0.1
BOXES = [(0.3, 1.7, 0.3, 1.05), (1.7, 2.9, 0.3, 1.1)]     # argcount.py at 3 harmonics: winding 0 with every cell closed; leaf sum 0 with 6 edge cells open, one of them solution 1's
KIND = {"earlier": (SERIES[9], 0.45, "earlier counts"), "low": (SERIES[0], 0.45, "closed count: only solution 1"),
        "CLEAR": (SERIES[2], 0.5, "counted: no solution"), "open": (SERIES[3], 0.55, "counted, not decided")}
GAPS = os.path.join(HERE, "..", "solver", "inner_stokes", "data", "gap_count_cells.csv")
LONE = (5.689113, 1.653483)     # gap_count_zeros.csv, area 2: at 3 harmonics only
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
                k = math.floor(a / DA + 1e-6), math.floor(w / DW + 1e-6)
                cells.setdefault(k, [name, 0])[1] += 1
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["A_low", "w_low", "kind", "points"])
        for (i, j), (name, n) in sorted(cells.items()):
            w.writerow([f"{i * DA:.2f}", f"{j * DW:.2f}", name, n])
    print(len(cells), "cells")


def leaves(twice):
    """gap_count.py's leaf cells and the area of each kind; None when two of one area overlap"""
    R = [(int(r["gap"]), *(float(r[k]) for k in ("A0", "A1", "w0", "w1")), "CLEAR" if r["class"] == "CLEAR" else "zero" if r["class"] == "ZERO" else "open")
         for r in csv.DictReader(open(GAPS, newline=""))]
    R += R[:1] if twice else []
    seen, area = set(), {}
    for g, a0, a1, w0, w1, kind in R:
        area[kind] = area.get(kind, 0) + (a1 - a0) * (w1 - w0)
        n = 160                                                   # the finest leaves are 0.1 / 16 by 0.05 / 16
        for i in range(round(a0 * n), round(a1 * n)):
            for j in range(round(w0 * 2 * n), round(w1 * 2 * n)):
                if (g, i, j) in seen:
                    return print(f"area {g}: two leaves cover A {i / n:g}, frequency {j / 2 / n:g}")
                seen.add((g, i, j))
    print({k: round(v, 3) for k, v in area.items()}, "area by kind,", len(R), "leaves of", len({r[0] for r in R}), "areas, no overlap within one")
    return R


def runs(boxes):
    """the boxes with neighbors in A of the same height joined"""
    out = []
    for a0, a1, w0, w1 in sorted(boxes, key=lambda b: (b[2], b[3], b[0])):
        if out and out[-1][2:] == [w0, w1] and a0 <= out[-1][1] + 1e-9:
            out[-1][1] = max(a1, out[-1][1])
        else:
            out.append([a0, a1, w0, w1])
    return out


def main(argv):
    o = [a[2:].split("=", 1) for a in argv if a.startswith("--")]
    pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "collect":
        return collect(pos[1], o)
    R = leaves(dict(map(lambda p: (p[0], p[-1]), o)).get("mutate") == "twice")
    if R is None:
        return 1
    svg = Svg(900)
    y = caption(svg, 16, 26, "Where we have looked, at infinite dimension",
                "Counts at 3 harmonics. Numbers mark solutions; crosses are zeros that did not settle as harmonics were added.")
    X, W, H = 78, 760, 470
    xm, ym = axes(svg, X, y + 26, W, H, (0, 7.2), (0, 3.6), "strength at the center A", "frequency (solution 1 = 1)", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: f"{v:g}")
    x = X
    for color, op, label in KIND.values():
        svg.add(f'<rect x="{x}" y="{y + 4}" width="12" height="12" fill="{color}" fill-opacity="{op}"/>')
        svg.text(x + 17, y + 14, label)
        x += 38 + 6.2 * len(label)
    old = [(float(r["A_low"]), float(r["A_low"]) + DA, float(r["w_low"]), float(r["w_low"]) + DW)
           for r in csv.DictReader(open(pos[0] if pos else os.path.join(HERE, "data", "search_map.csv"), newline="")) if r["kind"] == "earlier"]
    layers = [("earlier", old), ("open", [r[1:5] for r in R if r[5] == "open"]), ("CLEAR", [r[1:5] for r in R if r[5] != "open"]), ("low", BOXES)]
    for kind, boxes in layers:
        color, op, label = KIND[kind]
        d = "".join(f"M{xm(a0):.2f} {ym(w1):.2f}H{xm(a1):.2f}V{ym(w0):.2f}H{xm(a0):.2f}Z" for a0, a1, w0, w1 in runs(boxes))
        svg.add(f'<path d="{d}" fill="{SURFACE}"/><path d="{d}" fill="{color}" fill-opacity="{op}"><title>{label}</title></path>')
    for a, w in WEAK + [LONE]:
        marker(svg, "cross", xm(a), ym(w), INK_SOFT, f"A {a:g}, frequency {w:g}: did not settle")
    for i, (a, w) in enumerate(FOUND):
        marker(svg, "circle", xm(a), ym(w), SERIES[7], f"solution {i + 1}: A {a:g}, frequency {w:g}")
        svg.text(xm(a) + 9, ym(w) - 8, str(i + 1), size=15, weight="bold", fill=INK)
    h = footnote(svg, ["argcount.py, third_zero.py and gap_count.py at 3 harmonics; solutions 1 to 4 at 7 harmonics"], host_specs(), [], y + 26 + H + 50,
                 "https://github.com/nmoinvaz/choptuik-large-d")
    open(dict(o).get("out", os.path.join(HERE, "data", "search_map.svg")), "w").write(svg.finish(h))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
