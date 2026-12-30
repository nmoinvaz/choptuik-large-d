#!/usr/bin/env python3
"""branches.svg: the echo period of the first two solutions against 1/(D - 2), from hp/data/solutions_all_D.csv (rows marked best, D >= 22), with the certified range D >= 175 and the two certified
values at D = infinity (proof/A_all.md 5 and 8). Column width: 360 px print at 3.4 in.   python3 plot_branches.py [OUT.svg]"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; sys.path.insert(0, str(ROOT / "hp"))
import data_graphs as G

rows = [r for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv", newline="")) if r["best"] == "1" and r["solution"] in "12" and r["D"] != "inf" and float(r["D"]) >= 22]
pts = {s: sorted((1 / (float(r["D"]) - 2), float(r["Delta"])) for r in rows if r["solution"] == s) for s in "12"}
inf = {r["solution"]: float(r["Delta"]) for r in csv.DictReader(open(ROOT / "hp/data/solutions_all_D.csv", newline="")) if r["best"] == "1" and r["D"] == "inf" and r["solution"] in "12"}
assert abs(inf["1"] - 1.643893745125357514) < 1e-14 and abs(inf["2"] - 1.496022781007737) < 1e-14, "not the certified values of proof/A_all.md"
assert max(v for s in "12" for u, v in pts[s] if u <= 0.05) < 2.2, "a line leaves the frame"
svg = G.Svg(360, surface="#ffffff"); X, Y, W, H = 52, 14, 294, 236
xm, ym = G.axes(svg, X, Y, W, H, (0, 0.05), (1.4, 2.2), "1/(D − 2)", "echoing period Δ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.1f}")
a, b = xm(0), xm(1 / 173); svg.parts.insert(0, f'<rect x="{a:.1f}" y="{Y}" width="{b - a:.1f}" height="{H}" fill="#e3ecf8"/>')


def thin(pts):
    """the points at least half a pixel apart, and the last one"""
    keep = pts[:1]
    for q in pts[1:]:
        if abs(q[0] - keep[-1][0]) + abs(q[1] - keep[-1][1]) >= 0.5: keep.append(q)
    return keep if keep[-1] == pts[-1] else keep + pts[-1:]


for s, c in (("1", G.SERIES[0]), ("2", G.SERIES[1])):
    p = [(0, inf[s])] + pts[s]
    svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="1.8" points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in thin([(xm(u), ym(v)) for u, v in p if u <= 0.05])) + '"/>')
    G.marker(svg, "circle", xm(0), ym(p[0][1]), c, f"certified at D = infinity: {p[0][1]}")
G.marker(svg, "circle", xm(1 / 173), ym(1.702296195606), G.SERIES[0], "certified at D = 175")
svg.text(b + 5, Y + H - 10, "D ≥ 175: first solution proved", 11, G.INK); svg.text(xm(0.0165), ym(1.86), "first solution", 11, G.SERIES[0], anchor="end"); svg.text(xm(0.0215), ym(1.74), "second solution", 11, G.SERIES[1])
Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "branches.svg").write_text(svg.finish(Y + H + 44), encoding="utf-8")
print(len(pts["1"]), "and", len(pts["2"]), "computed points; at D = infinity", inf)
