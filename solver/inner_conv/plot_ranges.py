#!/usr/bin/env python3
"""How one proof covers a whole range of dimensions: the test number at single D and on ranges of D, and inside one range (#361, proof/A_all.md 7).

    python3 plot_ranges.py [--running=LO,HI] [--out=data]     data/proof_ranges.svg from data/nk_runs.csv, nk_box[0-9].json and nk_box_nodes.csv; --running: a range whose run has not ended
"""
import csv
import glob
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, legend, marker  # noqa: E402

FAR = 1e6
read = lambda name: list(csv.DictReader(open(os.path.join(DATA, name), newline="")))
line = lambda svg, x0, x1, y, color, width, dash="": svg.add(f'<line x1="{x0:.1f}" x2="{x1:.1f}" y1="{y:.1f}" y2="{y:.1f}" stroke="{color}" stroke-width="{width}"' + (f' stroke-dasharray="{dash}"' if dash else "") + "/>")
rect = lambda svg, x0, x1, y0, y1, color, op: svg.add(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{x1 - x0:.1f}" height="{y1 - y0:.1f}" fill="{color}" fill-opacity="{op}"/>')


def main():
    kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v); runs = {}
    for r in read("nk_runs.csv"):
        if r["closes"] == "yes" and (r["D"] not in runs or float(r["Z"]) < float(runs[r["D"]])): runs[r["D"]] = r["Z"]
    boxes = [o for o in map(json.load, map(open, sorted(glob.glob(os.path.join(DATA, "nk_box[0-9].json"))))) if o["closes"]]; ends = lambda o: tuple(FAR if Fraction(v) == 0 else 2 + float(1 / Fraction(v)) for v in o["box"][::-1]); svg = Svg(900)
    y = caption(svg, 16, 26, "One proof for a whole range of dimensions", "The test number must stay below 1. Then an exact solution exists there. Lower means more room.")
    legend(svg, 860, y + 4, [("one dimension proved", SERIES[0]), ("every dimension in the range proved", SERIES[1])] + ([("range still running", SERIES[-1])] if "running" in kw else [])); y += 30; h = 230
    xm, ym = axes(svg, 78, y, 780, h, (150, FAR, "log"), (0, 1.1), "dimension of spacetime D (right edge: up to D = ∞)", "test number", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:.1f}"); line(svg, 78, 858, ym(1), INK, 1.5, "6 4"); svg.text(852, ym(1) - 6, "limit", size=11, fill=INK_SOFT, anchor="end")
    if "running" in kw: lo, hi = map(float, kw["running"].split(",")); rect(svg, xm(lo), xm(hi), ym(1), ym(0), SERIES[-1], 0.18)
    print("| range or D | test number |\n|---|---|")
    for o in boxes: lo, hi = ends(o); rect(svg, xm(lo), xm(hi) - 1, ym(float(o["Z"])), ym(0), SERIES[1], 0.18); line(svg, xm(lo), xm(hi) - 1, ym(float(o["Z"])), SERIES[1], 4); print(f"| {lo:.1f} to {'infinity' if hi == FAR else f'{hi:.1f}'} | {o['Z']} |")
    for d, z in runs.items():
        if d != "inf": marker(svg, "square", xm(float(d)), ym(float(z)), SERIES[0], f"D = {d}: {z}")
        print(f"| {d} | {z} |")
    last = boxes[-1]; nodes = [r for r in read("nk_box_nodes.csv") if r["box"] == str(len(boxes))]; lo, hi = ends(last); big = lambda r: max(float(r[k]) for k in ("near", "high", "wide")); y += h + 74
    y = caption(svg, 16, y, f"Inside one range: D = {lo:.0f} to {hi:.0f}", "Dots: the dimensions that were computed. Orange line: the proved ceiling for every D between the dots, whole numbers or not."); y += 14
    xm, ym = axes(svg, 78, y, 780, h, (lo, hi), (0.4, 1.05), "dimension of spacetime D", "test number", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:.1f}"); line(svg, 78, 858, ym(1), INK, 1.5, "6 4"); svg.text(852, ym(1) - 6, "limit", size=11, fill=INK_SOFT, anchor="end"); z = float(last["Z"])
    rect(svg, 78, 858, ym(z), ym(0.4), SERIES[1], 0.14); line(svg, 78, 858, ym(z), SERIES[1], 4); top = max(nodes, key=big)
    for r in nodes:
        if lo <= float(r["D"]) <= hi: marker(svg, "circle", xm(float(r["D"])), ym(big(r)), SERIES[0], f"D = {r['D']}: {big(r):.4f}")
    svg.text(468, ym(z) + 17, f"nothing in this range can rise above {z:.2f}", size=12, fill=INK, anchor="middle"); print(f"| {len(nodes)} points inside, largest | {big(top):.4f} |")
    h = footnote(svg, ["data/nk_runs.csv, data/nk_box*.json, data/nk_box_nodes.csv (nk_point.py, nk_box.py)"], "runs: Apple M5 Pro, Linux x86 and Windows x86", [], y + h + 50, "https://github.com/nmoinvaz/choptuik-large-d"); open(os.path.join(kw.get("out", DATA), "proof_ranges.svg"), "w").write(svg.finish(h))


if __name__ == "__main__": main()
