#!/usr/bin/env python3
"""plot_fluid_rings.py [--check] [--mutate=drop]: solver/newmath/fluid_rings.svg, the ring function V of the critical collapse of a
perfect fluid p = k rho against r for several k, and the number of level points and the turns of light against k
(fluid_rings_curves.csv, fluid_rings_scan.csv, fluid_rings_levels_scan.csv; notes/FLUID_RINGS.md).  Prints the plotted numbers.
--check compares the file with the one this would write; --mutate=drop leaves out one curve and one k and must fail it."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return [{k: float(v) for k, v in r.items() if k != "kind"} | {k: v for k, v in r.items() if k == "kind"} for r in csv.DictReader(h)]


def main():
    scan = read("fluid_rings_scan.csv")
    cur = read("fluid_rings_curves.csv")
    lev = read("fluid_rings_levels_scan.csv") if os.path.exists(os.path.join(HERE, "fluid_rings_levels_scan.csv")) else []
    if "--mutate=drop" in sys.argv:
        cur = [r for r in cur if r["k"] != cur[0]["k"]]
        scan = scan[1:]
    ks = sorted({r["k"] for r in cur})
    total = int(sum(r["rings"] for r in scan))
    kmin, kmax = min(r["k"] for r in scan), max(r["k"] for r in scan)
    svg = G.Svg(1000, surface="#ffffff")
    if total == 0:
        head = f"V falls from the center to the light cone at every k from {kmin:g} to {kmax:g}: the critical collapse of a fluid has no light ring"
    else:
        head = f"V has {total} level points over k from {kmin:g} to {kmax:g}"
    y = G.caption(svg, 16, 26, head, "Light circles where V = -xi^2/r^2 is level. V is infinite at the center and zero at the similarity light cone. D = 4, float64.")
    top, w = y + 40, 880
    svg.text(76, top - 12, "V against distance from the center", size=14, fill=G.INK)
    X, Y = G.axes(svg, 76, top, w, 280, (1e-3, 5, "log"), (1e-2, 1e7, "log"), "distance from the center, r / time left (log scale)",
                  "V (1 / time left squared, log scale)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"1e{round(math.log10(v))}" if abs(math.log10(v) - round(math.log10(v))) < 1e-9 else "")
    for j, k in enumerate(ks):
        col = G.SERIES[j % (len(G.SERIES) - 1)]
        pts = [r for r in cur if r["k"] == k and r["V"] > 1e-2]
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2.2" points="' + " ".join(f"{X(r['x']):.1f},{Y(r['V']):.1f}" for r in pts) + '"/>')
        xc = max(r["x"] for r in cur if r["k"] == k)
        svg.add(f'<circle class="c" cx="{X(pts[-1]["x"]):.1f}" cy="{Y(pts[-1]["V"]):.1f}" r="5" fill="{col}" stroke="{G.SURFACE}" stroke-width="2">'
                f'<title>k = {k:g}: V = 0 at the light cone, r / time left = {xc:.4f}</title></circle>')
        svg.add(f'<circle cx="{X(5) - 120:.1f}" cy="{top + 20 + 18 * j}" r="5" fill="{col}"/>')
        svg.text(X(5) - 108, top + 24 + 18 * j, "k = 1/3" if abs(k - 1 / 3) < 1e-6 else f"k = {k:g}", size=12, fill=G.INK)
    for r in lev:
        j = ks.index(r["k"]) if r["k"] in ks else None
        if j is not None:
            svg.add(f'<circle class="l" cx="{X(r["x"]):.1f}" cy="{Y(r["V"]):.1f}" r="6" fill="none" stroke="{G.INK}" stroke-width="2"><title>{r["kind"]} at k = {r["k"]:g}</title></circle>')
    svg.text(X(0.0015), Y(3e-2), "dots: where V reaches 0, at the light cone." + ("" if lev else " No curve goes level."), size=11, fill=G.INK)
    top2 = top + 280 + 90
    svg.text(76, top2 - 12, "Level points of V", size=14, fill=G.INK)
    X, Y = G.axes(svg, 76, top2, w, 110, (0, 0.9), (-0.5, 2.5), "pressure over density, k", "level points of V", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else "")
    for r in scan:
        svg.add(f'<circle class="n" cx="{X(r["k"]):.1f}" cy="{Y(r["rings"]):.1f}" r="4" fill="{G.SERIES[0]}" stroke="{G.SURFACE}" stroke-width="1.5">'
                f'<title>k = {r["k"]:g}: {int(r["rings"])} level points, largest dV/d ln r = {r["max_dVdlnx"]:.4f}</title></circle>')
    top3 = top2 + 110 + 90
    svg.text(76, top3 - 12, "Most turns around the center that light makes before it leaves through the light cone", size=14, fill=G.INK)
    X, Y = G.axes(svg, 76, top3, w, 200, (0, 0.9), (0.4, 1.6), "pressure over density, k", "turns around the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<polyline fill="none" stroke="{G.SERIES[1]}" stroke-width="2" points="' + " ".join(f"{X(r['k']):.1f},{Y(r['turns_max']):.1f}" for r in scan) + '"/>')
    for r in scan:
        svg.add(f'<circle class="t" cx="{X(r["k"]):.1f}" cy="{Y(r["turns_max"]):.1f}" r="3.5" fill="{G.SERIES[1]}" stroke="{G.SURFACE}" stroke-width="1.5">'
                f'<title>k = {r["k"]:g}: {r["turns_max"]:.4f} turns at energy {r["E_at_turns_max"]:.3f}</title></circle>')
    print("k, level points, largest dV/dln r, largest 2m/r, turns, E at most turns")
    for r in scan:
        print(f"{r['k']:.4g} {int(r['rings'])} {r['max_dVdlnx']:.4f} {r['max_2m_r']:.4f} {r['turns_max']:.4f} {r['E_at_turns_max']:.3f}")
    h = G.footnote(svg, ["solver/newmath/fluid_rings.py", "fluid_rings_curves.csv", "fluid_rings_scan.csv"], None,
                   ["equations checked symbolically; solutions: numerical evidence, float64"], top3 + 200 + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "fluid_rings.svg")
    if "--check" in sys.argv or "--mutate=drop" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("fluid_rings.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
