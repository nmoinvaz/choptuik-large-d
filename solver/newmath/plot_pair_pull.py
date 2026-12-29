#!/usr/bin/env python3
"""plot_pair_pull.py [--check]: solver/newmath/pair_pull.svg, the pull between the two lowest swinging rates of solutions 5 to 9 against their height, with the rule of pair_pull.py (dashed) where runs test it"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
import pair_pull as Q  # noqa: E402
from solution_colors import ramp  # noqa: E402


def main():
    best = {}
    for r in Q.runs():
        key = (r["k"], round(r["D"], 1))
        if r["off"] <= Q.BAR or r["k"] < 7:
            if key not in best or r["off"] < best[key]["off"]:
                best[key] = r
    ks = [5, 6, 7, 8, 9]
    col = ramp(ks)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Close to the axis, the two lowest dots pull each other together, and by how much can be predicted",
                  "Dashed: worked out from solutions 5 and 6 alone. Ringed dots: solved or read after that, on a list fixed beforehand.")
    top, H = y + 30, 470
    X, Y = G.axes(svg, 90, top, 870, H, (.1, 1.12), (0, .115), "height of the lowest dot above the axis, as the dots above it place it", "strength of the pull",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: "0" if abs(v) < 1e-9 else f"{v:.2f}")
    print("| solution | D | h | pull | rule | on the list |\n|---|---|---|---|---|---|")
    for k in ks:
        L = sorted((r for r in best.values() if r["k"] == k), key=lambda r: r["h"])
        if k < 7:
            pts, dash = [(r["h"], r["P"]) for r in L], ""
        else:
            a, b = L[0]["h"], L[-1]["h"]
            pts, dash = [(a + (b - a) * i / 60, Q.pull(k, a + (b - a) * i / 60)) for i in range(61)], ' stroke-dasharray="7 5"'
        svg.add(f'<polyline fill="none" stroke="{col[k]}" stroke-width="2"{dash} points="' + " ".join(f"{X(h):.1f},{Y(p):.1f}" for h, p in pts) + '"/>')
        for r in L:
            listed = any(k == s and abs(r["D"] - D) < .01 for s, D in Q.LIST)
            if listed:
                svg.add(f'<circle cx="{X(r["h"]):.1f}" cy="{Y(r["P"]):.1f}" r="9.5" fill="none" stroke="{G.INK}" stroke-width="1.8"/>')
            svg.add(f'<circle cx="{X(r["h"]):.1f}" cy="{Y(r["P"]):.1f}" r="5" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {r["D"]:g}: {r["P"]:.4f}</title></circle>')
            print(f"| {k} | {r['D']:g} | {r['h']:.4f} | {r['P']:.4f} | {'' if k < 7 else format(Q.pull(k, r['h']), '.4f')} | {'yes' if listed else ''} |")
    lx = X(.86)
    for i, k in enumerate(reversed(ks)):
        yy = top + 26 + 22 * i
        svg.add(f'<line x1="{lx - 14:.1f}" y1="{yy}" x2="{lx + 14:.1f}" y2="{yy}" stroke="{col[k]}" stroke-width="2"' + (' stroke-dasharray="7 5"' if k > 6 else "") + "/>")
        svg.add(f'<circle cx="{lx:.1f}" cy="{yy}" r="5" fill="{col[k]}"/>')
        svg.text(lx + 22, yy + 4, f"solution {k}" + (", dashed: predicted" if k > 6 else ""), size=13, fill=G.INK)
    yy = top + 26 + 22 * 5
    svg.add(f'<circle cx="{lx:.1f}" cy="{yy}" r="9.5" fill="none" stroke="{G.INK}" stroke-width="1.8"/>')
    svg.text(lx + 22, yy + 4, "test, fixed beforehand", size=13, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/pair_pull_rates.csv, pair_pull.py; the pull is h² minus swing², h from dots 2 to 6"], None, ["numerical evidence; the cause of the pull is not proved"], top + H + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "pair_pull.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("pair_pull.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
