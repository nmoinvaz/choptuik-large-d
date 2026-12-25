#!/usr/bin/env python3
"""The size of the far operator's symbol for each form of the norm, from data/low_symbol.csv (#89).

    python3 low_symbol_plot.py [data/low_symbol.csv] [--out=data/low_symbol.svg]

Left: Op_eff against the radius at D 60. Right: its best value against D. The dashed lines are the largest Op_eff for
which (1/(2J+3) + e) Op_eff stays below 0.9 at J 90, at the D of each point. Prints the numbers of both panels."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import GRID, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
FORMS = [("way1", "norm of c, squared (present form)"), ("way3a", "norm of c²"), ("way3b", "norm of c¹⁶, root 8"), ("sup", "sup |c|² on the torus (floor)")]
SHAPE = ["circle", "square", "diamond", "triangle", "cross"]


def main(argv):
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    pos = [a for a in argv if not a.startswith("--")]
    rows = list(csv.DictReader(open(pos[0] if pos else os.path.join(HERE, "data", "low_symbol.csv"), newline="")))
    svg = Svg(900)
    y = caption(svg, 16, 26, "The far operator's symbol, e c²/u, in four norms",
                "Op_eff is the norm of the symbol over the radius. The high-power bound is (1/(2J+3) + e) Op_eff and has to stay below 0.9.")
    legend(svg, 884, y + 4, [(lab, SERIES[i]) for i, (f, lab) in enumerate(FORMS)])
    y += 26
    d60 = {f: sorted((float(r["r"]), float(r["Op_eff"])) for r in rows if r["D"] == "60" and r["form"] == f) for f, _ in FORMS}
    xm, ym = axes(svg, 70, y, 340, 300, (0.015, 0.07), (20, 80), "radius r of the disc in u", "Op_eff at D 60", xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    for i, (f, lab) in enumerate(FORMS):
        svg.add(f'<path d="M{" L".join(f"{xm(r):.1f},{ym(v):.1f}" for r, v in d60[f] if v <= 80)}" fill="none" stroke="{SERIES[i]}" stroke-width="2"/>')
        for r, v in d60[f]:
            if v <= 80: marker(svg, SHAPE[i], xm(r), ym(v), SERIES[i], f"{lab}, r {r:.3f}: {v:.1f}")
    need = 0.9 / (1 / 183 + 1 / 58) 
    svg.add(f'<line x1="{xm(0.015):.1f}" y1="{ym(need):.1f}" x2="{xm(0.07):.1f}" y2="{ym(need):.1f}" stroke="{INK_SOFT}" stroke-dasharray="5 4"/>')
    svg.text(xm(0.07) - 4, ym(need) - 6, f"needed at D 60, J 90: {need:.1f}", size=11, anchor="end")
    Ds = sorted({int(r["D"]) for r in rows if r["form"] == "way1"})
    v2 = [float(r["Op_eff"]) for r in rows if r["form"] == "way2"]
    best = {f: {int(D): min(float(r["Op_eff"]) for r in rows if r["D"] == str(D) and r["form"] == f) for D in Ds} for f, _ in FORMS}
    if v2: best["way2"] = {60: min(v2)}
    xm2, ym2 = axes(svg, 500, y, 340, 300, (30, 210), (20, 80), "D", "best Op_eff", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for i, (f, lab) in enumerate(FORMS):
        svg.add(f'<path d="M{" L".join(f"{xm2(D):.1f},{ym2(v):.1f}" for D, v in sorted(best[f].items()))}" fill="none" stroke="{SERIES[i]}" stroke-width="2"/>')
        for D, v in best[f].items(): marker(svg, SHAPE[i], xm2(D), ym2(v), SERIES[i], f"{lab}, D {D}: {v:.1f}")
    pts = [(D, 0.9 / (1 / 183 + 1 / (D - 2))) for D in range(40, 211, 5)]
    svg.add(f'<path d="M{" L".join(f"{xm2(D):.1f},{ym2(v):.1f}" for D, v in pts)}" fill="none" stroke="{INK_SOFT}" stroke-dasharray="5 4"/>')
    callout(svg, xm2(60), ym2(best["way3b"][60]), "3b closes D 60", dx=40, dy=-40)
    y += 300
    print("| D | " + " | ".join(f for f, _ in FORMS) + " | need at J 90 |\n|---" * 1 + "|---" * (len(FORMS) + 1) + "|")
    for D in Ds:
        print(f"| {D} | " + " | ".join(f"{best[f][D]:.1f}" for f, _ in FORMS) + f" | {0.9 / (1 / 183 + 1 / (D - 2)):.1f} |")
    print("\nlowest D with (1/(2J+3) + e) Op_eff < t, Op_eff of D 60 (it moves by 3% over D 40 to 100, about 2 in D):\n\n| form | t | J 90 | J 120 | J inf |\n|---|---|---|---|---|")
    for f, lab in FORMS + ([("way2", "way 2, a 0.10")] if "way2" in best else []):
        op = best[f][60]
        for tt in (0.9, 0.75):
            print(f"| {f} | {tt} | " + " | ".join(f"{2 + 1 / (tt / op - (1 / (2 * J + 3) if J else 0)):.0f}" if tt / op > (1 / (2 * J + 3) if J else 0) else "never" for J in (90, 120, 0)) + " |")
    height = footnote(svg, ["data/low_symbol.csv (low_symbol.py table, M 13, J 90)"], host_specs(), ["float64, numerical evidence, not a bound"], y + 60, REPO)
    open(o.get("out", os.path.join(HERE, "data", "low_symbol.svg")), "w").write(svg.finish(height))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
