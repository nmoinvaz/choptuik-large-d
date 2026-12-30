#!/usr/bin/env python3
"""plot_turns_collapse.py [--check]: solver/newmath/turns_collapse.svg, the most a ray turns in collapses near the threshold against how close
the collapse is to it (turns_collapse_angles.csv), with the level the echoing solution allows (turns_collapse_echo.csv) at the right edge.

Left the bump p exp(-r^2), right the shell.  One color per D.  x = -log10(1 - p/p*) of the run, y = the most turning of any ray of the run in
units of pi (a straight line is 1), the grid N 160 drawn as a line and N 320 as open circles.  Solid: any ray; dotted: rays that start after
the feature scale has fallen by e^2 from its first value (the echoing part).  Only runs within the width of the bracket of p* are drawn.
--check compares the SVG on disk with the one this would write.  Standard library; primitives from hp/data_graphs.py."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

DS = [3.44, 3.475, 3.5, 3.55, 3.6, 3.7, 3.8, 4.0]
FAMS = [("gauss", "bump p exp(-r²)"), ("shell", "shell")]


def main():
    ang = [r for r in csv.DictReader(open(os.path.join(HERE, "turns_collapse_angles.csv"))) if r["k_within_p_star"] == "1"]
    echo = {float(r["D"]): float(r["most_turning_over_pi_B"] or r["most_turning_over_pi_A"]) for r in csv.DictReader(open(os.path.join(HERE, "turns_collapse_echo.csv")))}
    svg = G.Svg(980)
    top0 = 34
    svg.text(16, top0 - 10, "How far light turns in collapses near the threshold", size=15, fill=G.INK, weight="bold")
    G.legend(svg, 964, top0 + 12, [(f"D {d:g}", G.SERIES[i]) for i, d in enumerate(DS)])
    top = G.caption(svg, 16, top0 + 32, "Most turning of any ray against closeness to the threshold",
                    "color is D; solid is any ray, dotted is rays started in the echoing part; open circles are the finer grid N 320; the strip at the right edge is the level the echoing solution allows")
    h, w, ymax = 290, 330, 12.0
    print(f"{'family':6} {'D':>6} {'N':>4} {'k':>2} {'any ray':>8} {'echoing part':>12}")
    for pi, (fam, name) in enumerate(FAMS):
        x0 = 76 + pi * 480
        xm, ym = G.axes(svg, x0, top, w, h, (0, 9), (0, ymax), f"closeness -log10(1 - p/p*), {name}", "most turning of any ray (units of π)",
                        xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        strip = x0 + w + 20
        svg.line(strip - 10, top, strip - 10, top + h, G.GRID, 1)
        svg.text(strip + 14, top + h + 14, "echoing", size=10, anchor="middle")
        svg.text(strip + 14, top + h + 26, "solution", size=10, anchor="middle")
        for i, d in enumerate(DS):
            col = G.SERIES[i]
            rows = sorted((r for r in ang if r["family"] == fam and abs(float(r["D"]) - d) < 1e-9 and r["N"] == "160"), key=lambda r: int(r["k"]))
            for key, dash in (("max_angle_over_pi", ""), ("echo_regime_max_over_pi", ' stroke-dasharray="2 3"')):
                pts = [(int(r["k"]), float(r[key])) for r in rows if r[key] not in ("", "nan")]
                if len(pts) > 1:
                    svg.add('<path d="M' + " L".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts) + f'" fill="none" stroke="{col}" stroke-width="1.6"{dash}/>')
            for r in rows:
                if r["verdict"] == "dispersed":
                    G.marker(svg, "circle", xm(int(r["k"])), ym(float(r["max_angle_over_pi"])), col, f"{name}, D {d:g}, N 160, closeness {r['k']}: {float(r['max_angle_over_pi']):.3f} π (echoing part {r['echo_regime_max_over_pi']})")
                print(f"{fam:6} {d:6g} {160:4d} {r['k']:>2} {float(r['max_angle_over_pi']):8.3f} {r['echo_regime_max_over_pi']:>12}")
            for r in (r for r in ang if r["family"] == fam and abs(float(r["D"]) - d) < 1e-9 and r["N"] == "320"):
                svg.add(f'<circle cx="{xm(int(r["k"])):.1f}" cy="{ym(float(r["max_angle_over_pi"])):.1f}" r="6.5" fill="none" stroke="{col}" '
                        f'stroke-width="1.6"><title>N 320, D {d:g}, closeness {r["k"]}: {float(r["max_angle_over_pi"]):.3f} \u03c0</title></circle>')
                print(f"{fam:6} {d:6g} {320:4d} {r['k']:>2} {float(r['max_angle_over_pi']):8.3f} {r['echo_regime_max_over_pi']:>12}")
            if d in echo:
                G.marker(svg, "diamond", strip + 14, ym(min(echo[d], ymax)), col, f"echoing solution at D {d:g}: most turning {echo[d]:.3f} π" + (" (lower bound)" if d < 3.4627 else ""))
    foot = G.footnote(svg, ["turns_collapse_angles.csv (null-cone collapse program, ray groups every e-fold quarter), turns_collapse_echo.csv (stored solution 1)"],
                      None, ["numerical evidence", "D 3.475 and 3.5 have not reached a level in double precision", "D 3.44 has rings: no level for the echoing solution"], top + h + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(foot), os.path.join(HERE, "turns_collapse.svg")
    if "--check" in sys.argv:
        same = os.path.exists(out) and open(out).read() == text
        print("turns_collapse.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
