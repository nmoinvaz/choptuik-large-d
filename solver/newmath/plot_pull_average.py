#!/usr/bin/env python3
"""plot_pull_average.py [--check] [--mutate=data]: solver/newmath/pull_average.svg, the ratio R of the pull to the echo
with the background cut to harmonics |h| <= H (pull_average_harmonics.csv), one line per solution.  --check compares the
file on disk with the one the data give; --mutate=data changes one value first and must make --check fail."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

COLS = ["0", "2", "4", "8", "12", "16", "20", "all"]


def main():
    with open(os.path.join(HERE, "pull_average_harmonics.csv")) as h:
        rows = list(csv.DictReader(h))
    rows = [r for r in rows if r["mutate"] == ""]
    ks = sorted({int(r["solution"]) for r in rows})
    col = ramp(ks)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The echo average alone does not carry the pull: R against the harmonics of the background kept, solutions 2 to 10",
                  "R is the relative change of the lowest growing pair's swing over that of the echo's speed squared. 0 keeps the average only. "
                  "The line is 0.936, the solved value of solutions 8 to 10.")
    top, height = y + 30, 460
    X, Y = G.axes(svg, 90, top, 800, height, (-.5, len(COLS) - .5), (0, 1.4), "harmonics of the background kept (H)", "R", xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
    with open(os.path.join(HERE, "pull_strength.csv")) as h:
        solved = {int(r["solution"]): float(r["R"]) for r in csv.DictReader(h)}
    for i, c in enumerate(COLS):
        svg.text(X(i), top + height + 18, c, size=12, fill=G.INK_SOFT, anchor="middle")
    print("| k | J / M | " + " | ".join(f"H {c}" for c in COLS) + " | R solved |\n|---|" + "---|" * (len(COLS) + 2))
    for k in ks:
        want = {r["H"]: r for r in rows if int(r["solution"]) == k}
        pts = [(i, float(want[c]["R"])) for i, c in enumerate(COLS) if c in want]
        if "--mutate=data" in sys.argv and k == ks[0]:
            pts[0] = (pts[0][0], pts[0][1] + 0.05)
        svg.add(f'<polyline fill="none" stroke="{col[k]}" stroke-width="2" points="' + " ".join(f"{X(i):.1f},{Y(v):.1f}" for i, v in pts) + '"/>')
        for i, v in pts:
            G.marker(svg, "circle", X(i), Y(v), col[k], f"solution {k}, H {COLS[i]}: R {v:.5f}")
        cell = {i: v for i, v in pts}
        print(f"| {k} | {want['all']['J']} / {want['all']['M']} | " + " | ".join(f"{cell[i]:.4f}" if i in cell else "" for i in range(len(COLS))) + f" | {solved[k]:.4f} |")
    svg.line(90, Y(0.936), 890, Y(0.936), G.INK_SOFT, 1.2)
    svg.text(894, Y(0.936) + 4, "0.936", size=12, fill=G.INK)
    G.legend(svg, 890, top - 12, [(f"{k}", col[k]) for k in ks])
    h = G.footnote(svg, ["solver/newmath/pull_average_harmonics.csv (pull_average.py harmonics)"], None, ["numerical evidence"], top + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "pull_average.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("pull_average.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
