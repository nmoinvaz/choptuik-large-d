#!/usr/bin/env python3
"""#668: the frozen E6 estimator's error and noise on #547's 35 plants against the far end's modulus R, from e6_plants.csv.

    python3 plot_e6_plants.py e6_plants.csv OUT.svg [--source TEXT]

Two panels share the R axis: |estimate - P1| against C1's bar 0.02 and the noise (largest shift over 10 draws) against C3's bar
0.01, one marker per plant, the arcjump plants apart from the rest. A noise of inf (fewer than 3 counted members on a draw) is
drawn on the top edge. Standard library only; the primitives are hp/data_graphs.py. Prints the plotted numbers.
"""
import csv
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
from data_graphs import (INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, dodge_markers,  # noqa: E402
                         footnote, legend, marker)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH, X, W = 1080, 90, 880
BARS = {"error": 0.02, "noise": 0.01}


def script_commit():
    try:
        return subprocess.check_output(["git", "log", "-1", "--format=%h", "--", os.path.abspath(__file__)], cwd=HERE,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def panel(svg, y, rows, key, ylim, ylabel, title, sub):
    y = caption(svg, X, y, title, sub)
    h = 250
    xmap, ymap = axes(svg, X, y, W, h, (1.60, 1.93), (ylim[0], ylim[1], "log"), "far end's modulus R of the plant",
                      ylabel, xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    better_hint(svg, X, y, W, h, "right", reverse=True, label="smaller")
    bar = BARS[key]
    yb = ymap(bar)
    svg.add(f'<line x1="{X}" y1="{yb:.1f}" x2="{X + W}" y2="{yb:.1f}" stroke="{INK_SOFT}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    svg.text(X + 6, yb - 6, f"{'C1' if key == 'error' else 'C3'} bar {bar:g}", size=11, fill=INK_SOFT)
    groups = (("arcjump", SERIES[1], "square", [r for r in rows if r["kind"] == "arcjump"]),
              ("the other 26 plants (chord2, arc, arcmid, arcsteps)", SERIES[0], "circle", [r for r in rows if r["kind"] != "arcjump"]))
    where = {}
    for gi, (_, _, _, rr) in enumerate(groups):
        where[gi] = {i: (xmap(float(r["R"])), ymap(min(float(r[key]), ylim[1]))) for i, r in enumerate(rr)}
    dodged = dodge_markers(where, step=6.0)
    for gi, (name, color, shape, rr) in enumerate(groups):
        for i, r in enumerate(rr):
            v = float(r[key])
            tag = f"{r['plant']}: {key} {v:.4g}" + (" (no estimate on a draw)" if math.isinf(v) else "")
            marker(svg, shape, *dodged[gi][i], color, tag)
    return y + h, groups


def draw(rows, source):
    svg = Svg(WIDTH)
    svg.text(16, 28, "E6 on #547's 35 plants: the arcjump plants fail in two ways", size=15, fill=INK, weight="bold")
    legend(svg, WIDTH - 16, 58, [("arcjump (9 plants)", SERIES[1]), ("the other 26 plants", SERIES[0])])
    yb, _ = panel(svg, 58, rows, "error", (1e-4, 0.1), "|estimate − P1| (log scale)",
                  "error of the estimate on the noise-free plant",
                  "C1 fails where a marker sits above the dashed bar: at R 1.75 and beyond (bias), and at R 1.625 and 1.725.")
    yb, _ = panel(svg, yb + 54, rows, "noise", (1e-3, 0.1), "noise, largest shift over 10 draws (log scale)",
                  "noise at the measured per-order errors",
                  "C3 fails above the bar: at κ⋆ and nodes 0.99, 1.01, R 1.625 and 1.725 (the arcjump plants), and R 1.9 (inf, on the top edge).")
    print("plot: arcjump error", [round(float(r["error"]), 4) for r in rows if r["kind"] == "arcjump"])
    print("plot: arcjump noise", [round(float(r["noise"]), 4) for r in rows if r["kind"] == "arcjump"])
    srcs = [source or "e6_plants.csv", f"solver/inner_amp/plot_e6_plants.py at choptuik-large-d {script_commit()}"]
    return svg.finish(footnote(svg, srcs, "", [], yb + 46, repo_url=REPO))


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    src = argv[argv.index("--source") + 1] if "--source" in argv else ""
    if src in pos:
        pos.remove(src)
    rows = list(csv.DictReader(open(pos[0])))
    open(pos[1], "w").write(draw(rows, src))
    print("wrote", pos[1])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
