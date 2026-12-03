#!/usr/bin/env python3
"""#668 step 2: the oracle's noise floor against E6's noise on the plants, from oracle_floor.csv and e6_plants.csv.

    python3 plot_oracle.py oracle_floor.csv e6_plants.csv OUT.svg [--source TEXT]

One column per plant of oracle_floor.csv. Each column shows E6's noise (largest shift of its estimate over the 10 draws of
C3), the oracle's noise (largest shift of the fitted end over the same draws) and the oracle's Gauss-Newton standard
deviation, on a log axis against C3's bar 0.01. Standard library only; the primitives are hp/data_graphs.py. Prints the
plotted numbers.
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
BAR = 0.01
SHORT = {"D1 chord2": "D1 chord2", "D2 arcjump": "D2 arcjump", "V arcjump wf0.99": "arcjump wf 0.99",
         "V arcjump wf1.01": "arcjump wf 1.01", "V arcjump R-0.05": "arcjump R−0.05", "V arcjump R+0.05": "arcjump R+0.05"}


def script_commit():
    try:
        return subprocess.check_output(["git", "log", "-1", "--format=%h", "--", os.path.abspath(__file__)], cwd=HERE,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def draw(orc, e6, source):
    names = [r["name"] for r in orc]
    e6n = {r["plant"]: float(r["noise"]) for r in e6}
    series = [("E6's noise (largest shift over 10 draws)", SERIES[0], "circle", [e6n[n] for n in names]),
              ("oracle's noise (the same draws)", SERIES[1], "square", [float(r["noise_547"]) for r in orc]),
              ("oracle's Gauss-Newton standard deviation", SERIES[2], "diamond", [float(r["gn_std"]) for r in orc])]
    vals = [v for _, _, _, s in series for v in s if v > 0 and math.isfinite(v)]
    lo, hi = 10 ** (math.floor(math.log10(min(vals))) - 1), 1.0
    svg = Svg(WIDTH)
    svg.text(16, 28, "The oracle's noise floor against E6's noise on the arcjump plants", size=15, fill=INK, weight="bold")
    legend(svg, WIDTH - 16, 58, [(n, c) for n, c, _, _ in series])
    y = caption(svg, X, 58, "noise of the far end at the measured per-order errors (log scale)",
                "The oracle fits the plant's own family (its c_m free, and the end R) to σ₁..σ₂₂; E6 does not know the family. "
                "Hover a point for its value.")
    h = 330
    xf = lambda v: SHORT.get(names[int(round(v))], "") if abs(v - round(v)) < 1e-9 and 0 <= round(v) < len(names) else ""  # noqa: E731
    xmap, ymap = axes(svg, X, y, W, h, (-0.6, len(names) - 0.4), (lo, hi, "log"), "plant", "noise (log scale)", xfmt=xf,
                      yfmt=lambda v: f"{v:g}")
    better_hint(svg, X, y, W, h, "right", reverse=True, label="smaller")
    yb = ymap(BAR)
    svg.add(f'<line x1="{X}" y1="{yb:.1f}" x2="{X + W}" y2="{yb:.1f}" stroke="{INK_SOFT}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    svg.text(X + 6, yb - 6, f"C3 bar {BAR:g}", size=11, fill=INK_SOFT)
    where = {k: {i: (xmap(i), ymap(max(v, lo))) for i, v in enumerate(s)} for k, (_, _, _, s) in enumerate(series)}
    dodged = dodge_markers(where, step=9.0)
    print(f"{'plant':>18} {'E6 noise':>10} {'oracle':>10} {'oracle fresh':>12} {'GN std':>10}")
    for i, r in enumerate(orc):
        print(f"{r['name']:>18} {e6n[r['name']]:10.3e} {float(r['noise_547']):10.3e} {float(r['noise_668']):12.3e} "
              f"{float(r['gn_std']):10.3e}")
    for k, (name, color, shape, s) in enumerate(series):
        for i, v in enumerate(s):
            marker(svg, shape, *dodged[k][i], color, f"{names[i]}: {name} {v:.3e}")
    i = max(range(len(names)), key=lambda j: float(orc[j]["noise_547"]))
    callout(svg, xmap(i), ymap(max(float(orc[i]["noise_547"]), lo)), f"oracle: at most {float(orc[i]['noise_547']):.1e}", dx=40, dy=-30)
    srcs = [source or "oracle_floor.csv, e6_plants.csv", f"solver/inner_amp/plot_oracle.py at choptuik-large-d {script_commit()}"]
    return svg.finish(footnote(svg, srcs, "", [], y + h + 46, repo_url=REPO))


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    src = argv[argv.index("--source") + 1] if "--source" in argv else ""
    if src in pos:
        pos.remove(src)
    orc = [r for r in csv.DictReader(open(pos[0])) if r["name"] in SHORT]
    e6 = list(csv.DictReader(open(pos[1])))
    open(pos[2], "w").write(draw(orc, e6, src))
    print("wrote", pos[2])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
