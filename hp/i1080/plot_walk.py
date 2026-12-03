#!/usr/bin/env python3
"""#1080: a Newton walk's convergence as an SVG: the size of each iteration's step and the iterate's distance from a known
target (panel 1), and |R1| at each iterate (panel 2), against the iteration. Standard library only; the primitives are
data_graphs.py, vendored unchanged from github.com/nmoinvaz/speedy-gonzales (skills/graph-data).

    cd hp && python3 i1080/plot_walk.py WALK.jsonl OUT.svg [--target A,WF] [--label NAME] [--source TEXT]

WALK.jsonl is zero_mp.py's output, one row per iteration (it, A, wf, re, im, sig, dA, dwf). A row's step is (dA, dwf), the
Newton step it takes from (A, wf); R1 = re + i im. --target (A,WF) adds the distance of each iterate from that point (the
control walk's target is the fundamental's Theorem A(5) centre). A step that reaches 1e-10 of the target is the control's
pass. Prints the plotted numbers.
"""
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from data_graphs import (INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, dodge_markers,  # noqa: E402
                         footnote, legend, marker)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH = 1080
X, W = 90, 880


def script_commit():
    try:
        return subprocess.check_output(["git", "log", "-1", "--format=%h", "--", os.path.abspath(__file__)], cwd=HERE,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def dec(v):
    return f"1e{int(round(v))}"


def opts(argv):
    o, pos = dict(target="", label="walk", source=""), []
    i = 0
    while i < len(argv):
        if argv[i].startswith("--"):
            o[argv[i][2:]] = argv[i + 1]
            i += 2
        else:
            pos.append(argv[i])
            i += 1
    return pos, o


def draw(rows, o):
    n = len(rows)
    step = [math.hypot(float(r["dA"]), float(r["dwf"])) for r in rows]
    rabs = [math.hypot(r["re"], r["im"]) for r in rows]
    dist = []
    if o["target"]:
        ta, tw = (float(v) for v in o["target"].split(","))
        dist = [math.hypot(r["A"] - ta, r["wf"] - tw) for r in rows]
    its = [r["it"] for r in rows]
    series1 = [("|Newton step| at each iterate", SERIES[0], "circle", step)]
    if dist:
        series1.append(("distance of the iterate from the target", SERIES[1], "square", dist))
    svg = Svg(WIDTH)
    svg.text(16, 28, f"Newton walk {o['label']}: convergence by iteration", size=15, fill=INK, weight="bold")
    legend(svg, WIDTH - 16, 58, [(name, c) for name, c, _, _ in series1])
    y = caption(svg, X, 58, "step size and distance from the target (parameter space, A and ω/ω∞)",
                "Each point is one iteration's row. Quadratic convergence shows as the step shrinking faster than a straight line "
                "on this log scale. Hover a point for its value.")
    h = 230
    vals1 = [v for _, _, _, s in series1 for v in s if v > 0]
    lo1, hi1 = math.floor(math.log10(min(vals1))) - 1, math.ceil(math.log10(max(vals1))) + 1
    xlim = (min(its) - 0.5, max(its) + 0.5)
    xf = lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 else ""  # noqa: E731
    xmap, ym = axes(svg, X, y, W, h, xlim, (lo1, hi1), "iteration", "size (log scale)", xfmt=xf, yfmt=dec)
    better_hint(svg, X, y, W, h, "right", reverse=True, label="converged")
    print(f"walk {o['label']}: {n} rows")
    print(f"{'it':>3} {'A':>18} {'wf':>18} {'|step|':>10} {'dist':>10} {'|R1|':>10}")
    # a Newton step near the target equals the distance from it, so the two series sit on one point: dodge the markers
    where = {k: {i: (xmap(i), ym(math.log10(v))) for i, v in zip(its, ser) if v > 0} for k, (_, _, _, ser) in enumerate(series1)}
    dodged = dodge_markers(where, step=9.0)
    for k, (name, color, shape, ser) in enumerate(series1):
        pts = [where[k][i] for i in its if i in where[k]]
        if len(pts) > 1:
            svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="none" stroke="{color}" '
                    f'stroke-width="1.5" opacity="0.6"/>')
        for i, v in zip(its, ser):
            if v > 0:
                marker(svg, shape, *dodged[k][i], color, f"iteration {i}: {name} {v:.3e}")
    for k, r in enumerate(rows):
        print(f"{r['it']:>3} {r['A']:18.12f} {r['wf']:18.12f} {step[k]:10.3e} {dist[k] if dist else float('nan'):10.3e} "
              f"{rabs[k]:10.3e}")
    if n:
        callout(svg, xmap(its[-1]), ym(math.log10(step[-1])), f"last step {step[-1]:.1e}", dx=-34, dy=-26)
    # panel 2: |R1|
    y2 = caption(svg, X, y + h + 54, "|R₁| at each iterate", "R₁ = re + i·im is the residual the walk drives to zero. Hover a point for its value.")
    lo2, hi2 = math.floor(math.log10(min(rabs))) - 1, math.ceil(math.log10(max(rabs))) + 1
    xmap2, ym2 = axes(svg, X, y2, W, h, xlim, (lo2, hi2), "iteration", "|R₁| (log scale)", xfmt=xf, yfmt=dec)
    better_hint(svg, X, y2, W, h, "right", reverse=True, label="converged")
    pts = [(xmap2(i), ym2(math.log10(v))) for i, v in zip(its, rabs) if v > 0]
    if len(pts) > 1:
        svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="none" stroke="{SERIES[2]}" '
                f'stroke-width="1.5" opacity="0.6"/>')
    for i, v in zip(its, rabs):
        if v > 0:
            marker(svg, "diamond", xmap2(i), ym2(math.log10(v)), SERIES[2], f"iteration {i}: |R₁| {v:.3e}")
    sources = [o["source"] or "walk file", f"hp/i1080/plot_walk.py at choptuik-large-d {script_commit()}"]
    return svg.finish(footnote(svg, sources, "", [], y2 + h + 46, repo_url=REPO))


def main(argv):
    pos, o = opts(argv)
    rows = [json.loads(line) for line in open(pos[0]) if line.strip()]
    open(pos[1], "w").write(draw(rows, o))
    print("wrote", pos[1])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
