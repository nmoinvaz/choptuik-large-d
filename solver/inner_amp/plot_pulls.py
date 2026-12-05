#!/usr/bin/env python3
"""#668: the pulls of the best E6 members against k at the four real points, with the D1 control, from pulls.py's CSVs.

    python3 plot_pulls.py PULLS_DIR OUT.svg [--source TEXT]

PULLS_DIR holds pulls.csv (series, rank, degs, lp, k, pull) and pulls_control.csv (D1's rms pull per k). One panel per real
point: the three best members' pulls (markers) against k on a log axis, with the D1 control's rms pull in grey and the line at 1.
Pulls below 0.01 (all k < 13) are not drawn; the axis starts at k = 12. Standard library only; the primitives are hp/data_graphs.py. Prints the plotted numbers.
"""
import csv
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
from data_graphs import (INK, INK_SOFT, SERIES, Svg, axes, better_hint, caption, footnote, legend, marker)  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH, X, W, H = 1080, 90, 880, 150
FLOOR, TOP = -2, 1.2
POINTS = ("real J1250 wf 0.99", "real J1250 wf 1.0", "real J1250 wf 1.01", "real J1500 wf 1.0")


def script_commit():
    try:
        return subprocess.check_output(["git", "log", "-1", "--format=%h", "--", os.path.abspath(__file__)], cwd=HERE,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def draw(pulls, ctl, source):
    svg = Svg(WIDTH)
    svg.text(16, 28, "Pulls of the best E6 members against k on the real series", size=15, fill=INK, weight="bold")
    legend(svg, WIDTH - 16, 58, [("best member", SERIES[0]), ("second", SERIES[1]), ("third", SERIES[2]),
                                 ("D1 control, rms (measured errors)", SERIES[-1])])
    y = 76
    for pt in POINTS:
        y = caption(svg, X, y + 10, f"{pt}",
                    "Pull = |residual| / error of equation n, drawn at k = n + 2. Hover a point for its value. Pulls below 0.01 are not drawn.")
        xmap, ym = axes(svg, X, y, W, H, (11.5, 22.5), (FLOOR, TOP), "k (highest coefficient in the equation)" if pt == POINTS[-1] else "k",
                        "pull (log scale)", xfmt=lambda v: f"{v:g}" if abs(v - round(v)) < 1e-9 and round(v) % 2 == 0 else "",
                        yfmt=lambda v: f"1e{int(round(v))}")
        better_hint(svg, X, y, W, H, "right", reverse=True, label="smaller")
        y1 = ym(0)
        svg.add(f'<line x1="{X}" y1="{y1:.1f}" x2="{X + W}" y2="{y1:.1f}" stroke="{INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
        cpts = [(xmap(k), ym(math.log10(v))) for k, v in sorted(ctl.items()) if v >= 0.01]
        svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in cpts)}" fill="none" stroke="{SERIES[-1]}" stroke-width="2" opacity="0.8"/>')
        for rank, shape in ((1, "circle"), (2, "square"), (3, "diamond")):
            rows = sorted((int(r["k"]), float(r["pull"])) for r in pulls if r["series"] == pt and int(r["rank"]) == rank)
            pts = [(k, p) for k, p in rows if p >= 0.01]
            svg.add(f'<polyline points="{" ".join(f"{xmap(k):.1f},{ym(math.log10(p)):.1f}" for k, p in pts)}" fill="none" '
                    f'stroke="{SERIES[rank - 1]}" stroke-width="1.2" opacity="0.5"/>')
            for k, p in pts:
                marker(svg, shape, xmap(k), ym(math.log10(p)), SERIES[rank - 1], f"{pt}, member {rank}, k {k}: pull {p:.3f}")
        y += H + 40
    srcs = [source or "pulls.csv, pulls_control.csv", f"solver/inner_amp/plot_pulls.py at choptuik-large-d {script_commit()}"]
    return svg.finish(footnote(svg, srcs, "", [], y + 6, repo_url=REPO))


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    src = argv[argv.index("--source") + 1] if "--source" in argv else ""
    if src in pos:
        pos.remove(src)
    pulls = list(csv.DictReader(open(os.path.join(pos[0], "pulls.csv"))))
    ctl = {int(r["k"]): float(r["rms_pull"]) for r in csv.DictReader(open(os.path.join(pos[0], "pulls_control.csv")))}
    open(pos[1], "w").write(draw(pulls, ctl, src))
    print("wrote", pos[1])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
