#!/usr/bin/env python3
"""plot_waves_higher.py: where the leading wave of angular number l stops growing on solutions 1 to 4, against the D where each solution's rings end
(notes/WAVES_HIGHER.md).

    plot_waves_higher.py [--out=waves_higher.svg]     draws wave_second_zeros.csv and wave_lobes_zeros.csv (solution 1), waves_higher_ends.csv (2 and 3)
                                                      and waves_higher_ends4.csv (3 and 4, damping 1000), and prints the points
    plot_waves_higher.py --check [--out=...] [--mutate=drop|move]   reads the SVG back: its dots are the CSVs' rows at their D, each solution has its color and its
                                                      named ring-end line.  Exit 1 when not (--mutate=drop leaves a dot out, --mutate=move shifts one by 0.01)
"""
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402
from waves_higher import RING_END  # noqa: E402

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
OUT = KW.get("out", os.path.join(HERE, "waves_higher.svg"))
MUT = KW.get("mutate")
SOLUTIONS = (1, 2, 3, 4)
COLOR = ramp(list(SOLUTIONS))
SHAPE = {1: "circle", 2: "square", 3: "diamond", 4: "triangle"}


def rows(name):
    return list(csv.DictReader(open(os.path.join(HERE, name))))


def points():
    """(solution, l, D where growth ends, converged: both sides of the sign change, and for waves_higher_ends4.csv two grids)"""
    out = [(1, int(r["l"]), float(r["D"]), True) for r in rows("wave_second_zeros.csv") if r["quantity"] == "growth ends"]
    out += [(1, int(r["l"]), float(r["D_end"]), True) for r in rows("wave_lobes_zeros.csv") if int(r["l"]) >= 32]
    out += [(int(r["solution"]), int(r["l"]), float(r["D_end"]), r["bracket"] == "both converged") for r in rows("waves_higher_ends.csv") if r["D_end"]]
    out += [(int(r["solution"]), int(r["l"]), float(r["D_end"]), r["bracket"] != "one grid") for r in rows("waves_higher_ends4.csv")]
    return sorted(out)


def title(s, l, D, ok):
    return "solution %d, l = %d: growth ends at D %.4f%s" % (s, l, D, "" if ok else " (not converged)")


def build(pts):
    svg = G.Svg(940)
    G.caption(svg, 16, 24, "The dimension where a test field stops growing, against its angular number, and where the light rings end",
              "Dots: the D at which the largest growth rate crosses zero. Dashed: the D at which the last pair of light rings merges. Hollow: not converged on one side of the crossing, or one grid only.")
    G.legend(svg, 924, 62, [("solution %d" % s, COLOR[s]) for s in SOLUTIONS])
    lmax = max(p[1] for p in pts)
    ticks = [l for l in (2, 4, 8, 16, 32, 64, 128) if l <= lmax]
    top = 80
    w, h = 360, 360
    lo = min(RING_END.values()) - 0.1
    hi = max(max(p[2] for p in pts), max(RING_END.values())) + 0.04
    excess = [(s, l, D - RING_END[s], ok) for s, l, D, ok in pts if D > RING_END[s]]
    elo, ehi = min(e[2] for e in excess) / 1.5, max(e[2] for e in excess) * 1.5
    for i, (x0, yax, ylabel, yfmt) in enumerate(((70, (lo, hi), "D where growth ends", lambda v: "%.2f" % v),
                                                  (560, (elo, ehi, "log"), "D where growth ends, less the end of the rings", lambda v: "%g" % v))):
        xmap = G.Axis(1.7, lmax * 1.2, x0, x0 + w, log=True)
        ymap = G.Axis(yax[0], yax[1], top + h, top, log=yax[2:] == ("log",))
        for l in ticks:
            svg.line(xmap(l), top, xmap(l), top + h, G.GRID)
            svg.text(xmap(l), top + h + 15, str(l), size=11, anchor="middle", tabular=True)
        for v in ymap.ticks():
            svg.line(x0, ymap(v), x0 + w, ymap(v), G.GRID)
            svg.text(x0 - 6, ymap(v) + 4, yfmt(v), size=11, anchor="end", tabular=True)
        svg.line(x0, top + h, x0 + w, top + h, G.INK_SOFT)
        svg.line(x0, top, x0, top + h, G.INK_SOFT)
        svg.text(x0 + w / 2, top + h + 34, "angular number l", fill=G.INK, anchor="middle")
        svg.add('<text x="%.1f" y="%.1f" font-size="12" fill="%s" text-anchor="middle" transform="rotate(-90 %.1f %.1f)">%s</text>'
                % (x0 - 48, top + h / 2, G.INK, x0 - 48, top + h / 2, ylabel))
        for s in SOLUTIONS:
            mine = [(l, D if i == 0 else D - RING_END[s], ok, D) for t, l, D, ok in pts if t == s and (i == 0 or D > RING_END[s])]
            if i == 0:
                y = ymap(RING_END[s])
                svg.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"><title>solution %d rings end at D %.4f</title></line>'
                        % (x0, y, x0 + w, y, COLOR[s], s, RING_END[s]))
                svg.text(x0 + 6, y + 13, "light rings of solution %d end at D = %.4f" % (s, RING_END[s]), size=10, fill=G.INK, anchor="start")
            for (l, v, ok, D), (l2, v2, _, _) in zip(mine, mine[1:]):
                svg.line(xmap(l), ymap(v), xmap(l2), ymap(v2), COLOR[s], 1.5)
            for l, v, ok, D in mine:
                if i == 0:
                    G.marker(svg, SHAPE[s], xmap(l), ymap(v), COLOR[s] if ok else G.SURFACE, title(s, l, D, ok))
                else:
                    G.marker(svg, SHAPE[s], xmap(l), ymap(v), COLOR[s] if ok else G.SURFACE, "solution %d, l = %d: %.4f above the ring end" % (s, l, v))
                if not ok:
                    svg.add('<circle cx="%.1f" cy="%.1f" r="4.5" fill="none" stroke="%s" stroke-width="2"/>' % (xmap(l), ymap(v), COLOR[s]))
    bottom = G.footnote(svg, ["solution 1: wave_second.py and wave_lobes.py", "solutions 2 to 4: ring_waves.py on backgrounds of waves_higher.py"], G.host_specs(), [],
                        top + h + 50, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(bottom)


def check(pts):
    text = open(OUT, encoding="utf-8").read()
    bad = []
    got = sorted(re.findall(r"<title>(solution \d, l = \d+: growth ends at D [^<]*)</title>", text))
    want = sorted(title(*p) for p in pts)
    if got != want:
        bad.append("the dots are not the rows: missing %s, extra %s" % (sorted(set(want) - set(got)), sorted(set(got) - set(want))))
    for s in SOLUTIONS:
        if 'stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"><title>solution %d rings end at D %.4f' % (COLOR[s], s, RING_END[s]) not in text:
            bad.append("solution %d has no ring-end line of its color" % s)
        if "light rings of solution %d end at D = %.4f" % (s, RING_END[s]) not in text:
            bad.append("solution %d's ring-end line is not named" % s)
    for b in bad:
        print("FAIL", b)
    if not bad:
        print("ok   %s: %d dots match the CSVs, four named ring-end lines" % (os.path.basename(OUT), len(want)))
    return 1 if bad else 0


def main():
    pts = points()
    if "check" in KW:
        if MUT == "drop":
            pts = pts[:-1]
        if MUT == "move":
            s, l, D, ok = pts[-1]
            pts = pts[:-1] + [(s, l, D + 0.01, ok)]
        return check(pts)
    open(OUT, "w", encoding="utf-8", newline="\n").write(build(pts))
    print("solution  l  D_end   minus ring end")
    for s, l, D, ok in pts:
        print("%d %4d  %.4f  %+.4f %s" % (s, l, D, D - RING_END[s], "" if ok else "not converged"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
