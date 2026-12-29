#!/usr/bin/env python3
"""data/near_null.svg from data/near_null.csv: the end of every scored run of the null-cone program against the strength p of the
bump, one panel per solution and family (bump a, bump b, or the whole cone scaled). A dot sits at the central proper time u where the run ended: blue for a black hole, orange for
dispersal, grey for neither (the state became non-finite or left the grid before a rule fired). Circles are the first continuation
of the data outside the cone's edge, squares the second; a hollow center marks the finer grid.

    python3 plot_near_null.py            write data/near_null.svg
    python3 plot_near_null.py --check    exit 1 unless the file holds one dot per row of the csv, with that row's verdict, grid and continuation
    python3 plot_near_null.py --check --mutate=drop   draw without one row: must fail
    python3 plot_near_null.py --check --mutate=swap   draw one black hole as dispersed: must fail
    python3 plot_near_null.py table      print the note's table of changes of outcome per scan"""
import collections
import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote, legend, marker  # noqa: E402

CSV = os.path.join(HERE, "data", "near_null.csv")
SVG = os.path.join(HERE, "data", "near_null.svg")
COLOR = {"black_hole": SERIES[0], "dispersed": SERIES[1]}
OTHER = INK_SOFT
SHAPE = {"1": "circle", "2": "square"}
PANELS = [("s2", "a"), ("s2", "b"), ("s1", "a"), ("s1", "b"), ("s2", "c"), ("s1", "c")]
NAME = {"s1": "solution 1 (control)", "s2": "solution 2"}
BUMP = {"a": "bump a", "b": "bump b", "c": "the whole cone scaled by 1 + p"}


def rows():
    """one row per (spec, N, p): the run with dispersal fraction 0.001 when there is one, else the run at 0.1 (a black hole at 0.1
    is one at 0.001 too); a dispersal at 0.1 that was not rerun is dropped, since it may be a lull before a collapse"""
    best = {}
    for r in csv.DictReader(open(CSV)):
        sol, bump, cont = r["spec"].split(":")
        if cont in SHAPE and not (float(r["disp"]) > 0.01 and r["verdict"] == "dispersed"):
            key = (r["spec"], int(r["N"]), float(r["p"]))
            if key not in best or float(r["disp"]) < best[key][0]:
                best[key] = (float(r["disp"]), {"sol": sol, "bump": bump, "cont": cont, "N": int(r["N"]), "p": float(r["p"]),
                                                "u": float(r["u"]), "verdict": r["verdict"]})
    return [v[1] for k, v in sorted(best.items())]


def title(r):
    return f'{r["sol"]} bump {r["bump"]} cont {r["cont"]} N {r["N"]} p {r["p"]:.8g}: {r["verdict"]} at u {r["u"]:.6g}'


def build(data, mutate=None):
    if mutate == "drop":
        data = data[1:]
    if mutate == "swap":
        data = [dict(r, verdict="dispersed") if i == next(j for j, q in enumerate(data) if q["verdict"] == "black_hole") else r
                for i, r in enumerate(data)]
    Ns = sorted({r["N"] for r in data})
    lo = 10 ** math.floor(math.log10(min(r["u"] for r in data)))
    svg = Svg(900)
    x0, w, h, gap = 86, 360, 250, 88
    y = 70
    for k, (sol, bump) in enumerate(PANELS):
        px = x0 + (k % 2) * (w + 70)
        py = y + (k // 2) * (h + gap)
        mine = [r for r in data if r["sol"] == sol and r["bump"] == bump]
        if not mine:
            continue
        caption(svg, px, py - 38, f"{NAME[sol]}, {BUMP[bump]}", "central time u at the end of each run, against p")
        pm = max(abs(r["p"]) for r in mine)
        xa, ya = axes(svg, px, py, w, h, (-pm, pm), (lo, 1.0, "log"), "strength p", "u at the end of the run",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        for r in sorted(mine, key=lambda q: q["N"]):
            color = COLOR.get(r["verdict"], OTHER)
            marker(svg, SHAPE[r["cont"]], xa(r["p"]), ya(r["u"]), color, title(r))
            if r["N"] == Ns[-1] and len(Ns) > 1:
                svg.add(f'<circle cx="{xa(r["p"]):.1f}" cy="{ya(r["u"]):.1f}" r="2.4" fill="{SURFACE}"/>')
    bottom = y + ((len(PANELS) + 1) // 2) * (h + gap) - gap + 56
    legend(svg, 900 - 16, 30, [("black hole", COLOR["black_hole"]), ("dispersed", COLOR["dispersed"]), ("neither", OTHER)])
    svg.text(16, 30, "Outcome of the null-cone runs near the second echoing solution, D = 12", size=14, fill=INK, weight=700)
    svg.text(16, 48, f"circle: continuation 1, square: continuation 2, hollow center: grid N = {Ns[-1]}; the other grid is N = {Ns[0]}", size=11)
    return svg.finish(footnote(svg, ["solver/matter/near_null.py scan", "numerical evidence"], "", [], bottom))


def counts(text):
    c = collections.Counter()
    for m in re.finditer(r"<title>(s\d) bump (\w) cont (\d) N (\d+) p ([^:]+): (\w+) at u", text):
        c[m.group(1), m.group(2), m.group(3), int(m.group(4)), float(m.group(5)), m.group(6)] += 1
    return c


def expect(data):
    return collections.Counter((r["sol"], r["bump"], r["cont"], r["N"], float(f'{r["p"]:.8g}'), r["verdict"]) for r in data)


def table(data):
    scans = collections.defaultdict(list)
    for r in data:
        scans[r["sol"], r["bump"], r["cont"], r["N"]].append(r)
    print("| solution | bump | continuation | N | runs | black holes | dispersed | neither | changes of outcome |\n|---|---|---|---|---|---|---|---|---|")
    for key, v in sorted(scans.items()):
        v = sorted(v, key=lambda q: q["p"])
        seq = [r["verdict"] for r in v if r["verdict"] in COLOR]
        n = collections.Counter(r["verdict"] for r in v)
        print(f"| {key[0][1]} | {key[1]} | {key[2]} | {key[3]} | {len(v)} | {n['black_hole']} | {n['dispersed']} | {len(v) - n['black_hole'] - n['dispersed']} "
              f"| {sum(a != b for a, b in zip(seq, seq[1:]))} |")


def main(argv):
    data = rows()
    mutate = next((a.split("=")[1] for a in argv if a.startswith("--mutate=")), None)
    if "table" in argv:
        table(data)
        return 0
    if "--check" in argv:
        text = build(data, mutate) if mutate else open(SVG).read()
        got, want = counts(text), expect(data)
        if got != want:
            print(f"FAILED: {sum((want - got).values())} csv rows missing from the plot, {sum((got - want).values())} dots with no row")
            return 1
        print(f"{sum(want.values())} dots, one per csv row")
        return 0
    with open(SVG, "w") as f:
        f.write(build(data))
    print(f"wrote {SVG}: {len(data)} dots")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
