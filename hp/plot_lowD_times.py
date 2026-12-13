#!/usr/bin/env python3
"""The wall time spent solving each low-D value, against D - 3 (both log): for the double-double table
(data/delta_dd_lowD.csv, every row's seconds summed over its M at each D) and for the tilted-chart march (#1153, every
converged Newton solve's wall_s in the raw folders data/raw_sources.csv names for export_tilted_lowD, the replans
included, summed at each D). Times are those of the machine that ran each solve, at its own thread count.

    cd hp && python3 plot_lowD_times.py RAWDIR [--out=lowD_times.svg]
"""
import csv
import fnmatch
import json
import math
import os
import subprocess
import sys
from collections import defaultdict

from data_graphs import (Svg, axes, better_hint, callout, caption, dodge_markers, footnote, legend, marker,
                         SERIES, SHAPES)
from data_stamp import data_stamp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def dd_times(path=os.path.join(HERE, "data", "delta_dd_lowD.csv")):
    """{D: (seconds summed over its rows, rows with seconds, rows, largest M)} of the double-double table"""
    out = defaultdict(lambda: [0.0, 0, 0, 0])
    for r in csv.DictReader(open(path)):
        t = out[float(r["D"])]
        t[2] += 1
        t[3] = max(t[3], int(r["M"]))
        if r["seconds"]:
            t[0] += float(r["seconds"])
            t[1] += 1
    return {d: tuple(v) for d, v in out.items()}


def tilted_paths(path=os.path.join(HERE, "data", "raw_sources.csv")):
    return [r["path"] for r in csv.DictReader(open(path)) if r["reader"] == "export_tilted_lowD"]


def tilted_times(raw):
    """{D: (seconds summed over its converged solves, solves, largest M)} from the raw clone's origin/main"""
    pats = tilted_paths()
    tops = sorted({p.split("/")[0] for p in pats})
    files = subprocess.run(["git", "-C", raw, "ls-tree", "-r", "--name-only", "origin/main", *tops],
                           capture_output=True, text=True, check=True).stdout.split()
    pick = [f for f in files if f.endswith(".json") and fnmatch.fnmatch(os.path.basename(f), "*_D*_M*.json")
            and any(os.path.dirname(f) == p or fnmatch.fnmatch(os.path.dirname(f), p) for p in pats)]
    blob = subprocess.run(["git", "-C", raw, "cat-file", "--batch"], input="".join(f"origin/main:{f}\n" for f in pick),
                          capture_output=True, text=True, check=True).stdout
    out, pos = defaultdict(lambda: [0.0, 0, 0]), 0
    for f in pick:
        head_end = blob.index("\n", pos)
        size = int(blob[pos:head_end].split()[2])
        body = blob[head_end + 1:head_end + 1 + size]
        pos = head_end + 1 + size + 1
        r = json.loads(body)
        if not r.get("converged") or not r.get("wall_s"):
            continue
        t = out[round(float(r["D"]), 6)]
        t[0] += float(r["wall_s"])
        t[1] += 1
        t[2] = max(t[2], int(r["M"]))
    return {d: tuple(v) for d, v in out.items()}


def raw_head(raw):
    return subprocess.run(["git", "-C", raw, "rev-parse", "--short=9", "origin/main"], capture_output=True, text=True,
                          check=True).stdout.strip()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if len(args) != 1:
        sys.exit(__doc__)
    raw = args[0]
    dd, tl = dd_times(), tilted_times(raw)
    print("| D | table | hours | solves | largest M |")
    print("|---|---|---|---|---|")
    for name, tab in (("tilted march", tl), ("double-double", dd)):
        for d in sorted(tab):
            v = tab[d]
            if v[0] > 0:
                print(f"| {d:g} | {name} | {v[0] / 3600:.2f} | {v[1]} | {v[-1]} |")
    hours = [v[0] / 3600 for t in (dd, tl) for v in t.values() if v[0] > 0]
    total = sum(hours)
    print(f"total {total:.0f} h over {len(hours)} D values")

    W, x0, y0, w, h = 900, 78, 96, 700, 380
    svg = Svg(W)
    caption(svg, 16, 24, "Wall time spent solving each low-D value",
            "the converged solves on record at each D, summed over M (replans included); each on the machine that ran it")
    ylo = 10 ** math.floor(math.log10(min(hours)))
    yhi = 10 ** math.ceil(math.log10(max(hours)))
    xmap, ymap = axes(svg, x0, y0, w, h, (0.01, 10, "log"), (ylo, yhi, "log"), "D − 3", "wall time (hours)",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    series = []
    for k, (name, tab) in enumerate((("tilted march (#1153), M 320-384", tl), ("double-double table, M 48-512", dd))):
        pts = {d: (xmap(d - 3), ymap(v[0] / 3600), f"D {d:g}: {v[0] / 3600:.2f} h, {v[1]} solves, M up to {v[-1]}")
               for d, v in sorted(tab.items()) if v[0] > 0}
        series.append((name, SERIES[k], SHAPES[k], pts))
    placed = dodge_markers({k: {d: p[:2] for d, p in s[3].items()} for k, s in enumerate(series)})
    for k, (name, color, shape, pts) in enumerate(series):
        for d, (_, _, title) in pts.items():
            marker(svg, shape, *placed[k][d], color, title)
    legend(svg, x0 + w, 78, [(s[0], s[1]) for s in series])
    better_hint(svg, x0, y0, w, h, where="inside", label="faster", reverse=True)
    # the slowest D and the lowest D reached
    allp = [(d, v[0] / 3600, name) for name, tab in (("t", tl), ("d", dd)) for d, v in tab.items() if v[0] > 0]
    d_max, h_max, _ = max(allp, key=lambda p: p[1])
    callout(svg, xmap(d_max - 3), ymap(h_max), f"slowest: D {d_max:g}, {h_max:.1f} h", dx=30, dy=-18)
    d_lo = min(tl)
    callout(svg, xmap(d_lo - 3), ymap(tl[d_lo][0] / 3600), f"lowest D so far: {d_lo:g}", dx=24, dy=70)
    # the one record that is a short pilot rather than a full solve
    d_fast = min(tl, key=lambda d: tl[d][0])
    callout(svg, xmap(d_fast - 3), ymap(tl[d_fast][0] / 3600), f"D {d_fast:g}: a {tl[d_fast][0]:.0f} s pilot", dx=26, dy=-26)
    sources = [f"delta_dd_lowD.csv {data_stamp(os.path.join(HERE, 'data', 'delta_dd_lowD.csv'))}",
               f"raw origin/main {raw_head(raw)}",
               f"total {total:.0f} h over {len(hours)} D"]
    warn = ["machines and thread counts differ between rows (dh610, mm5, macm3, dh170, win2, ...): compare within a "
            "series, not across"]
    hgt = footnote(svg, sources, "", warn, y0 + h + 44, REPO)
    out = opts.get("out", os.path.join(HERE, "lowD_times.svg"))
    open(out, "w").write(svg.finish(hgt))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
