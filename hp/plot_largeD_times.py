#!/usr/bin/env python3
"""The wall time spent solving each large-D value (D > 8.2, above hp/plot_lowD_times.py's range), against D (both log):
- the double-double continuation (data/delta_dd.csv's seconds, the solve on record at each D);
- the quad-double rows (data/delta_all.csv's qd and pinned rows, seconds per row summed at each D);
- the octo-double chain (delta_all.csv's chain_fit rows);
- the ladder points of #1098 with their record's stages (data/ladder_seconds.csv, hp/ladder_seconds.py);
- the other ladder points (the #1177 points below D 216 that kept their logs, and the far points from D 10000): every
  finished step of every stage log in their raw folders, by hp/ladder_seconds.py's log_seconds, superseded and failed
  runs included. D 100000 is still running and is drawn with the time so far.
Times are those of the machine that ran each solve, at its own thread count. The continuation's rows below D 60 and
the direct solves of D 74-245 (I1177-win2), apart from four, kept no times and are not drawn.

    cd hp && python3 plot_largeD_times.py RAWDIR [--out=largeD_times.svg]
"""
import csv
import math
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

from data_graphs import Svg, axes, better_hint, callout, caption, dodge_markers, footnote, legend, marker, SERIES, SHAPES
from data_stamp import data_stamp
from ladder_seconds import log_seconds
from plot_lowD_times import raw_head

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
D_MIN = 8.2
RUNNING = (100000.0,)
LOGS = re.compile(r"^(?:I1098-[^/]+/ladder/D(\d+)|I1177-win2/below216/D([\d.]+))/(.*\.log)$")


def table_seconds(path, kinds=None):
    """{D: (seconds summed over its rows, rows)} of a table's rows above D_MIN (of the kinds given) that hold seconds"""
    out = defaultdict(lambda: [0.0, 0])
    for r in csv.DictReader(open(path)):
        if float(r["D"]) <= D_MIN or not r.get("seconds") or (kinds and r["kind"] not in kinds):
            continue
        t = out[float(r["D"])]
        t[0] += float(r["seconds"])
        t[1] += 1
    return {d: tuple(v) for d, v in out.items()}


def ladder_record():
    return {float(r["D"]): (float(r["seconds"]), 1) for r in csv.DictReader(open(os.path.join(DATA, "ladder_seconds.csv")))}


def ladder_logs(raw, skip):
    """{D: (seconds, logs)} over every stage log of the ladder folders whose D is not in skip"""
    files = subprocess.run(["git", "-C", raw, "ls-tree", "-r", "--name-only", "origin/main"],
                           capture_output=True, text=True, check=True).stdout.split()
    pick = []
    for f in files:
        m = LOGS.match(f)
        if m and "first_try" not in f and "/step0/" not in f:
            d = float(m.group(1) or m.group(2))
            if d not in skip:
                pick.append((d, f))
    out = defaultdict(lambda: [0.0, 0])
    with tempfile.TemporaryDirectory() as tmp:
        for k, (d, f) in enumerate(pick):
            path = os.path.join(tmp, f"{k}.log")
            with open(path, "wb") as fh:
                fh.write(subprocess.run(["git", "-C", raw, "show", f"origin/main:{f}"], capture_output=True,
                                        check=True).stdout)
            s, n = log_seconds(path)
            if n:
                out[d][0] += s
                out[d][1] += 1
    return {d: tuple(v) for d, v in out.items()}


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if len(args) != 1:
        sys.exit(__doc__)
    raw = args[0]
    rec = ladder_record()
    groups = [("double-double continuation", table_seconds(os.path.join(DATA, "delta_dd.csv")), "rows"),
              ("quad-double (qd and pinned)", table_seconds(os.path.join(DATA, "delta_all.csv"), ("qd", "pinned")), "rows"),
              ("octo-double chain", table_seconds(os.path.join(DATA, "delta_all.csv"), ("chain_fit",)), "rows"),
              ("ladder, the record's stages", rec, "records"),
              ("ladder, every logged step", ladder_logs(raw, set(rec)), "logs")]
    print("| D | method | hours | count |")
    print("|---|---|---|---|")
    for name, tab, unit in groups:
        for d in sorted(tab):
            note = " (running)" if d in RUNNING else ""
            print(f"| {d:g} | {name}{note} | {tab[d][0] / 3600:.3g} | {tab[d][1]} {unit} |")
    done = [(d, v[0] / 3600) for _, tab, _ in groups for d, v in tab.items() if v[0] > 0 and d not in RUNNING]
    total = sum(h for _, h in done)
    print(f"total {total:.0f} h over {len(done)} D values (D 100000, still running, not counted)")

    W, x0, y0, w, h = 900, 78, 96, 700, 380
    svg = Svg(W)
    caption(svg, 16, 24, "Wall time spent solving each large-D value",
            "the solve on record at each D (pink: every logged step, failed runs included); each on the machine that ran it")
    hrs = [v[0] / 3600 for _, tab, _ in groups for v in tab.values() if v[0] > 0]
    ylo = 10 ** math.floor(math.log10(min(hrs)))
    yhi = 10 ** math.ceil(math.log10(max(hrs)))
    xmap, ymap = axes(svg, x0, y0, w, h, (40, 2e5, "log"), (ylo, yhi, "log"), "D (spacetime dimension)",
                      "wall time (hours)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    pts = {}
    for k, (name, tab, unit) in enumerate(groups):
        pts[k] = {d: (xmap(d), ymap(v[0] / 3600)) for d, v in tab.items() if v[0] > 0}
    placed = dodge_markers(pts)
    for k, (name, tab, unit) in enumerate(groups):
        for d, (x, y) in placed[k].items():
            run = ", still running" if d in RUNNING else ""
            marker(svg, SHAPES[k], x, y, SERIES[k], f"D {d:g}: {tab[d][0] / 3600:.3g} h, {tab[d][1]} {unit}{run}")
    legend(svg, x0 + w, 66, [(g[0], SERIES[k]) for k, g in enumerate(groups[:3])])
    legend(svg, x0 + w, 82, [(g[0], SERIES[k + 3]) for k, g in enumerate(groups[3:])])
    better_hint(svg, x0, y0, w, h, where="inside", label="faster", reverse=True)
    d_max, h_max = max(done, key=lambda p: p[1])
    callout(svg, xmap(d_max), ymap(h_max), f"slowest: D {d_max:g}, {h_max:.0f} h", dx=-30, dy=-12)
    for d in RUNNING:
        k = len(groups) - 1
        if d in groups[k][1]:
            callout(svg, xmap(d), ymap(groups[k][1][d][0] / 3600), f"D {d:g}: running", dx=-14, dy=44)
    tabs = [os.path.join(DATA, f) for f in ("delta_dd.csv", "delta_all.csv", "ladder_seconds.csv")]
    sources = [f"delta_dd.csv, delta_all.csv, ladder_seconds.csv {data_stamp(*tabs)}",
               f"raw origin/main {raw_head(raw)}",
               f"total {total:.0f} h over {len(done)} D"]
    warn = ["machines and thread counts differ between points; not drawn, as they kept no times: the continuation below D 60 "
            "and the D 74-245 direct solves (all but four)"]
    hgt = footnote(svg, sources, "", warn, y0 + h + 44, REPO)
    out = opts.get("out", os.path.join(HERE, "largeD_times.svg"))
    open(out, "w").write(svg.finish(hgt))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
