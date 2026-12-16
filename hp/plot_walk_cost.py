#!/usr/bin/env python3
"""What sets the cost of #1153's tilted walk (data/walk_cost.csv, data/jacobian_profile.csv; hp/export_walk_cost.py):
the seconds of each Newton call against D, the valley segment's steps against the converged state's own plan there
(pilot.py's bar 5 needs the own plan at most the steps used), the wall time of each walk point with its number of
Newton calls, the Taylor steps of each segment at the lowest point, and where two profiled windows of the f64 Jacobian
spent their time. Prints the tables.
    cd hp && python3 plot_walk_cost.py [-o walk_cost.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import (INK, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, legend,  # noqa: E402
                         marker, segment)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
MACHINES = "walk on an M5 Pro Mac mini (mm5, 18 cores, two lanes at once); profiles on an M5 MacBook Air (10 cores)"
WHITE = "#ffffff"
# points run on main 55e8acb2's kernel (raw h22/run_W41.out.venv, run_W42.out.venv), and points around them on venv-1274
# (h22/lane_a4.sh, lane_b4.sh; W43 to W48 after the lanes went back to it), same lanes and threads
MAIN_BUILD = ["W41", "W42"]
BEFORE = [f"W{n}" for n in range(33, 41)] + [f"W{n}" for n in range(43, 49)]


def spans(points):
    """points named W<n> as runs of consecutive numbers: W33-W40, W43-W46"""
    nums, runs = sorted(int(p[1:]) for p in points), []
    for n in nums:
        if runs and n == runs[-1][1] + 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return ", ".join(f"W{a}" if a == b else f"W{a}-W{b}" for a, b in runs)

def load(name):
    return list(csv.DictReader(open(os.path.join(HERE, "data", name))))


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "walk_cost.svg")
    pts = load("walk_cost.csv")
    for r in pts:
        r["d"] = float(r["D"])
        r["calls"] = [float(t) for t in r["call_s"].split()]
    prof = load("jacobian_profile.csv")
    W, X, PW, PH = 900, 100, 640, 200
    svg = Svg(W)
    hi, lo = max(pts, key=lambda r: r["d"]), min(pts, key=lambda r: r["d"])
    # D's range in whole steps of 1e-4, with at least a quarter step beyond the points at both ends
    xr = (math.floor(lo["d"] * 1e4 - 0.25) / 1e4, math.ceil(hi["d"] * 1e4 + 0.25) / 1e4)
    xf = lambda v: f"{v:.4f}"  # noqa: E731

    # 1. seconds per Newton call
    y0 = caption(svg, 16, 22, f"Seconds per Newton call, walk points {hi['point']} to {lo['point']} (D {hi['D']} down to "
                 f"{lo['D']}), M 320, 22 nodes", "each call forms one f64 Jacobian; color is the lane's thread count (W2-W8 alternate 8- and 10-thread lanes)")
    xm, ym = axes(svg, X, y0, PW, PH, xr, (1000, 3000), "dimension D", "seconds per call (lower is better)",
                  xfmt=xf, yfmt=lambda v: f"{v:,.0f}")
    thr = sorted({r["threads"] for r in pts}, key=int, reverse=True)
    for r in pts:
        c = SERIES[thr.index(r["threads"])]
        for k, t in enumerate(r["calls"]):
            marker(svg, SHAPES[0], xm(r["d"]), ym(t), c, f"{r['point']} D {r['D']} call {k + 1}: {t:,.0f} s, "
                   f"{r['threads']} threads")
    legend(svg, X + PW, y0 - 8, [(f"{t} threads", SERIES[i]) for i, t in enumerate(thr)])
    new = [r for r in pts if r["point"] in MAIN_BUILD]
    old = [r for r in pts if r["point"] in BEFORE]
    mean = lambda rs: sum(t for r in rs for t in r["calls"]) / sum(len(r["calls"]) for r in rs)  # noqa: E731
    jump = 100 * (mean(new) / mean(old) - 1)
    top = max(new, key=lambda r: r["calls"][0])
    callout(svg, xm(top["d"]), ym(top["calls"][0]), f"{', '.join(MAIN_BUILD)} on main's build (venv-1294): "
            f"{jump:+.1f}% against {spans(BEFORE)}", dx=40, dy=10)
    better_hint(svg, X, y0, PW, PH, where="right", label="faster", reverse=True)

    # 2. the valley segment's steps against the state's own plan
    y1 = y0 + PH + 64
    y1 = caption(svg, 16, y1, "The tilted valley segment: steps used against the converged state's own plan there",
                 "the walk keeps one plan; pilot.py's bar 5 fails once the own plan needs more steps than are used")
    steps = [int(r[k]) for r in pts for k in ("own_valley_steps", "valley_steps")]
    # the range in whole hundreds, with a hundred spare above the highest so its marker stays inside
    vlo, vhi = 100 * (min(steps) // 100), 100 * (max(steps) // 100 + 2)
    xm2, ym2 = axes(svg, X, y1, PW, PH, xr, (vlo, vhi), "dimension D", "Taylor steps in the valley segment",
                    xfmt=xf, yfmt=lambda v: f"{v:,.0f}")
    gray = SERIES[-1]
    for r in pts:
        marker(svg, SHAPES[1], xm2(r["d"]), ym2(int(r["valley_steps"])), gray,
               f"{r['point']} D {r['D']}: {r['valley_steps']} steps used")
        marker(svg, SHAPES[0], xm2(r["d"]), ym2(int(r["own_valley_steps"])), SERIES[0],
               f"{r['point']} D {r['D']}: own plan {r['own_valley_steps']}, headroom {r['valley_headroom']}")
    legend(svg, X + PW, y1 - 8, [("the state's own plan", SERIES[0]), ("steps used", gray)])
    over = int(lo["valley_headroom"]) < 0
    callout(svg, xm2(lo["d"]), ym2(int(lo["own_valley_steps"])),
            f"{lo['point']}: own plan {lo['own_valley_steps']}, {-int(lo['valley_headroom'])} over the steps used" if over
            else f"{lo['point']}: {lo['valley_headroom']} steps left", dx=24, dy=150)
    hi_own = max(pts, key=lambda r: r["d"])
    callout(svg, xm2(hi_own["d"]), ym2(int(hi_own["own_valley_steps"])),
            f"{hi_own['point']}: {hi_own['own_valley_steps']} of {hi_own['valley_steps']}", dx=-60, dy=-110)
    better_hint(svg, X, y1, PW, PH, where="right", label="more room", reverse=True)

    # 3. wall time per walk point, by its number of Newton calls
    y2 = y1 + PH + 64
    y2 = caption(svg, 16, y2, "Wall time per walk point, by its number of Newton calls",
                 "a point is its build, its Newton calls and its chord steps; two lanes run side by side")
    xm3, ym3 = axes(svg, X, y2, PW, PH, xr, (0, 4), "dimension D", "hours per walk point (lower is better)",
                    xfmt=xf, yfmt=lambda v: f"{v:g}")
    ncs = sorted({r["newton_calls"] for r in pts}, key=int)
    for r in pts:
        i = ncs.index(r["newton_calls"])
        marker(svg, SHAPES[i], xm3(r["d"]), ym3(float(r["wall_s"]) / 3600), SERIES[i],
               f"{r['point']} D {r['D']}: {float(r['wall_s']) / 3600:.2f} h, {r['newton_calls']} Newton calls")
    legend(svg, X + PW, y2 - 8, [(f"{n} Newton call" + ("s" if n != "1" else ""), SERIES[i]) for i, n in enumerate(ncs)])
    better_hint(svg, X, y2, PW, PH, where="right", label="faster", reverse=True)

    # 4. steps per segment at the lowest point
    y3 = y2 + PH + 64
    seg = [int(s) for s in lo["seg_steps"].split()]
    y3 = caption(svg, 16, y3, f"Taylor steps per segment at {lo['point']} (D {lo['D']}): {sum(seg):,} in all",
                 "segments in order outward from the centre; the Jacobian's time grows with each segment's steps")
    xm4, ym4 = axes(svg, X, y3, PW, PH, (0.5, len(seg) + 0.5, ), (1, 10000, "log"), "segment, outward",
                    "Taylor steps (log)", xfmt=lambda v: f"{v:g}" if v == int(v) else "",
                    yfmt=lambda v: f"{v:,.0f}")
    big = max(range(len(seg)), key=lambda i: seg[i])
    for i, s in enumerate(seg):
        marker(svg, SHAPES[0], xm4(i + 1), ym4(s), SERIES[0] if i != big else SERIES[1],
               f"segment {i + 1}: {s} steps ({100 * s / sum(seg):.1f}%)")
    callout(svg, xm4(big + 1), ym4(seg[big]), f"the tilted valley: {seg[big]:,} ({100 * seg[big] / sum(seg):.0f}%)",
            dx=40, dy=-20)
    better_hint(svg, X, y3, PW, PH, where="right", label="cheaper", reverse=True)

    # 5. where the f64 Jacobian's time goes, two profiled windows
    y4 = y3 + PH + 64
    y4 = caption(svg, 16, y4, "Where two profiled windows of the f64 Jacobian spent their time (innermost frame)",
                 "macOS sample at 1 ms; each window is seconds long and shows the segment its threads were in, "
                 "not the whole Jacobian; * a shorter part is less time there")
    groups = list(dict.fromkeys(r["group"] for r in prof))
    names = list(dict.fromkeys(r["profile"] for r in prof))
    label = {n: (f"M {next(r['M'] for r in prof if r['profile'] == n)}, "
                 f"{next(r['form'] for r in prof if r['profile'] == n)} D products") for n in names}
    BH, gap = 30, 22
    xm5, _ = axes(svg, X + 120, y4, PW - 120, len(names) * (BH + gap) + gap, (0, 100), (0, 1),
                  "share of the busy samples (%)", "window", xfmt=lambda v: f"{v:g}%", yfmt=lambda v: "")
    for j, n in enumerate(names):
        yb = y4 + gap + j * (BH + gap)
        svg.text(X + 88, yb + BH / 2 + 4, label[n], size=11, fill=INK, anchor="end")
        x0 = 0.0
        for i, g in enumerate(groups):
            r = next(r for r in prof if r["profile"] == n and r["group"] == g)
            s = 100 * float(r["share"])
            col = SERIES[-1] if g == "other" else SERIES[i]
            segment(svg, xm5(x0), xm5(x0 + s), yb, BH, col, f"{label[n]}: {g} {s:.1f}% ({r['self_samples']} samples)",
                    label=[f"{s:.0f}%"] if s >= 4 else None, ink=WHITE)
            x0 += s
    ph = len(names) * (BH + gap) + gap
    ly = y4 + ph + 52
    items = [(g, SERIES[-1] if g == "other" else SERIES[i]) for i, g in enumerate(groups)]
    for k in range(0, len(items), 3):
        legend(svg, X + PW, ly + 16 * (k // 3), items[k:k + 3])
    ly += 16 * ((len(items) - 1) // 3)
    better_hint(svg, X + 120, y4, PW - 120, ph, where="axis", label="less time*", reverse=True)
    warn = ["the profiles ran on the loaded MacBook Air; the M 320 window shows the valley segment only"]
    srcs = ["hp/data/walk_cost.csv and hp/data/jacobian_profile.csv (hp/export_walk_cost.py)"]
    height = footnote(svg, srcs, MACHINES, warn, ly + 30, REPO)
    open(out, "w").write(svg.finish(height))
    print("wrote", out)
    print("| point | D | threads | calls (s) | wall (h) | valley used | own plan | headroom |")
    print("|---|---|---|---|---|---|---|---|")
    for r in pts:
        print(f"| {r['point']} | {r['D']} | {r['threads']} | {' '.join(f'{t:.0f}' for t in r['calls'])} | "
              f"{float(r['wall_s']) / 3600:.2f} | {r['valley_steps']} | {r['own_valley_steps']} | {r['valley_headroom']} |")
    print("\n| profile | " + " | ".join(groups) + " |")
    print("|---|" + "---|" * len(groups))
    for n in names:
        print(f"| {label[n]} | " + " | ".join(f"{100 * float(next(r['share'] for r in prof if r['profile'] == n and r['group'] == g)):.1f}%"
                                              for g in groups) + " |")


if __name__ == "__main__":
    main()
