#!/usr/bin/env python3
"""Form P (the cut formula of #1206 Amendment 10) at the rows its fit never saw, from data/formula_cut_score.csv
(hp/formula_cut_score.py). Top: the tilted rows below and inside P's lowest fitted D, |P - Delta| against the M scale
s that the score divides by, P's own K56 - K48 spread and its formal sd. Bottom: |P - Delta| / err of the dd rows
re-solved at higher M and of the new direct rows against P's formal sd at each row (|P - Delta| / err stays in the
CSV). Each series is labeled in its own color at its line's end or beside its last mark. Prints the table.
    cd hp && python3 plot_formula_cut_score.py [-o data/formula_cut_score.svg]
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import GRID, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote, host_specs, marker, nice_ticks  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
CSV = os.path.join(HERE, "data", "formula_cut_score.csv")
S_ANCHOR, S_D, S_STEP = 3.447011e-7, 3.0155, 0.002       # formula_cut_score.py's M scale


def decade(v):
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 else ""


def thinned(pts, gap=11.0):
    """the indices of pts (screen x, y) to mark: each at least gap px (a marker's diameter) from every one kept before"""
    keep = []
    for i, (x, y) in enumerate(pts):
        if all(math.hypot(x - pts[j][0], y - pts[j][1]) >= gap for j in keep):
            keep.append(i)
    return keep


def series(svg, rows, xy, shape, color, title):
    """a thin line through every row, and a marker on each row thinned() keeps; returns the rows marked"""
    pts = [xy(r) for r in rows]
    polyline(svg, pts, color, 1)
    keep = thinned(pts)
    for i in keep:
        marker(svg, shape, *pts[i], color, title(rows[i]))
    return [rows[i] for i in keep]


def end_labels(svg, x, items, gap=13.0):
    """labels at x, one per (y, text, color), each beside its line's end at y and pushed apart to gap px; a short leader
    joins a label to its end when it moved"""
    items = sorted(items)
    ys = [y for y, _, _ in items]
    for _ in range(50):
        for i in range(1, len(ys)):
            over = ys[i - 1] + gap - ys[i]
            if over > 0:
                ys[i - 1] -= over / 2
                ys[i] += over / 2
    for (y, text, color), ly in zip(items, ys):
        if abs(ly - y) > 2:
            svg.line(x - 8, y, x - 2, ly, color)
        svg.text(x, ly + 4, text, size=11, fill=color)


def neg(t):
    return t.replace("-", "−")


def polyline(svg, pts, color, width=1.5, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts)}" fill="none" stroke="{color}" '
            f'stroke-width="{width}"{d}/>')


def main():
    out = sys.argv[sys.argv.index("-o") + 1] if "-o" in sys.argv else os.path.join(HERE, "data", "formula_cut_score.svg")
    rows = list(csv.DictReader(open(CSV)))
    for r in rows:
        r["d"] = float(r["D"])
    tilt = [r for r in rows if r["cls"] in ("X", "R")]
    W, X, PW, PH = 900, 92, 640, 270
    svg = Svg(W)
    n = {c: sum(1 for r in rows if r["cls"] == c) for c in "XRIH"}
    miss = [r for r in tilt if r["verdict_M"] == "miss"]
    conv = [float(r["err"]) for r in tilt if r["err_kind"] == "convergence"]
    y0 = caption(svg, 16, 22, f"Form P below its lowest fitted D: misses on {len(miss)} of {n['X'] + n['R']} tilted rows, "
                 f"all at D ≤ {max(r['d'] for r in miss):g}",
                 "|P − Δ| against the scale s of the rows' unquoted M error (miss above 3 s); the one-M rows' own convergence err, "
                 f"{min(conv):.0e} to {max(conv):.0e}, is below the axis")
    xr, yr = (3.008, 3.042), (1e-11, 1e-3, "log")
    dend = max(r["d"] for r in tilt)              # every series ends at the last tilted row
    xm, ym = axes(svg, X, y0 + 14, PW, PH, xr, yr, "dimension D", "size in Δ (smaller is better)",
                  xfmt=lambda v: f"{v:.3f}", yfmt=decade)
    clip = lambda v: min(max(v, yr[0]), yr[1])  # noqa: E731
    grid = [xr[0] + i * (dend - xr[0]) / 200 for i in range(201)]
    polyline(svg, [(xm(d), ym(clip(S_ANCHOR * 2 ** ((S_D - d) / S_STEP)))) for d in grid], SERIES[1])
    polyline(svg, [(xm(d), ym(clip(3 * S_ANCHOR * 2 ** ((S_D - d) / S_STEP)))) for d in grid], SERIES[1], 1, "4 3")
    sd = [r for r in tilt if r["sd_fit"]]
    polyline(svg, [(xm(r["d"]), ym(clip(float(r["sd_fit"])))) for r in sd], SERIES[3], 1.5)
    for r in tilt:
        if r["s_kind"] == "dM":
            marker(svg, SHAPES[1], xm(r["d"]), ym(clip(float(r["s"]))), SERIES[1], f"D {r['D']} M {r['M']}: measured M 320 → 384 change {r['s']}")
    series(svg, tilt, lambda r: (xm(r["d"]), ym(clip(abs(float(r["spread"]))))), SHAPES[2], SERIES[2],
           lambda r: f"D {r['D']}: P (K56) − K48 = {r['spread']}")
    marked = series(svg, tilt, lambda r: (xm(r["d"]), ym(clip(abs(float(r["miss"]))))), SHAPES[0], SERIES[0],
                    lambda r: f"D {r['D']} M {r['M']} ({r['chart']}): P − Δ = {r['miss']}, z_M {r['z_M']} ({r['verdict_M']})")
    last = max(tilt, key=lambda r: r["d"])
    s_end = S_ANCHOR * 2 ** ((S_D - dend) / S_STEP)
    end_labels(svg, xm(dend) + 20, [(ym(clip(abs(float(last["miss"])))), "|P − Δ|, P the 57-term fit", SERIES[0]),
                                    (ym(clip(3 * s_end)), "3 s", SERIES[1]),
                                    (ym(clip(s_end)), "s (squares: measured)", SERIES[1]),
                                    (ym(clip(abs(float(last["spread"])))), "|K56 − K48|", SERIES[2]),
                                    (ym(clip(float(last["sd_fit"]))), "P's formal sd", SERIES[3])])
    low = min(tilt, key=lambda r: r["d"])
    callout(svg, xm(low["d"]), ym(abs(float(low["miss"]))), f"D {low['D']}: P − Δ = {neg(f'{float(low['miss']):.2g}')}, "
            f"{neg(f'{float(low['z_M']):.3g}')} s", dx=250, dy=-34)
    first = max(miss, key=lambda r: r["d"])
    callout(svg, xm(first["d"]), ym(abs(float(first["miss"]))), f"misses start: D {first['D']}, {neg(f'{float(first['z_M']):.2g}')} s", dx=-40, dy=96)
    svg.add(f'<line x1="{xm(3.031):.1f}" y1="{y0 + 14}" x2="{xm(3.031):.1f}" y2="{y0 + 14 + PH}" stroke="{INK_SOFT}" '
            f'stroke-width="1" stroke-dasharray="2 3"/>')
    svg.text(xm(3.031) - 4, ym(2e-5), "P's lowest fitted D, 3.031", size=10, anchor="end")
    better_hint(svg, X, y0 + 14, PW, PH, where="right", label="smaller", reverse=True)

    y1 = y0 + 14 + PH + 74
    H = sorted((r for r in rows if r["cls"] == "H"), key=lambda r: r["d"])
    I = sorted((r for r in rows if r["cls"] == "I"), key=lambda r: r["d"])
    for r in H + I:
        r["q"] = abs(float(r["miss"])) / float(r["sd_fit"])
    hmax = max(H, key=lambda r: r["q"])
    sig = max(H, key=lambda r: float(r["fit_sigma"]))
    over = [r for r in I if r["q"] > 3]
    y1 = caption(svg, 16, y1, f"Rows inside P's range against P's formal sd: {sum(1 for r in H if r['q'] <= 1)} of {n['H']} dd rows "
                 f"re-solved at higher M within 1 sd, {len(over)} of {n['I']} new direct rows above 3 sd",
                 f"|P − Δ| / sd, sd P's formal 1σ at the row; P was fitted to the dd rows' lower-M values, with σ up to "
                 f"{neg(f'{float(sig['fit_sigma']):.2g}')} (D {sig['D']}); |P − Δ| / err is in the CSV")
    LW, GAP = 470, 26                             # the dd rows' plot, then the direct rows' plot beside it
    RW = PW - LW - GAP
    yr2 = (1e-3, 1e3, "log")
    xm2, ym2 = axes(svg, X, y1 + 14, LW, PH, (0.035, 6, "log"), yr2, "dimension D (log of D − 3)", "|P − Δ| / P's formal sd (smaller is better)",
                    xfmt=lambda v: f"{3 + v:g}", yfmt=decade)
    x3 = X + LW + GAP                             # the direct rows' plot, drawn by hand so it shares the y axis
    xm3 = lambda d: x3 + (d - 160) / 60 * RW  # noqa: E731
    for v in ym2.ticks():
        svg.line(x3, ym2(v), x3 + RW, ym2(v), GRID)
    for d in nice_ticks(160, 220, 3):
        svg.line(xm3(d), y1 + 14, xm3(d), y1 + 14 + PH, GRID)
        svg.text(xm3(d), y1 + 14 + PH + 15, f"{d:g}", size=11, anchor="middle", tabular=True)
    svg.line(x3, y1 + 14 + PH, x3 + RW, y1 + 14 + PH, INK_SOFT)
    svg.line(x3, y1 + 14, x3, y1 + 14 + PH, INK_SOFT)
    svg.text(x3 + RW / 2, y1 + 14 + PH + 34, "D", size=12, fill=INK_SOFT, anchor="middle")
    for lv, dash in ((1, None), (3, "4 3")):
        for xa, xb in ((X, X + LW), (x3, x3 + RW)):
            svg.add(f'<line x1="{xa}" y1="{ym2(lv):.1f}" x2="{xb}" y2="{ym2(lv):.1f}" stroke="{INK_SOFT}" stroke-width="1"'
                    + (f' stroke-dasharray="{dash}"' if dash else "") + "/>")
    svg.text(x3 + RW - 3, ym2(3) - 5, "3 sd", size=10, anchor="end")
    svg.text(x3 + RW - 3, ym2(1) + 13, "1 sd", size=10, anchor="end")
    tip = lambda r: (f"D {r['D']} M {r['M']}: P − Δ = {r['miss']}, P's formal sd {r['sd_fit']}, |P − Δ| / sd {r['q']:.3g}; "  # noqa: E731
                     f"err {r['err']} ({r['err_kind'][:24]}), z_err {r['z_err']}" + (f"; P's σ at its fit {r['fit_sigma']}" if r["fit_sigma"] else ""))
    mH = series(svg, H, lambda r: (xm2(r["d"] - 3), ym2(r["q"])), SHAPES[0], SERIES[0], tip)
    mI = series(svg, I, lambda r: (xm3(r["d"]), ym2(r["q"])), SHAPES[1], SERIES[1], tip)
    lh = H[-1]
    svg.text(xm2(lh["d"] - 3) + 4, ym2(lh["q"]) - 28, f"dd rows re-solved at higher M ({len(H)})", size=11, fill=SERIES[0], anchor="end")
    li = I[-1]
    svg.text(xm3(li["d"]) + 9, ym2(li["q"]) + 4, f"new direct rows ({len(I)})", size=11, fill=SERIES[1])
    if hmax["q"] > 1:
        callout(svg, xm2(hmax["d"] - 3), ym2(hmax["q"]), f"D {hmax['D']}: {hmax['q']:.2g} sd", dx=-40, dy=-30)
    else:
        svg.text(xm2(hmax["d"] - 3) + 8, ym2(hmax["q"]) - 9, f"largest: {hmax['q']:.2g} sd, D {hmax['D']}", size=10, fill=SERIES[0])
    if over:
        w = max(over, key=lambda r: r["q"])
        callout(svg, xm3(w["d"]), ym2(w["q"]), f"D {w['d']:g}, M {w['M']}: P − Δ = {neg(f'{float(w['miss']):.2g}')}, {w['q']:.3g} sd, "
                f"{abs(float(w['z_err'])):.2f} err", dx=-70, dy=-26)
    better_hint(svg, X, y1 + 14, PW, PH, where="right", label="smaller", reverse=True)
    stamp = data_stamp("data/formula_cut_score.csv", "data/formula_cut_refit_ns-18.2_K56_allrows.json")
    srcs = [f"hp/data/formula_cut_score.csv at choptuik-large-d {stamp} (hp/formula_cut_score.py; P = the _K56_allrows fit)",
            f"top: {len(marked)} of {len(tilt)} rows marked, bottom: {len(mH) + len(mI)} of {len(H) + len(I)}, lines through all"]
    machine = "scored at 256 bits (python-flint) on " + (host_specs() or "the coordinator's Mac")
    height = footnote(svg, srcs, machine, [], y1 + 14 + PH + 50, REPO)
    text = keep_old_stamp(out, svg.finish(height), stamp)
    open(out, "w").write(text)
    print("wrote", out)
    print("| class | D | M | P − Δ | err | z_err | s | z_M | verdict |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['cls']} | {r['D']} | {r['M']} | {r['miss']} | {r['err']} | {r['z_err']} | {r['s'] or '-'} | {r['z_M'] or '-'} | "
              f"{r['verdict_M'] or r['verdict_err']} |")
    for c, sel in (("H", H), ("I", I)):
        print(f"{c} against P's formal sd: within 1 sd {sum(1 for r in sel if r['q'] <= 1)}, 1 to 3 sd "
              f"{sum(1 for r in sel if 1 < r['q'] <= 3)}, above 3 sd {sum(1 for r in sel if r['q'] > 3)}; "
              f"largest {max(r['q'] for r in sel):.3g} at D {max(sel, key=lambda r: r['q'])['D']}")


if __name__ == "__main__":
    main()
