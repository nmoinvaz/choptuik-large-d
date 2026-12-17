#!/usr/bin/env python3
"""The Newton-call timings of #1296 (data/kernel_timings.csv; hp/export_kernel_timings.py) as one graph: each run's
seconds per Newton call as a signed percent against the mean of its comparison's base runs, one block per comparison,
one line per kernel in it, Apple cores and x86 cores in two panels. The shaded band of a block spans its base runs (the
same kernel timed more than once), so it shows how far one kernel's runs move with load and heat. Prints the table.
    cd hp && python3 plot_kernel_timings.py [-o data/kernel_timings.svg]
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import (GRID, INK, INK_SOFT, SERIES, SHAPES, SURFACE, Svg, axes, better_hint, callout,  # noqa: E402
                         caption, esc, fmt_pct, footnote, marker, text_width)
from export_kernel_timings import MACHINES  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
CSV = os.path.join(HERE, "data", "kernel_timings.csv")
APPLE = ("mm5", "mac", "macm3")
# a kernel line's color by its form; base lines take the neutral last slot
FORM_SLOT = {"lanetilt": 0, "main": 1, "37da2258": 1, "lanetilt+fft": 2, "fused": 3, "fused2": 3, "fused-x86": 3,
             "main-nosme": 2, "old": 4, "parent": 4, "lean": 5, "cs_w": 6, "fieldtilt": 7, "stored": 8}
X0, PW, ROW, HEAD, GAP, LEFT = 320, 590, 17, 18, 8, 40
XR = (-20, 45)
# the points the reader should notice: (comparison, run, label, dx, dy); {p} is the mean change of the run's line
# against its base mean, as the line's label gives it, {spread} its block's slowest base run against its fastest
CALLOUTS = [("mm5: the walk, two lanes", "W41", "two lanes on main's kernel: {p}", 34, 4),
            ("macm3: gamma runs, one process", "d31084375_m320_h22", "one old kernel, two runs {spread} apart", 36, 4),
            ("dh170: runs 11-16, beside a job", "time_12_W", "37da2258 beside a job: {p}", -40, -11)]


def spread_marks(xs, gap=9.0):
    """a line's mark positions, pushed apart to at least gap px with their mean kept, so runs of nearly equal time
    each show; the tooltips keep the values"""
    order = sorted(range(len(xs)), key=lambda j: xs[j])
    p = [xs[j] for j in order]
    for _ in range(100):
        tight = [k for k in range(len(p) - 1) if p[k + 1] - p[k] < gap - 1e-6]
        if not tight:
            break
        for k in tight:
            d = (gap - (p[k + 1] - p[k])) / 2
            p[k] -= d
            p[k + 1] += d
    out = [0.0] * len(xs)
    for q, j in enumerate(order):
        out[j] = p[q]
    return out


def blocks(rows):
    """comparisons in the table's order, each with its kernel lines (base first) and the base runs' mean"""
    out = {}
    for r in rows:
        out.setdefault(r["comparison"], []).append(r)
    res = []
    for comp, rs in out.items():
        base = [float(r["call_mean_s"]) for r in rs if r["role"] == "base"]
        mean = sum(base) / len(base)
        for r in rs:
            r["pct"] = (float(r["call_mean_s"]) / mean - 1) * 100
        lines = {}
        for r in sorted(rs, key=lambda r: r["role"] != "base"):
            lines.setdefault(r["build"], []).append(r)
        res.append(dict(comp=comp, rows=rs, lines=list(lines.values()), mean=mean, base=base))
    return res


def line_label(rs):
    r = rs[0]
    ref = r["kernel_commit"][:8] or r["venv"]
    name = r["form"] if ref.startswith(r["form"]) else f"{r['form']} {ref}"
    return name + (" (base)" if r["role"] == "base" else "")


def line_value(rs, bl):
    """the mean change of a test line; for the base line, half the spread of its runs, or 'one run'"""
    if rs[0]["role"] == "base":
        if len(bl["base"]) < 2:
            return "one run"
        return f"±{(max(bl['base']) - min(bl['base'])) / 2 / bl['mean'] * 100:.1f}%"
    return fmt_pct(sum(r["pct"] for r in rs) / len(rs))


def header(bl):
    r = bl["rows"][0]
    tilt = {"True": ", tilted", "False": ", untilted"}.get(r["tilted"], "")
    return (f"{bl['comp']} · {r['cpu']}, {r['threads']} threads, M {r['M']}{tilt} · base {bl['mean']:,.1f} s "
            f"per call")


def panel(svg, y, title, sub, bls):
    y0 = caption(svg, 16, y, title, sub)
    h = sum(HEAD + len(b["lines"]) * ROW + GAP for b in bls) + 4
    # the y axis is categorical: a log range that holds one tick, at the bottom, so axes draws no row gridlines; its
    # blank tick label is as wide as the label columns, which puts the axis title left of them
    pad = " " * round((X0 - LEFT + 10) / text_width(" ", 11))
    xm, _ = axes(svg, X0, y0, PW, h, XR, (1, 1.0001, "log"), "time per Newton call against the base mean (%)",
                 "kernel, by comparison", xfmt=lambda v: f"{v:+g}%" if v else "0%", yfmt=lambda v: pad)
    svg.text(X0 - 8, y0 - 4, "vs base", size=10, anchor="end")
    yy, spots = y0 + 2, {}
    for k, bl in enumerate(bls):
        if k:
            svg.line(LEFT, yy - GAP / 2, X0 + PW, yy - GAP / 2, GRID)
        hd = header(bl)
        # a surface strip under the header's part inside the plot keeps the gridlines off its text
        svg.add(f'<rect x="{X0 - 1}" y="{yy - 2:.1f}" width="{LEFT + text_width(hd, 11) - X0 + 2:.1f}" height="18" '
                f'fill="{SURFACE}"/>')
        svg.text(LEFT, yy + 12, hd, size=11, fill=INK)
        top, bottom = yy + HEAD, yy + HEAD + len(bl["lines"]) * ROW
        lo, hi = (min(bl["base"]) / bl["mean"] - 1) * 100, (max(bl["base"]) / bl["mean"] - 1) * 100
        if hi > lo:
            svg.add(f'<rect x="{xm(lo):.1f}" y="{top:.1f}" width="{xm(hi) - xm(lo):.1f}" height="{bottom - top:.1f}" '
                    f'fill="{GRID}"><title>{esc(bl["comp"])}: base runs from {fmt_pct(lo)} to {fmt_pct(hi)}</title></rect>')
        svg.line(xm(0), top, xm(0), bottom, INK_SOFT)
        for i, rs in enumerate(bl["lines"]):
            cy = top + i * ROW + ROW / 2
            base = rs[0]["role"] == "base"
            if not base and rs[0]["form"] not in FORM_SLOT:
                sys.exit(f"plot_kernel_timings: form {rs[0]['form']!r} has no color; add it to FORM_SLOT")
            color = SERIES[-1] if base else SERIES[FORM_SLOT[rs[0]["form"]]]
            svg.text(X0 - 62, cy + 4, line_label(rs), size=11, fill=INK, anchor="end")
            svg.text(X0 - 8, cy + 4, line_value(rs, bl), size=11, fill=INK, anchor="end", tabular=True)
            ps = [r["pct"] for r in rs]
            if len(ps) > 1 and not base:
                svg.line(xm(min(ps)), cy, xm(max(ps)), cy, color, 2)
            xs = spread_marks([xm(p) for p in ps])
            for j, r in enumerate(rs):
                shape = SHAPES[0] if r["procs"] == "1" else SHAPES[1]
                tip = (f"{r['run']}: {float(r['call_mean_s']):,.1f} s per call over {r['calls']} call"
                       f"{'s' if r['calls'] != '1' else ''}, {fmt_pct(r['pct'])} against the base mean")
                x = xs[j]
                if len(rs) > 4:
                    # a line of many runs (the walk's points) is a tick per run: their marks would pile up
                    svg.add(f'<line x1="{xm(r["pct"]):.1f}" y1="{cy - 6:.1f}" x2="{xm(r["pct"]):.1f}" '
                            f'y2="{cy + 6:.1f}" stroke="{color}" stroke-width="2"><title>{esc(tip)}</title></line>')
                    x = xm(r["pct"])
                else:
                    marker(svg, shape, x, cy, color, tip)
                spots[(bl["comp"], r["run"])] = (x, cy, sum(q["pct"] for q in rs) / len(rs))
        yy = bottom + GAP
    for comp, run, label, dx, dy in CALLOUTS:
        if (comp, run) in spots:
            x, cy, p = spots[(comp, run)]
            base = next(b["base"] for b in bls if b["comp"] == comp)
            spread = fmt_pct((max(base) / min(base) - 1) * 100)
            callout(svg, x, cy, label.format(p=fmt_pct(p), spread=spread), dx=dx, dy=dy)
    better_hint(svg, X0, y0, PW, h, where="axis", label="faster", reverse=True)
    return y0 + h + 72


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(HERE, "data", "kernel_timings.svg"))
    a = ap.parse_args()
    rows = list(csv.DictReader(open(CSV, newline="")))
    bls = blocks(rows)
    # a comparison with no test kernel yet (R4, the SME A/B's base) is in the printed table only
    shown = [b for b in bls if len(b["lines"]) > 1]
    apple = [b for b in shown if b["rows"][0]["machine"] in APPLE]
    x86 = [b for b in shown if b["rows"][0]["machine"] not in APPLE]
    svg = Svg(1000)
    y = panel(svg, 22, "Apple cores: the seconds of hp's Newton call against an older kernel, run by run",
              "one mark per run, its mean Newton call: circles ran alone, squares beside a second process, ticks are "
              "the walk's points; the band is the base runs' range, ± half of it", apple)
    y = panel(svg, y, "x86 cores: the same on Intel machines",
              "dh370 and dh610: Newton calls of gamma runs at M 320; dh170: step_timing_check.py's block calls at "
              "M 80, six per run, in sets with their own base", x86)
    loads = sorted(float(r["load_start"]) for r in rows if r["comparison"] == "mac: M 256 untilted, loaded")
    warn = ["load and heat differ between blocks: compare within one",
            f"mac's M 256 runs at load {loads[0]:.0f}-{loads[-1]:.0f}", "dh610's two jobs overlapped unevenly",
            "'beside a job': an 8-thread job on the same 4 cores"]
    srcs = ["hp/data/kernel_timings.csv (hp/export_kernel_timings.py; each row's raw commit in the table)"]
    used = dict.fromkeys(r["machine"] for r in rows)
    machines = "; ".join(f"{m} {MACHINES[m][0]}" for m in used)
    height = footnote(svg, srcs, machines, warn, y - 30, REPO)
    open(a.o, "w").write(svg.finish(height))
    print("wrote", a.o)
    print("| comparison | kernel | runs | mean call (s) | vs base |")
    print("|---|---|---|---|---|")
    for bl in bls:
        for rs in bl["lines"]:
            m = sum(float(r["call_mean_s"]) for r in rs) / len(rs)
            print(f"| {bl['comp']} | {line_label(rs)} | {len(rs)} | {m:,.1f} | {line_value(rs, bl)} |")


if __name__ == "__main__":
    sys.exit(main())
