#!/usr/bin/env python3
"""#1087's graphs: how far each system's Delta sits from the ladder fit's prediction along D (i1087_offsets.svg), and the
conditioning of the held system along D with the chain's wall marked (i1087_conditioning.svg). Standard library only; the
primitives are data_graphs.py, vendored unchanged from github.com/nmoinvaz/speedy-gonzales (skills/graph-data).

    cd hp && python3 i1087/plot_control.py RAW OUTDIR [--raw-commit HASH]

RAW holds the raw-data repository's folders: I1087-mac/chain/chain_vs_ladder.csv (the chain's Delta against the prediction,
i1087/chain_vs_ladder.py), I1087-mm5/control_M/control_M.csv and armM_vs_pred.csv (arm M: form S's held system at the chain's
held values), I1087-mm5/delta_direct.csv (the three full solves' Delta against the prediction) and
I1087-mm5/D*/sv/sv_kf3.csv (the full solves' final states as the held system of kfreeze 3: i1087/sv.py). Prints the plotted
numbers. The wall's D* (265.0768 to 265.0787) is the chain's, #966.
"""
import csv
import glob
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from data_graphs import (INK, INK_SOFT, SERIES, Svg, axes, better_hint, callout, caption, footnote,  # noqa: E402
                         legend, marker)

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH = 1080
X, W = 90, 880
WALL = (265.0768, 265.0787)
MACHINE = "data: mm5 (Mac mini, Apple M5 Pro), octo-double LU and Newton"


def script_commit():
    try:
        return subprocess.check_output(["git", "log", "-1", "--format=%h", "--", os.path.abspath(__file__)], cwd=HERE,
                                       text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def rows(path):
    return list(csv.DictReader(open(path)))


def dec(v):
    return f"1e{int(round(v))}"


def wall_line(svg, xmap, y, h, label, at=0.5):
    xs = xmap(sum(WALL) / 2)
    svg.add(f'<line x1="{xs:.1f}" y1="{y}" x2="{xs:.1f}" y2="{y + h}" stroke="{INK}" stroke-width="1.5" '
            f'stroke-dasharray="5 4"/>')
    svg.text(xs - 6, y + at * h, label, size=11, fill=INK, anchor="end", weight="bold")


def offsets(raw, rc, sc):
    chain = [(float(r["D"]), float(r["diff"])) for r in rows(f"{raw}/I1087-mac/chain/chain_vs_ladder.csv")
             if r["chain"] == "ks_chain3b"]
    armm = [(float(r["D"]), float(r["diff"])) for r in rows(f"{raw}/I1087-mm5/control_M/armM_vs_pred.csv")]
    full = [(float(r["D"]), float(r["diff"])) for r in rows(f"{raw}/I1087-mm5/delta_direct.csv")]
    bar = [float(r["E"]) for r in rows(f"{raw}/I1087-mm5/delta_direct.csv")]
    svg = Svg(WIDTH)
    svg.text(16, 28, "Offset of each system's Δ from the ladder fit's prediction, along D", size=15, fill=INK, weight="bold")
    legend(svg, WIDTH - 16, 58, [("the chain (form A, ks 293)", SERIES[0]), ("held system, form S (arm M)", SERIES[1]),
                                 ("full solves (form S, M 48)", SERIES[2])])
    y = caption(svg, X, 58, "|Δ − prediction|, each at the D of its point",
                "Prediction: the ladder fit from the full solves' ladder points, with its bar E (dotted). "
                "Hover a point for its signed value.")
    h = 400
    xmap, ym = axes(svg, X, y, W, h, (248.0, 268.0), (-24.0, -4.0), "dimension D",
                    "|Δ − prediction| (log scale)", xfmt=lambda v: f"{v:g}", yfmt=dec)

    def ymap(v):
        return ym(math.log10(v))
    better_hint(svg, X, y, W, h, "right", reverse=True, label="smaller offset")
    ybar = ymap(sum(bar) / len(bar))
    svg.add(f'<line x1="{X}" y1="{ybar:.1f}" x2="{X + W}" y2="{ybar:.1f}" stroke="{INK_SOFT}" stroke-width="1.5" '
            f'stroke-dasharray="2 3"/>')
    svg.text(X + 6, ybar - 6, f"the prediction's bar E, {min(bar):.1e} to {max(bar):.1e}", size=11, fill=INK_SOFT)
    wall_line(svg, xmap, y, h, "the chain's wall, D* 265.0768–265.0787", at=0.55)
    print("offsets: Delta - prediction")
    print(f"{'system':>14} {'D':>10} {'diff':>12}")
    for name, color, shape, pts in (("form A chain", SERIES[0], "circle", chain), ("arm M", SERIES[1], "square", armm),
                                    ("full solve", SERIES[2], "diamond", full)):
        line = " ".join(f"{xmap(d):.1f},{ymap(abs(v)):.1f}" for d, v in pts)
        if len(pts) > 1:
            svg.add(f'<polyline points="{line}" fill="none" stroke="{color}" stroke-width="1.5" opacity="0.6"/>')
        for d, v in pts:
            marker(svg, shape, xmap(d), ymap(abs(v)), color, f"{name}, D = {d:.4f}: Δ − prediction {v:+.3e}")
            print(f"{name:>14} {d:10.4f} {v:12.3e}")
    d, v = max(chain, key=lambda p: abs(p[1]))
    callout(svg, xmap(d), ymap(abs(v)), f"form A: {abs(v):.1e} at D {d:.2f}", dx=-30, dy=-28)
    d, v = full[1]
    callout(svg, xmap(d), ymap(abs(v)), f"full solves: {abs(v):.1e} at 263, 265.08, 267", dx=-34, dy=-34)
    d, v = armm[-1]
    callout(svg, xmap(d), ymap(abs(v)), f"form S held system: {abs(v):.1e} through 265.2", dx=-30, dy=-32)
    height = footnote(svg, [f"chain: I1087-mac/chain/chain_vs_ladder.csv, held system: I1087-mm5/control_M/armM_vs_pred.csv, "
                            f"full solves: I1087-mm5/delta_direct.csv (raw {rc})",
                            f"hp/i1087/plot_control.py at choptuik-large-d {sc}"], MACHINE, [], y + h + 46, repo_url=REPO)
    return svg.finish(height)


def conditioning(raw, rc, sc):
    arm = [(float(r["D"]), float(r["gain"]), float(r["sigma_Delta"])) for r in rows(f"{raw}/I1087-mm5/control_M/control_M.csv")]
    full = []
    for f in sorted(glob.glob(f"{raw}/I1087-mm5/D*/sv/sv_kf3.csv")):
        r = rows(f)[-1]
        full.append((float(r["D"]), float(r["gain"]), float(r["sigma3"])))
    full.sort()
    svg = Svg(WIDTH)
    svg.text(16, 28, "Conditioning of the held system along D: no fold at the chain's wall", size=15, fill=INK, weight="bold")
    legend(svg, WIDTH - 16, 58, [("arm M (M 32)", SERIES[0]), ("full solves (M 48)", SERIES[1])])
    print("conditioning: gain, sigma_Delta (the weakest sigma that carries Delta)")
    print(f"{'system':>12} {'D':>10} {'gain':>12} {'sigma_Delta':>12}")
    for name, pts in (("arm M", arm), ("full solve", full)):
        for d, g, s in pts:
            print(f"{name:>12} {d:10.4f} {g:12.4e} {s:12.4e}")
    y = caption(svg, X, 58, "Δ's gain Σ|J⁻ᵀe_Δ| of form S's held system (kfreeze 3)",
                "Arm M holds the chain's values; the full solves are taken as the same held system. A fold at the wall would send the gain to infinity there. The axis is zoomed on the values.")
    h = 230
    xlim = (262.8, 267.2)
    panels = (("Δ's gain (10⁹, lower is better)", 1e9, (1.10, 1.22), 1, True, lambda v: f"{v:.2f}"),
              ("σ_Δ, the weakest singular value that carries Δ (10⁻⁶)", 1e-6, (0.6, 1.4), 2, False, lambda v: f"{v:.1f}"))
    for k, (ylabel, unit, ylim, col, rev, fmt) in enumerate(panels):
        if k:
            y = caption(svg, X, y + h + 54, "σ_Δ of form S's held system (kfreeze 3)",
                        "A fold at the wall would send σ_Δ to zero there, as √(D* − D).")
        xmap, ymap = axes(svg, X, y, W, h, xlim, ylim, "dimension D", ylabel, xfmt=lambda v: f"{v:g}", yfmt=fmt)
        better_hint(svg, X, y, W, h, "right", reverse=rev, label="better conditioned")
        wall_line(svg, xmap, y, h, "the chain's wall, D* 265.0768–265.0787", at=0.9)
        for pts, color, shape, name in ((arm, SERIES[0], "circle", "arm M"), (full, SERIES[1], "square", "full solve")):
            vals = [(p[0], p[col] / unit) for p in pts]
            line = " ".join(f"{xmap(d):.1f},{ymap(v):.1f}" for d, v in vals)
            svg.add(f'<polyline points="{line}" fill="none" stroke="{color}" stroke-width="1.5" opacity="0.6"/>')
            for (d, v), p in zip(vals, pts):
                marker(svg, shape, xmap(d), ymap(v), color, f"{name}, D = {d:.4f}: {ylabel.split(',')[0]} {p[col]:.4e}")
        d, g, s = full[1]
        v = (g if col == 1 else s) / unit
        callout(svg, xmap(d), ymap(v), f"full solve at 265.08: {v:.3f}", dx=36, dy=-30 if rev else 30)
    height = footnote(svg, [f"arm M: I1087-mm5/control_M/control_M.csv, full solves: I1087-mm5/D*/sv/sv_kf3.csv (raw {rc})",
                            f"hp/i1087/plot_control.py at choptuik-large-d {sc}"], MACHINE, [], y + h + 46, repo_url=REPO)
    return svg.finish(height)


def main(argv):
    raw, out = argv[0], argv[1]
    rc = argv[argv.index("--raw-commit") + 1] if "--raw-commit" in argv else ""
    sc = script_commit()
    os.makedirs(out, exist_ok=True)
    for name, fn in (("i1087_offsets.svg", offsets), ("i1087_conditioning.svg", conditioning)):
        open(os.path.join(out, name), "w").write(fn(raw, rc, sc))
        print("wrote", os.path.join(out, name))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
