#!/usr/bin/env python3
"""plot_why_two.py [--check [--mutate=move]]: solver/newmath/why_two_lobes.svg, the rate of the out-of-round shapes of
solution 1 against a real number of lobes (why_two_lobes.csv, why_two_branches.csv, why_two_ends.csv), and
why_two_split.svg, d(Re lambda)/dD at D 3.97 by part (why_two_split.csv).  With --check the files on disk are compared;
--mutate=move first moves one table value, so the check must fail."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

DS = (3.85, 3.96, 4.0, 5.0)
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
AXIS_BAR = 2e-3                                       # |Im lambda| this near omega is on the half-period axis
SOUND_L = 6                                           # past this the tracks are not converged (why_two_accuracy.csv)


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def polyline(svg, X, Y, pts, color, width=1.8, dash=None, limits=None):
    if limits:
        pts = [(a, b) for a, b in pts if limits[0] <= a <= limits[1] and limits[2] <= b <= limits[3]]
    if len(pts) < 2:
        return
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{extra} points="'
            + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in pts) + '"/>')


def lobes_figure(move):
    lobes, branches, ends = read("why_two_lobes.csv"), read("why_two_branches.csv"), read("why_two_ends.csv")
    if move:
        lobes[0]["re"] = str(float(lobes[0]["re"]) + 0.3)
    five = read("why_two_five.csv")
    omega = {}
    for r in branches:                                 # the first row of each D is on the half-period axis
        omega.setdefault(float(r["D"]), float(r["im"]))
    color = {D: G.SERIES[i] for i, D in enumerate(DS)}
    track = {D: [] for D in DS}
    for r in lobes:
        D, l = float(r["D"]), float(r["l"])
        on_axis = l < 2 and abs(float(r["im_folded"]) - omega.get(D, -9)) < AXIS_BAR
        if D in track and not on_axis:
            track[D].append((l, float(r["re"]), abs(float(r["im"])) / omega[D]))
    real, swing = {}, {D: [] for D in DS}
    for D in DS:
        for w in ("lower", "upper"):
            rr = [r for r in branches if float(r["D"]) == D and r["way"] == w]
            real[(D, w)] = sorted((float(r["l"]), float(r["re"])) for r in rr
                                  if abs(float(r["im"]) - omega[D]) < AXIS_BAR)
        # at D 5 the two real rates rejoin and leave the axis: one swinging pair again
        swing[D] = sorted((float(r["l"]), float(r["re"]), float(r["im"]) / omega[D]) for r in branches
                          if float(r["D"]) == D and r["way"] == "lower" and float(r["im"]) - omega[D] > AXIS_BAR)
    zero_axis = {k: sorted((float(r["l"]), float(r["re"])) for r in five if r["kind"] == f"from_one_{k}")
                 for k in (0, 1)}

    window_rows = {D: sorted((float(r["l"]), float(r["real_low"]), float(r["real_high"])) for r in read("why_two_window.csv")
                             if float(r["D"]) == D and r["real_low"]) for D in DS}
    svg = G.Svg(1100, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The two-lobed shape of solution 1 followed through real numbers of lobes l",
                  "Each color is one spacetime dimension D. Solid: the swinging pair. Dashed: the two real rates it splits "
                  "into, Im λ = ω (long) or 0 (short). Above zero a shape grows.")
    top, height = y + 40, 340

    def key(x0, y0):
        for i, D in enumerate(DS):
            svg.line(x0, y0 + 16 * i, x0 + 22, y0 + 16 * i, color[D], 2.5)
            svg.text(x0 + 28, y0 + 4 + 16 * i, f"D = {D:g}", size=11, fill=G.INK)

    lo = min(v for D in DS for _, v, _ in track[D])
    lo = -0.5 * int(-lo / 0.5 + 1)
    svg.text(70, top - 14, "Growth rate, l from 1 to 8", size=13, fill=G.INK)
    X, Y = G.axes(svg, 70, top, 420, height, (1, 8), (lo, 1), "number of lobes l", "growth rate Re λ",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(70, Y(0), 490, Y(0), G.INK_SOFT, 1.2)
    for D in DS:
        polyline(svg, X, Y, [(l, v) for l, v, _ in sorted(track[D]) if l <= SOUND_L], color[D])
        polyline(svg, X, Y, [(l, v) for l, v, _ in sorted(track[D]) if l >= SOUND_L], color[D], width=1, dash="1 4")
    svg.line(X(SOUND_L), top, X(SOUND_L), top + height, G.GRID, 2)
    svg.text(X(SOUND_L) + 6, top + height - 8, f"past l = {SOUND_L}: not converged", size=11)
    key(400, top + 14)

    left = 590
    svg.text(left, top - 14, "Growth rate near l = 1", size=13, fill=G.INK)
    X, Y = G.axes(svg, left, top, 470, height, (0.95, 2.4), (-0.6, 1.2), "number of lobes l", "growth rate Re λ",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(left, Y(0), left + 470, Y(0), G.INK_SOFT, 1.2)
    window = (0.95, 2.4, -0.6, 1.2)
    for D in DS:
        polyline(svg, X, Y, [(l, v) for l, v, _ in sorted(track[D])], color[D], limits=window)
        for w in ("lower", "upper"):
            polyline(svg, X, Y, real[(D, w)], color[D], dash="5 3", limits=window)
        polyline(svg, X, Y, [(l, v) for l, v, _ in swing[D]], color[D], limits=window)
        for side in (1, 2):                            # the short stretch with two real rates, Im = 0
            polyline(svg, X, Y, [(w[0], w[side]) for w in window_rows[D]], color[D], dash="2 2", limits=window)
        for r in ends:
            if float(r["D"]) == D and r["branch"].startswith("two") and float(r["g"]) == 0:
                v = float(r["re"])
                if -0.6 <= v <= 1.2:
                    svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(v):.1f}" r="5" fill="none" stroke="{color[D]}" '
                            f'stroke-width="2"><title>D {D:g}, l = 1: {v:+.6f}</title></circle>')
    for k in (0, 1):                                  # D 5: two rates on the real axis, up from l = 1
        polyline(svg, X, Y, zero_axis[k], color[5.0], dash="2 2", limits=window)
        v = zero_axis[k][0][1]
        svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(v):.1f}" r="5" fill="none" stroke="{color[5.0]}" stroke-width="2">'
                f'<title>D 5, l = 1: {v:+.6f}</title></circle>')
    G.marker(svg, "diamond", X(1), Y(1), G.INK, "l = 1, g = 1: the shift of the center, rate +1 at every D")
    svg.text(X(1) + 12, Y(1) + 4, "shift of the center, g = 1: +1 at every D (at D = 5 the upper yellow circle is this at g = 0)", size=11, fill=G.INK)
    svg.line(X(2), top, X(2), top + height, G.GRID, 2)
    svg.text(X(2) + 4, top + height - 8, "two lobes", size=11)
    svg.text(X(1) + 8, top + height - 8, "circles: rates at l = 1", size=11)

    top2, height2 = top + height + 92, 300
    svg.text(70, top2 - 14, "Frequency near l = 1: |Im λ| / ω, ω = 2π/Δ. At a whole number the pair is on the real axis",
             size=13, fill=G.INK)
    X, Y = G.axes(svg, 70, top2, 990, height2, (0.95, 2.4), (-0.1, 2.2), "number of lobes l", "frequency |Im λ| / ω",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for v in (0, 1, 2):
        svg.line(70, Y(v), 1060, Y(v), G.INK_SOFT, 1)
    window = (0.95, 2.4, -0.1, 2.2)
    for D in DS:
        axis = [(w[0], 0.0) for w in window_rows[D]]
        polyline(svg, X, Y, sorted([(l, v) for l, _, v in track[D]] + axis), color[D], limits=window)
        polyline(svg, X, Y, axis, color[D], width=4, limits=window)
        polyline(svg, X, Y, [(l, v) for l, _, v in swing[D]], color[D], limits=window)
        ls = [l for w in ("lower", "upper") for l, _ in real[(D, w)]]
        if ls:
            polyline(svg, X, Y, [(min(ls), 1), (max(ls), 1)], color[D], width=3, dash="5 3", limits=window)
    for k in (0, 1):                                  # |Im| / omega = 2 is the axis Im = 0, up to 2 i omega
        polyline(svg, X, Y, [(l, 2) for l, _ in zero_axis[k]], color[5.0], width=3, dash="2 2", limits=window)
    for i, D in enumerate(DS):
        svg.line(960, top2 + 14 + 16 * i, 982, top2 + 14 + 16 * i, color[D], 2.5)
        svg.text(988, top2 + 18 + 16 * i, f"D = {D:g}", size=11, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/why_two_lobes.csv, why_two_branches.csv, why_two_ends.csv, why_two_five.csv, "
                         "why_two_window.csv (why_two.py, J = 16)"],
                   None, ["numerical evidence"], top2 + height2 + 56, REPO)
    print("| D | l points | Re λ at l = 2 |\n|---|---|---|")
    for D in DS:
        at2 = [v for l, v, _ in track[D] if l == 2.0]
        print(f"| {D:g} | {len(track[D])} | {at2[0]:+.6f} |" if at2 else f"| {D:g} | {len(track[D])} | |")
    return svg.finish(h)


PARTS = (("angular", "angular term l(l+n−1)"), ("fiber", "damping and other explicit n"),
         ("coupling", "coupling field–metric, √(2n)"), ("background", "the background itself"),
         ("sum_of_parts", "sum of the four parts"), ("solved_slope", "slope of the solved rates"))


def split_figure(move):
    rows = [r for r in read("why_two_split.csv") if (r["J"], r["M"], r["us"], float(r["delta"])) == ("16", "64", "0.15", 1e-4)
            and r["where"] == "both"]
    if move:
        rows[0]["dre_dD"] = str(float(rows[0]["dre_dD"]) + 0.3)
    table = {(float(r["l"]), r["part"]): float(r["dre_dD"]) for r in rows}
    ls = sorted({k[0] for k in table})
    svg = G.Svg(1100, surface="#ffffff")
    y = G.caption(svg, 16, 26, "What about D moves the growth rate at D = 3.97: d(Re λ)/dD by part (n = D − 2)",
                  "Blue: one of the four places where D enters. Orange: the sum of the four. Gray: the slope of rates "
                  "solved on neighboring D, which the sum must match.")
    top, height = y + 40, 6 * 40
    lim = max(abs(v) for v in table.values())
    step = G.nice_step(2 * lim, 6)
    hi = step * (int(lim / step) + 1)
    print("\n| part | " + " | ".join(f"l = {l:g}" for l in ls) + " |\n|---|" + "---|" * len(ls))
    for i, l in enumerate(ls):
        left = 270 + 430 * i
        svg.text(left, top - 14, f"{l:g} lobes", size=13, fill=G.INK)
        X, Y = G.axes(svg, left, top, 320, height, (-hi, hi), (0, 6), f"d(Re λ)/dD at l = {l:g} (per unit of D)",
                      "part", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
        svg.line(X(0), top, X(0), top + height, G.INK_SOFT, 1.2)
        for k, (name, label) in enumerate(PARTS):
            y0 = top + 40 * k + 9
            if i == 0:
                svg.text(left - 40, y0 + 15, label, size=11, fill=G.INK, anchor="end")
            v = table[(l, name)]
            col = G.SERIES[1] if name == "sum_of_parts" else "#7a7668" if name == "solved_slope" else G.SERIES[0]
            x0, x1 = sorted((X(0), X(v)))
            svg.add(f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{max(x1 - x0, 0.8):.1f}" height="22" fill="{col}">'
                    f'<title>{label}, l = {l:g}: {v:+.5f}</title></rect>')
            svg.text(x1 + 5 if v > 0 else x0 - 5, y0 + 15, f"{v:+.3f}", size=11, fill=G.INK,
                     anchor="start" if v > 0 else "end", tabular=True)
    for name, _ in PARTS:
        print(f"| {name} | " + " | ".join(f"{table[(l, name)]:+.5f}" for l in ls) + " |")
    h = G.footnote(svg, ["solver/newmath/why_two_split.csv (why_two.py split, J = 16, 64 harmonics of the background)"], None,
                   ["numerical evidence"], top + height + 56, REPO)
    return svg.finish(h)


def main():
    move = "--mutate=move" in sys.argv
    bad = 0
    for name, text in (("why_two_lobes.svg", lobes_figure(move)), ("why_two_split.svg", split_figure(move))):
        out = os.path.join(HERE, name)
        if "--check" in sys.argv:
            with open(out, encoding="utf-8") as f:
                same = f.read() == text
            print(name, "is current" if same else "DIFFERS")
            bad |= not same
        else:
            with open(out, "w", encoding="utf-8", newline="\n") as f:
                f.write(text)
    if bad:
        print("FAIL: a figure differs from its tables")
    return bad


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.exit(main())
