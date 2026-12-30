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
    omega = {float(r["D"]): float(r["im"]) for r in branches if r["way"] == "start"}
    color = {D: G.SERIES[i] for i, D in enumerate(DS)}
    track = {D: [] for D in DS}
    for r in lobes:
        D, l = float(r["D"]), float(r["l"])
        on_axis = l < 2 and abs(float(r["im_folded"]) - omega.get(D, -9)) < AXIS_BAR
        if D in track and not on_axis:
            track[D].append((l, float(r["re"]), float(r["im_folded"])))
    real = {(D, w): sorted((float(r["l"]), float(r["re"])) for r in branches if float(r["D"]) == D and r["way"] == w)
            for D in DS for w in ("lower", "upper")}

    svg = G.Svg(1100, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The two-lobed shape of solution 1 followed through real numbers of lobes l",
                  "Each color is one spacetime dimension D. Solid: the swinging pair. Dashed: the two real-type rates on "
                  "the half-period axis it splits into. Above zero a shape grows.")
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
        polyline(svg, X, Y, [(l, v) for l, v, _ in sorted(track[D])], color[D])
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
        for r in ends:
            if float(r["D"]) == D and r["branch"].startswith("two") and float(r["g"]) == 0:
                v = float(r["re"])
                if -0.6 <= v <= 1.2:
                    svg.add(f'<circle cx="{X(1):.1f}" cy="{Y(v):.1f}" r="5" fill="none" stroke="{color[D]}" '
                            f'stroke-width="2"><title>D {D:g}, l = 1: {v:+.6f}</title></circle>')
    G.marker(svg, "diamond", X(1), Y(1), G.INK, "l = 1, g = 1: the shift of the center, rate +1 at every D")
    svg.text(X(1) + 12, Y(1) + 4, "shift of the center: +1 at every D (other gauge condition)", size=11, fill=G.INK)
    svg.line(X(2), top, X(2), top + height, G.GRID, 2)
    svg.text(X(2) + 4, top + height - 8, "two lobes", size=11)
    svg.text(X(1) + 8, top + height - 8, "circles: rates at l = 1", size=11)

    top2 = top + height + 92
    svg.text(70, top2 - 14, "Frequency |Im λ|, folded into 0 to ω (ω = 2π/Δ, about 1.8 to 1.95): at 0 or ω the pair is "
             "on the real axis", size=13, fill=G.INK)
    X, Y = G.axes(svg, 70, top2, 990, 260, (1, 8), (0, 2), "number of lobes l", "frequency |Im λ|",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for D in DS:
        polyline(svg, X, Y, [(l, v) for l, _, v in sorted(track[D])], color[D], width=1.4)
        if D in omega:
            ls = [l for w in ("lower", "upper") for l, _ in real[(D, w)]]
            if ls:
                polyline(svg, X, Y, [(min(ls), omega[D]), (max(ls), omega[D])], color[D], width=3, dash="5 3")
    h = G.footnote(svg, ["solver/newmath/why_two_lobes.csv, why_two_branches.csv, why_two_ends.csv (why_two.py, J = 16)"],
                   None, ["numerical evidence"], top2 + 260 + 56, REPO)
    print("| D | l points | Re λ at l = 2 |\n|---|---|---|")
    for D in DS:
        at2 = [v for l, v, _ in track[D] if l == 2.0]
        print(f"| {D:g} | {len(track[D])} | {at2[0]:+.6f} |" if at2 else f"| {D:g} | {len(track[D])} | |")
    return svg.finish(h)


PARTS = (("angular", "angular term l(l+n−1)"), ("fiber", "damping and other explicit n"),
         ("coupling", "coupling field–metric, √(2n)"), ("background", "the background itself"),
         ("sum_of_parts", "sum of the four parts"), ("solved_slope", "slope of the solved rates"))


def split_figure(move):
    rows = [r for r in read("why_two_split.csv") if (r["J"], r["M"], r["us"]) == ("16", "64", "0.15")]
    if move:
        rows[0]["dre_dD"] = str(float(rows[0]["dre_dD"]) + 0.3)
    table = {(float(r["l"]), r["part"], r["where"]): float(r["dre_dD"]) for r in rows}
    ls = sorted({k[0] for k in table})
    svg = G.Svg(1100, surface="#ffffff")
    y = G.caption(svg, 16, 26, "What about D moves the growth rate at D = 3.97: d(Re λ)/dD by part (n = D − 2)",
                  "Blue: through the two starting series (center and light cone). Orange: through the equations between "
                  "them. Gray: both, the part's whole share.")
    top = y + 40
    print("\n| l | part | ends | between | both |\n|---|---|---|---|---|")
    for i, l in enumerate(ls):
        left = 230 + 545 * i
        values = [v for (a, _, _), v in table.items() if a == l]
        lim = max(abs(v) for v in values)
        step = G.nice_step(2 * lim, 6)
        hi = step * (int(lim / step) + 1)
        svg.text(left - 190, top - 14, f"{l:g} lobes", size=13, fill=G.INK)
        X, Y = G.axes(svg, left, top, 320, 6 * 52, (-hi, hi), (0, 6), f"d(Re λ)/dD at l = {l:g} (per unit of D)",
                      "part", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
        svg.line(X(0), top, X(0), top + 6 * 52, G.INK_SOFT, 1.2)
        for k, (name, label) in enumerate(PARTS):
            y0 = top + 52 * k + 6
            if i == 0:
                svg.text(left - 26, y0 + 22, label, size=11, fill=G.INK, anchor="end")
            wheres = ("ends", "interior", "both") if (l, name, "ends") in table else ("both",)
            h = 12 if len(wheres) == 3 else 22
            for j, where in enumerate(wheres):
                v = table[(l, name, where)]
                col = {"ends": G.SERIES[0], "interior": G.SERIES[1], "both": "#7a7668"}[where]
                x0, x1 = sorted((X(0), X(v)))
                yb = y0 + j * (h + 1) if len(wheres) == 3 else y0 + 10
                svg.add(f'<rect x="{x0:.1f}" y="{yb:.1f}" width="{max(x1 - x0, 0.8):.1f}" height="{h}" fill="{col}">'
                        f'<title>{label}, {where}: {v:+.5f}</title></rect>')
                if where == "both":
                    svg.text(X(hi) + 6, yb + h - 2, f"{v:+.3f}", size=11, fill=G.INK, tabular=True)
            get = lambda w: f"{table[(l, name, w)]:+.5f}" if (l, name, w) in table else ""
            print(f"| {l:g} | {name} | {get('ends')} | {get('interior')} | {get('both')} |")
    h = G.footnote(svg, ["solver/newmath/why_two_split.csv (why_two.py split, J = 16, 64 harmonics of the background)"], None,
                   ["numerical evidence", "the split between ends and interior depends on where the series stop"],
                   top + 6 * 52 + 56, REPO)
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
