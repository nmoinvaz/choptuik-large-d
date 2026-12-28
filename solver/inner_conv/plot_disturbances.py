#!/usr/bin/env python3
"""
How fast a small disturbance of an echoing solution grows or dies out, by its kind and its number of lobes l (#1335,
proof/A_all_modes_tensor.md, A_all_modes_vector.md, A_all_modes_scalar.md).

    python3 solver/inner_conv/plot_disturbances.py [--out=FILE]    data/disturbances.svg and the rates as a table

A disturbance goes like exp(rate tau), so over one echo it changes by the factor exp(rate Delta). Spherical: the growing
mode, 1/gamma (hp/data/gamma_all.csv), and mode_field.csv. The others: the slowest of both parity classes in
mode_scalar.csv, mode_vector.csv and mode_tensor.csv, from the largest size where the change under M - 4 is below 1e-3.
Drawn with a hole: the scalar type below D = 70, from mode_scalar_grid.csv, each rate by one program.
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{HERE}/../../hp")
import data_graphs as G

KINDS = [("scalar", "waves of the field", G.SERIES[1]), ("vector", "rotation", G.SERIES[0]), ("tensor", "gravitational waves", G.SERIES[6])]
BALL = G.SERIES[7]
INF = "inf"


def rates(kind):
    best = {}
    for r in csv.DictReader(open(f"{HERE}/data/mode_{kind}.csv")):
        if r.get("sign", "any") != "any" or r.get("rank", "1") != "1" or float(r["change_M"] or 1) > 1e-3:
            continue
        k = r["solution"], r["D"], int(r["l"]), r["class"]
        size = int(r["J"]), int(r["M"]), -float(r["change_M"])
        if k not in best or size > best[k][0]:
            best[k] = size, float(r["lambda_re"])
    out = {}
    for (s, D, l, _), (_, v) in best.items():
        out[s, D, l] = max(v, out.get((s, D, l), -1e9))
    return out


def low():
    out = {}
    for r in csv.DictReader(open(f"{HERE}/data/mode_scalar_grid.csv")):
        if r["l"] == "2" and r["stable"] == "yes":
            out[float(r["D"])] = max(out.get(float(r["D"]), -1e9), float(r["lambda_re"]))
    return sorted(out.items())


def gamma():
    best = {}
    for r in csv.DictReader(open(f"{HERE}/../../hp/data/gamma_all.csv")):
        D, e = float(r["D"]), float(r["err"] or 1e-4)
        if D >= 4 and e <= 1e-4 and (D not in best or e < best[D][0]):
            best[D] = e, 1 / float(r["gamma"])
    out = sorted((D, v) for D, (_, v) in best.items())
    assert all(b <= a + 2e-3 for (_, a), (_, b) in zip(out, out[1:])), "1/gamma must fall with D"
    return out


def period(solution, D):
    rows = [(abs(math.log(float(r["D"]) / D)), float(r["Delta"])) for r in csv.DictReader(open(f"{HERE}/../../hp/data/solutions_all_D.csv")) if r["solution"] == solution and r["best"] == "1" and r["D"] != INF]
    gap, value = min(rows)
    assert gap < 0.03, (solution, D, gap)
    return value


def path(svg, pts, color, width=2.4, dash=""):
    more = f' stroke-dasharray="{dash}"' if dash else ""
    svg.add(f'<path d="M{" L".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{more}/>')


def dot(svg, x, y, color, tip, hole=False):
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{G.SURFACE if hole else color}" stroke="{color if hole else G.SURFACE}" stroke-width="2"><title>{G.esc(tip)}</title></circle>')


def tint(svg, x0, x1, ym, yr):
    svg.add(f'<rect x="{x0:.1f}" y="{ym(yr[1]):.1f}" width="{x1 - x0:.1f}" height="{ym(0) - ym(yr[1]):.1f}" fill="{BALL}" opacity="0.08"/>')
    svg.add(f'<rect x="{x0:.1f}" y="{ym(0):.1f}" width="{x1 - x0:.1f}" height="{ym(yr[0]) - ym(0):.1f}" fill="{G.SERIES[2]}" opacity="0.08"/>')
    svg.line(x0, ym(0), x1, ym(0), G.INK, 1.4)


def title(svg, y, head, *subs):
    svg.text(16, y, head, size=16, fill=G.INK, weight="bold")
    for i, t in enumerate(subs):
        svg.text(16, y + 20 + 17 * i, t, size=13)
    return y + 20 + 17 * len(subs)


def per_echo(rate, delta):
    f = math.exp(rate * delta)
    return f"grows {f:.0f}-fold each echo" if f > 2 else f"{100 * f:.0f}% left after each echo"


def by_dimension(svg, y, R, more):
    x0, w, inf, h, yr = 70, 640, 752, 400, (-2.6, 3)
    xm, ym = G.axes(svg, x0, y, w, h, (4, 10000, "log"), yr, "dimension of spacetime D", "rate of growth (above 0) or decay (below 0)", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:g}")
    svg.line(inf, y, inf, y + h, G.INK_SOFT)
    svg.text(inf, y + h + 15, "∞", size=13, fill=G.INK, anchor="middle")
    tint(svg, x0, inf, ym, yr)
    ball = gamma()
    path(svg, [(xm(D), ym(v)) for D, v in ball if D <= 10000], BALL)
    path(svg, [(xm(max(D for D, _ in ball if D <= 10000)), ym(2)), (inf, ym(2))], BALL, 1.4, "4 4")
    dot(svg, inf, ym(2), BALL, "spherical, D = infinity: 2")
    limit = {"scalar": 0, "vector": -1, "tensor": -2}
    for kind, _, color in KINDS:
        p = sorted((float(D), v) for (s, D, l), v in R[kind].items() if s == "first" and l == 2 and D != INF)
        path(svg, [(xm(D), ym(v)) for D, v in p], color)
        path(svg, [(xm(p[-1][0]), ym(p[-1][1])), (inf, ym(limit[kind]))], color, 1.4, "4 4")
        for D, v in p:
            dot(svg, xm(D), ym(v), color, f"{kind} type, l = 2, D = {D:g}: {v:.4f}")
        dot(svg, inf, ym(limit[kind]), color, f"{kind} type, l = 2, D = infinity: {limit[kind]}")
    for D, v in more:
        dot(svg, xm(D), ym(v), KINDS[0][2], f"scalar type, l = 2, D = {D:g}: {v:.4f}, one program", True)
    at = lambda kind, D: R[kind]["first", str(D), 2]
    d200 = period("1", 200)
    lam = min(ball, key=lambda p: abs(p[0] - 200))[1]
    for v, name, text, color in (
        (lam, "spherical", per_echo(lam, d200) + "; tuning removes this one", BALL),
        (0, "waves of the field", per_echo(at("scalar", 200), d200) + " at D = 200", KINDS[0][2]),
        (at("vector", 200), "rotation", per_echo(at("vector", 200), d200), KINDS[1][2]),
        (at("tensor", 200), "gravitational waves", per_echo(at("tensor", 200), d200), KINDS[2][2]),
    ):
        Y = ym(v) - 12
        svg.add(f'<circle cx="{xm(75):.1f}" cy="{Y - 4:.1f}" r="4.5" fill="{color}"/>')
        svg.add(f'<text x="{xm(75) + 10:.1f}" y="{Y:.1f}" font-size="13" fill="{G.INK}"><tspan font-weight="bold">{name}</tspan>: {G.esc(text)}</text>')
    for v in (-1.06, -2.06):
        svg.text(xm(4.3), ym(v), "below D = 200: being computed", size=12)
    svg.text(xm(4.3), ym(2.75), "grows", size=14, fill=G.INK, weight="bold")
    svg.text(xm(4.3), ym(-2.45), "dies out", size=14, fill=G.INK, weight="bold")
    return y + h


def by_lobes(svg, y, R):
    F = [r for r in csv.DictReader(open(f"{HERE}/data/mode_field.csv")) if r["role"] == "spherical"]
    h, w, yr = 340, 330, (-6.4, 3)
    for i, (sol, name, number) in enumerate((("first", "Solution 1", "1"), ("second", "Solution 2", "2"))):
        x0 = 70 + i * 420
        svg.text(x0, y, name, size=14, fill=G.INK, weight="bold")
        xm, ym = G.axes(svg, x0, y + 12, w, h, (-0.4, 6.6), yr, "number of lobes l (0 = spherical)", "rate", xfmt=lambda v: f"{v:g}" if v == int(v) and v >= 0 else "", yfmt=lambda v: f"{v:g}")
        tint(svg, x0, x0 + w, ym, yr)
        for v in sorted({round(float(r["rate_re"]), 4) for r in F if r["solution"] == number and float(r["rate_re"]) > 1.5}):
            dot(svg, xm(0), ym(v), BALL, f"spherical, D = infinity: {v}")
        for kind, _, color in KINDS:
            best = {}
            for (s, D, l), v in R[kind].items():
                if s == sol and l <= 6 and (D == INF or float(D) >= 10000) and (l not in best or D == "10000"):
                    best[l] = D, v
            p = sorted((l, D, v) for l, (D, v) in best.items())
            path(svg, [(xm(l), ym(v)) for l, _, v in p], color, 1.8)
            for l, D, v in p:
                dot(svg, xm(l), ym(v), color, f"{kind} type, l = {l}, D = {D}: {v:.4f}")
            print(name, kind, "; ".join(f"l {l}: {v:+.4f} (D {D})" for l, D, v in p))
        if sol == "second":
            v = R["scalar"][sol, "10000", 2]
            G.callout(svg, xm(2), ym(v), f"grows: rate +{v:.2f}", 26, -40)
    return y + 12 + h


def main(argv):
    out = next((a[6:] for a in argv if a.startswith("--out=")), f"{HERE}/data/disturbances.svg")
    more = low()
    R = {kind: rates(kind) for kind, _, _ in KINDS}
    svg = G.Svg(860)
    y = title(svg, 30, "Does a small disturbance of solution 1 grow or die out?", "The slowest disturbance of each kind, by dimension. The three that are not spherical have two lobes (l = 2), the slowest shape.", "Marks with a hole come from one program, so far without a second one to check them.")
    y = by_dimension(svg, y + 14, R, more)
    y = title(svg, y + 74, "Every extra lobe makes it die out faster", "The same rates at large D (10,000 or infinite) by number of lobes. In solution 1 only the spherical disturbance grows.", "In solution 2 one kind that is not spherical grows as well.")
    G.legend(svg, 844, y + 18, [("spherical", BALL)] + [(n, c) for _, n, c in KINDS])
    y = by_lobes(svg, y + 48, R)
    h = G.footnote(svg, ["solver/inner_conv/data/mode_scalar.csv, mode_scalar_grid.csv, mode_vector.csv, mode_tensor.csv, mode_field.csv; hp/data/gamma_all.csv"], None, ["numerical results, not proofs; waves of the field also move the metric (scalar type)"], y + 48, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(h))
    print("| D | " + " | ".join(n for _, n, _ in KINDS) + " |\n|---|---|---|---|")
    for D in ("70", "100", "150", "200", "500", "1114", "2002", "10000"):
        print(f"| {D} | " + " | ".join(f"{R[k]['first', D, 2]:.4f}" if ("first", D, 2) in R[k] else "" for k, _, _ in KINDS) + " |")
    print("height", h)


if __name__ == "__main__":
    main(sys.argv[1:])
