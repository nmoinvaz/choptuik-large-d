#!/usr/bin/env python3
"""
The step in the echo period from one echoing solution to the next (#1326, notes/EVEN_SPACING.md): the waves of four
neighbors at D = 8.5, and the ten steps over all dimensions.

    python3 hp/plot_spacing.py                    hp/data/solution_spacing.svg and the steps as a table
    python3 hp/plot_spacing.py check [--mutate]   each period this script interpolates against the solved points left out
                                                  one at a time from D = 3.0005 up; exit 1 past 1e-2, less than a pixel (--mutate moves one point by 1%)

Waves: solver/cauchy/data/cone_data.csv, the field's slope on the past light cone at M points of half an echo, the other
half being its negative. Periods: the polynomials of delta_nodes.py from a solution's lowest node up, below it the cubic
in -ln(1 - 1/(D - 2)) through two solved points on either side. Solution 6 has five such points from D 4 to 7, too few
for the cubic, so there it also takes the coarser-grid walk of solver/newmath/flow_period_walk6.csv.
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import data_graphs as G
import delta_nodes as dn

OUT = f"{HERE}/data/solution_spacing.svg"
CONE = f"{HERE}/../solver/cauchy/data/cone_data.csv"
WALK = f"{HERE}/../solver/newmath/flow_period_walk6.csv"
LAST = 11
STATIC = math.sqrt(0.5)


def u_of(D):
    return -math.log1p(-dn.x_of(D))


def solved():
    out = {}
    for r in csv.DictReader(open(f"{HERE}/data/solutions_all_D.csv")):
        if r["best"] == "1" and r["grade"] == "solved":
            out.setdefault(int(r["solution"]), {})[u_of(r["D"])] = float(r["Delta"])
    for r in csv.DictReader(open(WALK)):
        out[int(r["solution"])].setdefault(u_of(r["D"]), float(r["period"]))
    thin = {}
    for s, pts in out.items():
        for x, v in sorted(pts.items()):
            if s not in thin or x > thin[s][-1][0] * 1.015 + 1e-7:
                thin.setdefault(s, []).append((x, v))
        end = max(pts)
        if thin[s][-1][0] != end:
            thin[s][-1] = (end, pts[end])
    return thin


def cubic(pts, x):
    k = next((i for i, p in enumerate(pts) if p[0] >= x), len(pts) - 1)
    four = pts[max(0, min(k - 2, len(pts) - 4)) :][:4]
    return sum(f * math.prod((x - v) / (u - v) for v, _ in four if v != u) for u, f in four)


def period_of(pts, nodes, s, D):
    x = u_of(D)
    if x > pts[s][-1][0] + 1e-12:
        return None
    if D == "inf":
        return pts[s][0][1]
    low = nodes.get(str(s))
    if low and dn.x_of(D) <= max(dn.x_of(r["D"]) for r in low["node"]) + 1e-12:
        return dn.period(low["node"], D)
    return cubic(pts[s], x)


def check(mutate):
    pts, worst = solved(), (0, None)
    if mutate:
        x, v = pts[4][-12]
        pts[4][-12] = (x, v * 1.01)
    for s, p in pts.items():
        for i in range(2, len(p) - 2):
            if p[i][0] > u_of(3.0005):
                continue
            miss = abs(cubic(p[:i] + p[i + 1 :], p[i][0]) - p[i][1])
            worst = max(worst, (miss, (s, round(2 - 1 / math.expm1(-p[i][0]), 4))))
    ok = worst[0] < 1e-2
    print("ok  " if ok else "FAIL", f"largest miss {worst[0]:.1e} at solution and D {worst[1]}, bound 1e-2")
    return 0 if ok else 1


def path(svg, pts, color, width=2, dash=""):
    svg.add(f'<path d="M{" L".join(f"{a:.1f},{b:.1f}" for a, b in pts)}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"{dash and f" stroke-dasharray={chr(34)}{dash}{chr(34)}"}/>')


def title(svg, y, head, *subs):
    svg.text(16, y, head, size=16, fill=G.INK, weight="bold")
    for i, t in enumerate(subs):
        svg.text(16, y + 20 + 17 * i, t, size=13)
    return y + 20 + 17 * len(subs)


def waves(svg, y, D="8.5"):
    rows = {}
    for r in csv.DictReader(open(CONE)):
        if r["D"] == D:
            rows.setdefault(int(r["solution"]), []).append((float(r["Delta"]), float(r["m"])))
    x0, w, h, gap = 118, 700, 76, 16
    top = 8.0
    ends = []
    for i, s in enumerate(sorted(rows)):
        delta, half = rows[s][0][0], [m for _, m in rows[s]]
        n = 2 * len(half)
        m = half + [-v for v in half]
        k = next(j for j in range(n) if m[j] < 0 <= m[(j + 1) % n])
        lag = m[k] / (m[k] - m[(k + 1) % n])
        pts = [(0, 0)] + [((j - lag) * delta / n, m[(k + j) % n]) for j in range(1, n + 1)] + [(delta, 0)]
        Y = y + i * (h + gap)
        xm = lambda t: x0 + w * t / top
        ym = lambda v: Y + h / 2 - v / 0.8 * h / 2
        color = G.SERIES[s - 1]
        for q in (STATIC, -STATIC):
            path(svg, [(x0, ym(q)), (x0 + w, ym(q))], G.INK_SOFT, 1, "2 4")
        svg.line(x0, ym(0), x0 + w, ym(0), G.GRID)
        path(svg, [(xm(a), ym(b)) for a, b in pts], color, 2.5)
        svg.text(x0 - 12, ym(0) - 2, f"solution {s}", size=13, fill=G.INK, anchor="end", weight="bold")
        svg.text(x0 - 12, ym(0) + 14, f"Δ = {delta:.3f}", size=12, anchor="end")
        svg.line(xm(delta), Y, xm(delta), Y + h, color, 2)
        if ends:
            path(svg, [(xm(ends[-1][1]), Y - gap), (xm(ends[-1][1]), Y + h)], G.INK_SOFT, 1, "3 3")
            svg.text((xm(ends[-1][1]) + xm(delta)) / 2, Y + h + 11, f"+{delta - ends[-1][1]:.4f}", size=12, fill=G.INK, anchor="middle", weight="bold")
        ends.append((s, delta))
    svg.text(x0 + w, y + 0.5 * h - STATIC / 0.8 * h / 2 - 5, "static solution, wave = ±0.707", size=12, anchor="end")
    Y = y + len(rows) * (h + gap)
    svg.line(x0, Y, x0 + w, Y, G.INK_SOFT)
    for t in range(9):
        svg.text(x0 + w * t / top, Y + 16, str(t), size=11, anchor="middle", tabular=True)
    svg.text(x0 + w / 2, Y + 35, "time within one echo (logarithmic time τ)", size=12, fill=G.INK, anchor="middle")
    return Y + 35, ends


def steps(svg, y, h, xr, yr, D, V, labels, xname="dimension of spacetime D"):
    x0, w, inf = 74, 640, 754
    xm, ym = G.axes(svg, x0, y, w, h, (*xr, "log"), yr, xname, "step in the echo period Δ", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:g}")
    svg.line(inf, y, inf, y + h, G.INK_SOFT)
    svg.text(inf, y + h + 15, "∞", size=13, fill=G.INK, anchor="middle")
    svg.line(x0, ym(0), inf, ym(0), G.INK, 1.2)
    fit = [(d, 15.3 / (d - 2) ** 1.5) for d in D if d != "inf" and xr[0] <= d <= xr[1]]
    for k in range(LAST - 1, 0, -1):
        run = [(xm(d), ym(v[k - 1])) for d, v in zip(D, V) if d != "inf" and xr[0] <= d <= xr[1] and v[k - 1] is not None and yr[0] <= v[k - 1] <= yr[1]]
        path(svg, run, G.SERIES[k - 1], 2.2)
        end = ym(V[-1][k - 1])
        path(svg, [run[-1], (inf, end)], G.SERIES[k - 1], 1.4, "4 4")
        svg.add(f'<circle cx="{inf}" cy="{end:.1f}" r="3.5" fill="{G.SERIES[k - 1]}"/>')
    path(svg, [(xm(d), ym(v)) for d, v in fit if yr[0] <= v <= yr[1]], G.INK, 1.6, "7 5")
    if labels:
        at = [[ym(V[-1][k - 1]), k] for k in range(1, LAST)]
        at.sort()
        for a, b in zip(at, at[1:]):
            b[0] = max(b[0], a[0] + 14)
        for Y, k in at:
            svg.line(inf + 5, ym(V[-1][k - 1]), inf + 16, Y, G.SERIES[k - 1])
            svg.text(inf + 20, Y + 4, f"{k} to {k + 1}", size=12, fill=G.INK)
    return xm, ym


def draw():
    pts, nodes = solved(), dn.rows()
    grid = [2 + math.exp(math.log(1.0005) + i * (math.log(9998 / 1.0005)) / 420) for i in range(421)] + ["inf"]
    V = []
    for d in grid:
        p = [period_of(pts, nodes, s, d) for s in range(1, LAST + 1)]
        V.append([None if a is None or b is None else b - a for a, b in zip(p, p[1:])])
    turn = []
    for k in range(LAST - 1):
        turn += [a + (b - a) * u[k] / (u[k] - v[k]) for a, b, u, v in zip(grid, grid[1:], V, V[1:]) if b != "inf" and u[k] is not None and u[k] > 0 >= v[k]]
    assert len(turn) == LAST - 1
    svg = G.Svg(860)
    y = title(svg, 30, "Each solution stays longer on the same plateau", "The wave on the past light cone over one echo, for four neighboring solutions in D = 8.5. The dotted level is a known static solution.", "Every next solution waits there a little longer, and the echo grows by the same amount each time.")
    y, ends = waves(svg, y + 14)
    y = title(svg, y + 46, "The step between neighbors, in every dimension", "Each line is one pair of neighbors, 1 to 2 up to 10 to 11. Up to D of about 20 the lines nearly lie on one another: the spacing is even.", "The dashed line is 15.3 / (D − 2)^1.5. It was fitted, and nothing we tried explains it. The shaded part is drawn again below.")
    xm, ym = steps(svg, y + 14, 290, (3, 10000), (-1, 7), grid, V, False)
    svg.add(f'<rect x="{xm(20):.1f}" y="{ym(0.24):.1f}" width="{754 - xm(20):.1f}" height="{ym(-0.17) - ym(0.24):.1f}" fill="{G.SERIES[3]}" opacity="0.22"/>')
    y = title(svg, y + 14 + 290 + 74, "Enlarged: D = 20 and up", f"Above zero the next solution has the longer echo, below zero the shorter one. The order turns over between D = {turn[0]:.0f} and {turn[-1]:.0f},", "and at infinite D the steps shrink from one pair to the next.")
    xm, ym = steps(svg, y + 14, 380, (20, 10000), (-0.16, 0.22), grid, V, True)
    svg.text(xm(7000), ym(0) - 8, "next echo longer", size=12, fill=G.INK, anchor="end")
    svg.text(xm(7000), ym(0) + 18, "next echo shorter", size=12, fill=G.INK, anchor="end")
    h = G.footnote(svg, ["hp/data/solutions_all_D.csv, all_D_nodes.csv; solver/cauchy/data/cone_data.csv; solver/newmath/flow_period_walk6.csv"], None, ["numerical results; each line starts at the lowest dimension where both solutions are solved"], y + 14 + 380 + 48, "https://github.com/nmoinvaz/choptuik-large-d")
    open(OUT, "w").write(svg.finish(h))
    print("| D | " + " | ".join(f"{k} to {k + 1}" for k in range(1, LAST)) + " | fit |")
    print("|---" * (LAST + 1) + "|")
    for d in (4, 5.5, 7, 8.5, 10, 13, 20, 31, 56, 100, 1000, "inf"):
        p = [period_of(pts, nodes, s, d) for s in range(1, LAST + 1)]
        print(f"| {d} | " + " | ".join("" if a is None or b is None else f"{b - a:+.4f}" for a, b in zip(p, p[1:])) + f" | {0 if d == 'inf' else 15.3 / (d - 2) ** 1.5:.4f} |")
    print("; ".join(f"{k + 1} to {k + 2} turns over at D {z:.1f}" for k, z in enumerate(turn)))
    print("D 8.5:", ", ".join(f"{s}: {d:.6f}" for s, d in ends))


if __name__ == "__main__":
    sys.exit(check("--mutate" in sys.argv) if "check" in sys.argv else draw())
