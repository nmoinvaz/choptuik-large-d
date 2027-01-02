#!/usr/bin/env python3
"""plot_rest_kick.py: data/rest_kick.svg, what a small pulse does to the next reversal (#1326; notes/REST_KICK.md).

    plot_rest_kick.py [--data=data]                        (draws data/rest_kick.svg from rest_kick.py's tables)
    plot_rest_kick.py --check [--mutate=drop]              (exit 1 if the stored graph is not the tables' graph)
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
GROW = 2 * (math.sqrt(3) - 1)
RATE = {2: 2.877418, 3: 3.092527}
HI = {2: "160", 3: "320"}
COLOR = {"0.1": "#c0392b", "0.5": "#2471a3", "0.9": "#1e8449"}
NAME = {"0.1": "near the center (x0 = 0.1)", "0.5": "half way (x0 = 0.5)", "0.9": "just inside the cone (x0 = 0.9)"}
W, H, PW, PH, LEFT, TOP = 1120, 450, 290, 300, 70, 74


def read(data, name):
    with open(os.path.join(data, name), encoding="utf-8") as h:
        return list(csv.DictReader(h))


class Panel:
    def __init__(s, i, title, xlabel, x0, x1, y0, y1):
        s.left, s.x0, s.x1, s.y0, s.y1 = LEFT + i * (PW + 75), x0, x1, y0, y1
        s.out = [f'<text x="{s.left}" y="{TOP - 10}" font-size="12.5" font-weight="bold">{title}</text>',
                 f'<text x="{s.left + PW / 2}" y="{TOP + PH + 34}" font-size="12" text-anchor="middle">{xlabel}</text>',
                 f'<rect x="{s.left}" y="{TOP}" width="{PW}" height="{PH}" fill="none" stroke="#999"/>']
        for e in range(math.ceil(y0), math.floor(y1) + 1):
            y = s.py(e)
            s.out += [f'<line x1="{s.left}" x2="{s.left + PW}" y1="{y:.1f}" y2="{y:.1f}" stroke="#ddd"/>',
                      f'<text x="{s.left - 6}" y="{y + 4:.1f}" font-size="11" text-anchor="end">1e{e}</text>']

    def px(s, x):
        return s.left + (x - s.x0) / (s.x1 - s.x0) * PW

    def py(s, e):
        return TOP + PH - (e - s.y0) / (s.y1 - s.y0) * PH

    def xticks(s, values):
        for v in values:
            x = s.px(v)
            s.out += [f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{TOP + PH}" y2="{TOP + PH + 4}" stroke="#666"/>',
                      f'<text x="{x:.1f}" y="{TOP + PH + 17}" font-size="11" text-anchor="middle">{v:g}</text>']

    def line(s, points, color, dash="", dots=True):
        pts = [(s.px(x), s.py(min(max(math.log10(abs(y)), s.y0), s.y1)), y) for x, y in points if y != 0]
        s.out.append(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)}" fill="none" stroke="{color}" '
                     f'stroke-width="1.6" stroke-dasharray="{dash}"/>')
        if dots:
            for x, y, v in pts:
                fill = color if v > 0 else "white"
                s.out.append(f'<circle class="pt" cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{fill}" stroke="{color}"/>')


def draw(data):
    nums, prof = read(data, "rest_kick_numbers.csv"), read(data, "rest_kick_profile.csv")
    a = Panel(0, "Shift of the next reversal per unit pulse", "φ₀, place of the pulse in the rest", 0, 1, -3, 7)
    b = Panel(1, "Center pulse, growth taken out", "φ₀", 0, 1, -2, 5)
    c = Panel(2, "Change of g on the cone, per unit pulse", "τ = −ln r on the past light cone", 1.2, 4.3, -2, 4)
    for sol, dash in ((2, ""), (3, "5,3")):
        for x0 in COLOR:
            a.line([(float(r["phi0"]), float(r["dshift_damp"])) for r in nums if r["sol"] == str(sol) and r["x0"] == x0],
                   COLOR[x0], dash)
        mine = [r for r in nums if r["sol"] == str(sol) and r["x0"] == "0.1"]
        b.line([(float(r["phi0"]), float(r["over_rest_rate"])) for r in mine], "#7d3c98", dash)
        b.line([(float(r["phi0"]), float(r["over_mode_rate"])) for r in mine], "#d68910", dash)
    for x0 in COLOR:
        pts = [(float(r["tau"]), float(r["dg_damp"])) for r in prof if r["sol"] == "2" and r["x0"] == x0]
        c.line([p for p in pts[::4] if p[0] <= 4.3], COLOR[x0], dots=False)
    t0 = 1.358
    for rate, dash, label in ((GROW, "2,3", "slope 2(s−1) = 1.464"), (RATE[2], "7,3", "slope 2.877, fastest mode")):
        c.line([(t, 0.5 * math.exp(rate * (t - t0))) for t in (t0, 3.6)], "#555", dash, dots=False)
        y = TOP + 16 + 14 * (rate > 2)
        c.out += [f'<line x1="{c.left + 10}" x2="{c.left + 34}" y1="{y - 4}" y2="{y - 4}" stroke="#555" stroke-dasharray="{dash}"/>',
                  f'<text x="{c.left + 40}" y="{y}" font-size="11">{label}</text>']
    for p in (a, b):
        p.xticks((0, 0.2, 0.4, 0.6, 0.8, 1))
    c.xticks((1.5, 2.5, 3.5))
    a.out.append(f'<line x1="{a.px(0.3):.1f}" x2="{a.px(0.3):.1f}" y1="{TOP}" y2="{TOP + PH}" stroke="#888" stroke-dasharray="2,4"/>')
    for i, (color, label) in enumerate((("#7d3c98", "× e^(−1.464 (z2 − τ0))"), ("#d68910", "× e^(−λ (z2 − τ0)), λ the fastest mode"))):
        b.out += [f'<rect x="{b.left + 90}" y="{TOP + 8 + 15 * i}" width="10" height="10" fill="{color}"/>',
                  f'<text x="{b.left + 105}" y="{TOP + 17 + 15 * i}" font-size="11">{label}</text>']
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
           'font-family="Helvetica, Arial, sans-serif" fill="#222">', f'<rect width="{W}" height="{H}" fill="white"/>',
           f'<text x="{LEFT}" y="24" font-size="16" font-weight="bold">A small pulse moves the next reversal at D = 4, most '
           'from near the center and early</text>']
    for i, x0 in enumerate(COLOR):
        x = LEFT + 250 * i
        out += [f'<rect x="{x}" y="36" width="12" height="12" fill="{COLOR[x0]}"/>',
                f'<text x="{x + 17}" y="46" font-size="12">{NAME[x0]}</text>']
    out.append(f'<text x="{LEFT + 760}" y="46" font-size="12">full: solution 2, dashed: 3; open dot: negative</text>')
    return "\n".join(out + a.out + b.out + c.out + ["</svg>", ""])


def main(argv):
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    data = opt.get("data", os.path.join(HERE, "data"))
    path = os.path.join(data, "rest_kick.svg")
    svg = draw(data)
    if "--check" in argv:
        if opt.get("mutate") == "drop":
            i = svg.index('<circle class="pt"')
            svg = svg[:i] + svg[svg.index("\n", i) + 1:]
        with open(path, encoding="utf-8") as h:
            stored = h.read()
        same = stored == svg
        print(f"{'PASS' if same else 'FAIL'}: {stored.count('class=' + chr(34) + 'pt')} points stored, "
              f"{svg.count('class=' + chr(34) + 'pt')} in the tables' graph")
        return 0 if same else 1
    with open(path, "w", encoding="utf-8", newline="\n") as h:
        h.write(svg)
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
