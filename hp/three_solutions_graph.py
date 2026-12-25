#!/usr/bin/env python3
"""Delta against D, D 3 to 50, of the first three echoing solutions.

    python3 three_solutions_graph.py [OUT.svg] [--rt=solver/rt/data/rt_values.csv] [--mutate=swap]

First solution: data/delta_all.csv (every row of D <= 50) and the RT rows of solver/rt/data/rt_values.csv. Second: the RT rows and
data/second_solution_low.csv (D 36 and above); the repository has no value of it between D 8 and D 36. Third: data/third_solution_low.csv,
the form S rows at M 32 (kf 21 or 29) and the RT rows, the one of the highest M at each D. Prints the table of the third's rows and
the range of each series. Exits 1 when a series' Delta changes the sign of its slope more than once at D 4 and above (below it the curves wind toward D = 3); --mutate=swap swaps two Deltas of the third and must exit 1.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, footnote, legend, marker  # noqa: E402


def rows(path):
    return list(csv.DictReader(open(path)))


def top_m(pairs):
    best = {}
    for d, y, m, tag in pairs:
        if d not in best or m > best[d][1]:
            best[d] = (y, m, tag)
    return sorted((d, v[0], v[1], v[2]) for d, v in best.items())


def series(rt_path):
    s1 = [(float(r["D"]), float(r["Delta"]), int(r["M"] or 0), "form A") for r in rows(os.path.join(HERE, "data", "delta_all.csv"))
          if float(r["D"]) <= 50]
    rt = rows(rt_path)
    s1 += [(float(r["D"]), float(r["Delta"]), int(r["M"]), "RT") for r in rt if r["solution"] == "1" and float(r["D"]) <= 50]
    s2 = [(float(r["D"]), float(r["Delta"]), int(r["M"]), "form S") for r in rows(os.path.join(HERE, "data", "second_solution_low.csv"))
          if float(r["D"]) <= 50]
    s2 += [(float(r["D"]), float(r["Delta"]), int(r["M"]), "RT") for r in rt if r["solution"] == "2" and float(r["D"]) <= 50]
    s3 = [(float(r["D"]), float(r["Delta"]), int(r["M"]), "RT" if r["form"] == "RT" else "form S")
          for r in rows(os.path.join(HERE, "data", "third_solution_low.csv")) if r["form"] == "RT" or (r["M"] == "32" and r["form"] != "S full")]
    return [top_m(s) for s in (s1, s2, s3)]


def main():
    a = sys.argv[1:]
    o = dict(x[2:].split("=", 1) for x in a if x.startswith("--") and "=" in x)
    out = next((x for x in a if not x.startswith("--")), os.path.join(HERE, "three_solutions.svg"))
    sers = series(o.get("rt", os.path.join(HERE, "..", "solver", "rt", "data", "rt_values.csv")))
    if o.get("mutate") == "swap":
        s = sers[2]
        k = len(s) // 2
        s[k], s[k + 1] = (s[k][0], s[k + 1][1], s[k][2], s[k][3]), (s[k + 1][0], s[k][1], s[k + 1][2], s[k + 1][3])
    bad = 0
    for i, s in enumerate(sers):
        s = [p for p in s if p[0] >= 4]
        sl = [(d1, 1 if y1 > y0 else -1) for (d0, y0, *_), (d1, y1, *_) in zip(s, s[1:])]
        turns = [d for (d, a), (_, b) in zip(sl, sl[1:]) if a != b]
        if len(turns) > 1:
            print(f"solution {i + 1}: the slope of Delta changes sign {len(turns)} times, at D {turns[:6]}")
            bad += 1
    names = ["first", "second", "third"]
    for i, s in enumerate(sers):
        print(f"{names[i]}: {len(s)} points, D {s[0][0]:g} to {s[-1][0]:g}, Delta {s[0][1]:.9f} to {s[-1][1]:.9f}")
    print("third solution rows (D, Delta, M, form):")
    for d, y, m, tag in sers[2]:
        print(f"  {d:<9g} {y:.12f} {m:<3d} {tag}")
    if bad:
        return 1
    W, H = 1000, 560
    svg = Svg(W)
    svg.text(16, 24, "Delta of the first three echoing solutions, D 3 to 50", size=15, fill=INK_SOFT, weight="bold")
    svg.text(16, 42, "circles: our own forms (A, S); squares: RT's equations (rtshoot, highest M at each D); markers closer than 9 px are left out, the lines keep every point", size=11)
    x0, top, pw, ph = 80, 74, 780, 350
    YMAX = max(y for s in sers for _, y, _, _ in s) * 1.04
    xm, ym = axes(svg, x0, top, pw, ph, (3, 50, "log"), (1.7, YMAX, "log"), "D (spacetime dimension)", "Delta (period of the echo)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for i, s in enumerate(sers):
        col = SERIES[i]
        brk = [j == 0 or d > s[j - 1][0] * 1.6 for j, (d, _, _, _) in enumerate(s)]
        svg.add('<path d="' + " ".join(("M" if brk[j] else "L") + f"{xm(d):.1f},{ym(y):.1f}" for j, (d, y, _, _) in enumerate(s))
                + f'" fill="none" stroke="{col}" stroke-width="1.4"/>')
        last = None
        for d, y, m, tag in s:
            px, py = xm(d), ym(y)
            if last and abs(px - last[0]) < 9 and abs(py - last[1]) < 9:
                continue
            last = (px, py)
            marker(svg, "square" if tag == "RT" else "circle", xm(d), ym(y), col, f"{names[i]} solution, D {d:g}: Delta {y:.12g}, {tag}, M {m}")
    d3, y3 = sers[2][-1][:2]
    callout(svg, xm(d3), ym(y3), f"third: D {d3:g}, Delta {y3:.4f}", dx=-30, dy=-70)
    legend(svg, x0 + pw, top - 8, [(n + " solution", SERIES[i]) for i, n in enumerate(names)])
    h = footnote(svg, ["hp/data/delta_all.csv, hp/data/second_solution_low.csv, hp/data/third_solution_low.csv, solver/rt/data/rt_values.csv",
                       "hp/three_solutions_graph.py"],
                 None, ["the third's points from D 14.2 to 27 are RT at M 48 or 64 (stage cut 1e-2; error about 1e-5 below D 15.2); the second solution has no value in the repository between D 8 and D 36, so its line breaks there"],
                 top + ph + 50, "https://github.com/nmoinvaz/choptuik-large-d")
    open(out, "w").write(svg.finish(max(H, h)))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
