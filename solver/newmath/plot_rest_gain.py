#!/usr/bin/env python3
"""Size of C of a rest against D, without and with the factor of the core's wave, solutions 3 and 4 (#1326; notes/REST_LENGTH_REVIEW.md 5).

    python3 solver/newmath/plot_rest_gain.py           # reads rest_gain.csv, writes solver/newmath/rest_gain.svg
    python3 solver/newmath/plot_rest_gain.py --check   # also exits 1 when the picture's numbers are not those of the csv
    python3 solver/newmath/plot_rest_gain.py --mutate=shift   # must fail with --check: one plotted size moved by 5 %

Steady-tail reading A, the preferred state of each D and solution.  The band is the forecast 0.59 +- 0.03 written before the table.
Needs no package but the standard library."""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "hp"))
import data_graphs as G
REPO, MUT, CHECK = "https://github.com/nmoinvaz/choptuik-large-d", "--mutate=shift" in sys.argv, "--check" in sys.argv
PREVIEW = (4.0, 4.5, 5.0)


def load():
    R = [r for r in csv.DictReader(open(os.path.join(HERE, "rest_gain.csv"), newline="")) if r["primary"] == "1" and r["reading"] == "A"]
    get = lambda k, how, w: sorted((float(r["D"]), float(r["size"])) for r in R if int(r["solution"]) == k and r["how"] == how and r["window"] == w)  # noqa: E731
    out = {(k, how): get(k, how, w) for k in (3, 4) for how, w in (("none", ""), ("factor", "0.1-0.5"))}
    if MUT:
        out[(4, "factor")][2] = (out[(4, "factor")][2][0], out[(4, "factor")][2][1] * 1.05)
    return out


def main():
    d = load()
    if not all(d.values()):
        print("FAIL: rest_gain.csv lacks rows"); return 1
    for key, pts in d.items():
        print(key, " ".join(f"{D:g}:{v:.3f}" for D, v in pts))
    if CHECK:
        R = [r for r in csv.DictReader(open(os.path.join(HERE, "rest_gain.csv"), newline="")) if r["primary"] == "1" and r["reading"] == "A" and int(r["solution"]) == 4]
        want = {(float(r["D"]), r["how"]): float(r["size"]) for r in R if r["how"] in ("none", "factor") and r["window"] in ("", "0.1-0.5")}
        bad = [(D, h) for (k, h), pts in d.items() if k == 4 for D, v in pts if abs(want[(D, h)] - v) > 5e-4]
        if bad:
            print("FAIL: plotted size differs from the csv at", bad); return 1
    svg = G.Svg(860)
    y0 = G.caption(svg, 16, 26, "What is left of C after the core's wave, against D", "Size of C, steady-tail reading. Blue: with the factor. Orange: without. Band: the forecast 0.59 +- 0.03, written before the table.")
    xm, ym = G.axes(svg, 78, y0, 740, 330, (3.4, 5.1), (0.4, 1.7), "D", "size of C", xfmt=lambda t: f"{t:g}", yfmt=lambda t: f"{t:g}")
    svg.add(f'<rect x="{xm(3.4):.1f}" y="{ym(0.62):.1f}" width="{xm(5.1) - xm(3.4):.1f}" height="{ym(0.56) - ym(0.62):.1f}" fill="{G.GRID}" opacity="0.6"/>')
    for (k, how), pts in sorted(d.items()):
        c = G.SERIES[0 if how == "factor" else 1]
        line = " ".join(f"{xm(D):.1f},{ym(v):.1f}" for D, v in pts)
        svg.add(f'<polyline points="{line}" fill="none" stroke="{c}" stroke-width="{2 if k == 4 else 1}" stroke-dasharray="{"" if k == 4 else "5 4"}"/>')
        for D, v in pts:
            G.marker(svg, "circle" if k == 4 else "square", xm(D), ym(v), c, f"solution {k}, {'with' if how == 'factor' else 'without'} the factor, D {D:g}: {v:.3f}" + (" (in the preview)" if D in PREVIEW else ""))
    svg.text(xm(3.45), y0 + 24, "solid: solution 4, dashed: solution 3", size=12, fill=G.INK_SOFT)
    end = G.footnote(svg, ["solver/newmath/plot_rest_gain.py", "solver/newmath/rest_gain.py", "solver/newmath/rest_length_review.py factor"], None, [], y0 + 330 + 56, REPO)
    open(os.path.join(HERE, "rest_gain.svg"), "w").write(svg.finish(end)); print("ok: wrote rest_gain.svg, height", end); return 0


if __name__ == "__main__": sys.exit(main())
