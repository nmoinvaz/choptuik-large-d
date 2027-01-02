#!/usr/bin/env python3
"""Size of C of a rest against D, with the factor of the core's wave, taken at the mean F and inside the integral, solutions 3 to 6 (#1326; notes/REST_GAIN.md).

    python3 solver/newmath/plot_rest_gain.py           # reads rest_gain.csv, writes solver/newmath/rest_gain.svg
    python3 solver/newmath/plot_rest_gain.py --check   # also exits 1 when the picture's numbers are not those of the csv
    python3 solver/newmath/plot_rest_gain.py --mutate=shift   # must fail with --check: one plotted size moved by 5 %

Steady-tail reading A, the preferred state of each D and solution; solutions 5 and 6 are read from flow-solver states.  The band is the forecast 0.59 +- 0.03 written before the table.
Needs no package but the standard library."""
import csv, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "hp"))
import data_graphs as G
REPO, MUT, CHECK = "https://github.com/nmoinvaz/choptuik-large-d", "--mutate=shift" in sys.argv, "--check" in sys.argv
PREVIEW = (4.0, 4.5, 5.0)


def load():
    R = [r for r in csv.DictReader(open(os.path.join(HERE, "rest_gain.csv"), newline="")) if r["primary"] == "1" and r["reading"] == "A"]
    get = lambda k, how, w: sorted((float(r["D"]), float(r["size"])) for r in R if int(r["solution"]) == k and r["how"] == how and r["window"] == w)  # noqa: E731
    out = {(k, how): get(k, how, w) for k in (3, 4, 5, 6) for how, w in (("none", ""), ("factor", "0.1-0.5"), ("inside", "moment"))}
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
        R = [r for r in csv.DictReader(open(os.path.join(HERE, "rest_gain.csv"), newline="")) if r["primary"] == "1" and r["reading"] == "A"]
        want = {(int(r["solution"]), float(r["D"]), r["how"]): float(r["size"]) for r in R if r["how"] in ("none", "factor", "inside") and r["window"] in ("", "0.1-0.5", "moment")}
        bad = [(k, D, h) for (k, h), pts in d.items() for D, v in pts if abs(want[(k, D, h)] - v) > 5e-4]
        if bad:
            print("FAIL: plotted size differs from the csv at", bad); return 1
    svg = G.Svg(860)
    y0 = G.caption(svg, 16, 26, "What is left of C after the core's wave, against D", "Size of C times the factor, solutions 3 to 6. Solid: mean F of 0.1 to 0.5. Dashed: inside the integral. Band: forecast 0.59 +- 0.03.")
    xm, ym = G.axes(svg, 78, y0, 740, 330, (3.4, 5.1), (0.45, 1.15), "D", "size of C", xfmt=lambda t: f"{t:g}", yfmt=lambda t: f"{t:g}")
    svg.add(f'<rect x="{xm(3.4):.1f}" y="{ym(0.62):.1f}" width="{xm(5.1) - xm(3.4):.1f}" height="{ym(0.56) - ym(0.62):.1f}" fill="{G.GRID}" opacity="0.6"/>')
    for (k, how), pts in sorted(d.items()):
        if how == "none":
            continue
        c = G.SERIES[k - 3]
        line = " ".join(f"{xm(D):.1f},{ym(v):.1f}" for D, v in pts)
        svg.add(f'<polyline points="{line}" fill="none" stroke="{c}" stroke-width="2"' + (' stroke-dasharray="5 4"' if how == "inside" else "") + "/>")
        for D, v in pts:
            G.marker(svg, ("circle", "square", "diamond", "triangle")[k - 3], xm(D), ym(v), c, f"solution {k}, {'factor inside the integral' if how == 'inside' else 'mean factor'}, D {D:g}: {v:.3f}")
    G.legend(svg, 818, y0 + 14, [(f"solution {k}", G.SERIES[k - 3]) for k in (3, 4, 5, 6)])
    end = G.footnote(svg, ["solver/newmath/plot_rest_gain.py", "solver/newmath/rest_gain.py", "solver/newmath/rest_length_review.py factor"], None, [], y0 + 330 + 56, REPO)
    open(os.path.join(HERE, "rest_gain.svg"), "w").write(svg.finish(end)); print("ok: wrote rest_gain.svg, height", end); return 0


if __name__ == "__main__": sys.exit(main())
