"""Pictures of the growth rates derived from D = infinity (large_d_rates.py), drawn from the CSVs in data/ only.

  large_d_rates_plot.py            write large_d_rates_gamma.svg and large_d_rates_meet.svg
  large_d_rates_plot.py --check    read the SVGs back: every marker and every line vertex must sit where the CSVs put it; exit 1 if not
  --mutate=shift                   moves one marker's value by 1% in the data the check expects: --check must exit 1
gamma picture: gamma = 1/lambda of solution 1 against D, the derived line and the solved points, and below it the miss of the
derived line at each solved point. meet picture: the squared swing of each solution's lowest pair against k/(D - 2), its derived
curve, the stored rows, and where the derived curve crosses zero.
"""
import csv, math, os, sys
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data"); ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
NS = "{http://www.w3.org/2000/svg}"
TERMS = "60"
REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def read(path): return list(csv.DictReader(open(path)))


def gamma_picture():
    rows = sorted((r for r in read(os.path.join(DATA, "large_d_rates_gamma_test.csv")) if r["terms"] == TERMS), key=lambda r: float(r["D"]))
    pts = [(float(r["D"]), float(r["stored"]), float(r["derived"]), max(float(r["miss"]), 1e-21)) for r in rows]
    if MUT == "shift": pts[len(pts) // 2] = (pts[len(pts) // 2][0], pts[len(pts) // 2][1] * 1.01, *pts[len(pts) // 2][2:])
    svg = G.Svg(760); x, w = 70, 640; marks, verts = [], []
    svg.text(16, 22, "gamma of solution 1 from infinite D", size=14, fill=G.INK, weight="bold")
    top = G.caption(svg, 16, 44, "gamma = 1/lambda against D", "line: the derived series, resummed; markers: stored solves, highest M at each D")
    xm, ym = G.axes(svg, x, top, w, 190, (3, 40000, "log"), (0.05, 0.52),
                    "dimension D", "gamma = 1/lambda", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2g}")
    path = " ".join(f"{xm(p[0]):.1f},{ym(p[2]):.1f}" for p in pts); verts = [(xm(p[0]), ym(p[2])) for p in pts]
    svg.add(f'<polyline points="{path}" fill="none" stroke="{G.SERIES[0]}" stroke-width="1.5"/>')
    for p in pts:
        G.marker(svg, "circle", xm(p[0]), ym(p[1]), G.SERIES[1], f"D {p[0]:g}, stored gamma {p[1]:.12g}"); marks.append((xm(p[0]), ym(p[1])))
    G.legend(svg, x + w, top - 6, [("derived", G.SERIES[0]), ("stored", G.SERIES[1])])
    top2 = top + 190 + 100
    G.caption(svg, 16, top2 - 40, "miss of the derived line", "relative difference from the stored gamma, at each stored point")
    xm2, ym2 = G.axes(svg, x, top2 + 6, w, 160, (3, 40000, "log"), (-21, 0), "dimension D", "log10 of the relative miss",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for p in pts:
        G.marker(svg, "circle", xm2(p[0]), ym2(math.log10(p[3])), G.SERIES[0], f"D {p[0]:g}, miss {p[3]:.2e}"); marks.append((xm2(p[0]), ym2(math.log10(p[3]))))
    bottom = top2 + 6 + 160 + 40
    svg.text(x + 8, ym2(-21) - 6, "points at -21 are at or below 1e-21", size=10)
    h = G.footnote(svg, ["large_d_rates.py", "hp/data/gamma_all.csv"], "", [], bottom, REPO)
    return svg.finish(h), marks, verts, pts


def meet_picture():
    cur = read(os.path.join(DATA, "large_d_rates_curves.csv")); meets = read(os.path.join(DATA, "large_d_rates_meet.csv"))
    stored = {}
    for r in read(os.path.join(HERE, "..", "newmath", "chain_finite_pairs.csv")):
        if r["kind"] in ("pair", "real"): stored.setdefault((int(r["solution"]), float(r["D"])), float(r["sq"]))
    ks = sorted({int(r["solution"]) for r in cur}); col = ramp(list(range(2, 10)))
    svg = G.Svg(760); x, w = 70, 640; marks, verts = [], []
    svg.text(16, 22, "the pair that meets, from infinite D", size=14, fill=G.INK, weight="bold")
    top = G.caption(svg, 16, 44, "squared swing of the lowest pair against k/(D - 2)",
                    "lines: derived curves; markers: stored rows; rings: where the derived curve crosses zero (solution k)")
    allq = [float(r["sq"]) for r in cur]
    xm, ym = G.axes(svg, x, top, w, 330, (0, 0.2), (-0.3, 1.5), "k / (D - 2), k the solution number", "squared swing (half-gap squared below zero)",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(x, ym(0), x + w, ym(0), G.INK)
    for k in ks:
        pts = [(float(r["s"]), float(r["sq"])) for r in cur if int(r["solution"]) == k and -0.3 <= float(r["sq"]) <= 1.5]
        svg.add(f'<polyline points="{" ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts)}" fill="none" stroke="{col[k]}" stroke-width="1.5"/>')
        verts += [(xm(a), ym(b)) for a, b in pts]
    first = True
    for (k, D), q in sorted(stored.items()):
        if MUT == "shift" and first: q *= 1.01
        first = False
        a = k / (D - 2)
        G.marker(svg, "circle", xm(a), ym(q), col[k], f"solution {k}, D {D:g}, stored squared swing {q:+.6f}"); marks.append((xm(a), ym(q)))
    for r in meets:
        k = int(r["solution"]); a = k / (float(r["meeting_D"]) - 2)
        svg.add(f'<circle cx="{xm(a):.1f}" cy="{ym(0):.1f}" r="8" fill="none" stroke="{col[k]}" stroke-width="2"/>'); verts.append((xm(a), ym(0)))
        svg.text(xm(a), ym(0) + 24 + 12 * (k % 2), f"{k}", size=10, fill=col[k], anchor="middle")
    G.legend(svg, x + w, top - 6, [(f"{k}", col[k]) for k in ks])
    h = G.footnote(svg, ["large_d_rates.py", "solver/newmath/chain_finite_pairs.csv"], "", [], top + 330 + 50, REPO)
    return svg.finish(h), marks, verts


def parse(path):
    root = ET.parse(path).getroot(); circles = [(float(c.get("cx")), float(c.get("cy"))) for c in root.iter(NS + "circle") if c.get("r") == "5.5"]
    lines = [[tuple(float(v) for v in p.split(",")) for p in l.get("points").split()] for l in root.iter(NS + "polyline")]
    rings = [(float(c.get("cx")), float(c.get("cy"))) for c in root.iter(NS + "circle") if c.get("r") == "8"]
    return circles, [v for l in lines for v in l], rings


def check():
    bad = 0
    for name, build in (("large_d_rates_gamma.svg", gamma_picture), ("large_d_rates_meet.svg", meet_picture)):
        svg, marks, verts = build()[:3]; circles, lverts, rings = parse(os.path.join(HERE, name))
        for what, got, want in (("markers", circles, marks), ("line vertices", lverts + rings, verts)):
            miss = [max(abs(a[0] - b[0]), abs(a[1] - b[1])) for a, b in zip(got, want)] if len(got) == len(want) else [math.inf]
            worst = max(miss) if miss else 0
            ok = worst <= 0.11; bad += not ok
            print(f"{'PASS' if ok else 'FAIL'}: {name} {what}: {len(got)} drawn, {len(want)} expected, largest offset {worst:.2f} px")
    return 1 if bad else 0


if __name__ == "__main__":
    if "--check" in sys.argv: sys.exit(check())
    for name, build in (("large_d_rates_gamma.svg", gamma_picture), ("large_d_rates_meet.svg", meet_picture)):
        open(os.path.join(HERE, name), "w").write(build()[0]); print("wrote", name)
