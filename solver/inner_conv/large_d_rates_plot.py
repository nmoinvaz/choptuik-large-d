"""Pictures of the growth rates derived from D = infinity (large_d_rates.py), drawn from the CSVs in data/ only.

  large_d_rates_plot.py            write large_d_rates_gamma.svg and large_d_rates_meet.svg
  large_d_rates_plot.py --check    read the SVGs back: every marker and every line vertex must sit where the CSVs put it; exit 1 if not
  --mutate=shift                   moves one marker in the data the check expects: --check must exit 1
gamma picture: gamma = 1/lambda of solution 1 against D, the derived line and solved points at least 11 pixels apart, and below it
the difference of the two at each of them. meet picture: the squared swing of each solution's lowest pair against D, its derived
curve, the stored rows (the finer block where there are two), and where the derived curve crosses zero.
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


def power(v):
    return "1" if v == 0 else f"1e{int(v)}"


def thin(pts, at, gap):
    """the points at least gap pixels apart along the axis, the first and the last kept"""
    keep = []
    for p in pts:
        if not keep or at(p) - at(keep[-1]) >= gap: keep.append(p)
    if keep[-1] is not pts[-1]: keep[-1] = pts[-1]
    return keep


def gamma_picture():
    rows = sorted((r for r in read(os.path.join(DATA, "large_d_rates_gamma_test.csv")) if r["terms"] == TERMS), key=lambda r: float(r["D"]))
    pts = [(float(r["D"]), float(r["stored"]), float(r["derived"]), max(float(r["miss"]), 1e-20)) for r in rows]
    col = ramp(list(range(1, 8)))[1]; svg = G.Svg(760); x, w = 84, 640; marks = []
    svg.text(16, 24, "Critical exponent of solution 1: derived from the equations, checked against solved points", size=14, fill=G.INK, weight="bold")
    top = G.caption(svg, 16, 48, "White line: derived at infinite dimension only, no fit. Dots: solved one dimension at a time.",
                    "The exponent says how fast the mass of the black hole falls as the collapse comes closer to the threshold.")
    xm, ym = G.axes(svg, x, top, w, 220, (3, 40000, "log"), (0, 0.55), "dimension D", "critical exponent",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.2g}")
    dots = thin(pts, lambda p: xm(p[0]), 11)
    if MUT == "shift": k = len(dots) // 2; dots[k] = (dots[k][0], dots[k][1] * 1.05, *dots[k][2:])
    for p in dots:
        G.marker(svg, "circle", xm(p[0]), ym(p[1]), col, f"D {p[0]:g}, solved {p[1]:.12g}"); marks.append((xm(p[0]), ym(p[1])))
    line = [p for p in pts if p[0] >= 3.3]; verts = [(xm(p[0]), ym(p[2])) for p in line]
    svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in verts)}" fill="none" stroke="{G.INK}" stroke-width="1.5"/>')
    top2 = top + 220 + 84
    y2 = G.caption(svg, 16, top2, "Difference between the derived and the solved exponent",
                   "1e-5 is 0.001 %. Dots on the lower edge are at 1e-20 or less. Between D 10 and 74 the solved points carry about 13 to 16 digits.")
    xm2, ym2 = G.axes(svg, x, y2, w, 200, (3, 40000, "log"), (-20, 0), "dimension D", "relative difference", xfmt=lambda v: f"{v:g}", yfmt=power)
    for p in dots:
        G.marker(svg, "circle", xm2(p[0]), ym2(math.log10(p[3])), col, f"D {p[0]:g}, difference {p[3]:.2e}"); marks.append((xm2(p[0]), ym2(math.log10(p[3]))))
    h = G.footnote(svg, ["large_d_rates.py", "hp/data/gamma_all.csv"], "", [], y2 + 200 + 50, REPO)
    return svg.finish(h), marks, verts, pts


def meet_picture():
    cur = read(os.path.join(DATA, "large_d_rates_curves.csv")); meets = read(os.path.join(DATA, "large_d_rates_meet.csv"))
    stored = {}
    for r in read(os.path.join(HERE, "..", "newmath", "chain_finite_pairs.csv")):
        if r["kind"] in ("pair", "real"): stored.setdefault((int(r["solution"]), float(r["D"])), {})[r["block"]] = float(r["sq"])
    ks = sorted({int(r["solution"]) for r in cur}); col = ramp(list(range(1, 8)))
    svg = G.Svg(760); x, w = 84, 640; marks, verts = [], []
    svg.text(16, 24, "Where the two lowest growth rates of a solution meet, derived from the equations", size=14, fill=G.INK, weight="bold")
    top = G.caption(svg, 16, 48, "Lines: derived at infinite dimension only, no fit. Dots: solved. Rings: the derived meeting, with its dimension.",
                    "Above zero the two rates swing together. At zero they meet. Below zero they are two plain rates without a swing.")
    xr, yr = (14, 90, "log"), (-0.05, 0.2)
    xm, ym = G.axes(svg, x, top + 26, w, 340, xr, yr, "dimension D", "square of the swing's frequency", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(x, ym(0), x + w, ym(0), G.INK)
    inside = lambda D, q: xr[0] <= D <= xr[1] and yr[0] <= q <= yr[1]
    for k in ks:
        pts = [(float(r["D"]), float(r["sq"])) for r in cur if int(r["solution"]) == k and inside(float(r["D"]), float(r["sq"]))]
        svg.add(f'<polyline points="{" ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts)}" fill="none" stroke="{col[k]}" stroke-width="1.8"/>')
        verts += [(xm(a), ym(b)) for a, b in pts]
    first = True
    for (k, D), q in sorted(stored.items()):
        q = q.get("J110M33", q.get("A", next(iter(q.values()))))
        if not inside(D, q): continue
        if MUT == "shift" and first: q += 0.002
        first = False
        G.marker(svg, "circle", xm(D), ym(q), col[k], f"solution {k}, D {D:g}, solved square of the swing {q:+.6f}"); marks.append((xm(D), ym(q)))
    for n, r in enumerate(sorted(meets, key=lambda r: int(r["solution"]))):
        k = int(r["solution"]); D = float(r["meeting_D"]); a, b = xm(D), ym(0)
        svg.add(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="8" fill="none" stroke="{col[k]}" stroke-width="2"/>'); verts.append((a, b))
        svg.text(a - 9, b - 8, f"{D:.1f}" if k > 5 else f"{D:.2f}", size=11, fill=col[k], anchor="end")
    G.legend(svg, x + w, top + 14, [(f"solution {k}", col[k]) for k in ks])
    h = G.footnote(svg, ["large_d_rates.py", "solver/newmath/chain_finite_pairs.csv"], "", [], top + 26 + 340 + 50, REPO)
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
