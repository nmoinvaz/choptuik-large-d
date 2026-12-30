#!/usr/bin/env python3
"""plot_ring_map.py: where the light rings of the echoing solutions sit against D, real below their mergers and complex above (notes/RING_MAP.md)

    plot_ring_map.py [--out=ring_map.svg] [--mutate=drop]     draws ring_map_branches.csv, ring_map_merger.csv, ring_map_small.csv, ring_map_small_ends.csv,
                                                             ring_map_complex.csv, ring_map_beyond.csv, ring_map_above.csv, ring_map_above_lower.csv, ring_map_low.csv,
                                                             ring_map_merge.csv, ring_map_growth.csv and light_rays_rings.csv
    plot_ring_map.py --check [--out=ring_map.svg]             reads the SVG back: it holds one dot for every point of the CSVs and no other; exit 1 when not
                                                             (--mutate=drop checks a drawing with one dot left out, and must exit 1)
"""
import contextlib, csv, io, tempfile
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, esc, footnote, marker
from solution_colors import ramp

KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
OUT = KW.get("out", os.path.join(HERE, "ring_map.svg"))
MERGER = 3.4627


def rows(name):
    with open(os.path.join(HERE, name)) as f:
        return list(csv.DictReader(f))


def solution1():
    """{"steady" | "unsteady" | "complex": {D: (x real part, |x imaginary part|, turns)}}, the polar gauge"""
    real = {}
    for r in rows("light_rays_rings.csv"):
        if r["x"] and r["half_echoes"] == "1" and 3.2 < float(r["D"]) < 3.45:
            real[r["kind"], float(r["D"])] = (float(r["x"]), 0.0, float(r["turns"]))
    for r in rows("ring_map_low.csv") + [v for v in rows("ring_map_merge.csv") if v["harmonics"] == "192" and v["radial_terms"] == "90"]:
        kind = "steady" if abs(float(r["trace_re"])) < 2 else "unsteady"
        kind = {"stable": "steady"}.get(kind, kind)
        real[kind, float(r["D"])] = (float(r["x_re"]), 0.0, float(r["turns_re"]))
    out = {"steady": {}, "unsteady": {}, "complex": {}}
    for (kind, D), v in real.items():
        out[{"stable": "steady", "unstable": "unsteady"}.get(kind, kind)][D] = v
    for r in rows("ring_map_complex.csv") + rows("ring_map_beyond.csv"):
        D = float(r["D"])
        first = r["radial_terms"] == "90" and r["tau0"] == "0" and r["gauge"] in ("polar", "polar-rational")
        if first and abs(float(r["x_im"])) > 1e-6 and D not in out["complex"]:
            out["complex"][D] = (float(r["x_re"]), abs(float(r["x_im"])), float(r["turns_re"]))
    return out


def lines():
    """[(solution, "real" | "complex", [(D, turns)])]: one line for each ray of each pair, the real part of the turns for complex rings"""
    meet = {(r["solution"], r["pair"]): (float(r["D_meet"]), float(r["turns_at_meet" if "turns_at_meet" in r else "turns"])) for r in rows("ring_map_merger.csv")}
    out = []
    branches = rows("ring_map_branches.csv")
    for (k, pair), end in sorted(meet.items()):
        for ray in ("fewer turns", "more turns"):
            pts = sorted((float(r["D"]), float(r["turns"])) for r in branches if (r["solution"], r["pair"], r["ray"]) == (k, pair, ray))
            out.append((k, "real", pts + [end]))
        cx = {}
        files = ("ring_map_complex.csv", "ring_map_beyond.csv") if k == "1" else ("ring_map_above.csv",) if pair == "last" else ("ring_map_above_lower.csv",)
        for f in files:
            for r in rows(f):
                mine = k == "1" or (r["solution"] == k and r.get("pair", "last") == pair and r["radial_terms"] == "45")
                first = k != "1" or (r["radial_terms"] == "90" and r["tau0"] == "0" and r["gauge"] in ("polar", "polar-rational"))
                D = float(r["D"])
                if mine and first and abs(float(r["x_im"])) > 1e-6 and end[0] < D <= 4.2:
                    cx.setdefault(D, float(r["turns_re"]))
        out.append((k, "complex", [end] + sorted(cx.items())))
    ends = {r["solution"]: r for r in rows("ring_map_small_ends.csv")}
    small = [r for r in rows("ring_map_small.csv") if float(r["x"]) < 0.09]
    for k, e in sorted(ends.items()):
        for upper in (False, True):                                              # one ray has its trace below 2, the other above
            pts = {}
            for r in small:
                if r["solution"] == k and (float(r["trace"]) > 2) == upper:
                    pts.setdefault(float(r["D"]), float(r["turns"]))
            pts = sorted(pts.items()) + [(float(e["meet_D"]), float(e["turns_at_meet"]))]
            if e["lower_meet_D"]:
                pts = [(float(e["lower_meet_D"]), float(e["turns_at_lower_meet"]))] + pts
            out.append((k, "real", pts))
    return out


def meetings():
    """[(solution, D, turns)] where two real rays meet"""
    out = [(r["solution"], float(r["D_meet"]), float(r["turns"])) for r in rows("ring_map_merger.csv")]
    for r in rows("ring_map_small_ends.csv"):
        out.append((r["solution"], float(r["meet_D"]), float(r["turns_at_meet"])))
        if r["lower_meet_D"]:
            out.append((r["solution"], float(r["lower_meet_D"]), float(r["turns_at_lower_meet"])))
    return out


def growth():
    return [(int(r["l"]), float(r["D_end_ring"]), float(r["D_end_solved"]) if r["D_end_solved"] else None) for r in rows("ring_map_growth.csv")]


def panels():
    """the dots of the three panels: (panel, series, horizontal value, vertical value)"""
    s1 = solution1(); P = []
    for kind, pts in s1.items():
        for D, (re_, im_, turns) in pts.items():
            name = {"steady": "steady ring", "unsteady": "unsteady ring", "complex": "complex ring, real part"}[kind]
            P.append(("place", name, D, re_))
            if kind == "complex":
                P.append(("place", "complex ring, imaginary part", D, im_))
    for k, kind, pts in lines():
        inner = pts[1:] if kind == "complex" else pts                            # a complex line starts at the meeting point, drawn as its own mark
        P += [("map", f"solution {k}" + (" complex" if kind == "complex" else ""), D, t) for D, t in inner]
    P += [("meet", f"solution {k}", D, t) for k, D, t in meetings()]
    for l, ring, solved in growth():
        P.append(("end", "from the ring", l, ring))
        if solved is not None:
            P.append(("end", "solved wave", l, solved))
    return P


def title(panel, series, a, b):
    if panel == "end":
        return f"{series}, {a} lobes: growth ends at D = {b:.5f}"
    if panel == "meet":
        return f"{series}: two rings meet at D = {a:.4f}, {b:.3f} turns per half echo"
    what = "x" if panel == "place" else "turns per half echo"
    return f"{series}, D = {a:g}: {what} = {b:.5f}"


STYLE = {"steady ring": (SERIES[0], "circle"), "unsteady ring": (SERIES[1], "circle"), "complex ring, real part": (SERIES[2], "diamond"),
         "complex ring, imaginary part": (SERIES[3], "diamond"), "from the ring": (SERIES[0], "circle"), "solved wave": (SERIES[1], "diamond")}
COLOR = {str(k): v for k, v in ramp([1, 2, 3]).items()}


def draw():
    P = panels()
    if KW.get("mutate") == "drop":
        P = P[1:]
    s = Svg(900)
    s.text(16, 24, "Light rings of the echoing collapse solutions", size=16, fill=INK, weight="bold")
    s.text(16, 42, "A ring is a light path that repeats every half echo. Above a merger the path still closes, but only at complex radius.", size=11)
    X, W = 76, 790

    def dots(panel, xm, ym, lines):
        for name in [n for n in STYLE if any(p[0] == panel and p[1] == n for p in P)]:
            color, shape = STYLE[name]; pts = sorted((a, b) for q, n, a, b in P if q == panel and n == name)
            if name in lines:
                path = " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts)
                s.add(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="1.5"/>')
            for a, b in pts:
                marker(s, shape, xm(a), ym(b), color, title(panel, name, a, b))

    def label(x, y, text, color, anchor="start"):
        s.add(f'<circle cx="{x - 8 if anchor == "start" else x + 8:.1f}" cy="{y - 4:.1f}" r="3.5" fill="{color}"/>')
        s.text(x, y, text, size=11, fill=INK, anchor=anchor)

    # panel 1: every ring of the three solutions
    y = 62; s.text(16, y + 4, "Every ring: turns around the center in half an echo", size=13, fill=INK, weight="bold")
    s.text(16, y + 20, "solid: the ring exists  |  dashed: the path closes only at complex radius  |  open circle: two rings meet", size=11)
    xm, ym = axes(s, X, y + 32, W, 430, (2.99, 4.2), (0.6, 20, "log"), "dimension D", "turns per half echo", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k, kind, pts in lines():
        dash = ' stroke-dasharray="6 4"' if kind == "complex" else ""
        s.add(f'<polyline points="{" ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts)}" fill="none" stroke="{COLOR[k]}" stroke-width="1.8"{dash}/>')
    for panel, name, a, b in P:
        if panel == "map":
            s.add(f'<circle cx="{xm(a):.1f}" cy="{ym(b):.1f}" r="3.6" fill="{COLOR[name.split()[1]]}"><title>{esc(title(panel, name, a, b))}</title></circle>')
    for panel, name, a, b in P:
        if panel == "meet":
            s.add(f'<circle cx="{xm(a):.1f}" cy="{ym(b):.1f}" r="7" fill="none" stroke="{COLOR[name.split()[1]]}" stroke-width="2"><title>{esc(title(panel, name, a, b))}</title></circle>')

    def label(x, y, text, color, anchor="start"):
        s.add(f'<circle cx="{x - 8 if anchor == "start" else x + 8:.1f}" cy="{y - 4:.1f}" r="3.5" fill="{color}"/>')
        s.text(x, y, text, size=11, fill=INK, anchor=anchor)

    label(xm(3.60), ym(13), "solution 3: three pairs of rings", COLOR["3"]); label(xm(3.60), ym(10.6), "solution 2: two pairs", COLOR["2"])
    label(xm(3.60), ym(8.7), "solution 1: one pair", COLOR["1"])
    s.text(xm(3.052), ym(0.95), "an extra pair just above D = 3", size=11, fill=INK); s.text(xm(3.052), ym(0.82), "(solutions 2 and 3)", size=11, fill=INK)
    s.line(xm(3.047), ym(1.08), xm(3.03), ym(2.75), INK_SOFT)

    def dots(panel, xm, ym, lines_):
        for name in [n for n in STYLE if any(p[0] == panel and p[1] == n for p in P)]:
            color, shape = STYLE[name]; pts = sorted((a, b) for q, n, a, b in P if q == panel and n == name)
            if name in lines_:
                path = " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts)
                s.add(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="1.5"/>')
            for a, b in pts:
                marker(s, shape, xm(a), ym(b), color, title(panel, name, a, b))

    # panel 2: where the ring of solution 1 sits
    y = 578; s.text(16, y + 4, "Where the two rings of solution 1 sit", size=13, fill=INK, weight="bold")
    xm, ym = axes(s, X, y + 18, W, 260, (3.0, 4.05), (0.0, 0.18), "dimension D", "radius over time to collapse, x", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    s.line(xm(MERGER), y + 18, xm(MERGER), y + 278, INK_SOFT)
    s.text(xm(MERGER) + 6, y + 30, f"the two rings meet, D = {MERGER}", size=11, fill=INK)
    dots("place", xm, ym, ("steady ring", "unsteady ring", "complex ring, real part", "complex ring, imaginary part"))
    label(xm(3.215), ym(0.012), "steady ring", SERIES[0]); label(xm(3.17), ym(0.078), "unsteady ring", SERIES[1])
    label(xm(3.70), ym(0.155), "complex ring: real part", SERIES[2]); label(xm(3.80), ym(0.036), "imaginary part", SERIES[3])

    # panel 3: where growth ends
    y = 918; s.text(16, y + 4, "Where waves with many lobes stop growing on solution 1", size=13, fill=INK, weight="bold")
    xm, ym = axes(s, X, y + 18, W, 180, (1.6, 320, "log"), (3.46, 3.61), "number of lobes of the wave", "growth ends at D", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    s.line(X, ym(MERGER), X + W, ym(MERGER), INK_SOFT); s.text(X + 4, ym(MERGER) - 6, "the rings meet", size=11, fill=INK)
    dots("end", xm, ym, ("from the ring",))
    label(xm(20), ym(3.56), "from the closed light ring", SERIES[0]); label(xm(20), ym(3.585), "solved wave", SERIES[1])

    height = footnote(s, ["solver/newmath/ring_map.py", "data: solver/newmath/ring_map_*.csv"], "", [], y + 250)
    with open(OUT, "w") as f:
        f.write(s.finish(height))
    for p in P:
        print(title(*p))
    print("wrote", OUT, len(P), "points")


def check():
    global OUT
    if KW.get("mutate") == "drop":          # the mutated drawing is what gets checked
        OUT = os.path.join(tempfile.mkdtemp(), "ring_map.svg")
        with contextlib.redirect_stdout(io.StringIO()):
            draw()
    with open(OUT) as f:
        have = sorted(re.findall(r"<title>(.*?)</title>", f.read()))
    want = sorted(esc(title(*p)) for p in panels())
    missing, extra = [t for t in want if t not in have], [t for t in have if t not in want]
    ok = have == want and len(want) > 0
    print(("PASS" if ok else "FAIL") + f" dots: {len(have)} drawn, {len(want)} in the CSVs, {len(missing)} missing, {len(extra)} extra")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    check() if "check" in KW else draw()
