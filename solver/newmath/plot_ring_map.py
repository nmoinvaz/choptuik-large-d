#!/usr/bin/env python3
"""plot_ring_map.py: where the light rings of the echoing solutions sit against D, real below their mergers and complex above (notes/RING_MAP.md)

    plot_ring_map.py [--out=ring_map.svg] [--mutate=drop]     draws ring_map_low.csv, ring_map_merge.csv, ring_map_complex.csv, ring_map_beyond.csv, ring_map_above.csv,
                                                             ring_map_growth.csv, light_rays_rings.csv and light_rays_higher_rings.csv
    plot_ring_map.py --check [--out=ring_map.svg]             reads the SVG back: it holds one dot for every point of the CSVs and no other; exit 1 when not
                                                             (--mutate=drop leaves one dot out of the drawing, and the check must exit 1)
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import GRID, INK, INK_SOFT, SERIES, Svg, axes, callout, esc, footnote, marker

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


def higher():
    """{k: (real points [(D, turns)], complex points {D: turns})} for solutions 2 and 3"""
    out = {}
    for k in (2, 3):
        real = [(float(r["D"]), float(r["turns"])) for r in rows("light_rays_higher_rings.csv") if r["x"] and int(r["solution"]) == k and float(r["D"]) >= 3.3]
        cx = {}
        for r in rows("ring_map_above.csv"):
            if int(r["solution"]) == k and r["radial_terms"] == "45":
                if abs(float(r["x_im"])) > 1e-6:
                    cx[float(r["D"])] = float(r["turns_re"])
                else:
                    real.append((float(r["D"]), float(r["turns_re"])))
        out[k] = (sorted(set(real)), cx)
    return out


def growth():
    return [(int(r["l"]), float(r["D_end_ring"]), float(r["D_end_solved"]) if r["D_end_solved"] else None) for r in rows("ring_map_growth.csv")]


def panels():
    """the dots of the three panels: (panel, series, horizontal value, vertical value)"""
    s1, hi = solution1(), higher(); P = []
    for kind, pts in s1.items():
        for D, (re_, im_, turns) in pts.items():
            name = {"steady": "steady ring", "unsteady": "unsteady ring", "complex": "complex ring, real part"}[kind]
            P.append(("place", name, D, re_))
            if kind == "complex":
                P.append(("place", "complex ring, imaginary part", D, im_))
            if D <= 4.2:
                P.append(("turns", "solution 1 complex" if kind == "complex" else "solution 1", D, turns))
    for k, (real, cx) in hi.items():
        P += [("turns", f"solution {k}", D, t) for D, t in real if D <= 4.2] + [("turns", f"solution {k} complex", D, t) for D, t in cx.items() if D <= 4.2]
    for l, ring, solved in growth():
        P.append(("end", "from the ring", l, ring))
        if solved is not None:
            P.append(("end", "solved wave", l, solved))
    return P


def title(panel, series, a, b):
    if panel == "end":
        return f"{series}, {a} lobes: growth ends at D = {b:.5f}"
    what = "x" if panel == "place" else "turns per half echo"
    return f"{series}, D = {a:g}: {what} = {b:.5f}"


STYLE = {"steady ring": (SERIES[0], "circle"), "unsteady ring": (SERIES[1], "circle"), "complex ring, real part": (SERIES[2], "diamond"),
         "complex ring, imaginary part": (SERIES[3], "diamond"), "solution 1": (SERIES[0], "circle"), "solution 1 complex": (SERIES[0], "diamond"),
         "solution 2": (SERIES[1], "circle"), "solution 2 complex": (SERIES[1], "diamond"), "solution 3": (SERIES[2], "circle"),
         "solution 3 complex": (SERIES[2], "diamond"), "from the ring": (SERIES[0], "circle"), "solved wave": (SERIES[1], "diamond")}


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

    # panel 1: where the ring of solution 1 sits
    y = 62; s.text(16, y + 4, "Where the two rings of solution 1 sit", size=13, fill=INK, weight="bold")
    xm, ym = axes(s, X, y + 18, W, 260, (3.0, 4.05), (0.0, 0.18), "dimension D", "radius over time to collapse, x", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    s.line(xm(MERGER), y + 18, xm(MERGER), y + 278, INK_SOFT)
    s.text(xm(MERGER) + 6, y + 30, f"the two rings meet, D = {MERGER}", size=11, fill=INK)
    dots("place", xm, ym, ("steady ring", "unsteady ring", "complex ring, real part", "complex ring, imaginary part"))
    label(xm(3.215), ym(0.012), "steady ring", SERIES[0]); label(xm(3.17), ym(0.078), "unsteady ring", SERIES[1])
    label(xm(3.70), ym(0.155), "complex ring: real part", SERIES[2]); label(xm(3.80), ym(0.036), "imaginary part", SERIES[3])

    # panel 2: turns, three solutions
    y = 372; s.text(16, y + 4, "Turns around the center in half an echo", size=13, fill=INK, weight="bold")
    s.text(16, y + 20, "circles: real rings    diamonds: complex rings, real part", size=11)
    xm, ym = axes(s, X, y + 32, W, 270, (3.0, 4.2), (0.0, 5.0), "dimension D", "turns per half echo", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    dots("turns", xm, ym, ("solution 1 complex", "solution 2 complex", "solution 3 complex"))
    label(xm(3.08), ym(0.9), "solution 1", SERIES[0]); label(xm(3.88), ym(1.15), "solution 2", SERIES[1]); label(xm(3.93), ym(2.3), "solution 3", SERIES[2])

    # panel 3: where growth ends
    y = 718; s.text(16, y + 4, "Where waves with many lobes stop growing on solution 1", size=13, fill=INK, weight="bold")
    xm, ym = axes(s, X, y + 18, W, 180, (1.6, 320, "log"), (3.46, 3.57), "number of lobes of the wave", "growth ends at D", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    s.line(X, ym(MERGER), X + W, ym(MERGER), INK_SOFT); s.text(X + W - 4, ym(MERGER) - 6, "the rings meet", size=11, fill=INK, anchor="end")
    dots("end", xm, ym, ("from the ring",))
    label(xm(20), ym(3.525), "from the closed light ring", SERIES[0]); label(xm(20), ym(3.545), "solved wave", SERIES[1])

    height = footnote(s, ["solver/newmath/ring_map.py", "data: solver/newmath/ring_map_*.csv"], "", [], y + 250)
    with open(OUT, "w") as f:
        f.write(s.finish(height))
    for p in P:
        print(title(*p))
    print("wrote", OUT, len(P), "points")


def check():
    with open(OUT) as f:
        have = sorted(re.findall(r"<title>(.*?)</title>", f.read()))
    want = sorted(esc(title(*p)) for p in panels())
    missing, extra = [t for t in want if t not in have], [t for t in have if t not in want]
    ok = have == want and len(want) > 0
    print(("PASS" if ok else "FAIL") + f" dots: {len(have)} drawn, {len(want)} in the CSVs, {len(missing)} missing, {len(extra)} extra")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    check() if "check" in KW else draw()
