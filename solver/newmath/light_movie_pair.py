#!/usr/bin/env python3
"""light_movie_pair.py: the two light rings of a solution that belong together, and where they merge, as a moving picture (notes/LIGHT_MOVIE.md, #1335).

    light_movie_pair.py paths --bg=DIR [--solution=2]    light_movie_pair_one.csv (solution 1) or light_movie_pair.csv (solution 2): one ray on each ring over half a period at two D,
                                                         and at a D without a ring two rays from the places of the rings closest to the merger, until they cross the light cone
    light_movie_pair.py draw [--solution=2]              the picture, light_movie_pair_one.svg or light_movie_pair.svg, and for solution 1 a narrow copy light_movie_pair_one_narrow.svg,
                                                         from the CSV files beside this script only
    light_movie_pair.py --check [--solution=2] [--mutate=swap|open]   the rays on the rings return to their start and make the stored turns, the drawn dots are those of the CSV; exit 1 on a miss

DIR holds the samples of the states by `light_rays_higher.py sample ... --Nq=160`: solution 1 at D 3.3, 3.45986 and 3.5 (raw folders I1335-ringsup-dh610 and I1335-ringend-dh170), solution 2
at D 3.53125, 3.73125 and 3.83125 (I1335-ringsup-dh610).  The rings are those of light_rays_higher_rings.csv, ring_end_rings.csv and ring_end_rings_s2.csv.  A ring repeats itself after half
a period but for a rotation, so the picture repeats the computed half period.  Distances are the coordinate xi of these states, with the light cone at 1."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ARGV, sys.argv = sys.argv, sys.argv[:1]                    # the ray programs read sys.argv when imported
import light_movie_second as S  # noqa: E402

sys.argv = ARGV
M, H, G = S.M, S.H, S.G
KW = dict(a[2:].split("=", 1) for a in ARGV[1:] if a.startswith("--") and "=" in a); MUT = KW.get("mutate", "")
SOL = KW.get("solution", "1"); STEM = {"1": "light_movie_pair_one", "2": "light_movie_pair"}[SOL]
CSV, SVG = os.path.join(HERE, STEM + ".csv"), STEM + ".svg"
NAMES = {"1": {3.3: "lowDhm_D3.3000_M160_o96", 3.45986328: "D3.45986328125", 3.5: "lowDmac15_D3.5000_M160_o96"},
         "2": {3.53125: "D3.531250000000008", 3.73125: "D3.731250000000008", 3.83125: "D3.831250000000008"}}[SOL]
NEAR, PAIRS = {"1": ("ring_end_rings.csv", "ring_end_pairs.csv"), "2": ("ring_end_rings_s2.csv", "ring_end_pairs_s2.csv")}[SOL]
SPAN = {"1": ((3.18, 3.56), (0.18, 0.48)), "2": ((3.32, 3.86), (0.15, 0.42))}[SOL]
WHO = {"1": "Choptuik's solution", "2": "Solution 2"}[SOL]
CX = dict(zip(NAMES, (150, 440, 730)))
INNER, OUTER = G.SERIES[0], G.SERIES[1]
COLOR = {"inner": INNER, "outer": OUTER}


def rows(name):
    return list(csv.DictReader(open(os.path.join(HERE, name), newline="", encoding="utf-8")))


def pair():
    """D -> {inner, outer: (x, y, turns)} of the solution's last pair: at each D the closed rays nearest to and farthest from the center"""
    at = {}
    for r in rows("light_rays_higher_rings.csv"):
        if r["solution"] == SOL and r["x"]: at.setdefault(float(r["D"]), []).append((float(r["x"]), float(r["y"]), float(r["turns"])))
    for r in rows(NEAR):
        if r["x"]: at.setdefault(float(r["D"]), []).append((float(r["x"]), float(r["y"]), float(r["turns"])))
    return {d: {"inner": min(v), "outer": max(v)} for d, v in sorted(at.items())}


def merge_point():
    """the D at which the squared distance of the two rings goes to zero, a line through the two pairs solved closest to it (notes/RING_END.md: 3.4627 and 3.7412)"""
    a, b = [(float(r["D"]), float(r["sep2"])) for r in rows(PAIRS)][-2:]; return a[0] - a[1] * (b[0] - a[0]) / (b[1] - a[1])


def cmd_paths(bg):
    rings = pair(); out = []
    for D, name in NAMES.items():
        b = H.rt_state_class(M.lr)(os.path.join(bg, f"{name}_nq160.npz")); free = D not in rings
        for which in ("inner", "outer"):
            x, y, turns = rings[max(rings) if free else D][which]
            xs, an, left = M.integrate(b, [x], [y], b.Delta / 2, S.HALVES if free else 1, per_half=S.PER_HALF, sub=20); xs, an = xs[:, 0], an[:, 0]
            print(f"D {D} {which}: start {x:.6f}, " + (f"crosses the light cone after {left[0]:.2f} half periods" if free else f"back at {xs[-1]:.6f}, turns {(an[-1] - an[0]) / 2 / math.pi:.6f}, stored {turns:.6f}"))
            for i, (u, a) in enumerate(zip(xs, an)):
                t = i / S.PER_HALF
                if free and t >= left[0]: out.append([f"{D:.6g}", which, f"{left[0]:.6f}", "1.0000000", f"{a / 2 / math.pi:.7f}"]); break
                out.append([f"{D:.6g}", which, f"{t:.6f}", f"{u:.7f}", f"{a / 2 / math.pi:.7f}"])
    M.write_csv(CSV, ["D", "ring", "half_periods", "x", "turns"], out)


def table():
    t = {}
    for r in rows(STEM + ".csv"): t.setdefault((min(NAMES, key=lambda d: abs(d - float(r["D"]))), r["ring"]), []).append([float(r[k]) for k in ("half_periods", "x", "turns")])
    return {k: np.array(v) for k, v in t.items()}


def frames(p, ring):
    """x and angle at every step of the picture: a ring's half period repeated, or a free ray until it is gone"""
    n, P = S.HALVES * S.PER_HALF + 1, S.PER_HALF
    if ring:
        k = np.arange(n); return p[k % P, 1], (p[k % P, 2] + (k // P) * p[-1, 2]) * 2 * math.pi, math.inf
    i = np.minimum(np.arange(n), len(p) - 1); return p[i, 1], p[i, 2] * 2 * math.pi, float(p[-1, 0])


def stage(svg, cx, cy, R, bands, small=False):
    svg.add(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="{G.INK}" stroke-width="2"/>')
    for which, (lo, hi) in bands.items():
        r0, r1 = M.radius(lo, R), M.radius(hi, R); svg.add(f'<circle cx="{cx}" cy="{cy}" r="{(r0 + r1) / 2:.2f}" fill="none" stroke="{COLOR[which]}" stroke-width="{r1 - r0:.2f}" stroke-opacity="0.24"/>')
    svg.add(f'<circle cx="{cx}" cy="{cy}" r="2.5" fill="{G.INK_SOFT}"/>'); small or svg.text(cx, cy - R - 7, "light cone", size=11, anchor="middle")


def clock(svg, x0, x1, y):
    """light_movie.py's clock with its label in half periods"""
    n = len(svg.parts); M.clock(svg, x0, x1, y); svg.parts[n:] = [v.replace("time, in half echoes (an echo is one repeat of the solution)", "time, in half periods of the solution") for v in svg.parts[n:]]


def discs(svg, T, rings, cy, R, at, small):
    old = M.colors; heads = ("two rings, apart", "almost one ring", "no ring" if small else "no ring: both rays leave")
    for D, cx, head in zip(NAMES, at, heads):
        ring = D in rings; svg.text(cx, cy - R - (34 if small else 40), f"D = {D:.2f}", size=13 if small else 15, fill=G.INK, anchor="middle", weight="bold"); svg.text(cx, cy - R - (19 if small else 22), head, size=11.5 if small else 12.5, anchor="middle")
        stage(svg, cx, cy, R, {w: (T[D, w][:, 1].min(), T[D, w][:, 1].max()) for w in COLOR} if ring else {}, small)
        for i, w in enumerate(COLOR):
            x, a, left = frames(T[D, w], ring); M.colors = lambda c=COLOR[w]: {"ray": c, "ring": c}
            S.rays(svg, f"D{D:g}{w}", cx, cy, R, x[:, None], a[:, None], np.array([left]))
            text = f"{T[D, w][-1, 2]:.3f} turns" if small and ring else f"gone after {left:.1f}" if small else f"{w} ring: {T[D, w][-1, 2]:.3f} turns per half period" if ring else f"from the {w} side: gone after {left:.1f} half periods"
            svg.text(cx, cy + R + (18 if small else 24) + (15 if small else 18) * i, text, size=11.5 if small else 12.5, fill=COLOR[w], anchor="middle", tabular=True)
    M.colors = old


def fork(svg, rings, x, y, w, h, small):
    """the distance of both rings against D, up to where they merge"""
    meet = merge_point(); xm, ym = G.axes(svg, x, y, w, h, *SPAN, "dimension D", "distance from the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}"); last = rings[max(rings)]
    end = (last["inner"][0] + last["outer"][0]) / 2; size = 12 if small else 13
    for name, c in COLOR.items():
        p = [(xm(d), ym(v[name][0])) for d, v in rings.items()]; svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in p + [(xm(meet), ym(end))])}" fill="none" stroke="{c}" stroke-width="2"/>')
        for (d, v), (a, b) in zip(rings.items(), p): G.marker(svg, "circle", a, b, c, f"D {d:g}, {name} ring at {v[name][0]:.4f}, {v[name][2]:.4f} turns per half period")
    d1 = SPAN[0][0] + 0.12 * (SPAN[0][1] - SPAN[0][0]); near = min(rings, key=lambda d: abs(d - d1))
    svg.text(xm(d1), ym(rings[near]["outer"][0]) - 14, "outer ring", size=size, fill=OUTER); svg.text(xm(d1), ym(rings[near]["inner"][0]) + (17 if small else 24), "inner ring", size=size, fill=INNER)
    svg.add(f'<circle cx="{xm(meet):.1f}" cy="{ym(end):.1f}" r="9" fill="none" stroke="{G.INK}" stroke-width="1.8"/>')
    svg.text(xm(meet) + 13, ym(end) - 8, f"merge at {meet:.3f}" if small else f"they merge at D = {meet:.3f}", size=size - 0.5, fill=G.INK); svg.text(xm(meet) + 13, ym(end) + 20, "no ring above" if small else "above it: no ring", size=size - 0.5, fill=G.INK)


def cmd_draw():
    T = table(); rings = pair(); svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, f"{WHO}: its two light rings, and where they merge", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "Blue: a light ray on the inner ring. Orange: a light ray on the outer ring. A ray on a ring never leaves it.", size=13, fill=G.INK)
    discs(svg, T, rings, 254, 132, CX.values(), False); clock(svg, 140, 740, 466)
    top = G.caption(svg, 20, 548, "The same two rings at every dimension solved", "Distance from the center at the start of a half period. The two curves run into each other, so both rings end at the same dimension.")
    fork(svg, rings, 74, top, 780, 210, False); src = ["light_movie_pair.py", f"light_rays_higher_rings.csv, {NEAR}"]
    M.finish(svg, G.footnote(svg, src, "", [], top + 210 + 48, "https://github.com/nmoinvaz/choptuik-large-d"), SVG)
    if SOL == "1":
        svg = G.Svg(440, surface=G.SURFACE); svg.text(12, 24, "Two light rings that merge", size=16, fill=G.INK, weight="bold")
        svg.text(12, 44, "Blue: a ray on the inner ring. Orange: on the outer ring.", size=12, fill=G.INK); svg.text(12, 60, "Turns are per half period. Outer circle: the light cone.", size=12)
        discs(svg, T, rings, 178, 64, (77, 220, 363), True); fork(svg, rings, 62, 318, 366, 170, True); M.finish(svg, 318 + 170 + 46, STEM + "_narrow.svg")


def check():
    T = table(); rings = pair(); bad = 0
    apart, almost, _ = NAMES
    if MUT == "swap": T[apart, "inner"], T[apart, "outer"] = T[apart, "outer"], T[apart, "inner"]
    if MUT == "open": T[almost, "inner"][-1, 1] += 1e-3
    for (D, w), p in sorted(T.items()):
        if D in rings: x, _, turns = rings[D][w]; ok = abs(p[0, 1] - x) < 1e-6 and abs(p[-1, 1] - p[0, 1]) < 1e-6 and abs(p[-1, 2] - turns) < 1e-6; text = f"back to its start within {abs(p[-1, 1] - p[0, 1]):.1e}, {p[-1, 2]:.6f} turns, stored {turns:.6f}"
        else: ok = p[-1, 1] == 1 and p[-1, 0] < S.HALVES; text = f"crosses the light cone after {p[-1, 0]:.2f} half periods"
        bad += not ok; print(("PASS " if ok else "FAIL ") + f"D {D:g} {w}: {text}")
    import re
    text = open(os.path.join(HERE, SVG), encoding="utf-8").read()
    for (D, w), p in sorted(T.items()):
        cx = CX[D]; m = re.search(rf'data-panel="D{D:g}{w}" data-ray="0" cx="([\d.]+)"[^>]*><animate attributeName="cx"[^>]*values="([^"]*)"', text)
        got = np.array(m[2].split(";")[: S.PER_HALF], float); want = cx + 132 * np.sqrt(p[: len(got), 1]); n = min(len(got), len(want)); miss = np.abs(got[:n] - want[:n]).max(); bad += miss > 0.02
        print(("PASS " if miss <= 0.02 else "FAIL ") + f"D {D:g} {w}: the drawn distances are those of the CSV within {miss:.3f} px")
    print("PASS" if not bad else "FAIL"); return 1 if bad else 0


if __name__ == "__main__":
    if "--check" in ARGV: sys.exit(check())
    cmd_paths(os.path.expanduser(KW["bg"])) if ARGV[1] == "paths" else cmd_draw() if ARGV[1] == "draw" else sys.exit(__doc__)
