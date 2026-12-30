#!/usr/bin/env python3
"""light_movie_pair.py: the two light rings of solution 2 that belong together, and where they merge, as a moving picture (notes/LIGHT_MOVIE.md, #1335).

    light_movie_pair.py paths --bg=DIR           light_movie_pair.csv: one ray on each ring over half a period at D = 3.53125 and 3.73125, and at D = 3.83125, where no
                                                 ring is left, two rays from the places of the rings at D = 3.73925, until they cross the light cone
    light_movie_pair.py draw                     light_movie_pair.svg, from the CSV files beside this script only
    light_movie_pair.py --check [--mutate=swap|open]   the rays on the rings return to their start and make the stored turns, and the drawn dots are those of the CSV; exit 1 on a miss

DIR holds the samples of the states D3.53125, D3.73125 and D3.83125 (raw folder I1335-ringsup-dh610) by `light_rays_higher.py sample ... --Nq=160`.  The rings are those of
light_rays_higher_rings.csv.  A ring repeats itself after half a period but for a rotation, so the picture repeats the computed half period.  Distances are the coordinate xi of
these states, with the light cone at 1."""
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
CSV, SVG = os.path.join(HERE, "light_movie_pair.csv"), "light_movie_pair.svg"
NAMES = {3.53125: "D3.531250000000008", 3.73125: "D3.731250000000008", 3.83125: "D3.831250000000008"}
INNER, OUTER = G.SERIES[0], G.SERIES[1]
COLOR = {"inner": INNER, "outer": OUTER}


def rows(name):
    return list(csv.DictReader(open(os.path.join(HERE, name), newline="", encoding="utf-8")))


def pair():
    """D -> {inner, outer: (x, y, turns)} of the last pair of solution 2: at each D the closed rays nearest to and farthest from the center"""
    at = {}
    for r in rows("light_rays_higher_rings.csv"):
        if r["solution"] == "2" and r["x"]: at.setdefault(float(r["D"]), []).append((float(r["x"]), float(r["y"]), float(r["turns"])))
    for r in rows("ring_end_rings_s2.csv"):
        if r["x"]: at.setdefault(float(r["D"]), []).append((float(r["x"]), float(r["y"]), float(r["turns"])))
    return {d: {"inner": min(v), "outer": max(v)} for d, v in sorted(at.items())}


def merge_point():
    """the D at which the squared distance of the two rings goes to zero, a line through the two pairs solved closest to it (notes/RING_END.md: 3.7412)"""
    a, b = [(float(r["D"]), float(r["sep2"])) for r in rows("ring_end_pairs_s2.csv")][-2:]; return a[0] - a[1] * (b[0] - a[0]) / (b[1] - a[1])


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
                if free and t >= left[0]: out.append([f"{D:g}", which, f"{left[0]:.6f}", "1.0000000", f"{a / 2 / math.pi:.7f}"]); break
                out.append([f"{D:g}", which, f"{t:.6f}", f"{u:.7f}", f"{a / 2 / math.pi:.7f}"])
    M.write_csv(CSV, ["D", "ring", "half_periods", "x", "turns"], out)


def table():
    t = {}
    for r in rows("light_movie_pair.csv"): t.setdefault((float(r["D"]), r["ring"]), []).append([float(r[k]) for k in ("half_periods", "x", "turns")])
    return {k: np.array(v) for k, v in t.items()}


def frames(p, ring):
    """x and angle at every step of the picture: a ring's half period repeated, or a free ray until it is gone"""
    n, P = S.HALVES * S.PER_HALF + 1, S.PER_HALF
    if ring:
        k = np.arange(n); return p[k % P, 1], (p[k % P, 2] + (k // P) * p[-1, 2]) * 2 * math.pi, math.inf
    i = np.minimum(np.arange(n), len(p) - 1); return p[i, 1], p[i, 2] * 2 * math.pi, float(p[-1, 0])


def stage(svg, cx, cy, R, bands):
    svg.add(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="{G.INK}" stroke-width="2"/>')
    for which, (lo, hi) in bands.items():
        r0, r1 = M.radius(lo, R), M.radius(hi, R); svg.add(f'<circle cx="{cx}" cy="{cy}" r="{(r0 + r1) / 2:.2f}" fill="none" stroke="{COLOR[which]}" stroke-width="{r1 - r0:.2f}" stroke-opacity="0.24"/>')
    svg.add(f'<circle cx="{cx}" cy="{cy}" r="2.5" fill="{G.INK_SOFT}"/>'); svg.text(cx, cy - R - 7, "light cone", size=11, anchor="middle")


def cmd_draw():
    T = table(); rings = pair(); merger = next(r for r in rows("ring_map_merger.csv") if r["solution"] == "2" and r["pair"] == "last"); meet = merge_point()
    svg = G.Svg(880, surface=G.SURFACE); old = M.colors
    svg.text(20, 30, "Solution 2: its two light rings, and where they merge", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "Blue: a ray of light on the inner ring. Orange: a ray on the outer ring. A ray on a ring circles the center for ever.", size=13, fill=G.INK)
    for D, cx, head in ((3.53125, 150, "two rings, apart"), (3.73125, 440, "two rings, almost one"), (3.83125, 730, "no ring: both rays leave")):
        ring = D in rings; cy, R = 254, 132
        svg.text(cx, 82, f"D = {D:.2f}", size=15, fill=G.INK, anchor="middle", weight="bold"); svg.text(cx, 100, head, size=12.5, anchor="middle")
        stage(svg, cx, cy, R, {w: (T[D, w][:, 1].min(), T[D, w][:, 1].max()) for w in COLOR} if ring else {})
        for i, w in enumerate(COLOR):
            x, a, left = frames(T[D, w], ring); M.colors = lambda c=COLOR[w]: {"ray": c, "ring": c}
            S.rays(svg, f"D{D:g}{w}", cx, cy, R, x[:, None], a[:, None], np.array([left]))
            text = f"{w} ring: {T[D, w][-1, 2]:.3f} turns per half echo" if ring else f"from the {w} side: gone after {left:.1f} half echoes"
            svg.text(cx, cy + R + 24 + 18 * i, text, size=12.5, fill=COLOR[w], anchor="middle", tabular=True)
    M.colors = old
    M.clock(svg, 140, 740, 466)
    top = G.caption(svg, 20, 548, "The same two rings at every dimension solved", "Distance from the center at the start of a half echo. The two curves run into each other, so both rings end at the same dimension.")
    xm, ym = G.axes(svg, 74, top, 780, 210, (3.32, 3.86), (0.15, 0.42), "dimension D", "distance from the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    xmeet = float(merger["x"])
    for w, c in COLOR.items():
        p = [(xm(d), ym(v[w][0])) for d, v in rings.items()]; svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in p + [(xm(meet), ym(xmeet))])}" fill="none" stroke="{c}" stroke-width="2"/>')
        for (d, v), (a, b) in zip(rings.items(), p): G.marker(svg, "circle", a, b, c, f"D {d:g}, {w} ring at {v[w][0]:.4f}, {v[w][2]:.4f} turns per half echo")
    svg.text(xm(3.44), ym(0.387), "outer ring", size=13, fill=OUTER); svg.text(xm(3.44), ym(0.182), "inner ring", size=13, fill=INNER)
    svg.add(f'<circle cx="{xm(meet):.1f}" cy="{ym(xmeet):.1f}" r="9" fill="none" stroke="{G.INK}" stroke-width="1.8"/>'); svg.text(xm(meet) + 13, ym(xmeet) - 8, f"they merge at D = {meet:.3f}", size=12.5, fill=G.INK); svg.text(xm(meet) + 13, ym(xmeet) + 22, "above it: no ring", size=12.5, fill=G.INK)
    h = G.footnote(svg, ["light_movie_pair.py", "light_rays_higher_rings.csv, ring_end_rings_s2.csv"], "", [], top + 210 + 48, "https://github.com/nmoinvaz/choptuik-large-d")
    M.finish(svg, h, SVG)


def check():
    T = table(); rings = pair(); bad = 0
    if MUT == "swap": T[3.53125, "inner"], T[3.53125, "outer"] = T[3.53125, "outer"], T[3.53125, "inner"]
    if MUT == "open": T[3.73125, "inner"][-1, 1] += 1e-3
    for (D, w), p in sorted(T.items()):
        if D in rings: x, _, turns = rings[D][w]; ok = abs(p[0, 1] - x) < 1e-6 and abs(p[-1, 1] - p[0, 1]) < 1e-6 and abs(p[-1, 2] - turns) < 1e-6; text = f"back to its start within {abs(p[-1, 1] - p[0, 1]):.1e}, {p[-1, 2]:.6f} turns, stored {turns:.6f}"
        else: ok = p[-1, 1] == 1 and p[-1, 0] < S.HALVES; text = f"crosses the light cone after {p[-1, 0]:.2f} half periods"
        bad += not ok; print(("PASS " if ok else "FAIL ") + f"D {D:g} {w}: {text}")
    import re
    text = open(os.path.join(HERE, SVG), encoding="utf-8").read()
    for (D, w), p in sorted(T.items()):
        cx = {3.53125: 150, 3.73125: 440, 3.83125: 730}[D]; m = re.search(rf'data-panel="D{D:g}{w}" data-ray="0" cx="([\d.]+)"[^>]*><animate attributeName="cx"[^>]*values="([^"]*)"', text)
        got = np.array(m[2].split(";")[: S.PER_HALF], float); want = cx + 132 * np.sqrt(p[: len(got), 1]); n = min(len(got), len(want)); miss = np.abs(got[:n] - want[:n]).max(); bad += miss > 0.02
        print(("PASS " if miss <= 0.02 else "FAIL ") + f"D {D:g} {w}: the drawn distances are those of the CSV within {miss:.3f} px")
    print("PASS" if not bad else "FAIL"); return 1 if bad else 0


if __name__ == "__main__":
    if "--check" in ARGV: sys.exit(check())
    cmd_paths(os.path.expanduser(KW["bg"])) if ARGV[1] == "paths" else cmd_draw() if ARGV[1] == "draw" else sys.exit(__doc__)
