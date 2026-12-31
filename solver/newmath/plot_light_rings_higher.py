#!/usr/bin/env python3
"""plot_light_rings_higher.py: light paths of solutions 1 to 4 at D = 5, where their light rings end, and the most turns of a ray against D and k/(D-2) (notes/LIGHT_RAYS_HIGHER.md)

    plot_light_rings_higher.py paths S1.npz S2.npz S3.npz S4.npz   writes light_rays_higher_paths.csv: three rays through each sample, which are
                                                                 `light_rays.py sample` files (solution 1) or `light_rays_higher.py sample` files
    plot_light_rings_higher.py plot [--out=light_rays_higher.svg] [--mutate=small]   draws light_rays_higher_paths.csv, light_rays_higher_rings.csv,
                                                                 light_rays_higher_turns.csv, light_rays_turns.csv (solution 1), light_rays_rings.csv (solution 1's stored rings)
                                                                 and light_rays_higher_collapse.csv (the spreads)
    plot_light_rings_higher.py --check [--out=light_rays_higher.svg]   reads the SVG back: every dot is at least 3.6 px across, each solution has its
                                                                 color, and the dots of the ring panel are the ring rows of the CSVs; exit 1 when not
                                                                 (--mutate=small draws 3 px dots; a dot's r is half of that, and the check must exit 1)
"""
import contextlib
import csv
import io
import os
import re
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
ARGS, KW = [v for v in sys.argv[1:] if not v.startswith("--")], dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
PATHS, RINGS, SOL1, COLL = (os.path.join(HERE, f"light_rays_{n}.csv") for n in ("higher_paths", "higher_rings", "rings", "higher_collapse"))
OUT = KW.get("out", os.path.join(HERE, "light_rays_higher.svg"))
KS = [1, 2, 3, 4, 6]
KF = [1, 2, 3, 4]
AIMS = [0.002, 0.03, 0.12]
TMAX = 5.0
DMAX = 16.0
DOT = 1.5 if KW.get("mutate") == "small" else 4.0


def cmd_paths(files):
    import light_rays_check as L
    from plot_light_rings import path
    out = []
    for k, f in zip(KF, files):
        b = L.state(f)
        for aim in AIMS:
            t0 = 0.15 * 2 * b["T"]; th = np.pi - aim; y = np.cos(th) * b["a"].ev(np.array([0.995]), np.array([t0]))[0] / np.sin(th)
            out += [(k, f"{b['D']:g}", aim, *q) for q in path(L, b, 0.995, y, t0, 14, 0.4, 1.0)]
    with open(KW.get("out", PATHS), "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(["solution", "D", "aim", "px", "py"]); w.writerows([a, b, c, f"{d:.5f}", f"{e:.5f}"] for a, b, c, d, e in out)
    print(len(out), "points")


def tables():
    """ring points {k: [(D, turns, kind)]} and most turns {k: [(D, turns)]}"""
    R = {k: [] for k in KS}
    s1 = list(csv.DictReader(open(SOL1)))
    best = {}
    for r in s1:
        if r["half_echoes"] == "1":
            best[float(r["D"])] = max(best.get(float(r["D"]), ""), r["state"], key=lambda n: int(re.search(r"nq(\d+)", n).group(1)) if n else 0)
    for r in s1:
        if r["x"] and r["half_echoes"] == "1" and r["state"] == best[float(r["D"])]:
            R[1].append((float(r["D"]), float(r["turns"]), r["kind"]))
    for r in csv.DictReader(open(RINGS)):
        if r["x"] and int(r["solution"]) != 1:
            R[int(r["solution"])].append((float(r["D"]), float(r["turns"]), r["kind"]))
    import light_rays_higher_collapse as CO
    T = {k: [(D, t) for D, t in v if t <= TMAX and D <= DMAX] for k, v in CO.curves().items()}
    return R, T


def cmd_plot():
    import data_graphs as G
    from solution_colors import ramp
    col = ramp(KS); R, T = tables()
    svg = G.Svg(1000, surface="#ffffff"); y = G.caption(svg, 16, 26, "Light rings of solutions 1 to 4", "Paths of light at D = 5 in the frame of each solution, then where the rings end and the most turns of a ray by D and by k/(D-2). Turns are the same in every frame; a ring's place is not.")
    P = {}
    for r in csv.DictReader(open(PATHS)):
        P.setdefault((int(r["solution"]), r["D"], float(r["aim"])), []).append((float(r["px"]), float(r["py"])))
    Ds = {}
    for (k, D, _a) in P:
        Ds[k] = D
    Rr = 100; cy = y + 36 + Rr; cxs = [135 + 243 * i for i in range(4)]
    for i, k in enumerate(KF):
        cx = cxs[i]; svg.text(cx, y + 6, f"Solution {k}, D = {Ds.get(k, '?')}", size=13, fill=G.INK, anchor="middle", weight=700)
        svg.add(f'<circle cx="{cx}" cy="{cy}" r="{Rr}" fill="none" stroke="{G.INK_SOFT}" stroke-width="1.2" stroke-dasharray="4 4"/>')
        for aim, w in zip(AIMS, (2.4, 1.8, 1.4)):
            q = P.get((k, Ds.get(k), aim))
            if not q:
                continue
            q = np.array(q); svg.add(f'<polyline fill="none" stroke="{col[k]}" stroke-width="{w}" stroke-linejoin="round" points="' + " ".join(f"{cx + Rr * a:.1f},{cy - Rr * b:.1f}" for a, b in q) + '"/>')
            svg.add(f'<circle cx="{cx + Rr * q[0][0]:.1f}" cy="{cy - Rr * q[0][1]:.1f}" r="{DOT}" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="1"/>')
    y2 = cy + Rr + 56; H = 210; sp = []; on = False
    for r in csv.reader(open(COLL)):
        if r and r[0] == "level" and len(r) > 3 and r[1] == "spread_D":
            on = True
        elif on and r and len(r) >= 3 and r[0] != "alone":
            sp.append((float(r[1]), float(r[2])))
        elif on and r and r[0] == "alone":
            break
    mD, mS = (float(np.median([v[i] for v in sp])) for i in (0, 1))
    svg.text(30, y2, "Rings found, turns per half echo", size=13, fill=G.INK, weight=700)
    X, Y = G.axes(svg, 60, y2 + 22, 250, H, (3.2, 4.0), (0, 5), "number of dimensions D", "turns", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for k in KS:
        for D, t, kind in R[k]:
            fill = col[k] if kind == "stable" else G.SURFACE
            svg.add(f'<circle class="ring" cx="{X(D):.1f}" cy="{Y(t):.1f}" r="{DOT}" fill="{fill}" stroke="{col[k]}" stroke-width="1.6"><title>solution {k}, D {D:g}: {t:.4f} turns, {kind}</title></circle>')
    svg.text(62, y2 + 22 + H + 46, "filled: stable ring, open: unstable ring", size=11, fill=G.INK_SOFT)
    G.legend(svg, 960, y2 + 22 + H + 62, [(f"solution {k}", col[k]) for k in KS])
    for x0, xs, lab, xr, fx in ((350, lambda D, k: D, "number of dimensions D", (3, 16), lambda v: f"{v:g}"), (680, lambda D, k: k / (D - 2), "k / (D - 2)", (0, 1.8), lambda v: f"{v:g}")):
        title = f"Most turns against {'D' if x0 == 350 else 'k/(D-2)'}: spread {100 * (mD if x0 == 350 else mS):.1f} %"
        svg.text(x0 - 12, y2, title, size=13, fill=G.INK, weight=700)
        X2, Y2 = G.axes(svg, x0 + 20, y2 + 22, 270, H, xr, (0, 5), lab, "turns", xfmt=fx, yfmt=lambda v: f"{v:g}")
        for k in KS:
            if T[k]:
                svg.add(f'<polyline fill="none" stroke="{col[k]}" stroke-width="1.8" points="' + " ".join(f"{X2(xs(d, k)):.1f},{Y2(v):.1f}" for d, v in sorted(T[k], key=lambda q: xs(q[0], k))) + '"/>')
                for d, v in T[k]:
                    svg.add(f'<circle class="turn" cx="{X2(xs(d, k)):.1f}" cy="{Y2(v):.1f}" r="{DOT}" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {d:g}: {v:.4f} turns</title></circle>')
    svg.text(370, y2 + 22 + H + 46, "spread: median over 30 turn levels of (largest - smallest) / mean, solutions 1 to 4", size=11, fill=G.INK_SOFT)
    h = G.footnote(svg, ["light_rays_higher_paths.csv, light_rays_higher_rings.csv, light_rays_higher_turns.csv, light_rays_turns.csv, light_rays_rings.csv, light_rays_higher_collapse.csv"], None, [], y2 + 22 + H + 90, "https://github.com/nmoinvaz/choptuik-large-d")
    open(OUT, "w").write(svg.finish(h))
    print(OUT)


def cmd_check():
    """each failed condition is printed"""
    s = open(OUT).read(); bad = []
    R, T = tables()
    rad = [float(v) for v in re.findall(r'<circle[^>]* r="([0-9.]+)"', s)]
    if min(rad) * 2 < 3.6:
        bad.append(f"smallest dot {2 * min(rad):.2f} px across, under 3.6")
    rings = len(re.findall(r'class="ring"', s)); want = sum(len(v) for v in R.values())
    if rings != want:
        bad.append(f"{rings} ring dots, {want} ring rows")
    got = sorted(re.findall(r'class="ring"[^>]*><title>([^<]*)</title>', s))
    with contextlib.redirect_stdout(io.StringIO()):
        old = globals()["OUT"]; globals()["OUT"] = os.path.join(tempfile.mkdtemp(), "x.svg"); cmd_plot(); fresh = open(OUT).read(); globals()["OUT"] = old
    if got != sorted(re.findall(r'class="ring"[^>]*><title>([^<]*)</title>', fresh)):
        bad.append("the ring dots are not at the values of the rows")
    turns = len(re.findall(r'class="turn"', s)); want = 2 * sum(len(v) for v in T.values())
    if turns != want:
        bad.append(f"{turns} turn dots, {want} turn rows")
    from solution_colors import ramp
    for k, c in ramp(KS).items():
        if c not in s:
            bad.append(f"solution {k}'s color {c} is missing")
    print("FAIL " + "; ".join(bad) if bad else f"ok: {len(rad)} dots, smallest {2 * min(rad):.2f} px, {rings} ring dots, {turns} turn dots, five colors")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    if "check" in KW:
        cmd_check()
    elif ARGS[:1] == ["paths"] and len(ARGS) == 5:
        cmd_paths(ARGS[1:])
    elif ARGS == ["plot"]:
        cmd_plot()
    else:
        sys.exit(__doc__)
