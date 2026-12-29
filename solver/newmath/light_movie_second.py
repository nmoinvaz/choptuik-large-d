#!/usr/bin/env python3
"""light_movie_second.py: where the light ring of solution 2 ends, as a moving picture (notes/LIGHT_MOVIE.md, #1335).

Run from the repository root.

    light_movie_second.py spread --bg=DIR    solver/newmath/light_movie_second_spread.csv: of 12 rays, how many stay at D = 3.73125
    light_movie_second.py draw   --bg=DIR    light_movie_second.svg and solver/newmath/light_movie_second.csv
    light_movie_second.py --check --bg=DIR [--mutate=shift|state]
                                             drawn positions against a second integrator (1e-3)

--check exits 1 on a miss.  It must fail with --mutate=shift (moves one drawn dot) and --mutate=state (follows the D = 3.73125 panel on the
D = 3.93125 state).

The states are those of the ring search for solution 2, raw folder I1335-ringsup-dh610.  DIR holds
`light_rays_higher.py sample D3.731250000000008.rts D3.9312500000000083.rts D4.531250000000008.rts --out=DIR --Nq=160` and `rings.csv` from
`light_rays_higher.py rings DIR/*.npz --out=DIR/rings.csv`.  D = 3.73125 is the last D of that search with a closed ray.

The drawn distance is the coordinate xi of these states, not x = r/(-t) of solution 1's movies; the light cone is at 1 in both.  The drawing and
the rays are those of light_movie.py; the second integrator is light_rays_check.py's."""
import math
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGV, sys.argv = sys.argv, sys.argv[:1]                    # the ray programs read sys.argv when imported
import light_movie as M  # noqa: E402
import light_rays_higher as H  # noqa: E402

sys.argv = ARGV
G, lrc = M.G, M.lrc

NAMES = {3.73125: "D3.731250000000008", 3.93125: "D3.9312500000000083", 4.53125: "D4.531250000000008"}
HOME, NQ = 3.73125, 160
SPREAD, HALVES, PER_HALF = 0.3, 6, 48
M.HALVES, M.PER_HALF = HALVES, PER_HALF
SVG = "light_movie_second.svg"
CSV = os.path.join(HERE, "light_movie_second.csv")
SPREAD_CSV = os.path.join(HERE, "light_movie_second_spread.csv")
SPREADS, LONG = (0.1, 0.3, 0.5, 1.0, 2.5), 40


def sample_path(bg, D):
    p = os.path.join(bg, f"{NAMES[D]}_nq{NQ}.npz")
    if not os.path.exists(p):
        sys.exit(f"{p} is missing: see the sampling command in the docstring")
    return p


def first(bg, D):
    return H.rt_state_class(M.lr)(sample_path(bg, D))


def ring(bg):
    """the stable closed ray at the home D and the range of xi it runs over"""
    rows = [r for r in M.read_csv(os.path.join(bg, "rings.csv")) if r["state"] == f"{NAMES[HOME]}_nq{NQ}" and r["kind"] == "stable"]
    assert len(rows) == 1, "ring row"
    x, y = float(rows[0]["x"]), float(rows[0]["y"])
    b = first(bg, HOME); xs, _, left = M.integrate(b, [x], [y], b.Delta / 2, 1, per_half=80, sub=5)
    assert np.isinf(left[0]) and abs(xs[-1, 0] - x) < 1e-3, "the closed ray does not close"
    return x, y, (float(xs.min()), float(xs.max()))


def bundle(bg, spread):
    x, y, _ = ring(bg); M.SPREAD = spread
    return M.bundle(float(first(bg, HOME).eval(0.0, np.array([x]))[0][0]), x, y)


def one(v):
    return f"{v:.1f}".rstrip("0").rstrip(".")


def rays(svg, ident, cx, cy, R, xs, phis, left):
    """light_movie.py's dots and trails, each dot held as a distance from the center and an angle, so that between two frames it moves along the
    arc: the ring here turns too fast for straight steps"""
    color = M.colors()["ray"]; steps = HALVES * PER_HALF
    for j in range(xs.shape[1]):
        stop = min(left[j], HALVES); ks = [k for k in range(steps + 1) if k / PER_HALF < stop - 1e-9]
        halves = [k / PER_HALF for k in ks]; end = [(xs[k, j], phis[k, j]) for k in ks]
        halves.append(float(left[j]) if left[j] < HALVES else float(HALVES)); k = -1 if left[j] < HALVES else steps
        end.append((xs[k, j], phis[k, j]))
        times = [M.keytime(h) for h in halves]
        if times[-1] != "1":
            times.append("1"); end.append(end[-1])
        rad = [f"{cx + M.radius(x, R):.2f}" for x, _ in end]; turn = [one(-math.degrees(f)) for _, f in end]
        n = len(halves); at = [(float(r) - cx, -math.radians(float(t))) for r, t in zip(rad[:n], turn[:n])]     # the trail from the dot's rounded values
        px = [one(cx + r * math.cos(f)) for r, f in at]; py = [one(cy - r * math.sin(f)) for r, f in at]
        arc = [0.0]
        for i in range(1, n):
            arc.append(arc[-1] + math.hypot(float(px[i]) - float(px[i - 1]), float(py[i]) - float(py[i - 1])))
        d = "M" + " ".join(f"{a},{b}" for a, b in zip(px, py))
        pick = sorted(set(range(0, n, 4)) | {n - 1})
        gone = M.animate("opacity", ["0", M.keytime(left[j]), M.keytime(left[j] + 0.15), "1"], ["1", "1", "0", "0"]) if left[j] < HALVES - 0.2 else ""
        svg.add(f'<g>{gone}<defs><path id="t-{ident}-{j}" class="trail" d="{d}"/></defs>')
        for length, opacity in ((90, 0.14), (48, 0.22), (18, 0.4)):
            off = [f"{length - arc[i]:.0f}" for i in pick]; kt = [M.keytime(halves[i]) for i in pick]
            if kt[-1] != "1":
                kt.append("1"); off.append(off[-1])
            svg.add(f'<use href="#t-{ident}-{j}" fill="none" stroke="{color}" stroke-width="2.4" stroke-linecap="round" stroke-opacity="{opacity}" '
                    f'stroke-dasharray="{length} 100000" stroke-dashoffset="{off[0]}">{M.animate("stroke-dashoffset", kt, off)}</use>')
        values = ";".join(f"{a} {one(cx)} {one(cy)}" for a in turn)
        svg.add(f'<g class="turn"><animateTransform attributeName="transform" type="rotate" dur="{M.DUR:g}s" repeatCount="indefinite" '
                f'keyTimes="{";".join(times)}" values="{values}"/>')
        svg.add(f'<circle class="ray" data-panel="{ident}" data-ray="{j}" cx="{rad[0]}" cy="{one(cy)}" r="3.2" fill="{color}">'
                f'{M.animate("cx", times, rad)}</circle></g></g>')


def drawn():
    """{panel: {ray: (half echoes, distance in units of the light cone's radius, angle, trail positions)}} read back from the movie"""
    root = ET.parse(os.path.join(HERE, SVG)).getroot(); ns = "{http://www.w3.org/2000/svg}"; frames, out, trails = {}, {}, {}
    for g in root.iter(ns + "g"):
        if g.get("id", "").startswith("panel-"):
            frames[g.get("id")[6:]] = tuple(float(g.get(k)) for k in ("data-cx", "data-cy", "data-r"))
    for p in root.iter(ns + "path"):
        if p.get("class") == "trail":
            trails[p.get("id")[2:]] = np.array([v.split(",") for v in p.get("d")[1:].split()], float)
    for g in root.iter(ns + "g"):
        if g.get("class") != "turn":
            continue
        c = g.find(ns + "circle"); rot = g.find(ns + "animateTransform"); panel, j = c.get("data-panel"), int(c.get("data-ray")); cx, cy, R = frames[panel]
        an = c.find(ns + "animate"); assert an.get("keyTimes") == rot.get("keyTimes"), "distance and angle at different times"
        kt = np.array(an.get("keyTimes").split(";"), float); r = (np.array(an.get("values").split(";"), float) - cx) / R
        v = np.array([s.split() for s in rot.get("values").split(";")], float)
        assert np.abs(v[:, 1:] - [cx, cy]).max() < 0.051, "turned about another point"
        halves = np.minimum(kt * M.DUR / M.MOVE * HALVES, HALVES)
        out.setdefault(panel, {})[j] = (halves, r, -np.radians(v[:, 0]), (trails[f"{panel}-{j}"] - [cx, cy]) * [1, -1] / R)
    return out


def position(r, phi):
    """drawn distance and angle to position in the plane: the drawn distance is sqrt(x)"""
    return np.stack([r ** 2 * np.cos(phi), r ** 2 * np.sin(phi)], -1)


def cmd_spread(bg):
    b = first(bg, HOME); rows = []
    starts = [bundle(bg, s) for s in SPREADS]
    x0, y0 = (np.concatenate([v[i] for v in starts]) for i in (0, 1))
    _, _, left = M.integrate(b, x0, y0, b.Delta / 2, LONG, per_half=96, sub=4)
    for s, part in zip(SPREADS, np.split(left, len(SPREADS))):
        rows.append([f"{HOME:g}", f"{s:g}", M.NBUNDLE, *(int((part > n).sum()) for n in (HALVES, 20, LONG - 1e-9))])
        print(f"spread {s:g} degrees: inside after {HALVES}, 20, {LONG} half echoes: {rows[-1][3:]} of {M.NBUNDLE}", flush=True)
    M.write_csv(SPREAD_CSV, ["D", "spread_deg", "rays", f"inside_{HALVES}", "inside_20", f"inside_{LONG}"], rows)


def cmd_draw(bg):
    _, _, band = ring(bg); x0, y0, off = bundle(bg, SPREAD); runs, rows = {}, []
    for D in NAMES:
        b = first(bg, D)
        xs, phis, left = runs[D] = M.integrate(b, x0, y0, b.Delta / 2, HALVES, per_half=PER_HALF, sub=8)
        for j in range(M.NBUNDLE):
            rows.append([f"{D:g}", j, f"{off[j]:.4f}", f"{x0[j]:.8f}", f"{y0[j]:.8f}", "" if np.isinf(left[j]) else f"{left[j]:.4f}",
                         f"{phis[-1, j] / 2 / math.pi:.4f}"])
        print(f"D {D:g}: left after", " ".join("-" if np.isinf(v) else f"{v:.2f}" for v in left), flush=True)
    M.write_csv(CSV, "D ray offset_deg x0 y0 left_half_echoes turns".split(), rows)
    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, "Solution 2: where its ring of light ends", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "The same twelve rays of light in all three, started on the circle that light can follow for ever at D = 3.73.", size=13)
    for D, cx in zip(NAMES, (150, 440, 730)):
        xs, phis, left = runs[D]; ident = f"D{D:g}"
        svg.text(cx, 84, f"D = {D:.2f}", size=15, fill=G.INK, anchor="middle", weight="bold")
        M.stage(svg, ident, cx, 244, 132, band, "the ring at D = 3.73")
        rays(svg, ident, cx, 244, 132, xs, phis, left); M.counters(svg, cx, 402, phis, left)
    M.clock(svg, 140, 740, 458)
    for i, line in enumerate((
            "Each dot is a ray of light; its tail shows where it has just been. Held rays stay so close that the twelve look like one.",
            "The picture is the flat slice through the center, shrinking with the solution. A ray that crosses the light cone is gone.",
            "Colored band: where the circling ray of D = 3.73 runs. It is drawn in all three to compare.",
            f"At D = 3.93 and 4.53 no closed ray was found. The rays start within {SPREAD:g} degrees of the closed ray's direction.",
            "Distances are in the coordinate these states are stored in, so the ring's size cannot be compared with solution 1's.")):
        svg.text(20, 526 + 18 * i, line, size=12.5)
    M.finish(svg, 624, SVG)


def check(bg, mutate):
    bad = []

    def say(ok, text):
        print(("PASS " if ok else "FAIL ") + text, flush=True)
        if not ok:
            bad.append(text)
    movie = drawn(); table = M.read_csv(CSV); x0, y0, _ = bundle(bg, SPREAD)
    for D in NAMES:
        dots = movie[f"D{D:g}"]
        assert sorted(dots) == list(range(M.NBUNDLE)), f"D {D:g}: rays missing"
        if mutate == "shift" and D == HOME:
            h, r, phi, tr = dots[3]; r = r.copy(); r[50] += 0.02; dots[3] = (h, r, phi, tr)
        b = lrc.state(sample_path(bg, 3.93125 if mutate == "state" and D == HOME else D))
        left = {int(r["ray"]): float(r["left_half_echoes"] or "inf") for r in table if r["D"] == f"{D:g}"}
        use = {j: dots[j][0] <= min(left[j], HALVES) + 1e-4 for j in dots}
        mids = {j: (dots[j][0][use[j]][1:] + dots[j][0][use[j]][:-1]) / 2 for j in dots}
        halves = np.unique(np.concatenate([np.concatenate([dots[j][0][use[j]], mids[j]]) for j in dots]))
        ref = M.reference(b, x0, y0, halves * b["T"])
        at = corners = trail = 0.0; out = 0
        for j, (h, r, phi, tr) in dots.items():
            h, r, phi = h[use[j]], r[use[j]], phi[use[j]]
            miss = np.hypot(*(position(r, phi) - ref[np.searchsorted(halves, h), j]).T)
            at = max(at, float(np.where(np.isnan(miss), np.inf, miss).max()))
            miss = np.hypot(*(position((r[1:] + r[:-1]) / 2, (phi[1:] + phi[:-1]) / 2) - ref[np.searchsorted(halves, mids[j]), j]).T)
            corners = max(corners, float(np.where(np.isnan(miss), np.inf, miss).max()))
            m = min(len(tr), len(r)); trail = max(trail, float(np.abs(tr[:m] - np.stack([r * np.cos(phi), r * np.sin(phi)], 1)[:m]).max()))
            end = np.hypot(*ref[np.searchsorted(halves, h[-1]), j])
            out += int((left[j] < HALVES) != (abs(end - 1) < 0.01))
        say(at <= M.TOL, f"{SVG} D {D:g}: drawn frames are within {at:.1e} of the second integrator (bar {M.TOL:g}, the light cone's radius is 1)")
        say(corners <= M.TOL, f"{SVG} D {D:g}: halfway between frames within {corners:.1e} (bar {M.TOL:g})")
        say(trail <= M.TOL, f"{SVG} D {D:g}: trails run through the drawn frames (largest difference {trail:.1e}, bar {M.TOL:g})")
        say(out == 0, f"{SVG} D {D:g}: {sum(v < HALVES for v in left.values())} rays leave; {out} disagree with the second integrator")
    print("FAILED" if bad else "all checks passed")
    return 1 if bad else 0


def main(argv):
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    cmd = "check" if "check" in kw else next((v for v in argv if not v.startswith("--")), "")
    mutate = kw.get("mutate", "")
    assert cmd in ("spread", "draw", "check") and mutate in (("", "shift", "state") if cmd == "check" else ("",)) and "bg" in kw, __doc__
    if cmd == "check":
        return check(kw["bg"], mutate)
    {"spread": cmd_spread, "draw": cmd_draw}[cmd](kw["bg"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
