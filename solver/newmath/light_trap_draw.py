#!/usr/bin/env python3
"""light_trap_draw.py: the pictures of notes/LIGHT_TRAP.md, from the tables of light_trap.py (#1335).

Run from the repository root.

    light_trap_draw.py graphs                 light_trap_turn.svg (from light_trap_turn.csv, D = 3.5) and light_trap_drift.svg (from
                                              light_trap_drift.csv and light_trap_edge.csv)
    light_trap_draw.py movie --bg=DIR         light_trap.svg: the twelve rays of light_movie_three.svg, the area where light can be held with the
                                              metric held still, and the pulse of gravity, at D = 3.4, 3.5 and 3.8
    light_trap_draw.py --check --bg=DIR [--mutate=point|shift|late]
                                              reads the three files back.  The graphs' marks must be at the tables' values; the movie's dots where
                                              the second integrator puts the rays, its shaded area and its gravity mark where the metric puts them
                                              at those moments.  --mutate=point moves one mark of a graph, --mutate=shift one dot of the movie, and
                                              --mutate=late reads the shaded area a tenth of a half echo late; each must exit 1.

DIR holds the samples of light_movie.py (its docstring)."""
import math
import os
import sys
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import light_trap as L  # noqa: E402

M, G, lr = L.M, L.M.G, L.lr
NS = "{http://www.w3.org/2000/svg}"
TURN_SVG, DRIFT_SVG, MOVIE_SVG = "light_trap_turn.svg", "light_trap_drift.svg", "light_trap.svg"
TURN_D = "3.5"
PANELS = (("D3.4", 3.4, 150), ("D3.5", 3.5, 440), ("D3.8", 3.8, 730))
CY, R = 244, 132                                            # the circles of the movie
STRIP = (112, 446, 76, 74, 0.3, 0.85)                       # half width, top, height, and the range of 2m/r of the small strips below
FRAMES = 32                                                 # keys of the shaded area and of the gravity mark in a half echo
TOL_X, TOL_G = 2e-4, 2e-3                                   # the shaded area in x, the gravity mark in 2m/r
SOURCE = "light_trap.py"


def num(v):
    return f"{v:.2f}".rstrip("0").rstrip(".")


def table(path):
    return M.read_csv(path)


def spells(D):
    r = next(r for r in table(L.OPEN_CSV) if r["D"] == f"{D:g}")
    return float(r["closes"]), float(r["opens"])


def save(svg, height, name):
    text = svg.finish(height)
    with open(os.path.join(HERE, name), "w") as h:
        h.write(text)
    print(f"wrote {name}: {len(text.encode()) / 1000:.0f} kB")


def dot(svg, series, i, x, y, color, r=3.0):
    svg.add(f'<circle class="pt" data-s="{series}" data-i="{i}" cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')


def runs(flags):
    """[first, last] indexes of each run of True"""
    on = np.concatenate([[False], flags, [False]]); e = np.flatnonzero(on[1:] != on[:-1])
    return [(a, b - 1) for a, b in zip(e[::2], e[1::2])]


# ---------------------------------------------------------------------------------------------- the graphs
def turn_axes(svg):
    return G.axes(svg, 70, 118, 760, 300, (0, 1), (0, 0.26), "moment in the pulse (one half echo)", "distance from the center, x = r/(-t)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")


def turn_series():
    rows = [r for r in table(L.TURN_CSV) if r["D"] == TURN_D]
    return rows, {k: np.array([float(r[k] or "nan") for r in rows]) for k in ("moment", "x_wall", "x_echoing", "x_held")}


def graph_turn():
    rows, v = turn_series(); closes, again = spells(float(TURN_D)); wall_c, echo_c, held_c = G.SERIES[0], G.SERIES[1], G.SERIES[-1]
    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, f"How far out does light still turn back? D = {TURN_D}", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "At each moment: the farthest start from which a ray that begins level still turns inward within one half echo.", size=13)
    for x, label, color in ((70, "metric held still: the wall", wall_c), (330, "metric left to echo", echo_c), (550, "metric held still: where light can circle", held_c)):
        svg.add(f'<circle cx="{x}" cy="86" r="4.5" fill="{color}"/>'); svg.text(x + 11, 90, label, size=12, fill=G.INK)
    # the shaded spell goes under the gridlines
    xm = G.Axis(0, 1, 70, 830)
    svg.add(f'<rect x="{xm(closes):.1f}" y="118" width="{xm(again) - xm(closes):.1f}" height="300" fill="{G.INK}" fill-opacity="0.07"/>')
    xm, ym = turn_axes(svg)
    svg.text((xm(closes) + xm(again)) / 2, 134, "held still, there is no wall here", size=11, anchor="middle")
    for name, key, color in (("wall", "x_wall", wall_c), ("echo", "x_echoing", echo_c), ("held", "x_held", held_c)):
        have = np.isfinite(v[key]) & (np.array([r["open"] == "1" for r in rows]) | (key == "x_echoing"))
        for a, b in runs(have):
            if b > a:
                svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="' +
                        " ".join(f"{xm(v['moment'][i]):.1f},{ym(v[key][i]):.1f}" for i in range(a, b + 1)) + '"/>')
        for i in np.flatnonzero(have):
            dot(svg, name, i, xm(v["moment"][i]), ym(v[key][i]), color, 2.4)
    o = np.array([r["open"] == "1" for r in rows]); more = np.where(o, v["x_echoing"] / v["x_wall"], -np.inf); i = int(np.nanargmax(more))
    G.callout(svg, xm(v["moment"][i]), ym(v["x_echoing"][i]), f"{v['x_echoing'][i] / v['x_wall'][i] - 1:+.0%} beyond the wall", 22, -30)
    none = [(a, b) for a, b in runs(~np.isfinite(v["x_echoing"]))]
    assert len(none) == 1, none
    a, b = none[0]
    G.callout(svg, xm((v["moment"][a] + v["moment"][b]) / 2), ym(0.0) - 2, "from no start does a level ray turn back", -24, -38)
    height = G.footnote(svg, [SOURCE + " turn", "lift1231 D 3.5, M 192"], "", [], 466, "github.com/nmoinvaz/choptuik-large-d")
    save(svg, height, TURN_SVG)
    print("moment wall echoing held")
    for i in range(0, len(rows), 8):
        print(rows[i]["moment"], rows[i]["x_wall"] or "-", rows[i]["x_echoing"] or "-", rows[i]["x_held"])


DRIFT_BOX = (64, 140, 236, 300, 34)                         # left, top, width, height of the first panel, and the gap between panels
DRIFT_X, DRIFT_Y = (0.02, 0.2), (-2.0, 0.4)


def drift_axes(svg, k, under=None):
    x, y, w, h, gap = DRIFT_BOX
    x0 = x + k * (w + gap)
    if under:
        under(G.Axis(*DRIFT_X, x0, x0 + w), G.Axis(*DRIFT_Y, y + h, y))
    return G.axes(svg, x0, y, w, h, DRIFT_X, DRIFT_Y, "distance from the center, x", "outward push, y" if k == 0 else "y", xfmt=lambda v: f"{v:g}",
                  yfmt=lambda v: f"{v:g}" if k == 0 else "")


def graph_drift():
    pts, edge = table(L.PULSE_CSV), table(L.EDGE_CSV); red = M.colors()["ring"]; ray = M.colors()["ray"]
    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, "Does the closed spell lose the ray?", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "One start: the ray that circles for ever at D = 3.45.  Where it is, and how it points, each time the trap reopens.", size=13)
    svg.text(20, 70, "Shaded: from here, at a reopening, a ray is still inside x = 0.3 after one more half echo (light) or six more (dark).", size=13)
    svg.text(20, 88, "Unshaded at the left edge too: from there a ray is past x = 0.3 within the half echo.", size=13)
    for k, D in enumerate(("3.45", "3.475", "3.5")):
        x, y, w, h, gap = DRIFT_BOX
        svg.text(x + k * (w + gap) + w / 2, 116, f"D = {D}", size=15, fill=G.INK, anchor="middle", weight="bold")

        def shade(xm, ym, D=D):
            dy = (L.EY[1] - L.EY[0]) / L.EY[2]
            for level, opacity in ((1, 0.14), (L.MORE, 0.55)):
                d = []
                for r in edge:
                    if r["D"] == D and int(r["more_pulses"]) == level:
                        a, b, c = float(r["x_from"]), float(r["x_to"]), float(r["y"])
                        a, b = max(a, DRIFT_X[0]), min(b, DRIFT_X[1])
                        if b > a and DRIFT_Y[0] < c < DRIFT_Y[1]:
                            d.append(f"M{xm(a):.1f},{ym(c + dy / 2):.1f}H{xm(b):.1f}V{ym(c - dy / 2):.1f}H{xm(a):.1f}Z")
                if d:
                    svg.add(f'<path d="{"".join(d)}" fill="{red}" fill-opacity="{opacity}"/>')
        xm, ym = drift_axes(svg, k, shade)
        mine = [r for r in pts if r["D"] == D]
        inside = [r for r in mine if float(r["x"]) < DRIFT_X[1] and DRIFT_Y[0] < float(r["y"]) < DRIFT_Y[1]]
        if len(inside) > 1:
            svg.add('<polyline fill="none" stroke-dasharray="3 3" stroke="' + ray + '" points="' +
                    " ".join(f"{xm(float(r['x'])):.1f},{ym(float(r['y'])):.1f}" for r in inside) + '"/>')
        for r in inside:
            i = int(r["reopening"]); dot(svg, f"drift{D}", i, xm(float(r["x"])), ym(float(r["y"])), ray, 4.5)
        if D == "3.45":
            px, py = xm(float(mine[0]["x"])), ym(float(mine[0]["y"]))
            G.callout(svg, px, py, f"all {len(mine)} reopenings here", 30, -40)
        else:
            for r in inside:
                svg.text(xm(float(r["x"])) + 8, ym(float(r["y"])) - 7, r["reopening"], size=12, fill=G.INK, weight="bold")
            out = next((r for r in mine if r not in inside), None)
            where = f"{out['reopening']}: gone, at x = {float(out['x']):.2f}" if out else f"{inside[-1]['reopening']}: outside the shade"
            svg.text(x + k * (w + gap) + w - 6, ym(-1.8), where, size=11, fill=G.INK, anchor="end", weight="bold")
    height = G.footnote(svg, [SOURCE + " drift", "lowDmac15 D 3.45, 3.475, M 160; lift1231 D 3.5, M 192"], "", [], 494, "github.com/nmoinvaz/choptuik-large-d")
    save(svg, height, DRIFT_SVG)
    print("D reopening x y stays_one_more")
    for r in pts:
        print(r["D"], r["reopening"], r["x"], r["y"], r["stays_one_more"])


# ---------------------------------------------------------------------------------------------- the movie
def key(s):
    return f"{s / M.HALVES * M.MOVE / M.DUR:.6f}".rstrip("0").rstrip(".") or "0"


def area_keys(bg, D):
    """moments in half echoes, and the shaded area's x from and x to at each (nan while the trap is closed)"""
    T = bg.Delta / 2; closes, again = spells(D); one = []
    for i in range(FRAMES):
        t = L.trap(bg, i / FRAMES * T); one.append((i / FRAMES, *((np.nan, np.nan) if t is None else (t[2], t[1]))))
    for s, side in ((closes, -1), (again, 1)):              # the area has shrunk to nothing where the trap shuts
        t = L.trap(bg, (s + side * 2e-5) * T)   # the table rounds the moment to 1e-5; one.append((s, t[0], t[0]))
    one.sort(key=lambda r: r[0])
    rows = [(k + s, a, b) for k in range(M.HALVES) for s, a, b in one]
    rows.append((float(M.HALVES), rows[0][1], rows[0][2]))
    return np.array(rows)


def stage(svg, ident, cx, D, bg):
    svg.add(f'<g id="panel-{ident}" data-cx="{num(cx)}" data-cy="{num(CY)}" data-r="{num(R)}">')
    keys = area_keys(bg, D); red = M.colors()["ring"]; times, mid, width = [], [], []; last = M.radius(keys[0, 1], R)
    for s, a, b in keys:
        if np.isnan(a):
            times.append(key(s)); mid.append(num(last)); width.append("0")
        else:
            r0, r1 = M.radius(a, R), M.radius(b, R); last = (r0 + r1) / 2
            times.append(key(s)); mid.append(num(last)); width.append(num(r1 - r0))
    times.append("1"); mid.append(mid[-1]); width.append(width[-1])
    svg.add(f'<circle class="area" data-panel="{ident}" cx="{num(cx)}" cy="{num(CY)}" r="{mid[0]}" fill="none" stroke="{red}" stroke-width="{width[0]}" '
            f'stroke-opacity="0.3">{M.animate("r", times, mid)}{M.animate("stroke-width", times, width)}</circle>')
    svg.add(f'<circle cx="{num(cx)}" cy="{num(CY)}" r="{num(R)}" fill="none" stroke="{G.INK}" stroke-width="2"/>')
    for x in (0.1, 0.25, 0.5):
        svg.add(f'<circle cx="{num(cx)}" cy="{num(CY)}" r="{num(M.radius(x, R))}" fill="none" stroke="{G.GRID}" stroke-width="1"/>')
    svg.add(f'<circle cx="{num(cx)}" cy="{num(CY)}" r="2" fill="{G.INK_SOFT}"/>')
    svg.text(cx, CY - R - 7, "light cone", size=11, anchor="middle")
    svg.add("</g>")


def strip(svg, ident, cx, D, bg):
    """the pulse of gravity over one half echo, with the spell in which there is no trap, and a mark that goes through it in every half echo"""
    half, top, h, _, lo, hi = *STRIP[:3], None, *STRIP[4:]
    T = bg.Delta / 2; closes, again = spells(D); x0, x1 = cx - half, cx + half
    s = np.arange(FRAMES + 1) / FRAMES; g = np.array([L.gravity(bg, v * T)[0] for v in s])
    assert lo < g.min() and g.max() < hi, (g.min(), g.max())
    px = x0 + (x1 - x0) * s; py = top + h - (g - lo) / (hi - lo) * h
    red = M.colors()["ring"]
    svg.add(f'<rect x="{num(x0)}" y="{top}" width="{num(x1 - x0)}" height="{h}" fill="{red}" fill-opacity="0.3"/>')
    svg.add(f'<rect x="{num(x0 + (x1 - x0) * closes)}" y="{top}" width="{num((x1 - x0) * (again - closes))}" height="{h}" fill="{G.SURFACE}"/>')
    for v in (0.4, 0.6, 0.8):
        y = top + h - (v - lo) / (hi - lo) * h
        svg.line(x0, y, x1, y, G.GRID); svg.text(x0 - 4, y + 4, f"{v:g}", size=10, anchor="end")
    svg.line(x0, top + h, x1, top + h, G.INK_SOFT)
    svg.text(x0 + (x1 - x0) * (closes + again) / 2, top + 13, "no trap", size=11, anchor="middle")
    svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="1.8" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in zip(px, py)) + '"/>')
    times, xs, ys = [], [], []
    for k in range(M.HALVES):
        for i in range(FRAMES + 1):
            times.append(key(k + s[i])); xs.append(num(px[i])); ys.append(num(py[i]))
    times.append("1"); xs.append(xs[-1]); ys.append(ys[-1])
    svg.add(f'<circle class="mark" data-panel="{ident}" data-x0="{num(x0)}" data-x1="{num(x1)}" cx="{xs[0]}" cy="{ys[0]}" r="4.5" fill="{G.INK}">'
            f'{M.animate("cx", times, xs)}{M.animate("cy", times, ys)}</circle>')


def bundles(bgdir):
    return [(panel, D, off) for movie, panel, D, kind, off in M.panels(bgdir) if movie == "three"]


def movie(bgdir):
    svg = G.Svg(880, surface=G.SURFACE)
    svg.text(20, 30, "The echo opens and closes a trap for light", size=19, fill=G.INK, weight="bold")
    svg.text(20, 52, "Shaded: where light could circle if the space-time stood still at that moment.  The same twelve rays fly through the real, echoing one.",
             size=13)
    starts = {panel: (D, start) for panel, D, start in bundles(bgdir)}
    assert [p for p, _, _ in PANELS] == list(starts), starts.keys()
    for panel, D, cx in PANELS:
        bg = lr.State(M.bg_path(bgdir, D)); x0, y0, _ = starts[panel][1]
        xs, phis, left = M.integrate(M.first(bgdir, D, "echo"), x0, y0, M.half_echo(bgdir, D), M.HALVES)
        svg.text(cx, 84, f"D = {D:g}", size=15, fill=G.INK, anchor="middle", weight="bold")
        stage(svg, panel, cx, D, bg); M.rays(svg, panel, cx, CY, R, xs, phis, left); M.counters(svg, cx, 402, phis, left)
        strip(svg, panel, cx, D, bg)
        print(panel, "left after", " ".join("-" if np.isinf(v) else f"{v:.2f}" for v in left), flush=True)
    svg.text(440, 440, "gravity at its strongest place, 2m/r, through one half echo", size=12, anchor="middle")
    M.clock(svg, 140, 740, 552)
    for i, line in enumerate((
            "Each dot is a ray of light; its tail shows where it has just been. The twelve start on the circle that light follows for ever at D = 3.4.",
            "The picture is the flat slice through the center, shrinking with the solution. A ray that crosses the light cone is gone.",
            "Shaded ring: the trap of that moment. It grows, shrinks to nothing and is born again once in every half echo.",
            "A ray is not held by the shade: it is moving while the shade changes. At D = 3.4 the rays stay even across the spells with no trap.",
            "The middle is drawn larger: the thin circles lie at 1/10, 1/4 and 1/2 of the way to the light cone.")):
        svg.text(20, 620 + 18 * i, line, size=12.5)
    save(svg, 620 + 18 * 4 + 20, MOVIE_SVG)


# ---------------------------------------------------------------------------------------------- checks
def marks(name):
    root = ET.parse(os.path.join(HERE, name)).getroot()
    return {(c.get("data-s"), int(c.get("data-i"))): (float(c.get("cx")), float(c.get("cy"))) for c in root.iter(NS + "circle") if c.get("class") == "pt"}


def expected():
    """the same marks from the tables"""
    out = {TURN_SVG: {}, DRIFT_SVG: {}}
    rows, v = turn_series(); xm, ym = turn_axes(G.Svg(880, surface=G.SURFACE))
    for name, col in (("wall", "x_wall"), ("echo", "x_echoing"), ("held", "x_held")):
        for i, r in enumerate(rows):
            if r[col] and (r["open"] == "1" or col == "x_echoing"):
                out[TURN_SVG][name, i] = (xm(float(r["moment"])), ym(float(r[col])))
    for k, D in enumerate(("3.45", "3.475", "3.5")):
        xm, ym = drift_axes(G.Svg(880, surface=G.SURFACE), k)
        for r in table(L.PULSE_CSV):
            if r["D"] == D and float(r["x"]) < DRIFT_X[1] and DRIFT_Y[0] < float(r["y"]) < DRIFT_Y[1]:
                out[DRIFT_SVG][f"drift{D}", int(r["reopening"])] = (xm(float(r["x"])), ym(float(r["y"])))
    return out


def animated(c):
    """{attribute: (moments in half echoes, values)} of one element"""
    out = {}
    for a in c.findall(NS + "animate"):
        kt = np.array(a.get("keyTimes").split(";"), float)
        out[a.get("attributeName")] = (np.minimum(kt * M.DUR / M.MOVE * M.HALVES, M.HALVES), np.array(a.get("values").split(";"), float))
    return out


def check(bgdir, mutate):
    bad = []

    def say(ok, text):
        print(("PASS " if ok else "FAIL ") + text, flush=True)
        if not ok:
            bad.append(text)
    for name, want in expected().items():
        got = marks(name)
        if mutate == "point" and name == TURN_SVG:
            k = ("echo", 20); got[k] = (got[k][0], got[k][1] + 2)
        miss = max((math.dist(got[k], want[k]) for k in want if k in got), default=math.inf)
        say(set(got) == set(want) and miss < 0.05, f"{name}: {len(got)} marks against {len(want)} rows of the tables, farthest {miss:.3f} px (bar 0.05)")
    dots = M.drawn(MOVIE_SVG); root = ET.parse(os.path.join(HERE, MOVIE_SVG)).getroot()
    area = {c.get("data-panel"): animated(c) for c in root.iter(NS + "circle") if c.get("class") == "area"}
    mark = {c.get("data-panel"): (animated(c), float(c.get("data-x0")), float(c.get("data-x1"))) for c in root.iter(NS + "circle") if c.get("class") == "mark"}
    for panel, D, (x0, y0, _) in bundles(bgdir):
        bg = lr.State(M.bg_path(bgdir, D)); T = bg.Delta / 2
        d = dots[panel]; assert sorted(d) == list(range(M.NBUNDLE)), f"{panel}: rays missing"
        if mutate == "shift" and panel == "D3.5":
            h, q, tr = d[3]; q = q.copy(); q[50] += 0.02; d[3] = (h, q, tr)
        left = {j: float(v) for j, v in enumerate(M.integrate(M.first(bgdir, D, "echo"), x0, y0, M.half_echo(bgdir, D), M.HALVES)[2])}
        use = {j: d[j][0] <= min(left[j], M.HALVES) + 1e-4 for j in d}
        halves = np.unique(np.concatenate([d[j][0][use[j]] for j in d]))
        ref = M.reference(M.second(bgdir, D, "echo"), x0, y0, halves * T); at = 0.0; out = 0
        for j, (h, q, _) in d.items():
            h, p = h[use[j]], M.plane(q[use[j]]); miss = np.hypot(*(p - ref[np.searchsorted(halves, h), j]).T)
            at = max(at, float(np.where(np.isnan(miss), np.inf, miss).max()))
            out += int((left[j] < M.HALVES) != (abs(np.hypot(*ref[np.searchsorted(halves, h[-1]), j]) - 1) < 0.01))
        say(at <= M.TOL, f"{MOVIE_SVG} {panel}: drawn frames are within {at:.1e} of the second integrator (bar {M.TOL:g}, the light cone's radius is 1)")
        say(out == 0, f"{MOVIE_SVG} {panel}: {sum(v < M.HALVES for v in left.values())} rays leave; {out} disagree with the second integrator")
        (s, mid), (_, width) = area[panel]["r"], area[panel]["stroke-width"]
        if mutate == "late":
            s = s + 0.1
        miss = 0.0; wrong = 0; shut = 0
        for t, m, w in zip(s[:-1], mid[:-1], width[:-1]):
            v = t % 1; got = L.trap(bg, v * T, L.NX[1]); closes, again = spells(D)
            if min(abs(v - closes), abs(v - again), abs(v - closes - 1), abs(v - again + 1)) < 1e-3:
                continue                                     # the keys at which the area is nothing
            if got is None or w == 0:
                wrong += (got is None) != (w == 0); shut += w == 0
                continue
            miss = max(miss, abs(((m - w / 2) / R) ** 2 - got[2]), abs(((m + w / 2) / R) ** 2 - got[1]))
        say(wrong == 0 and shut > 20 and miss < TOL_X * 10,
            f"{MOVIE_SVG} {panel}: shaded area at {len(s) - 1} moments, gone at {shut}; {wrong} moments with an area where there is no trap or the "
            f"reverse; its edges within {miss:.1e} in x (bar {TOL_X * 10:g}, the drawing is written to 0.01 px)")
        anim, a, b = mark[panel]; s, px = anim["cx"]; _, py = anim["cy"]; half, top, h, _, lo, hi = *STRIP[:3], None, *STRIP[4:]
        miss = 0.0
        for i in range(0, len(s) - 1, 7):
            v = (px[i] - a) / (b - a); g = lo + (top + h - py[i]) / h * (hi - lo)
            miss = max(miss, abs(g - L.gravity(bg, v * T)[0]), min(abs(v - s[i] % 1), abs(v - s[i] % 1 - 1), abs(v - s[i] % 1 + 1)) * 0.1)
        say(miss < TOL_G, f"{MOVIE_SVG} {panel}: the gravity mark is at the metric's value and the clock's moment within {miss:.1e} (bar {TOL_G:g})")
    print("FAILED" if bad else "all checks passed")
    return 1 if bad else 0


def main(argv):
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    cmd = "check" if "check" in kw else next((v for v in argv if not v.startswith("--")), "")
    mutate = kw.get("mutate", "")
    assert cmd in ("graphs", "movie", "check") and mutate in (("", "point", "shift", "late") if cmd == "check" else ("",)), __doc__
    if cmd == "graphs":
        graph_turn(); graph_drift()
        return 0
    assert "bg" in kw, __doc__
    if cmd == "check":
        return check(kw["bg"], mutate)
    movie(kw["bg"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
