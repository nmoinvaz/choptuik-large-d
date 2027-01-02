#!/usr/bin/env python3
"""The figures of the paper, as SVG. A column is 326 px wide and a page 672 px, so that 12 px print at 9 pt, the size of the captions. Colors: one per solution, hp/solution_colors.py.
  echo.svg       the field of Choptuik's solution inside the past light cone at D = 4, and at the center against -ln T    solver/newmath/cone_field.csv, family_fields.csv
  six.svg        the field at the center of solutions 1 to 6 at D = 4                                                family_fields.csv
  modesfour.svg  two copies that leave Choptuik's solution, and the growing rates of solutions 1 to 6, at D = 4      threshold_copies.csv, growth_flow.csv, growth_flow_forecast.csv
  family.svg     the echoing period of solutions 1 to 11 against D, and at D = infinity                              paper/family/solutions_all_D.csv, ladder_law_solutions.csv, flow_period_walk6.csv (the line of solution 6)
  separate.svg   the misfit against the period and the amplitude at D = infinity, as arrows on color                  miss_map.csv, ladder_law_solutions.csv
  steps.svg      the step of omega^2 from each solution solved at D = infinity to the next                           ladder_law_solutions.csv, ladder_inf_high.csv
  law.svg        period times sqrt(D - 2) against k/(D - 2), and the scaling law                                     solutions_all_D.csv, limit_walk_points.csv, limit_curve.csv
  passages.svg   rates of a test field: without an echo against the rate at which the field rises, and on solutions 1 to 11  why_count_lines.csv, no_echo_phase.csv, mode_field.csv
  curves.svg     solutions 1 to 11 at D = infinity as curves in the Minkowski plane, at the center                   ladder_law_shapes.csv, ladder_law_solutions.csv
  spiral.svg     the second order of the far part's factor in the complex plane, omega 8 to 28, derived and computed  tail_resonances.csv (between its rows: ladder_law_resonance.py)
  derived.svg    the period from the expansion around D = infinity against the solved one                            large_d_series.csv (through large_d_period.py), large_d_period_test.csv

    python3 plot_figures.py [OUTDIR] [--check] [--only=NAME,NAME]     --check draws into a temporary folder and compares"""
import base64
import csv
import math
import re
import struct
import sys
import tempfile
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; IC = ROOT / "solver/inner_conv"; sys.path[:0] = [str(ROOT / "hp")]
import data_graphs as G
from solution_colors import ramp

CHECK = "--check" in sys.argv; ONLY = next((a[7:].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OUT = Path(tempfile.mkdtemp()) if CHECK else Path(ARGS[0]) if ARGS else HERE
COLUMN, PAGE = 326, 672; COL = ramp(list(range(1, 12))); INK, SOFT, GRID = G.INK, G.INK_SOFT, G.GRID; PALE = "#9a958c"; NEW = "solver/newmath/"; IN = "solver/inner_conv/data/"
plain = lambda v: f"{v:g}".replace("-", "−")


def rows(name): return list(csv.DictReader(x for x in open(ROOT / name, newline="", encoding="utf-8") if x[0] != "#"))


def sheet(width): return G.Svg(width, surface="#ffffff")


def save(svg, name, height): (OUT / f"{name}.svg").write_text(re.sub(r"<style>.*?</style>\n?", "", svg.finish(height), flags=re.S), encoding="utf-8")      # without the rules for a dark browser, which know only some of the colors


def text(svg, x, y, s, c=INK, at="start", size=12, turn=0):
    svg.add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{c}" text-anchor="{at}"' + (f' transform="rotate({turn} {x:.1f} {y:.1f})"' if turn else "") + f'>{G.esc(s)}</text>')


def line(svg, pts, c=INK, w=1.4, dash=""):
    keep = pts[:1]
    for q in pts[1:]:
        if abs(q[0] - keep[-1][0]) + abs(q[1] - keep[-1][1]) >= 0.5: keep.append(q)
    svg.add(f'<polyline fill="none" stroke="{c}" stroke-width="{w}"' + (f' stroke-dasharray="{dash}"' if dash else "") + ' stroke-linejoin="round" points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in keep) + '"/>')


def dot(svg, x, y, c, r=3, edge=0.7): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c}" stroke="#ffffff" stroke-width="{edge}"/>')


def ring(svg, x, y, c, r=3.4, w=1.5, fill="#ffffff"): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{c}" stroke-width="{w}"/>')


def box(svg, x, y, w, h, c=INK, fill="none"): svg.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" fill="{fill}" stroke="{c}" stroke-width="1"/>')


def dots(svg, pts, c, r=3, apart=6.5):
    last = None
    for x, y in pts:
        if last is None or math.hypot(x - last[0], y - last[1]) >= apart: dot(svg, x, y, c, r); last = (x, y)
    if pts and last != pts[-1]: dot(svg, *pts[-1], c, r)


def arrow(svg, x0, x1, y, c=INK):
    """a double arrow from x0 to x1"""
    svg.line(x0, y, x1, y, c, 1.2)
    for x, d in ((x0, 6), (x1, -6)): svg.add(f'<polygon fill="{c}" points="{x:.1f},{y:.1f} {x + d:.1f},{y - 3.2:.1f} {x + d:.1f},{y + 3.2:.1f}"/>')


def frame(svg, x, y, w, h, X, Y, xname, yname, xticks, yticks, xfmt=plain, yfmt=plain, left=34, grid=True):
    """axes with both names, the ticks given; X and Y map a value to a pixel"""
    for v in xticks:
        if grid: svg.line(X(v), y, X(v), y + h, GRID)
        svg.line(X(v), y + h, X(v), y + h + 4, SOFT); text(svg, X(v), y + h + 16, xfmt(v), SOFT, "middle", 11.5)
    for v in yticks:
        if grid: svg.line(x, Y(v), x + w, Y(v), GRID)
        text(svg, x - 6, Y(v) + 4, yfmt(v), SOFT, "end", 11.5)
    svg.line(x, y + h, x + w, y + h, SOFT); svg.line(x, y, x, y + h, SOFT); text(svg, x + w / 2, y + h + 32, xname, INK, "middle")
    if yname: text(svg, x - left, y + h / 2, yname, INK, "middle", turn=-90)


def span(lo, hi, a, b, log=False): return G.Axis(lo, hi, a, b, log)


def light(svg, x, y, w, h, X, Y, xname, yname, xticks, yticks, xfmt=plain, yfmt=plain, left=34):
    """as frame, with level grid lines only and no line at the left"""
    for v in yticks: svg.line(x, Y(v), x + w, Y(v), "#eceae5"); text(svg, x - 7, Y(v) + 4, yfmt(v), SOFT, "end", 11.5)
    for v in xticks: svg.line(X(v), y + h, X(v), y + h + 4, PALE); text(svg, X(v), y + h + 17, xfmt(v), SOFT, "middle", 11.5)
    svg.line(x, y + h, x + w, y + h, PALE); text(svg, x + w / 2, y + h + 34, xname, INK, "middle"); text(svg, x - left, y + h / 2, yname, INK, "middle", turn=-90)


def inside(p, a, rim): return sum((v > a) != (t > a) and p < (q - u) * (a - v) / (t - v) + u for (u, v), (q, t) in zip(rim, rim[1:] + rim[:1])) % 2 == 1


def badge(svg, x, y, s, r=7.5, open_=False): svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{"#ffffff" if open_ else INK}" stroke="{INK}" stroke-width="{1.4 if open_ else 0}"/>'); text(svg, x, y + 4, s, INK if open_ else "#ffffff", "middle", 11.5)


def png(A):
    """an array of rows of RGB bytes as PNG, each byte stored as the difference to the pixel on its left"""
    B = A.astype(int); B[:, 1:] -= A[:, :-1].astype(int); raw = b"".join(b"\1" + (r % 256).astype("uint8").tobytes() for r in B); part = lambda t, d: struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d))
    return b"\x89PNG\r\n\x1a\n" + part(b"IHDR", struct.pack(">IIBBBBB", A.shape[1], A.shape[0], 8, 2, 0, 0, 0)) + part(b"IDAT", zlib.compress(raw, 9)) + part(b"IEND", b"")


PICTURE = re.compile(r"data:image/png;base64,([A-Za-z0-9+/=]+)")


def pixels(code):
    """the pixels of an image made by png(), and its width"""
    import numpy as np
    d = base64.b64decode(code); w, h = struct.unpack(">II", d[16:24]); n = struct.unpack(">I", d[33:37])[0]; return np.cumsum(np.frombuffer(zlib.decompress(d[41:41 + n]), "uint8").reshape(h, 3 * w + 1)[:, 1:].reshape(h, w, 3), axis=1) % 256


def same(a, b):
    """two figures with the same text whose images differ by at most 2 of 255, since zlib and the last digit differ between machines"""
    p, q = PICTURE.findall(a), PICTURE.findall(b)
    return PICTURE.sub("", a) == PICTURE.sub("", b) and len(p) == len(q) and all((u := pixels(c)).shape == (v := pixels(d)).shape and abs(u - v).max() <= 2 for c, d in zip(p, q))


def solved():
    """solution -> its (D, period) at every solved dimension"""
    out = {}
    for r in rows("paper/family/solutions_all_D.csv"):
        if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and r["method"] != "fit": out.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
    for v in out.values(): v.sort()
    return out


def infinite():
    """solution -> (period, omega) at D = infinity"""
    return {int(r["solution"]): (float(r["Delta"]), float(r["omega"])) for f in ("ladder_law_solutions.csv", "ladder_inf_high.csv") for r in rows(IN + f)}


def fields():
    """solution -> (time, field) at the center over one period, and solution -> period"""
    out, period = {}, {}
    for r in rows(NEW + "family_fields.csv"): out.setdefault(int(r["solution"]), []).append((float(r["time"]), float(r["field"]))); period[int(r["solution"])] = float(r["period"])
    return out, period


STEPS = (0, 0.25, 0.5, 0.75, 1, 1.25, 1.5)


def tint(color, share):
    """a color mixed into white"""
    return "#%02x%02x%02x" % tuple(round(255 + share * (int(color[i:i + 2], 16) - 255)) for i in (1, 3, 5))


def tone(n, sign):
    """the n-th step of |field| from the palette of family.svg: warm where the field is positive, cold where it is negative"""
    return tint(ramp(list(range(-7, 8)))[sign * (n + 1)], 0.50 + 0.06 * n)


def beyond(k):
    """solutions after 11: from the red of 11 to a dark red at 125"""
    t = math.log(k / 11) / math.log(125 / 11); return "#%02x%02x%02x" % tuple(round(u + t * (v - u)) for u, v in zip((int(COL[11][i:i + 2], 16) for i in (1, 3, 5)), (0x4a, 0x10, 0x2c)))


def finer(ray, parts=6):
    """the field along a light ray at more points, by a cubic through the values and slopes at the given ones"""
    x, v = zip(*ray); m = [(v[1] - v[0]) / (x[1] - x[0])] + [((v[i] - v[i - 1]) / (x[i] - x[i - 1]) * (x[i + 1] - x[i]) + (v[i + 1] - v[i]) / (x[i + 1] - x[i]) * (x[i] - x[i - 1])) / (x[i + 1] - x[i - 1]) for i in range(1, len(x) - 1)] + [(v[-1] - v[-2]) / (x[-1] - x[-2])]; out = []
    for i in range(len(x) - 1):
        h = x[i + 1] - x[i]
        for k in range(parts): t = k / parts; out.append((x[i] + t * h, (1 + 2 * t) * (1 - t) ** 2 * v[i] + t * (1 - t) ** 2 * h * m[i] + t * t * (3 - 2 * t) * v[i + 1] + t * t * (t - 1) * h * m[i + 1]))
    return out + [ray[-1]]


def above(ray, sign, level):
    """the stretches of a light ray, as fractions of its length, on which sign times the field exceeds a level"""
    out, start = [], None
    for (x0, v0), (x1, v1) in zip(ray, ray[1:]):
        a, b = sign * v0 - level, sign * v1 - level
        if a > 0 and start is None: start = x0
        if a * b < 0:
            x = x0 + (x1 - x0) * a / (a - b)
            if b > 0: start = x
            else: out.append((start, x)); start = None
    return out + ([(start, ray[-1][0])] if start is not None else [])


def region(svg, rays, sign, level, color):
    """fills where sign times the field exceeds a level; rays: (pixel of the time, pixel of the radius as a function, field along the ray)"""
    alive = []
    def close(c): svg.add(f'<polygon fill="{color}" points="' + " ".join(f"{x:.2f},{y:.2f}" for x, y in c[0] + c[1][::-1]) + '"/>')
    for x, y, ray in rays:
        new = above(ray, sign, level); keep = []
        for a, b in new:
            old = next((c for c in alive if c[2][0] < b and a < c[2][1]), None)
            if old: alive.remove(old)
            else: old = [[(x, y((a + b) / 2))], [(x, y((a + b) / 2))], None]
            old[0].append((x, y(a))); old[1].append((x, y(b))); old[2] = (a, b); keep.append(old)
        for c in alive: close(c)
        alive = keep
    for c in alive: close(c)


def echo():
    svg = sheet(COLUMN); x, y, w, h = 42, 6, 278, 176; X, Y = span(1, -0.03, x, x + w), span(0, 1.62, y + h, y); ray = {}
    for r in rows(NEW + "cone_field.csv"): ray.setdefault((float(r["time"]), float(r["cone"])), []).append((float(r["x"]), float(r["field"])))
    ray = [(math.log(t), math.log(c), v) for (t, c), v in sorted(ray.items(), reverse=True)]; half = len(ray) - 1; fall = ray[-1][0]
    places = [i for i, (a, _) in enumerate(ray[0][2]) if not i or a > 0.012]

    def at(place):
        """time, radius of the cone and the field along the light ray at a fractional place, half a period being one"""
        m, i = divmod(place * half, half); j = min(int(i), half - 1); u = i - j; (t0, c0, a), (t1, c1, b) = ray[j], ray[j + 1]
        return math.exp(t0 + u * (t1 - t0) + m * fall), math.exp(c0 + u * (c1 - c0) + m * fall), [(a[n][0], (-1) ** m * (a[n][1] + u * (b[n][1] - a[n][1]))) for n in places]

    def steps(U, V, first):
        """the field in steps of equal height, and the edge of the cone"""
        part, n = [at(first)], first
        while U(0) - U(part[-1][0]) > 1:
            n += 0.0005; q = at(n)
            if U(q[0]) - U(part[-1][0]) >= 0.4 or U(0) - U(q[0]) <= 1: part.append(q)
        rays = [(U(t), lambda f, r=r: V(f * r), finer(v)) for t, r, v in part]
        for sign in (1, -1):
            for k, level in enumerate(STEPS): region(svg, rays, sign, level, tone(k, sign))
        line(svg, [(U(t), V(r)) for t, r, _ in part] + [(U(0), V(0))], INK, 1.8)
    frame(svg, x, y, w, h, X, Y, "time T left at the center", "radius r", (1, 0.5, 0), (0, 1), grid=False, left=26); steps(X, Y, 0)
    # the small box holds what the inset shows: times 1/big to -0.03/big, radii 0 to 1.62/big
    big = math.exp(-2 * fall); bx, bw, by, bh = X(0.385), x + w - X(0.385), y + 32, 66; U, V = span(1 / big, -0.03 / big, bx, bx + bw), span(0, 1.62 / big, by + bh, by); a, b, c = X(1 / big), X(-0.03 / big), Y(1.62 / big)
    svg.add(f'<polygon fill="#f4f2ee" points="{bx:.1f},{by + bh:.1f} {bx + bw:.1f},{by + bh:.1f} {b:.1f},{c:.1f} {a:.1f},{c:.1f}"/>'); box(svg, bx, by, bw, bh, PALE, "#ffffff"); steps(U, V, 2); box(svg, a, c, b - a, Y(0) - c, PALE); dot(svg, X(0), Y(0), INK, 3.2, 0)
    for i, t in enumerate(("the small corner: the same", "picture, 31 times smaller")): text(svg, bx + bw, y + 10 + 14 * i, t, at="end", size=11.5)
    t, c, _ = at(0.12); svg.line(X(t), Y(0), X(t), Y(c) + 7, INK, 1); svg.add(f'<polygon fill="{INK}" points="{X(t):.1f},{Y(c) + 2:.1f} {X(t) - 3.2:.1f},{Y(c) + 9:.1f} {X(t) + 3.2:.1f},{Y(c) + 9:.1f}"/>'); text(svg, X(t) + 6, Y(0.72), "light ray", INK)
    text(svg, X(0.985), Y(0) - 6, "center"); text(svg, X(0.985), Y(1.42), "past light cone"); text(svg, x + w + 5, y + h + 32, "singularity", at="end"); text(svg, X(0.60), Y(0.16), "ϕ > 0", "#ffffff", "middle"); text(svg, X(0.255), Y(0.13), "ϕ < 0", INK, "middle")
    F, period = fields(); d = period[1]; y2, h2 = y + h + 46, 92; X, Y = span(0, 3 * d, x, x + w), span(-1.9, 3.1, y2 + h2, y2); wave = [(t + m * d, v) for m in range(3) for t, v in F[1]]
    frame(svg, x, y2, w, h2, X, Y, "time −ln T at the center", "field ϕ", (0, 2, 4, 6, 8, 10), (-1, 0, 1), left=26)
    for sign in (1, -1):
        for k, level in enumerate(STEPS):
            run = []
            for t, v in wave + [(3 * d, 0)]:
                if sign * v > level + 1e-9: run.append((t, v))
                elif run: svg.add(f'<polygon fill="{tone(k, sign)}" points="{X(run[0][0]):.2f},{Y(sign * level):.2f} ' + " ".join(f"{X(a):.2f},{Y(b):.2f}" for a, b in run) + f' {X(run[-1][0]):.2f},{Y(sign * level):.2f}"/>'); run = []
    line(svg, [(X(t), Y(v)) for t, v in wave], COL[1], 2.2); top = max(F[1], key=lambda q: q[1])[0]
    for m in (0, 1): svg.line(X(top + m * d), Y(1.7), X(top + m * d), Y(2.75), SOFT, 0.8)
    arrow(svg, X(top), X(top + d), Y(2.4)); text(svg, X(top + d) + 6, Y(2.4) + 4, "one period, Δ = 3.45")
    save(svg, "echo", y2 + h2 + 38)


def six():
    F, period = fields(); svg = sheet(COLUMN); x, w, y, h = 74, 246, 6, 330; X, Y = span(0, 23.4, x, x + w), span(-74.5, 2.6, y + h, y)
    for v in (0, 5, 10, 15, 20): svg.line(X(v), y, X(v), y + h, GRID); svg.line(X(v), y + h, X(v), y + h + 4, SOFT); text(svg, X(v), y + h + 16, plain(v), SOFT, "middle", 11.5)
    svg.line(x, y + h, x + w, y + h, SOFT); text(svg, x + w / 2, y + h + 32, "time −ln T at the center", at="middle")
    for k in sorted(F):
        y0 = -12.2 * (k - 1) - 1; d = period[k]
        for sign, share, a, b in ((1, 0.75, 0, d / 2), (-1, 0.4, d / 2, d)):
            svg.add(f'<polygon fill="{tint(COL[k], share)}" points="{X(a):.2f},{Y(y0):.2f} ' + " ".join(f"{X(t):.2f},{Y(y0 + v):.2f}" for t, v in F[k] if a < t < b and sign * v > 0) + f' {X(b):.2f},{Y(y0):.2f}"/>')
        svg.line(x, Y(y0), x + w, Y(y0), SOFT, 0.6)
        line(svg, [(X(t + m * d), Y(y0 + v)) for m in range(1, 7) for t, v in F[k] if t + m * d <= 23.4], COL[k], 1.4); line(svg, [(X(t), Y(y0 + v)) for t, v in F[k]], COL[k], 2.6); dot(svg, X(d), Y(y0), COL[k], 4)
        text(svg, x - 8, Y(y0) - 3, f"solution {k}", COL[k], "end"); text(svg, x - 8, Y(y0) + 12, f"Δ = {d:.2f}", COL[k], "end")
        if k > 3: text(svg, X(d * 0.3), Y(y0 + 0.9), "ϕ > 0" if k == 6 else "+", at="middle", size=12 if k == 6 else 14); text(svg, X(d * 0.8), Y(y0 - 2.9), "ϕ < 0" if k == 6 else "−", at="middle", size=12 if k == 6 else 14)
    text(svg, X(23.3), Y(-7.6), "thin: the next periods", at="end"); svg.line(X(0.7), Y(-72.5), X(0.7), Y(-67.5), INK, 2.5); text(svg, X(1.3), Y(-70) + 4, "height of the bar: ϕ = 5")
    save(svg, "six", y + h + 38)


def modesfour():
    svg = sheet(COLUMN); x, w, y, h = 47, 273, 20, 42; T, R = {}, {}; period = fields()[1][1]
    for r in rows(NEW + "threshold_copies.csv"): T.setdefault(r["copy"], []).append((float(r["tau"]) / period, float(r["center"]), float(r["gravity"])))
    # two strips on one time axis: the field at the center, and below it the largest 2m/r; solution 1 is a pale band under its two copies
    less = tint("#2a78d6", 0.85)
    X, Y = span(0, 1.8, x, x + w), span(-1.95, 1.95, y + h, y); y2, h2 = y + h + 6, 60; V = span(0, 1.12, y2 + h2, y2); text(svg, x, 12, "Two slightly changed copies leave solution 1")
    for v in (0.5, 1, 1.5): svg.line(X(v), y, X(v), y2, GRID)
    svg.line(x, y, x, y + h, SOFT); svg.line(x, Y(0), x + w, Y(0), GRID); text(svg, x - 6, Y(0) + 4, "0", SOFT, "end", 11.5); text(svg, x - 31, y + h / 2, "field ϕ", at="middle", turn=-90)
    frame(svg, x, y2, w, h2, X, V, "time, in periods of solution 1", "", (0, 0.5, 1, 1.5), (0, 1)); text(svg, x - 31, y2 + h2 / 2, "gravity", at="middle", turn=-90); line(svg, [(x, V(1)), (x + w, V(1))], "#8a857c", 1.1, "5 4")
    for k, c, t in (("solution", tint(COL[1], 0.5), 5.5), ("more", COL[1], 2.4), ("less", less, 2.4)): line(svg, [(X(a), Y(b)) for a, b, _ in T[k]], c, t); line(svg, [(X(a), V(b)) for a, _, b in T[k]], c, t)
    a, b, c = T["more"][-1]; dot(svg, X(a), Y(b), COL[1], 3.4); dot(svg, X(a), V(c), COL[1], 4); text(svg, X(a) - 9, V(c) + 3, "more field", COL[1], "end"); text(svg, X(1.25) - 4, V(0) - 5, "less field", less, "end")
    text(svg, X(0.53) - 4, Y(0.75) - 2.5, "band: solution 1", tint(COL[1], 0.75)); text(svg, x + 6, y + h - 3, "at the center"); text(svg, x + 6, V(1) + 14, "2m/r = 1: black hole"); y, h = y2, h2
    y += h + 80; h = 151; X, Y = span(0.5, 6.5, x, x + w), span(0, 3.5, y + h, y); frame(svg, x, y, w, h, X, Y, "number k of the solution", "growth rate λ", range(1, 7), (0, 1, 2, 3)); text(svg, x, y - 26, "Number of growing modes of each solution")
    for r in rows(NEW + "growth_flow_forecast.csv"):
        if r["solution"] == "6" and float(r["D"]) == 4: svg.line(X(6) - 12, Y(float(r["forecast"])), X(6) + 12, Y(float(r["forecast"])), INK, 1.3)
    for r in rows(NEW + "growth_flow.csv"):
        if float(r["D"]) == 4 and int(r["rank"]) < 2 * int(r["solution"]): R.setdefault(int(r["solution"]), {})[int(r["rank"])] = float(r["rate"])
    for k in range(1, 7):
        for v in R[k].values(): dot(svg, X(k), Y(v), COL[k], 3.7, 0.5)
        text(svg, X(k), y - 7, str(len(R[k])), at="middle", size=14)
    svg.line(X(0.62), Y(0.3), X(0.62) + 24, Y(0.3), INK, 1.3); text(svg, X(0.62) + 29, Y(0.3) + 4, "predicted beforehand"); save(svg, "modesfour", y + h + 38)


def family():
    S, I = solved(), infinite(); svg = sheet(PAGE); x, y, w, h = 44, 8, 556, 222; X0, Y = span(0.985, 1100, x, x + w, True), span(0.9, 26, y + h, y, True); X = lambda d: X0(d - 2); far = x + w + 22
    svg.add(f'<rect x="{X(44.4):.1f}" y="{y}" width="{X(92.6) - X(44.4):.1f}" height="{h}" fill="#f1efe9"/>')
    frame(svg, x, y, w, h, X, Y, "dimension D of spacetime", "echoing period Δ", (3, 4, 5, 7, 10, 20, 50, 100, 200, 500, 1000), (1, 2, 5, 10, 20), left=30); svg.line(X(4), y, X(4), y + h, SOFT, 1); text(svg, X(4) + 5, Y(1) - 5, "four dimensions")
    for i, t in enumerate(("the order", "reverses")): text(svg, (X(44.4) + X(92.6)) / 2, y + 16 + 15 * i, t, at="middle")
    for i, t in enumerate(("at low D,", "curves 4 to 11 end where", "the computation ends")): text(svg, X(8.6), Y(20) + 15 + 15 * i, t)
    text(svg, X(15), Y(1.45), "higher number k: longer period", at="middle"); text(svg, X(330), Y(2.5), "higher number k: shorter period", at="middle")
    text(svg, far, y + h + 16, "∞", SOFT, "middle", 14)
    walk = {6: {float(r["D"]): float(r["period"]) for r in rows(NEW + "flow_period_walk6.csv")}}      # points on one grid only: the line runs through them, no dot
    for k in sorted(S, reverse=True):
        p, q = ([(X(d), Y(v)) for d, v in points if 3.01 <= d <= 1002] for points in (S[k], sorted((walk.get(k, {}) | dict(S[k])).items()))); line(svg, q, COL[k], 1.3); dots(svg, p, COL[k], 2.7); dot(svg, far, Y(I[k][0]), COL[k], 3.2)
    for k, d in ((1, 3.5), (2, 3.25), (3, 3.06), (4, 3.16)): v = min(S[k], key=lambda t: abs(t[0] - d))[1]; text(svg, X(d), Y(v) - 8, str(k), COL[k], "middle", 13)
    for k, dx, dy in ((5, 0, -8), (6, 10, 1), (7, 9, -4), (8, 9, -4), (11, 10, -5)): d, v = S[k][0]; text(svg, X(d) + dx, max(Y(v) + dy, 11.5), str(k), COL[k], "middle", 13)
    text(svg, far + 9, Y(I[1][0]) + 1, "1", COL[1], size=13); text(svg, far + 9, Y(I[11][0]) + 7, "11", COL[11], size=13)
    save(svg, "family", y + h + 40)


def separate():
    import numpy as np
    from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
    R = rows(IN + "miss_map.csv"); at = {(float(r["number"]), float(r["ln_size"])): r for r in R}; ns, ls = (sorted({q[i] for q in at}) for i in (0, 1)); grid = lambda f: np.array([[f(at[n, l]) for l in ls] for n in ns])
    # the misfit over its median size among the amplitudes at each number, between the computed points by interpolation
    g = grid(lambda r: complex(float(r["g_re"]), float(r["g_im"]))); g = g / np.median(abs(g), axis=1)[:, None]; P, A = grid(lambda r: 2 * math.pi / float(r["omega"])), grid(lambda r: float(r["A"])); Q = np.c_[7 * P.ravel(), A.ravel()]; near, between = NearestNDInterpolator(Q, g.ravel()), LinearNDInterpolator(Q, g.ravel())
    def misfit(p, a): q = np.c_[7 * np.ravel(p), np.ravel(a)]; z = between(q); return np.where(np.isfinite(z), z, near(q)).reshape(np.shape(p))
    svg = sheet(COLUMN); x, y, w, h = 44, 8, 274, 214; lo, hi, a0, a1 = 1.18, 1.72, 2, 5.8; X, Y = span(lo, hi, x, x + w), span(a0, a1, y + h, y); rim = [(float(p), float(a)) for U, V in ((P[0], A[0]), (P[:, -1], A[:, -1]), (P[-1][::-1], A[-1][::-1]), (P[:, 0][::-1], A[:, 0][::-1])) for p, a in zip(U, V)]
    wheel = np.array([[int(c[i:i + 2], 16) for i in (1, 3, 5)] for c in (G.DARK.get(c, c) for c in [*ramp(list(range(12))).values()][:12] + [ramp(list(range(12)))[0]])], float); hue = lambda z: (lambda t: wheel[t.astype(int) % 12] * (1 - t % 1)[..., None] + wheel[t.astype(int) % 12 + 1] * (t % 1)[..., None])(np.angle(z) / 2 / np.pi % 1 * 12)
    z = misfit(*np.meshgrid(lo + (np.arange(3 * w) + 0.5) / (3 * w) * (hi - lo), a1 - (np.arange(3 * h) + 0.5) / (3 * h) * (a1 - a0))); strong = (1 - np.exp(-abs(z) / 0.55))[..., None]; picture = base64.b64encode(png((255 + strong * (hue(z) - 255)).round().clip(0, 255).astype("uint8"))).decode()
    svg.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="#efede8"/>'); svg.add('<clipPath id="map"><polygon points="' + " ".join(f"{X(min(max(p, lo), hi)):.1f},{Y(min(max(a, a0), a1)):.1f}" for p, a in rim) + f'"/></clipPath><image x="{x}" y="{y}" width="{w}" height="{h}" preserveAspectRatio="none" clip-path="url(#map)" href="data:image/png;base64,{picture}"/>')
    sol = {int(r["solution"]): (2 * math.pi / float(r["omega"]), float(r["A"])) for r in rows(IN + "ladder_law_solutions.csv") if int(r["solution"]) <= 5}; gap, size = 14.6, 4.9
    for i in range(int(w / gap)):
        for j in range(int(h / gap)):
            u, v = x + gap * (i + 0.72), y + gap * (j + 0.5); there = lambda u, v: (lo + (u - x) / w * (hi - lo), a1 - (v - y) / h * (a1 - a0))
            if not all(inside(*there(u + 7 * c, v + 7 * d), rim) and x < u + 6 * c < x + w and v + 6 * d < y + h for c, d in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))) or min(math.hypot(X(p) - u, Y(a) - v) for p, a in sol.values()) < 12: continue
            t = float(np.angle(misfit(*there(u, v)))); c, d = math.cos(t), -math.sin(t); e, f = u + size * c, v + size * d; n = 3.2
            svg.add(f'<path d="M{u - size * c:.1f} {v - size * d:.1f}L{e:.1f} {f:.1f}M{e - n * (0.86 * c - 0.5 * d):.1f} {f - n * (0.86 * d + 0.5 * c):.1f}L{e:.1f} {f:.1f}L{e - n * (0.86 * c + 0.5 * d):.1f} {f - n * (0.86 * d - 0.5 * c):.1f}" fill="none" stroke="#ffffff" stroke-width="1.1" stroke-linecap="round" stroke-linejoin="round"/>')
    for k, (p, a) in sol.items(): badge(svg, X(p), Y(a), str(k))
    svg.line(x, y, x, y + h, PALE); text(svg, X(1.19), Y(3.35), "not computed", SOFT, size=11.5); text(svg, X(1.53), Y(5.15), "not computed", SOFT, size=11.5)
    for v in (2, 3, 4, 5): svg.line(x - 4, Y(v), x, Y(v), PALE)
    light(svg, x, y, w, h, X, Y, "echoing period Δ", "amplitude A", (1.2, 1.3, 1.4, 1.5, 1.6, 1.7), ()); [text(svg, x - 7, Y(v) + 4, str(v), SOFT, "end", 11.5) for v in (2, 3, 4, 5)]; save(svg, "separate", y + h + 40)


def steps():
    I = infinite(); ks = sorted(I); svg = sheet(COLUMN); x, y, w, h = 46, 10, 272, 186; X, Y = span(0.9, 140, x, x + w, True), span(1.7, 3.15, y + h, y); light(svg, x, y, w, h, X, Y, "number k of the solution", "step of ω² to the next solution", (1, 2, 5, 10, 20, 50, 100), (2, 2.5, 3))
    line(svg, [(x, Y(1.89506)), (x + w, Y(1.89506))], INK, 1.3, "5 4"); text(svg, x + 4, Y(1.89506) + 15, "calculated for large k: 1.895")
    p = [(a, math.sqrt(a * b), (I[b][1] ** 2 - I[a][1] ** 2) / (b - a)) for a, b in zip(ks, ks[1:])]; line(svg, [(X(m), Y(v)) for _, m, v in p], "#dcd8d0", 1.6)
    for k, m, v in reversed(p): dot(svg, X(m), Y(v), COL.get(k) or beyond(k), *((4.8, 1) if k < 12 else (2.5, 0.35)))
    for k, m, v in p:
        if k in (1, 2, 5, 11): text(svg, X(m) + (13 if k == 2 else 7), Y(v) + (4 if k == 2 else -5), f"{k} to {k + 1}", COL[k])
    save(svg, "steps", y + h + 40)


def law():
    import numpy as np
    keep = sys.argv; sys.argv = ["limit_next.py"]; sys.path.insert(0, str(IC)); import limit_next as LN; sys.argv = keep; S = solved(); walk = {}
    for r in rows(IN + "limit_walk_points.csv"): walk.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
    svg = sheet(COLUMN); x, y, w, h = 46, 44, 244, 230; lo, hi = 0.018, 1.2; X, Y = span(0.94 * lo, hi, x, x + w, True), span(8.6, 32, y + h, y); f = LN.L.spline(LN.L.curve()); F = [(a, float(f(a))) for a in (lo * (hi / lo) ** (i / 120) for i in range(121))]; least = min(F, key=lambda q: q[1])
    grid = lambda k: [k / (lo * (hi / lo) ** (j / 60)) + 2 for j in range(61)]; L = {k: LN.periods(k, grid(k)) for k in (3, 5, 10, 20, 40)}; at = lambda k, P: sorted((k / (d - 2), P[d] * math.sqrt(d - 2)) for d in P); equal = {}
    # the place where the next solution has the same period: between solved periods up to solution 11, between calculated ones above
    for k in (3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 17, 20, 25, 30, 40):
        one, two = (dict(S[k]), dict(S[k + 1])) if k < 11 else (L.get(k) or LN.periods(k, grid(k)), LN.periods(k + 1, grid(k))); n = np.exp(np.linspace(math.log(k / 0.3), math.log(k / 0.03), 2000)); u, v = (np.interp(np.log(n), [math.log(d - 2) for d in sorted(q) if d > 2], [math.log(q[d]) for d in sorted(q) if d > 2]) for q in (one, two))
        i = int(np.argmax(u > v)); equal[k] = (k / float(n[i]), math.exp(float(u[i])) * math.sqrt(float(n[i])))
    shade = [equal[k] for k in sorted(equal)] + [least] + [q for q in F if q[0] > least[0]] + [q for q in reversed(at(3, dict(S[3]))) if equal[3][0] < q[0] <= hi]; svg.add('<polygon fill="#ece8dd" points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in shade) + '"/>')
    for k in L:      # the next period is longer at the dots in the shaded part and shorter at the others
        for a, b in at(k, dict((S if k < 12 else walk)[k])):
            if lo <= a <= hi and abs(X(a) - X(equal[k][0])) > 2 and min(math.hypot(X(a) - X(u), Y(b) - Y(v)) for u, v in shade) > 2: assert inside(a, b, shade) == (a > equal[k][0]), f"Fig. 8: the dot of solution {k} at {a:.3f} is on the wrong side of the shaded part"
    light(svg, x, y, w, h, X, Y, "k/(D − 2)", "period Δ times √(D − 2)", (0.02, 0.05, 0.1, 0.2, 0.5, 1), (10, 20, 30)); line(svg, [(X(a), Y(b)) for a, b in F if b <= 32], INK, 1.5, "6 4")
    for k in L:
        c = COL.get(k) or beyond(k); line(svg, [(X(a), Y(b)) for a, b in at(k, L[k])], c, 1.7); dots(svg, [(X(a), Y(b)) for a, b in sorted(at(k, dict((S if k < 12 else walk)[k])), reverse=True) if lo <= a <= hi], c, 3.1, 12); text(svg, x + w + 5, Y(at(k, L[k])[-1][1]) + {3: 13, 5: 11, 10: 10, 20: 6, 40: -1}[k], str(k), c, size=12.5)
    for k in L: ring(svg, X(equal[k][0]), Y(equal[k][1]), COL.get(k) or beyond(k), 4.8, 1.8)
    ring(svg, X(least[0]), Y(least[1]), INK, 4.8, 1.8); text(svg, x + w + 5, Y(28.9), "k =", SOFT); text(svg, X(0.034), Y(30) + 14, "F, the limit for large k")
    ring(svg, x + 6, 9, INK, 4.8, 1.8); text(svg, x + 17, 13, "the next solution has the same period"); svg.add(f'<rect x="{x}" y="20" width="12" height="12" fill="#ece8dd" stroke="{PALE}" stroke-width="0.8"/>'); text(svg, x + 17, 30, "shaded: the next period is longer; white: shorter")
    text(svg, x - 2, y + h + 34, "← high D", SOFT, size=11.5); text(svg, x + w + 30, y + h + 34, "low D →", SOFT, "end", 11.5); save(svg, "law", y + h + 40)


def passages():
    svg = sheet(PAGE); y, h = 38, 236; warm, cold = "#9c2a86", "#8a857c"; x, w = 50, 270; r_ = [float(q["r"]) for q in rows(NEW + "no_echo_phase.csv")][:6]; X, Y = span(0.78, 3.28, x, x + w), span(-0.6, 1.35, y + h, y); text(svg, x, 12, "Without an echo: one more growing mode"); text(svg, x, 28, "from each solution to the next")
    svg.add(f'<rect x="{x}" y="{y}" width="{w}" height="{Y(0) - y:.1f}" fill="#f8eaf5"/><rect x="{x}" y="{Y(0):.1f}" width="{w}" height="{y + h - Y(0):.1f}" fill="#ffffff"/>'); light(svg, x, y, w, h, X, Y, "rate at which the field rises at the center", "growth rate of a test field", (1, 1.5, 2, 2.5, 3), ()); at = {}; mode = {}
    for v in (-0.5, 0, 0.5, 1): text(svg, x - 7, Y(v) + 4, plain(v), SOFT, "end", 11.5)
    for q in rows(NEW + "why_count_lines.csv"): at.setdefault(float(q["r"]), []).append(float(q["rate"]))
    for r in sorted(at):
        for i, v in enumerate(sorted(at[r], reverse=True)): mode.setdefault(i, []).append((r, v))
    for p in mode.values():
        for c, part in ((cold, lambda v: v <= 1e-4), (warm, lambda v: v >= -1e-4)):
            q = [(X(a), Y(b)) for a, b in p if part(b) and 0.78 <= a <= 3.28 and -0.6 <= b <= 1.35]
            if len(q) > 1: line(svg, q, c, 2.4)
    svg.line(x, Y(0), x + w, Y(0), INK, 1.2); text(svg, x + 8, y + 18, "grows", warm, size=13); text(svg, x + 8, y + h - 9, "decays", cold, size=13)
    for i, r in enumerate(r_): badge(svg, X(r), Y(0), str(i), 8, True)
    M = {}
    for r in rows(IN + "mode_field.csv"):
        a, b = float(r["rate_re"]), abs(float(r["rate_im"])); of = M.setdefault(int(r["solution"]), [])
        if r["role"] == "spherical" and a > 1e-3 and abs(complex(a, b) - 1) > 1e-3 and all(abs(a - v) > 1e-3 for v, _ in of): of.append((a, b))
    y, h = 54, 220; x, w = 384, 282; X, Y = span(0.4, 11.6, x, x + w), span(-1.9, 5.3, y + h, y); light(svg, x, y, w, h, X, Y, "number k of the solution", "growth rate of a test field", range(1, 12), (-1, 0, 1, 2, 3, 4, 5), left=30); text(svg, x, 12, "With an echo: two more growing modes"); text(svg, x, 28, "from each solution to the next")
    # the solution's own field and its partner, exact (proof/A_all_modes_shift.md, "The three known rates")
    svg.line(x, Y(0), x + w, Y(0), INK, 1.4); svg.line(x, Y(-1), x + w, Y(-1), INK, 1); text(svg, x + 6, Y(0) + 15, "line at 0: the solution's own field"); text(svg, x + 6, Y(-1) + 15, "line at −1: its partner, no mode of the solution")
    for k in range(1, 12):
        for a, b in M[k]:
            if b > 1e-6: dot(svg, X(k) - 4.3, Y(a - 2), COL[k], 3.1, 0.5); dot(svg, X(k) + 4.3, Y(a - 2), COL[k], 3.1, 0.5)
        text(svg, X(k), y - 7, str(2 * sum(b > 1e-6 for _, b in M[k])), at="middle", size=13)
    text(svg, x - 6, y - 7, "growing:", SOFT, "end", 11.5)
    text(svg, x + 6, Y(3) + 13, "two dots side by side:"); text(svg, x + 6, Y(3) + 27, "a pair of modes"); save(svg, "passages", y + h + 42)


STRETCH = 2.1


def curves():
    """the field at the center is the rapidity of a curve's tangent, the proper time its length (notes/LADDER_LAW.md, "The problem"): kappa t / omega = sum c_m cos(m theta), so the rapidity is -sum c_m sin(m theta) / m"""
    import numpy as np
    I, C, at = infinite(), {}, {}
    for r in rows(IN + "ladder_law_shapes.csv"): C.setdefault(int(r["solution"]), []).append((int(r["harmonic"]), float(r["kappa_t_over_omega_cosine_coefficient"])))
    for k in range(1, 12):      # from 0.22 periods before a turning point over whole periods, the rest by similarity; the end is at (0, 0)
        n = math.ceil(7.5 / I[k][0]); u = np.linspace(0, n * I[k][0], 3000 * n + 1); phi = -sum(c * np.sin(m * (I[k][1] * u - 0.44 * math.pi)) / m for m, c in C[k]); t = np.exp(-u)
        far, high = (np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * u[1])] for f in (np.cosh(phi) * t, np.sinh(phi) * t)); far, high = (v - v[-1] / (1 - t[-1]) for v in (far, high)); at[k] = far / -far[0], STRETCH * high / -far[0]
    svg = sheet(COLUMN); x, w = 8, 306; up, down = (w * max((sign * v).max() for _, v in at.values()) for sign in (-1, 1)); y = 30 + up; rise = lambda k, v: next(x + w + w * a for a, b, c in zip(at[k][0], at[k][1], at[k][1][1:]) if y + w * c <= v < y + w * b)
    for k in range(11, 0, -1): line(svg, [(x + w + w * a, y + w * b) for a, b in zip(*at[k])], COL[k], 2)
    for k, v, side, where in ((11, y - 0.45 * up, -8, "end"), (1, y + 0.42 * down, 10, "start")): text(svg, rise(k, v) + side, v + 5, str(k), COL[k], where, 14)
    dot(svg, x + w, y, INK, 3.4, 0); text(svg, x + w + 4, y - 0.5 * up, "singularity", INK, "end"); text(svg, x, 13, "Solutions 1 to 11: each bend mirrors the last, only smaller"); save(svg, "curves", round(y + down + 6))


LAST = 28      # the largest omega that the picture holds; the table goes on


def spiral():
    """rho_2 of ln tau = alpha^2 rho_1 + alpha^4 rho_2 + ... (notes/TAIL_RESONANCES.md). Line and band: derived, with its error, rho_2 = T_2 - T_1^2 / 2 + f_2, between the rows a spline of T_2 without its turn and growth. Rings and dots: computed, every row up to LAST"""
    import numpy as np
    from scipy.interpolate import CubicSpline
    keep = sys.argv; sys.argv = ["ladder_law_resonance.py"]; sys.path.insert(0, str(IC)); from ladder_law_resonance import resonance; sys.argv = keep; R = [{k: float(v) for k, v in r.items() if k not in ("derived_first", "value_derived_first")} | {"late": r["derived_first"] == "yes"} for r in rows(IN + "tail_resonances.csv")]; R = [r for r in R if r["omega"] <= LAST]
    turn, f2, w = 0.5525, -0.523, [r["omega"] for r in R]; half = lambda v: complex(resonance(float(v))[0]) ** 2 / 2 - f2; slow = CubicSpline(w, [(complex(r["re_derived"], r["im_derived"]) + half(v)) / math.sqrt(v) * np.exp(-1j * turn * v) for v, r in zip(w, R)]); rho = lambda v: complex(slow(v)) * math.sqrt(v) * np.exp(1j * turn * v) - half(v); error = CubicSpline(w, [r["error_derived"] for r in R])
    svg = sheet(COLUMN); u, cx, cy, band = 2.72, 121, 120, "#ece8dd"; at = lambda z: (cx + u * z.real, cy - u * z.imag); fine = np.linspace(w[0], w[-1], 201)
    for v, z in zip(fine, fine[1:]): (a, b), (c, d) = at(rho(v)), at(rho(z)); svg.add(f'<path d="M{a:.2f} {b:.2f}L{c:.2f} {d:.2f}" stroke="{band}" stroke-width="{2 * u * float(error((v + z) / 2)):.2f}" stroke-linecap="round"/>')
    for r in (20, 40): ring(svg, cx, cy, GRID, u * r, 1.1, "none")
    for a, b in ((4, 0), (0, 4)): svg.line(cx - a, cy - b, cx + a, cy + b, INK, 1.3)
    line(svg, [at(rho(v)) for v in np.linspace(w[0], w[-1], 900)], INK, 1.6)
    for r in R:
        z = complex(r["re_computed"], r["im_computed"]); a, b = at(z); k = int(r["omega"]); far = u * math.hypot(r["error_computed_S"], r["error_computed_radius"])
        if far > (4.4 if r["late"] else 3.9): svg.line(a - far, b, a + far, b, INK, 1); svg.line(a, b - far, a, b + far, INK, 1)
        dot(svg, a, b, INK, 4.4, 1) if r["late"] else ring(svg, a, b, INK, 3.9, 1.4); text(svg, *{8: (a - 1, b + 27, "ω = 8", INK, "middle"), 24: (a - 11, b + 15, "24", INK, "end"), 28: (a + 16, b + 15, "ω = 28")}.get(k, (a + 15 * z.real / abs(z) + 6 * (k == 10), b - 15 * z.imag / abs(z) + 4.5, str(k), INK, "middle")))
    x = 236; svg.add(f'<rect x="{x}" y="12" width="16" height="10" fill="{band}"/>'); line(svg, [(x, 17), (x + 16, 17)], INK, 1.6); ring(svg, x + 8, 53, INK, 3.9, 1.4); dot(svg, x + 8, 75, INK, 4.4, 1); [text(svg, x + 21, y, t) for y, t in ((21, "derived, with"), (35, "its spread"), (57, "computed"), (79, "derived first,"), (93, "computed"), (107, "afterwards"))]
    text(svg, cx + 80, cy + 92, "size 40", SOFT); text(svg, cx - 22, cy - 60, "size 20", SOFT, "middle"); text(svg, COLUMN - 6, cy + 110, "angle: phase", SOFT, "end"); save(svg, "spiral", 240)


def derived():
    keep = sys.argv; sys.argv = ["large_d_period.py"]; sys.path.insert(0, str(IC)); import large_d_period as LP; sys.argv = keep; series = rows(IN + "large_d_series.csv"); who = sorted({int(r["solution"]) for r in series}); test = {}
    fitted = {(r["solution"], r["D"]) for r in rows("paper/family/solutions_all_D.csv") if r["method"] == "fit"}
    for r in rows(IN + "large_d_period_test.csv"):
        if (r["solution"], r["D"]) not in fitted: test.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["solved"]), float(r["off"])))
    svg = sheet(COLUMN); x, y, w, h = 46, 10, 272, 190; X0, Y = span(1.02, 19.5, x, x + w, True), span(1.3, 13, y + h, y, True); X = lambda d: X0(d - 2); light(svg, x, y, w, h, X, Y, "dimension D of spacetime", "echoing period Δ", (3.2, 4, 5, 7, 10, 20), (2, 5, 10))
    for k in who:
        P = LP.Period(k, series); p = []; low = min(test[k])[0]
        for i in range(160):
            d = 2 + 1.05 * (19 / 1.05) ** (i / 159); v, off = P(d)
            if d >= low and float(off) < 0.01 and 1.9 <= float(v) <= 13: p.append((X(d), Y(float(v))))
        q = [(X(d), Y(v)) for d, v, _ in sorted(test[k]) if d <= 21 and v <= 13]; last = None
        for u, v in q:
            if last is None or math.hypot(u - last[0], v - last[1]) >= 27: ring(svg, u, v, COL[k], 3.6, 1.3); last = (u, v)
        line(svg, p, COL[k], 1.5); a, b = q[0]; text(svg, *((a - 9, b + 3, str(k), COL[k], "end") if k < 6 else (a + 3, b - 9, str(k), COL[k], "middle")), 13)
    text(svg, x + 6, Y(2) + 14, "lines: calculated from D = ∞"); text(svg, x + 6, Y(2) + 29, "rings: computed on their own"); save(svg, "derived", y + h + 40)


DRAW = dict(echo=echo, six=six, modesfour=modesfour, family=family, separate=separate, steps=steps, law=law, passages=passages, curves=curves, spiral=spiral, derived=derived)
made = [n for n in DRAW if not ONLY or n in ONLY]
for name in made: DRAW[name]()
if CHECK:
    bad = [n for n in made if not (HERE / f"{n}.svg").exists() or not same((OUT / f"{n}.svg").read_text(encoding="utf-8"), (HERE / f"{n}.svg").read_text(encoding="utf-8"))]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *made)
