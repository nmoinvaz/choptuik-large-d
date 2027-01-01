#!/usr/bin/env python3
"""The figures of the paper, as SVG. A column is 326 px wide and a page 672 px, so that 12 px print at 9 pt, the size of the captions. Colors: one per solution, hp/solution_colors.py.
  echo.svg       the field of Choptuik's solution inside the past light cone at D = 4, and at the center against -ln T    solver/newmath/cone_field.csv, family_fields.csv
  six.svg        the field at the center of solutions 1 to 6 at D = 4                                                family_fields.csv
  modesfour.svg  two copies that leave Choptuik's solution, and the growing rates of solutions 1 to 6, at D = 4      threshold_copies.csv, growth_flow.csv, growth_flow_forecast.csv
  family.svg     the echoing period of solutions 1 to 11 against D, and at D = infinity                              hp/data/solutions_all_D.csv, ladder_law_solutions.csv
  separate.svg   the misfit against the period at D = infinity                                                       miss_map.csv, ladder_law_solutions.csv
  steps.svg      omega^2 of every solution solved at D = infinity against its number                                 ladder_law_solutions.csv, ladder_inf_high.csv
  law.svg        period times sqrt(D - 2) against k/(D - 2), and the scaling law                                     solutions_all_D.csv, limit_walk_points.csv, limit_curve.csv
  passages.svg   rates of a test field: without an echo against the rate at which the field rises, and on solutions 1 to 11  why_count_lines.csv, no_echo_phase.csv, mode_field.csv
  derived.svg    the period from the expansion around D = infinity against the solved one                            large_d_series.csv (through large_d_period.py), large_d_period_test.csv

    python3 plot_figures.py [OUTDIR] [--check] [--only=NAME,NAME]     --check draws into a temporary folder and compares
The style block of a file lists the colors of all figures drawn before it in the run, so make the files to commit with a full run, not with --only."""
import csv
import math
import sys
import tempfile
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


def save(svg, name, height): (OUT / f"{name}.svg").write_text(svg.finish(height), encoding="utf-8")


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


def solved():
    """solution -> its (D, period) at every solved dimension"""
    out = {}
    for r in rows("hp/data/solutions_all_D.csv"):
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
    text(svg, X(0.66), Y(0.75), "solution 1", COL[1]); text(svg, x + 6, y + h - 3, "at the center"); text(svg, x + 6, V(1) + 14, "2m/r = 1: black hole"); y, h = y2, h2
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
    S, I = solved(), infinite(); svg = sheet(PAGE); x, y, w, h = 44, 8, 556, 276; X0, Y = span(0.985, 1100, x, x + w, True), span(0.9, 26, y + h, y, True); X = lambda d: X0(d - 2); far = x + w + 22
    svg.add(f'<rect x="{X(44.4):.1f}" y="{y}" width="{X(92.6) - X(44.4):.1f}" height="{h}" fill="#f1efe9"/>')
    frame(svg, x, y, w, h, X, Y, "dimension D of spacetime", "echoing period Δ", (3, 4, 5, 7, 10, 20, 50, 100, 200, 500, 1000), (1, 2, 5, 10, 20), left=30); svg.line(X(4), y, X(4), y + h, SOFT, 1); text(svg, X(4) + 5, Y(1) - 5, "four dimensions")
    for i, t in enumerate(("the order", "reverses")): text(svg, (X(44.4) + X(92.6)) / 2, y + 16 + 15 * i, t, at="middle")
    for i, t in enumerate(("at low D,", "curves 4 to 11 end where", "the computation ends")): text(svg, X(8.6), Y(20) + 15 + 15 * i, t)
    text(svg, X(15), Y(1.45), "higher number k: longer period", at="middle"); text(svg, X(330), Y(2.5), "higher number k: shorter period", at="middle")
    text(svg, far, y + h + 16, "∞", SOFT, "middle", 14)
    for k in sorted(S, reverse=True):
        p = [(X(d), Y(v)) for d, v in S[k] if 3.01 <= d <= 1002]; line(svg, p, COL[k], 1.3); dots(svg, p, COL[k], 2.7); dot(svg, far, Y(I[k][0]), COL[k], 3.2)
    for k, d in ((1, 3.5), (2, 3.25), (3, 3.2), (4, 3.16)): v = min(S[k], key=lambda t: abs(t[0] - d))[1]; text(svg, X(d), Y(v) - 8, str(k), COL[k], "middle", 13)
    for k, dx, dy in ((5, -10, 4), (6, -10, 4), (7, 9, -4), (8, 9, -4), (11, 10, -5)): d, v = S[k][0]; text(svg, X(d) + dx, Y(v) + dy, str(k), COL[k], "middle", 13)
    text(svg, far + 9, Y(I[1][0]) + 1, "1", COL[1], size=13); text(svg, far + 9, Y(I[11][0]) + 7, "11", COL[11], size=13)
    save(svg, "family", y + h + 40)


def separate():
    import numpy as np
    R = rows(IN + "miss_map.csv"); at = {(float(r["number"]), float(r["ln_size"])): r for r in R}; ns, ls = (sorted({q[i] for q in at}) for i in (0, 1)); N = 16
    grid = lambda f: np.array([[f(at[n, l]) for l in ls] for n in ns])

    def fine(Z):
        for ax in (0, 1):
            Z = np.moveaxis(Z, ax, 0); i = np.arange((len(Z) - 1) * N + 1) / N; a = np.minimum(i.astype(int), len(Z) - 2); u = (i - a)[:, None]; Z = np.moveaxis(Z[a] * (1 - u) + Z[a + 1] * u, 0, ax)
        return Z
    # the last coefficient over its median among the sizes of the center at each timing, and at each period the least of these
    g = grid(lambda r: complex(float(r["g_re"]), float(r["g_im"]))); g = abs(fine(g / np.median(abs(g), axis=1)[:, None])); P = 2 * math.pi / fine(grid(lambda r: float(r["omega"]))); edge = np.linspace(1.2, 1.7, 251); I = infinite(); low = []
    for a, b in zip(edge, edge[1:]): i = np.argmin(np.where((P >= a) & (P < b), g, 9)); low.append((float(P.flat[i]), float(g.flat[i])))
    svg = sheet(COLUMN); x, y, w, h = 48, 22, 272, 178; X, Y = span(1.19, 1.71, x, x + w), span(0, 0.55, y + h, y); frame(svg, x, y, w, h, X, Y, "echoing period Δ", "misfit (0: solution)", (1.2, 1.3, 1.4, 1.5, 1.6, 1.7), (0, 0.2, 0.4))
    path = sorted([q for q in low if q[1] > 0.01] + [(I[k][0], 0) for k in range(1, 6)]); tops = [1] + [max((q for q in path if I[k + 1][0] < q[0] < I[k][0]), key=lambda q: q[1])[0] for k in range(4, 0, -1)] + [2]
    for k, a, b in zip((5, 4, 3, 2, 1), tops, tops[1:]): line(svg, [(X(u), Y(v)) for u, v in path if a <= u <= b], COL[k], 2)
    for k in range(1, 6): dot(svg, X(I[k][0]), Y(0), COL[k], 4.5); text(svg, X(I[k][0]), Y(0) - 78, str(k), COL[k], "middle", 13)
    text(svg, x, 12, "Solutions only at separate periods"); save(svg, "separate", y + h + 38)


def steps():
    I = infinite(); svg = sheet(COLUMN); x, y, w, h = 48, 22, 272, 194; X, Y = span(0, 130, x, x + w), span(0, 310, y + h, y); frame(svg, x, y, w, h, X, Y, "number k of the solution", "ω², with ω = 2π/Δ", (0, 25, 50, 75, 100, 125), (0, 100, 200, 300)); text(svg, x, 12, "Nearly equal steps from each solution to the next")
    top = max(I); line(svg, [(X(k), Y(I[top][1] ** 2 + 1.89506 * (k - top))) for k in (78, 130)], INK, 1.4, "5 4"); text(svg, X(56), Y(81), "dashed: the slope calculated"); text(svg, X(56), Y(81) + 15, "for large k, 1.895"); text(svg, X(56), Y(20), "colors of Fig. 4, then darker")
    for k in sorted(I, reverse=True): dot(svg, X(k), Y(I[k][1] ** 2), COL.get(k) or beyond(k), 3)
    save(svg, "steps", y + h + 38)


def law():
    import numpy as np
    keep = sys.argv; sys.argv = ["limit_next.py"]; sys.path.insert(0, str(IC)); import limit_next as LN; sys.argv = keep; S = solved(); walk = {}
    for r in rows(IN + "limit_walk_points.csv"): walk.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["Delta"])))
    svg = sheet(COLUMN); x, y, w, h = 42, 8, 278, 240; lo, hi = 0.018, 1.2; X, Y = span(0.0078, hi, x, x + w, True), span(5.5, 33, y + h, y)
    f = LN.L.spline(LN.L.curve()); F = [(a, float(f(a))) for a in (lo * (hi / lo) ** (i / 120) for i in range(121))]
    frame(svg, x, y, w, h, X, Y, "k/(D − 2)", "period Δ times √(D − 2)", (0.02, 0.05, 0.1, 0.2, 0.5, 1), (10, 20, 30), left=28); line(svg, [(X(a), Y(b)) for a, b in F if b <= 33], INK, 1.5, "6 4"); equal = [(*min(F, key=lambda q: q[1]), INK)]
    for k in (3, 5, 10, 20, 40):
        c = COL.get(k) or beyond(k); D = [k / (lo * (hi / lo) ** (j / 60)) + 2 for j in range(61)]; L = LN.periods(k, D); line(svg, [(X(k / (d - 2)), Y(L[d] * math.sqrt(d - 2))) for d in sorted(L)], c, 1.6); first = max(L)
        p = [(k / (d - 2), v * math.sqrt(d - 2)) for d, v in sorted((S if k < 12 else walk)[k])]; dots(svg, [(X(a), Y(b)) for a, b in p if lo <= a <= hi], c, 3, 11); text(svg, X(lo) - 4, Y(L[first] * math.sqrt(first - 2)) + 3, f"k = {k}", c, "end")
        # the place where the next solution has the same period: between solved periods up to solution 11, between calculated ones above
        one, two = (dict(S[k]), dict(S[k + 1])) if k < 11 else (L, LN.periods(k + 1, D)); n = np.exp(np.linspace(math.log(k / 0.3), math.log(k / 0.03), 2000)); u, v = (np.interp(np.log(n), [math.log(d - 2) for d in sorted(q) if d > 2], [math.log(q[d]) for d in sorted(q) if d > 2]) for q in (one, two))
        i = int(np.argmax(u > v)); equal.append((k / float(n[i]), math.exp(float(u[i])) * math.sqrt(float(n[i])), c))
    for a, b, c in equal: ring(svg, X(a), Y(b), c, 4.6, 1.7)
    for i, s in enumerate(("computed", "calculated from D = ∞", "its limit for large k", "next solution: same period")):
        yy = y + 12 + 15.5 * i; text(svg, x + 122, yy + 4, s)
        if i in (1, 2): line(svg, [(x + 94, yy), (x + 116, yy)], INK, 1.5, "6 4" if i == 2 else "")
        elif i: ring(svg, x + 105, yy, INK, 4.6, 1.7)
        else: dot(svg, x + 105, yy, INK, 3)
    for a, s, t in ((0.0084, "left of the circles,", "higher k: shorter period"), (0.137, "right of them,", "higher k: longer period")): text(svg, X(a), Y(8) - 2, s); text(svg, X(a), Y(8) + 13, t)
    text(svg, x - 4, y + h + 32, "← high dimension"); text(svg, x + w + 4, y + h + 32, "low dimension →", at="end"); save(svg, "law", y + h + 38)


def passages():
    svg = sheet(PAGE); y, h = 40, 220; x, w = 50, 266; r_ = [float(q["r"]) for q in rows(NEW + "no_echo_phase.csv")][:6]; X, Y = span(0.75, 3.25, x, x + w), span(-0.6, 1.35, y + h, y)
    frame(svg, x, y, w, h, X, Y, "rate at which the field rises at the center", "growth rate of a test field", (1, 1.5, 2, 2.5, 3), (-0.5, 0, 0.5, 1), left=34); svg.line(x, Y(0), x + w, Y(0), INK, 1.4); text(svg, x, 12, "Without an echo: growing modes of the test field")
    for q in rows(NEW + "why_count_lines.csv"):
        if 0.77 < float(q["r"]) < 3.23 and -0.59 < float(q["rate"]) < 1.34: svg.add(f'<circle cx="{X(float(q["r"])):.1f}" cy="{Y(float(q["rate"])):.1f}" r="1.6" fill="#726d65"/>')
    for i, r in enumerate(r_): dot(svg, X(r), Y(0), INK, 5); text(svg, X(r) + 7, Y(0) + 17, str(i), at="middle", size=13)
    for i, (a, b) in enumerate(zip([0.75] + r_, r_ + [3.25])): text(svg, (X(a) + X(b)) / 2, y - 7, str(i), at="middle", size=13)
    M = {}; A = {int(r["solution"]): float(r["A"]) for r in rows(IN + "ladder_law_solutions.csv")}
    for r in rows(IN + "mode_field.csv"):
        a, b = float(r["rate_re"]), abs(float(r["rate_im"])); of = M.setdefault(int(r["solution"]), [])
        if r["role"] == "spherical" and a > 1e-3 and abs(complex(a, b) - 1) > 1e-3 and all(abs(a - v) > 1e-3 for v, _ in of): of.append((a, b))
    x, w = 378, 288; X, Y = span(2.3, 8, x, x + w), span(-1.9, 5.3, y + h, y); frame(svg, x, y, w, h, X, Y, "amplitude A of the field at the center", "growth rate of a test field", (3, 4, 5, 6, 7, 8), (-1, 0, 1, 2, 3, 4, 5), left=30); svg.line(x, Y(0), x + w, Y(0), INK, 1.4); text(svg, x, 12, "With an echo: growing modes of the test field")
    for k in range(1, 12):
        for a, b in M[k]:
            if b > 1e-6: ring(svg, X(A[k]), Y(a - 2), COL[k], 3.6, 1.7, "none")
        for v in (0, -1): dot(svg, X(A[k]), Y(v), COL[k], 3.6, 0)                # the solution's own field and its partner, exact (proof/A_all_modes_shift.md, "The three known rates")
        text(svg, X(A[k]), Y(0) + 17, str(k), COL[k], "middle", 13); text(svg, X(A[k]), y - 7, str(2 * sum(b > 1e-6 for _, b in M[k])), at="middle", size=13)
    svg.line(X(A[1]), Y(0) - 5, X(A[1]), Y(2.15), SOFT, 0.8); text(svg, X(2.4), Y(2.3), "the solution's own field"); text(svg, X(2.4), Y(-1) + 19, "the partner of its own field: no mode of the solution")
    save(svg, "passages", y + h + 40)


def derived():
    keep = sys.argv; sys.argv = ["large_d_period.py"]; sys.path.insert(0, str(IC)); import large_d_period as LP; sys.argv = keep; series = rows(IN + "large_d_series.csv"); who = sorted({int(r["solution"]) for r in series}); test = {}
    fitted = {(r["solution"], r["D"]) for r in rows("hp/data/solutions_all_D.csv") if r["method"] == "fit"}
    for r in rows(IN + "large_d_period_test.csv"):
        if (r["solution"], r["D"]) not in fitted: test.setdefault(int(r["solution"]), []).append((float(r["D"]), float(r["solved"]), float(r["off"])))
    svg = sheet(COLUMN); mark = []; x, y, w, h = 52, 8, 268, 148; X0, Y = span(1.02, 19, x, x + w, True), span(1.9, 13, y + h, y, True); X = lambda d: X0(d - 2); frame(svg, x, y, w, h, X, Y, "dimension D of spacetime", "echoing period Δ", (3.2, 4, 5, 7, 10, 20), (2, 5, 10))
    for k in who:
        P = LP.Period(k, series); p = []; low = min(test[k])[0]
        for i in range(160):
            d = 2 + 1.05 * (19 / 1.05) ** (i / 159); v, off = P(d)
            if d >= low and float(off) < 0.01 and 1.9 <= float(v) <= 13: p.append((X(d), Y(float(v))))
        line(svg, p, COL[k], 1.7); dots(svg, [(X(d), Y(v)) for d, v, _ in sorted(test[k]) if d <= 21 and v <= 13], COL[k], 2.8, 10); d = (6.2, 6, 7.3, 7.7, 6.7, 9.6, 12)[k - 1]; v = Y(float(P(d)[0])); mark.append((X(d), v, k))
    for u, v, k in mark: ring(svg, u, v, "#ffffff", 7.2, 0); text(svg, u, v + 4.5, str(k), COL[k], "middle", 13)
    line(svg, [(X(10.2), Y(11.3)), (X(11.8), Y(11.3))], INK, 1.7); text(svg, X(12.3), Y(11.3) + 4, "from D = ∞"); dot(svg, X(11), Y(11.3) + 17, INK, 2.8); text(svg, X(12.3), Y(11.3) + 21, "computed")
    save(svg, "derived", y + h + 40)


DRAW = dict(echo=echo, six=six, modesfour=modesfour, family=family, separate=separate, steps=steps, law=law, passages=passages, derived=derived)
made = [n for n in DRAW if not ONLY or n in ONLY]
for name in made: DRAW[name]()
if CHECK:
    bad = [n for n in made if not (HERE / f"{n}.svg").exists() or (OUT / f"{n}.svg").read_text(encoding="utf-8") != (HERE / f"{n}.svg").read_text(encoding="utf-8")]; print("figures are current" if not bad else f"FAIL  not what the files give: {bad}"); sys.exit(bool(bad))
print("wrote", *made)
