#!/usr/bin/env python3
"""dots_move.py: moving pictures of the growth dots of solutions 2 to 10 as D falls (notes/DOTS_MOVE.md, #1326).

Run from the repository root. Standard library only.

    dots_move.py table --raw=RAW/I1326-pair-pull --spectra=RAW/I1326-meetings-mm5   solver/newmath/dots_move.csv from the solved spectra
    dots_move.py draw                                            the four SVGs beside it, from dots_move.csv alone
    dots_move.py --check [--mutate=shift|swap]                   dots of the SVGs against dots_move.csv, and no dot jumps; exit 1 on a miss
    dots_move.py meet                                            the D where the two lowest dots meet, on the drawn curve

--check must fail with --mutate=shift (moves a drawn dot) and --mutate=swap (swaps two dots at one D). table must fail with
--mutate=drop (loses a growing rate) and --mutate=rate (moves the raw rates off pair_pull_rates.csv).

--raw is the folder I1326-pair-pull of choptuik-large-d-raw2 (git clone git@github.com:nmoinvaz/choptuik-large-d-raw2), --spectra a
folder of spec_s<k>_D<D>_J<J>_M<M>.json files.

A dot is a growth rate L: growth Re L across, swing Im L up. steady is the lowest real rate, 1 and 1' the lowest pair, 2, 3, ... the pairs
above it in order of growth. A swing above the half period omega of the state is the same rate as 2 omega minus it; dots 2 and up are kept
on their chain (Im), with the listed value in Im_listed.
"""
import bisect
import csv
import glob
import json
import math
import os
import re
import sys
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "hp"))
import data_graphs as G  # noqa: E402
from solution_colors import ramp  # noqa: E402

TABLE = os.path.join(HERE, "dots_move.csv")
KS = list(range(2, 11))
MISS = 0.008
COLUMNS = "solution D dot Re Im Im_listed block miss source".split()
WHITE = "#ffffff"
SVGS = ("dots_move_4.svg", "dots_move_strength.svg", "dots_move_D.svg", "dots_paths.svg")


# ---------------------------------------------------------------- table

def read(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h))


def run(k, D, rates, omega, miss, block, source):
    return dict(k=k, D=D, rates=rates, omega=omega, miss=miss, block=block, source=source)


def csv_runs():
    """runs from the tables already in the repository (solutions 2 to 5)"""
    out = []
    conv = os.path.join(HERE, "..", "inner_conv", "data")
    counts = {(int(r["solution"]), float(r["D"]), r["block"]): r for r in read(os.path.join(conv, "mode_finite_counts.csv"))}
    got = {}
    for r in read(os.path.join(HERE, "chain_finite_rates.csv")):
        if r["keep"] == "1":
            got.setdefault((int(r["solution"]), float(r["D"])), []).append(complex(float(r["Re"]), float(r["Im"])))
    field = read(os.path.join(conv, "mode_field.csv"))
    for (k, D), z in got.items():
        if math.isinf(D):
            rows = [r for r in field if int(r["solution"]) == k and r["role"] == "spherical"]
            listed = [complex(float(r["rate_re"]), float(r["rate_im"])) for r in rows]
            miss = max(min(abs(v - t) for v in listed) for t in (0, 1))
            out.append(run(k, D, z, None, miss, f"J{rows[0]['J']}M{rows[0]['M']}", "chain_finite_rates.csv"))
        else:
            c = counts[k, D, "A"]
            out.append(run(k, D, z, None, float(c["known_modes_off_by"]), f"J{c['J']}M{c['M']}", "chain_finite_rates.csv"))
    got = {}
    for r in read(os.path.join(HERE, "chain_finite_modes_new.csv")):
        got.setdefault((int(r["solution"]), float(r["D"]), r["block"], r["J"], r["M"]), []).append(r)
    for (k, D, _, J, M), rows in got.items():
        z = [complex(float(r["rate_re"]), float(r["rate_im"])) for r in rows]
        miss = max(min(abs(v - t) for v in z) for t in (0, 1))
        out.append(run(k, D, z, None, miss, f"J{J}M{M}", "chain_finite_modes_new.csv"))
    got = {}
    for r in read(os.path.join(conv, "mode_finite_dd.csv")):
        got.setdefault((int(r["solution"]), float(r["D"]), r["J"], r["M"], max(float(r["known_0"]), float(r["known_1"]))), []).append(
            complex(float(r["Re"]), float(r["Im"])))
    for (k, D, J, M, miss), z in got.items():
        out.append(run(k, D, z, None, miss, f"J{J}M{M}", "mode_finite_dd.csv"))
    return out


def json_runs(folder, label):
    out = []
    for f in sorted(glob.glob(os.path.join(folder, "**", "*.json"), recursive=True)):
        m = re.match(r"(?:spec_)?s(\d+)_D", os.path.basename(f))
        if not m or int(m[1]) not in KS:
            continue
        with open(f) as h:
            j = json.load(h)
        meta = j.get("meta", j)
        z = [complex(a, b) for a, b in j["list"]]
        miss = max(float(v) for v in j["known"].values())
        out.append(run(int(m[1]), float(meta["D"]), z, float(meta["omega"]), miss, f"J{meta['J']}M{meta['M']}",
                       label + os.path.relpath(f, folder)))
    return out


def swing(z, rates):
    """|Im z|, 0 for a real rate: one that a solve returns with a small swing and no conjugate partner in the list"""
    y = abs(z.imag)
    if y < 1e-3 or (y < 0.02 and not any(v.imag * z.imag < 0 and abs(v - z.conjugate()) < 0.3 * y for v in rates)):
        return 0.0
    return y


def modes(r):
    """(steady, pairs), pairs from the lowest up: dict(split, a, b); split means two rates with one swing (0 or omega)"""
    k, w = r["k"], r["omega"]
    reals, fold, inner = [], [], []
    for z in r["rates"]:
        if z.real <= 1.15:
            continue
        y = swing(z, r["rates"])
        if w and y > w + 1e-3:
            y = 2 * w - y
        z = complex(z.real, y)
        if y == 0:
            box = reals
        elif w and abs(y - w) < 1e-3:
            box = fold
        else:
            box = inner
        if not any(abs(z - v) < (5e-3 if box is inner else 1e-5) for v in box):
            box.append(z)
    n = len(reals) + len(fold) + 2 * len(inner)
    if n != 2 * k - 1 or not reals or len(reals) % 2 == 0 or len(fold) % 2:
        raise SystemExit(f"solution {k}, D {r['D']:g}, {r['source']}: {n} growing rates ({len(reals)} real, {len(fold)} at omega), want {2 * k - 1}")
    reals.sort(key=lambda z: z.real)
    steady, rest = reals[0], reals[1:]
    pairs = [dict(split=True, a=rest[i + 1], b=rest[i]) for i in range(0, len(rest), 2)]
    pairs += [dict(split=False, a=z, b=z.conjugate()) for z in inner]
    fold.sort(key=lambda z: z.real)
    pairs += [dict(split=True, a=fold[i + 1], b=fold[i]) for i in range(0, len(fold), 2)]
    pairs.sort(key=lambda p: p["a"].real + p["b"].real)
    return steady, pairs


def rows_of(r):
    steady, pairs = modes(r)
    D = "inf" if math.isinf(r["D"]) else f"{r['D']:.10g}"
    out = []

    def put(dot, z, y):
        out.append([r["k"], D, dot, f"{z.real:.8f}", f"{y:.8f}", f"{abs(z.imag):.8f}", r["block"], f"{r['miss']:.1e}", r["source"]])

    put("steady", steady, 0.0)
    ys = []
    for j, p in enumerate(pairs, 1):
        a, b = p["a"], p["b"]
        if j == 1:
            put("1", a, abs(a.imag))
            put("1'", b, -abs(b.imag))
            ys.append(abs(a.imag))
            continue
        want = 2 * ys[-1] - ys[-2] if len(ys) > 1 else abs(a.imag)
        w = r["omega"]
        y = min([abs(a.imag)] + ([2 * w - abs(a.imag)] if w else []), key=lambda v: abs(v - want))
        if y <= ys[-1]:
            raise SystemExit(f"solution {r['k']}, D {r['D']:g}, {r['source']}: swing of dot {j} does not rise along the chain")
        ys.append(y)
        put(str(j), a, y)
        if p["split"]:
            put(f"{j}'", b, y)
    return out


def best_runs(runs):
    best = {}
    for r in runs:
        if r["miss"] > MISS:
            continue
        key = r["k"], round(r["D"], 3)
        if key not in best or r["miss"] < best[key]["miss"]:
            best[key] = r
    return [best[key] for key in sorted(best, key=lambda t: (t[0], -t[1]))]


def pair_pull_listed(runs):
    """every row of pair_pull_rates.csv within MISS is in the list of the raw run it names"""
    have = {(r["k"], round(r["D"], 3), r["block"]): r for r in runs if r["source"].startswith("I1326-pair-pull/")}
    n = 0
    for row in read(os.path.join(HERE, "pair_pull_rates.csv")):
        if float(row["exact_rates_off"]) > MISS:
            continue
        r = have.get((int(row["solution"]), round(float(row["D"]), 3), f"J{row['J']}M{row['M']}"))
        z = complex(float(row["Re"]), abs(float(row["Im"])))
        w = r["omega"] if r else 0
        if not r or min(min(abs(complex(v.real, y) - z) for y in (abs(v.imag) if z.imag else swing(v, r["rates"]), 2 * w - abs(v.imag), 2 * w + abs(v.imag))) for v in r["rates"]) > 2e-6:
            raise SystemExit(f"pair_pull_rates.csv row not in the raw runs: {row}")
        n += 1
    return n


def table(raw, spectra, mutate="", out=TABLE):
    runs = csv_runs()
    pp = json_runs(raw, "I1326-pair-pull/")
    if mutate == "rate":
        for r in pp:
            r["rates"] = [z + 1e-4 for z in r["rates"]]
    print(f"pair_pull_rates.csv: {pair_pull_listed(pp)} rows found in the raw lists")
    runs += pp + json_runs(spectra, "I1326-meetings-mm5/")
    used = best_runs(runs)
    if mutate == "drop":
        top = max((z for z in used[-1]["rates"]), key=lambda z: z.real)
        used[-1]["rates"] = [z for z in used[-1]["rates"] if abs(z.real - top.real) > 1e-2]
    rows = [row for r in used for row in rows_of(r)]
    with open(out, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)
    print(f"{len(runs)} runs read, {len(used)} used (one per solution and D, exact rates within {MISS}), wrote {out}")
    for k in KS:
        D = [r["D"] for r in used if r["k"] == k]
        cut = sorted({r["D"] for r in runs if r["k"] == k and round(r["D"], 3) not in {round(d, 3) for d in D}})
        print(f"solution {k}: {len(D)} D from {max(D):g} down to {min(D):g}" + (f"; no run within {MISS} at D " + ", ".join(f"{d:g}" for d in cut) if cut else ""))


# ---------------------------------------------------------------- curves

def pchip(x, y):
    """monotone cubic through (x, y), x rising (Fritsch and Carlson, SIAM J. Numer. Anal. 17 (1980) 238)"""
    n = len(x)
    h = [x[i + 1] - x[i] for i in range(n - 1)]
    s = [(y[i + 1] - y[i]) / h[i] for i in range(n - 1)]
    if n == 2:
        d = [s[0], s[0]]
    else:
        d = [0.0] * n
        for i in range(1, n - 1):
            if s[i - 1] * s[i] > 0:
                a, b = 2 * h[i] + h[i - 1], h[i] + 2 * h[i - 1]
                d[i] = (a + b) / (a / s[i - 1] + b / s[i])
        for end, i, j in ((0, 0, 1), (n - 1, n - 2, n - 3)):
            v = ((2 * h[i] + h[j]) * s[i] - h[i] * s[j]) / (h[i] + h[j])
            if v * s[i] <= 0:
                v = 0.0
            elif s[i] * s[j] <= 0 and abs(v) > 3 * abs(s[i]):
                v = 3 * s[i]
            d[end] = v

    def f(t):
        i = min(max(bisect.bisect_right(x, t) - 1, 0), n - 2)
        u = (min(max(t, x[0]), x[-1]) - x[i]) / h[i]
        return (y[i] * (1 + 2 * u) * (1 - u) ** 2 + h[i] * d[i] * u * (1 - u) ** 2
                + y[i + 1] * u * u * (3 - 2 * u) + h[i] * d[i + 1] * u * u * (u - 1))
    return f


def inverse(D):
    return 0.0 if math.isinf(D) else 1.0 / (D - 2.0)


class Solution:
    """the dots of one solution on e = 1/(D - 2), from the table"""

    def __init__(self, k, rows):
        self.k = k
        by = {}
        for r in rows:
            by.setdefault(float(r["D"]), {})[r["dot"]] = complex(float(r["Re"]), float(r["Im"]))
        self.D = sorted(by, reverse=True)
        self.e = [inverse(D) for D in self.D]
        self.at = [by[D] for D in self.D]
        self.names = ["steady", "1", "1'"] + [str(j) for j in range(2, k)]
        self.names += sorted({n for d in self.at for n in d if n.endswith("'") and n != "1'"})
        a, b = [d["1"] for d in self.at], [d["1'"] for d in self.at]
        half = [u.imag ** 2 if abs(u.imag) > 0 else -((u.real - v.real) / 2) ** 2 for u, v in zip(a, b)]
        mean = [(u.real + v.real) / 2 for u, v in zip(a, b)]
        self.mean, self.half_square = pchip(self.e, mean), pchip(self.e, half)
        self.f = {}
        for n in self.names:
            if n not in ("1", "1'"):
                z = [d.get(n, d.get(n.rstrip("'"))) for d in self.at]
                self.f[n] = pchip(self.e, [v.real for v in z]), pchip(self.e, [v.imag for v in z])

    def dot(self, name, e):
        if name in ("1", "1'"):
            c, s, sign = self.mean(e), self.half_square(e), 1 if name == "1" else -1
            return complex(c, sign * math.sqrt(s)) if s >= 0 else complex(c + sign * math.sqrt(-s), 0.0)
        re_, im = self.f[name]
        return complex(re_(e), im(e))

    def meeting(self):
        """e where the two lowest dots meet, None when the solves stop before"""
        for lo, hi in zip(self.e, self.e[1:]):
            if self.half_square(lo) > 0 >= self.half_square(hi):
                for _ in range(60):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if self.half_square(mid) > 0 else (lo, mid)
                return lo
        return None


def load():
    rows = read(TABLE)
    return {k: Solution(k, [r for r in rows if int(r["solution"]) == k]) for k in KS}


def jumps(S):
    """largest miss of a dot from the straight continuation (in e) of its last two solves, over the step between dots;
    the first move is checked backwards"""
    worst = (0.0, None)
    for k, s in S.items():
        for i in range(1, len(s.e)):
            p, q = (i - 1, i - 2) if i > 1 else (1, 2)
            here = i if i > 1 else 0

            def ahead(f):
                return f(p) + (f(p) - f(q)) * (s.e[here] - s.e[p]) / (s.e[p] - s.e[q])

            def part(n, m):
                return s.at[m].get(n, s.at[m].get(n.rstrip("'")))

            chain = [s.at[here][str(j)] for j in range(1, k)]
            if k == 2:
                chain = [s.at[here]["steady"], chain[0]]
            gaps = sorted(abs(v - u) for u, v in zip(chain, chain[1:]))
            step = gaps[len(gaps) // 2]
            mean = ahead(lambda m: (part("1", m).real + part("1'", m).real) / 2)
            half = ahead(lambda m: part("1", m).imag ** 2 if part("1", m).imag else -((part("1", m).real - part("1'", m).real) / 2) ** 2)
            root = math.sqrt(abs(half))
            for n in s.names:
                if n in ("1", "1'"):
                    sign = 1 if n == "1" else -1
                    want = complex(mean, sign * root) if half >= 0 else complex(mean + sign * root, 0)
                else:
                    want = complex(ahead(lambda m: part(n, m).real), ahead(lambda m: part(n, m).imag))
                miss = abs(part(n, here) - want) / step
                if miss > worst[0]:
                    worst = (miss, f"solution {k}, dot {n}, D {s.D[here]:g}")
    return worst


# ---------------------------------------------------------------- drawing

def num(v):
    return f"{v:.2f}".rstrip("0").rstrip(".")


def dtext(D):
    return "∞" if math.isinf(D) else (f"{D:.0f}" if D >= 100 else f"{D:.3g}")


class Panel:
    """a window of the plane of growth (across) and swing (up)"""

    def __init__(self, svg, name, x, y, w, h, xlim, ylim, xticks, yticks, size=11):
        self.svg, self.name, self.box, self.xlim, self.ylim = svg, name, (x, y, w, h), xlim, ylim
        self.sx, self.sy = w / (xlim[1] - xlim[0]), h / (ylim[1] - ylim[0])
        self.x0, self.y0 = x - xlim[0] * self.sx, y + ylim[1] * self.sy
        for v in xticks:
            svg.line(self.x(v), y, self.x(v), y + h, G.GRID)
            svg.text(self.x(v), y + h + size + 4, f"{v:g}", size=size, anchor="middle", tabular=True)
        for v in yticks:
            svg.line(x, self.y(v), x + w, self.y(v), G.GRID)
            svg.text(x - 6, self.y(v) + size / 3, f"{v:g}".replace("-", "−"), size=size, anchor="end", tabular=True)
        svg.line(x, self.y(0), x + w, self.y(0), G.INK_SOFT, 1.5)
        svg.add(f'<clipPath id="{name}"><rect x="{x}" y="{y}" width="{w}" height="{h}"/></clipPath>')

    def x(self, v):
        return self.x0 + v * self.sx

    def y(self, v):
        return self.y0 - v * self.sy

    def data(self, k):
        return f'data-k="{k}" data-x0="{self.x0:.6f}" data-sx="{self.sx:.6f}" data-y0="{self.y0:.6f}" data-sy="{self.sy:.6f}"'

    def path(self, s, name, color, n=240, width=1.6, opacity=0.45):
        """the curve of one dot from the first solve to the last"""
        lo, hi = s.e[0], s.e[-1]
        es = sorted(set([lo + (hi - lo) * i / n for i in range(n + 1)] + s.e))
        m = s.meeting()
        if name in ("1", "1'") and m is not None:
            es = sorted(set(es + [m] + [m + d * (hi - lo) for d in (-3e-3, -1e-3, -3e-4, -5e-5, 5e-5, 3e-4, 1e-3, 3e-3)]))
            es = [e for e in es if lo <= e <= hi]
        pts = " ".join(f"{num(self.x(z.real))},{num(self.y(z.imag))}" for z in (s.dot(name, e) for e in es))
        self.svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}" stroke-opacity="{opacity}" points="{pts}"/>')


class Clock:
    """legs of (seconds, value at the start, value at the end) to shared keyframes; every value in `stops` is a keyframe"""

    def __init__(self, legs, stops, per_second=9):
        total = sum(t for t, _, _ in legs)
        t, frames = 0.0, []
        for seconds, a, b in legs:
            if a == b:
                part = [(0.0, a), (1.0, b)]
            else:
                n = max(2, round(seconds * per_second))
                inside = [(v - a) / (b - a) for v in stops if min(a, b) < v < max(a, b)]
                part = [(u, a + (b - a) * u) for u in (i / n for i in range(n + 1))]
                part = [(u, v) for u, v in part if all(abs(u - q) > 0.25 / n for q in inside) or u in (0.0, 1.0)]
                part += [((v - a) / (b - a), v) for v in stops if min(a, b) < v < max(a, b)]
                part.sort()
            for u, v in part:
                when = (t + u * seconds) / total
                if not frames or when > frames[-1][0] + 2e-6:
                    frames.append((when, v))
                else:
                    frames[-1] = (frames[-1][0], v) if v in stops else frames[-1]
            t += seconds
        frames[-1] = (1.0, frames[-1][1])
        self.seconds = total
        self.values = [v for _, v in frames]
        self.times = ";".join(f"{w:.5f}".rstrip("0").rstrip(".") or "0" for w, _ in frames)

    def animate(self, attribute, values, mode=""):
        return (f'<animate attributeName="{attribute}" dur="{self.seconds:g}s" repeatCount="indefinite"{mode} '
                f'keyTimes="{self.times}" values="{";".join(values)}"/>')

    def steps(self, attribute, state):
        """a value that jumps: state(value) at every keyframe"""
        return self.animate(attribute, [state(v) for v in self.values], ' calcMode="discrete"')


def moving_dot(panel, clock, s, name, color, e_of, radius=6):
    es = [min(max(e_of(v), s.e[0]), s.e[-1]) for v in clock.values]
    z = [s.dot(name, e) for e in es]
    cx, cy = [num(panel.x(v.real)) for v in z], [num(panel.y(v.imag)) for v in z]
    ring = f'stroke="{WHITE}" stroke-width="1.5"'
    panel.svg.add(f'<circle class="dot" data-name="{name}" {panel.data(s.k)} cx="{cx[0]}" cy="{cy[0]}" r="{radius}" fill="{color}" {ring}>'
                  f'{clock.animate("cx", cx)}{clock.animate("cy", cy)}</circle>')


def slider(svg, clock, var, x0, x1, y, v0, v1, ticks, ident):
    """a line with the value of var; ticks are (value, label)"""
    a = x0 - (x1 - x0) * v0 / (v1 - v0)
    b = (x1 - x0) / (v1 - v0)
    svg.line(x0, y, x1, y, G.INK_SOFT, 2)
    for v, label in ticks:
        svg.line(a + b * v, y - 5, a + b * v, y + 5, G.INK_SOFT, 1)
        svg.text(a + b * v, y + 20, label, size=12, anchor="middle", tabular=True)
    cx = [f"{a + b * v:.4f}" for v in clock.values]
    svg.add(f'<circle id="{ident}" data-var="{var}" data-a="{a:.6f}" data-b="{b:.6f}" cx="{cx[0]}" cy="{y}" r="8" fill="{G.INK}" '
            f'stroke="{WHITE}" stroke-width="2">{clock.animate("cx", cx)}</circle>')
    return lambda v: a + b * v


def finish(svg, height, name, out):
    text = svg.finish(height)
    with open(os.path.join(out, name), "w") as h:
        h.write(text)
    print(f"wrote {name}: {len(text.encode()) / 1000:.0f} kB")


def movie_one(S, colors, out):
    s, color = S[4], colors[4]
    svg = G.Svg(900, surface=WHITE)
    lo_D, m = s.D[-1], s.meeting()
    svg.text(20, 30, "Solution 4: its growth dots as the dimension D falls", size=19, fill=G.INK, weight="bold")
    for i, line in enumerate((
            "Each dot is one way a small disturbance of the solution grows. Across: how fast it grows. Up: how fast it swings.",
            "Colored line: the path of a dot. Small gray dots: solved values. The path between them is a smooth curve.",
            "Every dot above the middle line has a mirror dot below it. Only the mirror of the lowest dot is drawn.",
            f"Solved from D = ∞ down to D = {dtext(lo_D)}. The slider at the bottom shows D.")):
        svg.text(20, 52 + 17 * i, line, size=13)
    p = Panel(svg, "p4", 70, 130, 790, 440, (1.2, 3.6), (-1.6, 3.6), (1.5, 2, 2.5, 3, 3.5), (-1, 0, 1, 2, 3), size=13)
    svg.text(465, 608, "growth rate", size=14, fill=G.INK, anchor="middle")
    svg.add(f'<text x="28" y="350" font-size="14" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 28 350)">swing rate</text>')
    for n in s.names:
        p.path(s, n, color, n=400, width=2, opacity=0.6)
    for d in s.at:
        for n, z in d.items():
            svg.add(f'<circle class="solved" {p.data(4)} data-name="{n}" data-D="{s.D[s.at.index(d)]:g}" cx="{num(p.x(z.real))}" cy="{num(p.y(z.imag))}" r="2.2" fill="{G.INK_SOFT}"/>')

    end = s.e[-1]
    clock = Clock([(0.6, 0, 0), (8.0, 0, m), (1.5, m, m), (3.0, m, end), (1.4, end, end)], sorted(set(s.e + [m])), per_second=10)
    for n in s.names:
        moving_dot(p, clock, s, n, color, lambda e: e, radius=7)
    labels = {"steady": "does not swing", "1": "lowest dot", "1'": "its mirror"}
    z = {n: s.dot(n, 0.0) for n in s.names}
    for n, text in labels.items():
        dx = -12 if n == "steady" else 12
        svg.add(f'<g>{clock.steps("opacity", lambda e: "1" if e < 0.25 * m else "0")}'
                f'<text x="{p.x(z[n].real) + dx:.0f}" y="{p.y(z[n].imag) - 10:.0f}" font-size="13" fill="{G.INK}" '
                f'text-anchor="{"end" if dx < 0 else "start"}">{text}</text></g>')
    mx = p.x(s.mean(m))
    tx, ty = p.x(2.36), p.y(-0.62)
    svg.add(f'<g opacity="0">{clock.steps("opacity", lambda e: "1" if e >= m else "0")}'
            f'<circle cx="{mx:.1f}" cy="{p.y(0):.1f}" r="17" fill="none" stroke="{G.INK}" stroke-width="1.5"/>'
            f'<line x1="{mx + 13:.1f}" y1="{p.y(0) + 13:.1f}" x2="{tx - 8:.1f}" y2="{ty - 8:.1f}" stroke="{G.INK}" stroke-width="1"/>'
            f'<text x="{tx:.1f}" y="{ty:.1f}" font-size="15" font-weight="bold" fill="{G.INK}">the two lowest dots meet, near D {1 / m + 2:.1f}</text>'
            f'<text x="{tx:.1f}" y="{ty + 20:.1f}" font-size="13" fill="{G.INK_SOFT}">then they part along the middle line: neither swings</text></g>')
    ticks = [(inverse(D), dtext(D)) for D in (math.inf, 200, 100, 70, 50, 40, 34)] + [(end, dtext(lo_D))]
    at = slider(svg, clock, "e", 70, 860, 648, 0, end, ticks, "slider")
    for e in s.e:
        svg.line(at(e), 636, at(e), 642, color, 2)
    svg.text(465, 690, "D, the dimension (colored ticks: solved)", size=13, anchor="middle")
    finish(svg, 704, "dots_move_4.svg", out)


def nine(S, colors, out, name, kind):
    """nine small panels moving together: kind "strength" runs in k/(D - 2), kind "D" in D"""
    svg = G.Svg(1000, surface=WHITE)
    meets = {k: s.meeting() for k, s in S.items()}
    if kind == "strength":
        title = "Solutions 2 to 10 on one scale: k / (D − 2), k the number of the solution"
        lead = "Ring: the two lowest dots have met. On this scale all meet close together; the movie pauses there."
        top = max(k * s.e[-1] for k, s in S.items())
        mid = sorted(k * m for k, m in meets.items() if m is not None)
        stop = mid[-1]
        stops = sorted({k * e for k, s in S.items() for e in s.e if k * e <= top} | {k * m for k, m in meets.items() if m} | {stop})
        clock = Clock([(0.6, 0, 0), (8.6, 0, stop), (1.5, stop, stop), (2.0, stop, top), (1.6, top, top)], stops, per_second=8)
        e_of = {k: (lambda v, k=k: v / k) for k in KS}
    else:
        title = "Solutions 2 to 10 in the dimension D itself"
        lead = "Ring: the two lowest dots have met. In D they meet one after another, higher solutions first."
        hi, low = 150.0, min(s.D[-1] for s in S.values())
        inside = {D for s in S.values() for D in s.D if low <= D <= hi}
        stops = sorted(inside | {1 / m + 2 for m in meets.values() if m})
        clock = Clock([(0.6, hi, hi), (3.0, hi, 80.0), (10.0, 80.0, low), (1.4, low, low)], stops, per_second=8)
        e_of = {k: inverse for k in KS}
    svg.text(20, 30, title, size=19, fill=G.INK, weight="bold")
    for i, line in enumerate((
            "Each dot is one way a small disturbance grows. Across: how fast it grows. Up: how fast it swings. One color per solution.",
            "Only the low corner of each set is shown: more dots lie up and to the right. The lowest dot has its mirror drawn below it.",
            "Colored line: the path of a dot, between solved values. A faded panel is outside the D that are solved.",
            lead)):
        svg.text(20, 52 + 17 * i, line, size=13)
    for i, k in enumerate(KS):
        s, color, m = S[k], colors[k], meets[k]
        x, y = 50 + 322 * (i % 3), 148 + 268 * (i // 3)
        svg.text(x, y - 8, f"Solution {k}", size=15, fill=color, weight="bold")
        svg.text(x + 282, y - 8, f"solved D {dtext(s.D[0])} to {dtext(s.D[-1])}", size=11, anchor="end")
        p = Panel(svg, f"p{k}", x, y, 282, 216, (1.2, 3.4), (-1.3, 2.3), (1.5, 2, 2.5, 3), (-1, 0, 1, 2))
        svg.add(f'<g clip-path="url(#p{k})">')
        for n in s.names:
            p.path(s, n, color, n=120)
        first, last = s.e[0], s.e[-1]
        svg.add(f'<g>{clock.animate("opacity", ["1" if first - 1e-9 <= e_of[k](v) <= last + 1e-9 else "0.3" for v in clock.values], " calcMode=" + chr(34) + "discrete" + chr(34))}')
        for n in s.names:
            if min(p.x(s.dot(n, e).real) for e in s.e) < x + 290 and min(s.dot(n, e).imag for e in s.e) < 2.45:
                moving_dot(p, clock, s, n, color, e_of[k], radius=5.5)
        svg.add("</g></g>")
        if m is not None:
            mx = p.x(s.mean(m))
            svg.add(f'<g opacity="0">{clock.steps("opacity", lambda v, k=k, m=m: "1" if e_of[k](v) >= m - 1e-12 else "0")}'
                    f'<circle cx="{mx:.1f}" cy="{p.y(0):.1f}" r="12" fill="none" stroke="{G.INK}" stroke-width="1.2"/>'
                    f'<text x="{x + 6}" y="{y + 192}" font-size="12" font-weight="bold" fill="{G.INK}">met near D {1 / m + 2:.0f}</text></g>')
        else:
            svg.text(x + 6, y + 182, "not met by", size=12)
            svg.text(x + 6, y + 198, f"D {dtext(s.D[-1])}", size=12)
    base = 148 + 268 * 3 + 28
    svg.add(f'<text x="14" y="520" font-size="13" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 14 520)">swing rate</text>')
    svg.text(500, base - 26, "growth rate", size=13, fill=G.INK, anchor="middle")
    line = base + 22
    if kind == "strength":
        at = slider(svg, clock, "kx", 80, 920, line, 0, top, [(v, f"{v:g}") for v in (0, 0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.14)], "slider")
        for k, m in meets.items():
            if m is not None:
                svg.line(at(k * m), line - 16, at(k * m), line - 6, colors[k], 3)
        svg.text(500, line + 44, "k / (D − 2), larger is lower D. Colored marks: where each solution's two lowest dots meet.", size=13, anchor="middle")
    else:
        # D runs from high on the left to low on the right
        at = slider(svg, clock, "D", 80, 920, line, hi, low, [(v, f"{v:g}") for v in (150, 125, 100, 75, 50, 25)], "slider")
        for k, m in meets.items():
            if m is not None:
                D = 1 / m + 2
                svg.line(at(D), line - 16, at(D), line - 6, colors[k], 3)
                svg.text(at(D), line - 20, str(k), size=12, fill=colors[k], anchor="middle", weight="bold")
        svg.text(500, line + 44, "D, the dimension, falling to the right. Marks: where each solution's two lowest dots meet. The marker slows below D 80.", size=13, anchor="middle")
    finish(svg, line + 62, name, out)


def still(S, colors, out):
    svg = G.Svg(1000, surface=WHITE)
    svg.text(20, 30, "The paths of the growth dots of solutions 2 to 10", size=19, fill=G.INK, weight="bold")
    for i, line in enumerate((
            "Across: how fast a disturbance grows. Up: how fast it swings. All panels have the same scale. One color per solution.",
            "Open ring: the highest solved D. Filled dot: the lowest. Small gray dots: solved values between. Line: a smooth curve through them.",
            "Every dot above the middle line has a mirror dot below it; only the lowest mirror is drawn. High swings repeat, so they are drawn",
            "straight on along the chain.")):
        svg.text(20, 52 + 17 * i, line, size=13)
    for i, k in enumerate(KS):
        s, color = S[k], colors[k]
        x, y = 50 + 322 * (i % 3), 148 + 338 * (i // 3)
        svg.text(x, y - 8, f"Solution {k}", size=15, fill=color, weight="bold")
        svg.text(x + 282, y - 8, f"D {dtext(s.D[0])} to {dtext(s.D[-1])}", size=12, anchor="end")
        p = Panel(svg, f"p{k}", x, y, 282, 290, (1.0, 6.6), (-1.6, 9.4), (2, 3, 4, 5, 6), (0, 2, 4, 6, 8))
        for n in s.names:
            p.path(s, n, color, n=240, width=1.8, opacity=0.8)
        for n in s.names:
            for j, D in enumerate(s.D):
                if n not in s.at[j]:
                    continue
                z = s.at[j][n]
                pos = f'{p.data(k)} data-name="{n}" data-D="{D:g}" cx="{num(p.x(z.real))}" cy="{num(p.y(z.imag))}"'
                if j == 0:
                    svg.add(f'<circle class="solved" {pos} r="5" fill="{WHITE}" stroke="{color}" stroke-width="1.5"/>')
                elif j == len(s.D) - 1:
                    svg.add(f'<circle class="solved" {pos} r="5" fill="{color}"/>')
                else:
                    svg.add(f'<circle class="solved" {pos} r="1.6" fill="{G.INK_SOFT}"/>')
    svg.text(500, 148 + 338 * 2 + 290 + 36, "growth rate", size=13, fill=G.INK, anchor="middle")
    svg.add(f'<text x="14" y="630" font-size="13" fill="{G.INK}" text-anchor="middle" transform="rotate(-90 14 630)">swing rate</text>')
    finish(svg, 148 + 338 * 2 + 290 + 52, "dots_paths.svg", out)


def draw(out=HERE):
    S = load()
    colors = ramp(KS)
    movie_one(S, colors, out)
    nine(S, colors, out, "dots_move_strength.svg", "strength")
    nine(S, colors, out, "dots_move_D.svg", "D")
    still(S, colors, out)


# ---------------------------------------------------------------- check

def check(mutate):
    """read the keyframes of each movie: where the slider stands on a solved D, every dot must show the table's value"""
    table_ = {}
    for r in read(TABLE):
        table_.setdefault((int(r["solution"]), f"{float(r['D']):g}"), {})[r["dot"]] = complex(float(r["Re"]), float(r["Im"]))
    ns = "{http://www.w3.org/2000/svg}"
    bad = 0
    for name in SVGS:
        path = os.path.join(HERE, name)
        root = ET.parse(path).getroot()
        size = os.path.getsize(path)
        dots = [c for c in root.iter(ns + "circle") if c.get("class") in ("dot", "solved")]
        if mutate == "shift":
            c = next(c for c in dots if c.get("data-k") == "4" and c.get("data-name") == "1")
            d = 0.01 * float(c.get("data-sx"))
            for a in c.iter(ns + "animate"):
                if a.get("attributeName") == "cx":
                    a.set("values", ";".join(str(float(v) + d) for v in a.get("values").split(";")))
            c.set("cx", str(float(c.get("cx")) + d))
        marker = next((c for c in root.iter(ns + "circle") if c.get("id") == "slider"), None)
        values = None
        if marker is not None:
            anim = marker.find(ns + "animate")
            a, b, var = float(marker.get("data-a")), float(marker.get("data-b")), marker.get("data-var")
            values = [(float(v) - a) / b for v in anim.get("values").split(";")]
            times = anim.get("keyTimes")
        n, worst, where = 0, 0.0, ""

        def compare(c, D, cx, cy):
            nonlocal n, worst, where, bad
            k, dot = int(c.get("data-k")), c.get("data-name")
            row = table_[k, D]
            want = row.get(dot, row.get(dot.rstrip("'")))
            got = complex((cx - float(c.get("data-x0"))) / float(c.get("data-sx")), (float(c.get("data-y0")) - cy) / float(c.get("data-sy")))
            miss = abs(got - want)
            n += 1
            if miss > worst:
                worst, where = miss, f"solution {k}, dot {dot}, D {D}"
            bad += miss > 1e-3

        for c in dots:
            if c.get("class") == "solved":
                compare(c, c.get("data-D"), float(c.get("cx")), float(c.get("cy")))
                continue
            anim = {a.get("attributeName"): a for a in c.findall(ns + "animate")}
            if anim["cx"].get("keyTimes") != times or anim["cy"].get("keyTimes") != times:
                sys.exit(f"{name}: a dot does not share the slider's keyTimes")
            cx, cy = anim["cx"].get("values").split(";"), anim["cy"].get("values").split(";")
            k = int(c.get("data-k"))
            for D in [D for kk, D in table_ if kk == k]:
                e = inverse(float(D))
                v = {"e": e, "kx": k * e, "D": float(D)}[var]
                if not min(values) - 1e-7 <= v <= max(values) + 1e-7:
                    continue
                at = min(range(len(values)), key=lambda i: abs(values[i] - v))
                if abs(values[at] - v) > (1e-3 if var == "D" else 2e-6):
                    print(f"{name}: no keyframe at solution {k}, D {D}")
                    bad += 1
                    continue
                compare(c, D, float(cx[at]), float(cy[at]))
        ok = size < 400_000 and n > 0
        bad += not ok
        print(f"{name}: {size / 1000:.0f} kB, {n} dot values at solved D, largest miss {worst:.1e} ({where}){'' if ok else ' FAIL'}")
    S = load()
    if mutate == "swap":
        d = S[10].at[3]
        d["2"], d["3"] = d["3"], d["2"]
    miss, where = jumps(S)
    print(f"largest miss from the continuation of the last two solves: {miss:.3f} of the step between dots ({where}); bar 1/3")
    bad += miss > 1 / 3
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


def meet():
    for k, s in load().items():
        m = s.meeting()
        if m is None:
            print(f"solution {k}: no meeting down to D {s.D[-1]:g}, half square {s.half_square(s.e[-1]):+.5f}")
        else:
            i = bisect.bisect_right(s.e, m)
            print(f"solution {k}: D {1 / m + 2:.2f}, k/(D-2) {k * m:.4f}, between solves at D {s.D[i - 1]:g} and {s.D[i]:g}")
    return 0


def main(argv):
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    words = [a for a in argv if not (a.startswith("--") and "=" in a)]
    mutate = kw.get("mutate", "")
    if words == ["--check"] and mutate in ("", "shift", "swap"):
        return check(mutate)
    if words == ["table"] and "raw" in kw and "spectra" in kw and mutate in ("", "drop", "rate"):
        return table(kw["raw"], kw["spectra"], mutate)
    if words == ["draw"] and not kw:
        return draw()
    if words == ["meet"] and not kw:
        return meet()
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
