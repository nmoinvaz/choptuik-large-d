#!/usr/bin/env python3
"""Two pictures of one step: the misses of a rule change smoothly with the solution number, so the misses of the solutions before say what the next
one's will be (#1326; notes/MISS_SHAPES.md, notes/CONNECTION_LAWS.md 7).

    python3 solver/newmath/plot_carry_on.py law                             # writes solver/newmath/carry_on_law.svg
    python3 solver/newmath/plot_carry_on.py rates --spectrum=SPECTRUM.json  # writes solver/newmath/carry_on_rates.svg
    python3 solver/newmath/plot_carry_on.py law|rates … --mutate=shift      # must fail, exit 1, and write nothing

law: the period law's miss at one place x = k/(D - 2) for each solution k (cubic in ln x through the four nearest rows of
data/limit_miss_table.csv), carried on in k^(-1/2) from the three solutions before; the picture needs each solution from 15 on within 0.02%.
rates: solution 12's growing rates at infinite D against the forecast stored before the result (chain_forecast_12b.csv), bar 0.2% of a step.
--mutate=shift moves one solution's miss by 0.05%, or one rate by 1% of a step. Needs numpy.
"""
import csv, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "hp"))
import data_graphs as G
REPO, MUT, X = "https://github.com/nmoinvaz/choptuik-large-d", "--mutate=shift" in sys.argv, 0.1
ENTRIES = (("a15-50", "period, solutions 15 to 50"), ("a6-11", "period, solutions 6 to 11"), ("b", "period at infinite D, to 100"),
           ("c3", "period against D, one solution"), ("e2", "start of a low-D run"))
rows = lambda p: list(csv.DictReader(open(os.path.join(ROOT, p), newline="")))


def lagrange(xs, ys, x):
    return sum(y * math.prod((x - b) / (a - b) for j, b in enumerate(xs) if j != i) for i, (a, y) in enumerate(zip(xs, ys)))


def misses():
    """{k: the law's miss in % at x = X}"""
    pts, out = {}, {}
    for r in rows("solver/inner_conv/data/limit_miss_table.csv"):
        if r["suspect"] == "0" and int(r["solution"]) >= 5:
            pts.setdefault(int(r["solution"]), []).append((math.log(float(r["x"]) / X), float(r["miss_percent"])))
    for k, p in pts.items():
        p = sorted(p, key=lambda q: abs(q[0]))[:4]
        if len(p) == 4 and min(q[0] for q in p) <= 1e-3 and max(q[0] for q in p) >= -1e-3:
            out[k] = lagrange([q[0] for q in p], [q[1] for q in p], 0.0)
    if MUT: out[30] += 0.05
    return out


def carried(m, k):
    b = sorted(j for j in m if j < k)[-3:]
    return lagrange([j ** -.5 for j in b], [m[j] for j in b], k ** -.5)


def plus(svg, x, y, c, s=9):
    svg.line(x - s, y, x + s, y, c, 2); svg.line(x, y - s, x, y + s, c, 2)


def dot(svg, x, y, c, tip):
    G.marker(svg, "circle", x, y, c, tip)


def key(svg, x, y, forecast, found):
    plus(svg, x, y - 4, G.SERIES[1], 7); svg.text(x + 14, y, forecast, size=12, fill=G.INK_SOFT)
    dot(svg, x + 230, y - 4, G.SERIES[0], found); svg.text(x + 242, y, found, size=12, fill=G.INK_SOFT)


def law():
    m = misses(); ks = sorted(m); off = {k: carried(m, k) - m[k] for k in ks if k >= 8}
    print(" solution   law's miss (%)   carried on from the three before   off by")
    for k in ks: print(f"{k:>8} {m[k]:>+14.4f}" + (f" {carried(m, k):>+26.4f} {off[k]:>+20.4f}" if k in off else ""))
    high = [k for k in off if k >= 15]; bad = [k for k in high if abs(off[k]) > 0.02]
    if bad or not high: print("FAIL: carried on badly at solutions", bad); return 1
    svg = G.Svg(860); v = lambda k: 1 - k ** -.5; lo, hi = v(5) - .03, v(50) + .02
    y0 = G.caption(svg, 16, 26, "The rule is a little wrong each time, but wrong in a pattern", f"How far the period rule misses, at the same place (D about {1 / X:g} times the solution number). Each dot is one solution.") + 14
    xm, ym = G.axes(svg, 78, y0, 740, 270, (lo, hi), (-1.1, .4), "solution number", "miss (%)", xfmt=lambda t: "", yfmt=lambda t: f"{t:g}")
    line = " ".join(f"{xm(1 - t):.1f},{ym(lagrange([j ** -.5 for j in b], [m[j] for j in b], t)):.1f}" for b, t in ((sorted(ks, key=lambda j: abs(j ** -.5 - t))[:4], t) for t in np.linspace(ks[0] ** -.5, ks[-1] ** -.5, 160)))
    svg.add(f'<polyline points="{line}" fill="none" stroke="{G.GRID}" stroke-width="3"/>')
    for k in ks:
        if k in off: plus(svg, xm(v(k)), ym(carried(m, k)), G.SERIES[1])
        dot(svg, xm(v(k)), ym(m[k]), G.SERIES[0], f"solution {k}: {m[k]:+.4f}%"); svg.text(xm(v(k)), y0 + 270 + 16, str(k), size=11, fill=G.INK_SOFT, anchor="middle")
    key(svg, 430, y0 + 250, "guessed from the three dots before", "what the solver found")
    t = {r["entry"]: r for r in rows("solver/newmath/miss_shapes_verdict.csv")}
    bars = [(name, float(t[e]["worst_rule_pct"]), float(t[e]["worst_bend_chosen_variable_pct"]), t[e]["established"] == "1") for e, name in ENTRIES]
    y1 = G.caption(svg, 16, y0 + 270 + 80, "So we can correct the rule before we compute", "Largest miss on answers that were left out. Orange: the old rule. Blue: with the pattern carried on.") + 14
    xb, _ = G.axes(svg, 270, y1, 460, 40 * len(bars), (0.001, 20, "log"), (0, 1), "largest miss (%)", "\u200b", xfmt=lambda t: f"{t:g}" if round(math.log10(t), 6) % 1 == 0 else "", yfmt=lambda t: "")
    for i, (name, a, b, good) in enumerate(bars):
        y = y1 + 40 * i + 20; svg.text(260, y + 4, name, size=13, fill=G.INK if good else G.INK_SOFT, anchor="end")
        svg.line(xb(a), y, xb(b), y, G.GRID, 4); dot(svg, xb(a), y, G.SERIES[1], f"{a:g}%"); dot(svg, xb(b), y, G.SERIES[0], f"{b:g}%")
        svg.text(max(xb(a), xb(b)) + 12, y + 4, f"{a / b:.0f} times closer" if good else "not shown to help", size=12, fill=G.INK_SOFT)
    end = G.footnote(svg, ["solver/newmath/plot_carry_on.py"], None, [], y1 + 40 * len(bars) + 56, REPO)
    open(os.path.join(HERE, "carry_on_law.svg"), "w").write(svg.finish(end)); print("ok: wrote carry_on_law.svg, height", end); return 0


def rates():
    path = next(a.split("=", 1)[1] for a in sys.argv if a.startswith("--spectrum=")); d = json.load(open(path)); w = d["omega"]
    f = [complex(float(r["rate"]), float(r["swing"])) for r in rows("solver/newmath/chain_forecast_12b.csv")]; step = abs(np.diff(f).mean())
    L = [complex(e["re"] + 2, e["im"]) for e in d["eigen"]]; copies = [c for z in L if z.real > 2.01 for z in (z, z.conjugate()) for c in (z + 2j * w * n for n in (-1, 0, 1, 2))]
    got = [min(copies, key=lambda c: abs(c - z)) for z in f]
    if MUT: got[5] += 0.01 * step * 1j
    off = [100 * abs(a - b) / step for a, b in zip(got, f)]
    for i, (a, b, o) in enumerate(zip(f, got, off)): print(f"{i + 1:>3}  forecast {a:.4f}   found {b:.6f}   off by {o:.3f}% of a step")
    if max(off) > 0.2: print(f"FAIL: worst {max(off):.3f}% of a step, bar 0.2%"); return 1
    svg = G.Svg(860); y0 = G.caption(svg, 16, 26, "Solution 12 landed on its forecast, all eleven dots", "Each dot is one way solution 12 can grow. The crosses were stored before the result came in.") + 14
    xm, ym = G.axes(svg, 78, y0, 740, 330, (1.5, 8), (0, 12.5), "how fast it grows", "how fast it swings", xfmt=lambda t: f"{t:g}", yfmt=lambda t: f"{t:g}")
    for a, b in zip(f, got): plus(svg, xm(a.real), ym(a.imag), G.SERIES[1], 11); dot(svg, xm(b.real), ym(b.imag), G.SERIES[0], f"{b:.5f}")
    key(svg, 430, y0 + 306, "forecast from solutions 9 to 11", "what the solver found")
    y1 = G.caption(svg, 16, y0 + 330 + 80, "How far off was each one?", "In % of the gap between two neighboring dots. A bar above the line would have sunk the forecast.") + 14
    xb, yb = G.axes(svg, 78, y1, 740, 150, (.4, 11.6), (0, .25), "way to grow, slowest swing first", "off by (%)", xfmt=lambda t: f"{t:g}" if t == int(t) and t >= 1 else "", yfmt=lambda t: f"{t:g}")
    for i, o in enumerate(off): svg.add(f'<rect x="{xb(i + 1) - 14:.1f}" y="{yb(o):.1f}" width="28" height="{yb(0) - yb(o):.1f}" fill="{G.SERIES[0]}"/>')
    svg.line(xb(.4), yb(.2), xb(11.6), yb(.2), G.SERIES[1], 2); svg.text(xb(11.6), yb(.2) - 6, "limit set beforehand", size=12, fill=G.INK_SOFT, anchor="end")
    end = G.footnote(svg, ["Infinite D; solver/newmath/plot_carry_on.py"], None, [], y1 + 150 + 56, REPO)
    open(os.path.join(HERE, "carry_on_rates.svg"), "w").write(svg.finish(end)); print("ok: wrote carry_on_rates.svg, height", end); return 0


if __name__ == "__main__": sys.exit(law() if sys.argv[1:2] == ["law"] else rates())
