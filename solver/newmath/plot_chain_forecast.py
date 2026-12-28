#!/usr/bin/env python3
"""chain_forecast.svg: the growing rates of echoing solution 11 at D = infinity against the forecast of notes/CONNECTION_LAWS.md 7.

The forecast is cone_law_echo.py's guess() from solutions 8 to 10: 10 pairs in even steps.  The rates found are those of solution 11
in solver/inner_conv/data/mode_field.csv, or of a spectrum file of mode_field.py: --spectrum=FILE.  Exit 1 when their number is not
the forecast's or a pair is off by more than 6% of a step.  --mutate=twelve holds them against the forecast for solution 12, whose chain
lies within the bar but has 11 pairs.  "copy" is the plain rival: solution 10's own chain with one more pair."""

import csv
import json
import math
import os
import sys

import numpy as np

OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import cone_law_echo as E  # noqa: E402
import data_graphs as G  # noqa: E402

BAR = 0.06


def found():
    if "spectrum" in OPT:
        s = json.load(open(OPT["spectrum"]))
        return s["omega"], [complex(e["re"] + 2, e["im"]) for e in s["eigen"] if e["re"] > 1e-3 and 1e-3 < e["im"] <= s["omega"]]
    return E.stored()[11]


def waves(some):
    """chain_waves.svg: what one dot stands for, a disturbance exp(rate t) cos(swing t) of log time t; its size and its swing apart"""
    svg = G.Svg(860)
    t = np.linspace(0, 6, 1201)
    y0 = G.caption(svg, 16, 26, "Each dot is a disturbance that grows: farther right means faster", "Log time runs toward the moment of collapse. Each grid line up is 100,000 times larger.") + 14
    xm, ym = G.axes(svg, 78, y0, 640, 210, (0, 6), (0, 18), "log time", "size", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"10^{v:g}" if v else "1")
    for c, (m, z) in enumerate(some):
        end = min(6, 18 * math.log(10) / z.real)
        svg.line(xm(0), ym(0), xm(end), ym(z.real * end / math.log(10)), G.SERIES[c], 3)
        inside = end < 6
        svg.text(xm(end) + (0 if inside else 8), ym(z.real * end / math.log(10)) + (-6 if inside else 4), f"dot {m}", size=12, anchor="middle" if inside else "start", weight="bold")
    y1 = G.caption(svg, 16, y0 + 210 + 76, "It also swings back and forth: higher up means faster", "The same three with their growth divided out. The solution's own echo adds a ripple, left out here.") + 14
    for c, (m, z) in enumerate(some):
        top = y1 + c * 74
        svg.line(78, top + 30, 718, top + 30, G.GRID, 1)
        pts = " ".join(f"{xm(x):.1f},{top + 30 - 24 * math.cos(z.imag * x):.1f}" for x in t)
        svg.add(f'<polyline points="{pts}" fill="none" stroke="{G.SERIES[c]}" stroke-width="2.5"/>')
        svg.text(726, top + 28, f"dot {m}", size=12, weight="bold")
        svg.text(726, top + 44, f"{6 * z.imag / (2 * math.pi):.1f} swings", size=11)
    h = G.footnote(svg, ["Rates of solution 11 at infinite D; solver/inner_conv/mode_field.py"], None, [], y1 + 3 * 74 + 18, "https://github.com/nmoinvaz/choptuik-large-d")
    open(os.path.join(HERE, "chain_waves.svg"), "w").write(svg.finish(h))
    for m, z in some:
        print(f"dot {m}: grows {math.exp(z.real):.3g} times per unit of log time, one swing in {2 * math.pi / z.imag:.3f} units, {math.exp(z.real * 2 * math.pi / z.imag):.3g} times larger per swing")


def main():
    ends = {}
    for k in (8, 9, 10):
        w, v = E.stored()[k]
        ch = E.chain(w, v)[1]
        ch = ch if ch[0].real < ch[-1].real else ch[::-1]
        ends[k] = 1 / w, ch[0], np.diff(ch).mean(), ch[-1]
    of = 12 if OPT.get("mutate") == "twelve" else 11
    z0, st, _ = E.guess(ends, (8, 9, 10), of)
    w, v = found()
    pairs = []
    for m, z in enumerate(sorted(v, key=lambda z: z.real)):
        f = z0 + m * st
        y = min((q + 2j * w * i for q in (z, z.conjugate()) for i in (-1, 0, 1, 2)), key=lambda y: abs(y - f))
        pairs.append((f, y))
        print(f"pair {m + 1:2d}: forecast {f:.4f}, found {y:.6f}, off by {100 * abs(y - f) / abs(st):.2f}% of a step")
    worst = max(abs(y - f) / abs(st) for f, y in pairs)
    ok = len(pairs) == of - 1 and worst <= BAR
    print(f"{'ok' if ok else 'FAIL'}: {len(pairs)} pairs, the worst off by {100 * worst:.2f}% of a step (bar 6%)")
    _, a, t, _ = ends[10]
    rival = [abs(y - (a + m * t)) / abs(st) for m, (_, y) in enumerate(pairs)]
    print(f"first and last pair: forecast off by {100 * abs(pairs[0][1] - pairs[0][0]) / abs(st):.3f}% and {100 * abs(pairs[-1][1] - pairs[-1][0]) / abs(st):.3f}%, copy by {100 * rival[0]:.3f}% and {100 * rival[-1]:.3f}%, its worst {100 * max(rival):.2f}%")
    if "mutate" in OPT:
        sys.exit(int(not ok))

    svg = G.Svg(860)
    y0 = G.caption(svg, 16, 26, "Solution 11: ten ways to grow, forecast before they were computed", "Rings: the forecast, from solutions 8 to 10. Dots: what the solver found.") + 18
    xm, ym = G.axes(svg, 66, y0, 770, 330, (1.5, 7.5), (0, 12), "how fast it grows (rate per unit of log time)", "how fast it swings", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    ring, dot = G.SERIES[1], G.SERIES[0]
    for m, (f, z) in enumerate(pairs, 1):
        svg.add(f'<circle cx="{xm(f.real):.1f}" cy="{ym(f.imag):.1f}" r="11" fill="none" stroke="{ring}" stroke-width="2.5"/>')
        svg.add(f'<circle cx="{xm(z.real):.1f}" cy="{ym(z.imag):.1f}" r="5" fill="{dot}"><title>pair {m}: {z:.6f}</title></circle>')
        svg.text(xm(f.real) + 18, ym(f.imag) + 14, str(m), size=12)
    y1 = G.caption(svg, 16, y0 + 330 + 78, "How far off was each forecast?", "Distance from ring to dot, in % of the step between neighbors. A bar above the line would have refuted the forecast.") + 14
    xb, yb = G.axes(svg, 66, y1, 770, 150, (0.4, 10.6), (0, 8), "way to grow, numbered as above", "off by (%)", xfmt=lambda v: f"{v:g}" if v == int(v) and v >= 1 else "", yfmt=lambda v: f"{v:g}")
    for m, (f, z) in enumerate(pairs, 1):
        off = 100 * abs(z - f) / abs(st)
        svg.line(xb(m), yb(0), xb(m), yb(off), dot, 14)
        svg.text(xb(m), yb(off) - 6, f"{off:.1f}%", size=11, anchor="middle")
    svg.line(66, yb(100 * BAR), 836, yb(100 * BAR), ring, 2.5)
    svg.text(832, yb(100 * BAR) - 6, "limit set in advance", size=12, anchor="end")
    h = G.footnote(svg, ["Infinite D; solver/inner_conv/mode_field.py"], None, [], y1 + 150 + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    open(os.path.join(HERE, "chain_forecast.svg"), "w").write(svg.finish(h))
    waves([(m, pairs[m - 1][1]) for m in (1, 5, 10)])
    sys.exit(int(not ok))


main()
