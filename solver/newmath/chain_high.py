#!/usr/bin/env python3
"""chain_high.py: the growing rates of echoing solutions 12 and up at D = infinity against forecasts stored before the runs (#1326).

    python3 solver/newmath/chain_high.py table --s=15 --main=S1.json --block=S2.json --state=S3.json --forecast=chain_forecast_15.csv [--walk=W48.json,W96.json]
                                               [--bar=1] [--csv=FILE] [--mutate=move|drop|count]
    python3 solver/newmath/chain_high.py plot --s=15                writes solver/newmath/chain_mirror.svg from chain_high.csv

S1 and S2 are lists of mode_field.py (spectrum … --start) at two blocks, S3 from a second state of the solution; W are summaries of its walk, which counts
the rates right of a line without using the list.  Rates L = lambda + 2, modulo 2 i omega and conjugation, so the line Im L = omega is a mirror: a pair has
one dot below it and a twin above.  Two dots ON the line are one pair whose twins met there and moved apart along it.
table exits 1 unless solution s has s - 1 pairs, each within bar percent of a step of the forecast, the same at both blocks and from the second state to 0.1%
of a step, and every walk counts what the list holds right of its line.  Without a walk it says so and writes "no" under counted.
Numerical evidence, float64: rates below 2 are lost at these sizes and are not listed.  --mutate: move shifts one rate by 2% of a step, drop leaves one out,
count adds one to a walk's count."""

import csv
import json
import os
import sys

import numpy as np

OPT = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, "chain_high.csv")
HEAD = ["solution", "pair", "rate", "swing", "forecast_rate", "forecast_swing", "off_percent_of_step", "blocks_differ_percent", "states_differ_percent", "counted", "J", "M", "omega"]
MUT = OPT.get("mutate", "")


def roots(path):
    s = json.load(open(path)); w = s["omega"]
    up = [complex(e["re"] + 2, e["im"]) for e in s["eigen"] if e["im"] > 1e-3 and e["re"] > 1e-3]
    return s, w, up


def fold(z, w):
    """the dot of z on or below the mirror"""
    y = abs(z.imag) % (2 * w)
    return complex(z.real, min(y, 2 * w - y))


def table():
    k = int(OPT["s"]); bar = float(OPT.get("bar", 1)); bad = []
    s, w, up = roots(OPT["main"])
    want = [complex(float(r["rate"]), float(r["swing"])) for r in csv.DictReader(open(os.path.join(HERE, OPT["forecast"])))]
    step = abs(np.diff(want).mean())
    if MUT == "move": up[3] += 0.02 * step
    if MUT == "drop": up = up[1:]
    others = {n: roots(OPT[n])[2] for n in ("block", "state")}
    far = lambda z, lst: 100 * min(abs(fold(z, w) - fold(y, w)) for y in lst) / step
    pair = {}
    for z in up:
        m = min(range(len(want)), key=lambda i: abs(fold(want[i], w) - fold(z, w)))
        if all(abs(fold(z, w) - fold(y, w)) > 1e-5 for y in pair.get(m, [])): pair.setdefault(m, []).append(z)  # a twin inside the window is the same dot
    on = [m for m, v in pair.items() if len(v) == 2 and all(abs(z.imag - w) < 1e-4 for z in v)]
    if len(want) != k - 1 or sorted(pair) != list(range(k - 1)) or any(len(v) != 1 and m not in on for m, v in pair.items()):
        bad.append(f"{sum(map(len, pair.values()))} dots in {len(pair)} pairs, wanted {k - 1} pairs")
    counted = "no"
    for f in [f for f in OPT.get("walk", "").split(",") if f]:
        q = json.load(open(f)); have = 2 * len([z for z in up if z.real - 2 > q["line"] and z.imag <= q["top"] * w]); c = q["count"] + (MUT == "count")
        print(f"walk with {q['pieces']} pieces right of L = {q['line'] + 2:g}: {c} rates, the list holds {have}")
        counted = f"right of {q['line'] + 2:g}"
        if c != have or not q["is_count"]: bad.append("a walk counts another number than the list")
    rows = []
    for m, f in enumerate(want):
        for z in sorted(pair.get(m, []), key=lambda z: z.real):
            shown = min((y + 2j * w * i for y in (z, z.conjugate()) for i in (-1, 0, 1, 2)), key=lambda y: abs(y - f))
            off, b, t = 100 * abs(shown - f) / step, far(z, others["block"]), far(z, others["state"])
            rows.append([k, m + 1, f"{shown.real:.6f}", f"{shown.imag:.6f}", f"{f.real:.4f}", f"{f.imag:.4f}", f"{off:.3f}", f"{b:.4f}", f"{t:.4f}", counted, s["J"], s["M"], f"{w:.12f}"])
            if off > bar: bad.append(f"pair {m + 1} is {off:.2f}% of a step from the forecast (bar {bar:g}%)")
            if max(b, t) > 0.1: bad.append(f"pair {m + 1} moves by {max(b, t):.2f}% of a step with the block or the state")
            print(f"pair {m + 1:2d}: {shown:.6f}, forecast {f:.4f}, off {off:.3f}% of a step; other block {b:.4f}%, other state {t:.4f}%" + ("  on the mirror" if m in on else ""))
    print(f"solution {k}: {len(pair)} pairs, worst {max(float(r[6]) for r in rows):.3f}% of a step (bar {bar:g}%), counted: {counted}")
    for b in bad: print("FAIL", b)
    if bad: return 1
    print("PASS")
    if "csv" in OPT:
        old = [r for r in csv.reader(open(OPT["csv"], newline=""))][1:] if os.path.exists(OPT["csv"]) else []
        out = sorted([r for r in old if int(r[0]) != k] + [[str(c) for c in r] for r in rows], key=lambda r: (int(r[0]), int(r[1]), float(r[2])))
        with open(OPT["csv"], "w", newline="") as f: wr = csv.writer(f, lineterminator="\n"); wr.writerow(HEAD); wr.writerows(out)
        print("wrote", OPT["csv"])
    return 0


def plot():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    k = int(OPT.get("s", 15)); rows = [r for r in csv.DictReader(open(TABLE)) if int(r["solution"]) == k]; w = float(rows[0]["omega"])
    v = [(int(r["pair"]), complex(float(r["rate"]), float(r["swing"])), complex(float(r["forecast_rate"]), float(r["forecast_swing"]))) for r in rows]
    svg = G.Svg(1000, surface="#ffffff"); BLUE, RED, SOFT = G.SERIES[0], G.SERIES[1], G.INK_SOFT
    y0 = G.caption(svg, 16, 26, f"Solution {k}: a pair of dots that met in the mirror", "Each dot is one way a small disturbance can grow: how fast it grows (across) and how fast it swings (up).")
    top = y0 + 26; hgt = 520
    X, Y = G.axes(svg, 64, top, 420, hgt, (1.7, 9.3), (0, 15.4), "how fast it grows", "how fast it swings", xfmt=lambda x: f"{x:g}", yfmt=lambda x: f"{x:g}")
    svg.line(64, Y(w), 484, Y(w), RED, 1.6); svg.text(72, Y(w) - 8, "the mirror", size=12, fill=RED)
    for m, z, f in v:
        t = z.conjugate() + 2j * w; t = complex(t.real, abs(t.imag))
        if abs(z.imag - w) > 1e-4: svg.add(f'<circle cx="{X(t.real):.1f}" cy="{Y(t.imag):.1f}" r="4.5" fill="{G.SURFACE}" stroke="{BLUE}" stroke-width="1.4"><title>twin of pair {m}: {t:.4f}</title></circle>')
    for m, z, f in v: svg.add(f'<circle cx="{X(z.real):.1f}" cy="{Y(z.imag):.1f}" r="5" fill="{BLUE}" stroke="{G.SURFACE}" stroke-width="1"><title>pair {m}: {z:.6f}</title></circle>')
    svg.add(f'<circle cx="82" cy="{top + 18}" r="5" fill="{BLUE}"/>'); svg.text(94, top + 22, f"the {k - 1} dots, on one curve", size=12, fill=G.INK)
    svg.add(f'<circle cx="82" cy="{top + 38}" r="4.5" fill="{G.SURFACE}" stroke="{BLUE}" stroke-width="1.4"/>'); svg.text(94, top + 42, "their twins in the mirror", size=12, fill=G.INK)
    pair = [(z, f) for m, z, f in v if abs(z.imag - w) < 1e-4]
    if len(pair) != 2: print("FAIL no pair on the mirror"); return 1
    (a, f), (b, _) = pair; c = f.real; g = 2 * w - f.imag; span = 0.0085
    x0 = 610; wid = 340
    X2, Y2 = G.axes(svg, x0, top + 60, wid, 340, (c - span, c + span), (w - span, w + span), "how fast it grows", "how fast it swings", xfmt=lambda x: f"{x:.3f}", yfmt=lambda x: f"{x:.3f}")
    svg.text(x0, top + 22, "Where the seventh dot meets its twin", size=14, fill=G.INK, weight="bold"); svg.text(x0, top + 42, f"about {round((9.3 - 1.7) / 420 / (2 * span / wid) / 50) * 50:g} times larger", size=12, fill=SOFT)
    svg.line(x0, Y2(w), x0 + wid, Y2(w), RED, 1.6); svg.text(x0 + 8, Y2(w) - 8, "the mirror", size=12, fill=RED)
    svg.add(f'<rect x="{X(c) - 9:.1f}" y="{Y(w) - 9:.1f}" width="18" height="18" fill="none" stroke="{G.INK}" stroke-width="1.2"/>')
    svg.line(X(c) + 9, Y(w) - 9, x0, top + 60, G.GRID, 1); svg.line(X(c) + 9, Y(w) + 9, x0, top + 400, G.GRID, 1)
    for yy, name in ((f.imag, "forecast dot"), (g, "its twin")):
        for dx, dy in ((7, 0), (0, 7)): svg.line(X2(c) - dx, Y2(yy) - dy, X2(c) + dx, Y2(yy) + dy, SOFT, 2)
        svg.text(X2(c) + 14, Y2(yy) + 4, name, size=12, fill=SOFT)
    for z in (a, b):
        svg.add(f'<circle cx="{X2(z.real):.1f}" cy="{Y2(z.imag):.1f}" r="8" fill="{BLUE}" stroke="{G.SURFACE}" stroke-width="1.5"><title>{z:.6f}</title></circle>')
        svg.text(X2(z.real), Y2(z.imag) + 26, f"{z.real:.4f}", size=12, fill=G.INK, anchor="middle")
    svg.text(x0, top + 470, "Forecast: a dot just below the mirror and its twin just above.", size=12, fill=G.INK)
    svg.text(x0, top + 490, "Found: both sit on the mirror, side by side.", size=12, fill=G.INK)
    h = G.footnote(svg, ["Infinite D, numerical; solver/newmath/chain_high.py, chain_high.csv"], None, [], top + hgt + 62, "https://github.com/nmoinvaz/choptuik-large-d")
    out = OPT.get("out", os.path.join(HERE, "chain_mirror.svg")); open(out, "w").write(svg.finish(h)); print("wrote", out, "height", h); return 0


if __name__ == "__main__":
    sys.exit(plot() if ARGS == ["plot"] else table())
