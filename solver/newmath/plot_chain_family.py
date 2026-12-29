#!/usr/bin/env python3
"""chain_family.svg: the growing pairs of echoing solutions 3 to 11 at D = infinity: other values in each solution, on nearly one curve.

The rates are those of solver/inner_conv/data/mode_field.csv, each solution's pairs put in a chain as in cone_law_echo.py; --spectrum=FILE
takes solution 11 from a spectrum file of mode_field.py.  Prints how far each solution's pairs lie from the curve through the pairs of the
last one, in its steps, and exits 1 when that passes 6% or solution k has not k - 1 pairs.  --mutate=rate moves one rate off the curve by a
tenth of a step.

--forecast=K --csv=FILE writes the pairs forecast for solution K: first pair, mean step and bend each by a parabola in 1/omega through the
last three solutions.  --hindcast tries the rule on the solutions known.  --against=SPECTRUM --forecast=K --csv=FILE holds a spectrum file of
solution K against the stored forecast, and against the curve of solution 11 as it stands: exit 1 when the number of pairs differs or one is
off by more than --bar percent of a step."""

import csv
import json
import os
import sys

import numpy as np
from scipy.interpolate import CubicSpline

OPT = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[1:] if a.startswith("--"))
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import cone_law_echo as E  # noqa: E402
import data_graphs as G  # noqa: E402

BAR = 0.06


def read():
    all_ = {k: v for k, v in E.stored().items() if k > 2}
    if "spectrum" in OPT:
        s = json.load(open(OPT["spectrum"]))
        all_[11] = s["omega"], [complex(e["re"] + 2, e["im"]) for e in s["eigen"] if e["re"] > 1e-3 and 1e-3 < e["im"] <= s["omega"]]
    out = {}
    for k, (w, v) in sorted(all_.items()):
        ch = E.chain(w, v)[1]
        ch = np.array(ch if ch[0].real < ch[-1].real else ch[::-1])
        # a rate's copies are z + 2 i w and conj z: take the chain that starts at the slowest swing
        out[k] = ch if ch[0].imag < ch[-1].imag else ch.conj() + 2j * w
    return out


def forecast(ch, k, at):
    """the pairs of solution k from those of the three solutions `at`"""
    u = {i: 1 / E.L.STATES[i][0] for i in (*at, k)}
    c = [np.prod([(u[k] - u[j]) / (u[i] - u[j]) for j in at if j != i]) for i in at]
    s = np.linspace(0, 1, k - 1)
    out = 0
    for q, i in zip(c, at):
        z = ch[i]
        x = np.linspace(0, 1, len(z))
        step = np.diff(z).mean()
        out = out + q * np.array([z[0], step, 0])[:, None] * np.ones(k - 1)
        b = (z - z[0]) / step - x * (len(z) - 1)
        out[2] += q * (CubicSpline(x, b.real)(s) + 1j * CubicSpline(x, b.imag)(s))
    return out[0] + out[1] * (np.arange(k - 1) + out[2])


def hindcast(ch):
    for ahead in (1, 4):
        for k in range(4 + ahead + 2, max(ch) + 1):
            at = tuple(range(k - ahead - 2, k - ahead + 1))
            f = forecast(ch, k, at)
            print(f"solution {k} from {at[0]} to {at[-1]}: at most {100 * np.abs(f - ch[k]).max() / abs(np.diff(ch[k]).mean()):.2f}% of a step off")


def stored_forecast(ch, k):
    if "against" not in OPT:
        at = tuple(sorted(ch)[-3:])
        z = forecast(ch, k, at)
        with open(OPT["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["solution", "pair", "rate", "swing"])
            w.writerows([k, m + 1, f"{q.real:.4f}", f"{q.imag:.4f}"] for m, q in enumerate(z))
        print(f"{k - 1} pairs forecast for solution {k} from solutions {at}, first {z[0]:.4f}, last {z[-1]:.4f}")
        return True
    want = np.array([complex(float(r["rate"]), float(r["swing"])) for r in csv.DictReader(open(OPT["csv"]))])
    s = json.load(open(OPT["against"]))
    v = [complex(e["re"] + 2, e["im"]) for e in s["eigen"] if e["re"] > 1e-3 and 1e-3 < e["im"] <= s["omega"]]
    step = abs(np.diff(want).mean())
    old = CubicSpline(ch[11].imag, ch[11].real)
    worst, still, used = 0, 0, set()
    for m, f in enumerate(want):
        j, y = min(((j, q + 2j * s["omega"] * i) for j, z in enumerate(v) for q in (z, z.conjugate()) for i in range(-3, 4)), key=lambda t: abs(t[1] - f))
        used.add(j)
        off = 100 * abs(y - f) / step
        worst = max(worst, off)
        frozen = ""
        if y.imag <= ch[11][-1].imag:
            d = 100 * np.abs(old(np.linspace(y.imag - 0.5, y.imag + 0.5, 4001)) + 1j * np.linspace(y.imag - 0.5, y.imag + 0.5, 4001) - y).min() / step
            still = max(still, d)
            frozen = f", off solution 11's curve by {d:.3f}%"
        print(f"pair {m + 1:2d}: forecast {f:.4f}, found {y:.6f}, off by {off:.3f}% of a step{frozen}")
    ok = len(v) == len(want) == len(used) and worst <= float(OPT.get("bar", 1))
    print(f"{'ok' if ok else 'FAIL'}: {len(v)} pairs found, {len(want)} forecast, worst {worst:.3f}% of a step (bar {OPT.get('bar', 1)}%); off solution 11's curve by up to {still:.2f}%")
    return ok


def main():
    ch = read()
    if "hindcast" in OPT:
        return hindcast(ch)
    if "forecast" in OPT:
        sys.exit(int(not stored_forecast(ch, int(OPT["forecast"]))))
    if OPT.get("mutate") == "rate":
        ch[6][2] += 0.1 * np.diff(ch[6]).mean() * 1j
    top = max(ch)
    step = abs(np.diff(ch[top]).mean())
    curve = CubicSpline(np.arange(top - 1), ch[top])
    line = curve(np.linspace(-0.4, top - 1.4, 40001))
    ok = True
    for k, z in ch.items():
        off = max(np.abs(line - q).min() for q in z) / step
        ok &= len(z) == k - 1 and off <= BAR
        print(f"solution {k}: {len(z)} pairs, first {z[0]:.3f}, last {z[-1]:.3f}, at most {100 * off:.1f}% of a step off the curve of solution {top}")
    print("ok" if ok else "FAIL")
    if "mutate" in OPT:
        sys.exit(int(not ok))
    svg = G.Svg(860)
    y0 = G.caption(svg, 16, 26, "Each solution has its own values, and one more dot than the one before",
                   "One row per solution. A dot is one way to grow; farther right grows faster. The dots of a new solution sit a little to the left.") + 14
    rows = sorted(ch)
    xm, ym = G.axes(svg, 78, y0, 700, 250, (1.7, 7.3), (rows[0] - 0.7, top + 0.7), "growth rate", "solution", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}" if v in rows else "")
    for m in range(top - 1):
        at = [(xm(ch[k][m].real), ym(k)) for k in rows if len(ch[k]) > m]
        svg.add(f'<polyline points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in at)}" fill="none" stroke="{G.SERIES[9]}" stroke-width="1"/>')
    for k in rows:
        for q in ch[k]:
            svg.add(f'<circle cx="{xm(q.real):.1f}" cy="{ym(k):.1f}" r="5" fill="{G.SERIES[1 if k == top else 0]}"><title>solution {k}: {q.real:.3f}, {q.imag:.3f}</title></circle>')
    svg.text(xm(ch[top][-1].real) + 12, ym(top) + 4, "new", size=12, fill=G.SERIES[1], weight="bold")
    y1 = G.caption(svg, 16, y0 + 250 + 76, "But all of them sit on nearly the same curve", f"The same {sum(map(len, ch.values()))} dots, with how fast each one swings. The line goes through the dots of solution {top}.") + 14
    xm, ym = G.axes(svg, 78, y1, 700, 330, (1.7, 7.3), (0, 11.5), "growth rate", "swing", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<polyline points="{" ".join(f"{xm(z.real):.1f},{ym(z.imag):.1f}" for z in line[::200])}" fill="none" stroke="{G.SERIES[1]}" stroke-width="2"/>')
    for k in rows:
        for q in ch[k]:
            svg.add(f'<circle cx="{xm(q.real):.1f}" cy="{ym(q.imag):.1f}" r="4" fill="{G.SERIES[1 if k == top else 0]}"><title>solution {k}: {q.real:.3f}, {q.imag:.3f}</title></circle>')
    for i, (c, t) in enumerate(((0, f"solutions {rows[0]} to {top - 1}"), (1, f"solution {top}"))):
        svg.add(f'<circle cx="{100}" cy="{y1 + 24 + 22 * i}" r="5" fill="{G.SERIES[c]}"/>')
        svg.text(112, y1 + 28 + 22 * i, t, size=12)
    h = G.footnote(svg, ["Infinite D; solver/inner_conv/data/mode_field.csv"], None, [], y1 + 330 + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    open(os.path.join(HERE, "chain_family.svg"), "w").write(svg.finish(h))
    sys.exit(int(not ok))


if __name__ == "__main__":
    main()
