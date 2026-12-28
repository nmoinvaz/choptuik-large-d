#!/usr/bin/env python3
"""
What a winding solution is (#1333): the scalar field at the center, in D = 4, of the echoing solution, of the first
echo-free solution, and a sketch of a solution that does both. No winding solution is known here.

    python3 solver/newmath/plot_winding.py data    winding_center.csv from the stored state of solution 1 (numpy)
    python3 solver/newmath/plot_winding.py         winding.svg from winding_center.csv and no_echo_colloc.csv

Solution 1: at the center phi_tau = 2 c p_1 for the unknowns c, p_1 of solver/dss.py (Ric = dphi dphi, a = 1), and the
proper time left is T = int_tau^inf c exp(-s) ds. Echo-free: phi = r ln(1/T), r the first smooth one at D = 4. Sketch: the field of
solution 1 plus a climb at half the echo-free rate.
"""

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{HERE}/../../hp")
import data_graphs as G

STATE = f"{HERE}/../../hp/data/lowD_states/lowDn_D4.0000_M80.npz"
TABLE, OUT = f"{HERE}/winding_center.csv", f"{HERE}/winding.svg"
POINTS = 240


def data():
    import numpy as np

    z = np.load(STATE)["zh"]
    M, Delta = 80, float(z[-1])
    p, c = z[:M], z[M : 2 * M]
    w, k = 2 * np.pi / Delta, np.arange(M + 1)
    slope = np.fft.rfft(np.concatenate([2 * p * c, -2 * p * c])) / (2 * M)
    lapse = np.fft.rfft(np.concatenate([c, c])) / (2 * M)
    assert abs(slope[0]) < 1e-12, "the field of an echoing solution must not climb"

    def series(f, t):
        return f[0].real + 2 * sum((f[j] * np.exp(1j * j * w * t)).real for j in range(1, M))

    field = np.concatenate([[0], slope[1:] / (1j * k[1:] * w)])
    t = np.linspace(0, Delta, 40 * POINTS + 1)
    s, phi = t - np.log(series(lapse / (1 - 1j * k * w), t)), series(field, t)
    s -= s[0]
    at = np.arange(POINTS) / POINTS
    with open(TABLE, "w", newline="") as f:
        o = csv.writer(f, lineterminator="\n")
        o.writerow(["D", "Delta", "echoes", "phi"])
        o.writerows([4, f"{Delta:.12f}", f"{a:.6f}", f"{v:.8f}"] for a, v in zip(at, np.interp(at * Delta, s, phi)))
    print(f"Delta {Delta:.9f}, phi from {phi.min():.5f} to {phi.max():.5f}; divided by sqrt(8 pi): {phi.max() / math.sqrt(8 * math.pi):.4f}")


def draw():
    R = list(csv.DictReader(open(TABLE)))
    Delta, wave = float(R[0]["Delta"]), [float(r["phi"]) for r in R]
    r1 = next(float(r["r"]) for r in csv.DictReader(open(f"{HERE}/no_echo_colloc.csv")) if r["D"] == "4" and r["j"] == "1")
    n, climb = 3, r1 * Delta
    x = [i / POINTS for i in range(n * POINTS + 1)]
    f = [wave[i % POINTS] for i in range(len(x))]
    svg = G.Svg(860)
    y = G.caption(
        svg,
        16,
        30,
        "What a winding solution would look like",
        "The scalar field at the center of the collapse, in D = 4. Time runs to the right, toward the collapse.",
    )
    y += 16
    panels = [
        ("Echoing", "repeats, and never climbs", f, G.SERIES[0], None),
        ("Echo-free", "climbs, and never repeats", [climb * a for a in x], G.SERIES[1], None),
        ("Winding (a sketch, none found)", "repeats and climbs", [climb / 2 * a + v for a, v in zip(x, f)], G.INK_SOFT, climb / 2),
    ]
    W, H, gap = 216, 280, 64
    for i, (name, what, v, color, rate) in enumerate(panels):
        x0 = 62 + i * (W + gap)
        svg.text(x0, y, name, size=15, fill=G.INK, weight="bold")
        svg.text(x0, y + 18, what, size=13)
        xm, ym = G.axes(
            svg, x0, y + 32, W, H, (0, n), (-4, 12), "echoes" if i != 1 else "same time span", "scalar field φ",
            xfmt=lambda a: f"{a:g}", yfmt=lambda a: f"{a:g}",
        )
        if rate:
            svg.add(
                f'<line x1="{xm(0):.1f}" y1="{ym(0):.1f}" x2="{xm(n):.1f}" y2="{ym(rate * n):.1f}" '
                f'stroke="{G.SERIES[1]}" stroke-width="1.5" stroke-dasharray="2 4"/>'
            )
        dash = ' stroke-dasharray="7 4"' if rate else ""
        svg.add(
            '<polyline points="' + " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in zip(x, v))
            + f'" fill="none" stroke="{color}" stroke-width="2.5" stroke-linejoin="round"{dash}/>'
        )
    h = G.footnote(
        svg,
        [
            f"solver/newmath/winding_center.csv: solution 1, echo period {Delta:.4f}; no_echo_colloc.csv: the first echo-free solution, slope {r1:.4f}",
        ],
        None,
        ["The winding curve is the field of solution 1 plus half the echo-free climb: a sketch, not a solution"],
        y + 32 + H + 48,
        "https://github.com/nmoinvaz/choptuik-large-d",
    )
    open(OUT, "w").write(svg.finish(h))
    print(f"solution 1: phi within +-{max(wave):.4f}, climb per echo 0\necho-free: climb {climb:.4f} in one echo of solution 1")


if __name__ == "__main__":
    data() if sys.argv[1:] == ["data"] else draw()
