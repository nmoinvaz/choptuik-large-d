#!/usr/bin/env python3
"""plot_ring_waves_pulse.py [--check] [--mutate=shift]: solver/newmath/ring_waves_pulse.svg, when in the half echo a weak wave gains and when it loses (notes/RING_WAVES_CAUSE.md, section 10).

D 3.5, l = 4, energy weight x^0 (thick lines) and the weights 1 and x^-n (thin lines).  Top: the gain (feed: the volume terms of the energy) and the loss (the flux through x = 1 and the transport) per unit tau
over the energy at each moment of the half echo; the closed spell (no minimum of V in 0.01 < x < 1 at the frozen moment) is shaded, and the same spell moved by the travel time of light from x = 0.1 to 1 is
outlined.  Bottom: the sign of d ln E / d tau at each moment for the three weights, and the moments where all three agree (real gain, real loss) or not (disputed).  Inputs: ring_waves_pulse_series.csv,
ring_waves_pulse_spells.csv.  --check compares the drawing with the committed file and exits 1 if they differ; --mutate=shift moves the shaded spell by 0.1 of the half echo and must make --check fail.
Float64 only."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), None)
assert MUT in (None, "shift"), MUT
_argv = sys.argv
sys.argv = [sys.argv[0]]
import ring_waves_pulse as rp  # noqa: E402
sys.argv = _argv

D, L = "3.5", 4
NAMES = (("0", "x^0 (c x^p, p = 0)"), ("one", "weight 1"), ("xn", "weight x^-n"))


def spell():
    with open(os.path.join(HERE, "ring_waves_pulse_spells.csv")) as h:
        r = [r for r in csv.DictReader(h) if r["D"] == D and r["kind"] == "nowell" and not r["mutate"]][0]
    return float(r["start"]), float(r["end"]), float(r["ray_mean"])


def main():
    ser = rp.load_series(os.path.join(HERE, "ring_waves_pulse_series.csv"))[(D, L)]
    T = ser["T"]
    a, b, ray = spell()
    shift = 0.1 if MUT == "shift" else 0.0
    gain, loss, rate, t = {}, {}, {}, None
    for name, _ in NAMES:
        w = ser["w"][name]
        feed, work, rt = rp.rate_terms(w)
        gain[name], loss[name], rate[name], t = feed, -work, rt, w["tau"][:-1] / T
    sg = {k: [1 if v > 0 else -1 for v in rate[k]] for k in rate}
    real = [sg["0"][j] if sg["0"][j] == sg["one"][j] == sg["xn"][j] else 0 for j in range(len(t))]
    n = len(t)
    print("| quantity | value |\n|---|---|")
    print(f"| D, l | {D}, {L} |\n| closed spell (fraction of T) | {a:.4f} to {b:.4f} |\n| light travel time x 0.1 to 1 (fraction of T) | {ray:.4f} |")
    print(f"| real gain / real loss / disputed (moments) | {real.count(1)} / {real.count(-1)} / {real.count(0)} of {n} |")
    c0, c1, c2 = G.SERIES[0], G.SERIES[1], G.SERIES[2]
    svg = G.Svg(900, surface="#ffffff")
    y = G.caption(svg, 16, 26, f"When in the half echo a wave on solution 1 gains and when it loses, D {D}, l = {L}",
                  "Per unit tau over the energy at each moment. Shaded: no minimum of V at that moment. Outlined: the same spell moved by the travel time of light from x = 0.1 to 1.")
    svg.text(16, y - 14, "Thick lines: weight x^0. Thin dashed: weight 1. Thin dotted: weight x^-n.", size=10)
    left, w, ta, ha = 80, 740, y + 34, 270
    hi = max(max(gain[k].max(), loss[k].max()) for k in gain) * 1.08
    lo = min(min(gain[k].min(), loss[k].min()) for k in gain)
    lo = min(lo, 0.0) * 1.08
    X, Y = G.axes(svg, left, ta, w, ha, (0, 1), (lo, hi), "moment in the half echo (fraction of T)", "per unit tau (energy terms over the energy)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")

    def band(p, q, col, opacity, outline=False):
        for s0, e0 in (((p, q),) if q <= 1 else ((p, 1.0), (0.0, q - 1.0))):
            style = f'fill="none" stroke="{col}" stroke-width="1.5" stroke-dasharray="5 4"' if outline else f'fill="{col}" fill-opacity="{opacity}"'
            svg.add(f'<rect x="{X(s0):.1f}" y="{ta}" width="{X(e0) - X(s0):.1f}" height="{ha}" {style}/>')
    band(a + shift, b + shift, G.INK_SOFT, 0.14)
    band(a + ray, b + ray, G.INK, 0, True)
    for name, label in NAMES:
        thick = name == "0"
        for series, col, what in ((gain, c0, "gain"), (loss, c1, "loss")):
            pts = " ".join(f"{X(u):.1f},{Y(v):.1f}" for u, v in zip(list(t) + [1.0], list(series[name]) + [series[name][0]]))
            dash = "" if thick else ' stroke-dasharray="6 3"' if name == "one" else ' stroke-dasharray="2 3"'
            svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="{2.4 if thick else 1.2}"{dash} points="{pts}"><title>{what}, {label}</title></polyline>')
    svg.line(X(0), Y(0), X(1), Y(0), G.INK, 1.2)
    G.legend(svg, left + w - 6, ta - 8, [("gain (feed)", c0), ("loss (flux and transport)", c1)])
    tb = ta + ha + 56
    rows = [(label, sg[name], None) for name, label in NAMES] + [("real (all three agree)", real, True)]
    G.axes(svg, left, tb, w, 30 * len(rows) + 24, (0, 1), (0, 1), "moment in the half echo (fraction of T)", "sign of d ln E / d tau", xfmt=lambda v: f"{v:g}", yfmt=lambda v: "")
    colour = {1: c0, -1: c1, 0: G.GRID}
    word = {1: "gain", -1: "loss", 0: "disputed"}
    for k, (label, signs, _) in enumerate(rows):
        yy = tb + 22 + 30 * k
        svg.text(left + 4, yy - 3, label, size=11, fill=G.INK)
        for j in range(n):
            G.segment(svg, X(t[j]), X(t[j + 1] if j + 1 < n else 1.0), yy, 18, colour[signs[j]], f"{label}, moment {t[j]:.3f} T: {word[signs[j]]}")
    G.legend(svg, left + w - 6, tb - 8, [("gain", c0), ("loss", c1), ("disputed", G.GRID)])
    h = G.footnote(svg, ["plot_ring_waves_pulse.py", "ring_waves_pulse_{series,spells}.csv"], None, ["numerical evidence"], tb + 30 * len(rows) + 84, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "ring_waves_pulse.svg")
    if "--check" in sys.argv:
        with open(out) as fh:
            same = fh.read() == text
        print("ring_waves_pulse.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    if MUT:
        print("a mutated drawing is not written: use --check")
        return 1
    with open(out, "w") as fh:
        fh.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
