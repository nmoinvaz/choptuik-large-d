#!/usr/bin/env python3
"""plot_out_of_round.py [--check]: solver/newmath/out_of_round.svg.  Left, the growth rate of the l = 2 perturbation
against D from two programs (cone_match_rates.csv).  Right, the rate read from published collapse figures against the
size of the distortion (amplitude_fits.csv) with lambda + c a^2.  With --check the file on disk is compared;
--mutate=c changes c by one per cent first, so the check must fail."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

PUBLISHED_D4 = -0.02                                   # Martin-Garcia and Gundlach, text of gr-qc/9809059
FAMILIES = (("Baumgarte Fig. 12", "Baumgarte 2018, Fig. 12", "circle", 0),
            ("GBH Fig. 14 (psi2)", "Gundlach et al. 2024, Fig. 14", "square", 1),
            ("GBH Fig. 15 (f2)", "Gundlach et al. 2024, Fig. 15", "diamond", 2))


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def main():
    rows = [r for r in read("cone_match_rates.csv") if (r["rank"], r["case"]) == ("2", "base")]
    fits = read("amplitude_fits.csv")
    used = next(r for r in fits if (r["curve"], r["eps2"]) == ("Baumgarte Fig. 12", "0.75"))
    c = float(used["c"]) * (1.01 if "--mutate=c" in sys.argv else 1)
    lam = next(float(r["re"]) for r in rows if float(r["D"]) == 4)
    zero = next(float(r["D"]) for r in read("amplitude_threshold.csv") if float(r["lambda"]) == 0)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "A two-lobed distortion fades slowly at D = 4, and large ones may not fade",
                  "Scalar field collapse, the l = 2 perturbation of the self-similar solution. Above zero it grows.")
    top, height = y + 40, 420

    svg.text(70, top - 16, "Growth rate against dimension, small distortions", size=13, fill=G.INK)
    X, Y = G.axes(svg, 70, top, 340, height, (3.8, 5.05), (-0.4, 0.12), "spacetime dimension D", "growth rate (per unit of log time)",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(70, Y(0), 410, Y(0), G.INK_SOFT, 1.2)
    print("| D | first program | second program |\n|---|---|---|")
    for r in rows:
        D, a, b = float(r["D"]), float(r["first_re"]), float(r["re"])
        G.marker(svg, "circle", X(D), Y(a), G.SERIES[0], f"D {D:g}, first program {a:.6f}")
        svg.add(f'<circle cx="{X(D):.1f}" cy="{Y(b):.1f}" r="9" fill="none" stroke="{G.SERIES[1]}" stroke-width="2">'
                f'<title>D {D:g}, second program {b:.6f}</title></circle>')
        print(f"| {D:g} | {a:.6f} | {b:.6f} |")
    G.marker(svg, "diamond", X(4) + 13, Y(PUBLISHED_D4), G.SERIES[2], f"D 4, published {PUBLISHED_D4}")
    G.callout(svg, X(zero), Y(0), f"zero near D = {zero:.3f}", dx=50, dy=-34)
    for i, (label, col) in enumerate((("first program (time evolution)", G.SERIES[0]), ("published, D = 4", G.SERIES[2]))):
        svg.add(f'<circle cx="86" cy="{top + height - 56 + 18 * i:.1f}" r="5.5" fill="{col}"/>')
        svg.text(98, top + height - 52 + 18 * i, label, size=11, fill=G.INK)
    svg.add(f'<circle cx="86" cy="{top + height - 20:.1f}" r="7" fill="none" stroke="{G.SERIES[1]}" stroke-width="2"/>')
    svg.text(98, top + height - 16, "second program (matching at the light cone)", size=11, fill=G.INK)

    left, width = 520, 450
    svg.text(left, top - 16, "Growth rate against size, D = 4, read from published figures", size=13, fill=G.INK)
    X, Y = G.axes(svg, left, top, width, height, (0, 0.16), (-0.05, 0.22), "size of the distortion (pole minus equator of the field)",
                  "growth rate (per unit of log time)", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(left, Y(0), left + width, Y(0), G.INK_SOFT, 1.2)
    points = [(i / 200 * 0.156, lam + c * (i / 200 * 0.156) ** 2) for i in range(201)]
    svg.add(f'<polyline fill="none" stroke="{G.INK_SOFT}" stroke-width="2" stroke-dasharray="6 4" points="'
            + " ".join(f"{X(a):.1f},{Y(v):.1f}" for a, v in points) + '"/>')
    svg.text(X(0.105), Y(lam + c * 0.105 ** 2) - 14, f"rate = {lam:.4f} + {c:.1f} a²", size=12, fill=G.INK, anchor="end")
    print("\n| curve | eps2 | size | rate | lowest | highest |\n|---|---|---|---|---|---|")
    for name, label, shape, slot in FAMILIES:
        for r in fits:
            if r["curve"] != name:
                continue
            a, v, lo, hi = (float(r[k]) for k in ("level_a", "rate", "rate_min", "rate_max"))
            px = X(a) + 4 * (slot - 1)
            svg.line(px, Y(lo), px, Y(hi), G.SERIES[slot], 2)
            G.marker(svg, shape, px, Y(v), G.SERIES[slot], f"{label}, eps2 {r['eps2']}: size {a:.4f}, rate {v:.4f}")
            print(f"| {label} | {r['eps2']} | {a:.4f} | {v:.4f} | {lo:.4f} | {hi:.4f} |")
    threshold = math.sqrt(-lam / c)
    G.callout(svg, X(threshold), Y(0), f"threshold size about {threshold:.3f}", dx=62, dy=40)
    for i, (name, label, shape, slot) in enumerate(FAMILIES):
        G.marker(svg, shape, left + 18, top + 18 + 20 * i, G.SERIES[slot], label)
        svg.text(left + 30, top + 22 + 20 * i, label, size=11, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/cone_match_rates.csv, amplitude_fits.csv, amplitude_threshold.csv"], None,
                   ["numerical evidence", "right panel: digitized curves; bars are the spread over fit windows, not errors"],
                   top + height + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(h), os.path.join(HERE, "out_of_round.svg")
    if "--check" in sys.argv:
        with open(out) as f:
            same = f.read() == text
        print("out_of_round.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
