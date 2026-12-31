#!/usr/bin/env python3
"""plot_ring_resonance.py [--check] [--mutate=drop]: the two pictures of notes/RING_RESONANCES.md, from the tables beside this file.

ring_resonance_count.svg: for solutions 1, 2 and 3 the number of small oscillations of light per half period against D, in the averaged background (left,
ring_resonance_curve.csv) and as the rotation number of the rings of the full, pulsing background (right, ring_resonance_count.csv), with the true ends marked.
ring_resonance_ends.svg: where each pair ends against the strength s of the pulsing (ring_resonance_ends.csv).
--check compares the two files with the ones this would write; --mutate=drop leaves one point out and must make --check exit 1."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

PAIRS = [("1last", 1, "solution 1, last pair", 0, 3.46268), ("2second", 2, "solution 2, second pair", 1, 3.33829), ("2last", 2, "solution 2, last pair", 0, 3.7412),
         ("3third", 3, "solution 3, third pair", 2, 3.25372), ("3second", 3, "solution 3, second pair", 1, 3.50520), ("3last", 3, "solution 3, last pair", 0, 3.87042)]
COLOR = {n: G.SERIES[i] for i, (n, *_) in enumerate(PAIRS)}
DLO, DHI = 3.2, 3.95
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
DROP = "--mutate=drop" in sys.argv


def read(name):
    with open(os.path.join(HERE, name), newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def poly(svg, pts, color, width=2.0, dash=""):
    if len(pts) > 1:
        d = f' stroke-dasharray="{dash}"' if dash else ""
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d} points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + '"/>')


def dot(svg, x, y, color, title, r=3.0, hollow=False):
    fill = "#ffffff" if hollow else color
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{color}" stroke-width="1.4"><title>{G.esc(title)}</title></circle>')


def count_picture():
    curve = read("ring_resonance_curve.csv"); count = read("ring_resonance_count.csv")
    if DROP:
        count = count[1:]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "A pair of light rings ends where the light makes a whole number of small oscillations",
                  "Left: the ring of the averaged background. Right: rotation number of the rings of the pulsing background (filled: stable ring; hollow: its partner). Vertical lines: where each pair ends.")
    w, h, top = 370, 250, y + 40
    for row, sol in enumerate((1, 2, 3)):
        yy = top + row * (h + 80)
        ymax = {1: 1.0, 2: 2.0, 3: 3.0}[sol]
        for col in (0, 1):
            x0 = 90 + col * (w + 130)
            svg.text(x0, yy - 10, f"solution {sol}, {'averaged background' if col == 0 else 'full background'}", size=12, fill=G.INK, weight="bold")
            ylab = "oscillations n per half period" if col == 0 else "rotation number (turns per half period)"
            X, Y = G.axes(svg, x0, yy, w, h, (DLO, DHI), (0.0, ymax), "dimension D", ylab, xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
            for m in range(int(ymax) + 1):
                svg.line(x0, Y(m), x0 + w, Y(m), G.INK_SOFT, 0.8)
            for name, k, label, m, end in PAIRS:
                if k != sol:
                    continue
                svg.line(X(end), yy, X(end), yy + h, COLOR[name], 1.2)
                left = end < DLO + 0.1                                   # no room on the left of the line
                svg.text(X(end) + (4 if left else -4), yy + 12 + 14 * m, f"{end:.3f}", size=10, fill=COLOR[name], anchor="start" if left else "end")
            if col == 0:
                for fam, dash, lab in (("ham", "", "mean Hamiltonian"), ("inv2", "5 3", "mean of rho^-2")):
                    pts = [(float(r["D"]), float(r["n"])) for r in curve if int(r["solution"]) == sol and r["average"] == fam]
                    poly(svg, [(X(d), Y(n)) for d, n in pts if DLO <= d <= DHI and n <= ymax], G.INK, 1.8, dash)
                svg.text(x0 + w - 6, yy + h - 24, "solid: mean Hamiltonian", size=10, fill=G.INK, anchor="end")
                svg.text(x0 + w - 6, yy + h - 10, "dashed: mean of rho^-2", size=10, fill=G.INK, anchor="end")
            else:
                for name, k, label, m, end in PAIRS:
                    if k != sol:
                        continue
                    for stable in (True, False):
                        pts = sorted((float(r["D"]), float(r["rotation"])) for r in count if r["name"] == name and
                                     (abs(float(r["trace"])) < 2) == stable and (stable or float(r["trace"]) > 2))
                        pts = [(d, n) for d, n in pts if DLO <= d <= DHI and n <= ymax]
                        near = [(d, n) for d, n in pts if d > end - 0.2]
                        poly(svg, [(X(d), Y(n)) for d, n in near], COLOR[name], 1.6)
                        for d, n in pts:
                            dot(svg, X(d), Y(n), COLOR[name], f"{label}, D {d:.6f}: rotation number {n:.5f}", 3.0, hollow=not stable)
        ly = yy + h + 52
        for i, (name, k, label, m, end) in enumerate([p for p in PAIRS if p[1] == sol]):
            svg.line(90 + 190 * i, ly - 4, 110 + 190 * i, ly - 4, COLOR[name], 3)
            svg.text(116 + 190 * i, ly, f"{label.split(', ')[1]}: ends at whole number {m}", size=10, fill=G.INK)
    bottom = top + 3 * (h + 80) - 10
    hh = G.footnote(svg, ["solver/newmath/ring_resonance_curve.csv", "solver/newmath/ring_resonance_count.csv"], None, ["numerical evidence"], bottom, REPO)
    return svg.finish(hh)


def ends_picture():
    rows = [r for r in read("ring_resonance_ends.csv") if r["family"] == "ham"]
    if DROP:
        rows = rows[:1] + rows[2:]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "Where each pair ends as the pulsing of gravity is turned on",
                  "rho_s = average + s (rho - average), with the average of the rays' Hamiltonian at s = 0 and the full background at s = 1.")
    top, h = y + 40, 420
    X, Y = G.axes(svg, 80, top, 360, h, (0.0, 1.0), (3.2, 3.95), "strength s of the pulsing", "D where the pair ends", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.text(80, top - 10, "the ends against s", size=12, fill=G.INK, weight="bold")
    X2, Y2 = G.axes(svg, 560, top, 360, h, (0.001, 1.0, "log"), (1e-7, 1.0, "log"), "strength s of the pulsing (log scale)", "|end(s) - end(0)| in D (log scale)",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.text(560, top - 10, "how far each end has moved", size=12, fill=G.INK, weight="bold")
    for name, k, label, m, end in PAIRS:
        pts = sorted((float(r["s"]), float(r["D_end"])) for r in rows if r["name"] == name)
        d0 = dict(pts)[0.0]
        poly(svg, [(X(s), Y(d)) for s, d in pts], COLOR[name], 2.0, "" if m else "6 3")
        for s, d in pts:
            dot(svg, X(s), Y(d), COLOR[name], f"{label}: s {s:g}, D {d:.6f}", 3.0, hollow=s == 0)
        mv = [(s, abs(d - d0)) for s, d in pts if s > 0 and abs(d - d0) > 1e-7]
        poly(svg, [(X2(s), Y2(v)) for s, v in mv], COLOR[name], 2.0, "" if m else "6 3")
        for s, v in mv:
            dot(svg, X2(s), Y2(v), COLOR[name], f"{label}: s {s:g}, moved {v:.3e}", 3.0)
    for p, v0, lab in ((2 / 3, 0.015, "slope 2/3"), (2.0, 2.5e-7, "slope 2")):
        a, b = 0.001, 0.1
        poly(svg, [(X2(a), Y2(v0)), (X2(b), Y2(v0 * (b / a) ** p))], G.INK_SOFT, 1.0, "2 3")
        svg.text(X2(b) + 4, Y2(v0 * (b / a) ** p) + 4, lab, size=11, fill=G.INK)
    ly = top + h + 62
    for i, (name, k, label, m, end) in enumerate(PAIRS):
        cx, cy = 80 + 290 * (i % 3), ly + 18 * (i // 3)
        svg.line(cx, cy - 4, cx + 22, cy - 4, COLOR[name], 3)
        svg.text(cx + 28, cy, f"{label}: ends at D {end:.3f}", size=11, fill=G.INK)
    svg.text(80, ly + 40, "Hollow points: the averaged background (s = 0). Dashed lines: the last pair of each solution.", size=11, fill=G.INK)
    hh = G.footnote(svg, ["solver/newmath/ring_resonance_ends.csv (family ham)"], None, ["numerical evidence"], ly + 46, REPO)
    return svg.finish(hh)


def main():
    bad = 0
    for name, text in (("ring_resonance_count.svg", count_picture()), ("ring_resonance_ends.svg", ends_picture())):
        out = os.path.join(HERE, name)
        if "--check" in sys.argv:
            with open(out, encoding="utf-8") as f:
                same = f.read() == text
            print(name, "is current" if same else "FAIL: DIFFERS from the tables")
            bad |= not same
        else:
            assert not DROP, "--mutate=drop goes with --check"
            with open(out, "w", encoding="utf-8", newline="\n") as f:
                f.write(text)
            print("wrote", out)
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
