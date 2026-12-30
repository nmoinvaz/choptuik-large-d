#!/usr/bin/env python3
"""Z of the Fourier x Chebyshev Newton-Kantorovich test against the block size, one line per D (rt_nk_test.py nk).

    python3 solver/rt/plot_rt_nk_z.py [--check]

Reads solver/rt/data/rt_nk_blocks.csv (the rows of `rt_nk_test.py nk ... --csv solver/rt/data/rt_nk_blocks.csv` on the
24x81 grids of D 4 and D 3.5 with kappa 0.2, 0.2) and draws solver/rt/data/rt_nk_z.svg: on the left Z against the degree
Nb of the block at K = 6, on the right Z against the Fourier index K of the block at Nb = 60. Z is the weighted l1
operator norm of I - X DF on the whole grid space (numerical evidence, float64, not a proof). With --check the file on
disk is compared with the drawing and the exit code says whether it is current. Standard library only; the primitives are
hp/data_graphs.py. Prints the plotted numbers.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402

DATA = os.path.join(HERE, "data")
SRC = os.path.join(DATA, "rt_nk_blocks.csv")
OUT = os.path.join(DATA, "rt_nk_z.svg")
REPO = "https://github.com/nmoinvaz/choptuik-large-d"
GRID = (24, 81)
KAPPA = 0.2


def rows():
    out = []
    for r in csv.DictReader(open(SRC)):
        if (int(r["Nt"]), int(r["N"])) == GRID and abs(float(r["kappa1"]) - KAPPA) < 1e-12 and abs(float(r["kappa2"]) - KAPPA) < 1e-12:
            out.append((float(r["D"]), int(r["K"]), int(r["Nb"]), float(r["Z"])))
    return out


def main():
    data = rows()
    if not data:
        print("no rows of the 24x81 grid in", SRC)
        return 1
    Ds = sorted({d for d, *_ in data}, reverse=True)
    col = {D: G.SERIES[i] for i, D in enumerate(Ds)}
    W, y, h = 940, 96, 330
    svg = G.Svg(W)
    svg.text(16, 24, "Z of the Newton-Kantorovich test against the size of the block", size=14, fill=G.INK, weight="bold")
    svg.text(16, 42, "Z is the weighted l1 norm of I - X DF on the whole 24x81 grid space; the test needs Z < 1.", size=11)
    print("| panel | D | block | Z |\n|---|---|---|---|")
    panels = [(70, "degree Nb of the block (K = 6)", lambda r: r[1] == 6, lambda r: r[2], (0, 80)),
              (540, "Fourier index K of the block (Nb = 60)", lambda r: r[2] == 60, lambda r: r[1], (0, 12))]
    zs = [r[3] for r in data]
    ylim = (0.5, 10 ** (int(math.log10(max(zs))) + 1))
    for x, xlabel, sel, xv, xr in panels:
        xm, ym = G.axes(svg, x, y, 330, h, xr, (*ylim, "log"), xlabel, "Z (lower is better)",
                        xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.line(x, ym(1.0), x + 330, ym(1.0), G.INK, 1.5)
        svg.text(x + 326, ym(1.0) - 5, "Z = 1", size=11, fill=G.INK, anchor="end", weight="bold")
        for D in Ds:
            pts = sorted((xv(r), r[3]) for r in data if r[0] == D and sel(r))
            if not pts:
                continue
            svg.add('<polyline fill="none" stroke="' + col[D] + '" stroke-width="2" points="'
                    + " ".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts) + '"/>')
            for a, b in pts:
                G.marker(svg, "circle", xm(a), ym(b), col[D], f"D {D:g}, {xlabel.split(' (')[0]} {a}: Z {b:.3g}")
                print(f"| {xlabel} | {D:g} | {a} | {b:.3g} |")
    G.legend(svg, 910, 70, [(f"D {D:g}", col[D]) for D in Ds])
    G.better_hint(svg, 70, y, 330, h, "inside", reverse=True)
    hgt = G.footnote(svg, ["solver/rt/data/rt_nk_blocks.csv (solver/rt/rt_nk_test.py nk, float64)"], None,
                     ["numerical evidence in float64, not a proof; the space is the 24x81 grid's coefficients"],
                     y + h + 52, REPO)
    text = svg.finish(hgt)
    if "--check" in sys.argv:
        same = os.path.exists(OUT) and open(OUT).read() == text
        print("rt_nk_z.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(OUT, "w") as f:
        f.write(text)
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
