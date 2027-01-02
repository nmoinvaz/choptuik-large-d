"""plot_nonspherical_second.py [--check]: nonspherical_second.svg, the growth rates of the nonspherical modes found on solution 2 against D,
and against l at D = 4 (nonspherical_second_verdict.csv; notes/NONSPHERICAL_SECOND.md).  Prints the plotted numbers; --check compares the file with the one this would write."""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
import solution_colors  # noqa: E402

OUT = os.path.join(HERE, "nonspherical_second.svg")
RAMP = solution_colors.ramp([2, 3, 4])
HIGH = G.SERIES[9]
KINDS = (("scalar", "circle", "gravity with the field"), ("vector", "square", "gravity alone, vector type"), ("test", "diamond", "a test field"))


SIDE = {"scalar": -1, "vector": 0, "test": 1}


def color(l):
    return RAMP.get(l, HIGH)


def kept_rates(r):
    rates = [float(v) for v in re.findall(r"([+-][\d.]+)[+-][\d.]+i", r["rates_kept"])]
    return rates or ([float(r["leading_kept"])] if r["leading_kept"] else [])


def at_four(svg, rows, top):
    """rate against l at D = 4; the three types are set side by side so their marks do not hide one another"""
    svg.text(22, top, "At four dimensions: each kind of disturbance against l", size=15, fill=G.INK, weight="bold")
    svg.text(22, top + 20, "Marks and colors as above. The lines join the fastest mode of each kind.", size=13, fill=G.INK)
    top += 36
    X, Y = G.axes(svg, 76, top, 880, 340, (1.5, 12.5), (-0.4, 0.7), "l, the number of lobes", "growth rate", xfmt=lambda v: "", yfmt=lambda v: f"{v:g}")
    for l in range(2, 13):
        svg.text(X(l), top + 355, str(l), size=11, anchor="middle")
    svg.line(X(1.5), Y(0), X(12.5), Y(0), G.INK, 1.5)
    for (kind, shape, name), dx in zip(KINDS, (-0.15, 0.0, 0.15)):
        here = sorted((r for r in rows if r["type"] == kind and float(r["D"]) == 4), key=lambda r: int(r["l"]))
        best = [(int(r["l"]), max(kept_rates(r))) for r in here if kept_rates(r)]
        for (a, u), (b, v) in zip(best, best[1:]):
            svg.line(X(a + dx), Y(u), X(b + dx), Y(v), G.INK_SOFT, 0.8)
        for r in here:
            l = int(r["l"])
            for v in kept_rates(r):
                G.marker(svg, shape, X(l + dx), Y(v), color(l), f"{name}, l {l}, D 4: {v:+.4f}")
    return top + 340


def main():
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, "Solution 2 is also unstable to disturbances that are not round, and the more so the lower the dimension",
                  "Growth rate of each nonspherical mode, by its number of lobes l. Above the line at 0 the mode grows. At D = 4 each kind is drawn side by side.")
    x = 22
    for l in (2, 3, 4):
        svg.add(f'<circle cx="{x}" cy="{y + 16}" r="6" fill="{RAMP[l]}"/>')
        svg.text(x + 11, y + 20, f"l = {l}", size=13, fill=G.INK)
        x += 72
    svg.add(f'<circle cx="{x}" cy="{y + 16}" r="6" fill="{HIGH}"/>')
    svg.text(x + 11, y + 20, "l = 5 and up", size=13, fill=G.INK)
    x += 120
    for _, shape, name in KINDS:
        G.marker(svg, shape, x, y + 16, G.INK_SOFT, name)
        svg.text(x + 11, y + 20, name, size=13, fill=G.INK)
        x += 40 + 7 * len(name)
    top = y + 52
    X, Y = G.axes(svg, 76, top, 880, 460, (3.85, 6.0), (-0.4, 0.7), "dimension D", "growth rate per unit of similarity time", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(X(3.85), Y(0), X(6.0), Y(0), G.INK, 1.5)
    svg.add(f'<line x1="{X(4):.1f}" y1="{top}" x2="{X(4):.1f}" y2="{top + 460}" stroke="{G.INK}" stroke-width="1.5" stroke-dasharray="6 4"/>')
    svg.text(X(4) + 8, top + 452, "four dimensions", size=12, fill=G.INK)
    print("type, D, l, rate")
    with open(os.path.join(HERE, "nonspherical_second_verdict.csv")) as f:
        rows = list(csv.DictReader(f))
    for kind, shape, name in KINDS:
        for r in rows:
            if r["type"] != kind:
                continue
            D, l = float(r["D"]), int(r["l"])
            if kind != "scalar" and D > 4.7:            # these runs did not converge
                continue
            for v in kept_rates(r):
                print(kind, r["D"], l, f"{v:+.5f}")
                if -0.4 <= v <= 0.7:
                    x = X(D) + (10 * SIDE[kind] if D == 4 else 0)
                    G.marker(svg, shape, x, Y(v), color(l), f"{name}, l {l}, D {D:g}: {v:+.4f}")
    bottom = at_four(svg, rows, top + 540)
    h = G.footnote(svg, ["solver/newmath/nonspherical_second_verdict.csv, #1335"], None,
                   ["numerical evidence", "only modes that pass the constraint test are drawn; at D = 3.93 three more miss it narrowly"], bottom + 60, "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(h)
    if "--check" in sys.argv:
        with open(OUT) as f:
            same = f.read() == text
        print("nonspherical_second.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(OUT, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
