"""Draw series_convergence.svg from the CSV files of check_series_convergence.py (#1329).

    python3 proof/plot_series_convergence.py [--check]

Left: the n-th root of the size of the n-th coefficient of the field's series in s, for the data phi_0 = cos(tau), a_0 = 1. A series converges when this stays bounded, and it converges up to
1 over the limit. Right: that distance as read at order 60, the same reading without gravity (series_edge.py), the light cone 1/(2(D - 2)), and the proved one. --check compares with the stored file. Standard library only.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "hp"), HERE]
import data_graphs as G  # noqa: E402
from series_edge import flat  # noqa: E402

SVG = os.path.join(HERE, "series_convergence.svg")


def rows(name):
    return [r for r in csv.DictReader(open(os.path.join(HERE, name), newline=""))]


def dim(label):
    """the dimension D = 2 + 1/e of e = 'p/q'"""
    p, q = label.split("/")
    return 2 + int(q) / int(p)


def path(svg, pts, color):
    svg.add('<path d="M' + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + f'" fill="none" stroke="{color}" stroke-width="2"/>')


def picture():
    svg = G.Svg(860, surface="#ffffff"); top, w, h = 104, 330, 300
    G.caption(svg, 24, 30, "The series that gives a solution near the center of the collapse adds up", "In every dimension above 3, for a smooth echoing field at the center. Proved by hand.")
    coef = [r for r in rows("series_convergence_coeffs.csv") if r["case"] == "cos" and int(r["n"]) > 0]
    svg.text(70, 86, "Growth of the terms, which must stay bounded", size=13, fill=G.INK, weight="bold")
    X, Y = G.axes(svg, 70, top, w, h, (0, 72), (0, 45), "order of the term", "growth per order", xfmt=lambda v: f"{v:g}" if v <= 60 else "", yfmt=lambda v: f"{v:g}")
    for i, e in enumerate(["1/2", "1/4", "1/8", "1/16", "1/32", "1/50"]):
        p = [(int(r["n"]), float(r["l1"]) ** (1 / int(r["n"]))) for r in coef if r["e"] == e]; path(svg, [(X(a), Y(b)) for a, b in p], G.SERIES[i])
        for a, b in p[9::10]: G.marker(svg, "circle", X(a), Y(b), G.SERIES[i], f"D = {dim(e):g}, order {a}: {b:.4g}")
        svg.text(X(60) + 10, Y(p[-1][1]) + 4, f"D {dim(e):g}", size=11, fill=G.SERIES[i], weight="bold")
    svg.text(510, 86, "How far out the series holds", size=13, fill=G.INK, weight="bold")
    X, Y = G.axes(svg, 510, top, w - 10, h, (3, 2e4, "log"), (1e-9, 1, "log"), "dimensions D", "distance out, s/t²", xfmt=lambda v: {10: "10", 100: "100", 1000: "1000", 10000: "10,000"}.get(round(v), ""),
                  yfmt=lambda v: {1e-8: "10⁻⁸", 1e-6: "10⁻⁶", 1e-4: "10⁻⁴", 1e-2: "0.01", 1: "1"}.get(float(f"{v:.0e}"), ""))
    seen = sorted((dim(r["e"]), float(r["R_l1"])) for r in rows("series_convergence_radius.csv") if r["case"] == "cos"); proved = sorted((dim(r["e"]), float(r["R_proved"])) for r in rows("series_convergence_bound.csv"))
    path(svg, [(X(3 * 10 ** (k / 20)), Y(1 / (2 * (3 * 10 ** (k / 20) - 2)))) for k in range(1, 77)], G.SERIES[2])
    grid = [4 * (52 / 4) ** (k / 40) for k in range(41)]; path(svg, [(X(d), Y(flat(1 / (d - 2), 60))) for d in grid], G.SERIES[0]); path(svg, [(X(a), Y(b)) for a, b in proved], G.SERIES[1])
    for p, c, name in ((seen, G.SERIES[0], "read from 60 terms"), (proved, G.SERIES[1], "proved")):
        for a, b in p: G.marker(svg, "circle", X(a), Y(b), c, f"D = {a:g}, {name}: {b:.3g}")
    svg.text(X(66), Y(7e-2), "dots: read from 60 terms", size=11, fill=G.SERIES[0], weight="bold"); svg.text(X(66), Y(2.6e-2), "line: the same, without gravity", size=11, fill=G.SERIES[0], weight="bold")
    svg.text(X(420), Y(2.4e-3), "the light cone", size=12, fill=G.SERIES[2], weight="bold"); svg.text(X(150), Y(1.6e-6), "proved", size=12, fill=G.SERIES[1], weight="bold")
    foot = G.footnote(svg, ["proof/check_series_convergence.py and series_edge.py with their CSV files, python-flint at 256 and 384 bits"], None, [], top + h + 60, "github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(foot)


def main():
    text = picture()
    if "--check" in sys.argv:
        ok = open(SVG, encoding="utf-8", newline="").read() == text; print("pass" if ok else "FAIL: series_convergence.svg is not what the CSV files give"); return int(not ok)
    open(SVG, "w", encoding="utf-8", newline="\n").write(text); print("wrote", SVG); return 0


if __name__ == "__main__":
    sys.exit(main())
