"""Draw third_zero.svg from third_zero_results.csv (issue #1326): Im x1 of the third zero of S1 against omega/omega_inf,
and the crossing against the number of coefficients.  Uses the largest K the table holds and the start x0 19+0.1j.

    python3 third_zero_figure.py
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, legend, marker  # noqa: E402,E501

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
SOLVES_W = 1.186670      # the third solution's D = infinity limit, I1326-win2-s1z/README.md


def num(text):
    return float(text) if text else None


def bar(svg, x, lo, hi, color):
    svg.line(x, lo, x, hi, color, 1.5)
    for y in (lo, hi):
        svg.line(x - 4, y, x + 4, y, color, 1.5)


def main():
    with open(os.path.join(HERE, "third_zero_results.csv")) as f:
        rows = [r for r in csv.DictReader(f) if r["set"] == "primary"]
    K = max(int(m.group(1)) for r in rows if (m := re.match(r"k(\d+)_", r["label"])))
    top = (K + 1) // 2
    plain, da = f"k{K}_x0_19+0.1j", f"k{K}_da_x0_19+0.1j"

    def pick(label, ncoef=None):
        return [r for r in rows if r["label"] == label and (ncoef is None or int(r["ncoef"]) == ncoef)]

    stored = pick("stored_third_23", 23)
    stored += [r for r in pick("stored_third_17") if r["w_node"] not in {s["w_node"] for s in stored}]
    series = [("stored, quadratic", stored, "circle", SERIES[0]),
              (f"new, quadratic, {top}", pick(plain, top), "square", SERIES[1]),
              (f"new, differential, {top}", pick(da, top), "diamond", SERIES[2])]

    svg = Svg(760)
    caption(svg, 16, 22, "Third zero of S1: imaginary part against frequency",
            "Median over approximants at each number of coefficients; bars are half the range. A solution has Im x = 0.")
    x0, y0, w, h = 70, 76, 660, 280
    xm, ym = axes(svg, x0, y0, w, h, (1.05, 1.21), (-1.0, 3.0), "frequency ω/ω∞", "Im x of the zero",
                  xfmt=lambda v: f"{v:.2f}", yfmt=lambda v: f"{v:g}")
    svg.line(x0, ym(0), x0 + w, ym(0), INK_SOFT, 1.5)
    print("series,w,ncoef,im_x1,im_half_range")
    for i, (name, pts, shape, color) in enumerate(series):
        for r in pts:
            wn, im, half = float(r["w_node"]), float(r["im_x1"]), float(r["im_half_range"])
            px = xm(wn) + (i - 1) * 4
            bar(svg, px, ym(min(im + half, 3.0)), ym(max(im - half, -1.0)), color)
            marker(svg, shape, px, ym(im), color, f"{name}: w {wn:.2f}, Im x {im:+.3f} ± {half:.3f}")
            print(f"{name.replace(',', '')},{wn:.2f},{r['ncoef']},{im:.4f},{half:.4f}")
    legend(svg, x0 + w - 8, y0 + 16, [(s[0], s[3]) for s in series])
    cross = num(pick(da, top)[0]["w_cross"])
    if cross:
        callout(svg, xm(cross), ym(0), f"differential: ω/ω∞ = {cross:.4f}", dx=-60, dy=44)

    y1 = y0 + h + 62
    caption(svg, 16, y1, "Where the medians cross Im x = 0",
            "Bars are the crossings with each median shifted by its half-range; no bar where a shift does not cross.")
    y1 += 30
    h2 = 200
    xm, ym = axes(svg, x0, y1, w, h2, (16.5, top + 0.5), (1.175, 1.205), "number of coefficients",
                  "crossing ω/ω∞", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.3f}")
    print("\nestimator,ncoef,w_cross,env_lo,env_hi,dw")
    drawn = []
    svg.line(x0, ym(SOLVES_W), x0 + w, ym(SOLVES_W), INK_SOFT)
    svg.text(x0 + 8, ym(SOLVES_W) - 6, f"the solves' limit {SOLVES_W:.5f}", size=11, fill=INK)
    for i, (name, label, shape, color) in enumerate((("quadratic", plain, "square", SERIES[1]),
                                                     ("differential", da, "diamond", SERIES[2]))):
        for n in range(17, top + 1):
            pts = pick(label, n)
            if not pts:
                continue
            r = pts[0]
            wc, lo, hi, dw = (num(r[k]) for k in ("w_cross", "w_env_lo", "w_env_hi", "dw"))
            print(f"{name},{n},{wc or ''},{lo or ''},{hi or ''},{dw or ''}")
            px = xm(n) + (i - 0.5) * 10
            if wc is None:
                continue
            if (name, color) not in drawn:
                drawn.append((name, color))
            if dw is not None:
                bar(svg, px, ym(min(hi, 1.205)), ym(max(lo, 1.175)), color)
            marker(svg, shape, px, ym(wc), color, f"{name}, {n} coefficients: {wc:.4f}")
    legend(svg, x0 + w - 8, y1 + 16, drawn)
    if "quadratic" not in [n for n, _ in drawn]:
        svg.text(x0 + 8, y1 + 16, "the quadratic approximants' medians do not cross", size=11, fill=INK)

    height = footnote(svg, ["third_zero.py, third_zero_results.csv", f"sigma to order K = {K}"], "Core Ultra 7 265K, Windows 11",
                      [], y1 + h2 + 36, REPO)
    with open(os.path.join(HERE, "third_zero.svg"), "w", encoding="utf-8", newline="\n") as f:
        f.write(svg.finish(height))


if __name__ == "__main__":
    main()
