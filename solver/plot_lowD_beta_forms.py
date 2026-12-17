#!/usr/bin/env python3
"""β toward D = 3 (notes/LOW_D.md section 21): (a) β/√(D − 3) of the stored states against D − 3, with the six
registered forms fitted on D 3.0135–3.1 (reading hi of solver/lowD_beta_forms.py) and the post-hoc S1B, each drawn
down to D 3.001 and labelled there with its value; (b) the rows of D ≥ 3.0135 against the best registered form there,
PW1, by the M of their state.

    python3 solver/plot_lowD_beta_forms.py [-o hp/data/beta_forms_lowD.svg]

Data: hp/data/f1_beta_lowD.csv (the rows) and hp/data/beta_forms_lowD.csv (the forms' coefficients, from
solver/lowD_beta_forms.py fit). Prints each curve's value at D 3.005 and 3.001.
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "hp"))
sys.path.insert(0, HERE)
from data_graphs import INK, INK_SOFT, SERIES, Svg, caption, footnote, marker  # noqa: E402
from data_stamp import data_stamp, keep_old_stamp  # noqa: E402
from lowD_beta_forms import CSV, OUT  # noqa: E402
from plot_lowD_endgame import REPO, frame, polyline, sci, thinned  # noqa: E402

FORM_TEXT = {"S1": "S1 c√e(1 + a√e)", "S2": "S2 c√e(1 + a√e + be)", "LG": "LG c√e(1 + a/ln(1/e))",
             "PW": "PW c·e^p", "PW1": "PW1 c·e^p(1 + a√e)", "LS": "LS c√e(1 + a√e ln(1/e))",
             "S1B": "S1B β₀ + c√e(1 + a√e), post hoc"}
SHAPE = {320: "circle", 384: "square", 512: "diamond"}
MCOL = {320: SERIES[0], 384: SERIES[1], 512: SERIES[2]}


def form_y(r, e):
    """β/√e of a form's row of beta_forms_lowD.csv at e"""
    num = lambda k: float(r[k]) if r[k] else 0.0  # noqa: E731
    c, a, b, p = num("c"), num("a"), num("b"), num("p")
    s, L = math.sqrt(e), math.log(1 / e)
    f = r["form"]
    if f == "S1":
        return c * (1 + a * s)
    if f == "S2":
        return c * (1 + a * s + b * e)
    if f == "LG":
        return c * (1 + a / L)
    if f == "LS":
        return c * (1 + a * s * L)
    if f == "PW":
        return c * e ** (p - 0.5)
    if f == "PW1":
        return c * e ** (p - 0.5) * (1 + a * s)
    return float(r["beta0"]) / s + c * (1 + a * s)


def spread_labels(ys, gap=13.0):
    """screen y of labels for the points ys, moved apart to at least gap px, in the same order"""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    out = list(ys)
    for k in range(1, len(order)):
        i, j = order[k], order[k - 1]
        out[i] = max(out[i], out[j] + gap)
    shift = (sum(out) - sum(ys)) / len(ys)
    return [v - shift for v in out]


def draw(stamp):
    with open(CSV, newline="") as f:
        rows = list(csv.DictReader(f))
    with open(OUT, newline="") as f:
        forms = [r for r in csv.DictReader(f) if r["reading"] == "hi"]
    e = [float(r["D"]) - 3 for r in rows]
    y = [float(r["beta_over_sqrt_e"]) for r in rows]
    M = [int(r["M"]) for r in rows]
    sigma = float(forms[0]["sigma"])
    verdict = forms[0]["verdict"]
    for r in forms:
        print(f"{r['form']:4s} hi: y(3.005) {form_y(r, 0.005):.5f}, y(3.001) {form_y(r, 0.001):.5f}")

    svg = Svg(1000)
    svg.text(16, 24, "Low D: which law β follows toward D = 3", size=14, fill=INK, weight="bold")
    X, W, H = 90, 800, 330
    xr = (0.0005, 0.12)
    xt = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1]
    yt = [0.156, 0.160, 0.164, 0.168, 0.172, 0.176]

    # a. the rows and the forms, fitted on D 3.0135-3.1, drawn to D 3.001
    said = "picks no form in either reading" if verdict == "no pick" else f"gives: {verdict}"
    y0 = caption(svg, 16, 52, "a. β/√(D − 3) of the stored states, and six forms fitted on D 3.0135–3.1",
                 f"The registered rule {said}: below D 3.02 every form misses rows by more than twice the rows' "
                 f"scatter σ = {sci(sigma)}. The forms part below the walk.")
    xm, ym = frame(svg, X, y0, W, H, (*xr, "log"), (0.1545, 0.1775), xt, yt, "D − 3 (log scale)",
                   "β / √(D − 3)", lambda v: f"{v:g}", lambda v: f"{v:.3f}")
    for v, text in ((0.005, "D 3.005"), (0.001, "D 3.001"), (0.0135, "D 3.0135")):
        svg.add(f'<line x1="{xm(v):.1f}" y1="{y0}" x2="{xm(v):.1f}" y2="{y0 + H}" stroke="{INK_SOFT}" '
                f'stroke-width="1" stroke-dasharray="3 3"/>')
        svg.text(xm(v) + 4, y0 + H - 8, text, size=10, anchor="start")
    grid = [math.exp(math.log(0.001) + k * (math.log(0.1) - math.log(0.001)) / 120) for k in range(121)]
    colors = {f: SERIES[i] for i, f in enumerate(["S1", "S2", "LG", "PW", "PW1", "LS", "S1B"])}
    ends = []
    for r in forms:
        pts = [(xm(v), ym(form_y(r, v))) for v in grid]
        polyline(svg, pts, colors[r["form"]], 1.6, dash="6 4" if r["form"] == "S1B" else None)
        ends.append((r["form"], pts[0][1], form_y(r, 0.001)))
    keep = thinned([(xm(v), ym(b)) for v, b in zip(e, y)])
    for i in keep:
        if e[i] <= xr[1]:
            marker(svg, SHAPE.get(M[i], "triangle"), xm(e[i]), ym(y[i]), INK_SOFT,
                   f"D {3 + e[i]:.9g}, M {M[i]}: beta/sqrt(D - 3) {y[i]:.6f}")
    labs = spread_labels([v for _, v, _ in ends])
    for (f, yy, val), ly in zip(ends, labs):
        svg.line(xm(0.001) - 3, yy, xm(0.001) - 10, ly - 4, colors[f], 1)
        svg.text(xm(0.001) - 12, ly, f"{f} {val:.4f}", size=11, fill=INK, anchor="end", tabular=True)
    # the forms written out, in the empty top right of the plot, in the order of their labels
    kx, ky = X + W - 235, y0 + 16
    for f, _, _ in sorted(ends, key=lambda t: -t[2]):
        polyline(svg, [(kx, ky - 4), (kx + 22, ky - 4)], colors[f], 1.6, dash="6 4" if f == "S1B" else None)
        svg.text(kx + 28, ky, FORM_TEXT[f], size=10, fill=INK)
        ky += 14
    mx = X + 300
    for m, lab in ((320, "M 320"), (384, "M 384"), (512, "M 512")):
        marker(svg, SHAPE[m], mx, y0 - 12, INK_SOFT, f"states at {lab}")
        svg.text(mx + 10, y0 - 8, lab, size=11, fill=INK)
        mx += 70
    svg.text(X + 300 + 3 * 70 + 6, y0 - 8, "stored states (marked at least a marker apart)", size=11, fill=INK_SOFT)

    # b. the rows of D >= 3.0135 against PW1
    pw1 = next(r for r in forms if r["form"] == "PW1")
    res = {round(3 + v, 9): (b - form_y(pw1, v)) / sigma for v, b in zip(e, y)}
    up = [res[D] for D in res if 3.024 - 1e-9 <= D <= 3.1 + 1e-9]
    lo384 = [res[D] for D in (3.0155, 3.016, 3.017)]
    hi320 = [res[D] for D in (3.018, 3.019, 3.02)]
    walk = [(b - form_y(pw1, v)) * 1e4 for v, b in zip(e, y) if v < 0.0135 - 1e-12]
    print(f"PW1 residuals in sigma: D 3.024-3.1 {min(up):.2f} to {max(up):.2f}; M 384 at 3.0155-3.017 "
          f"{min(lo384):.2f} to {max(lo384):.2f}; M 320 at 3.018-3.02 {min(hi320):.2f} to {max(hi320):.2f}; "
          f"walk rows {min(walk):.2f} to {max(walk):.2f} x 1e-4")
    hb = 200
    y1 = caption(svg, 16, y0 + H + 62,
                 "b. The rows of D ≥ 3.0135 against the best registered form, PW1, fitted there",
                 f"Its residuals stay within {max(abs(min(up)), max(up)):.1f}σ on D 3.024–3.1, then follow M: rows "
                 f"of M 384 at D 3.0155–3.017 lie {-max(lo384):.1f} to {-min(lo384):.1f}σ below it, rows of M 320 "
                 f"at "
                 f"D 3.018–3.02 {min(hi320):.1f} to {max(hi320):.1f}σ above.")
    xm2, ym2 = frame(svg, X, y1, W, hb, (*xr, "log"), (-1.5, 1.5), xt, [-1.5, -1, -0.5, 0, 0.5, 1, 1.5],
                     "D − 3 (log scale)", "row − PW1 (10⁻⁴)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    svg.add(f'<rect x="{X}" y="{ym2(2 * sigma * 1e4):.1f}" width="{W}" '
            f'height="{ym2(-2 * sigma * 1e4) - ym2(2 * sigma * 1e4):.1f}" fill="{INK_SOFT}" opacity="0.12"/>')
    svg.text(xm2(0.0012), ym2(2 * sigma * 1e4) - 5, "±2σ, the rule's bar on the fit", size=10)
    for i in range(len(e)):
        if 0.0135 - 1e-12 <= e[i] <= 0.1 + 1e-12:
            res = (y[i] - form_y(pw1, e[i])) * 1e4
            r4 = (y[i] - form_y(pw1, e[i])) * 1e4
            marker(svg, SHAPE[M[i]], xm2(e[i]), ym2(r4), MCOL[M[i]],
                   f"D {3 + e[i]:.9g}, M {M[i]}: row - PW1 {r4:.3f}e-4")
    lx = xm2(0.0135) - 8
    for k, m in enumerate((320, 384, 512)):
        marker(svg, SHAPE[m], xm2(0.0012) + 5, ym2(1.25 - 0.28 * k) - 4, MCOL[m], f"M {m}")
        svg.text(xm2(0.0012) + 16, ym2(1.25 - 0.28 * k), f"rows of M {m}", size=11, fill=INK)
    svg.text(lx, ym2(-0.7), "the rows below D 3.0135 (not drawn)", size=10, anchor="end")
    svg.text(lx, ym2(-0.7) + 13, f"lie {-max(walk):.1f} to {-min(walk):.1f} ×10⁻⁴ below PW1", size=10,
             anchor="end")
    sources = [f"hp/data/f1_beta_lowD.csv (k 21–63) and beta_forms_lowD.csv at choptuik-large-d {stamp} "
               f"(solver/lowD_beta_forms.py; criteria in raw I1273-mac-beta at 844d3afc)"]
    height = footnote(svg, sources, "fits on an Apple M5 Mac", [], y1 + hb + 50, REPO)
    return svg.finish(height)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", default=os.path.join(ROOT, "hp", "data", "beta_forms_lowD.svg"))
    out = ap.parse_args().o
    stamp = data_stamp(CSV, OUT)
    svg = keep_old_stamp(out, draw(stamp), stamp)
    with open(out, "w") as f:
        f.write(svg)
    print("wrote", out)


if __name__ == "__main__":
    main()
