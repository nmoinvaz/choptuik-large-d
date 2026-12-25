#!/usr/bin/env python3
"""Three graphs of the certified solutions: the echo, the period by dimension, and the test number (#361, proof/A_all.md 5 and 6).

    python3 plot_spacetime.py field CENTER.json     data/echo_field.csv, from a center saved by nk_point.py --save (needs numpy)
    python3 plot_spacetime.py [--out=data]          data/echo_field.svg, data/period_by_dimension.svg, data/certificate_test.svg

The scalar field is sqrt(n) phi = F(theta) + (1/4) int_0^u Z du with w F' = Y(0, theta)/2 (proof/A_all_spacetime.md 1), at r = x |t|, u = x^2/n. The light cone is at x near 1.
"""
import csv
import glob
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, HP = os.path.join(HERE, "data"), os.path.join(HERE, "..", "..", "hp")
sys.path.insert(0, HP)
from data_graphs import INK, INK_SOFT, SERIES, Svg, axes, callout, caption, footnote, host_specs, legend, marker, segment  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
RADII = (0, 3, 6)


def field(name):
    """sqrt(n) phi over two echoes at the radii of RADII"""
    import numpy as np
    o = json.load(open(name)); n = float(o["D"]) - 2; w = float(o["omega"]); J = max(v[0] for v in o["Y"]); L = max(abs(v[1]) for v in o["Eh"])
    def grid(rows):
        g = np.zeros((J + 1, 2 * L + 1), complex)
        for j, m, a, b in ((v[0], v[1], float(v[2]), float(v[3])) for v in rows):
            if j <= J: g[j, m + L] = a + 1j * b
        return g
    def mul(a, b): s = (2 * J + 2, 4 * L + 2); return np.fft.ifft2(np.fft.fft2(a, s) * np.fft.fft2(b, s))[:J + 1, L:3 * L + 1]
    Y = grid(o["Y"]); E = grid(o["Eh"]) + mul(Y, Y) / 2; j = np.arange(J + 1.0)[:, None]; mu = np.arange(-L, L + 1)[None]; c = np.zeros_like(Y); c[0, L] = 1; I = np.zeros_like(E); I[1:] = E[:-1] / 2 / j[1:]
    for k in range(1, J + 1): c[k] = sum(i * np.convolve(I[i], c[k - i])[L:3 * L + 1] for i in range(1, k + 1)) / k
    W = mul(c, Y); Z = np.zeros_like(Y); Z[:-1] = W[1:] * (2 * j[1:]) / (2 * j[1:] + 1j * mu * w); f0 = np.where(mu == 0, 0, Y[:1] / (2j * w * np.where(mu == 0, 1, mu)))[0]
    t = np.linspace(0, 2, 241); th = np.exp(2j * np.pi * np.outer(t, mu[0])); out = [t]
    for x in RADII: u = x * x / n; assert u <= 41 / 1024; out.append((th @ (f0 + (Z * u ** (j + 1) / (4 * (j + 1))).sum(0))).real)
    with open(os.path.join(DATA, "echo_field.csv"), "w", newline="") as f:
        q = csv.writer(f, lineterminator="\n"); q.writerow(["D", "echoes", *[f"r_{x}" for x in RADII]]); q.writerows([o["D"], f"{r[0]:.6f}", *[f"{v:.6f}" for v in r[1:]]] for r in zip(*out))
    print("values after one echo against the start, largest difference:", max(float(abs(v[:121] - v[120:]).max()) for v in out[1:]))


def path(svg, xm, ym, pts, color, width=2, dash=""): svg.add(f'<path d="M{" L".join(f"{xm(a):.1f},{ym(b):.1f}" for a, b in pts)}" fill="none" stroke="{color}" stroke-width="{width}"{dash and f" stroke-dasharray={chr(34)}{dash}{chr(34)}"}/>')


def read(name): return list(csv.DictReader(open(name, newline="")))


def save(svg, y, sources, out, name): h = footnote(svg, sources, host_specs(), [], y, REPO); open(os.path.join(out, name), "w").write(svg.finish(h))


def echo(out):
    rows = read(os.path.join(DATA, "echo_field.csv")); svg = Svg(900); names = ["at the center", "at 3 light-cone radii", "at 6 light-cone radii"]
    y = caption(svg, 16, 26, "The echo", f"The scalar field at D = {rows[0]['D']}. Each echo is the same wave, on a scale smaller by the factor e^−Δ. The solution is smooth from the center to beyond the light cone.")
    legend(svg, 860, y + 4, [(v, SERIES[i]) for i, v in enumerate(names)]); y += 26; top = max(abs(float(r[f"r_{x}"])) for r in rows for x in RADII) * 1.08
    xm, ym = axes(svg, 78, y, 780, 270, (0, 2), (-top, top), "echoes, −ln(time left)/Δ", "scalar field, √n·φ", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for i, x in enumerate(RADII): path(svg, xm, ym, [(float(r["echoes"]), float(r[f"r_{x}"])) for r in rows], SERIES[i])
    save(svg, y + 270 + 50, ["data/echo_field.csv (nk_point.py's center)"], out, "echo_field.svg"); print("largest field:", {x: max(float(r[f"r_{x}"]) for r in rows) for x in RADII})


def certified():
    """the smallest D from which the boxes of data/nk_box*.json cover every D up to infinity, joined without a gap"""
    at = 0.0
    for a, b in sorted(tuple(float(Fraction(v)) for v in o["box"]) for o in map(json.load, map(open, glob.glob(os.path.join(DATA, "nk_box[0-9].json")))) if o["closes"]):
        if a <= at < b: at = b
    return 2 + 1 / at


def best(runs):
    """one run per D, the one with the smallest radius"""
    keep = {}
    for r in runs:
        if r["D"] not in keep or float(r["radius"]) < float(keep[r["D"]]["radius"]): keep[r["D"]] = r
    return list(keep.values())


def period(out):
    pts = sorted((float(r["D"]), float(r["Delta"])) for r in read(os.path.join(HP, "data", "delta_all.csv")) if float(r["D"]) >= 4); runs = best(r for r in read(os.path.join(DATA, "nk_runs.csv")) if r["closes"] == "yes"); low = certified(); lim = next(float(r["Delta"]) for r in runs if r["D"] == "inf"); svg = Svg(900)
    y = caption(svg, 16, 26, "The echo period by dimension", f"The thick line: every D from {low:.0f} up is covered by one proof. The squares: single dimensions with their own proof. Errors are far below a pixel.")
    legend(svg, 860, y + 4, [("numerical solver", SERIES[0]), ("proved by computer", SERIES[1]), ("limit D = ∞", SERIES[-1])]); y += 26; xm, ym = axes(svg, 78, y, 780, 300, (3, 130000, "log"), (1.5, 3.5), "dimension of spacetime D", "echo period Δ", xfmt=lambda v: f"{v:,.0f}", yfmt=lambda v: f"{v:.1f}")
    path(svg, xm, ym, [(3, lim), (130000, lim)], SERIES[-1], 1.5, "5 4"); i = next(i for i, p in enumerate(pts) if p[0] >= low); (d0, v0), (d1, v1) = pts[i - 1], pts[i]; path(svg, xm, ym, [(low, v0 + (v1 - v0) * (1 / low - 1 / d0) / (1 / d1 - 1 / d0)), *pts[i:], (130000, lim)], SERIES[1], 8); path(svg, xm, ym, pts, SERIES[0]); print("| D | Delta | +- | full solver |\n|---|---|---|---|")
    for r in runs:
        if r["D"] == "inf": continue
        d = float(r["D"]); marker(svg, "square", xm(d), ym(float(r["Delta"])), SERIES[1], f"D {r['D']}: {r['Delta']} ± {r['Delta_err']}"); print(f"| {r['D']} | {r['Delta']} | {r['Delta_err']} | {min(pts, key=lambda p: abs(p[0] - d))} |")
    callout(svg, xm(4), ym(pts[0][1]), "D = 4: Choptuik 1993, proved by Reiterer and Trubowitz", 40, 16); save(svg, y + 300 + 50, ["hp/data/delta_all.csv (full solver)", "data/nk_runs.csv, data/nk_box*.json"], out, "period_by_dimension.svg")


def test(out):
    runs = best(read(os.path.join(DATA, "nk_runs.csv")))[::-1]; svg = Svg(900); kinds = [("near", "first terms"), ("high_powers", "high powers"), ("high_harmonics", "high harmonics")]
    y = caption(svg, 16, 26, "The test, by dimension", "How far one step of the method can stretch an error, bounded over all infinitely many terms. Below 1 on all three parts, an exact solution must exist.")
    legend(svg, 860, y + 4, [(v, SERIES[i]) for i, (_, v) in enumerate(kinds)]); y += 26; x0, w, h = 78, 780, 260; xm, ym = axes(svg, x0, y, w, h, (0, len(runs)), (0, 1.25), "dimension of spacetime D", "bound (below 1 passes)", xfmt=lambda v: "", yfmt=lambda v: f"{v:.2f}"); step = w / len(runs); print("| D | " + " | ".join(v for _, v in kinds) + " | passes |\n|---|---|---|---|---|")
    for i, r in enumerate(runs):
        for k, (key, label) in enumerate(kinds): v = float(r[key]); segment(svg, x0 + (i + 0.12 + 0.26 * k) * step, x0 + (i + 0.35 + 0.26 * k) * step, ym(v), ym(0) - ym(v), SERIES[k], f"D {r['D']}, {label}: {v:.4f}")
        name = "∞" if r["D"] == "inf" else f"{int(r['D']):,}"; svg.text(x0 + (i + 0.5) * step, y + h + 15, name + ("" if r["closes"] == "yes" else " (fails)"), size=11, fill=INK, anchor="middle", tabular=True); print(f"| {name} | " + " | ".join(r[k] for k, _ in kinds) + f" | {r['closes']} |")
    svg.line(x0, ym(1), x0 + w, ym(1), INK, 1.5); svg.text(x0 + w - 4, ym(1) - 6, "limit", size=11, fill=INK_SOFT, anchor="end"); save(svg, y + h + 50, ["data/nk_runs.csv (nk_point.py)"], out, "certificate_test.svg")


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; out = next((v[6:] for v in sys.argv[1:] if v.startswith("--out=")), DATA)
    if a: return field(a[1])
    echo(out); period(out); test(out)


if __name__ == "__main__": main()
