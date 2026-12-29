#!/usr/bin/env python3
"""plot_pull_strength.py [--check]: solver/newmath/pull_strength.svg, the slope of the squared swing at D = infinity against 1/J for each solution, with the constant the limit
curve gives, and the two factors it is made of; and pull_strength_curve.svg, the finite-D swing against two variables.  Reads pull_strength.csv, pull_strength_limit.csv,
pull_strength_curve.csv and pull_strength_curve_fits.csv (pull_strength.py table, limit and curve)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
import pull_strength as P  # noqa: E402
from solution_colors import ramp  # noqa: E402


def panel(svg, x, top, w, h, yrange, ylabel, pts, level, level_label, yfmt):
    X, Y = G.axes(svg, x, top, w, h, (0, 0.16), yrange, "1 / J, with J about 2k (the limit is at the left edge)", ylabel, xfmt=lambda v: f"{v:g}", yfmt=yfmt)
    svg.add(f'<line x1="{X(0):.1f}" y1="{Y(level):.1f}" x2="{X(0.16):.1f}" y2="{Y(level):.1f}" stroke="{G.INK_SOFT}" stroke-width="1.5" stroke-dasharray="7 5"/>')
    svg.text(X(0.158), Y(level) - 7, level_label, size=12, fill=G.INK_SOFT, anchor="end")
    for k, J, v, used in pts:
        fill = G.SERIES[0] if used else G.SURFACE                 # open: fewer harmonics than the rest
        svg.add(f'<circle cx="{X(1 / J):.1f}" cy="{Y(v):.1f}" r="5.5" fill="{fill}" stroke="{G.SERIES[0]}" stroke-width="2"><title>solution {k}: {v:.4f}</title></circle>')
        if k in (2, 3, 4, 6, 14):
            svg.text(X(1 / J) + 4, Y(v) - 10, f"{k}", size=12, fill=G.INK)


def curve():
    """pull_strength_curve.svg: S/S(infinity) at the solved finite-D runs, against z = k/(D - 2) and against Delta/Delta(infinity)"""
    rows = P.read_here("pull_strength_curve.csv")
    fits = {(r["variable"], r["k_from"]): float(r["rms"]) for r in P.read_here("pull_strength_curve_fits.csv")}
    ks = sorted({int(r["solution"]) for r in rows})
    col = ramp(ks)
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "The first pair's swing follows the length of the echo: one curve for solutions 5 to 9, closer than against k/(D − 2)",
                  "S is the square of the first pair's swing, S∞ its value at infinite D and Δ the echo's length. Below zero the two rates have met and are real.")
    top, H = y + 34, 380
    for x0, key, lo, hi, label, name in ((80, "z", 0.0, 0.16, "k / (D − 2)", "z = k/(D - 2)"), (565, "stretch", 1.0, 1.75, "Δ / Δ∞, the echo's length against infinite D", "Delta/Delta_inf - 1")):
        X, Y = G.axes(svg, x0, top, 395, H, (lo, hi), (-0.15, 1.0), label, "S / S∞", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.add(f'<line x1="{X(lo):.1f}" y1="{Y(0):.1f}" x2="{X(hi):.1f}" y2="{Y(0):.1f}" stroke="{G.INK_SOFT}" stroke-width="1" stroke-dasharray="4 4"/>')
        for r in rows:
            k = int(r["solution"])
            v = float(r["z"]) if key == "z" else float(r["Delta"]) / float(r["Delta_inf"])
            svg.add(f'<circle cx="{X(v):.1f}" cy="{Y(float(r["S_over_S_inf"])):.1f}" r="4" fill="{col[k]}" stroke="{G.SURFACE}" stroke-width="1"><title>solution {k}, D {float(r["D"]):g}: {float(r["S_over_S_inf"]):.4f}</title></circle>')
        svg.text(x0 + (385 if key == "z" else 200), top + 24, f"solutions 5 to 9 off a cubic by {fits[name, '5']:.4f} rms", size=12, fill=G.INK, anchor="end" if key == "z" else "start")
    for i, k in enumerate(ks):
        x = 80 + 100 * i
        svg.add(f'<circle cx="{x}" cy="{top + H + 56}" r="5" fill="{col[k]}"/>')
        svg.text(x + 10, top + H + 60, f"solution {k}", size=12, fill=G.INK)
    h = G.footnote(svg, ["solver/newmath/pull_strength_curve.csv and pull_strength_curve_fits.csv, pull_strength.py curve"], None, ["numerical evidence; the curve is not derived"], top + H + 90,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def write(name, text):
    out = os.path.join(HERE, name)
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as f:
            same = f.read() == text
        print(name, "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


def main():
    rows = P.read_here("pull_strength.csv")
    lim = {(r["estimator"], r["basis"]): r for r in P.read_here("pull_strength_limit.csv")}
    c1 = float(lim["limit_curve", "c1"]["value"])
    R = float(lim["limit_curve", "R_mean"]["value"])
    data = [(int(r["solution"]), float(r["count_J"]), int(r["M"]) >= P.M_CONVERGED, float(r["dS_dz"]), float(r["R"]), -float(r["dln_omega2_de"]) / float(r["count_J"])) for r in rows]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "At large D the pull that brings the two lowest rates together grows with k/(D − 2); its strength heads toward 13",
                  "S is the square of the first pair's swing and z = k/(D − 2). The slope dS/dz at D = infinity, for solutions k = 2 to 14 (open: 25 harmonics), and its parts.")
    top, H = y + 36, 330
    panel(svg, 80, top, 880, H, (-32, -10), "slope dS/dz at z = 0", [(k, J, s, u) for k, J, u, s, _, _ in data], 2 * c1 * R, f"2 c₁ R = {2 * c1 * R:.2f}", lambda v: f"{v:g}")
    top2, H2 = top + H + 80, 250
    panel(svg, 80, top2, 395, H2, (0.92, 0.98), "mode's shift over background's, R", [(k, J, v, u) for k, J, u, _, v, _ in data], R, f"{R:.3f}", lambda v: f"{v:.2f}")
    panel(svg, 565, top2, 395, H2, (3.3, 3.5), "background's shift of ln ω², over J", [(k, J, v, u) for k, J, u, _, _, v in data], -c1 / 2, f"limit curve, −c₁/2 = {-c1 / 2:.3f}",
          lambda v: f"{v:.2f}")
    print("| k | 1/J | dS/dz | R | -dln omega^2/de / J | converged |\n|---|---|---|---|---|---|")
    for k, J, u, s, r, d in data:
        print(f"| {k} | {1 / J:.5f} | {s:.3f} | {r:.4f} | {d:.4f} | {'yes' if u else ''} |")
    h = G.footnote(svg, ["solver/newmath/pull_strength.csv and pull_strength_limit.csv, pull_strength.py; J from cone_law_J.csv; c₁ from the limit curve"], None,
                   ["numerical evidence; the level 2 c₁ R uses the measured R"], top2 + H2 + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    return write("pull_strength.svg", svg.finish(h)) | write("pull_strength_curve.svg", curve())


if __name__ == "__main__":
    sys.exit(main())
