#!/usr/bin/env python3
"""plot_pull_strength.py [--check]: solver/newmath/pull_strength.svg, the slope of the squared swing at D = infinity against 1/J for each solution, with the constant the limit
curve gives, and the two factors it is made of.  Reads pull_strength.csv and pull_strength_limit.csv (pull_strength.py table and limit)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
import pull_strength as P  # noqa: E402


def panel(svg, x, top, w, h, yrange, ylabel, pts, level, level_label, yfmt):
    X, Y = G.axes(svg, x, top, w, h, (0, 0.16), yrange, "1 / J, with J about 2k (the limit is at the left edge)", ylabel, xfmt=lambda v: f"{v:g}", yfmt=yfmt)
    svg.add(f'<line x1="{X(0):.1f}" y1="{Y(level):.1f}" x2="{X(0.16):.1f}" y2="{Y(level):.1f}" stroke="{G.INK_SOFT}" stroke-width="1.5" stroke-dasharray="7 5"/>')
    svg.text(X(0.158), Y(level) - 7, level_label, size=12, fill=G.INK_SOFT, anchor="end")
    for k, J, v, used in pts:
        fill = G.SERIES[0] if used else G.SURFACE
        svg.add(f'<circle cx="{X(1 / J):.1f}" cy="{Y(v):.1f}" r="5.5" fill="{fill}" stroke="{G.SERIES[0]}" stroke-width="2"><title>solution {k}: {v:.4f}</title></circle>')
        if k in (2, 3, 4, 6, 10, 16):
            svg.text(X(1 / J) + 8, Y(v) + 15, f"{k}", size=12, fill=G.INK)


def main():
    rows = P.read_here("pull_strength.csv")
    lim = {(r["estimator"], r["basis"]): r for r in P.read_here("pull_strength_limit.csv")}
    c1 = float(lim["limit_curve", "c1"]["value"])
    R = float(lim["limit_curve", "R_mean"]["value"])
    data = [(int(r["solution"]), float(r["count_J"]), int(r["M"]) >= P.M_CONVERGED, float(r["dS_dz"]), float(r["R"]), -float(r["dln_omega2_de"]) / float(r["count_J"])) for r in rows]
    svg = G.Svg(1000, surface="#ffffff")
    y = G.caption(svg, 16, 26, "At large D the two lowest rates swing faster the higher k/(D − 2), with a strength that settles near 13",
                  "S is the square of the swing of the first pair, z = k/(D − 2). Numbers on the dots are the solution k. Open dots: 25 harmonics, not converged.")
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
    text, out = svg.finish(h), os.path.join(HERE, "pull_strength.svg")
    if "--check" in sys.argv:
        with open(out, encoding="utf-8") as f:
            same = f.read() == text
        print("pull_strength.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
