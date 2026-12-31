#!/usr/bin/env python3
"""plot_mode_rule.py [--check]: the two pictures of notes/MODE_COUNT_RULE.md, from the tables mode_rule.py writes.
mode_rule_family.svg: each rate of solutions 2 to 6 as the echo of c is put back, s from 0 to 1 (mode_rule_family.csv).
mode_rule_pairs.svg: the pairs of solutions 6, 10, 20 and 50 predicted by the rule, next to the averaged equation's tones and the solved ones
(mode_rule_predict.csv and mode_rule_score.csv).  --check exits 1 when a picture differs from the file."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "hp")]
import data_graphs as G  # noqa: E402
import solution_colors  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def rows(name):
    with open(os.path.join(HERE, name), newline="") as f:
        return list(csv.DictReader(f))


def ring(svg, x, y, r, color, tip, fill=None, width=1.8):
    svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill or G.SURFACE}" stroke="{color}" stroke-width="{width}"><title>{G.esc(tip)}</title></circle>')


def family_picture():
    data = rows("mode_rule_family.csv")
    ks = sorted({int(r["solution"]) for r in data})
    colors = solution_colors.ramp(ks)
    svg = G.Svg(1080, surface="#ffffff")
    y0 = G.caption(svg, 16, 26, "The pairs stay as the echo of c is put back; only the rates near and below growth 2 rearrange",
                   "Each rate L of a test field with c0 + s (c - c0).  Open circle: s = 0, the echo mean.  Filled: s = 1.  A line with no filled end is lost before s = 1: the two truncations no longer agree.")
    W, H, gapx, gapy = 440, 300, 100, 72
    top = y0 + 30
    print("| solution | rates with growth above 0 at s = 0 | at s = 1 | fewest | most |\n|---|---|---|---|---|")
    for n, k in enumerate(ks):
        x, y = 80 + (n % 2) * (W + gapx), top + (n // 2) * (H + gapy)
        mine = [r for r in data if int(r["solution"]) == k]
        w = float(mine[0]["omega"])
        gmin, gmax = -1.6, max(float(r["growth"]) for r in mine) + 0.3
        X, Y = G.axes(svg, x, y, W, H, (gmin, gmax), (-0.3, w + 0.5), "growth Re L", "frequency Im L (above 0; the rest mirrors it)",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(x, y - 10, f"solution {k}", size=14, fill=colors[k], weight=600)
        svg.add(f'<line x1="{X(0):.1f}" y1="{y}" x2="{X(0):.1f}" y2="{y + H}" stroke="{G.INK_SOFT}" stroke-dasharray="4 3"/>')
        svals = sorted({float(r["s"]) for r in mine})
        counts = [sum(float(r["growth"]) > 1e-3 for r in mine if float(r["s"]) == s) for s in svals]
        print(f"| {k} | {counts[0]} | {counts[-1]} | {min(counts)} | {max(counts)} |")
        branches = {}
        for r in mine:
            branches.setdefault(int(r["branch"]), []).append((float(r["s"]), float(r["growth"]), float(r["im"])))
        for b, pts in sorted(branches.items()):
            pts.sort()
            # a path that wraps from Im L = omega to -omega is cut there
            run = []
            for s, g, im in pts + [(None, None, None)]:
                if s is not None and im > -0.05 and g > gmin:
                    run.append((g, max(im, 0.0)))
                    continue
                if len(run) > 1:
                    svg.add(f'<polyline fill="none" stroke="{colors[k]}" stroke-width="1.8" points="' + " ".join(f"{X(g):.1f},{Y(v):.1f}" for g, v in run) + '"/>')
                run = []
            for s, g, im in (pts[0], pts[-1]):
                if im > -0.05 and g > gmin and s in (svals[0], svals[-1]):
                    ring(svg, X(g), Y(max(im, 0.0)), 4.5, colors[k], f"solution {k}, s = {s:g}: L = {g:.4f} + {im:.4f} i", fill=colors[k] if s == svals[-1] else None)
    bottom = top + ((len(ks) + 1) // 2) * (H + gapy) - gapy
    h = G.footnote(svg, ["mode_rule_family.csv in solver/newmath, written by mode_rule.py modes"], None, ["numerical evidence, solutions 2 to 6 at D = infinity"], bottom + 56, REPO)
    return svg.finish(h)


def pairs_picture():
    pred, score = rows("mode_rule_predict.csv"), rows("mode_rule_score.csv")
    ks = sorted({int(r["solution"]) for r in pred})
    colors = solution_colors.ramp(ks)
    svg = G.Svg(1080, surface="#ffffff")
    y0 = G.caption(svg, 16, 26, "The rule lands on the averaged tones of the closed form of c0; the solved pairs sit further on",
                   "Ring: predicted, nu = -(m + 1/2).  Dot: the averaged equation solved numerically.  Cross: the full equation.  Upper member of each pair.")
    W, H, gapx, gapy = 440, 300, 100, 72
    top = y0 + 30
    print("| solution | predicted above Im L = 0 | largest miss against the averaged tones | against the solved |\n|---|---|---|---|")
    for n, k in enumerate(ks):
        x, y = 80 + (n % 2) * (W + gapx), top + (n // 2) * (H + gapy)
        P = [r for r in pred if int(r["solution"]) == k]
        S = [r for r in score if int(r["solution"]) == k]
        w = float(P[0]["omega"])
        pts = [(float(r["lam_re"]) + 2, float(r["lam_im"]) - w) for r in P]
        gx = [g for g, _ in pts]
        iy = [v for _, v in pts]
        X, Y = G.axes(svg, x, y, W, H, (min(gx) - 0.6, max(gx) + 0.6), (min(iy) - 1.0, max(iy) + 1.0), "growth Re L", "frequency Im L, not wrapped",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
        svg.text(x, y - 10, f"solution {k}: {sum(r['role'] == 'above' for r in P)} pairs, k - 1", size=14, fill=colors[k], weight=600)
        svg.add(f'<line x1="{x}" y1="{Y(0):.1f}" x2="{x + W}" y2="{Y(0):.1f}" stroke="{G.INK_SOFT}" stroke-dasharray="4 3"/>')
        for r, (g, v) in zip(P, pts):
            ring(svg, X(g), Y(v), 6 if k < 30 else 4, colors[k], f"predicted, m = {r['m']}: L = {g:.4f} + {v:.4f} i", width=1.6 if k < 30 else 1.1)
        worst = {}
        for r in S:
            g, v = float(r["list_re"]) + 2, float(r["list_im"]) - w
            worst[r["against"]] = max(worst.get(r["against"], 0), 100 * float(r["miss_rel"]))
            tip = f"{r['against']}, m = {r['m']}: L = {g:.4f} + {v:.4f} i"
            if r["against"] == "solved":
                a, b, d = X(g), Y(v), 4
                svg.add(f'<path d="M{a - d:.1f},{b - d:.1f}L{a + d:.1f},{b + d:.1f}M{a - d:.1f},{b + d:.1f}L{a + d:.1f},{b - d:.1f}" stroke="{G.INK}" stroke-width="1.4" fill="none">'
                        f'<title>{G.esc(tip)}</title></path>')
            else:
                ring(svg, X(g), Y(v), 2.4 if k < 30 else 1.6, colors[k], tip, fill=colors[k], width=0)
        print(f"| {k} | {sum(r['role'] == 'above' for r in P)} | {worst.get('closed-form list', float('nan')):.3f}% | "
              + (f"{worst['solved']:.3f}% |" if "solved" in worst else "none stored |"))
    bottom = top + ((len(ks) + 1) // 2) * (H + gapy) - gapy
    h = G.footnote(svg, ["mode_rule_predict.csv and mode_rule_score.csv in solver/newmath, written by mode_rule.py"], None,
                   ["formal asymptotics against numerical evidence; solution 50 has no solved tones"], bottom + 56, REPO)
    return svg.finish(h)


def main():
    bad = 0
    for name, draw in (("mode_rule_family.svg", family_picture), ("mode_rule_pairs.svg", pairs_picture)):
        text, out = draw(), os.path.join(HERE, name)
        if "--check" in sys.argv:
            with open(out, encoding="utf-8") as f:
                same = f.read() == text
            print(name, "is current" if same else "DIFFERS")
            bad |= not same
        else:
            with open(out, "w", encoding="utf-8", newline="\n") as f:
                f.write(text)
    return bad


if __name__ == "__main__":
    sys.exit(main())
