#!/usr/bin/env python3
"""i1161_score_h15.svg: relative start error of h15 at D 20000, 32000 and 50000 with the patch and with the 1/n extrapolation,
their stated eps, and the break-even error B / (G |c|) below which a stage takes no step (#1161, step 4). D 32000 is the
released value (score_extrap_release.py --out); D 20000 and 50000 are the held-out retros of step 2. Stored data only.
Standard library only, plus outers_saved.py for |c|; primitives are data_graphs.py.

    plot_score_h15.py --score=score_h15_D32000.csv --pred=extrap_predictions.csv --csv=harmonics_vs_D_k23.csv
        --csv=harmonics_vs_D.csv --raw=<raw commit of the inputs> --code=<code commit> --out=i1161_score_h15.svg [--mutate]

`--mutate` doubles G, which must make the break-even check against the score file fire (exit 1)."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import outers_saved as O  # noqa: E402
from data_graphs import GRID, INK, SERIES, Svg, axes, better_hint, callout, caption, footnote, legend, marker  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
WIDTH, X, W, H = 900, 96, 640, 330
K = 15
Ds = (20000, 32000, 50000)


def args():
    kw, multi = {}, {}
    for a in sys.argv[1:]:
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            multi.setdefault(k, []).append(v)
            kw[k] = v
    return kw, multi


def main():
    kw, multi = args()
    mutate = "--mutate" in sys.argv
    score = next(csv.DictReader(open(kw["score"])))
    pred = {(r["kind"], int(r["target_D"]), int(r["k"])): r for r in csv.DictReader(open(kw["pred"]))}
    c = O.load_c(multi["csv"], kw["pred"])
    G = float(score["G_20000"]) * (2 if mutate else 1)
    be = {D: O.B / (G * c[(D, K)]) for D in Ds}
    rel = abs(be[32000] / float(score["break_even"]) - 1)
    print(f"check: break-even at D 32000 recomputed {be[32000]:.4e} against the score file's {float(score['break_even']):.4e}: "
          f"{'pass' if rel < 1e-5 else 'FAIL'}")
    if rel >= 1e-5:
        return 1

    # per D: patch error, extrapolation error, eps. D 32000 is measured; D 20000 and 50000 are retros
    rows = {}
    for D in (20000, 50000):
        r = pred[("retro", D, K)]
        rows[D] = dict(e_patch=float(r["patch_err"]), e_ext=float(r["truth_err"]), eps=float(r["eps"]), kind="retro")
    rows[32000] = dict(e_patch=float(score["e_patch"]), e_ext=float(score["e_pred"]), eps=float(score["eps"]), kind="released")

    xi = {D: i for i, D in enumerate(Ds)}
    lg = lambda v: math.log10(float(v))
    svg = Svg(WIDTH)
    svg.text(16, 28, f"h15 at D 32000: the extrapolation's start error is {rows[32000]['e_ext'] / be[32000]:.2f}× break-even, "
             f"the patch's {rows[32000]['e_patch'] / be[32000]:.2f}×", size=15, fill=INK, weight="bold")
    y = caption(svg, X, 58, "relative start error of h15 against the error that lets a stage skip its step",
                "D 32000: released value. D 20000 and 50000: held-out retros of step 2. eps: held-out error combined with a spread over fit choices.")
    xm, ym = axes(svg, X, y, W, H, (-0.5, 2.5), (-9.5, -6.5), "far point D", "relative start error (log10 scale)",
                  xfmt=lambda v: "", yfmt=lambda v: f"1e{int(round(v))}")
    better_hint(svg, X, y, W, H, "right", label="smaller", reverse=True)
    for D in Ds:
        svg.line(xm(xi[D]), y, xm(xi[D]), y + H, GRID)
        svg.text(xm(xi[D]), y + H + 15, f"D {D}" + (" (released)" if D == 32000 else " (retro)"), size=11, anchor="middle", tabular=True)
    gray, green = SERIES[9], SERIES[2]
    print(f"{'D':>6} {'kind':>9} {'e patch':>10} {'e ext':>10} {'eps':>10} {'break-even':>11} {'patch/be':>9} {'ext/be':>8} {'ext/eps':>8}")
    for D in Ds:
        r, x0 = rows[D], xm(xi[D])
        svg.add(f'<line x1="{x0 - 38:.1f}" y1="{ym(lg(be[D])):.1f}" x2="{x0 + 38:.1f}" y2="{ym(lg(be[D])):.1f}" stroke="{green}" '
                f'stroke-width="1.5" stroke-dasharray="5 4"/>')
        svg.add(f'<title>D {D} break-even start error {be[D]:.3e}</title>')
        marker(svg, "cross", x0 + 16, ym(lg(r["eps"])), gray, f"D {D}, stated eps: {r['eps']:.3e}")
        marker(svg, "circle", x0 - 16, ym(lg(r["e_patch"])), SERIES[0], f"D {D}, patch start error: {r['e_patch']:.3e}")
        marker(svg, "diamond", x0, ym(lg(r["e_ext"])), SERIES[1], f"D {D}, extrapolated start error ({r['kind']}): {r['e_ext']:.3e}")
        print(f"{D:>6} {r['kind']:>9} {r['e_patch']:10.3e} {r['e_ext']:10.3e} {r['eps']:10.3e} {be[D]:11.3e} "
              f"{r['e_patch'] / be[D]:9.2f} {r['e_ext'] / be[D]:8.2f} {r['e_ext'] / r['eps']:8.3f}")
    svg.text(xm(2) + 42, ym(lg(be[50000])) + 4, "break-even", size=11, fill=green)
    callout(svg, xm(1), ym(lg(rows[32000]["e_ext"])),
            f"released h15: {rows[32000]['e_ext']:.1e} = {rows[32000]['e_ext'] / rows[32000]['eps']:.3f} eps", dx=36, dy=-16)
    legend(svg, WIDTH - 16, 96, [("patch", SERIES[0]), ("extrapolation", SERIES[1])])
    svg.text(WIDTH - 16, 140, "cross: stated eps", size=11, fill=INK, anchor="end")
    svg.text(WIDTH - 16, 156, "dashed: break-even", size=11, fill=green, anchor="end")
    height = footnote(svg, [f"score_extrap_release.py and plot_score_h15.py (wip/i1161-score-mm5 {kw['code']})", f"inputs raw I1161-mac {kw['raw']}"],
                      "stored data only; graph drawn on the Mac (mm5)",
                      ["D 20000: extrapolation = patch (same cubic)  ·  break-even uses G_15 from D 20000 alone  ·  eps is not an enclosure"],
                      y + H + 46, repo_url=REPO)
    if mutate:
        return 0
    open(kw["out"], "w").write(svg.finish(height))
    return 0


if __name__ == "__main__":
    sys.exit(main())
