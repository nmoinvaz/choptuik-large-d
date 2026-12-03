#!/usr/bin/env python3
"""Two graphs for the guards of #1155: the diag-kernel margin against M, and the enclosure radius along the rows of lemma
6b1(3), stored against rerun with the guards. Stdlib only (the arb of python-flint supplies W0), the primitives of
hp/data_graphs.py.

    python3 graph_1155.py --rows=DIR [--out=DIR2] [--commit=HASH]
        DIR: the rerun's lemma6b1_runs_M3_cert (raw I1155-dh370); writes diag_margin.svg and rows_radius.svg in DIR2 and
        prints both tables
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
sys.path.insert(0, HERE)
from data_graphs import INK, SERIES, Svg, axes, better_hint, callout, dodge_markers, footnote, host_specs, legend, marker  # noqa: E402
import fixed_point_M as FPM  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"


def pow10(v):
    import math
    e = round(math.log10(v))
    return f"1e{e}" if abs(v - 10.0 ** e) <= 1e-9 * v else ""


def plot_series(svg, xmap, ymap, series):
    """series: (name, [(x, y), ...]) in slot order; lines at the true points, markers dodged where series coincide"""
    pix = {i: {j: (xmap(x), ymap(y)) for j, (x, y) in enumerate(pts)} for i, (_, pts) in enumerate(series)}
    dodged = dodge_markers(pix, step=7.0, tol=4.0)
    for i, (name, pts) in enumerate(series):
        path = " ".join(f"{'M' if j == 0 else 'L'}{pix[i][j][0]:.1f} {pix[i][j][1]:.1f}" for j in range(len(pts)))
        svg.add(f'<path d="{path}" fill="none" stroke="{SERIES[i]}" stroke-width="1.5"/>')
        for j, (x, y) in enumerate(pts):
            marker(svg, "circle", dodged[i][j][0], dodged[i][j][1], SERIES[i], f"{name}: {x:g}, {y:.4g}")


def diag_margin(out, commit):
    W0 = float(FPM.W0().mid())
    Ms = (1, 3, 5, 7, 9)
    # the Im part of w = W0 x_1 on a box x + c(1 + i): at most W0 c; the mutation of fixed_point_M.py puts Im x_1 = 0.5
    cases = [("Cauchy box of start_data_M, c = 1e-3", 1e-3), ("c = 1e-2", 1e-2), ("--mutate=diagkernel, Im x_1 = 0.5", 0.5)]
    print("diag kernel margin 3/2 - M max|Im w|, max|Im w| = W0 c, W0 = %.6f" % W0)
    print("M   " + "  ".join(f"{name:>38s}" for name, _ in cases))
    for M in Ms:
        print(f"{M:<3d} " + "  ".join(f"{1.5 - M * W0 * c:38.4f}" for _, c in cases))
    svg = Svg(780)
    X0, Y0, W, PH = 90, 96, 540, 290
    svg.text(16, 24, "The diag splitting's kernel margin against M", size=14, fill=INK, weight="bold")
    svg.text(16, 42, "3/2 - M max|Im w| on the parameter box; the guard of fixed_point_M.run_M refuses a negative margin", size=11)
    xmap, ymap = axes(svg, X0, Y0, W, PH, (0, 10), (-16, 2), "largest harmonic M", "margin 3/2 - M max|Im w| (higher is more room)",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for M in Ms:                                   # the odd M the runs use, between the even ticks
        svg.text(xmap(M), Y0 + PH + 15, str(M), size=11, fill=INK, anchor="middle", tabular=True)
    svg.line(X0, ymap(0.0), X0 + W, ymap(0.0), INK, 1.5)
    svg.text(X0 + 6, ymap(0.0) - 6, "the guard fires below 0", size=11, fill=INK, weight="bold")
    plot_series(svg, xmap, ymap, [(name, [(M, 1.5 - M * W0 * c) for M in Ms]) for name, c in cases])
    # legend on two rows above the plot, the names are long
    legend(svg, X0 + W, Y0 - 26, [(n, SERIES[i]) for i, (n, _) in enumerate(cases)][:2])
    legend(svg, X0 + W, Y0 - 8, [(n, SERIES[i]) for i, (n, _) in enumerate(cases)][2:])
    callout(svg, xmap(5), ymap(1.5 - 5 * W0 * 1e-3), "certified M = 5: 1.4809", dx=-40, dy=44)
    callout(svg, xmap(3), ymap(1.5 - 3 * W0 * 0.5), "mutation at M = 3: -4.23", dx=36, dy=-14)
    better_hint(svg, X0, Y0, W, PH, "right", label="more room")
    height = footnote(svg, ["fixed_point_M.py run_M" + (f" at {commit}" if commit else ""),
                            "raw I1155-dh370 fp_M3/M5_diag_cbox.log", "lines: the formula; M = 3, 5 match the logs"],
                      host_specs(), [], Y0 + PH + 44, repo_url=REPO)
    with open(os.path.join(out, "diag_margin.svg"), "w", encoding="utf-8") as fh:
        fh.write(svg.finish(height))


def rows_radius(rows_dir, out, commit):
    stored = [json.load(open(os.path.join(HERE, "lemma6b1_runs_M3_cert", f"row_{j:02d}.json"))) for j in range(12)]
    rerun = [json.load(open(os.path.join(rows_dir, f"row_{j:02d}.json"))) for j in range(12)]
    pts_s = [(r["rho"], max(d["box_rad"] for d in r["discs"])) for r in stored]
    pts_n = [(r["rho"], max(d["box_rad"] for d in r["discs"])) for r in rerun]
    print("lemma 6b1(3) rows: largest box radius of the discs, stored (Mac) against the rerun with the guards (dh370)")
    print(f"{'row':>3} {'|u|':>7} {'stored':>10} {'rerun':>10} {'change':>8}")
    for j, ((u, a), (_, b)) in enumerate(zip(pts_s, pts_n)):
        print(f"{j:3d} {u:7.2f} {a:10.3e} {b:10.3e} {(b - a) / a * 100:+7.1f}%")
    svg = Svg(780)
    X0, Y0, W, PH = 90, 80, 540, 290
    svg.text(16, 24, "Enclosure radius along the rows of lemma 6b₁(3)", size=14, fill=INK, weight="bold")
    svg.text(16, 42, "largest box radius of each row's 12 to 38 discs, the stored run against the rerun with the guards", size=11)
    xmap, ymap = axes(svg, X0, Y0, W, PH, (20, 300, "log"), (1e-9, 1e-4, "log"), "row radius |u| (the rows run from 262 down to 27)",
                      "largest box radius of the row's discs (state units)", xfmt=lambda v: f"{v:g}" if v in (20, 50, 100, 200) else "",
                      yfmt=pow10)
    plot_series(svg, xmap, ymap, [("stored", pts_s), ("rerun", pts_n)])
    legend(svg, X0 + W, Y0 - 14, [("stored (Mac)", SERIES[0]), ("rerun with the guards (dh370)", SERIES[1])])
    callout(svg, xmap(pts_n[-1][0]), ymap(pts_n[-1][1]), "row 11: 3.40e-5, stored 3.43e-5", dx=44, dy=-8)
    better_hint(svg, X0, Y0, W, PH, "right", label="smaller", reverse=True)
    height = footnote(svg, ["lemma6b1_cover_M.py rows 0-11" + (f" at {commit}" if commit else ""),
                            "rerun: raw I1155-dh370", "stored: lemma6b1_runs_M3_cert", "python-flint 0.9.0, FLINT 3.6.0"],
                      host_specs(),
                      ["the two series differ by at most 1.5% (rows 7 to 11), machine rounding; every disc is certified in both"],
                      Y0 + PH + 44, repo_url=REPO)
    with open(os.path.join(out, "rows_radius.svg"), "w", encoding="utf-8") as fh:
        fh.write(svg.finish(height))


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    out = opts.get("out", ".")
    diag_margin(out, opts.get("commit"))
    rows_radius(opts["rows"], out, opts.get("commit"))
    print("wrote", os.path.join(out, "diag_margin.svg"), os.path.join(out, "rows_radius.svg"))


if __name__ == "__main__":
    main()
