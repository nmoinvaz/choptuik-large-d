#!/usr/bin/env python3
"""plot_period_scan4.py [--dim 4|12] [--check]: period_scan4_d<dim>.svg, the misfit against the period from period_scan4_d<dim>.csv
(made by period_scan4.py, notes/PERIOD_SCAN_D4.md). Lines: the branches of least-squares minimizers followed from each known
solution; dots: the six solutions, at the misfit their own fields give. --check compares the file with the one this would write;
--check --mutate=stale must fail."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import data_graphs as G  # noqa: E402
import solution_colors  # noqa: E402

REPO = "https://github.com/nmoinvaz/choptuik-large-d"
COLOR = solution_colors.ramp([1, 2, 3, 4, 5, 6])
KNOWN = {"4": [3.445452402227821, 7.6963085225142, 11.324972345442, 15.011519051875, 18.68816642790, 22.3917254830072],
         "12": [2.389189, 2.902559, 3.396246, 3.881117, 4.361442, 4.839179]}


def main():
    dim = sys.argv[sys.argv.index("--dim") + 1] if "--dim" in sys.argv else "4"
    src = os.path.join(HERE, f"period_scan4_d{dim}.csv")
    out = os.path.join(HERE, f"period_scan4_d{dim}.svg")
    rows = list(csv.DictReader(open(src)))
    if "--mutate=stale" in sys.argv:
        rows = rows[:-1]
    branches, zeros = {}, []
    for r in rows:
        if r["kind"] == "zero":
            zeros.append(r)
        elif r["kind"] in ("branch", "blend"):
            branches.setdefault((r["kind"], r["label"], r["grid"]), []).append(r)
    svg = G.Svg(1000)
    y = G.caption(svg, 16, 26, f"Misfit against period at D = {dim}",
                  "Least closing error at a held period, zero only at a solution. Lines: minimizers followed from each solution "
                  "(upper bounds). Dots: the solutions, on the lower edge. Diamonds: blends of two solutions' fields.")
    allmu = [float(r["mu"]) for r in rows if float(r["mu"]) > 0 and r["kind"] != "zero"]
    lo, hi = 10 ** (int(__import__("math").floor(__import__("math").log10(min(allmu))))), 10 ** (int(__import__("math").ceil(__import__("math").log10(max(allmu)))))
    ps = [float(r["period"]) for r in rows]
    top, height = y + 30, 460
    X, Y = G.axes(svg, 90, top, 880, height, (min(ps) - 0.1, max(ps) + 0.1), (lo, hi, "log"), "period", "misfit",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:.0e}")
    print("| branch | points | period range | misfit range |\n|---|---|---|---|")
    for (kind, label, grid), pts in sorted(branches.items()):
        k = int(label[1]) if label[0] == "s" and label[1].isdigit() else 0
        col = COLOR.get(k, G.SERIES[9])
        pts = pts + [z for z in zeros if kind == "branch" and z["label"] == label[:2]]
        pts.sort(key=lambda r: float(r["period"]))
        svg.add(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="' + " ".join(
            f"{X(float(r['period'])):.1f},{Y(max(float(r['mu']), lo)):.1f}" for r in pts if float(r["mu"]) > 0) + '"/>')
        if kind == "blend":
            for r in pts:
                svg.add(f'<rect x="{X(float(r["period"])) - 3.5:.1f}" y="{Y(float(r["mu"])) - 3.5:.1f}" width="7" height="7" '
                        f'fill="{G.INK}" transform="rotate(45 {X(float(r["period"])):.1f} {Y(float(r["mu"])):.1f})">'
                        f'<title>{label}: period {float(r["period"]):.6f}, misfit {float(r["mu"]):.2e}</title></rect>')
        m = [float(r["mu"]) for r in pts if r["kind"] != "zero"]
        print(f"| {label} {grid} | {len(pts)} | {float(pts[0]['period']):.3f} to {float(pts[-1]['period']):.3f} | {min(m):.2e} to {max(m):.2e} |")
    for r in zeros:
        k = int(r["label"][1])
        svg.add(f'<circle cx="{X(float(r["period"])):.1f}" cy="{Y(max(float(r["mu"]), lo)):.1f}" r="5.5" fill="{COLOR[k]}" '
                f'stroke="{G.SURFACE}" stroke-width="1.2"><title>solution {k}: period {float(r["period"]):.6f}, '
                f'misfit {float(r["mu"]):.1e}</title></circle>')
        svg.text(X(float(r["period"])), Y(max(float(r["mu"]), lo)) - 10, str(k), size=12, fill=G.INK, anchor="middle")
    h = G.footnote(svg, [f"solver/newmath/period_scan4_d{dim}.csv"], None, ["numerical evidence", "coarse grid, local minimizers"],
                   top + height + 56, REPO)
    text = svg.finish(h)
    if "--check" in sys.argv:
        same = os.path.exists(out) and open(out).read() == text
        print(os.path.basename(out), "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
