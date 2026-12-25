#!/usr/bin/env python3
"""modes_all_csv.py: every eigenvalue with Re lambda >= -1.5 of mode_second.py's blocks for echoing solutions 1, 2 and 3 at D = infinity, as one table and
one figure, with the bars of proof/A_all_modes_second.md's section "The third, fourth and fifth solutions" (#361, #1326). Solutions 4 and 5 have no
center that passes mode_second.py's check, and so no rows.

    modes_all_csv.py DIR [--csv=data/modes_by_solution.csv] [--svg=data/modes_by_solution.svg] [--check] [--mutate=count|mode|stable]

DIR is the raw-data repository's I361-modes345-surface/. It holds res/sN_Jj_Mm/spectrum_Jj_Mm.json for solution N, written by

    mode_second.py DIR/center/sN.json spectrum --J=j --M=m --tj=0.7 --direct --cond=1 --claim=C --out=DIR/res/sN_Jj_Mm

Without --check the script writes the CSV and the figure; with it, it compares the CSV with what it would write. Columns: solution, centre_sha256,
tj, J, M, n, role (above: Re lambda >= -0.1, left: -1.5 <= Re lambda < -0.1), re, im, condition and residual_block (only where the run computed
them), change (distance to the nearest eigenvalue of the next smaller block of the same solution; this spread between blocks is the only error
estimate).

Bars, for each solution: a solution is resolved if in its largest block the eigenvalues at 0, 1, 2 are within 1e-6 of them, and every eigenvalue
on or right of the line has a partner within 1e-4 in the next largest block, with the same count. The verdicts and counts are written in EXPECT
below; the script exits 1 when the runs do not give them. The mutations each must exit 1: count (an eigenvalue above the line is dropped from the
largest block of solution 2), mode (its eigenvalue at 0 moved by 2e-6), stable (its eigenvalue above the line farthest from 0, 1, 2 moved by 2e-4)."""
import csv
import glob
import io
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
LINE, LEFT = -0.1, -1.5
EXPECT = {1: (3, True), 2: (5, True), 3: (7, False)}     # solution: (count above the line in the largest block, resolved)
COLUMNS = ["solution", "centre_sha256", "tj", "J", "M", "n", "role", "re", "im", "condition", "residual_block", "change"]


def load(d):
    """{solution: [run, ...] by block size}; a run's strip is its eigenvalues with Re >= -1.5"""
    out = {}
    for path in sorted(glob.glob(os.path.join(d, "res", "*", "spectrum_J*_M*.json"))):
        name = re.fullmatch(r"s([1-5])_J\d+_M\d+", os.path.basename(os.path.dirname(path)))
        if not name or os.path.basename(path).count("_") != 2:          # another control's folder, or a mutation's file
            continue
        r = json.load(open(path))
        r["strip"] = [complex(z) for z in r["strip"]]
        out.setdefault(int(name[1]), []).append(r)
    for sol, runs in out.items():
        runs.sort(key=lambda r: (r["n"], r["J"]))
        if len({r["center_sha256"] for r in runs}) != 1:
            raise SystemExit(f"solution {sol}: the blocks are not of one centre")
    return out


def above(r):
    return [z for z in r["strip"] if z.real >= LINE]


def nearest(z, zs):
    return min((abs(z - w) for w in zs), default=float("inf"))


def mutated(res, how):
    r = res[2][-1]; a = above(r)
    if how == "count":
        r["strip"].remove(a[0])
    elif how == "mode":
        z = min(a, key=abs); r["strip"][r["strip"].index(z)] = z + 2e-6
    elif how == "stable":
        z = max(a, key=lambda z: nearest(z, (0, 1, 2))); r["strip"][r["strip"].index(z)] = z + 2e-4
    else:
        raise SystemExit(f"unknown mutation {how}")


def rows(res):
    out = []
    for sol in sorted(res):
        prev = None
        for r in res[sol]:
            pairs = {(round(p["re"], 8), round(p["im"], 8)): p for p in r.get("pairs", [])}
            for z in sorted(r["strip"], key=lambda z: (-z.real, -z.imag)):
                p = pairs.get((round(z.real, 8), round(z.imag, 8)))
                out.append([sol, r["center_sha256"][:16], f"{r.get('tj', 1.0):g}", r["J"], r["M"], r["n"], "above" if z.real >= LINE else "left",
                            f"{z.real:.10f}", f"{z.imag:.10f}", f"{p['cond']:.2e}" if p else "", f"{p['res_block']:.1e}" if p else "",
                            "" if prev is None else f"{nearest(z, prev):.1e}"])
            prev = r["strip"]
    return out


def verdicts(res):
    out = {}
    for sol in sorted(res):
        runs = res[sol]; big = runs[-1]; a = above(big)
        err = max(nearest(i, a) for i in (0, 1, 2))
        move = max(nearest(z, above(runs[-2])) for z in a) if len(runs) > 1 else float("inf")
        same = len(runs) > 1 and len(above(runs[-2])) == len(a)
        ok = err < 1e-6 and move < 1e-4 and same
        out[sol] = (len(a), ok)
        print(f"solution {sol}: blocks {', '.join('(%d,%d)' % (r['J'], r['M']) for r in runs)}; largest: {len(a)} with Re >= {LINE}"
              f"{'' if same else ' (not the count of the block before)'}, 0, 1, 2 within {err:.1e}, largest change above the line {move:.1e}: "
              f"{'resolved' if ok else 'NOT resolved'}")
    return out


def figure(res, path):
    from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, caption, footnote, host_specs, marker
    got = verdicts_quiet(res); W = 900; svg = Svg(W)
    y = caption(svg, 70, 24, f"Eigenvalues of the perturbations of echoing solutions {', '.join(str(s) for s in sorted(res))} at D = ∞",
                "Re λ ≥ −1.5, |Im λ| ≤ ω, the largest block of each solution; right of the dashed line: the count. float64, numerical evidence.")
    top = max(max(z.real for z in res[s][-1]["strip"]) for s in res); om = max(res[s][-1]["omega"] for s in res)
    xmap, ymap = axes(svg, 70, y, W - 100, 480, (LEFT, max(2.5, top + 0.25)), (-om * 1.05, om * 1.05), "Re λ (per unit of τ)", "Im λ (per unit of τ)",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<line x1="{xmap(LINE):.1f}" y1="{y}" x2="{xmap(LINE):.1f}" y2="{y + 480}" stroke="{INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
    placed = []; lx = 70
    for i, sol in enumerate(sorted(res)):
        r = res[sol][-1]; color = SERIES[i % len(SERIES)]; shape = SHAPES[i % len(SHAPES)]; before = res[sol][-2]["strip"]
        for z in r["strip"]:
            px, py = xmap(z.real), ymap(z.imag)
            px += 12 * sum(abs(z - w) < 0.01 for w in placed)                          # side by side where solutions share an eigenvalue
            placed.append(z); title = f"solution {sol}: {z.real:.6f} {z.imag:+.6f}i"
            if nearest(z, before) < 1e-4:
                marker(svg, shape, px, py, color, title)
            else:
                svg.add(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4" fill="none" stroke="{color}" stroke-width="1.5"><title>{title}, not converged</title></circle>')
        label = f"solution {sol}: {got[sol][0]}{'' if got[sol][1] else ' (not resolved)'}"
        marker(svg, shape, lx + 6, y + 532, color, label); svg.text(lx + 18, y + 536, label, size=11, fill=INK); lx += 190
    svg.text(70, y + 558, "Filled: within 1e-4 of the next smaller block. Open: not. Solutions that share an eigenvalue are set side by side.", size=11)
    height = footnote(svg, ["data/modes_by_solution.csv (modes_all_csv.py)", "mode_second.py --direct"], host_specs(), [], y + 565)
    open(path, "w", encoding="utf-8", newline="\n").write(svg.finish(height)); print(f"wrote {path}")


def verdicts_quiet(res):
    import contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        return verdicts(res)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    if len(args) != 1:
        print(__doc__); return 2
    res = load(args[0]); mutate = kw.get("mutate", "")
    if mutate:
        mutated(res, mutate)
    table = io.StringIO()
    w = csv.writer(table, lineterminator="\n"); w.writerow(COLUMNS); w.writerows(rows(res))
    path = kw.get("csv", os.path.join(HERE, "data", "modes_by_solution.csv"))
    ok = True
    if "check" in kw:
        same = open(path, encoding="utf-8", newline="").read().replace("\r\n", "\n") == table.getvalue()
        print(f"{path}: {'as made from the runs' if same else 'DIFFERS from the runs'}"); ok &= same
    elif not mutate:
        open(path, "w", encoding="utf-8", newline="\n").write(table.getvalue()); print(f"wrote {path}: {len(rows(res))} rows")
    got = verdicts(res)
    if got != EXPECT:
        print(f"expected (count, resolved) {EXPECT}, got {got}"); ok = False
    if "check" not in kw and not mutate:
        figure(res, kw.get("svg", os.path.join(HERE, "data", "modes_by_solution.svg")))
    print(("PASS" if ok else "FAIL") + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
