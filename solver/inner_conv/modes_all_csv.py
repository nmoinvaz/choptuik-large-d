#!/usr/bin/env python3
"""modes_all_csv.py: every eigenvalue with Re lambda >= -1.5 of mode_second.py's blocks for echoing solutions 1 to 5 at D = infinity, as one table and one
figure, with the bars of proof/A_all_modes_second.md's section "The third, fourth and fifth solutions" (#361, #1326).  For solutions 4 and 5 the values
are the ones refined from starting values, and the counts are mode_walk_dd.py's, of the determinant in double-double.

    modes_all_csv.py DIR DIR_DD DIR_45 [--csv=data/modes_by_solution.csv] [--svg=data/modes_by_solution.svg] [--check]
                     [--mutate=count|mode|stable|ddcount|ddmode|ddstable|walk|full]

DIR is the raw-data repository's I361-modes345-surface/, DIR_DD its I361-modesdd-surface/ and DIR_45 its I361-361s4modes/.  Each holds res/sN_Jj_Mm/ for
solution N: the float64 run spectrum_Jj_Mm.json in DIR (solutions 1 to 3), the double-double run spectrum_Jj_Mm_dd.json in DIR_DD (1 to 3) and in DIR_45
(4 and 5), and in DIR_45 the float64 walks walk_Jj_Mm_linex.json along Re lambda = x and mode_walk_dd.py's walk_Jj_Mm_reAtoB_summary.json.  The runs of 1
to 3 are written by

    mode_second.py DIR/center/sN.json spectrum --J=j --M=m --tj=0.7 --direct --cond=1 --claim=C --out=DIR/res/sN_Jj_Mm
    mode_second.py DIR/center/sN.json spectrum --prec=dd --J=j --M=m --tj=0.7 --tj_count=0.85 --claim=C --from=DIR/res/sN_Jj_Mm/spectrum_Jj_Mm.json
                   --out=DIR_DD/res/sN_Jj_Mm

and the commands of 4 and 5 are in the note.

Without --check the script writes the CSV and the figure; with it, it compares the CSV with what it would write. Columns: solution, precision (f64 or
dd), centre_sha256, tj, J, M, n, role (above: Re lambda >= -0.1, left: -1.5 <= Re lambda < -0.1, copy: 2 i omega from an eigenvalue marked above, so the same
exponent), re, im, condition and residual_block (only where the run computed them), change (distance to the nearest eigenvalue of the next smaller block
of the same solution and precision; this spread between blocks is the only error estimate).

Bars, for each solution and precision: resolved if in the largest block the eigenvalues at 0, 1, 2 are within 1e-6 of them, and every eigenvalue on or
right of the line has a partner within MOVE (1e-4 in float64, 1e-6 in double-double) in the next largest block, with the same count. A double-double
run's winding count must also be its count, so a list without a walk is never resolved. The verdicts and counts are written in EXPECT below, and what each
walk right of a line gives beside what the list holds there in EXPECT_WALK; the script exits 1 when the runs do not give them. The mutations each must exit
1. In float64, on solution 2's largest block: count (an eigenvalue above the line is dropped), mode (its eigenvalue at 0 moved by 2e-6), stable (its
eigenvalue above the line farthest from 0, 1, 2 moved by 2e-4). ddcount, ddmode and ddstable do the same to solution 3 in double-double, the last by 2e-6.
walk drops the eigenvalue farthest right from solution 4's walked block, and full the one from the first block of solution 5 that a walk counts whole.  A
double-double walk counts only if its own record says so; a list is counted if a walk right of -0.1 of one of its solution's blocks gives that block's
listed number and the largest block lists as many.  EXPECT_DD says what each walk and its list give."""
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
EXPECT = {(1, "f64"): (3, True), (1, "dd"): (3, True), (2, "f64"): (5, True), (3, "f64"): (7, False), (3, "dd"): (7, True),  # count above, resolved
          (4, "dd"): (9, True), (5, "dd"): (11, True)}
EXPECT_DD = {(4, 96, 31, "1.2", 48): (2, 2), (4, 96, 31, "norm", 48): (9, 9), (4, 96, 31, "norm", 96): (9, 9),     # solution, J, M, right end,
             (5, 116, 31, "norm", 48): (11, 11), (5, 116, 31, "norm", 96): (11, 11)}                                  # pieces a side: walk's count, list's
EXPECT_WALK = {(4, 96, 31): (7, 7), (4, 100, 35): (7, 7)}                         # solution, J, M: the walk's count right of its line, the list's there
MOVE = {"f64": 1e-4, "dd": 1e-6}
COLUMNS = ["solution", "precision", "centre_sha256", "tj", "J", "M", "n", "role", "re", "im", "condition", "residual_block", "change"]


def load(d, dd, high):
    """{(solution, precision): [run, ...] by block size}; a run's strip is its eigenvalues with Re >= -1.5. high holds the runs of solutions 4 and 5, whose
    centers are not those of the earlier runs in dd"""
    out = {}
    for prec, folder, tail, which in (("f64", d, "", "1-3"), ("dd", dd, "_dd", "1-3"), ("dd", high, "_dd", "45")):
        for path in sorted(glob.glob(os.path.join(folder, "res", "*", "spectrum_J*_M*.json"))):
            name = re.fullmatch(rf"s([{which}])_J\d+_M\d+", os.path.basename(os.path.dirname(path)))
            if not name or not re.fullmatch(rf"spectrum_J\d+_M\d+{tail}\.json", os.path.basename(path)):   # another control's folder, or a mutation's file
                continue
            r = json.load(open(path))
            strip = []                                                                  # an early list without a walk kept two starts that reached one value
            for z in (complex(v) for v in r["strip"]):
                if all(abs(z - w) > 1e-6 for w in strip): strip.append(z)
            r["strip"] = strip
            found = glob.glob(os.path.join(os.path.dirname(path), f"walk_J{r['J']}_M{r['M']}_line*.json")) if r.get("winding") is None else []
            r["walk"] = [w for w in (json.load(open(w))["winding"] for w in sorted(found) if re.fullmatch(r"walk_J\d+_M\d+_line[\d.]+\.json", os.path.basename(w))) if w]   # None: unsettled
            r["dd_walks"] = [w for w in (json.load(open(w)) for w in sorted(glob.glob(os.path.join(os.path.dirname(path), f"walk_J{r['J']}_M{r['M']}_re*_summary.json"))))
                             if w["is_count"] and not w["mutate"] and w["center_sha256"] == r["center_sha256"]]
            out.setdefault((int(name[1]), prec), []).append(r)
    for key, runs in out.items():
        runs.sort(key=lambda r: (r["n"], r["J"]))
    for sol in {k[0] for k in out}:
        if len({r["center_sha256"] for k, runs in out.items() if k[0] == sol for r in runs}) != 1:
            raise SystemExit(f"solution {sol}: the blocks are not of one centre")
    return out


def above(r):
    """one eigenvalue of each class modulo 2 i omega (the exponents' period) on or right of the line: a run that walked above omega holds some of them twice"""
    out = []
    for z in sorted((z for z in r["strip"] if z.real >= LINE), key=lambda z: (abs(z.imag), -z.imag)):
        if all(nearest(z, [w - 2j * r["omega"], w + 2j * r["omega"]]) > 0.05 for w in out):
            out.append(z)
    return out


def nearest(z, zs, om=0.0):
    """the distance to the nearest of zs; with om, modulo 2 i om"""
    return min((abs(z - w - 2j * om * k) for w in zs for k in ((-1, 0, 1) if om else (0,))), default=float("inf"))


def inside(r, w):
    """the number of the list's eigenvalues in a walk's rectangle"""
    return sum(w["line"] <= z.real <= w["right"] and abs(z.imag) <= w["top"] * r["omega"] * (1 + 1e-9) for z in r["strip"])


def whole(w):
    """a walk right of the line that holds every eigenvalue there with |Im| <= omega"""
    return w["line"] == LINE and w["right"] > 100 and w["top"] == 1


def mutated(res, how):
    if how == "walk":                                                              # an eigenvalue of solution 4's walked block is lost right of the walk's line
        r = next(r for r in res[4, "dd"] if r["walk"])
        r["strip"].remove(max(r["strip"], key=lambda z: z.real))
        return
    if how == "full":
        r = next(r for r in res[5, "dd"] if any(whole(w) for w in r["dd_walks"]))
        r["strip"].remove(max(r["strip"], key=lambda z: z.real))
        return
    dd = how.startswith("dd")
    r = res[(3, "dd") if dd else (2, "f64")][-1]; a = above(r); how = how[2:] if dd else how
    if how == "count":
        r["strip"].remove(a[0])
    elif how == "mode":
        z = min(a, key=abs); r["strip"][r["strip"].index(z)] = z + 2e-6
    elif how == "stable":
        z = max(a, key=lambda z: nearest(z, (0, 1, 2))); r["strip"][r["strip"].index(z)] = z + (2e-6 if dd else 2e-4)
    else:
        raise SystemExit(f"unknown mutation {how}")


def rows(res):
    out = []
    for sol, prec in sorted(res, key=lambda k: (k[0], k[1] != "f64")):
        prev = None
        for r in res[sol, prec]:
            pairs = {(round(p["re"], 8), round(p["im"], 8)): p for p in r.get("pairs", []) if p["re"] == p["re"]}
            keep = above(r)
            for z in sorted(r["strip"], key=lambda z: (-z.real, -z.imag)):
                p = pairs.get((round(z.real, 8), round(z.imag, 8)))
                out.append([sol, prec, r["center_sha256"][:16], f"{r.get('tj', 1.0):g}", r["J"], r["M"], r["n"], "left" if z.real < LINE else "above" if z in keep else "copy",
                            f"{z.real:.10f}", f"{z.imag:.10f}", f"{p['cond']:.2e}" if p else "",
                            f"{p.get('res_block', p.get('residual')):.1e}" if p else "", "" if prev is None else f"{nearest(z, prev):.1e}"])
            prev = r["strip"]
    return out


def verdicts(res):
    out = {}
    for sol, prec in sorted(res):
        runs = res[sol, prec]; big = runs[-1]; a = above(big)
        err = max(nearest(i, a) for i in (0, 1, 2))
        move = max(nearest(z, above(runs[-2]), big["omega"]) for z in a) if len(runs) > 1 else float("inf")
        same = len(runs) > 1 and len(above(runs[-2])) == len(a)
        walked = big.get("winding") is not None
        counted = prec != "dd" or walked and big["winding"]["count"] == sum(z.real >= LINE for z in big["strip"])   # the walk sees the copies too
        counted = counted or any(whole(w) and w["count"] == inside(r, w) and len(above(r)) == len(a) for r in runs for w in r.get("dd_walks", []))
        ok = err < 1e-6 and move < MOVE[prec] and same and counted
        out[sol, prec] = (len(a), ok)
        print(f"solution {sol}, {prec}: blocks {', '.join('(%d,%d)' % (r['J'], r['M']) for r in runs)}; largest: {len(a)} with Re >= {LINE}"
              f"{'' if same else ' (one block)' if len(runs) < 2 else ' (not the count of the block before)'}{'' if counted else ' (not the winding count)' if walked or prec != 'dd' else ' (no winding: a list, not a count)'}, 0, 1, 2 within {err:.1e}, "
              f"largest change above the line {move:.1e}: {'resolved' if ok else 'NOT resolved'}")
    return out


def walks(res):
    """the walks right of a line x, on blocks that no walk can count whole: each one's count beside the number of the block's listed eigenvalues right of x,
    against EXPECT_WALK"""
    got = {}
    for sol, prec in sorted(res):
        for r in res[sol, prec]:
            for w in r.get("walk", []):
                listed = sum(z.real >= w["line"] for z in r["strip"]); got[sol, r["J"], r["M"]] = (w["count"], listed)
                print(f"solution {sol}, block ({r['J']}, {r['M']}): the walk along Re {w['line']} gives {w['winding']:.4f}, the list holds {listed} there")
    if got != EXPECT_WALK:
        print(f"expected (walk, list) {EXPECT_WALK}, got {got}")
    got_dd = {}
    for sol, prec in sorted(res):
        for r in res[sol, prec]:
            for w in r.get("dd_walks", []):
                got_dd[sol, r["J"], r["M"], "norm" if w["right"] > 100 else f"{w['right']:g}", w.get("pieces", 48)] = (w["count"], inside(r, w))
                print(f"solution {sol}, block ({r['J']}, {r['M']}): the double-double walk of {w['line']} <= Re <= {w['right']:.6g} from {w.get('pieces', 48)} pieces a side gives {w['winding']:.6f}, "
                      f"the list holds {inside(r, w)} there")
    if got_dd != EXPECT_DD:
        print(f"expected (walk, list) {EXPECT_DD}, got {got_dd}")
    return got == EXPECT_WALK and got_dd == EXPECT_DD


def figure(res, path):
    from data_graphs import INK, INK_SOFT, SERIES, SHAPES, Svg, axes, caption, footnote, host_specs, marker
    got = verdicts_quiet(res); W = 900; svg = Svg(W)
    best = {s: (s, "dd") if (s, "dd") in res else (s, "f64") for s in sorted({k[0] for k in res})}
    y = caption(svg, 70, 24, f"Eigenvalues of the perturbations of echoing solutions {', '.join(str(s) for s in best)} at D = ∞",
                "Re λ ≥ −1.5, |Im λ| ≤ ω, the largest block of each solution; right of the dashed line: the count. Numerical evidence.")
    top = max(max(z.real for z in res[k][-1]["strip"]) for k in best.values()); om = max(res[k][-1]["omega"] for k in best.values())
    xmap, ymap = axes(svg, 70, y, W - 100, 480, (LEFT, max(2.5, top + 0.25)), (-om * 1.05, om * 1.05), "Re λ (per unit of τ)", "Im λ (per unit of τ)",
                      xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.add(f'<line x1="{xmap(LINE):.1f}" y1="{y}" x2="{xmap(LINE):.1f}" y2="{y + 480}" stroke="{INK_SOFT}" stroke-width="1" stroke-dasharray="5 4"/>')
    placed = []; more = 18 * ((len(best) - 1) // 3)
    for i, (sol, key) in enumerate(best.items()):
        r = res[key][-1]; color = SERIES[i % len(SERIES)]; shape = SHAPES[i % len(SHAPES)]; before = res[key][-2]["strip"] if len(res[key]) > 1 else []
        for z in r["strip"]:
            px, py = xmap(z.real), ymap(z.imag)
            px += 12 * sum(abs(z - w) < 0.01 for w in placed)                          # side by side where solutions share an eigenvalue
            placed.append(z); title = f"solution {sol}: {z.real:.6f} {z.imag:+.6f}i"
            if nearest(z, before, r["omega"]) < MOVE[key[1]]:
                marker(svg, shape, px, py, color, title)
            else:
                svg.add(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4" fill="none" stroke="{color}" stroke-width="1.5"><title>{title}, not converged</title></circle>')
        label = f"solution {sol}: {got[key][0]}{'' if got[key][1] else ' (not resolved)'}, {'double-double' if key[1] == 'dd' else 'float64'}"
        lx, ly = 70 + 270 * (i % 3), y + 532 + 18 * (i // 3)
        marker(svg, shape, lx + 6, ly, color, label); svg.text(lx + 18, ly + 4, label, size=11, fill=INK)
    svg.text(70, y + 558 + more, "Filled: within 1e-4 (float64) or 1e-6 (double-double) of the next smaller block. Open: not. Shared eigenvalues are set side by side.", size=11)
    height = footnote(svg, ["data/modes_by_solution.csv (modes_all_csv.py)", "mode_second.py --direct, --prec=dd; mode_walk_dd.py"], host_specs(), [], y + 565 + more)
    open(path, "w", encoding="utf-8", newline="\n").write(svg.finish(height)); print(f"wrote {path}")


def verdicts_quiet(res):
    import contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        return verdicts(res)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    if len(args) != 3:
        print(__doc__); return 2
    res = load(*args); mutate = kw.get("mutate", "")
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
    ok &= walks(res)
    if got != EXPECT:
        print(f"expected (count, resolved) {EXPECT}, got {got}"); ok = False
    if "check" not in kw and not mutate:
        figure(res, kw.get("svg", os.path.join(HERE, "data", "modes_by_solution.svg")))
    print(("PASS" if ok else "FAIL") + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
