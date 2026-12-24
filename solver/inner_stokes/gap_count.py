#!/usr/bin/env python3
"""Is there a zero of the selection rule off the ladder? (#1326) The count at D = infinity, M = 3, of the two areas no
count had covered, with third_zero.py's tuned r1 (xi1 0.12, 128 bits, Taylor order 20, local tolerance 1e-22):
    gap1  A 1.65-3.95 x w/w_inf 1.05-1.80        gap2  A 5.45-7.05 x w/w_inf 1.00-2.20
    gap3  A 0.25-1.65 x w/w_inf 1.05-3.05        gap4  A 1.65-3.95 x w/w_inf 1.80-3.05
D is a folder of raw I1326-win2-gap/ (of choptuik-large-d-raw); D/gapN holds gap N's g_grid.jsonl and its records,
D/known the known-answer box. A gap without a grid in D is left out.

    python3 gap_count.py list --gap=1|2|3|4 --out=list.txt      the base grid's points
    python3 gap_count.py known --dir=D/known [--mutate=noplant|nozero|place]
        the box A 3.70-3.85 x w 1.10-1.20 around the second zero: one ZERO cell, holding the stored zero; with a factor
        planted at PLANT, two, one of them holding the plant; the located zero against hier.py's stored one. Exit 0 iff
        all hold. noplant leaves the plant out, nozero moves the box off the zero's cell, place moves the stored zero by
        1e-4: each must exit 1.
    python3 gap_count.py cells --dir=D [--csv=data/gap_count_cells.csv] [--need=DIR] [--mutate=sheet]
        third_zero.py's cells on each gap's grid (CLEAR: winding 0 and no boundary phase step above 60 deg; ZERO;
        REFINE; INCOMPLETE), the area of each class, and the sheet test on every leaf cell's four edges: the corners'
        tuned (B3, C3) must be each other's prediction along the edge, |p_q - p_k - (C_k + C_q)/2 (dA, dw)| at most
        SHEET (two roots of S3 = 0 at one point differ by 0.034 or more in F3, 0.068 in (B3, C3):
        notes/DIRECTION_REVIEW.md 2.3). --mutate=sheet moves one corner's B3 by 0.068: must exit 1. --need=DIR writes
        the midpoints still to compute, DIR/needN.txt. Exit 0 iff every valued edge passes the sheet test.
"""
import csv
import json
import math
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import third_zero as T  # noqa: E402

GAPS = {"1": ((1.65, 0.1, 24), (1.05, 0.05, 16)), "2": ((5.45, 0.1, 17), (1.00, 0.05, 25)),
        "3": ((0.25, 0.1, 15), (1.05, 0.1, 21)), "4": ((1.65, 0.1, 24), (1.80, 0.1, 13))}
KNOWN = ((3.70, 0.05, 4), (1.10, 0.025, 5))
ZERO2 = (3.770594553, 1.128592497)         # hier.py, xi1 0.2 (data/second_zeros_by_M.csv)
ZERO2_B = (3.770595534, 1.128593739)       # hier.py, xi1 0.15
PLANT = (3.825, 1.1875)
SHEET = 5e-3


def opts(argv):
    return dict((a[2:].split("=", 1) + [True])[:2] for a in argv if a.startswith("--"))


def axis_args(gap):
    (a0, da, na), (w0, dw, nw) = gap
    return f"--A={a0},{da},{na}", f"--w={w0},{dw},{nw}"


def base_points(gap):
    (a0, da, na), (w0, dw, nw) = gap
    return [(round(a0 + i * da, 9), round(w0 + j * dw, 9)) for i in range(na) for j in range(nw)]


def run_cells(grid, gap, extra=()):
    """third_zero's cells on the grid: its CSV rows as dicts"""
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "cells.csv")
        T.cells([f"--grid={grid}", *axis_args(gap), f"--cells={out}", *extra])
        with open(out) as fh:
            return list(csv.DictReader(fh))


def holds(r, p):
    return float(r["A0"]) <= p[0] <= float(r["A1"]) and float(r["w0"]) <= p[1] <= float(r["w1"])


def located(d):
    """the last (A, w) of a third_zero.py locate run and its |r1|"""
    last = [json.loads(line) for line in open(os.path.join(d, "locate.jsonl"))][-1]
    return (last["A"], last["w"]), abs(complex(*map(float, last["r1"]))), last["file"]


def known(o):
    d, mut = o["dir"], o.get("mutate")
    grid = os.path.join(d, "g_grid.jsonl")
    gap = KNOWN
    if mut == "nozero":
        gap = ((3.70, 0.05, 2), KNOWN[1])           # A 3.70-3.75 only: the zero left out
    plain = [r for r in run_cells(grid, gap) if r["class"] == "ZERO"]
    ok = len(plain) == 1 and holds(plain[0], ZERO2) and abs(int(plain[0]["winding"])) == 1
    print(f"plain: {len(plain)} ZERO cell(s), winding {[r['winding'] for r in plain]}, holds the stored zero: "
          f"{bool(plain) and holds(plain[0], ZERO2)}: {'PASS' if ok else 'FAIL'}")
    extra = [] if mut == "noplant" else [f"--plant={PLANT[0]},{PLANT[1]}"]
    planted = [r for r in run_cells(grid, gap, extra) if r["class"] == "ZERO"]
    at = [r for r in planted if holds(r, PLANT)]
    ok2 = len(planted) == len(plain) + 1 and len(at) == 1 and at[0]["winding"] == "1"
    print(f"planted at {PLANT}: {len(planted)} ZERO cells, {len(at)} holding the plant, winding "
          f"{[r['winding'] for r in at]}: {'PASS' if ok2 else 'FAIL'}")
    ok3 = True
    stored = (ZERO2[0] + (1e-4 if mut == "place" else 0), ZERO2[1])
    for sub in sorted(x for x in os.listdir(d) if x.startswith("locate")):
        z, r1, _ = located(os.path.join(d, sub))
        e1 = max(abs(z[0] - stored[0]), abs(z[1] - stored[1]))
        e2 = max(abs(z[0] - ZERO2_B[0]), abs(z[1] - ZERO2_B[1]))
        good = min(e1, e2) <= 2e-6
        ok3 &= good
        print(f"{sub}: A {z[0]:.10f}, w {z[1]:.10f}, |r1| {r1:.2e}; from hier.py's zero at xi1 0.2 {e1:.1e}, at 0.15 "
              f"{e2:.1e} (bar 2e-6 to the nearer: {'PASS' if good else 'FAIL'})")
    good = ok and ok2 and ok3
    print(f"KNOWN {'PASS' if good else 'FAIL'}" + (f" [mutated: {mut}]" if mut else ""))
    return 0 if good else 1


def tuned(grid):
    """{(A, w): ((B3, C3), C)} of the grid's valued points, C the tilt d(B3, C3)/d(A, w)"""
    key, val, _ = T.read_points([grid], {})
    out = {}
    for k in val:
        with open(key[k]["file"]) as fh:
            d = json.load(fh)
        out[k] = ([float(x) for x in d["p_tuned"][2:]], [[float(x) for x in r] for r in d["C"]])
    return out


def edge_resid(a, b, k, q):
    """the trapezoid prediction of (B3, C3) from corner k to corner q against q's tuned values (max norm)"""
    (pk, Ck), (pq, Cq) = a, b
    d = (q[0] - k[0], q[1] - k[1])
    return max(abs(pq[i] - pk[i] - sum((Ck[i][j] + Cq[i][j]) / 2 * d[j] for j in (0, 1))) for i in range(len(pk)))


def cells(o):
    d, mut = o["dir"], o.get("mutate")
    rows, worst, ok_all = [], 0.0, True
    for name, gap in GAPS.items():
        grid = os.path.join(d, f"gap{name}", "g_grid.jsonl")
        if not os.path.exists(grid):
            print(f"gap {name}: no grid")
            continue
        extra = [f"--need={os.path.join(o['need'], f'need{name}.txt')}"] if "need" in o else []
        leaves = run_cells(grid, gap, extra)
        t = tuned(grid)
        if mut == "sheet":
            k = (round(float(leaves[0]["A1"]), 9), round(float(leaves[0]["w1"]), 9))
            t[k] = ([t[k][0][0] + 0.068] + t[k][0][1:], t[k][1])
        area = {}
        gworst, nedge = 0.0, 0
        for r in leaves:
            a0, a1, w0, w1 = (round(float(r[x]), 9) for x in ("A0", "A1", "w0", "w1"))
            c = [(a0, w0), (a1, w0), (a1, w1), (a0, w1)]
            res = [edge_resid(t[c[i]], t[c[(i + 1) % 4]], c[i], c[(i + 1) % 4])
                   for i in range(4) if c[i] in t and c[(i + 1) % 4] in t]
            nedge += len(res)
            m = max(res) if res else float("nan")
            gworst = max([gworst] + res)
            area[r["class"]] = area.get(r["class"], 0.0) + (a1 - a0) * (w1 - w0)
            rows.append([name, a0, a1, w0, w1, r["level"], r["winding"], r["max_step_deg"], r["class"],
                         "" if not res else f"{m:.2e}", r["reason"]])
        tot = sum(area.values())
        print(f"gap {name}: area {tot:.4f}: " + ", ".join(f"{k} {v:.4f} ({100 * v / tot:.2f}%)"
                                                          for k, v in sorted(area.items())))
        print(f"gap {name}: sheet test on {nedge} leaf edges, largest residual {gworst:.2e} (bar {SHEET:g}): "
              f"{'PASS' if gworst <= SHEET else 'FAIL'}")
        ok_all &= gworst <= SHEET
        worst = max(worst, gworst)
    if "csv" in o and not mut:
        with open(o["csv"], "w", newline="") as fh:
            out = csv.writer(fh, lineterminator="\n")
            out.writerow("gap,A0,A1,w0,w1,level,winding,max_step_deg,class,sheet_residual,reason".split(","))
            out.writerows(rows)
    note = f" [mutated: {mut}]" if mut else ""
    print(f"SHEETS {'PASS' if ok_all else 'FAIL'}: largest residual {worst:.2e}{note}")
    return 0 if ok_all else 1


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("list", "known", "cells"):
        print(__doc__)
        return 2
    o = opts(argv[1:])
    if argv[0] == "list":
        with open(o["out"], "w") as fh:
            for a, w in base_points(GAPS[o["gap"]] if o["gap"] in GAPS else KNOWN):
                fh.write(f"{a},{w}\n")
        return 0
    return {"known": known, "cells": cells}[argv[0]](o)


if __name__ == "__main__":
    sys.exit(main())
