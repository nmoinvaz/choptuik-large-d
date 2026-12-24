#!/usr/bin/env python3
"""Where did the M = 3 zero of gap_count.py's second area, (A, w/w_inf) = (5.689113, 1.653483), go at M = 5? (#1326) The
winding of r1 at M = 5 over two boxes, with gap_count.py's count and sheet test on tunes at fixed (A, w):
    box 1  A 5.43-5.49 x w/w_inf 1.335-1.395   around the fifth zero at M = 5, (5.455003, 1.362651), which it must count
    box 2  A 5.57-5.81 x w/w_inf 1.53-1.77     around the M = 3 place: a move of up to 0.1 in A and in w stays inside,
                                               and box 1's zero stays outside
D is a folder of raw I1326-win2-gap/ (of choptuik-large-d-raw); D/m5boxN/g_grid.jsonl holds box N's tunes, made from
solver/inner_stokes with third_zero.py points --M=5 --prec=128 --num_tol=1e-24 --num_n=18, at --rho=0.12 for box 1 and
0.10 for box 2 (at 0.12 the integration path runs into a singularity for w >= 1.71). Box 1 is seeded from the records of
raw I1326-dh370/ladder/grid2 and of this run with every point of the list left out of the seed. Box 2's tunes start
from the same point's tune at 0.12 where there is one, else from the nearest valued point (the raw folder's
m5seeded.py). D/m5box2_r012 keeps those tunes at 0.12, w up to 1.68, where both radii must give the same winding.

    python3 gap_count_m5.py need --dir=D --box=1|2 --out=list.txt
        the points the box still asks for, with and without the plant
    python3 solver/inner_stokes/gap_count_m5.py count --dir=D [--csv=solver/inner_stokes/data/gap_count_m5.csv]
                                                  [--mutate=noplant|radii]
        each box: every cell resolved, the windings adding up to the box's and the sheet test passing; box 1 counts one
        zero, in the cell of the located one. Then a factor planted at PLANT[N] must add one zero in the plant's cell.
        --mutate=noplant leaves the factor out: must exit 1. Then box 2's part up to w 1.68 at the two radii: the same
        winding. --mutate=radii multiplies the values at 0.12 by a factor with a zero inside: must exit 1.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gap_count as G  # noqa: E402

G.DEPTH = 5  # next to box 1's zero r1 still turns 69 deg along a fourth-level edge

BOX = {"1": ((5.43, 0.03, 3), (1.335, 0.03, 3)), "2": ((5.57, 0.06, 5), (1.53, 0.03, 9))}
KNOWN = (5.455002685, 1.362650708)            # third_zero.py locate, M = 5 (raw I1326-dh370/ladder/loc5)
PART = ((5.57, 0.06, 5), (1.53, 0.03, 6))     # box 2's part tuned at both radii
# the middle of one of the box's cells, and the w scale that makes the cell square for the planted factor
PLANT = {"1": (5.475, 1.38, 1), "2": (5.72, 1.605, 2)}


def planted(val, n):
    a, w, s = PLANT[n]
    return {k: z * complex(k[0] - a, s * (k[1] - w)) for k, z in val.items()}


def load(d, n):
    return G.read(os.path.join(d, f"m5box{n}", "g_grid.jsonl"))


def two_radii(d, mut):
    """box 2's part tuned at both radii: the two windings and the largest difference of the tuned (B3, C3)"""
    grids = [load(d, n) for n in ("2", "2_r012")]
    vals = [grids[0][1], planted(grids[1][1], "2") if mut == "radii" else grids[1][1]]
    wound = [G.count(v, PART, g[2])[2] for v, g in zip(vals, grids)]
    t, u = (G.tuned(g[0], g[1]) for g in grids)
    diff = [max(abs(x - y) for x, y in zip(t[k][0], u[k][0])) for k in t if k in u]
    good = bool(diff) and wound[0] is not None and wound[0] == wound[1]
    print(f"box 2 up to w {PART[1][0] + PART[1][1] * (PART[1][2] - 1):g}: winds {wound[0]} at xi1 0.10 and {wound[1]} "
          f"at 0.12; tuned (B3, C3) differ by at most {max(diff, default=float('nan')):.1e} on {len(diff)} points: "
          f"{'PASS' if good else 'FAIL'}")
    return good


def need(o):
    n = o["box"]
    want = set(G.base_points(BOX[n]))
    if os.path.exists(os.path.join(o["dir"], f"m5box{n}", "g_grid.jsonl")):
        key, val, why = load(o["dir"], n)
        want = {k for k in want if k not in val}
        for v in (val, planted(val, n)):
            want |= {k for k in G.count(v, BOX[n], why)[1] if k not in key}
    with open(o["out"], "w") as fh:
        fh.writelines(f"{a},{w}\n" for a, w in sorted(want))
    print(f"box {n}: {len(want)} points to tune")
    return 0


def count(o):
    mut, rows, ok_all = o.get("mutate"), [], True
    for n, box in BOX.items():
        key, val, why = load(o["dir"], n)
        leaves, _, whole = G.count(val, box, why)
        t = G.tuned(key, val)
        worst, nedge = 0.0, 0
        for a0, a1, w0, w1, lev, wd, s, pts, cl, reason in leaves:
            res = [G.edge_resid(t[pts[i]], t[pts[(i + 1) % len(pts)]], pts[i], pts[(i + 1) % len(pts)])
                   for i in range(len(pts))]
            nedge += len(res)
            worst = max([worst] + res)
            rows.append([n, a0, a1, w0, w1, lev, "" if wd is None else wd, "" if s is None else round(s, 1),
                         len(pts), cl, f"{max(res):.2e}" if res else "", reason])
        zc = [r for r in leaves if r[8] == "ZERO"]
        left = sum(r[8] in ("REFINE", "INCOMPLETE") for r in leaves)
        wsum = sum(r[5] or 0 for r in leaves)
        ok = nedge > 0 and not left and whole == wsum and worst <= G.SHEET
        if n == "1":
            ok = ok and whole == 1 and len(zc) == 1 and zc[0][5] == 1 and G.holds(zc[0], KNOWN)
        print(f"box {n}: {len(val)} valued of {len(key)}, {len(leaves)} cells, {left} not resolved, {len(zc)} ZERO, "
              f"windings add to {wsum}, the boundary winds {whole}, sheet residual {worst:.2e} on {nedge} steps: "
              f"{'PASS' if ok else 'FAIL'}")
        for r in zc:
            print(f"box {n}:    ZERO cell A {r[0]}-{r[1]}, w {r[2]}-{r[3]}: winding {r[5]:+d}, largest step "
                  f"{r[6]:.1f} deg")
        pv = val if mut == "noplant" else planted(val, n)
        leaves2, _, whole2 = G.count(pv, box, why)
        at = [r for r in leaves2 if r[8] == "ZERO" and G.holds(r, PLANT[n][:2])]
        ok2 = whole is not None and whole2 == whole + 1 and len(at) == 1 and at[0][5] == 1
        print(f"box {n}: planted at {PLANT[n][:2]}: the boundary winds {whole2}, {len(at)} ZERO cell(s) holding "
              f"the plant: {'PASS' if ok2 else 'FAIL'}")
        ok_all &= ok and ok2
    ok_all &= two_radii(o["dir"], mut)
    if "csv" in o and not mut:
        with open(o["csv"], "w", newline="") as fh:
            out = csv.writer(fh, lineterminator="\n")
            out.writerow("box,A0,A1,w0,w1,level,winding,max_step_deg,boundary_points,class,sheet_residual,reason"
                         .split(","))
            out.writerows(rows)
    print(f"M5 {'PASS' if ok_all else 'FAIL'}" + (f" [mutated: {mut}]" if mut else ""))
    return 0 if ok_all else 1


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("need", "count"):
        print(__doc__)
        return 2
    o = G.opts(argv[1:])
    return {"need": need, "count": count}[argv[0]](o)


if __name__ == "__main__":
    sys.exit(main())
