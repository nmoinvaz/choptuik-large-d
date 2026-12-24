#!/usr/bin/env python3
"""Is there a zero of the selection rule off the ladder? (#1326) The count at D = infinity, M = 3, of the areas no
count had covered, with third_zero.py's tuned r1 (128 bits, Taylor order 20, local tolerance 1e-22):
    gap1  A 1.65-3.95 x w/w_inf 1.05-1.80        gap2  A 5.45-7.05 x w/w_inf 1.00-2.20
    gap3  A 0.25-1.65 x w/w_inf 1.05-2.55        gap4  A 1.65-3.95 x w/w_inf 1.80-2.50
    gap5  A 3.95-5.55 x w/w_inf 1.45-2.45        gap6  A 3.95-5.55 x w/w_inf 0.30-1.10
    gap7  A 0.25-1.65 x w/w_inf 2.55-3.55        gap8  A 1.65-3.95 x w/w_inf 2.55-3.55
    gap9  A 3.95-7.05 x w/w_inf 2.55-3.55        gap10 A 5.55-7.15 x w/w_inf 0.30-1.10
    gap11 A 2.45-3.95 x w/w_inf 0.30-1.10
D is a folder of the raw-data repository, or several joined by commas for `cells`: I1326-win2-gap (gaps 1, 2),
I1326-weak-sprite/areas34 (3, 4), /a6 (6), /a9 (11), I1326-surface-count/count (5, 10), I1326-highfreq-sprite
(7, 8, 9). D/gapN holds gap N's g_grid.jsonl and its records (unpack each pts.tar.xz of I1326-weak-sprite in its
folder), D/known the known-answer box. A gap without a grid in D is left out.

Radius: xi1 0.12, as the count before, and 0.15 for gaps 2 and 10. The zeros of the full system do not depend on xi1,
the sheet S3 = 0 off them does: at 0.12 it carries at large A a part that alternates between columns 0.1 apart (A
6.45-7.05, w 1.4: C3 up to 6e-4 off the values at 0.15, which run smoothly). In gap 10 |r1| above A = 6 is 1e-25 to
1e-23 at 0.12 and the sheet test's median residual is 85 times that at 0.15.

A grid D/gapN/g_grid.jsonl is made from solver/inner_stokes with
    python3 third_zero.py points --grid=seed.jsonl --grid=D/gapN/g_grid.jsonl --list=D/gapN/list.txt \
        --out=D/gapN/g_grid.jsonl --dir=D/gapN/pts --M=3 --h_lin=1e30 --prec=128 --num_tol=1e-22 --num_n=20
    (gaps 2 and 10: --rho=0.15 too)
where seed.jsonl holds the stored count's records, list.txt is from `list`, and then from `cells --need` until no
midpoint is new. Gap 2's run stopped short of that (the raw folder's gap2_more.py and run3.sh made its lists): no tune
in A >= 6.4 with w >= 1.775, where the path to xi1 = 0.15 runs into a singularity; after three midpoint rounds, more
midpoints only at A <= 6.05. The cells left open are INCOMPLETE or REFINE in the table. The two tables, from the
repository root:
    python3 solver/inner_stokes/gap_count.py cells --dir=D1,D2,... --csv=solver/inner_stokes/data/gap_count_cells.csv
    python3 solver/inner_stokes/gap_count.py zeros --dir=D --csv=solver/inner_stokes/data/gap_count_zeros.csv

    python3 gap_count.py list --gap=1|...|11 --out=list.txt      the base grid's points
    python3 gap_count.py selftest [--mutate=corners]
        the count on a planted analytic map through the same code, its points added as the cells ask: two zeros, one
        0.0036 above an edge. Exit 0 iff the two ZERO cells hold the two zeros and the windings add up to the box's.
        --mutate=corners judges each cell by its four corners only, with a ZERO cell's step up to 170 deg
        (third_zero.py cells' rule): it must exit 1.
    python3 gap_count.py known --dir=D/known [--need=list.txt] [--mutate=noplant|nozero|place]
        the box A 3.70-3.85 x w 1.10-1.20 around the second zero: one ZERO cell, holding the stored zero; with a factor
        planted at PLANT, two, one of them holding the plant; the located zero against hier.py's stored one. Exit 0 iff
        all hold. noplant leaves the plant out, nozero moves the box off the zero's cell, place moves the stored zeros
        by 1e-4: each must exit 1. --need=FILE only writes the midpoints the two counts still ask for.
    python3 gap_count.py cells --dir=D [--csv=FILE] [--need=DIR] [--mutate=sheet]
        the count on each gap's grid. A cell's boundary is every tuned point on its four edges, a neighbor's midpoints
        included, so the leaf cells' windings add up to the box's (checked). CLEAR: winding 0 and no boundary phase step
        above 60 deg. ZERO: winding not 0 and no step above 120 deg. REFINE: else, split in four down to 4 levels.
        INCOMPLETE: a corner has no value. Then the area of each class, and the sheet test on every leaf's boundary:
        consecutive points' tuned (B3, C3) must be each other's prediction, |p_q - p_k - (C_k + C_q)/2 (dA, dw)| at
        most SHEET (two roots of S3 = 0 at one point differ by 0.034 or more in F3, 0.068 in (B3, C3):
        notes/DIRECTION_REVIEW.md 2.3). --mutate=sheet moves one point's B3 by 0.068: must exit 1. --need=DIR writes
        the midpoints still to compute, DIR/needN.txt. Exit 0 iff there is an area with a grid, and each such area has
        a valued cell, passes the sheet test and has windings that add up.
    python3 gap_count.py plant --dir=D --gap=N --at=A0,w0 [--need=file] [--mutate=noplant|corners]
        cells' count of gap N with a zero of winding +1 planted at (A0, w0): exit 0 iff there is one ZERO cell, it
        holds the plant with winding +1, the leaf windings and the box's boundary both give 1, and nothing is left
        unresolved. --mutate=noplant leaves the factor out: must exit 1. --mutate=corners judges each cell by its four
        corners (third_zero.py cells' rule), which counts a plant near an edge of a finer neighbor twice: must exit 1
        there. --need=FILE writes the midpoints the count still asks for.
    python3 gap_count.py join --dir=D --stored=S [--mutate=sheet]
        the sheet test across to what was there before: every valued point of a gap against every point of the stored
        count's grids (S: raw I1326-mm5/zeros7/final/full) within one base cell of it, and the located M = 3 known zero
        in D/anchor (its tuned B3, C3 against certify_M.START[3]). --mutate=sheet moves every gap point's B3 by 0.068:
        must exit 1.
    python3 gap_count.py zeros --dir=D [--csv=FILE] [--todo=file]
        one row per ZERO cell and radius, with the zero third_zero.py locate found (D/gapN/zero_*) and the nearest
        zero of the ladder's table. --todo=FILE writes "gap A w record" for the ZERO cells without a located zero.
    python3 gap_count.py radii --dir=D --gap=N --other=D2 [--mutate=plant|same]
        gap N against D2/g_grid.jsonl, the same box tuned at another radius. On every base cell with all four corners
        valued at both and no boundary phase step above 120 deg in either, the two windings must agree. Then, for each
        A of the base grid, the largest and the median difference of the tuned (B3, C3) over the points valued at both.
        Exit 1 too if the two grids share a radius. plant multiplies D2's r1 by a zero at PLANT2, same reads gap N's
        own grid as D2: each must exit 1.
    python3 gap_count.py plant --dir=D [--gaps=7,8] [--need=DIR] [--mutate=noplant]
        one zero planted at the centre of a base cell near the middle of each gap with a grid in D (r1 times
        (A - A0) + i (w - w0)): it must be one more ZERO cell, holding the plant with winding +1, no cell unresolved,
        the leaf windings adding to the box's. --need=DIR writes the midpoints the planted count still asks for,
        DIR/needN.txt, and nothing else (the plant makes cells REFINE that the real values left CLEAR).
        --mutate=noplant counts the unplanted values: must exit 1.
    python3 gap_count.py noise --dir=D [--list] [--mutate=noise]
        r1 at points re-tuned at 192 bits, order 30, local tolerance 1e-30 (third_zero.py tune --out=D/gapN/noise/*.json
        --from=the point's own record) against the grid's: |dr1| / |r1| at most NOISE. --list prints "gap A w record" of
        each grid's four corners and the middle of its far side. --mutate=noise adds 1e-2 |r1| to each re-tune: exit 1.
"""
import cmath
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import third_zero as T  # noqa: E402

GAPS = {"1": ((1.65, 0.1, 24), (1.05, 0.05, 16)), "2": ((5.45, 0.1, 17), (1.00, 0.05, 25)),
        "3": ((0.25, 0.1, 15), (1.05, 0.1, 16)), "4": ((1.65, 0.1, 24), (1.80, 0.1, 8)),
        "5": ((3.95, 0.1, 17), (1.45, 0.1, 11)), "6": ((3.95, 0.1, 17), (0.30, 0.1, 9)),
        "7": ((0.25, 0.1, 15), (2.55, 0.1, 11)), "8": ((1.65, 0.1, 24), (2.55, 0.1, 11)),
        "9": ((3.95, 0.1, 32), (2.55, 0.1, 11)), "10": ((5.55, 0.1, 17), (0.30, 0.1, 9)),
        "11": ((2.45, 0.1, 16), (0.30, 0.1, 9))}
KNOWN = ((3.70, 0.05, 4), (1.10, 0.025, 5))
ZERO2 = (3.770594553, 1.128592497)         # hier.py, xi1 0.2 (data/second_zeros_by_M.csv)
ZERO2_B = (3.770595534, 1.128593739)       # hier.py, xi1 0.15
PLANT = (3.8285, 1.1861)
PLANT2 = (6.0, 1.925)          # the middle of a gap 2 base cell where r1 turns under 6 deg a side at both radii
SHEET = 5e-3
CLEAR, ZMAX, DEPTH = 60.0, 120.0, 4
SELF = ((3.7706, 1.1286), (3.825, 1.1875))     # the selftest's planted zeros
LADDER = ((2.7265, 1.0156), (3.7706, 1.1286), (4.3242, 1.1263), (5.0036, 1.4037))      # solutions 1-4 at M = 3
KNOWN1 = (0.14441947847113112, 0.011087425888287268)     # B3, C3 of the known zero (certify_M.START[3])
NOISE = 1e-3


def opts(argv):
    return dict((a[2:].split("=", 1) + [True])[:2] for a in argv if a.startswith("--"))


def axis_args(gap):
    (a0, da, na), (w0, dw, nw) = gap
    return f"--A={a0},{da},{na}", f"--w={w0},{dw},{nw}"


def base_points(gap):
    (a0, da, na), (w0, dw, nw) = gap
    return [(round(a0 + i * da, 9), round(w0 + j * dw, 9)) for i in range(na) for j in range(nw)]


def r9(x):
    return round(x, 9)


def boundary(ix, a0, a1, w0, w1):
    """the points of ix = (A's by w, w's by A) on the cell's edges, counterclockwise from (a0, w0)"""
    byw, bya = ix
    return ([(a, w0) for a in byw.get(w0, []) if a0 <= a <= a1] + [(a1, w) for w in bya.get(a1, []) if w0 < w < w1]
            + [(a, w1) for a in reversed(byw.get(w1, [])) if a0 <= a <= a1]
            + [(a0, w) for w in reversed(bya.get(a0, [])) if w0 < w < w1])


def winding(val, pts):
    """(winding number of val's phase along the closed path pts, largest step in degrees)"""
    st = [T.W.dphi(val[pts[i]], val[pts[(i + 1) % len(pts)]]) for i in range(len(pts))]
    return round(sum(st) / (2 * math.pi)), math.degrees(max(abs(x) for x in st))


def index(val):
    byw, bya = {}, {}
    for a, w in sorted(val):
        byw.setdefault(w, []).append(a)
        bya.setdefault(a, []).append(w)
    return byw, bya


def count(val, gap, why={}, corners_only=False):
    """the quadtree count of the gap's box on the valued points val: (leaves, midpoints still needed, the box's
    winding or None). A leaf is (a0, a1, w0, w1, level, winding, step, boundary points, class, reason)"""
    (a0, da, na), (w0, dw, nw) = gap
    ix = index(val)
    zmax = 170.0 if corners_only else ZMAX
    leaves, need = [], set()

    def walk(x0, x1, y0, y1, lev):
        c = [(r9(x0), r9(y0)), (r9(x1), r9(y0)), (r9(x1), r9(y1)), (r9(x0), r9(y1))]
        bad = [f"({k[0]}, {k[1]}): {why.get(k, 'missing')}" for k in c if k not in val]
        if bad:
            leaves.append((c[0][0], c[1][0], c[0][1], c[2][1], lev, None, None, [], "INCOMPLETE", "; ".join(bad)))
            return
        pts = c if corners_only else boundary(ix, c[0][0], c[1][0], c[0][1], c[2][1])
        wd, s = winding(val, pts)
        cl = "CLEAR" if not wd and s <= CLEAR else "ZERO" if wd and s <= zmax else "REFINE"
        reason = ""
        if cl == "REFINE" and lev < DEPTH:
            xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
            mids = [(r9(xm), r9(y0)), (r9(x1), r9(ym)), (r9(xm), r9(y1)), (r9(x0), r9(ym)), (r9(xm), r9(ym))]
            need.update(k for k in mids if k not in val)
            if any(k in val for k in mids):
                for p0, p1 in ((x0, xm), (xm, x1)):
                    for q0, q1 in ((y0, ym), (ym, y1)):
                        walk(p0, p1, q0, q1, lev + 1)
                return
            reason = "no midpoint valued"
        elif cl == "REFINE":
            reason = "depth limit"
        leaves.append((c[0][0], c[1][0], c[0][1], c[2][1], lev, wd, s, pts, cl, reason))

    for i in range(na - 1):
        for j in range(nw - 1):
            walk(a0 + i * da, a0 + (i + 1) * da, w0 + j * dw, w0 + (j + 1) * dw, 0)
    ring = boundary(ix, r9(a0), r9(a0 + (na - 1) * da), r9(w0), r9(w0 + (nw - 1) * dw))
    whole = winding(val, ring)[0] if ring and all(r[8] != "INCOMPLETE" for r in leaves) else None
    return leaves, need, whole


def planted(val, at, wt=2):
    return {k: z * complex(k[0] - at[0], wt * (k[1] - at[1])) for k, z in val.items()}


def holds(r, p):
    return r[0] <= p[0] <= r[1] and r[2] <= p[1] <= r[3]


def selftest(o):
    def f(k):
        v = cmath.exp(1j * 14 * k[0])
        for a, w in SELF:
            v *= complex(k[0] - a, 2 * (k[1] - w))
        return v
    corners = o.get("mutate") == "corners"
    val = {k: f(k) for k in base_points(KNOWN)}
    while True:
        leaves, need, whole = count(val, KNOWN, corners_only=corners)
        if not need - set(val):
            break
        val.update({k: f(k) for k in need})
    zc = [r for r in leaves if r[8] == "ZERO"]
    tot = sum(r[5] or 0 for r in leaves)
    ok = (len(zc) == 2 and all(sum(holds(r, z) for r in zc) == 1 for z in SELF) and tot == whole == 2
          and not any(r[8] == "REFINE" for r in leaves))
    note = f" [mutated: {o['mutate']}]" if corners else ""
    print(f"selftest: {len(val)} points, {len(leaves)} leaves, {len(zc)} ZERO cells, windings add to {tot}, box "
          f"{whole}: {'PASS' if ok else 'FAIL'}{note}")
    return 0 if ok else 1


def located(d):
    """the last (A, w) of a third_zero.py locate run and its |r1|"""
    with open(os.path.join(d, "locate.jsonl")) as fh:
        last = [json.loads(line) for line in fh][-1]
    f = T.local_record(last["file"], os.path.join(d, "locate.jsonl"))
    return (last["A"], last["w"]), abs(complex(*map(float, last["r1"]))), f


def read(grid):
    """the grid's records and values, a point being valued under third_zero's own rules"""
    return T.read_points([grid], {})


def known(o):
    d, mut = o["dir"], o.get("mutate")
    _, val, why = read(os.path.join(d, "g_grid.jsonl"))
    if "need" in o:
        want = set()
        for v in (val, planted(val, PLANT)):
            want |= count(v, KNOWN, why)[1]
        with open(o["need"], "w") as fh:
            fh.writelines(f"{a},{w}\n" for a, w in sorted(want))
        return 0
    gap = ((3.70, 0.05, 2), KNOWN[1]) if mut == "nozero" else KNOWN      # nozero: A 3.70-3.75 only
    leaves, _, whole = count(val, gap, why)
    plain = [r for r in leaves if r[8] == "ZERO"]
    left = sum(r[8] in ("REFINE", "INCOMPLETE") for r in leaves)
    ok = len(plain) == 1 and holds(plain[0], ZERO2) and abs(plain[0][5]) == 1 and not left and whole == plain[0][5]
    print(f"plain: {len(leaves)} leaves, {len(plain)} ZERO cell(s), winding {[r[5] for r in plain]}, box {whole}, "
          f"{left} unresolved, holds the stored zero: {bool(plain) and holds(plain[0], ZERO2)}: "
          f"{'PASS' if ok else 'FAIL'}")
    pv = val if mut == "noplant" else planted(val, PLANT)
    leaves2, _, whole2 = count(pv, gap, why)
    zc = [r for r in leaves2 if r[8] == "ZERO"]
    at = [r for r in zc if holds(r, PLANT)]
    ok2 = len(zc) == len(plain) + 1 and len(at) == 1 and at[0][5] == 1 and whole2 == sum(r[5] or 0 for r in leaves2)
    print(f"planted at {PLANT}: {len(zc)} ZERO cells, {len(at)} holding the plant, winding {[r[5] for r in at]}, box "
          f"{whole2}: {'PASS' if ok2 else 'FAIL'}")
    ok3 = True
    shift = 1e-4 if mut == "place" else 0
    for sub in sorted(x for x in os.listdir(d) if x.startswith("locate")):
        z, r1, _ = located(os.path.join(d, sub))
        e1, e2 = (max(abs(z[0] - s[0] - shift), abs(z[1] - s[1])) for s in (ZERO2, ZERO2_B))
        good = min(e1, e2) <= 2e-6
        ok3 &= good
        print(f"{sub}: A {z[0]:.10f}, w {z[1]:.10f}, |r1| {r1:.2e}; from hier.py's zero at xi1 0.2 {e1:.1e}, at 0.15 "
              f"{e2:.1e} (bar 2e-6 to the nearer: {'PASS' if good else 'FAIL'})")
    good = ok and ok2 and ok3
    print(f"KNOWN {'PASS' if good else 'FAIL'}" + (f" [mutated: {mut}]" if mut else ""))
    return 0 if good else 1


def plant_at(gap):
    """the centre of the base cell nearest the middle of the gap's box"""
    (a0, da, na), (w0, dw, nw) = gap
    return r9(a0 + (na // 2 - 0.5) * da), r9(w0 + (nw // 2 - 0.5) * dw)


def plant_middle(o):
    """one zero planted at the centre of a base cell near the middle of each gap with a grid in --dir (or of --gaps):
    r1 times (A - A0) + i (w - w0), as third_zero.py cells --plant does. The count must show one more ZERO cell, holding
    the plant with winding +1, the leaf windings adding up to the box's. --mutate=noplant counts the unplanted values
    as if planted: must exit 1."""
    d, mut = o["dir"], o.get("mutate")
    names = o["gaps"].split(",") if "gaps" in o else list(GAPS)
    ok, n = True, 0
    for name in names:
        grid = os.path.join(d, f"gap{name}", "g_grid.jsonl")
        if not os.path.exists(grid):
            continue
        gap = GAPS[name]
        _, val, why = read(grid)
        at = plant_at(gap)
        leaves, _, whole = count(val, gap, why)
        plain = [r for r in leaves if r[8] == "ZERO"]
        pv = val if mut == "noplant" else planted(val, at, 1)
        leaves2, need2, whole2 = count(pv, gap, why)
        if "need" in o:
            with open(os.path.join(o["need"], f"need{name}.txt"), "w") as fh:
                fh.writelines(f"{a},{w}\n" for a, w in sorted(need2 - set(val)))
            continue
        zc = [r for r in leaves2 if r[8] == "ZERO"]
        here = [r for r in zc if holds(r, at)]
        left = sum(r[8] in ("REFINE", "INCOMPLETE") for r in leaves2)
        good = (len(zc) == len(plain) + 1 and len(here) == 1 and here[0][5] == 1 and not left
                and whole2 == sum(r[5] or 0 for r in leaves2))
        ok &= good
        n += 1
        print(f"gap {name}: plant at {at}: {len(plain)} ZERO cells before, {len(zc)} after, {len(here)} holding the "
              f"plant (winding {[r[5] for r in here]}), {left} unresolved, box {whole2}: {'PASS' if good else 'FAIL'}")
    if "need" in o:
        return 0
    ok &= n > 0
    print(f"PLANT {'PASS' if ok else 'FAIL'}" + (f" [mutated: {mut}]" if mut else ""))
    return 0 if ok else 1


def tuned(key, val):
    """{(A, w): ((B3, C3), C)} of the valued points, C the tilt d(B3, C3)/d(A, w)"""
    out = {}
    for k in val:
        with open(key[k]["file"]) as fh:
            d = json.load(fh)
        out[k] = ([float(x) for x in d["p_tuned"][2:]], [[float(x) for x in r] for r in d["C"]])
    return out


def edge_resid(a, b, k, q):
    """the trapezoid prediction of (B3, C3) from point k to point q against q's tuned values (max norm)"""
    (pk, Ck), (pq, Cq) = a, b
    d = (q[0] - k[0], q[1] - k[1])
    return max(abs(pq[i] - pk[i] - sum((Ck[i][j] + Cq[i][j]) / 2 * d[j] for j in (0, 1))) for i in range(len(pk)))


def grid_of(d, name):
    """gap N's grid in the first of the folders D1,D2,... that has one"""
    files = [os.path.join(x, f"gap{name}", "g_grid.jsonl") for x in d.split(",")]
    return next((f for f in files if os.path.exists(f)), None)


def cells(o):
    d, mut = o["dir"], o.get("mutate")
    rows, worst, ok_all, areas = [], 0.0, True, 0
    for name, gap in GAPS.items():
        grid = grid_of(d, name)
        if not grid:
            print(f"gap {name}: no grid")
            continue
        areas += 1
        key, val, why = read(grid)
        leaves, need, whole = count(val, gap, why)
        if "need" in o:
            with open(os.path.join(o["need"], f"need{name}.txt"), "w") as fh:
                fh.writelines(f"{a},{w}\n" for a, w in sorted(need))
        t = tuned(key, val)
        print(f"gap {name}: xi1 {', '.join(sorted(radius_of(key, val)))}")
        k = next((r[7][0] for r in leaves if r[7]), None)        # a point on a counted cell's boundary
        if mut == "sheet" and k:
            t[k] = ([t[k][0][0] + 0.068] + t[k][0][1:], t[k][1])
        area, gworst, nedge = {}, 0.0, 0
        for a0, a1, w0, w1, lev, wd, s, pts, cl, reason in leaves:
            res = [edge_resid(t[pts[i]], t[pts[(i + 1) % len(pts)]], pts[i], pts[(i + 1) % len(pts)])
                   for i in range(len(pts))]
            nedge += len(res)
            gworst = max([gworst] + res)
            area[cl] = area.get(cl, 0.0) + (a1 - a0) * (w1 - w0)
            rows.append([name, a0, a1, w0, w1, lev, "" if wd is None else wd, "" if s is None else round(s, 1),
                         len(pts), cl, f"{max(res):.2e}" if res else "", reason])
        tot, wsum = sum(area.values()), sum(r[5] or 0 for r in leaves)
        shares = ", ".join(f"{k} {v:.4f} ({100 * v / tot:.2f}%)" for k, v in sorted(area.items()))
        print(f"gap {name}: {len(key)} points, {len(val)} valued, {len(leaves)} leaves, "
              f"{len(need - set(val))} midpoints not valued; area {tot:.4f}: {shares}")
        for r in leaves:
            if r[8] == "ZERO":
                print(f"gap {name}:    ZERO cell A {r[0]}-{r[1]}, w {r[2]}-{r[3]}: winding {r[5]:+d}, largest step "
                      f"{r[6]:.1f} deg")
        adds = whole is None or whole == wsum
        print(f"gap {name}: leaf windings add to {wsum}, the box's boundary winds {whole}"
              f"{'' if adds else ': FAIL'}")
        good = nedge > 0 and gworst <= SHEET
        print(f"gap {name}: sheet test on {nedge} boundary steps, largest residual {gworst:.2e} (bar {SHEET:g}): "
              f"{'PASS' if good else 'FAIL'}")
        ok_all &= good and adds
        worst = max(worst, gworst)
    if "csv" in o and not mut:
        with open(o["csv"], "w", newline="") as fh:
            out = csv.writer(fh, lineterminator="\n")
            out.writerow("gap,A0,A1,w0,w1,level,winding,max_step_deg,boundary_points,class,sheet_residual,reason"
                         .split(","))
            out.writerows(rows)
    ok_all &= areas > 0
    note = f" [mutated: {mut}]" if mut else ""
    print(f"CELLS {'PASS' if ok_all else 'FAIL'}: largest sheet residual {worst:.2e}{note}")
    return 0 if ok_all else 1


def radius_of(key, val):
    out = set()
    for k in val:
        with open(key[k]["file"]) as fh:
            out.add(str(json.load(fh)["path"][2]))
    return out


def radii(o):
    mut, gap = o.get("mutate"), GAPS[o["gap"]]
    grid = os.path.join(o["dir"], f"gap{o['gap']}", "g_grid.jsonl")
    key, val, _ = read(grid)
    okey, oval, _ = read(grid if mut == "same" else os.path.join(o["other"], "g_grid.jsonl"))
    r1, r2 = radius_of(key, val), radius_of(okey, oval)
    print(f"gap {o['gap']}: xi1 {', '.join(sorted(r1))} ({len(val)} valued) against xi1 {', '.join(sorted(r2))} "
          f"({len(oval)} valued)")
    if mut == "plant":
        oval = planted(oval, PLANT2)
    ix, ox = index(val), index(oval)
    (a0, da, na), (w0, dw, nw) = gap
    both, coarse, differ, wound = 0, 0, [], 0
    for i in range(na - 1):
        for j in range(nw - 1):
            box = (r9(a0 + i * da), r9(a0 + (i + 1) * da), r9(w0 + j * dw), r9(w0 + (j + 1) * dw))
            c = [(box[0], box[2]), (box[1], box[2]), (box[1], box[3]), (box[0], box[3])]
            if not all(k in val and k in oval for k in c):
                continue
            wd, s = winding(val, boundary(ix, *box))
            owd, os_ = winding(oval, boundary(ox, *box))
            if max(s, os_) > ZMAX:
                coarse += 1
                continue
            both += 1
            wound += wd != 0
            if wd != owd:
                differ.append((box, wd, owd))
    for box, wd, owd in differ:
        print(f"   windings differ: A {box[0]}-{box[1]}, w {box[2]}-{box[3]}: {wd:+d} and {owd:+d}")
    print(f"{both} base cells compared, {wound} of them winding, {coarse} left out for a step above {ZMAX:g} deg, "
          f"{len(differ)} with different windings")
    t, ot = tuned(key, val), tuned(okey, oval)
    print("A,points,max_diff_B3C3,median_diff,w_at_max")
    for i in range(na):
        a = r9(a0 + i * da)
        d = sorted((max(abs(x - y) for x, y in zip(t[k][0], ot[k][0])), k[1]) for k in t if k in ot and k[0] == a)
        if d:
            print(f"{a},{len(d)},{d[-1][0]:.1e},{d[len(d) // 2][0]:.1e},{d[-1][1]}")
    good = both > 0 and not differ and not r1 & r2
    print(f"RADII {'PASS' if good else 'FAIL'}" + (f" [mutated: {mut}]" if mut else ""))
    return 0 if good else 1


def plant_one(o):
    mut = o.get("mutate")
    at = tuple(float(x) for x in o["at"].split(","))
    gap = GAPS[o["gap"]]
    _, val, why = read(os.path.join(o["dir"], f"gap{o['gap']}", "g_grid.jsonl"))
    pv = val if mut == "noplant" else planted(val, at)
    leaves, need, whole = count(pv, gap, why, corners_only=mut == "corners")
    if "need" in o:
        with open(o["need"], "w") as fh:
            fh.writelines(f"{a},{w}\n" for a, w in sorted(need - set(val)))
    zc = [r for r in leaves if r[8] == "ZERO"]
    tot = sum(r[5] or 0 for r in leaves)
    left = sum(r[8] in ("REFINE", "INCOMPLETE") for r in leaves)
    ok = len(zc) == 1 and holds(zc[0], at) and zc[0][5] == 1 and tot == whole == 1 and not left
    for r in zc:
        print(f"   ZERO cell A {r[0]}-{r[1]}, w {r[2]}-{r[3]}: winding {r[5]:+d}, largest step {r[6]:.1f} deg")
    note = f" [mutated: {mut}]" if mut else ""
    print(f"PLANT {'PASS' if ok else 'FAIL'}: gap {o['gap']} at {at}: {len(zc)} ZERO cell(s), leaf windings {tot}, box "
          f"{whole}, {left} unresolved, {len(need - set(val))} midpoints not valued{note}")
    return 0 if ok else 1


def plant(o):
    return plant_one(o) if "at" in o else plant_middle(o)


def grids(d):
    return [(n, g, os.path.join(d, f"gap{n}", "g_grid.jsonl")) for n, g in GAPS.items()
            if os.path.exists(os.path.join(d, f"gap{n}", "g_grid.jsonl"))]


def join(o):
    mut = o.get("mutate")
    stored = [os.path.join(o["stored"], f"{g}_grid.jsonl") for g in ("c", "r", "n")]
    skey, sval, _ = T.read_points(stored, {})
    st = tuned(skey, sval)
    ok, seen = True, 0
    for name, gap, grid in grids(o["dir"]):
        key, val, _ = read(grid)
        t = tuned(key, val)
        if mut == "sheet":
            t = {k: ([v[0][0] + 0.068] + v[0][1:], v[1]) for k, v in t.items()}
        (_, da, _), (_, dw, _) = gap
        res = [edge_resid(st[s], t[k], s, k) for k in t for s in st
               if abs(s[0] - k[0]) <= da + 1e-9 and abs(s[1] - k[1]) <= dw + 1e-9]
        if not res:
            print(f"gap {name}: no stored point within a base cell")
            continue
        seen += len(res)
        good = max(res) <= SHEET
        ok &= good
        print(f"gap {name} against the stored count: {len(res)} pairs, largest residual {max(res):.2e} "
              f"(bar {SHEET:g}): {'PASS' if good else 'FAIL'}")
    d = os.path.join(o["dir"], "anchor")
    z, r1, f = located(d)
    with open(f) as fh:
        p = [float(x) for x in json.load(fh)["p_tuned"][2:]]
    if mut == "sheet":
        p = [p[0] + 0.068] + p[1:]
    off = max(abs(a - b) for a, b in zip(p, KNOWN1))
    good = off <= 1e-6 and max(abs(z[0] - LADDER[0][0]), abs(z[1] - LADDER[0][1])) <= 1e-3
    ok &= good
    print(f"known zero from a gap record: A {z[0]:.10f}, w {z[1]:.10f}, |r1| {r1:.2e}; tuned B3, C3 off certify_M's by "
          f"{off:.1e} (bar 1e-6): {'PASS' if good else 'FAIL'}")
    ok &= seen > 0
    print(f"JOIN {'PASS' if ok else 'FAIL'}" + (" [mutated: sheet]" if mut else ""))
    return 0 if ok else 1


def zeros(o):
    d, rows, todo = o["dir"], [], []
    for name, gap, grid in grids(d):
        key, val, why = read(grid)
        leaves, _, _ = count(val, gap, why)
        gdir = os.path.dirname(grid)
        found = []
        for sub in sorted(x for x in os.listdir(gdir) if x.startswith("zero_")):
            z, r1, f = located(os.path.join(gdir, sub))
            with open(f) as fh:
                rec = json.load(fh)
            found.append((z, r1, str(rec["path"][2]), sub))
        for r in leaves:
            if r[8] != "ZERO":
                continue
            here = [x for x in found if holds(r, x[0])]
            if not here:
                c = ((r[0] + r[1]) / 2, (r[2] + r[3]) / 2)
                near = min(val, key=lambda k: ((k[0] - c[0]) / 0.1) ** 2 + ((k[1] - c[1]) / 0.05) ** 2)
                todo.append(f"{name} {c[0]:.6f} {c[1]:.6f} {key[near]['file'].replace(chr(92), '/')}")
                rows.append([name, r[0], r[1], r[2], r[3], r[5], "", "", "", "", "", "", "not located"])
            for z, r1, rho, sub in here:
                dist, i = min((math.hypot(z[0] - a, z[1] - w), i + 1) for i, (a, w) in enumerate(LADDER))
                rows.append([name, r[0], r[1], r[2], r[3], r[5], rho, f"{z[0]:.10f}", f"{z[1]:.10f}", f"{r1:.1e}",
                             i, f"{dist:.2e}", f"solution {i}" if dist < 1e-3 else "not in the table"])
    head = "gap,A0,A1,w0,w1,winding,xi1,A,w_over_winf,abs_r1,nearest_solution,distance,which".split(",")
    for r in rows:
        print(",".join(map(str, r)))
    print(f"{len(rows)} rows, {len(todo)} ZERO cells to locate")
    if "todo" in o:
        with open(o["todo"], "w") as fh:
            fh.writelines(line + "\n" for line in todo)
    if "csv" in o:
        with open(o["csv"], "w", newline="") as fh:
            out = csv.writer(fh, lineterminator="\n")
            out.writerow(head)
            out.writerows(rows)
    return 0


def noise(o):
    ok, worst, n = True, 0.0, 0
    for name, ((a0, da, na), (w0, dw, nw)), grid in grids(o["dir"]):
        key, val, _ = read(grid)
        if "list" in o:
            a1, w1 = r9(a0 + (na - 1) * da), r9(w0 + (nw - 1) * dw)
            for c in ((a0, w0), (a1, w0), (a0, w1), (a1, w1), (a1, r9(w0 + (nw // 2) * dw))):
                if c in val:
                    print(f"{name} {c[0]} {c[1]} {key[c]['file'].replace(chr(92), '/')}")
            continue
        nd = os.path.join(os.path.dirname(grid), "noise")
        for f in sorted(x for x in os.listdir(nd) if x.endswith(".json")) if os.path.isdir(nd) else []:
            with open(os.path.join(nd, f)) as fh:
                d = json.load(fh)
            k = (r9(float(d["A"])), r9(float(d["w"])))
            z0, z1 = val[k], complex(float(d["r1"][0]), float(d["r1"][1]))
            if o.get("mutate") == "noise":
                z1 += 1e-2 * abs(z0)
            rel = abs(z1 - z0) / abs(z0)
            good = d["status"] == "converged" and d["prec"] == 192 and rel <= NOISE
            ok &= good
            worst, n = max(worst, rel), n + 1
            print(f"gap {name} A {k[0]} w {k[1]}: |r1| {abs(z0):.3e}, at 192 bits |dr1|/|r1| {rel:.2e} "
                  f"(bar {NOISE:g}): {'PASS' if good else 'FAIL'}")
    if "list" in o:
        return 0
    ok &= n > 0
    note = " [mutated: noise]" if o.get("mutate") else ""
    print(f"NOISE {'PASS' if ok else 'FAIL'}: {n} points, largest |dr1|/|r1| {worst:.2e}{note}")
    return 0 if ok else 1


def main():
    argv = sys.argv[1:]
    if not argv or argv[0] not in ("list", "selftest", "known", "cells", "join", "zeros", "noise", "radii", "plant"):
        print(__doc__)
        return 2
    o = opts(argv[1:])
    if argv[0] == "list":
        with open(o["out"], "w") as fh:
            for a, w in base_points(GAPS[o["gap"]] if o["gap"] in GAPS else KNOWN):
                fh.write(f"{a},{w}\n")
        return 0
    run = {"selftest": selftest, "known": known, "cells": cells, "join": join, "zeros": zeros, "noise": noise,
           "radii": radii, "plant": plant}
    return run[argv[0]](o)


if __name__ == "__main__":
    sys.exit(main())
