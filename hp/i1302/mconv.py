#!/usr/bin/env python3
"""#1302: how Delta and the pulse fields converge in M' on the stretched grid (map arctan s0 1.94 L 0.42) at a walk
point, from its three converged solves at M' 256, 320 and 384 and the two comparisons of resample_tilted.py --compare
(each solve resampled to the next M' against the solve there). Points: W56 (D 3.00915625), W66 (D 3.00884375) and W102
(D 3.00771875), W102 re-noded for stage 4 (w102s4: node 0.005 deleted, the tilted segment [0.0025, 0.02]), and stage
4's and stage 5's last points W126 (D 3.00696875) and W150 (D 3.00621875) on those nodes (w126s4, w150s5).

    python3 i1302/mconv.py RAW --point w56|w66|w102|w102s4|w126s4|w150s5 [--csv data/stretched_<point>_mconv.csv] [--mutate=swap]

RAW is a checkout of the raw-data repository with the point's folders (POINTS below). Each row:
Delta (the record's 50-digit Delta_str), its change from the previous M' (exact decimals) and that change's ratio to the
previous one; the comparison's max|d| over each block's largest for p1 (centre), p[0] and m[0] (node 0), and their
ratios to the previous comparison. Check: each comparison's own Delta line (new - ref, 7 digits) must equal the
records' difference (ref is the larger M', new the smaller M' resampled) to 1e-15, else exit 1. --mutate=swap reads
the M' 256 record as the M' 320 one and must exit 1.
"""
import argparse
import csv
import json
import os
import re
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
POINTS = {
    "w56": [(256, "I1302-dh610/stage2/a256w56_D3.009156_M256.json", None),
            (320, "I1302-dh610/stage2/a320w56_D3.009156_M320.json", "I1302-mac-rs/rs320w56.out"),
            (384, "I1302-mm5/w56r384/r384w56_D3.009156_M384.json", "I1302-mm5/w56r384/cmp384.out")],
    "w66": [(256, "I1302-dh610/stage3/seed/a256w66_D3.008844_M256.json", None),
            (320, "I1302-dh610/stage3/seed/a320w66_D3.008844_M320.json", "I1302-mm5/w66r384/cmp320.out"),
            (384, "I1302-mm5/w66r384/r384w66_D3.008844_M384.json", "I1302-mm5/w66r384/cmp384.out")],
    "w102": [(256, "I1302-dh610/stage3/mcheck/m256w102_D3.007719_M256.json", None),
             (320, "I1302-dh610/stage3/walk/w102s3_D3.007719_M320.json", "I1302-dh610/stage3/mcheck/cmp320.out"),
             (384, "I1302-dh610/stage3/mcheck/m384w102_D3.007719_M384.json", "I1302-dh610/stage3/mcheck/cmp384.out")],
    "w102s4": [(256, "I1302-mm5/s4mcheck/m256s4_D3.007719_M256.json", None),
               (320, "I1302-dh610/stage4/seed/w102s4_D3.007719_M320.json", "I1302-mm5/s4mcheck/cmp320.out"),
               (384, "I1302-mm5/s4mcheck/m384s4_D3.007719_M384.json", "I1302-mm5/s4mcheck/cmp384.out")],
    "w126s4": [(256, "I1302-dh610/stage4/mcheck126/m256s4_D3.006969_M256.json", None),
               (320, "I1302-dh610/stage4/walk/w126s4_D3.006969_M320.json", "I1302-dh610/stage4/mcheck126/cmp320.out"),
               (384, "I1302-dh610/stage4/mcheck126/m384s4_D3.006969_M384.json", "I1302-dh610/stage4/mcheck126/cmp384.out")],
    "w150s5": [(256, "I1302-dh610/stage5/mcheck150/m256s5_D3.006219_M256.json", None),
               (320, "I1302-dh610/stage5/walk/w150s5_D3.006219_M320.json", "I1302-dh610/stage5/mcheck150/cmp320.out"),
               (384, "I1302-dh610/stage5/mcheck150/m384s5_D3.006219_M384.json", "I1302-dh610/stage5/mcheck150/cmp384.out")]}
BLOCKS = ("p1", "p[0]", "m[0]")
COLS = ["M", "Delta", "dDelta", "dDelta_ratio"] + [f"d_{b}" for b in BLOCKS] + [f"d_{b}_ratio" for b in BLOCKS] + [
    "record", "compare"]


def compare_lines(path):
    txt = open(path).read()
    d = {b: float(re.search(r"^compare +" + re.escape(b) + r": .*, ([0-9.e+-]+) of the ref's largest", txt, re.M).group(1))
         for b in BLOCKS}
    d["Delta"] = float(re.search(r"^compare Delta: new - ref ([0-9.e+-]+)", txt, re.M).group(1))
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("--point", required=True, choices=sorted(POINTS))
    ap.add_argument("--csv", default="")
    ap.add_argument("--mutate", default="", choices=["", "swap"])
    a = ap.parse_args()
    RECS = POINTS[a.point]
    recs = list(RECS)
    if a.mutate == "swap":
        recs[1] = (320, RECS[0][1], RECS[1][2])
    rows, prev, ok = [], None, True
    for M, rec, cmp_ in recs:
        r = json.load(open(os.path.join(a.raw, rec)))
        D = Decimal(r["Delta_str"])
        row = dict(M=M, Delta=r["Delta_str"], record=rec, compare=cmp_ or "")
        if prev is not None:
            c = compare_lines(os.path.join(a.raw, cmp_))
            dD = D - prev["D"]
            agree = abs(Decimal(repr(c["Delta"])) + dD) <= Decimal("1e-15")
            print(f"M' {prev['M']} -> {M}: Delta changes by {float(dD):+.6e}; the comparison's new - ref "
                  f"{c['Delta']:+.6e}: {'agrees' if agree else 'DISAGREES'}")
            ok = ok and agree
            row.update(dDelta=f"{float(dD):.6e}", **{f"d_{b}": f"{c[b]:.4g}" for b in BLOCKS})
            if prev.get("dD"):
                row["dDelta_ratio"] = f"{float(dD / prev['dD']):.4f}"
                row.update({f"d_{b}_ratio": f"{c[b] / prev['c'][b]:.4f}" for b in BLOCKS})
            prev = dict(M=M, D=D, dD=dD, c=c)
        else:
            prev = dict(M=M, D=D, dD=None, c=None)
        rows.append(row)
    print(f"{'M':>4} {'dDelta':>13} {'ratio':>7}  " + "  ".join(f"{'d_' + b:>9} {'ratio':>6}" for b in BLOCKS))
    for r in rows:
        print(f"{r['M']:>4} {r.get('dDelta', ''):>13} {r.get('dDelta_ratio', ''):>7}  "
              + "  ".join(f"{r.get('d_' + b, ''):>9} {r.get('d_' + b + '_ratio', ''):>6}" for b in BLOCKS))
    if a.csv and ok:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=COLS)
            w.writeheader()
            w.writerows(rows)
    print(f"mconv {a.point}:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
