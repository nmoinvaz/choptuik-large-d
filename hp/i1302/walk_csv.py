#!/usr/bin/env python3
"""#1302 stages 3 to 7: the walk's points on the stretched grid (M' 320, from stage 6 on 384; map arctan s0 1.94 L 0.42), from walk_s3.py's
points.csv in the raw-data repository, each row checked against its solve record, into data/stretched_walk.csv.

    python3 i1302/walk_csv.py RAW [--csv data/stretched_walk.csv] [--mutate=delta|margin]

RAW is a checkout of the raw-data repository with I1302-dh610/stage3/walk/ to stage7/walk/ and stage7/'s seed (stages 4 to 6
walk on the re-noded W102, tilted segment [0.0025, 0.02]). Stage 3's e320_estimate is points.csv's (walk_s3.py's law through the
old-node M' checks); stage 4's and stage 5's come from the M' checks at each one's two ends, the re-noded W102, W126
and W150 (data/stretched_w102s4_mconv.csv, stretched_w126s4_mconv.csv, stretched_w150s5_mconv.csv; each e320 is
Delta(384) - Delta(320) over 1 - its ratio), interpolated linearly in ln e320 against W: points.csv's column there came
from the old-node checks (stage 4) or from an extrapolation below W126 (stage 5).
e320_basis says which. Stage 6 solves every second point at M' 384 and has no estimate until its M' check at W198: both columns
are empty. Stage 7 goes on from there with a node at 0.992 before the horizon; its seed, W160 solved again on those nodes, replaces
stage 6's W160 row (W156 and W158 keep the old nodes, whose cut series is worth about 1e-13 in Delta). For each row of points.csv the record
(the row's record file, read from that folder) must hold the same D (as a double) and Delta (50 digits), be converged, and meet the walk's bars as recomputed here: P1 |F| <= 1e-20, P2 margin_min >= 4e-4, P3 on parabola starts
|Delta - Delta0| <= 1e-7, 5e-7 at stage 6's and 7's double step (exact decimals). A row whose verdict is PASS and fails one of these, or a mismatch, exits 1.
A replanned point's record is on its own plan; points.csv keeps the first solve's |F|, which is compared with that solve's.
--mutate=delta adds 1e-40 to the first record's Delta and --mutate=margin sets its margin to 3.9e-4; each must exit 1.
"""
import argparse
import csv
import json
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAGES = (("3", "I1302-dh610/stage3/walk", None),
          ("4", "I1302-dh610/stage4/walk", ((102, "stretched_w102s4_mconv.csv"), (126, "stretched_w126s4_mconv.csv"))),
          ("5", "I1302-dh610/stage5/walk", ((126, "stretched_w126s4_mconv.csv"), (150, "stretched_w150s5_mconv.csv"))),
          ("6", "I1302-dh610/stage6/walk", None),
          ("7", "I1302-dh610/stage7/walk", None))
BASIS = {"3": "points.csv: walk_s3.py's law through the old-node M' checks", "6": "", "7": ""}
SEED = ("160", "I1302-dh610/stage7/w160s7_D3.005906_M384.json")
MP, P3 = {"6": 384, "7": 384}, {"6": Decimal("5e-7"), "7": Decimal("5e-7")}  # the others: M' 320 and 1e-7
COLS = ["k", "W", "D", "start", "kind", "Delta", "minus_Delta0", "F", "margin_min", "newton_calls", "wall_s",
        "e320_estimate", "verdict", "source", "stage", "e320_basis", "M"]


def check_e320(name):
    """e320 = Delta(inf) - Delta(320) of an M' check table: Delta(384) - Delta(320) over 1 - its ratio"""
    rows = {r["M"]: r for r in csv.DictReader(open(os.path.join(HERE, "data", name)))}
    d, r = Decimal(rows["384"]["Delta"]) - Decimal(rows["320"]["Delta"]), Decimal(rows["384"]["dDelta_ratio"])
    return d / (1 - r)


def e320_between(checks, w):
    """e320 at walk point w, from two checks (W, table) on either side, linear in ln e320"""
    (wa, ta), (wb, tb) = checks
    ea, eb = float(check_e320(ta)), float(check_e320(tb))
    if not (ea > 0 and eb > 0 and wa <= w <= wb):
        raise SystemExit(f"W{w}: no log interpolation between W{wa} ({ea:+.3e}) and W{wb} ({eb:+.3e})")
    e = ea * (eb / ea) ** ((w - wa) / (wb - wa))
    return f"{e:+.3e}", f"between the M' checks of W{wa} and W{wb}, data/{ta} and data/{tb}, linear in ln e320"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("raw")
    ap.add_argument("--csv", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                                  "data", "stretched_walk.csv"))
    ap.add_argument("--mutate", default="", choices=["", "delta", "margin"])
    a = ap.parse_args()
    rows = []
    for stage, sub, check in STAGES:
        for r in csv.DictReader(open(os.path.join(a.raw, sub, "points.csv"))):
            if not r["Delta"]:
                print(f"W{r['W']:3} D {r['D']:<11} stage {stage}: {r['verdict']}, no row")
                continue
            rows.append((stage, sub, e320_between(check, int(r["W"])) if check else None, r))
    bad, out = [], []
    for i, (stage, sub, e320, r) in enumerate(rows):
        folder = os.path.join(a.raw, sub)
        name = os.path.basename(r["record"])
        rec = json.load(open(os.path.join(folder, name)))
        if i == 0 and a.mutate == "delta":
            rec["Delta_str"] = str(Decimal(rec["Delta_str"]) + Decimal("1e-40"))
        if i == 0 and a.mutate == "margin":
            rec["margin_min"] = 3.9e-4
        w = f"W{r['W']}"
        if float(rec["D"]) != float(r["D"]):  # pilot.py solves at the double of D
            bad.append(f"{w}: D {r['D']} against the record's {rec['D']}")
        if rec["Delta_str"] != r["Delta"]:
            bad.append(f"{w}: Delta differs from the record's")
        if int(rec["M"]) != MP.get(stage, 320):
            bad.append(f"{w}: M' {rec['M']}, not stage {stage}'s {MP.get(stage, 320)}")
        first = json.load(open(os.path.join(folder, name.replace("r_D", "_D")))) if r["replanned"] else rec
        if float(first["F"]) != float(r["F"]) or first["Delta_str"] != r["Delta"]:
            bad.append(f"{w}: |F| {r['F']}, Delta {r['Delta']} against the first solve's {first['F']}, {first['Delta_str']}")
        p1 = rec["converged"] and float(rec["F"]) <= 1e-20
        p2 = float(rec["margin_min"]) >= 4e-4
        dd0 = Decimal(rec["Delta_str"]) - Decimal(r["Delta0"])
        p3 = r["kind"] != "parabola" or abs(dd0) <= P3.get(stage, Decimal("1e-7"))
        p5 = float(r.get("series_tail") or 0) <= 1e-20
        if r["verdict"] == "PASS" and not (p1 and p2 and p3 and p5):
            bad.append(f"{w}: PASS in points.csv, but P1 {p1}, P2 {p2}, P3 {p3}, P5 {p5}")
        source = f"{sub}/{name}"
        if stage == "6" and r["W"] == SEED[0]:
            rec, stage, source = json.load(open(os.path.join(a.raw, SEED[1]))), "7", SEED[1]
            moved = Decimal(rec["Delta_str"]) - Decimal(r["Delta"])
            if float(rec["D"]) != float(r["D"]) or not rec["converged"] or abs(moved) > Decimal("2e-9"):
                bad.append(f"{w}: the seed's D {rec['D']}, converged {rec['converged']}, Delta moved by {float(moved):.1e}")
            dd0 += moved
            r = dict(r, newton_calls=rec["newton_calls"], wall_s=round(rec["wall_s"]))
        out.append(dict(k=r["k"], W=r["W"], D=r["D"], start=r["start"], kind=r["kind"], Delta=rec["Delta_str"],
                        minus_Delta0=f"{float(dd0):.4e}", F=rec["F"], margin_min=rec["margin_min"],
                        newton_calls=r["newton_calls"], wall_s=r["wall_s"],
                        e320_estimate=e320[0] if e320 else r["e320_estimate"], verdict=r["verdict"],
                        source=source, stage=stage,
                        e320_basis=e320[1] if e320 else BASIS[stage], M=rec["M"]))
        print(f"{w:4} D {r['D']:<11} {r['kind']:8} Delta {rec['Delta_str'][:22]}  |F| {float(rec['F']):.2e}  "
              f"margin {float(rec['margin_min']):.3e}  Delta-Delta0 {float(dd0):+.2e}  {r['verdict']}")
    for b in bad:
        print("FAIL", b)
    if bad:
        return 1
    if not a.mutate:
        with open(a.csv, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=COLS, lineterminator="\n")
            wr.writeheader()
            wr.writerows(out)
        print(f"{len(out)} rows -> {a.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
