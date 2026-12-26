#!/usr/bin/env python3
"""mode_path.py: one line Re lam = re of mode_box.py from pieces that were made with different field files of one box of D (#361, proof/A_all_modes_box.md section 5).

Every piece shows by itself that 1 - K(lam) is invertible on its disc for each real e of its box, at the solution inside the radius its fields were made with. So the pieces
may differ in fields, J, M and all other settings, if they are about the same e and the same solution. That needs each radius certified (nk_box.py join), and the two centers'
distance over the box plus the smaller radius below the larger radius, so that one certified ball lies in the other (mode_box_review.py cover --poly2).

    mode_path.py FIELDS.npz [FIELDS.npz ...] RECORDS.jsonl [RECORDS.jsonl ...] --re=-0.1     exit 0 if the discs cover 0 <= Im lam <= w(e) for every e of the box
    --csv=FILE       one row per piece; data/mode_box_left.csv (--re=-0.1) and data/mode_box_right.csv (--re=1.5) are made from the records of raw I361-modebox-mm5, data/mode_box2_left.csv and data/mode_box2_right.csv from raw I361-modebox2a-mm5,
                     data/mode_box3_left.csv and data/mode_box3_right.csv from lines/b1 of raw I361-modebox2b-mm5, data/mode_box4_left.csv and data/mode_box4_right.csv from its lines/b2
    --mutate=drop (without the pieces over the line's middle), --mutate=short (the widest disc taken half as large),
    --mutate=hash (one piece of an unknown field file), --mutate=bigr (one disc of radius 0.19): each must exit 1. Any other name is refused."""
import csv
import json
import sys

args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); sys.argv[1:] = args
from mode_box import Fields


def main():
    assert kw.get("mutate") in (None, "drop", "short", "hash", "bigr"), "no such mutation"
    fs = [Fields(f, 10, 5) for f in args if f.endswith(".npz")]; s, re = fs[0], float(kw["re"])
    rec = sorted((json.loads(v) for f in args if not f.endswith(".npz") for v in open(f)), key=lambda v: v["l"][1] - v["r"]); assert rec, "no records"
    if kw.get("mutate") == "hash": rec[0]["fields"] = "0" * len(rec[0]["fields"])
    if kw.get("mutate") == "bigr": rec[-1]["r"] = 0.19
    ends = {tuple(v["box"].split()[:2]) for v in rec}; assert len(ends) == 1 and all(v["re"] == re and v["mutate"] is None for v in rec), "pieces of another box or line, or of a mutated run"
    assert {v["fields"] for v in rec} == {f.sha for f in fs}, "a piece of a field file that is not given, or a field file that made none"
    assert all(v["r"] <= 0.13 * (1 + 1e-6) for v in rec), "a disc wider than 0.13, the most that the aliasing weight 1.3 of mode_box.py covers"
    if kw.get("mutate") == "drop": rec = [v for v in rec if abs(v["l"][1] - s.wmax / 2) > v["r"]]
    if kw.get("mutate") == "short": max(rec, key=lambda v: v["r"])["r"] /= 2
    at, worst, ok = 0.0, 0.0, True
    for v in rec:
        (x, y), r = v["l"], v["r"]; bad = x != re or not r > 0
        if y - r > at or bad: print(f"gap: nothing covers {at:.6f} to {y - r:.6f}"); ok = False
        worst = max(worst, v["near"], v["high"], v["wide"]); at = max(at, y + r * (1 - 1e-7))
    if not at >= s.wmax: print(f"gap: nothing covers {at:.6f} to {s.wmax:.6f}"); ok = False
    if "csv" in kw and "mutate" not in kw:
        with open(kw["csv"], "w", newline="") as f:
            o = csv.writer(f, lineterminator="\n"); o.writerow("re,im_from,im_to,near,high,wide,nu,inverse_norm,J,M,M2,code,fields".split(","))
            for v in rec: o.writerow([re, f"{round(v['l'][1] - v['r'], 6) + 0.0:.6f}", f"{v['l'][1] + v['r']:.6f}", *(f"{v[k]:.4f}" for k in ("near", "high", "wide", "nu")), f"{v['X']:.3e}", v["J"], v["M"], v["M2"], v["code"], v["fields"]])
    ok &= worst < 1; n = ["infinity" if e <= 0 else f"{2 + 1 / e:.2f}" for e in (max(s.emin, 0.0), s.emax)]
    print(f"{'NO MODE' if ok else 'NOT SHOWN'} on Re lam = {re} for every real D from {n[1]} to {n[0]}: {len(rec)} pieces of {len({v['fields'] for v in rec})} field files to Im lam = {at:.6f} (w up to {s.wmax:.6f}), largest column {worst:.4f}, code {' '.join(sorted({v['code'] for v in rec}))}"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
