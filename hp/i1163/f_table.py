#!/usr/bin/env python3
"""#1163 stage A: tables from far_eval.py's records.

    python3 -I f_table.py STAGE_DIR OUT_PREFIX

Reads the event F records of STAGE_DIR/F_*.jsonl and b3_*.jsonl and the event b3 records of b3_*.jsonl and writes OUT_PREFIX_F.csv (one row per state:
D, max |F| and its block maxima) and OUT_PREFIX_b3.csv (one row per perturbation: F rise per block, J u agreement and the
control's), then prints both as markdown. Exit 1 if a record is missing.
"""
import csv
import glob
import json
import os
import sys

BLOCKS = ["centre", "seg1", "seg2", "seg3", "seg4", "horizon", "phase"]


def recs(pattern):
    out = []
    for p in sorted(glob.glob(pattern)):
        for line in open(p):
            line = line.strip()
            if line:
                out.append(json.loads(line))
    return out


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    d, pre = sys.argv[1], sys.argv[2]
    F = [r for r in recs(os.path.join(d, "F_*.jsonl")) + recs(os.path.join(d, "b3_*.jsonl")) if r.get("event") == "F"]
    B = [r for r in recs(os.path.join(d, "b3_*.jsonl")) if r.get("event") == "b3"]
    if not F or not B:
        print("no F or b3 records")
        return 1
    order = {"T": 0, "P": 1, "R": 2}
    F.sort(key=lambda r: (float(r["D_str"]), order[r["tag"][0]]))
    with open(pre + "_F.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["state", "D", "Fmax", *BLOCKS, "seconds"])
        for r in F:
            w.writerow([r["tag"], r["D_str"], r["Fmax"], *[r["blocks"][k] for k in BLOCKS], r["s"]])
    with open(pre + "_b3.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["perturbation", "D", "block", "Fmax", "dFmax", *[f"rise_{k}" for k in BLOCKS[:-1]],
                    "agreement", "control_agreement"])
        for r in B:
            w.writerow([r["tag"], r["D_str"], r["tag"].split("_")[-1], r["Fmax"], r["dFmax"],
                        *[r["rise"].get(k, "") for k in BLOCKS[:-1]], r["real"]["err"], r["control_scale"]["err"]])
    print("| state | D | max F | " + " | ".join(BLOCKS) + " |")
    print("|---|---|---|" + "---|" * len(BLOCKS))
    for r in F:
        print(f"| {r['tag']} | {r['D_str'][:-2]} | {r['Fmax']:.4e} | " + " | ".join(f"{r['blocks'][k]:.2e}" for k in BLOCKS) + " |")
    print()
    print("| perturbation | max F | agreement | control | " + " | ".join(f"rise {k}" for k in BLOCKS[:-1]) + " |")
    print("|---|---|---|---|" + "---|" * (len(BLOCKS) - 1))
    for r in B:
        print(f"| {r['tag']} | {r['Fmax']:.4e} | {r['real']['err']:.2e} | {r['control_scale']['err']:.3e} | "
              + " | ".join(f"{r['rise'].get(k, 1):.3g}" for k in BLOCKS[:-1]) + " |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
