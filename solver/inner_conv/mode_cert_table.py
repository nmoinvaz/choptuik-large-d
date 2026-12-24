#!/usr/bin/env python3
"""mode_cert_table.py: the pieces of mode_cert.py's contour as a CSV and as the table of proof/A_all_modes.md 5 (#361).

    python3 mode_cert_table.py FILE.jsonl... [--csv=data/mode_cert.csv]     the logs are in the raw-data repository, I361-modes/
"""
import csv
import json
import math
import os
import sys

COLS = ("contour", "re0", "im0", "re1", "im1", "near", "high", "wide", "border", "sinv", "phase_over_pi", "error_over_pi")


def main(args):
    out = next((v[6:] for v in args if v.startswith("--csv=")), None)
    rows = []
    for f in (v for v in args if not v.startswith("--")):
        for r in map(json.loads, open(f)):
            rows.append([os.path.basename(f)[:-6] + (f" {r['mutate']}" if r["mutate"] else ""), *r["start"], *r["end"], *(f"{r[k]:.4f}" for k in ("near", "high", "wide")),
                         f"{r['border']:.1e}", f"{r['sinv']:.1e}", f"{r['dlog'][1] / math.pi:.9f}", f"{r['derr'] / math.pi:.1e}"])
    if out:
        with open(out, "w", newline="") as g:
            csv.writer(g, lineterminator="\n").writerows([COLS] + rows)
    print("| stretch | pieces | largest near | high | wide | phase/π | its error |\n|---|---|---|---|---|---|---|")
    for name in dict.fromkeys(r[0] for r in rows):
        s = [r for r in rows if r[0] == name]; top = lambda k: max(float(r[k]) for r in s)
        print(f"| {name} | {len(s)} | {top(5):.4f} | {top(6):.4f} | {top(7):.4f} | {sum(float(r[10]) for r in s):+.6f} | {sum(float(r[11]) for r in s):.1e} |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
