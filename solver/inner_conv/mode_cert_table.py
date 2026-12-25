#!/usr/bin/env python3
"""mode_cert_table.py: the pieces of mode_cert.py's contour as a CSV and as the table of proof/A_all_modes.md 5 (#361).

    python3 mode_cert_table.py FILE.jsonl... [--csv=data/mode_cert.csv]     the logs are in the raw-data repository, I361-modes/
    python3 mode_cert_table.py edge CENTER.json TOP.jsonl... --radius=2.2e-15 [--mutate=height]

edge: the top edge was run at a float64 height, not at w. For every piece it bounds how much a column of 1 - X'(1 - K) changes between the two heights, and exits 1 unless every column stays below 1. The
mutation puts the height off by 1e-6.
"""
import csv
import json
import math
import os
import sys

COLS = ("contour", "re0", "im0", "re1", "im1", "near", "high", "wide", "border", "sinv", "phase_over_pi", "error_over_pi")


def edge(args):
    """K = A N with A = 1/(2j + 1 + lam + i mu w) and N = G I(Y .) + c B(W I(Y .) + c .). For Re lam >= -0.1: |A| <= 1/0.9, |B| <= 2/(1.9 rho), |B' - B| <= |B| d/1.9, and
    X'(K' - K) = X'A((lam - lam')A'N' + N' - N), so a column of X'K changes by at most |X'A| d (|N|/0.9 + |c| |B| q/1.9), q = |W| rho |Y|/2 + |c|"""
    from mode_cert import Fields, kw
    s = Fields(args[0], 60, 31); n, rho = s.n, s.r; q = n["W"] * rho * n["Y"] / 2 + n["c"]; B = 2 / (1.9 * rho); cB = n["c"] * B * q; per = (n["G"] * rho * n["Y"] / 2 + cB) / 0.9 + cB / 1.9; worst = [0.0, 0.0, 0.0]
    for f in args[1:]:
        for r in map(json.loads, open(f)):
            assert r["start"][1] == r["end"][1], "not a piece of the top edge"
            d = abs(r["start"][1] - s.w) + s.dw + (1e-6 if kw.get("mutate") == "height" else 0); worst = [max(a, b) for a, b in zip(worst, (d, r["XA"], 1.01 * r["XA"] * d * per + max(r["near"], r["high"], r["wide"])))]
    print(f"the heights differ by at most {worst[0]:.1e}; |X'A| <= {worst[1]:.2e}; a column of X'K changes by at most |X'A| d {per:.0f} <= {1.01 * worst[0] * worst[1] * per:.1e}; largest column {worst[2]:.4f}"); return int(not worst[2] < 1)


def main(args):
    if args[0] == "edge": return edge([v for v in args[1:] if not v.startswith("--")])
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
