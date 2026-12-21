#!/usr/bin/env python3
"""Issue #366 review of B8's arc mode (proof/B8_arc_review.md): its scripts and runner. This one prints the derived
numbers the review quotes, from the raw logs of its runs.

    python3 arc_numbers.py DIR      (DIR = the raw-data folder I366-mac/arc_review)
"""
import json
import os
import sys

from flint import arb, ctx

ctx.prec = 128
D = sys.argv[1]


def rows(name):
    return [json.loads(line) for line in open(os.path.join(D, name))]


def row(name, L0):
    return next(r for r in rows(name) if r["L0"] == L0)


for L in (11, 14):
    print(f"n0^0.3 at ln n0 = {L}: {float((arb(L) * arb(3) / 10).exp()):.4f} (x_F = 20)")
for name, L in (("base_L14.jsonl", 14.0), ("base_rows.jsonl", 16.0), ("base_rows.jsonl", 20.0)):
    r = row(name, L)
    k, dg = r["kernel"], r["diag"]
    s = {g: dg[f"loc_{g}"] + k[{"N0": "gN0", "N1": "gN1", "F": "gF"}[g]] * dg[f"int_{g}"] for g in ("N0", "N1", "F")}
    print(f"ln n0 = {L}: P_S per target region (loc + gamma * int): " + ", ".join(f"{g} {v:.4g}" for g, v in s.items())
          + f"; P_S = {r['P_hyp']['S']:.4g}; smallest margin 1 - P/h = {min(1 - v for v in r['ratio'].values()):.4g}")
full = [json.loads(line) for line in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                                                       "b8m_scan_K4_box.log"))]
r = next(x for x in full if x["L0"] == 73.89)
print(f"full mode, ln n0 = 73.89: gamma_N1 = {r['kernel']['gN1']:.3g}, gamma_F = {r['kernel']['gF']:.4g}")
