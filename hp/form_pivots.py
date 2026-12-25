#!/usr/bin/env python3
"""Largest and smallest pivots, and the singular values of the weakly held harmonics, of Newton's linear system in
Choptuik's form (A) and Gundlach's (S) at the same stored solutions, in data/form_pivots.csv.

    python3 hp/form_pivots.py RAW/I1088-dh610/out/cond.log [--mutate=swap]

RAW is a clone of the raw-data repository. The log is one octo-double LU per form and state (#1088). A row's sigma_h<k>
is the smallest singular value whose direction has harmonic k as its largest part of p1; empty where it is not among
the weakest listed. Exits 1 unless A's largest pivot grows at every step of D and S's stays below 2000;
--mutate=swap exchanges the two forms and must exit 1.
"""
import csv
import re
import sys
from pathlib import Path

rows, D, ks = [], None, None
for line in open(sys.argv[1], encoding="utf-8"):
    if m := re.match(r"\S+: D ([\d.]+), .*\bks (\d+),", line): D, ks = m.groups()
    if m := re.match(r"\s+form ([AS]): .*pivots (\S+) \.\. (\S+) ", line):
        rows.append(dict(D=D, ks=ks, form=m[1], pivot_min=m[2], pivot_max=m[3], sigma_h5="", sigma_h7="", sigma_h9=""))
    if (m := re.match(r"\s+sigma (\S+) .*\(harmonic (\d+)\)", line)) and m[2] in ("5", "7", "9"):
        rows[-1][f"sigma_h{m[2]}"] = rows[-1][f"sigma_h{m[2]}"] or m[1]
if "--mutate=swap" in sys.argv:
    for r in rows: r["form"] = "SA"["AS".index(r["form"])]
a, s = ([float(r["pivot_max"]) for r in rows if r["form"] == f] for f in "AS")
ok = len(a) == len(s) >= 4 and all(y > 10 * x for x, y in zip(a, a[1:])) and max(s) < 2000
if ok and "--mutate=swap" not in sys.argv:
    with open(Path(__file__).parent / "data/form_pivots.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, rows[0], lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(f"A {a}, S {s}: {'PASS' if ok else 'FAIL'}")
sys.exit(not ok)
