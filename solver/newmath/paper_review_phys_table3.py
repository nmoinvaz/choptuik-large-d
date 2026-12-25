#!/usr/bin/env python3
"""Referee's comparison of Table 3 of Ecker, Ecker, Grumiller, Jechtl (arXiv:2602.10185, read by pdftotext) with our periods, and a test of the
rows at D = 5 to 5.5 that uses published values only: polynomials through that table at D <= 4.3 and the later paper of three of the authors
(arXiv:2611.07007, D >= 5.75, the rows EEG2026 of hp/data/delta_published_compare.csv) are read at D = 5 and 5.5.

  python3 paper_review_phys_table3.py COMPARE.csv [--mutate=shift]
paper_review_phys_table3.csv: D, the printed period, ours (hp/data/solutions_all_D.csv; interpolated in D through 8 rows where how = interp).
Exit 1 if a fit with residual below 2e-6 misses our period by more than 1e-4, or if the table agrees with ours to 1e-5 at D = 5.
Control: shift (3e-4 added to every later value), exit 1."""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); mut = "--mutate=shift" in sys.argv
T = [(float(r["D"]), float(r["table3"]), float(r["ours"])) for r in csv.DictReader(open(os.path.join(HERE, "paper_review_phys_table3.csv")))]
G = [(float(r["D"]), float(r["published_Delta"]) + 3e-4 * mut) for r in csv.DictReader(open(sys.argv[1])) if r["published_ref"] == "EEG2026"]
for a, b in ((3, 4), (4, 4.3), (4.3, 4.5), (4.5, 5), (5, 5.5)):
    v = [abs(t - o) for d, t, o in T if a < d <= b]; print(f"{a} < D <= {b}: {len(v)} rows, largest difference {max(v):.1e}")
ours = {d: o for d, _, o in T}; table = {d: t for d, t, _ in T}; got = []
for name, f in (("1/(D-1)", lambda d: 1 / (d - 1)), ("1/(D-2)", lambda d: 1 / (d - 2)), ("log(D-2)", lambda d: np.log(d - 2))):
    for lo, hi, top in ((3.7, 4.3, 10), (3.8, 4.2, 12), (3.6, 4.0, 9)):
        P = [(d, t) for d, t, _ in T if lo <= d <= hi] + [g for g in G if g[0] <= top]; x = f(np.array([p[0] for p in P])); y = np.array([p[1] for p in P])
        for deg in range(7, 11):
            c = np.polynomial.chebyshev.Chebyshev.fit(x, y, deg); r = abs(c(x) - y).max()
            if r < 2e-6: got.append((c(f(5.0)), c(f(5.5))))
A = np.array(got); print(f"{len(got)} fits with residual below 2e-6"); bad = len(got) < 5
for k, d in enumerate((5.0, 5.5)):
    m = abs(A[:, k] - ours[d]).max() if len(got) else 9; bad |= m > 1e-4; print(f"D = {d}: fits {A[:, k].min():.6f} to {A[:, k].max():.6f}, ours {ours[d]:.6f}, Table 3 {table[d]:.6f}; fits - ours at most {m:.1e}") if len(got) else None
bad |= abs(table[5.0] - ours[5.0]) < 1e-5; print("FAIL" if bad else "PASS"); sys.exit(int(bad))
