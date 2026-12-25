#!/usr/bin/env python3
"""Referee's comparison of Table 3 of Ecker, Ecker, Grumiller, Jechtl (arXiv:2602.10185, read by pdftotext) with our periods, and a test of the
rows at D = 5 to 5.5 that uses published values only: polynomials through that table at D <= 4.3 and the later paper of three of the authors
(arXiv:2611.07007, D >= 5.75, the rows EEG2026 of hp/data/delta_published_compare.csv) are read at D = 5 and 5.5.

  python3 paper_review_phys_table3.py hp/data/published_table3_eegj.csv hp/data/delta_published_compare.csv hp/data/solutions_all_D.csv [--mutate=shift]
Our period at a printed D is the stored row, or a polynomial in 1/(D-2) through
the 7 solved rows on each side (leaving a row out misses it by at most 3.2e-11 between D = 4.25 and 5.5). (The referee read the printed table on his own from
the arXiv PDF; the 258 rows agreed with published_table3_eegj.csv in every value on 2026-12-25, so only that file is kept.)
Exit 1 if a fit with residual below 2e-6 misses our period by more than 1e-4, or if the table agrees with ours to 1e-5 at D = 5.
Control: shift (3e-4 added to every later value), exit 1."""
import csv
import sys

import numpy as np

arg = [v for v in sys.argv[1:] if not v.startswith("--")]; mut = "--mutate=shift" in sys.argv; rows = lambda f: list(csv.DictReader(v for v in open(f) if not v.startswith("#")))
R = sorted({float(r["D"]): float(r["Delta"]) for r in rows(arg[2]) if r["solution"] == "1" and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf" and 3 < float(r["D"]) < 12}.items())


def near(d):
    if d in dict(R): return dict(R)[d]
    k = sum(x < d for x, _ in R); p = [(1 / (x - 2), v) for x, v in R[max(k - 7, 0): k + 7]]; d = 1 / (d - 2)
    return sum(v * np.prod([(d - x) / (u - x) for x, _ in p if x != u]) for u, v in p)


T = [(float(r["D"]), float(r["Delta"]), near(float(r["D"]))) for r in rows(arg[0])]
G = [(float(r["D"]), float(r["published_Delta"]) + 3e-4 * mut) for r in rows(arg[1]) if r["published_ref"] == "EEG2026"]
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
