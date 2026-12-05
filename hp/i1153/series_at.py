#!/usr/bin/env python3
"""#1153: Delta from the M 512 Delta(D) series at the D given (the start values of pilot.py --Delta0).

    python3 -I series_at.py SERIES.npz PREDICTIONS.csv D [D ...] [--kmax 8] [--mutate]

SERIES.npz is raw I1067-dh610/series_D3.0475_M512_N12.npz (Delta(D0 + h) = sum_k Delta_k h^k at D0 3.0475, k <= kmax) and
PREDICTIONS.csv is I1153-mac/p3/pilot_predictions.csv, whose M512 rows (D 3.04315, 3.0430, 3.0425, 3.03, 3.02) are the
control: at each of them the sum must equal the row's Delta to 1e-12 (p3_series_pilot.py's sum and tail estimate, the
geometric tail of the last term, which is not a bound). Prints D, h, Delta to 12 digits and the tail estimate. --mutate scales
Delta_3 by 1.001, and the control then fails. Exit 0 when the control passes.
"""
import csv
import sys

import numpy as np

args = [a for a in sys.argv[1:] if not a.startswith("--")]
mutate = "--mutate" in sys.argv
kmax = int(sys.argv[sys.argv.index("--kmax") + 1]) if "--kmax" in sys.argv else 8
if "--kmax" in sys.argv:
    args.remove(sys.argv[sys.argv.index("--kmax") + 1])
npz, pred, Ds = args[0], args[1], [float(x) for x in args[2:]]
z = np.load(npz, allow_pickle=False)
c = np.array(z["delta_hi"], dtype=float) + np.array(z["delta_lo"], dtype=float)
if mutate:
    c[3] *= 1.001
D0 = float(z["D0"])


def tsum(D):
    terms = [c[k] * (D - D0) ** k for k in range(kmax + 1)]
    r = abs(terms[-1] / terms[-2])
    return sum(terms), abs(terms[-1]) * r / (1 - r) if r < 1 else float("inf")


stored = {float(r["D"]): float(r["Delta"]) for r in csv.DictReader(open(pred)) if r["series"] == "M512"}
ok = True
for D, want in sorted(stored.items()):
    got = tsum(D)[0]
    good = abs(got - want) <= 1e-12
    ok &= good
    print(f"{'ok  ' if good else 'FAIL'} control at D {D}: {got:.12f} vs {want:.12f} ({got - want:+.1e}, bar 1e-12)")
for D in Ds:
    s, tail = tsum(D)
    print(f"D {D:g}  h {D - D0:+.5f}  Delta {s:.12f}  tail_est {tail:.2e}")
print("series_at", "passed" if ok else "FAILED", f"(D0 {D0}, M {int(z['M'])}, kmax {kmax}, mutate {mutate})")
sys.exit(0 if ok else 1)
