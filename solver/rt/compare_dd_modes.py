"""Block by block comparison of two double-double sweeps of cone_matrix_dd.py (fast and default mode, the same groups and chains).

    python3 compare_dd_modes.py DIR_FAST DIR_DEFAULT [--tol 1e-15] [--csv OUT.csv] [--mutate=perturb]
        for every block present in both folders, the largest |a - b| / max|a| of each stored array (lam, V, Y, cvec, dB, lam2). The
        arrays are float64 roundings of double-double sums, whose two modes differ by about 1e-30 of the sums: a difference above tol
        (4.5 ulp) is an alarm, and the exit code is 1. --mutate=perturb moves one entry of each block's lam by 1e-9 and must exit 1.
"""
import argparse
import csv
import os
import sys

import numpy as np

KEYS = ("lam", "V", "Y", "cvec", "dB", "lam2")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fast")
    ap.add_argument("default")
    ap.add_argument("--tol", type=float, default=1e-15)
    ap.add_argument("--csv")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    names = sorted(f for f in os.listdir(a.fast) if f.startswith("s") and f.endswith(".npz") and os.path.exists(os.path.join(a.default, f)))
    rows, worst = [], 0.0
    for f in names:
        x, y = np.load(os.path.join(a.fast, f)), np.load(os.path.join(a.default, f))
        d = []
        for k in KEYS:
            u, v = x[k], y[k].copy()
            if a.mutate == "perturb" and k == "lam":
                v[0] += 1e-9 * abs(u).max()
            d.append(float(np.abs(u - v).max() / np.abs(u).max()))
        worst = max(worst, max(d))
        rows.append([int(f[1:4])] + d)
        print(f"block {f[1:4]}: " + "  ".join(f"{k} {e:.2e}" for k, e in zip(KEYS, d)))
    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["block"] + [k + "_relative_difference" for k in KEYS])
            w.writerows([[r[0]] + [f"{e:.3e}" for e in r[1:]] for r in rows])
    print(f"{len(rows)} blocks in both, largest relative difference {worst:.3e}, tol {a.tol:g}")
    if not rows:
        print("FAIL: no block in both folders")
        sys.exit(1)
    if worst > a.tol:
        print("ALARM: the two modes differ by more than their bounds allow")
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
