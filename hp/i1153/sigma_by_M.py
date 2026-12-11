#!/usr/bin/env python3
"""The four smallest singular values of the Jacobian at D 3.0220 against M, from weak_dir.py's result files.

    python3 sigma_by_M.py DIR OUT.csv [--mutate=swap]

DIR is I1153-mm5/out/weak of the raw-data repository. Each row is one result file of FILES: its M, D, state, unknowns n,
the state's |F|_2 and sigma_1..4, the exact values (|J x_j| by the jvp on the asked plan). The state is (a) at every M:
converged at M 384, and exact resamples of it at 256, 320 and 512 (none re-converged); M 192 is the k7 pilot's.
The last row is state (c) at M 512, the M 320 state resampled (|F|_2 1.9e-3, not converged).
Exits 1 when a file is missing, its M is not the M of FILES, sigma is not ascending, or the exact values differ from the
LU's by more than 0.2%; --mutate=swap gives each M its neighbour's file, so the M check fails.
"""
import csv
import json
import os
import sys

FILES = [(192, "k7_pilot_M192.json"), (256, "k9_k5_a_D3.0220_M256.json"), (320, "k9_k5_a_D3.0220_M320.json"),
         (384, "k7_rn384_D3.0220_M384.json"), (512, "k9_k5_a_D3.0220_M512.json"), (512, "k10_c_D3.0220_M512.json")]
COLS = ["M", "D", "state", "n", "F_2", "sigma_1", "sigma_2", "sigma_3", "sigma_4", "file"]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    files = FILES
    if "--mutate=swap" in sys.argv:
        files = [(M, FILES[(i + 1) % len(FILES)][1]) for i, (M, _) in enumerate(FILES)]
    if len(args) != 2:
        sys.exit(__doc__)
    src, out = args
    rows, bad = [], []
    for M, name in files:
        path = os.path.join(src, name)
        if not os.path.exists(path):
            bad.append(f"{name}: missing")
            continue
        with open(path) as fh:
            r = json.load(fh)
        s = r["sigma_exact"][:4]
        if r["M"] != M:
            bad.append(f"{name}: M {r['M']}, not {M}")
        if s != sorted(s):
            bad.append(f"{name}: sigma not ascending")
        # the exact values agree with the LU's to 0.2% in every file; a larger gap means a different estimator
        if any(abs(a - b) > 2e-3 * b for a, b in zip(s, r["sigma_lu"][:4])):
            bad.append(f"{name}: sigma_exact and sigma_lu differ by more than 0.2%")
        rows.append([M, r["D"], r["state"], r["n"], f"{r['F_2']:.4e}"] + [f"{v:.5e}" for v in s] + [name])
    if bad:
        print("\n".join(bad))
        sys.exit(1)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(COLS)
        w.writerows(rows)
    for row in rows:
        print(f"M {row[0]:>3}  |F|_2 {row[4]}  sigma_1 {row[5]}  sigma_2 {row[6]}")


if __name__ == "__main__":
    main()
