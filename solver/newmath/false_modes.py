#!/usr/bin/env python3
"""false_modes.py: which multipliers of the half-period map of flow_cascade belong to the grid, not to the solution.

  false_modes.py MODES1.npz MODES2.npz [MODES3.npz ...] [--inner=8] [--tol=1e-5] [--csv=OUT.csv] [--mutate=shift|inner]

Each file is the output of `cascade_dd.py modes` for one grid of the same solution. Multipliers smaller in size than
the smallest one every grid kept are not checked. Two readings of a multiplier:
  two-grid rule: it is kept when another grid has a multiplier of the same sign whose rate ln|m| agrees to `tol`, else it is false
                 (the rule of growth_flow.py, with a looser tolerance: the smallest multipliers agree to a few 1e-6);
  location:      the share of the eigenvector's squared norm in the first `inner` entries of the state, the innermost
                 nodes of H. A mode of the solution has a few per cent there at most.
The two must agree on every mode. Exit 0 when they do and every grid keeps its modes of the solution, 1 otherwise.
`--mutate=shift` moves every multiplier of the second file by 1e-3 (the rule must then fail), `--mutate=inner`
moves the location check's cut to 0 entries (the agreement must then fail).
"""
import csv
import sys

import numpy as np


def opt(args, name, default=None):
    for a in args:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return default


def main():
    args = sys.argv[1:]
    files = [a for a in args if not a.startswith("--")]
    inner = int(opt(args, "inner", "8"))
    tol = float(opt(args, "tol", "1e-5"))
    mutate = opt(args, "mutate")
    if len(files) < 2:
        print(__doc__)
        return 2
    if mutate == "inner":
        inner = 0
    grids = []
    for k, f in enumerate(files):
        z = np.load(f)
        m = z["mult"].copy()
        if mutate == "shift" and k == 1:
            m = m * (1 + 1e-3)
        v = z["v"]
        share = np.array([(np.abs(x[:inner]) ** 2).sum() / (np.abs(x) ** 2).sum() for x in v])
        grids.append((f, m, share, v.shape[1], float(z["gram_err"])))
    cut = max(np.abs(g[1]).min() for g in grids)
    rows, bad = [], 0
    for k, (f, m, share, n, gram) in enumerate(grids):
        others = np.concatenate([g[1] for j, g in enumerate(grids) if j != k])
        print(f"{f}: state length {n}, biorthogonality {gram:.1e}")
        for i in range(len(m)):
            if abs(m[i]) < cut:
                rows.append((f, i, f"{m[i]:.10g}", "", f"{share[i]:.4f}", "", ""))
                print(f"  {m[i]:+14.6f}  below the smallest multiplier every grid kept, not checked")
                continue
            kept = bool(np.any((np.sign(others) == np.sign(m[i])) & (np.abs(np.log(np.abs(others / m[i]))) <= tol)))
            inside = bool(share[i] > 0.5)
            agree = kept != inside
            bad += not agree
            rows.append((f, i, f"{m[i]:.10g}", kept, f"{share[i]:.4f}", inside, agree))
            print(f"  {m[i]:+14.6f}  two-grid {'kept ' if kept else 'false'}  inner share {share[i]:.4f}"
                  f"  {'inner ' if inside else 'solution'}  {'' if agree else 'DISAGREE'}")
    out = opt(args, "csv")
    if out:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["file", "index", "multiplier", "kept_by_two_grid_rule", "inner_share", "inner", "agree"])
            w.writerows(rows)
    print("agree" if not bad else f"{bad} modes disagree")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
