#!/usr/bin/env python3
"""false_spectrum.py: which growing multipliers of the half-period map of flow_cascade belong to the grid, real or complex.

  false_spectrum.py MONO1 MONO2 [MONO3 ...] --count=N [--min=1.05] [--tol=1e-5] [--inner=8] [--csv=OUT.csv] [--mutate=shift|drop|loose]

Each file is the `.mono` of `flow_cascade modes` for the same solution on one grid (the grids differ in n0, nn, nf or jn).
Every eigenvalue of modulus above `min` is listed with its share of the eigenvector's squared norm in the first `inner`
entries (the innermost nodes of H). A multiplier is kept when every other grid has one within `tol` of it in the complex
plane, relative to its size, and false otherwise. A complex pair counts once.
Exit 0 when every grid keeps exactly N multipliers above `min` (2k - 1 of the solution and the one of the cone's end point),
they are the same on every grid, and no multiplier is kept that a grid does not have; 1 otherwise.
`--mutate=shift` moves every multiplier of the second grid by 1e-3 (nothing is kept), `--mutate=drop` drops the smallest real
multiplier of the second grid, `--mutate=loose` sets `tol` to 1 (every false multiplier is then kept).
"""
import csv
import sys

import numpy as np


def opt(args, name, default=None):
    for a in args:
        if a.startswith("--" + name + "="):
            return a.split("=", 1)[1]
    return default


def spectrum(path, mn, inner):
    b = np.fromfile(path)
    n = int(round((len(b) // 2) ** 0.5))
    a = b[: n * n].reshape(n, n)
    w, v = np.linalg.eig(a)
    rows = []
    for k in np.argsort(-np.abs(w)):
        if abs(w[k]) <= mn:
            break
        if w[k].imag < -1e-9 * abs(w[k]):
            continue
        x = np.abs(v[:, k]) ** 2
        rows.append((w[k], float(x[:inner].sum() / x.sum())))
    return n, rows


def main():
    args = sys.argv[1:]
    files = [a for a in args if not a.startswith("--")]
    mn, inner = float(opt(args, "min", "1.05")), int(opt(args, "inner", "8"))
    tol = float(opt(args, "tol", "1e-5"))
    count = int(opt(args, "count", "-1"))
    mutate = opt(args, "mutate")
    if len(files) < 2 or count < 0:
        print(__doc__)
        return 2
    if mutate == "loose":
        tol = 1.0
    grids = []
    for k, f in enumerate(files):
        n, rows = spectrum(f, mn, inner)
        if mutate == "shift" and k == 1:
            rows = [(w * (1 + 1e-3), s) for w, s in rows]
        if mutate == "drop" and k == 1:
            real = [r for r in rows if abs(r[0].imag) <= 1e-9 * abs(r[0])]
            rows = [r for r in rows if r is not min(real, key=lambda r: abs(r[0]))]
        grids.append((f, n, rows))
    table, kept_n = [], []
    for k, (f, n, rows) in enumerate(grids):
        print(f"{f}: state length {n}")
        kept = 0
        for w, share in rows:
            kind = "real" if abs(w.imag) <= 1e-9 * abs(w) else "complex pair"
            agree = all(any(abs(w2 - w) <= tol * abs(w) for w2, _ in g[2]) for j, g in enumerate(grids) if j != k)
            kept += agree
            label = f"{w.real:+.6f}" if kind == "real" else f"{w.real:+.6f}{w.imag:+.6f}i |{abs(w):.4f}|"
            print(f"  {label:38s} {kind:12s} {'kept ' if agree else 'false'}  inner share {share:.4f}")
            table.append((f, n, f"{w.real:.10g}", f"{w.imag:.10g}", f"{abs(w):.10g}", kind, agree, f"{share:.4f}"))
        kept_n.append(kept)
    out = opt(args, "csv")
    if out:
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["file", "state_length", "re", "im", "modulus", "kind", "kept_by_all_grids", "inner_share"])
            w.writerows(table)
    ok = all(c == count for c in kept_n)
    print(f"kept per grid {kept_n}, expected {count}: {'agree' if ok else 'DISAGREE'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
