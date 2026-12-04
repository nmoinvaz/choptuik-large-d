#!/usr/bin/env python3
"""The double-double path of la.py on planted problems, one line per result: its sha256 over the float64 bytes and its first entry in hex
(#1167, part 4). The step `ci_la_dd` of step5_inventory.py runs it on Ubuntu, macOS and Windows (.github/workflows/bits.yml), and the
lines must be the same: multidouble 6.7.0 gives the same bits on every machine, la.fpow_columns forms the columns from the correctly
rounded power, and nothing here calls numpy's linear algebra. Needs multidouble (requirements-dd.txt).

    python3 la_dd_bits.py
"""
import hashlib

import numpy as np

import la


def emit(name, *arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.array(a, dtype=np.float64, order="C").tobytes())
    print(f"{name}: sha256 {h.hexdigest()[:32]} first {float(np.array(arrays[0], dtype=np.float64).reshape(-1)[0]).hex()}")


def main():
    n = 12
    H = np.array([[1.0 / (i + j + 1) for j in range(n)] for i in range(n)])        # cond_1 4e16 as float64 entries
    emit("dd_solve, Hilbert 12", la.dd_solve(H, np.ones(n)))
    emit("dd_inv, Hilbert 12", la.dd_inv(H))
    t = (np.arange(40) + 1.0) / 40.0
    y = 1.0 / (1.0 + t)
    A = np.stack(la.fpow_columns(t, range(22)), 1)                                 # 40 x 22, cond_2 1e16
    f = la.lstsq(A, y)
    emit("lstsq x, Vandermonde 40 x 22", f.x)
    emit("lstsq resid", f.resid)
    emit("lstsq cov", f.cov)
    emit("polyfit degree 12", la.polyfit(t, y, 12))
    e = la.eigh(np.array([[1.0 / (i + j + 1) for j in range(8)] for i in range(8)]), rtol=1.0)
    emit("eigh eigenvalues, Hilbert 8", e.w)
    emit("eigh eigenvectors", e.v)


if __name__ == "__main__":
    main()
