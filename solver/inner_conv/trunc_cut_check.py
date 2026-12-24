#!/usr/bin/env python3
"""trunc_cut_check.py: nk_point.py's --cut matrices against finite differences of the M-system (#361, proof/A_all_truncation.md section 6).

At the center nk_point.py finds for the M-system (--cut=9, a small block), the columns V of the derivative of A Phi_M that Matrices forms (delta c by Picard steps of the projected equation, every product cut)
are compared with central differences of A Phi_M computed by trunc_check.py's code, which shares nothing with the matrices: unit columns at powers 0 to 3, harmonics 1 to 9, and the column of omega.
Every difference must be below 1e-6 of the column's largest entry.

    trunc_cut_check.py START.npz [--cut=9] [--mutate=leibniz|full]     exit 1 when a column misses; START: conv.py zero first 46 0.0402 5,7,9 --out=START.npz
    leibniz: nk_point.py's matrices with delta c = c times an integral (the full system's);  full: the differences taken of the full system's map (no cut)"""
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
START = [v for v in sys.argv[1:] if not v.startswith("--")][0]; MUT = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")).get("mutate")
sys.argv = [sys.argv[0], START, "inf", "24", "3", "--Jc=44", "--Mc=9", "--cut=9", "--dN=10", "--d1=6", "--dm=6"] + (["--mutate=leibniz"] if MUT == "leibniz" else [])
import nk_point as K
import trunc_check as T
from fractions import Fraction


def main():
    fr = Fraction("41/1024"); e = K.arb(0); s = K.Point(e, fr, 24, 3, lambda *v: None); Ya, w, Eh = s.load(START); s.defect([[v.mid() for v in p] for p in s.real(Ya)], K.arb(w).mid(), None); s.st.derivative_fields()
    mt = K.Matrices(s.st, 24, 9, 10, 30, 1e-9); T.RHO = float(fr); T.W = float(w); T.H = 30; T.J = 14; H = T.H; Mc = s.Mc
    Y = [np.zeros(2 * H + 1, complex) for _ in range(T.J + 2)]
    for j in range(min(T.J + 1, len(s.Ya))):
        for i, v in enumerate(s.Ya[j]):
            if abs(i - Mc) <= H: Y[j][H + i - Mc] = complex(v)
    cut = None if MUT == "full" else 9; h = 1e-6; AP = lambda Yp, ww: T.apply_A(T.phi(Yp, ww, cut), ww)
    worst = 0.0; idx = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(*mt.cols))}
    for j in range(4):
        for m in (1, 3, 5, 7, 9):
            i = idx[(j, m)]; col = mt.V[:, i].reshape(mt.N1 + 1, len(mt.o)); fd = (AP(T.shifted(Y, j, m, h), T.W) - AP(T.shifted(Y, j, m, -h), T.W)) / (2 * h)
            ref = np.zeros_like(col); n = min(len(fd), len(col)); ref[:n, :] = 0
            for p in range(n):
                for k, mu in enumerate(mt.o):
                    if abs(mu) <= H: ref[p, k] = fd[p, H + mu]
            q = slice(0, min(n, 12)); d = np.abs(col[q] - ref[q]).max() / max(np.abs(ref[q]).max(), 1e-300); worst = max(worst, d)
    i = mt.nc - 1; col = mt.V[:, i].reshape(mt.N1 + 1, len(mt.o)); fd = (AP(Y, T.W + h) - AP(Y, T.W - h)) / (2 * h); n = min(len(fd), len(col)); q = slice(0, min(n, 12))
    ref = np.array([[fd[p, H + mu] if abs(mu) <= H else 0 for mu in mt.o] for p in range(n)]); d = np.abs(col[q] - ref[q]).max() / np.abs(ref[q]).max(); worst = max(worst, d)
    print(f"largest relative difference between nk_point.py's columns and central differences: {worst:.2e}  (mutate {MUT})"); ok = worst < 1e-6; print("PASS" if ok else "FAIL"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
