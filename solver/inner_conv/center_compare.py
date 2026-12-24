#!/usr/bin/env python3
"""center_compare.py: is the convergent series the branch of the full solver? (#361, proof/A_all_spacetime_review.md 5c)

Y(0, theta) and omega fix the whole center series (the forward recursion), so two solutions with the same Y(0, theta) and omega are one. This compares them between a
conv.py state and center_dd.py's output for a stored state of the full solver at the same D: the sum of |difference| over the harmonics, both signs, and that of omega.

    center_dd.py SOLVER.json 24 21 release_ls_h31_D1000.0000.npz          (raw-data repository, I1098-mac-a/ladder_records/D1000/)
    conv.py go STATE.npz 23:46:0.05:1000 --out=st
    center_compare.py st_23_46_1000.npz SOLVER.json [--tol=1e-12] [--mutate=phase]          phase: the origin of theta moved by 1e-9     exit 1 when they differ by more than tol"""
import json
import sys

import numpy as np

import conv

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); a = [v for v in sys.argv[1:] if not v.startswith("--")]
assert kw.get("mutate") in (None, "phase")
s, x = conv.load(a[0]); D, w = s.unpack(x); o = next(iter(json.load(open(a[1])).values())); assert abs(float(o["D"]) - 1 / s.e - 2) < 1e-9, "different D"
h = np.array(o["harmonics"]); y = np.array([float(p) + 1j * float(q) for p, q in o["coef"][0]]); y = y * np.exp(1j * h * 1e-9) if kw.get("mutate") == "phase" else y
z = np.array([D[0, s.L + m] if m <= s.M else 0 for m in h]); d = 2 * np.abs(y - z).sum(); dw = abs(float(o["omega"]) - w); tol = float(kw.get("tol", 1e-12)); ok = d < tol and dw < tol
print(f"D {o['D']}: |Y(0)| {2 * np.abs(z).sum():.4f}, |Y(0) solver - series| {d:.1e} over harmonics 1 to {h[-1]}, |omega difference| {dw:.1e}: {'ok' if ok else 'FAIL'}"); sys.exit(0 if ok else 1)
