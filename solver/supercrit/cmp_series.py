#!/usr/bin/env python3
"""Compare two series pickles written by expand.py (e.g. the same run with sympy's integrator and with the exact
integrator). Exit 1 if any coefficient differs.

    python3 cmp_series.py logs/expand_K2_zero_css_sympyint.pkl logs/expand_K2_zero_css.pkl
    python3 cmp_series.py logs/expand_K1_free.pkl <expand_fast.py's K1 pickle> --free0   # A_k = B_k = 0 in both
"""
import pickle
import sys
import sympy as sp

a, b = (pickle.load(open(p, "rb")) for p in sys.argv[1:3])
zero = {}
if "--free0" in sys.argv:                     # the zero normalization of a free run: every A_k, B_k and derivative 0
    for E in (a, b):
        _, _, _, _, Ad, Cd, _, _ = E["syms"]
        zero.update({q: 0 for k in Ad for q in Ad[k]})
        zero.update({q: 0 for k in Cd for q in Cd[k]})
assert all(len(a[k]) == len(b[k]) for k in "YCUS"), "different orders"
same = all(sp.expand(sp.sympify(a[k][j]).subs(zero) - sp.sympify(b[k][j]).subs(zero)) == 0
           for k in "YCUS" for j in range(len(a[k])))
print("identical series:" if same else "DIFFERENT series:", sys.argv[1], sys.argv[2])
sys.exit(0 if same else 1)
