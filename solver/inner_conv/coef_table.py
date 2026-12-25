#!/usr/bin/env python3
"""coef_table.py STATE.npz OUT.csv: the size of every term of the center series at u = 0.05, D = infinity, for the solved state of conv.py (case
solved) and for the same first coefficients with the period moved by a part in 10^3 and 10^6 (cases 1e-3, 1e-6; case same: not moved, the control:
the recursion run forward in 300 bits). Rows: case, power j of u, harmonic, size |D_(j,mu)| 0.05^j, twice the coefficient's modulus."""
import sys

import numpy as np
from flint import acb, arb, ctx

import conv
from conv_mp import Series

ctx.prec = 300
U = 0.05
s, x = conv.load(sys.argv[1]); assert s.e == 0
P = s.unpack(x)[0][:-1, s.o[s.p]] * (U / s.rho) ** np.arange(s.J + 1)[:, None]; w = x[s.n]; rows = []
for j in range(s.J + 1): rows += [("solved", j, 2 * k + 1, abs(P[j, k])) for k in range(s.K)]
D0 = [acb(float(v.real), float(v.imag)) for v in P[0]]
for name, d in (("same", 0.0), ("1e-3", 1e-3), ("1e-6", 1e-6)):
    D = Series(s.M, arb(0)).run(D0, arb(w) * (1 - arb(d)), s.J - 1)      # the period longer by the part d
    for j in range(s.J + 1): rows += [(name, j, m, float(abs(D.val[j][m + 2 * D.L]).mid()) * U ** j) for m in range(1, s.M + 1, 2)]
with open(sys.argv[2], "w") as f: f.write("case,power,harmonic,size\n" + "".join(f"{a},{j},{m},{2 * v:.6e}\n" for a, j, m, v in rows))
for a in ("solved", "same", "1e-3", "1e-6"): print(a, " ".join(f"{max(2 * r[3] for r in rows if r[0] == a and r[1] == j):.1e}" for j in range(0, s.J + 1, 4)))
