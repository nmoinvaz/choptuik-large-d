"""check of the landing weights of nk_point.bounds: what the computed columns at |mu0| = M2 - k put into the block rows

usage: landing_check.py CENTRE.json RHO J M M2 [--mutate=land]

For the columns with |mu0| = M2 - k (k = 0, 2, 4, 6) the weighted sum of |V| over the block rows, with the weights of X'
(the column sums of |X'| on the block rows), must stay below land(M2 - 2 - k): the bound that nk_point.bounds uses for the
columns past M2 with shifts of at least M2 + 2 - m to the rows of harmonic m. --mutate=land scales the bound by 1e-6 and must
fail (exit 1)."""
import os
import sys
from fractions import Fraction

import numpy as np

a = [v for v in sys.argv[1:] if not v.startswith("--")]
centre, rho, J, M, M2 = a[0], Fraction(a[1]), int(a[2]), int(a[3]), int(a[4])
sys.argv = ["nk_point.py", centre, "inf", str(J), str(M), f"--rho={rho}", "--Jc=40", "--Mc=31", "--dN=20", "--dL=30", f"--M2={M2}", "--dm=10", "--d1=8"] + [v for v in sys.argv[1:] if v.startswith("--")]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_point as P

s = P.Point(P.arb(0), rho, J, M, lambda *v: None)
s.newton(*s.load(centre), 1e-30, 0); s.defect(s.Ya, s.w, s.st.Eh, True)
o = s.bounds(); mt = s.mt; jj, mc = mt.cols; n = s.n; M2 = s.M2
col = np.abs(s.X).sum(0); inb = (mt.jr <= s.J) & (abs(mt.mr) <= s.M); wt = np.ones(len(mt.jr)); wt[inb] = col[:n]
scale = 1e-6 if P.mutate == "land" else 1.0; worst = 0.0
for k in (0, 2, 4, 6):
    sel = np.nonzero(mc == M2 - k)[0]; lhs = max(float((wt[inb] * np.abs(mt.V[inb, c])).sum()) for c in sel); rhs = o["land"](M2 - 2 - k) * scale
    worst = max(worst, lhs / rhs); print(f"mu0 = M2 - {k}: largest weighted mass into the block rows {lhs:.3e}, bound {rhs:.3e}, ratio {lhs / rhs:.3e}", flush=True)
ok = worst < 1
print(f"{'PASS' if ok else 'FAIL'}: rho {rho} J {J} M {M} M2 {M2}, largest ratio {worst:.3e}")
sys.exit(0 if ok else 1)
