"""check of the rounding bound of nk_point.Matrices: the float64 V against the same chain in 80-bit longdouble

usage: rounding_check.py CENTRE.json RHO J M M2 [--cut=M] [--mutate=gam|gam_drop|wt_one]

For nonnegative row weights wt, the column sums of wt |V64 - V80| must stay below gam * Matrices.weighted(wt), with
gam = Matrices.gamma as in nk_point.bounds. Both chains start from the same float64 operands, so the
difference is the rounding of the chain alone. With --cut the check also runs nk_point.bounds and compares what it
charges each column with gam * weighted(its own weights). The three mutations must fail (exit 1): gam divides gam by
1e6, gam_drop and wt_one act in bounds. Exit 2: no 80-bit longdouble on this platform."""
import os
import sys
from fractions import Fraction

import numpy as np

a = [v for v in sys.argv[1:] if not v.startswith("--")]
if np.finfo(np.longdouble).nmant < 63:
    print("no 80-bit longdouble on this platform"); sys.exit(2)
centre, rho, J, M, M2 = a[0], Fraction(a[1]), int(a[2]), int(a[3]), int(a[4])
sys.argv = ["nk_point.py", centre, "inf", str(J), str(M), f"--rho={rho}", "--Jc=40", "--Mc=31", "--dN=20", "--dL=30", f"--M2={M2}", "--dm=10", "--d1=8", "--chain=1"] + [v for v in sys.argv[1:] if v.startswith("--")]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_point as P

s = P.Point(P.arb(0), rho, J, M, lambda *v: None)
s.newton(*s.load(centre), 1e-30, 0); s.defect(s.Ya, s.w, s.st.Eh, True); s.st.derivative_fields()
mt = P.Matrices(s.st, s.J, s.M2, s.Lm, s.N1, 1e-3)
P.Matrices.dt = np.clongdouble
hi = P.Matrices(s.st, s.J, s.M2, s.Lm, s.N1, 1e-3)
P.Matrices.dt = complex
gam = mt.gamma() / (1e6 if P.mutate == "gam" else 1)
rng = np.random.default_rng(7); worst = 0.0
for k in range(4):
    wt = rng.random(len(mt.jr)) * 10.0 ** rng.integers(0, 10, len(mt.jr)) if k else np.ones(len(mt.jr))
    err = (wt[:, None] * np.abs(mt.V.astype(np.clongdouble) - hi.V)).sum(0).astype(float); bound = gam * mt.weighted(wt)
    worst = max(worst, float((err / bound).max())); print(f"weights {k}: largest error / bound {float((err / bound).max()):.3e}", flush=True)
ok = worst < 1
if P.CUT:
    o = s.bounds(); charged = np.allclose(o["errV"], s.mt.gamma() * s.mt.weighted(o["wt"]), rtol=1e-9, atol=0)
    print(f"bounds charges gam * weighted(its weights): {'ok' if charged else 'FAIL'}"); ok = ok and charged
print(f"{'PASS' if ok else 'FAIL'}: rho {rho} J {J} M {M} M2 {M2}, gam {gam:.2e}, largest error / bound {worst:.3e}")
sys.exit(0 if ok else 1)
