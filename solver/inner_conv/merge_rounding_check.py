#!/usr/bin/env python3
"""merge_rounding_check.py: the rounding term of nk_point.bounds, per column, against the rounding of the float64 matrices measured in 80-bit longdouble (#361, proof/A_all_truncation_review2.md part 2).

nk_point.py before 127a62bd8 added to every column the term XA Op g4(len(jr)) (2 m_it + 6) (its `err`). After the merge the term is, per column, errV:
  --cut                        XA Op g4(len(jr)) (2 m_it + 6)                                    (the same)
  D = infinity, no --cut       gam times the column sum of the moduli of the whole chain, gam = g4(len(o) + N1 + 2) (2 m_it + 12)   (Matrices.weighted)
  finite D                     gam XA Op                                                          (the chain's sum of moduli is not formed; Op bounds it)
The same chain is formed in float64 and, from the same float64 fields, in np.clongdouble (Matrices.dt). Their difference is the rounding of the chain alone. For the weights wt of bounds (the
column sums of |X'| on the block rows, 1 outside) and for random weights, the column sums of wt |V64 - V80| must stay below the term: the largest ratio is printed, for the new term and for the old.

    merge_rounding_check.py START.npz D J M [--cut=CUT] [--M2=..] [--Mc=..] [--dL=..] [--mutate=gam]       exit 1 when a ratio is 1 or more (--mutate=gam divides the new term by 1e6: must fail)
Needs an 80-bit np.longdouble (x86-64 Linux, Windows has 64 bits in numpy, ARM Macs too): on a platform without it the script stops with a message and exit 2."""
import os
import sys
from fractions import Fraction

import numpy as np

if np.finfo(np.longdouble).nmant < 63: print("no 80-bit np.longdouble on this platform: this check needs x86-64 Linux"); sys.exit(2)
a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
START, D, J, M = a[0], a[1], int(a[2]), int(a[3])
sys.argv = [sys.argv[0], START, D, str(J), str(M), "--Jc=44", f"--Mc={kw.get('Mc', 9)}", "--dN=10", "--d1=6", "--dm=6", f"--dL={kw.get('dL', 10)}", f"--M2={kw.get('M2', 15)}", "--rho=41/1024", "--goal=1e-14"] + (["--cut=" + kw["cut"]] if "cut" in kw else [])
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_point as K

ef = Fraction(0) if D == "inf" else 1 / (Fraction(D) - 2); s = K.Point(K.arb(ef.numerator) / ef.denominator, Fraction("41/1024"), J, M, lambda *v: None); s.newton(*s.load(START), 1e-14, 40); s.defect(s.Ya, s.w, s.st.Eh, True); o = s.bounds(); mt = s.mt
K.Matrices.dt = np.clongdouble; hi = K.Matrices(s.st, s.J, s.M2, s.Lm, s.N1, s.tol); K.Matrices.dt = complex
n, X = s.n, s.X; col = np.abs(X).sum(0) * (1 + 1e-10); inb = (mt.jr <= s.J) & (abs(mt.mr) <= s.M); wr = np.ones(len(mt.jr)); wr[inb] = col[:n]
XA, op = o["XA"], o["b0"].op; old = XA * op * K.g4(len(mt.jr)) * (2 * mt.m_it + 6) * np.ones(mt.nc); gam = K.g4(len(mt.o) + mt.N1 + 2) * (2 * mt.m_it + 12)
cut, e0 = "cut" in kw, mt.e0
rng = np.random.default_rng(5); worst_new = worst_old = 0.0; print(f"D {D}, cut {kw.get('cut')}, {mt.nc} columns, m_it {mt.m_it} ({hi.m_it} in longdouble); old term {old[0]:.2e} per column, the program's {o['errV'].max():.2e}")
for k, wt in enumerate((wr, np.ones(len(mt.jr)), rng.random(len(mt.jr)) * 10.0 ** rng.integers(0, 6, len(mt.jr)))):
    if k and (cut or e0 != 0): break                                  # the bounds of the cut system and of finite D are for the weights of bounds only
    new = o["errV"] if k == 0 else gam * mt.weighted(wt); new = new / (1e6 if kw.get("mutate") == "gam" else 1)         # the program's own term for the weights of bounds
    act = (wt[:, None] * np.abs(mt.V.astype(np.clongdouble) - hi.V)).sum(0).astype(float); rn, ro = float((act / new).max()), (float((act / old).max()) if k == 0 else 0.0); worst_new, worst_old = max(worst_new, rn), max(worst_old, ro)
    print(f"weights {('block X', 'ones', 'random')[k]}: largest actual {act.max():.2e}; actual / new term {rn:.3e}; actual / old term {ro:.3e}", flush=True)
b0 = o["b0"]; gw = o["gam"]; wb = XA * gw * (b0.opz * b0.n["Z"] + b0.n["G"]) / mt.w0 / (1e6 if kw.get("mutate") == "gam" else 1)
actw = float((wr * np.abs(mt.V[:, -1].astype(np.clongdouble) - hi.V[:, -1])).sum()); print(f"column of w: actual {actw:.2e}, the rounding term of zw {wb:.2e}: ratio {actw / wb:.3e}"); worst_new = max(worst_new, actw / wb)
ok = worst_new < 1; print(f"{'PASS' if ok else 'FAIL'}: largest actual / new term {worst_new:.3e}, / old term {worst_old:.3e}"); sys.exit(0 if ok else 1)
