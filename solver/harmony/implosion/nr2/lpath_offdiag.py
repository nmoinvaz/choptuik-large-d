"""Off the diagonal s = l(Lc) the smooth-branch ansatz is not consistent: with the centre scalings of l = 1 (s = 1) and a coupling Lc near 2,
the eigenvalues near 0.7188 and q move by 1e-3 per 1e-4 in Lc and the two resolutions disagree.  So the continuation of the smooth branch in
the plane (s, Lc) exists on the diagonal only, where s = l(Lc), s(s + 1) = Lc: the Frobenius exponent k = s - 1 is a root of (k+1)(k+2) = Lc.
  lpath_offdiag.py
"""
import os, sys
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lpath as lp

for Lc in (2.0, 2.0001, 2.001, 2.01):
    out = []
    for Np, js in ((151, 23), (201, 31)):
        A, B, xi = lp.pencil(3, Lc, Np, js, ell_scale=1.0)
        w, _ = lp.eigpairs(A, B)
        w = w[(abs(w.imag) < 1e-8) & (w.real > 0.5) & (w.real < 1.1)]
        out.append(' '.join('%.6f' % z.real for z in np.sort(w.real)[::-1]))
    print(f"Lc = {Lc:.4f} (centre scalings of l = 1):  N' = 151: {out[0]}   | N' = 201: {out[1]}")
