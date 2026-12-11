"""How the spurious eigenvalue curve moves with the resolution: at fixed L the real eigenvalues near a given value, at N' = 101 .. 401.
  lpath_drift.py --L 0.3 --lam 0.7816     (also: the converged path-A value for comparison)
"""
import os, sys, argparse
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lpath as lp

JS = {101: 15, 151: 23, 201: 31, 251: 38, 301: 46, 351: 53, 401: 61}
ap = argparse.ArgumentParser(); ap.add_argument('--L', default='0.3'); ap.add_argument('--lam', default='0.7816'); ap.add_argument('--win', type=float, default=0.03)
a = ap.parse_args()
L = float(a.L); z0 = float(a.lam)
print(f'L = {L}: real eigenvalues within {a.win} of {z0}, by resolution')
prev = {}
for Np, js in JS.items():
    A, B, xi = lp.pencil(3, L, Np, js)
    w, V = lp.eigpairs(A, B)
    w = np.sort(w[(np.abs(w.imag) < 1e-8) & (np.abs(w.real - z0) < a.win)].real)
    print(f"  N' {Np:4d} js {js:2d}: " + '  '.join(f'{x:.10f}' for x in w))
