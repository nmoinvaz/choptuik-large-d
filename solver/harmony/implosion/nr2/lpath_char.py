"""Character of the eigenvector along a path of lpath.py: the share of the nodal 2-norm in G (the tangential unknown) against (F, H),
and the sound-speed share.  A descriptive table (nodal norms of the unscaled F, G, H of colloc.py), not an energy.
  lpath_char.py [--paths A,B] [--Ls 0,0.01,...]
"""
import os, sys, argparse
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lpath as lp

ap = argparse.ArgumentParser()
ap.add_argument('--Ls', default='0,0.01,0.05,0.1,0.2,0.3,0.5,0.8,1.0,1.5,2.0')
a = ap.parse_args()
want = [float(x) for x in a.Ls.split(',')]
for path in ('A', 'B'):
    Ls = lp.Lgrid() if path == 'A' else [0.0] + [x for x in lp.Lgrid()[::-1] if x != 0.0]
    tr = lp.track(3, 201, 31, Ls, lp.start_value(path), 'converged')
    print(f'path {path}: |G|/|(F,H,)| and the shares of the nodal 2-norm (F, G, H), at N\' = 201')
    for d in tr:
        if d.get('lost') or not any(abs(d['L'] - w) < 1e-9 for w in want):
            continue
        v = d['vec']; n = len(v) // 3
        F, G, H = np.linalg.norm(v[:n]), np.linalg.norm(v[n:2 * n]), np.linalg.norm(v[2 * n:])
        t = np.sqrt(F * F + G * G + H * H)
        print(f"  L = {d['L']:5.2f}  lam = {d['lam_float']:+.8f}   F {F / t:.3f}  G {G / t:.3f}  H {H / t:.3f}   |(F,H)|/|G| = {np.hypot(F, H) / G:.3e}")
