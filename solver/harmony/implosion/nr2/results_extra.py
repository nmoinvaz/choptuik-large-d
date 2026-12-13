import sys, os, json
import numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import colloc as C, converge as cv
RAW_ROOT = os.environ.get('NR2_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..', 'choptuik-large-d-raw', 'AC75d-sprite3'))  # raw folder of the runs
RAW = os.path.join(RAW_ROOT, 'main')
mp.mp.dps = 30
print('(a) raw eigenvalues (all 8 float runs, D1 D2 and D0) with Re > 0 and 1 < |Im| < 50, and the largest Re among raw eigenvalues with |Im| > 1')
for n in (3, 5):
    runs = cv.load(os.path.join(RAW, f'sweep_n{n}_full.jsonl'))
    cnt = 0; best = -1e9
    for ell in range(1, 11):
        for r in runs[(n, ell)]:
            for a, b in r['lam']:
                if abs(b) > 1 and abs(b) < 50:
                    best = max(best, a)
                    if a > 0: cnt += 1
    print(f'  n {n}: count {cnt}; largest Re of raw eigenvalues with 1<|Im|<50: {best:.4f}')
print('(b) axial equation: m Phi\' = (2q-1-lam) Phi, Phi = xi A; regular iff lam = 2q-1-(q+v0)(l+1+2j); v0 = (q-1)/(3 alpha), alpha = 1/5')
for n in (3, 5):
    P = C.profile(n); q = P.q; v0 = (q - 1) / (3 * P.al)
    print(f'  n {n}: q = {mp.nstr(q, 12)}, v0 = {mp.nstr(v0, 12)}, q+v0 = {mp.nstr(q + v0, 8)}; largest axial lam (l=1,j=0) = {mp.nstr(2 * q - 1 - (q + v0) * 2, 10)}; (l=10) {mp.nstr(2 * q - 1 - (q + v0) * 11, 8)}')
    print(f'      polar vortical branch k_v = -(lam-q+1+v0)/(q+v0) equals the regular exponent l-1 at lam = q-1-v0-(q+v0)(l-1): l=1: {mp.nstr(q - 1 - v0, 8)}, l=2: {mp.nstr(q - 1 - v0 - (q + v0), 8)}')
print('(c) D1-only spread (polished N\'=151 vs 201, xmax ~ 1.13) of the Re>0 eigenvalues')
d = json.load(open(os.path.join(RAW_ROOT, 'polish/final_eigenvalues.json')))
for n in ('3', '5'):
    for r in d[n]:
        b = r['byrun']
        if '151:23' in b and '201:31' in b and r['ell'] > 0 and float(r['re']) > 0.01:
            z1 = mp.mpc(*map(mp.mpf, b['151:23'])); z2 = mp.mpc(*map(mp.mpf, b['201:31']))
            print(f"  n {n} l {r['ell']} {float(r['re']):+.9f}{float(r['im']):+.9f}j  |151-201| = {mp.nstr(abs(z1 - z2), 2)}  (all-run spread {r['spread']:.1e})")
