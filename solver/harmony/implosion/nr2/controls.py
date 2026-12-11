"""Controls C3 (mutations move the exact l = 1 modes) and C4 (the filter keeps planted eigenvalues and drops moving ones).
float64 colloc.py throughout.  Exit 1 if a control does not fire, or the unmutated run does not find the translation mode.
  controls.py [--n 3]
"""
import sys, os, argparse, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import colloc as C
import converge as cv

ap = argparse.ArgumentParser(); ap.add_argument('--n', type=int, default=3); a = ap.parse_args()
n = a.n
q = float(C.profile(n).q)
RUNS = ((151, 23), (201, 31), (251, 38))
ok = True
print(f'--- C3: exact l = 1 modes, n = {n}, q = {q:.12f}, q - 1 = {q - 1:.12f}')
print(f'{"mutation":>12} {"N-prime":>8} {"|lam - q|":>12} {"|lam - (q-1)|":>14}')
res = {}
for mut in ('', 'coupling', 'gh', 'uprime', 'lamshift', 'sonicshift'):
    for Np, js in RUNS:
        w = C.eigenvalues(n, 1, Np, js, mut)
        e1 = float(np.min(np.abs(w - q))); e2 = float(np.min(np.abs(w - (q - 1))))
        res.setdefault(mut, []).append((e1, e2))
        print(f'{mut or "none":>12} {Np:>8} {e1:12.3e} {e2:14.3e}', flush=True)
base = res['']
ok &= all(e1 < 1e-9 for e1, e2 in base)          # the translation mode is found in float64 at every resolution
print('unmutated: translation found to < 1e-9 at every resolution:', all(e1 < 1e-9 for e1, e2 in base))
for mut in ('coupling', 'gh', 'uprime', 'lamshift', 'sonicshift'):
    moved = all(e1 > 1e-4 and e2 > 1e-4 for e1, e2 in res[mut])
    print(f'mutation {mut}: both modes moved by > 1e-4 at every resolution: {moved}')
    ok &= moved
print('--- C4: planted eigenvalues through the filter (converge.classify)')
rng = np.random.default_rng(1)
runs = []
planted = [0.9 + 0j, 0.5 + 0.3j, 0.5 - 0.3j]
for Np, js in ((151, 23), (201, 31), (251, 38), (151, 30), (201, 41), (251, 51)):
    lam = list(planted) + [0.35 + 1e-9 * rng.standard_normal() + 0j] + [0.2 + (Np / 1000) * 0.01 + 0j]   # exact, noise 1e-9, moving
    runs.append(dict(Np=Np, js=js, lam=[[z.real, z.imag] for z in lam]))
kept, rej = cv.classify(runs, 20.0, 1e-6)
kz = sorted([complex(*k['lam']) for k in kept], key=lambda z: (-z.real, z.imag))
print('kept', [f'{z:.4f}' for z in kz], ' rejected', [f'{complex(*k["lam"]):.4f}' for k in rej])
c4 = len(kept) == 4 and len(rej) == 1 and abs(complex(*rej[0]['lam']) - (0.2 + 0.251 * 0.01 * 1 + 0j)) < 1.0
ok &= c4
# a planted eigenvalue shifted in one run only must be rejected
runs2 = [dict(r) for r in runs]
runs2[3] = dict(runs[3]); runs2[3]['lam'] = [[0.9 + 1e-4, 0.0]] + runs[3]['lam'][1:]
kept2, rej2 = cv.classify(runs2, 20.0, 1e-6)
c4b = all(abs(complex(*k['lam']) - 0.9) > 1e-6 for k in kept2) and any(abs(complex(*k['lam']) - 0.9) < 1e-6 for k in rej2)
print('planted 0.9 shifted by 1e-4 in one run is rejected:', c4b)
ok &= c4b
print('CONTROLS FIRE AS EXPECTED' if ok else 'A CONTROL DID NOT BEHAVE AS REQUIRED')
sys.exit(0 if ok else 1)
