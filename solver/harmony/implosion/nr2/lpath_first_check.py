"""P9: the first implementation's E (lpath_first.py output) against the nr2 paths of lpath.py.  Exit 1 if a pass rule fails.
  lpath_first_check.py RAWDIR [--tol 1e-9] [--shift X]
  rules: (1) E's root nearest each polished nr2 value of path A and path B (N' = 201) within tol at every L >= 0.01;
         (2) at the ten L of the E spectrum scan, every E zero in [-0.3, 1.1] has an nr2 eigenvalue within 1e-6 (float64, N' = 201), and every nr2
             real eigenvalue in that window without an E zero within 1e-5 moves with the resolution (the spurious curve);
         (3) E's roots at L = 1e-3, 1e-4, 1e-5 follow 2q - 1 + s L + O(L^2) with s the perturbation-theory slope of path A (-0.990133).
  --shift X adds X to every nr2 value before rule (1) (a control: the rule must then fail).
"""
import os, sys, json, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp

ap = argparse.ArgumentParser(); ap.add_argument('raw'); ap.add_argument('--tol', type=float, default=1e-9); ap.add_argument('--shift', type=float, default=0.0)
a = ap.parse_args()
mp.mp.dps = 30
ok = True
for p in 'AB':
    rows = [json.loads(l) for l in open(os.path.join(a.raw, f'first_E_vs_nr2_{p}.jsonl'))]
    d = [abs(mp.mpf(r['first']) - mp.mpf(r['nr2']) - a.shift) for r in rows]
    i = max(range(len(d)), key=lambda k: d[k])
    good = float(d[i]) < a.tol
    ok &= good
    print(f'rule 1, path {p}: {len(rows)} points, L from {rows[0]["L"]} to {rows[-1]["L"]}; max |E root - nr2| = {float(d[i]):.2e} at L = {rows[i]["L"]} -> {"PASS" if good else "FAIL"}')
nr = {round(r['L'], 6): r['eig'] for r in json.load(open(os.path.join(a.raw, 'spectrum_real.json')))}
E = {round(float(json.loads(l)['L']), 6): [float(z) for z in json.loads(l)['zeros']] for l in open(os.path.join(a.raw, 'first_E_spectrum.jsonl'))}
worst = 0.0; spur = []
for L in sorted(E):
    ev = [(l, dd) for l, dd in nr[L] if -0.3 <= l <= 1.1]
    for z in E[L]:
        if -0.3 <= z <= 1.1:
            worst = max(worst, min(abs(l - z) for l, dd in ev))
    for l, dd in ev:
        if min(abs(l - z) for z in E[L]) > 1e-5:
            spur.append((L, l, dd))
r2 = worst < 1e-6 and all(dd > 1e-6 for L, l, dd in spur) and len(spur) == len(E)
ok &= r2
print(f'rule 2: {len(E)} values of L; max |E zero - nearest nr2 eigenvalue| = {worst:.1e}; nr2 eigenvalues without an E zero: ' +
      ', '.join(f'{l:.4f} (L {L}, moves {dd:.0e})' for L, l, dd in spur) + f' -> {"PASS" if r2 else "FAIL"}')
q = 0.92643684442424061899522443
s = -0.990133
r3 = True
for L, f in ((1e-3, 'first_E_smallL.log'),):
    pass
vals = {}
for line in open(os.path.join(a.raw, 'first_E_smallL.log')):
    if line.startswith('{'):
        d = json.loads(line); vals[float(d['L'])] = float(mp.mpf(d['root']))
for L, lam in sorted(vals.items(), reverse=True):
    pred = 2 * q - 1 + s * L
    print(f'rule 3: L = {L:g}: E root {lam:.10f}, 2q - 1 + s L = {pred:.10f}, difference {lam - pred:+.2e} (second order: / L^2 = {(lam - pred) / L ** 2:+.2f})')
    r3 &= abs(lam - pred) < 12 * L * L
ok &= r3
print('rule 3 ->', 'PASS' if r3 else 'FAIL')
print('P9 PASS' if ok else 'P9 FAIL')
sys.exit(0 if ok else 1)
