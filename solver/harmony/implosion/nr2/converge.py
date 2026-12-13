"""Convergence filter on the raw runs of sweep.py.

An eigenvalue z of the reference run (the finest run of the first domain) in the window (Re > 0, |Im| < imax) is KEPT if
every run of the set has an eigenvalue within tol of it: the runs are several N' at xmax ~ 1.126, and the finest runs at
xmax = 1 (sonic point at the end node) and xmax ~ 1.24-1.3.  Spurious eigenvalues move with N' or with xmax and fail.
'spread' is max - min of the matched values over the runs (a consistency spread, not an enclosure).
  converge.py FILE.jsonl --imax 20 [--tol 1e-6] [--json OUT]
"""
import sys, os, json, argparse
import numpy as np


def load(fn):
    runs = {}
    for line in open(fn):
        d = json.loads(line)
        runs.setdefault((d['n'], d['ell']), []).append(d)
    return runs


def classify(runs, imax, tol, rmin=0.0):
    """runs: list of run dicts for one (n, ell).  Returns kept list, rejected list."""
    ref_dom = min(r['js'] / r['Np'] for r in runs if r['js'] > 0)
    d1 = [r for r in runs if r['js'] > 0 and abs(r['js'] / r['Np'] - ref_dom) < 0.02]
    ref = max(d1, key=lambda r: r['Np'])
    sets = [np.array([complex(a, b) for a, b in r['lam']]) for r in runs]
    zr = np.array([complex(a, b) for a, b in ref['lam']])
    cand = zr[(zr.real > rmin) & (np.abs(zr.imag) < imax)]
    kept, rej = [], []
    for z in cand:
        vals = []; fails = []
        for r, w in zip(runs, sets):
            k = np.argmin(np.abs(w - z))
            if abs(w[k] - z) < tol:
                vals.append(w[k])
            else:
                fails.append((r['Np'], r['js'], float(abs(w[k] - z))))
        vals = np.array(vals + [z])
        spread = max(np.max(np.abs(vals.real - z.real)), np.max(np.abs(vals.imag - z.imag)))
        (kept if not fails else rej).append(dict(lam=[z.real, z.imag], spread=float(spread), fails=fails, nmatch=len(vals) - 1))
    return kept, rej


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('file'); ap.add_argument('--imax', type=float, default=20.0)
    ap.add_argument('--tol', type=float, default=1e-6); ap.add_argument('--json', default='')
    ap.add_argument('--rmin', type=float, default=0.0)
    a = ap.parse_args()
    runs = load(a.file)
    out = {}
    for (n, ell), rs in sorted(runs.items()):
        kept, rej = classify(rs, a.imax, a.tol, a.rmin)
        out[f'{n},{ell}'] = dict(kept=kept, rejected=rej, nruns=len(rs))
        print(f'n {n} l {ell}: {len(rs)} runs, kept {len(kept)}, rejected {len(rej)}')
        for k in kept:
            z = k['lam']
            print(f'   {z[0]:+.12f} {z[1]:+.12f}j   spread {k["spread"]:.1e}')
        for k in rej:
            z = k['lam']
            print(f'   (rejected {z[0]:+.8f} {z[1]:+.8f}j  fails in {len(k["fails"])} runs, e.g. N\'={k["fails"][0][0]} js={k["fails"][0][1]} dist {k["fails"][0][2]:.1e})')
    if a.json:
        json.dump(out, open(a.json, 'w'), indent=1)


if __name__ == '__main__':
    main()
