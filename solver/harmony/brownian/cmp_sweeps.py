"""Pointwise |alpha_max(A) - alpha_max(B)| over the D two sweep_D.py files share.

  python3 cmp_sweeps.py a.jsonl b.jsonl [--tol=1e-34] [--mutate=shift]

Used for runs that differ in one setting (match point xmfac, precision, nl, an older file). Exit 1 when the
largest difference exceeds tol. --mutate=shift adds 1e-30 to B's values: the check must then fail.
"""
import sys, json
import mpmath as mp

mp.mp.dps = 80


def load(path):
    return {r['D']: mp.mpf(r['alpha_max']) for r in map(json.loads, open(path))}


if __name__ == '__main__':
    files = [a for a in sys.argv[1:] if not a.startswith('--')]
    tol = mp.mpf(next((a.split('=')[1] for a in sys.argv if a.startswith('--tol=')), '1e-34'))
    shift = mp.mpf('1e-30') if '--mutate=shift' in sys.argv else 0
    a, b = load(files[0]), load(files[1])
    common = sorted(set(a) & set(b), key=float)
    assert common, 'no common D'
    d = {D: abs(a[D] - b[D] - shift) for D in common}
    worst = max(d, key=d.get)
    print('%d common D (%s to %s); max |difference| = %s at D = %s; tol %s' % (
        len(common), common[0], common[-1], mp.nstr(d[worst], 3), worst, mp.nstr(tol, 2)))
    for D in common:
        if d[D] > tol:
            print('  over tol: D = %s, %s' % (D, mp.nstr(d[D], 3)))
    ok = d[worst] <= tol
    print('check', 'passes' if ok else 'FAILS')
    sys.exit(0 if ok else 1)
