"""Acceptance checks and sweeps for nlw_ss.py (unstable modes of the cubic NLW blowup). Exit code 0 only if every
check passes. Every check can fail: --mutate=coef (potential x 1.01) and --mutate=sign (potential x -1) must make
`check` exit non-zero, and `selftest` runs both and requires that.
  nlw_checks.py check [--mutate=coef|sign]     d = 7: planted zeros, exact modes, counts (two contours, two resolutions)
  nlw_checks.py selftest                       the mutations above must fail the checks
  nlw_checks.py sweep --dmin 5 --dmax 12 --lmax 6 --out FILE [--procs 4]   counts per (d, l), two contours
"""
import sys, json, time, argparse, os
import multiprocessing as mpx
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nlw_ss as S

KAPPA = {'': 1, 'coef': '1.01', 'sign': -1}
# (re0, re1, im, N, dps) pairs: the second changes the contour and the resolution together
CONTOURS = [('0.02', '20', '20', 260, 40), ('0.1', '30', '30', 400, 60)]


def mult(d, ell):
    from math import comb
    d = int(d)
    if ell < 2:
        return 1 if ell == 0 else d
    return comb(d + ell - 1, ell) - comb(d + ell - 3, ell - 2)


def one_count(task):
    d, ell, ci, kappa = task
    re0, re1, im, N, dps = CONTOURS[ci]
    mp.mp.dps = dps
    pr = S.Prob(mp.mpf(d), ell, mp.mpf(kappa), N)
    t0 = time.time()
    r = S.count(pr, mp.mpf(re0), mp.mpf(re1), mp.mpf(im), '0.2')
    r.update(d=d, ell=ell, contour=ci, re0=re0, re1=re1, im=im, N=N, dps=dps, kappa=str(kappa),
             seconds=round(time.time() - t0, 1))
    return r


def planted_winding():
    """Winding code on a function with known zeros: 4 zeros inside the box, a pole, and a mutated copy."""
    mp.mp.dps = 30
    zs = [mp.mpf(1), mp.mpf(3), mp.mpc(2, 5), mp.mpc(2, -5)]

    def f(z, zs=zs, pole=mp.mpf(8)):
        out = mp.mpc(1)
        for q in zs:
            out *= (z - q)
        return out * mp.exp(z / 10) / (z - pole)
    w, mx, _ = S.winding(f, mp.mpf('0.2'), mp.mpf('0.02'), mp.mpf(20), -mp.mpf(20), mp.mpf(20))
    zs2 = zs[:3]
    w2, _, _ = S.winding(lambda z: f(z, zs2), mp.mpf('0.2'), mp.mpf('0.02'), mp.mpf(20), -mp.mpf(20), mp.mpf(20))
    # 4 zeros - 1 pole = 3, and the mutated copy (one zero dropped) = 2
    return abs(w - 3) < 1e-8 and abs(w2 - 2) < 1e-8, mp.nstr(w, 8), mp.nstr(w2, 8)


def check(mut, fast=False):
    kappa = KAPPA[mut]
    ok = True; out = []
    good, w, w2 = planted_winding()
    out.append({'check': 'planted_winding_zeros_minus_pole', 'pass': bool(good), 'w': w, 'w_dropped_zero': w2})
    ok &= good
    mp.mp.dps = 40
    # exact modes at d = 7 (E zero, eigenfunction equal to the closed form) and a non-eigenvalue
    for ell, lam in ((0, 1), (0, 3), (1, 0), (1, 1)):
        pr = S.Prob(mp.mpf(7), ell, mp.mpf(kappa), 260)
        z = S.zero_test(pr, mp.mpf(lam))
        mm = S.eigenfunction_mismatch(pr, mp.mpf(lam))
        good = bool(z < mp.mpf('1e-30') and mm is not None and mm < mp.mpf('1e-30'))
        out.append({'check': 'exact_mode_d7', 'ell': ell, 'lam': lam, 'E_zero_test': mp.nstr(z, 3),
                    'eigfun_mismatch': None if mm is None else mp.nstr(mm, 3), 'pass': good})
        ok &= good
    if fast and not ok:
        return ok, out
    pr = S.Prob(mp.mpf(7), 0, mp.mpf(kappa), 260)
    z2 = S.zero_test(pr, mp.mpf(2))
    out.append({'check': 'lam2_is_not_an_eigenvalue', 'E_zero_test': mp.nstr(z2, 3), 'pass': bool(z2 > mp.mpf('0.1'))})
    ok &= bool(z2 > mp.mpf('0.1'))
    # the proved count at d = 7: Re lam > 0 has {1, 3} for l = 0, {1} for l = 1 (0 is on the boundary), none for l >= 2;
    # with multiplicity 2 + d = 9, the paper's co-dimension 9
    expect = {0: 2, 1: 1, 2: 0, 3: 0, 4: 0, 5: 0, 6: 0}
    tasks = [(7, ell, ci, kappa) for ell in expect for ci in range(len(CONTOURS))]
    with mpx.get_context('spawn').Pool(4) as pool:
        res = pool.map(one_count, tasks)
    for r in res:
        good = bool(r['count'] == expect[r['ell']] and r['ok'])
        out.append({'check': 'count_d7', 'ell': r['ell'], 'contour': r['contour'], 'count': r['count'],
                    'expected': expect[r['ell']], 'phase_ok': r['ok'], 'pass': good})
        ok &= good
    tot = [sum(mult(7, r['ell']) * r['count'] for r in res if r['contour'] == ci) for ci in range(len(CONTOURS))]
    good = all(t == 9 for t in tot)
    out.append({'check': 'codimension_9_with_multiplicity', 'totals': tot, 'pass': good}); ok &= good
    return ok, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['check', 'selftest', 'sweep'])
    ap.add_argument('--mutate', default='')
    ap.add_argument('--dmin', type=int, default=5); ap.add_argument('--dmax', type=int, default=12)
    ap.add_argument('--lmax', type=int, default=6); ap.add_argument('--out'); ap.add_argument('--procs', type=int, default=4)
    ap.add_argument('--dlist', default=''); ap.add_argument('--fast', action='store_true')
    a = ap.parse_args()
    mut = a.mutate.replace('--mutate=', '')
    if a.cmd == 'check':
        ok, out = check(mut, a.fast)
        for o in out:
            print(json.dumps(o))
        print('ALL CHECKS PASS' if ok else 'CHECK FAILED')
        sys.exit(0 if ok else 1)
    if a.cmd == 'selftest':
        import subprocess
        bad = 0
        for m in ('coef', 'sign'):
            rc = subprocess.call([sys.executable, '-I', os.path.abspath(__file__), 'check', '--fast', '--mutate=' + m],
                                 stdout=subprocess.DEVNULL)
            print('mutation', m, 'check exit code', rc, '(must be non-zero)')
            bad += (rc == 0)
        sys.exit(1 if bad else 0)
    if a.cmd == 'sweep':
        ds = [int(x) for x in a.dlist.split(',')] if a.dlist else range(a.dmin, a.dmax + 1)
        tasks = [(d, ell, ci, 1) for d in ds for ell in range(a.lmax + 1) for ci in range(len(CONTOURS))]
        tasks.sort(key=lambda t: (-t[0], -t[1]))     # hardest first
        with mpx.get_context('spawn').Pool(a.procs) as pool, open(a.out, 'a') as fh:
            for r in pool.imap_unordered(one_count, tasks):
                fh.write(json.dumps(r) + '\n'); fh.flush()
                print(json.dumps({k: r[k] for k in ('d', 'ell', 'contour', 'count', 'ok', 'seconds')}), flush=True)


if __name__ == '__main__':
    main()
