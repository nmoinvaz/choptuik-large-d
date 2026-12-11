"""Large-d behaviour of the unstable rate lam*(d) of the explicit cubic-NLW blowup (l = 0), from nlw_ss.py.
  nlw_largeD.py roots --out FILE [--dlist 20,30,...]   lam*(d) at two resolutions each (series length N and digits)
  nlw_largeD.py planted                                fit control: planted limit and 1/d coefficients, pass if error < 1e-6
  nlw_largeD.py fit --in FILE [--ks 3,4,5,6,7] [--dmins 20,30,40,60] [--logs J] [--dps P]
                                                       fit of the stored rates; prints the limit for each fit choice;
                                                       --logs J adds log(d)/d^2 .. log(d)/d^(J+1) to the basis
  nlw_largeD.py eigfun --in FILE                       f*(rho)/f*(0) at large d against 1 - 6 rho^2/d and (1+3 rho^2/(d-4))^-2
lam*(d) is the real zero of E above 1 (the zero at 1 is the time translation).
"""
import sys, os, json, time, argparse
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nlw_ss as S

DLIST = [20, 25, 30, 40, 50, 60, 80, 100, 130, 160, 200, 250, 300, 400]


def resolution(d, k=1):
    """(N, dps): the series at x = 1/2 needs N ~ 7.5 d terms (coefficients grow like n^(d/2)) and the zero of E sits
    below the working scale by about 2^-(d/2), so dps = 60 + d/2 + 20; k = 1 and 2 are the two resolutions."""
    N = int(7.5 * d + 300); dps = int(80 + d / 2)
    return (N, dps) if k == 1 else (int(1.3 * N), dps + 30)


def lam_star(d, guess, k):
    N, dps = resolution(d, k)
    mp.mp.dps = dps
    pr = S.Prob(mp.mpf(d), 0, 1, N)
    t0 = time.time()
    lam = S.newton_real(pr, mp.mpf(guess))
    return lam, N, dps, time.time() - t0


def cmd_roots(a):
    ds = [int(x) for x in a.dlist.split(',')] if a.dlist else DLIST
    guess = mp.mpf(2) + mp.mpf('4.4') / 20
    with open(a.out, 'a') as fh:
        prev = None
        for d in ds:
            if prev is not None:
                guess = 2 + prev[1] / d              # keep (lam - 2) d from the previous d
            l1, N1, p1, t1 = lam_star(d, guess, 1)
            l2, N2, p2, t2 = lam_star(d, l1, 2)
            mp.mp.dps = max(p1, p2)
            agree = -mp.log10(abs(l1 - l2) / abs(l2)) if l1 != l2 else mp.inf
            rec = {'d': d, 'lam': mp.nstr(l2, p2 - 30), 'N1': N1, 'dps1': p1, 'N2': N2, 'dps2': p2,
                   'agree_digits': mp.nstr(agree, 5), 'seconds': round(t1 + t2, 1)}
            fh.write(json.dumps(rec) + '\n'); fh.flush()
            print(json.dumps({k: rec[k] for k in ('d', 'agree_digits', 'seconds')}),
                  mp.nstr(l2, 25), flush=True)
            prev = (d, (l2 - 2) * d)


# ---- fits in 1/d ----
def fit_limit(ds, ys, K, dps=60):
    """Least-squares fit y = L + sum_{k=1..K} c_k / d^k in multiprecision (normal equations are not used: QR via
    mp.qr_solve). Returns L."""
    mp.mp.dps = dps
    A = mp.matrix(len(ds), K + 1); b = mp.matrix(len(ds), 1)
    for i, (d, y) in enumerate(zip(ds, ys)):
        for k in range(K + 1):
            A[i, k] = mp.mpf(d)**(-k)
        b[i] = y
    x, res = mp.qr_solve(A, b)
    return x[0], x


def fits(ds, ys, Ks, dmins):
    out = []
    for dmin in dmins:
        sel = [(d, y) for d, y in zip(ds, ys) if d >= dmin]
        for K in Ks:
            if len(sel) < K + 2:
                continue
            L, x = fit_limit([s[0] for s in sel], [s[1] for s in sel], K)
            out.append({'dmin': dmin, 'K': K, 'n': len(sel), 'L': L, 'c1': x[1]})
    return out


def cmd_planted(a):
    """Planted truth: lam(d) = L0 + sum c_k / d^k with L0 = 2 + pi/1e3 (not a number the fit can guess), c_k of the size
    seen in the real data, on the real d grid, rounded to the digits of the real data. Pass: |L - L0| < 1e-6 for the
    fit used on the real data (K = 6, d >= 20). Control: the fit with the 1/d term dropped (a wrong basis) must miss."""
    mp.mp.dps = 60
    L0 = 2 + mp.pi / 1000
    cs = [mp.mpf(x) for x in ('4.2', '-9.5', '30.0', '-80.0', '150.0', '-200.0', '150.0', '-60.0')]
    ds = DLIST
    ys = [mp.nstr(L0 + sum(c / mp.mpf(d)**(k + 1) for k, c in enumerate(cs)), 40) for d in ds]
    ys = [mp.mpf(y) for y in ys]
    ok = True
    for K in (4, 5, 6, 7):
        L, _ = fit_limit(ds, ys, K)
        err = abs(L - L0)
        print('planted K=%d  L-L0 = %s' % (K, mp.nstr(err, 3)))
        if K == 6:
            ok &= bool(err < mp.mpf('1e-6'))
    # control: a basis without the 1/d term cannot represent the data, so the limit must be wrong
    A = mp.matrix(len(ds), 6); b = mp.matrix(len(ds), 1)
    for i, (d, y) in enumerate(zip(ds, ys)):
        A[i, 0] = 1
        for k in range(1, 6):
            A[i, k] = mp.mpf(d)**(-(k + 1))
        b[i] = y
    x, _ = mp.qr_solve(A, b)
    miss = abs(x[0] - L0)
    print('control (no 1/d term) |L-L0| =', mp.nstr(miss, 3), '(must exceed 1e-6)')
    ok &= bool(miss > mp.mpf('1e-6'))
    print('PLANTED FIT', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def load(path):
    rows = [json.loads(l) for l in open(path)]
    rows.sort(key=lambda r: r['d'])
    return rows


def fit_basis(ds, ys, funcs, dps):
    mp.mp.dps = dps
    A = mp.matrix(len(ds), len(funcs)); b = mp.matrix(len(ds), 1)
    for i, (d, y) in enumerate(zip(ds, ys)):
        for k, f in enumerate(funcs):
            A[i, k] = f(mp.mpf(d))
        b[i] = y
    x, _ = mp.qr_solve(A, b)
    return x


def cmd_fit(a):
    rows = load(a.inp)
    mp.mp.dps = a.dps
    ds = [r['d'] for r in rows]; ys = [mp.mpf(r['lam']) for r in rows]
    for dmin in [int(x) for x in a.dmins.split(',')]:
        sel = [(d, y) for d, y in zip(ds, ys) if d >= dmin]
        for K in [int(x) for x in a.ks.split(',')]:
            if len(sel) < K + 2 + a.logs:
                continue
            funcs = [(lambda d, k=k: d**(-k)) for k in range(K + 1)]
            funcs += [(lambda d, j=j: mp.log(d) * d**(-(2 + j))) for j in range(a.logs)]
            x = fit_basis([s[0] for s in sel], [s[1] for s in sel], funcs, a.dps)
            extra = '' if not a.logs else '  log coeffs: ' + ' '.join(mp.nstr(x[K + 1 + j], 4) for j in range(a.logs))
            print('dmin=%3d K=%2d n=%2d  L = %s  L-2 = %s  c1 = %s  c2 = %s%s' % (
                dmin, K, len(sel), mp.nstr(x[0], 14), mp.nstr(x[0] - 2, 4), mp.nstr(x[1], 14), mp.nstr(x[2], 10), extra))


def cmd_eigfun(a):
    """f*(rho)/f*(0) at rho = 0.5 and 1 for the stored d >= 20: d (f/f(0) - 1) -> -6 rho^2 (the y-translation profile
    (1+3 eta)^-2 = 1 - 6 eta + ... at eta = rho^2/d), and d^2 (f/f(0) (1+3 rho^2/(d-4))^2 - 1) -> const * rho^2."""
    rows = load(a.inp)
    for r in rows:
        d = r['d']
        if d not in (20, 50, 100, 200, 400):
            continue
        N, dps = resolution(d, 1); mp.mp.dps = dps
        pr = S.Prob(mp.mpf(d), 0, 1, N); lam = mp.mpf(r['lam'])
        y0, _, _, _ = pr.parts(lam)
        aa = (mp.mpf(d) - 1) / 3; cc = (mp.mpf(d) - 4) / 3

        def f0(rho):
            x = aa * rho**2 / (cc + rho**2)
            v, _ = S.horner(y0, x)
            return mp.re((aa - x)**((lam + 1) / 2) * v)
        out = []
        for rho in ('0.5', '1'):
            rho = mp.mpf(rho); q = f0(rho) / f0(mp.mpf(0))
            out.append('rho=%s: d(f/f0-1)=%s  d^2(f/f0*(1+3rho^2/(d-4))^2-1)=%s' % (
                mp.nstr(rho, 2), mp.nstr((q - 1) * d, 8), mp.nstr((q * (1 + 3 * rho**2 / (d - 4))**2 - 1) * d**2, 6)))
        print('d=%3d  %s' % (d, '  |  '.join(out)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['roots', 'planted', 'fit', 'eigfun'])
    ap.add_argument('--out'); ap.add_argument('--in', dest='inp'); ap.add_argument('--dlist', default='')
    ap.add_argument('--ks', default='3,4,5,6,7'); ap.add_argument('--dmins', default='20,30,40,60')
    ap.add_argument('--logs', type=int, default=0); ap.add_argument('--dps', type=int, default=120)
    a = ap.parse_args()
    {'roots': cmd_roots, 'planted': cmd_planted, 'fit': cmd_fit, 'eigfun': cmd_eigfun}[a.cmd](a)


if __name__ == '__main__':
    main()
