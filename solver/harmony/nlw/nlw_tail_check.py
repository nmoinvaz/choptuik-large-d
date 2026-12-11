"""Sum the 1/d series of nlw_hierarchy.py past its last computed term and compare with lam*(d) at d where it is known.
The computed lam_k (k <= 40) satisfy lam_{k+1}/lam_k -> 4 (limit 1 +- 1e-12 after /4) and lam_k ~ C 4^k k^-alpha with
alpha = 0.5000000 +- 1e-9 (a fit to the ratios; nlw_tail_check.py prints it): the series has radius 1/4 (d = 4, where U is singular).
The tail model is lam_k = 4^k k^-1/2 sum_{j<J} c_j k^-j, fitted to J consecutive computed terms ending at k0, summed
to k = 800. Pass rule T1: error <= 3 x spread, and spread <= 1e-18 at d >= 7 (1e-15 at d = 5; 1e-12 at d <= 6 for the reported real rows). The values quoted are an extrapolation; the error bar is the spread over (J, k0) in {4,6,8,10} x {36,38,40}
(a spread over fit choices, not an enclosure).
 d = 7: lam* = 3 exactly [GS21, proved].  d = 5..12 other: the stored winding-count values (ours).
Planted truth (same code path): lam_k = binomial(2k, k), whose sum at eps = 1/d is (1 - 4/d)^(-1/2) exactly; same fit, k0 and J.
--mutate=alpha uses alpha = 1/4 in the tail model (wrong exponent); the planted check and d = 7 must then fail.
Usage: nlw_tail_check.py --hier FILE [--csv data/nlw_lambda_star.csv] [--mutate=alpha]
"""
import sys, os, json, csv, argparse
import mpmath as mp


def tail_sum(lam, d, J, k0, alpha, M=800):
    d = mp.mpf(d)
    ks = list(range(k0 - J + 1, k0 + 1))
    A = mp.matrix(J, J); b = mp.matrix(J, 1)
    for i, k in enumerate(ks):
        for j in range(J):
            A[i, j] = mp.mpf(k)**(-j)
        b[i] = lam[k] / (mp.mpf(4)**k * mp.mpf(k)**(-alpha))
    c = mp.lu_solve(A, b)
    S = mp.fsum(lam[k] * d**(-k) for k in range(k0 + 1))
    T = mp.fsum(mp.mpf(4)**k * mp.mpf(k)**(-alpha) * mp.fsum(c[j] * mp.mpf(k)**(-j) for j in range(J)) * d**(-k)
                for k in range(k0 + 1, M))
    return S + T


def extrapolate(lam, d, alpha):
    vals = [tail_sum(lam, d, J, k0, alpha) for J in (4, 6, 8, 10) for k0 in (36, 38, 40) if k0 < len(lam)]
    return sum(vals) / len(vals), min(vals), max(vals)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--hier', required=True)
    ap.add_argument('--csv', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'nlw_lambda_star.csv'))
    ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    mut = a.mutate.replace('--mutate=', '')
    mp.mp.dps = 120
    lam = [mp.mpf(x) for x in json.load(open(a.hier))['lam']]
    alpha = mp.mpf(1) / 4 if mut == 'alpha' else mp.mpf(1) / 2
    ok = True
    # alpha from the ratios
    J = 8; k0 = len(lam) - 2
    ks = list(range(k0 - J + 1, k0 + 1)); A = mp.matrix(J, J); b = mp.matrix(J, 1)
    for i, k in enumerate(ks):
        for j in range(J):
            A[i, j] = mp.mpf(k)**(-j)
        b[i] = lam[k + 1] / lam[k] / 4
    x = mp.lu_solve(A, b)
    print('ratio fit (J = 8, k = %d..%d): lam_{k+1}/lam_k/4 -> %s, alpha = %s' % (ks[0], ks[-1], mp.nstr(x[0], 12), mp.nstr(-x[1], 10)))
    # planted
    pl = [mp.binomial(2 * k, k) for k in range(len(lam))]
    print('planted lam_k = binomial(2k, k): sum_k lam_k d^-k = (1 - 4/d)^(-1/2); K = 40 partial sum, extrapolated, exact')
    for d in (5, 7, 12, 50):
        ex = (1 - mp.mpf(4) / d)**(-mp.mpf(1) / 2)
        m, lo, hi = extrapolate(pl, d, alpha)
        S = mp.fsum(pl[k] * mp.mpf(d)**(-k) for k in range(len(pl)))
        p = abs(m - ex) <= 3 * (hi - lo) and (hi - lo) <= (mp.mpf('1e-15') if d == 5 else mp.mpf('1e-18'))
        ok &= bool(p)
        print('  d=%2d  partial %s  extrapolated %s  spread %s  exact %s  |m-exact| %s  %s' % (
            d, mp.nstr(S, 15), mp.nstr(m, 20), mp.nstr(hi - lo, 3), mp.nstr(ex, 20), mp.nstr(abs(m - ex), 3), 'PASS' if p else 'FAIL'))
    # real
    rows = {int(r['d']): r['lambda_star'] for r in csv.DictReader(open(a.csv))}
    print('real series: extrapolated sum (spread over fit choices) vs d = 7 exact 3 and stored (ours) d = 5..12')
    for d in (5, 6, 7, 8, 9, 10, 11, 12):
        m, lo, hi = extrapolate(lam, d, alpha)
        ref = mp.mpf(3) if d == 7 else mp.mpf(rows[d])
        df = abs(m - ref)
        p = df <= 3 * (hi - lo) and (hi - lo) <= (mp.mpf('1e-12') if d <= 6 else mp.mpf('1e-18'))
        if d == 7:
            ok &= bool(p)
        print('  d=%2d  extrapolated %s  spread %s  reference %s (%s)  |diff| %s  %s' % (
            d, mp.nstr(m, 18), mp.nstr(hi - lo, 3), mp.nstr(ref, 18), 'exact, proved' if d == 7 else 'ours', mp.nstr(df, 3), 'PASS' if p else 'fail'))
    print('TAIL CHECK PASS (planted and d = 7)' if ok else 'TAIL CHECK FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
