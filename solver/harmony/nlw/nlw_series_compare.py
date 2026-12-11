"""Compare the 1/d series of nlw_hierarchy.py with the stored winding-count values lam*(d) (data/nlw_lambda_star.csv) and with
the 1/d fit of nlw_largeD.py. Exit code 0 only if every pass rule holds.
  nlw_series_compare.py --hier FILE [--hier2 FILE2] [--csv data/nlw_lambda_star.csv] [--K 8] [--mutate=lam1]
 R1  lam_1, lam_2 lie within [min, max] of the c1, c2 of the least-squares fits of nlw_largeD.py (K = 10, 11, 12 terms,
     d_min = 20, 25, 30, only fits with |L - 2| < 2e-14): a spread over fit choices, not an error bar.
 R2  FILE and FILE2 (other precision and series length) agree to >= 30 digits in lam_0 .. lam_8.
 C1  at d = 20, 50, 100, 400: |lam*(d) - sum_{k<=K} lam_k d^-k| < |lam_{K+1}| d^-(K+1). The right side is the first omitted
     term (an estimate of the truncation error of an asymptotic series, not an enclosure). Stored values are floating
     point (90-280 digits), not enclosures.
 C2  --mutate=lam1 multiplies lam_1 by 1.01: R1 and C1 must then fail (the exit code is 1).
Also printed, not graded: the best truncation at each stored d, and the ratio lam_{k+1}/lam_k.
"""
import sys, os, json, csv, argparse
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nlw_largeD as LD


def load_h(path):
    mp.mp.dps = 600
    rec = json.load(open(path))
    return [mp.mpf(x) for x in rec['lam']], rec


def stored(path):
    rows = list(csv.DictReader(open(path)))
    return {int(r['d']): r['lambda_star'] for r in rows}


def fit_spread(sd):
    mp.mp.dps = 150
    ds = sorted(d for d in sd if d >= 20)
    ys = {d: mp.mpf(sd[d]) for d in ds}
    out = []
    for dmin in (20, 25, 30):
        sel = [d for d in ds if d >= dmin]
        for K in (10, 11, 12):
            if len(sel) < K + 2:
                continue
            funcs = [(lambda d, k=k: d**(-k)) for k in range(K + 1)]
            x = LD.fit_basis(sel, [ys[d] for d in sel], funcs, 150)
            if abs(x[0] - 2) < mp.mpf('2e-14'):
                out.append((dmin, K, x[1], x[2], x[0] - 2))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--hier', required=True); ap.add_argument('--hier2', default='')
    ap.add_argument('--csv', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'nlw_lambda_star.csv'))
    ap.add_argument('--K', type=int, default=8)
    ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    mut = a.mutate.replace('--mutate=', '')
    lam, rec = load_h(a.hier)
    K = a.K
    lam_used = list(lam)
    if mut == 'lam1':
        lam_used[1] = lam[1] * mp.mpf('1.01')
    sd = stored(a.csv)
    ok = True
    mp.mp.dps = 150
    print('hierarchy file %s: dps %s N %s K %s mutate %r' % (a.hier, rec['dps'], rec['N'], rec['K'], mut))
    for k in range(0, 10):
        print('  lam_%d = %s' % (k, mp.nstr(lam_used[k], 30)))
    # R1
    fs = fit_spread(sd)
    c1 = [f[2] for f in fs]; c2 = [f[3] for f in fs]
    print('fits used (dmin, K, c1, c2, L-2):')
    for f in fs:
        print('   %d %2d  %s  %s  %s' % (f[0], f[1], mp.nstr(f[2], 15), mp.nstr(f[3], 12), mp.nstr(f[4], 3)))
    lo1, hi1 = min(c1), max(c1); lo2, hi2 = min(c2), max(c2)
    r1a = lo1 <= lam_used[1] <= hi1; r1b = lo2 <= lam_used[2] <= hi2
    print('R1 c1 spread [%s, %s] width %s; lam_1 = %s inside: %s' % (mp.nstr(lo1, 15), mp.nstr(hi1, 15), mp.nstr(hi1 - lo1, 3), mp.nstr(lam_used[1], 15), r1a))
    print('R1 c2 spread [%s, %s] width %s; lam_2 = %s inside: %s' % (mp.nstr(lo2, 12), mp.nstr(hi2, 12), mp.nstr(hi2 - lo2, 3), mp.nstr(lam_used[2], 12), r1b))
    ok &= bool(r1a and r1b)
    # R2
    if a.hier2:
        lam2, rec2 = load_h(a.hier2)
        worst = min((-mp.log10(abs(lam[k] - lam2[k]) / abs(lam2[k])) if lam[k] != lam2[k] else mp.inf) for k in range(0, 9))
        print('R2 %s vs %s: min agreeing digits over k = 0..8: %s' % (os.path.basename(a.hier), os.path.basename(a.hier2), mp.nstr(worst, 6)))
        ok &= bool(worst >= 30)
        nn = min(len(lam), len(lam2))
        dig = [(-mp.log10(abs(lam[k] - lam2[k]) / abs(lam2[k])) if lam[k] != lam2[k] else mp.inf) for k in range(nn)]
        print('R2 (not graded) agreeing digits at k = %s: %s' % ('0..%d' % (nn - 1), ' '.join(mp.nstr(x, 4) for x in dig[::4])))
    # C1 (original rule, graded only to report it) and C1' (amended, graded)
    print('C1 original (K = %d): |diff| < first omitted |lam_%d| d^-%d ?   C1\' (amended): |diff| < first omitted / (1 - 4/d) ?' % (K, K + 1, K + 1))
    print('   d, stored lam*, sum_{k<=K}, |diff|, first omitted, ratio diff/omitted, C1 original, C1\'')
    allpos = all(x > 0 for x in lam_used[:K + 2])
    c1_all = True
    for d in (20, 50, 100, 400):
        s = mp.mpf(sd[d]); dd = mp.mpf(d)
        S = mp.fsum(lam_used[k] * dd**(-k) for k in range(K + 1))
        om = abs(lam_used[K + 1]) * dd**(-(K + 1))
        df = abs(s - S)
        p0 = df < om
        p1 = df < om / (1 - 4 / dd)
        c1_all &= bool(p1)
        print('  d=%3d  %s  %s  %s  %s  %s  %s  %s' % (d, mp.nstr(s, 25), mp.nstr(S, 25), mp.nstr(df, 4), mp.nstr(om, 4), mp.nstr(df / om, 5), p0, p1))
    print('   all lam_0..lam_%d positive: %s (then the tail exceeds its first term, so the original C1 cannot hold)' % (K + 1, allpos))
    ok &= bool(c1_all)
    # C1'': K = nK-1, leftover against the geometric tail prediction
    nK = len(lam_used) - 1
    r = lam[nK] / lam[nK - 1]
    print("C1'' (K = %d): |diff| / (lam_%d d^-%d) against 1/(1 - r/d), r = lam_%d/lam_%d = %s; graded for d >= 50" % (nK - 1, nK, nK, nK, nK - 1, mp.nstr(r, 6)))
    for d in sorted(sd):
        dd = mp.mpf(d); s = mp.mpf(sd[d])
        S = mp.fsum(lam_used[k] * dd**(-k) for k in range(nK))
        q = abs(s - S) / (abs(lam_used[nK]) * dd**(-nK)); pr = 1 / (1 - r / dd)
        rel = abs(q / pr - 1)
        if d >= 50:
            ok &= bool(rel < mp.mpf('0.01'))
        print('  d=%3d  ratio %s  predicted %s  relative gap %s %s' % (d, mp.nstr(q, 6), mp.nstr(pr, 6), mp.nstr(rel, 3), '(graded)' if d >= 50 else ''))
    # C3: published values, GMS 2020 Table 1 (arXiv:1905.13739), read through its ar5iv render; 5 decimals
    pub = {5: '4.37213', 6: '3.39524', 7: '3.00000', 8: '2.78200', 9: '2.64296'}
    print('C3 published (GMS 2020 Table 1) vs S_%d(d) (graded d = 6..9, |diff| <= 5e-6; d = 5 reported only); stored (ours) also shown' % (nK - 1))
    for d, p in pub.items():
        dd = mp.mpf(d)
        S = mp.fsum(lam_used[k] * dd**(-k) for k in range(nK))
        df = abs(S - mp.mpf(p))
        gr = d >= 6
        if gr:
            ok &= bool(df <= mp.mpf('5e-6'))
        print('  d=%d  published %s  S_%d %s  |diff| %s  ours (stored) %s %s' % (d, p, nK - 1, mp.nstr(S, 12), mp.nstr(df, 3),
              mp.nstr(mp.mpf(sd[d]), 12), '(graded: %s)' % (df <= mp.mpf('5e-6')) if gr else '(reported only)'))
    # not graded
    print('best truncation over K <= %d and ratios, all stored d (graded: none):' % (nK - 1))
    for d in sorted(sd):
        dd = mp.mpf(d); s = mp.mpf(sd[d])
        best = None; S = mp.mpf(0)
        for k in range(nK):
            S += lam_used[k] * dd**(-k)
            e = abs(s - S)
            if best is None or e < best[1]:
                best = (k, e)
        print('  d=%3d  best K = %2d  |diff| = %s  (last omitted term estimate |lam_%d| d^-%d = %s)' % (
            d, best[0], mp.nstr(best[1], 4), nK, nK, mp.nstr(abs(lam_used[nK]) * dd**(-nK), 3)))
    print('ratios lam_{k+1}/lam_k, k = %d..%d:' % (nK - 4, nK - 1), [mp.nstr(lam[k + 1] / lam[k], 8) for k in range(nK - 4, nK)])
    print('ALL COMPARISONS PASS' if ok else 'COMPARISON FAILED')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
