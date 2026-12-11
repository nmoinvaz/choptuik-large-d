"""Nearest singularity of alpha_max(u) from the Taylor coefficients about u = c (series_center.py b_*.csv), by the
differential approximants of sing.py; the series about u = 0 by re-expansion (series.csv).

Usage: analyze_center.py K scale Klist series.csv singularity.csv b_a.csv [b_b.csv ...] --centers=c_a,c_b,...
  For each b file (center c = the number in its name, read from `centers`: --centers=c1,c2,...), the DA for each K in
  Klist (comma list, K <= the file's last k): location u_s = c + s (s relative to the center), exponent e of
  (1 - u/u_s)^e, the 10-90 percentile spread of the approximants (an estimator range, not an enclosure).
  series.csv: a_k, k = 0..Kout, by re-expansion from the first center, with the noise-propagated stated error and the
  truncation estimate (the last included term of the sum).
"""
import sys, csv
import mpmath as mp
import sing
from series_center import reexpand

mp.mp.dps = 90


def load_b(fn):
    rows = list(csv.reader(open(fn)))[1:]
    return [mp.mpf(r[1]) for r in rows], [mp.mpf(r[2]) for r in rows]


def main():
    args = sys.argv[1:]
    opt = lambda n, d: next((x.split('=', 1)[1] for x in args if x.startswith('--%s=' % n)), d)
    pos = [a for a in args if not a.startswith('--')]
    K, scale, Klist, outseries, outsing = int(pos[0]), float(pos[1]), [int(t) for t in pos[2].split(',')], pos[3], pos[4]
    files = pos[5:]
    centers = [mp.mpf(t) for t in opt('centers', '').split(',')]
    Lmax, depth = int(opt('Lmax', '4')), int(opt('depth', '2'))
    rows = []
    for fn, c in zip(files, centers):
        b, e = load_b(fn)
        for Kd in Klist:
            if Kd > len(b):
                continue
            res = sing.da_singularity(b[:Kd], scale, Lmax=Lmax, depth=depth, tol=float(opt('ctol', '0.02')), frac=float(opt('frac', '0.35')), origin_s=(-c if opt('skip_origin', '1') == '1' else None))
            if res is None:
                print('c = %s K = %d: no cluster' % (mp.nstr(c, 3), Kd)); continue
            u = c + res['s']
            print('c = %s  K = %2d  u_s = %s  |u_s| = %s  arg = %s  D_s = %s  exponent %s (+-%s)  spread of u_s %s  support %d/%d' % (
                mp.nstr(c, 3), Kd, mp.nstr(u, 7), mp.nstr(abs(u), 6), mp.nstr(mp.arg(u), 5), mp.nstr(1/u, 6), mp.nstr(mp.re(res['e']), 5),
                mp.nstr(res['spread_e'], 2), mp.nstr(res['spread_s'], 2), res['support'], res['napprox']), flush=True)
            rows.append((c, Kd, u, res))
    with open(outsing, 'w') as fh:
        fh.write('center,K,u_re,u_im,radius,arg,D_re,D_im,exponent,spread_exponent,spread_u,support,napprox\n')
        for c, Kd, u, res in rows:
            D = 1/u
            fh.write('%s,%d,%s,%s,%s,%s,%s,%s,%s,%s,%s,%d,%d\n' % (
                mp.nstr(c, 4), Kd, mp.nstr(mp.re(u), 12), mp.nstr(mp.im(u), 12), mp.nstr(abs(u), 12), mp.nstr(mp.arg(u), 8),
                mp.nstr(mp.re(D), 10), mp.nstr(mp.im(D), 10), mp.nstr(mp.re(res['e']), 8), mp.nstr(res['spread_e'], 3),
                mp.nstr(res['spread_s'], 3), res['support'], res['napprox']))
    # series about 0 from the first center
    b, e = load_b(files[0])
    c = centers[0]
    Kb = len(b) - 1
    Kout = int(opt('Kout', str(Kb//2)))
    a = reexpand(b, c, mp.mpf(0), Kout)
    with open(outseries, 'w') as fh:
        fh.write('k,a_k,stated_error,noise_part,truncation_part,from_center\n')
        for k in range(Kout + 1):
            noise = sum(e[m]*mp.binomial(m, k)*c**(m - k) for m in range(k, Kb + 1))
            trunc = abs(mp.binomial(Kb, k)*b[Kb]*c**(Kb - k))
            fh.write('%d,%s,%s,%s,%s,%s\n' % (k, mp.nstr(a[k], 40), mp.nstr(noise + trunc, 3), mp.nstr(noise, 3), mp.nstr(trunc, 3), mp.nstr(c, 3)))
    print('series about 0 (first center c = %s), a_1..a_8:' % mp.nstr(c, 3))
    for k in range(1, min(Kout, 8) + 1):
        print('  a_%d = %s' % (k, mp.nstr(a[k], 18)))


if __name__ == '__main__':
    main()
