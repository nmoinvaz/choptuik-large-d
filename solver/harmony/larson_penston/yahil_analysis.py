"""Merge the segments of a continuation, check them, and summarize the family.
 - segments overlap at their end points: the same m solved by two runs (one by continuation, one started from a
   lower-precision guess) must agree to --tol (default 1e-30);
 - node / saddle: the eigenvalue ratio D1(other)/D1(LP) of the sonic point (stored per point) changes sign where the
   other eigenvalue vanishes; its root in g is found from a cubic through the four nearest points (the spread
   against the linear interpolation is the quoted +-);
 - the approach to g = 4/3: local exponents d ln x / d ln(1/eps), eps = 4/3 - g, of y_s, R0, w_s, L from consecutive points.
usage: yahil_analysis.py <merged.jsonl out> <seg1.jsonl> <seg2.jsonl> ... [--tol 1e-30]"""
import sys, json, argparse
import mpmath as mp

mp.mp.dps = 80


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('segs', nargs='+'); ap.add_argument('--tol', type=float, default=1e-30)
    a = ap.parse_args()
    by_m = {}
    ok = True
    for path in a.segs:
        for l in open(path):
            r = json.loads(l)
            if not r['ok']:
                continue
            if r['m'] in by_m:
                o = by_m[r['m']]
                d = max(abs(mp.mpf(o[k]) - mp.mpf(r[k])) for k in ('R0', 'ws', 'ys'))
                good = d < mp.mpf(a.tol)
                print('overlap m = %d (g = %.9f): runs differ by %s  %s' % (r['m'], r['g'], mp.nstr(d, 3), 'ok' if good else 'FAIL'))
                ok &= good
                continue
            by_m[r['m']] = r
    rows = [by_m[m] for m in sorted(by_m)]
    with open(a.out, 'w') as f:
        for r in rows:
            f.write(json.dumps(r) + '\n')
    print('merged %d points, g from %.9f to %.9f (eps = 4/3 - g from %.3e to %.3e)' % (
        len(rows), rows[0]['g'], rows[-1]['g'], 4 / 3 - rows[0]['g'], 4 / 3 - rows[-1]['g']))
    # largest step in g
    gs = [r['g'] for r in rows]
    print('largest gap in g between consecutive points: %.6f' % max(b - a_ for a_, b in zip(gs, gs[1:])))
    # all solves met their floor
    bad = [r['m'] for r in rows if r['F'] > 2.0 ** (-r['bits'] + 12)]
    print('points above the Newton bound 2^(-bits+12):', bad if bad else 'none')
    ok &= not bad
    # node / saddle
    pts = [(r['g'], r['D1'][1] / r['D1'][0]) for r in rows if r.get('D1')]
    ch = [i for i in range(len(pts) - 1) if pts[i][1] * pts[i + 1][1] < 0]
    for i in ch:
        lo = max(0, i - 1); hi = min(len(pts), i + 3)
        xs = [mp.mpf(p[0]) for p in pts[lo:hi]]; ys = [mp.mpf(p[1]) for p in pts[lo:hi]]
        (g0, r0), (g1, r1) = pts[i], pts[i + 1]
        gl = g0 - r0 * (g1 - g0) / (r1 - r0)                      # linear
        # inverse Lagrange (cubic): g at ratio = 0
        s = mp.mpf(0)
        for j in range(len(xs)):
            t = xs[j]
            for k in range(len(xs)):
                if k != j:
                    t *= (0 - ys[k]) / (ys[j] - ys[k])
            s += t
        print('eigenvalue ratio changes sign between g = %.7f and %.7f; root g_n = %s (cubic), %.7f (linear); node below, saddle above'
              % (g0, g1, mp.nstr(s, 8), gl))
    print('eigenvalue ratio at the ends: %.4f (g = %.5f), %.4f (g = %.7f)' % (pts[0][1], pts[0][0], pts[-1][1], pts[-1][0]))
    disc = [r['disc'] for r in rows if 'disc' in r]
    print('sonic slope discriminant: min %.4g, max %.4g (positive everywhere: %s)' % (min(disc), max(disc), min(disc) > 0))
    ok &= min(disc) > 0
    print('local exponents d ln x / d ln(1/eps) between consecutive points near 4/3 (not fits):')
    print('%11s %9s %9s %9s %9s' % ('eps', 'ys', 'R0', 'ws', 'L'))
    last = rows[-14:]
    for p, q in zip(last, last[1:]):
        e1, e2 = 4 / 3 - p['g'], 4 / 3 - q['g']
        lr = mp.log(e1 / e2)
        ex = lambda k: float(mp.log(abs(mp.mpf(q[k]) / mp.mpf(p[k]))) / lr)
        print('%11.3e %9.4f %9.4f %9.5f %9.4f' % (e2, ex('ys'), ex('R0'), ex('ws'), ex('L')))
    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
