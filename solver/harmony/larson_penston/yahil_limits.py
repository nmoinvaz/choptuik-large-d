"""Three-point power-law extrapolation of the family toward g = 4/3: x(eps) = x_inf + c eps^p, eps = 4/3 - g.
For each triple of points (eps1 > eps2 > eps3) of a stated spacing, p solves (x2 - x1)/(x3 - x2) = (eps2^p - eps1^p) /
(eps3^p - eps2^p) and x_inf follows.  The quoted +- is the spread of x_inf over the triples (different spacings and
positions among the last points): the spread over fit choices, not an error bar and not an enclosure.  A triple that has
no root p in (0.01, 3) is reported as 'none'.  This only tests whether a finite limit with a power-law approach fits;
a log-like growth would show as p drifting toward 0.
usage: yahil_limits.py <family.jsonl> [--last 14]"""
import sys, json, argparse
import mpmath as mp

mp.mp.dps = 50


def triple(e, x):
    e1, e2, e3 = e; x1, x2, x3 = x
    r = (x2 - x1) / (x3 - x2)
    f = lambda p: (e2 ** p - e1 ** p) / (e3 ** p - e2 ** p) - r
    # scan for a sign change in p
    grid = [mp.mpf(k) / 100 for k in range(1, 300)]
    prev = f(grid[0])
    for a, b in zip(grid, grid[1:]):
        cur = f(b)
        if prev * cur < 0:
            p = mp.findroot(f, (a, b), solver='bisect', tol=1e-25, maxsteps=200)
            c = (x2 - x1) / (e2 ** p - e1 ** p)
            return p, x1 - c * e1 ** p
        prev = cur
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp'); ap.add_argument('--last', type=int, default=14)
    a = ap.parse_args()
    rows = sorted((json.loads(l) for l in open(a.inp)), key=lambda r: r['m'])
    rows = [r for r in rows if r['ok']][-a.last:]
    eps = [mp.mpf(4) / 3 - (1 + mp.mpf(r['m']) / 2 ** 20) for r in rows]
    for key, name in (('ys', 'y_s'), ('R0', 'R0'), ('ws', 'w_s')):
        xs = [mp.mpf(r[key]) for r in rows]
        res = []
        n = len(rows)
        for step in (1, 2, 3):
            for i in range(0, n - 2 * step):
                idx = (i, i + step, i + 2 * step)
                out = triple([eps[j] for j in idx], [xs[j] for j in idx])
                if out:
                    res.append((out[0], out[1], idx))
        if not res:
            print('%s: no triple has a power-law root' % name)
            continue
        ps = [float(r[0]) for r in res]; xi = [float(r[1]) for r in res]
        # the last (smallest-eps) triples are the most relevant: report them separately
        tail = [r for r in res if r[2][2] >= n - 3]
        print('%s: %d triples; x_inf from %.5g to %.5g (median %.5g), p from %.3f to %.3f' % (
            name, len(res), min(xi), max(xi), sorted(xi)[len(xi) // 2], min(ps), max(ps)))
        print('    triples ending at the last 3 points: x_inf = %s, p = %s' % (
            ['%.5g' % float(r[1]) for r in tail], ['%.3f' % float(r[0]) for r in tail]))
    return 0


if __name__ == '__main__':
    sys.exit(main())
