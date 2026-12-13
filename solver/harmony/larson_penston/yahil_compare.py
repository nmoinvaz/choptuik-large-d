"""Compare two family files (A: lower precision, B: higher) point by point (same m).  Prints one row per point with
|y_s(A) - y_s(B)|, |R0(A) - R0(B)|, |w_s(A) - w_s(B)| and the digits of agreement, and the worst.  Exit 0 only if
every point of A has a partner in B with ok = true, and the worst difference is below tol (default 1e-20).
--mutate shifts B's y_s at the middle point by 1e-25 (relative): the check must then fail at --tol 1e-30 (its control).
--common compares only the m present in both files (for runs made on different grids), and still fails if there are none.
usage: yahil_compare.py <A.jsonl> <B.jsonl> [--tol 1e-20] [--mutate] [--common] [--table out.csv]"""
import sys, json, argparse
import mpmath as mp

mp.mp.dps = 120


def load(path):
    d = {}
    for l in open(path):
        r = json.loads(l)
        if r['ok']:
            d[r['m']] = r
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('A'); ap.add_argument('B'); ap.add_argument('--tol', type=float, default=1e-20)
    ap.add_argument('--mutate', action='store_true'); ap.add_argument('--table'); ap.add_argument('--common', action='store_true')
    a = ap.parse_args()
    A, B = load(a.A), load(a.B)
    ms = sorted(m for m in A if m in B) if a.common else sorted(A)
    if not ms:
        print('no common points: FAIL'); return 1
    worst = mp.mpf(0)
    ok = True
    rows = []
    mid_m = ms[len(ms) // 2]
    print('%7s %11s %10s %10s %10s %10s' % ('m', 'g', '|d y_s|', '|d R0|', '|d w_s|', 'digits'))
    for m in ms:
        if m not in B:
            print(m, 'MISSING in B'); ok = False; continue
        ya, yb = mp.mpf(A[m]['ys']), mp.mpf(B[m]['ys'])
        if a.mutate and m == mid_m:
            yb = yb * (1 + mp.mpf(10) ** -25)
        dy = abs(ya - yb); dR = abs(mp.mpf(A[m]['R0']) - mp.mpf(B[m]['R0'])); dw = abs(mp.mpf(A[m]['ws']) - mp.mpf(B[m]['ws']))
        w = max(dy, dR, dw)
        worst = max(worst, w)
        dig = -float(mp.log10(w)) if w > 0 else float('inf')
        rows.append((m, A[m]['g'], dy, dR, dw, dig))
        print('%7d %11.8f %10s %10s %10s %10.1f' % (m, A[m]['g'], mp.nstr(dy, 3), mp.nstr(dR, 3), mp.nstr(dw, 3), dig))
    ok &= worst < mp.mpf(a.tol)
    print('worst difference %s (tolerance %s) over %d points: %s' % (mp.nstr(worst, 3), a.tol, len(rows), 'PASS' if ok else 'FAIL'))
    if a.table:
        with open(a.table, 'w') as f:
            f.write('m,g,dys,dR0,dws,digits\n')
            for r in rows:
                f.write('%d,%.10f,%s,%s,%s,%.1f\n' % (r[0], r[1], mp.nstr(r[2], 4), mp.nstr(r[3], 4), mp.nstr(r[4], 4), r[5]))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
