"""Tables of the radial modes of the gamma = 7/5 implosion profiles r^(n): the winding counts and the real zeros of E.

    python3 euler_radial_tables.py counts DIR OUT.csv        one row per count file DIR/radial_count_*.json
                                                              (euler_radial_checks.py count's JSON line)
    python3 euler_radial_tables.py roots --n N OUT.csv       the real zeros of E near fixed starts, at two resolutions

counts exits 1 when a count file is empty or its winding check failed (ok false). roots solves E(lam) = 0 by the secant
method on E divided by its size at a nearby point, from each start of STARTS[n], at resolution A (K 60, xi_m 0.5, 240 bits)
and B (K 80, xi_m 0.6, 300 bits); the two give E up to a nonvanishing factor, so only the zeros are compared. It exits 1
when a zero differs between A and B by more than 1e-20.
"""
import csv
import glob
import json
import os
import sys

from flint import acb, arb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


class ResA:
    n = 3; K = 60; prec = 240; xi_m = '0.5'; xi_c = '0.2'; delta = '0.04'; frac = 0.2; S0_guess = 'auto'


class ResB(ResA):
    K = 80; prec = 300; xi_m = '0.6'; xi_c = '0.25'; delta = '0.03'; frac = 0.15


# (start, the point where E's size is taken): the zeros below 0 are scaled at -0.1, the others at 0.3
STARTS = {3: ((-0.2, -0.1), (0.05, 0.3), (0.7, 0.3), (0.95, 0.3)),
          5: ((-0.57, -0.1), (-0.37, -0.1), (-0.2, -0.1), (0.05, 0.3), (0.45, 0.3), (0.66, 0.3), (0.86, 0.3), (0.95, 0.3))}


def counts(src, out):
    rows, bad = [], 0
    for f in sorted(glob.glob(os.path.join(src, 'radial_count_*.json'))):
        txt = open(f).read().strip()
        if not txt:
            rows.append([os.path.basename(f)] + [''] * 9 + ['empty or failed'])
            bad += 1
            continue
        r = json.loads(txt)
        bad += not r['ok']
        rows.append([os.path.basename(f), r.get('n', 3), '[%s,%s]x[-%s,%s]' % (r['re0'], r['re1'], r['im'], r['im']), r['h'],
                     'K=%s xi_m=%s xi_c=%s delta=%s frac=%s prec=%s' % (r['K'], r['xi_m'], r['xi_c'], r['delta'], r['frac'], r['prec']),
                     r['count'], r['winding'], r['winding_fine'], r['max_phase_step'], r['evals'], 'ok' if r['ok'] else 'NOT OK'])
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['file', 'n', 'box (Re lam) x (Im lam)', 'h', 'resolution', 'count', 'winding at h', 'winding at 0.7h',
                    'max phase step (rad)', 'evaluations', 'status'])
        w.writerows(rows)
    print('%d counts to %s, %d not ok' % (len(rows), out, bad))
    return 1 if bad else 0


def secant_root(R, guess, scale_at):
    sc = R.E(acb(arb(scale_at)), detail=True)[1]
    f = lambda x: (R.E(acb(x)).real / sc).mid()
    x0, x1 = arb(guess), arb(guess) + arb('0.01')
    f0, f1 = f(x0), f(x1)
    for _ in range(80):
        if f1 == f0:
            break
        x2 = (x1 - f1 * (x1 - x0) / (f1 - f0)).mid()
        x0, f0, x1 = x1, f1, x2
        f1 = f(x1)
        if abs(f1) < arb('1e-40'):
            break
    return x1


def roots(n, out):
    import euler_radial_checks as C
    res = {}
    for tag, base in (('A', ResA), ('B', ResB)):
        cls = type('Res' + tag, (base,), {'n': n})
        res[tag] = C.make(cls, '')[2]
    rows, worst = [], 0.0
    for guess, sc in STARTS[n]:
        za, zb = (secant_root(res[t], guess, sc) for t in 'AB')
        d = abs(float((za - zb).mid()))
        worst = max(worst, d)
        rows.append([n, guess, za.mid().str(25, radius=False), zb.mid().str(25, radius=False), '%.2e' % d])
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['n', 'start', 'zero_A', 'zero_B', 'abs_A_minus_B'])
        w.writerows(rows)
    for r in rows:
        print(*r)
    print('worst A - B %.2e' % worst)
    return 1 if worst > 1e-20 else 0


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if args[:1] == ['counts'] and len(args) == 3:
        sys.exit(counts(args[1], args[2]))
    if args[:1] == ['roots'] and len(args) == 2:
        n = int(next(a.split('=', 1)[1] for a in sys.argv if a.startswith('--n=')))
        sys.exit(roots(n, args[1]))
    sys.exit(__doc__)


if __name__ == '__main__':
    main()
