"""Exact rational 1/D coefficients (data/alpha_max_rational.csv, from large_d_hierarchy.py and identify_rational.py) summed
at real D against the shooting values alpha_max(D) (sweep_D.py, 130 bits, notes/HARMONY.md: D = 100, 200, 300, 500).

    python3 check_series_realD.py [data/alpha_max_rational.csv] [--mutate=a7]

sum_{k <= 14} a_k D^-k must agree with alpha_max(D) to |a_14| D^-14 + 1e-29 (the next term is of that size; 1e-29 is
the data's 30 digits). The shooting values share no code with the hierarchy, and nothing of the Cauchy sums. A change of
a_7 by 2^-18 (the distance from the 2^-17 lattice) moves the sum by 5e-25 at D = 500, so the check can fail:
--mutate=a7 does that and exits 0 only if a check fires. Exit 1 on a miss.
"""
import sys, os, csv
import mpmath as mp

mp.mp.dps = 50
REF = {100: '2.00506846255318559736748799497', 200: '2.00251715389175589078524201687',
       300: '2.00167429582940146757742201648', 500: '2.00100274793938462032971708292'}


def main(argv):
    args = [a for a in argv if not a.startswith('--')]
    path = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'alpha_max_rational.csv')
    mut = any(a == '--mutate=a7' for a in argv)
    a = {}
    for r in csv.DictReader(open(path)):
        n, _, q = r['a_k_exact'].partition('/')
        a[int(r['k'])] = mp.mpf(int(n))/int(q or 1)
    if mut:
        a[7] += mp.mpf(2)**-18
    bad = 0
    for D, v in REF.items():
        v = mp.mpf(v)
        d = 2 + sum(a[k]/mp.mpf(D)**k for k in range(1, 15)) - v
        bound = abs(a[14])/mp.mpf(D)**14 + mp.mpf('1e-29')
        ok = abs(d) <= bound
        bad += not ok
        print('D = %3d: sum_{k<=14} a_k D^-k - alpha_max(D) = %s  (bound %s)  %s' % (D, mp.nstr(d, 3), mp.nstr(bound, 3), 'ok' if ok else 'FAIL'))
    if mut:
        print('mutated (a_7 + 2^-18): %s' % ('checks FAIL (control fires)' if bad else 'checks passed (control DOES NOT fire)'))
        return 0 if bad else 1
    print('real-D check', 'pass' if not bad else 'FAIL')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
