"""Whether the 1/D coefficients a_k of Brownian alpha_max(D) are dyadic rationals with a_k 2^(2k+3) an integer.

    python3 dyadic_check.py [SERIES.csv] [--kmax=6] [--nsig=2] [--mutate=a4]

SERIES.csv is the output of make_outputs.py (default data/alpha_max_series.csv; columns k, a_k, stated_error,
a_k_routeB, stated_error_B). For each k it prints a_k 2^(2k+3), the nearest integer, the offset in stated errors of
both routes, and the chance that a number drawn uniformly lands that close to a multiple of 2^-(2k+3)
(2 |offset| 2^(2k+3)), and the product of those chances for k >= 3 (a_1 = 1/2 and a_2 = 11/16 are Sire and
Chavanis's, known in closed form). The rule 2^(2k+3) was found by looking at the data, so the chances are not a test
of it. Exits 1 when a route-A offset exceeds NSIG stated errors. --mutate=a4 moves a_4 by three stated errors away from its lattice point and must
fail. The stated errors are estimates, not enclosures, so a pass is numerical evidence.
"""
import csv
import os
import sys
from decimal import Decimal
from fractions import Fraction


def main(argv):
    opts = dict(a.split('=', 1) for a in argv if a.startswith('--'))
    args = [a for a in argv if not a.startswith('--')]
    path = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'alpha_max_series.csv')
    kmax = int(opts.get('--kmax', 6))
    nsig = float(opts.get('--nsig', 2))
    mutate = opts.get('--mutate')
    rows = {int(r['k']): r for r in csv.DictReader(open(path))}
    bad = 0
    chance = Fraction(1)
    print(f"{'k':>2} {'exact':>18} {'A off/err':>10} {'B off/err':>10} {'chance':>9}")
    for k in range(1, kmax + 1):
        r = rows[k]
        a, e = Fraction(Decimal(r['a_k'])), Fraction(Decimal(r['stated_error']))
        b, eb = Fraction(Decimal(r['a_k_routeB'])), Fraction(Decimal(r['stated_error_B']))
        scale = 2 ** (2 * k + 3)
        q = Fraction(round(a * scale), scale)
        if mutate == 'a4' and k == 4:
            a += 3 * e * (1 if a >= q else -1)   # three stated errors further from the lattice point, whatever the sign of the offset
        za, zb = (a - q) / e, (b - q) / eb
        p = min(Fraction(1), 2 * abs(a - q) * scale)
        if k >= 3:
            chance *= p
        ok = abs(za) <= nsig
        bad += not ok
        print(f"{k:>2} {str(q):>18} {float(za):>+10.3f} {float(zb):>+10.3f} {float(p):>9.2g}  {'ok' if ok else 'FAIL'}")
    print(f"product of the chances for k = 3..{kmax}: {float(chance):.2g}")
    print(f"dyadic check: {'FAIL' if bad else 'pass'} ({bad} of {kmax} beyond {nsig} stated errors)"
          + (f" [mutated: {mutate}]" if mutate else ''))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
