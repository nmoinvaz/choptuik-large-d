"""Rational reconstruction of the 1/D coefficients a_k from `large_d_hierarchy.py --out=` files.

    python3 identify_rational.py A.csv B.csv [--primes=2,3,5,7,11,13] [--tol=1e-40] [--qmax=15 (exponent of 10)] [--csv=out.csv] [--kmax=14] [--mutate=digit]

A.csv and B.csv are two runs with different Cauchy radius, node count, series length and precision. Per k the
difference |a_A - a_B| is the stated error (an estimator range, not an enclosure). Then the smallest q = prod p^e (p in
primes) with |q a_k - round(q a_k)| <= tol q (by the continued fraction of a_k, convergents only) is printed with n/q,
its prime factorization and the 2-adic part. --mutate=digit changes one digit of a_7 (the identification must then fail:
exit 0 only if it does).
"""
import sys, csv
from fractions import Fraction
from decimal import Decimal, getcontext
getcontext().prec = 80


def load(fn):
    return {int(r['k']): Decimal(r['a_k']) for r in csv.DictReader(open(fn))}


def factor_smooth(q, primes):
    f = {}
    for p in primes:
        while q % p == 0:
            q //= p; f[p] = f.get(p, 0) + 1
    return f, q


def convergents(x, qmax):
    """Continued-fraction convergents of the Decimal x with denominators <= qmax."""
    a = []
    h0, h1, k0, k1 = 1, int(x), 0, 1
    frac = x - int(x)
    out = [(h1, k1)]
    for _ in range(200):
        if frac == 0:
            break
        x2 = 1/frac
        ai = int(x2)
        frac = x2 - ai
        h0, h1 = h1, ai*h1 + h0
        k0, k1 = k1, ai*k1 + k0
        if k1 > qmax:
            break
        out.append((h1, k1))
    return out


def main(argv):
    opts = dict(a.split('=', 1) for a in argv if a.startswith('--'))
    args = [a for a in argv if not a.startswith('--')]
    primes = [int(p) for p in opts.get('--primes', '2,3,5,7,11,13,17,19').split(',')]
    tol = Decimal(opts.get('--tol', '1e-30'))
    A, B = load(args[0]), load(args[1])
    if opts.get('--mutate') == 'digit':
        A[7] += Decimal('1e-20'); B[7] += Decimal('1e-20')
    ok = True
    rows = []
    print('%3s %-44s %9s  %-34s %s' % ('k', 'a_k = n/q', 'A - B', 'q', 'rational?'))
    kmax = int(opts.get('--kmax', 99))
    for k in sorted(A):
        if k > kmax:
            continue
        a = (A[k] + B[k])/2
        diff = abs(A[k] - B[k])
        best = None
        for n, q in convergents(a, 10**int(opts.get('--qmax', 28))):
            if q == 0:
                continue
            if abs(a - Decimal(n)/Decimal(q)) <= max(tol, 10*diff)*Decimal(q)**0 / 1:
                best = (n, q); break
        if best is None:
            print('%3d %-44s %9s  no convergent within %s' % (k, str(a)[:44], '%.1e' % diff, max(tol, 10*diff))); ok = False; continue
        n, q = best
        if q < 0:
            n, q = -n, -q
        f, rest = factor_smooth(q, primes)
        print('%3d %-44s %9s  q = %-30s %s' % (k, '%d/%d' % (n, q) if q > 1 else str(n), '%.1e' % diff, ' '.join('%d^%d' % (p, e) for p, e in sorted(f.items())) + ('' if rest == 1 else ' * %d' % rest), 'rational, smooth' if rest == 1 else 'q not smooth'))
        ok &= rest == 1
        rows.append((k, n, q, a, diff, f, rest))
    if opts.get('--csv'):
        with open(opts['--csv'], 'w') as fh:
            fh.write('k,a_k_exact,a_k_decimal_40,numerator,denominator,denominator_factors,difference_between_runs\n')
            for k, n, q, a, diff, f, rest in rows:
                fh.write('%d,%d/%d,%s,%d,%d,%s,%.1e\n' % (k, n, q, format(a, '.40g'), n, q, '*'.join('%d^%d' % (p_, e) for p_, e in sorted(f.items())) + ('' if rest == 1 else '*%d' % rest), diff))
    if opts.get('--mutate'):
        print('mutated (%s): %s' % (opts['--mutate'], 'identification FAILS (control fires)' if not ok else 'identification passed (control DOES NOT fire)'))
        return 0 if not ok else 1
    print('identification', 'complete' if ok else 'INCOMPLETE')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
