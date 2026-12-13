"""a_4 from two constants identified numerically (PSLQ) in Q[ln 2], on top of the exact a_1, a_2, a_3 of large_d_symbolic.py.

    python3 large_d_pslq.py [--mutate=digit]

a_4 = A40 + A31 z_1 + A22 z_1^2 + A13 z_1^3 with A_{k,m} the coefficient of (z-4)^m in alpha_k(z), z_1 = 41/2 - 6 ln 2.
A22 = alpha_2''(4)/2 and A13 = alpha_1'''(4)/6 = 1/64 are exact (large_d_symbolic.py). A31 = alpha_3'(4) and A40 = alpha_4(4)
come from large_d_hierarchy.py (Cauchy sums in z, 500 bits, ~50 digits) and are identified by PSLQ:
  A31 = (2093 - 176 ln 2 - 72 ln^2 2)/256,  A40 = (-88103 + 26944 ln 2 + 1296 ln^2 2 - 576 ln^3 2)/1024.
Basis tried first for A31: 1, ln 2, ln^2 2, pi^2, Li_2(1/4) (the constants that a dilogarithm at the turning point y_1 = 3/4
would bring); the relation found has no pi^2 or Li_2 term. The exact a_4 = -3889/1024 follows by expanding in sympy. So the
exactness of a_4 is conditional on the two identifications (relation coefficients below 1e5, 50 digits, so a chance
relation is of order 1e-35), not a derivation: sigma_2(z) for z != 4 and sigma_3(4) are not integrated in closed form.
--mutate=digit changes A40 by 1e-30 (a wrong digit): the identification must then fail (exit 0 only if it does).
"""
import sys
import mpmath as mp
import sympy as sp
import flint
from flint import arb, ctx
import large_d_hierarchy as H


def main(argv):
    mut = '--mutate=digit' in argv
    ctx.prec = 500
    A = H.cauchy_z(4, 500, 64, arb('0.5'))
    mp.mp.dps = 60
    val = lambda x: mp.mpf(x.str(70, radius=False))
    l2 = mp.log(2)
    L2 = mp.polylog(2, mp.mpf(1)/4)
    A31, A40 = val(A[3][1]), val(A[4][0])
    if mut:
        A40 += mp.mpf('1e-30')
    ok = True
    for name, v, basis, names, expect in (
            ('A31', A31, [1, l2, l2**2, mp.pi**2, L2], '1, ln2, ln2^2, pi^2, Li2(1/4)', [256, -2093, 176, 72, 0, 0]),
            ('A40', A40, [1, l2, l2**2, l2**3], '1, ln2, ln2^2, ln2^3', [1024, 88103, -26944, -1296, 576])):
        rel = mp.pslq([v] + basis, maxcoeff=10**6, maxsteps=10**6)
        good = rel is not None and (list(rel) == expect or list(rel) == [-t for t in expect])
        ok &= good
        print('%s = %s; PSLQ over %s: %s  %s' % (name, mp.nstr(v, 30), names, rel, 'ok' if good else 'FAIL'))
    l = sp.Symbol('l')
    z1 = sp.Rational(41, 2) - 6*l
    a4 = sp.expand((-88103 + 26944*l + 1296*l**2 - 576*l**3)/sp.Integer(1024) + (2093 - 176*l - 72*l**2)/sp.Integer(256)*z1
                   + (8*l - 67)/sp.Integer(128)*z1**2 + sp.Rational(1, 64)*z1**3)
    print('a_4 = A40 + A31 z_1 + A22 z_1^2 + A13 z_1^3 = %s' % a4)
    good = a4 == sp.Rational(-3889, 1024)
    ok &= good
    print('a_4 = -3889/1024 (the ln 2 terms cancel): %s' % ('ok' if good else 'FAIL'))
    if mut:
        print('mutated (digit): %s' % ('identification FAILS (control fires)' if not ok else 'identification passed (control DOES NOT fire)'))
        return 0 if not ok else 1
    print('a_4 exact, conditional on two PSLQ identifications' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
