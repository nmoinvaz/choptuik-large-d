"""Checks of the complex-path shooting (sweep_path.py, sweep_neg.py), CRITERIA.md C1 and B5.

  1. planted alpha = 2 at z = 2D/(D-2) (exact: S = 4/(D - 2 + x^2), a simple pole at x^2 = 2 - D, on the real axis for
     D < 0): |alpha - 2| <= TOL at D = 20, -21, -15 (path above the axis), and with the path below (sign = -1).
  2. the explicit profile itself: the outward solution at x_m against 4/(D - 2 + x_m^2), D = -21 (the integration
     passes the pole at x = 4.80 through the upper half plane), to TOL.
  3. at D = 20 (no pole on the axis) the path above and the real path give the same alpha at the planted point.
  --mutate=geom puts D in place of D + 1 in the equation (sp_bvp2.MUT): checks 1 and 2 must then fail.
Exit 0 when all pass (or, with --mutate, when all fail).
Usage: check_path.py [prec [N]] [--mutate=geom]
"""
import sys, time
import flint
from flint import arb, acb
import sp_bvp2 as B
import sweep_path as SP
from sweep_circle import alpha_of_z_c

args = [a for a in sys.argv[1:] if not a.startswith('--')]
prec = int(args[0]) if args else 256
N = int(args[1]) if len(args) > 1 else prec//4
flint.ctx.prec = prec
B.MUT = '--mutate=geom' in sys.argv
TOL = arb(10)**(-30)
digits = prec*0.30103


def planted(Dv, h, sign):
    D = acb(arb(Dv))
    zc = 2*D/(D - 2)
    P, X, xm = SP.make_problem(D, prec, N, h, 1.0, digits, sign, zc)
    A0 = SP.planted_A(P, D, zc, prec)
    ap, _ = alpha_of_z_c(P, zc, A0, acb(2), arb(2)**(-prec + 20))
    So, _ = P.out(zc, acb(2))
    return abs(ap - 2), ap, abs(So - 4/(D - 2 + P.xm*P.xm))


ok = True
res = {}
for Dv, h, sign in (('20', 0.5, 1), ('-21', 0.5, 1), ('-15', 0.5, 1), ('-21', 0.5, -1), ('20', 0.0, 1)):
    t = time.time()
    try:
        e, ap, es = planted(Dv, h, sign)
    except Exception as ex:   # a mutated equation can break the integrator: that counts as a failed check
        print('D = %4s h = %.1f sign %+d: exception %s: %s  FAIL' % (Dv, h, sign, type(ex).__name__, ex), flush=True)
        ok = False
        continue
    res[(Dv, h, sign)] = ap
    good = e < TOL and es < TOL
    ok &= good
    print('D = %4s h = %.1f sign %+d: |alpha - 2| = %s, |S_out(x_m) - exact| = %s  %s  (%.0fs)' % (
        Dv, h, sign, e.str(3, radius=False), es.str(3, radius=False), 'ok' if good else 'FAIL', time.time() - t), flush=True)
d = abs(res[('20', 0.5, 1)] - res[('20', 0.0, 1)]) if ('20', 0.5, 1) in res and ('20', 0.0, 1) in res else arb(1)
good = d < TOL
ok &= good
print('D = 20: path above vs real path, alpha at the planted point differ by %s  %s' % (d.str(3, radius=False), 'ok' if good else 'FAIL'))
if B.MUT:
    print('mutated geometry:', 'checks fail (control fires)' if not ok else 'checks passed (control DOES NOT fire)')
    sys.exit(0 if not ok else 1)
print('check_path', 'passes' if ok else 'FAILS')
sys.exit(0 if ok else 1)
