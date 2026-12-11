"""Controls at family points (g > 1): the stored solution gives |F| at the truncation level; each mutation must break it.
 - sonic w-slope perturbed by 1e-8:                              |F| must exceed 1e-12;
 - pressure coefficient 1 + 1e-6: it only rescales y (y -> y sqrt(pS)), so |F| does not move; instead a Newton
   re-solve must move y_s by exactly the factor sqrt(pS) (to 1e-30) and by more than 1e-9;
 - gravity coefficient 1 + 1e-9 (R0, w_s held):                  |F| must exceed 1e-12;
 - the other slope root (Hunter-type branch) instead of LP's:    |F| must exceed 1e-6 (a different solution);
 - g shifted by 2^-30 (R0, w_s held):                            |F| must exceed 1e-12.
Also reports w(0) = 4/3 - g from the origin series and the sonic relations D = N = 0 of the stored point.  The
unmutated |F| is that of a fresh choice of y_a, y_m, ds, so it sits at the truncation level (below 10^-digits), not at
the roundoff floor of the solve that made the point.
usage: yahil_controls.py <family.jsonl> <bits> <n> <digits> <m1,m2,...>   exit 0 only if every control fires and
every unmutated |F| is below 10^-digits."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from yahil_core import *
from yahil_shoot import residual
import yahil_continue as yc


def fnorm(f):
    return max(abs(float(f[0].mid())), abs(float(f[1].mid())))


def main():
    path, bits, n, digits = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    rows = {json.loads(l)['m']: json.loads(l) for l in open(path)}
    ok = True
    for m in [int(v) for v in sys.argv[5].split(',')]:
        r = rows[m]
        ctx.prec = bits
        g = yc.gamma_of(m, bits)
        x = [arb(r['R0']).mid(), arb(r['ws']).mid()]
        Lref = arb(r['L']).mid()
        p = P(g)
        cfg = yc.settings_for(x, p, bits, n, digits)
        f0, ys, Lv = residual(x, p, cfg, Lref)
        n0 = fnorm(f0)
        good0 = n0 < 10.0 ** (-digits)
        # w(0) and the sonic relations
        rc, sc, wc = origin_series(x[0], n, p)
        w0err = abs(float((wc[0] - (arb(4) / 3 - g)).mid()))
        Rs, Ss, ys2 = sonic_point(x[1], p)
        Dres = abs(float((Ss - ys2 * ys2 * x[1] * x[1]).mid()))
        Nres = abs(float(Nfun(Rs, x[1], p).mid()))
        print('m = %d (g = %.7f): unmutated |F| = %.2e (%s); |w(0) - (4/3 - g)| = %.1e; |D_s| = %.1e, |N_s| = %.1e'
              % (m, float(g.mid()), n0, 'ok' if good0 else 'ABOVE FLOOR', w0err, Dres, Nres))
        ok &= good0 and w0err < 1e-60 and Dres < 1e-60 and Nres < 1e-60
        # mutations
        tests = []
        tests.append(('sonic slope d1 = 1e-8', residual(x, P(g, d1='1e-8'), cfg, Lref)[0], 1e-12))
        tests.append(('gravity coefficient 1+1e-9', residual(x, P(g, gr='1.000000001'), cfg, Lref)[0], 1e-12))
        tests.append(('g + 2^-30', residual(x, P(g + arb(2) ** -30), cfg, Lref)[0], 1e-12))
        roots, _ = slope_roots(x[1], p)
        other = roots[0] if abs(float((roots[0] - Lv).mid())) > abs(float((roots[1] - Lv).mid())) else roots[1]
        try:
            f_other = residual(x, p, cfg, mid(other))[0]
        except (ValueError, ArithmeticError):      # the other branch runs into a singularity: a different solution
            f_other = [arb(1), arb(1)]
        tests.append(('other slope root (L = %.4f instead of %.4f)' % (float(other.mid()), float(Lv.mid())), f_other, 1e-6))
        pm = P(g, pS='1.000001')
        xm, infom, okm = yc.newton_solve(list(x), pm, cfg, Lref)
        ratio = infom['ys'].mid() / ys.mid()
        scal = abs(float((ratio - (arb('1.000001').sqrt())).mid()))
        moved = abs(float((infom['ys'].mid() - ys.mid()).mid()))
        fired = okm and moved > 1e-9 and scal < 1e-30
        print('   control %-48s y_s moved %.2e, |ratio - sqrt(pS)| = %.1e  %s' % ('pressure coefficient 1+1e-6 (rescales y)', moved, scal,
              'fires' if fired else 'DOES NOT FIRE'))
        ok &= fired
        for name, f, thr in tests:
            nf = fnorm(f)
            fired = nf > thr
            print('   control %-48s |F| = %.2e  %s' % (name, nf, 'fires' if fired else 'DOES NOT FIRE'))
            ok &= fired
    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
