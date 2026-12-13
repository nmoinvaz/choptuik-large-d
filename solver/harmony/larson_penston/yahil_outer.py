"""Outside the sonic point: integrate a family member from y_s + ds to y_max and report the far field.
For the Yahil solution R ~ C y^(-2/(2-g)) at large y (the density of the self-similar envelope), so R y^(2/(2-g)) must
settle; the sonic denominator D = pS S - y^2 w^2 must stay negative (supersonic relative to the similarity frame)
all the way out, with no second zero.  Members are read from a family file at the working precision of --bits.
usage: yahil_outer.py <family.jsonl> <bits> <n> <ymax> <m1,m2,...>"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from yahil_core import *
import yahil_continue as yc


def main():
    path, bits, n, ymax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    want = [int(v) for v in sys.argv[5].split(',')]
    rows = {json.loads(l)['m']: json.loads(l) for l in open(path)}
    ok = True
    for m in want:
        r = rows[m]
        ctx.prec = bits
        g = yc.gamma_of(m, bits)
        p = P(g)
        ws = arb(r['ws']).mid()
        rc, sc, wc, ys, Lv = sonic_series(ws, n, p, arb(r['L']).mid())
        rad = radius_est([rc, sc, wc], n)
        ds = 0.1 * rad
        y1 = mid(ys + arb(ds))
        R, S, W = (mid(evalpoly(c, arb(ds))) for c in (rc, sc, wc))
        expo = 2 / (2 - float(g.mid()))
        y = y1
        out = []
        dmax = -1e300
        for ytar in [float(ys.mid()) * f for f in (1.2, 1.5, 2, 4, 8, 16, 32, 64)] + [ymax]:
            if ytar <= float(y.mid()) or ytar > ymax:
                continue
            R, S, W, _ = integrate(y, R, S, W, arb(ytar), p, n=n)
            y = mid(arb(ytar))
            D = float((p.pS * S - y * y * W * W).mid())
            out.append((ytar, float(R.mid()), float(W.mid()), D, float(R.mid()) * ytar ** expo))
            dmax = max(dmax, D)
        print('g = %.7f  y_s = %.6f  (far-field exponent -2/(2-g) = %.5f)' % (float(g.mid()), float(ys.mid()), -expo))
        print('   %9s %12s %10s %11s %14s' % ('y', 'R', 'w', 'D', 'R y^(2/(2-g))'))
        for o in out:
            print('   %9.3f %12.5e %10.6f %11.4e %14.6f' % o)
        good = dmax < 0 and len(out) > 3
        print('   D < 0 on every sampled point beyond the sonic point:', good)
        ok &= good
    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
