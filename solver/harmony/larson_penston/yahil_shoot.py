"""Two-sided shooting for the Yahil (Larson-Penston-type) solution at a given g: unknowns (R0, w_s), match (R, w) at y_m.
Left: origin series at y_a, integrated to y_m.  Right: sonic series at y_s - ds, integrated to y_m.  Newton with a
finite-difference Jacobian (step 2^(-bits/2)); stops at its floor (a cut of |F| below 10x with |dx| <= 1e-12).
usage: yahil_shoot.py <g> <bits> <n> <ym> <ya> <ds> <ws_guess> <R0_guess> [pS]"""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from yahil_core import *


class Setup:
    def __init__(self, bits, n, ym, ya, ds):
        self.bits, self.n = bits, n
        ctx.prec = bits                       # parse at the working precision, keep exact midpoints
        self.ym, self.ya, self.ds = arb(ym).mid(), arb(ya).mid(), arb(ds).mid()


def residual(x, p, cfg, Lref):
    """F(R0, w_s) = (R, w)_left - (R, w)_right at y_m. Returns the pair and the slope L used and y_s."""
    ctx.prec = cfg.bits
    n = cfg.n
    rc, sc, wc = origin_series(x[0], n, p)
    r, s, w = evalpoly(rc, cfg.ya), evalpoly(sc, cfg.ya), evalpoly(wc, cfg.ya)
    rl, sl, wl, _ = integrate(cfg.ya, mid(r), mid(s), mid(w), cfg.ym, p, n=n)
    rc, sc, wc, ys, Lv = sonic_series(x[1], n, p, Lref)
    r, s, w = evalpoly(rc, -cfg.ds), evalpoly(sc, -cfg.ds), evalpoly(wc, -cfg.ds)
    rr, sr, wr, _ = integrate(mid(ys - cfg.ds), mid(r), mid(s), mid(w), cfg.ym, p, n=n)
    return [mid(rl - rr), mid(wl - wr)], ys, Lv


def newton(x, p, cfg, Lref, maxit=12, verbose=True, tag=''):
    """Newton on F; returns x, info dict (|F| at the last evaluation, iterations, floor flag, y_s, L, jacobian)."""
    ctx.prec = cfg.bits
    bits = cfg.bits
    eps = arb(2) ** (-bits // 2)
    t0 = time.time()
    prev = None
    info = {}
    for it in range(maxit):
        f, ys, Lv = residual(x, p, cfg, Lref)
        nf = max(abs(float(f[0].mid())), abs(float(f[1].mid())))
        nfl = max(abs(f[0].mid()), abs(f[1].mid()))
        if verbose:
            print(tag, 'it', it, 'R0', x[0].mid().str(12), 'w_s', x[1].mid().str(12), 'y_s', ys.mid().str(12),
                  '|F| %.3e' % nf, '%.1fs' % (time.time() - t0), flush=True)
        info = dict(F=nf, Fmax=nfl, it=it, ys=ys, L=Lv, floor=False)
        if nf < 2.0 ** (-bits + 12):
            return x, info
        if prev is not None and nf > prev[0] / 10 and prev[1] <= 1e-12:
            info['floor'] = True
            return x, info
        J = []
        for j in range(2):
            xp = list(x); xp[j] = x[j] + eps
            fp, _, _ = residual(xp, p, cfg, Lref)
            J.append([(fp[0] - f[0]) / eps, (fp[1] - f[1]) / eps])
        a11, a21 = J[0]; a12, a22 = J[1]
        det = a11 * a22 - a12 * a21
        d0 = (f[0] * a22 - a12 * f[1]) / det
        d1 = (a11 * f[1] - a21 * f[0]) / det
        info['J'] = J
        x = [mid(x[0] - d0), mid(x[1] - d1)]
        prev = (nf, max(abs(float(d0.mid())), abs(float(d1.mid()))))
    info['it'] = maxit
    return x, info


if __name__ == '__main__':
    g, bits, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    cfg = Setup(bits, n, sys.argv[4], sys.argv[5], sys.argv[6])
    ctx.prec = bits
    p = P(arb(g), pS=arb(sys.argv[9]) if len(sys.argv) > 9 else 1)
    ws, r0 = arb(sys.argv[7]), arb(sys.argv[8])
    x, info = newton([r0, ws], p, cfg, -ws)
    digits = int(bits * 0.30103) - 4
    print('RESULT g', g, 'bits', bits, 'n', n, 'ym', sys.argv[4], 'ya', sys.argv[5], 'ds', sys.argv[6])
    print('R0  =', x[0].mid().str(digits, radius=False))
    print('w_s =', x[1].mid().str(digits, radius=False))
    print('y_s =', info['ys'].mid().str(digits, radius=False), ' |F|', '%.3e' % info['F'], 'floor', info['floor'])
