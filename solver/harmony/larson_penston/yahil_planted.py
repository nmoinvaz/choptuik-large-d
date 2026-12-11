"""Planted check of the Yahil code at g = 1: it must reproduce the isothermal Larson-Penston values of the pilot
(notes/HARMONY.md, compare_lit.py) to 1e-40, at two precisions, and a mutated coefficient must break it.
Passes only if: |y_s - y*| and |R0 - rho0| < 1e-40 at each precision; the pressure coefficient 1 + 1e-6 moves y_s
by more than 1e-9; the gravity coefficient 1 + 1e-6 moves R0 by more than 1e-9 (at g = 1 it only rescales R, so y_s
does not move: the control must watch R0); the sonic-slope perturbation d1 = 1e-8 raises |F|
above 1e-12 (the unmutated |F| is below 1e-60).  Exit 0 on pass.
usage: python3 yahil_planted.py [--quick]"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
from yahil_core import *
from yahil_shoot import Setup, residual, newton
import mpmath as mp

PILOT_YS = '2.341117280580046198337387733076470394181338481704335123'
PILOT_R0 = '0.83290805246924694807822742611551348265753074077239511'   # compare_lit.py's LP rho0
TOL = mp.mpf(10) ** -40


def solve(bits, n, ym, ya, ds, **mut):
    cfg = Setup(bits, n, ym, ya, ds)
    p = P(1, **mut)
    x = [arb('0.8329').mid(), arb('0.42713').mid()]
    x, info = newton(x, p, cfg, -x[1], verbose=False)
    return x, info, cfg, p


def main():
    mp.mp.dps = 80
    ok = True
    runs = [(256, 48, '1.2', '0.4', '0.3')]
    if '--quick' not in sys.argv:
        runs.append((384, 72, '1.2', '0.3', '0.25'))
    ys0, r00 = mp.mpf(PILOT_YS), mp.mpf(PILOT_R0)
    for (bits, n, ym, ya, ds) in runs:
        t0 = time.time()
        x, info, cfg, p = solve(bits, n, ym, ya, ds)
        ys = mp.mpf(info['ys'].mid().str(int(bits * 0.30103) - 3, radius=False))
        r0 = mp.mpf(x[0].mid().str(int(bits * 0.30103) - 3, radius=False))
        dy, dr = abs(ys - ys0), abs(r0 - r00)
        good = dy < TOL and dr < TOL and info['F'] < 2.0 ** (-bits + 12)
        print('bits %d n %d: y_s - pilot = %s, R0 - pilot = %s, |F| = %.2e  %.0fs  %s' % (
            bits, n, mp.nstr(dy, 3), mp.nstr(dr, 3), info['F'], time.time() - t0, 'ok' if good else 'FAIL'))
        ok &= good
        if bits == runs[0][0]:
            xs, cfg0, p0 = x, cfg, p
    bits, n, ym, ya, ds = runs[0]
    # controls: re-solve with a mutated coefficient (starting at the true root), y_s must move
    for name, mut, what in (('pressure coefficient 1+1e-6', dict(pS='1.000001'), 'ys'),
                            ('gravity coefficient 1+1e-6', dict(gr='1.000001'), 'R0')):
        cfg = Setup(bits, n, ym, ya, ds)
        pm = P(1, **{k: arb(v) for k, v in mut.items()})
        xm, infom = newton(list(xs), pm, cfg, -xs[1], verbose=False)
        ysm = mp.mpf(infom['ys'].mid().str(40, radius=False)); r0m = mp.mpf(xm[0].mid().str(40, radius=False))
        moved = abs(ysm - ys0) if what == 'ys' else abs(r0m - r00)
        fired = moved > mp.mpf(10) ** -9
        print('control %s: %s moved by %s  (y_s moved %s)  %s' % (name, what, mp.nstr(moved, 3), mp.nstr(abs(ysm - ys0), 3),
              'fires' if fired else 'DOES NOT FIRE'))
        ok &= fired
    # control: perturb the sonic w-slope by 1e-8 at the converged point, |F| must jump
    cfg = Setup(bits, n, ym, ya, ds)
    f0, _, _ = residual(xs, P(1), cfg, -xs[1])
    f1, _, _ = residual(xs, P(1, d1='1e-8'), cfg, -xs[1])
    n0 = max(abs(float(v.mid())) for v in f0); n1 = max(abs(float(v.mid())) for v in f1)
    fired = n1 > 1e-12 and n0 < 1e-60
    print('control sonic slope d1 = 1e-8: |F| %.2e -> %.2e  %s' % (n0, n1, 'fires' if fired else 'DOES NOT FIRE'))
    ok &= fired
    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
