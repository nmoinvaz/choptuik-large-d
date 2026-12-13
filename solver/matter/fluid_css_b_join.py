"""Where the root-1 branch (leg 3) meets the root-0 curve: at the k of each leg 3 record, the root-0 curve's y and ln R0 (cubic interpolation of its
records), the differences, and their zeros; and the zero of eps = 2 lam1 - lam0 along the root-0 curve.
    python3 fluid_css_b_join.py LEG3.jsonl ROOT0.jsonl ROOT0_TRACK.csv [--planted]
Three independent estimates of the k of the junction: (a) the zero of eps along the root-0 curve (from fluid_css_b_resonance.py track on its records),
(b) the zero of the y difference, (c) the zero of the ln R0 difference (straight lines through the last records of leg 3).  The +- is the
spread of the three, an estimate, not an enclosure.  --planted: two synthetic curves crossing at a known k, same code (control)."""
import sys
import csv
import json
import mpmath as mp

mp.mp.dps = 40


def interp(xs, ys, x, n=4):
    """Lagrange interpolation through the n records nearest to x (exact for a polynomial of degree n - 1)."""
    idx = sorted(range(len(xs)), key=lambda i: abs(xs[i] - x))[:n]
    tot = mp.mpf(0)
    for i in idx:
        t = mp.mpf(ys[i])
        for j in idx:
            if j != i:
                t *= (x - xs[j]) / (xs[i] - xs[j])
        tot += t
    return tot


def line_zero(x, y):
    """Least-squares line y = a + b x through the points, its zero."""
    n = len(x)
    xm, ym = sum(x) / n, sum(y) / n
    b = sum((xi - xm) * (yi - ym) for xi, yi in zip(x, y)) / sum((xi - xm) ** 2 for xi in x)
    return xm - ym / b, b


def analyse(k3, y3, l3, k0_, y0_, l0_, eps0_k, eps0, kfrom, label='', verbose=True):
    sel = [i for i in range(len(k3)) if k3[i] >= max(kfrom, k0_[0] + 0.0) and k3[i] <= k0_[-1] - 0]
    dk, dy, dl = [], [], []
    for i in sel:
        yi, li = interp(k0_, y0_, k3[i]), interp(k0_, l0_, k3[i])
        dk.append(k3[i])
        dy.append(y3[i] - yi)
        dl.append(l3[i] - li)
    # zero of eps along root 0: cubic interpolation through the four nearest records, bisection
    ks = eps0_k
    j = min(range(len(eps0) - 1), key=lambda i: abs(eps0[i]) + abs(eps0[i + 1]) if eps0[i] * eps0[i + 1] <= 0 else 1e9)
    a, b = ks[j], ks[j + 1]
    fa = interp(ks, eps0, a)
    for _ in range(100):
        m = (a + b) / 2
        fm = interp(ks, eps0, m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    ke = (a + b) / 2
    kn = min(8, len(dk))
    ky, by = line_zero(dk[-kn:], dy[-kn:])
    kl, bl = line_zero(dk[-kn:], dl[-kn:])
    if verbose:
        for i in range(len(dk)):
            print('  %sk = %.9f  y(leg3) - y(root0) = %+.3e   ln R0(leg3) - ln R0(root0) = %+.3e   ratios to (k_eps - k): %+.3f  %+.1f' % (
                label, float(dk[i]), float(dy[i]), float(dl[i]), float(dy[i] / (ke - dk[i])), float(dl[i] / (ke - dk[i]))))
        print('  %szero of eps along root 0 (cubic, bisection): k = %.9f' % (label, float(ke)))
        print('  %szero of the y difference (line through the last %d records): k = %.9f (slope %.3f)' % (label, kn, float(ky), float(by)))
        print('  %szero of the ln R0 difference (same): k = %.9f (slope %.1f)' % (label, float(kl), float(bl)))
    return ke, ky, kl


def cmd(argv):
    planted = '--planted' in argv
    if planted:
        # two synthetic curves: y_a(k) = 1.1 + 0.2 (k - 0.08), y_b(k) = y_a + 2.05 (k0 - k) (1 + 3 (k0 - k)); same for ln R0; eps0(k) = 2.0 (k0 - k) (1 + 5 (k - k0))
        k0 = mp.mpf('0.08477')
        k3 = [mp.mpf('0.0806') + mp.mpf(i) * mp.mpf('0.0003') for i in range(13)]
        k3 = [t for t in k3 if t < k0 - mp.mpf('5e-5')]
        ka = [mp.mpf('0.0838') + mp.mpf(i) * mp.mpf('0.0001') for i in range(28)]
        ya = lambda k: mp.mpf('1.1') + mp.mpf('0.2') * (k - mp.mpf('0.08'))
        la = lambda k: mp.mpf('7.4') - 40 * (k - mp.mpf('0.0838'))
        y3 = [ya(k) + mp.mpf('2.05') * (k0 - k) * (1 + 3 * (k0 - k)) for k in k3]
        l3 = [la(k) - 28 * (k0 - k) * (1 + 3 * (k0 - k)) for k in k3]
        y0 = [ya(k) for k in ka]
        l0 = [la(k) for k in ka]
        eps0 = [mp.mpf(2) * (k0 - k) * (1 + 5 * (k - k0)) for k in ka]
        mut = [a for a in argv if a.startswith("--mutate=")]
        if mut and mut[0].endswith('shift'):
            eps0 = [e + mp.mpf('3e-5') for e in eps0]      # the eps zero moved by 1.5e-5
        ke, ky, kl = analyse(k3, y3, l3, ka, y0, l0, ka, eps0, 0.0, 'planted ')
        good = max(abs(ke - k0), abs(ky - k0), abs(kl - k0)) < mp.mpf('2e-6')
        print('truth k0 = %s: %s' % (mp.nstr(k0, 9), 'PASS' if good else 'FAIL'))
        if mut:
            print('RESULT planted join mutate=shift: %s' % ('FAIL (good: the control fires)' if not good else 'PASS (the control did not fire)'))
            return 1 if not good else 0
        print('RESULT planted join: %s' % ('PASS' if good else 'FAIL'))
        return 0 if good else 1
    recs3 = [json.loads(l) for l in open(argv[0]) if l.strip()]
    recs0 = [json.loads(l) for l in open(argv[1]) if l.strip()]
    k3 = [mp.mpf(r['k']) for r in recs3]
    y3 = [mp.mpf(r['y']) for r in recs3]
    l3 = [mp.mpf(r['lnR0']) for r in recs3]
    k0_ = [mp.mpf(r['k']) for r in recs0]
    y0_ = [mp.mpf(r['y']) for r in recs0]
    l0_ = [mp.mpf(r['lnR0']) for r in recs0]
    tr = list(csv.DictReader(open(argv[2])))
    ek = [mp.mpf(r['k']) for r in tr]
    ee = [mp.mpf(r['eps']) for r in tr]
    ke, ky, kl = analyse(k3, y3, l3, k0_, y0_, l0_, ek, ee, float(k0_[0]) + 3e-4)
    ks = [float(ke), float(ky), float(kl)]
    print('junction k: eps zero on root 0 %.9f, y difference zero %.9f, ln R0 difference zero %.9f; spread %.1e' % (ks[0], ks[1], ks[2], max(ks) - min(ks)))
    return 0


if __name__ == '__main__':
    sys.exit(cmd(sys.argv[1:]))
