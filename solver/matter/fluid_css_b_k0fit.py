"""Where 2 lam1 - lam0 (eps) of the Hunter B branch reaches zero: fits of sqrt(-eps) against k (mpmath least squares at 50 digits), the spread over
the window and the degree, and the planted control that fixes what the spread means.
    python3 fluid_css_b_k0fit.py fit TRACK.csv [--kmin=0.083] [--tail=N,N,..]     fits of the track CSV (fluid_css_b_resonance.py track)
    python3 fluid_css_b_k0fit.py planted [--mutate=linear|shift]                    planted truth: synthetic eps(k) = -c (k0 - k)^2 (1 + d (k0 - k)), k0 known
Model: sqrt(-eps) = a (k0 - k) (1 + e (k0 - k)), a polynomial of degree 1 or 2 in k fitted on the last n records; k0 is its zero.  The +- quoted is
the spread of k0 over the admissible fits (degree 1 and 2, windows n); it is not an enclosure.  A pure crossing (eps linear in k) is told from a
touching (eps quadratic) by the local exponent p = d ln(-eps) / d ln(k0 - k) at the fitted k0: p near 2 for a touch, near 1 for a crossing."""
import sys
import csv
import math
import mpmath as mp

mp.mp.dps = 50


def polyfit(x, y, deg):
    """Least squares in mpmath (50 digits): normal equations in the variable (x - mean) / scale, so that the matrix is well conditioned; coefficients
    in (x - mean), lowest power first, and the rms misfit."""
    n = len(x)
    x0 = mp.mpf(sum(x)) / n
    sc = max(abs(mp.mpf(xi) - x0) for xi in x)
    A = mp.matrix(n, deg + 1)
    for i, xi in enumerate(x):
        for j in range(deg + 1):
            A[i, j] = ((mp.mpf(xi) - x0) / sc) ** j
    yv = mp.matrix([mp.mpf(t) for t in y])
    c = mp.lu_solve(A.T * A, A.T * yv)
    res = mp.sqrt(sum((sum(A[i, j] * c[j] for j in range(deg + 1)) - yv[i]) ** 2 for i in range(n)) / n)
    return [c[j] / sc ** j for j in range(deg + 1)], x0, res


def zero_of(c, x0, guess):
    f = lambda x: sum(c[j] * (x - x0) ** j for j in range(len(c)))
    return mp.findroot(f, mp.mpf(guess))


def fit_k0(ks, eps, tails=(4, 6, 8, 12), degs=(1, 2)):
    out = []
    for n in tails:
        if n > len(ks):
            continue
        for d in degs:
            if n < d + 2:
                continue
            x = ks[-n:]
            y = [mp.sqrt(-mp.mpf(e)) for e in eps[-n:]]
            c, x0, res = polyfit(x, y, d)
            # a first guess: the straight line through the last two points
            g = x[-1] - y[-1] * (x[-1] - x[-2]) / (y[-1] - y[-2]) if y[-1] != y[-2] else x[-1]
            try:
                k0 = zero_of(c, x0, g)
            except Exception:
                continue
            kk = [mp.mpf(t) for t in x]
            # local exponent of -eps against (k0 - k) over the window
            p = (mp.log(-mp.mpf(eps[-1])) - mp.log(-mp.mpf(eps[-n]))) / (mp.log(k0 - x[-1]) - mp.log(k0 - x[-n])) if k0 > x[-1] else mp.nan
            out.append(dict(n=n, deg=d, k0=k0, p=p, misfit=res))
    return out


def report(tag, out, truth=None):
    ks = [float(r['k0']) for r in out]
    for r in out:
        print('  %s window %2d degree %d: k0 = %.9f   exponent p = %.3f   misfit %.1e' % (tag, r['n'], r['deg'], float(r['k0']), float(r['p']), float(r['misfit'])))
    lo, hi = min(ks), max(ks)
    mid = 0.5 * (lo + hi)
    print('  %s k0 in [%.9f, %.9f] (spread over %d fits; mid %.9f +- %.1e)' % (tag, lo, hi, len(ks), mid, 0.5 * (hi - lo)))
    return lo, hi, mid


def cmd_fit(argv):
    kmin = 0.0
    tails = (4, 6, 8, 12)
    rest = []
    for a in argv:
        if a.startswith('--kmin='):
            kmin = float(a.split('=')[1])
        elif a.startswith('--tail='):
            tails = tuple(int(t) for t in a.split('=')[1].split(','))
        else:
            rest.append(a)
    rows = list(csv.DictReader(open(rest[0])))
    rows = [r for r in rows if float(r['k']) >= kmin]
    rows.sort(key=lambda r: float(r['k']))
    ks = [mp.mpf(r['k']) for r in rows]
    eps = [mp.mpf(r['eps']) for r in rows]
    print('%d records, k from %s to %s, eps from %s to %s' % (len(ks), mp.nstr(ks[0], 9), mp.nstr(ks[-1], 9), mp.nstr(eps[0], 4), mp.nstr(eps[-1], 4)))
    out = fit_k0(ks, eps, tails)
    report('sqrt(-eps)', out)
    return 0


def cmd_planted(argv):
    mut = None
    for a in argv:
        if a.startswith('--mutate='):
            mut = a.split('=')[1]
    k0 = mp.mpf('0.0848')
    c, d = mp.mpf('1.7'), mp.mpf('2.5')
    ks = [mp.mpf('0.0806') + mp.mpf(i) * mp.mpf('0.0003') for i in range(13)]
    ks = [t for t in ks if t < k0 - mp.mpf('1e-4')]
    if mut == 'linear':
        eps = [-c * (k0 - t) * (1 + d * (k0 - t)) * mp.mpf('1e-3') for t in ks]    # a crossing: eps linear in k0 - k
    else:
        eps = [-c * (k0 - t) ** 2 * (1 + d * (k0 - t)) for t in ks]
    if mut == 'shift':
        eps = [e - mp.mpf('3e-7') for e in eps]      # data off by 3e-7 (half the smallest eps of the planted data)
    out = fit_k0(ks, eps)
    lo, hi, mid = report('planted', out)
    ok = lo < k0 < hi + mp.mpf('1e-9') or abs(mid - k0) < mp.mpf('2e-5')
    ps = [float(r['p']) for r in out]
    pm = sum(ps) / len(ps)
    print('truth k0 = %s; mean exponent %.3f' % (mp.nstr(k0, 9), pm))
    good = abs(mid - k0) < mp.mpf('3e-6') and 1.8 < pm < 2.2 and (hi - lo) < mp.mpf('3e-5')
    if mut is None:
        print('RESULT planted k0: %s (|mid - k0| < 3e-6, spread < 3e-5, exponent 1.8 to 2.2)' % ('PASS' if good else 'FAIL'))
        return 0 if good else 1
    print('RESULT planted k0 mutate=%s: %s (the control: must FAIL the pass criteria above)' % (mut, 'FAIL (good)' if not good else 'PASS (the control did not fire)'))
    return 1 if not good else 0


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    if sys.argv[1] == 'fit':
        sys.exit(cmd_fit(sys.argv[2:]))
    if sys.argv[1] == 'planted':
        sys.exit(cmd_planted(sys.argv[2:]))
    print(__doc__)
    sys.exit(2)
