"""Radius and nearest singularity of the 1/d (and 1/(d-2)) series of the wave-map eigenvalues, from the coefficients lam_k of
wavemap_hierarchy.py. Estimators (numerical, spreads over estimator choices, not enclosures):
  ratio   r_k = c_(k+1)/c_k against x = 1/(k+1): for f ~ A (1 - e/R)^(-a) the ratio is exactly (1/R)(1 - (1-a) x), so a polynomial
          (Domb-Sykes) fit through the last P points gives 1/R as the intercept and (a - 1) = slope/intercept... (R < 0: singularity at e = R < 0)
  pair    (pair_estimate: ratio of u_k = c_(k+1) c_(k-1) - c_k^2; it failed its planted check and is NOT used; complex pairs are read from Pade poles, M >= 16)
  pade    poles of the [M/M] Pade approximant (where poles cluster; a branch point shows as a string of poles on a cut)
Planted checks (the same estimators on series with known singularities; controls `--mutate=noextrap` (last ratio, no extrapolation) and
`--mutate=alpha` (wrong exponent bookkeeping: x = 1/(2(k+1))) must fail; `--mutate=shift` (x = 1/k) does not move the radius, so it is not a control).
  wavemap_tail.py planted [--mutate=noextrap|alpha|shift]
  wavemap_tail.py series FILE [--K0 30]     the lam_k of a hierarchy JSON: radius, exponent, sign pattern, Pade poles
"""
import sys, json, argparse
import mpmath as mp


def poly_extrap(xs, ys):
    """value at x = 0 and slope of the interpolating polynomial through (xs, ys): returns (c0, c1)."""
    n = len(xs)
    A = mp.matrix(n, n)
    for i, x in enumerate(xs):
        for j in range(n):
            A[i, j] = x**j
    c = mp.lu_solve(A, mp.matrix(ys))
    return c[0], c[1]


def ratio_estimate(c, K1, P=8, mutate=''):
    """(1/R, exponent a) from the ratios r_k at k = K1-P+1 .. K1 against x = 1/(k+1) (mutate: shift -> 1/k, alpha -> 1/(2k))."""
    if mutate == 'noextrap':
        return c[K1 + 1] / c[K1], mp.mpf(0)
    ks = list(range(K1 - P + 1, K1 + 1))
    xs, ys = [], []
    for k in ks:
        r = c[k + 1] / c[k]
        x = mp.mpf(1) / (k + (0 if mutate == 'shift' else 1))
        if mutate == 'alpha':
            x = mp.mpf(1) / (2 * (k + 1))
        xs.append(x); ys.append(r)
    c0, c1 = poly_extrap(xs, ys)
    return c0, 1 + c1 / c0          # f ~ (1 - e/R)^(-a): ratio = (1/R)(1 - (1-a) x)  => slope = -(1-a)/R = (a-1)/R


def ls_estimate(c, k0, k1, deg, mutate=''):
    """least-squares fit of r_k = c_(k+1)/c_k, k = k0..k1, by a polynomial of degree deg in x = 1/(k+1): (1/R, a) as for ratio_estimate.
    Well conditioned (many points, low degree); the error is the truncation of the 1/k expansion, read as a spread over (k0, deg)."""
    if mutate == 'noextrap':
        deg = 0
    xs = [mp.mpf(1) / (k + 1) for k in range(k0, k1 + 1)]
    ys = [c[k + 1] / c[k] for k in range(k0, k1 + 1)]
    A = mp.matrix(len(xs), deg + 1)
    for i, x in enumerate(xs):
        for j in range(deg + 1):
            A[i, j] = x**j
    sol = mp.lu_solve(A, mp.matrix(ys))          # least squares via the normal equations of lu_solve on a non-square matrix
    c0 = sol[0]
    c1 = sol[1] if deg >= 1 else mp.mpf(0)
    return c0, 1 + c1 / c0


def pair_estimate(c, K1, P=8, mutate=''):
    """(R^-2, cos theta/R...) from u_k = c_(k+1) c_(k-1) - c_k^2 (a pair at R exp(+-i theta) gives u_k ~ R^-2k k^(2a-2)), and theta from the
    recurrence fit c_(k+1) = p c_k - q c_(k-1) over the last 2P points with q = R^-2 fixed by the estimate."""
    ks = list(range(K1 - P + 1, K1 + 1))
    xs, ys = [], []
    for k in ks:
        u0 = c[k] * c[k - 2] - c[k - 1]**2
        u1 = c[k + 1] * c[k - 1] - c[k]**2
        x = mp.mpf(1) / (k + (0 if mutate == 'shift' else 1))
        xs.append(x); ys.append(u1 / u0)
    c0, c1 = poly_extrap(xs, ys)
    q = c0                              # R^-2
    # p from c_(k+1) + q c_(k-1) = p c_k at the last point, extrapolated like the ratio
    xs2, ys2 = [], []
    for k in ks:
        xs2.append(mp.mpf(1) / (k + (0 if mutate == 'shift' else 1))); ys2.append((c[k + 1] + q * c[k - 1]) / c[k])
    p0, p1 = poly_extrap(xs2, ys2)
    R = 1 / mp.sqrt(q)
    cth = p0 / (2 * mp.sqrt(q))
    return R, mp.acos(cth) if abs(cth) <= 1 else None


def pade_poles(c, M):
    """poles (modulus order) of the [M/M] Pade approximant of sum c_k e^k."""
    p, q = mp.pade(c[:2 * M + 1], M, M)
    roots = mp.polyroots(q[::-1], maxsteps=500, extraprec=200)
    return sorted(roots, key=lambda z: abs(z))


def sign_pattern(c, k0, k1):
    return ''.join('+' if c[k] > 0 else '-' for k in range(k0, k1 + 1))


def planted(mutate):
    mp.mp.dps = 60
    K = 44
    ok = True
    R = mp.mpf(1) / 3
    # (a) (1 - e/R)^(-1/2): exact binomial series
    ca = [mp.binomial(-mp.mpf(1) / 2, k) * (-1 / R)**k for k in range(K + 2)]
    inv, a = ratio_estimate(ca, 40, 8, mutate)
    good = abs(1 / inv - R) < mp.mpf('1e-6') and abs(a - mp.mpf(1) / 2) < 1e-4
    print('planted (a) (1 - 3e)^(-1/2): R = %s (exact 1/3), exponent %s (exact 0.5) %s' % (mp.nstr(1 / inv, 12), mp.nstr(a, 8), 'ok' if good else 'FAILED'))
    ok &= good
    # (b) rival singularity at 1.5 R (2/3 ratio): contamination ~ (R/R')^K K ~ 4e-6, amplified by the degree-7 extrapolation; sensitivity, pass < 1e-3 relative
    cb = [0] * (K + 2)
    for k in range(K + 2):
        cb[k] = ca[k] + (mp.mpf('0.3') * ca[k - 1] if k >= 1 else 0) + mp.mpf('0.5') * mp.binomial(-mp.mpf(3) / 2, k) * (-2)**k
    inv, a = ratio_estimate(cb, 40, 8, mutate)
    good = abs(1 / inv - R) < mp.mpf('1e-3') * R
    print('planted (b) (1-3e)^(-1/2)(1+0.3e) + 0.5 (1-2e)^(-3/2), rival at 1.5 R: R = %s (exact 1/3), relative error %s (sensitivity, pass < 1e-3) %s' % (
        mp.nstr(1 / inv, 12), mp.nstr(abs(1 / inv - R) / R, 3), 'ok' if good else 'FAILED'))
    ok &= good
    # (b') the same with the rival at R' = 1: contamination ~ 1e-19
    cb2 = [0] * (K + 2)
    for k in range(K + 2):
        cb2[k] = ca[k] + (mp.mpf('0.3') * ca[k - 1] if k >= 1 else 0) + mp.mpf('0.5') * mp.binomial(-mp.mpf(3) / 2, k) * (-1)**k
    inv, a = ratio_estimate(cb2, 40, 8, mutate)
    good = abs(1 / inv - R) < mp.mpf('1e-6')
    print("planted (b') (1-3e)^(-1/2)(1+0.3e) + 0.5 (1-e)^(-3/2): R = %s (exact 1/3) %s" % (mp.nstr(1 / inv, 12), 'ok' if good else 'FAILED'))
    ok &= good
    # (c) negative singularity: (1 + 4e)^(-1/2): R = -1/4
    cc = [mp.binomial(-mp.mpf(1) / 2, k) * mp.mpf(4)**k for k in range(K + 2)]
    inv, a = ratio_estimate(cc, 40, 8, mutate)
    good = abs(1 / inv + mp.mpf(1) / 4) < mp.mpf('1e-6')
    print('planted (c) (1 + 4e)^(-1/2): 1/R = %s (exact -4) %s' % (mp.nstr(inv, 12), 'ok' if good else 'FAILED'))
    ok &= good
    # (d) complex pair at R e^(+-i th), R = 1/3, th = 0.3: coefficients real; the ratio estimator is not used on pairs (it does not apply); Pade M = 16, 18, 20
    th = mp.mpf('0.3')
    z = mp.exp(-1j * th) / R
    cd = [2 * mp.re(mp.binomial(-mp.mpf(1) / 2, k) * (-z)**k) for k in range(K + 2)]
    for name, ser, tgt, th0 in (('a', ca, R, 0), ('d', cd, R, th)):
        for M in (16, 18, 20):
            pl = pade_poles(ser, M)
            z0 = pl[0]
            gd = abs(abs(z0) - tgt) < mp.mpf('0.1') * tgt and abs(abs(mp.arg(z0)) - th0) < mp.mpf('0.15')
            print('  Pade [%d/%d] nearest pole of (%s): %s (|z| = %s, arg %s) %s' % (M, M, name, mp.nstr(z0, 6), mp.nstr(abs(z0), 6), mp.nstr(mp.arg(z0), 4), 'ok' if gd else 'FAILED'))
            ok &= gd
    # (f) least-squares estimator on (a), (b'), (c): window 20..40, degree 3, pass 1e-6 on 1/R
    for name, ser, tgt in (('a', ca, 1 / R), ("b'", cb2, 1 / R), ('c', cc, -mp.mpf(4))):
        inv, a_ = ls_estimate(ser, 20, 40, 3, mutate)
        good = abs(inv - tgt) < mp.mpf('1e-6') * abs(tgt)
        print('planted LS (%s): 1/R = %s (exact %s) %s' % (name, mp.nstr(inv, 12), mp.nstr(tgt, 8), 'ok' if good else 'FAILED'))
        ok &= good
    print('PLANTED ESTIMATORS', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def analyze(fn, K0, form_label=''):
    mp.mp.dps = 80
    rec = json.load(open(fn))
    c = [mp.mpf(x) for x in rec['lam']]
    K = len(c) - 2
    print('%s branch %s, %s-form, K = %d' % (fn.split('/')[-1], rec['branch'], rec['form'], K + 1))
    print('  signs k = %d..%d: %s' % (K0, K + 1, sign_pattern(c, K0, K + 1)))
    print('  ratios c_(k+1)/c_k at k = %s: %s' % ('35,36,37,38,39', ' '.join(mp.nstr(c[k + 1] / c[k], 7) for k in range(35, 40))))
    outs = []
    for K1 in (K - 6, K - 3, K):
        for P in (6, 8, 10):
            inv, a = ratio_estimate(c, K1, P)
            outs.append((K1, P, inv, a))
    invs = [o[2] for o in outs]
    print('  ratio estimator (K1 in {%d,%d,%d}, P in {6,8,10}): 1/R in [%s, %s], exponent a in [%s, %s]' % (
        K - 6, K - 3, K, mp.nstr(min(invs), 10), mp.nstr(max(invs), 10), mp.nstr(min(o[3] for o in outs), 6), mp.nstr(max(o[3] for o in outs), 6)))
    ls_out = [ls_estimate(c, k0, K, deg) for k0 in (15, 20, 25) for deg in (2, 3, 4)]
    lv = [o[0] for o in ls_out]; la = [o[1] for o in ls_out]
    print('  LS estimator (k0 in {15,20,25}, deg in {2,3,4}, k up to %d): 1/R in [%s, %s], exponent a in [%s, %s]' % (K, mp.nstr(min(lv), 8), mp.nstr(max(lv), 8), mp.nstr(min(la), 5), mp.nstr(max(la), 5)))
    for M in (16, 18, 20):
        if 2 * M + 1 <= len(c):
            pl = pade_poles(c, M)[:3]
            print('  Pade [%d/%d] nearest poles: %s' % (M, M, '  '.join(mp.nstr(z, 7) for z in pl)))
    return rec, outs


def collision(f3, f4):
    """two branches that meet at a square-root branch point: S_k = c3_k + c4_k is regular there, D_k = c3_k - c4_k carries the singularity."""
    mp.mp.dps = 80
    r3 = json.load(open(f3)); r4 = json.load(open(f4))
    c3 = [mp.mpf(x) for x in r3['lam']]; c4 = [mp.mpf(x) for x in r4['lam']]
    S = [x + y for x, y in zip(c3, c4)]; D = [x - y for x, y in zip(c3, c4)]
    K = len(S) - 2
    print('%s-form, branches %s and %s: |S_k / c3_k| at k = 10, 20, 30, 40: %s' % (r3['form'], r3['branch'], r4['branch'], ' '.join(mp.nstr(abs(S[k] / c3[k]), 4) for k in (10, 20, 30, 40))))
    for name, ser in (('c3', c3), ('c4', c4), ('D', D), ('S', S)):
        out = [ls_estimate(ser, k0, K, deg) for k0 in (15, 20, 25) for deg in (2, 3, 4)]
        print('  LS 1/R of %s: [%s, %s], exponent a in [%s, %s]' % (name, mp.nstr(min(o[0] for o in out), 8), mp.nstr(max(o[0] for o in out), 8),
                                                              mp.nstr(min(o[1] for o in out), 5), mp.nstr(max(o[1] for o in out), 5)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cmd', choices=['planted', 'series', 'collision'])
    ap.add_argument('files', nargs='*')
    ap.add_argument('--K0', type=int, default=30)
    ap.add_argument('--mutate', default='')
    a = ap.parse_args()
    a.mutate = a.mutate.replace('--mutate=', '')
    if a.cmd == 'planted':
        planted(a.mutate)
    elif a.cmd == 'collision':
        collision(a.files[0], a.files[1])
    else:
        for fn in a.files:
            analyze(fn, a.K0)


if __name__ == '__main__':
    main()
