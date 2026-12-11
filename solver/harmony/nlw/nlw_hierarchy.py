"""1/d hierarchy for the unstable rate lam*(d) of the explicit cubic-NLW blowup (l = 0), from the radial equation.

With y = rho^2/d, eps = 1/d and f(rho) = g(y) the radial equation of nlw_ss.py is (nlw_symbolic.py checks it, residual 0)
  E g = 4 y (eps - y) g'' + (2 - (4 lam + 10) y) g' - [(lam+1)(lam+2) - V(y; eps)] g = 0,
  V = 24 (1-eps)(1-4 eps) / (1 + 3y - 4 eps)^2.
The eigenfunction is analytic at y = 0 (rho = 0) and smooth at y = eps (rho = 1). Expand g = sum eps^k g_k,
lam = sum eps^k lam_k. Order k: L_0 g_k = -R_k, with L_0 g = -4 y^2 g'' + (2 - c0 y) g' - (Lam0 - V_0) g, c0 = 4 lam0 + 10,
Lam0 = (lam0+1)(lam0+2), and R_k the source from lower orders (R_k = lam_k rho_lam + R0_k).
y = 0 is an irregular singular point of L_0 (rank 1): the power series solution of L_0 g = r is unique given g(0), and
diverges like Gamma(n + lam0 + 1/2) 2^n unless a Stokes constant vanishes. The exact eigenfunction's series has radius of
convergence of order 1/3 (it has no (1-rho^2)^s part), so each g_k must be convergent. L_0 is self-adjoint with the weight
mu = y^(lam0 + 1/2) exp(1/(2y)), (-4 y^2 mu g')' - mu (Lam0 - V_0) g = mu L_0 g. For a convergent g, the Hankel-loop integral
of mu h r over a loop around y = 0 that starts and ends at 0^- vanishes (boundary terms vanish), h = g_0 the convergent
solution of L_0 h = 0. With t = 1/y it is Hankel's integral of 1/Gamma, and for r h = sum q_m y^m
  J[q] = sum_m q_m 2^-m / Gamma(m + c0/4)   (= 0 is the solvability condition that fixes lam_k).
This is a solvability condition at an irregular singular point (a Stokes-constant condition), not a turning-point matching.
lam_0 = 2 (g_0 = (1+3y)^-2) is verified in nlw_symbolic.py and `order0` below (zeros of the Stokes constant of g_0(lam)).

  nlw_hierarchy.py run [--K 9] [--N 100] [--dps 400] [--out FILE]       real problem, lam_k (JSON); K = 40 needs --N 260 --dps 900 (170 s)
  nlw_hierarchy.py csv --in FILE --out data/nlw_hierarchy_lambda_k.csv  lam_k to 60 digits
  nlw_hierarchy.py planted [--K 9] [--N 100] [--dps 400]               planted problem with exactly known lam_k
  nlw_hierarchy.py order0 [--dps 200]                                   Stokes constant of the order-0 series vs lam
  nlw_hierarchy.py diverge [--dps 500]                                  g_1's coefficient growth for solvable and changed lam_1
  nlw_hierarchy.py residual [--K 9 --N 100 --dps 400]                   exact E g at small eps with the series: falls like eps^(K+1)
  --mutate=weight|coef|drop|eps  (weight: J with the wrong Gamma argument; coef: V x 1.01; drop: omit the lam^2 term of
  Lam; eps: omit 4 eps y g'') makes `planted` exit non-zero.
Times use a clock; digits are mpmath mp.dps.
"""
import sys, os, json, time, argparse
import mpmath as mp


def conv(a, b, n):
    """coefficient n of the product of two series."""
    return mp.fsum(a[m] * b[n - m] for m in range(n + 1))


def smul(a, b, n):
    c = [mp.mpf(0)] * n
    for i in range(min(n, len(a))):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(min(n - i, len(b))):
            c[i + j] += ai * b[j]
    return c


def inv_pow(m, n, scale=3):
    """series of (1 + scale y)^-m, n terms."""
    return [mp.binomial(-m, k) * mp.mpf(scale)**k for k in range(n)]


def real_V(K, n, mutate=''):
    """V_k(y), k = 0..K, as series of n terms: V = 24 (1-eps)(1-4eps) (1+3y)^-2 (1 - 4 eps/(1+3y))^-2."""
    p = [mp.mpf(1), mp.mpf(-5), mp.mpf(4)]
    coef = mp.mpf('1.01') if mutate == 'coef' else 1
    ip = {j: inv_pow(2 + j, n) for j in range(K + 1)}
    out = []
    for k in range(K + 1):
        v = [mp.mpf(0)] * n
        for j in range(k + 1):
            pk = p[k - j] if k - j < 3 else 0
            if pk == 0:
                continue
            w = 24 * coef * (j + 1) * mp.mpf(4)**j * pk
            for m in range(n):
                v[m] += w * ip[j][m]
        out.append(v)
    return out


def solve_L0(r, a0, lam0, V0, n):
    """power series solution a (n terms) of L_0 a = r with a_0 = a0: 2 (m+1) a_{m+1} = r_m + (4 m (m-1) + c0 m + Lam0) a_m
    - (V0 a)_m. Exact in the coefficients; the unstable (divergent) direction is not excited when r is solvable."""
    c0 = 4 * lam0 + 10; Lam0 = (lam0 + 1) * (lam0 + 2)
    a = [mp.mpf(a0)]
    for m in range(n - 1):
        a.append((r[m] + (4 * m * (m - 1) + c0 * m + Lam0) * a[m] - conv(V0, a, m)) / (2 * (m + 1)))
    return a


def Jfun(q, lam0, N, mutate=''):
    c0 = 4 * lam0 + 10
    sh = 1 if mutate == 'weight' else 0
    return mp.fsum(q[m] * mp.mpf(2)**(-m) * mp.rgamma(m + mp.mpf(c0) / 4 + sh) for m in range(N))


def hierarchy(lam0, Vs, K, N, mutate='', verbose=False):
    """lam_0..lam_K and g_0..g_K for the problem with potential series Vs[k] (each of length >= N + K + 4).
    N: terms used in the solvability sums; the series are carried to Nf = N + K + 4 terms."""
    Nf = N + K + 4
    lam0 = mp.mpf(lam0)
    V0 = Vs[0]
    one = [mp.mpf(0)] * Nf
    g = [solve_L0(one, 1, lam0, V0, Nf)]
    lam = [lam0]
    rho = [(-4 * m - (2 * lam0 + 3)) * g[0][m] for m in range(Nf)]
    Jrho = Jfun(smul(g[0], rho, N), lam0, N, mutate)
    info = {'Jrho': Jrho, 'J0': []}
    for k in range(1, K + 1):
        n = Nf - k
        R0 = [mp.mpf(0)] * n
        for m in range(n):
            R0[m] = 4 * (m + 1) * m * g[k - 1][m + 1] if mutate != 'eps' else mp.mpf(0)
        for i in range(1, k):
            for m in range(n):
                R0[m] += lam[i] * (-4 * m - (2 * lam0 + 3)) * g[k - i][m]
        for s in range(2, k + 1):
            if mutate == 'drop':
                break
            qs = mp.fsum(lam[i] * lam[s - i] for i in range(1, s))
            for m in range(n):
                R0[m] -= qs * g[k - s][m]
        for i in range(1, k + 1):
            prod = smul(Vs[i], g[k - i], n)
            for m in range(n):
                R0[m] += prod[m]
        J0 = Jfun(smul(g[0], R0, N), lam0, N, mutate)
        lk = -J0 / Jrho
        lam.append(lk)
        r = [-(lk * rho[m] + R0[m]) for m in range(n)]
        gk = solve_L0(r, 0, lam0, V0, n)
        gk += [mp.mpf(0)] * (Nf - n)       # entries past n - 1 are not valid; never read (lengths shrink by k)
        g.append(gk)
        info['J0'].append(J0)
        if verbose:
            print('lam_%d = %s' % (k, mp.nstr(lk, 30)), flush=True)
    return lam, g, info


# ---- planted problem: exact eigenfunction G = (1+2y)^-3 exp(eps y), exact lam_pl(eps), same operator ----
PL_LAM0 = mp.mpf(3) / 2


def planted_lam(K):
    """exact planted lam_k, k = 0..K (rationals, signs mixed, none zero)."""
    return [PL_LAM0] + [mp.mpf((-1)**(k + 1) * (k + 2)) / (k * k + 3) for k in range(1, K + 1)]


def planted_V(K, n, mutate=''):
    """V_pl(y; eps) = Lam(lam_pl) - 4y(eps-y) G''/G - (2 - c(lam_pl) y) G'/G as eps-series of y-series, so that
    E G = 0 holds exactly with lam = lam_pl(eps). G'/G = -6/(1+2y) + eps; G''/G = 12/(1+2y)^2 + (G'/G)^2."""
    lp = planted_lam(K)
    # eps-polynomials in 2-D arrays [k][m]
    def zero():
        return [[mp.mpf(0)] * n for _ in range(K + 1)]

    def mul2(A, B):
        C = zero()
        for i in range(K + 1):
            for j in range(K + 1 - i):
                C[i + j] = [C[i + j][m] + x for m, x in enumerate(smul(A[i], B[j], n))]
        return C

    def add2(A, B, s=1):
        return [[A[k][m] + s * B[k][m] for m in range(n)] for k in range(K + 1)]
    u = [(-mp.mpf(2))**m for m in range(n)]
    A = zero(); A[0] = [-6 * x for x in u]
    if K >= 1:
        A[1][0] += 1
    B = zero(); u2 = smul(u, u, n)
    B[0] = [12 * x for x in u2]
    B = add2(B, mul2(A, A))
    ymy = zero()                           # 4 y (eps - y)
    if K >= 1:
        ymy[1][1] += 4
    ymy[0][2] += -4
    Lam = zero(); cc = zero()
    # Lam(eps) = (lam+1)(lam+2) with lam(eps) = sum lp_k eps^k
    lam_eps = [lp[k] for k in range(K + 1)]
    for i in range(K + 1):
        for j in range(K + 1 - i):
            Lam[i + j][0] += lam_eps[i] * lam_eps[j]
    for k in range(K + 1):
        Lam[k][0] += 3 * lam_eps[k]
    Lam[0][0] += 2
    for k in range(K + 1):
        cc[k][0] = 4 * lam_eps[k] + (10 if k == 0 else 0)
    two_cy = zero()                        # 2 - c y
    two_cy[0][0] = mp.mpf(2)
    for k in range(K + 1):
        two_cy[k][1] -= cc[k][0]
    V = add2(add2(Lam, mul2(ymy, B), -1), mul2(two_cy, A), -1)
    if mutate == 'coef':
        V = [[mp.mpf('1.01') * x for x in row] for row in V]
    return V


def planted_g_exact(K, n):
    """coefficients in y of the exact planted G(y; eps) = (1+2y)^-3 exp(eps y), g_k = eps^k coefficient."""
    base = inv_pow(3, n, 2)
    out = []
    for k in range(K + 1):
        # eps^k coefficient of exp(eps y) is y^k / k!
        c = [mp.mpf(0)] * n
        for m in range(n - k):
            c[m + k] = base[m] / mp.factorial(k)
        out.append(c)
    return out


def cmd_planted(a):
    mp.mp.dps = a.dps
    K, N = a.K, a.N
    mut = a.mutate
    Vs = planted_V(K, N + K + 4, mut)
    t0 = time.time()
    lam, g, info = hierarchy(PL_LAM0, Vs, K, N, mut)
    ex = planted_lam(K)
    gex = planted_g_exact(K, N + K + 4)
    ok = True
    print('planted: lam_0 = 3/2, exact lam_k = (-1)^(k+1) (k+2)/(k^2+3); dps=%d N=%d K=%d' % (a.dps, N, K))
    for k in range(K + 1):
        err = abs(lam[k] - ex[k])
        dg = max([abs(g[k][m] - gex[k][m]) for m in range(20)])
        digits = -mp.log10(err / abs(ex[k])) if err > 0 else mp.inf
        print('k=%d  lam_k = %s  agree digits %s  max|g_k - exact| (20 coeffs) = %s' % (
            k, mp.nstr(lam[k], 25), mp.nstr(digits, 6), mp.nstr(dg, 3)))
        ok &= bool(digits >= 60)
    print('planted truth', 'PASS' if ok else 'FAIL', '(pass: >= 60 digits at every k) %.1f s' % (time.time() - t0))
    sys.exit(0 if ok else 1)


def cmd_run(a):
    mp.mp.dps = a.dps
    K, N = a.K, a.N
    t0 = time.time()
    Vs = real_V(K, N + K + 4, a.mutate)
    lam, g, info = hierarchy(2, Vs, K, N, a.mutate, verbose=True)
    # order 0 check: g_0 is (1+3y)^-2
    ex = inv_pow(2, 40)
    d0 = max(abs(g[0][m] - ex[m]) for m in range(40))
    print('max |g_0 - (1+3y)^-2| over 40 coefficients: %s' % mp.nstr(d0, 3))
    rec = {'dps': a.dps, 'N': N, 'K': K, 'mutate': a.mutate, 'lam': [mp.nstr(x, a.dps - 60) for x in lam],
           'g0_err': mp.nstr(d0, 3), 'seconds': round(time.time() - t0, 1)}
    if a.out:
        with open(a.out, 'w') as fh:
            json.dump(rec, fh)
    print('seconds', rec['seconds'])
    if d0 > mp.mpf(10)**(-30):
        print('ORDER-0 CHECK FAILED: g_0 is not the convergent series (1+3y)^-2')
        sys.exit(1)
    return lam, g


def cmd_order0(a):
    """Stokes constant S0(lam) ~ lim a_n / (Gamma(n + lam + 1/2) 2^n) of the order-0 series (V = V_0), vs lam, and its
    real zeros. A convergent series has S0 = 0: the order-0 eigenvalues."""
    mp.mp.dps = a.dps
    n = 260
    V0 = inv_pow(2, n)
    V0 = [24 * (mp.mpf('1.01') if a.mutate == 'coef' else 1) * x for x in V0]

    def S0(lam):
        lam = mp.mpf(lam)
        r = [mp.mpf(0)] * n
        aa = solve_L0(r, 1, lam, V0, n)
        seq = [aa[m] * mp.rgamma(m + lam + mp.mpf(1) / 2) / mp.mpf(2)**m for m in range(n)]
        # Richardson in 1/m on the tail m = 200 .. 240
        pts = list(range(200, 241, 4))
        lim = mp.richardson(seq[200:241:4]) if False else None
        # polynomial extrapolation in 1/m through the points
        xs = [mp.mpf(1) / m for m in pts]; ys = [seq[m] for m in pts]
        A = mp.matrix(len(xs), len(xs))
        for i, x in enumerate(xs):
            for j in range(len(xs)):
                A[i, j] = x**j
        c = mp.lu_solve(A, mp.matrix(ys))
        return c[0], seq[240]
    print('lam   S0(lam) [extrapolated in 1/n]   raw at n=240')
    vals = []
    for lam in [x / 4 for x in range(-20, 25)]:
        s, raw = S0(lam)
        vals.append((lam, s))
        print('%6.2f  %s  %s' % (lam, mp.nstr(s, 12), mp.nstr(raw, 8)))
    zeros = []
    for (l1, s1), (l2, s2) in zip(vals, vals[1:]):
        if s1 * s2 < 0:
            z = mp.findroot(lambda x: S0(x)[0], (mp.mpf(l1), mp.mpf(l2)), solver='anderson', tol=1e-30)
            zeros.append(z)
    print('zeros of S0 on [-5, 6]:', [mp.nstr(z, 20) for z in zeros])
    ok = any(abs(z - 2) < 1e-15 for z in zeros) and any(abs(z - 1) < 1e-15 for z in zeros)
    print('order-0 zeros include 1 and 2:', ok)
    # published d = infinity row of [GMS20] Table 1 (arXiv:1905.13739, 5 decimals): lam_{-1}, lam_{-2}, lam_{-3}
    pub = [mp.mpf('-0.55593'), mp.mpf('-2.13344'), mp.mpf('-3.76974')]
    neg = sorted([z for z in zeros if z < 0], reverse=True)
    okp = len(neg) >= 3 and all(abs(neg[i] - pub[i]) < mp.mpf('0.5e-5') for i in range(3))
    print('negative zeros vs published d = infinity row (-0.55593, -2.13344, -3.76974), |diff| < 5e-6:', okp,
          [mp.nstr(neg[i] - pub[i], 3) for i in range(min(3, len(neg)))])
    ok = ok and okp
    sys.exit(0 if ok else 1)


def cmd_diverge(a):
    """Mechanism check: g_1 from the solvable lam_1 has coefficients growing like 3^n (radius 1/3); with lam_1 changed by a relative
    1e-6 or 1% they grow like Gamma(n + 5/2) 2^n (the series diverges). Pass: |a_{n+1}/a_n| < 4 at n = 230 for the solvable
    lam_1, and > 100 for both changed ones."""
    mp.mp.dps = a.dps
    K, N = 1, 300
    Vs = real_V(K, 300 + 8, a.mutate)
    lam, g, info = hierarchy(2, Vs, K, N, a.mutate)
    n = 240
    lam0 = mp.mpf(2); V0 = Vs[0]
    one = [mp.mpf(0)] * n
    g0 = solve_L0(one, 1, lam0, V0, n)
    rho = [(-4 * m - (2 * lam0 + 3)) * g0[m] for m in range(n)]
    R0 = [4 * (m + 1) * m * g0[m + 1] if m + 1 < n else mp.mpf(0) for m in range(n - 1)]
    prod = smul(Vs[1], g0, n - 1)
    R0 = [R0[m] + prod[m] for m in range(n - 1)]
    ok = True
    for name, fac in (('solvable lam_1', 1), ('lam_1 (1 + 1e-6)', 1 + mp.mpf('1e-6')), ('lam_1 x 1.01', mp.mpf('1.01'))):
        lk = lam[1] * fac
        r = [-(lk * rho[m] + R0[m]) for m in range(n - 1)]
        gk = solve_L0(r, 0, lam0, V0, n - 1)
        rat = [abs(gk[m + 1] / gk[m]) for m in (60, 120, 180, 230)]
        print('%-18s |a_{n+1}/a_n| at n = 60, 120, 180, 230: %s   (divergent growth would be ~ 2n + 5 = %s)' % (
            name, ' '.join(mp.nstr(x, 6) for x in rat), ' '.join(str(2 * m + 5) for m in (60, 120, 180, 230))))
        if fac == 1:
            ok &= bool(rat[-1] < 4)
        else:
            ok &= bool(rat[-1] > 100)
    print('MECHANISM CHECK', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def cmd_residual(a):
    """Algebra check independent of the solvability sums: put g = sum eps^k g_k, lam = sum eps^k lam_k (k <= K) into the exact scaled
    equation E g = 0 and evaluate E at y = 0.05; the residual must fall like eps^(K+1). Pass: log2 of the residual ratio for
    eps = 1/20 -> 1/40 -> 1/80 -> 1/160 behaving as K + 1 + O(eps) (slope - (K+1) halves each step, last within 0.15)."""
    mp.mp.dps = a.dps
    K, N = a.K, a.N
    Vs = real_V(K, N + K + 4, a.mutate)
    lam, g, info = hierarchy(2, Vs, K, N, a.mutate)
    y = mp.mpf('0.05'); nv = 90
    res = []
    for e in (20, 40, 80, 160):
        eps = mp.mpf(1) / e
        L = mp.fsum(lam[k] * eps**k for k in range(K + 1))
        gs = [mp.fsum(g[k][m] * eps**k for k in range(K + 1)) for m in range(nv + 2)]
        g0v = mp.fsum(gs[m] * y**m for m in range(nv)); g1v = mp.fsum(m * gs[m] * y**(m - 1) for m in range(1, nv))
        g2v = mp.fsum(m * (m - 1) * gs[m] * y**(m - 2) for m in range(2, nv))
        V = 24 * (1 - eps) * (1 - 4 * eps) / (1 + 3 * y - 4 * eps)**2
        E = 4 * y * (eps - y) * g2v + (2 - (4 * L + 10) * y) * g1v - ((L + 1) * (L + 2) - V) * g0v
        res.append(abs(E))
        print('eps = 1/%3d  |E g| = %s' % (e, mp.nstr(abs(E), 5)))
    slopes = [mp.log(res[i] / res[i + 1], 2) for i in range(3)]
    print('log2 of successive residual ratios (expect K + 1 = %d):' % (K + 1), [mp.nstr(x, 5) for x in slopes])
    ex = [x - (K + 1) for x in slopes]
    ok = abs(ex[-1]) < 0.15 and all(0.4 < ex[i + 1] / ex[i] < 0.6 for i in range(2))
    print('slope - (K+1):', [mp.nstr(x, 4) for x in ex], 'successive ratios (expect ~0.5):', [mp.nstr(ex[i + 1] / ex[i], 4) for i in range(2)])
    print('RESIDUAL CHECK', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def cmd_csv(a):
    """lam_k of a `run` JSON as data/nlw_hierarchy_lambda_k.csv (60 digits, the run's dps and N noted)."""
    import csv
    rec = json.load(open(a.inp))
    mp.mp.dps = 120
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['k', 'lambda_k', 'dps', 'N', 'source'])
        for k, x in enumerate(rec['lam']):
            w.writerow([k, mp.nstr(mp.mpf(x), 60), rec['dps'], rec['N'], 'nlw_hierarchy.py run --K %d --N %d --dps %d' % (rec['K'], rec['N'], rec['dps'])])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cmd', choices=['run', 'planted', 'order0', 'diverge', 'residual', 'csv'])
    ap.add_argument('--in', dest='inp', default='')
    ap.add_argument('--K', type=int, default=9); ap.add_argument('--N', type=int, default=100)
    ap.add_argument('--dps', type=int, default=400); ap.add_argument('--out', default='')
    ap.add_argument('--mutate', default='', help='weight|coef|drop|eps')
    a = ap.parse_args()
    a.mutate = a.mutate.replace('--mutate=', '')
    {'run': cmd_run, 'planted': cmd_planted, 'order0': cmd_order0, 'diverge': cmd_diverge, 'residual': cmd_residual, 'csv': cmd_csv}[a.cmd](a)


if __name__ == '__main__':
    main()
