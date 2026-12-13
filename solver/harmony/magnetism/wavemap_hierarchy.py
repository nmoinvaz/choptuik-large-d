"""1/d hierarchy for the l = 0 eigenvalues of the explicit wave map f0 = 2 arctan(r/sqrt(d-2)) (corotational R^(d+1) -> S^d).

With v = sqrt(y) h(y) (wavemap_symbolic.py checks both scalings against the mode equation, residual 0):
  delta-form, r^2 = (d-2) y, delta = 1/(d-2):  4 y (delta - y) h'' + (2 + 8 delta - (4 lam + 10) y) h' - [(lam+1)(lam+2) - 8 (1+delta)/(1+y)^2] h = 0
  eps-form,   r^2 = d y,     eps = 1/d:        4 y (eps - y) h'' + (2 + 4 eps - (4 lam + 10) y) h' - [(lam+1)(lam+2) - 8 (1-eps)(1-2 eps)/(1-2 eps+y)^2] h = 0
Both are  A h'' + B h' - C h = 0  with A = 4y(e - y), B = 2 + b1 e - (4 lam + 10) y, C = (lam+1)(lam+2) - V(y; e), e the small parameter.
Order 0: L_0 h = -4 y^2 h'' + (2 - c0 y) h' - (Lam0 - V_0) h, V_0 = 8/(1+y)^2, c0 = 4 lam0 + 10, Lam0 = (lam0+1)(lam0+2): irregular singular point
y = 0 (rank 1), as in the cubic wave equation. The eigenfunction is analytic at y = 0 and at the light cone y = e; each h_k must be convergent.
L_0 is self-adjoint with the weight mu = y^(lam0+1/2) exp(1/(2y)); the Hankel loop through 0^- gives the solvability condition at every order
  J[h_0 R_k] = 0,  J[q] = sum_m q_m 2^-m / Gamma(m + lam0 + 5/2),   L_0 h_k = -R_k,  R_k = lam_k rho + R0_k,  rho = -4 y h_0' - (2 lam0 + 3) h_0.
order 0: lam0 is a zero of the Stokes constant S0(lam) = lim a_n/(Gamma(n + lam + 1/2) 2^n) of the formal solution a (a_0 = 1) of L_0 a = 0.
Since a_N = S0 Gamma(N + lam + 1/2) 2^N + O(1), the root of a_N(lam) (N = 130: error ~ 1e-250) gives lam0 to the digits the hierarchy needs.
Known exact branch: lam0 = 1 (gauge, time translation): h = 1/(1+y) (delta-form; h_k = 0), lam_k = 0.

  wavemap_hierarchy.py order0 [--dps 450 --Nlam 130 --out zeros.json]    zeros of S0 on [-8, 4] (refined), winding of a_N on a box
  wavemap_hierarchy.py planted [--form delta|eps] [--K 9 --N 100 --dps 400]  synthetic problem with exactly known lam_k (b1 of the form)
  wavemap_hierarchy.py gauge [--form delta|eps] [--K 9 --N 100 --dps 400]    real operator at lam0 = 1: lam_k = 0, h_k exact
  wavemap_hierarchy.py run --form delta|eps --zeros zeros.json --branch 1 [--K 12 --N 100 --dps 400 --out FILE]
  wavemap_hierarchy.py residual --zeros zeros.json --branch 1 --form eps     exact equation at small e with the series: falls like e^(K+1)
  wavemap_hierarchy.py diverge --zeros zeros.json --branch 1                  h_1's coefficient ratios for solvable / changed lam_1
  wavemap_hierarchy.py convert --delta FILE --eps FILE                        eps-series equals the delta-series with delta = eps/(1-2 eps)
  wavemap_hierarchy.py csv --in FILE [--in FILE ...] --out data/wavemap_hierarchy_lambda_k.csv
  --mutate=weight|coef|drop|eps|b1  (weight: Gamma(m + lam0 + 5/2 + 1); coef: V x 1.01; drop: omit the (lam_i lam_j) terms of Lam;
  eps: omit 4 e y h''; b1: omit b1 e h') makes planted / gauge / residual exit non-zero.
"""
import sys, os, json, time, argparse
import mpmath as mp


def conv(a, b, n):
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


def inv_pow(m, n, scale=1):
    """series of (1 + scale y)^-m, n terms."""
    return [mp.binomial(-m, k) * mp.mpf(scale)**k for k in range(n)]


# ---------------- problem specifications ----------------
class Spec:
    """b1 and the potential series V_k(y), k = 0..K (n terms each)."""

    def __init__(self, form, mutate=''):
        self.form = form; self.mutate = mutate
        self.b1 = {'delta': 8, 'eps': 4}[form]

    def V(self, K, n):
        coef = mp.mpf('1.01') if self.mutate == 'coef' else 1
        if self.form == 'delta':                    # 8 (1+delta) (1+y)^-2
            base = inv_pow(2, n)
            out = [[8 * coef * x for x in base]]
            if K >= 1:
                out.append([8 * coef * x for x in base])
            for _ in range(2, K + 1):
                out.append([mp.mpf(0)] * n)
            return out
        p = [mp.mpf(1), mp.mpf(-3), mp.mpf(2)]       # (1-eps)(1-2 eps)
        ip = {j: inv_pow(2 + j, n) for j in range(K + 1)}
        out = []
        for k in range(K + 1):
            v = [mp.mpf(0)] * n
            for j in range(k + 1):
                pk = p[k - j] if k - j < 3 else 0
                if pk == 0:
                    continue
                w = 8 * coef * (j + 1) * mp.mpf(2)**j * pk
                for m in range(n):
                    v[m] += w * ip[j][m]
            out.append(v)
        return out


def solve_L0(r, a0, lam0, V0, n):
    """power series solution a (n terms) of L_0 a = r, a_0 = a0: 2 (m+1) a_{m+1} = r_m + (4 m (m-1) + c0 m + Lam0) a_m - (V0 a)_m."""
    c0 = 4 * lam0 + 10; Lam0 = (lam0 + 1) * (lam0 + 2)
    a = [mp.mpf(a0)]
    for m in range(n - 1):
        a.append((r[m] + (4 * m * (m - 1) + c0 * m + Lam0) * a[m] - conv(V0, a, m)) / (2 * (m + 1)))
    return a


def Jfun(q, lam0, N, mutate=''):
    sh = 1 if mutate == 'weight' else 0
    return mp.fsum(q[m] * mp.mpf(2)**(-m) * mp.rgamma(m + lam0 + mp.mpf(5) / 2 + sh) for m in range(N))


def hierarchy(spec, lam0, K, N, verbose=False):
    """lam_0..lam_K and h_0..h_K; series carried to Nf = N + K + 4 terms."""
    mut = spec.mutate
    Nf = N + K + 4
    lam0 = mp.mpf(lam0) if not isinstance(lam0, mp.mpf) else lam0
    Vs = spec.V(K, Nf)
    V0 = Vs[0]
    one = [mp.mpf(0)] * Nf
    g = [solve_L0(one, 1, lam0, V0, Nf)]
    lam = [lam0]
    rho = [(-4 * m - (2 * lam0 + 3)) * g[0][m] for m in range(Nf)]
    Jrho = Jfun(smul(g[0], rho, N), lam0, N, mut)
    info = {'Jrho': Jrho, 'J0': []}
    for k in range(1, K + 1):
        n = Nf - k
        R0 = [mp.mpf(0)] * n
        if mut != 'eps':
            for m in range(n):
                R0[m] = 4 * (m + 1) * m * g[k - 1][m + 1]
        if mut != 'b1':
            for m in range(n):
                R0[m] += spec.b1 * (m + 1) * g[k - 1][m + 1]
        for i in range(1, k):
            for m in range(n):
                R0[m] += lam[i] * (-4 * m - (2 * lam0 + 3)) * g[k - i][m]
        for s in range(2, k + 1):
            if mut == 'drop':
                break
            qs = mp.fsum(lam[i] * lam[s - i] for i in range(1, s))
            for m in range(n):
                R0[m] -= qs * g[k - s][m]
        for i in range(1, k + 1):
            if all(x == 0 for x in Vs[i][:3]) and i >= 2 and spec.form == 'delta':
                continue
            prod = smul(Vs[i], g[k - i], n)
            for m in range(n):
                R0[m] += prod[m]
        J0 = Jfun(smul(g[0], R0, N), lam0, N, mut)
        lk = -J0 / Jrho
        lam.append(lk)
        r = [-(lk * rho[m] + R0[m]) for m in range(n)]
        gk = solve_L0(r, 0, lam0, V0, n)
        gk += [mp.mpf(0)] * (Nf - n)
        g.append(gk)
        info['J0'].append(J0)
        if verbose:
            print('lam_%d = %s' % (k, mp.nstr(lk, 30)), flush=True)
    return lam, g, info


# ---------------- order 0: Stokes zeros ----------------
def aN(lam, N, kappa=1):
    """coefficient a_N of the formal solution (a_0 = 1) of L_0 a = 0, from the 4-term recurrence of (1+y)^2 L_0 a + 8 kappa a = 0:
    2(m+1) a_{m+1} = (T_m - 8 kappa - 4m) a_m + (2 T_{m-1} - 2(m-1)) a_{m-1} + T_{m-2} a_{m-2}, T_m = 4m(m-1) + (4 lam + 10) m + (lam+1)(lam+2)."""
    c = 4 * lam + 10; Lam = (lam + 1) * (lam + 2)
    T = lambda m: 4 * m * (m - 1) + c * m + Lam
    a = [mp.mpf(1)]
    for m in range(N):
        v = (T(m) - 8 * kappa - 4 * m) * a[m]
        if m >= 1: v += (2 * T(m - 1) - 2 * (m - 1)) * a[m - 1]
        if m >= 2: v += T(m - 2) * a[m - 2]
        a.append(v / (2 * (m + 1)))
    return a[N], a


def cmd_order0(a):
    mp.mp.dps = a.dps
    kappa = mp.mpf('1.01') if a.mutate == 'coef' else 1
    N1, N2 = a.Nlam, a.Nlam + 40
    f = lambda x, N=N1: aN(mp.mpf(x), N, kappa)[0]
    xs = [mp.mpf(a.lo) + mp.mpf('0.0123') + mp.mpf(i) * mp.mpf('0.02') for i in range(int((a.hi - a.lo) / 0.02))]
    vals = [f(x) for x in xs]
    zeros = []
    for i in range(len(xs) - 1):
        if vals[i] * vals[i + 1] < 0:
            r1 = mp.findroot(f, (xs[i], xs[i + 1]), solver='illinois', tol=mp.mpf(10)**(-(a.dps - 8)), maxsteps=400, verify=False)
            r2 = mp.findroot(lambda x: f(x, N2), (r1, r1 + mp.mpf('1e-30')), solver='secant', tol=mp.mpf(10)**(-(a.dps - 8)), maxsteps=100, verify=False)
            zeros.append((r1, r2))
    print('order 0: zeros of the Stokes constant on [%g, %g] as roots of a_N(lam), N = %d and %d, dps = %d (kappa = %s)' % (a.lo, a.hi, N1, N2, a.dps, mp.nstr(kappa, 4)))
    ok = True
    for r1, r2 in zeros:
        dig = -mp.log10(abs(r1 - r2)) if r1 != r2 else mp.inf
        print('  lam = %s   N-agreement digits %s' % (mp.nstr(r1, 40), mp.nstr(dig, 6)))
    z1 = [r1 for r1, r2 in zeros if abs(r1 - 1) < mp.mpf('1e-3')]
    gauge_ok = bool(z1) and abs(z1[0] - 1) < mp.mpf(10)**(-100)
    agree_ok = all(abs(r1 - r2) < mp.mpf(10)**(-100) for r1, r2 in zeros) and len(zeros) > 0
    print('O1 lam = 1 is a zero (|root - 1| < 1e-100):', gauge_ok, '| two N agree to 100 digits at every zero:', agree_ok)
    ok = gauge_ok and agree_ok
    # O3: argument principle for a_N over Re in [lo, hi], |Im| <= 4: number of zeros equals the number of real zeros
    mp.mp.dps = 60
    g = lambda z: aN(z, N1, kappa)[0]
    m = 120
    re0, re1, im1 = mp.mpf(a.lo), mp.mpf(a.hi) + mp.mpf('0.013'), mp.mpf(4)
    re0 = re0 + mp.mpf('0.0071')
    pts = []
    for i in range(m): pts.append(mp.mpc(re0 + (re1 - re0) * i / m, -im1))
    for i in range(m): pts.append(mp.mpc(re1, -im1 + 2 * im1 * i / m))
    for i in range(m): pts.append(mp.mpc(re1 - (re1 - re0) * i / m, im1))
    for i in range(m): pts.append(mp.mpc(re0, im1 - 2 * im1 * i / m))
    vv = [g(z) for z in pts]
    ph = [mp.arg(vv[(i + 1) % len(vv)] / vv[i]) for i in range(len(vv))]
    w = sum(ph) / (2 * mp.pi)
    inbox = [r1 for r1, _ in zeros if re0 < r1 < re1]
    print('O3 winding of a_N over Re in [%g, %g], |Im| <= 4: %s, real zeros in box: %d, max phase step %s' % (
        a.lo, a.hi, mp.nstr(w, 6), len(inbox), mp.nstr(max(abs(x) for x in ph), 3)))
    o3 = abs(w - len(inbox)) < 0.01 and max(abs(x) for x in ph) < 1
    ok = ok and o3
    if a.out:
        json.dump({'dps': a.dps, 'Nlam': N1, 'zeros': [mp.nstr(r1, a.dps - 10) for r1, _ in zeros]}, open(a.out, 'w'))
    print('ORDER-0', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def load_lam0(a):
    mp.mp.dps = a.dps
    z = json.load(open(a.zeros))
    zs = sorted([mp.mpf(x) for x in z['zeros']], reverse=True)
    if a.branch == 'gauge':
        return mp.mpf(1)
    neg = [x for x in zs if x < 0]
    return neg[int(a.branch) - 1]


# ---------------- planted problem ----------------
PL_LAM0 = mp.mpf(3) / 2


def planted_lam(K):
    return [PL_LAM0] + [mp.mpf((-1)**(k + 1) * (k + 2)) / (k * k + 3) for k in range(1, K + 1)]


class PlantedSpec(Spec):
    """V_pl(y; e) = Lam(lam_pl) - 4y(e-y) G''/G - (2 + b1 e - c(lam_pl) y) G'/G with G = (1+2y)^-3 exp(e y): E G = 0 exactly."""

    def __init__(self, form, K, mutate=''):
        super().__init__(form, mutate); self.K = K

    def V(self, K, n):
        mutate = self.mutate; b1 = self.b1
        lp = planted_lam(K)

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
        ymy = zero()
        if K >= 1:
            ymy[1][1] += 4
        ymy[0][2] += -4
        Lam = zero(); cc = zero()
        for i in range(K + 1):
            for j in range(K + 1 - i):
                Lam[i + j][0] += lp[i] * lp[j]
        for k in range(K + 1):
            Lam[k][0] += 3 * lp[k]
        Lam[0][0] += 2
        for k in range(K + 1):
            cc[k][0] = 4 * lp[k] + (10 if k == 0 else 0)
        two_cy = zero()
        two_cy[0][0] = mp.mpf(2)
        if K >= 1:
            two_cy[1][0] += b1
        for k in range(K + 1):
            two_cy[k][1] -= cc[k][0]
        V = add2(add2(Lam, mul2(ymy, B), -1), mul2(two_cy, A), -1)
        if mutate == 'coef':
            V = [[mp.mpf('1.01') * x for x in row] for row in V]
        return V


def planted_g_exact(K, n):
    base = inv_pow(3, n, 2)
    out = []
    for k in range(K + 1):
        c = [mp.mpf(0)] * n
        for m in range(n - k):
            c[m + k] = base[m] / mp.factorial(k)
        out.append(c)
    return out


def cmd_planted(a):
    mp.mp.dps = a.dps
    K, N = a.K, a.N
    ok = True
    for form in ([a.form] if a.form else ['delta', 'eps']):
        spec = PlantedSpec(form, K, a.mutate)
        t0 = time.time()
        lam, g, info = hierarchy(spec, PL_LAM0, K, N)
        ex = planted_lam(K)
        gex = planted_g_exact(K, N + K + 4)
        print('planted (%s-form, b1 = %d): lam_0 = 3/2, exact lam_k = (-1)^(k+1)(k+2)/(k^2+3); dps=%d N=%d K=%d' % (form, spec.b1, a.dps, N, K))
        good = True
        for k in range(K + 1):
            err = abs(lam[k] - ex[k])
            dg = max([abs(g[k][m] - gex[k][m]) for m in range(20)])
            digits = -mp.log10(err / abs(ex[k])) if err > 0 else mp.inf
            print('  k=%d  lam_k = %s  agree digits %s  max|h_k - exact| (20 coeffs) = %s' % (k, mp.nstr(lam[k], 25), mp.nstr(digits, 6), mp.nstr(dg, 3)))
            good &= bool(digits >= 60)
        print('  planted truth (%s)' % form, 'PASS' if good else 'FAIL', '(pass: >= 60 digits at every k) %.1f s' % (time.time() - t0))
        ok &= good
    sys.exit(0 if ok else 1)


# ---------------- real problem, gauge branch ----------------
def gauge_h_exact(form, K, n):
    """exact gauge h_k[m]: delta-form 1/(1+y) has no delta dependence; eps-form 1/(1+y/(1-2 e)): (-1)^m C(m+k-1, k) 2^k for m >= 1."""
    out = []
    for k in range(K + 1):
        if form == 'delta':
            out.append([(-mp.mpf(1))**m if k == 0 else mp.mpf(0) for m in range(n)])
        else:
            out.append([(-mp.mpf(1))**m * (mp.binomial(m + k - 1, k) if (m >= 1 or k == 0) else 0) * mp.mpf(2)**k if m >= 1 or k == 0 else mp.mpf(0) for m in range(n)])
    return out


def cmd_gauge(a):
    mp.mp.dps = a.dps
    K, N = a.K, a.N
    ok = True
    for form in ([a.form] if a.form else ['delta', 'eps']):
        spec = Spec(form, a.mutate)
        t0 = time.time()
        lam, g, info = hierarchy(spec, mp.mpf(1), K, N)
        gex = gauge_h_exact(form, K, N + K + 4)
        mx = max(abs(lam[k]) for k in range(1, K + 1))
        dg = max(max(abs(g[k][m] - gex[k][m]) for m in range(30)) for k in range(K + 1))
        good = mx < mp.mpf(10)**(-60) and dg < mp.mpf(10)**(-60)
        print('gauge (%s-form): max_k |lam_k| (k = 1..%d) = %s, max |h_k - exact| over 30 coefficients = %s  %s  (%.1f s)' % (
            form, K, mp.nstr(mx, 4), mp.nstr(dg, 4), 'PASS' if good else 'FAIL', time.time() - t0))
        ok &= good
    print('GAUGE TRUTH', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


# ---------------- real runs ----------------
def cmd_run(a):
    mp.mp.dps = a.dps
    lam0 = load_lam0(a)
    spec = Spec(a.form, a.mutate)
    t0 = time.time()
    lam, g, info = hierarchy(spec, lam0, a.K, a.N, verbose=True)
    rec = {'form': a.form, 'branch': a.branch, 'dps': a.dps, 'N': a.N, 'K': a.K, 'mutate': a.mutate,
           'lam': [mp.nstr(x, a.dps - 60) for x in lam], 'Jrho': mp.nstr(info['Jrho'], 20), 'seconds': round(time.time() - t0, 1)}
    if a.out:
        json.dump(rec, open(a.out, 'w'))
    print('seconds', rec['seconds'], ' J[h_0 rho] =', rec['Jrho'])


def cmd_convert(a):
    """P4: [eps^k] of sum_j mu_j delta^j with delta = eps/(1-2 eps): sum_{j=1..k} mu_j C(k-1, j-1) 2^(k-j)."""
    mp.mp.dps = 120
    D = json.load(open(a.delta)); E = json.load(open(a.eps))
    mu = [mp.mpf(x) for x in D['lam']]; la = [mp.mpf(x) for x in E['lam']]
    K = min(len(mu), len(la)) - 1
    ok = True
    worst = 0
    for k in range(K + 1):
        c = mu[0] if k == 0 else mp.fsum(mu[j] * mp.binomial(k - 1, j - 1) * mp.mpf(2)**(k - j) for j in range(1, k + 1))
        dd = abs(c - la[k]) / max(abs(la[k]), mp.mpf(10)**(-30))
        worst = max(worst, dd)
    ok = worst < mp.mpf(10)**(-50)
    print('P4 (branch %s): max_k relative |eps-series - converted delta-series| over k = 0..%d: %s  %s' % (D['branch'], K, mp.nstr(worst, 3), 'PASS' if ok else 'FAIL'))
    sys.exit(0 if ok else 1)


def cmd_residual(a):
    """exact scaled equation at y = 0.05 with the series in e: the residual falls like e^(K+1) (slope - (K+1) halves; last within 0.15)."""
    mp.mp.dps = a.dps
    lam0 = load_lam0(a)
    spec = Spec(a.form, a.mutate)
    K, N = a.K, a.N
    lam, g, info = hierarchy(spec, lam0, K, N)
    y = mp.mpf('0.05'); nv = 90
    res = []
    for e in (20, 40, 80, 160):
        eps = mp.mpf(1) / e
        L = mp.fsum(lam[k] * eps**k for k in range(K + 1))
        gs = [mp.fsum(g[k][m] * eps**k for k in range(K + 1)) for m in range(nv + 2)]
        g0v = mp.fsum(gs[m] * y**m for m in range(nv)); g1v = mp.fsum(m * gs[m] * y**(m - 1) for m in range(1, nv))
        g2v = mp.fsum(m * (m - 1) * gs[m] * y**(m - 2) for m in range(2, nv))
        if a.form == 'delta':
            V = 8 * (1 + eps) / (1 + y)**2; b1 = 8
        else:
            V = 8 * (1 - eps) * (1 - 2 * eps) / (1 - 2 * eps + y)**2; b1 = 4
        E = 4 * y * (eps - y) * g2v + (2 + b1 * eps - (4 * L + 10) * y) * g1v - ((L + 1) * (L + 2) - V) * g0v
        res.append(abs(E))
        print('e = 1/%3d  |E h| = %s' % (e, mp.nstr(abs(E), 5)))
    slopes = [mp.log(res[i] / res[i + 1], 2) for i in range(3)]
    ex = [x - (K + 1) for x in slopes]
    ok = abs(ex[-1]) < 0.15 and all(0.4 < ex[i + 1] / ex[i] < 0.6 for i in range(2))
    print('slope - (K+1):', [mp.nstr(x, 4) for x in ex], 'successive ratios (expect ~0.5):', [mp.nstr(ex[i + 1] / ex[i], 4) for i in range(2)])
    print('RESIDUAL CHECK', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def cmd_diverge(a):
    """h_1 for the solvable lam_1 has coefficient ratios < 2 at n = 230 (radius <= 1); with lam_1 changed by 1e-6 or 1% they exceed 100
    (divergent growth ~ 2n + const)."""
    mp.mp.dps = a.dps
    lam0 = load_lam0(a)
    spec = Spec(a.form, a.mutate)
    K, N = 1, 300
    lam, g, info = hierarchy(spec, lam0, K, N)
    n = 240
    Vs = spec.V(K, n + 8)
    V0 = Vs[0]
    h0 = solve_L0([mp.mpf(0)] * n, 1, lam0, V0, n)
    rho = [(-4 * m - (2 * lam0 + 3)) * h0[m] for m in range(n)]
    R0 = [(4 * (m + 1) * m + spec.b1 * (m + 1)) * h0[m + 1] if m + 1 < n else mp.mpf(0) for m in range(n - 1)]
    prod = smul(Vs[1], h0, n - 1)
    R0 = [R0[m] + prod[m] for m in range(n - 1)]
    ok = True
    for name, fac in (('solvable lam_1', 1), ('lam_1 (1 + 1e-6)', 1 + mp.mpf('1e-6')), ('lam_1 x 1.01', mp.mpf('1.01'))):
        lk = lam[1] * fac if lam[1] != 0 else (mp.mpf('1e-6') if fac != 1 else 0)
        r = [-(lk * rho[m] + R0[m]) for m in range(n - 1)]
        gk = solve_L0(r, 0, lam0, V0, n - 1)
        rat = [abs(gk[m + 1] / gk[m]) if gk[m] != 0 else mp.mpf(0) for m in (60, 120, 180, 230)]
        print('%-18s |a_{n+1}/a_n| at n = 60, 120, 180, 230: %s   (divergent growth ~ 2n + const)' % (name, ' '.join(mp.nstr(x, 6) for x in rat)))
        if fac == 1:
            ok &= bool(rat[-1] < 2.5)
        else:
            ok &= bool(rat[-1] > 100)
    print('MECHANISM CHECK', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def cmd_csv(a):
    import csv
    mp.mp.dps = 120
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['form', 'branch', 'k', 'lambda_k', 'dps', 'N', 'source'])
        for fn in a.inp:
            rec = json.load(open(fn))
            for k, x in enumerate(rec['lam']):
                w.writerow([rec['form'], rec['branch'], k, mp.nstr(mp.mpf(x), 60), rec['dps'], rec['N'],
                            'wavemap_hierarchy.py run --form %s --branch %s --K %d --N %d --dps %d' % (rec['form'], rec['branch'], rec['K'], rec['N'], rec['dps'])])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cmd', choices=['order0', 'planted', 'gauge', 'run', 'residual', 'diverge', 'convert', 'csv'])
    ap.add_argument('--in', dest='inp', action='append', default=[])
    ap.add_argument('--delta', default=''); ap.add_argument('--eps', default='')
    ap.add_argument('--form', default='')
    ap.add_argument('--zeros', default=''); ap.add_argument('--branch', default='1')
    ap.add_argument('--K', type=int, default=9); ap.add_argument('--N', type=int, default=100)
    ap.add_argument('--dps', type=int, default=400); ap.add_argument('--out', default='')
    ap.add_argument('--Nlam', type=int, default=130)
    ap.add_argument('--lo', type=float, default=-8); ap.add_argument('--hi', type=float, default=4)
    ap.add_argument('--mutate', default='', help='weight|coef|drop|eps|b1')
    a = ap.parse_args()
    a.mutate = a.mutate.replace('--mutate=', '')
    {'order0': cmd_order0, 'planted': cmd_planted, 'gauge': cmd_gauge, 'run': cmd_run, 'residual': cmd_residual, 'diverge': cmd_diverge,
     'convert': cmd_convert, 'csv': cmd_csv}[a.cmd](a)


if __name__ == '__main__':
    main()
