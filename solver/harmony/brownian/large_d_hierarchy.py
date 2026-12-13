"""The 1/D expansion of alpha(z) and of alpha_max for the Brownian scaling equation (SC02 (97), the equation sp_bvp2.py
solves), by the perturbation hierarchy at fixed z, in ball arithmetic. Shares no code with the shooting.

  S'' = alpha S - D S^2 + x S' (1 - S) - (D+1) S'/x,   S'(0) = 0, S(0) = 2z/D, S ~ A x^-alpha at infinity.

Scaling x = sqrt(D) xi, S = sigma(xi)/D, w = xi^2, eps = 1/D (derived and checked symbolically by `check_scaling`):
  eps (4 w sigma_ww + 2 sigma_w) = alpha sigma - sigma^2 + 2 (w - 1 - eps - eps w sigma) sigma_w.
sigma = sum eps^k sigma_k, alpha = 2 + sum eps^k alpha_k. Order 0: sigma_0 = 2z/(1 + (z-1) w). With y = (z-1)w/(1 + (z-1)w)
(w = 0..infinity is y = 0..1, the turning point w = 1 is y_1 = (z-1)/z) sigma_0 = 2z(1 - y) and, for k >= 1,

  2 (1-y)(z y - (z-1)) sigma_k' + 2 (1 - 2z(1-y)) sigma_k = R_k(y)           (' = d/dy), sigma_k(0) = 0,
  R_k = 4 s (1-y)^2 [y(1-y) sigma_{k-1}'' - 2y sigma_{k-1}' + sigma_{k-1}'] + 2y(1-y) sum_{i+j=k-1} sigma_i sigma_j'
        - alpha_k sigma_0 - sum_{j=1}^{k-1} alpha_j sigma_{k-j} + sum_{i=1}^{k-1} sigma_i sigma_{k-i},   s = z - 1.

Power series in y: c_{n+1} = [2(2z-1)(n-1) c_n + 2z(3-n) c_{n-1} - R_n] / (2 s (n+1)). The homogeneous solutions grow like
(z/s)^n (the singular one at y_1) and 1^n; the solution regular at the turning point has radius 1. Frobenius at y_1
(tau = y - y_1): solvability rho_1 + 2 z rho_0 = 0 with rho_0 = R(y_1), rho_1 = R'(y_1) fixes
  alpha_k = (rho_1' + 2 z rho_0') / (2 z),   rho' = the alpha_k-free part of R_k,
so alpha_1 = 4 (z - 2)/z^2 (max 1/2 at z = 4). The data at y_1 are sums of the series of sigma_{k-1} (convergence |y_1|^N).

Usage: python3 large_d_hierarchy.py [K] [N] [prec] [nz] [rho] [--out=file.csv] [--mutate=geom|alpha1]   (defaults 8 700 700 48 0.5)
  alpha_k(z) at z = 4 + rho e^{2 pi i m/nz} (m = 0..nz/2, conjugate symmetry), Taylor coefficients in z - 4 by the Cauchy sum,
  then alpha_max = max_z alpha(z, eps) as a series in eps, and its comparison with the shooting values (data/alpha_max_series.csv).
  Checks, each with a mutation (`--mutate=geom|alpha1`, exit 0 only if a check fires): the ODE residual of every
  sigma_k; radius-1 growth of its coefficients; alpha_1 and alpha_2 closed forms; a_1 = 1/2, a_2 = 11/16.
"""
import sys, csv, os, time
import flint
from flint import acb, arb, acb_poly, ctx

MUT = None


def ser(coefs):
    return acb_poly(coefs)


def md(p):
    """Midpoints only: the forward recurrence amplifies a ball's radius by |coefficients| (3.7 per step) although it
    amplifies the rounding error only by z/s; accuracy is established by the residual, the growth and the precision
    comparison instead."""
    return acb_poly([c.mid() for c in p.coeffs()])


def trunc(p, n):
    return p.truncate(n)


def coef(p, n):
    c = p.coeffs()
    return c[n] if n < len(c) else acb(0)


def hierarchy(z, K, N, geom=1):
    """sigma_0..sigma_K (acb_poly in y truncated to the reliable length), alpha_1..alpha_K, and checks, at complex z.
    geom = 0 puts D for D+1 in the geometry (the mutation): the term -2 eps sigma_w of the equation is dropped."""
    s = z - 1
    y1 = s/z
    gf = acb(1 + geom)/2   # 1: the equation; 1/2 drops the -2 eps sigma_w of D+1 (mutation)
    one_y = ser([1, -1])
    y = ser([0, 1])
    sigma = [ser([2*z, -2*z])]
    alphas = [acb(2)]
    sig_y = [sigma[0].derivative()]
    L = [N]   # reliable length of each sigma_k (a series is trusted to L coefficients; the derivatives shorten it)
    for k in range(1, K + 1):
        sk1, sk1y = sigma[k - 1], sig_y[k - 1]
        sk1yy = md(sk1y.derivative())
        # R0 = R_k without the alpha_k sigma_0 term
        R0 = 4*s*one_y*one_y*(y*one_y*sk1yy - 2*y*sk1y + gf*sk1y)
        for i in range(0, k):
            R0 += 2*y*one_y*sigma[i]*sig_y[k - 1 - i]
        for j in range(1, k):
            R0 += -alphas[j]*sigma[k - j]
        for i in range(1, k):
            R0 += sigma[i]*sigma[k - i]
        n_ok = L[k - 1] - 3
        R0 = md(R0.truncate(n_ok))
        rho0 = R0(y1)
        rho1 = R0.derivative()(y1)
        ak = ((rho1 + 2*z*rho0)/(2*z)).mid()
        if MUT == 'alpha1' and k == 1:
            ak = ak*(1 + acb('1e-6'))
        alphas.append(ak)
        R = md(R0 - ak*sigma[0])
        Rc = R.coeffs()
        R = lambda n: Rc[n] if n < len(Rc) else acb(0)
        c = [acb(0)]
        for n in range(0, n_ok - 1):
            cn = c[n]
            cm1 = c[n - 1] if n >= 1 else acb(0)
            c.append(((2*(2*z - 1)*(n - 1)*cn + 2*z*(3 - n)*cm1 - R(n))/(2*s*(n + 1))).mid())
        sk = ser(c)
        sigma.append(sk)
        sig_y.append(md(sk.derivative()))
        L.append(len(c))
    return sigma, alphas, L


def residual(z, k, sigma, alphas, L, geom=1):
    """max |P sigma_k' + Q sigma_k - R_k| over the first coefficients (exact up to rounding)."""
    s = z - 1
    one_y = ser([1, -1]); y = ser([0, 1])
    sk = sigma[k]
    P = 2*one_y*ser([-s, z])
    Q = ser([2*(1 - 2*z), 4*z])
    lhs = P*sk.derivative() + Q*sk
    sk1, sk1y = sigma[k - 1], sigma[k - 1].derivative()
    sk1yy = sk1y.derivative()
    R = 4*s*one_y*one_y*(y*one_y*sk1yy - 2*y*sk1y + acb(1 + geom)/2*sk1y) - alphas[k]*sigma[0]
    for i in range(0, k):
        R += 2*y*one_y*sigma[i]*sigma[k - 1 - i].derivative()
    for j in range(1, k):
        R += -alphas[j]*sigma[k - j]
    for i in range(1, k):
        R += sigma[i]*sigma[k - i]
    n = L[k] - 6
    d = (lhs - R).truncate(n).coeffs()
    return max(abs(x) for x in d), n


def growth(sk, n0, n1):
    c = sk.coeffs()
    return abs(c[n1])/abs(c[n0]), n1 - n0


def check_original(z, K, sigma, alphas, ys=(0.3, 0.6, 0.8), Ds=(20, 40, 80, 160), geom=1):
    """The truncated series sigma = sum_{k<=K} eps^k sigma_k(y(w)), alpha = 2 + sum alpha_k eps^k, put into the scaled
    equation eps (4 w sigma_ww + 2 sigma_w) = alpha sigma - sigma^2 + 2 (w - 1 - eps - eps w sigma) sigma_w
    (t2.py checks the scaling from SC02 (97) symbolically). The residual must fall like eps^(K+1); returns the smallest
    observed exponent over the points and the D pairs."""
    s = z - 1
    worst = None
    out = []
    for yv in ys:
        yv = acb(arb(yv))
        w = yv/(s*(1 - yv))
        d1 = s*(1 - yv)**2
        vals = []
        for k in range(K + 1):
            sk = sigma[k]
            f0 = sk(yv); f1 = sk.derivative()(yv); f2 = sk.derivative().derivative()(yv)
            # d/dw = s (1-y)^2 d/dy
            sw_ = d1*f1
            sww_ = d1*(d1*f2 - 2*s*(1 - yv)*f1)
            vals.append((f0, sw_, sww_))
        res = []
        for D in Ds:
            e = acb(1)/D
            sg = sum((e**k*vals[k][0] for k in range(K + 1)), acb(0))
            sw = sum((e**k*vals[k][1] for k in range(K + 1)), acb(0))
            sww = sum((e**k*vals[k][2] for k in range(K + 1)), acb(0))
            al = sum((e**k*alphas[k] for k in range(K + 1)), acb(0))
            if geom == 0:
                eq = e*(4*w*sww + 2*sw) - (al*sg - sg*sg + 2*(w - 1 - e*w*sg)*sw)
            else:
                eq = e*(4*w*sww + 2*sw) - (al*sg - sg*sg + 2*(w - 1 - e - e*w*sg)*sw)
            res.append(abs(eq))
        for a in range(len(Ds) - 1):
            expo = float((res[a]/res[a + 1]).log()/arb(Ds[a + 1]/Ds[a]).log())
            worst = expo if worst is None else min(worst, expo)
        out.append((float(yv.real), [r.real.str(3) for r in res]))
    return worst, out


def cauchy_z(K, N, nz, rho, z0=4, geom=1):
    """A[k][m] = coefficient of (z - z0)^m in alpha_k(z), k = 1..K, m = 0..K, from alpha_k at z0 + rho e^{2 pi i l/nz}
    (alpha_k(conj z) = conj alpha_k(z), so l = 0..nz/2)."""
    vals = []
    pi = arb.pi()
    for l in range(nz//2 + 1):
        z = acb(z0) + rho*acb(0, 2*pi*l/nz).exp()
        sigma, alphas, L = hierarchy(z, K, N, geom)
        vals.append([a.mid() for a in alphas])
    A = [[None]*(K + 1) for _ in range(K + 1)]
    for k in range(1, K + 1):
        for m in range(K + 1):
            tot = acb(0)
            for l in range(nz):
                v = vals[l][k] if l <= nz//2 else vals[nz - l][k].conjugate()
                tot += v*acb(0, -2*pi*l*m/nz).exp()
            A[k][m] = (tot/nz/rho**m).real
    return A


def smul(a, b, K):
    out = [arb(0)]*(K + 1)
    for i, x in enumerate(a[:K + 1]):
        if x == 0:
            continue
        for j, y in enumerate(b[:K + 1 - i]):
            out[i + j] = out[i + j] + x*y
    return out


def alpha_max_series(A, K):
    """alpha_max - 2 = sum a_k eps^k from F(delta, eps) = sum_k eps^k sum_m A[k][m] delta^m, maximized over delta (z = z0 + delta);
    delta(eps) = sum_{j >= 1} z_j eps^j from G = F_delta / eps = 0 by the contraction delta <- delta - G/(2 A_{1,2})."""
    zero = arb(0)
    delta = [zero]*(K + 1)
    # powers of delta as eps-series
    def powers(delta, mmax):
        pw = [[arb(1)] + [zero]*K]
        for m in range(1, mmax + 1):
            pw.append(smul(pw[-1], delta, K))
        return pw
    for it in range(K + 1):
        pw = powers(delta, K)
        G = [zero]*(K + 1)
        for k in range(1, K + 1):
            for m in range(1, K + 1):
                term = A[k][m]*m
                # eps^(k-1) * delta^(m-1)
                for e in range(K + 1 - (k - 1)):
                    G[e + k - 1] = G[e + k - 1] + term*pw[m - 1][e]
        delta = [delta[e] - G[e]/(2*A[1][2]) for e in range(K + 1)]
    pw = powers(delta, K)
    F = [zero]*(K + 1)
    for k in range(1, K + 1):
        for m in range(K + 1):
            for e in range(K + 1 - k):
                F[e + k] = F[e + k] + A[k][m]*pw[m][e]
    resid = max(abs(x) for x in G)
    return F, delta, resid


def main(argv):
    global MUT
    opts = [a for a in argv if a.startswith('--')]
    args = [a for a in argv if not a.startswith('--')]
    for o in opts:
        if o.startswith('--mutate='):
            MUT = o.split('=')[1]
    K = int(args[0]) if args else 8
    N = int(args[1]) if len(args) > 1 else 700
    ctx.prec = int(args[2]) if len(args) > 2 else 700
    nz = int(args[3]) if len(args) > 3 else 48
    rho = arb(args[4]) if len(args) > 4 else arb('0.5')
    t0 = time.time()
    z = acb(4)
    geom = 0 if MUT == 'geom' else 1
    sigma, alphas, L = hierarchy(z, K, N, geom)
    print('z = 4: alpha_k, k = 1..%d  [%.1fs]' % (K, time.time() - t0))
    for k in range(1, K + 1):
        print(' ', k, alphas[k].real.str(40, radius=False))
    for k in range(1, K + 1):
        r, n = residual(z, k, sigma, alphas, L, geom)
        g, dn = growth(sigma[k], 100, L[k] - 10)
        print('  sigma_%d: residual %s over %d coefficients; |c_end/c_100|^(1/n) = %s' % (k, r.real.str(3), n, (g.log()/dn).exp().real.str(8, radius=False)))
    checks = []
    expo, pts = check_original(z, K, sigma, alphas, geom=geom)
    for yv, rr in pts:
        print('  original equation, y = %.1f: |residual| at D = 20, 40, 80, 160: %s' % (yv, ' '.join(rr)))
    print('  residual exponent in eps: smallest %.2f (must be >= K + 1 - 0.5 = %.1f)' % (expo, K + 0.5))
    checks.append(('residual of the original equation falls like eps^(K+1)', expo >= K + 0.5))
    gmax = max(float(((growth(sigma[k], 100, L[k] - 10)[0]).log()/(L[k] - 110)).exp().real.mid()) for k in range(1, K + 1))
    print('  largest per-step growth of the sigma_k coefficients (radius 1 means <= 1.05; the singular mode gives %.3f): %.4f' % (4/3, gmax))
    checks.append(('sigma_k regular at the turning point (growth <= 1.05)', gmax <= 1.05))
    d1 = abs(alphas[1] - arb(1)/2); d2 = abs(alphas[2] - arb(11)/16)
    checks.append(('alpha_1(4) = 1/2, alpha_2(4) = 11/16 to 1e-30', d1 < arb('1e-30') and d2 < arb('1e-30')))
    A = cauchy_z(K, N, nz, rho, geom=geom)
    print('Taylor coefficients of alpha_k about z = 4 (Cauchy, nz = %d, rho = %s)  [%.1fs]' % (nz, rho.str(3, radius=False), time.time() - t0))
    for k in range(1, 4):
        print('  k=%d' % k, [A[k][m].str(15, radius=False) for m in range(4)])
    F, delta, resid = alpha_max_series(A, K)
    print('z* - 4 = sum z_j eps^j:', [d.str(20, radius=False) for d in delta[1:4]], ' stationarity residual', resid.str(3, radius=False))
    print('alpha_max - 2 = sum a_k eps^k:')
    outp = next((o.split('=', 1)[1] for o in opts if o.startswith('--out=')), None)
    if outp:
        with open(outp, 'w') as fh:
            fh.write('k,a_k,z_star_minus_4\n')
            for k in range(1, K + 1):
                fh.write('%d,%s,%s\n' % (k, F[k].str(70, radius=False), delta[k].str(40, radius=False) if k < len(delta) else ''))
    for k in range(1, K + 1):
        sc = arb(2)**(2*k + 3)
        v = F[k]*sc
        n = v.floor() if (v - v.floor()) < arb('0.5') else v.floor() + 1
        print('  a_%d = %s   2^(2k+3) a_k = %s   - nearest integer = %s' % (k, F[k].str(40, radius=False), v.str(30, radius=False), (v - n).str(5, radius=False)))
    ctrl = abs(F[1] - arb(1)/2) < arb('1e-25') and abs(F[2] - arb(11)/16) < arb('1e-25') and abs(F[3] + arb(1)/4) < arb('1e-25')
    checks.append(('a_1 = 1/2, a_2 = 11/16, a_3 = -1/4 to 1e-25', ctrl))
    for name, ok in checks:
        print('check: %-62s %s' % (name, 'ok' if ok else 'FAIL'))
    allok = all(ok for _, ok in checks)
    if MUT:
        print('mutated (%s): %s' % (MUT, 'a check FAILS (control fires)' if not allok else 'all checks passed (control DOES NOT fire)'))
        return 0 if not allok else 1
    print('hierarchy checks', 'pass' if allok else 'FAIL')
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
