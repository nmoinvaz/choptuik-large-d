"""The 2:1 resonance of the sonic expansion of the self-similar perfect fluid p = k rho (equations: fluid_css.py, series: fluid_css_core.py),
and the coefficient of the logarithm.

Set-up.  d = l - l_s, system Dt(u) u' = F(u), u = (w, V, z, q), u(0) = u_s, Dt(u_s) = 0, J = dF/du and gD = grad Dt at u_s (both from the
first-order jet), u_1 an eigenvector of J, J u_1 = lam u_1, with gD . u_1 = lam (the slope of an analytic solution).  Write u = u_s + u_1 d
+ u_2 d^2 + ..., Dt = lam d + d2 d^2 + ... with d2 = gD . u_2 + (1/2) H_D(u_1, u_1), F = J(u_1 d + u_2 d^2) + (1/2) H_F(u_1, u_1) d^2 + ...
Order d^2 of Dt u' = F:
    (2 lam - J + u_1 gD^T) u_2 = r_2,    r_2 = (1/2) H_F(u_1, u_1) - (1/2) H_D(u_1, u_1) u_1          (1)
(H_F(u_1,u_1)/2 and H_D(u_1,u_1)/2 are the order-2 coefficients of F and Dt along u_s + e u_1.)  At order m the matrix is m lam - J + u_1 gD^T.
Its eigenvalues are m lam (eigenvector u_1) and m lam - mu_j for the other eigenvalues mu_j of J (the matrix is block triangular in the basis
u_1, v_j: (m lam - J + u_1 gD^T) v_j = (m lam - mu_j) v_j + (gD . v_j) u_1).  So it is singular for m = 2 when mu_j = 2 lam: on the slope of lam1
(the eigenvalue of smaller magnitude of the two real negative slope eigenvalues lam0 < lam1 < 0) when lam0 = 2 lam1, ratio lam0 / lam1 = 2.
Left eigenvector: let l0 be the left eigenvector of J for mu = lam0, normalized l0 . v_0 = 1.  l0 . u_1 = 0 (distinct eigenvalues), so
    l0^T (2 lam - J + u_1 gD^T) = (2 lam - lam0) l0^T                                                                              (2)
exactly, and (1) contracted with l0 gives, for any ratio, (2 lam1 - lam0) (l0 . u_2) = N, N = l0 . r_2.  (3)
At ratio 2 the left side is zero, so (1) has a solution only if N = 0.  If N != 0 the expansion needs a logarithm:
    u = u_s + u_1 d + (u_2p + b ln|d| w) d^2 + ...,   w = v_0 - (gD . v_0)/(2 lam) u_1  (the null vector: (2 lam - J + u_1 gD^T) w = 0),
substituted: the terms d^2 ln|d| cancel (null vector), the terms d^2 give  (2 lam - J + u_1 gD^T) u_2p + lam b w = r_2  (the derivative of
d^2 ln|d| is 2 d ln|d| + d, which leaves lam b w from Dt u'); contract with l0 (l0 . w = 1, l0 . M = 0):  lam b = N, so
    b = N / lam1,    the coefficient of d^2 ln|d| is the vector b w.                                                               (4)
N is smooth in (k, z_s) across the resonance, so b is the number to follow along the branch.  A smooth expansion exists at ratio 2 only for N = 0,
and then the l0 component of u_2 is a free parameter.

usage (from solver/matter, venv):
  python3 fluid_css_b_resonance.py planted [--nolog] [--mutate=noalpha|noHalf|rightev|wrongsign]    planted truth (exit 0 when the known log vector is recovered)
  python3 fluid_css_b_resonance.py subst K [--bits=256] [--mutate=b1pct|bneg|b0]               substitution into the real system at ratio = 2 (z_s found at K)
  python3 fluid_css_b_resonance.py track OUT.csv RECORDS.jsonl ... [--bits=512] [--check]     ratio, 2 lam1 - lam0, N, b w, l0 . u_2 along records
"""
import os
import sys
import json
import csv
import math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from flint import arb, arb_series, ctx
import fluid_css_core as fc
fc.use_precision()

DPS = 60


def to_mp(a):
    return mp.mpf(a.mid().str(DPS, radius=False))


def jets(model, us, u1=None):
    """J, gD (first-order jets in each coordinate direction) and, if u1 is given, the order-2 coefficients (f2, d2h) of F and Dt along us + e u1.
    model(list of arb_series) -> (Dt_series, [F_i series])."""
    n = len(us)
    J = [[None] * n for _ in range(n)]
    gD = [None] * n
    for j in range(n):
        u = [arb_series([us[i], 1 if i == j else 0], prec=2) for i in range(n)]
        Dt, F = model(u)
        for i in range(n):
            J[i][j] = fc.cf(F[i], 1)
        gD[j] = fc.cf(Dt, 1)
    f2 = d2h = None
    if u1 is not None:
        u = [arb_series([us[i], u1[i]], prec=3) for i in range(n)]
        Dt, F = model(u)
        f2 = [fc.cf(F[i], 2) for i in range(n)]
        d2h = fc.cf(Dt, 2)
    return J, gD, f2, d2h


def log_coefficient(model, us, which=None, lam_value=None, partner=None, mutate=None):
    """Slope u_1 (root number `which` among the real nonzero eigenvalues with gD . e != 0, ascending; or the eigenvalue nearest to lam_value),
    the partner eigenvalue (the other slope eigenvalue if `partner` is 'other', else the eigenvalue nearest to 2 lam), and N, b, b w of (4).
    Returns a dict of mpmath values."""
    with mp.workdps(DPS):
        n = len(us)
        J, gD, _, _ = jets(model, us)
        Jm = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                Jm[i, j] = to_mp(J[i][j])
        gDm = [to_mp(g) for g in gD]
        E, EL, ER = mp.eig(Jm, left=True, right=True)
        cand = []
        for i in range(n):
            if abs(mp.im(E[i])) > mp.mpf(10) ** -30 or abs(E[i]) < mp.mpf(10) ** -25:
                continue
            e = [mp.re(ER[j, i]) for j in range(n)]
            gd = sum(gDm[j] * e[j] for j in range(n))
            if abs(gd) < mp.mpf(10) ** -25 * max(abs(t) for t in e):
                continue
            cand.append((mp.re(E[i]), i, e, gd))
        cand.sort(key=lambda t: t[0])
        if lam_value is not None:
            sel = min(cand, key=lambda t: abs(t[0] - lam_value))
        else:
            sel = cand[which]
        lam, isel, e, gd = sel
        u1 = [lam * t / gd for t in e]
        u1_arb = [arb(mp.nstr(t, DPS)) for t in u1]
        _, _, f2a, d2ha = jets(model, us, u1_arb)
        f2 = [to_mp(t) for t in f2a]
        d2h = to_mp(d2ha)
        if partner == 'other':
            other = [c for c in cand if c[1] != isel]
            mu_i = min(other, key=lambda t: abs(t[0] - 2 * lam))[1]
        else:
            mu_i = min([i for i in range(n) if i != isel], key=lambda i: abs(E[i] - 2 * lam))
        mu = mp.re(E[mu_i])
        v0 = [mp.re(ER[j, mu_i]) for j in range(n)]
        gdv = sum(gDm[j] * v0[j] for j in range(n))
        if abs(gdv) > mp.mpf(10) ** -20 * max(abs(t) for t in v0):
            v0 = [t * mu / gdv for t in v0]        # the slope vector of the partner root (gD . v_0 = mu): the sign and the size of N are then fixed
        else:
            big = max(range(n), key=lambda j: abs(v0[j]))
            v0 = [t * (1 if v0[big] > 0 else -1) for t in v0]
        l0 = [mp.re(EL[mu_i, j]) for j in range(n)]
        s = sum(l0[j] * v0[j] for j in range(n))
        l0 = [t / s for t in l0]
        if mutate == 'rightev':
            l0 = list(v0)               # a right eigenvector where the left one belongs
            s = sum(l0[j] * v0[j] for j in range(n))
            l0 = [t / s for t in l0]
        halve = mp.mpf(2) if mutate == 'noHalf' else mp.mpf(1)
        r2 = [halve * f2[i] - d2h * u1[i] for i in range(n)]
        N = sum(l0[j] * r2[j] for j in range(n))
        b = N / lam
        if mutate == 'wrongsign':
            b = -b
        gdv0 = sum(gDm[j] * v0[j] for j in range(n))
        alpha = mp.mpf(0) if mutate == 'noalpha' else -gdv0 / (2 * lam)
        w = [v0[j] + alpha * u1[j] for j in range(n)]
        bw = [b * t for t in w]
        # order-2 matrix and the null vector check
        M2 = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                M2[i, j] = (2 * lam if i == j else 0) - Jm[i, j] + u1[i] * gDm[j]
        Mw = [sum(M2[i, j] * w[j] for j in range(n)) for i in range(n)]
        return dict(lam=lam, mu=mu, eps=2 * lam - mu, ratio=mu / lam, u1=u1, v0=v0, l0=l0, r2=r2, N=N, b=b, w=w, bw=bw, M2=M2, Mw=Mw, J=Jm, gD=gDm,
                    f2=f2, d2h=d2h, n=n)


# ---------------------------------------------------------------------------------------------- planted model
class Planted:
    """3 variables.  Normal form (xi): Dn = xi1, f = (lam xi1, 2 lam xi2 + a xi1^2 + e xi1 xi3, mu xi3 + c xi1); exact solution on the slope root
    xi1 = lam d, xi3 = beta d, xi2 = d^2 (kappa + (a lam + e beta) ln|d|), beta = c lam / (lam - mu).  Conjugated by u = u_s + L S(xi), S the
    two triangular shears, S_a = (xi1, xi2 + s1 xi1^2, xi3 + s2 xi1 xi2 + s3 xi2^2) then S_b = (y1 + t1 y2^2 + t2 y2 y3, y2 + t3 y3^2, y3), so that
    Dt(u) = xi1(u) (quadratic in u) and F(u) = L DS_b DS_a f are polynomials and J, gD, H_F, H_D are all generic.  The log vector in u is L[:, 1] (a lam + e beta) (exact)."""

    def __init__(self, nolog=False):
        a_ = lambda s: arb(s)
        self.lam = a_('-0.3')
        self.mu = a_('-0.7')
        self.a = a_('0') if nolog else a_('0.8')
        self.e = a_('0') if nolog else a_('-1.3')
        self.c = a_('0.45')
        self.s1, self.s2, self.s3 = a_('0.6'), a_('-0.35'), a_('0.25')
        self.t1, self.t2, self.t3 = a_('0.7'), a_('-0.45'), a_('0.55')
        self.us = [a_('0.21'), a_('-0.13'), a_('0.34')]
        L = [['1.1', '0.3', '-0.2'], ['0.4', '0.9', '0.5'], ['-0.3', '0.2', '1.2']]
        self.L = [[a_(t) for t in r] for r in L]
        # inverse of L by mpmath at 60 digits, back to arb
        Lm = mp.matrix([[mp.mpf(t) for t in r] for r in L])
        Li = Lm ** -1
        self.Li = [[arb(mp.nstr(Li[i, j], DPS)) for j in range(3)] for i in range(3)]
        self.beta = self.c * self.lam / (self.lam - self.mu)
        self.blog = self.a * self.lam + self.e * self.beta

    def xi_of_u(self, u):
        x = [sum((self.Li[i][j] * (u[j] - self.us[j]) for j in range(3)), 0 * u[0]) for i in range(3)]
        y3 = x[2]
        y2 = x[1] - self.t3 * y3 * y3
        y1 = x[0] - self.t1 * y2 * y2 - self.t2 * y2 * y3
        xi1 = y1
        xi2 = y2 - self.s1 * xi1 * xi1
        xi3 = y3 - self.s2 * xi1 * xi2 - self.s3 * xi2 * xi2
        return (xi1, xi2, xi3), (y1, y2, y3)

    def model(self, u):
        (xi1, xi2, xi3), (y1, y2, y3) = self.xi_of_u(u)
        z0 = 0 * xi1
        one = 1 + z0
        f = [self.lam * xi1, 2 * self.lam * xi2 + self.a * xi1 * xi1 + self.e * xi1 * xi3, self.mu * xi3 + self.c * xi1]
        DSa = [[one, z0, z0], [2 * self.s1 * xi1, one, z0], [self.s2 * xi2, self.s2 * xi1 + 2 * self.s3 * xi2, one]]
        DSb = [[one, 2 * self.t1 * y2 + self.t2 * y3, self.t2 * y2], [z0, one, 2 * self.t3 * y3], [z0, z0, one]]
        g = [sum((DSa[i][j] * f[j] for j in range(3)), z0) for i in range(3)]
        h = [sum((DSb[i][j] * g[j] for j in range(3)), z0) for i in range(3)]
        F = [sum((self.L[i][j] * h[j] for j in range(3)), z0) for i in range(3)]
        return xi1, F

    def known_log_vector(self):
        return [self.L[i][1] * self.blog for i in range(3)]


class Generic:
    """A generic 3-variable system with a resonant node, no exact solution: Dt = g . du + (1/2) du^T Hd du, F = J du + (1/2) Q(du, du) + C(du)^3-terms,
    du = u - u_s, J = V diag(lam, 2 lam, mu) V^-1, g . u_1 = lam (u_1 = V e_1), all other coefficients fixed numbers (generic: g . v_0 != 0, N != 0)."""

    def __init__(self):
        a_ = lambda s: arb(s)
        self.lam, self.mu = a_('-0.3'), a_('-0.7')
        Vl = [['1', '0.4', '-0.3'], ['0.2', '1', '0.5'], ['-0.5', '0.3', '1']]
        Vm = mp.matrix([[mp.mpf(t) for t in r] for r in Vl])
        D = mp.diag([mp.mpf('-0.3'), mp.mpf('-0.6'), mp.mpf('-0.7')])
        Jm = Vm * D * Vm ** -1
        self.J = [[arb(mp.nstr(Jm[i, j], DPS)) for j in range(3)] for i in range(3)]
        g0 = mp.matrix([mp.mpf('0.9'), mp.mpf('-0.4'), mp.mpf('0.7')])
        u1 = Vm[:, 0]
        g = g0 * (mp.mpf('-0.3') / sum(g0[i] * u1[i] for i in range(3)))
        self.g = [arb(mp.nstr(g[i], DPS)) for i in range(3)]
        self.us = [a_('0.2'), a_('-0.1'), a_('0.3')]
        self.hd = [[a_(t) for t in r] for r in (['0.5', '-0.2', '0.3'], ['-0.2', '0.7', '0.1'], ['0.3', '0.1', '-0.4'])]
        self.q = [[[a_(t) for t in rr] for rr in r] for r in (
            (['0.6', '0.2', '-0.3'], ['0.2', '-0.5', '0.4'], ['-0.3', '0.4', '0.8']),
            (['-0.4', '0.5', '0.1'], ['0.5', '0.3', '-0.6'], ['0.1', '-0.6', '0.2']),
            (['0.3', '-0.1', '0.7'], ['-0.1', '-0.2', '0.5'], ['0.7', '0.5', '0.9']))]
        self.cu = a_('0.35')

    def model(self, u):
        du = [u[i] - self.us[i] for i in range(3)]
        z0 = 0 * du[0]
        Dt = sum((self.g[i] * du[i] for i in range(3)), z0) + sum((self.hd[i][j] * du[i] * du[j] for i in range(3) for j in range(3)), z0) / 2
        F = []
        for i in range(3):
            lin = sum((self.J[i][j] * du[j] for j in range(3)), z0)
            quad = sum((self.q[i][j][k] * du[j] * du[k] for j in range(3) for k in range(3)), z0) / 2
            F.append(lin + quad + self.cu * du[i] * du[(i + 1) % 3] * du[(i + 2) % 3])
        return Dt, F


def cmd_planted(argv):
    ctx.prec = 256
    nolog = '--nolog' in argv
    mut = None
    for a in argv:
        if a.startswith('--mutate='):
            mut = a.split('=', 1)[1]
    P = Planted(nolog)
    r = log_coefficient(P.model, P.us, which=0, partner=None, mutate=mut)
    # the slope root: the eigenvalue lam (the only one with gD . e != 0 here) -> check it is the planted lam
    ok = True
    with mp.workdps(DPS):
        print('slope lam = %s (planted %s)' % (mp.nstr(r['lam'], 25), P.lam.str(25, radius=False)))
        print('partner mu = %s, 2 lam - mu = %s (0 up to rounding: the model is built at the resonance)' % (mp.nstr(r['mu'], 25), mp.nstr(r['eps'], 5)))
        ok &= abs(r['lam'] - to_mp(P.lam)) < mp.mpf(10) ** -40 and abs(r['eps']) < mp.mpf(10) ** -40
        print('null vector residual |M2 w| = %s (must be 0)' % mp.nstr(max(abs(t) for t in r['Mw']), 5))
        ok &= max(abs(t) for t in r['Mw']) < mp.mpf(10) ** -40
        print('N = %s, b = N / lam = %s' % (mp.nstr(r['N'], 25), mp.nstr(r['b'], 25)))
        known = [to_mp(t) for t in P.known_log_vector()]
        err = max(abs(r['bw'][i] - known[i]) for i in range(3))
        scale = max(abs(t) for t in known) if not nolog else mp.mpf(1)
        rel = err / scale
        for i in range(3):
            print('  log vector component %d: code %s   known %s' % (i, mp.nstr(r['bw'][i], 25), mp.nstr(known[i], 25)))
        print('max error %s (relative to the largest known component, or absolute when the known vector is 0): tolerance 1e-20' % mp.nstr(rel, 5))
        ok &= rel < mp.mpf(10) ** -20
        if nolog:
            ok &= abs(r['N']) < mp.mpf(10) ** -25
            print('no-log case: |N| = %s (tolerance 1e-25)' % mp.nstr(abs(r['N']), 5))
    # second planted model: generic (g . v_0 != 0, N != 0, no exact solution), checked by substitution of the ansatz
    if not nolog:
        G = Generic()
        r2 = log_coefficient(G.model, G.us, lam_value=to_mp(G.lam), partner=None, mutate=mut)
        with mp.workdps(DPS):
            print('generic model: lam = %s, partner = %s, N = %s, g . v_0 = %s' % (mp.nstr(r2['lam'], 12), mp.nstr(r2['mu'], 12), mp.nstr(r2['N'], 12), mp.nstr(sum(r2['gD'][j] * r2['v0'][j] for j in range(3)), 8)))
        e_mean = exponents(G.model, G.us, r2, None, 256, 'generic')
        gok = 2.7 < e_mean < 3.2
        print('generic model: mean exponent %.3f (pass 2.7 to 3.2: residual ~ d^3 ln^2 d)' % e_mean)
        ok &= gok
        e_b = exponents(G.model, G.us, r2, 'b1pct', 256, 'generic b+1%')
        print('generic model with b changed by 1%%: mean exponent %.3f (must be below 2.3: the substitution can fail)' % e_b)
        ok &= e_b < 2.3
    print('RESULT planted%s%s: %s' % (' nolog' if nolog else '', (' mutate=' + mut) if mut else '', 'PASS' if ok else 'FAIL'))
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------- the real system
def real_model(p):
    def model(u):
        Dt, Nw, NVs, Lz, Lq1 = fc.forms(u, p)
        one = arb_series([1], prec=u[0].prec)
        Lq = Lq1 / (one - u[1] * u[1])
        return Dt, [Nw, NVs / (2 * (1 + p.k)), Dt * Lz, Dt * Lq]
    return model


def real_resonance(k, zs, which=1, mutate=None):
    p = fc.Par(arb(k) if not isinstance(k, arb) else k)
    us = fc.sonic_point(zs, p)
    r = log_coefficient(real_model(p), list(us), which=which, partner='other', mutate=mutate)
    return p, us, r


def find_resonant_zs(k, zlo, zhi, tol=mp.mpf(10) ** -45):
    """z_s in [zlo, zhi] with 2 lam1 - lam0 = 0 at k (bracketed root search on eps(z_s))."""
    ctx.prec = 512

    def eps(z):
        p, us, r = real_resonance(k, arb(mp.nstr(z, DPS)), 1)
        return r['eps']
    with mp.workdps(DPS):
        fa, fb = eps(mp.mpf(zlo)), eps(mp.mpf(zhi))
        if fa * fb > 0:
            raise ValueError('no sign change of 2 lam1 - lam0 on [%s, %s]: %s %s' % (zlo, zhi, mp.nstr(fa, 5), mp.nstr(fb, 5)))
        return mp.findroot(eps, (mp.mpf(zlo), mp.mpf(zhi)), solver='illinois', tol=tol, maxsteps=120, verify=False)


def residual_model(model, us, r, delta, mut=None, bits=256):
    """Largest |Dt u' - F| at u(delta) of the ansatz u_s + u_1 d + (u_2p + b ln|d| w) d^2 (point values), and the least-squares misfit of the
    order-2 system for u_2p (M2 u_2p = r_2 - lam b w, l0 . u_2p = 0; consistent when b is the log coefficient)."""
    n = r['n']
    lam = r['lam']
    with mp.workdps(DPS):
        b = r['b']
        if mut == 'b1pct':
            b = b * mp.mpf('1.01')
        elif mut == 'bneg':
            b = -b
        elif mut == 'b0':
            b = mp.mpf(0)
        w = r['w']
        rhs = [r['r2'][i] - lam * b * w[i] for i in range(n)] + [mp.mpf(0)]
        A = mp.matrix(n + 1, n)
        for i in range(n):
            for j in range(n):
                A[i, j] = r['M2'][i, j]
        for j in range(n):
            A[n, j] = r['l0'][j]
        x, misfit = mp.qr_solve(A, mp.matrix(rhs))
        u2p = [x[i] for i in range(n)]
        dl = mp.mpf(delta)
        lg = mp.log(abs(dl))
        uav = [to_mp(us[i]) + r['u1'][i] * dl + (u2p[i] + b * lg * w[i]) * dl ** 2 for i in range(n)]
        up = [r['u1'][i] + 2 * (u2p[i] + b * lg * w[i]) * dl + b * w[i] * dl for i in range(n)]
    ctx.prec = bits
    ser = [arb_series([arb(mp.nstr(t, DPS)).mid()], prec=1) for t in uav]
    Dt, F = model(ser)
    D = fc.cf(Dt, 0)
    res_ = [D * arb(mp.nstr(up[i], DPS)).mid() - fc.cf(F[i], 0) for i in range(n)]
    return max(abs(float(t.mid())) for t in res_), float(misfit)


def exponents(model, us, r, mut, bits, label):
    ds = [mp.mpf(10) ** (-e) for e in (6, 7, 8, 9)]
    Rs = []
    for d in ds:
        Rm, mis = residual_model(model, us, r, d, mut, bits)
        Rs.append(Rm)
        print('  %s d = %s: max |residual| = %.4e (least-squares misfit of the order-2 system %.2e)' % (label, mp.nstr(d, 3), Rm, mis))
    exps = [math.log10(Rs[i] / Rs[i + 1]) for i in range(len(Rs) - 1)]
    print('  %s local exponents log10(R(d) / R(d/10)): %s' % (label, ['%.3f' % e for e in exps]))
    return sum(exps) / len(exps)


def cmd_subst(argv):
    bits = 256
    mut = None
    rest = []
    for a in argv:
        if a.startswith('--bits='):
            bits = int(a.split('=')[1])
        elif a.startswith('--mutate='):
            mut = a.split('=', 1)[1]
        else:
            rest.append(a)
    k = rest[0]
    zlo, zhi = (float(rest[1]), float(rest[2])) if len(rest) > 2 else (0.30, 0.40)
    ctx.prec = 512
    zs = find_resonant_zs(arb(k), zlo, zhi)
    ctx.prec = 512
    p, us, r = real_resonance(arb(k), arb(mp.nstr(zs, DPS)), 1)
    with mp.workdps(DPS):
        print('k = %s, z_s = %s (z_s / sqrt k = %s): lam1 = %s, lam0 = %s, ratio = %s' % (k, mp.nstr(zs, 30), mp.nstr(zs / mp.sqrt(mp.mpf(k)), 12), mp.nstr(r['lam'], 15), mp.nstr(r['mu'], 15), mp.nstr(r['ratio'], 30)))
        print('N = %s, b = %s, b w = %s, |M2 w| = %s' % (mp.nstr(r['N'], 12), mp.nstr(r['b'], 12), [mp.nstr(t, 8) for t in r['bw']], mp.nstr(max(abs(t) for t in r['Mw']), 4)))
        ok = abs(r['ratio'] - 2) < mp.mpf(10) ** -30
        # the consistency of the order-2 system with the l0 row dropped is the least-squares residual below
    e_mean = exponents(real_model(p), list(us), r, mut, bits, 'real')
    if mut is None:
        good = 2.7 < e_mean < 3.2
        print('RESULT subst: mean exponent %.3f (pass 2.7 to 3.2: residual ~ d^3 ln^2 d) %s' % (e_mean, 'PASS' if good and ok else 'FAIL'))
        return 0 if (good and ok) else 1
    good = e_mean < 2.3
    print('RESULT subst mutate=%s: mean exponent %.3f (a wrong log coefficient leaves d^2: exponent below 2.3 expected) %s' % (mut, e_mean, 'PASS' if good else 'FAIL'))
    return 1 if good else 0


# ---------------------------------------------------------------------------------------------- tracking along records
def cmd_track(argv):
    bits = 512
    check = False
    rest = []
    for a in argv:
        if a.startswith('--bits='):
            bits = int(a.split('=')[1])
        elif a == '--check':
            check = True
        else:
            rest.append(a)
    ctx.prec = bits
    out = rest[0]
    rows = []
    swy = os.environ.get('ECSWITCHY')
    maxdiff = 0.0
    for f in rest[1:]:
        for line in open(f):
            if not line.strip():
                continue
            d = json.loads(line)
            k = arb(d['k'])
            y = arb(d['y'])
            p = fc.Par(k)
            zs = (y * p.sk).mid()
            which = 1 if (swy and float(y.mid()) > float(swy)) else 0
            if os.environ.get('ECROOT'):
                which = int(os.environ['ECROOT'])
            p, us, r = real_resonance(k, zs, which)
            row = dict(k=float(k.mid()), y=float(y.mid()), R0=d.get('R0', ''), which=which, lam1=float(r['lam']), lam0=float(r['mu']), ratio=float(r['ratio']),
                       eps=float(r['eps']), N=float(r['N']), b=float(r['b']), bw_w=float(r['bw'][0]), bw_V=float(r['bw'][1]), bw_z=float(r['bw'][2]), bw_q=float(r['bw'][3]),
                       l0u2=None)
            if which == 1 or check:
                cs, us_, lam = fc.sonic_series(zs, 4, p, which)
                u2 = [to_mp(cs[i][2]) for i in range(4)]
                with mp.workdps(DPS):
                    l0u2 = sum(r['l0'][j] * u2[j] for j in range(4))
                    row['l0u2'] = float(l0u2)
                    if check:
                        lhs = r['eps'] * l0u2
                        dif = abs(lhs - r['N']) / max(abs(r['N']), mp.mpf(10) ** -300)
                        row['rel_diff_N'] = float(dif)
                        maxdiff = max(maxdiff, float(dif))
            rows.append(row)
            print('k=%.8f y=%.8f which=%d ratio=%.7f eps=%.3e N=%.4e b=%.4e l0.u2=%s' % (row['k'], row['y'], which, row['ratio'], row['eps'], row['N'], row['b'], row['l0u2']), flush=True)
    keys = list(rows[0].keys())
    with open(out, 'w', newline='') as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)
    if check:
        ok = maxdiff < 1e-12
        print('RESULT track check: max relative |(2 lam1 - lam0) l0.u_2 - N| / |N| = %.3e (tolerance 1e-12) %s' % (maxdiff, 'PASS' if ok else 'FAIL'))
        return 0 if ok else 1
    return 0


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    cmd = sys.argv[1]
    if cmd == 'planted':
        sys.exit(cmd_planted(sys.argv[2:]))
    if cmd == 'subst':
        sys.exit(cmd_subst(sys.argv[2:]))
    if cmd == 'track':
        sys.exit(cmd_track(sys.argv[2:]))
    print(__doc__)
    sys.exit(2)
