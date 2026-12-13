"""Determinant Delta(lam), entire in lam, for the modes of a Keller-Segel self-similar profile (alpha = 2 of SC02 (97)),
and the planted checks and zero counts built on it.

Linearization (notes/HARMONY.md, "Keller-Segel profiles"), perturbation e^{lam tau} psi(x) of the profile S0:

    psi'' + g/x psi' + (S0 - 1) x psi' + (V - 2 lam) psi = 0 ,   g = D + 1 ,  V = 2 D S0 + x S0' - 2 .

psi_out: the solution regular at x = 0, psi_out = sum e_j x^(2j), e_0 = 1 (series to x1, then Taylor steps to the match
point xm). psi_in: the recessive solution at infinity (~ x^(-s), s = 2 + 2 lam; the other solution grows like e^(x^2/2)),
obtained by integrating inward from X from the start data psi(X) = X^(-s), psi'(X) = -s X^(-s-1) (the leading term of the
series x^(-s) (1 + c1/x^2 + ...)). Inward the e^(x^2/2) part of the data decays like e^(-(X^2 - xm^2)/2) (xm/X)^(4 lam), so
the integration returns the recessive solution times a factor n(lam); n is analytic and has no zero while the data's
psi'/psi, -s/X, differs from the e^(x^2/2) solution's, about X + (2 lam - D - A)/X (WKB form, argued, not proved): they
coincide only at s = 0. Evidence: X = 13 and 16 give the same zeros to 1e-13, and no zero beyond the real ones appears in any
rectangle. A start with the next term c1/X^2 was tried first and gave a spurious zero where 1 + c1/X^2 = 0 (lam = 9-10 at
X = 13), so it was dropped.

    Delta(lam) = w(xm) (psi_out psi_in' - psi_out' psi_in)(xm) ,   w(x) = x^g exp(int_0^x (S0 - 1) t dt) .

Normalization: psi_out(0) = 1; psi_in(X) = X^(-s) with psi_in'(X) = -s X^(-s-1); the Wronskian is multiplied by w(xm), so
that Delta does not depend on xm ((w W)' = 0 for the equation; checked: 1e-14 between xm = 1, 2, 3). Delta is entire in lam:
psi_out and psi_in solve a linear ODE with coefficients polynomial in lam and start data entire in lam (the series
divisors 2 (m+1)(2m+1+g) and (k+2)(k+1) x_j do not involve lam; X^(-s) = exp(-s ln X)), so they are entire, and so are
their Wronskian and w(xm) > 0; nothing is divided by a value of psi at a point, so there is no pole. Its zeros are the
eigenvalues (psi regular at 0 and recessive at infinity). It changes with X by the factor n(lam) only (zeros do not).
Delta is returned as M exp(L): M complex double (the Wronskian of rescaled solutions), L = (power-of-2 rescalings) ln 2
+ ln w(xm) - s ln X, so that Delta(lam) can be formed for |lam| in the thousands without overflow.

Integration: S0 from sp_bvp2's Taylor steps (arb at --prec bits; (z, A) solved at xm = 2 as in ks_continue.py), recorded
as segments (x_j, h_j, S0's Taylor coefficients). psi: Taylor order N steps on the same segments in numpy complex128,
batched over lam. A segment is cut in n pieces (S0's polynomial re-expanded exactly), n from h sqrt(2|lam|) <= 3 and from
h <= 0.15 x_j (psi_in's series has radius <= x_j: the other solution at 0 is x^-D; without this cut xm = 1 was off by 2e-9).
`delta_acb` is an independent implementation (python-flint acb, its own recurrence, pieces 0.08 x_j) used for check (d).

    python3 ks_det.py build  NAME D PROFILE(1|2|3) [--prec=110] [--X=13] [--xm=2] [--N=26] [--steptol=62]
                             [--zA=z,A] --out=DIR       the table of a profile (DIR/NAME.json); z, A the start for the solve
    python3 ks_det.py check  TABLE.json [TABLE2.json ...] [--mutate=dim] [--range=lo,hi] [--acb=BITS] [--big=lam:pieces]
    python3 ks_det.py real   TABLE.json lo hi [n]                  sign changes of Delta on the real axis, refined by bisection
    python3 ks_det.py nodes  TABLE.json lam [lam ...]              zeros of psi_out(x; lam) on (0, inf): Sturm count
    python3 ks_det.py supv   TABLE.json                            V(0)/2 and the sampled sup V / 2
    python3 ks_det.py wind   TABLE.json re0 re1 Y [--h0=] [--deg=2] [--fit=lo,hi] [--plant=z;z] [--tag=] [--jsonl=FILE]
                                                                    winding number of f in [re0, re1] x [-Y, Y] (ks_winding.winding)
    python3 ks_det.py csv    RUNS.jsonl [RUNS.jsonl ...] OUT.csv   the winding records as a table (data/ks_modes.csv)

Planted checks (each can fail):
 (a) lam = 1 is a zero: r = |Delta(1)| / max_{|lam - 1| = 0.1} |Delta| < 1e-8 for every table.
 (c) with --mutate=dim (g = D in psi's equation, in the series, the steps, the start data and w) r > 1e-3 for every table.
 (d) tables of one profile with xm = 1, 2, 3 give Delta equal to 1e-9 relative at 5 complex lam, and real zeros equal to
     1e-9 absolute (zeros are bisected to a bracket of 1e-13); a table of 150 bits, N = 40, steptol 130 (X = 13) agrees
     likewise; a table with X = 16 agrees in its zeros only (n(lam) differs); the complex-ball implementation (128 bits) agrees
     with the double one to 1e-9 relative at the same 5 lam and at one lam near the largest zero.
 (b) the explicit profile's real zeros in (-0.5, 3) are printed and compared with the closed form psi_g = 8 (D-2)/(D-2+x^2)^2
     (lam = 1) and with a polynomial ansatz (raw AC23b-sprite1/explicit_poly.py: P(x^2)/(D-2+x^2)^m solves the equation
     only at lam = 1).
 (e) winding: `--plant=z1;z2` multiplies f by (lam - z1)(lam - z2): the count must rise by the number inside the rectangle.
--mutate=nocut cuts the segments for S0's radius only, not h <= 0.15 x_j; check (d) then fails at xm = 1 (2.8e-9).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flint  # noqa: E402
from flint import arb, acb  # noqa: E402
import sp_bvp2 as B  # noqa: E402

MUT_DIM = False
MUT_NOCUT = False        # --mutate=nocut: segments cut for S0's radius only (the defect that failed check (d) at xm = 1)


def gcoef(D):
    return D if MUT_DIM else D + 1


# ---------------------------------------------------------------------------------------------------------------
# table: the profile as outward / inward Taylor segments
# ---------------------------------------------------------------------------------------------------------------

def record_steps(x, S, dS, xend, D, N, tol):
    """sp_bvp2.integrate, recording each step as (x_j, h_j, Taylor coefficients of S0 at x_j)."""
    segs = []
    sgn = 1 if xend > x else -1
    two = arb(2)
    while (xend - x)*sgn > 0:
        a = B.taylor(x, S, dS, two, D, N)
        r = min(abs(a[k]).mid()**(arb(-1)/k) for k in range(N - 4, N + 1) if a[k] != 0)
        h = min(r*arb('0.4'), abs(xend - x))
        scale = abs(S) + abs(dS)*h
        while abs(a[N])*h**N > tol*scale:
            h = h*arb('0.7')
        h = B.mid(h)*sgn
        segs.append((x, h, a))
        hp = [arb(1)]
        for k in range(N):
            hp.append(hp[-1]*h)
        S, dS = (B.mid(sum((a[k]*hp[k] for k in range(N + 1)), arb(0))),
                 B.mid(sum((k*a[k]*hp[k - 1] for k in range(1, N + 1)), arb(0))))
        x = B.mid(x + h)
    return segs


def s_(v, d=40):
    return v.str(d, radius=False)


def build(Dstr, prof, prec=110, X='13', xm='2', N=26, steptol=62, zA=None):
    """Solve the profile (z, A) at xm = 2 (or take zA), then record the outward and inward segments to xm."""
    flint.ctx.prec = prec
    D = arb(Dstr)
    tol = arb(2)**(-prec + 20)
    P = B.Prob(Dstr, X, '2', N)
    if zA is not None:
        z0, A0 = zA
    elif prof == '1':
        z0, A0 = s_(2*D/(D - 2)*arb('1.02'), 30), '4'
    else:
        raise SystemExit('give --zA=z,A for profile %s (z, A start values from data/ks_continuation.csv)' % prof)
    z, A = B.z_of_alpha(P, arb(2), arb(A0), arb(z0), tol)
    steptol_arb = arb(2)**(-steptol)
    S0 = 2*z/D
    c = B.centre(S0, arb(2), D, 4*N)
    x1 = P.x1
    if S0 > 1:
        x1 = B.mid(P.x1/S0.sqrt())
    S = sum((c[j]*x1**(2*j) for j in range(len(c))), arb(0))
    dS = sum((2*j*c[j]*x1**(2*j - 1) for j in range(1, len(c))), arb(0))
    xmv = arb(xm)
    outs = record_steps(x1, B.mid(S), B.mid(dS), xmv, D, N, steptol_arb)
    # inward start of sp_bvp2.inn
    Xv, al = arb(X), arb(2)
    c1 = al*(D - al)/2
    d1 = A*(al - D)/al
    xa = Xv**(-al)
    Si = A*xa*(1 + c1/Xv**2 + d1*xa)
    dSi = A*xa*(-al/Xv + c1*(-al - 2)/Xv**3 + d1*(-2*al)*xa/Xv)
    ins = record_steps(Xv, B.mid(Si), B.mid(dSi), xmv, D, N, steptol_arb)
    # E(xm) = int_0^xm (S0 - 1) t dt over the centre piece and the outward segments
    E = x1*x1*sum((c[j]*x1**(2*j)/(2*j + 2) for j in range(len(c))), arb(0)) - x1*x1/2
    for (xj, h, a) in outs:
        E += sum((a[k]*(xj*h**(k + 1)/(k + 1) + h**(k + 2)/(k + 2)) for k in range(N + 1)), arb(0)) - (xj*h + h*h/2)
    T = dict(D=Dstr, prof=prof, prec=prec, X=X, xm=xm, N=N, steptol=steptol, z=s_(z, 35), A=s_(A, 35), S0=s_(S0, 40),
             x1=s_(x1, 40), cen=[s_(c[j], 40) for j in range(len(c))], E=s_(E, 40),
             outs=[(s_(xj, 40), s_(h, 40), [s_(v, 40) for v in a]) for (xj, h, a) in outs],
             ins=[(s_(xj, 40), s_(h, 40), [s_(v, 40) for v in a]) for (xj, h, a) in ins])
    return T


# ---------------------------------------------------------------------------------------------------------------
# Delta in complex128, batched over lam
# ---------------------------------------------------------------------------------------------------------------

class Det:
    def __init__(self, T, J=60):
        self.T = T
        self.D = float(arb(T['D']))
        self.N = T['N']
        self.X = float(arb(T['X']))
        self.xm = float(arb(T['xm']))
        self.A = float(arb(T['A']))
        self.x1 = float(arb(T['x1']))
        self.J = min(J, len(T['cen']) - 1)
        self.c = np.array([float(arb(v)*arb(T['x1'])**(2*j)) for j, v in enumerate(T['cen'][:self.J + 1])])  # c_j x1^(2j)
        self.lnw0 = float(arb(T['E']))
        self.g = gcoef(self.D)
        self.lnw = self.g*math.log(self.xm) + self.lnw0
        self.out = [self._seg(*s) for s in T['outs']]
        self.inn = [self._seg(*s) for s in T['ins']]
        self._sub = {}

    def _seg(self, xs, hs, a):
        xj, h = float(arb(xs)), float(arb(hs))
        ah = np.array([float(arb(v)*arb(hs)**k) for k, v in enumerate(a)])      # scaled: S = sum ah tau^k
        return (xj, h, ah)

    def _pq(self, seg):
        xj, h, ah = seg
        N, D, g = self.N, self.D, self.g
        x2 = np.array([xj*xj, 2*xj*h, h*h])
        xs = np.array([xj, h])
        Sm1 = ah.copy()
        Sm1[0] -= 1
        Stau = np.zeros(N + 1)
        Stau[:N] = ah[1:]*np.arange(1, N + 1)
        p = h*np.convolve(Sm1, x2)[:N + 1]
        p[0] += h*g
        q = h*h*(2*D*np.convolve(ah, xs)[:N + 1] - 2*np.pad(xs, (0, N - 1))) + h*np.convolve(x2, Stau)[:N + 1]
        return p, q

    def _split(self, seg, n):
        """n equal pieces of a segment: S0's polynomial shifted to each piece's start (binomial, exact)."""
        xj, h, ah = seg
        N = self.N
        if not hasattr(self, '_binom'):
            kk, mm = np.meshgrid(np.arange(N + 1), np.arange(N + 1))          # [m, k]
            self._binom = np.array([[math.comb(k, m) if k >= m else 0 for k in range(N + 1)] for m in range(N + 1)], float)
            self._expo = np.maximum(kk - mm, 0)
        i = np.arange(n, dtype=float)[:, None, None]
        pw = i**self._expo[None]                                              # (n, m, k): i^(k-m)
        new = np.einsum('imk,mk,k->im', pw, self._binom, ah/float(n)**np.arange(N + 1))
        return [(xj + i_*h/n, h/n, new[i_]) for i_ in range(n)]

    def _pieces(self, base, n):
        """Pieces of a segment list. Each segment is cut in at least n pieces, and so that a piece is at most 0.15 of its
        distance to x = 0: psi_in's Taylor series about x_j has radius <= x_j (the other solution at 0 is x^-D), and
        the segments were cut for S0's radius only (that left 2e-9 of truncation at xm = 1)."""
        out = []
        for s in base:
            xj, h, ah = s
            nl = n if MUT_NOCUT else max(n, int(math.ceil(abs(h)/(0.15*min(abs(xj), abs(xj + h))))))
            for piece in (self._split(s, nl) if nl > 1 else [s]):
                out.append((piece, self._pq(piece)))
        return out

    def segs(self, which, n):
        key = (which, n)
        if key not in self._sub:
            self._sub[key] = self._pieces(self.out if which == 'out' else self.inn, n)
        return self._sub[key]

    def start_out(self, lam):
        D, g = self.D, self.g
        x1, c = self.x1, self.c
        J = self.J
        e = np.zeros((len(lam), J + 2), complex)
        e[:, 0] = 1
        for m in range(J):
            s = np.zeros(len(lam), complex)
            for j in range(m + 1):
                s += c[m - j]*e[:, j]
            e[:, m + 1] = -x1*x1*((2*D + 2*m)*s - (2*m + 2 + 2*lam)*e[:, m])/(2*(m + 1)*(2*m + 1 + g))
        jj = np.arange(J + 2)
        return e[:, :].sum(1), (e*(2*jj)).sum(1)/x1

    def run(self, which, lam, y0, y0p, n):
        """Integrate through the segments of `which`; return psi, psi' at the end and the log2 rescaling exponent."""
        N = self.N
        psi, dpsi = y0.copy(), y0p.copy()
        e2 = np.zeros(len(lam))
        lam2 = 2*lam
        for (seg, (p, q)) in self.segs(which, n):
            xj, h, ah = seg
            Y = np.zeros((len(lam), N + 1), complex)
            JY = np.zeros((len(lam), N + 1), complex)
            Y[:, 0] = psi
            Y[:, 1] = h*dpsi
            JY[:, 1] = Y[:, 1]
            h2 = h*h
            for k in range(N - 1):
                s1 = JY[:, 1:k + 2] @ p[k::-1]
                s2 = Y[:, 0:k + 1] @ q[k::-1]
                r = h*(k + 1)*k*Y[:, k + 1] + s1 + s2 - lam2*h2*(xj*Y[:, k] + (h*Y[:, k - 1] if k >= 1 else 0))
                Y[:, k + 2] = -r/((k + 2)*(k + 1)*xj)
                JY[:, k + 2] = (k + 2)*Y[:, k + 2]
            psi = Y.sum(1)
            dpsi = JY.sum(1)/h
            m = np.abs(psi) + np.abs(h*dpsi)
            ex = np.floor(np.log2(np.where(m > 0, m, 1.0)))
            sc = np.exp2(-ex)
            psi = psi*sc
            dpsi = dpsi*sc
            e2 += ex
        return psi, dpsi, e2

    def _rev_inn(self):
        """The inward segments run outward: each re-expanded about its other end (tau -> 1 - tau)."""
        if not hasattr(self, '_revs'):
            rv = []
            for (xj, h, ah) in reversed(self.inn):
                new = np.zeros(self.N + 1)
                for m in range(self.N + 1):
                    new[m] = (-1)**m*sum(ah[k]*math.comb(k, m) for k in range(m, self.N + 1))
                rv.append((xj + h, -h, new))
            self._revs = rv
        return self._revs

    def nodes(self, lam):
        """Number of zeros on (0, inf) of psi_out(.; lam) for real lam, by sign changes at the ends of the pieces
        (outward to xm, then outward through the inward table to X) plus one if the sign at infinity differs from the
        sign at X (that sign is the sign of psi'(X) + s psi(X)/X, the e^(x^2/2) part). Oscillation theory:
        the number of eigenvalues above lam, if the problem is self-adjoint."""
        lam = np.atleast_1d(np.asarray(lam, dtype=complex))
        n = self.nsub(lam)
        a, ap = self.start_out(lam)
        cnt = np.zeros(len(lam), int)
        sgn = np.sign(a.real)
        psi, dpsi = a, ap
        for which in ('out', 'rev'):
            if which == 'out':
                lst = self.segs('out', n)
            else:
                key = ('rev', n)
                if key not in self._sub:
                    self._sub[key] = self._pieces(self._rev_inn(), n)
                lst = self._sub[key]
            for (seg, (p, q)) in lst:
                xj, h, ah = seg
                N = self.N
                Y = np.zeros((len(lam), N + 1), complex)
                JY = np.zeros((len(lam), N + 1), complex)
                Y[:, 0] = psi
                Y[:, 1] = h*dpsi
                JY[:, 1] = Y[:, 1]
                h2 = h*h
                for k in range(N - 1):
                    s1 = JY[:, 1:k + 2] @ p[k::-1]
                    s2 = Y[:, 0:k + 1] @ q[k::-1]
                    r = h*(k + 1)*k*Y[:, k + 1] + s1 + s2 - 2*lam*h2*(xj*Y[:, k] + (h*Y[:, k - 1] if k >= 1 else 0))
                    Y[:, k + 2] = -r/((k + 2)*(k + 1)*xj)
                    JY[:, k + 2] = (k + 2)*Y[:, k + 2]
                psi = Y.sum(1)
                dpsi = JY.sum(1)/h
                m = np.abs(psi) + np.abs(h*dpsi)
                sc = np.exp2(-np.floor(np.log2(np.where(m > 0, m, 1.0))))
                psi, dpsi = psi*sc, dpsi*sc
                sg = np.sign(psi.real)
                cnt += (sg*sgn < 0)
                sgn = np.where(sg != 0, sg, sgn)
        X = self.X
        s = 2 + 2*lam
        tail = np.sign((dpsi + s*psi/X).real)
        cnt += (tail*sgn < 0)
        return cnt

    def nsub(self, lam):
        """pieces per segment: h sqrt(2 |lam|) <= 3 for the longest segment."""
        k = math.sqrt(2*max(1.0, float(np.max(np.abs(lam)))))
        hmax = max(max(abs(s[1]) for s in self.out), max(abs(s[1]) for s in self.inn))
        need = max(1, int(math.ceil(hmax*k/3.0)))
        for n in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512):
            if n >= need:
                return n
        return need

    def parts(self, lam, n=None):
        """(M, L): Delta = M exp(L), arrays over lam."""
        lam = np.atleast_1d(np.asarray(lam, dtype=complex))
        n = n or self.nsub(lam)
        X, g, A = self.X, self.g, self.A
        D = self.D
        a, ap = self.start_out(lam)
        po, dpo, e2o = self.run('out', lam, a, ap, n)
        s = 2 + 2*lam
        yi = np.ones(len(lam), complex)                       # psi_in(X) = X^-s, psi_in'(X) = -s X^(-s-1), scaled by X^s
        dyi = -s/X
        pi_, dpi, e2i = self.run('inn', lam, yi, dyi, n)
        M = po*dpi - dpo*pi_
        L = (e2o + e2i)*math.log(2) + self.lnw - s*math.log(X)
        return M, L

    def value(self, lam, p=None):
        """Delta(lam) exp(-p(lam)); p a real polynomial (np.poly1d) or None."""
        M, L = self.parts(lam)
        if p is not None:
            L = L - p(np.atleast_1d(np.asarray(lam, dtype=complex)))
        return M*np.exp(L)


# ---------------------------------------------------------------------------------------------------------------
# independent complex-ball implementation of Delta (python-flint acb), same segments, its own recurrence
# ---------------------------------------------------------------------------------------------------------------

def delta_acb(T, lam, prec=160, nsub_min=1):
    """Delta(lam) at one complex lam in acb arithmetic (midpoints only), returned as (acb M, acb L) with Delta = M exp(L)."""
    flint.ctx.prec = prec
    D, N = arb(T['D']), T['N']
    X, A = arb(T['X']), arb(T['A'])
    g = D if MUT_DIM else D + 1
    lam = acb(lam)
    cen = [arb(v) for v in T['cen']]
    x1 = arb(T['x1'])
    # centre series: e_{m+1} (2 (m+1)(2m+1+g)) = - sum_j [ (2 j c_{m-j} + (2D + 2(m-j)) c_{m-j}) e_j ] + (2m+2+2lam) e_m
    e = [acb(1)]
    for m in range(len(cen) - 1):
        sm = sum((cen[m - j]*(2*j + 2*D + 2*(m - j))*e[j] for j in range(m + 1)), acb(0))
        sm += -(2*m + 2 + 2*lam)*e[m]
        e.append((-sm/(2*(m + 1)*(2*m + 1 + g))).mid())
    psi = sum((e[j]*x1**(2*j) for j in range(len(e))), acb(0)).mid()
    dpsi = sum((2*j*e[j]*x1**(2*j - 1) for j in range(1, len(e))), acb(0)).mid()

    def run(segs, psi, dpsi):
        for (xs, hs, a) in segs:
            xj, h = arb(xs), arb(hs)
            a = [arb(v) for v in a]
            n = max(nsub_min, int(math.ceil(abs(float(h))/(0.08*min(abs(float(xj)), abs(float(xj + h)))))))   # finer than the double path
            for i in range(n):
                hh = h/n
                x0 = xj + i*hh
                # Taylor coefficients of S0 at x0 by shifting (exact binomial), unscaled in t = x - x0
                ak = [sum((a[kk]*math.comb(kk, m)*(i*hh)**(kk - m) for kk in range(m, N + 1)), arb(0)) for m in range(N + 1)]
                # series in t: x = x0 + t
                S = ak
                Sp = [(k + 1)*ak[k + 1] for k in range(N)] + [arb(0)]
                x2 = [x0*x0, 2*x0, arb(1)]
                def mul(u, v):
                    r = [arb(0)]*(N + 1)
                    for ii, ui in enumerate(u):
                        for jj, vj in enumerate(v):
                            if ii + jj <= N:
                                r[ii + jj] += ui*vj
                    return r
                Sm1 = [S[0] - 1] + S[1:]
                P = mul(Sm1, x2)
                P[0] += g
                xs_ = [x0, arb(1)]
                SX = mul(S, xs_)
                Q = [2*D*SX[k] for k in range(N + 1)]
                Q[0] += -2*x0
                Q[1] += -2
                x2S = mul(x2, Sp)
                Q = [Q[k] + x2S[k] for k in range(N + 1)]
                y = [psi, dpsi]
                for k in range(N - 1):
                    r = (k + 1)*k*y[k + 1] + sum((P[ii]*(k - ii + 1)*y[k - ii + 1] for ii in range(k + 1)), acb(0))
                    r += sum((Q[ii]*y[k - ii] for ii in range(k + 1)), acb(0))
                    r += -2*lam*(x0*y[k] + (y[k - 1] if k >= 1 else 0))
                    y.append((-r/((k + 2)*(k + 1)*x0)).mid())
                psi = sum((y[k]*hh**k for k in range(N + 1)), acb(0)).mid()
                dpsi = sum((k*y[k]*hh**(k - 1) for k in range(1, N + 1)), acb(0)).mid()
        return psi, dpsi
    po, dpo = run(T['outs'], psi, dpsi)
    s = 2 + 2*lam
    yi = acb(1)
    dyi = -s/X
    pi_, dpi = run(T['ins'], yi, dyi)
    M = po*dpi - dpo*pi_
    xm = arb(T['xm'])
    L = g*xm.log() + arb(T['E']) - s*X.log()
    return M, L


# ---------------------------------------------------------------------------------------------------------------
# real axis and checks
# ---------------------------------------------------------------------------------------------------------------

def load(path):
    with open(path) as f:
        return json.load(f)


def scan_grid(lo, hi, n=2000):
    """Real grid: linear up to 50, geometric beyond."""
    if hi <= 50:
        return np.linspace(lo, hi, n)
    return np.concatenate([np.linspace(lo, 50, n//2, endpoint=False), np.geomspace(50, hi, n)])


def real_zeros(det, lo, hi, n=2000, refine=True):
    """Sign changes of Delta on [lo, hi] (n points, Delta real there), then bisection to 1e-13 (batch)."""
    lam = scan_grid(lo, hi, n)
    n = len(lam)
    M, L = det.parts(lam)
    v = M.real
    if np.max(np.abs(M.imag)) > 1e-6*np.max(np.abs(M)):
        print('WARNING: Delta not real on the real axis, max |Im M| / max |M| = %.2e' % (np.max(np.abs(M.imag))/np.max(np.abs(M))))
    ch = [i for i in range(n - 1) if v[i]*v[i + 1] < 0]
    zs = []
    for i in ch:
        a, b = lam[i], lam[i + 1]
        fa = v[i]
        for _ in range(60):
            m = 0.5*(a + b)
            fm = det.parts(np.array([m]))[0][0].real
            if fm*fa < 0:
                b = m
            else:
                a, fa = m, fm
            if b - a < 1e-13:
                break
        zs.append(0.5*(a + b))
    return zs, lam, M, L


def circle_ratio(det, c=1.0, r=0.1, n=64):
    th = np.linspace(0, 2*np.pi, n, endpoint=False)
    lam = c + r*np.exp(1j*th)
    M, L = det.parts(lam)
    lm = M*np.exp(L - np.max(L.real))         # same scale for all points of the circle
    m0, L0 = det.parts(np.array([c]))
    ratio = abs(m0[0])*math.exp(L0[0].real - np.max(L.real))/np.max(np.abs(lm))
    return ratio, abs(m0[0]), float(np.max(np.abs(M)))


CSV_COLS = ['profile', 'D', 're0', 're1', 'Y', 'h0', 'count', 'winding', 'real_zeros', 'evaluations', 'finest_step',
            'planted_inside', 'tag', 'table']


def write_csv(runs, out):
    """One row per winding record of the `wind` jsonl files RUNS (rows without a rectangle are skipped). profile is
    explicit, 2 or 3 from the table's name; real_zeros are the sign changes of Delta found on the real axis, joined by
    ';'. Returns 1 when a winding is more than 1e-6 from its count, else 0."""
    import csv
    rows, bad = [], 0
    for path in runs:
        with open(path) as fh:
            for line in fh:
                r = json.loads(line)
                if 'rect' not in r:
                    continue
                t = r['table']
                prof = 'explicit' if t.startswith('e') else t[1]
                bad += abs(r['winding'] - r['count']) > 1e-6
                re0, re1, y0, y1 = r['rect']
                rows.append([prof, r['D'], repr(re0), repr(re1), repr(y1), r['h0'], r['count'], '%.15g' % r['winding'],
                             ';'.join('%.10f' % z for z in r['real_zeros']), r['evaluations'], '%.6g' % r['finest_step'],
                             r['planted_inside'], r['tag'], t])
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(CSV_COLS)
        w.writerows(rows)
    print('%d rows to %s, %d windings off their count' % (len(rows), out, bad))
    return 1 if bad else 0


def main():
    global MUT_DIM, MUT_NOCUT
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    opts = dict(a[2:].split('=', 1) if '=' in a else (a[2:], '1') for a in sys.argv[1:] if a.startswith('--'))
    MUT_DIM = opts.get('mutate') == 'dim'
    MUT_NOCUT = opts.get('mutate') == 'nocut'
    cmd = args[0]
    if cmd == 'build':
        name, Dstr, prof = args[1], args[2], args[3]
        zA = tuple(opts['zA'].split(',')) if 'zA' in opts else None
        t0 = time.time()
        T = build(Dstr, prof, prec=int(opts.get('prec', 110)), X=opts.get('X', '13'), xm=opts.get('xm', '2'),
                  N=int(opts.get('N', 26)), steptol=int(opts.get('steptol', 62)), zA=zA)
        os.makedirs(opts['out'], exist_ok=True)
        with open(os.path.join(opts['out'], name + '.json'), 'w') as f:
            json.dump(T, f)
        print('built %s: D %s profile %s z %s A %s, %d outward + %d inward segments, %.1f s' % (
            name, Dstr, prof, T['z'], T['A'], len(T['outs']), len(T['ins']), time.time() - t0))
    elif cmd == 'real':
        T = load(args[1])
        det = Det(T)
        lo, hi = float(args[2]), float(args[3])
        n = int(args[4]) if len(args) > 4 else 2000
        t0 = time.time()
        zs, lam, M, L = real_zeros(det, lo, hi, n)
        print('%s D %s: %d sign changes of Delta in (%g, %g), %d points, %.1f s' % (os.path.basename(args[1]), T['D'], len(zs), lo, hi, n, time.time() - t0))
        for z in zs:
            print('  zero at %.12f' % z)
    elif cmd == 'wind':
        wind(args[1], float(args[2]), float(args[3]), float(args[4]), h0=float(opts.get('h0', 0.4)), deg=int(opts.get('deg', 2)),
             tag=opts.get('tag', ''), jsonl=opts.get('jsonl'),
             fit=tuple(float(v) for v in opts['fit'].split(',')) if 'fit' in opts else None,
             plant=[complex(v.replace(' ', '')) for v in opts['plant'].split(';')] if 'plant' in opts else ())
    elif cmd == 'supv':
        T = load(args[1])
        det = Det(T)
        D = det.D
        best = (2*D*float(arb(T['S0'])) - 2, 0.0)                       # V(0)
        for seg in det.out + det.inn:
            xj, h, ah = seg
            for tt in (0.0, 0.5):                                         # segment start and middle (Taylor value)
                x = xj + tt*h
                S = sum(ah[k]*tt**k for k in range(len(ah)))
                dSv = sum(k*ah[k]*tt**(k - 1) for k in range(1, len(ah)))/h
                best = max(best, (2*D*S + x*dSv - 2, x))
        print(json.dumps(dict(table=os.path.basename(args[1]), D=T['D'], z=T['z'], V0_over_2=(2*D*float(arb(T['S0'])) - 2)/2, supV_over_2=best[0]/2, at_x=best[1])))
    elif cmd == 'nodes':
        T = load(args[1])
        det = Det(T)
        lam = np.array([float(v) for v in args[2:]])
        print(json.dumps(dict(table=os.path.basename(args[1]), D=T['D'], nodes={str(l): int(c) for l, c in zip(lam, det.nodes(lam))})))
    elif cmd == 'check':
        sys.exit(run_check(args[1:], opts))
    elif cmd == 'csv':
        sys.exit(write_csv(args[1:-1], args[-1]))
    else:
        raise SystemExit('unknown command')


class Func:
    """f(lam) = Delta(lam) X^(2+2 lam) exp(-p(lam)): the factor X^(-s) of psi_in's start is divided out exactly, and p is
    a real polynomial (default quadratic, as hp/modecount_wind.py) in t = (lam - mid)/half fitted on the real axis to
    ln|Delta X^s / prod (lam - z_j)| (z_j the real zeros found). Both factors are analytic and nonvanishing: they are
    a sampling aid and change no count. Provides batch() for ks_winding.edge_phase."""
    def __init__(self, det, lo, hi, deg=2, zeros=None, ng=1500):
        self.det = det
        if zeros is None:
            zeros, _, _, _ = real_zeros(det, min(lo, -0.5), hi, ng)
        self.zeros = zeros
        n = 400
        u = 0.5*(1 - np.cos(np.pi*(np.arange(n) + 0.5)/n))
        lam = lo + (hi - lo)*u
        M, L = det.parts(lam)
        self.lnX = math.log(det.X)
        y = np.log(np.abs(M)) + L.real + (2 + 2*lam)*self.lnX       # X^(-s) removed exactly (analytic)
        keep = np.ones(n, bool)
        for z in zeros:
            y = y - np.log(np.abs(lam - z))
            keep &= np.abs(lam - z) > 0.01*max(1.0, abs(z))
        keep &= np.isfinite(y)
        self.mid, self.half = 0.5*(lo + hi), 0.5*(hi - lo)
        t = (lam - self.mid)/self.half
        self.coef = np.polyfit(t[keep], y[keep], deg)
        self.resid = float(np.max(np.abs(np.polyval(self.coef, t[keep]) - y[keep])))
        self.nev = 0
        self.plant = []                          # planted extra zeros (the planted-truth control), multiplied into f

    def p(self, lam):
        return np.polyval(self.coef, (lam - self.mid)/self.half)

    def batch(self, pts):
        lam = np.asarray(pts, dtype=complex)
        M, L = self.det.parts(lam)
        self.nev += len(lam)
        e = L + (2 + 2*lam)*self.lnX - self.p(lam)
        if np.max(e.real) > 600:
            raise RuntimeError('trend too weak: ln|f| up to %.0f' % np.max(e.real))
        v = M*np.exp(e)
        for z in self.plant:
            v = v*(lam - z)
        return [complex(x) for x in v]

    def __call__(self, lam):
        return self.batch([lam])[0]


def wind(path, re0, re1, Y, h0=0.4, deg=2, tag='', jsonl=None, fit=None, plant=()):
    import ks_winding as W
    T = load(path)
    det = Det(T)
    t0 = time.time()
    f = Func(det, *(fit or (re0, re1)), deg=deg)           # a strip's trend is fitted on a wider real interval
    f.plant = list(plant)
    inside = sum(1 for z in plant if re0 < z.real < re1 and abs(z.imag) < Y)
    w, nev = W.winding(f, re0, re1, -Y, Y, h0=h0)
    rec = dict(table=os.path.basename(path), D=T['D'], rect=[re0, re1, -Y, Y], h0=h0, deg=deg, fit=list(fit) if fit else None, winding=w, count=int(round(w)),
               evaluations=nev, finest_step=W.winding.hmin, planted=[str(z) for z in plant], planted_inside=inside, real_zeros=[float(z) for z in f.zeros],
               trend_fit_resid=f.resid, secs=round(time.time() - t0, 1), tag=tag)
    print(json.dumps(rec), flush=True)
    if jsonl:
        with open(jsonl, 'a') as fh:
            fh.write(json.dumps(rec) + '\n')
    return rec


TEST_LAM = [0.3 + 0.2j, -0.2 + 0.5j, 1.7 - 0.8j, 2.5 + 1.5j, -0.4 + 0j]


def run_check(paths, opts):
    """(a) or, with --mutate=dim, (c): lam = 1 against the circle. With several tables of one profile, (d): Delta at five
    complex lam and the real zeros in --range=lo,hi (default -0.5,3) agree between the tables, and the complex-ball
    implementation agrees with the double one for the first table."""
    ok = True
    dets = []
    for pth in paths:
        T = load(pth)
        det = Det(T)
        dets.append(det)
        r, d1, mx = circle_ratio(det)
        thr = 1e-3 if MUT_DIM else 1e-8
        good = (r > thr) if MUT_DIM else (r < thr)
        print('%s D %s xm %s X %s: (%s)%s |Delta(1)|/max_circle|Delta| = %.3e  (|M(1)| %.3e, max |M| circle %.3e)  %s' % (
            os.path.basename(pth), T['D'], T['xm'], T['X'], 'c' if MUT_DIM else 'a', ' mutated' if MUT_DIM else '', r, d1, mx,
            'ok' if good else 'FAIL'))
        ok &= good
    if len(dets) > 1 and not MUT_DIM:
        lo, hi = (float(v) for v in opts.get('range', '-0.5,3').split(','))
        lam = np.array(TEST_LAM)
        vals = []
        zl = []
        for det in dets:
            M, L = det.parts(lam)
            vals.append(M*np.exp(L))
            zl.append(real_zeros(det, lo, hi, int(opts.get('n', 1500)))[0])
        for k in range(1, len(dets)):
            if dets[k].X == dets[0].X:        # the normalization of psi_in depends on X, so Delta itself is compared only at equal X
                rel = np.max(np.abs(vals[k] - vals[0])/np.abs(vals[0]))
                good = rel < 1e-9
                ok &= good
                print('(d) Delta at 5 lam, %s vs %s: max relative difference %.2e  %s' % (
                    os.path.basename(paths[k]), os.path.basename(paths[0]), rel, 'ok' if good else 'FAIL'))
            if len(zl[k]) != len(zl[0]):
                print('(d) real zeros in (%g, %g): %d vs %d  FAIL' % (lo, hi, len(zl[k]), len(zl[0])))
                ok = False
            else:
                dz = max([abs(a - b) for a, b in zip(zl[k], zl[0])] + [0.0])
                good = dz < 1e-9
                ok &= good
                print('(d) real zeros in (%g, %g): %s ; max difference %.2e  %s' % (lo, hi, ['%.10f' % z for z in zl[0]], dz, 'ok' if good else 'FAIL'))
    if not MUT_DIM and 'acb' in opts:
        T = load(paths[0])
        lam = TEST_LAM
        M, L = dets[0].parts(np.array(lam))
        v = M*np.exp(L)
        pr = int(opts['acb'])
        for i, l in enumerate(lam):
            Ma, La = delta_acb(T, l, prec=pr)
            va = complex((Ma*La.exp()).mid())
            rel = abs(va - v[i])/abs(v[i])
            good = rel < 1e-9
            ok &= good
            print('(d) acb %d bits vs double at lam = %s: relative difference %.2e  %s' % (pr, l, rel, 'ok' if good else 'FAIL'))
    if not MUT_DIM and 'big' in opts:                  # --big=lam:nsub : acb against double at a large complex lam
        lam_s, nsub = opts['big'].rsplit(':', 1)
        l = complex(lam_s.replace(' ', ''))
        T = load(paths[0])
        M, L = dets[0].parts(np.array([l]), n=int(nsub))
        Ma, La = delta_acb(T, l, prec=int(opts.get('acb', 128)), nsub_min=int(nsub))
        v = M[0]                                              # Delta = M exp(L): compare M with Ma exp(La - L) (no under/overflow)
        va = complex((Ma*(La - acb(complex(L[0]))).exp()).mid())
        rel = abs(va - v)/abs(v)
        good = rel < 1e-9
        ok &= good
        print('(d) acb vs double at lam = %s with %s pieces per segment: relative difference %.2e  %s' % (l, nsub, rel, 'ok' if good else 'FAIL'))
    return 0 if ok else 1


if __name__ == '__main__':
    main()
