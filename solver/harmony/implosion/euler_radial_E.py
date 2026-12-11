"""E(lam) for the radial sector of the linearised self-similar Euler equations about HARMONY's gamma-law profile.

Derived and checked symbolically in euler_radial_derive.py. Notation: q = 1/r (r is shoot_mp's / BCG's exponent, xi = x/(-t)^q),
alpha = (gamma-1)/2, P = U + S, Q = U - S (Riemann variables of the profile), Pt, Qt those of the perturbation
e^(lam s) (s = -log(-t)); a = q xi + U + alpha S, b = q xi + U - alpha S (= q xi D_W, q xi D_Z).
  profile:  a P' = (q-1) P - alpha (P^2-Q^2)/(2 xi),   b Q' = (q-1) Q + alpha (P^2-Q^2)/(2 xi)
  linear :  a Pt' = (q-1-lam) Pt - ((1+al) Pt + (1-al) Qt)/2 P' - al (P Pt - Q Qt)/xi
            b Qt' = (q-1-lam) Qt - ((1-al) Pt + (1+al) Qt)/2 Q' + al (P Pt - Q Qt)/xi
Normalisation xi_s = 1 at the sonic point (b = 0). Time translation: lam = 1, Pt = (q-1) P - q xi P', same for Q;
rescaling x -> mu x: lam = 0, Pt = P - xi P'.
E(lam) = Pt_c Qt_s - Qt_c Pt_s at xi_m: (Pt_c, Qt_c) is the solution regular at the centre (Pt -> 1, Qt -> -1, i.e. Ut ~ xi,
St -> 1), (Pt_s, Qt_s) the solution analytic at the sonic point, normalised by 1/Gamma(-kappa) with kappa the local exponent
of the non-smooth solution (xi_s - xi)^kappa, so that E is entire in lam (as in nlw_ss.py).
Profile: centre series (parameter S0 = S(0)) and sonic series (slope a root of a quadratic), matched at xi_m; S0 is tuned
so that the two profiles agree, which is an independent test of r^(3).
python-flint arb/acb balls with midpoints taken at node boundaries; the radii are not tracked as an error bar.
"""
import sys, os, csv, json, time
from fractions import Fraction
from flint import arb, acb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))


def table_r(gamma='7/5', n=3):
    with open(os.path.join(HERE, 'data', 'implosion_rn.csv')) as fh:
        for row in csv.DictReader(fh):
            if row['gamma'] == gamma and row['n'] == str(n):
                return row['r']
    raise KeyError((gamma, n))


class Model:
    def __init__(self, gamma='7/5', n=3, prec=240, K=60, mutate='', rstr=None):
        ctx.prec = prec
        self.prec = prec; self.K = K; self.mut = mutate
        fr = Fraction(gamma)
        self.gam = arb(fr.numerator) / fr.denominator
        self.al = (self.gam - 1) / 2
        self.rstr = rstr or table_r(gamma, n)
        fr_r = Fraction(self.rstr)
        self.rb = arb(fr_r.numerator) / fr_r.denominator          # the decimal exactly, rounded to prec
        self.q = 1 / self.rb
        # mutations of the linear operator only (profile unchanged)
        self.coupling = {'coupling': arb('1.05'), 'sign': arb(-1)}.get(mutate, arb(1))      # scales al (P Pt - Q Qt)/xi
        self.qshift = arb('0.01') if mutate == 'lamshift' else arb(0)        # q-1 -> q-1+shift in the linear operator
        self.sonic_done = False

    # ---- sonic point (xi_s = 1) and profile jets ------------------------------------------------------------
    def sonic_point(self, root=0):
        al, q = self.al, self.q
        c1, c2 = 1 + al, 1 - al
        # b0 = 0: P0 = -(2q + c1 Q0)/c2 ;  -(q-1) Q0 - al/2 (P0^2 - Q0^2) = 0
        A2 = -2 * al * al / (c2 * c2)
        A1 = (1 - q) - 2 * al * q * c1 / (c2 * c2)
        A0 = -2 * al * q * q / (c2 * c2)
        disc = A1 * A1 - 4 * A2 * A0
        roots = sorted([(-A1 + disc.sqrt()) / (2 * A2), (-A1 - disc.sqrt()) / (2 * A2)], key=lambda z: float(z.mid()))
        Q0 = roots[root]
        P0 = -(2 * q + c1 * Q0) / c2
        return P0, Q0

    def _ab(self, P, Q, j):
        al, q = self.al, self.q
        a = ((1 + al) * P[j] + (1 - al) * Q[j]) / 2
        b = ((1 - al) * P[j] + (1 + al) * Q[j]) / 2
        if j in (0, 1):
            a += q; b += q
        return a, b

    def _res_sonic(self, P, Q, mp_, mq):
        """(E_P)_mp_, (E_Q)_mq of the profile equations about the sonic point, xi = 1 + t."""
        al, q = self.al, self.q

        def aPp(m, which):     # coefficient m of a P' (which = 0) or b Q' (which = 1)
            s = arb(0)
            if m < 0:
                return s
            for j in range(m + 1):
                a, b = self._ab(P, Q, j)
                s += (a if which == 0 else b) * (m - j + 1) * (P if which == 0 else Q)[m - j + 1]
            return s

        def sq(m):
            return sum((P[j] * P[m - j] - Q[j] * Q[m - j] for j in range(m + 1)), arb(0))

        def xiX(X, m):
            return X[m] + (X[m - 1] if m >= 1 else 0)
        rp = aPp(mp_, 0) + aPp(mp_ - 1, 0) - (q - 1) * xiX(P, mp_) + al / 2 * sq(mp_)
        rq = aPp(mq, 1) + aPp(mq - 1, 1) - (q - 1) * xiX(Q, mq) - al / 2 * sq(mq)
        return rp, rq

    @staticmethod
    def _solve2(R):
        """Solve the affine 2x2 map R(x1, x2) = 0 by three evaluations."""
        r0 = [x.mid() for x in R(arb(0), arb(0))]; rp = [x.mid() for x in R(arb(1), arb(0))]; rq = [x.mid() for x in R(arb(0), arb(1))]
        a11 = rp[0] - r0[0]; a21 = rp[1] - r0[1]; a12 = rq[0] - r0[0]; a22 = rq[1] - r0[1]
        det = a11 * a22 - a12 * a21
        return (-r0[0] * a22 + r0[1] * a12) / det, (-a11 * r0[1] + a21 * r0[0]) / det

    def sonic_profile(self, root=0, slope=None):
        """Jets P_k, Q_k (k <= K) of the profile about the sonic point; slope picks the root of the quadratic for Q_1."""
        K = self.K
        P0, Q0 = self.sonic_point(root)
        P = [P0] + [arb(0)] * (K + 1); Q = [Q0] + [arb(0)] * (K + 1)
        # order 0 of E_Q must vanish (sonic point); P_1 from (E_P)_0
        a0, b0 = self._ab(P, Q, 0)
        rq0 = self._res_sonic(P, Q, 0, 0)[1]
        self.sonic_resid = (rq0, b0)
        P[1] = self._solve1(lambda x: self._res_sonic(self._set(P, 1, x), Q, 0, 0)[0])
        # (E_Q)_1 is quadratic in Q_1
        def g(x):
            return self._res_sonic(P, self._set(Q, 1, x), 0, 1)[1]
        g0 = g(arb(0)); gp = g(arb(1)); gm = g(arb(-1))
        c1_ = (gp - gm) / 2; c2_ = (gp + gm) / 2 - g0
        disc = c1_ * c1_ - 4 * c2_ * g0
        rts = sorted([(-c1_ + disc.sqrt()) / (2 * c2_), (-c1_ - disc.sqrt()) / (2 * c2_)], key=lambda z: float(z.mid()))
        self.slope_roots = rts
        Q[1] = rts[0 if slope is None else slope]
        for k in range(2, K + 1):
            def R(x1, x2, k=k):
                P[k] = x1; Q[k] = x2
                return (self._res_sonic(P, Q, k - 1, k - 1)[0], self._res_sonic(P, Q, k, k)[1])
            P[k], Q[k] = [x.mid() for x in self._solve2(R)]
        self.sP, self.sQ = P, Q
        # residual of the stored jets at orders 0 .. K-2
        self.sonic_jet_resid = max(max(abs(float(self._res_sonic(P, Q, m, m)[0].mid())),
                                       abs(float(self._res_sonic(P, Q, m, m)[1].mid()))) for m in range(0, 6))
        return P, Q

    @staticmethod
    def _set(L, i, v):
        M = list(L); M[i] = v
        return M

    @staticmethod
    def _solve1(f):
        f0 = f(arb(0)); f1 = f(arb(1))
        return -f0 / (f1 - f0)

    # ---- centre profile -------------------------------------------------------------------------------------
    def _res_center(self, P, Q, k):
        al, q = self.al, self.q

        def a_(j):
            return ((1 + al) * P[j] + (1 - al) * Q[j]) / 2 + (q if j == 1 else 0)

        def b_(j):
            return ((1 - al) * P[j] + (1 + al) * Q[j]) / 2 + (q if j == 1 else 0)
        tap = sum((a_(j) * (k - j) * P[k - j] for j in range(k + 1)), arb(0))
        tbq = sum((b_(j) * (k - j) * Q[k - j] for j in range(k + 1)), arb(0))
        sq = sum((P[j] * P[k - j] - Q[j] * Q[k - j] for j in range(k + 1)), arb(0))
        rp = tap - (q - 1) * P[k - 1] + al / 2 * sq
        rq = tbq - (q - 1) * Q[k - 1] - al / 2 * sq
        return rp, rq

    def center_profile(self, S0, K=None):
        K = K or self.K
        P = [S0] + [arb(0)] * K; Q = [-S0] + [arb(0)] * K
        for k in range(1, K + 1):
            def R(x1, x2, k=k):
                P[k] = x1; Q[k] = x2
                return self._res_center(P, Q, k)
            P[k], Q[k] = [x.mid() for x in self._solve2(R)]
        return P, Q


def horner(c, h):
    v = c[-1] * 0
    for x in reversed(c):
        v = v * h + x
    return v


# ---- interior Taylor stepping ------------------------------------------------------------------------------------
def recip(a, n):
    """Reciprocal series to n terms."""
    inv = [1 / a[0]]
    for k in range(1, n):
        s = a[1] * inv[k - 1]
        for j in range(2, min(k, len(a) - 1) + 1):
            s += a[j] * inv[k - j]
        inv.append(-s / a[0])
    return inv


def cprod(A, B, n):
    out = []
    for m in range(n):
        s = A[0] * B[m]
        for i in range(1, m + 1):
            s += A[i] * B[m - i]
        out.append(s)
    return out


class Node:
    """Profile series about xi0 and the linear coefficient series (lam-independent)."""
    pass


def node_series(M, xi0, P0, Q0, K=None):
    K = K or M.K
    al, q = M.al, M.q
    P = [P0]; Q = [Q0]; D = []; a = []; b = []
    g = [(-1)**k / xi0**(k + 1) for k in range(K + 1)]
    for k in range(K):
        ak = ((1 + al) * P[k] + (1 - al) * Q[k]) / 2 + (q * xi0 if k == 0 else (q if k == 1 else 0))
        bk = ((1 - al) * P[k] + (1 + al) * Q[k]) / 2 + (q * xi0 if k == 0 else (q if k == 1 else 0))
        a.append(ak); b.append(bk)
        D.append(sum((P[i] * P[k - i] - Q[i] * Q[k - i] for i in range(k + 1)), arb(0)))
        H = sum((D[j] * g[k - j] for j in range(k + 1)), arb(0))
        RP = (q - 1) * P[k] - al / 2 * H
        RQ = (q - 1) * Q[k] + al / 2 * H
        sP = sum((a[j] * (k - j + 1) * P[k - j + 1] for j in range(1, k + 1)), arb(0))
        sQ = sum((b[j] * (k - j + 1) * Q[k - j + 1] for j in range(1, k + 1)), arb(0))
        P.append((RP - sP) / (a[0] * (k + 1))); Q.append((RQ - sQ) / (b[0] * (k + 1)))
    n = K
    # a, b series to index K-1 (need P, Q to K-1: have K+1 entries)
    a = [((1 + al) * P[j] + (1 - al) * Q[j]) / 2 + (q * xi0 if j == 0 else (q if j == 1 else 0)) for j in range(n)]
    b = [((1 - al) * P[j] + (1 + al) * Q[j]) / 2 + (q * xi0 if j == 0 else (q if j == 1 else 0)) for j in range(n)]
    Pd = [(m + 1) * P[m + 1] for m in range(n)]; Qd = [(m + 1) * Q[m + 1] for m in range(n)]
    Pg = cprod(P, g, n); Qg = cprod(Q, g, n)
    sh = (q - 1) + M.qshift; cp = M.coupling
    C11 = [-(1 + al) / 2 * Pd[m] - cp * al * Pg[m] for m in range(n)]; C11[0] += sh
    C12 = [-(1 - al) / 2 * Pd[m] + cp * al * Qg[m] for m in range(n)]
    C21 = [-(1 - al) / 2 * Qd[m] + cp * al * Pg[m] for m in range(n)]
    C22 = [-(1 + al) / 2 * Qd[m] - cp * al * Qg[m] for m in range(n)]; C22[0] += sh
    ia = recip(a, n); ib = recip(b, n)
    nd = Node()
    nd.xi = xi0; nd.P = P; nd.Q = Q; nd.n = n
    nd.M11 = cprod(ia, C11, n); nd.M12 = cprod(ia, C12, n); nd.M21 = cprod(ib, C21, n); nd.M22 = cprod(ib, C22, n)
    nd.N1 = ia; nd.N2 = ib
    nd.Pd = Pd; nd.Qd = Qd
    return nd


def radius_est(coefs_list, n, tail=12):
    """Radius of convergence estimate from the last `tail` coefficients of several series: min of |c_k|^(-1/k)."""
    best = None
    for c in coefs_list:
        for k in range(n - tail, n):
            v = abs(c[k])
            if v == 0:
                continue
            rho = float(v.mid()) ** (-1.0 / k) if v.mid() < 1e300 else 0.0
            best = rho if best is None else min(best, rho)
    return best


def horner_at(c, h):
    v = c[-1]
    for x in reversed(c[:-1]):
        v = v * h + x
    return v


def build_mesh(M, xi_start, P0, Q0, xi_end, frac=0.2, hmax=None):
    """Taylor-step the profile from xi_start to xi_end (either direction). Returns nodes (each with .h to the next)."""
    nodes = []; xi = xi_start; P, Q = P0, Q0
    sgn = 1 if xi_end > xi_start else -1
    while True:
        nd = node_series(M, xi, P, Q)
        n = nd.n
        rho = radius_est([nd.P, nd.Q, nd.M11, nd.M12, nd.M21, nd.M22, nd.N1, nd.N2], n)
        # K-th term size (h/rho)^K must be tiny; keep h = frac * rho (and not past the singular point at xi = 0)
        h = frac * rho
        if hmax:
            h = min(h, hmax)
        remaining = abs(float((xi_end - xi).mid()))
        last = h >= remaining
        h = remaining if last else h
        nd.h = arb(sgn * h) if not last else (xi_end - xi)
        nd.rho = rho
        nodes.append(nd)
        P = horner_at(nd.P, nd.h).mid(); Q = horner_at(nd.Q, nd.h).mid()
        xi = (xi + nd.h).mid()
        if last:
            break
    end = node_series(M, xi_end, P, Q)
    end.h = arb(0); end.rho = None
    nodes.append(end)
    return nodes


class Setup:
    """Profile matched at xi_m: nodes from the sonic side (down to xi_m) and from the centre (up to xi_m)."""

    def __init__(self, M, xi_m='0.5', xi_c='0.2', delta='0.04', frac=0.2):
        self.M = M; self.xi_m = arb(xi_m); self.xi_c = arb(xi_c); self.frac = frac
        K = M.K
        Ps, Qs = M.sonic_profile()
        self.delta = arb(delta)
        Pa = horner_at(Ps[:K + 1], -self.delta).mid(); Qa = horner_at(Qs[:K + 1], -self.delta).mid()
        self.tail_s = max(abs(Ps[K] * self.delta**K).mid(), abs(Qs[K] * self.delta**K).mid())
        self.sonic_nodes = build_mesh(M, 1 - self.delta, Pa, Qa, self.xi_m, frac)
        self.Pm_s = self.sonic_nodes[-1].P[0]; self.Qm_s = self.sonic_nodes[-1].Q[0]
        self.S0 = None

    def center_nodes(self, S0):
        M = self.M
        P, Q = M.center_profile(S0)
        Pc = horner_at(P[:M.K + 1], self.xi_c).mid(); Qc = horner_at(Q[:M.K + 1], self.xi_c).mid()
        tail = max(abs(P[M.K] * self.xi_c**M.K).mid(), abs(Q[M.K] * self.xi_c**M.K).mid())
        return build_mesh(M, self.xi_c, Pc, Qc, self.xi_m, self.frac), tail

    def tune(self, S0_guess, iters=12):
        """Secant on S0 so that Q matches at xi_m; returns (S0, mismatch in P, mismatch in Q)."""
        def f(S0):
            nodes, _ = self.center_nodes(S0)
            return nodes[-1].Q[0] - self.Qm_s, nodes[-1].P[0] - self.Pm_s
        x0 = arb(S0_guess); x1 = x0 * arb('1.001')
        f0 = f(x0)[0]; f1 = f(x1)[0]
        for it in range(iters):
            x2 = (x1 - f1 * (x1 - x0) / (f1 - f0)).mid()
            x0, f0 = x1, f1
            x1 = x2; f1 = f(x1)[0]
            if abs(f1) < arb(10)**(-60):
                break
        fq, fp = f(x1)
        self.S0 = x1
        self.mismatch = (fp, fq)
        self.center = self.center_nodes(x1)[0]
        return x1, fp, fq


# ---- linear solutions ------------------------------------------------------------------------------------------
def taylor_step(nd, lam, Pt, Qt):
    n = nd.n
    L1 = [lam * x for x in nd.N1]; L2 = [lam * x for x in nd.N2]
    D11 = [nd.M11[j] - L1[j] for j in range(n)]; D22 = [nd.M22[j] - L2[j] for j in range(n)]
    A = [Pt]; B = [Qt]
    for k in range(n - 1):
        sP = D11[0] * A[k] + nd.M12[0] * B[k]
        sQ = nd.M21[0] * A[k] + D22[0] * B[k]
        for j in range(1, k + 1):
            sP += D11[j] * A[k - j] + nd.M12[j] * B[k - j]
            sQ += nd.M21[j] * A[k - j] + D22[j] * B[k - j]
        A.append(sP / (k + 1)); B.append(sQ / (k + 1))
    return horner_at(A, nd.h).mid(), horner_at(B, nd.h).mid()


def step_nodes(nodes, Pt, Qt, lam):
    for nd in nodes[:-1]:
        Pt, Qt = taylor_step(nd, lam, Pt, Qt)
    return Pt, Qt


def solve_step(Pt, Qt, k, evalres):
    """Coefficients (Pt_k, Qt_k) that make the two residuals of order k vanish. The residuals are affine in them, and the
    matrix multiplies profile coefficients only, so it is read off with the lower coefficients set to zero (a difference
    of the residuals at unit and zero would cancel to nothing once the coefficients grow past 2^-prec)."""
    low = (Pt[:k], Qt[:k])
    for i in range(k):
        Pt[i] = acb(0); Qt[i] = acb(0)
    cols = []
    for e in ((acb(1), acb(0)), (acb(0), acb(1))):
        Pt[k], Qt[k] = e
        cols.append([x.mid() for x in evalres()])
    for i in range(k):
        Pt[i], Qt[i] = low[0][i], low[1][i]
    Pt[k] = acb(0); Qt[k] = acb(0)
    r0 = [x.mid() for x in evalres()]
    a11, a21 = cols[0]; a12, a22 = cols[1]
    det = a11 * a22 - a12 * a21
    return ((-r0[0] * a22 + r0[1] * a12) / det).mid(), ((-a11 * r0[1] + a21 * r0[0]) / det).mid()


class Radial:
    def __init__(self, S):
        self.S = S; self.M = S.M

    # centre: regular solution Pt -> 1, Qt -> -1, as a series in xi about 0
    def center_linear(self, lam):
        M = self.M; S = self.S; K = M.K; al, q = M.al, M.q
        P, Q = M.center_profile(S.S0) if not hasattr(S, 'cP') else (S.cP, S.cQ)
        S.cP, S.cQ = P, Q
        Pd = [(m + 1) * P[m + 1] for m in range(K)]; Qd = [(m + 1) * Q[m + 1] for m in range(K)]
        a = [((1 + al) * P[j] + (1 - al) * Q[j]) / 2 + (q if j == 1 else 0) for j in range(K + 1)]
        b = [((1 - al) * P[j] + (1 + al) * Q[j]) / 2 + (q if j == 1 else 0) for j in range(K + 1)]
        sh = (q - 1) + M.qshift - lam; cp = M.coupling
        Pt = [acb(1)] + [acb(0)] * K; Qt = [acb(-1)] + [acb(0)] * K

        def res(k):
            tap = sum((a[j] * (k - j) * Pt[k - j] for j in range(k + 1)), acb(0))
            tbq = sum((b[j] * (k - j) * Qt[k - j] for j in range(k + 1)), acb(0))
            X = sh * Pt[k - 1] - sum((((1 + al) * Pt[i] + (1 - al) * Qt[i]) * Pd[k - 1 - i] for i in range(k)), acb(0)) / 2
            Y = sh * Qt[k - 1] - sum((((1 - al) * Pt[i] + (1 + al) * Qt[i]) * Qd[k - 1 - i] for i in range(k)), acb(0)) / 2
            cpl = sum((P[j] * Pt[k - j] - Q[j] * Qt[k - j] for j in range(k + 1)), acb(0))
            return tap - X + cp * al * cpl, tbq - Y - cp * al * cpl
        for k in range(1, K + 1):
            Pt[k], Qt[k] = solve_step(Pt, Qt, k, lambda k=k: res(k))
        return Pt, Qt

    def center_value(self, lam):
        S = self.S; K = self.M.K
        Pt, Qt = self.center_linear(lam)
        v = horner_at(Pt[:K + 1], S.xi_c).mid(), horner_at(Qt[:K + 1], S.xi_c).mid()
        self.tail_c = max(abs(Pt[K] * S.xi_c**K), abs(Qt[K] * S.xi_c**K))
        return step_nodes(S.center, v[0], v[1], lam)

    # sonic point: solution analytic in xi - 1, normalised by 1/Gamma(-kappa)
    def kappa(self, lam):
        M = self.M; al, q = M.al, M.q; P, Q = M.sP, M.sQ
        sh = (q - 1) + M.qshift; cp = M.coupling
        C22 = sh - (1 + al) * Q[1] / 2 - cp * al * Q[0]
        C21 = -(1 - al) * Q[1] / 2 + cp * al * P[0]
        b1 = q + ((1 - al) * P[1] + (1 + al) * Q[1]) / 2
        return (C22 - lam) / b1, C21, b1

    def sonic_linear(self, lam):
        M = self.M; K = M.K; al, q = M.al, M.q; P, Q = M.sP, M.sQ
        Pd = [(m + 1) * P[m + 1] for m in range(K)]; Qd = [(m + 1) * Q[m + 1] for m in range(K)]
        a = [((1 + al) * P[j] + (1 - al) * Q[j]) / 2 + (q if j in (0, 1) else 0) for j in range(K + 1)]
        b = [((1 - al) * P[j] + (1 + al) * Q[j]) / 2 + (q if j in (0, 1) else 0) for j in range(K + 1)]
        sh = (q - 1) + M.qshift - lam; cp = M.coupling
        kap, C21, b1 = self.kappa(lam)
        Pt = [acb(0)] * (K + 2); Qt = [acb(0)] * (K + 2)
        Pt[0] = (-kap).rgamma().mid(); Qt[0] = (C21 * (1 - kap).rgamma() / b1).mid()

        def xiX(f, m):
            return f(m) + (f(m - 1) if m >= 1 else 0)

        def res(mp_, mq):
            def aPt(m, A, T):
                if m < 0:
                    return acb(0)
                return sum((A[j] * (m - j + 1) * T[m - j + 1] for j in range(m + 1)), acb(0))

            def X(m):
                return sh * Pt[m] - sum((((1 + al) * Pt[i] + (1 - al) * Qt[i]) * Pd[m - i] for i in range(m + 1)), acb(0)) / 2

            def Y(m):
                return sh * Qt[m] - sum((((1 - al) * Pt[i] + (1 + al) * Qt[i]) * Qd[m - i] for i in range(m + 1)), acb(0)) / 2

            def cpl(m):
                return sum((P[j] * Pt[m - j] - Q[j] * Qt[m - j] for j in range(m + 1)), acb(0))
            lp = aPt(mp_, a, Pt) + aPt(mp_ - 1, a, Pt) - xiX(X, mp_) + cp * al * cpl(mp_)
            lq = aPt(mq, b, Qt) + aPt(mq - 1, b, Qt) - xiX(Y, mq) - cp * al * cpl(mq)
            return lp, lq
        self.sonic_res0 = res(0, 0)[1]
        for k in range(1, K):
            Pt[k], Qt[k] = solve_step(Pt, Qt, k, lambda k=k: res(k - 1, k))
        return Pt, Qt

    def sonic_value(self, lam):
        S = self.S; K = self.M.K
        Pt, Qt = self.sonic_linear(lam)
        v = horner_at(Pt[:K], -S.delta).mid(), horner_at(Qt[:K], -S.delta).mid()
        self.tail_s = max(abs(Pt[K - 1] * S.delta**(K - 1)), abs(Qt[K - 1] * S.delta**(K - 1)))
        return step_nodes(S.sonic_nodes, v[0], v[1], lam)

    def E(self, lam, detail=False):
        lam = acb(lam)
        pc, qc = self.center_value(lam)
        ps, qs = self.sonic_value(lam)
        e = pc * qs - qc * ps
        if detail:
            return e, abs(pc * qs) + abs(qc * ps), (pc, qc), (ps, qs)
        return e
