"""E_l(lam) for the polar (acoustic) sector, l >= 1, of the linearised self-similar Euler equations about HARMONY's
gamma-law profile. Equations derived and checked in euler_nonradial_derive.py. Reuses the profile and the Taylor meshes of
euler_radial_E.py (Model, Setup) unchanged.

Unknowns Pt = A + St, Qt = A - St, B (A radial velocity, B gradient part of the velocity, St sound-speed perturbation);
q = 1/r_shoot, al = (gamma-1)/2, L = l(l+1), P = U + S, Q = U - S, a = q xi + U + al S, b = q xi + U - al S, m = q xi + U:
  a Pt' = (q-1-lam) Pt - ((1+al) Pt + (1-al) Qt) P'/2 - al (P Pt - Q Qt)/xi + L al S B/xi
  b Qt' = (q-1-lam) Qt - ((1-al) Pt + (1+al) Qt) Q'/2 + al (P Pt - Q Qt)/xi - L al S B/xi
  m B'  = (q-1-lam) B - (U/xi) B - al S (Pt - Qt)/(2 xi)
Singular points: the centre (exponents: St ~ xi^l regular, xi^-(l+1), and the vorticity family A, B ~ xi^e,
e = -(lam+1-q+v0)/(q+v0)), the sonic point b = 0 (one smooth 2-dimensional space and one (1-xi)^kappa solution; kappa(lam)
is the radial one), m = 0 only at xi = 0.
E_l(lam) = det[ V_c, V_1, V_2 ](xi_m) / Gamma(-kappa(lam)):
  V_c  the solution regular at the centre (A, B ~ xi^(l-1), St ~ xi^l, A(0)-coefficient 1; Frobenius in (A, St, B)),
  V_1, V_2  the smooth solutions at the sonic point with data (Pt, B)(xi = 1) = (1, 0) and (0, 1).
At kappa = n (0, 1, 2, ...) V_1 and V_2 have poles with the same residue direction, their wedge a simple pole, which 1/Gamma(-kappa)
cancels: E is entire and its zeros are the eigenvalues (the continued centre solution is smooth through the sonic point).
Mutations (linear operator only; profile unchanged): L (L x 1.05), coupling (the B-St term of the m B' equation x -1),
lamshift (q-1 -> q-1+0.01 in the operator).
"""
import sys, os
from flint import arb, acb, acb_mat, ctx
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import euler_radial_E as E0
from euler_radial_E import horner_at, recip, cprod


def model_mutate(mut):
    """the radial Model only knows 'lamshift'; the other mutations live in Polar"""
    return 'lamshift' if mut == 'lamshift' else ''


class Polar:
    def __init__(self, S, ell, mutate='', Lreal=None):
        # Lreal: a non-integer L = l (l + 1), to follow a root in l (diagnostic only; the counts use integer l)
        self.S = S; self.M = S.M; self.ell = ell; self.mut = mutate; self.Lreal = Lreal is not None
        self.L = Lreal if Lreal is not None else ell * (ell + 1)
        self.Lm = arb('1.05') if mutate == 'L' else arb(1)
        self.cp = arb(-1) if mutate == 'coupling' else arb(1)
        self.rad = E0.Radial(S)
        M = self.M; K = M.K; al, q = M.al, M.q
        self.Lal = self.Lm * self.L * al
        # regular exponent: s (s + 1) = cp Lm L (an integer l unless mutated), St ~ xi^s, A, B ~ xi^(s-1)
        disc = acb(1 + 4 * self.cp * self.Lm * self.L)
        self.s_reg = ((-1 + disc.sqrt()) / 2).mid()
        # centre profile series (cached on S by Radial.center_linear)
        P, Q = M.center_profile(S.S0)
        S.cP, S.cQ = P, Q
        self.cU = [(P[k] + Q[k]) / 2 for k in range(K + 1)]
        self.cS = [(P[k] - Q[k]) / 2 for k in range(K + 1)]
        # sonic profile series
        sP, sQ = M.sP, M.sQ
        self.Pd = [(j + 1) * sP[j + 1] for j in range(K)]; self.Qd = [(j + 1) * sQ[j + 1] for j in range(K)]
        qq = lambda j: q if j in (0, 1) else 0
        self.sa = [((1 + al) * sP[j] + (1 - al) * sQ[j]) / 2 + qq(j) for j in range(K + 1)]
        self.sb = [((1 - al) * sP[j] + (1 + al) * sQ[j]) / 2 + qq(j) for j in range(K + 1)]
        self.sm = [(sP[j] + sQ[j]) / 2 + qq(j) for j in range(K + 1)]
        self.sS = [(sP[j] - sQ[j]) / 2 for j in range(K + 1)]
        self.sU = [(sP[j] + sQ[j]) / 2 for j in range(K + 1)]
        self.pol = {}; self.pol_radius = {}          # per instance: the nodes are shared by every l
        for nd in S.center + S.sonic_nodes:
            self._attach(nd)

    # ---- node series of the extra (B) couplings --------------------------------------------------------------
    def _attach(self, nd):
        M = self.M; al, q = M.al, M.q; n = nd.n; xi0 = nd.xi
        g = [(-1)**k / xi0**(k + 1) for k in range(n)]
        Ss = [(nd.P[k] - nd.Q[k]) / 2 for k in range(n)]
        Us = [(nd.P[k] + nd.Q[k]) / 2 for k in range(n)]
        Sg = cprod(Ss, g, n); Ug = cprod(Us, g, n)
        ms = [Us[k] + (q * xi0 if k == 0 else (q if k == 1 else 0)) for k in range(n)]
        im = recip(ms, n)
        sh = (q - 1) + M.qshift
        C13 = [self.Lal * Sg[k] for k in range(n)]
        C23 = [-c for c in C13]
        C31 = [-self.cp * al / 2 * Sg[k] for k in range(n)]
        C32 = [self.cp * al / 2 * Sg[k] for k in range(n)]
        C33 = [-Ug[k] for k in range(n)]; C33[0] += sh
        pl = dict(M13=cprod(nd.N1, C13, n), M23=cprod(nd.N2, C23, n), M31=cprod(im, C31, n),
                  M32=cprod(im, C32, n), M33=cprod(im, C33, n), N3=im)
        self.pol[id(nd)] = pl
        self.pol_radius[id(nd)] = E0.radius_est([pl['M13'], pl['M23'], pl['M31'], pl['M32'], pl['M33'], im], n)

    # ---- Taylor stepping of the 3-vector ----------------------------------------------------------------------
    @staticmethod
    def taylor_step3(nd, pl, lam, V):
        n = nd.n
        D11 = [nd.M11[j] - lam * nd.N1[j] for j in range(n)]
        D22 = [nd.M22[j] - lam * nd.N2[j] for j in range(n)]
        D33 = [pl['M33'][j] - lam * pl['N3'][j] for j in range(n)]
        M12, M21, M13, M23, M31, M32 = nd.M12, nd.M21, pl['M13'], pl['M23'], pl['M31'], pl['M32']
        A = [V[0]]; B = [V[1]]; C = [V[2]]
        for k in range(n - 1):
            sP = sQ = sB = acb(0)
            for j in range(k + 1):
                a_, b_, c_ = A[k - j], B[k - j], C[k - j]
                sP += D11[j] * a_ + M12[j] * b_ + M13[j] * c_
                sQ += M21[j] * a_ + D22[j] * b_ + M23[j] * c_
                sB += M31[j] * a_ + M32[j] * b_ + D33[j] * c_
            A.append(sP / (k + 1)); B.append(sQ / (k + 1)); C.append(sB / (k + 1))
        return horner_at(A, nd.h).mid(), horner_at(B, nd.h).mid(), horner_at(C, nd.h).mid()

    def step_nodes3(self, nodes, V, lam):
        for nd in nodes[:-1]:
            V = self.taylor_step3(nd, self.pol[id(nd)], lam, V)
        return V

    # ---- centre-regular solution -------------------------------------------------------------------------------
    def center_series(self, lam):
        """(alpha_j, sigma_j, beta_j) with A = xi^s0 sum alpha_j xi^j, St = xi^s0 sum sigma_j xi^j (sigma_0 = 0), B likewise."""
        M = self.M; K = M.K; al, q = M.al, M.q
        Us, Ss = self.cU, self.cS
        u = [Us[k + 1] for k in range(K)]
        Up = [(k + 1) * Us[k + 1] for k in range(K)]
        Sp = [(k + 1) * Ss[k + 1] for k in range(K)]
        mu = [q + u[0]] + u[1:]
        s0 = self.s_reg - 1
        sig = acb(lam) - (q - 1) - M.qshift
        cp, Lm, L = self.cp, self.Lm, self.L
        N = K - 1
        Aa = [acb(0)] * (N + 2); Sg = [acb(0)] * (N + 2); Bb = [acb(0)] * (N + 2)

        def R(j):
            r1 = sig * Aa[j]
            r1 += sum((mu[i] * (s0 + j - i) * Aa[j - i] + Up[i] * Aa[j - i] for i in range(j + 1)), acb(0))
            r1 += al * sum((Ss[i] * (s0 + j + 1 - i) * Sg[j + 1 - i] for i in range(j + 2)), acb(0))
            r1 += al * sum((Sp[i] * Sg[j - i] for i in range(j + 1)), acb(0))
            r2 = acb(0)
            if j >= 1:
                r2 += sig * Sg[j - 1]
                r2 += sum((mu[i] * (s0 + j - 1 - i) * Sg[j - 1 - i] + Sp[i] * Aa[j - 1 - i]
                           + al * (Up[i] + 2 * u[i]) * Sg[j - 1 - i] for i in range(j)), acb(0))
            r2 += al * sum((Ss[i] * ((s0 + j - i) + 2) * Aa[j - i] for i in range(j + 1)), acb(0))
            r2 -= al * Lm * L * sum((Ss[i] * Bb[j - i] for i in range(j + 1)), acb(0))
            r3 = sig * Bb[j]
            r3 += sum((mu[i] * (s0 + j - i) * Bb[j - i] + u[i] * Bb[j - i] for i in range(j + 1)), acb(0))
            r3 += cp * al * sum((Ss[i] * Sg[j + 1 - i] for i in range(j + 2)), acb(0))
            return r1, r2, r3
        # order 0: alpha_0 = 1; beta_0 from the continuity equation; sigma_1 from the B equation
        Aa[0] = acb(1)
        Bb[0] = (s0 + 2) / (Lm * L)
        Sg[1] = -(sig + mu[0] * s0 + u[0]) * Bb[0] / (cp * al * Ss[0])
        self.centre_lead_resid = max(abs(x) for x in R(0))
        for j in range(1, N):
            r = R(j)                       # unknowns (alpha_j, beta_j, sigma_{j+1}) are zero in the arrays: the known part
            d1 = sig + mu[0] * (s0 + j) + Up[0]; e1 = al * Ss[0] * (s0 + j + 1)
            f2 = al * Ss[0] * (s0 + j + 2); g2 = -al * Lm * L * Ss[0]
            d3 = sig + mu[0] * (s0 + j) + u[0]; e3 = cp * al * Ss[0]
            Mx = acb_mat(3, 3, [d1, 0, e1, f2, g2, 0, 0, d3, e3])
            sol = Mx.solve(acb_mat(3, 1, [-r[0], -r[1], -r[2]]))
            Aa[j] = sol[0, 0].mid(); Bb[j] = sol[1, 0].mid(); Sg[j + 1] = sol[2, 0].mid()
        return Aa[:N], Sg[:N + 1], Bb[:N], s0

    def center_value(self, lam):
        S = self.S
        Aa, Sg, Bb, s0 = self.center_series(lam)
        xc = S.xi_c
        pw = acb(xc)**s0 if (self.mut in ('L', 'coupling') or self.Lreal) else acb(xc)**(self.ell - 1)
        A = horner_at(Aa, xc) * pw; St = horner_at(Sg[:len(Aa)], xc) * pw; B = horner_at(Bb, xc) * pw
        self.tail_c = max(abs(Aa[-1] * xc**len(Aa)), abs(Bb[-1] * xc**len(Aa)))
        V = ((A + St).mid(), (A - St).mid(), B.mid())
        return self.step_nodes3(S.center, V, lam)

    # ---- sonic point: the 2-dimensional smooth space ---------------------------------------------------------------
    def _res(self, Pt, Qt, Bt, which, m, lam):
        """residual of the P (0), Q (1) or B (2) equation, times xi, at order m, about xi = 1."""
        M = self.M; al, q = M.al, M.q
        sP, sQ = M.sP, M.sQ
        sh = (q - 1) + M.qshift - lam
        Lal = self.Lal; cp = self.cp

        def aT(mm, A, T):
            if mm < 0:
                return acb(0)
            return sum((A[j] * (mm - j + 1) * T[mm - j + 1] for j in range(mm + 1)), acb(0))

        def cpl(mm):
            return sum((sP[j] * Pt[mm - j] - sQ[j] * Qt[mm - j] for j in range(mm + 1)), acb(0))

        def SB(mm):
            return sum((self.sS[i] * Bt[mm - i] for i in range(mm + 1)), acb(0))
        if which == 0:
            def X(mm):
                return sh * Pt[mm] - sum((((1 + al) * Pt[i] + (1 - al) * Qt[i]) * self.Pd[mm - i] for i in range(mm + 1)), acb(0)) / 2
            xiX = X(m) + (X(m - 1) if m >= 1 else 0)
            return aT(m, self.sa, Pt) + aT(m - 1, self.sa, Pt) - xiX + al * cpl(m) - Lal * SB(m)
        if which == 1:
            def Y(mm):
                return sh * Qt[mm] - sum((((1 - al) * Pt[i] + (1 + al) * Qt[i]) * self.Qd[mm - i] for i in range(mm + 1)), acb(0)) / 2
            xiY = Y(m) + (Y(m - 1) if m >= 1 else 0)
            return aT(m, self.sb, Qt) + aT(m - 1, self.sb, Qt) - xiY - al * cpl(m) + Lal * SB(m)
        xiZ = sh * Bt[m] + (sh * Bt[m - 1] if m >= 1 else 0)
        UB = sum((self.sU[i] * Bt[m - i] for i in range(m + 1)), acb(0))
        SPQ = sum((self.sS[i] * (Pt[m - i] - Qt[m - i]) for i in range(m + 1)), acb(0))
        return aT(m, self.sm, Bt) + aT(m - 1, self.sm, Bt) - xiZ + UB + cp * al / 2 * SPQ

    def sonic_series(self, lam, data):
        """smooth solution with (Pt_0, B_0) = data; returns the three coefficient lists (unnormalised)."""
        M = self.M; K = M.K
        Pt = [acb(0)] * (K + 2); Qt = [acb(0)] * (K + 2); Bt = [acb(0)] * (K + 2)
        Pt[0] = acb(data[0]); Bt[0] = acb(data[1])
        # order 0 of the Q equation fixes Qt_0: r0 + c Qt_0 = 0 (c = -b_1 kappa)
        r0 = self._res(Pt, Qt, Bt, 1, 0, lam)
        Qt[0] = acb(1)
        r1 = self._res(Pt, Qt, Bt, 1, 0, lam)
        Qt[0] = (-r0 / (r1 - r0)).mid()
        sb1 = self.sb[1]; sb0 = self.sb[0]; sm0 = self.sm[0]; sa0 = self.sa[0]
        kap = self.rad.kappa(lam)[0]
        for k in range(1, K):
            Pt[k] = (-self._res(Pt, Qt, Bt, 0, k - 1, lam) / (sa0 * k)).mid()
            Bt[k] = (-self._res(Pt, Qt, Bt, 2, k - 1, lam) / (sm0 * k)).mid()
            rq = self._res(Pt, Qt, Bt, 1, k, lam)
            c = sb1 * (k - kap) + sb0 * k
            Qt[k] = (-rq / c).mid()
        return Pt, Qt, Bt

    def sonic_value(self, lam, data):
        S = self.S; K = self.M.K
        Pt, Qt, Bt = self.sonic_series(lam, data)
        d = -S.delta
        V = (horner_at(Pt[:K], d).mid(), horner_at(Qt[:K], d).mid(), horner_at(Bt[:K], d).mid())
        self.tail_s = max(abs(Pt[K - 1] * S.delta**(K - 1)), abs(Qt[K - 1] * S.delta**(K - 1)), abs(Bt[K - 1] * S.delta**(K - 1)))
        return self.step_nodes3(S.sonic_nodes, V, lam)

    # ---- E ---------------------------------------------------------------------------------------------------------------
    def E(self, lam, detail=False):
        lam = acb(lam)
        Vc = self.center_value(lam)
        V1 = self.sonic_value(lam, (1, 0))
        V2 = self.sonic_value(lam, (0, 1))
        kap = self.rad.kappa(lam)[0]
        det = acb_mat(3, 3, [Vc[0], V1[0], V2[0], Vc[1], V1[1], V2[1], Vc[2], V1[2], V2[2]]).det()
        e = det * (-kap).rgamma()
        if detail:
            return e, (Vc, V1, V2)
        return e
