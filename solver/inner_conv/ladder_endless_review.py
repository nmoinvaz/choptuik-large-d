#!/usr/bin/env python3
"""Independent review checks for proof/LADDER_ENDLESS.md (#1326).  Shares no code with ladder_endless.py.

The reduced system (1.2) of the note, in the unknowns (u, v, N, C), is solved here in ball arithmetic (python-flint acb):

    4 S^2 C u' = w^2 C^2 (u-1) + 4 S^2 N u^2 v - 2 S C (u + i w u^2)
    4 S^2 C v' = w^2 C^2 (v-1) + 4 S^2 N v^2 u - 2 S C (v - i w v^2)
    2 S N' = i w N (u - v),   C' = 2 N u v,   center (1, 1, xi, 1).

D(xi, w) is computed two ways: dval (Taylor steps around S = 0 from S = -rho to S = +rho, difference of the two half circles, divided by the
slow-flow phase) and dlarge (large-order growth of the formal series, the Stokes constant of the Borel singularity at w^2/4).

    derive              sympy: the residuals of (1.1), (1.2) and (4.1) against Phi_s = Phi_ll, c_s = |Phi_l|^2 c      [--mutate=eq]
    dtest               D by both methods; the known zero; D* = -conj D; the closed form at xi = 0                  [--mutate=sign]
    consts [c1 c2 c4 c5 c6] the constants of section 3 recomputed with mpmath                                         [--mutate=c1..c6]
    levels              the loops of Re psi (flood fill on a polar grid) against V at seven e                          [--mutate=levels]
    a2 OUTCSV           ln|D|, arg D at xi = 2.1 and 2.1 - 0.05 i against Q_-                                       [--mutate=q]
    a3 OUTCSV           ln|D|/w^2 at three complex xi against V                                                      [--mutate=v]
    count OUTCSV        winding of D on 0 <= xi <= 2.1, w from 1.5 to 6 (zeros with their index)                     [--mutate=edge, coarse]
    cont                the analytic solution at the first zero continued from S = 0.05 to S = 60                     [--mutate=off]
Each check exits 1 when it fails.  An 80-bit longdouble is not needed.
"""

import cmath
import math
import os
import sys

import mpmath as mp

from flint import acb, acb_mat, arb, ctx

OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate")
VERB = OPT.get("verbose") not in (None, "0")
NOCORR = OPT.get("nocorr") is not None


def report(name, ok, text):
    print(("PASS " if ok else "FAIL ") + name + ": " + text, flush=True)
    return ok


# ---------------------------------------------------------------- the reduced system


class Sys:
    """Taylor-series stepper for (u, v, N, C) in S, for fixed omega and xi (acb, complex allowed)."""

    def __init__(self, w, xi):
        self.w = acb(w)
        self.xi = acb(xi)
        self.iw = acb(0, 1) * self.w
        self.w2 = self.w * self.w
        if MUT == "sign":
            self.iw = -self.iw

    def taylor(self, Sc, y0, K):
        """coefficients y[j][k], j = 0..3 for u, v, N, C, around S = Sc, orders 0..K"""
        w2, iw = self.w2, self.iw
        Sc = acb(Sc)
        S2 = Sc * Sc
        zero = acb(0)
        u = [y0[0]]
        v = [y0[1]]
        N = [y0[2]]
        C = [y0[3]]
        CC = [C[0] * C[0]]
        UU = [u[0] * u[0]]
        VV = [v[0] * v[0]]
        UUV = [UU[0] * v[0]]
        VVU = [VV[0] * u[0]]
        NUUV = [N[0] * UUV[0]]
        NVVU = [N[0] * VVU[0]]
        UV = [u[0] * v[0]]
        NUV = [N[0] * UV[0]]
        CQU = [C[0] * (u[0] + iw * UU[0])]
        CQV = [C[0] * (v[0] - iw * VV[0])]
        CCu = [CC[0] * (u[0] - 1)]
        CCv = [CC[0] * (v[0] - 1)]
        UmV = [u[0] - v[0]]
        NUmV = [N[0] * UmV[0]]
        for k in range(K):
            # solve for y_{k+1} from order k of the equations
            def conv(A, B, kk=k):
                s = zero
                for i in range(kk + 1):
                    s += A[i] * B[kk - i]
                return s

            def sh(X, kk, p):  # coefficient kk of S^p * X (p=1 or 2)
                if p == 1:
                    r = Sc * X[kk]
                    if kk >= 1:
                        r += X[kk - 1]
                    return r
                r = S2 * X[kk]
                if kk >= 1:
                    r += 2 * Sc * X[kk - 1]
                if kk >= 2:
                    r += X[kk - 2]
                return r

            # known part of [S^2 C u']_k : sum_{i+j=k, j<k} ... handled via Cd = C * u' with u'_k unknown
            def cup(U, kk=k):  # [C u']_kk without the unknown u_{kk+1}: terms with j+1<=kk, i.e. j<kk
                s = zero
                for j in range(kk):
                    s += C[kk - j] * (j + 1) * U[j + 1]
                return s

            # S^2 C u' coefficient k: S2*[Cu']_k + 2 Sc [Cu']_{k-1} + [Cu']_{k-2}, [Cu']_k = known + C0 (k+1) u_{k+1}
            def cup_full(U, kk):  # needs u up to kk+1; used for lower kk with everything known
                s = zero
                for j in range(kk + 1):
                    s += C[kk - j] * (j + 1) * U[j + 1]
                return s

            def s2cup_known(U):
                r = S2 * cup(U)
                if k >= 1:
                    r += 2 * Sc * cup_full(U, k - 1)
                if k >= 2:
                    r += cup_full(U, k - 2)
                return r

            den = 4 * S2 * C[0] * (k + 1)
            Ru = w2 * CCu[k] + 4 * sh(NUUV, k, 2) - 2 * sh(CQU, k, 1) - 4 * s2cup_known(u)
            Rv = w2 * CCv[k] + 4 * sh(NVVU, k, 2) - 2 * sh(CQV, k, 1) - 4 * s2cup_known(v)
            u.append((Ru / den).mid())
            v.append((Rv / den).mid())
            # N: 2 [S N']_k = iw [N (u-v)]_k, with N' coefficient k = (k+1) N_{k+1}
            rhs = iw * NUmV[k] - 2 * k * N[k]
            N.append((rhs / (2 * Sc * (k + 1))).mid())
            C.append((2 * NUV[k] / (k + 1)).mid())
            # extend the products to index k+1
            m = k + 1
            CC.append(conv(C, C, m))
            UU.append(conv(u, u, m))
            VV.append(conv(v, v, m))
            UUV.append(conv(UU, v, m))
            VVU.append(conv(VV, u, m))
            NUUV.append(conv(N, UUV, m))
            NVVU.append(conv(N, VVU, m))
            UV.append(conv(u, v, m))
            NUV.append(conv(N, UV, m))
            qu = [u[i] + iw * UU[i] for i in range(m + 1)]
            qv = [v[i] - iw * VV[i] for i in range(m + 1)]
            CQU.append(conv(C, qu, m))
            CQV.append(conv(C, qv, m))
            um1 = [u[i] - (1 if i == 0 else 0) for i in range(m + 1)]
            vm1 = [v[i] - (1 if i == 0 else 0) for i in range(m + 1)]
            CCu.append(conv(CC, um1, m))
            CCv.append(conv(CC, vm1, m))
            UmV.append(u[m] - v[m])
            NUmV.append(conv(N, UmV, m))
        return [u, v, N, C]

    def step(self, Sc, y0, K, eps):
        """one Taylor step; returns (h_max, series).  h chosen so that the last terms are below eps"""
        ser = self.taylor(Sc, y0, K)
        hmax = None
        le = eps
        for comp in ser:
            for k in range(K - 4, K + 1):
                a = abs(comp[k].mid())
                if a > 0:
                    la = float(a.log().mid())
                    hk = math.exp((le - la) / k)
                    hmax = hk if hmax is None else min(hmax, hk)
        return hmax, ser

    @staticmethod
    def evalser(ser, h):
        h = acb(h)
        out = []
        for comp in ser:
            r = comp[-1]
            for c in reversed(comp[:-1]):
                r = r * h + c
            out.append(r.mid())
        return out

    def arc(self, rho, y0, ph0, ph1, K, eps_bits, maxfrac=0.3):
        """along S = rho exp(i pi phi), phi from ph0 to ph1 (exact: -1, 0 or 1); returns end state and the step count"""
        eps = -eps_bits * math.log(2)
        rho = acb(rho)
        rho_f = float(rho.real.mid())
        ph = arb(ph0)
        end = arb(ph1)
        y = y0
        n = 0
        sgn = 1 if ph1 > ph0 else -1

        def Sat(p):
            return rho * acb(p).exp_pi_i()

        while sgn * float(end - ph) > 1e-13:
            Sc = Sat(ph)
            hm, ser = self.step(Sc, y, K, eps)
            dph = min(hm, maxfrac * rho_f) / (math.pi * rho_f)
            if dph >= sgn * float(end - ph):
                phn = end
            else:
                phn = ph + sgn * arb(dph).mid()
            Sn = Sat(phn)
            y = self.evalser(ser, Sn - Sc)
            ph = phn
            n += 1
            if VERB:
                print("  step", n, "phi", round(float(ph), 4), "h", hm, [round(float(abs(c).mid()), 4) for c in y], flush=True)
        return y, n


    def line(self, S0, S1, y0, K, eps_bits, maxfrac=0.3, every=0):
        """along real S from S0 to S1 (S0 > 0); returns the end state, the number of steps and the first S where the step collapsed"""
        eps = -eps_bits * math.log(2)
        S = acb(S0)
        y = y0
        n = 0
        while float(S1 - S.real) > 1e-13 * float(S1):
            hm, ser = self.step(S, y, K, eps)
            h = min(hm, maxfrac * float(S.real), float(S1 - S.real))
            if h < 1e-12 * float(S.real):
                return y, n, float(S.real)
            Sn = S + h if h < float(S1 - S.real) else acb(S1)
            y = self.evalser(ser, Sn - S)
            S = Sn
            n += 1
            if every and n % every == 0:
                print("  S %.4f" % float(S.real), [float(abs(c).mid()) for c in y], flush=True)
        return y, n, None


def series0(sysm, K):
    """formal series at S = 0: coefficients of u, v, N, C (orders 0..K)"""
    w2, iw = sysm.w2, sysm.iw
    zero = acb(0)
    u = [acb(1)]
    v = [acb(1)]
    N = [sysm.xi]
    C = [acb(1)]
    CC = [acb(1)]
    UU = [acb(1)]
    VV = [acb(1)]
    UUV = [acb(1)]
    VVU = [acb(1)]
    NUUV = [N[0]]
    NVVU = [N[0]]
    UV = [acb(1)]
    NUV = [N[0]]
    CQU = [1 + iw]
    CQV = [1 - iw]
    CCu = [zero]
    CCv = [zero]
    UmV = [zero]
    NUmV = [zero]
    for k in range(K):
        m = k + 1

        def conv(A, B, kk):
            s = zero
            for i in range(kk + 1):
                s += A[i] * B[kk - i]
            return s

        # order m of: w2 CC (u-1) + 4 S^2 N u^2 v - 2 S C (u + iw u^2) - 4 S^2 C u' = 0
        # S^k coefficient m: w2 [CC (u-1)]_m + 4 [N u^2 v]_{m-2} - 2 [C q]_{m-1} - 4 [C u']_{m-2}
        # unknown u_m appears in w2 C0^2 u_m only ([CC (u-1)]_m = u_m + known)
        # compute with u_m = 0 provisionally
        u.append(zero)
        v.append(zero)
        N.append(zero)
        C.append(2 * NUV[k] / m)
        CC.append(conv(C, C, m))
        um1 = [u[i] - (1 if i == 0 else 0) for i in range(m + 1)]
        vm1 = [v[i] - (1 if i == 0 else 0) for i in range(m + 1)]
        CCu_m = conv(CC, um1, m)
        CCv_m = conv(CC, vm1, m)
        if m >= 2:
            cu = zero
            cv = zero
            for j in range(m - 1):  # [C u']_{m-2} = sum_j C_{m-2-j} (j+1) u_{j+1}
                cu += C[m - 2 - j] * (j + 1) * u[j + 1]
                cv += C[m - 2 - j] * (j + 1) * v[j + 1]
            tu = 4 * NUUV[m - 2] - 4 * cu
            tv = 4 * NVVU[m - 2] - 4 * cv
        else:
            tu = tv = zero
        Ru = w2 * CCu_m + tu - 2 * CQU[m - 1]
        Rv = w2 * CCv_m + tv - 2 * CQV[m - 1]
        u[m] = -Ru / w2
        v[m] = -Rv / w2
        # N: 2 m N_m = iw [N (u-v)]_m ; [N(u-v)]_m = N_0 (u_m - v_m) + sum_{j<m} N_{m-j} (u-v)_j
        UmV.append(u[m] - v[m])
        s = N[0] * UmV[m]
        for j in range(1, m + 1):
            s += N[j] * UmV[m - j] if j < m else zero
        # the term j = m has (u-v)_0 = 0, so the sum above is complete with N_m unknown but multiplied by 0
        N[m] = iw * s / (2 * m)
        NUmV.append(conv(N, UmV, m))
        UU.append(conv(u, u, m))
        VV.append(conv(v, v, m))
        UUV.append(conv(UU, v, m))
        VVU.append(conv(VV, u, m))
        NUUV.append(conv(N, UUV, m))
        NVVU.append(conv(N, VVU, m))
        UV.append(conv(u, v, m))
        NUV.append(conv(N, UV, m))
        qu = [u[i] + iw * UU[i] for i in range(m + 1)]
        qv = [v[i] - iw * VV[i] for i in range(m + 1)]
        CQU.append(conv(C, qu, m))
        CQV.append(conv(C, qv, m))
    return [u, v, N, C]


def dlarge(w, xi, K=300, J=6, prec=500, kfirst=None):
    """D from the large-order growth of the formal series of u (resurgence).  With a = w^2/4,
    beta_1 = (x-1)/2 - i w, beta_2 = (x-1)/2 + i w, x = xi w^2:
        u_k = sum_j [A_j G(k-beta_1-j) a^(beta_1+j-k) + B_j G(k-beta_2-j) a^(beta_2+j-k)],  G = Gamma,
    solved for the A_j, B_j on 2J+2 values of k; D = s * 2 pi i A_0 a^(-beta_1) with the sign s fixed once by dval.
    Returns (D_without_sign, spread between J and J-1)."""
    old = ctx.prec
    ctx.prec = prec
    try:
        sy = Sys(w, xi)
        ser = series0(sy, K)
        u = ser[0]
        if min(u[K].rel_accuracy_bits(), u[K // 2].rel_accuracy_bits()) < 60:
            raise ArithmeticError("series of u has %d accurate bits at order %d" % (u[K].rel_accuracy_bits(), K))
        a = acb(w) ** 2 / 4
        x = acb(xi) * w * w
        b1 = (x - 1) / 2 - acb(0, 1) * w
        b2 = (x - 1) / 2 + acb(0, 1) * w
        res = []
        for JJ in (J - 1, J):
            n = 2 * JJ + 2
            k0 = kfirst or K // 2
            ks = [K - (n - 1 - i) * ((K - k0) // (n - 1)) for i in range(n)]
            M = acb_mat(n, n)
            rhs = acb_mat(n, 1)
            for r, k in enumerate(ks):
                for j in range(JJ + 1):
                    M[r, 2 * j] = (acb(k) - b1 - j).gamma() * a ** (b1 + j - k)
                    M[r, 2 * j + 1] = (acb(k) - b2 - j).gamma() * a ** (b2 + j - k)
                rhs[r, 0] = u[k]
            sol = M.solve(rhs)
            res.append(2 * acb.pi() * acb(0, 1) * sol[0, 0])
        return res[1], abs(res[1] - res[0])
    finally:
        ctx.prec = old


def dlarge_both(w, xi, K=300, J=8, prec=700):
    """D and D* from the growth of the series of u and of v (the second amplitude is the coefficient of
    the other Gamma-ratio, beta_2); returns (D, D*, relative spread of D between J and J-1)"""
    old = ctx.prec
    ctx.prec = prec
    try:
        sy = Sys(w, xi)
        ser = series0(sy, K)
        a = acb(w) ** 2 / 4
        x = acb(xi) * w * w
        b1 = (x - 1) / 2 - acb(0, 1) * w
        b2 = (x - 1) / 2 + acb(0, 1) * w
        out = {}
        for name, comp in (("u", ser[0]), ("v", ser[1])):
            res = []
            for JJ in (J - 1, J):
                n = 2 * JJ + 2
                k0 = K // 2
                ks = [K - (n - 1 - i) * ((K - k0) // (n - 1)) for i in range(n)]
                M = acb_mat(n, n)
                rhs = acb_mat(n, 1)
                for r, k in enumerate(ks):
                    for j in range(JJ + 1):
                        M[r, 2 * j] = (acb(k) - b1 - j).gamma() * a ** (b1 + j - k)
                        M[r, 2 * j + 1] = (acb(k) - b2 - j).gamma() * a ** (b2 + j - k)
                    rhs[r, 0] = comp[k]
                res.append(M.solve(rhs))
            out[name] = res
        D = 2 * acb.pi() * acb(0, 1) * out["u"][1][0, 0]
        D2 = 2 * acb.pi() * acb(0, 1) * out["v"][1][1, 0]
        Dp = 2 * acb.pi() * acb(0, 1) * out["u"][0][0, 0]
        return D, D2, float((abs(D - Dp) / abs(D)).mid())
    finally:
        ctx.prec = old


def dauto(w, xi, J=8, tol=1e-5, kmax=1800):
    """D by dlarge with K raised until the J and J-1 fits agree to tol (relative); the working precision is raised
    when the ball radii of the series say it loses more than it has (about 1.5 bits per order near x = 150).
    Returns (D, K, rel spread)"""
    x = abs(complex(xi)) * w * w
    K = int(120 + 6 * x)
    prec = 700 + K
    while True:
        try:
            D, sp = dlarge(w, xi, K, J, prec=prec)
        except ArithmeticError:
            prec = int(prec * 1.5)
            continue
        rel = float((sp / abs(D)).mid()) if abs(D) > 0 else 1.0
        if rel < tol or K >= (kmax if MUT != "sign" else 300):
            return D, K, rel
        K = int(K * 1.4)
        prec = max(prec, 700 + K)


def cplx(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))


def psi_delta(xi, rho):
    """psi(rho) - [-1/(4 rho) + (xi/2) ln rho], the slow-flow phase of section 3 (mpmath, 30 digits).
    psi = int n dt / (2 (t-e)^2) with n = exp(-N), N' = -N e^N in t, N(e) = xi, t = e + 2 e^-xi S.
    The path is t - e = lam * smax, lam real in (0, 1], smax = 2 e^-xi rho."""
    with mp.workdps(30):
        xi = mp.mpc(xi)
        smax = 2 * mp.e ** (-xi) * rho
        Nf = mp.odefun(lambda lam, N: -N * mp.e ** N * smax, 0, xi)

        def g(lam):
            sv = lam * smax
            return (mp.e ** (-Nf(lam)) - mp.e ** (-xi) - xi * sv) / (2 * sv * sv) * smax

        l0 = mp.mpf("1e-5")
        g0 = -xi * mp.e ** xi / 4
        return g0 * smax * l0 + mp.quad(g, [l0, 0.25, 1])


def bits_needed(w, xi, rho, extra=60):
    """bits below which the Stokes jump E(rho) is lost: its size is exp(-w^2/4rho) rho^(Re(xi) w^2/2)"""
    xr = complex(xi).real
    return int(1.4427 * (w * w / (4 * rho) + max(0.0, xr) * w * w / 2 * math.log(1 / rho)) + extra)


def dval(w, xi, rho, extra=60, kstart=None, verbose=False):
    """Stokes amplitudes at S = rho: returns (D_u, D_v, bits, steps) from u_- - u_+ and v_- - v_+"""
    bits = bits_needed(w, xi, rho, extra)
    old = ctx.prec
    ctx.prec = bits + 60
    try:
        sy = Sys(w, xi)
        Ks = int(1.2 * w * w / 4 / rho) + 6
        ser = series0(sy, Ks)
        S0 = acb(-rho)
        terms = [abs(ser[0][k] * S0 ** k).mid() for k in range(1, Ks + 1)]
        kmin = 1 + min(range(len(terms)), key=lambda k: float(terms[k]))
        if kstart:
            kmin = kstart
        y0 = [sum(c * S0 ** k for k, c in enumerate(comp[:kmin])) for comp in ser]
        Kt = int(0.5 * (bits + 60) * 0.7) + 10
        res = []
        nst = 0
        for a in (1, -1):
            y, n = sy.arc(rho, y0, a, 0, Kt, bits + 40)
            res.append(y)
            nst += n
        S = acb(rho)
        E = (-(acb(w) ** 2) / (4 * S)).exp() * S ** ((acb(xi) * w * w - 1) / 2)
        Sw = S ** acb(0, -w)
        Du = (res[0][0] - res[1][0]) / (E * Sw)
        Dv = (res[0][1] - res[1][1]) / (E / Sw)
        if not NOCORR:
            c = psi_delta(xi, rho)
            f = acb(mp.nstr(mp.re(mp.exp(w * w * c)), 25)) + acb(0, 1) * acb(mp.nstr(mp.im(mp.exp(w * w * c)), 25))
            Du = Du / f
            Dv = Dv / f
        return Du, Dv, bits, nst
    finally:
        ctx.prec = old


# ---------------------------------------------------------------- section 3 functions (mpmath)

mp.mp.dps = 15
RAY = mp.expjpi(mp.mpf("0.35") / mp.pi)


def hval(e, order=1):
    """H(e) = 1/2 int_0^inf e^-N dN / (E1(N) - e) for Im e >= 0, along the ray N = r exp(0.35 i)
    (the pole N = E1^-1(e) has Im N <= 0).  order 2 gives dH/de."""
    e = mp.mpc(e)
    f = lambda r: mp.e ** (-r * RAY) / (mp.e1(r * RAY) - e) ** order * RAY
    return mp.quad(f, [0, 0.05, 0.3, 1, 3, 10, 40]) / 2


def xi_of_e(e, guess):
    return mp.findroot(lambda z: mp.e1(z) - e, mp.mpc(guess))


def ph(xi, T=40):
    """P(xi) = -psi(infinity) and H(e), Q_- = P + H, for Im xi <= 0 (sections 2 and 3)"""
    xi = mp.mpc(xi)
    e = mp.e1(xi)
    Nf = mp.odefun(lambda s, N: -N * mp.e ** N, 0, xi)

    def g(s):
        return (mp.e ** (-Nf(s)) - mp.e ** (-xi) - xi * s) / (2 * s * s)

    s0 = mp.mpf("1e-5")
    I = -xi * mp.e ** xi / 4 * s0 + mp.quad(g, [s0, 0.5, 2, 6, 15, T])
    psiT = -mp.e ** (-xi) / (2 * T) + xi / 2 * mp.log(mp.e ** xi * T / 2) + I
    P = -(psiT + 1 / (2 * T))
    H = hval(e)
    return P, H, P + H, e


def edge_points(r0, r1, y0, y1, n):
    pts = []
    for i in range(n + 1):
        t = i / n
        pts += [(r0 + (r1 - r0) * t, y0), (r0 + (r1 - r0) * t, y1), (r0, y0 + (y1 - y0) * t), (r1, y0 + (y1 - y0) * t)]
    return pts


def C1():
    x0 = mp.findroot(mp.ei, 0.37)
    Ng = mp.odefun(lambda sg, N: 1j * N * mp.e ** N, 0, mp.mpc(-x0, 0))
    taus = [1e-3 * (100 ** (i / 60)) for i in range(61)] + [0.1 + (math.pi - 0.1) * i / 300 for i in range(301)]
    m1 = m2 = 0.0
    mre = 9.0
    for tau in taus:
        N = Ng(mp.pi - tau)
        al = -mp.im(N)
        r = float(-mp.sin(al) / mp.re(N * mp.e ** N))
        m1 = max(m1, r)
        if float(mp.tan(al / 2)) >= 1 / 1.67:
            m2 = max(m2, r)
        mre = min(mre, float(mp.re(N)))
    k = 0.5 if MUT == "c1" else 1.0
    ok = m1 <= 1.6493 * k and m2 <= 0.8291 * k and mre >= -0.3731 / k
    return report("C1", ok, "max -q/q' %.4f (note <= 1.6493), where q >= 1/1.67 %.4f (<= 0.8291), min Re N %.5f (>= -0.3731)" % (m1, m2, mre))


def C4():
    mx = max(float(mp.re(hval(complex(r, y)))) for r, y in edge_points(0.72, 3.9, 0.0, 1.19, 24))
    claim = -0.045 - (0.1 if MUT == "c4" else 0.0)
    return report("C4", mx <= claim, "max Re H on the edge of [0.72, 3.9] x [0, 1.19] = %.4f (note: <= -0.045)" % mx)


def C5():
    m1 = min(float(mp.re(hval(complex(r, y)))) for r, y in edge_points(0.05, 0.313, 0.4, 0.8, 24))
    m2 = min(float(mp.re(hval(complex(r, y)))) for r, y in edge_points(0.03, 0.05, 0.0, 0.8, 24))
    k = 2.0 if MUT == "c5" else 1.0
    ok = m1 >= 0.0134 * k and m2 >= 0.15 * k
    return report("C5", ok, "min Re H on the edge of the first set %.4f (note > 0.0134), of the second %.4f (> 0.15)" % (m1, m2))


def C6():
    r1, r2 = 0.313, 0.72
    slope = -9.0
    for r in [r1 + (r2 - r1) * i / 12 for i in range(13)]:
        for y in [0.4 + 0.4 * j / 8 for j in range(9)]:
            slope = max(slope, float(mp.re(hval(complex(r, y), 2))))
    gain = 9.0
    for j in range(9):
        y = 0.4 + 0.4 * j / 8
        b = mp.findroot(lambda r: mp.re(hval(complex(r, y))), (r1, r2), solver="anderson", tol=1e-9)
        gain = min(gain, float(mp.im(hval(complex(b, y)))))
    delta = 0.0077
    z0 = 0.72
    S = 0.0
    n = 40
    for y0 in (0.45, 0.55):
        h = 2 * 0.411 / n
        for i in range(n):
            for j in range(n):
                r = z0 - 0.411 + (i + 0.5) * h
                y = y0 - 0.411 + (j + 0.5) * h
                if (r - z0) ** 2 + (y - y0) ** 2 < 0.411**2:
                    S += max(0.0, float(mp.re(hval(complex(r, y))))) * h * h
    B = math.pi * 0.411**2
    loss = 25 * (S + delta * B + 0.2 * delta * (r2 - r1))
    c = (gain * (0.0 if MUT == "c6" else 1.0) - loss) / (2 * math.pi)
    ok = slope <= -0.28 and gain >= 0.468 and loss <= 0.147 and c >= 0.0511
    return report("C6", ok, "slope %.3f (note <= -0.280), Im H at b(y) >= %.4f (>= 0.468), integral of w0 on the discs %.5f, loss %.4f (<= 0.147), c >= %.4f (>= 0.0511)" % (slope, gain, S, loss, c))


def consts():
    names = POS[1:] or ["c1", "c2", "c3", "c4", "c5", "c6"]
    ok = True
    for nm in names:
        ok &= {"c1": C1, "c2": c2, "c3": c3, "c4": C4, "c5": C5, "c6": C6}[nm]()
    return ok


# ---------------------------------------------------------------- commands


def derive():
    import sympy as sp

    S, T, w = sp.symbols("S T omega", positive=True)
    s, t = sp.symbols("s t")
    f, g, c = sp.Function("f"), sp.Function("g"), sp.Function("c")
    I = sp.I
    Sx = w**2 * s / t**2
    Phi = (-t) ** (-I * w) * f(Sx)
    Phib = (-t) ** (I * w) * g(Sx)
    cc = c(Sx)
    Pl = sp.diff(Phi, t) / cc
    Pbl = sp.diff(Phib, t) / cc
    eqs = [sp.diff(Phi, s) - sp.diff(Pl, t) / cc, sp.diff(Phib, s) - sp.diff(Pbl, t) / cc, sp.diff(cc, s) - Pl * Pbl * cc]
    Sy = sp.symbols("Sy", positive=True)
    F_, G_, C_, a_, b_ = sp.symbols("f_ g_ C_ a_ b_")
    sgn = -1 if MUT == "eq" else 1
    fp = I * w * (a_ - F_) / (2 * Sy)
    gp = -I * w * (b_ - G_) / (2 * Sy)
    ap = w**2 * C_ / (4 * Sy**2) * (a_ - F_) + a_**2 * b_ / C_ - (1 + sgn * I * w) * a_ / (2 * Sy)
    bp = w**2 * C_ / (4 * Sy**2) * (b_ - G_) + b_**2 * a_ / C_ - (1 - sgn * I * w) * b_ / (2 * Sy)
    Cp = 2 * a_ * b_

    def Dt(e):
        return sp.diff(e, Sy) + sp.diff(e, F_) * fp + sp.diff(e, G_) * gp + sp.diff(e, C_) * Cp + sp.diff(e, a_) * ap + sp.diff(e, b_) * bp

    fS, gS, cS = f(Sy), g(Sy), c(Sy)
    rep2 = {sp.Derivative(fS, (Sy, 2)): Dt(fp), sp.Derivative(gS, (Sy, 2)): Dt(gp)}
    rep1 = {sp.Derivative(fS, Sy): fp, sp.Derivative(gS, Sy): gp, sp.Derivative(cS, Sy): Cp / (2 * sp.sqrt(C_))}
    ok = True
    for k, e in enumerate(eqs):
        e = e.subs(s, Sy * t**2 / w**2).doit().subs(t, -T)
        e = e.subs(rep2).subs(rep1).subs({fS: F_, gS: G_, cS: sp.sqrt(C_)})
        r = sp.simplify(e)
        ok &= r == 0
        print("  PDE", k + 1, "residual", r)
    # (4.1) from (1.2)
    N0, C0, nu, ga, u, v = sp.symbols("N0 C0 nu gamma u v")
    N = N0 * sp.exp(nu)
    C = C0 * sp.exp(ga)
    ww = w
    up = ww**2 * C / (4 * S**2) * (u - 1) + N * u**2 * v / C - (u + I * ww * u**2) / (2 * S)
    Np = I * ww * N * (u - v) / (2 * S)
    Cp2 = 2 * N * u * v
    N0p, C0p = -2 * N0 / C0, 2 * N0
    r0 = 2 * S / (ww * C0)
    G0 = N0 * r0**2
    eta = r0 / ww
    Q = G0 * u * v * sp.exp(nu - ga)
    dtau = lambda e: e * 4 * S**2 / (ww**2 * C0)
    chk = {
        "u_tau": dtau(up) - (sp.exp(ga) * (u - 1) + u * (Q - eta - I * r0 * u)),
        "nu_tau": dtau(Np / N - N0p / N0) - (I * r0 * (u - v) + 2 * r0**2),
        "gamma_tau": dtau(Cp2 / C - C0p / C0) - (2 * Q - 2 * G0),
        "r0_tau": dtau(sp.diff(r0, S) + sp.diff(r0, C0) * C0p) - 2 * r0 * (eta - G0),
    }
    for k, e in chk.items():
        r = sp.simplify(e)
        ok &= r == 0
        print("  (4.1)", k, "residual", r)
    return report("derive", ok, "all residuals zero" if ok else "a residual is not zero")


def dtest():
    ok = True
    xz, wz = 0.5038236711725032, 3.978969507370368
    d0, K0, _ = dauto(wz, xz)
    d1, _, _ = dauto(wz, xz + 0.01)
    r = float(abs(d0).mid()) / float(abs(d1).mid())
    ok &= report("zero", r < 1e-9 and float(abs(d1).mid()) > 1.0, "|D| at the zero of matter/CSS.md (omega 3.9789695074, xi = 2 f(0)^2) is %.1e of |D| 0.01 away" % r)
    A, Kk, _ = dauto(4.0, 0.7)
    A = cplx(A)
    pts = {}
    for rho in (0.015, 0.01):
        Du, Dv, _, _ = dval(4.0, 0.7, rho)
        pts[rho] = (cplx(Du), cplx(Dv))
    la, lb = cmath.log(pts[0.015][0]), cmath.log(pts[0.01][0])
    ext = cmath.exp(lb - 2 * (la - lb))
    rel = abs(ext - A) / abs(A)
    ok &= report("dval-vs-dlarge", rel < 0.01, "D(4, 0.7): dlarge %s, dval at rho 0.015 and 0.01 extrapolated linearly in ln D to rho = 0: %s, relative difference %.1e" % (A, ext, rel))
    Du, Dv = pts[0.01]
    sym = abs(Dv + Du.conjugate()) / abs(Du)
    ok &= report("conj", sym < 1e-8, "D* + conj(D) relative %.1e at (4, 0.7), rho 0.01" % sym)
    for w in (3.0, 5.0):
        D0, _ = dlarge(w, 0.0, 200, 6, 600)
        form = 2 * mp.pi * (mp.mpf(w) ** 2 / 4) ** (1j * w) / (mp.gamma(1j * w / 2) * mp.gamma((1 + 1j * w) / 2))
        e = abs(complex(cplx(D0)) - complex(form)) / abs(complex(form))
        ok &= report("A1-closed-form", e < 1e-6, "D(0, %g) against 2 pi (w^2/4)^(i w) / (Gamma(i w/2) Gamma((1+i w)/2)): relative %.1e" % (w, e))
    return ok


def unwrap(angles):
    out = [angles[0]]
    for a in angles[1:]:
        d = (a - out[-1] + math.pi) % (2 * math.pi) - math.pi
        out.append(out[-1] + d)
    return out


def unwrap_pred(ws, angles):
    """unwrap with a quadratic predictor, so that steps of several radians in w are followed"""
    out = list(angles[:3])
    for i in range(1, 3):
        out[i] = out[i - 1] + wrap(angles[i] - out[i - 1])
    for i in range(3, len(angles)):
        h1, h2 = ws[i - 1] - ws[i - 2], ws[i] - ws[i - 1]
        slope = (out[i - 1] - out[i - 2]) / h1
        pred = out[i - 1] + slope * h2
        out.append(pred + wrap(angles[i] - pred))
    return out


def polyfit_ls(ws, ys, funcs):
    import numpy as np

    M = np.array([[f(w) for f in funcs] for w in ws])
    c, *_ = np.linalg.lstsq(M, np.array(ys), rcond=None)
    return c, float(np.max(np.abs(M @ c - np.array(ys))))


def a2():
    out = POS[1]
    R, eta = 2.1, 0.05
    P, H, Q, e = ph(R - 0.0001j)
    Pc, Hc, Qc, ec = ph(complex(R, -eta))
    qre = float(mp.re(Q)) + (0.3 if MUT == "q" else 0.0)
    print("  Q_-(2.1) = %s, Q_-(2.1-0.05i) = %s" % (mp.nstr(Q, 8), mp.nstr(Qc, 8)))
    ws = [3.0 + 0.1 * i for i in range(51)]
    rows = []
    if "reuse" in OPT and os.path.exists(out):
        for ln in open(out).read().split("\n")[1:]:
            if ln:
                f = ln.split(",")
                rows.append((float(f[0]), float(f[1]), float(f[2]), int(f[3]), float(f[4])))
    else:
        for w in ws:
            d, K, rel = dauto(w, R)
            z = cplx(d)
            rows.append((w, z.real, z.imag, K, rel))
        with open(out, "w") as f:
            f.write("omega,re_D,im_D,K,relspread\n")
            for r in rows:
                f.write("%.4f,%.17g,%.17g,%d,%.1e\n" % r)
    ws = [r[0] for r in rows]
    lnD = [math.log(math.hypot(r[1], r[2])) for r in rows]
    arg = unwrap_pred(ws, [math.atan2(r[2], r[1]) for r in rows])
    sel = [i for i, w in enumerate(ws) if w >= 4.5]
    fs = [lambda w: math.log(w), lambda w: 1.0]
    lnST = complex(mp.log(mp.e ** R * mp.e1(R) / 2))
    ok = True
    cr, er = polyfit_ls([ws[i] for i in sel], [lnD[i] - qre * ws[i] ** 2 - math.pi * ws[i] for i in sel], fs)
    ok &= report("A2-size", er < 0.02, "ln|D(2.1,w)| - w^2 Re Q_- - pi w = c ln w + d on w in [4.5, 8]: c = %.2f, d = %.2f, max residual %.1e (Re Q_- = %.5f, pi from Re(i w ln S_T) at xi = R)" % (cr[0], cr[1], er, qre))
    ci, ei = polyfit_ls([ws[i] for i in sel], [arg[i] - math.pi * R / 2 * ws[i] ** 2 - lnST.real * ws[i] for i in sel], fs)
    ok &= report("A2-argument", ei < 0.03, "arg D(2.1,w), followed in w: arg - w^2 pi R/2 - w ln|S_T| = c ln w + d on w in [4.5, 8]: c = %.2f, max residual %.1e rad (ln|S_T| = %.4f); the residual moves by %.2f rad between w = 3 and 8" % (ci[0], ei, lnST.real, (arg[-1] - math.pi * R / 2 * ws[-1] ** 2 - lnST.real * ws[-1]) - (arg[0] - math.pi * R / 2 * ws[0] ** 2 - lnST.real * ws[0])))
    ok &= report("A2-no-zero", min(math.hypot(r[1], r[2]) for r in rows) > 1.0, "min |D(2.1,w)| on w in [3, 8] is %.3g" % min(math.hypot(r[1], r[2]) for r in rows))
    cfile = out + ".complex"
    ws2 = [4.0 + 0.5 * i for i in range(9)]
    crow = []
    if "reuse" in OPT and os.path.exists(cfile):
        crow = [float(x) for x in open(cfile).read().split()[1:]]
    else:
        for w in ws2:
            d, K, rel = dauto(w, complex(R, -eta))
            crow.append(math.log(float(abs(d).mid())))
        open(cfile, "w").write("ln_absD " + " ".join("%.12g" % x for x in crow) + "\n")
    qc = float(mp.re(Qc))
    lnSTc = complex(mp.log(mp.e ** mp.mpc(R, -eta) * mp.e1(mp.mpc(R, -eta)) / 2))
    bc = math.pi - lnSTc.imag
    c2, e2 = polyfit_ls(ws2, [crow[i] - qc * ws2[i] ** 2 - bc * ws2[i] for i in range(len(ws2))], fs)
    ok &= report("A2-complex", e2 < 0.05, "ln|D(2.1-0.05i,w)| - w^2 Re Q_- - w (pi - Im ln S) = c ln w + d: residual %.1e (Re Q_- = %.5f); u_w - Re Q_- at w = 6 is %.3f and at 8 %.3f" % (e2, qc, crow[4] / 36 - qc, crow[8] / 64 - qc))
    if "w10" in OPT:
        d10, K10, rel10 = dauto(10.0, R, kmax=2000)
        z10 = cplx(d10)
        pl = qre * 100 + math.pi * 10 + cr[0] * math.log(10) + cr[1]
        pa = (math.pi * R / 2 * 100 + lnST.real * 10 + ci[0] * math.log(10) + ci[1]) % (2 * math.pi)
        da = abs(wrap(math.atan2(z10.imag, z10.real) - pa))
        ok &= report("A2-w10", abs(math.log(abs(z10)) - pl) < 0.15 and da < 0.3, "out of sample at w = 10 (K = %d, spread %.1e): ln|D| = %.3f against the w in [4.5, 8] model %.3f, arg = %.3f against %.3f mod 2 pi" % (K10, rel10, math.log(abs(z10)), pl, math.atan2(z10.imag, z10.real), wrap(pa)))
    return ok


def a3():
    out = POS[1]
    cases = [("U_P", 1.0 + 0.6j), ("U_Q", 0.2 + 0.6j), ("strip", 0.5 + 0.6j)]
    ok = True
    rows = []
    fs = [lambda w: w * w, lambda w: w, lambda w: math.log(w), lambda w: 1.0]
    for name, e in cases:
        guess = 0.3 - 0.2j
        xi = complex(xi_of_e(mp.mpc(e), guess))
        P, H, Q, ee = ph(xi)
        rp, rq = float(mp.re(P)), float(mp.re(Q))
        V = {"U_P": rp, "U_Q": rq, "strip": max(rp, rq)}[name] - (0.4 if MUT == "v" else 0.0)
        ws = [3.0 + 0.5 * i for i in range(11)]
        lns = []
        for w in ws:
            d, K, rel = dauto(w, xi)
            lns.append(math.log(float(abs(d).mid())))
            rows.append((name, xi.real, xi.imag, w, lns[-1]))
        slack = 0.0077 if name == "strip" else 0.0
        Vb = V + slack
        ratio = [(lns[i] - Vb * ws[i] ** 2) / ws[i] for i in range(len(ws))]
        grow = ratio[-1] - ratio[ws.index(5.0)]
        okc = max(ratio) <= 4.0 and grow <= 0.2
        txt = "xi = %.4f%+.4fi (e = %s): V = %.4f (Re P %.4f, Re Q_- %.4f); (ln|D| - V w^2)/w for w = 3..8: max %.2f, w=8 minus w=5 %+.2f (must be <= 4 and <= 0.2)" % (xi.real, xi.imag, e, Vb, rp, rq, max(ratio), grow)
        if name == "U_Q":
            lnST = complex(mp.log(mp.e ** mp.mpc(xi) * mp.e1(mp.mpc(xi)) / 2))
            bpred = math.pi - lnST.imag
            sel = [i for i, w in enumerate(ws) if w >= 3.5]
            M = [[math.log(ws[i]), 1.0] for i in sel]
            import numpy as np

            y = np.array([lns[i] - V * ws[i] ** 2 - bpred * ws[i] for i in sel])
            c, *_ = np.linalg.lstsq(np.array(M), y, rcond=None)
            res = float(np.max(np.abs(np.array(M) @ c - y)))
            okc &= res < 0.15
            txt += "; with b = pi - Im ln(e^xi E1(xi)/2) = %.3f fixed, residual of c ln w + d: %.3f (< 0.15)" % (bpred, res)
        ok &= report("A3-" + name, okc, txt)
    near = []
    for xi0 in (0.02 - 0.02j, 0.05 - 0.1j, 0.02 + 0.02j, 0.002 - 0.001j):
        for w in (4.0, 6.0, 8.0, 10.0):
            d, K, rel = dauto(w, xi0)
            near.append((xi0, w, math.log(float(abs(d).mid())) / w))
    lim = 2.0 * (0.5 if MUT == "v" else 1.0)
    ok &= report("A3-near-0", all(r[2] <= lim for r in near), "ln|D|/w at xi = 0.02-0.02i, 0.05-0.1i, 0.02+0.02i and 0.002-0.001i, w = 4, 6, 8, 10: %s (must be <= %.1f; D(0, w) has ln|D| = 1.66 w)" % (", ".join("%.2f" % r[2] for r in near), lim))
    with open(out, "w") as f:
        f.write("case,re_xi,im_xi,omega,ln_absD\n")
        for r in rows:
            f.write("%s,%.8f,%.8f,%.3f,%.8f\n" % r)
    return ok


_CACHE = {}


def Dxw(xi, w):
    """D(xi, w) for real xi in [0, 2.1] as a Python complex, cached; xi = 0 from the closed form of A1"""
    key = (round(xi, 12), round(w, 12))
    if key not in _CACHE:
        if xi == 0.0:
            z = 2 * mp.pi * (mp.mpf(w) ** 2 / 4) ** (1j * w) / (mp.gamma(1j * w / 2) * mp.gamma((1 + 1j * w) / 2))
            _CACHE[key] = complex(z)
        else:
            d, K, rel = dauto(w, xi)
            _CACHE[key] = cplx(d)
    return _CACHE[key]


def wrap(a):
    return (a + math.pi) % (2 * math.pi) - math.pi


def seg_change(A, B, depth=0, dA=None, dB=None):
    """change of arg D from A = (xi, w) to B along the straight segment, by bisection until the pieces agree.
    A segment is always split while its expected phase change (length x speed) exceeds 1.5 rad: the speed is about
    w^2 pi/2 per unit xi and 2 w pi R/2 per unit w, so that a bisection cannot accept a segment that turns by whole circles."""
    dA = dA or Dxw(*A)
    dB = dB or Dxw(*B)
    d = wrap(cmath.phase(dB) - cmath.phase(dA))
    if depth > 16:
        raise RuntimeError("D has a zero or is too oscillatory near %s" % (A,))
    M = ((A[0] + B[0]) / 2, (A[1] + B[1]) / 2)
    wmax = max(A[1], B[1])
    speed = 1.7 * wmax**2 + 2 if A[1] == B[1] else 7.0 * wmax + 5
    length = math.hypot(A[0] - B[0], A[1] - B[1])
    if length * speed > 1.5 and not MUT == "coarse":
        dM = Dxw(*M)
        return seg_change(A, M, depth + 1, dA, dM) + seg_change(M, B, depth + 1, dM, dB)
    if abs(d) <= 0.9 and depth >= 1:
        dM = Dxw(*M)
        d1 = wrap(cmath.phase(dM) - cmath.phase(dA))
        d2 = wrap(cmath.phase(dB) - cmath.phase(dM))
        if abs(d1 + d2 - d) < 0.05 and abs(d1) < 0.9 and abs(d2) < 0.9:
            return d1 + d2
    dM = Dxw(*M)
    return seg_change(A, M, depth + 1, dA, dM) + seg_change(M, B, depth + 1, dM, dB)


def rect_change(x0, x1, w0, w1, skip=None):
    """counterclockwise change of arg D on the rectangle xi in [x0, x1], w in [w0, w1]; returns the four edges"""
    es = {
        "bottom": seg_change((x0, w0), (x1, w0)),
        "right": seg_change((x1, w0), (x1, w1)),
        "top": seg_change((x1, w1), (x0, w1)),
        "left": seg_change((x0, w1), (x0, w0)),
    }
    if skip:
        es[skip] = 0.0
    return es


def local_index(xi, w):
    h = 1e-5
    d0 = Dxw(xi, w)
    dx = (Dxw(xi + h, w) - d0) / h
    dw = (Dxw(xi, w + h) - d0) / h
    det = dx.real * dw.imag - dx.imag * dw.real
    return 1 if det > 0 else -1, det


def newton_zero(xi, w, box=None):
    """damped Newton for D = 0 from (xi, w); with a box (x0, x1, w0, w1) the step is limited to the box size and
    the result must end inside the box widened by 0.05, else |D| is returned as inf"""
    import numpy as np

    lim = (0.3, 0.5) if box is None else (box[1] - box[0], box[3] - box[2])
    for _ in range(25):
        d = Dxw(xi, w)
        h = 1e-6
        dx = (Dxw(xi + h, w) - d) / h
        dw = (Dxw(xi, w + h) - d) / h
        A = np.array([[dx.real, dw.real], [dx.imag, dw.imag]])
        a, b = np.linalg.solve(A, -np.array([d.real, d.imag]))
        f = min(1.0, lim[0] / max(abs(a), 1e-300), lim[1] / max(abs(b), 1e-300))
        xi, w = xi + f * a, w + f * b
        if f == 1.0 and abs(a) + abs(b) < 1e-9:
            break
    ad = abs(Dxw(xi, w))
    if box is not None and not (box[0] - 0.05 <= xi <= box[1] + 0.05 and box[2] - 0.05 <= w <= box[3] + 0.05):
        ad = float("inf")
    return xi, w, ad


def count():
    out = POS[1]
    R, wa, wb = 2.1, float(OPT.get("wa", 1.5)), float(OPT.get("wb", 6.0))
    skip = "bottom" if MUT == "edge" else None
    if "ladder-only" in OPT:
        es = {"bottom": 0.0, "right": 0.0, "top": 0.0, "left": 0.0}
    else:
        es = rect_change(0.0, R, wa, wb, skip)
    tot = sum(es.values()) / (2 * math.pi)
    print("  edges (rad):", {k: round(v, 3) for k, v in es.items()}, " winding %.4f" % tot, flush=True)
    lnST = math.log(0.5 * math.exp(R) * float(mp.e1(R)))
    pred = math.pi * R / 2 * (wb**2 - wa**2) + lnST * (wb - wa)
    ok = report("right-edge", abs(es["right"] - pred) < 4.0, "change of arg D(2.1, w) on w in [%g, %g]: traced %.2f rad, A2 predicts w^2 pi R/2 + w ln|S_T| = %.2f (difference below 4 rad, no lost turn of 2 pi)" % (wa, wb, es["right"], pred))
    ok &= report("winding-integer", abs(tot - round(tot)) < 0.05, "winding of D on 0 <= xi <= 2.1, %g <= w <= %g is %.4f" % (wa, wb, tot))
    zeros = []
    if "full" in OPT:
        boxes = [(0.0, R, wa, wb, round(tot))]
        while boxes:
            x0, x1, w0, w1, n = boxes.pop()
            if n == 0:
                continue
            if x1 - x0 <= 0.3 and w1 - w0 <= 0.5:
                zeros.append(newton_zero((x0 + x1) / 2, (w0 + w1) / 2, (x0, x1, w0, w1)))
                continue
            xm, wm = (x0 + x1) / 2, (w0 + w1) / 2
            xs = [(x0, xm), (xm, x1)] if x1 - x0 > 0.3 else [(x0, x1)]
            wsl = [(w0, wm), (wm, w1)] if w1 - w0 > 0.5 else [(w0, w1)]
            for a0, a1 in xs:
                for b0, b1 in wsl:
                    e = rect_change(a0, a1, b0, b1)
                    boxes.append((a0, a1, b0, b1, round(sum(e.values()) / (2 * math.pi))))
    else:
        a0, b0 = None, newton_zero(0.50382367, 3.97896951)
        found = [b0]
        first = (0.705, 4.512)
        while True:
            cands = []
            for f in (0.5, 0.7, 0.9):
                g = first if a0 is None else (b0[0] + f * (b0[0] - a0[0]), b0[1] + f * (b0[1] - a0[1]))
                z = newton_zero(g[0], g[1], (g[0] - 0.3, g[0] + 0.3, g[1] - 0.4, g[1] + 0.4))
                if z[2] < 1e-6 and z[1] > b0[1] + 1e-3 and 0 < z[0] < R:
                    cands.append(z)
                if a0 is None:
                    break
            if not cands or min(c[1] for c in cands) > wb:
                break
            a0, b0 = b0, min(cands, key=lambda c: c[1])
            found.append(b0)
        zeros = [z for z in found if wa < z[1] < wb]
    uniq = []
    for z in zeros:
        if not any(abs(z[0] - u[0]) < 1e-6 and abs(z[1] - u[1]) < 1e-6 for u in uniq):
            uniq.append(z)
    idx = 0
    with open(out, "w") as f:
        f.write("xi,omega,absD,index,jacobian_det\n")
        for xi, w, ad in sorted(uniq, key=lambda z: z[1]):
            ix, det = local_index(xi, w)
            idx += ix
            f.write("%.12f,%.12f,%.3e,%d,%.4e\n" % (xi, w, ad, ix, det))
            print("  zero xi %.9f w %.9f |D| %.1e index %+d" % (xi, w, ad, ix), flush=True)
    ok &= report("sum-of-indices", idx == round(tot) and all(z[2] < 1e-6 for z in uniq), "%d zeros, sum of indices %d, winding %.3f%s" % (len(uniq), idx, tot, "" if "full" in OPT else " (zeros from a Newton ladder; --full finds them by subdividing the rectangle)"))
    ok &= report("known-zero", not (wa < 3.97896951 < wb) or any(abs(z[0] - 0.50382367) < 1e-5 and abs(z[1] - 3.97896951) < 1e-5 for z in uniq), "the zero of matter/CSS.md (0.50382367, 3.97896951) is among them")
    return ok


def level_setup(e, nchi=200, nrho=220, rho_max=5.0, d=1.95):
    """Re psi on a polar grid about the pole t = e (psi from section 3, ln S cut at arg S = pi)"""
    import numpy as np
    from scipy.integrate import solve_ivp

    e = complex(e)
    xi = xi_from_e(e)
    chiT = cmath.phase(-e)
    chiL = math.pi - xi.imag
    chis = chiL - 2 * math.pi + (np.arange(nchi) + 0.5) * 2 * math.pi / nchi
    rho0 = min(0.05, 0.25 * abs(e))
    rhos = np.concatenate([[rho0], rho0 + (rho_max - rho0) * (np.arange(1, nrho) / (nrho - 1)) ** 1.6])
    psi = np.zeros((nrho, nchi), complex)
    xim = mp.mpc(xi)
    for k, chi in enumerate(chis):
        u = mp.expj(chi)
        s0 = rho0 * u
        Nf = mp.odefun(lambda lam, N: -N * mp.e ** N * s0, 0, xim)

        def g(lam):
            return (mp.e ** (-Nf(lam)) - mp.e ** (-xim) - xim * lam * s0) / (2 * (lam * s0) ** 2) * s0

        l0 = mp.mpf("1e-4")
        G = (-xim * mp.e ** xim / 4) * s0 * l0 + mp.quad(g, [l0, 0.5, 1])
        S0 = mp.e ** xim * s0 / 2
        psi0 = -mp.e ** (-xim) / (2 * s0) + xim / 2 * (mp.log(abs(S0)) + 1j * (chi + xi.imag)) + G
        uu = cmath.exp(1j * chi)

        def rhs(rho, y):
            N = y[0]
            return [-N * cmath.exp(N) * uu, cmath.exp(-N) * uu / (2 * (rho * uu) ** 2)]

        sol = solve_ivp(rhs, [rho0, rho_max], [complex(Nf(1)), complex(psi0)], t_eval=rhos, rtol=1e-10, atol=1e-12, method="DOP853")
        psi[:, k] = sol.y[1] if sol.status == 0 and sol.y.shape[1] == nrho else np.nan
    return dict(e=e, xi=xi, chis=chis, rhos=rhos, psi=psi, chiT=chiT, d=d)


def level_lstar(G):
    """largest l such that the component of {Re psi < l} in Delta that holds the pole touches no edge of Delta
    (the cut behind T0, the log cut, Re t = 0 outside the disc, the arc); the far end is not an edge"""
    import numpy as np
    from scipy import ndimage

    e, rhos, chis, psi, d = G["e"], G["rhos"], G["chis"], G["psi"], G["d"]
    R_, X_ = np.meshgrid(rhos, chis, indexing="ij")
    t = e + R_ * np.exp(1j * X_)
    inD = (t.real > 0) | (R_ < d) if e.real < 1 else (t.real > 0)
    reps = psi.real
    finite = np.isfinite(reps)
    nr, nc = reps.shape
    chiL = math.pi - G["xi"].imag
    cT = (G["chiT"] - (chiL - 2 * math.pi)) % (2 * math.pi)
    jT = min(max(int(round(cT / (2 * math.pi / nc) - 0.5)), 0), nc - 2)
    slitrows = rhos > abs(e)

    def touches(l):
        mask = (reps < l) & inD & finite
        lab, n = ndimage.label(mask)
        start = set(np.unique(lab[0][mask[0]]))
        if not start:
            return False
        comp = np.zeros_like(mask)
        for q in start:
            comp |= lab == q
        out = ~(inD & finite)
        hit = False
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            sh = np.zeros_like(out)
            if di == 1:
                sh[1:, :] = out[:-1, :]
            if di == -1:
                sh[:-1, :] = out[1:, :]
            if dj == 1:
                sh[:, 1:] = out[:, :-1]
            if dj == -1:
                sh[:, :-1] = out[:, 1:]
            hit |= bool((comp & sh).any())
        hit |= bool((comp[slitrows, jT] | comp[slitrows, jT + 1]).any())
        hit |= bool(comp[:, 0].any() or comp[:, -1].any())
        return hit

    lo, hi = float(np.nanmin(reps[0])) - 1.0, float(np.nanmax(reps[np.isfinite(reps)])) + 1.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if touches(mid):
            hi = mid
        else:
            lo = mid
    return lo


def levels():
    cases = [(1.0 + 0.6j, "U_P"), (2.0 + 0.3j, "U_P"), (0.2 + 0.6j, "U_Q"), (0.15 + 0.45j, "U_Q"), (0.5 + 0.6j, "strip"), (0.3905 + 0.6j, "strip"), (0.350 + 0.45j, "strip")]
    ok = True
    for e, reg in cases:
        G = level_setup(e)
        P, H, Q, _ = ph(mp.mpc(G["xi"]))
        rp, rq = float(mp.re(P)), float(mp.re(Q))
        V = -min(level_lstar(G), -rp)
        claim = {"U_P": rp, "U_Q": rq, "strip": max(rp, rq)}[reg] + (0.05 if MUT == "levels" else 0.0)
        lo, hi = (-0.003, 0.003) if reg != "strip" else (-0.003, 0.0077 + 0.003)
        okc = lo <= V - claim <= hi
        ok &= report("levels-" + reg, okc, "e = %s: V from the loops %.4f, claimed %.4f (Re P %.4f, Re Q_- %.4f), difference %+.4f in [%.4f, %.4f]" % (e, V, claim, rp, rq, V - claim, lo, hi))
    return ok


def c2_at(xv):
    """Re psi on the cut behind T0 (t = -s, s in (0.02, 1.95], from below) against Re psi(T0) at xi = 2.1"""
    from scipy.integrate import solve_ivp

    xi = mp.mpf(xv)
    e = complex(mp.e1(xi))
    rho0, u = 0.05, -1j
    s0 = rho0 * u
    Nf = mp.odefun(lambda lam, N: -N * mp.e ** N * s0, 0, xi)
    g = lambda lam: (mp.e ** (-Nf(lam)) - mp.e ** (-xi) - xi * lam * s0) / (2 * (lam * s0) ** 2) * s0
    G = (-xi * mp.e ** xi / 4) * s0 * mp.mpf("1e-4") + mp.quad(g, [mp.mpf("1e-4"), 0.5, 1])
    S0 = mp.e ** xi * s0 / 2
    psi0 = -mp.e ** (-xi) / (2 * s0) + xi / 2 * (mp.log(abs(S0)) + 1j * (-mp.pi / 2)) + G
    y0 = [complex(Nf(1)), complex(psi0)]
    t0 = e - 0.05j

    def follow(path, y):
        for a, b in zip(path[:-1], path[1:]):
            dd = b - a
            f = lambda lam, yy: [x * dd for x in (-yy[0] * cmath.exp(yy[0]), cmath.exp(-yy[0]) / (2 * (a + lam * dd - e) ** 2))]
            y = solve_ivp(f, [0, 1], y, rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
        return y

    psiT = follow([t0, -0.3 - 0.3j, -0.0001j], y0)[1]
    worst = min(follow([t0, -0.3 - 0.3j, -sv - 0.3j, -sv - 1e-9j], y0)[1].real - psiT.real for sv in [0.02 + 1.93 * i / 39 for i in range(40)])
    P, H, Q, _ = ph(mp.mpc(xv, -1e-9))
    okq = abs(psiT.real + float(mp.re(Q))) < 1e-4
    margin = 0.0105 * (20 if MUT == "c2" else 1)
    ok = report("C2", worst >= margin and okq, "min of Re psi(-s) - Re psi(T0) on the cut at xi = %g: %.4f (note's margin %.4f); Re psi(T0) = %.6f against -Re Q_- = %.6f" % (xv, worst, margin, psiT.real, -float(mp.re(Q))))
    return ok



def c2():
    return all([c2_at(x) for x in (1.57, 1.8, 2.1)])

def xi_from_e(e):
    """the xi with E1(xi) = e (Im e >= 0) of smallest |Im xi|: the one that joins the real axis as Im e -> 0"""
    e = complex(e)
    z0 = 1.0 - 0.5j
    for _ in range(60):
        z0 = complex(-cmath.log(e) - cmath.log(z0))
    guesses = [z0, complex(mp.exp(-0.5772 - mp.mpc(e)))] + [complex(a, -b) for a in (0.3, 1.0, 2.0, 2.8, 0.1, 1.5, -0.5, -1.5) for b in (0.3, 0.7, 1.0, 1.3, 0.05, 2.0, 3.0)]
    found = []
    for g in guesses:
        try:
            z = complex(mp.findroot(lambda z: mp.e1(z) - e, mp.mpc(g)))
        except ValueError:
            continue
        if z.imag <= 1e-12 and z.real > -3 and abs(complex(mp.e1(z)) - e) < 1e-12:
            found.append(z)
    if not found:
        raise RuntimeError("no xi for e = %s" % (e,))
    return min(found, key=lambda z: abs(z.imag))


def psi_at(xi, e, target):
    """Re/Im psi at t = target (a point seen from the pole along the straight ray; ln S cut at arg S = pi)"""
    xi = mp.mpc(xi)
    s = mp.mpc(target) - mp.mpc(e)
    chi = float(mp.arg(s))
    if chi + float(mp.im(xi)) < -math.pi:
        chi += 2 * math.pi
    Nf = mp.odefun(lambda lam, N: -N * mp.e ** N * s, 0, xi)

    def g(lam):
        return (mp.e ** (-Nf(lam)) - mp.e ** (-xi) - xi * lam * s) / (2 * (lam * s) ** 2) * s

    l0 = mp.mpf("1e-4")
    G = (-xi * mp.e ** xi / 4) * s * l0 + mp.quad(g, [l0, 0.5, 1])
    S1 = mp.e ** xi * s / 2
    return -mp.e ** (-xi) / (2 * s) + xi / 2 * (mp.log(abs(S1)) + 1j * (chi + float(mp.im(xi)))) + G


def c3():
    """corners of Delta: Re psi(inf) - Re psi(corner) < max(0, Re H) on a grid of e in (0, 1] x [0, 1.19]"""
    d = 1.95
    worst = (9.0, None)
    rs = [0.03, 0.06, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    ys = [0.001, 0.02, 0.06, 0.12, 0.25, 0.4, 0.55, 0.7, 0.85, 1.0, 1.19]
    for r in rs:
        for y in ys:
            e = complex(r, y)
            xi = xi_from_e(e)
            P, H, Q, _ = ph(mp.mpc(xi))
            top = max(0.0, float(mp.re(H)))
            hh = math.sqrt(d * d - r * r)
            for yc in (y + hh, y - hh):
                gap = float(-mp.re(P) - mp.re(psi_at(xi, e, 1j * yc)))
                margin = top - gap
                if margin < worst[0]:
                    worst = (margin, (r, y, yc, gap, top))
    k = 0.0 if MUT != "c3" else 1.0
    ok = worst[0] > 0.0 + k
    r_, y_, yc_, gap_, top_ = worst[1]
    return report("C3", ok, "smallest max(0, Re H) - (Re psi(inf) - Re psi(corner)) on %d x %d points: %.4f at e = %.2f+%.2fi, corner %.3fi (gap %.4f, max(0, Re H) %.4f)" % (len(rs), len(ys), worst[0], r_, y_, yc_, gap_, top_))


def e1inv_real(t, xi):
    """N in (0, xi) with E1(N) = t, for real t >= E1(xi)"""
    lo, hi = mp.mpf("1e-300"), mp.mpf(xi)
    for _ in range(70):
        mid = (lo + hi) / 2
        if mp.e1(mid) > t:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def psi_gap(xi, e, S):
    """Re psi(infinity) - psi(S) for real xi and real S > 0, along the slow flow"""
    t1 = e + 2 * mp.e ** (-xi) * S
    T = mp.mpf(30)
    f = lambda t: mp.e ** (-e1inv_real(t, xi)) / (2 * (t - e) ** 2)
    return mp.quad(f, [t1, t1 + 1, t1 + 6, T]) + 1 / (2 * (T - e))


def reH_tip(e, k):
    """Re H(e - 2 pi i k) for real e (the height of the tip T_k above Re P)"""
    Y = 2 * math.pi * k
    f = lambda N: mp.e ** (-N) * (mp.e1(N) - e) / ((mp.e1(N) - e) ** 2 + Y**2)
    return mp.quad(f, [0, 0.1, 1, 5, 40]) / 2


def cont_at(w, xi, rho, bits, smax, every=0, ktay=80, sbits=None, ebits=None):
    """analytic solution at (xi, w) from S = rho to S = smax along real S; returns state, steps, collapse point.
    The series at S = 0 loses about 1.5 bits per order, so it is made at sbits >= bits and the steps run at bits"""
    old = ctx.prec
    ctx.prec = sbits or bits
    try:
        sy = Sys(w, xi)
        K = int(1.3 * w * w / 4 / rho) + 10
        ser = series0(sy, K)
        S0 = acb(rho)
        lt = [float((abs(ser[0][k].mid()).log() + k * S0.real.log()).mid()) if ser[0][k] != 0 else -1e30 for k in range(1, K + 1)]
        kmin = 1 + min(range(K), key=lambda k: lt[k])
        y0 = [sum(c * S0**k for k, c in enumerate(comp[:kmin])).mid() for comp in ser]
        ctx.prec = bits
        sy = Sys(w, xi)
        return sy.line(rho, smax, y0, ktay, ebits or bits - 60, every=every)
    finally:
        ctx.prec = old


def lemma11():
    """Lemma 11: where 28 comes from, and the analytic solution at zeros up to S = 60"""
    h = 1e-4
    ok = True
    lo, hi = 1.5, 1.6
    for _ in range(30):
        mid = (lo + hi) / 2
        if float(mp.re(hval(complex(mp.e1(mid)), 1))) < 0.0088:
            lo = mid
        else:
            hi = mid
    xic = lo
    xis = [0.1 * k for k in range(1, 22)] + [1.55, 1.56, xic, 1.57, 1.58, 1.59]
    xis.sort()
    rows = []
    for xi in xis:
        e = mp.e1(xi)
        rh = float(mp.re(hval(complex(e), 1)))
        d1 = float(reH_tip(e, 1))
        rows.append((xi, rh, d1))
    below = [(x, max(0.0, rh, d1)) for x, rh, d1 in rows if rh <= 0.0088]
    above = [(x, rh, d1) for x, rh, d1 in rows if rh > 0.0088]
    smin = min(1 / (4 * (X + h)) for _, X in below)
    claim = 28.0 * (1.5 if MUT == "l11" else 1.0)
    ok &= report("L11-28", smin >= claim, "xi with Re H(e) <= 0.0088 (xi <= %.4f, where Re H = 0.0088): min over the grid of 1/(4(V - Re P + 1e-4)) = %.2f (the note: 28); the largest Re H in the set is %.5f at xi %.2f; at xi = 1.5 the tip T_1 stands %.5f above Re P" % (max(x for x, _ in below), smin, max(rh for _, rh, _ in rows if rh <= 0.0088), max(x for x, rh, _ in rows if rh <= 0.0088), [d for x, rh, d in rows if abs(x - 1.5) < 1e-9][0]))
    okt = all(rh > d1 for _, rh, d1 in above) and all(d1 < math.log(2) / (8 * math.pi**2) for _, _, d1 in rows)
    ok &= report("L11-tips", okt, "for xi above that (Re H > 0.0088, to xi = 2.1): Re H exceeds the tip height, the smallest gap is %.4f; every tip height is below ln 2/(8 pi^2) = %.5f (the largest here %.5f)" % (min(rh - d1 for _, rh, d1 in above), math.log(2) / (8 * math.pi**2), max(d1 for _, _, d1 in rows)))
    # the exact slow flow reaches further than 1/(4(X+h))
    ex = []
    for xi, X in below[::3]:
        e = mp.e1(xi)
        lo, hi = 1e-3, 1e9
        for _ in range(30):
            mid = math.sqrt(lo * hi)
            if psi_gap(xi, e, mid) > X + h:
                lo = mid
            else:
                hi = mid
        ex.append(math.sqrt(lo * hi))
    ok &= report("L11-exact", min(ex) > 28, "with the exact slow flow (C0 = e^(xi - N0) >= 1) the loops stay in the slow flow to S >= %.0f on the same grid" % min(ex))
    # zeros: analytic solution continued to S = 60
    zs = [(3.978969507370368, 0.5038236711725032), (4.512481007327, 0.704940037161), (4.957568549295, 0.822511507834), (5.346576611129, 0.902623438102), (5.696280408373, 0.961961285390)]
    for w, xi in zs:
        wz, xz = w, xi
        if MUT == "off":
            xz += 5e-5
        y, n, fail = cont_at(wz, xz, 0.1, 350, 60.0)
        u, v, N, C = [cplx(c) for c in y] if fail is None else [0j] * 4
        okc = fail is None and abs(u) < 1.5 and 1 <= C.real < 4
        ok &= report("L11-zero", okc, "omega %.4f xi %.6f: analytic solution to S = 60 in %d steps, %s; u = %.4f%+.4fi, C = %.4f" % (w, xi, n, "no collapse" if fail is None else "collapse at S = %.2f" % fail, u.real, u.imag, C.real))
    if "big" in OPT:
        w, x = 10.72737951246, 151.7449222938
        y, n, fail = cont_at(w, x / w**2, 0.05, 2300, 30.0, ktay=400, sbits=2400, ebits=1700)
        u, v, N, C = [cplx(c) for c in y] if fail is None else [0j] * 4
        ok &= report("L11-zero30", fail is None, "omega %.5f x %.4f (zero 30 of the note's list): analytic solution to S = 30 in %d steps (series at S = 0.05 made with 2400 bits, Taylor steps of order 400 with 2300 bits, local error 2^-1700), %s; u = %.4f%+.4fi, C = %.4f" % (w, x, n, "no collapse" if fail is None else "collapse at S = %.2f" % fail, u.real, u.imag, C.real))
    return ok


def stokes():
    """Lemma 9: (5.1) from the limit problem, the recursion of c_k, c_k >= (4k-3) c_(k-1) > 0, and the growth that makes k_A != 0"""
    import sympy as sp

    U, G, T = sp.symbols("U G T")
    Q = U**2 * sp.exp(-G) / (4 * T)
    ut = sp.exp(G) * (U - 1) + U * Q
    gt = 2 * Q - 1 / (2 * T)
    zt = sp.exp(2 * G) * (1 + 2 * T * gt)
    res = sp.simplify(ut / zt - ((U - 1) / U**2 + U / (4 * T * sp.exp(2 * G))))
    ok = report("L9-5.1", res == 0, "f_z = f/(1+f)^2 + (1+f)/(4z) with z = tau e^(2 gamma), f = u - 1, from u_tau = e^g (u-1) + u Q, g_tau = 2Q - 1/(2 tau), Q = u^2 e^-g/(4 tau): residual %s" % res)
    q = sp.symbols("q")
    shift = 2 if MUT == "rec" else 1
    N = 12
    c = [sp.Integer(1)]
    for k in range(1, N + 1):
        c.append(sum(c[i] * c[j] * (4 * (k - 1 - i - j) + shift) * c[k - 1 - i - j] for i in range(k) for j in range(k - i)))
    F = sum(c[k] * q**k for k in range(N + 1))
    r = sp.expand(F - 1 - q * F**2 * (F + 4 * q * sp.diff(F, q)))
    z = [sp.Poly(r, q).coeff_monomial(q**m) for m in range(N + 1)]
    ok &= report("L9-recursion", all(v == 0 for v in z), "F = 1 + q F^2 (F + 4 q F_q) holds through q^%d with c_k = sum c_i c_j (4l+1) c_l, i+j+l = k-1: c = %s" % (N, c[:6]))
    K = 400
    cs = [1]
    Pp = [1]
    for k in range(1, K + 1):
        cs.append(sum((4 * l + 1) * cs[l] * Pp[k - 1 - l] for l in range(k)))
        Pp.append(sum(cs[i] * cs[k - i] for i in range(k + 1)))
    pos = all(cs[k] >= (4 * k - 3) * cs[k - 1] > 0 for k in range(1, K + 1))
    mp.mp.dps = 30
    beta = mp.mpf(cs[K]) / cs[K - 1] / 4 - K + 1
    Kc = [mp.mpf(cs[k]) / (mp.gamma(k + beta) * mp.mpf(4) ** k) for k in (100, 200, 300, 400)]
    ok &= report("L9-growth", pos and 0.2 < Kc[-1] < 0.3 and abs(Kc[-1] - Kc[-2]) < 1e-3, "c_k >= (4k-3) c_(k-1) > 0 for k <= %d; c_k/(Gamma(k+b) 4^k) with b = %.4f is %s at k = 100, 200, 300, 400: a nonzero Stokes constant, about %.4f" % (K, beta, ", ".join(mp.nstr(x, 5) for x in Kc), Kc[-1]))
    return ok


def psi_below_start(xi):
    """psi and N at t0 = e - 0.05i for real xi (Re psi seen from below the pole)"""
    xi = mp.mpf(xi)
    e = complex(mp.e1(xi))
    rho0, u = 0.05, -1j
    s0 = rho0 * u
    Nf = mp.odefun(lambda lam, N: -N * mp.e ** N * s0, 0, xi)
    g = lambda lam: (mp.e ** (-Nf(lam)) - mp.e ** (-xi) - xi * lam * s0) / (2 * (lam * s0) ** 2) * s0
    G = (-xi * mp.e ** xi / 4) * s0 * mp.mpf("1e-4") + mp.quad(g, [mp.mpf("1e-4"), 0.5, 1])
    S0 = mp.e ** xi * s0 / 2
    psi0 = -mp.e ** (-xi) / (2 * s0) + xi / 2 * (mp.log(abs(S0)) + 1j * (-mp.pi / 2)) + G
    return e, e - 0.05j, [complex(Nf(1)), complex(psi0)]


def psi_follow(e, path, y):
    from scipy.integrate import solve_ivp

    for a, b in zip(path[:-1], path[1:]):
        dd = b - a
        f = lambda lam, yy: [x * dd for x in (-yy[0] * cmath.exp(yy[0]), cmath.exp(-yy[0]) / (2 * (a + lam * dd - e) ** 2))]
        y = solve_ivp(f, [0, 1], y, rtol=1e-11, atol=1e-13, method="DOP853").y[:, -1]
    return y


def sheet():
    """Lemma 7 at xi = 2.1: arg (psi - psi_-) on small circles about T0 from the pole side (arg t = 0) to behind T0
    (arg t = -pi) must run 0, -pi, -2 pi, i.e. twice the angle; and the loops of Re psi for xi = R - i eta pass at T0"""
    xi = 2.1
    e, t0, y0 = psi_below_start(xi)
    psiT = psi_follow(e, [t0, -0.3 - 0.3j, -0.0001j], y0)[1]
    ok = True
    for rho in (0.02, 0.01):
        args = []
        for th in (0.0, -math.pi / 4, -math.pi / 2, -3 * math.pi / 4, -math.pi + 1e-9):
            tt = rho * cmath.exp(1j * th)
            path = [t0, tt] if th > -math.pi / 2 + 1e-6 else [t0, -0.3 - 0.3j, tt - 0.2j * (1 if th < -math.pi / 2 else 0), tt]
            if th <= -3 * math.pi / 4:
                path = [t0, -0.3 - 0.3j, tt - 0.3j, tt]
            pv = psi_follow(e, path, y0)[1] - psiT
            args.append(cmath.phase(pv))
        un = [args[0]]
        for a in args[1:]:
            un.append(un[-1] + wrap(a - un[-1]))
        want = [2 * th for th in (0.0, -math.pi / 4, -math.pi / 2, -3 * math.pi / 4, -math.pi)]
        err = max(abs(a - b) for a, b in zip(un, want))
        tol = 0.7 * (0.3 if MUT == "sheet" else 1.0)
        ok &= report("L7-sheet", err < tol, "rho %.3f: arg(psi - psi_-) at arg t = 0, -pi/4, -pi/2, -3pi/4, -pi is %s against twice the angle, largest difference %.3f rad (log corrections of order 1/ln(1/rho))" % (rho, ", ".join("%.3f" % a for a in un), err))
    eta = 0.05
    xic = mp.mpc(2.1, -eta)
    ec = complex(mp.e1(xic))
    G = level_setup(ec)
    P, H, Q, _ = ph(xic)
    V = -level_lstar(G)
    ok &= report("L7-loops", abs(V - float(mp.re(Q))) < 0.003, "xi = 2.1 - 0.05i, e = %.4f%+.4fi: the loops of Re psi leave Delta first at T0: V = %.4f against Re Q_- = %.4f (Re P %.4f)" % (ec.real, ec.imag, V, float(mp.re(Q)), float(mp.re(P))))
    return ok


def index_remark():
    """The remark on the index: index = M(after) - M(before), M = zeros of D(., w) in the lower half of a small disc,
    and index <= m = multiplicity of xi0 (here 1: D_xi != 0)"""
    xz, wz = 0.5038236711725032, 3.978969507370368
    eps = 0.05

    def winding_below(w):
        n = 40
        arc = [xz + eps * cmath.exp(1j * (math.pi + math.pi * k / n)) for k in range(n + 1)]
        real = [xz - eps + 2 * eps * k / n for k in range(n + 1)]
        pa = []
        for z in arc + real:
            d, K, rel = dauto(w, z)
            pa.append(cplx(d))
        steps = [abs(wrap(cmath.phase(b) - cmath.phase(a))) for a, b in zip(pa[:-1], pa[1:])]
        if max(steps[: n] + steps[n + 1 :]) > 1.2:
            raise RuntimeError("phase step too large on the contour")
        # arc left -> right, then the real segment right -> left
        arc_ch = sum(wrap(cmath.phase(b) - cmath.phase(a)) for a, b in zip(pa[: n + 1][:-1], pa[: n + 1][1:]))
        real_ch = sum(wrap(cmath.phase(b) - cmath.phase(a)) for a, b in zip(pa[n + 1 :][:-1], pa[n + 1 :][1:]))
        return (arc_ch - real_ch) / (2 * math.pi)

    dw = 0.02
    before, after = winding_below(wz - dw), winding_below(wz + dw)
    d0 = Dxw(xz, wz)
    h = 1e-6
    dxi = abs((Dxw(xz + h, wz) - d0) / h)
    if MUT == "index":
        before, after = after, before
    ok = report("index", abs(after - before - 1) < 0.05 and abs(before - round(before)) < 0.05 and abs(after - round(after)) < 0.05 and dxi > 1.0, "zero (%.6f, %.6f): zeros of D(., w) below the axis in the disc of radius %.2f about xi0: %.3f at w - %.2f, %.3f at w + %.2f; index = after - before = %.3f (the sign of the Jacobian gave +1); |D_xi| = %.3g so m = 1" % (xz, wz, eps, before, dw, after, dw, after - before, dxi))
    return ok


def a2range():
    """A2's form at real xi in (1.57, 2.1], the set of step 3 of Lemma 11: ln|D| = w^2 Re Q_- + pi w + c ln w + d and
    arg D = w^2 Im Q_- + w ln|S_T| + c ln w + d on w in [4.5, 8], and no zero of D on w in [3, 8]"""
    out = POS[1] if len(POS) > 1 else None
    ok = True
    fs = [lambda w: math.log(w), lambda w: 1.0]
    rows = []
    for xi in [float(v) for v in OPT["xis"].split(",")] if "xis" in OPT else (1.6, 1.7, 1.8, 1.9, 2.0):
        ws = [3.0, 3.1, 3.2] + [3.45 + 0.25 * i for i in range(19)]
        P, H, Q, e = ph(mp.mpc(xi, -1e-9))
        qre, qim = float(mp.re(Q)), float(mp.im(Q))
        if MUT == "q":
            qre += 0.3
        lnST = float(mp.log(mp.e ** xi * mp.e1(xi) / 2))
        vals = []
        for w in ws:
            d, K, rel = dauto(w, xi)
            vals.append(cplx(d))
            rows.append((xi, w, vals[-1].real, vals[-1].imag))
        arg = unwrap_pred(ws, [cmath.phase(z) for z in vals])
        sel = [i for i, w in enumerate(ws) if w >= 4.5]
        cr, er = polyfit_ls([ws[i] for i in sel], [math.log(abs(vals[i])) - qre * ws[i] ** 2 - math.pi * ws[i] for i in sel], fs)
        ci, ei = polyfit_ls([ws[i] for i in sel], [arg[i] - qim * ws[i] ** 2 - lnST * ws[i] for i in sel], fs)
        okx = er < 0.05 and ei < 0.1 and min(abs(z) for z in vals) > 1.0
        ok &= report("A2-range", okx, "xi = %.1f: Re Q_- = %.5f, ln|D| - w^2 Re Q_- - pi w = %.2f ln w + %.2f (residual %.1e); arg D - w^2 Im Q_- - w ln|S_T|: residual %.1e rad; min |D| %.3g" % (xi, qre, cr[0], cr[1], er, ei, min(abs(z) for z in vals)))
    if out:
        with open(out, "w") as f:
            f.write("xi,omega,re_D,im_D\n")
            for r in rows:
                f.write("%.4f,%.4f,%.17g,%.17g\n" % r)
    return ok


def far():
    """Far out (r >= 3.8): |1 - n| <= 0.7 e^(-Re t) on Re t >= r/2 = 1.9, and the two constants of the quarter circle step"""
    import numpy as np

    worst = 0.0
    for sx in np.linspace(0.0, 12.0, 121):
        for x0 in (1.9, 2.5, 4.0):
            t = mp.mpc(x0, sx)
            t = t - 2j * mp.pi * round(float(t.imag) / (2 * math.pi))
            N = mp.exp(-t - mp.euler)
            for _ in range(60):
                step = (mp.e1(N) - t) / (-mp.e ** (-N) / N)
                if abs(step) > 0.3 * abs(N):
                    step = step * 0.3 * abs(N) / abs(step)
                N = N - step
            if abs(mp.e1(N) - t) > 1e-10:
                raise RuntimeError("E1 inverse did not converge at t = %s" % t)
            worst = max(worst, float(abs(1 - mp.e ** (-N)) * mp.exp(x0)))
    cst = 0.35 * math.exp(-1.9) * (1 + math.pi / 2)
    lim = 0.7 * (0.5 if MUT == "far" else 1.0)
    ok = report("far", worst <= lim and cst < 0.14, "sup of |1 - n| e^(Re t) on Re t = 1.9, 2.5, 4 (|Im t| <= 12): %.4f (note: 0.7); 0.35 e^(-1.9) (1 + pi/2) = %.4f (note: < 0.14, against 1/2 of the leading term)" % (worst, cst))
    return ok


def cont():
    """the analytic solution at the zero of CSS.md, continued from S = 0.05 to S = 60 along the real axis"""
    xz, wz = 0.5038236711725032, 3.978969507370368
    if MUT == "off":
        wz += float(OPT.get("dw", 0.05))
    old = ctx.prec
    ctx.prec = 300
    try:
        sy = Sys(wz, xz)
        ser = series0(sy, 90)
        S0 = acb(0.05)
        terms = [float(abs(ser[0][k] * S0**k).mid()) for k in range(1, 91)]
        kmin = 1 + min(range(90), key=lambda k: terms[k])
        y0 = [sum(c * S0**k for k, c in enumerate(comp[:kmin])) for comp in ser]
        y, n, fail = sy.line(0.05, 60.0, y0, 80, 200)
    finally:
        ctx.prec = old
    u, v, N, C = [cplx(c) for c in y]
    ok = fail is None and abs(u) < 2 and abs(N) < 2 and 1 <= C.real < 5
    return report("cont", ok, "analytic solution at the zero (0.50382367, 3.97896951) from S = 0.05 to 60 in %d Taylor steps: %s; at S = 60 u = %.4f%+.4fi, N = %.5f, C = %.4f" % (n, "no step collapse" if fail is None else "step collapsed at S = %.3f" % fail, u.real, u.imag, N.real, C.real))


def main():
    cmd = POS[0] if POS else ""
    fn = {"derive": derive, "dtest": dtest, "consts": consts, "a2": a2, "a3": a3, "count": count, "cont": cont, "levels": levels, "c2": c2, "c3": c3, "lemma11": lemma11, "stokes": stokes, "sheet": sheet, "index": index_remark, "a2range": a2range, "far": far}.get(cmd)
    if fn is None:
        print(__doc__)
        return 2
    return 0 if fn() else 1


if __name__ == "__main__":
    sys.exit(main())
