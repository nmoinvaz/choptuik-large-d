#!/usr/bin/env python3
"""Independent review checks for proof/LADDER_ENDLESS.md (#1326). Shares no code with ladder_endless.py.

The reduced system (1.2) of the note, in the unknowns (u, v, N, C), solved in ball arithmetic (python-flint acb):

    4 S^2 C u' = w^2 C^2 (u-1) + 4 S^2 N u^2 v - 2 S C (u + i w u^2)
    4 S^2 C v' = w^2 C^2 (v-1) + 4 S^2 N v^2 u - 2 S C (v - i w v^2)
    2 S N' = i w N (u - v),   C' = 2 N u v,   center (1, 1, xi, 1).

    derive            sympy: the residual of (1.1) and (1.2) against Phi_s = Phi_ll, c_s = |Phi_l|^2 c, and of (4.1)
    dval W XI [RHO]  D(xi, omega) from the Stokes jump at S = rho (series at S0 = -rho, half circles above and below)
    dtest             D at the first known zero (must be about 0), D* = -conj(D) at real xi, rho dependence
    Each check exits 1 when it fails.  --mutate=NAME breaks the named input (see each command).
"""

import cmath
import math
import os
import sys

from flint import acb, arb, ctx

OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate")
VERB = OPT.get("verbose") not in (None, "0")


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
        for comp in ser:
            for k in range(K - 4, K + 1):
                a = abs(comp[k])
                a = float(a.abs_upper().mid()) if hasattr(a, "abs_upper") else float(a.mid())
                if a > 0:
                    hk = (eps / a) ** (1.0 / k)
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
        eps = 2.0 ** (-eps_bits)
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
        eps = 2.0 ** (-eps_bits)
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
        return Du, Dv, bits, nst
    finally:
        ctx.prec = old
