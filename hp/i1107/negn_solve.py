#!/usr/bin/env python3
"""Form S in the rescaled field P = sqrt(n) p, at either sign of e = 1/n = 1/(D - 2) (#1107, notes/NEG_N.md).

The equations (hp/src/form_s.rs with p = P/sqrt(n), m = M/sqrt(n); hp/i1107/negn_derive.py checks 1-2):

  x c_x         = G,                                       G = (n-1) c (1/B - 1)
  x (x - c) P_x = -omega x P_th + G P - c P + (n/2) c (P + M)
  x (x + c) M_x = -omega x M_th - G M + c M - (n/2) c (P + M)
  omega B_th    = [(n-1) + q] B - (n-1),                   q = e ((x - c) P^2 + (x + c) M^2)/x

All coefficients are rational in e, so the branch continued from e > 0 is real in (P, M, c, B) at e < 0.

Discretization: theta on N = 2M points (one period of tau), P, M odd (f(th + pi) = -f(th)), c, B even, d/dth by the
Fourier differentiation matrix (Nyquist mode zeroed). In x:
  * the centre series (x = 0, the regular branch: U = P + M even, V = P - M odd, V_1 = 2 P1), to order kc, with data
    P1, c0; at e < 0 the order kr, the even k nearest 1 - n, is solved from the row c0 (kr + n - 1) U_kr = RHS with
    U_kr an unknown (resonances at n = 1 - k, negn_derive.py check 4), so the formulation is analytic through n = 1 - kr;
  * the horizon series (u = 1 - x, c(1) = 1, the regular branch) to order ks, with data M_h = M(x = 1);
  * optionally a segment integrated by DOP853 (scipy) from the centre series' point xc out to xm (for e > 0) or from
    the horizon series' point 1 - uh in to xm (for e < 0), the directions in which the fast mode decays.
Unknowns z (half grids): P1 (M), c0 (M), M_h (M), Delta, [U_kr (M)]. Rows: P, M, c of the two sides at xm (M each), the
phase row sum_j P1(th_j) sin(th_j) = 0, [the resonance row (M)].

Newton's Jacobian is formed by complex steps (every operation is complex-analytic; the integrator's step control sees
only |y|, which a step of 1e-30 does not change).

    python3 negn_solve.py state STATE.npz --M 16 ...     # map an hp form A state (zh, zl, meta) and solve at its D
"""
import argparse
import json
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp


def diff_matrix(N):
    """Fourier differentiation matrix on N equispaced points (N even), Nyquist mode zeroed"""
    k = np.fft.fftfreq(N, 1.0 / N)
    k[N // 2] = 0.0
    E = np.eye(N)
    D = np.real(np.fft.ifft(1j * k[:, None] * np.fft.fft(E, axis=0), axis=0))
    return D


class Problem:
    def __init__(self, e, M=16, kc=120, ks=60, xm=0.6, xc=None, uh=None, rtol=1e-13, atol=1e-15, resonance="auto",
                 mutate=None):
        self.e = float(e)
        self.n = 1.0 / self.e
        self.M = int(M)
        self.N = 2 * self.M
        self.kc, self.ks = int(kc), int(ks)
        self.xm = float(xm)
        self.xc = self.xm if xc is None else float(xc)  # where the centre series is summed
        self.uh = (1.0 - self.xm) if uh is None else float(uh)  # where the horizon series is summed
        self.rtol, self.atol = rtol, atol
        self.th = 2 * np.pi * np.arange(self.N) / self.N
        self.D = diff_matrix(self.N)
        self.I = np.eye(self.N)
        self.mutate = mutate
        # sign of the matter source: +e is the continuation; the control 'coupling' uses |e| (real p at n < 0)
        self.qsign = self.e if mutate != "coupling" else abs(self.e)
        kr = None
        if resonance == "auto" and self.n < 0:
            kr = int(2 * round((1.0 - self.n) / 2.0))
            if kr < 2:
                kr = 2
        elif isinstance(resonance, int):
            kr = resonance
        self.kr = kr
        if self.kr is not None and self.kr > self.kc:
            raise ValueError("resonant order %d above kc %d" % (self.kr, self.kc))
        self.nz = 3 * self.M + 1 + (self.M if self.kr is not None else 0)
        self.nrow = self.nz

    # ---- grid helpers -------------------------------------------------------------------------------------------
    def odd(self, h):
        return np.concatenate([h, -h])

    def even(self, h):
        return np.concatenate([h, h])

    def unpack(self, z):
        M = self.M
        P1 = self.odd(z[0:M])
        c0 = self.even(z[M:2 * M])
        Mh = self.odd(z[2 * M:3 * M])
        Delta = z[3 * M]
        W = self.odd(z[3 * M + 1:4 * M + 1]) if self.kr is not None else None
        return P1, c0, Mh, Delta, W

    # ---- centre series --------------------------------------------------------------------------------------------
    def centre_series(self, P1, c0, omega, W=None):
        n, e, kc = self.n, self.qsign, self.kc
        D = self.D
        dt = np.result_type(P1, c0, omega, complex if W is not None and np.iscomplexobj(W) else float)
        Z = lambda: np.zeros(self.N, dtype=dt)  # noqa: E731
        U = [Z() for _ in range(kc + 1)]
        V = [Z() for _ in range(kc + 1)]
        C = [Z() for _ in range(kc + 1)]
        X = [Z() for _ in range(kc + 1)]
        Y = [Z() for _ in range(kc + 1)]
        G = [Z() for _ in range(kc + 1)]
        Q = [Z() for _ in range(kc + 1)]
        CU = [Z() for _ in range(kc + 1)]
        V[1] = 2 * P1
        C[0] = c0 + 0 * P1
        AX = omega * D - (n - 1) * self.I
        AXlu = np.linalg.inv(AX)  # constant operator; inverse is fine at N <= 64 and keeps the code complex-analytic
        res_rhs = None
        for k in range(2, kc + 1):
            if k % 2 == 0:
                rhs = (k - 1) * V[k - 1] + omega * (D @ V[k - 1])
                for i in range(2, k - 1, 2):
                    rhs = rhs - (C[i] * (k - i + n - 1) + G[i]) * U[k - i]
                if self.kr is not None and k == self.kr:
                    res_rhs = rhs
                    U[k] = W
                else:
                    U[k] = rhs / (c0 * (k + n - 1))
                # (C U)_k = sum_i C_i U_(k-i), U_0 = 0
                s = Z()
                for i in range(0, k - 1, 2):
                    s = s + C[i] * U[k - i]
                CU[k] = s
                # Q_k = e [ (U U + V V)_k / 2 - (C U V)_(k+1) ]
                s2 = Z()
                for i in range(2, k - 1, 2):
                    s2 = s2 + U[i] * U[k - i]
                for i in range(1, k, 2):
                    s2 = s2 + V[i] * V[k - i]
                cuv = Z()
                for j in range(1, k, 2):
                    cuv = cuv + CU[k + 1 - j] * V[j]
                Q[k] = e * (s2 / 2 - cuv)
                r = Q[k].copy()
                for i in range(2, k - 1, 2):
                    r = r + Q[i] * X[k - i]
                X[k] = AXlu @ r
                y = X[k].copy()
                for i in range(2, k - 1, 2):
                    y = y - X[i] * Y[k - i]
                Y[k] = y
                g = Z()
                for i in range(0, k - 1, 2):
                    g = g + C[i] * Y[k - i]
                G[k] = -(n - 1) * g
                C[k] = G[k] / k
            else:
                rhs = (k - 1) * U[k - 1] + omega * (D @ U[k - 1])
                for i in range(2, k, 2):
                    rhs = rhs - (C[i] * (k - i - 1) + G[i]) * V[k - i]
                V[k] = rhs / (c0 * (k - 1))
        return dict(U=U, V=V, C=C, res_rhs=res_rhs)

    def centre_eval(self, S, x):
        U, V, C = S["U"], S["V"], S["C"]
        kc = self.kc
        P = sum((U[k] + V[k]) / 2 * x ** k for k in range(1, kc + 1))
        Mf = sum((U[k] - V[k]) / 2 * x ** k for k in range(1, kc + 1))
        c = sum(C[k] * x ** k for k in range(0, kc + 1, 2))
        tail = max(np.max(np.abs(U[k] * x ** k)) + np.max(np.abs(V[k] * x ** k)) for k in range(kc - 3, kc + 1))
        return P, Mf, c, float(tail)

    # ---- horizon series -------------------------------------------------------------------------------------------
    def horizon_series(self, Mh, omega):
        n, e, ks = self.n, self.qsign, self.ks
        D, I = self.D, self.I
        dt = np.result_type(Mh, omega)
        Z = lambda: np.zeros(self.N, dtype=dt)  # noqa: E731
        p = [Z() for _ in range(ks + 2)]
        m = [Z() for _ in range(ks + 2)]
        c = [Z() for _ in range(ks + 2)]
        B = [Z() for _ in range(ks + 1)]
        R = [Z() for _ in range(ks + 1)]
        G = [Z() for _ in range(ks + 1)]
        q = [Z() for _ in range(ks + 1)]
        p2 = [Z() for _ in range(ks + 1)]
        m2 = [Z() for _ in range(ks + 2)]
        S = [Z() for _ in range(ks + 1)]
        m[0] = Mh + 0 * omega
        c[0] = np.ones(self.N, dtype=dt)
        xs = lambda j: 1.0 if j == 0 else (-1.0 if j == 1 else 0.0)  # noqa: E731

        def xmc(j):  # (x - c)_j
            return xs(j) - c[j]

        def xpc(j):  # (x + c)_j
            return xs(j) + c[j]

        def Aj(j):  # x (x - c)
            return xmc(j) - (xmc(j - 1) if j >= 1 else 0)

        def Bqj(j):  # x (x + c)
            return xpc(j) - (xpc(j - 1) if j >= 1 else 0)

        m2[0] = m[0] * m[0]
        S[0] = xpc(0) * m2[0]
        q[0] = e * S[0]
        AB = omega * D - (n - 1) * I - np.diag(q[0])
        ABi = np.linalg.inv(AB)
        B[0] = ABi @ (-(n - 1) * np.ones(self.N))
        R[0] = 1 / B[0]
        G[0] = (n - 1) * (R[0] - 1)
        c[1] = -G[0]
        G0 = G[0]
        L0 = omega * D + np.diag(1 - G0 - n / 2)
        p[0] = np.linalg.solve(L0, (n / 2) * m[0])
        p2[0] = p[0] * p[0]

        def m_next(k):
            # 2 (k+1) m_(k+1) = -sum_(j=1..k) Bq_j (k-j+1) m_(k-j+1) + omega (D m_k - D m_(k-1)) + (G m)_k - (c m)_k
            #                   + (n/2) (c (p + m))_k
            s = Z()
            for j in range(1, k + 1):
                s = s - Bqj(j) * (k - j + 1) * m[k - j + 1]
            s = s + omega * (D @ m[k]) - (omega * (D @ m[k - 1]) if k >= 1 else 0)
            for i in range(0, k + 1):
                s = s + G[i] * m[k - i] - c[i] * m[k - i] + (n / 2) * c[i] * (p[k - i] + m[k - i])
            return s / (2 * (k + 1))

        m[1] = m_next(0)
        for k in range(1, ks + 1):
            m2[k] = sum(m[i] * m[k - i] for i in range(0, k + 1))
            # S_k = sum_(l>=1) (x-c)_l (p^2)_(k-l) + sum_(l>=0) (x+c)_l (m^2)_(k-l); q = e S / x, 1/x = sum u^j
            s = Z()
            for l_ in range(1, k + 1):
                s = s + xmc(l_) * p2[k - l_]
            for l_ in range(0, k + 1):
                s = s + xpc(l_) * m2[k - l_]
            S[k] = s
            q[k] = e * sum(S[j] for j in range(0, k + 1))
            r = Z()
            for i in range(1, k + 1):
                r = r + q[i] * B[k - i]
            B[k] = ABi @ r
            rr = Z()
            for i in range(1, k + 1):
                rr = rr + B[i] * R[k - i]
            R[k] = -R[0] * rr
            cr = sum(c[i] * R[k - i] for i in range(0, k + 1))
            G[k] = (n - 1) * (cr - c[k])
            c[k + 1] = (k * c[k] - G[k]) / (k + 1)
            # p_k
            rhs = Z()
            for j in range(2, k + 2):
                rhs = rhs + Aj(j) * (k - j + 1) * p[k - j + 1]
            rhs = rhs + omega * (D @ p[k - 1])
            for i in range(1, k + 1):
                rhs = rhs + G[i] * p[k - i] - c[i] * p[k - i] + (n / 2) * c[i] * (p[k - i] + m[k - i])
            rhs = rhs + (n / 2) * m[k]
            Lk = omega * D + np.diag((1 - G0) * (k + 1) - n / 2)
            p[k] = np.linalg.solve(Lk, rhs)
            p2[k] = sum(p[i] * p[k - i] for i in range(0, k + 1))
            m[k + 1] = m_next(k)
        return dict(p=p, m=m, c=c)

    def horizon_eval(self, S, u):
        ks = self.ks
        P = sum(S["p"][k] * u ** k for k in range(0, ks + 1))
        Mf = sum(S["m"][k] * u ** k for k in range(0, ks + 1))
        c = sum(S["c"][k] * u ** k for k in range(0, ks + 1))
        tail = max(np.max(np.abs(S["p"][k] * u ** k)) + np.max(np.abs(S["m"][k] * u ** k)) for k in range(ks - 3, ks + 1))
        return P, Mf, c, float(tail)

    # ---- the ODE in x -------------------------------------------------------------------------------------------
    def rhs(self, x, y, omega):
        N, n, e = self.N, self.n, self.qsign
        P, Mf, c = y[:N], y[N:2 * N], y[2 * N:]
        q = e * ((x - c) * P * P + (x + c) * Mf * Mf) / x
        B = np.linalg.solve(omega * self.D - (n - 1) * self.I - np.diag(q), -(n - 1) * np.ones(N))
        G = (n - 1) * c * (1 / B - 1)
        cx = G / x
        Px = (-omega * x * (self.D @ P) + G * P - c * P + (n / 2) * c * (P + Mf)) / (x * (x - c))
        Mx = (-omega * x * (self.D @ Mf) - G * Mf + c * Mf - (n / 2) * c * (P + Mf)) / (x * (x + c))
        return np.concatenate([Px, Mx, cx])

    def integrate(self, y0, xa, xb, omega):
        sol = solve_ivp(lambda x, y: self.rhs(x, y, omega), (xa, xb), y0, method="DOP853", rtol=self.rtol,
                        atol=self.atol)
        if sol.status != 0:
            raise RuntimeError("integration failed: " + sol.message)
        self.nfev = sol.nfev
        return sol.y[:, -1]

    # ---- the residual -------------------------------------------------------------------------------------------
    def residual(self, z, diag=False):
        P1, c0, Mh, Delta, W = self.unpack(z)
        omega = 2 * np.pi / Delta
        Sc = self.centre_series(P1, c0, omega, W)
        Pc, Mc, Cc, tail_c = self.centre_eval(Sc, self.xc)
        if self.xc != self.xm:
            yc = self.integrate(np.concatenate([Pc, Mc, Cc]), self.xc, self.xm, omega)
            Pc, Mc, Cc = yc[:self.N], yc[self.N:2 * self.N], yc[2 * self.N:]
        Sh = self.horizon_series(Mh, omega)
        Ph, Mhh, Ch, tail_h = self.horizon_eval(Sh, self.uh)
        if abs((1 - self.uh) - self.xm) > 1e-15:
            yh = self.integrate(np.concatenate([Ph, Mhh, Ch]), 1 - self.uh, self.xm, omega)
            Ph, Mhh, Ch = yh[:self.N], yh[self.N:2 * self.N], yh[2 * self.N:]
        M = self.M
        rows = [(Pc - Ph)[:M], (Mc - Mhh)[:M], (Cc - Ch)[:M], np.array([np.sum(P1 * np.sin(self.th))])]
        if self.kr is not None:
            rows.append(((c0 * (self.kr + self.n - 1)) * W - Sc["res_rhs"])[:M])
        F = np.concatenate(rows)
        if diag:
            return F, dict(tail_c=tail_c, tail_h=tail_h)
        return F

    def jacobian(self, z, h=1e-30):
        nz = len(z)
        J = np.zeros((self.nrow, nz))
        for j in range(nz):
            zc = z.astype(complex)
            zc[j] += 1j * h
            J[:, j] = np.imag(self.residual(zc)) / h
        return J

    def newton(self, z, tol=1e-12, it_max=20, verbose=True, log=None):
        z = np.array(z, float)
        hist = []
        F, dg = self.residual(z, diag=True)
        nF = np.max(np.abs(F))
        for it in range(it_max):
            J = self.jacobian(z)
            sv = np.linalg.svd(J, compute_uv=False)
            dz = np.linalg.solve(J, -F)
            lam = 1.0
            while True:
                z1 = z + lam * dz
                try:
                    F1, dg1 = self.residual(z1, diag=True)
                    nF1 = np.max(np.abs(F1))
                except (RuntimeError, np.linalg.LinAlgError, FloatingPointError, ValueError):
                    nF1 = np.inf
                if np.isfinite(nF1) and (nF1 < nF or lam < 1e-3):
                    break
                lam /= 2
            rec = dict(it=it, F=float(nF), F1=float(nF1), lam=lam, Delta=float(z1[3 * self.M]), smin=float(sv[-1]),
                       smax=float(sv[0]), dz=float(np.max(np.abs(lam * dz))), tail_c=dg1.get("tail_c") if np.isfinite(nF1) else None,
                       tail_h=dg1.get("tail_h") if np.isfinite(nF1) else None)
            hist.append(rec)
            if verbose:
                print(json.dumps(rec), flush=True)
            if log is not None:
                log.write(json.dumps(rec) + "\n")
                log.flush()
            if not np.isfinite(nF1):
                break
            fall = nF / max(nF1, 1e-300)
            z, F, nF = z1, F1, nF1
            if nF < tol:
                break
            if fall < 10 and it >= 2:  # the floor: a step that cuts max |F| by less than 10x ends the run
                break
        return z, nF, hist


# ---- hp state import --------------------------------------------------------------------------------------------
def load_hp_state(path, M_out):
    """an hp form A state (zh, zl, meta: D, M, nodes) -> (e, z) in this solver's layout on M_out half-grid points,
    rotated so that the phase row holds"""
    d = np.load(path, allow_pickle=True)
    meta = json.loads(str(d["meta"]))
    z = np.asarray(d["zh"], float) + np.asarray(d["zl"], float)
    Mh_, K = meta["M"], len(meta["nodes"])
    L = 4 * Mh_ * (K + 1) + 1
    if len(z) != L:
        raise ValueError("state length %d, form A layout %d" % (len(z), L))
    p1 = z[0:Mh_]
    c0 = z[Mh_:2 * Mh_]
    mh = z[L - 1 - 2 * Mh_:L - 1 - Mh_]
    Delta = z[L - 1]
    n = meta["D"] - 2
    return resample(meta["D"], p1 * np.sqrt(n), c0, mh * np.sqrt(n), Delta, M_out)


def resample(D, P1h, c0h, Mhh, Delta, M_out):
    Min = len(P1h)
    Nin, Nout = 2 * Min, 2 * M_out
    full = lambda h, s: np.concatenate([h, s * h])  # noqa: E731
    fP, fc, fM = np.fft.fft(full(P1h, -1)), np.fft.fft(full(c0h, 1)), np.fft.fft(full(Mhh, -1))
    phi = -np.angle(fP[1])
    k = np.fft.fftfreq(Nin, 1.0 / Nin)

    def out(F):
        F = F * np.exp(1j * k * phi)
        G = np.zeros(Nout, complex)
        for kk in range(-(M_out - 1), M_out):
            G[kk % Nout] = F[kk % Nin] * Nout / Nin
        return np.real(np.fft.ifft(G))

    P1, c0, Mh = out(fP), out(fc), out(fM)
    z = np.concatenate([P1[:M_out], c0[:M_out], Mh[:M_out], [Delta]])
    return 1.0 / (D - 2), z


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("state")
    ap.add_argument("--M", type=int, default=16)
    ap.add_argument("--kc", type=int, default=120)
    ap.add_argument("--ks", type=int, default=60)
    ap.add_argument("--xm", type=float, default=0.6)
    ap.add_argument("--xc", type=float, default=None)
    ap.add_argument("--uh", type=float, default=None)
    ap.add_argument("--it", type=int, default=12)
    ap.add_argument("--mutate", default=None)
    a = ap.parse_args()
    e, z = load_hp_state(a.state, a.M)
    pr = Problem(e, M=a.M, kc=a.kc, ks=a.ks, xm=a.xm, xc=a.xc, uh=a.uh, mutate=a.mutate)
    t0 = time.time()
    F, dg = pr.residual(z, diag=True)
    print("D %.6f e %.6f n %.4f: start max|F| %.3e tails %s (%.1f s)" % (1 / e + 2, e, 1 / e, np.max(np.abs(F)), dg,
                                                                        time.time() - t0), flush=True)
    z, nF, hist = pr.newton(z, it_max=a.it)
    print("Delta %.15f max|F| %.3e" % (z[3 * a.M], nF))


if __name__ == "__main__":
    main()
