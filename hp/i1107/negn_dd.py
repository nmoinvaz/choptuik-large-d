#!/usr/bin/env python3
"""Form S in P = sqrt(n) p at either sign of e = 1/n = 1/(D - 2), in double-double (#1107 step 2, notes/NEG_N.md 2).

The equations, unknowns and rows are those of negn_solve.py (the f64 prototype, whose docstring states them):

  x c_x         = G,                                       G = (n-1) c (1/B - 1)
  x (x - c) P_x = -omega x P_th + G P - c P + (n/2) c (P + M)
  x (x + c) M_x = -omega x M_th - G M + c M - (n/2) c (P + M)
  omega B_th    = [(n-1) + q] B - (n-1),                   q = e ((x - c) P^2 + (x + c) M^2)/x

on N = 2M points in theta (P, M odd under theta -> theta + pi, c and B even; d/dth by the Fourier differentiation
matrix, Nyquist mode zeroed). Here every operation is in double-double (multidouble's elementwise kernels, ddarr.py):
the centre series (x = 0, regular branch, order kc) and the horizon series (u = 1 - x, regular branch, order ks) are
summed at the matching point xm (a dyadic, so that u = 1 - xm is exact), with no integration between them.

Unknowns z (half grids): P1 (M), c0 (M), M_h (M), Delta, [W = xm^kr U_kr (M), at e < 0]. Rows: P, M, c of the two sides
at xm (M each), the phase row sum_j P1(th_j) sin(th_j) = 0, [the resonance row xm^kr (c0 (kr + n - 1) U_kr - RHS_kr)
(M)], kr the even order nearest 1 - n (negn_derive.py check 4).

With jP (Galerkin truncation of P1): P1 = B a, B the orthonormal half-grid basis sqrt(2/M) (cos j th, sin j th) of the
odd harmonics j <= jP, and the P rows are projected, B^T (P_c - P_h). P1's high harmonics are the Jacobian's weak
directions (singular values 4e-7 at j = 9 to 8e-11 at j = 15, M 16, D 30); holding them at zero makes the truncated
problem's branch analytic in e with a fixed unknown space, at a cost in Delta measured against two jP.

The Jacobian is formed by central differences of the double-double residual (step 1e-10 of each unknown's scale), so
that its error, about 1e-20 relative, is far below the weak directions' 1e-14 (negn_solve.py, M 16, D 30).

    python3 negn_dd.py state STATE.npz --M 16 [--kc 160 --ks 80 --xm 0.59375] [--jP 7] [--procs 2] [--out OUT.jsonl]
"""
import argparse
import json
import multiprocessing as mpc
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mpmath as mp  # noqa: E402
import multidouble as md  # noqa: E402
import numpy as np  # noqa: E402

import ddarr as Q  # noqa: E402

DPS = 40   # set in main(), so that an import leaves the caller's precision alone
with mp.workdps(DPS):
    TWO_PI = Q.from_mp(2 * mp.pi)


def diff_matrix_dd(N):
    """Fourier differentiation matrix on N equispaced points, N even: D_ij = (1/2) (-1)^(i-j) cot(pi (i-j)/N)
    (Trefethen, Spectral Methods in MATLAB, SIAM 2000, ch. 3; the Nyquist mode is differentiated to zero)"""
    rows = []
    for i in range(N):
        r = []
        for j in range(N):
            r.append(mp.mpf(0) if i == j else mp.mpf(0.5) * (-1) ** ((i - j) % 2) * mp.cot(mp.pi * (i - j) / N))
        rows.append(r)
    return Q.from_mp(rows)


def inv_dd(A):
    """inverse of a dd matrix, column by column with multidouble's dd_solve"""
    N = A[0].shape[0]
    H, L = np.zeros((N, N)), np.zeros((N, N))
    z = np.zeros(N)
    for j in range(N):
        ej = np.zeros(N)
        ej[j] = 1.0
        h, l_ = Q.solve(A, (ej, z))
        H[:, j], L[:, j] = h, l_
    return (H, L)


def col(a):
    return (a[0][:, None], a[1][:, None])


def horner(S, x, kmax):
    """sum_(k <= kmax) S_k x^k, S a dd (orders, N) series, x a float"""
    h, l_ = md.dd_horner(np.ascontiguousarray(S[0][:kmax + 1]), np.ascontiguousarray(S[1][:kmax + 1]), float(x))
    return (np.asarray(h), np.asarray(l_))


class ProblemDD:
    def __init__(self, M=16, kc=160, ks=80, xm=0.59375, kr=None, mutate=None, jP=None, xh=None, nsteps=1, kt=80):
        self.M, self.N = int(M), 2 * int(M)
        self.kc, self.ks = int(kc), int(ks)
        self.xm = float(xm)
        # with xh: the horizon series is summed at xh and carried inward to xm by nsteps Taylor steps of order kt about
        # regular points (regular_series); the centre series is summed at xm
        self.xh = None if xh is None else float(xh)
        self.nsteps, self.kt = int(nsteps), int(kt)
        for v in (self.xm, self.xh if self.xh is not None else 0.0):
            if mp.mpf(v) * 2 ** 20 != int(mp.mpf(v) * 2 ** 20):
                raise ValueError("xm and xh must be multiples of 2^-20, so that 1 - x and the steps are exact")
        if self.xh is not None:
            hstep = (self.xh - self.xm) / self.nsteps
            if not self.xh > self.xm or mp.mpf(hstep) * 2 ** 20 != int(mp.mpf(hstep) * 2 ** 20):
                raise ValueError("need xh > xm and (xh - xm)/nsteps a multiple of 2^-20")
            self.xnodes = [self.xh - i * hstep for i in range(self.nsteps + 1)]
        self.uh = 1.0 - (self.xm if self.xh is None else self.xh)
        self.kr = kr
        self.mutate = mutate
        N, M = self.N, self.M
        Dm = diff_matrix_dd(N)
        # half-grid operators: f(th + pi) = -f(th) (odd) or +f(th) (even) folds D onto the first M points; the
        # odd and even subspaces never mix, so an operator near-singular on one cannot spoil a solve on the other
        blk = lambda a, i, j: (a[0][i:i + M, j:j + M], a[1][i:i + M, j:j + M])  # noqa: E731
        self.Do = Q.sub(blk(Dm, 0, 0), blk(Dm, 0, M))
        self.De = Q.add(blk(Dm, 0, 0), blk(Dm, 0, M))
        self.I = Q.dd(np.eye(M))
        self.one = Q.dd(np.ones(M))
        self.sin = Q.from_mp([mp.sin(2 * mp.pi * j / N) for j in range(M)])
        self.jP = None if jP is None or jP >= M - 1 else int(jP)
        if self.jP is None:
            self.nP = M
        else:
            th = [2 * mp.pi * i / N for i in range(M)]
            w = mp.sqrt(mp.mpf(2) / M)
            cols = []
            for j in range(1, self.jP + 1, 2):
                cols.append([w * mp.cos(j * t) for t in th])
                cols.append([w * mp.sin(j * t) for t in th])
            self.nP = len(cols)
            BT = Q.from_mp(cols)  # (nP, M)
            self.BT = (np.ascontiguousarray(BT[0]), np.ascontiguousarray(BT[1]))
            self.B = (np.ascontiguousarray(BT[0].T), np.ascontiguousarray(BT[1].T))

    @property
    def iD(self):
        """the index of Delta in z"""
        return self.nP + 2 * self.M

    @property
    def nz(self):
        return self.iD + 1 + (self.M if self.kr is not None else 0)

    def summary(self, z):
        """per-point extremes for the records: c0 (its growth marks the slow-manifold candidate), P1, M_h, W"""
        M, iD = self.M, self.iD
        v = z[0] + z[1]
        P1 = v[:M] if self.jP is None else self.B[0] @ v[:self.nP]
        out = dict(c0_max=float(v[iD - 2 * M:iD - M].max()), c0_min=float(v[iD - 2 * M:iD - M].min()),
                   P1_max=float(np.abs(P1).max()), Mh_max=float(np.abs(v[iD - M:iD]).max()))
        if self.kr is not None:
            out["W_max"] = float(np.abs(v[iD + 1:iD + 1 + M]).max())
        return out

    def delta(self, z):
        i = self.iD
        return mp.mpf(float(z[0][i])) + mp.mpf(float(z[1][i]))

    def to_full(self, z):
        """z -> the untruncated layout (P1 on the M half-grid points)"""
        if self.jP is None:
            return z
        P1 = Q.matvec(self.B, (z[0][:self.nP], z[1][:self.nP]))
        return (np.concatenate([P1[0], z[0][self.nP:]]), np.concatenate([P1[1], z[1][self.nP:]]))

    def from_full(self, z):
        """the untruncated layout -> z (P1 projected onto the odd harmonics <= jP)"""
        if self.jP is None:
            return z
        a = Q.matvec(self.BT, (z[0][:self.M], z[1][:self.M]))
        return (np.concatenate([a[0], z[0][self.M:]]), np.concatenate([a[1], z[1][self.M:]]))

    @staticmethod
    def kr_for(e):
        """the even centre order nearest 1 - n, at e < 0; None at e > 0"""
        if e >= 0:
            return None
        return max(2, int(2 * round((1.0 - 1.0 / e) / 2.0)))

    @staticmethod
    def res_gap(e):
        """|n - nearest odd integer| at e < 0 (1 at e >= 0): at an odd n = 1 - kr the fast mode x^(1 - n) is analytic,
        the resonance row reads 0 = 0, and the centre no longer selects the branch (W's M directions go weak)"""
        if e >= 0:
            return 1.0
        n = 1.0 / e
        return abs(n - (2 * round((n - 1) / 2) + 1))

    @staticmethod
    def off_resonance(e, e_from, gap=0.1):
        """e moved, if needed, so that n is at least gap from an odd integer, on the side away from e_from"""
        if e >= 0 or ProblemDD.res_gap(e) >= gap:
            return e
        n, n0 = 1.0 / e, 1.0 / e_from
        odd = 2 * round((n - 1) / 2) + 1
        return 1.0 / (odd + gap * (1.0 if n > n0 else -1.0))

    # ---- layout ---------------------------------------------------------------------------------------------------
    def unpack(self, z):
        M, nP, iD = self.M, self.nP, self.iD
        sl = lambda i, j: (z[0][i:j], z[1][i:j])  # noqa: E731
        P1 = sl(0, M) if self.jP is None else Q.matvec(self.B, sl(0, nP))
        c0 = sl(nP, nP + M)
        Mh = sl(nP + M, iD)
        Delta = (z[0][iD], z[1][iD])
        # the unknown is xm^kr U_kr (wscale)
        W = Q.scale(sl(iD + 1, iD + 1 + M), 1.0 / self.wscale(self.kr)) if self.kr is not None else None
        return P1, c0, Mh, Delta, W

    def coeffs(self, e):
        """e (dd scalar) -> n = 1/e and the coupling eq (e, or |e| under the control 'coupling')"""
        e = (np.asarray(e[0], float), np.asarray(e[1], float))
        n = Q.div(Q.dd(1.0), e)
        eq = e if self.mutate != "coupling" else (np.abs(e[0]), np.sign(e[0]) * e[1])
        return n, eq

    # ---- centre series ----------------------------------------------------------------------------------------------
    def centre_series(self, P1, c0, om, n, eq, W):
        N, kc = self.M, self.kc
        sh = (kc + 1, N)
        U, V, C, X, Y, G, Qs, CU = (Q.zeros(sh) for _ in range(8))
        Q.put(V, 1, Q.scale(P1, 2.0))
        Q.put(C, 0, c0)
        nm1 = Q.add(n, Q.dd(-1.0))
        AXi = inv_dd(Q.sub(Q.mul(om, self.De), Q.mul(nm1, self.I)))
        res = None
        for k in range(2, kc + 1):
            if k % 2 == 0:
                Vk1 = Q.take(V, k - 1)
                rhs = Q.add(Q.scale(Vk1, float(k - 1)), Q.mul(om, Q.matvec(self.Do, Vk1)))
                i = np.arange(2, k - 1, 2)
                if len(i):
                    f = col(Q.add(n, Q.dd(k - i - 1.0)))
                    coef = Q.add(Q.mul(Q.take(C, i), f), Q.take(G, i))
                    rhs = Q.sub(rhs, Q.tsum(Q.mul(coef, Q.take(U, k - i))))
                if self.kr is not None and k == self.kr:
                    res = rhs
                    Uk = W
                else:
                    Uk = Q.div(rhs, Q.mul(c0, Q.add(n, Q.dd(k - 1.0))))
                Q.put(U, k, Uk)
                Q.put(CU, k, Q.conv(C, U, k, 0, k - 2, 2))
                s2 = Q.add(Q.conv(U, U, k, 2, k - 2, 2), Q.conv(V, V, k, 1, k - 1, 2))
                j = np.arange(1, k, 2)
                cuv = Q.tsum(Q.mul(Q.take(CU, k + 1 - j), Q.take(V, j)))
                Qk = Q.mul(eq, Q.sub(Q.scale(s2, 0.5), cuv))
                Q.put(Qs, k, Qk)
                r = Q.add(Qk, Q.conv(Qs, X, k, 2, k - 2, 2))
                Xk = Q.matvec(AXi, r)
                Q.put(X, k, Xk)
                Q.put(Y, k, Q.sub(Xk, Q.conv(X, Y, k, 2, k - 2, 2)))
                Gk = Q.neg(Q.mul(nm1, Q.conv(C, Y, k, 0, k - 2, 2)))
                Q.put(G, k, Gk)
                Q.put(C, k, Q.scale(Gk, 1.0 / k) if (k & (k - 1)) == 0 else Q.div(Gk, Q.dd(float(k))))
            else:
                Uk1 = Q.take(U, k - 1)
                rhs = Q.add(Q.scale(Uk1, float(k - 1)), Q.mul(om, Q.matvec(self.Do, Uk1)))
                i = np.arange(2, k, 2)
                if len(i):
                    coef = Q.add(Q.scale(Q.take(C, i), (k - i - 1.0)[:, None]), Q.take(G, i))
                    rhs = Q.sub(rhs, Q.tsum(Q.mul(coef, Q.take(V, k - i))))
                Q.put(V, k, Q.div(rhs, Q.scale(c0, float(k - 1))))
        return dict(U=U, V=V, C=C, res=res)

    def centre_eval(self, S, x):
        U, V, C = S["U"], S["V"], S["C"]
        Ps = Q.scale(Q.add(U, V), 0.5)
        Ms = Q.scale(Q.sub(U, V), 0.5)
        kc = self.kc
        P, Mf, c = horner(Ps, x, kc), horner(Ms, x, kc), horner(C, x, kc)
        pw = x ** np.arange(kc - 3, kc + 1)
        tail = float(max(np.max(np.abs(Ps[0][kc - 3:] * pw[:, None])), np.max(np.abs(Ms[0][kc - 3:] * pw[:, None]))))
        # cancellation: sum_k |a_k| x^k over |sum|, the factor by which rounding of the terms grows in the sum
        xk = x ** np.arange(kc + 1)
        self.canc_c = float(max((np.abs(Ps[0]).T @ xk).max() / max(np.abs(P[0]).max(), 1e-300),
                                (np.abs(Ms[0]).T @ xk).max() / max(np.abs(Mf[0]).max(), 1e-300)))
        return P, Mf, c, tail

    # ---- horizon series ---------------------------------------------------------------------------------------------
    def horizon_series(self, Mh, om, n, eq):
        N, ks = self.M, self.ks
        sh = (ks + 2, N)
        p, m, c, B, R, G, q, p2, m2, S = (Q.zeros(sh) for _ in range(10))
        Q.put(m, 0, Mh)
        Q.put(c, 0, self.one)
        xs = np.zeros(ks + 2)
        xs[0], xs[1] = 1.0, -1.0  # x = 1 - u
        nm1 = Q.add(n, Q.dd(-1.0))
        nh = Q.scale(n, 0.5)

        def XMC(j):  # (x - c)_j, j an index array
            return Q.sub(Q.dd(xs[j][:, None]), Q.take(c, j))

        def XPC(j):
            return Q.add(Q.dd(xs[j][:, None]), Q.take(c, j))

        def Aj(j):  # (x (x - c))_j = (x - c)_j - (x - c)_(j-1), j >= 1
            return Q.sub(XMC(j), XMC(j - 1))

        def Bqj(j):
            return Q.sub(XPC(j), XPC(j - 1))

        m0 = Q.take(m, 0)
        Q.put(m2, 0, Q.mul(m0, m0))
        S0 = Q.scale(Q.take(m2, 0), 2.0)  # (x - c)_0 = 0, (x + c)_0 = 2
        Q.put(S, 0, S0)
        q0 = Q.mul(eq, S0)
        Q.put(q, 0, q0)
        ABi = inv_dd(Q.sub(Q.sub(Q.mul(om, self.De), Q.mul(nm1, self.I)), Q.diag(q0)))
        B0 = Q.matvec(ABi, Q.neg(Q.mul(nm1, self.one)))
        Q.put(B, 0, B0)
        R0 = Q.div(self.one, B0)
        Q.put(R, 0, R0)
        G0 = Q.mul(nm1, Q.sub(R0, self.one))
        Q.put(G, 0, G0)
        Q.put(c, 1, Q.neg(G0))
        omD = Q.mul(om, self.Do)  # L0, Lk act on p (odd)
        oneG0 = Q.sub(self.one, G0)
        L0 = Q.add(omD, Q.diag(Q.sub(oneG0, Q.mul(nh, self.one))))
        p0 = Q.solve(L0, Q.mul(nh, m0))
        Q.put(p, 0, p0)
        Q.put(p2, 0, Q.mul(p0, p0))
        Dm_prev = None

        def m_next(k, Dmk, Dmk1):
            s = Q.zeros(N)
            if k >= 1:
                j = np.arange(1, k + 1)
                s = Q.neg(Q.tsum(Q.mul(Q.mul(Bqj(j), Q.dd((k - j + 1.0)[:, None])), Q.take(m, k - j + 1))))
            s = Q.add(s, Q.mul(om, Dmk))
            if Dmk1 is not None:
                s = Q.sub(s, Q.mul(om, Dmk1))
            i = np.arange(0, k + 1)
            ci = Q.take(c, i)
            a = Q.add(Q.sub(Q.take(G, i), ci), Q.mul(nh, ci))
            s = Q.add(s, Q.tsum(Q.add(Q.mul(a, Q.take(m, k - i)), Q.mul(Q.mul(nh, ci), Q.take(p, k - i)))))
            return Q.div(s, Q.dd(2.0 * (k + 1)))

        Dmk = Q.matvec(self.Do, m0)
        Q.put(m, 1, m_next(0, Dmk, None))
        Dm_prev = Dmk
        for k in range(1, ks + 1):
            Q.put(m2, k, Q.conv(m, m, k, 0, k))
            l1 = np.arange(1, k + 1)
            l0 = np.arange(0, k + 1)
            Sk = Q.add(Q.tsum(Q.mul(XMC(l1), Q.take(p2, k - l1))), Q.tsum(Q.mul(XPC(l0), Q.take(m2, k - l0))))
            Q.put(S, k, Sk)
            qk = Q.add(Q.take(q, k - 1), Q.mul(eq, Sk))
            Q.put(q, k, qk)
            i1 = np.arange(1, k + 1)
            Bk = Q.matvec(ABi, Q.tsum(Q.mul(Q.take(q, i1), Q.take(B, k - i1))))
            Q.put(B, k, Bk)
            Rk = Q.neg(Q.mul(R0, Q.tsum(Q.mul(Q.take(B, i1), Q.take(R, k - i1)))))
            Q.put(R, k, Rk)
            Gk = Q.mul(nm1, Q.sub(Q.conv(c, R, k, 0, k), Q.take(c, k)))
            Q.put(G, k, Gk)
            Q.put(c, k + 1, Q.div(Q.sub(Q.scale(Q.take(c, k), float(k)), Gk), Q.dd(float(k + 1))))
            # p_k
            j = np.arange(2, k + 2)
            rhs = Q.tsum(Q.mul(Q.mul(Aj(j), Q.dd((k - j + 1.0)[:, None])), Q.take(p, k - j + 1)))
            rhs = Q.add(rhs, Q.mul(om, Q.matvec(self.Do, Q.take(p, k - 1))))
            ci = Q.take(c, i1)
            a = Q.add(Q.sub(Q.take(G, i1), ci), Q.mul(nh, ci))
            rhs = Q.add(rhs, Q.tsum(Q.add(Q.mul(a, Q.take(p, k - i1)), Q.mul(Q.mul(nh, ci), Q.take(m, k - i1)))))
            rhs = Q.add(rhs, Q.mul(nh, Q.take(m, k)))
            Lk = Q.add(omD, Q.diag(Q.sub(Q.scale(oneG0, float(k + 1)), Q.mul(nh, self.one))))
            pk = Q.solve(Lk, rhs)
            Q.put(p, k, pk)
            Q.put(p2, k, Q.conv(p, p, k, 0, k))
            Dmk = Q.matvec(self.Do, Q.take(m, k))
            Q.put(m, k + 1, m_next(k, Dmk, Dm_prev))
            Dm_prev = Dmk
        return dict(p=p, m=m, c=c)

    def horizon_eval(self, S, u):
        ks = self.ks
        P, Mf, c = horner(S["p"], u, ks), horner(S["m"], u, ks), horner(S["c"], u, ks)
        pw = u ** np.arange(ks - 3, ks + 1)
        tail = float(max(np.max(np.abs(S["p"][0][ks - 3:ks + 1] * pw[:, None])),
                         np.max(np.abs(S["m"][0][ks - 3:ks + 1] * pw[:, None]))))
        uk = u ** np.arange(ks + 1)
        self.canc_h = float(max((np.abs(S["p"][0][:ks + 1]).T @ uk).max() / max(np.abs(P[0]).max(), 1e-300),
                                (np.abs(S["m"][0][:ks + 1]).T @ uk).max() / max(np.abs(Mf[0]).max(), 1e-300)))
        return P, Mf, c, tail

    def regular_series(self, xa, P0, M0, c0, om, n, eq):
        """the Taylor series in h = x - xa about a regular point 0 < xa < 1 (x != c) from the values P0, M0, c0 at xa,
        to order kt: x c_x = G, x(x - c) P_x = ..., x(x + c) M_x = ... as in the module docstring, B order by order from
        (om D_e - (n - 1) - q_0) B_k = sum_(i >= 1) q_i B_(k-i) (- (n - 1) at k = 0)"""
        N, kt = self.M, self.kt
        sh = (kt + 2, N)
        P, Mf, c, B, R, G, q, p2, m2, S = (Q.zeros(sh) for _ in range(10))
        Q.put(P, 0, P0)
        Q.put(Mf, 0, M0)
        Q.put(c, 0, c0)
        xs = np.zeros(kt + 2)
        xs[0], xs[1] = xa, 1.0
        nm1 = Q.add(n, Q.dd(-1.0))
        nh = Q.scale(n, 0.5)
        sgn = -1.0 if self.mutate == "step" else 1.0  # control: the sign of the omega term in the steps

        def XMC(j):
            return Q.sub(Q.dd(xs[j][:, None]), Q.take(c, j))

        def XPC(j):
            return Q.add(Q.dd(xs[j][:, None]), Q.take(c, j))

        def A(j):  # (x (x - c))_j = xa (x - c)_j + (x - c)_(j-1)
            return Q.add(Q.scale(XMC(j), xa), XMC(j - 1))

        def Bq(j):
            return Q.add(Q.scale(XPC(j), xa), XPC(j - 1))

        A0 = Q.scale(Q.sub(Q.dd(np.full(N, xa)), c0), xa)
        B0q = Q.scale(Q.add(Q.dd(np.full(N, xa)), c0), xa)
        ABi = None
        for k in range(0, kt + 1):
            Q.put(p2, k, Q.conv(P, P, k, 0, k))
            Q.put(m2, k, Q.conv(Mf, Mf, k, 0, k))
            l0 = np.arange(0, k + 1)
            Sk = Q.add(Q.tsum(Q.mul(XMC(l0), Q.take(p2, k - l0))), Q.tsum(Q.mul(XPC(l0), Q.take(m2, k - l0))))
            Q.put(S, k, Sk)
            qk = Q.mul(eq, Sk)
            if k >= 1:
                qk = Q.sub(qk, Q.take(q, k - 1))
            qk = Q.div(qk, Q.dd(xa))  # x q = eq S
            Q.put(q, k, qk)
            if k == 0:
                ABi = inv_dd(Q.sub(Q.sub(Q.mul(om, self.De), Q.mul(nm1, self.I)), Q.diag(qk)))
                Bk = Q.matvec(ABi, Q.neg(Q.mul(nm1, self.one)))
                Q.put(B, 0, Bk)
                Q.put(R, 0, Q.div(self.one, Bk))
            else:
                i1 = np.arange(1, k + 1)
                Q.put(B, k, Q.matvec(ABi, Q.tsum(Q.mul(Q.take(q, i1), Q.take(B, k - i1)))))
                Q.put(R, k, Q.neg(Q.mul(Q.take(R, 0), Q.tsum(Q.mul(Q.take(B, i1), Q.take(R, k - i1))))))
            Gk = Q.mul(nm1, Q.sub(Q.conv(c, R, k, 0, k), Q.take(c, k)))
            Q.put(G, k, Gk)
            if k == kt:
                break
            # c_(k+1) = (G_k - k c_k) / (xa (k + 1))
            Q.put(c, k + 1, Q.div(Q.sub(Gk, Q.scale(Q.take(c, k), float(k))), Q.dd(xa * (k + 1.0))))
            cP = Q.conv(c, P, k, 0, k)
            cM = Q.conv(c, Mf, k, 0, k)
            cPM = Q.mul(nh, Q.add(cP, cM))
            xP = Q.scale(Q.take(P, k), xa)
            xM = Q.scale(Q.take(Mf, k), xa)
            if k >= 1:
                xP = Q.add(xP, Q.take(P, k - 1))
                xM = Q.add(xM, Q.take(Mf, k - 1))
            rP = Q.add(Q.sub(Q.conv(G, P, k, 0, k), cP), cPM)
            rP = Q.sub(rP, Q.scale(Q.mul(om, Q.matvec(self.Do, xP)), sgn))
            rM = Q.sub(Q.sub(cM, Q.conv(G, Mf, k, 0, k)), cPM)
            rM = Q.sub(rM, Q.scale(Q.mul(om, Q.matvec(self.Do, xM)), sgn))
            if k >= 1:
                j = np.arange(1, k + 1)
                w = Q.dd((k + 1.0 - j)[:, None])
                rP = Q.sub(rP, Q.tsum(Q.mul(Q.mul(A(j), w), Q.take(P, k + 1 - j))))
                rM = Q.sub(rM, Q.tsum(Q.mul(Q.mul(Bq(j), w), Q.take(Mf, k + 1 - j))))
            Q.put(P, k + 1, Q.div(rP, Q.scale(A0, k + 1.0)))
            Q.put(Mf, k + 1, Q.div(rM, Q.scale(B0q, k + 1.0)))
        return dict(P=P, M=Mf, c=c)

    def step_in(self, Ph, Mhh, Ch, om, n, eq):
        """carry (P, M, c) from xh inward to xm through self.xnodes; returns the values at xm and the largest tail
        (last four terms of a step's sum) and cancellation over the steps"""
        tail, canc = 0.0, 1.0
        kt = self.kt
        for xa, xb in zip(self.xnodes[:-1], self.xnodes[1:]):
            S = self.regular_series(xa, Ph, Mhh, Ch, om, n, eq)
            hh = xb - xa
            vals = [horner(S[f], hh, kt) for f in ("P", "M", "c")]
            pw = abs(hh) ** np.arange(kt - 3, kt + 1)
            tail = max(tail, float(max(np.max(np.abs(S[f][0][kt - 3:kt + 1] * pw[:, None])) for f in ("P", "M"))))
            hk = abs(hh) ** np.arange(kt + 1)
            for f, v in zip(("P", "M"), vals[:2]):
                canc = max(canc, float((np.abs(S[f][0][:kt + 1]).T @ hk).max() / max(np.abs(v[0]).max(), 1e-300)))
            Ph, Mhh, Ch = vals
        self.tail_r, self.canc_r = tail, canc
        return Ph, Mhh, Ch

    def wscale(self, kr):
        """the unknown is W = xm^kr U_kr, the size of the order-kr term at the matching point, and the resonance row is
        scaled alike (2^-kr, a radius of 1/2, left the row at 4e9 at e = -0.02, where the centre radius is 0.3)"""
        return self.xm ** kr

    def switch_kr(self, z, e, kr_new):
        """z in the layout of self.kr -> z in the layout of kr_new (the same solution: U_kr_new read off the centre
        series); sets self.kr"""
        n, eq = self.coeffs(e)
        P1, c0, Mh, Delta, W = self.unpack(z)
        om = Q.div(TWO_PI, Delta)
        Sc = self.centre_series(P1, c0, om, n, eq, W)
        M = self.M
        base = (z[0][:self.iD + 1].copy(), z[1][:self.iD + 1].copy())
        self.kr = kr_new
        if kr_new is None:
            return base
        Uk = Q.scale(Q.take(Sc["U"], kr_new), self.wscale(kr_new))
        return (np.concatenate([base[0], Uk[0][:M]]), np.concatenate([base[1], Uk[1][:M]]))

    # ---- the residual -----------------------------------------------------------------------------------------------
    def residual(self, z, e, diag=False):
        """z: dd pair of length nz; e: dd scalar pair. Returns the dd residual (and tails with diag)"""
        n, eq = self.coeffs(e)
        P1, c0, Mh, Delta, W = self.unpack(z)
        om = Q.div(TWO_PI, Delta)
        Sc = self.centre_series(P1, c0, om, n, eq, W)
        Pc, Mc, Cc, tail_c = self.centre_eval(Sc, self.xm)
        Sh = self.horizon_series(Mh, om, n, eq)
        Ph, Mhh, Ch, tail_h = self.horizon_eval(Sh, self.uh)
        if self.xh is not None:
            Ph, Mhh, Ch = self.step_in(Ph, Mhh, Ch, om, n, eq)
        M = self.M
        h = lambda a: (a[0][:M], a[1][:M])  # noqa: E731
        rP = h(Q.sub(Pc, Ph))
        if self.jP is not None:
            rP = Q.matvec(self.BT, rP)
        rows = [rP, h(Q.sub(Mc, Mhh)), h(Q.sub(Cc, Ch))]
        ph = Q.tsum(Q.mul(P1, self.sin))
        rows.append((np.atleast_1d(ph[0]), np.atleast_1d(ph[1])))
        if self.kr is not None:
            krn = Q.add(n, Q.dd(self.kr - 1.0))
            rows.append(h(Q.scale(Q.sub(Q.mul(Q.mul(c0, krn), W), Sc["res"]), self.wscale(self.kr))))
        F = (np.concatenate([r[0] for r in rows]), np.concatenate([r[1] for r in rows]))
        if diag:
            dg = dict(tail_c=tail_c, tail_h=tail_h, canc_c=self.canc_c, canc_h=self.canc_h)
            if self.xh is not None:
                dg.update(tail_r=self.tail_r, canc_r=self.canc_r)
            return F, dg
        return F


# ---- Jacobian and Newton -------------------------------------------------------------------------------------------
_W = {}


def _init(prob):
    _W["p"] = prob


def _cols(args):
    zh, zl, eh, el, js, hs, kr = args
    p = _W["p"]
    if hasattr(p, "kr"):
        p.kr = kr  # the parent may have switched kr since the pool was made
    out = []
    for j, hj in zip(js, hs):
        cols = []
        for sgn in (1.0, -1.0):
            if j < len(zh):
                z1 = (zh.copy(), zl.copy())
                a = Q.add((z1[0][j], z1[1][j]), Q.dd(sgn * hj))
                z1[0][j], z1[1][j] = a
                F = p.residual(z1, (eh, el))
            else:
                a = Q.add((eh, el), Q.dd(sgn * hj))
                F = p.residual((zh, zl), (np.float64(a[0]), np.float64(a[1])))
            cols.append(F)
        d = Q.sub(cols[0], cols[1])
        out.append((j, Q.scale(d, 1.0 / (2.0 * hj))))
    return out


class Jac:
    """central-difference Jacobian of prob.residual in (z, e), columns spread over `procs` fork workers; the step in z_j
    is rel max(|z_j|, 1e-2). Its error floor is about max|F|'s rounding over the step: at n < 0 the singular values
    below 4e-15 (rel 1e-10) or 2e-16 (rel 1e-8) are this floor (NEG_N.md 2.7)"""

    def __init__(self, prob, procs=1, rel=1e-10):
        self.prob = prob
        self.procs = procs
        self.rel = rel
        self.pool = mpc.get_context("fork").Pool(procs, _init, (prob,)) if procs > 1 else None
        if procs <= 1:
            _init(prob)

    def steps(self, z, e):
        hz = self.rel * np.maximum(np.abs(z[0]), 1e-2)
        he = 1e-9 * abs(float(e[0]))
        return hz, he

    def __call__(self, z, e, with_e=False):
        hz, he = self.steps(z, e)
        js = list(range(len(z[0]))) + ([len(z[0])] if with_e else [])
        hs = list(hz) + ([he] if with_e else [])
        chunks = [(js[i::max(self.procs, 1)], hs[i::max(self.procs, 1)]) for i in range(max(self.procs, 1))]
        args = [(z[0], z[1], np.float64(e[0]), np.float64(e[1]), a, b, getattr(self.prob, "kr", None)) for a, b in chunks]
        res = self.pool.map(_cols, args) if self.pool else [_cols(a) for a in args]
        nr = len(self.prob.residual(z, e)[0]) if not hasattr(self, "_nr") else self._nr
        self._nr = nr
        Jh, Jl = np.zeros((nr, len(js))), np.zeros((nr, len(js)))
        for part in res:
            for j, c in part:
                Jh[:, j], Jl[:, j] = c
        return (Jh, Jl)

    def close(self):
        if self.pool:
            self.pool.close()
            self.pool.join()


def newton(prob, jac, z, e, it_max=12, tol=1e-28, log=print, tau=1e-9, chord_max=40, halve=6):
    """Newton in double-double at fixed e, in two phases (negn_cont.Branch.corrector):
    1. chord steps in the strong singular subspace (s >= tau s_max) of the Jacobian at the start, the weak directions
       held, until the strong residual is below tol or a step cuts it by less than 2x;
    2. full Newton steps with a fresh Jacobian (double-double solve) until max|F| < tol or a full step cuts it by less
       than 10x (the floor, AGENTS.md). The first full step may raise |F| once (weak nonlinearity). A step that leaves
       the residual's domain or raises |F| otherwise is halved, up to `halve` times (damped Newton far from the
       solution), and the run stops when none of them lowers |F|."""
    hist = []
    t0 = time.time()
    J = jac(z, e)
    U, S, Vt = np.linalg.svd(J[0])
    strong = S >= tau * S[0]
    Us, Ss, Vs, Uw = U[:, strong], S[strong], Vt[strong].T, U[:, ~strong]
    F, dg = prob.residual(z, e, diag=True)
    f = F[0] + F[1]
    rs = float(np.max(np.abs(Us.T @ f)))
    rs0 = rs
    for it in range(chord_max):
        if rs < tol:
            break
        dz = -(Vs @ ((Us.T @ f) / Ss))
        z1 = Q.add(z, (dz, np.zeros_like(dz)))
        try:
            with np.errstate(over="ignore", invalid="ignore"):
                F1, dg1 = prob.residual(z1, e, diag=True)
        except (ValueError, FloatingPointError, ZeroDivisionError):  # the step left the residual's domain
            break
        f1 = F1[0] + F1[1]
        if not np.all(np.isfinite(f1)):
            break
        rs1 = float(np.max(np.abs(Us.T @ f1)))
        if rs1 > rs0:
            break
        fall = rs / max(rs1, 1e-300)
        z, F, f, dg, rs = z1, F1, f1, dg1, rs1
        if fall < 2:
            break
    rw = float(np.max(np.abs(Uw.T @ f))) if Uw.shape[1] else 0.0
    rec = dict(phase=1, chord_its=it + 1, n_weak=int((~strong).sum()), Fs=rs, Fw=rw, F=float(np.max(np.abs(f))),
               Delta_dd=mp.nstr(prob.delta(z), 22), s_low=[float(v) for v in S[-3:]], sec=round(time.time() - t0, 1),
               **dg)
    hist.append(rec)
    log(json.dumps(rec))
    nF = float(np.max(np.abs(f)))
    for it in range(it_max):
        if nF < tol:
            break
        t0 = time.time()
        J = jac(z, e)
        try:
            dz = Q.solve(J, Q.neg(F))
        except (ValueError, FloatingPointError, ZeroDivisionError) as ex:  # a singular Jacobian
            log(json.dumps(dict(phase=2, it=it, F=nF, failed=str(ex)[:120])))
            break
        lam, z1, F1, nF1, dg1, why = 1.0, None, None, np.inf, {}, ""
        for h in range(halve + 1):
            lam = 0.5 ** h
            try:
                z1 = Q.add(z, dz if h == 0 else Q.scale(dz, lam))
                with np.errstate(over="ignore", invalid="ignore"):
                    F1, dg1 = prob.residual(z1, e, diag=True)
                nF1 = float(np.max(np.abs(F1[0] + F1[1])))
            except (ValueError, FloatingPointError, ZeroDivisionError) as ex:  # the step left the residual's domain
                nF1, why = np.inf, str(ex)[:120]
            if np.isfinite(nF1) and (nF1 < nF or (it == 0 and h == 0)):
                break
        sv = np.linalg.svd(J[0], compute_uv=False)
        rec = dict(phase=2, it=it, F=nF, F1=nF1, lam=lam, Delta=float(z1[0][prob.iD]),
                   Delta_dd=mp.nstr(prob.delta(z1), 22), dz=float(np.max(np.abs(dz[0]))), smin=float(sv[-1]),
                   smax=float(sv[0]), s_low=[float(v) for v in sv[-3:]], sec=round(time.time() - t0, 1), **dg1)
        if why:
            rec["failed"] = why
        hist.append(rec)
        log(json.dumps(rec))
        if not (np.isfinite(nF1) and (nF1 < nF or (it == 0 and lam == 1.0))):
            break  # no halving lowered |F|
        fall = nF / max(nF1, 1e-300)
        z, F, nF = z1, F1, nF1
        if nF < tol or (it > 0 and lam == 1.0 and fall < 10):
            break
    return z, nF, hist


# ---- hp state import -----------------------------------------------------------------------------------------------
def load_hp_state(path, M_out):
    """an hp form A state -> (e as a dd scalar, D as a string, z as f64) on M_out half-grid points (negn_solve.py)"""
    from negn_solve import load_hp_state as f64_load
    d = np.load(path, allow_pickle=True)
    Ds = str(json.loads(str(d["meta"]))["D"])
    _, z = f64_load(path, M_out)
    e = Q.from_mp(1 / (mp.mpf(Ds) - 2))
    return (np.asarray(e[0]), np.asarray(e[1])), Ds, z


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["state"])
    ap.add_argument("state")
    ap.add_argument("--M", type=int, default=16)
    ap.add_argument("--kc", type=int, default=160)
    ap.add_argument("--ks", type=int, default=80)
    ap.add_argument("--xm", type=float, default=0.59375)
    ap.add_argument("--it", type=int, default=10)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--jP", type=int, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    ed, Ds, zf = load_hp_state(a.state, a.M)
    e = float(ed[0])
    prob = ProblemDD(M=a.M, kc=a.kc, ks=a.ks, xm=a.xm, kr=ProblemDD.kr_for(e), mutate=a.mutate, jP=a.jP)
    z = prob.from_full(Q.dd(zf))
    t0 = time.time()
    F, dg = prob.residual(z, ed, diag=True)
    print("D %s e %.8f M %d jP %s kc %d ks %d xm %g: start max|F| %.3e %s (%.2f s)" % (
        Ds, e, a.M, a.jP, a.kc, a.ks, a.xm, np.max(np.abs(F[0])), dg, time.time() - t0), flush=True)
    jac = Jac(prob, a.procs)
    fh = open(a.out, "a") if a.out else None

    def log(s):
        print(s, flush=True)
        if fh:
            fh.write(s + "\n")
            fh.flush()
    z, nF, hist = newton(prob, jac, z, ed, it_max=a.it, log=log)
    jac.close()


if __name__ == "__main__":
    main()
