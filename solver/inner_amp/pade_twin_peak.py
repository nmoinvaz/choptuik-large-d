#!/usr/bin/env python3
"""The smallest chord twin by peak density (issue #672).

#669 (pade_twin_size.py size; notes/PADE_FAR_END.md 8) minimised the chord twin's coefficient norm subject to chi <= 1,
and that measure failed its calibration: chord2's smallest twin by norm peaks higher than chord2. Here the size is the
peak density on #548's grid, P(c) = max_j |phi(s_j)|, phi(s) = (1-s)^ex sum_{m<M} c_m T_m(2s-1), s_j = j/200, j < 200,
for the chord twin of pade_twin_size.py (M = 40 terms, exact Beta moments, the planted zero factor).

Problem. With A the n x M matrix of the twin's columns and b the target, rows weighted by 1/err_k (#670's errors,
F = 1), and Phi the J x M matrix of phi on the grid,
    P* = min_c max_j |(Phi c)_j|  subject to  |(A c - b)_k| <= 1 for every k < n,
a second-order cone program (each |.| of a complex number is a cone in R^3).

Coordinates. A = U S V (mpmath svd_c, full V). w = V c. For i < n with s_i >= 1 the unknown is y_i = s_i (w - w0)_i, for
i < n with s_i < 1 and for the null directions i >= n it is (w - w0)_i, with w0 = (U^H b)_i / s_i the least-norm
interpolant. In these unknowns x the residual is U D x (D_i = 1 or s_i) and the density a + G x with bounded entries,
so the cone program is solved in double precision (numpy) by a log-barrier Newton method (Boyd and Vandenberghe 2004,
Convex Optimization, Cambridge University Press, ch. 11), with the radius 1 - 1e-9.

Bracket. P_hi is the peak of an explicit twin c = V^H (w0 + E x), rebuilt at 150 digits, whose chi is recomputed from c
(at 150 digits, and at 250 with the 250-digit basis). P_lo is a dual bound (ibid. ch. 5): for any lambda in C^J with
||lambda||_1 = 1 and Phi^H lambda = A^H mu, every feasible c has max_j |(Phi c)_j| >= Re(lambda^H Phi c) =
Re(mu^H (b + r)) >= Re(mu^H b) - ||mu||_1. lambda comes from the barrier's central path, lambda_j ~ (Phi c)_j / (tau^2 -
|(Phi c)_j|^2), projected at 150 digits onto the complement of Phi V^H_i for the null directions and the directions with
s_i < thr, so that mu = U (v / s) exists, v = V Phi^H lambda; P_lo is the largest bound over thr in THRESH and over the
last three centred stages. The smallest twin lies in [P_lo, P_hi].

Context. The grid of 200 points leaves room between its points: the minimiser can bulge between s = 0 and 0.005, and
its polynomial factor can grow near s = 1, where (1-s)^ex hides it. So the same minimisation is repeated on s = j/1000,
and each twin's peak is also given on s = j/2000. Neither is judged.

    python3 pade_twin_peak.py --selftest [--mutate=radius|noproj|dual|f64data|floatdata]
    python3 pade_twin_peak.py case [--wf=0.99] [--n=23] [--kind=chord2] [--no-ipm] [--mutate=floatdata]
    python3 pade_twin_peak.py peak OUTDIR [--mutate=scale] [--allow_unraw]
    python3 pade_twin_peak.py peak_real OUTDIR [--allow_unraw]        (reads OUTDIR/peak_plants.json)

Exit 1 when a frozen control fails, or when a frozen rule forbids the real stage. Numerical evidence, not a bound on
the real series.
"""
import contextlib
import hashlib
import json
import math
import os
import random
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la                                                              # noqa: E402     double-double solve (multidouble 6.7.0, requirements-dd.txt)
import pade_twin_size as ts                                            # noqa: E402

tc, pg = ts.tc, ts.pg
NMAX = ts.NMAX
NS = ts.NS_SIZE                     # 23, 31
M_PEAK = ts.M_SIZE                  # 40
M_CONV = ts.M_CONV                  # 50, convergence context at wf 1.00
GRID = 200                          # #548's grid, s = j/200, j < 200 (judged)
GRID_CTX = 1000                     # context: the same minimisation on s = j/1000
FINE = 2000                         # context: the explicit twin's peak on s = j/2000
DPS_FIT, DPS_CHECK = ts.DPS_FIT, ts.DPS_CHECK
R_SOLVE = 1 - 1e-9                  # the barrier's polydisc radius, so the explicit twin has chi < 1
TOL_GAP = 1e-9                      # barrier stops when (2J + n)/t <= TOL_GAP tau
THRESH = (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 0)
SCALE_MUT = mp.mpf("0.75")
MUT_DUAL = None                     # set by selftest(--mutate=dual)
PLANT_NULL = 0.0                    # the selftest's planted component of lambda along a null direction, relative to |lambda|_1
TILT_SEED = None                    # the selftest's: the whitening basis T's entries moved by 1e-16 relative
MUT_DATA = None                     # set by selftest(--mutate=f64data): the barrier's data G T, H T rounded to float64
FROZEN = {                          # written before the peak and peak_real stages were first run (#672)
    "size": "P = max_j |phi(s_j)| on s_j = j/200, j < 200, of the chord twin with M = 40 terms (pade_twin_size.py's "
            "chord basis and #670's errors, F = 1), minimised exactly subject to chi <= 1; bracket [P_lo, P_hi] from "
            "an explicit twin and a dual bound; targets chord2, arcjump, arc; n = 23, 31; every node",
    "planted": "selftest: (1) a rotated separable problem with weights 1e-30..1e30, P* = max_k (|b_k| - 1)/s_k = 3.1; "
               "(2) the Chebyshev problem on a grid holding the extrema of T_10, P* = (1 - 1/S) 2^-9 with S = 100; "
               "each with P_hi and P_lo within 1e-6 relative of P*, P_lo <= P* (1 + 1e-12), P_hi >= P* (1 - 1e-12), and the "
               "explicit twin's chi <= 1. (3) #670's planted 8-term chord density at wf 1.00, n = 23: P_lo <= P_hi <= "
               "its own peak, P_hi / P_lo - 1 <= 0.01, chi <= 1 + 1e-6 at 250 digits. --mutate=radius (polydisc "
               "radius 1.05), --mutate=noproj (lambda not projected) and --mutate=dual (the bound's residual term "
               "dropped) each make the selftest fail",
    "P_gap": "P_hi / P_lo - 1 <= 0.01 for every target, n and node",
    "P_valid": "P_lo <= P_hi (1 + 1e-12); the explicit twin's chi recomputed at 250 digits with the 250-digit basis "
               "<= 1 + 1e-6; and P_lo recomputed at 250 digits from the same lambda within 1e-6 relative",
    "P0_calibration": "chord2's smallest twin within 10% of chord2's own peak P_own (its 6-term density): P_lo >= 0.9 "
                      "P_own and P_hi <= 1.1 P_own, at n = 23 and 31 and every node",
    "mutation_peak": "--mutate=scale (chord2's sigma_k x 0.75, its errors kept) must make P0 fail at every n and node; "
                     "the run exits 1",
    "separation": "the factor-3 rule of 8.2: at n = 31, rho_hi = P_hi(arcjump) / P_lo(chord2) and rho_lo = "
                  "P_lo(arcjump) / P_hi(chord2). If rho_hi <= 3 at every node, no peak prior separates them (the "
                  "answer); if rho_lo > 3 at every node, a peak prior of factor 3 separates them; otherwise mixed. "
                  "n = 23 is reported the same way",
    "peak_real": "only if P_gap, P_valid and P0 pass and rho_lo > 3 at every node at n = 23: the real series' smallest "
                 "peak chord twin at n = 23, rho_real = P(real) / P(chord2) per node, read against 3; otherwise no "
                 "real run",
    "context": "the same minimisation on s = j/1000 with the separation rule and chord2's ratio to its own peak there; "
               "each twin's peak on s = j/2000, coefficient norm and largest |c_m|; the number of active constraints; "
               "the plant arc's ratio; arcjump against chord2's own peak; M = 50 at wf 1.00; reported, not judged",
}


# ---------------------------------------------------------------- the grid and the reduced problem
def grid_matrix(ex, M, J, dps):
    """Phi[j, m] = (1 - s_j)^ex T_m(2 s_j - 1), s_j = j/J, j < J (the chord twin, w = 1)"""
    with mp.workdps(dps):
        ex = mp.mpc(ex)
        P = mp.matrix(J, M)
        for j in range(J):
            s = mp.mpf(j) / J
            x = 2 * s - 1
            wt = mp.power(1 - s, ex)
            t0, t1 = mp.mpf(1), x
            for m in range(M):
                P[j, m] = wt * t0
                t0, t1 = t1, 2 * x * t1 - t0
        return P


def to_np(Mx):
    return np.array([[complex(Mx[i, j]) for j in range(Mx.cols)] for i in range(Mx.rows)])


class Reduced:
    """the cone program in the coordinates of the module docstring, at the working precision dps"""

    def __init__(self, Phi, A, b, dps):
        self.dps = dps
        with mp.workdps(dps):
            n, M = A.rows, A.cols
            self.n, self.M, self.J = n, M, Phi.rows
            U, S, V = mp.svd_c(A, full_matrices=True)
            self.U, self.V, self.Phi, self.A, self.b = U, V, Phi, A, b
            self.S = S = [mp.re(S[i]) for i in range(n)]
            self.beta = beta = U.H * b
            # start: the ridge twin w0_i = s_i beta_i / (s_i^2 + lam) with ||S w0 - beta||_2 = 1/2, so |r_k| <= 1/2
            ab = [abs(beta[i]) for i in range(n)]

            def ynorm(L):
                lam = mp.mpf(10) ** L
                return mp.sqrt(mp.fsum((lam * ab[i] / (S[i] ** 2 + lam)) ** 2 for i in range(n)))

            if mp.sqrt(mp.fsum(x * x for x in ab)) <= mp.mpf(1) / 2:
                lam = mp.inf
                w0 = [mp.mpc(0)] * M
            else:
                lo, hi = mp.mpf(-400), mp.mpf(400)
                for _ in range(200):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if ynorm(mid) < mp.mpf(1) / 2 else (lo, mid)
                lam = mp.mpf(10) ** lo
                w0 = [S[i] * beta[i] / (S[i] ** 2 + lam) if i < n else mp.mpc(0) for i in range(M)]
            self.w0 = mp.matrix(w0)
            y0 = mp.matrix([S[i] * w0[i] - beta[i] for i in range(n)])
            self.E = [1 / S[i] if i < n and S[i] >= 1 else mp.mpf(1) for i in range(M)]
            D = [mp.mpf(1) if S[i] >= 1 else S[i] for i in range(n)]
            PV = Phi * V.H                                  # J x M: the density of each right singular vector
            self.PV = PV
            a = PV * self.w0
            r0 = U * y0
            G = mp.matrix(self.J, M)
            for j in range(self.J):
                for i in range(M):
                    G[j, i] = PV[j, i] * self.E[i]
            H = mp.matrix(n, n)
            for k in range(n):
                for i in range(n):
                    H[k, i] = U[k, i] * D[i]
            self.a, self.G, self.H = np.array([complex(a[j]) for j in range(self.J)]), to_np(G), to_np(H)
            self.r0 = np.array([complex(r0[k]) for k in range(n)])
            self.ridge_log10 = float(lo) if lam != mp.inf else None

    def coeffs(self, x):
        """c = V^H (w0 + E x) at the working precision, x a list of mp numbers (ipm's)"""
        with mp.workdps(self.dps):
            w = mp.matrix([self.w0[i] + self.E[i] * mp.mpc(x[i]) for i in range(self.M)])
            return self.V.H * w


def real_forms(G, H):
    """the real forms of the complex matrices G (J x M) and H (n x n, padded to M columns): u + i v = a + G x and p + i q = r0 + H x with
    x = (Re x, Im x), as Lu = [Re G, -Im G], Lv = [Im G, Re G], Hp = [Re H, -Im H], Hq = [Im H, Re H]"""
    n, M = H.shape[0], G.shape[1]
    Hpad = np.zeros((n, M), dtype=complex)
    Hpad[:, :n] = H
    c = np.ascontiguousarray
    return (c(np.hstack([G.real, -G.imag])), c(np.hstack([G.imag, G.real])),
            c(np.hstack([Hpad.real, -Hpad.imag])), c(np.hstack([Hpad.imag, Hpad.real])))


def whitening(G, H, cut=1e-26):
    """a real basis T (2M x N', float64) of the unknowns (Re x, Im x), orthonormal for the problem's matrices: the eigenvectors, divided by
    the square roots of their eigenvalues, of S = Lu^T Lu + Lv^T Lv + Hp^T Hp + Hq^T Hq (the real forms), dropping the eigenvalues below
    cut = 1e-26 of the largest (singular values below 1e-13 of the largest: they move neither the density nor a residual). S and its
    eigensystem are in double-double (multidouble's dd_eigh, the same bits on every machine), so T is the same on every machine: numpy's
    SVD, which this replaces, differs in its last bits between platforms and moved P_lo by up to 4e-13 (#1167)"""
    md = la.multidouble()
    S = None
    for X in real_forms(G, H):
        Xt = np.ascontiguousarray(X.T)
        P = md.dd_matmul(Xt, np.zeros_like(Xt), X, np.zeros_like(X))
        if S is None:
            S = P
        else:
            h, l = md.add(S[0].ravel(), S[1].ravel(), P[0].ravel(), P[1].ravel())
            S = (np.asarray(h).reshape(P[0].shape), np.asarray(l).reshape(P[0].shape))
    e = md.dd_eigh(S)
    if not e.converged:
        raise RuntimeError("whitening: the Jacobi sweeps of dd_eigh did not converge")
    w, v = np.asarray(e.w[0]), np.asarray(e.v[0])
    keep = w > cut * float(w.max())
    return np.ascontiguousarray(v[:, keep] / np.sqrt(w[keep]))


class Barrier:
    """ipm's barrier in double-double (multidouble 6.7.0's elementwise, matrix and LU routines, bitwise the same on every machine):
    the data, the gradient and Hessian at a point and the damped Newton iteration at a fixed t. Vectors are (hi, lo) pairs of
    float64 arrays. The data are the exact products of the float64 matrices G and H (as real forms, Lu = [Re G, -Im G], Lv = [Im G,
    Re G], Hp, Hq likewise) with the real whitening basis T (2M x N'), so the problem is the same whichever basis of the span T has"""

    def __init__(self, a, G, H, R, r0, T):
        md = self.md = la.multidouble()
        J, M = G.shape
        n = H.shape[0]

        def prod(X):                      # X T in double-double, T real (2M x N') and X the real form of G or H
            if MUT_DATA == "f64":         # --mutate=f64data: the product rounded to float64, as the float64 barrier had it
                return np.ascontiguousarray(X @ T), np.zeros((X.shape[0], T.shape[1]))
            return md.dd_matmul(X, np.zeros_like(X), T, np.zeros_like(T))

        self.Lu, self.Lv, self.Hp, self.Hq = (prod(X) for X in real_forms(G, H))
        self.LuT, self.LvT, self.HpT, self.HqT = ((np.ascontiguousarray(X[0].T), np.ascontiguousarray(X[1].T))
                                                  for X in (self.Lu, self.Lv, self.Hp, self.Hq))
        pair = lambda x: (np.asarray(x, dtype=float), np.zeros(len(x)))
        self.au, self.av, self.pu, self.pv = pair(a.real), pair(a.imag), pair(r0.real), pair(r0.imag)
        R2 = self.mul(pair([R]), pair([R]))
        self.R2 = (np.full(n, R2[0][0]), np.full(n, R2[1][0]))
        self.J, self.n, self.r, self.N = J, n, T.shape[1], T.shape[1] + 1

    # elementwise double-double on pairs of equal shape
    def _el(self, f, a, b):
        sh = np.shape(a[0])
        h, l = f(*(np.ascontiguousarray(w).ravel() for w in (a[0], a[1], b[0], b[1])))
        return np.asarray(h).reshape(sh), np.asarray(l).reshape(sh)

    def add(self, a, b):
        return self._el(self.md.add, a, b)

    def sub(self, a, b):
        return self._el(self.md.sub, a, b)

    def mul(self, a, b):
        return self._el(self.md.mul, a, b)

    def div(self, a, b):
        return self._el(self.md.div, a, b)

    def scale(self, a, s):
        sh = np.shape(a[0])
        h, l = self.md.dd_scale(np.ascontiguousarray(a[0]).ravel(), np.ascontiguousarray(a[1]).ravel(), float(s))
        return np.asarray(h).reshape(sh), np.asarray(l).reshape(sh)

    def mv(self, A, v):
        return self.md.dd_matvec(A[0], A[1], v[0], v[1])

    def mm(self, A, B):
        return self.md.dd_matmul(A[0], A[1], B[0], B[1])

    def total(self, a):                   # the sum of a pair's entries, as a (hi, lo) of length 1
        h, l = self.md.dd_dot(a[0], a[1], np.ones_like(a[0]), np.zeros_like(a[0]))
        return np.array([h]), np.array([l])

    def rowscale(self, w, L):             # diag(w) L
        c = L[0].shape[1]
        return self._el(self.md.mul, (np.repeat(w[0], c).reshape(L[0].shape), np.repeat(w[1], c).reshape(L[0].shape)), L)

    def parts(self, z):
        J, n = self.J, self.n
        x = (z[0][:-1], z[1][:-1])
        u, v = self.add(self.au, self.mv(self.Lu, x)), self.add(self.av, self.mv(self.Lv, x))
        p, q = self.add(self.pu, self.mv(self.Hp, x)), self.add(self.pv, self.mv(self.Hq, x))
        tau = (z[0][-1:], z[1][-1:])
        t2 = self.mul(tau, tau)
        T2 = (np.full(J, t2[0][0]), np.full(J, t2[1][0]))
        D1 = self.sub(self.sub(T2, self.mul(u, u)), self.mul(v, v))
        D2 = self.sub(self.sub(self.R2, self.mul(p, p)), self.mul(q, q))
        return u, v, p, q, D1, D2

    def feasible(self, z):
        u, v, p, q, D1, D2 = self.parts(z)
        return z[0][-1] > 0 and bool(np.all(D1[0] > 0)) and bool(np.all(D2[0] > 0))

    def grad_hess(self, z, t):
        """the barrier's gradient and Hessian at z (t tau - sum log D1 - sum log D2) as pairs, with the point's parts"""
        J, n, r, N = self.J, self.n, self.r, self.N
        u, v, p, q, D1, D2 = self.parts(z)
        one = lambda k: (np.ones(k), np.zeros(k))
        tau = (np.full(J, z[0][-1]), np.full(J, z[1][-1]))
        i1, i2 = self.div(one(J), D1), self.div(one(n), D2)
        s1, s2 = self.mul(i1, i1), self.mul(i2, i2)
        sc = self.scale
        g = self.add(self.add(self.mv(self.LuT, sc(self.mul(u, i1), 2)), self.mv(self.LvT, sc(self.mul(v, i1), 2))),
                     self.add(self.mv(self.HpT, sc(self.mul(p, i2), 2)), self.mv(self.HqT, sc(self.mul(q, i2), 2))))
        gt = self.sub((np.array([t]), np.zeros(1)), self.total(sc(self.mul(tau, i1), 2)))
        huu = self.add(sc(i1, 2), sc(self.mul(self.mul(u, u), s1), 4))
        hvv = self.add(sc(i1, 2), sc(self.mul(self.mul(v, v), s1), 4))
        huv = sc(self.mul(self.mul(u, v), s1), 4)
        hpp = self.add(sc(i2, 2), sc(self.mul(self.mul(p, p), s2), 4))
        hqq = self.add(sc(i2, 2), sc(self.mul(self.mul(q, q), s2), 4))
        hpq = sc(self.mul(self.mul(p, q), s2), 4)
        htu = sc(self.mul(self.mul(tau, u), s1), -4)
        htv = sc(self.mul(self.mul(tau, v), s1), -4)
        A = self.add(self.add(self.mm(self.LuT, self.add(self.rowscale(huu, self.Lu), self.rowscale(huv, self.Lv))),
                              self.mm(self.LvT, self.add(self.rowscale(huv, self.Lu), self.rowscale(hvv, self.Lv)))),
                     self.add(self.mm(self.HpT, self.add(self.rowscale(hpp, self.Hp), self.rowscale(hpq, self.Hq))),
                              self.mm(self.HqT, self.add(self.rowscale(hpq, self.Hp), self.rowscale(hqq, self.Hq)))))
        b = self.add(self.mv(self.LuT, htu), self.mv(self.LvT, htv))
        htt = self.total(self.add(sc(i1, -2), sc(self.mul(self.mul(tau, tau), s1), 4)))
        Hh, Hl = np.zeros((N, N)), np.zeros((N, N))
        Hh[:-1, :-1], Hl[:-1, :-1] = A
        Hh[:-1, -1], Hl[:-1, -1] = b
        Hh[-1, :-1], Hl[-1, :-1] = b
        Hh[-1, -1], Hl[-1, -1] = htt[0][0], htt[1][0]
        return (np.concatenate([g[0], gt[0]]), np.concatenate([g[1], gt[1]])), (Hh, Hl)

    def centre(self, z, t, steps_max=40, dec_tol=1e-24):
        """damped Newton in double-double (the steps of ipm's float64 loop) from z at the fixed t until the decrement is at most dec_tol:
        (z, whether it was reached, the steps, the last decrement)"""
        dec = math.inf
        for k in range(steps_max):
            g, Hs = self.grad_hess(z, t)
            dz = self.md.DDLu(Hs[0], Hs[1]).solve(np.ascontiguousarray(-g[0]), np.ascontiguousarray(-g[1]))
            dec = max(-float(self.md.dd_dot(g[0], g[1], dz[0], dz[1])[0]), 0.0)
            if not np.isfinite(dec):
                return z, False, k, dec
            if dec <= dec_tol:
                return z, True, k, dec
            s = 1.0 if math.sqrt(dec) < 0.25 else 1 / (1 + math.sqrt(dec))
            while True:
                zn = self.add(z, self.scale(dz, s))
                if self.feasible(zn):
                    break
                s /= 2
                if s < 1e-14:
                    return z, False, k, dec
            z = zn
        return z, False, steps_max, dec


def ipm(a, G, H, R, r0, tol=TOL_GAP, mu=10.0, log=None):
    """min tau s.t. |a_j + (G x)_j| <= tau, |r0_k + (H x[:n])_k| <= R, started at x = 0 (so |r0| < R is required).
    The unknowns are whitened first: (Re x, Im x) = T xi with the real forms of [G; H 0] T orthonormal (whitening: the double-double
    eigensystem of their Gram matrix), dropping the directions whose singular value is below 1e-13 of the largest (they move neither
    the density nor a residual). Then a log-barrier method in (xi, tau): damped Newton steps 1/(1 + sqrt(dec)) for these self-concordant barriers (Boyd and
    Vandenberghe 2004, 9.6), full steps once sqrt(dec) < 1/4, with t x mu per stage until
    (2J + n)/t <= tol tau, run entirely in double-double (Barrier): the iterates, the duals lam_j = 2 (u_j + i v_j) / (t D1_j)
    of every centred stage, tau and the final x are the same bits on every machine given the same float64 a, G, H, r0 (multidouble's
    routines and the double-double eigensystem of the whitening have no platform dependence; in float64 the duals carry D1's
    cancellation, which was up to 2e-4 in P_lo between machines, #1167). The stage whose centring fails (the Hessian's condition
    number beyond double-double's reach) ends the run. Returns x (mp numbers), tau, lam of the last three centred stages (mp
    numbers) and stats"""
    J, M = G.shape
    n = H.shape[0]
    R = float(R)
    T = whitening(G, H)
    if TILT_SEED is not None:
        T = T * (1 + 1e-16 * np.random.default_rng(TILT_SEED).standard_normal(T.shape))
    B = Barrier(a, G, H, R, r0, T)
    r = T.shape[1]
    z = np.zeros(r + 1)
    z[-1] = 1.1 * float(np.max(np.abs(a))) + 1e-6
    zdd = (z, np.zeros_like(z))
    mpar = 2 * J + n
    t = mpar / z[-1]
    stages = steps = 0
    snaps = []                      # the duals of every centred stage
    while True:
        zn, ok, k, dec = B.centre(zdd, t, steps_max=200)
        steps += k
        stages += 1
        if ok:
            zdd = zn
            u, v, p, q, D1, D2 = B.parts(zdd)
            den = B.scale(D1, t)
            lam_re, lam_im = B.div(B.scale(u, 2), den), B.div(B.scale(v, 2), den)
            snaps.append({"t": t, "tau": float(zdd[0][-1]), "lam": [mp.mpc(x, y) for x, y in zip(md_parts(lam_re), md_parts(lam_im))]})
        if log:
            log(f"      stage {stages}: t {t:.2e}, tau {float(zn[0][-1]):.12f}, Newton decrement {dec:.1e}, steps {steps}"
                + ("" if ok else ", not centred"))
        if not ok or mpar / t <= tol * float(zdd[0][-1]):
            break
        t *= mu
    rd = lambda X: (np.ascontiguousarray(X), np.zeros_like(X))
    x2 = B.mm(rd(T), (zdd[0][:r, None], zdd[1][:r, None]))                  # (Re x, Im x) in double-double
    x = [mp.mpc(a_, b_) for a_, b_ in zip(md_parts((x2[0][:M, 0], x2[1][:M, 0])), md_parts((x2[0][M:, 0], x2[1][M:, 0])))]
    return {"x": x, "tau": float(zdd[0][-1]), "snaps": snaps[-3:], "t": t, "stages": stages, "newton": steps,
            "stalled": not ok, "centred": ok, "gap_est": mpar / t, "rank": r // 2}


def md_parts(pair):
    """the exact mp numbers of a (hi, lo) pair of float64 arrays"""
    return la.multidouble().mp_from_parts(np.asarray(pair[0]), np.asarray(pair[1]))


def lower_bound(red, lam, R, thr, project=True):
    """the dual bound of the module docstring for one threshold, at red.dps; None when it is not finite"""
    with mp.workdps(red.dps):
        n, M, J = red.n, red.M, red.J
        lm = mp.matrix([mp.mpc(z) for z in lam])
        sel = [i for i in range(M) if i >= n or red.S[i] < thr]
        if PLANT_NULL and sel:      # the selftest: the projection must remove this exactly, and --mutate=noproj must feel it
            col = red.PV[:, sel[0]]
            lm = lm + PLANT_NULL * mp.fsum(abs(z) for z in lm) / mp.fsum(abs(z) for z in col) * col
        if project and sel:
            Q = mp.matrix(J, len(sel))
            for j in range(J):
                for c, i in enumerate(sel):
                    Q[j, c] = red.PV[j, i]
            lm = lm - Q * mp.lu_solve(Q.H * Q, Q.H * lm)
        l1 = mp.fsum(abs(lm[j]) for j in range(J))
        v = red.V * (red.Phi.H * lm)
        big = [i for i in range(n) if i not in sel]
        mu = mp.matrix(n, 1)
        for i in big:
            for k in range(n):
                mu[k] += red.U[k, i] * v[i] / red.S[i]
        val = mp.re(mp.fsum(mp.conj(v[i]) * red.beta[i] / red.S[i] for i in big))
        if MUT_DUAL != "dual":      # --mutate=dual drops the residual term, which makes the bound invalid
            val -= R * mp.fsum(abs(mu[k]) for k in range(n))
        resid = max([abs(v[i]) for i in sel], default=mp.mpf(0))
        return val / l1, lm, float(resid)


def peak_of(Phi, c, dps):
    with mp.workdps(dps):
        d = Phi * c
        return max(abs(d[j]) for j in range(Phi.rows))


def peak_min(Phi, A, b, dps, radius=1, project=True, log=None, red=None):
    """the smallest peak over the twins with chi <= radius: P_lo, P_hi, the explicit twin c and the duals"""
    t0 = time.time()
    red = red or Reduced(Phi, A, b, dps)
    res = ipm(red.a, red.G, red.H, R_SOLVE * radius, red.r0, log=log)
    c = red.coeffs(res["x"])
    with mp.workdps(dps):
        r = A * c - b
        chi = max(abs(r[k]) for k in range(A.rows))
        p_hi = peak_of(Phi, c, dps)
        d = Phi * c
        active_p = sum(1 for j in range(Phi.rows) if abs(d[j]) >= p_hi * (1 - mp.mpf("1e-6")))
        active_r = sum(1 for k in range(A.rows) if abs(r[k]) >= radius * (1 - mp.mpf("1e-6")))
    lbs, best = {}, None             # every (stage, thr) bound is valid, so the largest is taken
    for si, snap in enumerate(res["snaps"]):
        for thr in THRESH:
            try:
                lb, _, _ = lower_bound(red, snap["lam"], radius, thr, project)
            except (ZeroDivisionError, ValueError):
                lb = None
            lbs[f"{si}:{thr:g}"] = float(lb) if lb is not None else None
            if lb is not None and (best is None or lb > best[0]):
                best = (lb, si, thr)
    p_lo, si, thr_best = best
    out = {"P_lo": float(p_lo), "P_hi": float(p_hi), "gap": float(p_hi / p_lo - 1) if p_lo > 0 else math.inf,
           "chi": float(chi), "tau_ipm": res["tau"], "thr": thr_best, "snap_t": res["snaps"][si]["t"],
           "stages": res["stages"], "newton": res["newton"], "stalled": res["stalled"], "centred": res["centred"],
           "rank": res["rank"], "active_peak": active_p, "active_resid": active_r, "lb_by_stage_thr": lbs,
           "seconds": time.time() - t0}
    res["lam"] = res["snaps"][si]["lam"]
    if log:
        log(f"    P in [{out['P_lo']:.8f}, {out['P_hi']:.8f}] (gap {out['gap']:.1e}; dual from t {out['snap_t']:.1e}, "
            f"thr {thr_best:g}); chi {out['chi']:.9f}; active: {active_p} grid points, {active_r} residuals; "
            f"{res['stages']} stages, {res['newton']} Newton steps, rank {res['rank']} ({out['seconds']:.0f}s)")
    return out, c, red, res


# ---------------------------------------------------------------- selftest
def unitary(M, seed, dps):
    rng = random.Random(seed)
    with mp.workdps(dps):
        Z = mp.matrix(M, M)
        for i in range(M):
            for j in range(M):
                Z[i, j] = mp.mpc(rng.gauss(0, 1), rng.gauss(0, 1))
        Q, _ = mp.qr(Z)
        return Q


def planted_separable(dps, radius=1):
    """Phi = R^H, A = [diag(s) 0] R^H with R unitary, so in c' = R^H c the problem separates: P* = max_k (|b_k| - 1)_+ /
    s_k. Weights 1e-30..1e30; the active constraint has s = 1"""
    M, n = 12, 8
    with mp.workdps(dps):
        s = [mp.mpf(v) for v in ("1e-30", "1e-10", "1", "1", "1e10", "1e20", "1e30", "1e-3")]
        q = [None, None, mp.mpf("3.1"), mp.mpf("1.7"), mp.mpf("2.5"), mp.mpf("0.9"), mp.mpf("2.0"), None]
        mag = [mp.mpf("0.5") if q[k] is None else 1 + s[k] * q[k] for k in range(n)]
        b = mp.matrix([mag[k] * mp.expjpi(mp.mpf(k) / 5) for k in range(n)])
        Rm = unitary(M, 672, dps)
        Phi = Rm.H
        A = mp.matrix(n, M)
        for k in range(n):
            for j in range(M):
                A[k, j] = s[k] * Rm.H[k, j]
        exact = max(q[k] for k in range(n) if q[k] is not None)
    return Phi, A, b, exact


def planted_cheb(dps, N=10, S=100, extra=60):
    """Phi[j, m] = T_m(x_j) on a grid with the N + 1 extrema of T_N, one constraint |S 2^(N-1) c_N - S| <= 1: the
    smallest max |p| is (1 - 1/S) 2^(1-N) (equioscillation)"""
    with mp.workdps(dps):
        xs = [mp.cos(mp.pi * j / N) for j in range(N + 1)] + [-1 + 2 * (mp.mpf(j) + mp.mpf("0.37")) / extra
                                                              for j in range(extra)]
        M = N + 1
        Phi = mp.matrix(len(xs), M)
        for j, x in enumerate(xs):
            for m in range(M):
                Phi[j, m] = mp.chebyt(m, x)
        A = mp.matrix(1, M)
        A[0, N] = S * mp.mpf(2) ** (N - 1)
        b = mp.matrix([mp.mpf(S)])
        exact = (1 - mp.mpf(1) / S) * mp.mpf(2) ** (1 - N)
    return Phi, A, b, exact


def selftest(mut=None):
    global MUT_DUAL, PLANT_NULL, MUT_DATA, TILT_SEED
    MUT_DUAL = mut
    MUT_DATA = "f64" if mut == "f64data" else None
    tc.FLOAT_FIT = pg.FLOAT_FIT = (mut == "floatdata")
    PLANT_NULL = 1e-3
    ok = True
    rad = mp.mpf("1.05") if mut == "radius" else 1
    proj = mut != "noproj"
    for name, maker in (("separable, weights 1e-30..1e30", planted_separable),
                        ("Chebyshev T_10, S = 100", planted_cheb)):
        Phi, A, b, exact = maker(DPS_FIT)
        out, c, _, _ = peak_min(Phi, A, b, DPS_FIT, radius=rad, project=proj)
        with mp.workdps(DPS_FIT):
            chi = max(abs((A * c - b)[k]) for k in range(A.rows))
        e_hi, e_lo = abs(out["P_hi"] / float(exact) - 1), abs(out["P_lo"] / float(exact) - 1)
        valid = out["P_lo"] <= float(exact) * (1 + 1e-12) and out["P_hi"] >= float(exact) * (1 - 1e-12)
        good = e_hi <= 1e-6 and e_lo <= 1e-6 and valid and chi <= 1
        ok &= good
        print(f"selftest planted {name}: P* = {float(exact):.10e}; P_hi {out['P_hi']:.10e} (rel {e_hi:.1e}), P_lo "
              f"{out['P_lo']:.10e} (rel {e_lo:.1e}), both within 1e-6 and on their side of P*: "
              f"{e_hi <= 1e-6 and e_lo <= 1e-6 and valid}; twin chi {float(chi):.9f} (<= 1); "
              f"{'PASS' if good else 'FAIL'}")
    # 3: the real chord basis, #670's planted 8-term density at n = 23: its smallest twin is no larger than itself
    wf = 1.0
    c2, _ = tc.plant(wf, "chord2")
    rel, _ = tc.err_model(wf)
    target = tc.planted_target(c2, 8)
    with mp.workdps(DPS_FIT):
        cm = [mp.mpf("0.8") ** m * mp.expjpi(mp.mpf(m) / mp.pi) for m in range(8)]
        s0 = mp.fsum(cm[m] * c2.moments(8)[m][0] for m in range(8))
        own = mp.matrix([cm[m] / s0 for m in range(8)] + [mp.mpc(0)] * (M_PEAK - 8))
    out, cc, chk_ok = run_one(c2, target, rel, ts.N23, M_PEAK, rad, proj)
    with mp.workdps(DPS_FIT):
        p_own = float(peak_of(grid_matrix(c2.ex, M_PEAK, GRID, DPS_FIT), own, DPS_FIT))
    good = (out["P_hi"] <= p_own * (1 + 1e-9) and out["P_lo"] <= out["P_hi"] * (1 + 1e-12) and out["gap"] <= 0.01
            and out["chi_check"] <= 1 + 1e-6)
    ok &= good
    print(f"selftest planted 8-term chord density, n {ts.N23}: own peak {p_own:.6f}; P in [{out['P_lo']:.6f}, "
          f"{out['P_hi']:.6f}] (P_lo <= P_hi <= own, gap {out['gap']:.1e} <= 0.01), chi at 250 digits "
          f"{out['chi_check']:.9f} (<= 1): {'PASS' if good else 'FAIL'}")
    # 4: the bound and the twin do not depend on the float64 bits of the whitening basis (what another platform's SVD moves): the same
    # problem with T's entries moved by 1e-16 relative agrees to 1e-12. --mutate=f64data rounds the barrier's data to float64, and
    # then it does not (about 1e-6 in P_lo)
    TILT_SEED = 1
    try:
        out2, _, _ = run_one(c2, target, rel, ts.N23, M_PEAK, rad, proj)
    finally:
        TILT_SEED = None
    d_lo, d_hi = abs(out2["P_lo"] / out["P_lo"] - 1), abs(out2["P_hi"] / out["P_hi"] - 1)
    good = d_lo <= 1e-12 and d_hi <= 1e-12
    ok &= good
    print(f"selftest whitening basis, the same problem with its entries moved by 1e-16: P_lo changes by {d_lo:.1e}, P_hi by "
          f"{d_hi:.1e} (<= 1e-12): {'PASS' if good else 'FAIL'}")
    # 5: the problem's data (the error model, the plant's fit, the targets, the weighted system and the arrays of the interior-point method)
    # are the same bits whatever numpy's lstsq, polyfit and log10 give: the same fingerprints with those three moved by 4e-16 relative.
    # Another platform's LAPACK and libm move them by that much or more, and P_lo moves by 1e9 times the data (#1167). --mutate=floatdata
    # takes the data through numpy's float64 fits, and then the fingerprints differ
    def data_stages():
        pl1 = {"chord2": tc.plant(wf, "chord2")}               # the plant's fit and the error model are inside the comparison
        fit1 = ts.chord_cols(pl1["chord2"][0], DPS_FIT, M_PEAK, NMAX)
        return {n: data_fingerprint(wf, n, "chord2", pl1, fit1, None)[0] for n in (23, 31)}     # 31 reads the error model's tail fit

    own_cl = [own[m] for m in range(M_PEAK)]
    fp0 = data_stages()
    fine0 = fine_peak(own_cl, c2.ex)
    with numpy_noise():
        fp1 = data_stages()
        fine1 = fine_peak(own_cl, c2.ex)
    for fp, fine in ((fp0, fine0), (fp1, fine1)):
        fp["fine peak"] = {"value": repr(fine)}                    # the fine-grid peak of the planted density, with its s
    moved = sorted({f"n {n} {k}" for n in fp0 for k in fp0[n] if fp0[n][k] != fp1[n][k]})
    good = not moved
    ok &= good
    print(f"selftest data independent of numpy's lstsq, polyfit, log10 and chebval moved by 4e-16 (stages {', '.join(fp0[23])}, at n 23 and 31, "
          f"and the fine peak): "
          f"{'all equal' if good else 'differ at ' + ', '.join(moved)}: {'PASS' if good else 'FAIL'}")
    print("selftest:", "PASS" if ok else "FAIL")
    return ok


# ---------------------------------------------------------------- stages
def case_data(base, target, rel, n, M, fit, J=GRID, mut=None):
    """the data of one minimisation at DPS_FIT: the targets sigma_0..sigma_(n-1) (scaled by --mutate=scale), the weighted system A c = b and
    the grid matrix"""
    sig = target[:n]
    err = tc.weights(sig, rel, n, 1.0, DPS_FIT)
    if mut == "scale":
        sig = [z * SCALE_MUT for z in sig]
    A, b = ts.weighted(fit, sig, err, n, M)
    return sig, A, b, grid_matrix(base.ex, M, J, DPS_FIT)


def run_one(base, target, rel, n, M, radius=1, project=True, log=None, mut=None, fit=None, chk=None, J=GRID):
    """the smallest peak chord twin of target (sigma_0..sigma_(n-1)) at n and M on s = j/J, with its checks at
    DPS_CHECK"""
    fit = fit or ts.chord_cols(base, DPS_FIT, M, NMAX)
    chk = chk or ts.chord_cols(base, DPS_CHECK, M, NMAX)
    sig = target[:n]
    errc = tc.weights(sig, rel, n, 1.0, DPS_CHECK)
    sig, A, b, Phi = case_data(base, target, rel, n, M, fit, J, mut)
    out, c, red, res = peak_min(Phi, A, b, DPS_FIT, radius, project, log)
    with mp.workdps(DPS_CHECK):
        A2, b2 = ts.weighted(chk, sig, errc, n, M)
        c2 = mp.matrix([mp.mpc(c[m]) for m in range(M)])
        out["chi_check"] = float(max(abs((A2 * c2 - b2)[k]) for k in range(n)))
        Phi2 = grid_matrix(base.ex, M, J, DPS_CHECK)
        red2 = Reduced(Phi2, A2, b2, DPS_CHECK)
        lb2, _, _ = lower_bound(red2, res["lam"], radius, out["thr"], project)
        out["P_lo_check"] = float(lb2)
        out["P_lo_check_rel"] = abs(float(lb2) / out["P_lo"] - 1)
    cl = [c[m] for m in range(M)]
    out["c_norm"] = float(mp.sqrt(mp.fsum(abs(z) ** 2 for z in cl)))
    out["c_max"] = max(float(abs(z)) for z in cl)
    out["c_abs"] = [float(abs(z)) for z in cl]
    out["P_fine"], out["argmax_fine"] = fine_peak(cl, base.ex)
    if log:
        log(f"    250 digits: chi {out['chi_check']:.9f}, P_lo {out['P_lo_check']:.8f} (rel "
            f"{out['P_lo_check_rel']:.1e}); context: peak on s = j/{FINE} {out['P_fine']:.6f} at s "
            f"{out['argmax_fine']:.4f}, ||c|| {out['c_norm']:.3e}, max|c| {out['c_max']:.3e}")
    return out, cl, True


def fine_peak(c, ex):
    """(peak, its s): the largest |(1-s)^ex sum_m c_m T_m(2s-1)| on s = j/FINE, j < FINE, and the first s that reaches it. The value is the
    correctly rounded float of a 60-digit mpmath evaluation (Clenshaw), because numpy's chebval and complex power, which this replaces, differ
    between platforms in the last bit (libm's cpow, fused multiply-adds): one ulp in one float of the peak stage between win2 and macOS (#1167).
    tc.FLOAT_FIT (the control of the selftest) takes the numpy path"""
    if tc.FLOAT_FIT:
        s = np.arange(FINE) / FINE
        v = np.polynomial.chebyshev.chebval(2 * s - 1, np.array([complex(z) for z in c])) * (1 - s) ** complex(ex)
        return float(np.max(np.abs(v))), float(s[int(np.argmax(np.abs(v)))])
    with mp.workdps(60):
        cs = [mp.mpc(z) for z in c]
        ex = mp.mpc(ex)
        best, arg = mp.mpf(-1), 0
        for j in range(FINE):
            x = mp.mpf(2 * j) / FINE - 1
            b1 = b2 = mp.mpc(0)
            for m in range(len(cs) - 1, 0, -1):
                b1, b2 = 2 * x * b1 - b2 + cs[m], b1
            v = abs((x * b1 - b2 + cs[0]) * mp.power(1 - mp.mpf(j) / FINE, ex))
            if v > best:
                best, arg = v, j
        return float(best), arg / FINE


def own_peaks(base, own_c):
    """chord2's own density (6 terms) on the judged grid, the context grid and s = j/FINE"""
    with mp.workdps(DPS_FIT):
        own = mp.matrix(list(own_c) + [mp.mpc(0)] * (M_PEAK - len(own_c)))
        out = {J: float(peak_of(grid_matrix(base.ex, M_PEAK, J, DPS_FIT), own, DPS_FIT)) for J in (GRID, GRID_CTX)}
    out[FINE] = fine_peak(own_c, base.ex)[0]
    return out


def separation(per, own, n):
    """the factor-3 rule of 8.2 on the peak, per node: rho_hi = P_hi(arcjump) / P_lo(chord2), rho_lo = P_lo(arcjump) /
    P_hi(chord2)"""
    sep = {}
    for wf, tw in per.items():
        c2, aj = tw["chord2"][n], tw["arcjump"][n]
        sep[wf] = {"rho_hi": aj["P_hi"] / c2["P_lo"], "rho_lo": aj["P_lo"] / c2["P_hi"],
                   "arcjump_over_own": aj["P_hi"] / own[wf], "arc_over_chord2": tw["arc"][n]["P_hi"] / c2["P_hi"]}
    hi_ok = all(x["rho_hi"] <= 3 for x in sep.values())
    lo_ok = all(x["rho_lo"] > 3 for x in sep.values())
    return {"nodes": sep, "verdict": "no peak prior separates" if hi_ok else
            ("a peak prior of factor 3 separates" if lo_ok else "mixed")}


def log_sep(log, label, s):
    log(f"{label}: " + "; ".join(f"wf {wf} rho {x['rho_lo']:.3f}..{x['rho_hi']:.3f}, arcjump / own "
                                 f"{x['arcjump_over_own']:.3f}, arc / chord2 {x['arc_over_chord2']:.3f}"
                                 for wf, x in s["nodes"].items()) + f" -> {s['verdict']}")


def run_peak(outdir, mut=None):
    log = ts.Log(outdir, "peak_plants", mut)
    rec = {"frozen": FROZEN, "mutate": mut, "nodes": {}}
    for wf in pg.NODES:
        pl = ts.size_targets(wf)
        base = pl["chord2"][0]
        fit, chk = ts.chord_cols(base, DPS_FIT, M_CONV, NMAX), ts.chord_cols(base, DPS_CHECK, M_CONV, NMAX)
        rel, info = tc.err_model(wf)
        node = rec["nodes"].setdefault(wf, {"errors": info})
        for n in NS:
            own_c, own_chi, _ = tc.twin_fit(fit, pl["chord2"][1][:n], rel, n, ts.M_CONTROL, 1.0)
            po = own_peaks(base, own_c)
            node.setdefault("own", {})[n] = {"P_own": po[GRID], "P_own_ctx": po[GRID_CTX], "P_own_fine": po[FINE],
                                             "chi": own_chi}
            log(f"wf {wf} n {n}: chord2's own density (M 6): peak {po[GRID]:.6f} on s = j/{GRID} ({po[GRID_CTX]:.6f} "
                f"on j/{GRID_CTX}, {po[FINE]:.6f} on j/{FINE}), chi {own_chi:.1e}")
            for kind in ("chord2",) if mut else ("chord2", "arcjump", "arc"):     # a mutation run judges P0 only
                log(f"  wf {wf} n {n} {kind}:")
                out, _, _ = run_one(base, pl[kind][1], rel, n, M_PEAK, log=log, mut=mut, fit=fit, chk=chk)
                node.setdefault("twins", {}).setdefault(kind, {})[n] = out
                if not mut:
                    log(f"    context, grid s = j/{GRID_CTX}:")
                    cx, _, _ = run_one(base, pl[kind][1], rel, n, M_PEAK, log=log, fit=fit, chk=chk, J=GRID_CTX)
                    node.setdefault("twins_ctx", {}).setdefault(kind, {})[n] = cx
                if wf == 1.0 and not mut:
                    cv, _, _ = run_one(base, pl[kind][1], rel, n, M_CONV, fit=fit, chk=chk)
                    out["M50"] = {k: cv[k] for k in ("P_lo", "P_hi", "gap", "chi_check")}
                    out["M50"]["rel_change"] = cv["P_hi"] / out["P_hi"] - 1
                    log(f"    M {M_CONV} (context): P in [{cv['P_lo']:.8f}, {cv['P_hi']:.8f}], "
                        f"{out['M50']['rel_change']:+.2e} relative to M {M_PEAK}")
                log.dump(rec)
    v = {"P_gap": True, "P_valid": True, "P0": {}, "separation": {}, "context_grid": {}}
    for wf, node in rec["nodes"].items():
        for kind, per in node["twins"].items():
            for n, o in per.items():
                v["P_gap"] &= o["gap"] <= 0.01
                v["P_valid"] &= (o["chi_check"] <= 1 + 1e-6 and o["P_lo_check_rel"] <= 1e-6
                                 and o["P_lo"] <= o["P_hi"] * (1 + 1e-12))
    for n in NS:
        p0 = {}
        for wf, node in rec["nodes"].items():
            c2, own = node["twins"]["chord2"][n], node["own"][n]["P_own"]
            p0[wf] = {"lo_ratio": c2["P_lo"] / own, "hi_ratio": c2["P_hi"] / own,
                      "pass": c2["P_lo"] >= 0.9 * own and c2["P_hi"] <= 1.1 * own}
        v["P0"][n] = {"nodes": p0, "pass": all(x["pass"] for x in p0.values())}
        log(f"n {n}: P0 " + "; ".join(f"wf {wf} P/P_own {x['lo_ratio']:.4f}..{x['hi_ratio']:.4f} "
                                      f"{'OK' if x['pass'] else 'BAD'}" for wf, x in p0.items()))
        if mut:
            continue
        own = {wf: node["own"][n]["P_own"] for wf, node in rec["nodes"].items()}
        v["separation"][n] = separation({wf: node["twins"] for wf, node in rec["nodes"].items()}, own, n)
        log_sep(log, f"n {n}: separation", v["separation"][n])
        own_x = {wf: node["own"][n]["P_own_ctx"] for wf, node in rec["nodes"].items()}
        v["context_grid"][n] = separation({wf: node["twins_ctx"] for wf, node in rec["nodes"].items()}, own_x, n)
        v["context_grid"][n]["P0_ratio"] = {wf: node["twins_ctx"]["chord2"][n]["P_lo"] / own_x[wf]
                                            for wf, node in rec["nodes"].items()}
        log_sep(log, f"n {n}: context, grid j/{GRID_CTX}: separation", v["context_grid"][n])
        log(f"n {n}: context, grid j/{GRID_CTX}: chord2's P_lo / own " + ", ".join(
            f"wf {wf} {x:.4f}" for wf, x in v["context_grid"][n]["P0_ratio"].items()))
    v["controls_pass"] = v["P_gap"] and v["P_valid"] and all(v["P0"][n]["pass"] for n in NS)
    log(f"P_gap {v['P_gap']}, P_valid {v['P_valid']}, P0 {[v['P0'][n]['pass'] for n in NS]}; controls pass: "
        f"{v['controls_pass']}")
    rec["verdict"] = v
    log.dump(rec)
    return v["controls_pass"]


def run_peak_real(outdir):
    plants = json.load(open(os.path.join(outdir, "peak_plants.json")))
    v = plants["verdict"]
    sep23 = v["separation"]["23"]["nodes"]
    if not (v["controls_pass"] and all(x["rho_lo"] > 3 for x in sep23.values())):
        print("frozen rule: the peak controls or the separation at n = 23 do not hold, so no real peak run")
        return False
    log = ts.Log(outdir, "peak_real", None)
    rec = {"frozen": FROZEN, "nodes": {}}
    real = pg.load_scan(pg.REAL["J1250"])       # the files' strings at full precision (sigma_load)
    for wf in pg.NODES:
        base = tc.plant(wf, "chord2")[0]
        rel, _ = tc.err_model(wf)
        sig = real[wf][:ts.N23]
        out, _, _ = run_one(base, sig, rel, ts.N23, M_PEAK, log=log)
        c2 = plants["nodes"][str(wf)]["twins"]["chord2"]["23"]
        out["rho_real"] = [out["P_lo"] / c2["P_hi"], out["P_hi"] / c2["P_lo"]]
        rec["nodes"][wf] = out
        log(f"wf {wf}: real smallest peak / chord2's: {out['rho_real'][0]:.3f}..{out['rho_real'][1]:.3f}")
    log.dump(rec)
    return True


def _md5(*items):
    h = hashlib.md5()
    for x in items:
        h.update(x if isinstance(x, bytes) else str(x).encode())
    return h.hexdigest()[:12]


def _nstr(z):
    return mp.nstr(z, 40)


def data_fingerprint(wf, n, kind, pl=None, fit=None, rel=None, with_reduced=True):
    """a short md5 of each stage of a case's data, in the order they are made: the error model, the plant (coefficients and end points), its
    targets, the weighted system and the reduced float64 arrays that go to the interior-point method. Two machines whose lines are equal
    solve the same problem; the first stage that differs is where they part. Returns (stages, the pieces for the minimisation)"""
    pl = pl or ts.size_targets(wf)
    base, target = pl[kind]
    fit = fit or ts.chord_cols(pl["chord2"][0], DPS_FIT, M_PEAK, NMAX)
    rel = rel or tc.err_model(wf)[0]
    fp = {"rel": _md5(repr(rel)),
          "plant": _md5(*[_nstr(z) for z in base.c], _nstr(base.P0), _nstr(base.P1), _nstr(base.ex), base.M),
          "target": _md5(*[_nstr(z) for z in target[:n]])}
    sig, A, b, Phi = case_data(base, target, rel, n, M_PEAK, fit)
    fp["Ab"] = _md5(*[_nstr(A[i, j]) for i in range(A.rows) for j in range(A.cols)], *[_nstr(b[i]) for i in range(b.rows)])
    red = None
    if with_reduced:
        red = Reduced(Phi, A, b, DPS_FIT)
        fp["reduced"] = _md5(*(np.ascontiguousarray(x).tobytes() for x in (red.a, red.G, red.H, red.r0)), repr(red.ridge_log10))
    return fp, (A, b, Phi, red)


def case_line(wf, n, kind, ipm=True, pl=None, fit=None, rel=None):
    """one line: wf, n, kind, the data fingerprints and (with ipm) the printed bracket at full digits, no timings: a line that two
    machines print equal is the same minimisation to the last bit"""
    fp, (A, b, Phi, red) = data_fingerprint(wf, n, kind, pl, fit, rel)
    ex = (pl or ts.size_targets(wf))[kind][0].ex
    line = f"case wf {wf} n {n} {kind}: " + " ".join(f"{k} {v}" for k, v in fp.items())
    if ipm:
        res = ipm_run(red, A, b, Phi, ex)
        line += (f" | P_lo {float(res['P_lo'])!r} P_hi {float(res['P_hi'])!r} tau {float(res['tau_ipm'])!r} thr {res['thr']} "
                 f"snap_t {float(res['snap_t'])!r} stages {res['stages']} newton {res['newton']} P_fine {res['P_fine']!r} argmax_fine {res['argmax_fine']!r}")
    return line


def ipm_run(red, A, b, Phi, ex):
    out, c, _, _ = peak_min(Phi, A, b, DPS_FIT, 1, True, None, red=red)
    out["P_fine"], out["argmax_fine"] = fine_peak([c[m] for m in range(M_PEAK)], ex)
    return out


@contextlib.contextmanager
def numpy_noise(rel=4e-16):
    """numpy's lstsq, polyfit, log10 and chebval with every result moved by 4e-16 relative: another platform's LAPACK and libm, milder than the
    real difference (the plant fit's float64 lstsq is off by up to 1.4e-12 in x)"""
    f_lstsq, f_poly, f_log, f_cheb = np.linalg.lstsq, np.polyfit, np.log10, np.polynomial.chebyshev.chebval

    def lstsq(*a, **k):
        r = f_lstsq(*a, **k)
        return (r[0] * (1 + rel),) + tuple(r[1:])

    np.linalg.lstsq = lstsq
    np.polyfit = lambda *a, **k: f_poly(*a, **k) * (1 + rel)
    np.log10 = lambda *a, **k: f_log(*a, **k) * (1 + rel)
    np.polynomial.chebyshev.chebval = lambda *a, **k: f_cheb(*a, **k) * (1 + rel)
    try:
        yield
    finally:
        np.linalg.lstsq, np.polyfit, np.log10, np.polynomial.chebyshev.chebval = f_lstsq, f_poly, f_log, f_cheb


def run_cases(argv, mut):
    """the `case` command: lines of case_line for the given --wf, --n, --kind (default all 18), --no-ipm for the data fingerprints only"""
    opt = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in argv if a.startswith("--") and "=" in a}
    wfs = [float(opt["--wf"])] if "--wf" in opt else list(pg.NODES)
    ns = [int(opt["--n"])] if "--n" in opt else list(NS)
    kinds = [opt["--kind"]] if "--kind" in opt else ["chord2", "arcjump", "arc"]
    if mut == "floatdata":
        tc.FLOAT_FIT = pg.FLOAT_FIT = True
    for wf in wfs:
        pl = ts.size_targets(wf)
        fit = ts.chord_cols(pl["chord2"][0], DPS_FIT, M_PEAK, NMAX)
        rel = tc.err_model(wf)[0]
        for n in ns:
            for kind in kinds:
                print(case_line(wf, n, kind, "--no-ipm" not in argv, pl, fit, rel), flush=True)
    return True


def main():
    argv = sys.argv[1:]
    from raw_out import pop_allow, require_raw
    allow = pop_allow(argv)
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    if "--selftest" in argv:
        sys.exit(0 if selftest(mut) else 1)
    if argv and argv[0] == "case":
        sys.exit(0 if run_cases(argv[1:], mut) else 1)
    argv = [a for a in argv if not a.startswith("--")]
    if len(argv) != 2 or argv[0] not in ("peak", "peak_real"):
        raise SystemExit(__doc__)
    stage, outdir = argv
    require_raw(os.path.join(outdir, "x.json"), allow=allow)
    os.makedirs(outdir, exist_ok=True)
    fn = {"peak": lambda: run_peak(outdir, mut), "peak_real": lambda: run_peak_real(outdir)}[stage]
    sys.exit(0 if fn() else 1)


if __name__ == "__main__":
    main()
