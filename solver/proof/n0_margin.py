#!/usr/bin/env python3
"""B7's margin at M harmonics, Lemma P in double precision (proof/B3_scope.md section 11, #364).

Double precision, NOT rigorous: numerical evidence, no bound. For Theorem A(M)'s centre p^ (b5_numeric.CENTRES) it computes

  y+       the lateral solution of the M-harmonic inner system in (D, S, C) of inner_np.py (xi variables, the variables of
           validated_int.py): the ray arg xi = phi0 from r0 to 0.2, the arc |xi| = 0.2 to the real axis, the real axis
           to xi1 = 0.3 (the path of A_M.md section 1), then the real axis from 0.2 back to 0.09 (z = u* = 0.0081);
  g, J     g = (Re, Im of J_1, ..., J_M), J_nu = D+_nu(0.3) - conj(D+_-nu(0.3)); its Jacobian J = dg/dp in the parameters
           p = (A, w/w_inf, B3, C3, ...) of Theorem A(M) (2 real at M = 1, 4 at M = 3), from the variational equation along
           the whole path (start derivatives by central differences of the series);
  chi      the adjoint of the linearized flow along the real axis, backward from 0.3 to 0.09: row nu of chi is e_{D,+nu}^T
           Phi(0.09 -> 0.3), integrated as chi' = -chi Jac (and, as a check, by the forward transfer matrix);
  l~       l~_{nu,i} = chi_nu^T psi_i(u*), psi_i the fast-type solution with label e_i (n0_inner.label_distortion's columns,
           times e^{-1/(2u*)}, in (D, S, C) by D = xi P, S = z Q, Q = C^-1 (Phi + (1 + s) P - [psi_C Q]), as in b7_ift.ell_bound);
           l~0 = u* e^{-1/(2u*)} chi_S^T C^-1 V u*^Lambda (b7_ift.ell_bound's formula) and the norms ||l~||_1;
  margin   B7's degree margin ln(||V|| ||V^-1|| ||l~|| / ((1 - ||R||) min_dX |J_D|)) (n0_levers.py), min over the boundary of
           a box X of |J_D| by the linear model J_D(p) = J_D(p^) + J (p - p^).

    python3 n0_margin.py --M=1|3|5 [--ustar=0.0081] [--h=1e-9] [--out=file.json]
    python3 n0_margin.py check --M=1|3          the checks, each with a mutation (below)
    python3 n0_margin.py --M=3 --mutate=transpose|jac|dw|jstart|conv|dual     one planted error each: the checks must fail

Mutations: transpose (chi by the forward Jacobian in place of its transpose), jac (one coupling term of the Jacobian
dropped), dw (the dRHS/dw column of the frequency left out of J), jstart (the start derivative in A 0.1 % off), conv (the factor z of S = z Q dropped in the conversion), dual (the weights of the closed-form minimum dropped).
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "inner_stokes"))
import inner_np as IN  # noqa: E402
import n0_inner as NI  # noqa: E402  (reads --M= through b5_numeric)

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
M = NI.M
BN = NI.BN
W0 = IN.W0
RTOL, ATOL = 1e-12, 1e-15
XI1, RHO, XIL = 0.3, 0.2, 0.09


class System:
    """inner_np.Inner's right-hand side with its Jacobian as matrices (full grid k = -L..L, reduced by the masks)"""

    def __init__(self, M, p):
        self.M = M
        self.wf = float(p[1])
        self.w = W0 * self.wf
        self.inner = IN.Inner(M, self.w, IN.Fh_from([float(x) for x in p], M), True)
        L = self.L = M + 2
        N = self.N = 2 * L + 1
        k = np.arange(-L, L + 1)
        self.k = k
        self.o = self.inner.odd.astype(float)
        self.e = self.inner.even.astype(float)
        self.io = np.where(self.inner.odd)[0]
        self.ie = np.where(self.inner.even)[0]
        self.no, self.ne = len(self.io), len(self.ie)
        self.n = 2 * self.no + self.ne
        idx = np.arange(N)[:, None] - np.arange(N)[None, :] + L          # T[k, j] = a[k - j]
        self.tidx = np.clip(idx, 0, N - 1)
        self.tmask = ((idx >= 0) & (idx < N)).astype(float)
        self.sel = np.concatenate([self.io, N + self.io, 2 * N + self.ie])      # reduced rows/cols of the 3N system
        self.imw = 1j * k * self.w * self.o

    def T(self, a):
        return a[self.tidx] * self.tmask

    def full(self, y):
        N = self.N
        D, S, C = np.zeros(N, complex), np.zeros(N, complex), np.zeros(N, complex)
        D[self.io], S[self.io], C[self.ie] = y[:self.no], y[self.no:2 * self.no], y[2 * self.no:]
        return D, S, C

    def rhs(self, xi, y):
        return self.inner.rhs(xi, y)

    def jac(self, xi, y, with_w=False):
        """the n x n Jacobian of rhs in y (and, with_w, d rhs / d(w/w_inf) as a vector)"""
        N, o, e, T = self.N, self.o, self.e, self.T
        D, S, C = self.full(y)
        x2 = xi * xi
        I = np.eye(N)
        Z = np.zeros((N, N), complex)
        TC, TS, TD = T(C), T(S), T(D)
        f = o * (TC @ S - self.imw * xi * D) / x2
        dfD = -np.diag(o * self.imw) / xi
        dfS = np.diag(o) @ TC / x2
        dfC = np.diag(o) @ TS / x2
        E = e * (TD @ D) / 2
        dED = np.diag(e) @ TD
        cE = e * (TC @ E)
        dcED = np.diag(e) @ TC @ dED
        dcEC = np.diag(e) @ T(E)
        Tf, TcE = T(xi * f), T(cE)
        do = np.diag(o)
        # r2 = o [ T(C)(xi f) + T(cE) D - T(C) D ]
        r2D = do @ (TC @ (xi * dfD) + TD @ dcED + TcE - TC)
        r2S = do @ (TC @ (xi * dfS))
        r2C = do @ (Tf + TC @ (xi * dfC) + TD @ dcEC - TD)
        if MUT == "jac":                                  # MUTATION: the dependence of r2 on C through [C xi D'] dropped
            r2C = do @ (TC @ (xi * dfC) + TD @ dcEC - TD)
        dSD = r2D / x2
        dSS = r2S / x2 - np.diag(o * self.imw) / xi
        dSC = r2C / x2
        J3 = np.block([[dfD, dfS, dfC], [dSD, dSS, dSC], [dcED / xi, Z, dcEC / xi]])
        Jr = J3[np.ix_(self.sel, self.sel)]
        if not with_w:
            return Jr
        j = 1j * self.k * o
        dfw = -o * j * D / xi
        dr2w = o * (TC @ (xi * dfw))
        dSw = o * (dr2w - j * xi * S) / x2
        v = np.concatenate([dfw, dSw, np.zeros(N, complex)])[self.sel] * W0
        return Jr, v


def series_start(sysm, r0, phi, jfix=None):
    """the optimal-truncation series at xi0 = r0 e^{i phi} (inner_np), with the truncation index of the centre fixed"""
    J = int(1.2 / (2 * r0 * r0)) + 40 if jfix is None else jfix
    Y, jt, _ = sysm.inner.series_at(r0 * np.exp(1j * phi), J)
    return Y, jt


def path_legs(phi, r0):
    """(kind, a, b, par): ray (t in [r0, RHO]), arc (theta in [phi, 0]), real (t in [RHO, XI1])"""
    return [("ray", r0, RHO, phi), ("arc", phi, 0.0, RHO), ("real", RHO, XI1, 0.0)]


def leg_map(kind, par):
    if kind == "ray":
        u = np.exp(1j * par)
        return (lambda t: t * u), (lambda t: u)
    if kind == "arc":
        return (lambda t: par * np.exp(1j * t)), (lambda t: 1j * par * np.exp(1j * t))
    return (lambda t: t + 0j), (lambda t: 1.0 + 0j)


def start_params(M):
    """the ray of the certificate: M = 1 Theorem A(1)'s (3 pi/8 from 0.1), else hier.py's (5 pi/16 from r0_for)"""
    if M == 1:
        return 3 * math.pi / 8, 0.1
    s = IN.Inner(M, W0, {1: 1.0, -1: 1.0})
    return (math.pi / 2 + IN.DELTA) / 2, s.r0_for()


def path_run(p, cols=True, want_real=True, dstep=1e-6):
    """y+ and (with cols) its derivative columns dy/dp_k along the path to xi1 = 0.3; the real axis is kept for the legs
    after it. Returns dict with y1 (state at 0.3), W1 (n x m), y02 (state at 0.2), W02 and the system"""
    p = [float(x) for x in p]
    m = len(p)
    sysm = System(M, p)
    phi, r0 = start_params(M)
    y0, jt = series_start(sysm, r0, phi)
    n = sysm.n
    W = np.zeros((n, m), complex)
    if cols:
        for kk in range(m):
            d = dstep * max(1.0, abs(p[kk]))
            pp, pm = list(p), list(p)
            pp[kk] += d
            pm[kk] -= d
            yp, _ = series_start(System(M, pp), r0, phi, jfix=jt)
            ym, _ = series_start(System(M, pm), r0, phi, jfix=jt)
            W[:, kk] = (yp - ym) / (2 * d)
        if MUT == "jstart":                               # MUTATION: the start derivative in A 0.1 % off
            W[:, 0] *= 1.001
    y = y0
    out = {}
    for kind, a, b, par in path_legs(phi, r0):
        xf, dxf = leg_map(kind, par)
        if cols:
            def f(t, s):
                xi, dxi = xf(t), dxf(t)
                yy, WW = s[:n], s[n:].reshape(n, m)
                Jr, v = sysm.jac(xi, yy, with_w=True)
                dW = Jr @ WW
                if MUT != "dw":
                    dW[:, 1] += v
                return np.concatenate([sysm.rhs(xi, yy), dW.ravel()]) * dxi
            s0 = np.concatenate([y, W.ravel()])
        else:
            f = lambda t, s: sysm.rhs(xf(t), s) * dxf(t)
            s0 = y
        sol = solve_ivp(f, (a, b), s0, method="DOP853", rtol=RTOL, atol=ATOL)
        if not sol.success:
            raise RuntimeError(sol.message)
        s1 = sol.y[:, -1]
        y = s1[:n]
        if cols:
            W = s1[n:].reshape(n, m)
        if kind == "real":
            out["steps_real"] = sol.t.size
        if kind == "arc":
            out["y02"] = y.copy()
    out.update(y1=y, W1=W if cols else None, sysm=sysm, phi=phi, r0=r0, jt=jt)
    return out


def g_of(sysm, y, W=None):
    """g = (Re J_1, Im J_1, Re J_3, ...) and its Jacobian from the columns"""
    no = sysm.no
    odd = [int(sysm.k[i]) for i in sysm.io]
    pos = {mu: i for i, mu in enumerate(odd)}
    nus = [nu for nu in range(1, M + 1, 2)]
    Jc = np.array([y[pos[nu]] - np.conj(y[pos[-nu]]) for nu in nus])
    g = np.array([v for z in Jc for v in (z.real, z.imag)])
    if W is None:
        return Jc, g, None
    JW = np.array([[W[pos[nu], kk] - np.conj(W[pos[-nu], kk]) for kk in range(W.shape[1])] for nu in nus])
    # d conj(D)/dp_k = conj(dD/dp_k) for real p
    Jac = np.zeros((2 * len(nus), W.shape[1]))
    for a in range(len(nus)):
        Jac[2 * a], Jac[2 * a + 1] = JW[a].real, JW[a].imag
    return Jc, g, Jac



# ----------------------------------------------------------------------------------------------------------------------
# the real axis from 0.09 to 0.3: y+, the forward transfer matrix and the adjoint
# ----------------------------------------------------------------------------------------------------------------------
def real_axis(r, xil=XIL):
    """dense y+(xi) on [xil, 0.3]: the path's state at 0.2 continued back to xil (the fast modes decay backward) and
    forward to 0.3 (the same solution as the path's last leg)"""
    sysm, y02 = r["sysm"], r["y02"]
    f = lambda t, y: sysm.rhs(t + 0j, y)
    back = solve_ivp(f, (RHO, xil), y02, method="DOP853", rtol=RTOL, atol=ATOL, dense_output=True)
    fwd = solve_ivp(f, (RHO, XI1), y02, method="DOP853", rtol=RTOL, atol=ATOL, dense_output=True)
    return lambda x: (back.sol(x) if x < RHO else fwd.sol(x)), back.y[:, -1]


def transfer(sysm, Y, xil=XIL):
    """Phi(xil -> 0.3): d Phi / d xi = Jac(xi, y+(xi)) Phi, Phi(xil) = I"""
    n = sysm.n
    def f(t, s):
        return (sysm.jac(t + 0j, Y(t)) @ s.reshape(n, n)).ravel()
    sol = solve_ivp(f, (xil, XI1), np.eye(n, dtype=complex).ravel(), method="DOP853", rtol=RTOL, atol=ATOL)
    return sol.y[:, -1].reshape(n, n)


def adjoint(sysm, Y, xil=XIL):
    """chi_nu (nu = 1, 3, ..., M): d chi / d xi = -chi Jac, chi(0.3) = e_{D,+nu}^T, backward to xil. Rows of the result"""
    n = sysm.n
    odd = [int(sysm.k[i]) for i in sysm.io]
    nus = list(range(1, M + 1, 2))
    chi0 = np.zeros((len(nus), n), complex)
    for a, nu in enumerate(nus):
        chi0[a, odd.index(nu)] = 1.0
    def f(t, s):
        Jr = sysm.jac(t + 0j, Y(t))
        X = s.reshape(len(nus), n)
        return (-(X @ Jr.T if MUT == "transpose" else X @ Jr)).ravel()
    sol = solve_ivp(f, (XI1, xil), chi0.ravel(), method="DOP853", rtol=RTOL, atol=1e-300)
    return sol.y[:, -1].reshape(len(nus), n), sol.t.size


# ----------------------------------------------------------------------------------------------------------------------
# the fast-type solutions at u* in (D, S, C), and l~
# ----------------------------------------------------------------------------------------------------------------------
def to_PhiC(sysm, y, xi):
    """(D, S, C) -> the inner state (P, Phi, C) of n0_inner: P = D/xi, Q = S/z, Phi = C_op Q - (1 + s) P"""
    D, S, C = sysm.full(y)
    odd, even = sysm.io, sysm.ie
    mus = [int(sysm.k[i]) for i in odd]
    P = D[odd] / xi
    Q = S[odd] / (xi * xi)
    Cop = np.array([[C[sysm.L + (a - b)] if abs(a - b) <= sysm.M + 1 else 0 for b in mus] for a in mus])
    Dg = np.array([1 + 1j * a * sysm.w for a in mus])
    Phi = Cop @ Q - Dg * P
    return list(P) + list(Phi) + [C[i] for i in even], Cop, Q


def fast_cols(ustar, Yu, zs=1e-4):
    """n0_inner.label_distortion's computation, returning the columns u_i(u*) (u = e^{1/(2z)} psi, (P, Phi, C)) with
    R~; the same code with its return value widened"""
    NO, NE, NY = NI.NO, NI.NE, NI.NY
    G, lam, V, Vi = NI.transport()
    Yat = NI.inner_real(ustar, Yu)

    def drhs(z, v, du):
        t = 1e-7 / max(abs(x) for x in du)
        rp, rm = NI.g0rows(z, [a + t * b for a, b in zip(v, du)]), NI.g0rows(z, [a - t * b for a, b in zip(v, du)])
        d = [(a - b) / (2 * t) for a, b in zip(rp, rm)]
        return [d[i] - (0 if NO <= i < 2 * NO else du[i] / (2 * z * z)) for i in range(NY)]
    cols = []
    for i in range(NO):
        uF = [V[rr][i] * NI.zpow(zs, lam[i]) for rr in range(NO)]
        u0 = [zs * x for x in uF] + uF + [0j] * NE
        U0 = 1 / zs

        def f(s, y):
            z = 1 / (U0 - s)
            du = NI.unpack(y, 1)[0]
            rr = drhs(z, Yat(z), du)
            return NI.pack([[z * z * x for x in rr]])
        y, _, _ = NI.dopri(f, 0.0, U0 - 1 / ustar, NI.pack([u0]), rtol=1e-10, atol=1e-14)
        cols.append(NI.unpack(y, 1)[0])
    Rt = [[0j] * NO for _ in range(NO)]
    for i in range(NO):
        uPhi = cols[i][NO:2 * NO]
        w = [sum(Vi[rr][c] * uPhi[c] for c in range(NO)) for rr in range(NO)]
        a = [w[rr] / NI.zpow(ustar, lam[rr]) for rr in range(NO)]
        for rr in range(NO):
            Rt[rr][i] = a[rr] - (1 if rr == i else 0)
    return cols, np.array(Rt), (lam, V, Vi)


def cols_to_dsc(sysm, cols, ustar, Cop, Q):
    """the fast-type solutions psi_i = e^{-1/(2u*)} u_i in the (D, S, C) layout of System: D = xi P, S = z Q',
    Q' = C_op^-1 (Phi + (1 + s) P - [psi_C Q])"""
    NO, NE = NI.NO, NI.NE
    xi = math.sqrt(ustar)
    mus = [int(sysm.k[i]) for i in sysm.io]
    evens = [int(sysm.k[i]) for i in sysm.ie]
    Dg = np.array([1 + 1j * a * sysm.w for a in mus])
    ef = math.exp(-1 / (2 * ustar))
    out = []
    for c in cols:
        P, Phi, Cc = np.array(c[:NO]) * ef, np.array(c[NO:2 * NO]) * ef, np.array(c[2 * NO:]) * ef
        CQ = np.array([sum(Cc[j] * (Q[mus.index(a - nu)] if (a - nu) in mus else 0) for j, nu in enumerate(evens)) for a in mus])
        dQ = np.linalg.solve(Cop, Phi + (0 if MUT == "conv" else 1) * Dg * P - CQ)
        out.append(np.concatenate([xi * P, (1.0 if MUT == "conv" else ustar) * dQ, Cc]))
    return np.array(out).T                                   # n x NO


def ell_data(r, ustar, chi):
    """l~ (rows nu, columns i), l~0, R~, V, and the norms"""
    sysm = r["sysm"]
    Yu = r["Yu"]
    xi = math.sqrt(ustar)
    state, Cop, Q = to_PhiC(sysm, Yu, xi)
    cols, Rt, (lam, V, Vi) = fast_cols(ustar, state, zs=float(OPTS.get("zs", "1e-4")))
    Psi = cols_to_dsc(sysm, cols, ustar, Cop, Q)
    ell = chi @ Psi                                          # (nu rows) x NO
    no = sysm.no
    chiS = chi[:, no:2 * no]
    Vm = np.array(V)
    lam = np.array(lam)
    ef = math.exp(-1 / (2 * ustar))
    l0 = ustar * ef * (chiS @ np.linalg.inv(Cop) @ Vm @ np.diag([NI.zpow(ustar, x) for x in lam]))
    return dict(ell=ell, l0=l0, Rt=Rt, V=Vm, Vi=np.array(Vi), lam=lam, Cop=Cop, Psi=Psi)


# ----------------------------------------------------------------------------------------------------------------------
# norms, boxes, margins
# ----------------------------------------------------------------------------------------------------------------------
def rows1(a):
    return np.abs(a).sum(axis=1)


def dual_min(B, w, g0=None, npts=20001):
    """min over the boundary of x in [-1, 1]^d of N(g0 + B x), N(y) = max_nu |y_nu| / w_nu over the complex pairs
    y_nu = (y[2 nu], y[2 nu + 1]). g0 = None: the closed form 1 / max over rows r of B^-1 of sum_nu w_nu |r_nu|_2 (a norm's
    dual), attained at an explicit point; with g0 and d = 2 by sampling the four edges"""
    d = B.shape[0]
    pairs = d // 2
    if g0 is None:
        Bi = np.linalg.inv(B)
        sc = [sum(w[a] * math.hypot(Bi[r, 2 * a], Bi[r, 2 * a + 1]) for a in range(pairs)) for r in range(d)]
        return 1.0 / max(sc)
    assert d == 2
    t = np.linspace(-1, 1, npts)
    best = math.inf
    for fixed in (0, 1):
        for sg in (-1, 1):
            x = np.zeros((2, npts))
            x[fixed], x[1 - fixed] = sg, t
            y = g0[:, None] + B @ x
            best = min(best, float(np.min(np.hypot(y[0], y[1]) / w[0])))
    return best


def corner_signs(d):
    return [np.array([1 if (k >> i) & 1 else -1 for i in range(d)], float) for k in range(2 ** d)]


def _jac_at(args):
    M_, p = args
    r = path_run(p)
    return g_of(r["sysm"], r["y1"], r["W1"])[2]


def jacobians(plist, procs=4):
    if procs <= 1 or len(plist) == 1:
        return [_jac_at((M, p)) for p in plist]
    import concurrent.futures as cf
    import multiprocessing as mpc
    with cf.ProcessPoolExecutor(procs, mp_context=mpc.get_context("fork")) as ex:
        return list(ex.map(_jac_at, [(M, p) for p in plist]))


def nonlin(p0, J0, P, s, w, procs=4):
    """the linear model's error at the 2^d corners of the box p0 + P diag(s) x: e_c = (J_c - J_0) dp_c / 2 (the integral of
    J along the segment, J taken linear along it), against the image |J_0 dp_c| in the norm N. Returns the largest ratio
    |e_c| / |J_0 dp_c| and the largest |e_c|"""
    d = len(p0)
    cs = corner_signs(d)
    dps = [P @ (s * c) for c in cs]
    Js = jacobians([list(np.array(p0) + dp) for dp in dps], procs)
    pairs = d // 2
    Nn = lambda y: max(math.hypot(y[2 * a], y[2 * a + 1]) / w[a] for a in range(pairs))
    worst, worst_img, kc = 0.0, 0.0, 0.0
    B0i = np.linalg.inv(J0 @ P @ np.diag(s))
    for dp, Jc in zip(dps, Js):
        e = 0.5 * (Jc - J0) @ dp
        worst = max(worst, Nn(e) / Nn(J0 @ dp))
        worst_img = max(worst_img, Nn(e))
        kc = max(kc, float(rows1(np.eye(d) - B0i @ (Jc @ P @ np.diag(s))).max()))
    return worst, worst_img, kc


def ell_at(r, Y, sysm, ustar):
    """chi, l~ and the norms at one matching point u*: the adjoint runs back from 0.3 to xi = sqrt(u*)"""
    xil = math.sqrt(ustar)
    r = dict(r, Yu=Y(xil))
    chi, nadj = adjoint(sysm, Y, xil)
    Phi = transfer(sysm, Y, xil)
    odd = [int(sysm.k[i]) for i in sysm.io]
    nus = list(range(1, M + 1, 2))
    chi_fwd = np.array([Phi[odd.index(nu)] for nu in nus])
    chi_diff = float(np.abs(chi_fwd - chi).max() / np.abs(chi).max())
    ed = ell_data(r, ustar, chi)
    ell, l0, Rt, V, Vi = ed["ell"], ed["l0"], ed["Rt"], ed["V"], ed["Vi"]
    n_nu = rows1(ell)
    fwd = np.array([[(Phi @ ed["Psi"][:, i])[odd.index(nu)] for i in range(ed["Psi"].shape[1])] for nu in nus])
    fwd_diff = float(np.abs(fwd - ell).max() / np.abs(ell).max())
    l0R = l0 @ (np.eye(len(ed["lam"])) + Rt)
    Rfull = V @ Rt @ Vi
    return dict(ustar=ustar, chi=[[[c.real, c.imag] for c in row] for row in chi], chi_max=float(np.abs(chi).max()), chi_fwd_diff=chi_diff, psi_fwd_diff=fwd_diff,
                ell=[[[c.real, c.imag] for c in row] for row in ell], ell_norm_rows=n_nu.tolist(),
                ell_norm=float(n_nu.max()), ell0_norm_rows=rows1(l0).tolist(), rest_rows=rows1(ell - l0R).tolist(),
                r=float(rows1(Rt).max()), inv_norm=float(rows1(np.linalg.inv(np.eye(len(Rfull)) + Rfull)).max()),
                Vn=float(rows1(V).max()), Vinv=float(rows1(Vi).max()),
                Rt=[[[c.real, c.imag] for c in row] for row in Rt], steps_adj=nadj)


def analyze(ustar, h, with_boxes, procs=4, more=()):
    t0 = time.time()
    p0 = [float(x) for x in BN.CENTRES[M]]
    r = path_run(p0)
    sysm = r["sysm"]
    Jc0, g0, J = g_of(sysm, r["y1"], r["W1"])
    Y, y09 = real_axis(r)
    out = ell_at(r, Y, sysm, ustar)
    n_nu = np.array(out["ell_norm_rows"])
    sv = np.linalg.svd(J, compute_uv=False)
    out.update(M=M, p_hat=p0, g_hat=[float(x) for x in g0], J=J.tolist(), sv=sv.tolist())
    out["by_ustar"] = {repr(ustar): {k: out[k] for k in ("ell_norm", "ell_norm_rows", "r", "inv_norm", "Vn", "Vinv")}}
    for u2 in more:
        e2 = ell_at(r, Y, sysm, u2)
        out["by_ustar"][repr(u2)] = {k: e2[k] for k in ("ell_norm", "ell_norm_rows", "r", "inv_norm", "Vn", "Vinv", "chi_fwd_diff", "psi_fwd_diff")}
        print(f"  u* = {u2}: ||l~|| = {e2['ell_norm']:.4e} (rows {', '.join(f'{x:.3e}' for x in e2['ell_norm_rows'])}), r = {e2['r']:.4f}, "
              f"||(I + R)^-1|| = {e2['inv_norm']:.4f}, chi vs forward {e2['chi_fwd_diff']:.1e}", flush=True)
    # g(p^) = 0 for M > 1: Theorem A(M)'s centre is the refined zero (1e-25 outer); the double-precision g(p^) is at the
    # noise floor of the integration. At M = 1 the three offsets: computed, certified (lemma6_path_point.json), zero
    d = len(p0)
    nus = list(range(1, M + 1, 2))
    w_lit, w_row = np.ones(len(nus)), n_nu
    boxes = {}
    if M == 1:
        import b7_ift as B7
        JDc, _, _ = B7.theoremA_data()
        g_cert = np.array([float(JDc.real.mid()), float(JDc.imag.mid())])
        out["g_cert"] = g_cert.tolist()
        gset = {"computed": g0, "certified": g_cert}
    else:
        gset = {"zero": None}

    def add(name, P, s):
        B = J @ P @ np.diag(s)
        rec = dict(s=[float(x) for x in s], cond=float(np.linalg.cond(B)))
        for gname, gg in gset.items():
            gv = None if gg is None else np.array(gg)
            rec[f"min_lit_{gname}"] = dual_min(B, w_lit, gv)
            rec[f"min_row_{gname}"] = dual_min(B, w_row, gv)
        rec["Binv_inf"] = float(rows1(np.linalg.inv(B)).max())
        boxes[name] = rec
    I = np.eye(d)
    add(f"cube_{h:g}", I, np.full(d, h))
    plist = [(f"cube_{h:g}", I, np.full(d, h))]
    if M > 1:
        JHH, JHo = J[2:, 2:], J[2:, :2]
        Tm = np.block([[np.eye(2), np.zeros((2, d - 2))], [-np.linalg.solve(JHH, JHo), np.eye(d - 2)]])
        out["tilt_C"] = (-np.linalg.solve(JHH, JHo)).tolist()
        sA = np.array([1e-10, 1e-10] + [4e-16] * (d - 2))
        tname = "theoremA" if M == 3 else "tilted_1e-10"      # M = 3: Theorem A(3)'s own box; else its widths on the same chart
        add(tname, Tm, sA)
        U, S_, Vt = np.linalg.svd(J)
        sv_s = h * S_.min() / S_
        add(f"svd_{h:g}", Vt.T, sv_s)
        out["svd_P"] = Vt.T.tolist()
        plist += [(tname, Tm, sA), (f"svd_{h:g}", Vt.T, sv_s)]
    out["boxes"] = boxes
    if with_boxes and M > 1:
        for name, P, s in plist:
            wr, wi, kc = nonlin(p0, J, P, s, w_row, procs)
            boxes[name]["nonlin_ratio"], boxes[name]["nonlin_abs"], boxes[name]["kc"] = wr, wi, kc
            boxes[name]["nonlin_over_min"] = wi / boxes[name]["min_row_zero"]
    out["sec"] = round(time.time() - t0, 1)
    return out


def margin(rec, box, key="lit", g="zero", Rtag="r"):
    """ln(||V|| ||V^-1|| ||l~|| / ((1 - R) min_dX |J_D|)) for the literal norm; the rowwise one has ||l~|| inside the norm"""
    R = rec["r"] if Rtag == "r" else max(0.0, 1 - 1 / rec["inv_norm"])
    if R >= 1:
        return math.inf
    m = rec["boxes"][box][f"min_{key}_{g}"]
    L = rec["ell_norm"] if key == "lit" else 1.0
    return math.log(rec["Vn"] * rec["Vinv"] * L / ((1 - R) * m))


def report(rec):
    M_ = rec["M"]
    print(f"M = {M_}, u* = {rec['ustar']}: {rec['sec']} s")
    print(f"  J sv = {', '.join(f'{x:.4g}' for x in rec['sv'])}; chi max |.| = {rec['chi_max']:.3g}")
    print(f"  ||l~_nu||_1 = {', '.join(f'{x:.4g}' for x in rec['ell_norm_rows'])}, ||l~|| = {rec['ell_norm']:.4g}; l~0 part "
          f"{', '.join(f'{x:.4g}' for x in rec['ell0_norm_rows'])}; |l~ - l~0 (I + R~)|_1 = "
          f"{', '.join(f'{x:.2g}' for x in rec['rest_rows'])}")
    print(f"  r = {rec['r']:.4f}, ||(I + R)^-1|| = {rec['inv_norm']:.4f}, ||V|| = {rec['Vn']:.4f}, ||V^-1|| = {rec['Vinv']:.4f}; "
          f"chi forward vs adjoint {rec['chi_fwd_diff']:.1e}, psi forward vs chi psi {rec['psi_fwd_diff']:.1e}")
    for name, b in rec["boxes"].items():
        gs = [k[len("min_lit_"):] for k in b if k.startswith("min_lit_")]
        print(f"  box {name}: half-widths {', '.join(f'{x:.3g}' for x in b['s'])}, cond(B) {b['cond']:.3g}, "
              f"||B^-1||_inf {b['Binv_inf']:.4g}")
        for g in gs:
            print(f"     g(p^) = {g}: min |J_D| lit {b['min_lit_' + g]:.4e}, row {b['min_row_' + g]:.4e}; margin lit "
                  f"{margin(rec, name, 'lit', g):.3f} row {margin(rec, name, 'row', g):.3f} (reading r), "
                  f"{margin(rec, name, 'lit', g, 'inv'):.3f} / {margin(rec, name, 'row', g, 'inv'):.3f} (reading inv)")
        if "nonlin_ratio" in b:
            print(f"     linear model at the corners: max |e|/|J dp| = {b['nonlin_ratio']:.3g}, max |e| = "
                  f"{b['nonlin_abs']:.3g} = {b['nonlin_over_min']:.3g} of min_dX; Krawczyk matrix I - B0^-1 Bc at the corners: "
                  f"max row sum {b['kc']:.3g}")


if __name__ == "__main__" and not POS:
    us_ = [float(x) for x in OPTS.get("ustar", "0.0081").split(",")]
    rec = analyze(us_[0], float(OPTS.get("h", "1e-9")), "boxes" in OPTS, int(OPTS.get("procs", "4")), us_[1:])
    report(rec)
    if "out" in OPTS:
        json.dump(rec, open(OPTS["out"], "w"), indent=1)


def scan(hs, procs=4):
    """the trusted box: two families of boxes with the outer half-width h and growing h, at u* = 0.0081 (one base run)
    tilted: T diag(h, h, w, w), w = 4e-16 (Theorem A(3)'s inner width) or 0.4 h^2 if larger; svd: half-widths h sigma_min / sigma_i"""
    rec = analyze(float(OPTS.get("ustar", "0.0081")), 1e-9, False, procs)
    J = np.array(rec["J"])
    p0 = rec["p_hat"]
    d = len(p0)
    n_nu = np.array(rec["ell_norm_rows"])
    JHH, JHo = J[2:, 2:], J[2:, :2]
    Tm = np.block([[np.eye(2), np.zeros((2, d - 2))], [-np.linalg.solve(JHH, JHo), np.eye(d - 2)]])
    U, S_, Vt = np.linalg.svd(J)
    rows = []
    print("  family  h        half-widths                       min_dX |J_D| (lit)  e/min    Krawczyk max row sum  margin (r, lit)")
    for fam in ("tilted", "svd"):
        for h in hs:
            if fam == "tilted":
                P, s = Tm, np.array([h, h] + [max(4e-16, 0.4 * h * h)] * (d - 2))
            else:
                P, s = Vt.T, h * S_.min() / S_
            B = J @ P @ np.diag(s)
            mn = dual_min(B, np.ones(d // 2))
            mr = dual_min(B, n_nu)
            wr, wi, kc = nonlin(p0, J, P, s, n_nu, procs)
            mg = math.log(rec["Vn"] * rec["Vinv"] * rec["ell_norm"] / ((1 - rec["r"]) * mn))
            rows.append(dict(family=fam, h=h, s=[float(x) for x in s], min_lit=mn, min_row=mr, e_over_min=wi / mr, kc=kc,
                             margin_r_lit=mg))
            print(f"  {fam:7s} {h:7.1e}  {', '.join(f'{x:.2g}' for x in s):32s} {mn:.4e}  {wi / mr:8.3g}  {kc:9.3g}  {mg:8.3f}",
                  flush=True)
    return rec, rows


if __name__ == "__main__" and POS and POS[0] == "scan":
    rec, rows = scan([float(x) for x in OPTS.get("hs", "1e-10,3e-10,1e-9,3e-9,1e-8,3e-8,1e-7").split(",")],
                     int(OPTS.get("procs", "4")))
    if "out" in OPTS:
        json.dump(dict(base=rec, rows=rows), open(OPTS["out"], "w"), indent=1)


# ----------------------------------------------------------------------------------------------------------------------
# checks
# ----------------------------------------------------------------------------------------------------------------------
def check():
    ok = True
    rng = np.random.default_rng(7)
    p0 = [float(x) for x in BN.CENTRES[M]]
    sysm = System(M, p0)
    # (1) the Jacobian of the right-hand side against a central difference of inner_np's rhs, at complex points
    worst = 0.0
    for _ in range(4):
        xi = complex(rng.uniform(0.1, 0.3), rng.uniform(-0.1, 0.1))
        y = rng.normal(size=sysm.n) + 1j * rng.normal(size=sysm.n)
        Jr, v = sysm.jac(xi, y, with_w=True)
        for j in range(sysm.n):
            e = np.zeros(sysm.n, complex)
            e[j] = 1e-6
            fd = (sysm.rhs(xi, y + e) - sysm.rhs(xi, y - e)) / 2e-6
            worst = max(worst, float(np.abs(fd - Jr[:, j]).max() / (1 + np.abs(Jr[:, j]).max())))
        wp, wm = p0[1] * (1 + 1e-6), p0[1] * (1 - 1e-6)
        fd = (System(M, [p0[0], wp] + p0[2:]).rhs(xi, y) - System(M, [p0[0], wm] + p0[2:]).rhs(xi, y)) / (wp - wm)
        worst = max(worst, float(np.abs(fd - v).max() / (1 + np.abs(v).max())))
    print(f"(1) Jacobian of the right-hand side (and d/d(w/w_inf)) against a central difference of inner_np.Inner.rhs: "
          f"worst relative {worst:.1e} (< 1e-7): {worst < 1e-7}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok &= worst < 1e-7
    # (2) J of the variational equation against a central difference of g along the whole path
    r = path_run(p0)
    _, g0, J = g_of(r["sysm"], r["y1"], r["W1"])
    sv = np.linalg.svd(J, compute_uv=False)
    worst = 0.0
    for kk in range(len(p0)):
        d = float(OPTS.get("fd", "1e-6" if M == 1 else "1e-10")) * max(1.0, abs(p0[kk]))
        pp, pm = list(p0), list(p0)
        pp[kk] += d
        pm[kk] -= d
        rp, rm = path_run(pp, cols=False), path_run(pm, cols=False)
        gp, gm = g_of(rp["sysm"], rp["y1"])[1], g_of(rm["sysm"], rm["y1"])[1]
        fd = (gp - gm) / (2 * d)
        err = float(np.abs(fd - J[:, kk]).max() / np.abs(J[:, kk]).max())
        worst = max(worst, err)
        print(f"    column {kk}: |J col| max {np.abs(J[:, kk]).max():.4g}, difference quotient (step {d:.0e}) relative error {err:.1e}")
    print(f"(2) J against a central difference of g in p along the path: worst column {worst:.1e} (< 1e-4): "
          f"{worst < 1e-4}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok &= worst < 1e-4
    # (3) y+ on the real axis against the formal series at z = 0.006 (xi = 0.0775)
    Y, _ = real_axis(r, xil=0.0775)
    xs = 0.0775
    ys, _, _ = sysm.inner.series_at(xs + 0j, 160)
    d3 = float(np.abs(Y(xs) - ys).max() / np.abs(ys).max())
    print(f"(3) y+ on the real axis at xi = {xs}, continued back from 0.2, against the formal series: relative {d3:.1e} "
          f"(< 1e-8): {d3 < 1e-8}")
    ok &= d3 < 1e-8
    # (4) the rest of the run: chi and l~
    rec = analyze(float(OPTS.get("ustar", "0.0081")), 1e-9, False, 1, (0.0125,))
    c4 = max(rec["chi_fwd_diff"], rec["psi_fwd_diff"])
    print(f"(4) chi by the adjoint equation against the forward transfer matrix, and chi psi_i against the forward flow of psi_i: "
          f"relative {rec['chi_fwd_diff']:.1e}, {rec['psi_fwd_diff']:.1e} (< 1e-8): {c4 < 1e-8}"
          + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok &= c4 < 1e-8
    lv = [v["ell_norm"] for v in rec["by_ustar"].values()]
    d8 = abs(lv[1] / lv[0] - 1)
    print(f"(8) ||l~|| does not depend on u* (the fast-type solutions are fixed by z_s, only their split into l~0 (I + R~) moves): "
          f"{lv[0]:.5e} at 0.0081, {lv[1]:.5e} at 0.0125, relative {d8:.1e} (< 1e-3): {d8 < 1e-3}"
          + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok &= d8 < 1e-3
    rest = max(a / b for a, b in zip(rec["rest_rows"], rec["ell0_norm_rows"]))
    print(f"(5) l~ = l~0 (I + R~) + rest, the rest against l~0: relative {rest:.3g} (< 0.1; the certified bound of the rest is "
          f"0.074 of l~0): {rest < 0.1}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok &= rest < 0.1
    # (6) the closed form of the minimum on the boundary: attained at its explicit point, and not undercut by boundary points
    # sampled around that point (the function is convex on each face, so a local minimum is the minimum)
    B = np.array(rec["J"]) @ np.diag(np.full(len(p0), 1e-9))
    w = np.array(rec["ell_norm_rows"])
    wq = np.ones_like(w) if MUT == "dual" else w
    cf = dual_min(B, wq)
    Bi = np.linalg.inv(B)
    pairs = len(p0) // 2
    sc = [sum(wq[a] * math.hypot(Bi[r_, 2 * a], Bi[r_, 2 * a + 1]) for a in range(pairs)) for r_ in range(len(p0))]
    r_star = int(np.argmax(sc))
    ystar = np.zeros(len(p0))
    for a in range(pairs):
        v = Bi[r_star, 2 * a:2 * a + 2]
        ystar[2 * a:2 * a + 2] = w[a] * v / math.hypot(*v)
    xstar = Bi @ ystar
    xstar = xstar / np.abs(xstar).max()
    Nf = lambda x: np.max(np.hypot((x @ B.T)[..., 0::2], (x @ B.T)[..., 1::2]) / w, axis=-1)
    att = float(Nf(xstar))
    face = int(np.argmax(np.abs(xstar)))
    xs_ = xstar + rng.normal(size=(200000, len(p0))) * 1e-3 * rng.choice([1e-3, 1e-2, 1e-1, 1.0], size=(200000, 1))
    xs_ = np.clip(xs_, -1, 1)
    xs_[:, face] = np.sign(xstar[face])
    lo = float(Nf(xs_).min())
    d6 = att / cf
    ok6 = abs(d6 - 1) < 1e-6 and lo >= att * (1 - 1e-9)
    print(f"(6) closed-form min over the boundary of the cube {cf:.4e}; the value of N(B x) at its explicit point {att:.4e} "
          f"(ratio {d6:.6f}); the smallest of 200000 boundary points around it {lo:.4e} (not below {att:.4e}): "
          f"{ok6}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok &= ok6
    if M == 1:
        pt = json.load(open(os.path.join(HERE, "lemma6_path_point.json")))
        import b7_ift as B7
        JDc, JXc, hc = B7.theoremA_data()
        Jcert = np.array([[float(JXc[i][j].mid()) for j in range(2)] for i in range(2)])
        from flint import arb as _arb
        adj = json.load(open(os.path.join(HERE, "b7_adjoint.json")))
        cm = [complex(float(_arb(q[0]).mid()), float(_arb(q[1]).mid())) for q in adj["chi"]]
        mine = [complex(*x) for x in rec["chi"][0]]
        dchi = max(abs(a - b) for a, b in zip(cm, mine)) / max(abs(x) for x in cm)
        print(f"(9) chi against b7_adjoint.json's midpoints: relative {dchi:.1e} (< 1e-6; the certified relative radius is "
              f"{adj['chi_rad_rel']:.2e}), max |chi| mine {max(abs(x) for x in mine):.7e}, certified {max(abs(x) for x in cm):.7e}: {dchi < 1e-6}")
        ok &= dchi < 1e-6
        d7 = float(np.abs(np.array(rec["J"]) - Jcert).max() / np.abs(Jcert).max())
        print(f"(7) J against Theorem A(1)'s box-run midpoints (lemma6_path_box_1e-9.json): relative {d7:.1e} (< 1e-6): {d7 < 1e-6}")
        ok &= d7 < 1e-6
    else:
        Jm = np.array(rec["J"])
        Joo, JoH, JHo, JHH = Jm[:2, :2], Jm[:2, 2:], Jm[2:, :2], Jm[2:, 2:]
        S = Joo - JoH @ np.linalg.solve(JHH, JHo)
        ss = np.linalg.svd(S, compute_uv=False)
        tl = -np.linalg.solve(JHH, JHo)
        tref = np.array([[0.142, -0.245], [0.004, -0.021]])
        sh = np.linalg.svd(JHH, compute_uv=False)
        d7 = max(abs(ss[0] / 0.443 - 1), abs(ss[1] / 0.238 - 1), abs(sh[0] / 1.05e7 - 1), abs(sh[1] / 1.04e7 - 1))
        d7t = float(np.abs(tl - tref).max())
        print(f"(7) Theorem A(3)'s structure (A_M.md 6.2): Schur complement's singular values {ss[0]:.4f}, {ss[1]:.4f} (0.443, 0.238), "
              f"inner block {sh[0]:.3g}, {sh[1]:.3g} (1.05e7, 1.04e7), tilt within {d7t:.1e} of [[0.142, -0.245], [0.004, -0.021]]: "
              f"{d7 < 0.01 and d7t < 1.5e-3}")
        ok &= d7 < 0.01 and d7t < 1.5e-3
    return ok


if __name__ == "__main__" and POS and POS[0] == "check":
    good = check()
    print(f"checks: {'PASS' if good else 'FAIL'}")
    if MUT:
        print(f"MUTATION {MUT}: a check must FAIL: {'caught' if not good else 'NOT caught'}")
    sys.exit(0 if good else 1)


def trust(scales, ncorners, procs=2):
    """the corner change of the Krawczyk matrix of the singular-direction box as the box is scaled down: nonlinearity falls with
    the scale, noise in a double-precision J does not (M = 5). Corners: all-ones and ncorners - 1 random sign vectors"""
    p0 = [float(x) for x in BN.CENTRES[M]]
    r = path_run(p0)
    J = g_of(r["sysm"], r["y1"], r["W1"])[2]
    d = len(p0)
    U, S_, Vt = np.linalg.svd(J)
    rng = np.random.default_rng(3)
    signs = [np.ones(d)] + [rng.choice([-1.0, 1.0], size=d) for _ in range(ncorners - 1)]
    out = []
    for lam in scales:
        h = 1e-9 * lam
        s = h * S_.min() / S_
        P = Vt.T
        B0i = np.linalg.inv(J @ P @ np.diag(s))
        Js = jacobians([list(np.array(p0) + P @ (s * c)) for c in signs], procs)
        kc = max(float(rows1(np.eye(d) - B0i @ (Jc @ P @ np.diag(s))).max()) for Jc in Js)
        out.append((h, kc))
        print(f"  weakest half-width {h:.1e}: Krawczyk matrix, max row sum over {ncorners} corners {kc:.3g}", flush=True)
    return out


if __name__ == "__main__" and POS and POS[0] == "trust":
    res = trust([float(x) for x in OPTS.get("scales", "1,1e-2,1e-4,1e-6").split(",")], int(OPTS.get("corners", "6")),
                int(OPTS.get("procs", "2")))
    if "out" in OPTS:
        json.dump(res, open(OPTS["out"], "w"))
