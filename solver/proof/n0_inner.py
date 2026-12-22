#!/usr/bin/env python3
"""Inner numerics for the lever estimates of notes/P7_scope.md 4.4 (#366) and proof/B3_scope.md 10 (#364): double
precision, NOT rigorous.

At Theorem A(M)'s centre p^ (M = 1 by default; --M=3 or 5 uses b5_numeric.CENTRES' point, as b5_numeric.py --M= does), for matching points u* on the Stokes line (z = x^2/n real), it computes:

  Y_in     the lateral inner solution Y+ = (P, Phi, C) at u*, integrated from the formal series at |z| = z0 along the ray
           arg z = pi/2 + kappa (kappa = 0.3) out to |z| = u*, then along the arc |z| = u* down to arg z = 0: the path of
           b5_path.py, on which every fast mode decays (b5_system.Model.f_0).
  Z1       the O(1/n) inner correction, W = Y_out - Y_in = Z1/n + O(1/n^2), on the same path. Its equation is the
           derivative in h of the exact model at eps = h along Y_in + h Z1 (b5_system.Model.f_eps, the b-mode slaved as
           in b5_path.py), taken as a central difference: Z1' = [F(Y + h Z1; h) - F(Y - h Z1; -h)]/(2h). Start data at
           z0: P1 = phi_1 z0/2, Phi1 = phi_1 z0, C1 = -[F^2] (b5_data.py). x_Phi(u*) := max_mu |Z1_Phi,mu(u*)|/u*, the
           size that B5(1)'s super-solution x_Phi bounds (|W_Phi| <= x_Phi |z|/n).
  r(u*)    the label distortion ||R~(u*)||_inf of the fast-type solutions of the linearized inner system along the
           Stokes line (as b5_label.numeric_label_variation, here with Y_in integrated backwards along the real axis
           from u*, where the fast modes decay, and the series below z = 0.006), from a~(z_s) = e_i at z_s.
  Z2       (option --z2) the forced part of the O(1/n^2) correction, from the second central difference of the exact
           model, with the b-mode slaved to second order (h(Theta) = eps [P Phi] + 2 eps^2 z v1', solved by iteration);
           start data zero (the second-order data of (H8) are not known). x2_Phi(u*) := max_mu |Z2_Phi,mu(u*)|/u*.

    python3 n0_inner.py [--M=1|3|5] [--ustar=0.0081,0.02,0.04,0.0528,0.09] [--z0=2e-3] [--z2] [--out=file.json] [--withV]
        --withV: the file also holds the transport generator's V, V^-1 and eigenvalues (always at M > 1; at M = 1 only with
        the flag, so that the default file stays the same)
    python3 n0_inner.py rscan [--M=3] [--ustar=0.001,0.002,0.004,0.006]   r(u*) below 0.006 from the series alone (seconds)
    python3 n0_inner.py label --in=file.json   the direct label of Z1 and Z2 at u* against the chain's bound of it
    python3 n0_inner.py check [--M=3]  (1) Y_in by the path vs the formal series at z = 0.0081 and 0.004 (< 1e-9);
                                        (2) Z1 at u* = 0.0081 vs n (Y_out - Y_in) of the exact model at n = 1e8 integrated
                                        along the same path (shares the model, not the linearization; < 1e-3);
                                        (3) r(0.0081) against b5_label_check.log's 0.0541 (within 15 %). At M > 1 there is
                                            no stored r: it compares z_s = 1e-4 with z_s = 3e-4 (within 5 %) and mu_+ of the
                                            transport generator with b5_numeric's (np.linalg.eigvals of the t = 0 matrix);
                                        (4) the real-axis Y_in at z = 0.006 vs the series (< 1e-8)
    python3 n0_inner.py check --mutate=sign   the eps-forcing of the Z1 equation with the wrong sign: check (2) must fail

At M > 1 the O(1/n) start data come from solver/inner_pert/first_order_jet.py (M-generic, as b5_data.py's cross-check):
P^(1) = (phi_1/2) z, Phi^(1) = phi_1 z, C^(1)(0) = -[F^2], with the actual profile (K_1 = 0). At M = 1 the stored phi_1 of
b5_data.log is used, so the default output is the same bit for bit as before --M existed.
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import la  # noqa: E402
import b5_numeric as BN  # noqa: E402
import b5_system as BS  # noqa: E402

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
ODD, EVEN = BS.ODD, BS.EVEN
M = BN.M                                                        # the harmonics of the model (b5_numeric reads --M=)
NO, NE = len(ODD), len(EVEN)
KAPPA = 0.3
ALPHA = math.pi / 2 + KAPPA
PHI1 = {1: 74.9299 + 15.7144j, -1: 74.9299 - 15.7144j}       # b5_data.log (M = 1)
A = float(BN.A_STAR)
F2 = {0: A * A / 2, 2: -A * A / 4, -2: -A * A / 4}            # [F^2], F = -i A/2 sin-profile (M = 1)
NY = 2 * NO + NE                                                # P, Phi (M + 1 each), C (M + 2): 7 at M = 1


def jet_start():
    """M > 1: the O(1/n) start data from first_order_jet.py (an O(1/n) jet recursion that shares no code with
    b5_system): phi_1 with P^(1) = (phi_1/2) z + ..., Phi^(1) = phi_1 z + ..., and [F^2] (the gauge c^(1)(0) = -[F^2]),
    for the profile of b5_numeric's centre; as b5_data.jet_cross_check does at M = 1"""
    for sub in ("inner_pert", "inner_stokes", "inner_borel", ""):
        sys.path.insert(0, os.path.join(HERE, "..", sub))
    from first_order_jet import JetModel, Dir, F2h, W0 as JW0
    import fixed_point_M as FPM
    Fh = {m: complex(float(v.real.mid()), float(v.imag.mid())) for m, v in FPM.fh_from(BN.CENTRES[M], M).items()}
    g1 = F2h(Fh, M)
    gauge = {k: -v for k, v in g1.items()}
    jm = JetModel(M, JW0 * float(BN.CENTRES[M][1]), Fh, [Dir("n", q1=True)], [0, 1], {1: ({}, gauge)})
    jm.series_at(1.0, 4, stop=False)
    phi1 = {m: 2 * complex(jm.ser["D"][1][1][m + jm.L]) for m in ODD}
    return phi1, {k: g1.get(k, 0) for k in EVEN}


if M > 1:
    PHI1, F2 = jet_start()


def cis(t):
    return complex(la.fcos(t), la.fcos(math.pi / 2 - t))


class Cramer:
    """2 x 2 solves for b5_system.Model (M = 1), by Cramer's rule"""

    @staticmethod
    def matrix(a):
        return a

    @staticmethod
    def lu_solve(a, b):
        det = a[0][0] * a[1][1] - a[0][1] * a[1][0]
        return [(a[1][1] * b[0] - a[0][1] * b[1]) / det, (a[0][0] * b[1] - a[1][0] * b[0]) / det]


class Gauss:
    """the same solves for M > 1: Gaussian elimination with partial pivoting, plain complex arithmetic"""

    @staticmethod
    def matrix(a):
        return a

    @staticmethod
    def lu_solve(a, b):
        n = len(b)
        m = [list(a[i]) + [b[i]] for i in range(n)]
        for c in range(n):
            piv = max(range(c, n), key=lambda r: abs(m[r][c]))
            m[c], m[piv] = m[piv], m[c]
            for r in range(c + 1, n):
                f = m[r][c] / m[c][c]
                for k in range(c, n + 1):
                    m[r][k] = m[r][k] - f * m[c][k]
        x = [0j] * n
        for r in range(n - 1, -1, -1):
            x[r] = (m[r][n] - sum(m[r][k] * x[k] for k in range(r + 1, n))) / m[r][r]
        return x


LIN = Cramer if NO == 2 else Gauss
W = BN.omega()
M0 = BS.Model(W, 0, mp_=LIN)
MODELS = {}


def model(eps):
    if eps not in MODELS:
        MODELS[eps] = BS.Model(W, eps, mp_=LIN)
    return MODELS[eps]


def split(v):
    """complex 7-vector -> dicts P, Phi, C"""
    return dict(zip(ODD, v[0:NO])), dict(zip(ODD, v[NO:2 * NO])), dict(zip(EVEN, v[2 * NO:NY]))


def join(P, Phi, C):
    return [P[m] for m in ODD] + [Phi[m] for m in ODD] + [C[k] for k in EVEN]


def f0(z, v):
    P, Phi, C = split(v)
    dP, dPhi, dC, _ = M0.f_0(z, P, Phi, C)
    return join(dP, dPhi, dC)


def g0rows(z, v):
    """(P', G0, C') of the inner system: Phi' without its Phi/(2z^2) term"""
    P, Phi, C = split(v)
    dP, _, dC, G0 = M0.f_0(z, P, Phi, C)
    return join(dP, G0, dC)


def theta1(z, v):
    """the first-order slaving coefficient v1 = z[QQ]/2 - E0 - [P Phi] of vt = Theta - [PP]/2 (at eps = 0)"""
    P, Phi, C = split(v)
    E0 = {k: x / 2 for k, x in BS.proj(P, P, EVEN).items()}
    Q = M0.Q_of(z, P, Phi, C, E0)
    QQ, PPh = BS.proj(Q, Q, EVEN), BS.proj(P, Phi, EVEN)
    return {k: z * QQ[k] / 2 - E0[k] - PPh[k] for k in EVEN}


def slaved(z, v, eps, order, v1p=None):
    """vt on the b-mode's slow manifold: order 1 as b5_path.py; order 2 solves h(E0 + vt) = eps [P Phi] + 2 eps^2 z v1'"""
    P, Phi, C = split(v)
    mdl = model(eps)
    E0 = {k: x / 2 for k, x in BS.proj(P, P, EVEN).items()}
    if order == 1:
        Q = mdl.Q_of(z, P, Phi, C, E0)
        QQ, PPh = BS.proj(Q, Q, EVEN), BS.proj(P, Phi, EVEN)
        return {k: eps * (-E0[k] + z * QQ[k] / 2 - PPh[k]) for k in EVEN}
    PPh = BS.proj(P, Phi, EVEN)
    rhs = {k: eps * PPh[k] + 2 * eps * eps * z * v1p[k] for k in EVEN}
    vt = {k: eps * x for k, x in theta1(z, v).items()}
    for _ in range(8):
        Th = {k: E0[k] + vt[k] for k in EVEN}
        Q = mdl.Q_of(z, P, Phi, C, Th)
        hh = mdl.h_of(z, P, Q, Th)
        vt = {k: vt[k] + (hh[k] - rhs[k]) / (1 + eps) for k in EVEN}
    return vt


def feps(z, v, eps, order=1, v1p=None):
    if eps == 0:
        return f0(z, v)
    P, Phi, C = split(v)
    vt = slaved(z, v, eps, order, v1p)
    dP, dPhi, dC, _ = model(eps).f_eps(z, P, Phi, C, vt)
    return join(dP, dPhi, dC)


def v1prime(z, v, d=1e-7):
    """d/dz of v1 along the eps = 0 flow, by a central difference"""
    fz = f0(z, v)
    zp, zm = z + d * z, z - d * z
    vp = [a + d * z * b for a, b in zip(v, fz)]
    vm = [a - d * z * b for a, b in zip(v, fz)]
    tp, tm = theta1(zp, vp), theta1(zm, vm)
    return {k: (tp[k] - tm[k]) / (2 * d * z) for k in EVEN}


# ----------------------------------------------------------------------------------------------------------------------
# the field of the joint state (Y_in, Z1[, Z2]) and the paths
# ----------------------------------------------------------------------------------------------------------------------
H1, H2 = 1e-5, 1e-4


def rates(z, Y, Z1, Z2=None):
    dY = f0(z, Y)
    sg = -1 if MUT == "sign" else 1
    fp = feps(z, [a + H1 * b for a, b in zip(Y, Z1)], sg * H1)
    fm = feps(z, [a - H1 * b for a, b in zip(Y, Z1)], -sg * H1)
    dZ1 = [(a - b) / (2 * H1) for a, b in zip(fp, fm)]
    if Z2 is None:
        return dY, dZ1, None
    v1p = v1prime(z, Y)
    yp = [a + H2 * b + H2 * H2 * c for a, b, c in zip(Y, Z1, Z2)]
    ym = [a - H2 * b + H2 * H2 * c for a, b, c in zip(Y, Z1, Z2)]
    gp, gm = feps(z, yp, H2, 2, v1p), feps(z, ym, -H2, 2, v1p)
    dZ2 = [(a - 2 * c + b) / (2 * H2 * H2) for a, b, c in zip(gp, gm, dY)]
    return dY, dZ1, dZ2


def pack(vs):
    flat = [c for v in vs for c in v]
    return np.array([c.real for c in flat] + [c.imag for c in flat])


def unpack(y, nv):
    n = NY * nv
    c = [complex(a, b) for a, b in zip(y[:n], y[n:])]
    return [c[NY * i:NY * (i + 1)] for i in range(nv)]


# Dormand-Prince 5(4) with step control, on real vectors (plain arithmetic only)
DP_C = (0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1, 1)
DP_A = ((), (1 / 5,), (3 / 40, 9 / 40), (44 / 45, -56 / 15, 32 / 9),
        (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
        (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
        (35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84))
DP_E = (71 / 57600, 0, -71 / 16695, 71 / 1920, -17253 / 339200, 22 / 525, -1 / 40)


def dopri(f, s0, s1, y0, rtol=1e-11, atol=1e-13, h0=None, keep=False):
    """integrate y' = f(s, y) from s0 to s1 (either direction); returns y(s1) and, with keep, the steps (s, y, f)"""
    s, y = s0, y0.copy()
    sgn = 1 if s1 > s0 else -1
    h = sgn * (h0 or math.fabs(s1 - s0) / 200)
    k1 = f(s, y)
    steps = [(s, y.copy(), k1.copy())] if keep else None
    nst = 0
    while sgn * (s1 - s) > 0:
        if sgn * (s + h - s1) > 0:
            h = s1 - s
        ks = [k1]
        for i in range(1, 7):
            yi = y.copy()
            for j, a in enumerate(DP_A[i]):
                if a:
                    yi = yi + (h * a) * ks[j]
            ks.append(f(s + DP_C[i] * h, yi))
        ynew = yi                          # stage 7's argument is the 5th-order solution (FSAL)
        err = np.zeros_like(y)
        for j, e in enumerate(DP_E):
            if e:
                err = err + (h * e) * ks[j]
        sc = atol + rtol * np.maximum(np.fabs(y), np.fabs(ynew))
        en = float(np.max(np.fabs(err) / sc))
        if en <= 1:
            s, y, k1 = s + h, ynew, ks[6]
            nst += 1
            if keep:
                steps.append((s, y.copy(), k1.copy()))
        fac = 0.9 * la.fpow(max(en, 1e-10), -0.2)
        h = h * min(5.0, max(0.2, fac))
        if nst > 200000:
            raise RuntimeError("too many steps")
    return y, steps, nst


def hermite(steps, s):
    """cubic Hermite interpolation of a kept trajectory at s"""
    lo, hi = 0, len(steps) - 1
    inc = steps[-1][0] > steps[0][0]
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (steps[mid][0] <= s) == inc:
            lo = mid
        else:
            hi = mid
    (sa, ya, fa), (sb, yb, fb) = steps[lo], steps[hi]
    h = sb - sa
    t = (s - sa) / h
    h00, h10, h01, h11 = 2 * t ** 3 - 3 * t ** 2 + 1, t ** 3 - 2 * t ** 2 + t, -2 * t ** 3 + 3 * t ** 2, t ** 3 - t ** 2
    return h00 * ya + (h10 * h) * fa + h01 * yb + (h11 * h) * fb


def series_state(z):
    Y, q = BN.state_in(INNER, complex(z), W)
    return join(q["P"], q["Phi"], q["C"])


INNER = BN.Inner()


def lateral(ustar, z0, with_z2=False, eps_exact=None):
    """(Y_in, Z1[, Z2]) at u* on the Stokes line, by the ray arg z = ALPHA from |z| = z0 to u*, then the arc |z| = u*;
    with eps_exact the exact model at that eps instead (state Y_out, slaved b-mode), for the cross-check"""
    z0c = z0 * cis(ALPHA)
    Y0 = series_state(z0c)
    Z10 = [PHI1[m] * z0c / 2 for m in ODD] + [PHI1[m] * z0c for m in ODD] + [-F2.get(k, 0) for k in EVEN]
    nv = 3 if with_z2 else 2
    if eps_exact is not None:
        vs = [[a + eps_exact * b for a, b in zip(Y0, Z10)]]
        nv = 1
    else:
        vs = [Y0, Z10] + ([[0j] * NY] if with_z2 else [])
    e = cis(-ALPHA)
    Ua = 1 / z0
    sup = {"x1": 0.0, "x2": 0.0}

    def field(zf, dzf):
        def f(s, y):
            z, dz = zf(s), dzf(s)
            parts = unpack(y, nv)
            if eps_exact is not None:
                out = [[dz * x for x in feps(z, parts[0], eps_exact)]]
            else:
                r = rates(z, *parts)
                out = [[dz * x for x in r[i]] for i in range(nv)]
            return pack(out)
        return f

    y = pack(vs)
    legs = [(lambda s: 1 / ((Ua - s) * e), lambda s: e / ((Ua - s) * e) ** 2, 0.0, Ua - 1 / ustar),
            (lambda s: ustar * cis(ALPHA - s), lambda s: -1j * ustar * cis(ALPHA - s), 0.0, ALPHA)]
    nst = 0
    for zf, dzf, a, b in legs:
        y, steps, n_ = dopri(field(zf, dzf), a, b, y, keep=True)
        nst += n_
        if eps_exact is None:
            for s, yy, _ in steps:
                parts = unpack(yy, nv)
                z = zf(s)
                sup["x1"] = max(sup["x1"], max(abs(parts[1][i]) for i in range(NO, 2 * NO)) / abs(z))
                if with_z2:
                    sup["x2"] = max(sup["x2"], max(abs(parts[2][i]) for i in range(NO, 2 * NO)) / abs(z))
    return unpack(y, nv), sup, nst


# ----------------------------------------------------------------------------------------------------------------------
# label distortion of the fast-type solutions along the Stokes line
# ----------------------------------------------------------------------------------------------------------------------
ZS_SERIES = 0.006


def transport():
    """G = [F^2 .] - (3/2 + s) at z = 0, its eigenvalues and unit eigenvectors (M = 1: closed form, mpmath; M > 1:
    mpmath's eig, the eigenvalues in the order of decreasing real part)"""
    G = [[F2.get(a - b, 0) - ((1.5 + 1j * a * W) if a == b else 0) for b in ODD] for a in ODD]
    if NO > 2:
        ev, er = mp.eig(mp.matrix(G))
        order = sorted(range(NO), key=lambda j: -float(mp.re(ev[j])))
        lam = [complex(ev[j]) for j in order]
        Vm = [[complex(er[r, j]) for j in order] for r in range(NO)]
        for j in range(NO):
            nrm = math.sqrt(sum(abs(Vm[r][j]) ** 2 for r in range(NO)))
            for r in range(NO):
                Vm[r][j] = Vm[r][j] / nrm
        Vi = mp.inverse(mp.matrix(Vm))
        Vi = [[complex(Vi[r, c]) for c in range(NO)] for r in range(NO)]
        return G, lam, Vm, Vi
    tr, det = G[0][0] + G[1][1], G[0][0] * G[1][1] - G[0][1] * G[1][0]
    disc = complex(mp.sqrt(mp.mpc(tr * tr - 4 * det)))
    lam = [(tr + disc) / 2, (tr - disc) / 2]
    V = []
    for lm in lam:
        v = [G[0][1], lm - G[0][0]] if abs(G[0][1]) > 1e-14 else [lm - G[1][1], G[1][0]]
        nrm = math.sqrt(abs(v[0]) ** 2 + abs(v[1]) ** 2)
        V.append([v[0] / nrm, v[1] / nrm])
    Vm = [[V[0][0], V[1][0]], [V[0][1], V[1][1]]]           # columns are eigenvectors
    d = Vm[0][0] * Vm[1][1] - Vm[0][1] * Vm[1][0]
    Vi = [[Vm[1][1] / d, -Vm[0][1] / d], [-Vm[1][0] / d, Vm[0][0] / d]]
    return G, lam, Vm, Vi


def zpow(z, lm):
    return complex(mp.exp(lm * mp.log(z)))


def inner_real(ustar, Yu):
    """Y_in on the real axis: the series for z <= ZS_SERIES, a backward integration in U = 1/z from u* above it"""
    if ustar <= ZS_SERIES:
        return lambda z: series_state(z)

    def f(U, y):
        z = 1 / U
        v = unpack(y, 1)[0]
        return pack([[-z * z * x for x in f0(z, v)]])
    _, steps, _ = dopri(f, 1 / ustar, 1 / ZS_SERIES, pack([Yu]), rtol=1e-12, atol=1e-14, keep=True)

    def at(z):
        if z <= ZS_SERIES:
            return series_state(z)
        return unpack(hermite(steps, 1 / z), 1)[0]
    at.steps = steps
    return at


def label_distortion(ustar, Yu, zs=1e-4):
    """||R~(u*)||_inf: the columns a~(u*) - e_i of the fast-type solutions with a~(zs) = e_i, integrated in U = 1/z
    (rescaled u = e^{1/(2z)} psi: u_Phi' = DG0 u, slow rows u' = D(P', C') u - u/(2z^2))"""
    G, lam, V, Vi = transport()
    Yat = inner_real(ustar, Yu)

    def drhs(z, v, du):
        # u = e^{1/(2z)} psi: u' = D(f0) u - u/(2z^2). In the Phi rows D(f0) has Phi/(2z^2), which cancels, so those
        # rows take D(G0) (f_0's fourth output); the slow rows keep -u/(2z^2). Direction scaled to a step of 1e-7.
        t = 1e-7 / max(abs(x) for x in du)
        rp, rm = g0rows(z, [a + t * b for a, b in zip(v, du)]), g0rows(z, [a - t * b for a, b in zip(v, du)])
        d = [(a - b) / (2 * t) for a, b in zip(rp, rm)]
        return [d[i] - (0 if NO <= i < 2 * NO else du[i] / (2 * z * z)) for i in range(NY)]

    cols = []
    for i in range(NO):
        uF = [V[r][i] * zpow(zs, lam[i]) for r in range(NO)]
        u0 = [zs * x for x in uF] + uF + [0j] * NE
        U0 = 1 / zs

        def f(s, y):
            z = 1 / (U0 - s)
            du = unpack(y, 1)[0]
            r = drhs(z, Yat(z), du)
            return pack([[z * z * x for x in r]])
        y, _, _ = dopri(f, 0.0, U0 - 1 / ustar, pack([u0]), rtol=1e-10, atol=1e-14)
        cols.append(unpack(y, 1)[0])
    Rt = [[0j] * NO for _ in range(NO)]
    for i in range(NO):
        uPhi = cols[i][NO:2 * NO]
        if NO == 2:
            w = [Vi[0][0] * uPhi[0] + Vi[0][1] * uPhi[1], Vi[1][0] * uPhi[0] + Vi[1][1] * uPhi[1]]
        else:
            w = [sum(Vi[r][c] * uPhi[c] for c in range(NO)) for r in range(NO)]
        a = [w[r] / zpow(ustar, lam[r]) for r in range(NO)]
        for r in range(NO):
            Rt[r][i] = a[r] - (1 if r == i else 0)
    return max(sum(abs(Rt[r][c]) for c in range(NO)) for r in range(NO)), Rt, Yat


# ----------------------------------------------------------------------------------------------------------------------
def run(ustars, z0, with_z2):
    out = []
    for u in ustars:
        t0 = time.time()
        parts, sup, nst = lateral(u, z0, with_z2)
        Y, Z1 = parts[0], parts[1]
        r, Rt, _ = label_distortion(u, Y)
        rec = dict(ustar=u, z0=z0, Y=[[c.real, c.imag] for c in Y], Z1=[[c.real, c.imag] for c in Z1],
                   x1=max(abs(c) for c in Z1[NO:2 * NO]) / u, x1_mu=[abs(c) / u for c in Z1[NO:2 * NO]],
                   x1_sup_path=sup["x1"],
                   r=r, Rt=[[[c.real, c.imag] for c in row] for row in Rt], steps=nst)
        if with_z2:
            Z2 = parts[2]
            rec.update(Z2=[[c.real, c.imag] for c in Z2], x2=max(abs(c) for c in Z2[NO:2 * NO]) / u,
                       x2_mu=[abs(c) / u for c in Z2[NO:2 * NO]], x2_sup_path=sup["x2"])
        rec["sec"] = round(time.time() - t0, 1)
        out.append(rec)
        line = (f"u* = {u:<7}: x_Phi = max|Z1_Phi|/u* = {rec['x1']:10.4g} (mu {', '.join(f'{m:+d}' for m in ODD)}: "
                f"{', '.join(f'{x:.4g}' for x in rec['x1_mu'])}; sup on the path {sup['x1']:.4g}), "
                f"label distortion r = {r:.4f}")
        if with_z2:
            line += f", x2 = max|Z2_Phi|/u* = {rec['x2']:.4g} (sup on the path {sup['x2']:.4g})"
        print(line + f"  [{nst} steps, {rec['sec']} s]", flush=True)
    return out


def check():
    ok = True
    # (1) the path value of Y_in against the series where the series is accurate
    for u in (0.004, 0.0081):
        parts, _, _ = lateral(u, 2e-3)
        ys = series_state(u)
        d = max(abs(a - b) for a, b in zip(parts[0], ys)) / max(abs(b) for b in ys)
        print(f"(1) Y_in at z = {u}: path vs series, relative {d:.2e} (< 1e-9): {d < 1e-9}")
        ok &= d < 1e-9
    # (2) Z1 against the exact model at n = 1e8, same path and start
    u, n = 0.0081, 1e8
    parts, _, _ = lateral(u, 2e-3)
    Y, Z1 = parts[0], parts[1]
    Yo = lateral(u, 2e-3, eps_exact=1 / n)[0][0]
    nW = [n * (a - b) for a, b in zip(Yo, Y)]
    d = max(abs(a - b) for a, b in zip(nW, Z1)) / max(abs(b) for b in Z1)
    print(f"(2) Z1 at u* = {u}: linear equation vs n (Y_out - Y_in) of the exact model at n = {n:.0e}: relative {d:.2e} "
          f"(< 1e-3): {d < 1e-3}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    print(f"    x_Phi = {max(abs(c) for c in Z1[NO:2 * NO]) / u:.4g} (linear), "
          f"{max(abs(c) for c in nW[NO:2 * NO]) / u:.4g} (exact)")
    ok &= d < 1e-3
    # (3) the label distortion against b5_label_check.log (from z0 = 1e-4 there)
    r, _, Yat = label_distortion(u, Y, zs=1e-4)
    if M == 1:
        d3 = math.fabs(r - 0.0541) / 0.0541
        print(f"(3) label distortion at u* = {u} from z_s = 1e-4: r = {r:.4f}, b5_label_check.log 0.0541: relative "
              f"{d3:.3f} (< 0.15): {d3 < 0.15}")
        ok &= d3 < 0.15
    else:
        # no stored r at M > 1: the start z_s moved (a start error would show), and mu_+ of the transport generator
        # against b5_numeric.t0_closed's (np.linalg.eigvals of the t = 0 matrix, shares no code with transport())
        r2 = label_distortion(u, Y, zs=3e-4)[0]
        d3 = math.fabs(r - r2) / r
        print(f"(3) label distortion at u* = {u}: r = {r:.4f} from z_s = 1e-4, {r2:.4f} from z_s = 3e-4: relative "
              f"{d3:.3f} (< 0.05): {d3 < 0.05}")
        ok &= d3 < 0.05
        mu = max(x.real for x in transport()[1])
        mu_b = BN.t0_closed(W)[1]
        d3b = math.fabs(mu - mu_b)
        print(f"(3b) mu_+ of the transport generator {mu:.6f} against b5_numeric.t0_closed {mu_b:.6f}: "
              f"{d3b:.1e} (< 1e-9): {d3b < 1e-9}")
        ok &= d3b < 1e-9
    # (4) the backward real-axis Y_in against the series at z = ZS_SERIES and 0.004
    parts, _, _ = lateral(0.02, 2e-3)
    Yat = inner_real(0.02, parts[0])
    for z in (ZS_SERIES * 1.0001, 0.008):
        a, b = unpack(hermite(Yat.steps, 1 / z), 1)[0], series_state(z)
        d4 = max(abs(x - y) for x, y in zip(a, b)) / max(abs(y) for y in b)
        print(f"(4) Y_in on the real axis at z = {z:.5f}: backward integration from 0.02 vs series, relative {d4:.2e} "
              f"(< 1e-8): {d4 < 1e-8}")
        ok &= d4 < 1e-8
    return ok


def label_ratio(rec, key):
    """the direct label e^{1/(2u*)} diag(u*^-lam) V^-1 Z_Phi against the chain's bound of it,
    e^{1/(2u*)} u*^-mu+ ||V^-1|| |Z_Phi|_1 (the same V): their ratio, <= 1"""
    _, lam, _, Vi = transport()
    u = rec["ustar"]
    Zp = [complex(*rec[key][NO + j]) for j in range(NO)]
    a = [sum(Vi[i][j] * Zp[j] for j in range(NO)) for i in range(NO)]
    direct = max(abs(a[i] / zpow(u, lam[i])) for i in range(NO))
    mu = max(x.real for x in lam)
    vin = max(sum(abs(x) for x in Vi[i]) for i in range(NO))
    return direct / (la.fpow(u, -mu) * vin * sum(abs(x) for x in Zp)), mu


if __name__ == "__main__":
    if POS and POS[0] == "label":
        for rec in json.load(open(OPTS["in"]))["rows"]:
            r1, mu = label_ratio(rec, "Z1")
            r2 = label_ratio(rec, "Z2")[0] if "Z2" in rec else float("nan")
            print(f"u* = {rec['ustar']:<7}: direct label / chain bound: Z1 {r1:.4f} (ln {la.flog(r1):.2f}), "
                  f"Z2 {r2:.4f} (ln {la.flog(r2):.2f}); mu+ = {mu:.6f}")
        sys.exit(0)
    if POS and POS[0] == "rscan":
        for u in [float(x) for x in OPTS.get("ustar", "0.001,0.002,0.004,0.006").split(",")]:
            assert u <= ZS_SERIES, "rscan uses the formal series for Y_in: u* <= 0.006"
            r = label_distortion(u, series_state(u), zs=1e-4 if u > 5e-4 else 1e-5)[0]
            print(f"M = {M}: u* = {u}: r = {r:.5f}, r/u* = {r / u:.2f}", flush=True)
        sys.exit(0)
    if POS and POS[0] == "check":
        good = check()
        print(f"checks: {'PASS' if good else 'FAIL'}")
        if MUT:
            print(f"MUTATION {MUT}: a check must FAIL: {'caught' if not good else 'NOT caught'}")
        sys.exit(0 if good else 1)
    us = [float(x) for x in OPTS.get("ustar", "0.0081,0.02,0.04,0.0528,0.09").split(",")]
    res = run(us, float(OPTS.get("z0", "2e-3")), "z2" in OPTS)
    if "out" in OPTS:
        meta = dict(kappa=KAPPA, A=A, w=W)
        if M > 1 or "withV" in OPTS:        # the transport generator's data at z = 0 (unit-length columns, inf-norms);
            _, lam, Vm, Vi = transport()    # at M = 1 only with --withV, so that the default output is unchanged
            meta.update(M=M, centre=BN.CENTRES[M], mu_plus=max(x.real for x in lam), lam=[[x.real, x.imag] for x in lam],
                        V_norm=max(sum(abs(x) for x in row) for row in Vm),
                        Vinv_norm=max(sum(abs(x) for x in row) for row in Vi),
                        V=[[[x.real, x.imag] for x in row] for row in Vm], Vinv=[[[x.real, x.imag] for x in row] for row in Vi])
        with open(OPTS["out"], "w") as fh:
            json.dump(dict(meta, rows=res), fh, indent=1)
