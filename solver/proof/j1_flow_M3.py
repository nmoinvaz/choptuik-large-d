#!/usr/bin/env python3
"""Lemma J1 with the exact flow of the label, H5 at odd M (proof/J1_flow_M3.md, #364). Double precision, NOT rigorous:
numerical evidence (sampled sups, finite-difference Jacobians, the eps-parts' Schwarz constant sampled).

The inner limit's linearization along the real axis, in u = e^{1/(2z)} (psi_P, psi_Phi, psi_C):  u' = A(z) u, with the
generator of n0_inner.py (Phi rows from D(G0), slow rows D(f0) - u/(2z^2)). T(t <- s) is its transfer matrix and
N(z) = (V z^Lambda)^-1 the label normalization (V, Lambda of the transport generator at z = 0), so the label is
a~ = N u_Phi. The outer jump obeys u' = A u + q (J1_lemma.md 4: q holds the eps-parts, the secant change from W, and the
slaving of theta), hence by Duhamel
    a~(u*) = (I + R~) a~(z1) + D + int N(u*) [T_PhiPhi q_Phi + T_PhiC q_C](u*, s) ds.
One backward (adjoint) integration of w(s) = N(u*) T_Phi.(u* <- s), w(u*) = [0, N(u*), 0], gives every kernel at once:
    Theta(s) = w_Phi(s) V s^Lambda (label to label), Xi_C(s) = w_C(s), w_P(s)       and  I + R~ = w(zs) [zs x; x; 0].

    python3 j1_flow_M3.py adjoint --M=3 --ustar=0.0085 --out=<dir> [--zend=2e-5]   kernels and I + R~ of the inner flow
    python3 j1_flow_M3.py check   --M=3 [--ustar=0.0085] [--mutate=gensign]    the adjoint's I + R~ against n0_inner.py's
    python3 j1_flow_M3.py ...                                                   (more commands below)
No 80-bit longdouble: plain float64 and complex128.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
import n0_inner as NI  # noqa: E402  (reads --M= through b5_numeric and builds the model at that M)

M, NO, NE, NY, ODD, EVEN = NI.M, NI.NO, NI.NE, NI.NY, NI.ODD, NI.EVEN
SC_H = 2e-3                    # step of the stencil for A(z)


def Amat(z, v):
    """the generator A(z) of u' = A u at the real-axis state v (n0_inner.drhs, one column per unit direction)"""
    A = np.zeros((NY, NY), complex)
    for j in range(NY):
        fs = []
        for k in (2, 1, -1, -2):                  # five-point stencil, error h^4: the noise of a central difference
            vk = list(v)                          # at h = 1e-6 (1e-9) made the adaptive steps tiny
            vk[j] = vk[j] + k * SC_H
            fs.append(NI.g0rows(z, vk))
        for i in range(NY):
            A[i, j] = (-fs[0][i] + 8 * fs[1][i] - 8 * fs[2][i] + fs[3][i]) / (12 * SC_H)
    slow = [i for i in range(NY) if not (NO <= i < 2 * NO)]
    for i in slow:
        A[i, i] -= 1 / (2 * z * z)
    if MUT == "gensign":                                   # MUTATION: the slow rows' damping with the wrong sign
        for i in slow:
            A[i, i] += 1 / (z * z)
    return A


def label_data():
    """V, V^-1 and the exponents of the transport generator, eigenvalues in decreasing real part"""
    _, lam, V, Vi = NI.transport()
    return np.array(lam), np.array(V), np.array(Vi)


def adjoint(ustar, Yu, zend, rtol=1e-8, atol=1e-11, verbose=True):
    """the rows w(s) = N(u*) T_Phi.(u* <- s) on the steps from u* down to zend; returns the kept trajectory in U = 1/z"""
    lam, V, Vi = label_data()
    Yat = NI.inner_real(ustar, Yu)
    cx = lambda x: complex(x)
    Nu = np.diag([1 / NI.zpow(ustar, l) for l in lam]) @ Vi            # N(u*) = (V u*^Lambda)^-1
    W0 = np.zeros((NO, NY), complex)
    W0[:, NO:2 * NO] = Nu
    nfe = [0]

    def f(U, y):
        z = 1 / U
        W = (y[:NO * NY] + 1j * y[NO * NY:]).reshape(NO, NY)
        A = Amat(z, Yat(z))
        dW = (z * z) * (W @ A)
        nfe[0] += 1
        return np.concatenate([dW.real.ravel(), dW.imag.ravel()])
    y0 = np.concatenate([W0.real.ravel(), W0.imag.ravel()])
    t0 = time.time()
    _, steps, nst = NI.dopri(f, 1 / ustar, 1 / zend, y0, rtol=rtol, atol=atol, keep=True)
    if verbose:
        print(f"  adjoint u* = {ustar}: {nst} steps, {nfe[0]} field evaluations, {time.time() - t0:.0f} s", flush=True)
    return steps, Yat


def w_at(steps, z):
    y = NI.hermite(steps, 1 / z)
    return (y[:NO * NY] + 1j * y[NO * NY:]).reshape(NO, NY)


def one_plus_R(steps, zs):
    """I + R~ of the fast-type solutions started at zs (u_P = zs u_Phi, u_C = 0): the columns w(zs) [zs x; x; 0]"""
    lam, V, Vi = label_data()
    W = w_at(steps, zs)
    out = np.zeros((NO, NO), complex)
    for i in range(NO):
        x = V[:, i] * NI.zpow(zs, lam[i])
        u0 = np.concatenate([zs * x, x, np.zeros(NE, complex)])
        out[:, i] = W @ u0
    return out


def inorm(A):
    return float(np.max(np.sum(np.abs(A), axis=1)))


def Yu_of(ustar, indir=None):
    """Y_in(u*): from a stored n0_inner.py file when one holds the row, else by n0_inner.lateral (a minute or two)"""
    for p in ([indir] if indir else []):
        if p and os.path.exists(p):
            for r in json.load(open(p))["rows"]:
                if abs(r["ustar"] - ustar) < 1e-12:
                    return [complex(*c) for c in r["Y"]], r
    parts, _, _ = NI.lateral(ustar, 2e-3)
    return parts[0], None


def cmd_check():
    ustar = float(OPTS.get("ustar", "0.0085"))
    Yu, row = Yu_of(ustar, OPTS.get("inner"))
    zs = 1e-4
    steps, _ = adjoint(ustar, Yu, zs)
    IR = one_plus_R(steps, zs)
    if row is not None:
        Rt = np.array([[complex(*c) for c in r] for r in row["Rt"]])
    else:
        Rt = np.array(NI.label_distortion(ustar, Yu, zs=zs)[1])
    d = inorm(IR - np.eye(NO) - Rt)
    print(f"  M = {M}, u* = {ustar}: ||R~|| adjoint {inorm(IR - np.eye(NO)):.6f}, n0_inner {inorm(Rt):.6f}; "
          f"||(I+R~)_adjoint - (I+R~)_forward||_inf = {d:.2e} (< 1e-5)" + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok = d < 1e-5
    print(f"checks: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# the eps-parts: B5(1)'s Schwarz constant, sampled
RAD = dict(P=0.2, F=2.0, C=0.01, v=0.2)          # polydisc radii of b5_bounds.cell_eps_part
TAU1 = 0.01                                      # the disc |t'| <= tau1 of the Schwarz estimate


def _ops():
    import b5_formulas as BF
    import b5_numeric as BN
    solve = lambda A, b: np.linalg.solve(np.array(A, complex), np.array(b, complex))
    return BF, BF.Ops(BN.omega(), solve, 0j, 1 + 0j, 1j), BN


def eps_part_G(zs, nsamp=400, seed=1, polish=40):
    """sampled sup of |g_scaled| (b5_formulas, M-generic) over |t'| = tau1 and the polydisc of radii RAD around Y_in(z),
    for the real z in zs: a lower estimate of the sup that b5_bounds.cell_eps_part encloses (random phases, then a local
    search on the best ones). Returns the largest over zs and the per-z values"""
    BF, o, BN = _ops()
    w = BN.omega()
    inner = BN.Inner()
    rng = np.random.default_rng(seed)
    nP, nC = len(ODD), len(EVEN)
    dim = 1 + nP + nP + nC + nC                  # phases of t', dP, dPt, dC, dvt

    def gval(z, base, ph):
        t = TAU1 * np.exp(1j * ph[0])
        k = 1
        P = {m: base["P"][m] + RAD["P"] * np.exp(1j * ph[k + i]) for i, m in enumerate(ODD)}
        k += nP
        Pt = {m: base["Pt"][m] + RAD["F"] * np.exp(1j * ph[k + i]) for i, m in enumerate(ODD)}
        k += nP
        C = {q: base["C"][q] + RAD["C"] * np.exp(1j * ph[k + i]) for i, q in enumerate(EVEN)}
        k += nC
        vt = {q: RAD["v"] * np.exp(1j * ph[k + i]) for i, q in enumerate(EVEN)}
        g = BF.g_scaled(o, z, t, P, Pt, C, vt)
        return max(abs(x) for x in g.values())

    out = []
    for z in zs:
        Y, q = BN.state_in(inner, z, w)
        base = dict(P=q["P"], Pt={m: q["Phi"][m] / z for m in ODD}, C=q["C"])
        best = []
        for _ in range(nsamp):
            ph = rng.uniform(0, 2 * np.pi, dim)
            best.append((gval(z, base, ph), ph))
        best.sort(key=lambda x: -x[0])
        top = best[:3]
        for gv, ph in top[:1]:
            step = 0.5
            for it in range(polish):
                improved = False
                for j in range(dim):
                    for sg in (1, -1):
                        ph2 = ph.copy()
                        ph2[j] += sg * step
                        g2 = gval(z, base, ph2)
                        if g2 > gv:
                            gv, ph, improved = g2, ph2, True
                if not improved:
                    step *= 0.5
            top[0] = (gv, ph)
        out.append(max(g for g, _ in top))
    return max(out), out


def kernels(steps, zlist):
    """Theta(s) = w_Phi(s) V s^Lambda, Xi_C(s) = w_C(s), w_P(s) on the grid zlist (increasing)"""
    lam, V, Vi = label_data()
    Th, Xc, Wp = [], [], []
    for z in zlist:
        W = w_at(steps, z)
        Th.append(W[:, NO:2 * NO] @ (V * np.array([NI.zpow(z, l) for l in lam])[None, :]))
        Xc.append(W[:, 2 * NO:])
        Wp.append(W[:, :NO])
    return np.array(Th), np.array(Xc), np.array(Wp)


def cmd_adjoint():
    ustar = float(OPTS["ustar"])
    zend = float(OPTS.get("zend", "2e-5"))
    Yu, _ = Yu_of(ustar, OPTS.get("inner"))
    steps, _ = adjoint(ustar, Yu, zend)
    zs_list = [z for z in (1e-4, 7e-5, 5e-5, 3.5e-5, 2.5e-5, zend) if z >= zend * 0.999]
    IR = {f"{z:g}": one_plus_R(steps, z) for z in zs_list}
    grid = np.concatenate([np.geomspace(zend, 1e-3, 40, endpoint=False), np.geomspace(1e-3, ustar, 120)])
    Th, Xc, Wp = kernels(steps, grid)
    np.savez(OPTS["out"], M=M, ustar=ustar, zend=zend, grid=grid, Theta=Th, XiC=Xc, wP=Wp,
             **{"IR_" + k: v for k, v in IR.items()}, Yu=np.array(Yu))
    for k, v in IR.items():
        print(f"  zs = {k}: ||R~|| = {inorm(v - np.eye(NO)):.6f}, ||(I+R~)^-1|| = {inorm(np.linalg.inv(v)):.5f}")
    print(f"  sup_s ||Theta|| = {max(inorm(t) for t in Th):.4f}, sup ||Xi_C|| = {max(inorm(x) for x in Xc):.4g}")
    return 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    sys.exit({"check": cmd_check, "adjoint": cmd_adjoint}[cmd]())
