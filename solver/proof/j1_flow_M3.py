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

    python3 j1_flow_M3.py adjoint --M=3 --ustar=0.00855 --out=f.npz [--zend=2e-5] [--inner=n0_inner.json]   kernels, I + R~ (20 min)
    python3 j1_flow_M3.py epsG --M=3 --out=f.json              the sampled Schwarz constant G of the eps-parts (b5_formulas.g_scaled)
    python3 j1_flow_M3.py close --M=3 --kern=f.npz --epsG=f.json [--cal=5.77] [--lnn=82,89,100] [--pad=1e-12] [--json=f]
    python3 j1_flow_M3.py scan --M=3 --kern=a.npz,b.npz --epsG=f.json [--cal=1]    the smallest ln n at which rho < 1
    python3 j1_flow_M3.py check --M=1|3 --ustar=0.0081 [--inner=json]   the adjoint's I + R~ against n0_inner.label_distortion
    python3 j1_flow_M3.py planted --M=1 --ustar=0.0081         a planted label forcing: adjoint prediction against two forward runs
    python3 j1_flow_M3.py control --M=1 --kern=adj_M1.npz      J1_lemma 6's Groenwall value reproduced, exact flow between
    python3 j1_flow_M3.py b5sups --M=1|3 --Z=0.0092 [--rp=] [--n0exp=] [--out=f.json]   B5(1)'s sups over the sector in arb
    --mutate=gensign (check: the Phi <- P block of A with the wrong sign), kernelsign (planted), bigpert (close, control: the rates
    x 1000), linv (the J-arc's Linv x 1e10): each must exit 1. --cal scales the sampled G (5.77 = certified / sampled at M = 1).
At M = 3 `close` and `scan` are planning numbers, not bounds: the counts in G1, G2 and in L_J (2 for the harmonics of one group, Nh = 2,
and 10 for the size of the state) are M = 1's, and 5.77 is M = 1's ratio (proof/J1_close_M3.md 5). The record of the proof is
j1_close_M3.py.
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
sys.argv = [a for a in sys.argv if not a.startswith("--mutate")]       # the modules imported below read --mutate= themselves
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
    if MUT == "gensign":                                   # MUTATION: the Phi <- P coupling of the generator with the wrong sign
        A[NO:2 * NO, :NO] *= -1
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


# ----------------------------------------------------------------------------------------------------------------------
# the constants of the perturbation, the closing
def sampled_consts(ustar, ncal=1.0):
    """M-generic sampled constants of the label equation (lemma L's g, as j1_h2_M3.g_point at the real axis) and of the
    perturbation: ell from the sampled Schwarz constant times ncal (the calibration of certified over sampled, 5.8 at M = 1)"""
    import j1_h2_M3 as H
    G, lam, V, Vi = NI.transport()
    S = (np.array(G), np.array(lam), np.array(V), np.array(Vi))
    zz = np.geomspace(2e-4, ustar, 70)
    v = np.array([H.g_point(z, S) for z in zz])
    mu = S[1].real
    delta = float(mu.max() - mu.min())
    kCm = v[:, 4].max()
    gt = v[:, 0] + v[:, 1] + 2 * v[:, 2] * v[:, 3] * np.exp(kCm * zz) * zz ** (2 - delta)
    lo = zz[0]
    G_L = float(gt[0] * lo + np.trapezoid(gt, zz))
    nV, nVi = inorm(S[2]), inorm(S[3])
    return dict(M=M, NO=NO, NE=NE, u=ustar, delta=delta, mu_lo=float(mu.min()), mu_hi=float(mu.max()), nV=nV, nVi=nVi,
                kV=nV * nVi, G_L=G_L, gF=float(v[:, 0].max()), gP=float(v[:, 1].max()), gC=float(v[:, 2].max()),
                kP=float(v[:, 3].max()), kC=float(kCm), G_dev=float(np.max(np.abs(np.array(G) - np.array(H.label_setup()[0])))),
                ncal=ncal)


def eps_consts(c, Gs):
    """ell at tau = 1 (the Schwarz constants scale with tau): 4 G / (rad tau1); L_J = 2 G 10 / 0.01^2 (Cauchy, as j1_close)"""
    c["G_eps"] = Gs
    c["ell1"] = {k: 4 * Gs / (RAD[k] * TAU1) for k in RAD}
    c["LJ"] = 2 * Gs * 10 / 0.01 ** 2
    return c


def slow_data(c, lnn, jarc, theta_w=None):
    """d of J1_lemma 5 (the slow data of H1 at z1 per unit label), with the J-arc record `jarc`: j1_close.closing's H1 block"""
    n = math.exp(lnn)
    z1 = math.exp(-0.4 * lnn)
    rho1 = (1 + math.exp(0.3 * lnn)) ** 2 / n
    tw = theta_w if theta_w is not None else max(0.01, 2 * jarc["theta"])
    C4 = ["V", "S", "b", "c"]
    Gm = np.array([[jarc["Gamma"][i][j] for j in C4] for i in C4])
    assert max(abs(np.linalg.eigvals(Gm / tw))) < 1, "the J-arc contraction exceeds theta_w"
    w = np.linalg.solve(np.eye(4) - Gm / tw, np.ones(4))
    wv = dict(zip(C4, w))
    Cn, Nh = 1.001, 2
    Linv = jarc["Linv"] * (1e10 if MUT == "linv" else 1)
    lam = Nh * Linv * Cn / (1 - tw)
    vV, vS, vc = wv["V"] / wv["S"] * rho1 * lam, lam, wv["c"] / wv["S"] * rho1 * lam
    vb = wv["b"] / wv["S"] * (rho1 / n + rho1 ** 2) * lam
    P = c["Pinf"] + 1e-6
    cP = Cn * (vV + vS + c["NE"] * P * vc)
    cC = vc
    cTh = vb / ((1 - 1 / n) * z1) + c["NE"] * (P + 0.1) * cP
    dp = c["delta"]
    z1d = z1 ** (-dp)
    u = c["u"]
    dP = 2 * u * c["gP"] * c["kV"] * cP * z1d
    cC2 = math.exp(c["kC"] * u) * (cC + c["kP"] * c["nVi"] * u * cP)
    dC = 2 * u * c["gC"] * c["nV"] * cC2 * z1d
    ell = c["ell1"]["v"] * n ** -0.6
    dTh = c["NE"] * ell * c["kV"] * cTh * z1d * 2 / (n - 1)
    return dict(cP=cP, d=dP + dC + dTh, dP=dP, dC=dC, dTh=dTh, theta_w=tw)


def rates(c, lnn, pad):
    """the perturbation rates phi(s) of J1_lemma 4.3 (G1 ... G6 are their integrals), as functions of s"""
    n = math.exp(lnn)
    tau = n ** -0.6
    z1 = math.exp(-0.4 * lnn)
    ell = {k: v * tau for k, v in c["ell1"].items()}
    kV, dl, u, NE = c["kV"], c["delta"], c["u"], c["NE"]
    vt = c["vt_lip"]
    Xp = math.exp(c["kC"] * u) * NE * 1.001 * 2 * vt / (n + 1) * c["nV"]
    s0 = c["s0"]
    xB5 = c["x_B5"]
    big = 1e3 if MUT == "bigpert" else 1.0

    def phi(s):
        s = np.asarray(s, float)
        f1 = kV * 2 * ell["F"] * s ** (-2 - dl)
        f2 = 2 * kV * ell["P"] * s ** (-dl) + 2 * (c["nVi"] * NE * ell["C"]) * c["kP"] * math.exp(c["kC"] * u) * s ** (2 - dl)
        f3 = kV * NE * ell["v"] * 2 * vt / (n + 1) * s ** (-2 - dl)
        f4 = c["gC"] * Xp * s ** (-dl)
        f5 = np.where(s <= s0, kV * c["LJ"] * xB5 * (1 / n) * s ** -2.0, kV * c["LJ"] * pad / s)
        f6 = c["gtot"](s) / n if "gtot" in c else 0 * s
        return big * np.array([f1, f2, f3, f4, f5, f6])
    return phi, z1


def closing(c, lnn, kern, pad=1e-12, jarc=None, groen=False):
    """r_tot = ||R~|| + S d + (1 + d) e^G I and rho_flow = ||(I + R~)^-1|| (S d + (1 + d) e^G I), I = int Sigma(s) phi(s) ds (kern: the exact
    kernel); groen=True: Sigma = 1 and the inner part e^{int g} - 1 (J1_lemma 4), the comparison"""
    phi, z1 = rates(c, lnn, pad)
    sg = np.geomspace(z1, c["u"], 20001)
    ph = phi(sg)
    lns = np.log(sg)
    Gi = np.trapezoid(ph * sg, lns, axis=1)                                   # G1 ... G6 by quadrature in ln s
    G = c["G_L"] + float(Gi.sum())
    sd = slow_data(c, lnn, jarc) if jarc else dict(d=0.0, cP=0.0)
    if groen:
        r = math.exp(min(G, 600.0)) - 1 + sd["d"] * math.exp(min(G, 600.0))
        return dict(lnn=lnn, G=G, Gi=Gi.tolist(), d=sd["d"], r_tot=r, ok=r < 1)
    Sig = kern["Sigma"](sg)
    I = float(np.trapezoid(Sig * ph.sum(axis=0) * sg, lns))
    Isup = float(Sig.max() * Gi.sum())
    SD = kern["S_theta"]
    pert = SD * sd["d"] + (1 + sd["d"]) * math.exp(min(G, 600.0)) * I
    r_tot = kern["r"] + pert
    rho = kern["inv_norm"] * pert
    return dict(lnn=lnn, G=G, Gi=Gi.tolist(), d=sd["d"], cP=sd["cP"], I=I, I_sup=Isup, S_theta=SD, perturbation=pert,
                r_exact=kern["r"], inv_norm=kern["inv_norm"], r_tot=r_tot, rho=rho, ok=bool(rho < 1 and r_tot < 1 or rho < 1))


def load_kernel(path, epsL=0.0):
    """the exact kernel from an adjoint file. I + R~ is the fast-type flow from the smallest start zs (R~(zs) oscillates in
    ln zs, so no extrapolation); the flow from z1 << zs differs by the factor (I + R~_0(zs)) of norm 1 +- epsL, the Groenwall
    bound of lemma L on (0, zs] (given by the caller). Sigma(s) = ||Theta(s)|| on the grid, constant below zend at the value
    extrapolated linearly from the two smallest grid points"""
    d = np.load(path)
    grid, Th = d["grid"], d["Theta"]
    zs = sorted([float(k[3:]) for k in d.files if k.startswith("IR_")])
    z0 = zs[0]
    IR0 = d["IR_%g" % z0]
    R0 = IR0 - np.eye(NO)
    nrm = np.array([inorm(t) for t in Th])
    lgrid = np.log(grid)
    low = nrm[0] + grid[0] * abs(nrm[1] - nrm[0]) / (grid[1] - grid[0])
    inv = inorm(np.linalg.inv(IR0))
    sv = np.linalg.svd(IR0, compute_uv=False)

    def Sigma(s):
        s = np.asarray(s, float)
        return np.where(s < grid[0], low, np.interp(np.log(np.maximum(s, grid[0])), lgrid, nrm))
    sup_th = float(max(nrm.max(), low)) * (1 + epsL)
    return dict(Sigma=lambda s: Sigma(s) * (1 + epsL), S_theta=sup_th, r=inorm(R0) * (1 + epsL) + epsL,
                r_zs={z: inorm(d["IR_%g" % z] - np.eye(NO)) for z in zs}, zs=z0, epsL=epsL,
                inv_norm=inv * (1 + epsL) / (1 - epsL), inv_norm2=float(1 / sv.min()), sigma_min=float(sv.min()), IR0=IR0,
                grid=grid, nrm=nrm, S_xi=float(max(inorm(x) for x in d["XiC"])), S_P=float(max(inorm(x) for x in d["wP"])),
                ustar=float(d["ustar"]))


def epsL_for(c, path):
    """lemma L's Groenwall bound of the label distortion on (0, zs], zs the smallest start of the adjoint file (the sups of c)"""
    zs = min(float(k[3:]) for k in np.load(path).files if k.startswith("IR_"))
    dl = c["delta"]
    G0 = (c["gF"] + c["gP"]) * zs + 2 * c["gC"] * c["kP"] * math.exp(c["kC"] * zs) * zs ** (3 - dl) / (3 - dl)
    return math.exp(G0) - 1


def consts_M1_records():
    """M = 1: every constant from the stored records of j1_close.py (the control: it must give back J1_lemma 6)"""
    import j1_close as JC
    r = JC.consts()
    f = lambda a: float(a.upper()) if hasattr(a, "upper") else float(a)
    lab = json.load(open(os.path.join(HERE, JC.FILES["label"])))
    c = dict(M=1, NO=NO, NE=NE, u=f(r["u"]), delta=f(r["mu_hi"] - r["mu_lo"]), mu_lo=f(r["mu_lo"]), mu_hi=f(r["mu_hi"]), nV=f(r["nV"]),
             nVi=f(r["nVi"]), kV=f(r["kV"]), G_L=f(r["G_L"]), gF=f(r["gF"]), gP=f(r["gP"]), gC=f(r["gC"]), kP=f(r["kP"]),
             kC=f(r["kC"]), vt_lip=f(r["vt_lip"]), Pinf=JC.A_HAT, x_B5=f(r["x_max"]), pad=0.0)
    tau_rec = math.exp(-2 * f(r["gamma"]) * f(r["n0exp"]))
    c["ell1"] = {k: f(v) / tau_rec for k, v in r["ell"].items()}               # ell scales linearly in tau
    c["LJ"] = 2 * f(r["Gmax"]) * 10 / 0.01 ** 2
    c["s0"] = c["u"]                                                             # J1_lemma 3: one x_max over [z1, u*]
    c["gtot"] = lambda s: c["G_L"] / c["u"] + 0 * np.asarray(s, float)
    c["jarc"] = json.load(open(os.path.join(HERE, JC.FILES["jarc"])))
    return c


def finish_consts(c, Gs, vt_lip=1e5, x_B5=1e10, s0=0.0027):
    """M = 3 (sampled): the eps-part constants from the sampled Schwarz constant Gs, the assumed vt_lip, the B5(1) amplitude
    and the anchor s0 of J1_M3.md 2; P(0) = 2F from the profile"""
    import fixed_point_M as FPM
    import b5_numeric as BN
    eps_consts(c, Gs)
    Fh = FPM.fh_from(BN.CENTRES[M], M)
    c["Pinf"] = max(float(abs(complex(float(v.real.mid()), float(v.imag.mid())))) for v in Fh.values()) * 2
    c.update(vt_lip=vt_lip, x_B5=x_B5, s0=s0, gtot=lambda s: c["G_L"] / c["u"] + 0 * np.asarray(s, float))
    return c


def cmd_epsG():
    import b5_numeric as BN
    Z = float(OPTS.get("Z", "0.0092"))
    zs = [r * np.exp(1j * th) for r in (1e-4, 1e-3, 4e-3, Z) for th in np.linspace(0, np.pi / 2 + 0.3, 6)]
    Gs, v = eps_part_G(zs, nsamp=int(OPTS.get("nsamp", "300")), polish=int(OPTS.get("polish", "30")))
    zr = list(np.geomspace(1e-4, Z, 8))
    Gr, _ = eps_part_G(zr, nsamp=int(OPTS.get("nsamp", "300")), polish=int(OPTS.get("polish", "30")))
    print(f"  M = {M}: sampled sup of |g| over the sector (Z = {Z}, 24 points): {Gs:.4g}; on the real axis: {Gr:.4g}")
    if "out" in OPTS:
        json.dump(dict(M=M, Z=Z, G_sector=float(Gs), G_real=float(Gr), rad=RAD, tau1=TAU1), open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_close():
    u = float(np.load(OPTS["kern"])["ustar"])
    lnns = [float(x) for x in OPTS.get("lnn", "82,89,100").split(",")]
    pad = float(OPTS.get("pad", "1e-12"))
    if M == 1:
        c = consts_M1_records()
        jarc = c["jarc"]
    else:
        c = sampled_consts(u)
        Gs = json.load(open(OPTS["epsG"]))["G_sector"] * float(OPTS.get("cal", "1"))
        c = finish_consts(c, Gs)
        jarc = json.load(open(os.path.join(HERE, "b8m3_lcj_arc_M3_L20.json")))
    kern = load_kernel(OPTS["kern"], epsL_for(c, OPTS["kern"]))
    print(f"M = {M}, u* = {u}: ||R~||_inf = {kern['r']:.5f} (start zs = {kern['zs']:g}, times 1 + epsL, epsL = {kern['epsL']:.2e}; ||R~|| at the starts {({k: round(v, 5) for k, v in kern['r_zs'].items()})}), "
          f"||(I+R~)^-1||_inf = {kern['inv_norm']:.4f} (2-norm {kern['inv_norm2']:.4f}, sigma_min {kern['sigma_min']:.4f}), "
          f"sup||Theta|| = {kern['S_theta']:.4f}, sup||Xi_C|| = {kern['S_xi']:.4g}, sup||w_P|| = {kern['S_P']:.4g}")
    print(f"   sups: gF {c['gF']:.1f} gP {c['gP']:.1f} gC {c['gC']:.1f} kP {c['kP']:.2f} kC {c['kC']:.2f}, int g {c['G_L']:.4f}, kV {c['kV']:.3f}, delta {c['delta']:.4g}"
          + (f", G_eps {c['G_eps']:.4g}, LJ {c['LJ']:.3g}" if "G_eps" in c else ""))
    res, bad = [], 0
    print(f"{'ln n':>6} {'G1':>9} {'G2':>9} {'G5':>9} {'d':>9} {'int g+G':>8} {'e^G':>7} {'I':>10} {'r_tot':>9} {'rho_flow':>9} {'Groenwall':>9}")
    for L in lnns:
        r = closing(c, L, kern, pad=pad, jarc=jarc)
        g = closing(c, L, kern, pad=pad, jarc=jarc, groen=True)
        res.append(dict(r, groenwall=g["r_tot"]))
        bad += not r["ok"]
        print(f"{L:6.2f} {r['Gi'][0]:9.2e} {r['Gi'][1]:9.2e} {r['Gi'][4]:9.2e} {r['d']:9.2e} {r['G']:8.4f} {math.exp(r['G']):7.3f} {r['I']:10.3e} "
              f"{r['r_tot']:9.5f} {r['rho']:9.3e} {g['r_tot']:9.5f}{'' if r['ok'] else '  FAILS'}")
    if "json" in OPTS:
        json.dump(dict(M=M, ustar=u, pad=pad, rows=res, mutate=MUT, kern={k: kern[k] for k in ("r", "inv_norm", "inv_norm2", "sigma_min", "S_theta", "S_xi", "S_P")}),
                  open(OPTS["json"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: a row must fail: {'caught' if bad else 'NOT caught'}")
    return 1 if bad else 0


def forward(ustar, Yu, zs, col, qfun=None, rtol=1e-8, atol=1e-11):
    """u' = A u + q forward from the fast-type start of column `col` at zs to u*; returns the label a~(u*) (direct, no adjoint)"""
    lam, V, Vi = label_data()
    Yat = NI.inner_real(ustar, Yu)
    x = V[:, col] * NI.zpow(zs, lam[col])
    u0 = np.concatenate([zs * x, x, np.zeros(NE, complex)])

    def f(U, y):
        z = 1 / U
        u = y[:NY] + 1j * y[NY:]
        du = Amat(z, Yat(z)) @ u
        if qfun is not None:
            du = du + qfun(z)
        du = -(z * z) * du
        return np.concatenate([du.real, du.imag])
    y, _, nst = NI.dopri(f, 1 / zs, 1 / ustar, np.concatenate([u0.real, u0.imag]), rtol=rtol, atol=atol)
    u = y[:NY] + 1j * y[NY:]
    Nu = np.diag([1 / NI.zpow(ustar, l) for l in lam]) @ Vi
    return Nu @ u[NO:2 * NO]


def cmd_planted():
    """a planted Phi-forcing of known size: the label moves by int Theta(s) f(s) ds (adjoint) and by the direct difference of
    two forward integrations (u' = A u + q against u' = A u); with q = 0 the forward label is (I + R~) e_col"""
    ustar = float(OPTS.get("ustar", "0.0081"))
    zs = 1e-4
    Yu, _ = Yu_of(ustar, OPTS.get("inner"))
    lam, V, Vi = label_data()
    amp = float(OPTS.get("amp", "1e-3"))
    f0 = np.arange(1, NO + 1) * (0.7 + 0.2j)

    def fa(s):
        return amp * f0 * s ** -1.5                                         # label forcing, |f| of the size amp s^-1.5

    def qfun(z):
        q = np.zeros(NY, complex)
        q[NO:2 * NO] = (V * np.array([NI.zpow(z, l) for l in lam])[None, :]) @ fa(z)
        return q
    steps, _ = adjoint(ustar, Yu, zs)
    IR = one_plus_R(steps, zs)
    sgrid = np.geomspace(zs, ustar, int(OPTS.get("ngrid", "1500")))
    Th, _, _ = kernels(steps, sgrid)
    if MUT == "kernelsign":                                                  # MUTATION: the kernel with the wrong sign
        Th = -Th
    integrand = np.array([Th[k] @ fa(sgrid[k]) * sgrid[k] for k in range(len(sgrid))])
    pred = np.trapezoid(integrand, np.log(sgrid), axis=0)
    col = 0
    a0 = forward(ustar, Yu, zs, col)
    a1 = forward(ustar, Yu, zs, col, qfun)
    d_dir = a1 - a0
    err_zero = np.max(np.abs(a0 - IR[:, col]))
    err_pl = np.max(np.abs(d_dir - pred)) / np.max(np.abs(pred))
    print(f"  M = {M}, u* = {ustar}, planted label forcing {amp} s^-1.5 (f0 = {f0}): predicted shift |.| = {np.max(np.abs(pred)):.4e}, "
          f"direct {np.max(np.abs(d_dir)):.4e}, relative difference {err_pl:.2e} (< 2e-3)")
    print(f"  zero perturbation: forward label - (I+R~) e_{col} = {err_zero:.2e} (< 1e-6)" + (f"   [MUTATION {MUT}]" if MUT else ""))
    ok = err_pl < 2e-3 and err_zero < 1e-6
    print(f"planted: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_control():
    """M = 1, the records of j1_close.py: (a) the Groenwall column reproduces J1_lemma 6 (0.413461 at ln n = 79.55) and the G_i of
    my rates integrate to j1_close.closing's; (b) with the exact kernel r_tot lies between the flow's own r and Groenwall's;
    (c) the perturbation set to zero gives exactly the flow's r"""
    import j1_close as JC
    c = consts_M1_records()
    kern = load_kernel(OPTS["kern"], epsL_for(c, OPTS["kern"]))
    L = 79.55
    g = closing(c, L, kern, jarc=c["jarc"], groen=True)
    ref = JC.closing(JC.consts(), "79.55")
    r = closing(c, L, kern, jarc=c["jarc"])
    zero = dict(kern)
    z0 = closing(dict(c, ell1={k: 0.0 for k in c["ell1"]}, LJ=0.0, vt_lip=0.0, x_B5=0.0, gC=0.0, G_L=c["G_L"]), L, kern, jarc=None)
    r_flow = kern["r"]
    print(f"  Groenwall: mine {g['r_tot']:.6f}, j1_close.py {ref['r_tot']:.6f} (J1_lemma 6: 0.41346); G1 mine {g['Gi'][0]:.4e} vs {ref['G1']:.4e}, "
          f"G5 {g['Gi'][4]:.4e} vs {ref['G5']:.4e}, G2 {g['Gi'][1]:.3e} vs {ref['G2']:.3e}")
    print(f"  exact flow: r = ||R~|| = {r_flow:.5f}; r_tot = {r['r_tot']:.5f} (e^G I = {math.exp(r['G']) * r['I']:.3e}); rho_flow = {r['rho']:.3e}")
    print(f"  perturbation zero: r_tot = {z0['r_tot']:.10f} against ||R~|| = {r_flow:.10f}")
    ok = (abs(g["r_tot"] - ref["r_tot"]) < 1e-4 and abs(g["Gi"][0] - ref["G1"]) < 1e-3 * ref["G1"] and r_flow < r["r_tot"] < ref["r_tot"]
          and abs(z0["r_tot"] - r_flow) < 1e-12 and r["rho"] < 1)
    print(f"control: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def cmd_b5sups():
    """B5(1)'s suprema over |z| <= Z, 0 <= arg z <= pi/2 + kappa in ball arithmetic (b5_bounds.py's cells), at any M that
    lemma S covers: the Jacobian sups gamma (J), R_Phi, R_C, T_F, the eps-part ell, G_max and the Lipschitz constant of the
    theta row. M = 1 takes lemma S from b5_bounds.inner_rep (the stored records' route); M > 1 from lemma6_sector_M.lemma_S_M
    (the real box x^ +- box). The inner solution's eta is only valid in lemma S's domain D: dom_ok says whether the sector is
    inside (at M = 3, Z = 0.00855 it is not: the sups are then those of the formulas on the polynomial plus eta, for the comparison
    with the sampled values of J1_M3.md 3, not a bound)"""
    import b5_bounds as BB
    from flint import arb, acb, ctx
    Z = float(OPTS.get("Z", "0.00855"))
    kappa = float(OPTS.get("kappa", "0.3"))
    n0exp = float(OPTS.get("n0exp", "82"))
    gamma = float(OPTS.get("gamma", "0.3"))
    rp = OPTS.get("rp", "0.141" if M == 1 else "0.110")
    k = int(OPTS.get("k", "12"))
    t0s = time.time()
    ctx.prec = BB.PREC
    alpha = arb.pi() / 2 + arb(kappa)
    if M == 1:
        box = tuple(OPTS.get("box", "2e-6,1e-6").split(","))
        rep = BB.inner_rep(rp, k, box[0], box[1])
    else:
        import lemma6_sector_M as L6
        import fixed_point_M as FPM
        out = L6.lemma_S_M(M, rp, k, box=OPTS.get("box", "1e-6"), verbose=False)
        ctx.prec = 320
        x = L6.xs_of(M, OPTS.get("box", "1e-6"))
        w = FPM.W0() * acb(x[1])
        rep = dict(P=out["P"], Q=out["Q"], C=out["C"], w=w, ok=out["ok"], lip=out["lip"],
                   eta={cp: (out["rho"] / arb(out["wts"][i]), out["kw"][cp]) for i, cp in enumerate(out["comps"])})
    ctx.prec = BB.PREC
    Rp = arb(rp) ** 2
    cover = Rp * la_sin(arb.pi() / 4 - arb(kappa))
    dom_ok = bool(arb(Z) <= cover)
    dp = BB.derived_polys(rep)
    eps0 = math_exp_arb(-n0exp)
    t0 = math_exp_arb(-2 * gamma * n0exp)
    o = BB.acb_ops(rep["w"])
    cells = BB.make_cells(Z, alpha)
    wpad = arb("1e12") * (eps0 if eps0 > t0 else t0)
    J, R_phi, R_C, TF, ell, Gmax, vt_lip = {}, arb(0), arb(0), arb(0), {}, arb(0), arb(0)
    for (z, r1, r2) in cells:
        q = BB.cell_inner(rep, dp, z, BB.up(r2), wpad)
        for key, v in BB.cell_jac(o, q).items():
            J[key] = v if key not in J else (v if v > J[key] else J[key])
        rph, rc, tf = BB.cell_residual(o, q, eps0, t0)
        R_phi, R_C, TF = max(R_phi, rph, key=float), max(R_C, rc, key=float), max(TF, tf, key=float)
        el, G = BB.cell_eps_part(o, q, t0)
        for key, v in el.items():
            ell[key] = v if key not in ell else max(ell[key], v, key=float)
        Gmax = max(Gmax, G, key=float)
        vt_lip = max(vt_lip, BB.cell_vt_lip(o, q, eps0, t0, Z), key=float)
    blocks = {}
    for (ci, cj), v in J.items():
        b = ci[0] + "<-" + cj[0]
        blocks[b] = max(blocks.get(b, 0.0), float(v.upper()))
    res = dict(M=M, Z=Z, rp=rp, k=k, kappa=kappa, n0exp=n0exp, lemmaS_ok=bool(rep["ok"]), lemmaS_lip=float(rep["lip"].upper()),
               dom_ok=dom_ok, polys_ok=bool(dp["ok"]), ncells=len(cells), gamma_blocks=blocks, R_phi=float(R_phi.upper()),
               R_C=float(R_C.upper()), TF=float(TF.upper()), Gmax=float(Gmax.upper()), vt_lip=float(vt_lip.upper()),
               ell={a: float(v.upper()) for a, v in ell.items()}, sec=round(time.time() - t0s, 1))
    print(json.dumps(res, indent=1))
    if "out" in OPTS:
        json.dump(res, open(OPTS["out"], "w"), indent=1)
    return 0


def la_sin(x):
    import la
    return la.sin(x)


def math_exp_arb(x):
    import la
    from flint import arb
    return la.exp(arb(x))


H2_MIN = {5e-8: 52.0, 1e-9: 56.0, 1e-12: 70.0}      # smallest ln n of the grid of J1_M3.md 2 at which H2 closes with that pad (u* = 0.00855)


def cmd_scan():
    """the smallest ln n (step 0.25) at which rho_flow < 1, for each pad of J1_M3.md 2's table, alone and with H2's own limit"""
    kerns = OPTS["kern"].split(",")
    cal = float(OPTS.get("cal", "1"))
    Gs = json.load(open(OPTS["epsG"]))["G_sector"] * cal
    rows = []
    for kp in kerns:
        u = float(np.load(kp)["ustar"])
        c = sampled_consts(u)
        c = finish_consts(c, Gs)
        kern = load_kernel(kp, epsL_for(c, kp))
        jarc = json.load(open(os.path.join(HERE, "b8m3_lcj_arc_M3_L20.json")))
        out = dict(u=u, cal=cal)
        for pad in H2_MIN:
            lo = None
            for L in np.arange(40.0, 160.0, 0.25):
                if closing(c, float(L), kern, pad=pad, jarc=jarc)["rho"] < 1:
                    lo = float(L)
                    break
            out[f"H5_pad{pad:g}"] = lo
            out[f"both_pad{pad:g}"] = None if lo is None else max(lo, H2_MIN[pad])
        best = min((v for k, v in out.items() if k.startswith("both_") and v is not None), default=None)
        out["smallest_ln_n"] = best
        rows.append(out)
        print(f"  u* = {u}, cal = {cal}: H5 alone (ln n) " + ", ".join(f"pad {p:g}: {out[f'H5_pad{p:g}']}" for p in H2_MIN)
              + f"; with H2: {best}")
    if "json" in OPTS:
        json.dump(rows, open(OPTS["json"], "w"), indent=1)
    return 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    sys.exit({"check": cmd_check, "adjoint": cmd_adjoint, "epsG": cmd_epsG, "close": cmd_close, "planted": cmd_planted, "control": cmd_control, "b5sups": cmd_b5sups, "scan": cmd_scan}[cmd]())
