#!/usr/bin/env python3
"""Lemma J1, hypothesis H2 at M = 3 (proof/J1_M3.md): a bound for W = Y_out - Y_in on the real segment (s0, u*] through
Theorem F''s path (proof/B_chain.md 17.3) to a few real targets, bridged on the real axis. Double precision, NOT rigorous:
numerical evidence. M is set by --M= (1 or 3) as in b5_numeric.py; the constants are the sampled sups of b5_numeric.py and
n0_held.py (sampled sector, the eps-parts dropped, as there).

  path    the Volterra majorant of the (P, Phi, C, vt) equations for W along gamma' to the real target t: the ray arg z = pi/2 +
          kappa from |z| = z0 to r1 = t exp(-c alpha), then the spiral |z| = t exp(-c theta), theta from alpha to 0. With x_j =
          n |W_j| / m_j (m_P = m_C = 1, m_Phi = |z|), s the arclength and the sups gamma over the sector |z| <= t:
            x_P(s)   = b_P + (1/2) int x_Phi ds'
            x_Phi(s) = |K(s,0)| x_Phi(0) |z0|/|z| + (1/|z|) int |K(s,s')| [ (gamma_P x_P + gamma_C x_C)/|z'| + gamma_F x_Phi
                       + R_Phi/|z'| ] ds',    |K(s,s')| = exp((Re(1/z') - Re(1/z))/2)
            x_C(s)   = b_C + int (gamma_CP x_P + gamma_CC x_C + gamma_Cv x_v + R_C) ds',   x_v = x_v0 + 2 T_F / sin(phi)
          marched in s (trapezoid). The start data b at z0 are B5(1)'s super-solution x (L of b5_numeric, Z0 = z0 / cos kappa).
          E := ln of the largest component of the homogeneous solution (every b = 1, no forcing) at the target: the growth
          the loops cost, to compare with e^{130} for the fast mode on the real axis.
  plain   E_plain = rho(R) times the path length, R the per-length rate matrix of the (P, C) loops with the kernel integrals
          of the path (the plain Groenwall exponent).
  bridge  the real axis from a target t_i to z: the label bound of j1_h2.py with this M's V, Lambda (see proof/J1_M3.md).

    python3 j1_h2_M3.py path   [--M=3] [--targets=0.0045,0.006,0.0072,0.00855] [--z0=0.002] [--kappa=0.3] [--c=0.03] [--json=f]
    python3 j1_h2_M3.py check  [--M=1] [--raw=DIR]   the M = 1 controls: the constants of j1_h2_M1.json, int g = 0.3428, x >= actual Z1;
                                              DIR is the raw-data clone (default: beside this repository), and without its I364-sprite/ the check fails
    python3 j1_h2_M3.py check --mut=NAME   NAME in loopsign (the Phi <- P entries x 0), fastsign (the fast term's sign),
                                              nokernel (|K| = 1), c003 (M = 3: the spiral c = 0.03 leaves D): exit 1 when `check` catches it
Needs numpy, mpmath, python-flint (formal series). No 80-bit longdouble.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "path")
MUT = OPTS.get("mut")
import b5_numeric as BN  # noqa: E402  (reads --M=, sets b5_system's M)
import b5_system as BS  # noqa: E402
import n0_held as NH  # noqa: E402

M = BN.M
ODD, EVEN, COMPS = BN.ODD, BN.EVEN, BN.COMPS
DELTA = dict(P=1.0, F=200.0, C=10.0, v=20.0)      # delta_ref of B5(1) (proof/B5_inner.md 5), valid at M = 3 (delta_Phi = 181.4)
IDX = {c: i for i, c in enumerate(COMPS)}
w = BN.omega()
inner = BN.Inner()
npm = BN.NP(w)


def inorm(A):
    return float(np.max(np.sum(np.abs(A), axis=1)))


# ----------------------------------------------------------------------------------------------------------------------
def sector_data(Z, kappa, nr=8, na=13):
    """the sampled sups gamma[(row, col)] over the sector |z| <= Z, the forcing and B5's matrix L at Z"""
    gam = BN.coeff_sups(inner, npm, w, Z, kappa, nr, na)
    if MUT == "loopsign":                                   # MUTATION: the Phi <- P and Phi <- C entries dropped
        gam = {k: (0.0 if k[0][0] == "F" and k[1][0] in "PC" else v) for k, v in gam.items()}
    L, _ = BN.assemble(gam, Z, kappa)
    fo = NH.sampled_forcing(inner, w, Z, kappa, nr, na)
    return gam, L, fo


def start_x(Z0, kappa, gam, L, fo):
    """B5(1)'s super-solution x at the working radius Z0 (the ray start): x = (I - L)^-1 (F + delta)"""
    F = NH.rhs_vectors(Z0, kappa, fo, DELTA)
    b = np.array([F[c] + DELTA.get(c[0], 0.0) for c in COMPS])
    rho = float(max(abs(np.linalg.eigvals(L))))
    x = np.linalg.solve(np.eye(len(COMPS)) - L, b) if rho < 1 else None
    return x, rho


# ----------------------------------------------------------------------------------------------------------------------
RP = {1: 0.141, 3: 0.110}            # lemma S's r_p (B_chain 17.1; J1_lemma cap at M = 3, lemma6_sector_M.py --M=3 --rp=0.110): U0 = sqrt(2)/rp^2


def domain_ratio(t, z0, kappa, c, n=400):
    """max over gamma' of U0 |z| / (cos(theta) + sin(theta)), theta = arg z: the path lies in lemma S's domain D iff it is <= 1
    (B_chain 17.6: D = {0 <= theta <= pi, U0 rho <= cos theta + sin theta})"""
    U0 = math.sqrt(2) / RP[M] ** 2
    al = math.pi / 2 + kappa
    r1 = t * math.exp(-c * al)
    r = np.geomspace(z0, r1, n)
    th = np.linspace(al, 0.0, n)
    rho = t * np.exp(-c * th)
    ratio = np.concatenate([U0 * r / (math.cos(al) + math.sin(al)), U0 * rho / (np.cos(th) + np.sin(th))])
    return float(ratio.max()), float(U0 * t)


def pick_c(t, z0, kappa, rmax=0.95):
    """the smallest c (a gentler spiral costs less fast-mode growth near the real end) with the path inside D up to rmax, or up to 0.99
    of the endpoint's own ratio when that is larger"""
    for c in np.geomspace(0.01, 2.0, 80):
        mx, end = domain_ratio(t, z0, kappa, float(c))
        if mx <= max(rmax, end * (1 + 1e-9)):
            return float(c)
    return None


def make_path(t, z0, kappa, c, nray=500, nspi=2500):
    """gamma': ray from z0 to r1 at arg alpha, then the spiral rho = t exp(-c theta); points, arclength weights, sin(phi)"""
    al = math.pi / 2 + kappa
    r1 = t * math.exp(-c * al)
    r = np.geomspace(z0, r1, nray)
    zr = r * np.exp(1j * al)
    th = np.linspace(al, 0.0, nspi)[1:]
    zs = t * np.exp(-c * th) * np.exp(1j * th)
    z = np.concatenate([zr, zs])
    s = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(z)))])
    sphi = np.concatenate([np.ones(nray), np.full(nspi - 1, c / math.sqrt(1 + c * c))])
    return z, s, sphi


def kernel_row(z, i):
    """|K(s_i, s_j)| for j <= i: exp((Re(1/z_j) - Re(1/z_i))/2), the fast mode of W_Phi' = W_Phi/(2 z^2)"""
    h = (1 / z).real
    if MUT == "fastsign":                                   # MUTATION: the fast term's sign flipped
        return np.exp(-(h[: i + 1] - h[i]) / 2)
    if MUT == "nokernel":                                   # MUTATION: no damping
        return np.ones(i + 1)
    return np.exp((h[: i + 1] - h[i]) / 2)


def blocks_of(gam):
    def mat(rt, ct, rows, cols):
        return np.array([[gam.get(((rt, a), (ct, b)), 0.0) for b in cols] for a in rows])
    return dict(FP=mat("F", "P", ODD, ODD), FF=mat("F", "F", ODD, ODD), FC=mat("F", "C", ODD, EVEN),
                CP=mat("C", "P", EVEN, ODD), CC=mat("C", "C", EVEN, EVEN), Cv=mat("C", "v", EVEN, EVEN))


def volterra(z, s, sphi, g, xs, fo, forcing=True, hom=False):
    """march the majorant; xs: start x per component (COMPS order); returns x(s_i) as an array (N, ncomp)"""
    N = len(z)
    nP, nC = len(ODD), len(EVEN)
    absz = np.abs(z)
    X = np.zeros((N, len(COMPS)))
    iP = [IDX[("P", m)] for m in ODD]
    iF = [IDX[("F", m)] for m in ODD]
    iC = [IDX[("C", k)] for k in EVEN]
    iv = [IDX[("v", k)] for k in EVEN]
    xv0 = xs[iv]
    X[0] = xs
    RPhi = fo["R_phi"] if forcing else 0.0
    RC = fo["R_C"] if forcing else 0.0
    TF = fo["T_F"] if forcing else 0.0
    ds = np.diff(s)
    for i in range(1, N):
        Kr = kernel_row(z, i)
        wj = np.zeros(i + 1)
        wj[:i] += ds[:i] / 2
        wj[1:] += ds[:i] / 2
        # slow rows from earlier points (the point i itself enters through x(i) = x(i-1) predictor, corrected once)
        for it in range(2):
            Xi = X[: i + 1].copy()
            if it == 0:
                Xi[i] = X[i - 1]
            else:
                Xi[i] = X[i]
            xP = Xi[:, iP]
            xF = Xi[:, iF]
            xC = Xi[:, iC]
            xV = Xi[:, iv]
            # x_P
            new = np.zeros(len(COMPS))
            new[iP] = xs[iP] + 0.5 * (wj @ xF)
            # x_Phi
            kw = Kr * wj
            slow = (kw / absz[: i + 1]) @ (xP @ g["FP"].T + xC @ g["FC"].T)
            diag = kw @ (xF @ g["FF"].T)
            frc = RPhi * np.sum(kw / absz[: i + 1])
            new[iF] = (xs[iF] * Kr[0] * absz[0] + (slow + diag + frc)) / absz[i] if not hom else (xs[iF] * Kr[0] * absz[0] + slow + diag) / absz[i]
            # x_C
            new[iC] = xs[iC] + wj @ (xP @ g["CP"].T + xC @ g["CC"].T + xV @ g["Cv"].T) + RC * s[i]
            new[iv] = xv0 + 2 * TF / sphi[i]
            X[i] = new
    return X


def plain_exponent(g, z, s, kernel_gain):
    """E_plain: the Perron root of the per-length (P, C) loop matrix times the path length"""
    nP, nC = len(ODD), len(EVEN)
    R = np.zeros((nP + nC, nP + nC))
    R[:nP, :nP] = 0.5 * kernel_gain * g["FP"]
    R[:nP, nP:] = 0.5 * kernel_gain * g["FC"]
    R[nP:, :nP] = g["CP"]
    R[nP:, nP:] = g["CC"]
    rho = float(max(abs(np.linalg.eigvals(R))))
    return rho, rho * float(s[-1])


def run_target(t, z0, kappa, c, forcing=True, verbose=True, delta=None):
    """delta = (delta_Phi, delta_C, delta_vt): start from the leading data of n0_flow.py (x_Phi = delta_Phi, x_P = delta_Phi z0/2,
    x_C = delta_C + R_C z0, x_v = delta_vt) instead of B5(1)'s super-solution at z0 (the comparison with the exact-flow bound)"""
    Z = t
    gam, L, fo = sector_data(Z, kappa)
    g = blocks_of(gam)
    Z0 = z0 / math.cos(kappa)
    gam0, L0, fo0 = sector_data(Z0, kappa)
    if delta is None:
        xs_, rho0 = start_x(Z0, kappa, gam0, L0, fo0)
    else:
        rho0 = float("nan")
        xs_ = np.zeros(len(COMPS))
        for c_ in COMPS:
            xs_[IDX[c_]] = {"P": delta[0] * z0 / 2, "F": delta[0], "C": delta[1] + fo["R_C"] * z0, "v": delta[2]}[c_[0]]
    if c is None:
        c = pick_c(t, z0, kappa)
    dmax, dend = domain_ratio(t, z0, kappa, c)
    z, s, sphi = make_path(t, z0, kappa, c)
    if xs_ is None:
        return dict(t=t, ok=False, why=f"B5(1) has no super-solution at Z0 = {Z0:.5f} (Perron root {rho0:.3f})")
    xv = volterra(z, s, sphi, g, xs_, fo, forcing=True)
    ones = np.ones(len(COMPS))
    xh = volterra(z, s, sphi, g, ones, fo, forcing=False, hom=True)
    # kernel gain on the ray, the largest over the path: sup_i (1/|z_i|) int |K(i, j)| ds_j / |z_j| (the f_1 of B5 on the path)
    absz = np.abs(z)
    gain = 0.0
    for i in range(0, len(z), 40):
        Kr = kernel_row(z, i)
        ds_ = np.diff(s[: i + 1]) if i else np.array([])
        if i:
            gain = max(gain, float(np.sum(0.5 * (Kr[:-1] / absz[:i] + Kr[1:] / absz[1: i + 1]) * ds_) / absz[i]))
    rho_r, Ep = plain_exponent(g, z, s, gain)
    iF = [IDX[("F", m)] for m in ODD]
    out = dict(t=t, ok=True, c=c, domain_ratio=dmax, domain_end=dend, Z0=Z0, rho_L0=rho0, rho_Lt=float(max(abs(np.linalg.eigvals(L)))), forcing=fo, length=float(s[-1]),
               x_start=dict(P=float(max(xs_[IDX[("P", m)]] for m in ODD)), F=float(max(xs_[iF])),
                            C=float(max(xs_[IDX[("C", k)]] for k in EVEN)), v=float(max(xs_[IDX[("v", k)]] for k in EVEN))),
               x_end=dict(P=float(max(xv[-1, IDX[("P", m)]] for m in ODD)), F=float(max(xv[-1, iF])),
                          C=float(max(xv[-1, IDX[("C", k)]] for k in EVEN)), v=float(max(xv[-1, IDX[("v", k)]] for k in EVEN))),
               x_Phi_sum=float(np.sum(xv[-1, iF])), E_vol=float(math.log(np.max(xh[-1, : -len(EVEN)]))),
               E_vol_comp=dict(P=float(np.max(xh[-1, [IDX[("P", m)] for m in ODD]])), F=float(np.max(xh[-1, iF])),
                               C=float(np.max(xh[-1, [IDX[("C", k)] for k in EVEN]]))),
               kernel_gain=gain, rho_R=rho_r, E_plain=Ep, x_env_Phi=float(np.max(xv[:, iF])))
    if verbose:
        print(f"target {t}: spiral c = {c:.4f}, path in D: U0 |z|/(cos + sin) <= {dmax:.4f} (end {dend:.4f}), Z0 = {Z0:.5f} (Perron L at Z0 {rho0:.3f}, at t {out['rho_Lt']:.3f}), forcing R_Phi {fo['R_phi']:.1f} "
              f"R_C {fo['R_C']:.2f} T_F {fo['T_F']:.2f}, path length {out['length']:.5f}")
        print(f"   x at z0 {out['x_start']}  ->  x at target {out['x_end']}; sum x_Phi {out['x_Phi_sum']:.4g}")
        print(f"   growth of the loops, homogeneous: E_vol = ln {max(out['E_vol_comp'].values()):.4g} = {out['E_vol']:.3f}; "
              f"plain: rho(R) = {rho_r:.1f}/length, kernel gain {gain:.2f}, E_plain = {Ep:.3f}")
    return out



# ----------------------------------------------------------------------------------------------------------------------
# the real axis: the label bound of j1_h2.py with this M's V, Lambda
def zg0(z, Y):
    r = npm.rhs0(z, Y)
    return {c: (z * r[c] if c[0] == "F" else r[c]) for c in r if c[0] != "P"}


def real_state(z):
    Y, _ = BN.state_in(inner, z, w)
    return Y


def jac_blocks(z, h=1e-6):
    Y = real_state(z)
    out = {}
    for tgt in ("F", "C"):
        rows = [c for c in COMPS if c[0] == tgt]
        for src in ("P", "F", "C"):
            cols = [c for c in COMPS if c[0] == src]
            B = np.zeros((len(rows), len(cols)), complex)
            for j, cj in enumerate(cols):
                Yp, Ym = dict(Y), dict(Y)
                Yp[cj] += h
                Ym[cj] -= h
                fp, fm = zg0(z, Yp), zg0(z, Ym)
                for i, ci in enumerate(rows):
                    B[i, j] = (fp[ci] - fm[ci]) / (2 * h)
            out[(tgt, src)] = B
    return out


def label_setup():
    JF = [jac_blocks(z)[("F", "F")] for z in (1e-5, 2e-5)]
    G = 2 * JF[0] - JF[1]
    lam, V = np.linalg.eig(G)
    V = V / np.linalg.norm(V, axis=0)
    Vi = np.linalg.inv(V)
    return G, lam, V, Vi


def g_point(z, S):
    """the pieces of g at the real point z (lemma L, B_chain 2.3), with the z^(Re lam_j - Re lam_i) scaling of z^-Lambda M z^Lambda"""
    G, lam, V, Vi = S
    B = jac_blocks(z)
    mu = lam.real
    sc = z ** (mu[None, :] - mu[:, None])
    gF = float(np.max(np.sum(np.abs(Vi @ ((B[("F", "F")] - G) / z) @ V) * sc, axis=1)))
    gP = float(np.max(np.sum(np.abs(Vi @ B[("F", "P")] @ V) * sc, axis=1)))
    gC = inorm(Vi @ B[("F", "C")])
    kP = inorm(B[("C", "P")] @ V)
    kC = inorm(B[("C", "C")])
    return gF, gP, gC, kP, kC


def g_integral(lo, hi, S, npts=60, vals=None):
    """int_lo^hi g(t) dt, g = (gF + gP) + 2 gC kP e^(kC t) t^(2 - delta), per point, trapezoid on a geometric grid"""
    G, lam, V, Vi = S
    delta = float(lam.real.max() - lam.real.min())
    zz = np.geomspace(lo, hi, npts)
    v = np.array([g_point(z, S) for z in zz])
    kCm = v[:, 4].max()
    gt = v[:, 0] + v[:, 1] + 2 * v[:, 2] * v[:, 3] * np.exp(kCm * zz) * zz ** (2 - delta)
    return float(np.trapezoid(gt, zz)), zz, v, gt


def bridge_from(t0, xs0, fo, u, S, zgrid, forced=True):
    """x(z) for z in zgrid (t0 <= z <= u) by the label bound from the anchor t0 with the amplitudes xs0 (dict P, F, C, v, per unit eps)"""
    G, lam, V, Vi = S
    nV, nVi = inorm(V), inorm(Vi)
    mu_lo, mu_hi = float(lam.real.min()), float(lam.real.max())
    delta = mu_hi - mu_lo
    RPhi, RC, TF = fo["R_phi"], fo["R_C"], fo["T_F"]
    zz = np.geomspace(t0, u, 25)
    v = np.array([g_point(z, S) for z in zz])
    gF, gP, gC, kP, kC = v.max(axis=0)
    out = []
    for z in zgrid:
        # int g over [t0, z]: the sups times the length (as j1_h2.py), the C part with its own power
        Gz = (gF + gP) * (z - t0) + 2 * gC * kP * math.exp(kC * u) * (z ** (3 - delta) - t0 ** (3 - delta)) / (3 - delta)
        A0 = math.exp(1 / (2 * t0)) * nVi * t0 ** (-mu_hi) * xs0["F"] * t0
        Wth = xs0["v"] + 2 * TF
        SC = math.exp(kC * u) * (xs0["C"] + (z - t0) * (RC + kP * nVi * xs0["P"] + 1.5 * Wth))
        Fm = nVi * RPhi + gP * nVi * xs0["P"] + gC * SC
        D = (z - t0) * t0 ** (-mu_hi - 1) * math.exp(1 / (2 * t0)) * Fm if forced else 0.0
        AW = (A0 + D) * math.exp(Gz)
        eU = math.exp(-1 / (2 * z))
        xF = nV * z ** (mu_lo - 1) * eU * AW
        fbP = nV * z ** (mu_lo + 1) * eU * AW
        xP = xs0["P"] + fbP
        xC = SC + math.exp(kC * u) * (z - t0) * kP * nVi * fbP
        out.append(dict(z=float(z), P=xP, F=xF, C=xC, v=xs0["v"] + 2 * TF, G=Gz))
    return out


RAW = os.path.join(OPTS.get("raw", os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw")), "I364-sprite")
REC1 = dict(intg=0.342837400712827, s0=0.008502494753217885, u=0.00919681, R=(110.61942887306213, 3.4462244510650635, 4.264433782547712),
            x_b5=dict(P=1510.8156038813443, F=339088.7286115065, C=48.567566980974, v=29.327980877919067),
            x_new=dict(P=9839.716537230197, F=98472115.43684357, C=76.95962962015054, v=37.85684844301449),
            start_cert=dict(P=7.475, F=5702.5, C=10.738, v=27.297), root_cert=0.4116759)


def actual_z1(Mv, u):
    """n0_inner.py's actual |Z1| at u* from the raw-data repository (P, Phi/u*, C), or None"""
    name = {1: "inner_M1_u0.0092.json"}.get(Mv) if abs(u - 0.0092) < 1e-12 else f"inner_M{Mv}_u{u:g}.json"
    for d in (RAW, os.path.join(RAW, "lcj", "inner")):
        p = os.path.join(d, name)
        if os.path.exists(p):
            r = json.load(open(p))["rows"][0]
            Z = [complex(*v) for v in r["Z1"]]
            nP, nC = len(ODD), len(EVEN)
            return dict(P=max(abs(v) for v in Z[:nP]), F=max(abs(v) for v in Z[nP:2 * nP]) / u, C=max(abs(v) for v in Z[2 * nP:2 * nP + nC]))
    return None


def cmd_check():
    bad = []
    S = label_setup()
    G, lam, V, Vi = S
    print(f"M = {M}: G = J_F(0) eigenvalues {np.round(lam, 4)}, |V||V^-1| = {inorm(V) * inorm(Vi):.4f}")
    if M == 1:
        u = REC1["u"]
        zz = np.geomspace(2e-4, u, 80)
        ig, _, v, gt = g_integral(2e-4, u, S, 80)
        ig += gt[0] * 2e-4
        print(f"int g over (0, u*] = {ig:.4f} (record {REC1['intg']:.4f}, an enclosure over cells: mine must be below, within 1%)")
        if not (0.99 * REC1["intg"] <= ig <= REC1["intg"] + 1e-9):
            bad.append("int g")
        br = bridge_from(REC1["s0"], REC1["x_b5"], dict(R_phi=REC1["R"][0], R_C=REC1["R"][1], T_F=REC1["R"][2]), u, S, [u])[0]
        for k in "PFC":
            r = br[k] / REC1["x_new"][k]
            print(f"   bridge s0 -> u*: x_{k} = {br[k]:.5g}, record {REC1['x_new'][k]:.5g}, ratio {r:.4f}")
            if not (0.97 <= r <= 1.0001):
                bad.append(f"bridge x_{k}")
        Z0 = 0.0020936
        gam0, L0, fo0 = sector_data(Z0, 0.3)
        x0, rho0 = start_x(Z0, 0.3, gam0, L0, fo0)
        xs_ = dict(P=max(x0[IDX[("P", m)]] for m in ODD), F=max(x0[IDX[("F", m)]] for m in ODD), C=max(x0[IDX[("C", k)]] for k in EVEN),
                   v=max(x0[IDX[("v", k)]] for k in EVEN))
        print(f"   B5(1) at Z = {Z0}: Perron root {rho0:.4f} (certified {REC1['root_cert']:.4f}); x {({k: round(v, 3) for k, v in xs_.items()})} "
              f"(certified {REC1['start_cert']})")
        if abs(rho0 - REC1["root_cert"]) > 0.01 * REC1["root_cert"] or not all(0.8 <= xs_[k] / REC1["start_cert"][k] <= 1.0001 for k in xs_):
            bad.append("B5 start")
    # the path bound against the actual Z1 at a stored u*
    for Mv, u in ((1, 0.0092), (3, 0.0081)) if M in (1, 3) else ():
        if Mv != M:
            continue
        act = actual_z1(Mv, u)
        if act is None:
            bad.append(f"no stored actual Z1 for M = {Mv}, u* = {u} under {RAW}: give the raw-data clone with --raw=DIR")
            act = {}
        r = run_target(u, 0.002, 0.3, 0.03 if (M == 1 or MUT == "c003") else None, verbose=False)   # --mut=c003: c = 0.03 at M = 3 leaves D
        if r["domain_ratio"] > 1:
            bad.append(f"path leaves D (ratio {r['domain_ratio']:.3f})")
        print(f"   path bound at {u} against the actual |Z1| (n0_inner.py): x_end {({k: round(v, 4) for k, v in r['x_end'].items() if k in 'PFC'})}, "
              f"actual {({k: round(v, 4) for k, v in act.items()})}")
        if not all(r["x_end"][k] >= act[k] for k in act):
            bad.append("x < actual")
        ref = {1: 9.384, 3: None}[Mv]
        if ref is not None and abs(r["E_vol"] - ref) > 0.05 * ref:
            bad.append(f"E_vol {r['E_vol']:.3f} vs {ref}")
        print(f"   E_vol = {r['E_vol']:.3f}" + (f" (this code's first M = 1 run: {ref})" if ref else ""))
    print("=> " + ("all checks pass" if not bad else "FAILED: " + ", ".join(bad)))
    return 1 if bad else 0

def cmd_table():
    """the path bound at a grid of real targets t (x at the target per block, max over harmonics) -> --json"""
    lo, hi, n = float(OPTS.get("lo", "0.0027")), float(OPTS.get("hi", "0.00855")), int(OPTS.get("n", "24"))
    z0, kappa, c = float(OPTS.get("z0", "0.002")), float(OPTS.get("kappa", "0.3")), (None if OPTS.get("c", "auto") == "auto" else float(OPTS["c"]))
    rows = []
    for t in np.linspace(lo, hi, n):
        r = run_target(float(t), z0, kappa, c, verbose=False)
        print(f"t = {t:.5f}: x_end {({k: float(f'{v:.4g}') for k, v in r['x_end'].items()})}, E_vol {r['E_vol']:.2f}", flush=True)
        rows.append(r)
    json.dump(dict(M=M, z0=z0, kappa=kappa, c=c, rows=rows), open(OPTS["json"], "w"), indent=1)
    return 0


def b5_anchor(Zb, kappa):
    gam, L, fo = sector_data(Zb, kappa)
    fo = {k: v * float(OPTS.get("fscale", "1")) for k, v in fo.items()}
    x, rho = start_x(Zb, kappa, gam, L, fo)
    if x is None:
        return None
    xs = dict(P=max(x[IDX[("P", m)]] for m in ODD), F=max(x[IDX[("F", m)]] for m in ODD), C=max(x[IDX[("C", k)]] for k in EVEN),
              v=max(x[IDX[("v", k)]] for k in EVEN))
    return dict(Z=Zb, s0=Zb * math.cos(kappa), x=xs, rho=rho)


def interp_x(table, t):
    ts = np.array([r["t"] for r in table])
    out = {}
    for k in "PFCv":
        out[k] = float(np.exp(np.interp(t, ts, [math.log(r["x_end"][k]) for r in table])))
    return out


def cmd_bridge():
    tab = json.load(open(OPTS["table"]))
    rows = tab["rows"]
    kappa = tab["kappa"]
    u = float(OPTS.get("u", "0.00855"))
    pad = float(OPTS.get("pad", "5e-8"))
    S = label_setup()
    fo = sector_data(u, kappa)[2]
    fs = float(OPTS.get("fscale", "1"))       # certified forcing over the sampled one (B3_scope 13: 2.514 at M = 1)
    fo = {k: v * fs for k, v in fo.items()}
    Zs = [float(v) for v in OPTS.get("Zb5", "0.0020,0.0024,0.0026,0.0027").split(",")]
    anchors = [a for a in (b5_anchor(Zb, kappa) for Zb in Zs) if a is not None]
    print(f"M = {M}, u* = {u}, pad = {pad:g}; forcing at Z = u*: {({k: round(v, 3) for k, v in fo.items()})}")
    for a in anchors:
        print(f"   B5(1) anchor Z = {a['Z']}: s0 = {a['s0']:.5f}, Perron root {a['rho']:.3f}, x {({k: float(f'{v:.4g}') for k, v in a['x'].items()})}")
    res = []
    for lnn in [float(v) for v in OPTS.get("lnn", "82,89,100").split(",")]:
        eps = math.exp(-lnn)
        best = None
        for a in anchors:
            t0, xs0, targets = a["s0"], a["x"], []
            ok = True
            while True:
                zgrid = np.geomspace(t0, u, 80)[1:]
                br = bridge_from(t0, xs0, fo, u, S, zgrid)
                fail = [b for b in br if max(b["P"], b["F"], b["C"], b["v"]) * eps / b["z"] > pad]
                if not fail:
                    break
                zf = fail[0]["z"]
                good = [b["z"] for b in br if b["z"] < zf]
                if not good or good[-1] <= t0 * 1.0005:
                    ok = False
                    break
                t_next = good[-1] * 0.995
                x_next = interp_x(rows, min(max(t_next, rows[0]["t"]), rows[-1]["t"]))
                if t_next < rows[0]["t"]:
                    ok = False
                    break
                if max(x_next.values()) * eps / t_next > pad:
                    ok = False
                    break
                targets.append(dict(t=t_next, x=x_next))
                t0, xs0 = t_next, x_next
                if len(targets) > 12:
                    ok = False
                    break
            if ok and (best is None or len(targets) < len(best[1])):
                best = (a, targets)
        if best is None:
            print(f"ln n = {lnn}: does not close (no anchor works)")
            res.append(dict(lnn=lnn, closes=False))
            continue
        a, targets = best
        print(f"ln n = {lnn}: closes with {len(targets)} targets from the anchor Z = {a['Z']} (s0 = {a['s0']:.5f}): "
              + ", ".join(f"{t['t']:.5f}" for t in targets) + f", then the bridge to u* = {u}")
        res.append(dict(lnn=lnn, closes=True, anchor=a["Z"], targets=[t["t"] for t in targets]))
    if "json" in OPTS:
        json.dump(dict(M=M, u=u, pad=pad, rows=res), open(OPTS["json"], "w"), indent=1)
    return 0 if all(r["closes"] for r in res) else 1

def cmd_g():
    """H5's Groenwall value: G(u) = int_0^u g, e^G - 1, and the largest u with e^G - 1 + d e^G < 1 (d = 1.8e-8 of M = 1's slow data)"""
    S = label_setup()
    lam = S[1]
    print(f"M = {M}: eigenvalues of G {np.round(lam, 4)}, delta = {lam.real.max() - lam.real.min():.4f}, |V||V^-1| = {inorm(S[2]) * inorm(S[3]):.4f}")
    lo = 2e-4
    top = float(OPTS.get("top", "0.0092"))
    zz = np.geomspace(lo, top, int(OPTS.get("npts", "70")))
    v = np.array([g_point(z, S) for z in zz])
    delta = float(lam.real.max() - lam.real.min())
    kCm = v[:, 4].max()
    gt = v[:, 0] + v[:, 1] + 2 * v[:, 2] * v[:, 3] * np.exp(kCm * zz) * zz ** (2 - delta)
    cum = np.concatenate([[gt[0] * lo], gt[0] * lo + np.cumsum(0.5 * (gt[1:] + gt[:-1]) * np.diff(zz))])
    print(f"sups over (0, {top}]: gF {v[:, 0].max():.2f} gP {v[:, 1].max():.2f} gC {v[:, 2].max():.2f} kP {v[:, 3].max():.3f} kC {v[:, 4].max():.3f}")
    d = 1.8e-8
    ustar_cross = None
    rows = []
    for u in [float(x) for x in OPTS.get("us", "0.0045,0.006,0.0072,0.0081,0.00855,0.0092").split(",")]:
        if u > top:
            continue
        Gu = float(np.interp(u, zz, cum))
        r = math.exp(Gu) - 1 + d * math.exp(Gu)
        rows.append(dict(u=u, G=Gu, eG1=math.exp(Gu) - 1, r=r))
        print(f"   u* = {u}: int g = {Gu:.4f}, e^G - 1 = {math.exp(Gu) - 1:.4f}, r_tot (d = {d}) = {r:.4f}")
    Gc = math.log(2 / (1 + d))
    if cum[-1] > Gc:
        ustar_cross = float(np.interp(Gc, cum, zz))
        print(f"   e^G - 1 + d e^G = 1 at u* = {ustar_cross:.6f} (G = {Gc:.4f})")
    else:
        print(f"   G stays below ln 2 up to {top}")
    if "cells" in OPTS:
        for u in [float(x) for x in OPTS["cells"].split(",")]:
            ci = cell_integral(u, S)
            print(f"   upper sum over 60 cells of (0, {u}]: int g = {ci:.6f}, e^G - 1 = {math.exp(ci) - 1:.4f}")
            rows.append(dict(u=u, G_cells=ci))
    if "json" in OPTS:
        json.dump(dict(M=M, rows=rows, ustar_cross=ustar_cross, sups=v.max(axis=0).tolist(), delta=delta), open(OPTS["json"], "w"), indent=1)
    return 0

def cell_integral(u, S, ncell=60, sub=3):
    """int_0^u g with the sups of every coefficient taken per cell (B_chain 2.3: 60 uniform cells of (0, u]), sampled at sub + 1 points
    of each cell: the upper Riemann sum of the record's form, to compare with b5_labelflow_path_u0.00919681.json's 0.342837"""
    G, lam, V, Vi = S
    delta = float(lam.real.max() - lam.real.min())
    edges = np.linspace(0.0, u, ncell + 1)
    tot = 0.0
    kCall = 0.0
    cells = []
    for i in range(ncell):
        zs = [max(edges[i] + (edges[i + 1] - edges[i]) * k / sub, 1e-6) for k in range(sub + 1)]
        v = np.array([g_point(z, S) for z in zs])
        cells.append((edges[i], edges[i + 1], v.max(axis=0)))
        kCall = max(kCall, v[:, 4].max())
    for a, b, (gF, gP, gC, kP, kC) in cells:
        tot += (gF + gP) * (b - a) + 2 * gC * kP * math.exp(kCall * b) * (b ** (3 - delta) - a ** (3 - delta)) / (3 - delta)
    return tot

def cmd_flowcmp():
    """the path bound from n0_flow.py's start data (z0 = 0.0005, the leading data of M = 3) against n0_flow.py's sup-mode flow bound"""
    t = float(OPTS.get("t", "0.0081"))
    r = run_target(t, float(OPTS.get("z0", "0.0005")), 0.3, (None if OPTS.get("c", "auto") == "auto" else float(OPTS["c"])), delta=(181.395, 3.727, 7.455))
    print(f"   sum x_Phi = {r['x_Phi_sum']:.4g}  (n0_flow.py sup mode at M = 3, u* = 0.0081, z0 = 0.0005: x_sum 16340.3, true mode 4758.7)")
    return 0 if r["x_Phi_sum"] >= 16340.3 else 1


def cmd_path():
    ts = [float(v) for v in OPTS.get("targets", "0.0045,0.006,0.0072,0.00855").split(",")]
    z0, kappa, c = float(OPTS.get("z0", "0.002")), float(OPTS.get("kappa", "0.3")), (None if OPTS.get("c", "auto") == "auto" else float(OPTS["c"]))
    res = [run_target(t, z0, kappa, c) for t in ts]
    if "json" in OPTS:
        json.dump(dict(M=M, z0=z0, kappa=kappa, c=c, rows=res), open(OPTS["json"], "w"), indent=1)
    return 0 if all(r["ok"] for r in res) else 1


if __name__ == "__main__":
    sys.exit({"path": cmd_path, "check": cmd_check, "table": cmd_table, "bridge": cmd_bridge, "g": cmd_g, "flowcmp": cmd_flowcmp}[CMD]())
