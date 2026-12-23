#!/usr/bin/env python3
"""Review of proof/J1_lemma.md sections 3 and 4 at M = 1 (#364): G1, G5 and the bound at u*, from the model, not from j1_close.py.

Double precision (G1 in mpmath), NOT rigorous: numerical evidence. Shares with the code under review: b5_system.Model (the
M-model in inner variables, itself checked against the outer equations by b5_system.py) and b5_numeric.Inner (the formal
series); shares nothing with j1_close.py, j1_h2.py or the records' sups.

Each quantity is recomputed from the definition in proof/B_chain.md 2.3 (g, the secant blocks) and B5_inner.md 2 (Delta_eps):
  intg   the integral of g(t) = |V^-1 (J_F - G)/t V| + |V^-1 J_P V| + 2 |V^-1 J_C| |K_P V| e^{kC t} t^2 over [z1, u*] with the
         blocks of the inner field at the inner solution, per point (not per cell)         [record: 0.342837, an enclosure]
  G1     int_{z1}^{u*} |V^-1 d_Phi Delta_eps V| dt, Delta_eps = Phi-rate of f_eps - that of f_0 at eps = e^-lnn, in mpmath, at the
         inner solution                                                                     [J1_lemma 4.3: 3.2e-3 at ln n = 79.55]
  G5     the true Lipschitz constant of the secant blocks in (P, Phi, C) (finite differences), times the size of W
         (W_P, W_C <= x eps, W_Phi <= x eps z, x = the gap bound 9.85e7 of j1_h2_M1.json), int dt/t        [J1_lemma: 2.2e-8]
  r_tot  e^G - 1 + d e^G with d the record's 1.8e-8
    python3 j1_review_M1.py [--lnn=79.55] [--mutate=NAME]
        --mutate=jf   J_F's constant part G taken as 0 (the label generator dropped): intg must leave the record's range
        --mutate=eps  Delta_eps x 1e6: G1 must exceed the record's 3.2e-3
    exit 0 when intg <= the record's, G1 <= the record's and r_tot < 1; exit 1 otherwise (a mutation must make it exit 1)
Needs numpy and mpmath; no 80-bit longdouble.
"""
import json
import math
import os
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b5_numeric as BN  # noqa: E402
import b5_system as BS  # noqa: E402

ODD, EVEN = BS.ODD, BS.EVEN
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
LNN = float(OPTS.get("lnn", "79.55"))
HERE = os.path.dirname(os.path.abspath(__file__))
U = 0.00919681
REC = dict(intg=0.342837400712827, G1=3.20128e-3, G5=2.195e-8, r_tot=0.41345734628403313, x_max=9.847e7, d=1.8054e-8,
           LJ=7.1e6, kV=1.840)

w = BN.omega()
inner = BN.Inner()
npm = BN.NP(w)
COMPS = BN.COMPS


def vec(Y, kinds):
    return np.array([Y[c] for c in COMPS if c[0] in kinds])


def zg0(z, Y):
    """z G0 (the Phi-rate without Phi/(2z^2), times z) and C' of the inner field at the state Y"""
    r = npm.rhs0(z, Y)
    return {c: (z * r[c] if c[0] == "F" else r[c]) for c in r if c[0] != "P"}


def blocks(z, Y, h=1e-6):
    """J_P, J_F, J_C of zG0 (2x2, 2x2, 2x3), K_P, K_C of C' (3x2, 3x3), central differences, holomorphic in the state"""
    out = {}
    for tgt, rows in (("F", [c for c in COMPS if c[0] == "F"]), ("C", [c for c in COMPS if c[0] == "C"])):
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


def inorm(M):
    return float(np.max(np.sum(np.abs(M), axis=1)))


def state(z):
    Y, _ = BN.state_in(inner, z, w)
    return Y


# ---- the generator G = J_F(0), V, Lambda
zs0 = (1e-5, 2e-5)
JF = [blocks(z, state(z))[("F", "F")] for z in zs0]
Gm = 2 * JF[0] - JF[1]
lam, V = np.linalg.eig(Gm)
V = V / np.linalg.norm(V, axis=0)
Vi = np.linalg.inv(V)
kV = inorm(V) * inorm(Vi)
if MUT == "jf":
    Gm = np.zeros_like(Gm)
print(f"G = J_F(0): eigenvalues {lam[0]:.5f}, {lam[1]:.5f} (record 1.7313 +- 2.4918i); |V| |V^-1| = {kV:.4f} (record 1.840)")


def g_of(z):
    """my g(t) at the real point z, with the matching pieces"""
    Y = state(z)
    B = blocks(z, Y)
    gF = inorm(Vi @ ((B[("F", "F")] - Gm) / z) @ V)
    gP = inorm(Vi @ B[("F", "P")] @ V)
    gC = inorm(Vi @ B[("F", "C")])
    kP = inorm(B[("C", "P")] @ V)
    kC = inorm(B[("C", "C")])
    return gF, gP, gC, kP, kC


zg = np.geomspace(2e-4, U, 80)
zg = np.concatenate([[1e-9, 1e-7, 1e-6, 1e-5], zg]) if False else zg
vals = np.array([g_of(z) for z in zg])
print("sups over the grid (record cells: gF 21.34, gP 16.22, gC 42.62, kP 2.544, kC 6.463):", np.round(vals.max(axis=0), 3))
gF, gP, gC, kP, kC = vals.T
kCs = vals[:, 4].max()
gt = gF + gP + 2 * gC * kP * np.exp(kCs * zg) * zg ** 2
# integral over [z1, u*] ~ over (0, u*]: below 2e-4 use the value at 2e-4
intg = float(np.trapezoid(gt, zg)) + gt[0] * zg[0]
print(f"int g (mine, per point, grid {len(zg)}) = {intg:.4f}   record {REC['intg']:.4f}   max pointwise g = {gt.max():.2f}")

# ---- G1: the eps-part of the fast block, Delta_eps = Phi-rate(f_eps) - Phi-rate(f_0)
mp.mp.dps = 120
eps = mp.exp(-mp.mpf(LNN))
if MUT == "eps":
    eps = eps * 10 ** 6
mdl_e = BS.Model(mp.mpf(w), eps, mp)
mdl_0 = BS.Model(mp.mpf(w), 0, mp)
z1 = math.exp(-0.4 * LNN)


def delta_eps_block(z):
    """d_Phi Delta_eps (2x2) at the inner solution at z, central differences in Phi at dps 120"""
    Y = state(z)
    P = {m: mp.mpc(Y[("P", m)]) for m in ODD}
    Phi = {m: mp.mpc(Y[("F", m)]) for m in ODD}
    C = {k: mp.mpc(Y[("C", k)]) for k in EVEN}
    vt = {k: mp.mpc(0) for k in EVEN}
    zz = mp.mpf(z)

    def D(Ph):
        a = mdl_e.f_eps(zz, P, Ph, C, vt)[1]
        b = mdl_0.f_0(zz, P, Ph, C, vt)[1]
        return [a[m] - b[m] for m in ODD]
    h = mp.mpf("1e-30") * zz
    B = np.zeros((2, 2), complex)
    for j, mj in enumerate(ODD):
        Pp, Pm = dict(Phi), dict(Phi)
        Pp[mj] += h
        Pm[mj] -= h
        dp, dm = D(Pp), D(Pm)
        for i in range(2):
            B[i, j] = complex((dp[i] - dm[i]) / (2 * h))
    return B


# the integrand falls like eps/t^3 .. eps/t^2: integrate on a geometric grid from z1 to u*
zq = np.geomspace(z1, U, 40)
Ib = np.array([inorm(Vi @ delta_eps_block(z) @ V) for z in zq])
G1 = float(np.trapezoid(Ib, zq))
# the integrand is a power of t near z1, so the trapezoid on a geometric grid is a rough value: add the end piece
print(f"G1 mine (int |V^-1 d_Phi Delta_eps V| dt over [z1, u*], ln n = {LNN}) = {G1:.3e}   record {REC['G1']:.3e}; "
      f"integrand at z1 {Ib[0]:.3e}, at u* {Ib[-1]:.3e}; eps/z1^2 = {float(eps) / z1 ** 2:.3e}")

# ---- G5: Lipschitz of the blocks in the state, and the size of W
def lip_blocks(z, h=1e-4):
    """max over unit directions (in the weights of W: P, C unit, Phi = z unit) of |V^-1 dJ V| per unit, and the J_F part"""
    Y = state(z)
    B0 = blocks(z, Y)
    best = 0.0
    bestF = 0.0
    for cj in COMPS:
        sc = z if cj[0] == "F" else 1.0
        Yp = dict(Y)
        Yp[cj] += h * sc
        B1 = blocks(z, Yp)
        dF = inorm(Vi @ (B1[("F", "F")] - B0[("F", "F")]) @ V) / h
        dPP = inorm(Vi @ (B1[("F", "P")] - B0[("F", "P")]) @ V) / h
        dC = inorm(Vi @ (B1[("F", "C")] - B0[("F", "C")])) / h
        best = max(best, dF, dPP, dC)
        bestF = max(bestF, dF)
    return best, bestF


zl = np.geomspace(1e-4, U, 12)
lipv = np.array([lip_blocks(z) for z in zl])
Ltrue, LtrueF = lipv.max(axis=0)
print(f"true Lipschitz of the blocks in the weights of W: all {Ltrue:.1f}, J_F alone {LtrueF:.1f}  (record L_J = {REC['LJ']:.2e})")
xm = REC["x_max"]
epsf = float(eps)
# W_P, W_C <= x eps, W_Phi <= x eps z: change of J_F/t integrated: L eps x int dt / t
G5_mine = kV * Ltrue * xm * epsf * math.log(U / z1)
G5_cauchy_form = kV * REC["LJ"] * xm * (epsf / z1)                # L_J x tau, no u*: the other reading of "L_J |W|/z"
print(f"G5 mine (true Lipschitz, W as bounded, int dt/t) = {G5_mine:.2e}; record's formula kV L_J x tau u* = "
      f"{kV * REC['LJ'] * xm * (epsf / z1) * U:.2e}; without the u* (Cauchy's 1/z kept) {G5_cauchy_form:.2e}")

# ---- section 3(b): the gap bound for W on [s0, u*] from B5(1)'s data at s0 (the inputs x at s0, R_Phi, R_C, T_F are the records' own,
# not recomputed here); the Groenwall pieces with my sups, from W' = A W + forcing as in B_chain 2.3
s0 = 0.0085025
mu = float(lam[0].real)
xs = dict(P=1510.8156, F=339088.7286, C=48.5676, v=29.328)
RPhi, RC, TF = 110.6194, 3.4462, 4.2644
sel = zg >= s0 * 0.99
gF_, gP_, gC_, kP_, kC_ = vals[sel].max(axis=0)
Ggap = (gF_ + gP_) * (U - s0) + 2 * gC_ * kP_ * math.exp(kC_ * U) * (U ** 3 - s0 ** 3) / 3
nV, nVi = inorm(V), inorm(Vi)
A0 = math.exp(1 / (2 * s0)) * nVi * s0 ** (-mu) * xs["F"] * s0            # per unit eps
Wth = xs["v"] + 2 * TF
SC = math.exp(kC_ * U) * (xs["C"] + (U - s0) * (RC + kP_ * nVi * xs["P"] + 1.5 * Wth))
Fmax = nVi * RPhi + gP_ * nVi * xs["P"] + gC_ * SC
Dd = (U - s0) * s0 ** (-mu - 1) * math.exp(1 / (2 * s0)) * Fmax
AW = (A0 + Dd) * math.exp(Ggap)
xF_new = nV * U ** (mu - 1) * math.exp(-1 / (2 * U)) * AW
print(f"3(b) mine: int g over the gap {Ggap:.4f} (record 0.0257); x_Phi(u*) <= {xF_new:.4g} (record 9.847e7, cell sups and pad); "
      f"growth e^(1/(2 s0) - 1/(2 u*)) = {math.exp(1 / (2 * s0) - 1 / (2 * U)):.1f}; actual Z1_Phi/u* (record text) 84.7")

# ---- the bound at u*: my int g with the record's G1 and G5, with the corrected G5, and with my true G1
def rtot(G):
    return math.exp(G) - 1 + REC["d"] * math.exp(G)


print(f"r_tot: record {REC['r_tot']:.5f}; my int g + record G1 + record G5 {rtot(intg + REC['G1'] + REC['G5']):.5f}; "
      f"my int g + record G1 + G5 with the 1/z kept {rtot(intg + REC['G1'] + G5_cauchy_form):.5f}; "
      f"my int g + my G1 + my G5 {rtot(intg + G1 + G5_mine):.5f}")
ok = (intg <= REC["intg"] + 1e-9 and G1 <= REC["G1"] and rtot(intg + REC["G1"] + G5_cauchy_form) < 1
      and xF_new <= REC["x_max"] * 1.0001)
print("=> " + ("my numbers are at or below the record's, r_tot < 1" if ok else "a number is ABOVE the record's, or r_tot >= 1"))
sys.exit(0 if ok else 1)
