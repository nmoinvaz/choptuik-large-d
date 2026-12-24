#!/usr/bin/env python3
"""trunc_review2_check.py: an independent check of proof/A_all_truncation2.md (Theorem T', review, #361 P6).

It imports nothing from conv.py, nk_*.py or trunc_*.py. The formulas are written here again from the lemmas of T (A_all_truncation.md) and my own derivation of the changes (the integral norm
<f>_a = sum_k |f_k|_a / (k + 1); C^ = exp(rho <E>_sigma / 2)); the exact maps are plain convolutions on arrays a[j, mu + H] (coefficients scaled by rho^j, n powers; the system of n powers is a
polynomial system, so every norm is exact for it and the lemmas hold for it). The center's file and the log are read from the raw-data repository (--center=, --log=).

Checks (exit 0 when every one passes, 1 otherwise):
  N  the center's weighted norms y, y1 = <Y>, e, e1 = <E> at sigma = 0, 0.3, 0.425, from exact integers (fixed point 2^-1100, the double-double file read exactly, Y^2 by Kronecker substitution in
     fmpz_poly, moduli in python-flint balls at 300 bits) against data/trunc_norms2.json: the file may not be below mine and may exceed it by at most 1e-8 relative (it counts the fixed-point rounding);
     and my own float64 norms of Y, E, c, Z (all powers) against data/trunc_norms.json norm0
  I  (I2): <fg> <= <f> |g| on random fields, with the weight e^(sigma |mu|) and powers; (I3) subadditive
  E  Lemma E': a scalar sharp case (E = a at power 0: |c| = C^ exactly; v with source C(t) g: equality), and 200 random cut systems: |c|_sigma, |c_M|_sigma <= C^
  V  Lemma V': |c - c_M|_psi <= a_c = rho C^ <E>, |W - W_M|_psi <= a_W, |Phi - Phi_M|_psi <= Theta' = 2 C^2 y (<E> + 1/rho), on random cut systems and planted ones (E at lost harmonics)
  N' Lemma N': at the point Y + t e on the circle |t| = tau e^(-sigma |mu|) the difference |w(t)|_psi <= Theta'(y + tau, <E> + <Y> tau + tau^2/2), and the column |K_M e - K e|_0 <= e^(-sigma (M + 1 - m))
     Theta'(...)/tau; planted: Y = 0, e at harmonic M, where Theta' at the center is 0 and w(t) is not
  D  Lemma D': |delta c|_0 <= (rho/2) C^_0 |Y|_0, |delta c|_sigma <= (rho/2) C^_sigma y_sigma, and the sum of the bound of T with these D_0, D_sigma, Omega_sigma against |K_M e|_0 at columns above m1
  K  the classes of columns of Theorem T' cover every (power, odd harmonic) once or more, with the logged classes read from the log (J, M_b, M2, N1 = J + 1)
  Z  Z_M, R_M, C_M, r_M at M = 135, 137, 201 and infinity from my own code against data/trunc_bounds2.csv at M = 135, 137, 155 (relative 1e-6; the file has no row at 201, mine is printed), every odd M to 4001 closes with rows that do not grow (float64 with the factor 1 + 1e-9, not balls)
  U  uniqueness radius r_big <= rho_b (the radius of Lemma C), the runs at M = 199, 259 of data/trunc_cut.csv against the ball of T' (necessary condition)
  H  how low (printed, not a check): the least M of this method when m0 may be below the log's M2 (D' does not use the matrices' columns)

    trunc_review2_check.py [--only=N,I,E,V,N',D,K,Z,U,H] [--center=FILE] [--log=FILE] [--csv=BOUNDS.csv] [--mutate=NAME]
--mutate=   (each must exit 1)
  k0        the integral norm with 1/k instead of 1/(k + 1)           intk     the integral norm with 1/(k + 2)
  noac      a_c = 0 (a_c halved is not a fault: the two sources of c - c_M split E)   noshift  Lemma N' at the center (no shift of the point)
  nopropD   C^_0 = 1 in D_0                                            hole     Lemma D' starts at m1 = 105, the table's columns at 103 are in no class
  dropy     y + tau replaced by y in the shifted Theta' of my Z rows  halfZ     the shift term y1 tau of the shifted <E> dropped in my Z rows
  cutshift  the ball of T' in U moved by 1e-13 in Delta
Needs no 80-bit np.longdouble."""
import csv
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpz_poly

HERE = os.path.dirname(os.path.abspath(__file__))
kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")
RAW = os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw", "I361-modes")
CENTER = kw.get("center", os.path.join(RAW, "center", "inf130.json")); LOG = kw.get("log", os.path.join(RAW, "single_D", "inf130.log"))
DATA = os.path.join(HERE, "data"); RHO = 41 / 1024; FIXED = (0.425, 1.0, 101, 0.425, 35)       # sigma, tau, m0, sigma_d, shift of the note's P
only = kw.get("only", "N,I,E,V,N',D,K,Z,U,H").split(","); T0 = time.time()


def say(ok, text): print(("ok   " if ok else "FAIL ") + text, flush=True); return ok


# ----- the exact maps (plain convolutions) -----
class Sys:
    """D = inf, F_M (M given) or F (M None): E = P(Y^2)/2, c = 1 + (1/2) int P(cE), W = P(cY), Z = B W, Phi = P(cZ); A = 1/(2j + 1 + i mu w), B: u^(j+1) -> 2(j + 1)/(rho (2j + 2 + i mu w)) u^j"""
    def __init__(s, n, H, M=None, rho=RHO, w=1.0):
        s.n, s.H, s.M, s.rho, s.w = n, H, M, rho, w; s.L1 = None if M is None else M + 1; s.mu = np.arange(-H, H + 1); s.j = np.arange(n)[:, None]

    def cut(s, a, L=None):
        L = s.L1 if L is None else L
        return a if L is None else a * (np.abs(s.mu) <= L)[None]

    def hc(s, a, b): return np.convolve(a, b)[s.H:3 * s.H + 1]

    def mul(s, a, b, L=None):
        out = np.zeros_like(a)
        for k in range(s.n):
            for l in range(k + 1):
                if a[l].any() and b[k - l].any(): out[k] += s.hc(a[l], b[k - l])
        return s.cut(out, L)

    def E(s, Y): return 0.5 * s.mul(Y, Y)

    def solve_c(s, E):
        c = np.zeros_like(E); c[0, s.H] = 1
        for k in range(1, s.n):
            acc = np.zeros(2 * s.H + 1, complex)
            for l in range(k):
                if c[l].any() and E[k - 1 - l].any(): acc += s.hc(c[l], E[k - 1 - l])
            c[k] = s.cut(acc[None])[0] * s.rho / (2 * k)
        return c

    def Bop(s, W):
        Z = np.zeros_like(W); j = np.arange(s.n - 1)[:, None]; Z[:-1] = 2 * (j + 1) / (s.rho * (2 * j + 2 + 1j * s.mu[None] * s.w)) * W[1:]; return Z

    def Aop(s, f): return f / (2 * s.j + 1 + 1j * s.mu[None] * s.w)

    def fields(s, Y):
        E = s.E(Y); c = s.solve_c(E); W = s.mul(c, Y); Z = s.Bop(W); Phi = s.mul(c, Z); return dict(E=E, c=c, W=W, Z=Z, Phi=Phi)

    def tangent(s, Y, e, f=None):
        """K e = A delta Phi for the column e (an array like Y) and the fields f of Y; also delta c"""
        f = f or s.fields(Y); dE = s.mul(Y, e); dc = np.zeros_like(Y)
        for k in range(1, s.n):
            acc = np.zeros(2 * s.H + 1, complex)
            for l in range(k):
                if l and dc[l].any() and f["E"][k - 1 - l].any(): acc += s.hc(dc[l], f["E"][k - 1 - l])
                if f["c"][l].any() and dE[k - 1 - l].any(): acc += s.hc(f["c"][l], dE[k - 1 - l])
            dc[k] = s.cut(acc[None])[0] * s.rho / (2 * k)
        dW = s.cut(s.mul(dc, Y, 10 ** 9) + s.mul(f["c"], e, 10 ** 9)); dZ = s.Bop(dW)
        dPhi = s.cut(s.mul(dc, f["Z"], 10 ** 9) + s.mul(f["c"], dZ, 10 ** 9)); return s.Aop(dPhi), dc


def pad(a, H):
    o = np.zeros((a.shape[0], 2 * H + 1), complex); k = (a.shape[1] - 1) // 2; o[:, H - k:H + k + 1] = a; return o


def n0(a): return float(np.abs(a).sum())
def wn(a, sg, H): return float((np.abs(a) * np.exp(sg * np.abs(np.arange(-H, H + 1)))[None]).sum())
def psin(a, sg, H, M): mu = np.abs(np.arange(-H, H + 1)); return float((np.abs(a) * np.exp(sg * np.maximum(M + 1, 2 * M + 2 - mu))[None]).sum())


def intn(a, sg, H):
    """<f>_sigma = sum_k |f_k|_sigma / (k + 1)  (the mutations k0, intk change the divisor)"""
    k = np.arange(a.shape[0]); div = np.maximum(k, 1) if mutate == "k0" else (k + 2 if mutate == "intk" else k + 1)
    return float(((np.abs(a) * np.exp(sg * np.abs(np.arange(-H, H + 1)))[None]).sum(1) / div).sum())


def theta(y, e1, rho=RHO):
    """Lemma V' (my derivation): C^ = exp(rho e1/2), a_c = rho C^ e1, a_W = a_c y + C^ y, Theta' = (a_c C^ y + C^ a_W)/rho + C^2 y/rho = 2 C^2 y (e1 + 1/rho)"""
    if rho * e1 / 2 > 600: return math.inf, math.inf, math.inf, math.inf
    C = math.exp(rho * e1 / 2); ac = rho * C * e1 * (0.0 if mutate == "noac" else 1.0); aW = ac * y + C * y; return (ac * C * y + C * aW) / rho + C * C * y / rho, C, ac, aW


def read_center():
    d = json.load(open(CENTER)); return d, {(j, mu): (Fraction(a) + Fraction(c), Fraction(b) + Fraction(e)) for j, mu, a, b, c, e in d["Y"]}


# ----- N: norms from exact integers -----
def own_norms(sigmas):
    d, Yd = read_center(); SC, S, L = 1100, 285, 71; A, B = {}, {}
    for (j, mu), (re_, im_) in Yd.items():
        fa, fb = re_ * 2 ** SC, im_ * 2 ** SC; assert fa.denominator == 1 and fb.denominator == 1; A[(j, mu)], B[(j, mu)] = int(fa), int(fb)
    def poly(D):
        c = [0] * (130 * S + 2 * L + 1)
        for (j, mu), v in D.items(): c[j * S + mu + L] = v
        return fmpz_poly(c)
    pa, pb = poly(A), poly(B); re_, im_ = pa * pa - pb * pb, 2 * pa * pb; ctx.prec = 300; two = arb(2)
    mod = lambda r, i, sh: (arb(r) ** 2 + arb(i) ** 2).sqrt() * two ** (-sh)
    ym = [(j, abs(mu), mod(A[(j, mu)], B[(j, mu)], SC)) for (j, mu) in A]; rc, ic = re_.coeffs(), im_.coeffs(); em = []
    for pos in range(len(rc)):
        r, i = int(rc[pos]), int(ic[pos])
        if r or i: k, rem = divmod(pos, S); em.append((k, abs(rem - 2 * L), mod(r, i, 2 * SC) / 2))
    div = (lambda k: max(k, 1)) if mutate == "k0" else (lambda k: k + 2) if mutate == "intk" else (lambda k: k + 1); out = {}
    for s in sigmas:
        sg = arb(s); y = y1 = e = e1 = arb(0)
        for j, m, v in ym: w = v * (sg * m).exp(); y += w; y1 += w / div(j)
        for k, m, v in em: w = v * (sg * m).exp(); e += w; e1 += w / div(k)
        out[s] = dict(y=float(y.mid()), y1=float(y1.mid()), e=float(e.mid()), e1=float(e1.mid()))
    return out, d


def own_n0(d):
    """my float64 sigma = 0 norms of Y, E, c, Z (all powers: c to 70, W and Z to 200)"""
    Jc, Mc, NC, N = 130, 71, 70, 200; H = 4 * Mc + 16; Y = np.zeros((Jc + 1, 2 * Mc + 1), complex)
    for j, mu, a, b, c_, e_ in d["Y"]: Y[j, mu + Mc] = complex(a + c_, b + e_)
    Yp = pad(Y, H); hc = lambda a, b: np.convolve(a, b)[H:3 * H + 1]; E = np.zeros((N + 1, 2 * H + 1), complex)
    for k in range(NC + 1):
        for l in range(max(0, k - Jc), min(k, Jc) + 1): E[k] += hc(Yp[l], Yp[k - l]) / 2
    c = np.zeros((NC + 1, 2 * H + 1), complex); c[0, H] = 1
    for m in range(1, NC + 1):
        acc = np.zeros(2 * H + 1, complex)
        for l in range(m): acc += hc(c[l], E[m - 1 - l])
        c[m] = RHO * acc / (2 * m)
    Yq = np.zeros((N + 1, 2 * H + 1), complex); Yq[:Jc + 1] = Yp; W = np.zeros_like(Yq); mu = np.arange(-H, H + 1); om = float(d["omega"][:25])
    for k in range(N + 1):
        for l in range(min(k, NC) + 1): W[k] += hc(c[l], Yq[k - l])
    Z = np.zeros_like(W)
    for j in range(N): Z[j] = 2 * (j + 1) / (RHO * (2 * j + 2 + 1j * mu * om)) * W[j + 1]
    return dict(Y=n0(Yp), E=n0(E), c=n0(c), Z=n0(Z[:N])), om


NORMS = {}


def check_N():
    sg = (0.0, 0.3, 0.425); mine, d = own_norms(sg); n0m, om = own_n0(d); NORMS.update(mine=mine, n0=n0m, om=om, d=d); ok = True
    f2 = json.load(open(os.path.join(DATA, "trunc_norms2.json")))["sigma"]; f1 = json.load(open(os.path.join(DATA, "trunc_norms.json")))
    for s in sg:
        for q in ("y", "y1", "e", "e1"):
            a, b = f2[repr(s)][q], mine[s][q]; good = b * (1 - 1e-14) <= a <= b * (1 + 1e-8); ok &= good
            say(good, f"N sigma {s} {q}: file {a:.15g}, mine {b:.15g}, (file - mine)/mine {(a - b) / b:+.1e}")
    for q in ("Y", "E", "c", "Z"):
        a, b = f1["norm0"][q], n0m[q]; good = abs(a - b) <= 1e-8 * b; ok &= good; say(good, f"N norm0 {q}: file {a:.12g}, mine (float64, all powers) {b:.12g}, rel {(a - b) / b:+.1e}")
    return ok


# ----- I: the integral norm -----
def rand_field(rng, n, H, amp=1.0, parity=None):
    a = amp * (rng.normal(size=(n, 2 * H + 1)) + 1j * rng.normal(size=(n, 2 * H + 1))) * (0.5 ** np.arange(n))[:, None]
    if parity is not None: a[:, (np.arange(2 * H + 1) - H) % 2 != parity] = 0
    return a


def check_I():
    rng = np.random.default_rng(3); worst = 0.0; worst3 = 0.0; ok = True; n, H = 9, 8; sy = Sys(n, 2 * H + 2)
    for _ in range(200):
        sg = float(rng.choice([0.0, 0.2, 0.5])); f = pad(rand_field(rng, n, H), 2 * H + 2); g = pad(rand_field(rng, n, H), 2 * H + 2); fg = sy.mul(f, g)
        worst = max(worst, intn(fg, sg, 2 * H + 2) / (intn(f, sg, 2 * H + 2) * wn(g, sg, 2 * H + 2) + 1e-300), intn(fg, sg, 2 * H + 2) / (intn(g, sg, 2 * H + 2) * wn(f, sg, 2 * H + 2) + 1e-300))
        worst3 = max(worst3, intn(f + g, sg, 2 * H + 2) / (intn(f, sg, 2 * H + 2) + intn(g, sg, 2 * H + 2)))
    good = worst <= 1 and worst3 <= 1 + 1e-12; ok &= good; say(good, f"I (I2) <fg>/(<f>|g|) at most {worst:.3f} (powers 0..{n - 1}, 200 random pairs, both orders), (I3) <f+g>/(<f> + <g>) at most {worst3:.6f}")
    # (I2) is attained for g at power 0 and f at power 0
    f = np.zeros((n, 2 * H + 3), complex); f[0, 3] = 1; v = intn(sy.mul(pad(f, 2 * H + 2), pad(f, 2 * H + 2)), 0.0, 2 * H + 2); good = abs(v - 1) < 1e-12; ok &= good; say(good, f"I sharp case: <1 * 1> = {v}")
    return ok


# ----- E: Lemma E' -----
def check_E():
    ok = True; rho = 0.4; n = 60; H = 1; sy = Sys(n, H, None, rho)
    E = np.zeros((n, 2 * H + 1), complex); a = 3.0; E[0, H] = a; c = sy.solve_c(E); sg = 0.0; C = math.exp(rho * intn(E, sg, H) / 2); got = wn(c, sg, H)
    good = got <= C * (1 + 1e-12) and got >= C * (1 - 1e-9); ok &= good; say(good, f"E sharp scalar (E = {a} at power 0, rho {rho}): |c| = {got:.12f}, C^ = {C:.12f}")
    # the inhomogeneous case v = (1/2) int (v E + s), s = C(t) g with constant g, at E = a (power 0): (rho/2) C^ g exactly
    rho = 0.4; t = np.zeros((n, 2 * H + 1), complex); G = 0.7; v = np.zeros_like(t)
    Cs = [math.exp(a * 0) ]; cser = [(rho * a / 2) ** m / math.factorial(m) for m in range(n)]                       # C(t) at t^m (scaled by rho^m): (rho a/2)^m / m!
    for m in range(1, n):
        acc = sum(v[l, H].real * (a if m - 1 - l == 0 else 0) for l in range(m)); v[m, H] = (rho / (2 * m)) * (acc + G * cser[m - 1])
    got = float(np.abs(v).sum()); bound = (rho / 2) * math.exp(rho * a / 2) * G * (0.5 if mutate == "intk" else 1); good = got <= bound * (1 + 1e-12) and got >= bound * (1 - 1e-9); ok &= good
    say(good, f"E sharp inhomogeneous: |v| = {got:.12f}, (rho/2) C^ g = {bound:.12f}")
    rng = np.random.default_rng(4); worst = 0.0
    for _ in range(200):
        M = int(rng.choice([1, 3, 5])); My = int(rng.choice([3, 5, 7])); r = float(rng.choice([0.04, 0.3, 0.8])); amp = float(rng.choice([0.3, 1, 3])); n = 8; H = 2 * M + 4 + My
        Y = pad(rand_field(rng, n, My, amp, 1), H); sM = Sys(n, H, M, r); sF = Sys(n, H, None, r); sg = float(rng.choice([0.0, 0.1, 0.3])); E = sF.E(Y)
        if r * intn(E, sg, H) / 2 > 600: continue
        C = math.exp(r * intn(E, sg, H) / 2)
        for s_ in (sF, sM): worst = max(worst, wn(s_.solve_c(s_.E(Y)), sg, H) / C)
    good = worst <= 1; ok &= good; say(good, f"E |c|_sigma, |c_M|_sigma / C^ at most {worst:.4f} on 200 random systems")
    return ok


# ----- V and N' -----
def instance(rng, n, M, My, rho, amp, decay=0.6, parity=1):
    H = 2 * M + 6 + My; Y = pad(rand_field(rng, n, My, amp * 1.0, parity), H) * 1.0
    Y = Y * (decay ** np.arange(n))[:, None] / (0.5 ** np.arange(n))[:, None]; Y = (Y + Y[:, ::-1].conj()) / 2; return Y, H


def pieces(Y, H, M, rho, w, sg):
    sF, sM = Sys(Y.shape[0], H, None, rho, w), Sys(Y.shape[0], H, M, rho, w); fF, fM = sF.fields(Y), sM.fields(Y); y = wn(Y, sg, H); e1 = intn(fF["E"], sg, H); return sF, sM, fF, fM, y, e1


def check_V():
    rng = np.random.default_rng(7); ok = True; worst = dict(ac=0, aW=0, th=0)
    cases = []
    for _ in range(150): cases.append((int(rng.choice([1, 3, 5])), int(rng.choice([3, 5, 7])), float(rng.choice([0.04, 0.2, 0.5, 0.9])), float(rng.choice([0.3, 1, 3, 6])), float(rng.uniform(0.3, 3)), float(rng.choice([0.05, 0.2, 0.4]))))
    for M, My, rho, amp, w, sg in cases:
        n = 7; Y, H = instance(rng, n, M, My, rho, amp); sF, sM, fF, fM, y, e1 = pieces(Y, H, M, rho, w, sg); th, C, ac, aW = theta(y, e1, rho)
        if not math.isfinite(th): continue
        worst["ac"] = max(worst["ac"], psin(fF["c"] - fM["c"], sg, H, M) / (ac + 1e-300)); worst["aW"] = max(worst["aW"], psin(fF["W"] - fM["W"], sg, H, M) / (aW + 1e-300)); worst["th"] = max(worst["th"], psin(fF["Phi"] - fM["Phi"], sg, H, M) / (th + 1e-300))
    # planted: E purely at lost harmonics (M = 1, Y at harmonic +-3, power 0 only) and E at the edge (Y at +-3 with M = 3: E at +-6, 0)
    for M, mY in ((1, 3), (3, 3), (3, 5)):
        for rho in (0.4, 0.9):
            for amp in (0.5, 2.0, 5.0):
                n = 5; H = 2 * mY + M + 4; Y = np.zeros((n, 2 * H + 1), complex); Y[0, H + mY] = amp; Y[0, H - mY] = amp; sg = 0.2; sF, sM, fF, fM, y, e1 = pieces(Y, H, M, rho, 1.3, sg); th, C, ac, aW = theta(y, e1, rho)
                worst["ac"] = max(worst["ac"], psin(fF["c"] - fM["c"], sg, H, M) / (ac + 1e-300)); worst["aW"] = max(worst["aW"], psin(fF["W"] - fM["W"], sg, H, M) / (aW + 1e-300)); worst["th"] = max(worst["th"], psin(fF["Phi"] - fM["Phi"], sg, H, M) / (th + 1e-300))
    good = max(worst.values()) <= 1; ok &= good; say(good, f"V actual/bound at most: c - c_M {worst['ac']:.3f}, W - W_M {worst['aW']:.3f}, Phi - Phi_M {worst['th']:.4f} (150 random systems + 18 planted)")
    return ok


def check_Np():
    rng = np.random.default_rng(11); ok = True; worst = 0.0; worst_col = 0.0; nshift = 0; viol_planted = 0
    for it in range(60):
        n = 6; M = int(rng.choice([1, 3, 5])); My = int(rng.choice([3, 5])); rho = float(rng.choice([0.1, 0.4, 0.8])); amp = float(rng.choice([0.2, 1, 3])); w = float(rng.uniform(0.4, 3)); sg = float(rng.choice([0.1, 0.3])); tau = float(rng.choice([0.25, 1, 3]))
        Y, H = instance(rng, n, M, My, rho, amp); mcol = int(rng.choice(list(range(1, M + 1, 2)))); j0 = int(rng.integers(0, 3)); sF, sM, fF, fM, y, e1 = pieces(Y, H, M, rho, w, sg); y1 = intn(Y, sg, H)
        e = np.zeros_like(Y); e[j0, H + mcol] = 1.0; T = tau * math.exp(-sg * mcol)
        ye, ee = (y if mutate == "noshift" else y + tau), (e1 if mutate == "noshift" else e1 + y1 * tau + tau * tau / 2); th = theta(ye, ee, rho)[0]
        for phi in np.linspace(0, 2 * np.pi, 5, endpoint=False):
            Yt = Y + T * np.exp(1j * phi) * e; ft, fmt = sF.fields(Yt), sM.fields(Yt); worst = max(worst, psin(ft["Phi"] - fmt["Phi"], sg, H, M) / (th + 1e-300))
        Kf, _ = sF.tangent(Y, e, fF); Km, _ = sM.tangent(Y, e, fM); worst_col = max(worst_col, n0(Km - Kf) / (math.exp(-sg * (M + 1 - mcol)) * th / tau))
    good = worst <= 1 and worst_col <= 1; ok &= good; say(good, f"N' |w(t)|_psi / Theta'(shifted point) at most {worst:.4f} on circles of 60 random instances; column |K_M e - K e|_0 / bound at most {worst_col:.4f}")
    # planted: Y = 0, e at harmonic M: the center's Theta' is 0 but w(t) is not; the shifted Theta' covers it
    M = 3; rho = 0.4; n = 6; H = 2 * M + 8; sF, sM = Sys(n, H, None, rho, 1.1), Sys(n, H, M, rho, 1.1); Y = np.zeros((n, 2 * H + 1), complex); e = np.zeros_like(Y); e[0, H + M] = 1.0; sg = 0.2; tau = 2.0; T = tau * math.exp(-sg * M)
    ft, fmt = sF.fields(Y + T * e), sM.fields(Y + T * e); act = psin(ft["Phi"] - fmt["Phi"], sg, H, M); sh = theta(0 + (0 if mutate == "noshift" else tau), 0 + (0 if mutate == "noshift" else tau * tau / 2), rho)[0]
    good = act <= sh and act > 0; ok &= good; say(good, f"N' planted (Y = 0, e at harmonic {M}, |t e| = {tau}): |w(t)|_psi = {act:.3e}, Theta' at the center 0, at the shifted point {theta(tau, tau * tau / 2, rho)[0]:.3e}; bound used {sh:.3e}")
    return ok


# ----- D -----
def check_D():
    d, Yd = read_center(); ok = True; n = 9; om0 = float(d["omega"][:25]); worst0 = worstS = worstT = 0.0; tot = {}
    for name, My, M, rho, scale, omv in (("center rho 0.04", 21, 41, RHO, 1.0, om0), ("rho 0.4", 7, 15, 0.4, 0.5, om0), ("rho 0.8", 5, 9, 0.8, 0.3, om0), ("rho 0.4, large Y: the propagator is 22", 7, 15, 0.4, 1.0, om0),
                                         ("small Y, w 0.05: the gain 1/(2a) is attained", 5, 21, RHO, 0.05, 0.05), ("small Y, w 0.02", 5, 21, RHO, 0.05, 0.02)):
        om = omv; c0 = cS = cT = 0.0; H = M + 2 + 2 * My + 10; Y = np.zeros((n, 2 * H + 1), complex)
        for (j, mu), (a, b) in Yd.items():
            if j < n and abs(mu) <= My: Y[j, H + mu] = complex(float(a), float(b)) * (RHO / rho) ** j * scale
        sM = Sys(n, H, M, rho, om); f = sM.fields(Y); sF = Sys(n, H, None, rho, om)
        # |E| for C^_0 of the center's E (full, as the lemma's E_M below E); M-system's E_M <= E
        e10 = intn(sF.E(Y), 0.0, H); C0 = 1.0 if mutate == "nopropD" else math.exp(rho * e10 / 2); sg = 0.2; e1s = intn(sF.E(Y), sg, H); Cs = math.exp(rho * e1s / 2); ys = wn(Y, sg, H); y0 = n0(Y)
        D0 = rho / 2 * C0 * y0; Ds = rho / 2 * Cs * ys; Om = Cs * Cs / rho + 2 * Cs * Ds * ys / rho
        for m1 in (M + 2, M + 12):
            for j0 in (0, 2):
                e = np.zeros_like(Y); e[j0, H + m1] = 1.0; K, dc = sM.tangent(Y, e, f); a0 = n0(dc) / D0; c0 = max(c0, a0); aS = float((np.abs(dc) * np.exp(sg * np.abs(np.arange(-H, H + 1) - m1))[None]).sum()) / Ds; cS = max(cS, aS); worst0 = max(worst0, a0); worstS = max(worstS, aS)
                nc, nZ = n0(f["c"]), n0(f["Z"]); best = math.inf
                for s_ in (2, 4, 8, 12, 20, 40):
                    a = (m1 - s_) * om * 0.999999
                    if m1 - s_ <= 1: continue
                    g = 1 / (2 * a) + 1 / a ** 2; near = g * (nc * nc / rho + nc * D0 * y0 / rho) + D0 * nZ / a; tail = math.exp(-sg * s_) * Om; best = min(best, near + tail)
                worstT = max(worstT, n0(K) / best); cT = max(cT, n0(K) / best)
        say(True, f"D {name}: |delta c|_0/D_0 and |delta c|_sigma/D_sigma at most {c0:.3f}, {cS:.3f}; |K_M e|_0 / (T's bound with D_0, D_sigma, Omega_sigma) at most {cT:.2e}")
    good = worst0 <= 1 and worstS <= 1 and worstT <= 1; ok &= good; say(good, f"D summary: delta c / D_0 {worst0:.3f}, delta c / D_sigma {worstS:.3f}, column / bound {worstT:.2e}")
    return ok


# ----- K: the classes of columns -----
def read_log():
    t = open(LOG).read(); g = lambda p: re.search(p, t); up = lambda s: float(s) + 10.0 ** -(len(s.split(".")[1]) if "." in s else 0)
    jm = g(r" J (\d+) M (\d+), centre (\d+), (\d+):"); args = g(r"; in/inf130.json inf (\d+) (\d+) (.*)\n")
    return dict(J=int(jm.group(1)), Mb=int(jm.group(2)), M2=int(g(r"--M2=(\d+)").group(1)), wide_mu=int(g(r"\|mu\| > (\d+):").group(1)), next_j=int(g(r"next to it [0-9.]+ at j (\d+)").group(1)), high_j=int(g(r"j > (\d+):").group(1)),
                R=float(g(r"; R ([0-9.e+-]+)").group(1)), XA=float(g(r"\|X'A\| ([0-9.e+-]+)").group(1)) * 1.0001, ZA=up(g(r"next to it ([0-9.]+) at").group(1)), Zhi=up(g(r"j > \d+: ([0-9.]+)").group(1)), Zom=1.2e-4, XAraw=g(r"\|X'A\| ([0-9.e+-]+)").group(1))


def check_K():
    lg = read_log(); ok = True; J, M2, Mb = lg["J"], lg["M2"], lg["Mb"]; N1 = J + 1
    # the log: the matrices have the powers j <= J + 1 and the harmonics 0 < mu <= M2 (nk_point.py Matrices: cols = (j <= J + 1, mi = odd mu in (0, M2])); `high` is j >= J + 2 any harmonic; `wide` |mu| > M2
    good = lg["next_j"] == N1 and lg["high_j"] == N1 and lg["wide_mu"] == M2; ok &= good; say(good, f"K log: J {J}, M_b {Mb}, M2 {M2}; the columns next to the block are at j <= {lg['next_j']}, `high` is j > {lg['high_j']}, `wide` |mu| > {lg['wide_mu']}")
    hi = 105 if mutate == "hole" else 103; m0 = 101; cls = {}
    for j in range(0, 400):
        for mu in range(1, 801, 2):
            c = []
            if j <= N1 and mu <= M2: c.append("A")           # the matrix columns (Z_A), N' at m0
            if j >= N1 + 1 and mu <= m0: c.append("hi")      # the logged `high`, N' at m0
            if mu >= hi: c.append("D")                       # Lemma D' with m1 = 103
            cls[(j, mu)] = c
    holes = [k for k, v in cls.items() if not v]; good = not holes; ok &= good; say(good, f"K every (power < 400, odd harmonic < 800) is in a class; columns in none: {holes[:4]}{'...' if len(holes) > 4 else ''}")
    both = sum(1 for v in cls.values() if len(v) > 1); say(True, f"K columns in two classes (so counted twice, which only costs): {both}; the third class of T (j <= {N1}, {M2} < mu <= m0 = {m0}) is empty: {not any(M2 < mu <= m0 for (j, mu) in cls)}")
    # the lemma D' needs m1 - s > M_b
    sh = FIXED[4]; good = hi - sh > Mb; ok &= good; say(good, f"K Lemma D' hypothesis m1 - s = {hi - sh} > M_b = {Mb}")
    return ok


# ----- Z: the bounds from my own formulas -----
class Bnd:
    """my own Z_M, R_M, C_M, r_M from the log (each printed number raised by one unit of its last digit), the norms of check N and my float64 n0"""
    def __init__(s):
        lg = read_log(); s.lg = lg; s.XA, s.R0, s.ZA, s.Zhi, s.Zom, s.Mb = lg["XA"] / 1.0001 * 1.00001, lg["R"] + 1e-18, lg["ZA"], lg["Zhi"], lg["Zom"], lg["Mb"]
        s.XA = float(lg["XAraw"]) + 100.0; s.R0 = float(re.search(r"; R ([0-9.e+-]+)", open(LOG).read()).group(1)) + 1e-18
        s.nf, s.n0, s.om = NORMS["mine"], NORMS["n0"], NORMS["om"]; s.wl = s.om * 0.999999; s.UP = 1 + 1e-9

    def th(s, sg, tau=0.0):
        n = s.nf[sg]; y = n["y"] + (0.0 if mutate == "dropy" else tau); e = n["e1"] + (0.0 if mutate == "halfZ" else n["y1"] * tau) + tau * tau / 2; return theta(y, e)

    def rows(s, M, m, sg, tau=None):
        t = 0.0 if tau is None else tau; v = s.th(sg, t)[0] / (1 if tau is None else tau)
        return (math.exp(-sg * (M + 1 - m)) + s.XA * math.exp(-sg * (2 * M + 2 - s.Mb - m))) * v * s.UP

    def direct(s, M, m1, sd, sh):
        n = s.nf[sd]; th, C, ac, aW = s.th(sd); damp = math.exp(-sd * (M + 1)) if M != math.inf else 0.0; nc = s.n0["c"] + damp * ac; nZ = s.n0["Z"] + damp * aW / RHO; a = (m1 - sh) * s.wl; g = 1 / (2 * a) + 1 / a ** 2
        C0 = 1.0 if mutate == "nopropD" else math.exp(RHO * s.nf[0.0]["e1"] / 2); D0 = RHO / 2 * C0 * s.n0["Y"]; Ds = RHO / 2 * C * n["y"]; Om = C * C / RHO + 2 * C * Ds * n["y"] / RHO
        near = g * (nc * nc / RHO + nc * D0 * s.n0["Y"] / RHO) + D0 * nZ / a; tail = math.exp(-sd * sh) * Om; land = s.XA * math.exp(-sd * (m1 - s.Mb)) * Om
        return (near + tail + land) * s.UP

    def curv(s, rb=1e-6):
        best = math.inf
        for r2 in np.geomspace(0.02, 2.5, 200):
            if not (2 * rb < r2 < 0.99 * s.om): continue
            k = 1 / (1 - r2 / s.om); g2 = math.exp(RHO * (s.n0["E"] + s.n0["Y"] * r2 + r2 * r2 / 2) / 2); best = min(best, 4 * s.XA * k * k * g2 * g2 * (s.n0["Y"] + r2) / RHO / (r2 - rb) ** 2)
        return best

    def verdict(s, M, P=FIXED, m0=None):
        sg, tau, m0_, sd, sh = P; m0 = m0_ if m0 is None else m0; fin = M != math.inf
        zA = s.ZA + (s.rows(M, min(101, m0), sg, tau) if fin else 0); zH = s.Zhi + (s.rows(M, m0, sg, tau) if fin else 0); zD = s.direct(M, m0 + 2, sd, sh); V = s.rows(M, 0, sg) if fin else 0.0; zO = s.Zom + V / s.wl
        Z = max(zA, zH, zD, zO); RM = s.R0 + V; C = s.curv(); r = 2 * RM / (1 - Z) if Z < 1 else math.inf; left = RM + (Z - 1) * r + C * r * r / 2
        return dict(M=M, zA=zA, zH=zH, zD=zD, zO=zO, Z=Z, RM=RM, VM=V, C=C, r=r, left=left, rbig=(1 - Z) / (2 * C), closes=Z < 1 and left < 0 and Z + C * r < 1 and (1 - Z) / (2 * C) <= 1e-6)


def check_Z():
    if not NORMS: check_N()
    B = Bnd(); ok = True; rows = {int(r["M"]) if r["M"] != "inf" else math.inf: r for r in csv.DictReader(open(kw.get("csv", os.path.join(DATA, "trunc_bounds2.csv"))))}
    for M in (135, 137, 155):
        v = B.verdict(M); r = rows[M]; good = True
        for mine, theirs in ((v["zA"], r["Z_near"]), (v["zH"], r["Z_high_wide"]), (v["zD"], r["Z_direct"]), (v["Z"], r["Z_M"]), (v["RM"], r["R_M"]), (v["r"], r["r"])):
            good &= abs(mine / float(theirs) - 1) < 1e-6
        good &= v["C"] <= float(r["C_M"]) * (1 + 1e-9) and v["C"] >= float(r["C_M"]) / 2 and v["closes"]; ok &= good
        say(good, f"Z M = {M}: Z_A+D {v['zA']:.7f} Z_hi+D {v['zH']:.7f} Lemma D' {v['zD']:.7f} Z_M {v['Z']:.7f} R_M {v['RM']:.5e} C_M {v['C']:.4e} (note {float(r['C_M']):.4e}) r_M {v['r']:.5e}; r_big {v['rbig']:.3e}; Lemma 2: R + (Z-1)r + Cr^2/2 = {v['left']:.3e}")
    v = B.verdict(math.inf); good = v["closes"]; ok &= good; say(good, f"Z M = infinity: Z {v['Z']:.7f}, r {v['r']:.4e}")
    v133 = B.verdict(133); good = not v133["closes"] and v133["Z"] > 1; ok &= good; say(good, f"Z M = 133 does not close with this P: Z_M = {v133['Z']:.4f}")
    # M = 201 and every odd M to 4001: each row does not grow
    prev = None; mono = True
    for M in range(135, 4002, 2):
        v = B.verdict(M); cur = (v["zA"], v["zH"], v["zD"], v["zO"], v["RM"], v["r"])
        if prev is not None and any(c > p * (1 + 1e-12) for c, p in zip(cur, prev)): mono = False
        if M in (135, 137, 201): print(f"       M {M}: Z_M {v['Z']:.6f}, R_M {v['RM']:.6e}, r_M {v['r']:.6e}", flush=True)
        if not v["closes"]: mono = False
        prev = cur
    ok &= mono; say(mono, "Z every odd M in [135, 4001]: closes, and the rows of Z_M, R_M, r_M do not grow")
    # with a_c carrying C^ twice (what T has, a valid weaker bound) the least M for this P
    return ok


def check_U():
    if not NORMS: check_N()
    B = Bnd(); ok = True; v = B.verdict(135); good = v["rbig"] <= 1e-6; ok &= good; say(good, f"U r_big = {v['rbig']:.3e} at M = 135 (Lemma C's ball is 1e-6); the ball of T' is r_135 = {v['r']:.4e}")
    ctx.prec = 200; wc = arb(NORMS["d"]["omega"][:40]); Dc = 2 * arb.pi() / wc; shift = arb("1e-13") if mutate == "cutshift" else arb(0)
    for r in csv.DictReader(open(os.path.join(DATA, "trunc_cut.csv"))):
        M = int(r["M"])
        if M not in (101, 199, 259) or r["closes"] != "True": continue
        run = arb(r["Delta"], arb(r["Delta_err"])); dm = float(abs(run - Dc).abs_upper())
        if M < 135: say(True, f"U M = {M}: the run's Delta within {dm:.2e} of the center's (T' does not apply)"); continue
        rad = B.verdict(M)["r"]; lo, hi = 2 * arb.pi() / (wc + arb(rad)), 2 * arb.pi() / (wc - arb(rad)); meets = not ((run - shift) + run.rad() < lo) and not ((run - shift) - run.rad() > hi); ok &= meets
        say(meets, f"U M = {M}: ball of T' in Delta [{float(lo.mid()):.16f}, {float(hi.mid()):.16f}] against the run's {float(run.mid()):.16f} +/- {float(run.rad()):.1e}: {'meet' if meets else 'DO NOT MEET'} (necessary, not sufficient)")
    return ok


def check_H():
    if not NORMS: check_N()
    B = Bnd(); sigs = [s for s in B.nf if s > 0 and RHO * B.nf[s]["e1"] / 2 < 200]; TAUS = [0.05 * 1.12 ** i for i in range(40)]; first = None; first_grid = None
    for M in range(103, 140, 2):
        best = None; best101 = None
        for m0 in range(61, M, 2):
            dd = min(((B.direct(M, m0 + 2, sd, sh), sd, sh) for sd in sigs for sh in range(10, m0 - B.Mb - 8)), default=None)
            if dd is None or dd[0] > 0.99: continue
            for sg, tau in ((a, b) for a in sigs for b in TAUS):
                dm = B.rows(M, m0, sg, tau); Zm = max(B.ZA + dm, B.Zhi + dm, dd[0], B.Zom + B.rows(M, 0, sg) / B.wl)
                if best is None or Zm < best[0]: best = (Zm, (sg, tau, m0, dd[1], dd[2]))
                if m0 >= 101 and (best101 is None or Zm < best101[0]): best101 = (Zm, (sg, tau, m0, dd[1], dd[2]))
        if best and first is None and B.verdict(M, best[1], best[1][2])["closes"]: first = (M, best)
        if best101 and first_grid is None and B.verdict(M, best101[1], best101[1][2])["closes"]: first_grid = (M, best101)
    say(True, f"H least odd M with m0 >= M2 (the note's grid) and my finer grid: {first_grid[0] if first_grid else None} (Z_M {first_grid[1][0]:.4f}); with m0 free below M2: {first[0] if first else None} (Z_M {first[1][0]:.4f}, P = {first[1][1] if first else None}) (float64, not balls)")
    return True


def main():
    for p in (CENTER, LOG):
        if not os.path.exists(p): print("missing:", p); return 2
    fns = {"N": check_N, "I": check_I, "E": check_E, "V": check_V, "N'": check_Np, "D": check_D, "K": check_K, "Z": check_Z, "U": check_U, "H": check_H}; res = {}
    for k in only:
        t = time.time(); res[k] = fns[k](); print(f"     [{k}: {time.time() - t:.0f} s]", flush=True)
    print("PASS" if all(res.values()) else "FAILED: " + ", ".join(k for k, v in res.items() if not v)); return 0 if all(res.values()) else 1


if __name__ == "__main__": sys.exit(main())
