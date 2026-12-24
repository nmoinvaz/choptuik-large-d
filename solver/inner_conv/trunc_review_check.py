#!/usr/bin/env python3
"""trunc_review_check.py: an independent check of proof/A_all_truncation.md (review, #361). It imports nothing from conv.py, nk_*.py or trunc_*.py.

D = infinity, fields as arrays a[j, mu + H] of the coefficients scaled by rho^j (powers 0 .. n-1, harmonics -H .. H), every product a plain convolution.
The full map and the M-map, from the equations of proof/A_all.md section 2 and the note's section 2 (written here again, from the text):
    E = (1/2) P(Y^2),  c = 1 + (1/2) int P(c E),  W = P(c Y),  Z = B W,  Phi = P(c Z),  F_1 = Y - A Phi,     P = the cut |mu| <= M + 1 (none for the full map)
    A: 1/(2j + 1 + i mu w),  B: u^(j+1) -> 2(j + 1)/(2j + 2 + i mu w) u^j.
Powers: the system is the polynomial system of n terms (every product cut at u^(n-1), B(W) at power n - 2 from W_(n-1)), so every norm below is exact for it and the lemmas hold for it.
Derivatives are the tangent systems written out (delta E = P(Y e), delta c = (1/2) int P(delta c E + c delta E), ...), compared once with central differences.

Checks (the bounds are those of the note's lemmas with X' = identity, so |X'A| -> 1, no block):
  T1 zeros: the M-system's zero at M = 3, 5, 7 (Newton from the center's harmonics), A = |Y_(0,1)| and w/w0 against the stored zeros of conv.py's KNOWN table (data copied: 10 digits), and at M = 5, 9 against the center's omega.
  T2 Lemma V:  ||Phi - Phi_M||_psi <= Theta(y_sigma, eps_sigma) for the center's Y cut to n powers and 21 harmonics, M = 5, 9, 13; and the two (psi2) consequences.
  T3 Lemma N:  five columns |(K_M - K) e|_0 <= min over sigma, tau of e^(-sigma (M + 1 - m)) Theta(y + tau, eps + y tau + tau^2/2) / tau;  Lemma Omega: the column of omega, bound Theta e^(-sigma (M + 1)) / w.
  T8 delta c of the cut equation against Lemma E's bound and the Leibniz-type value.
  T7 the algebra property (psi1) and (psi3) on random fields.
  T6 the center's weighted norms of trunc_norms.json against my own sums (--norms=FILE).
  T4 Lemma D (columns above m1, X' = I): |K_M e|_0 <= the note's formula, at columns of harmonic up to 195, M = 261 and the center's Y in n = 12 powers, at the center's omega and at omega 0.05 (where
     the gain 1/(2a) is attained at a few powers); the formula's near terms, tail and the mutated formula (no propagator) are printed.
    trunc_review_check.py [--only=T1,T2,..] [--mutate=bound|cut|noprop|gain|weights|psi2|lemmaE]     exit 0 when every check passes
--mutate=bound: every bound times 1e-9 (T2, T3, T4 must fail);  cut: the M-map's E cut at M - 1 (T1 and T2 must fail);  noprop: Lemma D's propagator e^(rho |E|/2) left out of D_0 (not detected: the true delta c is 5 to 30 times below even that, see the review's point 5);  weights: T6 without the weights (must fail);  psi2: T7 with slope 2 (must fail);  lemmaE: T8's Lemma E value times 1e-2 (must fail);  gain: Lemma D's gain g(a) divided by 4 (T4 must fail in the small-Y cases)."""
import json
import math
import os
import sys
import time

import numpy as np

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate"); only = kw.get("only", "T1,T2,T3,T4,T5,T6,T7,T8").split(",")
RHO = 41 / 1024; CENTER = kw.get("center", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "choptuik-large-d-raw", "I361-modes", "center", "inf130.json"))
W0 = 2 * np.pi / 1.64389375
KNOWN = {3: (2.7264758856, 1.0156030948), 5: (2.7185791892, 0.9992284032), 7: (2.7192377412, 1.0000255632)}      # conv.py's KNOWN[("first", M)]: A and omega / W0 (data)


class Sys:
    def __init__(s, n, H, M=None, rho=RHO, w=1.0):
        s.n, s.H, s.M, s.rho, s.w = n, H, M, rho, w; s.L1 = None if M is None else M + 1; s.mu = np.arange(-H, H + 1); s.j = np.arange(n)[:, None]
        s.mask = np.ones(2 * H + 1, bool) if s.L1 is None else np.abs(s.mu) <= s.L1
    def cut(s, a, L=None):
        L = s.L1 if L is None else L
        if L is None: return a
        return a * (np.abs(s.mu) <= L)[None]
    def hc(s, a, b): return np.convolve(a, b)[s.H:3 * s.H + 1]
    def mul(s, a, b, L=None):
        out = np.zeros_like(a)
        for k in range(s.n):
            for l in range(k + 1):
                if a[l].any() and b[k - l].any(): out[k] += s.hc(a[l], b[k - l])
        return s.cut(out, L)
    def E(s, Y, L=None): return 0.5 * s.mul(Y, Y, L)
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
    def fields(s, Y, Ecut=None):
        E = s.E(Y, Ecut); c = s.solve_c(E); W = s.mul(c, Y); Z = s.Bop(W); Phi = s.mul(c, Z); return dict(E=E, c=c, W=W, Z=Z, Phi=Phi)
    def F1(s, Y): return Y - s.Aop(s.fields(Y, s.L1 - 1 if mutate == "cut" and s.L1 else None)["Phi"])
    def tangent(s, Y, e, f=None):
        """K e = A delta Phi for the unit column e (an array like Y) and the fields f of Y; also delta c"""
        f = f or s.fields(Y); dE = s.mul(Y, e); dc = np.zeros_like(Y)
        for k in range(1, s.n):
            acc = np.zeros(2 * s.H + 1, complex)
            for l in range(k):
                if l and dc[l].any() and f["E"][k - 1 - l].any(): acc += s.hc(dc[l], f["E"][k - 1 - l])
                if f["c"][l].any() and dE[k - 1 - l].any(): acc += s.hc(f["c"][l], dE[k - 1 - l])
            dc[k] = s.cut(acc[None])[0] * s.rho / (2 * k)
        dW = s.cut(s.mul(dc, Y, 10 ** 9) + s.mul(f["c"], e, 10 ** 9)); dZ = s.Bop(dW)
        dPhi = s.cut(s.mul(dc, f["Z"], 10 ** 9) + s.mul(f["c"], dZ, 10 ** 9)); return s.Aop(dPhi), dc
    def omega_col(s, Y, f=None):
        """the derivative of A Phi in omega at fixed Y"""
        f = f or s.fields(Y); j = np.arange(s.n - 1)[:, None]; dB = np.zeros_like(Y)
        dB[:-1] = -2 * (j + 1) * 1j * s.mu[None] / (s.rho * (2 * j + 2 + 1j * s.mu[None] * s.w) ** 2) * f["W"][1:]
        dPhi = s.mul(f["c"], dB); dA = -1j * s.mu[None] / (2 * s.j + 1 + 1j * s.mu[None] * s.w) ** 2; return dA * f["Phi"] + s.Aop(dPhi)


def unit(sy, j, m):
    e = np.zeros((sy.n, 2 * sy.H + 1), complex); e[j, m + sy.H] = 1; return e


def load_center(path, n, My, H):
    o = json.load(open(path)); Y = np.zeros((n, 2 * H + 1), complex)
    for v in o["Y"]:
        if v[0] < n and abs(v[1]) <= My: Y[v[0], v[1] + H] = complex(v[2] + v[4], v[3] + v[5])
    Y = (Y + Y[:, ::-1].conj()) / 2; Y[:, (np.arange(2 * H + 1) - H) % 2 == 0] = 0; return Y, float(o["omega"])


def norm0(a): return float(np.abs(a).sum())
def wnorm(a, sg, H): return float((np.abs(a) * np.exp(sg * np.abs(np.arange(-H, H + 1)))[None]).sum())
def psinorm(a, sg, H, M): mu = np.abs(np.arange(-H, H + 1)); return float((np.abs(a) * np.exp(sg * np.maximum(M + 1, 2 * M + 2 - mu))[None]).sum())


def theta(y, eps, rho=RHO):
    """Lemma V: 2 gamma^2 y (gamma eps + 1/rho), gamma = e^(rho eps / 2)"""
    g = math.exp(rho * eps / 2); return 2 * g * g * y * (g * eps + 1 / rho)


def newton(sy, x0, it=12, h=1e-6):
    """zero of F_M on the unknowns Y_(j,mu) (mu odd, |mu| <= M, both signs independent: F is holomorphic) and w; the phase Y_(0,1) + Y_(0,-1) = 0; Y_(n-1) = 0"""
    M, n, H = sy.M, sy.n, sy.H; mus = [m for m in range(-M, M + 1) if m % 2]; idx = [(j, m) for j in range(n - 1) for m in mus]; N = len(idx) + 1
    def unpack(x):
        Y = np.zeros((n, 2 * H + 1), complex)
        for i, (j, m) in enumerate(idx): Y[j, m + H] = x[i]
        sy.w = x[-1]; return Y
    def res(x):
        Y = unpack(x); f = sy.F1(Y); r = [f[j, m + H] for (j, m) in idx]; r.append(Y[0, 1 + H] + Y[0, -1 + H]); return np.array(r)
    x = x0.copy()
    for k in range(it):
        r = res(x); nr = np.abs(r).max()
        if nr < 1e-14: break
        J = np.zeros((N, N), complex)
        for i in range(N):
            d = np.zeros(N, complex); d[i] = h; J[:, i] = (res(x + d) - res(x - d)) / (2 * h)
        x = x - np.linalg.solve(J, r)
    return unpack(x), x[-1], np.abs(res(x)).max()


def t1():
    ok = True; n = 36
    for M in (3, 5, 7, 9):
        H = M + 1; sy = Sys(n, H, M); Yc, w = load_center(CENTER, n, M, H); idx = [(j, m) for j in range(n - 1) for m in range(-M, M + 1) if m % 2]
        x0 = np.array([Yc[j, m + H] for (j, m) in idx] + [w], complex); Y, w, r = newton(sy, x0); A = abs(Y[0, 1 + H]); wr = w.real / W0; t0 = KNOWN.get(M)
        line = f"T1 M {M}: |F_M| at the zero {r:.1e} (n {n} powers); A {A:.10f}, w/w0 {wr:.10f}, Delta {2 * np.pi / w.real:.12f}, |w - center's w| {abs(w.real - 3.82213590495805):.3e}"
        if t0: dA, dw = A - t0[0], wr - t0[1]; good = r < 1e-11 and abs(dA) < 1e-7 and abs(dw) < 1e-7; line += f"; minus conv.py's stored zero: {dA:+.1e}, {dw:+.1e}"
        else: good = r < 1e-11; line += f""
        ok &= good; print(("ok   " if good else "FAIL ") + line, flush=True)
    return ok


def best_theta_psi(y_of, e_of, M, m, sigmas, taus, tau_mode):
    """the least over sigma (and tau) of e^(-sigma (M + 1 - m)) Theta(...)  [/tau]"""
    best = (math.inf, None)
    for sg in sigmas:
        for tau in (taus if tau_mode else [0]):
            y, e = y_of[sg], e_of[sg]
            val = theta(y + tau, e + y * tau + tau * tau / 2) / tau if tau_mode else theta(y, e)
            if mutate == "bound": val *= 1e-9
            val *= math.exp(-sg * (M + 1 - m)); best = min(best, (val, (sg, tau)))
    return best


def t2_t3():
    ok = True; n, My = 10, 21; Hf = 2 * My * n + My; sigmas = [0.05, 0.1, 0.15, 0.2, 0.3]; taus = [0.1, 0.25, 0.5, 1.0, 2.0]; t0 = time.time(); full = Sys(n, Hf, None); Yc, w0 = load_center(CENTER, n, My, Hf); full.w = w0
    for scale in (1.0, 0.3, 0.1):                                        # the center times a factor: the bounds are for any Y, and they are closer at small Y
        Y0 = Yc * scale; ff = full.fields(Y0); yS = {s: wnorm(Y0, s, Hf) for s in sigmas}; eS = {s: wnorm(full.E(Y0), s, Hf) for s in sigmas}
        print(f"[{time.time() - t0:.0f} s] Y = {scale} x the center (n {n}, harmonics <= {My}): y_0 {wnorm(Y0, 0, Hf):.4f}, |E|_0 {wnorm(full.E(Y0), 0, Hf):.4f}, w {w0:.8f}", flush=True)
        for M in (5, 9, 13):
            sy = Sys(n, Hf, M, w=w0); fm = sy.fields(Y0, M if mutate == "cut" else None)
            d = ff["Phi"] - fm["Phi"]; act = {s: psinorm(d, s, Hf, M) for s in sigmas}; bound = {s: theta(yS[s], eS[s]) * (1e-9 if mutate == "bound" else 1) for s in sigmas}
            worst = max(act[s] / bound[s] for s in sigmas); a0 = norm0(d); b0 = min(math.exp(-s * (M + 1)) * bound[s] for s in sigmas)
            good = worst <= 1 and a0 <= b0; ok &= good; print(("ok   " if good else "FAIL ") + f"T2 scale {scale} M {M}: |Phi - Phi_M|_psi / Theta <= {worst:.2e} over sigma; |Phi - Phi_M|_0 {a0:.2e} <= least e^(-sigma (M + 1)) Theta {b0:.2e}", flush=True)
            if scale != 1.0: continue
            cols = [(0, 1), (2, 3), (1, M), (3, max(M - 2, 1)), (0, M)]
            for (j, m) in cols:
                e = unit(sy, j, m); Kf, _ = full.tangent(Y0, e, ff); Km, _ = sy.tangent(Y0, e, fm); act = norm0(Km - Kf); bd, par = math.inf, None
                for sg in sigmas:
                    for tau in taus:
                        v = theta(yS[sg] + tau, eS[sg] + yS[sg] * tau + tau * tau / 2) / tau * math.exp(-sg * (M + 1 - m)) * (1e-9 if mutate == "bound" else 1)
                        if v < bd: bd, par = v, (sg, tau)
                good = act <= bd; ok &= good; print(("ok   " if good else "FAIL ") + f"T3 M {M} column (j {j}, mu {m}): |(K_M - K) e|_0 {act:.2e} <= {bd:.2e} (sigma, tau {par}); ratio {act / bd:.1e}", flush=True)
            dw_f, dw_m = full.omega_col(Y0, ff), sy.omega_col(Y0, fm); act = norm0(dw_m - dw_f); bd = min(math.exp(-s * (M + 1)) * theta(yS[s], eS[s]) / w0 for s in sigmas) * (1e-9 if mutate == "bound" else 1)
            good = act <= bd; ok &= good; print(("ok   " if good else "FAIL ") + f"T3 M {M} omega column: |(F_M - F)'_w|_0 {act:.2e} <= {bd:.2e}; ratio {act / bd:.1e}", flush=True)
    # the tangent against central differences once
    sy = Sys(n, 40, 5, w=w0); Yf, _ = load_center(CENTER, n, 5, 40); e = unit(sy, 1, 3); K, _ = sy.tangent(Yf, e); h = 1e-5; fd = -(sy.F1(Yf + h * e) - sy.F1(Yf - h * e)) / (2 * h) + e / 1
    fd = e - (sy.F1(Yf + h * e) - sy.F1(Yf - h * e)) / (2 * h); err = norm0(fd[:-1] - K[:-1]); good = err < 1e-7; ok &= good; print(("ok   " if good else "FAIL ") + f"tangent against central differences (M 5, column j 1 mu 3): {err:.1e}", flush=True)
    return ok


def lemma_d(M, n, Y, w, f, sy, m1, sg, s, mut=None):
    """the note's bound of |K_M e|_0 at a column of harmonic >= m1 (X' = I, no block: the landing term is absent), from the exact norms of the n-power system"""
    rho = RHO; H = sy.H; nE0 = norm0(f["E"]); nc = norm0(f["c"]); nZ = norm0(f["Z"]); y0 = norm0(Y); a = (m1 - s) * w; g = 1 / (2 * a) + 1 / a ** 2
    if mut == "gain": g /= 4
    D0 = (rho / 2) * (1.0 if mut == "noprop" else math.exp(rho * nE0 / 2)) * nc * y0
    ys = wnorm(Y, sg, H); es = wnorm(f["E"], sg, H); gam = math.exp(rho * es / 2); Ds = (rho / 2) * gam * gam * ys; Om = gam * gam / rho + 2 * gam * Ds * ys / rho
    return g * (nc * nc / rho + nc * D0 * y0 / rho) + D0 * nZ / a, math.exp(-sg * s) * Om


def t4():
    """Lemma D at M = 261 (the note's M0) with the center's Y in n powers: columns of harmonic 101 to 201. The first case is the center itself (the bound is loose by 30 to 150 there); the other two are
    the cases where the gain 1/(2a) is attained: a small Y (so c is about 1 and the near term is N_1 = A c B c e), omega small enough that t = 2p + 1 = a at a power p of 1 to 3, the column at that power"""
    ok = True; n = 14; My = 71; M = 261; H = M + 1; t0 = time.time(); mut = mutate if mutate in ("noprop", "gain") else None
    for name, scale, wv, je in (("center", 1.0, None, 1), ("small Y, w 0.05, column at power 3", 0.05, 0.05, 3), ("small Y, w 0.02, column at power 1", 0.05, 0.02, 1)):
        Yc, wc = load_center(CENTER, n, My, H); Y = Yc * scale; w = wc if wv is None else wv; sy = Sys(n, H, M, w=w); f = sy.fields(Y)
        print(f"[{time.time() - t0:.0f} s] {name}: M {M}, n {n}, w {w:.4g}: |c_M|_0 {norm0(f['c']):.3f}, |E|_0 {norm0(f['E']):.3g}, |Z_M|_0 {norm0(f['Z']):.3g}", flush=True)
        for m in (101, 151, 195, 201):
            e = unit(sy, je, m); K, dc = sy.tangent(Y, e, f); act = norm0(K); best = (math.inf, None)
            for sg in (0.05, 0.1, 0.2, 0.3):
                for s in (5, 10, 20, 40, 60, 80, 100):
                    if m - s <= 1: continue
                    near, tail = lemma_d(M, n, Y, w, f, sy, m, sg, s, mut); v = (near + tail) * (1e-9 if mutate == "bound" else 1)
                    if v < best[0]: best = (v, (sg, s, near, tail))
            good = act <= best[0]; ok &= good; sg, s, near, tail = best[1]
            print(("ok   " if good else "FAIL ") + f"T4 column (j {je}, mu {m}): |K_M e|_0 {act:.2e} <= {best[0]:.2e} (sigma {sg}, s {s}: near {near:.2e}, tail {tail:.2e}); ratio {act / best[0]:.1e}", flush=True)
    return ok


def t5():
    """Lemma C (X' = I, rho_b = 0): |d^2 (A Phi_M)(h, k)|_0 <= C_M by central differences of my own map in two directions of norm 1 (columns and omega), the center's Y in n powers"""
    ok = True; n, My = 10, 21; M = 9; H = 2 * My * n + My; Y0, w0 = load_center(CENTER, n, My, H); rho = RHO; y0 = norm0(Y0); E0 = norm0(Sys(n, H, None).E(Y0))
    best = math.inf
    for r2 in np.linspace(0.05, 0.99 * w0, 400):
        k = 1 / (1 - r2 / w0); g2 = math.exp(rho * (E0 + y0 * r2 + r2 * r2 / 2) / 2); best = min(best, 4 * k * k * g2 * g2 * (y0 + r2) / rho / r2 ** 2)
    best *= 1e-9 if mutate == "bound" else 1
    def AP(Y, w): sy = Sys(n, H, M, w=w); return sy.Aop(sy.fields(Y)["Phi"])
    def unitv(j, m): e = np.zeros((n, 2 * H + 1), complex); e[j, m + H] = 1; return e
    dirs = {"(0,1)": (unitv(0, 1), 0.0), "(2,3)": (unitv(2, 3), 0.0), "(1,9)": (unitv(1, 9), 0.0), "w": (np.zeros((n, 2 * H + 1), complex), 1.0)}; h = 2e-3
    for a, b in (("(0,1)", "(0,1)"), ("(0,1)", "(2,3)"), ("(1,9)", "(2,3)"), ("(0,1)", "w"), ("(1,9)", "w"), ("w", "w")):
        (ha, wa), (hb, wb) = dirs[a], dirs[b]; f = lambda sa, sb: AP(Y0 + sa * ha + sb * hb, w0 + sa * wa + sb * wb)
        d2 = (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h); v = norm0(d2); good = v <= best; ok &= good
        print(("ok   " if good else "FAIL ") + f"T5 Lemma C, M {M}, directions {a}, {b}: |A Phi_M''|_0 {v:.3e} <= C_M(X' = I) {best:.3e}", flush=True)
    return ok


def t6():
    """the center's weighted norms y_sigma = |Y|_sigma and e_sigma = |Y^2/2|_sigma of trunc_norms.json, from my own sums over all powers of Y and of Y^2 (up to 2 Jc) and all harmonics (up to 2 Mc), direct
    convolutions in float64 (no FFT: the weights e^(0.3 * 142) amplify any absolute error). The file's values must not be below mine and must not exceed them by more than 1e-6 relative (1e-3 above sigma 0.45, where the fixed-point rounding of the file's sums is weighted by e^(0.5 * 71))."""
    ok = True; norms = kw.get("norms", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "trunc_norms.json")); nf = json.load(open(norms)); o = json.load(open(CENTER)); Jc, Mc = 130, 71
    Y = np.zeros((Jc + 1, 2 * Mc + 1), complex)
    for v in o["Y"]:
        if v[0] <= Jc and abs(v[1]) <= Mc: Y[v[0], v[1] + Mc] = complex(v[2] + v[4], v[3] + v[5])
    Y = (Y + Y[:, ::-1].conj()) / 2; Y[:, (np.arange(2 * Mc + 1) - Mc) % 2 == 0] = 0; E = np.zeros((2 * Jc + 1, 4 * Mc + 1), complex)
    for a in range(Jc + 1):
        for b in range(Jc + 1):
            if Y[a].any() and Y[b].any(): E[a + b] += np.convolve(Y[a], Y[b]) / 2
    wm = np.abs(np.arange(-Mc, Mc + 1)); we = np.abs(np.arange(-2 * Mc, 2 * Mc + 1))
    for k, v in nf["sigma"].items():
        sg = 0.0 if mutate == "weights" else float(k); y = float((np.abs(Y) * np.exp(sg * wm)[None]).sum()); e = float((np.abs(E) * np.exp(sg * we)[None]).sum())
        tol = 1e-6 if float(k) <= 0.45 else 1e-3; good = v["y"] >= y * (1 - 1e-12) and v["e"] >= e * (1 - 1e-12) and v["y"] <= y * (1 + tol) and v["e"] <= e * (1 + tol); ok &= good
        print(("ok   " if good else "FAIL ") + f"T6 sigma {k}: y file {v['y']:.9g} mine {y:.9g}; e file {v['e']:.9g} mine {e:.9g}", flush=True)
    return ok


def t7():
    """(psi1) and (psi3) exhaustively: |fg|_psi <= |f|_psi |g|_sigma for all fields is equivalent to psi(h + k) <= psi(h) + |k| for all integers h, k (single harmonics are the worst case, as the weights are positive and
    the norms are sums of moduli), and |(1 - P) f|_psi <= |f|_sigma to psi(h) <= |h| for |h| >= M + 2. Checked for every h, k in -300 .. 300 and M = 1 .. 61 (odd). The mutation psi2 takes the slope 2: both must fail."""
    ok = True; slope = 2 if mutate == "psi2" else 1; bad1 = bad3 = 0; h = np.arange(-300, 301)
    for M in range(1, 62, 2):
        psi = lambda x: np.maximum(M + 1, 2 * M + 2 - slope * np.abs(x))
        bad1 += int((psi(h[:, None] + h[None]) > psi(h[:, None]) + np.abs(h)[None]).sum()); bad3 += int((psi(h) > np.abs(h))[np.abs(h) >= M + 2].sum())
    good = bad1 == 0 and bad3 == 0; ok &= good; print(("ok   " if good else "FAIL ") + f"T7 pairs (h, k) violating psi(h + k) <= psi(h) + |k|: {bad1}; harmonics |h| >= M + 2 with psi(h) > |h|: {bad3}", flush=True); return ok


def t8():
    """delta c of the cut equation against Lemma E and against the Leibniz-type value (rho/2)|c_M|_0 |delta E|_0 that the full system would give (the propagator e^(rho |E|/2) of Lemma D is what the note proves; it replaces
    the Leibniz value, which the cut equation does not follow): |delta c|_0 <= (rho/2) e^(rho |E_M|_0 / 2) |c_M|_0 |delta E|_0 must hold (Lemma E), and the largest ratio of |delta c|_0 to the Leibniz-type value is printed.
    Five settings (the center's Y cut to My harmonics, times a factor; M = 3, 5; columns at power 0, harmonic 1 .. 11); the mutation lemmaE multiplies the Lemma E value by 10^-2: it must fail."""
    ok = True; n = 14; rho = RHO; worst = 0.0; worstL = 0.0
    for My, M, scale in ((5, 5, 1.0), (5, 5, 2.0), (5, 3, 2.0), (9, 5, 2.0), (9, 5, 3.0)):
        H = 2 * M + 6; Yc, w = load_center(CENTER, n, My, H); Y = Yc * scale; sy = Sys(n, H, M, w=w); f = sy.fields(Y); nE = norm0(f["E"]); nc = norm0(f["c"]); prop = math.exp(rho * nE / 2)
        for m in (1, 3, 5, 7, 9, 11):
            if m > 2 * M + 1: continue
            e = unit(sy, 0, m); K, dc = sy.tangent(Y, e, f); a = norm0(dc); dEn = norm0(sy.mul(Y, e)); lei = rho / 2 * nc * dEn; lem = rho / 2 * prop * nc * dEn * (1e-2 if mutate == "lemmaE" else 1)
            worst = max(worst, a / lem); worstL = max(worstL, a / lei)
    rng = np.random.default_rng(11); worstR = worstRL = 0.0; n = 9                                   # 300 random cases: M, the center's harmonic count, rho, amplitude, omega, the column
    for _ in range(300):
        M = int(rng.choice([1, 3, 5])); My = int(rng.choice([3, 5, 7, 9, 11])); rho = float(rng.choice([0.04, 0.1, 0.3, 0.8])); amp = float(rng.choice([0.3, 1, 3, 8])); H = 2 * M + 4 + My; w = float(rng.uniform(0.2, 4)); Y = np.zeros((n, 2 * H + 1), complex)
        for j in range(n):
            for m in range(1, My + 1, 2): v = amp * (rng.normal() + 1j * rng.normal()) * 0.6 ** j / (1 + 0.3 * m); Y[j, H + m] = v; Y[j, H - m] = np.conj(v)
        sy = Sys(n, H, M, rho=rho, w=w); f = sy.fields(Y); nc = norm0(f["c"]); e = unit(sy, int(rng.integers(0, 3)), int(rng.choice(list(range(1, 2 * M + 2, 2))))); K, dc = sy.tangent(Y, e, f); dEn = norm0(sy.mul(Y, e))
        if dEn < 1e-300: continue
        lem = rho / 2 * math.exp(rho * norm0(f["E"]) / 2) * nc * dEn * (1e-2 if mutate == "lemmaE" else 1); lei = rho / 2 * nc * dEn; worstR = max(worstR, norm0(dc) / lem); worstRL = max(worstRL, norm0(dc) / lei)
    good = worst <= 1 and worstR <= 1; ok &= good; print(("ok   " if good else "FAIL ") + f"T8 |delta c|_0 / (Lemma E value): at most {worst:.2e} in 5 settings, {worstR:.2e} in 300 random cases; / (Leibniz-type value): at most {worstL:.2f} and {worstRL:.2f}", flush=True); return ok


def main():
    if not os.path.exists(CENTER): print("the center's file is missing:", CENTER); return 2
    res = {}
    for name, fn in (("T1", t1), ("T2", t2_t3), ("T4", t4), ("T5", t5), ("T6", t6), ("T7", t7), ("T8", t8)):
        if name in only or (name == "T2" and "T3" in only): res[name] = fn()
    print("PASS" if all(res.values()) else "FAILED: " + ", ".join(k for k, v in res.items() if not v)); return 0 if all(res.values()) else 1


if __name__ == "__main__": sys.exit(main())
