#!/usr/bin/env python3
"""far_weighted_quad.py: Lemmas G (quadratic term) and D (harmonic cuts) of the weighted norm, line by line (#89, proof/A_far_weighted_lemmas.md).
*numerical evidence*: float64, small arrays. Nothing here is a certificate. Needs numpy, scipy; no longdouble. No 80-bit type is used, so ARM Macs run it.

Space H: scaled coefficients F[p, mu] of u^p e^(i mu theta) times r^p, |F|_w^2 = sum |F|^2 w^2, K the algebra constant, |F|_* = K |F|_w. A weight (Wt) is
    comb: w = (1 + p/Jp + |mu|/Jm)^s     (Jp = Jm = J0: the weight of proof/A_far_weighted.md)
    pe:   w = (1 + p/Jp)^s exp(sigma |mu|)
`check` runs the redone lines on an exact small problem (N powers, harmonics |mu| <= L, no truncation in mu) and on random arrays; the bound of each line must lie above
the computed norm, and the arrays that saturate a line (an adversarial pair for a product, a point at p = 0 for u) are built on purpose.
`price` writes the table of weights (K, K Z2~, far bound, |X'|) for the stored states. Commands, from solver/inner_conv, with S the states of the raw folder I89-low-dh370/states:
    far_weighted_quad.py check --state=S/u_13_90_100.npz [--mutate=K|one|strip|sg|lemma9|schur]     exit 1 when a line fails (about 2 minutes)
    far_weighted_quad.py price S/u_13_90_100.npz S/u_13_90_60.npz --block=B_D100_r04.npz --kcols=K_D100_r04.npz --state=S/u_13_90_100.npz --out=data/far_weighted_quad.csv
        (B_D100_r04.npz from far_weighted.py block, 34 minutes, 171 MB, not in the raw clone; K_D100_r04.npz from far_weighted.py matrix, raw folder I89-weighted-sprite; 8 minutes)
    far_weighted_quad.py dsec B_D100_r04.npz K_D100_r04.npz --s=2 --J0=90     the norm of the rest-to-rest operator on the computed section (15 seconds)
    far_weighted_quad.py phiabs S/u_13_90_100.npz --nu1=91 --out=data/far_weighted_quad.csv --append     the sums of Phi^abs of D2 (4 minutes; --nu1=27 as well; run after price)"""
import csv
import os
import sys
import time

import numpy as np
from scipy.signal import fftconvolve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import far_weighted as fw  # noqa: E402


# ---------------------------------------------------------------- weights

class Wt:
    def __init__(s, kind, s_, Jp, Jm=None, sigma=0.0):
        s.kind, s.s, s.Jp, s.Jm, s.sigma = kind, float(s_), float(Jp), float(Jp if Jm is None else Jm), float(sigma)

    def name(s):
        return f"comb s{s.s:g} Jp{s.Jp:g} Jm{s.Jm:g}" if s.kind == "comb" else f"pe s{s.s:g} Jp{s.Jp:g} sigma{s.sigma:g}"

    def w(s, N, L):
        p = np.arange(N)[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]
        return (1 + p / s.Jp + mu / s.Jm) ** s.s if s.kind == "comb" else (1 + p / s.Jp) ** s.s * np.exp(s.sigma * mu)

    def ratio(s, mp, mmu, j):
        """the largest w(n' + m)/w(n') over p' >= j (and the bound of 1 - the smallest, which it also bounds)"""
        if s.kind == "comb": return (1 + (mp / s.Jp + np.abs(mmu) / s.Jm) / (1 + j / s.Jp)) ** s.s
        return (1 + mp / (s.Jp + j)) ** s.s * np.exp(s.sigma * np.abs(mmu))

    def eps(s, F, j):
        N, M = F.shape; L = (M - 1) // 2; p = np.arange(N)[:, None]; mu = np.arange(-L, L + 1)[None, :]
        return float((np.abs(F) * (s.ratio(p, mu, j) - 1)).sum())

    def sg(s, j): return (1 + 1 / (s.Jp + j)) ** s.s

    def K(s, nmax=None):
        """sharp constant of Lemma A (the Cauchy-Schwarz proof): sup_n w(n) (sum_m w(m)^-2 w(n-m)^-2)^(1/2), n up to nmax; and sqrt(2)|w^-1|_2, 2^(s+1/2)|w^-1|_2"""
        nmax = nmax or int(3 * max(s.Jp, s.Jm) + 40)
        if s.kind == "pe": nmax = int(max(3 * s.Jp + 40, 12 / max(s.sigma, 1e-3)))
        wi2 = s.w(nmax, nmax) ** -2.0; conv = fftconvolve(wi2, wi2)[:nmax, nmax:3 * nmax + 1]
        sharp = float(np.sqrt((s.w(nmax, nmax) ** 2 * conv).max())); winv = float(np.sqrt(wi2.sum()))
        return sharp, 2 ** (s.s + 0.5) * winv

    def winv2(s, T=4_000_000):
        """|w^-1|_2^2 = sum_{t >= 0} (2t + 1)(1 + t/J0)^(-2s) (the number of (p >= 0, mu) with p + |mu| = t is 2t + 1; isotropic comb only) with the integral of the tail"""
        t = np.arange(T, dtype=float); tail = (2 * T + 1) * s.Jp / (2 * s.s - 1) * (1 + T / s.Jp) ** (1 - 2 * s.s) + 2 * s.Jp ** 2 / ((2 * s.s - 1) * (2 * s.s - 2)) * (1 + T / s.Jp) ** (2 - 2 * s.s)
        return float(((2 * t + 1) * (1 + t / s.Jp) ** (-2 * s.s)).sum() + tail)

    def K_two_s(s, nmax=None):
        """2^s |w^-1|_2: |n|_1 <= |m|_1 + |n - m|_1 gives c/(a b) <= 1/a + 1/b, and (x + y)^(2s) <= 2^(2s-1) (x^(2s) + y^(2s)); a proof, a factor sqrt(2) under 2^(s + 1/2) |w^-1|_2"""
        return float(2 ** s.s * np.sqrt(s.winv2()))


def K_parity(wt, nmax):
    """the sharp constant of Lemma A with the sum over m restricted to the harmonic parities the fields have (Y, Z odd; c, E, P even; the products that occur are odd x odd,
    even x even and even x odd): the sup over the three pairs and over n"""
    w = wt.w(nmax, nmax); wi2 = w ** -2.0; par = (np.arange(-nmax, nmax + 1) % 2)[None, :]; best = 0.0
    for pa, pb in ((1, 1), (0, 0), (0, 1)):
        conv = fftconvolve(wi2 * (par == pa), wi2 * (par == pb))[:nmax, nmax:3 * nmax + 1]; best = max(best, float((w ** 2 * conv).max()))
    return float(np.sqrt(best))


def mcost(F, wt, j, sigma=0.0, mutate=None):
    """M_s(f; j) = T(f) + eps(f; j) of the strip-shifted array f(m) e^(-sigma m_mu) (Lemma B, D)"""
    G = fw.shift_strip(F, sigma) if sigma else F; g, up = fw.sup_torus(G)
    return (1.0 if mutate == "sup" else up) + wt.eps(G, j)


# ---------------------------------------------------------------- Lemma C and the near bound for a general weight

def bound_C(fl, wt, J, jh=None, sigma=0.0, mutate=None):
    """Lemma C of proof/A_far_weighted.md for the weight wt (jh = J + 2: the far operator, jh = 0: the near bound, Lemma 3 of the second program in H)"""
    r, e, e1 = fl.r, fl.e, fl.e1; jh = J + 2 if jh is None else jh; j = max(jh - 1, 0); mn = lambda F: mcost(F, wt, j, sigma, mutate)
    mY, mc, mZ, mE, mPE = mn(fl.Y), mn(fl.c), mn(fl.Z), mn(fl.E), mn(fl.P - 2 * fl.E)
    sg = wt.sg(j) if mutate != "sg" else 1.0; ru = r * sg; rh = ru / (2 * (jh + 1)); pp = np.arange(j, 3000)
    alpha = float(((1 + e * (2 * pp + 1)) / np.sqrt((2 * pp + 1.0) ** 2 + (0 if jh > J else fl.w ** 2))).max())
    k = 1 + e1 * ru * mE; g = e1 * ru * mPE; den = 1 - g - k * e * sg * mZ * mY * mc * rh
    if den <= 0: return dict(Op=np.inf, den=den)
    xE = k * (mY + e * sg * mZ * mc) / den; xc = rh * mc * xE; xZ = (mY * xc + mc) / r
    return dict(Op=alpha * (mZ * xc + mc * xZ), den=den, mY=mY, mc=mc, mZ=mZ, mE=mE, alpha=alpha)


# ---------------------------------------------------------------- Lemma 9 in |.|_* (the majorant system of A_all_box_second.md section 9, with the costs of Lemma G)

def lemma9_system(costs, r, e, e1, w, wt, S, a0, mutate=None, Kw=1.0):
    """DP, DE, DZ and g(S) for the costs y0, c0, Z0, E0, P0 (M_s(.; 0) of the true fields); S in |.|_*, the unknown x = (Y, omega) has the norm |Y|_w + |omega| = (|Y|_* + K |omega|)/K,
    so |v_omega| <= S/K: the geometric factors of omega are 1/(1 - S/(K w)), the first-order terms (a vector of norm K |.|_w times S/(K w)) are S/w times |.|_w of the vector
    (Kw = K; Kw = 1 is the code of far_weighted.py z2_forecast, which takes |v_omega| <= S). Returns dict, or None when there is no root"""
    y0, c0, Z0, E0, P0 = costs; ru = r * wt.sg(0); wl = w * 0.999999
    if S >= Kw * wl: return None
    xw = S / (Kw * wl); vs = S / wl; dE = 0.0
    dZf = lambda dE_: (1 / r) * ((c0 * np.exp(ru * dE_ / 2) * (y0 + S) - c0 * y0 + c0 * y0 * vs) / (1 - xw))
    for _ in range(6000):
        dZ = dZf(dE); dP = y0 * S + S * S / 2 + e * ru * (Z0 * dZ + dZ * dZ / 2)
        new = dP + e1 * ru * (dE * (P0 + E0) + (E0 + dE) * (dP + dE))
        if not np.isfinite(new) or new > 1e8: return None
        if abs(new - dE) < 1e-15 * max(1.0, abs(new)): dE = new; break
        dE = new
    else: return None
    dZ = dZf(dE); dP = y0 * S + S * S / 2 + e * ru * (Z0 * dZ + dZ * dZ / 2); x = np.exp(ru * dE / 2)
    dc = c0 * (x - 1) if mutate != "one" else c0 * x
    g = a0 * c0 * ((x * (Z0 + dZ) - Z0 + Z0 * vs) / (1 - xw) + Z0)
    return dict(dE=dE, dZ=dZ, dP=dP, dc=dc, g=g)


def z2_star(costs, r, e, e1, w, wt, a0, rad, mutate=None, Kw=None):
    """Z2~ = 2 (g(S) - g(0) - g'(0) S)/(S - R*)^2 of |.|_* with S = rad and R* = S/2; rad = 0 gives g''(0)"""
    Kw = wt.K()[0] if Kw is None else Kw; g = lambda S: (lemma9_system(costs, r, e, e1, w, wt, S, a0, mutate, Kw) or dict(g=np.inf))["g"]
    if rad == 0: return (g(1e-4) + g(-1e-4) - 2 * g(0.0)) / 1e-8
    g1 = (g(1e-6) - g(-1e-6)) / 2e-6; return 2 * (g(rad) - g(0.0) - g1 * rad) / (rad / 2) ** 2


def field_costs(fl, wt, which="M"):
    return tuple(mcost(F, wt, 0) for F in (fl.Y, fl.c, fl.Z, fl.E, fl.P))


def alpha0(fl):
    pp = np.arange(0, 3000); return float(((1 + fl.e * (2 * pp + 1)) / np.sqrt((2 * pp + 1.0) ** 2 + fl.w ** 2)).max())


# ---------------------------------------------------------------- the exact small problem

class Mini:
    """the equations of A_all_box_second.md section 1 on N powers and harmonics |mu| <= L, products exact (L large), arrays F[p, mu + L] scaled by r^p"""
    def __init__(s, e, om, r, N, L):
        s.e, s.e1, s.w, s.r, s.N, s.L = e, e / (1 - e), om, r, N, L; s.mu = np.arange(-L, L + 1); s.k = np.arange(N)[:, None]

    def z(s): return np.zeros((s.N, 2 * s.L + 1), complex)
    def mul(s, F, G): return fftconvolve(F, G)[:s.N, s.L:3 * s.L + 1]
    def up(s, F): g = s.z(); g[1:] = s.r * F[:-1]; return g
    def I(s, F): g = s.z(); g[1:] = s.r * F[:-1] / (2 * (s.k[:-1] + 1.0)); return g
    def Dop(s, F): return F / (1 + s.e1 * (2 * s.k + 2.0))
    def A(s, F): return (1 + s.e * (2 * s.k + 1.0)) * F / (2 * s.k + 1.0 + 1j * s.mu[None, :] * s.w)
    def B(s, F): g = s.z(); g[:-1] = 2 * (s.k[:-1] + 1.0) * F[1:] / s.r; return g / (2 * s.k + 2.0 + 1j * s.mu[None, :] * s.w)
    def Binv(s, F): g = s.z(); g[1:] = s.r * (2 * s.k[:-1] + 2.0 + 1j * s.mu[None, :] * s.w) * F[:-1]; return g
    def T2(s, F): return 2 * s.k * F

    def exp(s, g):
        one = s.z(); one[0, s.L] = 1; c, t = one.copy(), one.copy()
        for n in range(1, s.N + 2): t = s.mul(t, g) / n; c = c + t
        return c

    def fields(s, Y, its=300):
        P = s.mul(Y, Y) / 2; E = s.Dop(P); Z = s.z()
        for _ in range(its):
            c = s.exp(s.I(E)); Zn = s.B(s.mul(c, Y)); P = (s.mul(Y, Y) + s.e * s.up(s.mul(Zn, Zn))) / 2; En = s.Dop(P + s.e1 * s.up(s.mul(E, P - E)))
            d = max(np.abs(Zn - Z).max(), np.abs(En - E).max()); Z, E = Zn, En
            if d < 1e-17: break
        c = s.exp(s.I(E)); return dict(Y=Y, E=E, c=c, Z=Z, P=P, Phi=s.A(s.mul(c, Z)))

    def dphi(s, f, h, its=None):
        """d Phi h in the direction of Y (the causal system of section 7, iterated)"""
        dE = s.z(); dZ = s.z(); out = None; ch = s.mul(f["c"], h); PE = f["P"] - 2 * f["E"]
        for _ in range(its or s.N + 4):
            dP = s.mul(f["Y"], h) + s.e * s.up(s.mul(f["Z"], dZ)); dE = s.Dop(dP + s.e1 * s.up(s.mul(f["E"], dP)) + s.e1 * s.up(s.mul(PE, dE)))
            dc = s.mul(f["c"], s.I(dE)); dZ = s.B(s.mul(dc, f["Y"]) + ch); out = s.A(s.mul(dc, f["Z"]) + s.mul(f["c"], dZ))
        return out

    def dense(s, f, keep):
        """the matrix of d Phi on the unit vectors of the index list keep = [(p, mu)], columns; rows = all (p, mu)"""
        cols = []
        for (p, m) in keep:
            h = s.z(); h[p, s.L + m] = 1; cols.append(s.dphi(f, h).ravel())
        return np.array(cols).T


def wnorm(F, W): return float(np.sqrt((np.abs(F * W) ** 2).sum()))


def mini_state(rng, e, om, r, N, L, Pc, Mc, amp, state=None):
    """a small centre Y: the stored state cut to Pc powers and |mu| <= Mc, or random; odd harmonics only"""
    Y = np.zeros((N, 2 * L + 1), complex)
    if state:
        fl = fw.Fields(state, r, 151); Ls = fl.L; Y[:Pc, L - Mc:L + Mc + 1] = fl.Y[:Pc, Ls - Mc:Ls + Mc + 1]; e, om = fl.e, fl.w
    else:
        for p in range(Pc):
            for m in range(-Mc, Mc + 1):
                if m % 2: Y[p, L + m] = amp * np.exp(-0.5 * (p + abs(m))) * (rng.normal() + 1j * rng.normal())
    Y[:, L + 0] = 0; Y[:, L + 2:L + 2 * (Mc // 2) + 1:2] = 0; Y[:, L - 2 * (Mc // 2):L:2] = 0
    return Y, e, om


# ---------------------------------------------------------------- adversarial pair for the product

def adversarial_pair(wt, P=8, Mh=6, its=8, seed=0):
    """alternating singular vectors: f, g with |fg|_w / (|f|_w |g|_w) close to the largest on a section P x (2 Mh + 1)"""
    rng = np.random.default_rng(seed); w = wt.w(P, Mh); Pout, Mout = 2 * P - 1, 2 * Mh; wo = wt.w(Pout, Mout)

    def opmat(g):
        cols = []
        for i in range(P):
            for j in range(-Mh, Mh + 1):
                e_ = np.zeros((P, 2 * Mh + 1), complex); e_[i, j + Mh] = 1 / w[i, j + Mh]; cols.append((fftconvolve(g, e_) * wo).ravel())
        return np.array(cols).T
    g = rng.normal(size=(P, 2 * Mh + 1)) * np.exp(-0.2 * (np.arange(P)[:, None] + np.abs(np.arange(-Mh, Mh + 1))[None, :])) + 0j; g = g / wnorm(g, w)
    for _ in range(its):
        u, sv, vh = np.linalg.svd(opmat(g), full_matrices=False); f = vh[0].conj().reshape(P, 2 * Mh + 1) / w; g = f / wnorm(f, w)
    return f / wnorm(f, w), g


def embed(F, N, L):
    G = np.zeros((N, 2 * L + 1), complex); Lf = (F.shape[1] - 1) // 2; G[:F.shape[0], L - Lf:L + Lf + 1] = F; return G


# ---------------------------------------------------------------- checks

def check(o):
    mutate = o.get("mutate"); ok = [True]; rng = np.random.default_rng(7); st = o.get("state") or sys.exit("check needs --state=S/u_13_90_100.npz")
    def say(c, m): print(("ok   " if c else "FAIL ") + m, flush=True); ok[0] &= bool(c)
    # a stress weight, where the weight matters on small arrays, and the weight of the note
    for wt in (Wt("comb", 2.0, 1.0), Wt("comb", 2.0, 3.0, 2.0), Wt("pe", 2.0, 3.0, sigma=0.3)):
        K, Kp = wt.K(60 if wt.Jp < 10 else None); N, Lh = 8, 20; Kuse = 1.0 if mutate == "K" else K
        # line: product of two perturbations (Lemma A) with an adversarial pair; K left out must fail
        f, g = adversarial_pair(wt); fg = fftconvolve(f, g); ww = wt.w(*[fg.shape[0], (fg.shape[1] - 1) // 2]); ratio = wnorm(fg, ww) / (wnorm(f, wt.w(8, 6)) * wnorm(g, wt.w(8, 6)))
        say(ratio <= Kuse, f"[{wt.name()}] product |fg|_w/(|f|_w |g|_w) = {ratio:.4f} <= K {Kuse:.4f} (sharp {K:.4f}, proved {Kp:.3f})")
        # line: |1|_*: exp(a) - 1 has no constant, |exp(a)|_* <= K - 1 + e^|a|_*; at a -> 0 this is K, and |1|_* = K (w(0) = 1)
        a = np.zeros((6, 9), complex); a[1, 4] = 1e-3 * np.exp(0.3j); a[1, 5] = 2e-3
        ea = np.zeros((6, 9), complex); ea[0, 4] = 1; t = ea.copy()
        for n in range(1, 6): t = fftconvolve(t, a)[:6, 4:13] / n; ea = ea + t
        an = K * wnorm(a, wt.w(6, 4)); lhs = K * wnorm(ea, wt.w(6, 4)); rhs = np.exp(an) - 1 + (1.0 if mutate == "one" else K)
        say(lhs <= rhs, f"[{wt.name()}] |exp(a)|_* = {lhs:.5f} <= {'1' if mutate == 'one' else 'K'} - 1 + e^|a|_* = {rhs:.5f} (|a|_* {an:.2e})")
        # line: u and the integral gain sg_0 at p = 0 (and only there); a point at (0, 0) saturates it
        h = np.zeros((6, 9), complex); h[0, 4] = 1; uh = np.zeros_like(h); uh[1] = h[0]; wn = wt.w(6, 4); sg = wt.sg(0) if mutate != "sg" else 1.0
        say(wnorm(uh, wn) <= sg * wnorm(h, wn) * (1 + 1e-12), f"[{wt.name()}] |u h|_w = {wnorm(uh, wn):.5f} <= sg_0 |h|_w = {sg * wnorm(h, wn):.5f}")
    # exact small problem
    r = 0.04; N, L, Pc, Mc = 7, 36, 3, 3
    for tag, state, wt, amp in (("stored centre cut to 3 powers and 3 harmonics, J0 90", st, Wt("comb", 2.0, 90.0), 3.0), ("random centre, J0 6", None, Wt("comb", 2.0, 6.0), 0.02)):
        Y, e, om = mini_state(rng, 1 / 98.0, 3.6, r, N, L, Pc, Mc, amp, state); m = Mini(e, om, r, N, L); f = m.fields(Y); W = wt.w(N, L); K = wt.K()[0]
        edge = max(np.abs(f[k][:, :3]).max() + np.abs(f[k][:, -3:]).max() for k in ("c", "Z", "E")); say(edge < 1e-9, f"[{tag}] harmonic cut L {L} is exact: edge {edge:.1e}")
        costs = {k: mcost(f[k], wt, 0) for k in ("Y", "c", "Z", "E", "P")}; sg0 = wt.sg(0)
        # Lemma 1: exponential bound of (1 - L)^-1, L g = (1/2) int (E' g)
        Eb = f["E"]; dE = 1e-2 * (rng.normal(size=Eb.shape) + 1j * rng.normal(size=Eb.shape)) * (np.arange(N)[:, None] < 4) * (np.abs(m.mu)[None, :] < 8); Ep = Eb + dE
        idx = [(p, mu) for p in range(N) for mu in range(-L, L + 1)]
        def Lop(Ef):
            M_ = np.zeros((N * (2 * L + 1),) * 2, complex)
            for i, (p, mu) in enumerate(idx):
                h = m.z(); h[p, L + mu] = 1; M_[:, i] = m.I(m.mul(Ef, h)).ravel()
            return M_
        Lm = Lop(Ep); inv = np.linalg.inv(np.eye(len(idx)) - Lm); Wv = W.ravel(); nrm = np.linalg.svd(Wv[:, None] * inv / Wv[None, :], compute_uv=False)[0]
        bd = np.exp(r * sg0 * (costs["E"] + (K if mutate != "K" else 1) * wnorm(dE, W)) / 2)
        say(np.isfinite(bd) and nrm <= bd, f"[{tag}] Lemma 1: |(1 - L)^-1|_w = {nrm:.4f} <= exp(r sg0 (M_s(E; 0) + K |E' - E|_w)/2) = {bd:.4f}")
        # Lemma 1 end to end: barred arrays = true + perturbation, defects, the eps system, and the true errors
        pert = lambda F, a: F + a * (rng.normal(size=F.shape) + 1j * rng.normal(size=F.shape)) * (np.arange(N)[:, None] < 5) * (np.abs(m.mu)[None, :] < 9)
        cb, Eb2, Zb = pert(f["c"], 1e-6), pert(f["E"], 1e-5), pert(f["Z"], 1e-5); Pb = (m.mul(Y, Y) + e * m.up(m.mul(Zb, Zb))) / 2
        dc_ = cb - m.z() - m.I(m.mul(Eb2, cb)); dc_[0, L] -= 1; dZ_ = m.Binv(Zb) - m.T2(m.mul(cb, Y))
        dE_ = (1 - e) * Eb2 + e * (2 * m.k + 2.0) * Eb2 - (1 - e) * Pb - e * m.up(m.mul(Eb2, Pb - Eb2))
        nd = lambda F: wnorm(F, W); d_ = 1.0; kap = 1 / (1 - e); eps1 = e / (1 - e); beta = 1 / r; gam = 1 / (2 * r)
        mc_, mY_, mZ_, mPE_, mE_ = mcost(cb, wt, 0), costs["Y"], mcost(Zb, wt, 0), mcost(Pb - Eb2, wt, 0), mcost(Eb2, wt, 0); Kk = K if mutate != "K" else 1.0
        epsE = kap * nd(dE_)
        for _ in range(400):
            ec = np.exp(r * sg0 * (mE_ + Kk * epsE) / 2) * (r * sg0 / 2 * mc_ * epsE + nd(dc_)); eZ = beta * mY_ * ec + gam * nd(dZ_)
            eP = e * r * sg0 / 2 * eZ * (2 * mZ_ + Kk * eZ); new = d_ * (eP + eps1 * r * sg0 * (epsE * mPE_ + Kk * epsE * (eP + epsE) + mE_ * (eP + epsE))) + kap * nd(dE_)
            if abs(new - epsE) < 1e-18: break
            epsE = new
        tc, tZ, tE, tP = nd(cb - f["c"]), nd(Zb - f["Z"]), nd(Eb2 - f["E"]), nd(Pb - f["P"])
        say(np.isfinite(epsE) and tE <= epsE and tc <= ec and tZ <= eZ and tP <= eP, f"[{tag}] Lemma 1: errors E {tE:.2e} c {tc:.2e} Z {tZ:.2e} P {tP:.2e} <= eps {epsE:.2e} {ec:.2e} {eZ:.2e} {eP:.2e}")
        # Lemma 3 (near bound, inputs at every power) and a unit column
        class F_: pass
        fl = F_(); fl.r, fl.e, fl.e1, fl.w, fl.L = r, e, e / (1 - e), om, L; fl.Y, fl.c, fl.Z, fl.E, fl.P = f["Y"], f["c"], f["Z"], f["E"], f["P"]
        op = bound_C(fl, wt, J=0, jh=0)["Op"]; keep = [(p, mu) for p in range(N) for mu in range(-14, 15) if mu % 2]; Dm = m.dense(f, keep)
        sel = np.array([p * (2 * L + 1) + L + mu for p, mu in keep]); Wk = np.array([W[p, L + mu] for p, mu in keep]); meas = np.linalg.svd(W.ravel()[:, None] * Dm / Wk[None, :], compute_uv=False)[0]
        say(np.isfinite(op) and meas <= op, f"[{tag}] Lemma 3 (j = 0): |dPhi|_w on {len(keep)} unit vectors = {meas:.4f} <= near bound {op:.4f}")
        # Lemma 9: the majorant system against the true fields at x + v, and D2 Phi by polarization
        a0 = alpha0(fl); cs = tuple(costs[k] for k in ("Y", "c", "Z", "E", "P")); rv = 1e-4
        vY = pert(m.z(), 1.0) * 0 + (rng.normal(size=Y.shape) + 1j * rng.normal(size=Y.shape)) * (np.arange(N)[:, None] < 4) * (np.abs(m.mu)[None, :] < 6) * (m.mu[None, :] % 2 != 0); vY = vY / nd(vY) * rv; vw = 0.5 * rv
        f2 = Mini(e, om + vw, r, N, L).fields(Y + vY); S = (K if mutate != "lemma9" else 1.0) * rv
        sy = lemma9_system(cs, r, e, e / (1 - e), om, wt, S, a0, None, K)
        dEt, dct, dZt, dPt, dPhit = (K * nd(f2["E"] - f["E"]), K * nd(f2["c"] - f["c"]), K * nd(f2["Z"] - f["Z"]), K * nd(f2["P"] - f["P"]), K * nd(f2["Phi"] - f["Phi"]))
        g0 = a0 * cs[1] * cs[2]
        say(sy is not None and dEt <= sy["dE"] and dct <= sy["dc"] and dZt <= sy["dZ"] and dPt <= sy["dP"] and dPhit <= sy["g"] - g0,
            f"[{tag}] Lemma 9 system at S {S:.1e}: |dE| {dEt:.2e} |dc| {dct:.2e} |dZ| {dZt:.2e} |dP| {dPt:.2e} |dPhi| {dPhit:.2e}; majorants "
            + (", ".join(f"{sy[k]:.2e}" for k in ("dE", "dc", "dZ", "dP")) + f", g(S) - g(0) {sy['g'] - g0:.2e}" if sy else "none"))
        # second derivative: D2 Phi (x + v)[a, b] at |v|_* <= R* = S/2, a, b unit in |.|_*, against 2 (g(S) - g(0) - g'(0) S)/(S - R*)^2 (a_dag = 1)
        Sb = 1e-3 * K; R_ = Sb / 2; z2 = z2_star(cs, r, e, e / (1 - e), om, wt, a0, Sb, "lemma9" if mutate == "lemma9" else mutate, K)
        worst = 0.0; h_ = 2e-4
        for t in range(6):
            va = (rng.normal(size=Y.shape) + 1j * rng.normal(size=Y.shape)) * (np.arange(N)[:, None] < 4) * (np.abs(m.mu)[None, :] < 6) * (m.mu[None, :] % 2 != 0)
            vb = (rng.normal(size=Y.shape) + 1j * rng.normal(size=Y.shape)) * (np.arange(N)[:, None] < 4) * (np.abs(m.mu)[None, :] < 6) * (m.mu[None, :] % 2 != 0)
            vv = (rng.normal(size=Y.shape) + 1j * rng.normal(size=Y.shape)) * (np.arange(N)[:, None] < 4) * (np.abs(m.mu)[None, :] < 6) * (m.mu[None, :] % 2 != 0)
            va, vb, vv = [x / (K * nd(x)) for x in (va, vb, vv)]; vv *= R_ * 0.9
            Ph = lambda x: m.fields(Y + x)["Phi"]; P0_ = Ph(vv)
            d2 = (Ph(vv + h_ * (va + vb)) - Ph(vv + h_ * (va - vb)) - Ph(vv - h_ * (va - vb)) + Ph(vv - h_ * (va + vb))) / (4 * h_ * h_)
            worst = max(worst, K * nd(d2))
        say(np.isfinite(z2) and worst <= z2, f"[{tag}] Lemma 9: |D2 Phi(x + v)[a, b]|_* = {worst:.3e} <= Z2~ {z2:.3e} (radius {Sb:.1e}, a_dag 1)")
    # the two-channel model of (b) against its two limits: the block channel with weights that do not matter is the sum norm (fw.z2_forecast l1), the far channel is |.|_* without omega
    flc = fw.Fields(st, r, 151); wbig = Wt("comb", 2.0, 1e9); Qa = z2_mixed(flc, wbig, 0.0, 1.0, K=1.0)[0] * 2; ref = fw.z2_forecast(flc, 2.0, 90.0, 0, "l1")
    say(abs(Qa / ref - 1) < 0.02, f"two channels, block limit: 2 Q_a = {Qa:.1f} against the sum norm Z2 = {ref:.1f}")
    wt90 = Wt("comb", 2.0, 90.0); K90 = wt90.K()[0]; rho_ = 1e-6 * 0 + 40.0; Qb = z2_mixed(flc, wt90, rho_, 1.0, t=1e-7)[1] * 2 / rho_ ** 2
    ref = K90 * z2_star(field_costs(flc, wt90), r, flc.e, flc.e1, 1e12, wt90, alpha0(flc), 0, None, 1.0)
    say(abs(Qb / ref - 1) < 0.15, f"two channels, far limit: 2 Q_b/rho^2 = {Qb:.1f} against K Z2~ without omega = {ref:.1f} (rho {rho_:g}; the block input still adds a little)")
    # the strip: weight e^(-sigma mu) turns multiplication by f into multiplication by f(m) e^(-sigma m_mu); the cut of a block row (D1)
    Y, e, om = mini_state(rng, 1 / 98.0, 3.6, r, 8, 40, 3, 3, 3.0, st); m = Mini(e, om, r, 8, 40); f = m.fields(Y); wts = Wt("comb", 2.0, 90.0); Wd = wts.w(8, 40); nu1, Mb, Jb = 10, 3, 3
    keep = [(p, mu) for p in range(8) for mu in range(nu1 + 1, 30) if mu % 2]; Dm = m.dense(f, keep)
    rows = np.array([[(p * 81 + 40 + mu) for p in range(Jb + 1) for mu in range(-Mb, Mb + 1)]]).ravel(); Wk = np.array([Wd[p, 40 + mu] for p, mu in keep])
    meas = np.linalg.svd(Wd.ravel()[rows][:, None] * Dm[rows] / Wk[None, :], compute_uv=False)[0]
    class G_: pass
    fl = G_(); fl.r, fl.e, fl.e1, fl.w, fl.L = r, e, e / (1 - e), om, 40; fl.Y, fl.c, fl.Z, fl.E, fl.P = f["Y"], f["c"], f["Z"], f["E"], f["P"]
    best = np.inf; bestm = np.inf; nfin = 0
    for sgm in (0.2, 0.5, 1.0, 1.5, 2.0, 3.0):
        op = bound_C(fl, wts, 0, 0, sigma=sgm)["Op"]; ops = bound_C(fl, wts, 0, 0, sigma=0.0 if mutate == "strip" else sgm)["Op"]
        cut = op * np.exp(-sgm * (nu1 + 1 - Mb)); cutm = ops * np.exp(-sgm * (nu1 + 1 - Mb)); best = min(best, cut); bestm = min(bestm, cutm)
        if not np.isfinite(op) and mutate != "strip": print(f"skip strip sigma {sgm}: Op_sigma has no root"); continue
        nfin += 1; say(meas <= (cutm if mutate == "strip" else cut), f"strip sigma {sgm}: block rows of far-harmonic inputs |.|_w = {meas:.3e} <= Op_sigma e^(-sigma (nu1 + 1 - M)) = {(cutm if mutate == 'strip' else cut):.3e} (Op {(ops if mutate == 'strip' else op):.3f})")
    # D2: entrywise majorant Phi^abs(p, p'; s) and the weighted Schur test, on the far harmonics, all rows
    say(*schur_check(wts, m, f, r, e, om, nu1, mutate))
    say(nfin >= 2, f"the strip bound is finite at {nfin} of 6 weights")
    # column l2 norm is not an operator bound: a convolution with n equal taps
    n = 10; g = np.zeros(40); g[:n] = 1.0 / n; Tm = np.array([np.roll(np.r_[g, np.zeros(60)], i) for i in range(60)]).T; col = np.sqrt((g ** 2).sum()); opn = np.linalg.svd(Tm, compute_uv=False)[0]
    say(col < 0.5 and opn > 0.9, f"column l2 norm {col:.3f} is not the operator norm {opn:.3f} of convolution with {n} taps 1/{n}")
    return 0 if ok[0] else 1


def schur_check(wt, m, f, r, e, om, nu1, mutate):
    """D2: Phi^abs(p', p, s) (symbols bounded at |mu| >= max(0, nu1 + 1 - |s|), centre arrays in absolute value) dominates the matrix of d Phi entrywise for every input
    harmonic nu > nu1, and |T|_w <= sqrt(C R) with the weights of the shift"""
    N, L = m.N, m.L; Ls = L; ab = lambda F: np.abs(F); keep = [(p, mu) for p in range(N) for mu in range(nu1 + 1, 30) if mu % 2]; Dm = m.dense(f, keep)
    sh = np.arange(-Ls, Ls + 1)[None, :]; mmin = np.maximum(0, nu1 + 1 - np.abs(sh)); kk = m.k
    Asym = (1 + e * (2 * kk + 1.0)) / np.sqrt((2 * kk + 1.0) ** 2 + (om * mmin) ** 2); Bsym = 1 / np.sqrt((2 * kk + 2.0) ** 2 + (om * mmin) ** 2)
    def Aab(F): return Asym * F
    def Bab(F): g = m.z(); g[:-1] = 2 * (m.k[:-1] + 1.0) * F[1:] / m.r; return g * Bsym
    c, Y, Z, E, PE = ab(f["c"]), ab(f["Y"]), ab(f["Z"]), ab(f["E"]), ab(f["P"]) + 2 * ab(f["E"])
    mulab = lambda F, G: m.mul(F, G).real
    G = {}
    for pp in range(N):
        h = m.z(); h[pp, L] = 1; h = h.real; dE = m.z().real; dZ = m.z().real; ch = mulab(c, h)
        for _ in range(N + 4):
            dP = mulab(Y, h) + e * m.up(mulab(Z, dZ)).real; dE = m.Dop(dP + m.e1 * m.up(mulab(E, dP)).real + m.e1 * m.up(mulab(PE, dE)).real).real
            dc = mulab(c, m.I(dE).real); dZ = Bab(mulab(dc, Y) + ch).real; out = Aab(mulab(dc, Z) + mulab(c, dZ)).real
        G[pp] = out
    dom = True; worst = 0.0
    for i, (p, mu) in enumerate(keep):
        col = np.abs(Dm[:, i]).reshape(N, 2 * L + 1); g = G[p]
        # shift s = mu_out - nu: compare col[p_out, nu + s] with g[p_out, s]
        for s_ in range(-Ls, Ls + 1):
            if abs(mu + s_) > L: continue
            d = col[:, L + mu + s_] - g[:, L + s_] * (1 if mutate != "schur" else 0.5)
            worst = max(worst, float(d.max())); dom &= bool((d <= 1e-12 * max(1.0, np.abs(g).max())).all())
    j0 = wt.Jp
    rho = lambda dp, ds: (1 + (np.abs(dp) + np.abs(ds)) / (j0 + nu1)) ** wt.s if wt.kind == "comb" else (1 + np.abs(dp) / (wt.Jp + 0)) ** wt.s * np.exp(wt.sigma * np.abs(ds))
    Cs = []; R = np.zeros(N)
    for pp in range(N):
        tab = np.array([[G[pp][p, L + s_] * rho(p - pp, s_) for s_ in range(-Ls, Ls + 1)] for p in range(N)]); Cs.append(tab.sum()); R += tab.sum(1) * 0 + 0
    Rm = max(sum(sum(G[pp][p, L + s_] * rho(p - pp, s_) for s_ in range(-Ls, Ls + 1)) for pp in range(N)) for p in range(N)); Cm = max(Cs)
    W = wt.w(N, L); Wk = np.array([W[p, L + mu] for p, mu in keep]); meas = np.linalg.svd(W.ravel()[:, None] * Dm / Wk[None, :], compute_uv=False)[0]
    return dom and meas <= np.sqrt(Cm * Rm), f"D2 entrywise majorant holds ({dom}, worst excess {worst:.1e}); far-harmonic columns: measured |T|_w {meas:.3e} <= sqrt(C R) = {np.sqrt(Cm * Rm):.3e} (C {Cm:.3e}, R {Rm:.3e})"


# ---------------------------------------------------------------- the table of weights

def price_rows(states, block, o):
    """kind price: for each weight and state, K, Z2~ (radius 0.01 and 0), K Z2~, the far bound (J 90), and |X'|_w of the block (when --block is given)"""
    rows = []; J = 90; r = 0.04
    fam = [("l1", None)] + [("H", Wt("comb", s_, a, b)) for s_, a, b in ((2, 90, 90), (2, 45, 45), (2, 20, 20), (3, 45, 45), (1.5, 45, 45), (2, 45, 90), (2, 90, 45), (2, 30, 90), (2, 60, 30), (2, 20, 90), (2, 90, 20), (2, 180, 180))] \
        + [("H", Wt("pe", s_, a, sigma=sg)) for s_, a, sg in ((2, 45, 0.02), (2, 20, 0.02), (2, 20, 0.05), (2, 45, 0.05), (2, 10, 0.05), (2, 20, 0.1), (2, 45, 0.1))]
    z = np.load(block) if block else None
    for f in states:
        fl = fw.Fields(f, r, 151); D = fl.D; a0 = alpha0(fl); zz = z if (z is not None and abs(float(z["D"]) - D) < 1) else None
        for kind, wt in fam:
            if kind == "l1":
                z2 = [fw.z2_forecast(fl, 2.0, 90.0, rad, "l1") for rad in (1e-2, 0)]; far = fw.bound_high(fl, J, 2.0, 90.0, kind="l1")["Op"]; Kc = 1.0; name = "l1"; X = np.nan; Kpar = np.nan
                if zz is not None: X = fw.block_report(zz, o["state"], 0.0, 1.0)[0]["inv_l1"]
            else:
                cs = field_costs(fl, wt); Kc = wt.K()[0]; name = wt.name()
                z2 = [z2_star(cs, r, fl.e, fl.e1, fl.w, wt, a0, rad) for rad in (1e-2, 0)]; far = bound_C(fl, wt, J)["Op"]; X = np.nan
                Kpar = K_parity(wt, int(3 * max(wt.Jp, wt.Jm) + 40)) if wt.kind == "comb" else np.nan
                if zz is not None: X = block_inv(zz, o["state"], wt)
            for nm, v in (("K", Kc), ("Z2tilde_rad0.01", z2[0]), ("Z2tilde_rad0", z2[1]), ("K_Z2tilde_rad0.01", Kc * z2[0]), ("K_Z2tilde_rad0", Kc * z2[1]), ("far_bound", far), ("Xinv_w", X), ("net_Xinv_K_Z2_rad0", X * Kc * z2[1]), ("K_parity", Kpar), ("net_Xinv_Kpar_Z2_rad0", X * Kpar * z2[1])):
                if not np.isfinite(v): continue
                rows.append(["price", D, r, name, nm, v]); print(rows[-1], flush=True)
    return rows


def block_inv(z, state, wt):
    """|X'|_w of the block for a weight of this file: block_report with its weights"""
    old = fw.weights; fw.weights = lambda N, L, s, J0: wt.w(N, L)
    try: return fw.block_report(z, state, 0.0, 1.0)[0]["inv_w"]
    finally: fw.weights = old


# ---------------------------------------------------------------- the rest-to-rest operator in H (Lemma E's d)

def dsec_rows(block, kcols, s_=2.0, J0s=(90.0, 45.0)):
    import io, contextlib
    rows = []
    for J0 in J0s:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf): out = cmd_dsec([block, kcols], {"s": str(s_), "J0": str(J0)})
        rows += [["dsec", 100, 0.04, f"comb s{s_:g} Jp{J0:g} Jm{J0:g}", k, v] for k, v in out.items()]
    return rows


def cmd_dsec(a, o):
    """|T_FF|_w on the computed section: T_FF = (1 - P) d Phi on the columns outside the block, from B (the block and next columns of far_weighted.py block) and
    K (columns at powers >= J + 2, far_weighted.py matrix); against the largest column in |.|_w, the largest column in l1, and the way the regions combine"""
    s_, J0 = float(o.get("s", 2)), float(o.get("J0", 90)); zb, zk = np.load(a[0]), np.load(a[1]); J, M = int(zb["J"]), int(zb["M"]); N, L = int(zb["N"]), int(zb["L"])
    wt = Wt("comb", s_, J0); W = wt.w(N, L); S_ = lambda c: np.conj(c[:, ::-1]); cols = []; kind = []; key = []
    def pad(c, Lc): return np.pad(c, ((0, 0), (L - Lc, L - Lc)))
    for (q, nu), c in zip(zb["keys"], zb["K"]):
        if q <= J and nu <= M: continue
        for sgn in (1, -1):
            cols.append(c if sgn > 0 else S_(c)); kind.append("N"); key.append((int(q), sgn * int(nu)))
    for (q, nu), c in zip(zk["keys"], zk["K"]):
        for sgn in (1, -1):
            cc = pad(c, int(zk["L"])); cols.append(cc if sgn > 0 else S_(cc)); kind.append("H"); key.append((int(q), sgn * int(nu)))
    kind = np.array(kind); P = np.arange(N)[:, None]; mu = np.arange(-L, L + 1)[None, :]; inblock = ((P <= J) & (np.abs(mu) <= M)).ravel()
    Cm = np.array([c.ravel() for c in cols]).T; Cm[inblock, :] = 0; wv = W.ravel(); wc = np.array([W[q, L + nu] for q, nu in key])
    Tw = (wv[:, None] * Cm) / wc[None, :]
    from scipy.sparse.linalg import svds
    nrm = lambda X: float(svds(X, k=1, return_singular_vectors=False)[0]) if X.shape[1] > 1 else float(np.linalg.norm(X))
    out = {"all": nrm(Tw), "N": nrm(Tw[:, kind == "N"]), "H": nrm(Tw[:, kind == "H"])}
    colw = np.sqrt((np.abs(Tw) ** 2).sum(0)); coll1 = (np.abs(Cm) * (np.ones((len(wv), 1)))).sum(0)
    out.update(maxcol_w=float(colw.max()), maxcol_w_N=float(colw[kind == "N"].max()), maxcol_w_H=float(colw[kind == "H"].max()), maxcol_l1=float(coll1.max()),
               sqrt_sum_sq=float(np.sqrt(out["N"] ** 2 + out["H"] ** 2)), ncols=len(key))
    for k, v in out.items(): print(f"dsec {k} {v:.6g}")
    return out


# ---------------------------------------------------------------- (b): block perturbation in the weighted sum norm, far perturbation in H (two channels)

def z2_mixed(fl, wt, rho, cB=1.0, t=1e-4, keep=True, K=None):
    """second-order coefficient of |Phi(x + v) - Phi(x)| for v = (s_a, s_b) t with s_a = 1 (block part, norm |.|_{1,w} = sum |f| w) and s_b = rho (far part, |.|_w);
    a perturbation field is a pair (a, b): a in l1_w (an algebra, product cost 1), b in H (cost K; l1_w x H -> H costs 1). A centre field costs |f|_{1,w} on a and M_s(f; 0) on b
    (keep) or M_s on both (convert: l1_w -> H). Output on the block rows: a + cB b. Returns (Q_a, Q_b, Q) with Q = (Q_a + cB Q_b)/(1 + rho)^2 and the same for the pure systems"""
    K = wt.K()[0] if K is None else K; r, e, e1, w = fl.r, fl.e, fl.e1, fl.w; ru = r * wt.sg(0); a0 = alpha0(fl)
    cb = lambda F: (float(np.abs(F).sum()) + wt.eps(F, 0)) if keep else mcost(F, wt, 0)
    ca = {k: cb(F) for k, F in zip("YcZEP", (fl.Y, fl.c, fl.Z, fl.E, fl.P))}; cm = {k: mcost(F, wt, 0) for k, F in zip("YcZEP", (fl.Y, fl.c, fl.Z, fl.E, fl.P))}
    PEc = (ca["P"] + ca["E"], cm["P"] + cm["E"])
    mul = lambda x, y: (x[0] * y[0], x[0] * y[1] + x[1] * y[0] + K * x[1] * y[1]); add_ = lambda *xs: (sum(x[0] for x in xs), sum(x[1] for x in xs)); sc = lambda c, x: (c * x[0], c * x[1])
    cen = lambda k, x: (ca[k] * x[0], cm[k] * x[1])
    def run(tt):
        v = (tt, rho * tt); xw = tt / w; gw = 1 / (1 - xw); dE = (0.0, 0.0)
        def expm1(dE_):
            x = sc(ru / 2, dE_); em1 = (0.0, 0.0); term = (1.0, 0.0)
            for n in range(1, 12): term = sc(1.0 / n, mul(term, x)) if n > 1 else x; em1 = add_(em1, term)
            return em1
        def dZf(em1): return sc(1 / r, add_(sc(gw, cen("c", add_(cen("Y", em1), v, mul(em1, v)))), (ca["c"] * ca["Y"] * xw * gw, 0.0)))
        for _ in range(4000):
            dZ = dZf(expm1(dE)); dP = add_(cen("Y", v), sc(0.5, mul(v, v)), sc(e * ru, add_(cen("Z", dZ), sc(0.5, mul(dZ, dZ)))))
            new = add_(dP, sc(e1 * ru, add_((PEc[0] * dE[0], PEc[1] * dE[1]), cen("E", add_(dP, dE)), mul(dE, add_(dP, dE)))))
            if abs(new[0] - dE[0]) + abs(new[1] - dE[1]) < 1e-18 * (1 + abs(new[0]) + abs(new[1])): dE = new; break
            dE = new
        em1 = expm1(dE); dZ = dZf(em1)
        return sc(a0, add_(sc(gw, cen("c", add_(cen("Z", em1), dZ, mul(em1, dZ)))), (ca["c"] * ca["Z"] * xw * gw, 0.0)))
    f1, f2 = run(t), run(2 * t); Qa, Qb = [(f2[i] - 2 * f1[i]) / (2 * t * t) for i in (0, 1)]
    return Qa, Qb, (Qa + cB * Qb) / (1 + rho) ** 2


def y0_rows(state, r=0.04):
    """kind y0: |F(x)|_w / |F(x)|_1 of the residual F = Y - Phi(Y) of the stored centre with its powers above Jc cut (Jc 20 and 40; at 40 and above it is the residual of the cut in
    harmonics, M 13, which the state's own solve leaves), for the weights of the table; the ratio of Y0 in H to Y0 in the sum norm for a residual of this kind"""
    fl = fw.Fields(state, r, 151); rows = []; l1 = lambda F: float(np.abs(F).sum())
    for Jc in (20, 40):
        Y = fl.Y.copy(); Y[Jc + 1:] = 0; Yn, _ = fw.ls.phi(fl.b, Y); F = Y - Yn
        for J0 in (90.0, 45.0, 20.0):
            rows.append(["y0", fl.D, r, f"comb s2 Jp{J0:g} Jm{J0:g}", f"ratio_w_over_l1_Jc{Jc}", wnorm(F, Wt("comb", 2.0, J0).w(151, fl.L)) / l1(F)])
    return rows


def k_rows():
    rows = []
    for J0 in (90.0, 45.0):
        wt = Wt("comb", 2.0, J0)
        for n in (200, 300, 450, 600): rows.append(["K", 0, 0, wt.name(), f"K_sharp_nmax{n}", wt.K(n)[0]])
        rows += [["K", 0, 0, wt.name(), "K_proved_2^(s+1/2)", np.sqrt(2) * wt.K_two_s()], ["K", 0, 0, wt.name(), "K_proved_2^s", wt.K_two_s()], ["K", 0, 0, wt.name(), "K_parity_nmax450", K_parity(wt, 450)]]
    return rows


def mixed_rows(state, r=0.04):
    fl = fw.Fields(state, r, 151); rows = []
    for J0 in (90.0, 45.0):
        wt = Wt("comb", 2.0, J0)
        for rho in (0.03, 0.1, 0.3):
            for cB in (1.0, 36.0):
                Qa, Qb, Q = z2_mixed(fl, wt, rho, cB); rows.append(["mixed", fl.D, r, wt.name(), f"Z2_rho{rho:g}_cB{cB:g}", 2 * Q])
        rows.append(["mixed", fl.D, r, wt.name(), "Z2_pure_block_channel", 2 * z2_mixed(fl, wt, 0.0, 1.0)[0]])
    return rows


# ---------------------------------------------------------------- D2 at D 100: the sums of Phi^abs for the far harmonics

def cmd_phiabs(a, o):
    """kind phiabs: Phi^abs(p'; p, s) for every input power p' <= J + 1 on the stored centre (fields at N powers, harmonics to L) with the symbols bounded at |mu| >= max(0, nu1 + 1 - |s|), and
    the column sums C, the row sums R and sqrt(C R) with the weight factor (1 + (|p - p'| + |s|)/(J0 + nu1))^s of D2 (comb weights J0 = Jp = Jm); also the l1 column sum (the second program's)"""
    nu1, J, Nw, Ls = int(o.get("nu1", 91)), int(o.get("J", 90)), int(o.get("N", 100)), int(o.get("Ls", 100)); J0s = [float(x) for x in o.get("J0", "90,45").split(",")]; s_ = float(o.get("s", 2))
    fl = fw.Fields(a[0], 0.04, 151, int(o.get("Lf", 40))); r, e, om = fl.r, fl.e, fl.w; Lf = fl.L; m = Mini(e, om, r, Nw, Ls)
    emb = lambda F: np.abs(np.pad(F[:Nw], ((0, 0), (Ls - Lf, Ls - Lf))))
    c, Y, Z, E = emb(fl.c), emb(fl.Y), emb(fl.Z), emb(fl.E); PE = emb(fl.P) + 2 * emb(fl.E)
    sh = np.arange(-Ls, Ls + 1)[None, :]; mmin = np.maximum(0, nu1 + 1 - np.abs(sh)); kk = m.k
    Asym = (1 + e * (2 * kk + 1.0)) / np.sqrt((2 * kk + 1.0) ** 2 + (om * mmin) ** 2); Bsym = 1 / np.sqrt((2 * kk + 2.0) ** 2 + (om * mmin) ** 2)
    def Bab(F): g = m.z().real; g[:-1] = 2 * (m.k[:-1] + 1.0) * F[1:] / r; return g * Bsym
    mulab = lambda F, G: m.mul(F, G).real; G = {}; t0 = time.time()
    for pp in range(J + 2):
        h = m.z().real; h[pp, Ls] = 1.0; dE = m.z().real; dZ = m.z().real; ch = mulab(c, h); prev = None
        for _ in range(Nw + 5):
            dP = mulab(Y, h) + e * m.up(mulab(Z, dZ)).real; dE = m.Dop(dP + m.e1 * m.up(mulab(E, dP)).real + m.e1 * m.up(mulab(PE, dE)).real).real
            dc = mulab(c, m.I(dE).real); dZ = Bab(mulab(dc, Y) + ch); out = Asym * (mulab(dc, Z) + mulab(c, dZ))
            if prev is not None and np.abs(out - prev).sum() < 1e-14 * max(np.abs(out).sum(), 1e-300): break
            prev = out
        G[pp] = out
        if pp % 10 == 0: print(f"[{time.time() - t0:5.0f} s] input power {pp}", flush=True)
    rows = []; l1c = max(float(G[pp].sum()) for pp in G)
    pgrid = np.arange(Nw)[:, None]; sgrid = np.arange(-Ls, Ls + 1)[None, :]
    for J0 in J0s:
        Cc = 0.0; Rr = np.zeros(Nw)
        for pp in G:
            rho = (1 + (np.abs(pgrid - pp) + np.abs(sgrid)) / (J0 + nu1)) ** s_; t = G[pp] * rho; Cc = max(Cc, float(t.sum())); Rr += t.sum(1)
        rows += [["phiabs", fl.D, 0.04, f"comb s{s_:g} J0 {J0:g} nu1 {nu1}", k, v] for k, v in (("C", Cc), ("R", float(Rr.max())), ("sqrtCR", float(np.sqrt(Cc * Rr.max())))) ]
    rows.append(["phiabs", fl.D, 0.04, f"nu1 {nu1}", "l1_column_sum_max", l1c])
    for x in rows: print(x)
    if o.get("out"):
        new = not (os.path.exists(o["out"]) and "append" in o)
        with open(o["out"], "w" if new else "a", newline="") as h:
            w_ = csv.writer(h)
            if new: w_.writerow(["kind", "D", "r", "weight", "name", "value"])
            w_.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in row] for row in rows])
    return rows


def cmd_price(a, o):
    rows = price_rows(a, o.get("block"), o) + k_rows() + y0_rows(a[0]) + mixed_rows(a[0])
    if o.get("kcols"): rows += dsec_rows(o["block"], o["kcols"])
    with open(o["out"], "w", newline="") as h:
        w = csv.writer(h); w.writerow(["kind", "D", "r", "weight", "name", "value"]); w.writerows([[x if isinstance(x, str) else f"{x:.6g}" for x in row] for row in rows])


def main(argv):
    o = dict(x[2:].split("=", 1) if "=" in x else (x[2:], "") for x in argv if x.startswith("--")); pos = [x for x in argv if not x.startswith("--")]
    if pos and pos[0] == "check": return check(o)
    if pos and pos[0] == "price": cmd_price(pos[1:], o); return 0
    if pos and pos[0] == "dsec": cmd_dsec(pos[1:], o); return 0
    if pos and pos[0] == "phiabs": cmd_phiabs(pos[1:], o); return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
