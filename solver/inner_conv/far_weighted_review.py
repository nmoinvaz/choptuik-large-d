#!/usr/bin/env python3
"""far_weighted_review.py: an independent check of the lemmas of proof/A_far_weighted_lemmas.md (#89, review: proof/A_far_weighted_lemmas_review.md).
*numerical evidence*, float64. It imports nothing from far_weighted.py or far_weighted_quad.py. Needs numpy and scipy. No longdouble (runs on ARM Macs).
The states are data: the .npz files of conv.py (`conv.py zero first 40 0.06 5,9 --out=z0.npz`, then
`conv.py go z0.npz 9:60:0.05:inf,13:90:0.05:inf,13:90:0.05:200,13:90:0.05:100 --name=first --out=u`, about 6 minutes).

Weight w = (1 + (p + |mu|)/J0)^s on p >= 0, mu in Z; |F|_w^2 = sum |F|^2 w^2.

    far_weighted_review.py check [--state=u_13_90_100.npz] [--mutate=NAME]    exit 1 when a check fails (about 3 minutes with a state, 40 s without)
    far_weighted_review.py K [--J0=90] [--P=900] [--Mu=2500] [--Mn=900]       the sharp product constant over a grid, and where its maximum is
    far_weighted_review.py rows --state=u_13_90_100.npz                       two rows of data/far_weighted_quad.csv (K_sharp_nmax600, phiabs C R sqrtCR at nu1 27) from this file's own code
    far_weighted_review.py lemma9 --state=S [--J0=15 --amp=0.25 --second=1 --S2=0.02] [--mutate=NAME]   Lemma 9 against exact increments (3 minutes)
    far_weighted_review.py dsum                                              the sum of squares of region norms of section 2 E', from the CSV values
Mutations (each makes `check` exit 1): K (K = 1 in the product test), eps (no commutator term in the multiplier), sg (no weight gain of u), schur (kernel halved),
col (a column norm in place of the Schur bound), sym (a kernel that is not symmetric in the shift), eq (the equations without the e terms), strip (no strip shift in Op_sigma),
and with --lemma9=1: eighth9 (the majorant of Lemma 9 divided by 8), K2 (K left out of the products of two perturbations: not detected, see the note), om (the first-order term of omega dropped), K9 (K = 1 in Lemma 9)."""
import os
import sys

import numpy as np
from scipy.signal import fftconvolve


# ---------------------------------------------------------------- weight, product constant

def wgt(P, L, J0, s):
    p = np.arange(P)[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]
    return (1 + (p + mu) / J0) ** s


def K_grid(J0, s, P, Mu, Mn, trunc=None):
    """K(n) = w(n) (sum_m w(m)^-2 w(n - m)^-2)^(1/2) for n = (p, mu), p <= P, 0 <= mu <= Mn; the sum over m has p_m in [0, p] and |mu_m| <= Mu (trunc: the sum is cut at |mu_m| <= trunc, the way a square section does it)"""
    Mu = trunc or Mu
    a = wgt(P + 1, Mu, J0, s) ** -2.0; c = fftconvolve(a, a)[:P + 1, 2 * Mu:2 * Mu + Mn + 1]
    pn = np.arange(P + 1)[:, None]; mn = np.arange(Mn + 1)[None, :]
    return (1 + (pn + mn) / J0) ** s * np.sqrt(c)


def K_parity_grid(J0, s, P, Mu, Mn):
    """the same with the harmonics of m restricted to the parity classes of the fields (odd x odd, even x even, even x odd): the sup over the three pairs"""
    a = wgt(P + 1, Mu, J0, s) ** -2.0; par = (np.arange(-Mu, Mu + 1) % 2)[None, :]; best = np.zeros((P + 1, Mn + 1))
    for pa, pb in ((1, 1), (0, 0), (0, 1), (1, 0)):
        c = fftconvolve(a * (par == pa), a * (par == pb))[:P + 1, 2 * Mu:2 * Mu + Mn + 1]; best = np.maximum(best, c)
    pn = np.arange(P + 1)[:, None]; mn = np.arange(Mn + 1)[None, :]
    return (1 + (pn + mn) / J0) ** s * np.sqrt(best)


def winv2(J0, s, T=2_000_000):
    """|w^-1|_2^2 = sum_t (2t + 1) (1 + t/J0)^(-2s): the number of (p >= 0, mu) with p + |mu| = t is 2t + 1, plus the integral of the tail"""
    t = np.arange(T, dtype=float); x = 1 + T / J0
    tail = (2 * T + 1) * J0 / (2 * s - 1) * x ** (1 - 2 * s) + 2 * J0 ** 2 / ((2 * s - 1) * (2 * s - 2)) * x ** (2 - 2 * s)
    return float(((2 * t + 1) * (1 + t / J0) ** (-2 * s)).sum() + tail)


def pair_ratio(f, g, w):
    """|fg|_w / (|f|_w |g|_w) for arrays f, g on [0, Pf) x [-L, L] and a weight function on the product's index set"""
    fg = fftconvolve(f, g); Pf, M = fg.shape[0], (fg.shape[1] - 1) // 2
    wo = w(Pf, M); wi = w(f.shape[0], (f.shape[1] - 1) // 2)
    return float(np.sqrt((np.abs(fg * wo) ** 2).sum()) / (np.sqrt((np.abs(f * wi) ** 2).sum()) * np.sqrt((np.abs(g * wi) ** 2).sum())))


def best_pair(J0, s, P, Mh, its, seed):
    """alternating maximization of |fg|_w / (|f|_w |g|_w): for fixed g the best f is the top singular vector of F -> W (g * (F / W)) (F = f W), found by power iteration
    on the operator and its adjoint with fft convolutions; then g takes the place of f"""
    rng = np.random.default_rng(seed); wi = wgt(P, Mh, J0, s); wo = wgt(2 * P - 1, 2 * Mh, J0, s)
    T = lambda g, F: fftconvolve(g, F / wi) * wo
    Tadj = lambda g, y: fftconvolve(y * wo, np.conj(g[::-1, ::-1]))[P - 1:2 * P - 1, 2 * Mh:4 * Mh + 1] / wi
    g = (rng.normal(size=(P, 2 * Mh + 1)) + 1j * rng.normal(size=(P, 2 * Mh + 1))) * np.exp(-0.15 * (np.arange(P)[:, None] + np.abs(np.arange(-Mh, Mh + 1))[None, :]))
    g /= np.sqrt((np.abs(g * wi) ** 2).sum()); val = 0.0; f = g
    for _ in range(its):
        F = g * wi + 1e-3 * (rng.normal(size=g.shape) + 1j * rng.normal(size=g.shape))
        for _ in range(40):
            F = Tadj(g, T(g, F)); F = F / np.sqrt((np.abs(F) ** 2).sum())
        f = F / wi; val = pair_ratio(f, g, lambda a, b: wgt(a, b, J0, s)); g = f / np.sqrt((np.abs(f * wi) ** 2).sum())
    return val, f, g


# ---------------------------------------------------------------- multiplier (Lemma B)

def sup_torus(F, Ng=512):
    """sup over |x| = 1 and all theta of |sum F[p, mu] x^p e^(i mu theta)|: a grid maximum, and the same plus a Lipschitz margin that makes it an upper bound"""
    N, M = F.shape; L = (M - 1) // 2; A = np.zeros((Ng, Ng), complex)
    for k in range(M): A[:N, (k - L) % Ng] += F[:, k]
    g = float(np.abs(np.fft.ifft2(A) * Ng * Ng).max()); p = np.arange(N)[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]
    return g, g + np.pi / Ng * float((np.abs(F) * (p + mu)).sum())


def eps_s(F, J0, s, j, mutate=None):
    if mutate == "eps": return 0.0
    N, M = F.shape; L = (M - 1) // 2; p = np.arange(N)[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]
    return float((np.abs(F) * ((1 + (p + mu) / (J0 + j)) ** s - 1)).sum())


def M_s(F, J0, s, j, mutate=None):
    return sup_torus(F)[1] + eps_s(F, J0, s, j, mutate)


def mult_norm_section(F, J0, s, j, Pg, Mg):
    """the norm of g -> W (f g) on g supported on p in [j, j + Pg), |mu| <= Mg (weighted on both sides): the largest singular value of a dense section"""
    Pf, Mf = F.shape[0], (F.shape[1] - 1) // 2; Po, Mo = j + Pg + Pf - 1, Mg + Mf
    wi = wgt(j + Pg, Mg, J0, s); wo = wgt(Po, Mo, J0, s); cols = []
    for p in range(j, j + Pg):
        for m in range(-Mg, Mg + 1):
            e = np.zeros((j + Pg, 2 * Mg + 1), complex); e[p, m + Mg] = 1; cols.append((fftconvolve(F, e) * wo).ravel() / wi[p, m + Mg])
    return float(np.linalg.svd(np.array(cols).T, compute_uv=False)[0])


# ---------------------------------------------------------------- the equations (A_all_box_second.md section 1), written again

class Eq:
    """scaled arrays F[p, mu + L] (the coefficient of u^p e^(i mu theta) times r^p)"""
    def __init__(s, e, om, r, N, L):
        s.e, s.e1, s.w, s.r, s.N, s.L = e, e / (1 - e), om, r, N, L; s.mu = np.arange(-L, L + 1)[None, :]; s.k = np.arange(N)[:, None]

    def z(s): return np.zeros((s.N, 2 * s.L + 1), complex)
    def mul(s, F, G): return fftconvolve(F, G)[:s.N, s.L:3 * s.L + 1]
    def up(s, F): g = s.z(); g[1:] = s.r * F[:-1]; return g
    def half_int(s, F): g = s.z(); g[1:] = s.r * F[:-1] / (2 * s.k[1:]); return g
    def Dop(s, F): return F / (1 + s.e1 * (2 * s.k + 2.0))
    def A(s, F): return (1 + s.e * (2 * s.k + 1.0)) * F / (2 * s.k + 1.0 + 1j * s.mu * s.w)
    def B(s, F): g = s.z(); g[:-1] = 2 * (s.k[:-1] + 1.0) * F[1:] / s.r; return g / (2 * s.k + 2.0 + 1j * s.mu * s.w)

    def expo(s, g):
        c = s.z(); c[0, s.L] = 1; t = c.copy()
        for n in range(1, s.N + 2): t = s.mul(t, g) / n; c = c + t
        return c

    def fields(s, Y, its=400):
        E = s.z(); Z = s.z()
        for _ in range(its):
            c = s.expo(s.half_int(E)); Zn = s.B(s.mul(c, Y)); P = (s.mul(Y, Y) + s.e * s.up(s.mul(Zn, Zn))) / 2
            En = s.Dop(P + s.e1 * s.up(s.mul(E, P - E))); d = max(np.abs(Zn - Z).max(), np.abs(En - E).max()); Z, E = Zn, En
            if d < 1e-17: break
        c = s.expo(s.half_int(E)); P = (s.mul(Y, Y) + s.e * s.up(s.mul(Z, Z))) / 2
        return dict(Y=Y, E=E, c=c, Z=Z, P=P, Phi=s.A(s.mul(c, Z)))

    def dphi(s, f, h):
        """d Phi h in the direction h of Y: the causal system of A_all_box_second.md section 7, iterated N + 4 times"""
        dE = s.z(); dZ = s.z(); ch = s.mul(f["c"], h); PE = f["P"] - 2 * f["E"]; prev = None
        for _ in range(s.N + 4):
            dP = s.mul(f["Y"], h) + s.e * s.up(s.mul(f["Z"], dZ))
            dE = s.Dop(dP + s.e1 * s.up(s.mul(f["E"], dP)) + s.e1 * s.up(s.mul(PE, dE)))
            dc = s.mul(f["c"], s.half_int(dE)); dZ = s.B(s.mul(dc, f["Y"]) + ch); out = s.A(s.mul(dc, f["Z"]) + s.mul(f["c"], dZ))
            if prev is not None and np.abs(out - prev).max() < 1e-16 * max(1.0, np.abs(out).max()) and _ > 12: break
            prev = out
        return out


def load_Y(path, r, N, L):
    """Y[p, mu] of a conv.py state at the scale r (coefficient of u^p times r^p), omega, e; a data file, read with conv.py's own loader"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import conv
    st, x = conv.load(path); D, w = st.unpack(x); Ls = st.L; sc = (r / st.rho) ** np.arange(st.J + 1.0)
    Y = np.zeros((N, 2 * L + 1), complex); n = min(N, st.J + 1)
    Y[:n, L - Ls:L + Ls + 1] = (D[:n] * sc[:n, None])[:, :2 * Ls + 1]
    return Y, float(w), st.e


# ---------------------------------------------------------------- D2: the kernel of absolute values and the Schur test

def kernel_abs(eq, f, nu1, Nout, sym_break=False):
    """Phi^abs(p; p', s) for every input power p' < Nin: the recursion of d Phi with the centre arrays in absolute value, P - 2E as |P| + 2|E|, and the symbols bounded at |mu| >= max(0, nu1 + 1 - |s|)"""
    L, N = eq.L, eq.N; sh = np.arange(-L, L + 1)[None, :]; mm = np.maximum(0, nu1 + 1 - np.abs(sh)); k = eq.k
    As = (1 + eq.e * (2 * k + 1.0)) / np.sqrt((2 * k + 1.0) ** 2 + (eq.w * mm) ** 2); Bs = 1 / np.sqrt((2 * k + 2.0) ** 2 + (eq.w * mm) ** 2)
    ab = {n: np.abs(f[n]) for n in ("c", "Y", "Z", "E")}; PE = np.abs(f["P"]) + 2 * np.abs(f["E"]); mul = lambda F, G: fftconvolve(F, G)[:N, L:3 * L + 1]
    G = {}
    for pp in range(Nout):
        h = np.zeros((N, 2 * L + 1)); h[pp, L] = 1; dE = np.zeros_like(h); dZ = np.zeros_like(h); ch = mul(ab["c"], h)
        for _ in range(N + 4):
            dP = mul(ab["Y"], h) + eq.e * eq.up(mul(ab["Z"], dZ)).real
            dE = eq.Dop(dP + eq.e1 * eq.up(mul(ab["E"], dP)).real + eq.e1 * eq.up(mul(PE, dE)).real).real
            dc = mul(ab["c"], eq.half_int(dE).real); b = eq.z().real; b[:-1] = 2 * (k[:-1] + 1.0) * (mul(dc, ab["Y"]) + ch)[1:] / eq.r
            dZ = b * Bs; out = As * (mul(dc, ab["Z"]) + mul(ab["c"], dZ))
        G[pp] = out if not sym_break else out * (1 + 0.3 * np.sign(sh))
    return G


def schur_bound(G, J0, s, nu1, N, L):
    p = np.arange(N)[:, None]; sh = np.arange(-L, L + 1)[None, :]; C = 0.0; Rr = np.zeros(N)
    for pp, g in G.items():
        t = g * (1 + (np.abs(p - pp) + np.abs(sh)) / (J0 + nu1)) ** s; C = max(C, float(t.sum())); Rr += t.sum(1)
    return C, float(Rr.max()), float(np.sqrt(C * Rr.max()))


def section_matrix(eq, f, cols, J0, s):
    """W (d Phi) W^-1 on the unit vectors cols = [(p', nu)]: dense, rows all (p, mu)"""
    W = wgt(eq.N, eq.L, J0, s); M = []
    for (p, nu) in cols:
        h = eq.z(); h[p, eq.L + nu] = 1; M.append((W * eq.dphi(f, h)).ravel() / W[p, eq.L + nu])
    return np.array(M).T


# ---------------------------------------------------------------- checks

def check(o):
    mutate = o.get("mutate"); ok = [True]; rng = np.random.default_rng(11)

    def say(c, m): print(("ok   " if c else "FAIL ") + m, flush=True); ok[0] &= bool(c)
    # P1: the product constant. Random pairs and alternating-maximum pairs never exceed the sharp K at the reach of the section; the proved constant 2^s |w^-1|_2 is above the sharp one.
    for J0, s in ((90.0, 2.0), (45.0, 2.0), (3.0, 2.0)):
        P, Mh = (10, 8) if J0 > 10 else (12, 12)
        Kg = K_grid(J0, s, 2 * P, 400, 2 * Mh + 2); Ksec = 1.0 if mutate == "K" else float(Kg[:2 * P, :2 * Mh + 1].max())
        rs = [pair_ratio(rng.normal(size=(P, 2 * Mh + 1)) + 1j * rng.normal(size=(P, 2 * Mh + 1)), rng.normal(size=(P, 2 * Mh + 1)) + 0j, lambda a, b: wgt(a, b, J0, s)) for _ in range(20)]
        bp, f_, g_ = best_pair(J0, s, P, Mh, 6, 1)
        Kp = 2 ** s * np.sqrt(winv2(J0, s))
        say(max(rs) <= Ksec and bp <= Ksec and Ksec <= Kp, f"[J0 {J0:g}] product |fg|_w/(|f|_w|g|_w): random {max(rs):.3f}, alternating maximum {bp:.3f} <= K of the section's reach {Ksec:.3f} <= proved 2^s|w^-1|_2 {Kp:.2f}")
    Kg = K_grid(90.0, 2.0, 900, 2500, 900); i = np.unravel_index(np.argmax(Kg), Kg.shape); Kpar = K_parity_grid(90.0, 2.0, 400, 1200, 500).max()
    say(89.9 < Kg.max() < 90.1, f"[J0 90] sharp K over p <= 900, |mu| <= 900: {Kg.max():.3f} at (p, mu) = {tuple(int(x) for x in i)}, |n|_1 = {int(sum(i))}; K at |n|_1 >= 1200: {Kg[(np.arange(901)[:, None] + np.arange(901)[None, :]) >= 1200].max():.2f}; parity K {Kpar:.2f}")
    # P2: multiplier norm on a section against M_s(f; j) for every g on p >= j
    worst = 0.0
    for J0, s, j, amp in ((3.0, 2.0, 0, 0.4), (3.0, 2.0, 2, 0.4), (6.0, 2.0, 0, 0.5), (2.0, 1.5, 1, 0.3), (90.0, 2.0, 0, 0.5)):
        F = (rng.normal(size=(4, 7)) + 1j * rng.normal(size=(4, 7))) * amp * np.exp(-0.3 * (np.arange(4)[:, None] + np.abs(np.arange(-3, 4))[None, :]))
        Fm = F.copy()
        for _ in range(60):   # push the multiplier toward the worst case by random search on the section norm
            Fn = Fm + 0.1 * amp * (rng.normal(size=F.shape) + 1j * rng.normal(size=F.shape)) * np.exp(-0.3 * (np.arange(4)[:, None] + np.abs(np.arange(-3, 4))[None, :]))
            if mult_norm_section(Fn, J0, s, j, 3, 4) / M_s(Fn, J0, s, j) > mult_norm_section(Fm, J0, s, j, 3, 4) / M_s(Fm, J0, s, j): Fm = Fn
        nrm = mult_norm_section(Fm, J0, s, j, 3, 4); bd = M_s(Fm, J0, s, j, mutate); worst = max(worst, nrm / bd)
        say(nrm <= bd * (1 + 1e-12), f"[J0 {J0:g} s {s:g} j {j}] section norm of g -> fg {nrm:.4f} <= M_s(f; j) = {bd:.4f} (ratio {nrm / bd:.3f})")
    for J0, s, j, m in ((3.0, 2.0, 0, (2, 3)), (3.0, 2.0, 2, (1, -4)), (90.0, 2.0, 0, (3, 3))):
        F = np.zeros((m[0] + 1, 2 * abs(m[1]) + 1), complex); F[m[0], abs(m[1]) + m[1]] = 1.0
        nrm = mult_norm_section(F, J0, s, j, 3, 6); bd = M_s(F, J0, s, j, mutate)
        say(nrm <= bd * (1 + 1e-12), f"[J0 {J0:g} s {s:g} j {j}] a single mode {m}: section norm {nrm:.4f} <= M_s = {bd:.4f}; the commutator term is the whole bound ({(1 + (m[0] + abs(m[1])) / (J0 + j)) ** s:.4f})")
    # P3: truncation of a product of three factors in the power
    Eq0 = Eq(0.01, 3.6, 0.04, 9, 6); a, b, c = (rng.normal(size=(9, 13)) + 0j for _ in range(3)); Nc = 5
    full = Eq0.mul(Eq0.mul(a, b), c); cut = lambda x: np.vstack([x[:Nc], np.zeros_like(x[Nc:])])
    say(np.abs(cut(full) - cut(Eq0.mul(Eq0.mul(a, cut(b)), cut(c)))).max() < 1e-12 and np.abs(cut(full) - cut(Eq0.mul(Eq0.mul(cut(a), b), c))).max() < 1e-12, "P3: (fgh)_{<=N} = (f g_{<=N} h_{<=N})_{<=N} = (f_{<=N} g h)_{<=N}")
    # P4, P5: u and the integral on a point at p = 0; B and A diagonal; the bound holds at every p, and is attained only at (0, 0)
    for J0, s in ((90.0, 2.0), (3.0, 2.0)):
        N, L = 8, 6; W = wgt(N, L, J0, s); sg0 = (1 + 1 / J0) ** s if mutate != "sg" else 1.0; top = 0.0
        for p in range(N - 1):
            for m in range(-L, L + 1):
                top = max(top, W[p + 1, m + L] / W[p, m + L])
        say(top <= sg0 * (1 + 1e-12), f"[J0 {J0:g}] u raises the weight by at most {top:.6f} <= (1 + 1/J0)^s = {sg0:.6f}")
        eq = Eq(0.02, 3.6, 0.04, N, L); g = (rng.normal(size=(N, 2 * L + 1)) + 1j * rng.normal(size=(N, 2 * L + 1))); wn = lambda F: float(np.sqrt((np.abs(F * W) ** 2).sum()))
        say(wn(eq.B(g)) <= wn(g) / eq.r * (1 + 1e-12), f"[J0 {J0:g}] |B g|_w {wn(eq.B(g)):.4f} <= |g|_w / r = {wn(g) / eq.r:.4f} (a shift down, also at p = 0)")
    # P6: M_s at a smaller radius is smaller
    F = rng.normal(size=(5, 9)) + 1j * rng.normal(size=(5, 9)); t = 0.6; Ft = F * t ** np.arange(5)[:, None]
    say(sup_torus(Ft)[0] <= sup_torus(F)[0] + 1e-12 and eps_s(Ft, 5.0, 2.0, 0) <= eps_s(F, 5.0, 2.0, 0), "P6: T and eps at radius 0.6 are at most their values at radius 1")
    # the equations: my own Eq reproduces the stored zero, and d Phi is the derivative
    st = o.get("state"); r = 0.04
    if st:
        N, L = 30, 14; Y, om, e = load_Y(st, r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y)
        res = np.abs(f["Phi"] - Y)[:, L - 13:L + 14]; ee = e if mutate != "eq" else 0.0; eq2 = Eq(ee, om, r, N, L); res2 = np.abs(eq2.fields(Y)["Phi"] - Y)[:, L - 13:L + 14]
        say(res2[:3].max() < 1e-12 and res2.max() < 1e-7, f"the stored centre solves Y = Phi(Y) in my own code (harmonics cut at 14 as conv.py cuts them): rows p < 3 residual {res2[:3].max():.1e}, all rows {res2.max():.1e} (the rows from p = 3 carry the cut's own error)")
        N, L = 30, 40; Y, om, e = load_Y(st, r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y)
        h = eq.z(); h[2, L + 3] = 1; t = 1e-6; fd = (eq.fields(Y + t * h)["Phi"] - eq.fields(Y - t * h)["Phi"]) / (2 * t); an = eq.dphi(f, h)
        say(np.abs(fd - an).max() < 1e-6 * max(1, np.abs(an).max()), f"d Phi h by the causal system equals the difference quotient: {np.abs(fd - an).max():.1e}")
        # D2 on a section: inputs p' < Nin at harmonics nu in (nu1, nu1 + 12], both signs; outputs every (p, mu) with p < N
        nu1, Nin, J0, s = 15, 8, 90.0, 2.0
        Nn, Ln = 24, 70; Yn, om, e = load_Y(st, r, Nn, Ln); en = Eq(e, om, r, Nn, Ln); fn = en.fields(Yn)
        G = kernel_abs(en, fn, nu1, Nin, sym_break=(mutate == "sym"))
        cols = [(p, sg * nu) for p in range(Nin) for nu in range(nu1 + 2, nu1 + 14, 2) for sg in (1, -1)]
        T = section_matrix(en, fn, cols, J0, s); sv = np.linalg.svd(T, compute_uv=False)[0]
        dom = True; worst = 0.0
        cd = []
        for (p, nu) in cols:
            h = en.z(); h[p, Ln + nu] = 1; cd.append(np.abs(en.dphi(fn, h)))
        for (p, nu), c in zip(cols, cd):
            for s_ in range(-40, 41):
                if abs(nu + s_) > Ln: continue
                gk = G[p][:, Ln + s_ * (1 if nu > 0 else -1)] * (0.5 if mutate == "schur" else 1.0)
                dd = c[:, Ln + nu + s_] - gk; worst = max(worst, float(dd.max())); dom &= bool((dd <= 1e-12 * max(1.0, G[p].max())).all())
        C, R, bnd = schur_bound(G, J0, s, nu1, Nn, Ln); col = float(np.sqrt((np.abs(T) ** 2).sum(0)).max()); bnd = col if mutate == "col" else bnd; meas = sv
        say(dom, f"D2: the kernel of absolute values dominates every entry of d Phi, inputs of both signs (worst excess {worst:.1e})")
        sym = max(float(np.abs(G[p][:, Ln + 1:] - G[p][:, Ln - 1::-1][:, :Ln]).max()) for p in G)
        say(sym < 1e-12 * max(1.0, G[0].max()), f"the kernel is symmetric in the shift (max asymmetry {sym:.1e}), so both signs of the input share one row sum")
        say(meas <= bnd, f"D2 Schur: singular value of the section {meas:.4f} <= sqrt(C R) = {bnd:.4f} (C {C:.4f} R {R:.4f}); the largest column in |.|_w is {col:.4f}")
        say(col < sv, f"the largest column norm {col:.4f} is below the operator norm {sv:.4f}: a column norm is not a bound")
        # D1: block rows of far-harmonic inputs, with the strip shift; a centre cut to 3 powers and 3 harmonics so that Op_sigma exists
        Nn, Ln, Pc, Mc, nu1, Mb, Jb = 8, 40, 3, 3, 10, 3, 3; Yf, om, e = load_Y(st, r, Nn, Ln); Yc = np.zeros_like(Yf); Yc[:Pc, Ln - Mc:Ln + Mc + 1] = Yf[:Pc, Ln - Mc:Ln + Mc + 1]
        ec = Eq(e, om, r, Nn, Ln); fc = ec.fields(Yc); cols = [(p, nu) for p in range(Nn) for nu in range(nu1 + 1, 30) if nu % 2]
        rows = np.array([p * (2 * Ln + 1) + Ln + mu for p in range(Jb + 1) for mu in range(-Mb, Mb + 1)]); Wd = wgt(Nn, Ln, 90.0, 2.0)
        Tm = section_matrix(ec, fc, cols, 90.0, 2.0)[rows]; meas = float(np.linalg.svd(Tm, compute_uv=False)[0]); nfin = 0
        for sg_ in (0.2, 0.5, 1.0, 1.5, 2.0, 3.0):
            op = lemmaC(fc, r, e, om, 90.0, 2.0, 0, 0, sg_, mutate); bd = op * np.exp(-sg_ * (nu1 + 1 - Mb))
            if not np.isfinite(op): continue
            nfin += 1; say(meas <= bd, f"D1 strip sigma {sg_}: block rows of far-harmonic inputs |.|_w = {meas:.3e} <= Op_sigma e^(-sigma (nu1 + 1 - M)) = {bd:.3e} (Op_sigma {op:.3f})")
        say(nfin >= 2, f"D1: Op_sigma is finite at {nfin} of 6 strip weights")
    if st and o.get('lemma9', '0') == '1':
        for J0_, amp_ in ((90.0, 1.0), (15.0, 0.25)): check_lemma9(st, mutate, say, J0_, amp_)
    return 0 if ok[0] else 1



def check_lemma9(st, mutate, say, J0=6.0, amp=1.0, first=True, S2=2e-2):
    """Lemma 9 of the weighted note against the exact increments of Phi on a small problem (6 powers, harmonics to 24, the stored centre cut to 3 powers and 3 harmonics). The directions
    tried: the top singular vector of the linearization of v -> Phi(x + v) in the weights (the worst case at first order), with v_omega = +-S/K, its multiples by i and -1, and 60 random ones"""
    r = 0.04; N, L, Pc, Mc = 6, 24, 3, 3; s = 2.0; Yf, om, e = load_Y(st, r, N, L); Y = np.zeros_like(Yf); Y[:Pc, L - Mc:L + Mc + 1] = amp * Yf[:Pc, L - Mc:L + Mc + 1]
    eq = Eq(e, om, r, N, L); f = eq.fields(Y); W = wgt(N, L, J0, s); wn = lambda F: float(np.sqrt((np.abs(F * W) ** 2).sum()))
    K = float(K_grid(J0, s, 200, 300, 300, trunc=300).max()); Kuse = 1.0 if mutate == "K9" else K
    costs = tuple(M_s(f[k], J0, s, 0) for k in ("Y", "c", "Z", "E", "P")); pp = np.arange(0, 3000); a0 = float(((1 + e * (2 * pp + 1)) / np.sqrt((2 * pp + 1.0) ** 2 + om ** 2)).max())
    mus = [m for m in range(-Mc, Mc + 1) if m % 2]; slots = [(p, m) for p in range(Pc) for m in mus]; base = f["Phi"]
    def vec(x):
        v = np.zeros_like(Y)
        for (p, m), a_ in zip(slots, x): v[p, L + m] = a_
        return v
    def inc(v, S, vw):
        v = v / wn(v) * (S / Kuse); return Kuse * wn(Eq(e, om + vw * S / Kuse, r, N, L).fields(Y + v)["Phi"] - base)
    h = 1e-6; lin = []
    for i in range(2 * len(slots)):
        x = np.zeros(2 * len(slots)); x[i] = 1; v = vec(x[:len(slots)] + 1j * x[len(slots):]); v = v / wn(v) * h
        lin.append(((Eq(e, om, r, N, L).fields(Y + v)["Phi"] - base) * W).ravel() / h)
    U, sv, Vh = np.linalg.svd(np.array(lin).T, full_matrices=False); x = Vh[0]; top = vec(x[:len(slots)] + 1j * x[len(slots):]); rng = np.random.default_rng(5)
    dirs = [top, 1j * top, -top, -1j * top] + [vec(rng.normal(size=len(slots)) + 1j * rng.normal(size=len(slots))) for _ in range(60)]
    for S in ((2e-3, 2e-2) if first else ()):
        gS = maj9(costs, r, e, om, J0, s, S, a0, Kuse, mutate); g0 = maj9(costs, r, e, om, J0, s, 0.0, a0, Kuse)
        if gS is not None and mutate == "eighth9": gS = g0 + (gS - g0) / 8
        if gS is None: say(False, f"[Lemma 9, S {S:g}, J0 {J0:g}] the majorant system has no root; costs {[round(c, 3) for c in costs]}"); continue
        worst = max(inc(v, S, vw) for v in dirs for vw in (1.0, -1.0))
        say(worst <= gS - g0, f"[Lemma 9, S {S:g}, J0 {J0:g}, centre x {amp:g}, K {K:.3f}] largest |Phi(x + v) - Phi(x)|_* found {worst:.4e} <= g(S) - g(0) = {gS - g0:.4e} (ratio {worst / (gS - g0):.3f})")
    # second order: the even part (Phi(x + v) + Phi(x - v) - 2 Phi(x))/2 against (g(S) + g(-S) - 2 g(0))/2, at the directions that saturate the product (v^2 largest in the weighted norm)
    from scipy.optimize import minimize
    flat = lambda v: np.r_[[v[p, L + m].real for p, m in slots], [v[p, L + m].imag for p, m in slots]]
    sq = lambda x: -wn(Eq(e, om, r, N, L).mul(vec(x[:len(slots)] + 1j * x[len(slots):]), vec(x[:len(slots)] + 1j * x[len(slots):]))) / wn(vec(x[:len(slots)] + 1j * x[len(slots):])) ** 2
    d2 = [vec(rng.normal(size=len(slots)) + 1j * rng.normal(size=len(slots))) for _ in range(3)]; best = []
    for t in range(4):
        res = minimize(sq, rng.normal(size=2 * len(slots)), method="Nelder-Mead", options=dict(maxiter=600, xatol=1e-3, fatol=1e-6)); best.append(vec(res.x[:len(slots)] + 1j * res.x[len(slots):]))
    S = S2; Sa = maj9(costs, r, e, om, J0, s, S, a0, Kuse, mutate); Sb = maj9(costs, r, e, om, J0, s, -S, a0, Kuse, mutate); g0 = maj9(costs, r, e, om, J0, s, 0.0, a0, Kuse)
    if Sa is not None and Sb is not None:
        g2 = (Sa + Sb - 2 * g0) / 2; worst = 0.0
        for v in best + d2 + [top]:
            for vw in (1.0, -1.0, 0.0):
                vv = v / wn(v) * (S / Kuse); pl = Eq(e, om + vw * S / Kuse, r, N, L).fields(Y + vv)["Phi"]; mi = Eq(e, om - vw * S / Kuse, r, N, L).fields(Y - vv)["Phi"]
                worst = max(worst, Kuse * wn((pl + mi - 2 * base) / 2))
        say(worst <= g2, f"[Lemma 9 second order, S {S:g}, J0 {J0:g}] largest even part found {worst:.4e} <= (g(S) + g(-S) - 2 g(0))/2 = {g2:.4e} (ratio {worst / g2:.3f}); |v^2|_w/|v|_w^2 reached {-min(sq(flat(v)) for v in best):.3f} (K {K:.2f})")



def strip(F, sigma):
    L = (F.shape[1] - 1) // 2; return F * np.exp(-sigma * np.arange(-L, L + 1))[None, :] if sigma else F


def lemmaC(f, r, e, om, J0, s, J, jh, sigma=0.0, mutate=None):
    """Lemma C of proof/A_far_weighted.md section 3 (jh = J + 2: the far operator; jh = 0: the near bound), written from the formulas of the text, with the strip shift of D1"""
    e1 = e / (1 - e); j = max(jh - 1, 0); sg = (1 + 1 / (J0 + j)) ** s if mutate != "sg" else 1.0; ru = r * sg; rh = ru / (2 * (jh + 1)); sig = 0.0 if mutate == "strip" else sigma
    m = lambda F: M_s(strip(F, sig), J0, s, j); mY, mc, mZ, mE, mPE = m(f["Y"]), m(f["c"]), m(f["Z"]), m(f["E"]), m(f["P"] - 2 * f["E"])
    pp = np.arange(j, 3000); alpha = float(((1 + e * (2 * pp + 1)) / np.sqrt((2 * pp + 1.0) ** 2 + (0 if jh > J else om ** 2))).max())
    k = 1 + e1 * ru * mE; g = e1 * ru * mPE; den = 1 - g - k * e * sg * mZ * mY * mc * rh
    if den <= 0: return np.inf
    xE = k * (mY + e * sg * mZ * mc) / den; xc = rh * mc * xE; xZ = (mY * xc + mc) / r
    return alpha * (mZ * xc + mc * xZ)


def cmd_far(o):
    """the far bound of Lemma C at D 100 (CSV: price far_bound 0.611365 at J0 90, r 0.04, J 90) from this file's own code"""
    r = 0.04; N, L = 151, 14; Y, om, e = load_Y(o["state"], r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y)
    for J0 in (90.0, 45.0): print(f"far bound J0 {J0:g}: {lemmaC(f, r, e, om, J0, 2.0, 90, 92):.6f}", "(CSV 0.611365 at J0 90)" if J0 == 90 else "", flush=True)
    return 0


_SEC = {}


def _sec_col(a):
    p, nu = a; eq, f, J0s, s = _SEC["eq"], _SEC["f"], _SEC["J0s"], _SEC["s"]; h = eq.z(); h[p, eq.L + nu] = 1; return np.abs(0) + eq.dphi(f, h)


def cmd_sect(o):
    """the weighted norm of d Phi on the far harmonics of the computed powers: columns p' < Nin, harmonics nu in nus (both signs), rows every (p, mu), against sqrt(C R) of the
    kernel for nu1 (all nu > nu1, all p' < Nin). --nus=29:35 --nu1=27 --Nin=92 --procs=3"""
    import multiprocessing as mp
    r = 0.04; N, L = int(o.get("N", 100)), int(o.get("L", 100)); nu1 = int(o.get("nu1", 27)); Nin = int(o.get("Nin", 92)); a, b = [int(x) for x in o.get("nus", "29:35").split(":")]
    Y, om, e = load_Y(o["state"], r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y); _SEC.update(eq=eq, f=f, J0s=None, s=2.0)
    cols = [(p, sg * nu) for p in range(Nin) for nu in range(a, b + 1, 2) for sg in ((1, -1) if o.get("both", "1") == "1" else (1,))]
    with mp.get_context("fork").Pool(int(o.get("procs", 3))) as pool: res = pool.map(_sec_col, cols, chunksize=4)
    out = {}
    G = kernel_abs(eq, f, nu1, Nin)
    for J0 in (90.0, 45.0):
        W = wgt(N, L, J0, 2.0); T = np.array([(W * c).ravel() / W[p, L + nu] for (p, nu), c in zip(cols, res)]).T
        sv = float(np.linalg.svd(T, compute_uv=False)[0]); colmax = float(np.sqrt((np.abs(T) ** 2).sum(0)).max()); C, R, bnd = schur_bound(G, J0, 2.0, nu1, N, L)
        print(f"sect J0 {J0:g} nu1 {nu1}: columns {len(cols)}, singular value {sv:.5f}, largest column {colmax:.5f}, sqrt(CR) {bnd:.5f} (C {C:.5f}, R {R:.5f}); ratio bound/measured {bnd / sv:.3f}", flush=True)
        out[J0] = (sv, bnd)
    return 0


def maj9(costs, r, e, om, J0, s, S, a0, Kw, mutate=None):
    """the majorant system of A_all_box_second.md section 9 in |.|_* with the costs of the lines of proof/A_far_weighted_lemmas.md section 1, written from those lines: a centre factor costs its
    M_s, a product of two perturbations costs nothing more in |.|_* (it costs K in |.|_w), the unknown omega has |v_omega| <= S/Kw. Returns g(S), or None when the system has no root"""
    y0, c0, Z0, E0, P0 = costs; ru = r * (1 + 1 / J0) ** s if mutate != "sg" else r; wl = om * (1 - 1e-6)
    if S >= Kw * wl: return None
    xw = S / (Kw * wl); vs = S / wl if mutate != "om" else 0.0; dE = 0.0
    for _ in range(8000):
        x = np.exp(ru * dE / 2); dZ = (c0 * (x * (y0 + S) - y0) + c0 * y0 * vs) / (r * (1 - xw)); dP = y0 * S + S * S / (2 * (Kw if mutate == "K2" else 1.0)) + e * ru * (Z0 * dZ + dZ * dZ / (2 * (Kw if mutate == "K2" else 1.0)))
        new = dP + (e / (1 - e)) * ru * (dE * (P0 + E0) + (E0 + dE) * (dP + dE))
        if not np.isfinite(new) or new > 1e8: return None
        if abs(new - dE) < 1e-15 * max(1.0, abs(new)): dE = new; break
        dE = new
    else: return None
    x = np.exp(ru * dE / 2); dZ = (c0 * (x * (y0 + S) - y0) + c0 * y0 * vs) / (r * (1 - xw))
    return a0 * c0 * ((x * (Z0 + dZ) - Z0 + Z0 * vs) / (1 - xw) + Z0)


def z2tilde(costs, r, e, om, J0, s, a0, Kw, rad, mutate=None):
    g = lambda S: maj9(costs, r, e, om, J0, s, S, a0, Kw, mutate)
    if rad == 0: return (g(1e-4) + g(-1e-4) - 2 * g(0.0)) / 1e-8
    g1 = (g(1e-6) - g(-1e-6)) / 2e-6; return 2 * (g(rad) - g(0.0) - g1 * rad) / (rad / 2) ** 2


def cmd_price(o):
    """K Z2~ at S = 0.01 and S -> 0 for the stored centre at weights comb s 2 J0 (CSV rows price, K_Z2tilde_rad0.01 and K_Z2tilde_rad0), with the fields on L harmonics (the CSV: L = 14)"""
    r = 0.04; N = 151; L = int(o.get("L", 14)); Y, om, e = load_Y(o["state"], r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y)
    pp = np.arange(0, 3000); a0 = float(((1 + e * (2 * pp + 1)) / np.sqrt((2 * pp + 1.0) ** 2 + om ** 2)).max())
    for J0 in (90.0, 45.0):
        n = int(3 * J0 + 40); K = float(o["K" + str(int(J0))]) if "K" + str(int(J0)) in o else float(K_grid(J0, 2.0, n - 1, n, n, trunc=n).max())
        costs = tuple(M_s(f[k], J0, 2.0, 0) for k in ("Y", "c", "Z", "E", "P"))
        z2 = [z2tilde(costs, r, e, om, J0, 2.0, a0, K, rad) for rad in (1e-2, 0)]
        print(f"price J0 {J0:g} L {L}: K {K:.4f}; costs Y c Z E P " + " ".join(f"{c:.4f}" for c in costs) + f"; Z2~ {z2[0]:.4f} (S 0.01), {z2[1]:.4f} (S->0); K Z2~ {K * z2[0]:.1f}, {K * z2[1]:.1f}", flush=True)
        Xinv = {90.0: 9.74705e7, 45.0: 7.08e7}[J0]; net = Xinv * K * z2[1]
        print(f"   net a_dag K Z2~(S->0) {net:.3e} with a_dag {Xinv:.3e} (CSV, the block of the author); Y0 thresholds (1-Z)^2/(2 net): " + ", ".join(f"Z {Z}: {(1 - Z) ** 2 / (2 * net):.2e}" for Z in (0.6, 0.7, 0.8)), flush=True)
    return 0


def cmd_lemma9(o):
    """Lemma 9 against exact increments: --state=S --J0=15 --amp=0.25 [--second=1 --S2=0.02] [--mutate=eighth9|om|K2]; exit 1 when a line fails"""
    ok = [True]

    def say(c, m): print(("ok   " if c else "FAIL ") + m, flush=True); ok[0] &= bool(c)
    check_lemma9(o["state"], o.get("mutate"), say, float(o.get("J0", 15)), float(o.get("amp", 0.25)), first=o.get("second", "0") != "1", S2=float(o.get("S2", 2e-2)))
    return 0 if ok[0] else 1


def cmd_K(o):
    J0 = float(o.get("J0", 90)); Kg = K_grid(J0, 2.0, int(o.get("P", 900)), int(o.get("Mu", 2500)), int(o.get("Mn", 900))); i = np.unravel_index(np.argmax(Kg), Kg.shape)
    print(f"J0 {J0:g} sharp K {Kg.max():.4f} at (p, mu) {tuple(int(x) for x in i)}; proved 2^s |w^-1|_2 {4 * np.sqrt(winv2(J0, 2.0)):.3f}")
    return 0


def cmd_rows(o):
    print("K_sharp_nmax600, J0 90, the author's square section (p < 600, |mu| <= 600, mu_m cut at 600):", f"{K_grid(90.0, 2.0, 599, 600, 600, trunc=600).max():.4f}", "(CSV 89.8934)")
    print("same with the sum over mu_m to 2500:", f"{K_grid(90.0, 2.0, 599, 2500, 600).max():.4f}")
    if o.get("state"):
        r = 0.04; N, L = 100, 100; Y, om, e = load_Y(o["state"], r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y)
        for nu1 in (27, 91):
            G = kernel_abs(eq, f, nu1, 92)
            for J0 in (90.0, 45.0):
                C, R, b = schur_bound(G, J0, 2.0, nu1, N, L); print(f"phiabs nu1 {nu1} J0 {J0:g}: C {C:.6f} R {R:.6f} sqrtCR {b:.6f}")
            print(f"phiabs nu1 {nu1}: l1 column sum max {max(float(G[p].sum()) for p in G):.6f}")
    return 0


def cmd_dsum(o):
    N, H_meas, H_C, Q27, Q91, allm = 0.518, 0.551, 0.611, 0.7213, 0.2160, 0.552
    rule = lambda *x: float(np.sqrt(sum(v * v for v in x)))
    print(f"author: sqrt(all^2 + Q27^2) = {rule(allm, Q27):.3f} (all = N and the computed high powers together, a finite section)")
    print(f"correct by the stated rule d <= sqrt(sum tau^2) with Lemma C for every high power: N 0.518, Q 0.7213, C 0.611: {rule(N, Q27, H_C):.3f} (nu1 27); {rule(N, Q91, H_C):.3f} (nu1 91)")
    print(f"the author's 0.95 = sqrt(0.611^2 + 0.7213^2) = {rule(H_C, Q27):.3f}: the region N is left out")
    return 0


def main(argv):
    o = dict(x[2:].split("=", 1) if "=" in x else (x[2:], "") for x in argv if x.startswith("--")); pos = [x for x in argv if not x.startswith("--")]
    cmd = pos[0] if pos else ""
    if cmd == "check": return check(o)
    if cmd == "K": return cmd_K(o)
    if cmd == "rows": return cmd_rows(o)
    if cmd == "dsum": return cmd_dsum(o)
    if cmd == "sect": return cmd_sect(o)
    if cmd == "price": return cmd_price(o)
    if cmd == "far": return cmd_far(o)
    if cmd == "lemma9": return cmd_lemma9(o)
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
