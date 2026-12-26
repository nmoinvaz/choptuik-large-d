#!/usr/bin/env python3
"""far_weighted_review.py: an independent check of the lemmas of proof/A_far_weighted_lemmas.md (#89, review: proof/A_far_weighted_lemmas_review.md).
*numerical evidence*, float64. It imports nothing from far_weighted.py or far_weighted_quad.py. Needs numpy and scipy. No longdouble (runs on ARM Macs).
The states are data: the .npz files of conv.py (`conv.py zero first 40 0.06 5,9 --out=z0.npz`, then
`conv.py go z0.npz 9:60:0.05:inf,13:90:0.05:inf,13:90:0.05:200,13:90:0.05:100 --name=first --out=u`, about 6 minutes).

Weight w = (1 + (p + |mu|)/J0)^s on p >= 0, mu in Z; |F|_w^2 = sum |F|^2 w^2.

    far_weighted_review.py check [--state=u_13_90_100.npz] [--mutate=NAME]    exit 1 when a check fails (about 3 minutes with a state, 40 s without)
    far_weighted_review.py K [--J0=90] [--P=900] [--Mu=2500] [--Mn=900]       the sharp product constant over a grid, and where its maximum is
    far_weighted_review.py rows --state=u_13_90_100.npz                       two rows of data/far_weighted_quad.csv (K_sharp_nmax600, phiabs C R sqrtCR at nu1 27) from this file's own code
    far_weighted_review.py dsum                                              the sum of squares of region norms of section 2 E', from the CSV values
Mutations (each makes `check` exit 1): K (K = 1 in the product test), eps (no commutator term in the multiplier), sg (no weight gain of u), schur (kernel halved),
col (a column norm in place of a singular value), sym (a kernel that is not symmetric in the shift), norm (the block norm taken as the weighted sum norm)."""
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

def sup_torus(F, Ng=256):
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
        N, L = 30, 40; Y, om, e = load_Y(st, r, N, L); eq = Eq(e, om, r, N, L); f = eq.fields(Y)
        res = np.abs(f["Phi"] - Y); inM = res[:, L - 13:L + 14].max(); outM = res[:, :L - 13].max()
        say(inM < 1e-8 and outM > 1e-6, f"the stored centre solves Y = Phi(Y) in my own code on the unknown harmonics |mu| <= 13: residual {inM:.1e}; above them the cut leaves {outM:.1e} (the residual of the cut in harmonics)")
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
        C, R, bnd = schur_bound(G, J0, s, nu1, Nn, Ln); col = float(np.sqrt((np.abs(T) ** 2).sum(0)).max()); meas = col if mutate == "col" else sv
        say(dom, f"D2: the kernel of absolute values dominates every entry of d Phi, inputs of both signs (worst excess {worst:.1e})")
        sym = max(float(np.abs(G[p][:, Ln + 1:] - G[p][:, Ln - 1::-1][:, :Ln]).max()) for p in G)
        say(sym < 1e-12 * max(1.0, G[0].max()), f"the kernel is symmetric in the shift (max asymmetry {sym:.1e}), so both signs of the input share one row sum")
        say(meas <= bnd, f"D2 Schur: singular value of the section {meas:.4f} <= sqrt(C R) = {bnd:.4f} (C {C:.4f} R {R:.4f}); the largest column in |.|_w is {col:.4f}")
        say(col < sv, f"the largest column norm {col:.4f} is below the operator norm {sv:.4f}: a column norm is not a bound")
    return 0 if ok[0] else 1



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
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
