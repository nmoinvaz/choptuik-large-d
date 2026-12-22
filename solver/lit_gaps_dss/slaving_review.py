"""Independent review of notes/SLAVING_BOUND.md's four lemmas (#1128, part A; notes/SLAVING_REVIEW.md).

Shares no code with slaving_bound.py: its own collocation matrices, its own continuous solver (an exponential
integrator marched backward along the line Im theta = y, closed by the periodic Green formula), its own state reader.

  L = w d/dtheta - mu,  mu = n - 1 + q,  period pi (the even sector: frequencies 2l),  L(B - 1) = q.

Checks (each can fail; --mutate=NAME breaks one on purpose):
  matrix    own folded d/dtheta (cot sum) = FFT symbol 2 i l with Nyquist 0, antisymmetric, M even and odd
  l2        Lemma 1(1): 1/rms(mu) <= ||L^-1||_2 <= 1/m0 on collocation and Galerkin matrices, random q
  sup       Lemma 1(2),(3): order reversal, ||L^-1||_{C->C} = max B/(n-1), B in [(n-1)/mu_max, (n-1)/m0], continuous
  remarkB   the remark after Lemma 1 (B > 0 with no hypothesis) is false: q = -2(n-1) gives B = -1  (a finding)
  strip     Lemma 2: sup |u| <= sup |f| / m_sigma on the strip, real-on-axis q and general complex q; min Re q on the
            boundary lines; the continuation of the real-line u equals the line solution
  l1        Lemma 3: weighted l1 operator norm of the collocation inverse <= 1/(mubar - ||q - qbar||_sigma)
  lemma4    Lemma 4: L dB = B dq, L d1d2B = ..., against central differences; the sup bounds with W1, W2; the c equation
  ball      the ball version's rho(r)
  centre    fact 3: q at the centre, derived here from the u,v form of the wave equation
  identity  fact 2's completed square
  matrix_inf  the collocation matrix's own infinity norm, against the continuous one
  states    the stored states: own solves, L2 interval, q_min, c <= 1
Exit 0 if every check passes, 1 if any fails.

Usage: python3 slaving_review.py [--seed=1] [--fast=1] [--states=GLOB] [--mutate=NAME]
       python3 slaving_review.py --part=map [--Ds=250,1000,4000,32000] [--forecast_out=F | --forecast_in=F]  (the note's part B)
Mutations: qmax nyq nomean strip0 signc rho centre unreduced (part A); xder weightC theta gauge (--part=map). Each exits 1.
"""
import glob
import json
import os
import sys

import numpy as np

OPT = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
MUT = OPT.get("mutate", "")
SEED = int(OPT.get("seed", 1))
FAST = OPT.get("fast", "0") == "1"
RNG = np.random.default_rng(SEED)
FAILS = []
ROWS = []


def check(name, ok, detail=""):
    ROWS.append((name, bool(ok), detail))
    if not ok:
        FAILS.append(name)
    print(("ok   " if ok else "FAIL ") + name + ("  " + detail if detail else ""), flush=True)


# ---------------------------------------------------------------------------------------------- random fields
def rand_trig(K, decay, real_on_axis=True, scale=1.0):
    """coefficients c_l, l = -K..K, of sum c_l e^{2 i l theta} (period pi), c_l ~ decay^|l|"""
    l = np.arange(-K, K + 1)
    c = (RNG.normal(size=l.size) + 1j * RNG.normal(size=l.size)) * decay ** np.abs(l)
    if real_on_axis:
        c = 0.5 * (c + np.conj(c[::-1]))
    return l, scale * c


def ev(l, c, t):
    """value at complex t"""
    t = np.asarray(t, dtype=complex)
    return np.exp(2j * np.outer(np.atleast_1d(t), l)) @ c if t.ndim else np.exp(2j * l * t) @ c


def evr(l, c, t):
    return ev(l, c, t).real


def prim(l, c, t):
    """int_0^t of sum c_l e^{2 i l theta}, exact (t complex array)"""
    t = np.atleast_1d(np.asarray(t, dtype=complex))
    out = c[l == 0][0] * t
    nz = l != 0
    return out + (np.exp(2j * np.outer(t, l[nz])) - 1.0) @ (c[nz] / (2j * l[nz]))


# ------------------------------------------------------------------------------- the continuous solver (own)
GL_X, GL_W = np.polynomial.legendre.leggauss(14)


def march(nm1, w, lq, cq, funcs, y=0.0, hmax=None):
    """Periodic solution of  w u' = mu u + f  on the line theta = x + i y, for each f in funcs (callable on complex t).
    mu = nm1 + q, q = trig(lq, cq).  Backward exponential integrator on N uniform steps over one period pi, closed by
    u(0) = g / (1 - E_pi).  Returns (x grid [0, pi], list of u on the grid)."""
    mubar = nm1 + cq[lq == 0][0]
    rate = abs(nm1) + np.abs(cq).sum() + 1.0
    N = int(max(256, np.ceil(np.pi * rate / (2.5 * w)) + 1))
    N = int(2 ** np.ceil(np.log2(N)))
    h = np.pi / N
    xs = np.arange(N + 1) * h
    iy = 1j * y
    Lam = lambda t: (nm1 * t + prim(lq, cq, t)) / w          # int mu / w, complex t
    Lam0 = Lam(np.array([iy]))[0]
    # nodes
    xn = (xs[:-1, None] + 0.5 * h * (1 + GL_X[None, :]))        # (N, 14)
    tn = xn + iy
    Lg = Lam(tn.ravel()).reshape(tn.shape) - Lam0
    Lb = Lam(xs + iy) - Lam0
    Epi = np.exp(-(Lb[-1] - Lb[0]))
    out = []
    for f in funcs:
        fn = np.asarray(f(tn.ravel())).reshape(tn.shape)
        # u(x_i) = e^{-(Lb[i+1]-Lb[i])} u(x_{i+1}) - (1/w) int_{x_i}^{x_{i+1}} f e^{-(Lam(t)-Lam(x_i))} dt
        g = -(0.5 * h / w) * ((fn * np.exp(-(Lg - Lb[:-1, None]))) @ GL_W)
        ste = np.exp(-(Lb[1:] - Lb[:-1]))
        u = np.zeros(N + 1, dtype=complex)
        for i in range(N - 1, -1, -1):
            u[i] = ste[i] * u[i + 1] + g[i]
        u0 = u[0] / (1 - Epi)
        u = np.zeros(N + 1, dtype=complex)
        u[N] = u0
        for i in range(N - 1, -1, -1):
            u[i] = ste[i] * u[i + 1] + g[i]
        out.append(u)
    return xs, out


# ------------------------------------------------------------------------------------------- matrices (own)
def dfold(M, nyq=0.0):
    """folded d/dtheta on the half grid theta_j = pi j / M, from the full 2M-point cot sum"""
    N = 2 * M
    D = np.zeros((M, M))
    for i in range(M):
        for j in range(M):
            for jj in (j, j + M):
                if jj != i:
                    D[i, j] += 0.5 * (-1) ** (i - jj) / np.tan((i - jj) * np.pi / N)
    if nyq and M % 2 == 0:
        k = np.arange(M)
        D = D + nyq * (-1.0) ** (k[:, None] - k[None, :]) / M * (M / 2)
    return D


def dsym(M):
    """the same operator from its symbol: 2 i l on the l-th DFT mode, 0 at the Nyquist index"""
    l = np.fft.fftfreq(M, d=1.0 / M)
    s = 2j * l
    s[np.abs(l) == M / 2] = 0
    I = np.eye(M)
    return np.real(np.fft.ifft(s[:, None] * np.fft.fft(I, axis=0), axis=0))


def galerkin(nm1, w, lq, cq, Kt):
    """Fourier-Galerkin matrix of L on modes l = -Kt..Kt (orthonormal basis), exact multiplication"""
    n = 2 * Kt + 1
    A = np.zeros((n, n), dtype=complex)
    l = np.arange(-Kt, Kt + 1)
    cmap = dict(zip(lq.tolist(), cq))
    for a in range(n):
        for b in range(n):
            d = int(l[a] - l[b])
            if d in cmap:
                A[a, b] -= cmap[d]
    A += np.diag(2j * w * l - nm1)
    return A


def sig(A):
    s = np.linalg.svd(A, compute_uv=False)
    return s[0], s[-1]


# -------------------------------------------------------------------------------------------- random q families
def trange(l, c):
    """min and max over the circle of the real trig poly, refined by Newton on the exact derivative"""
    th = np.linspace(0, np.pi, 4001)
    v = evr(l, c, th)
    out = []
    for i0 in (int(np.argmin(v)), int(np.argmax(v))):
        t = th[i0]
        for _ in range(30):
            d1 = (ev(l, c, t) if False else (np.exp(2j * l * t) * (2j * l)) @ c).real
            d2 = (np.exp(2j * l * t) * (2j * l) ** 2 @ c).real
            if d2 == 0:
                break
            t = t - d1 / d2
        cand = [float(evr(l, c, t)), float(v[i0])]
        out.append(min(cand) if i0 == int(np.argmin(v)) else max(cand))
    return out[0], out[1]


def make_q(nm1, kind):
    """a real-on-axis trig q: returns (l, c, qmin, qmax) with q scaled so the range is as asked"""
    K = int(RNG.integers(1, 7))
    decay = float(RNG.choice([0.3, 0.6, 0.85]))
    l, c = rand_trig(K, decay)
    th = np.linspace(0, np.pi, 4001)
    q0 = evr(l, c, th)
    q0 -= c[l == 0][0].real                   # zero mean shape
    c = c.copy()
    c[l == 0] = 0
    span = q0.max() - q0.min()
    if kind == "size":                        # max |q| <= 0.9 (n-1)
        lam = 0.9 * nm1 * RNG.uniform(0.1, 1.0) / max(abs(q0).max(), 1e-300)
        c = c * lam
        shift = RNG.uniform(-1, 1) * 0.0
        sh = RNG.uniform(-0.3, 0.3) * 0.9 * nm1
        sh = max(min(sh, 0.9 * nm1 - abs(lam * q0).max()), -(0.9 * nm1 - abs(lam * q0).max()))
        c[l == 0] = sh
    else:                                     # q_min = -(1 - eps)(n - 1), q_max up to 3(n-1) above it
        eps = float(RNG.choice([0.5, 0.1, 0.01, 1e-3]))
        osc = RNG.uniform(0.05, 3.0) * nm1
        c = c * (osc / span)
        qm = (q0 * osc / span).min()
        c[l == 0] = -(1 - eps) * nm1 - qm
    qmin, qmax = trange(l, c)
    return l, c, qmin, qmax


NM1S = [1, 2, 5, 30, 300, 3000, 10000]


# ====================================================================================================== checks
def chk_matrix():
    worst = 0
    for M in (6, 7, 8, 9, 16, 17, 32, 33, 48):
        D = dfold(M, nyq=(1.0 if MUT == "nyq" else 0.0))
        e1 = np.abs(D - dsym(M)).max()
        e2 = np.abs(D + D.T).max()
        worst = max(worst, e1, e2)
    check("matrix: cot-fold = symbol, antisymmetric (M 6..48, even and odd)", worst < 1e-12, "max dev %.2e" % worst)


def chk_l2():
    nbad = 0
    tot = 0
    worst_up = 0
    worst_lo = 0
    nyq = 1.0 if MUT == "nyq" else 0.0
    for nm1 in NM1S:
        for kind in ("size", "near"):
            for rep in range(3 if FAST else 8):
                l, c, qmin, qmax = make_q(nm1, kind)
                w = RNG.uniform(2.0, 6.0)
                for M in (8, 9, 16, 32, 33):
                    th = np.pi * np.arange(M) / M
                    q = evr(l, c, th)
                    mu = nm1 + q
                    m0 = mu.min()
                    if m0 <= 0:
                        continue
                    A = w * dfold(M, nyq) - np.diag(mu)
                    smax, smin = sig(A)
                    nrm = 1 / smin
                    up = 1 / (mu.max() if MUT == "qmax" else m0)
                    lo = 1 / np.sqrt(np.mean(mu ** 2))
                    tot += 1
                    worst_up = max(worst_up, nrm / up)
                    worst_lo = max(worst_lo, lo / nrm)
                    if nrm > up * (1 + 1e-9) or nrm < lo * (1 - 1e-9):
                        nbad += 1
                # Galerkin, any truncation, exact multiplication
                for Kt in (12, 40):
                    A = galerkin(nm1, w, l, c, Kt)
                    th = np.linspace(0, np.pi, 4001)
                    m0 = nm1 + evr(l, c, th).min()
                    if m0 <= 0:
                        continue
                    smax, smin = sig(A)
                    nrm = 1 / smin
                    up = 1 / (nm1 + evr(l, c, th).max() if MUT == "qmax" else m0)
                    rms = np.sqrt(np.mean((nm1 + evr(l, c, th)) ** 2))
                    tot += 1
                    worst_up = max(worst_up, nrm / up)
                    worst_lo = max(worst_lo, (1 / rms) / nrm)
                    if nrm > up * (1 + 1e-9) or nrm < (1 / rms) * (1 - 1e-6):
                        nbad += 1
    check("l2: 1/rms(mu) <= ||L^-1||_2 <= 1/m0 (collocation M 8..33 and Galerkin), n-1 1..1e4",
          nbad == 0, "%d cases, %d violations; worst norm/upper %.9f, lower/norm %.9f" % (tot, nbad, worst_up, worst_lo))


def chk_sup():
    nbad = 0
    tot = 0
    wr = 0.0
    wb_hi = 0.0
    wb_lo = 0.0
    nrev = 0
    for nm1 in NM1S:
        for kind in ("size", "near"):
            for rep in range(2 if FAST else 5):
                l, c, qmin, qmax = make_q(nm1, kind)
                if nm1 + qmin <= 0:
                    continue
                w = RNG.uniform(2.0, 6.0)
                m0 = nm1 + qmin
                # f >= 0: a squared trig, a positive constant plus bump, a sharp positive bump
                lf, cf = rand_trig(3, 0.5)
                funcs = [lambda t: np.ones_like(t, dtype=complex),
                         lambda t, lf=lf, cf=cf: ev(lf, cf, t).real ** 2 + 0j,
                         lambda t: (1 + np.cos(2 * t.real)) ** 6 / 64 + 0j]
                xs, us = march(nm1, w, l, c, funcs)
                B = 1 - nm1 * us[0].real * 0 + 0  # placeholder
                # L u = f  ->  u = L^-1 f.  L1 = ... : L^-1 1 = -B/(n-1)  (B solves wB' = mu B - (n-1))
                _, (Bs,) = march(nm1, w, l, c, [lambda t: -nm1 * np.ones_like(t, dtype=complex)])
                Bs = Bs.real
                tot += 1
                mumax = nm1 + qmax
                lo_b, hi_b = nm1 / mumax, nm1 / (mumax if MUT == "qmax" else m0)
                wb_hi = max(wb_hi, Bs.max() / hi_b)
                wb_lo = max(wb_lo, lo_b / Bs.min())
                if Bs.max() > hi_b * (1 + 1e-9) or Bs.min() < lo_b * (1 - 1e-9):
                    nbad += 1
                # order reversing: f >= 0 -> u <= 0 ; |u| <= ||f|| B/(n-1)
                for k in range(3):
                    fv = np.abs(funcs[k](xs.astype(complex))).max()
                    nrev += 1
                    if us[k].real.max() > 1e-9 * np.abs(us[k]).max() or np.abs(us[k].imag).max() > 1e-9 * np.abs(us[k]).max():
                        nbad += 1
                    # the f = 1 gives -B/(n-1) = u0 ; the bound |u_k| <= ||f_k|| B/(n-1) pointwise (needs the fine max over the grid)
                    fmax = max(np.abs(funcs[k](np.linspace(0, np.pi, 20001) + 0j)).max(), 1e-300)
                    r = (np.abs(us[k]) / (fmax * Bs / nm1)).max()
                    wr = max(wr, r)
                    if r > 1 + 1e-8:
                        nbad += 1
    check("sup: order reversing, |L^-1 f| <= ||f|| B/(n-1), B in [(n-1)/mu_max, (n-1)/m0] (continuous)",
          nbad == 0, "%d cases, %d violations; max B/upper %.9f, lower/min B %.9f, worst |u|/(||f|| B/(n-1)) %.9f"
          % (tot, nbad, wb_hi, wb_lo, wr))


def chk_remarkB():
    """finding R1: with m0 <= 0 the periodic B need not be positive"""
    nm1, w = 10.0, 3.8
    l = np.array([0])
    c = np.array([-2.0 * nm1 + 0j])
    _, (B,) = march(nm1, w, l, c, [lambda t: -nm1 * np.ones_like(t, dtype=complex)])
    neg = B.real.max() < 0
    # B = (n-1)/w int_0^inf exp(-(1/w) int_th^{th+s} mu) ds > 0 when mean mu > 0 (and < 0 when mean mu < 0), even if m0 < 0.
    # q = qbar + A cos 2 theta, mean mu = f (n-1), A = g (n-1)
    cnt_pos = cnt_neg = tot_pos = tot_neg = tot_m0 = 0
    for fr in (0.5, 0.3, 0.1, -0.3, -1.0):
        for g in (0.0, 0.6, 1.0, 2.0, 5.0):
            lq = np.array([-1, 0, 1])
            cq = np.array([0.5 * g * nm1, (fr - 1) * nm1, 0.5 * g * nm1], dtype=complex)
            _, (Bq,) = march(nm1, w, lq, cq, [lambda t: -nm1 * np.ones_like(t, dtype=complex)])
            Bq = Bq.real
            if fr > 0:
                tot_pos += 1
                cnt_pos += Bq.min() > 0
                tot_m0 += (g > fr)
            else:
                tot_neg += 1
                cnt_neg += Bq.max() < 0
    mean_rule = cnt_pos == tot_pos and cnt_neg == tot_neg
    check("remarkB: q = -2(n-1) gives B = -1 < 0 (so 'B > 0 for every periodic solution' is false); sign of B = sign of mean mu",
          neg and mean_rule, "B = %.6f; q = qbar + A cos 2 theta: B > 0 in %d of %d cases with mean mu > 0 (%d of them with m0 < 0), "
          "B < 0 in %d of %d with mean mu < 0" % (B.real[0], cnt_pos, tot_pos, tot_m0, cnt_neg, tot_neg))


def chk_strip():
    nbad = 0
    tot = 0
    worst = 0.0
    wl = 0.0
    nmp = 0
    for nm1 in (1, 3, 30, 300, 3000):
        for gen in ("real", "complex"):
            for rep in range(2 if FAST else 6):
                K = int(RNG.integers(1, 5))
                l, c = rand_trig(K, 0.5, real_on_axis=(gen == "real"))
                sg = float(RNG.choice([0.05, 0.25, 0.6]))
                ys = np.linspace(-sg, sg, 25)
                th = np.linspace(0, np.pi, 801)
                # scale so that min Re mu over the strip is about eps (n-1)
                c = c.copy()
                c[l == 0] = 0
                ReqL = np.array([ev(l, c, th + 1j * y).real for y in ys])
                amp = RNG.uniform(0.2, 0.95) * nm1 / max(abs(ReqL).max(), 1e-300)
                c = c * amp
                ReqL = ReqL * amp
                c[l == 0] = RNG.uniform(-0.2, 0.2) * nm1
                ReqL = ReqL + c[l == 0][0].real
                mean_mu = nm1 + c[l == 0][0].real
                msig_all = nm1 + ReqL.min()
                bnd = nm1 + np.minimum(ReqL[0].min(), ReqL[-1].min())
                nmp += 1
                if abs(msig_all - bnd) > 1e-9 * nm1 and msig_all < bnd - 1e-9 * nm1:
                    nbad += 1                          # min principle broken
                if MUT == "strip0":
                    m_sig = nm1 + ReqL[12].min()      # the real line only
                else:
                    m_sig = bnd
                if m_sig <= 0:
                    continue
                w = RNG.uniform(2.0, 6.0)
                lf, cf = rand_trig(3, 0.5)
                fm = lambda t, lf=lf, cf=cf: ev(lf, cf, t)
                sup_f = 0.0
                sup_u = 0.0
                for y in (-sg, 0.0, 0.5 * sg, sg):
                    xs, (u,) = march(nm1, w, l, c, [fm], y=y)
                    fy = np.abs(ev(lf, cf, th + 1j * y)).max()
                    sup_f = max(sup_f, fy)
                    sup_u = max(sup_u, np.abs(u).max())
                    # the line-wise bound with that line's own min Re mu
                    ml = nm1 + ev(l, c, th + 1j * y).real.min()
                    if ml > 0:
                        r = np.abs(u).max() / (fy / ml)
                        wl = max(wl, r)
                        if r > 1 + 1e-7:
                            nbad += 1
                tot += 1
                r = sup_u / (sup_f / m_sig)
                worst = max(worst, r)
                if r > 1 + 1e-7:
                    nbad += 1
                # continuation: u on the real line, its Fourier series continued to y, against the line-y solve
                if nm1 <= 30 and sg <= 0.25:
                    xs0, (u0,) = march(nm1, w, l, c, [fm], y=0.0)
                    Nn = len(xs0) - 1
                    if Nn <= 1024:
                        uk = np.fft.fft(u0[:-1]) / Nn
                        kk = 2 * np.fft.fftfreq(Nn, d=1.0 / Nn)
                        keep = np.abs(kk) < Nn          # keep all but the Nyquist
                        keep &= np.abs(kk) <= 80
                        y = sg
                        cont = np.exp(1j * np.outer(xs0[:-1] + 1j * y, kk[keep]) ) @ uk[keep]
                        _, (uy,) = march(nm1, w, l, c, [fm], y=y)
                        d = np.abs(cont - uy[:-1]).max() / np.abs(uy).max()
                        if d > 1e-6:
                            nbad += 1
    check("strip: sup|u| <= sup|f|/m_sigma (real-on-axis and general complex q); min Re q on the boundary; continuation",
          nbad == 0, "%d strips, %d violations; worst sup|u|/bound %.9f, worst line-wise ratio %.9f"
          % (tot, nbad, worst, wl))


# ------------------------------------------------------------------------------- Lemma 3, weighted l1 (own)
def wts(M, sigma, unreduced=False):
    j = np.arange(M)
    if unreduced:
        l = np.fft.fftfreq(M, d=1.0 / M)               # signed, not folded in modulus
        return np.exp(sigma * 2.0 * l)
    else:
        l = np.fft.fftfreq(M, d=1.0 / M)
        l = np.where(np.abs(l) == M / 2, M / 2, l)
    return np.exp(sigma * 2.0 * np.abs(l))


def chk_submult():
    """w(a + b mod M) <= w(a) w(b) for every pair of grid indices, Nyquist included, folded weights"""
    bad = 0
    n = 0
    for M in range(2, 65):
        for sg in (0.05, 0.5, 2.0):
            w = wts(M, sg, unreduced=(MUT == "unreduced"))
            for a_ in range(M):
                for b_ in range(M):
                    n += 1
                    if w[(a_ + b_) % M] > w[a_] * w[b_] * (1 + 1e-12):
                        bad += 1
    check("submult: e^(sigma |k|) with the representative of smallest modulus is submultiplicative mod M, every pair, M 2..64",
          bad == 0, "%d pairs, %d violations" % (n, bad))


def chk_l1():
    nbad = 0
    tot = 0
    worst = 0.0
    unr_bad = 0
    for nm1 in (3, 30, 300, 3000):
        for M in (8, 9, 16, 17, 32):
            for rep in range(2 if FAST else 6):
                sg = float(RNG.choice([0.05, 0.1, 0.25, 0.5]))
                K = int(RNG.integers(1, 6))
                l, c = rand_trig(K, 0.6)
                c = c.copy()
                c[l == 0] = 0
                F = np.fft.fft(np.eye(M), axis=0) / M              # grid -> coefficients
                Fi = np.linalg.inv(F)
                th = np.pi * np.arange(M) / M
                for mode in ("pos", "neg"):
                    q0 = evr(l, c, th)
                    nq = np.abs(np.fft.fft(q0 - q0.mean()) / M) @ wts(M, sg)
                    lam = RNG.uniform(0.05, 0.9) * (nm1 / 2.0) / max(nq, 1e-300) if mode == "pos" else \
                        RNG.uniform(0.05, 0.5) * (nm1 / 2.0) / max(nq, 1e-300)
                    q = lam * q0
                    qbar = (0.0 if mode == "pos" else -0.3 * nm1)
                    q = q + qbar
                    qt = q - q.mean()
                    mubar = nm1 + q.mean()
                    nqt = np.abs(np.fft.fft(qt) / M) @ wts(M, sg)
                    if nqt >= mubar:
                        continue
                    w = RNG.uniform(2.0, 6.0)
                    A = w * dfold(M) - np.diag(nm1 + q)
                    Ai = np.linalg.inv(A)
                    Ah = F @ Ai @ Fi
                    for unred in (False,):
                        wt = wts(M, sg, unreduced=unred)
                        # weighted l1 norm of coefficient vectors: sum |f_k| wt_k ; operator norm = max col
                        nrm = float(np.max((wt[:, None] * np.abs(Ah)).sum(axis=0) / wt))
                        bound = 1.0 / ((nm1 if MUT == "nomean" else mubar) - nqt)
                        if unred:
                            if nrm > bound * (1 + 1e-9):
                                unr_bad += 1
                            continue
                        tot += 1
                        worst = max(worst, nrm / bound)
                        if nrm > bound * (1 + 1e-9):
                            nbad += 1
    check("l1: ||L^-1||_sigma <= 1/(mubar - ||q - qbar||_sigma) on the collocation matrix, weights reduced mod the grid",
          nbad == 0, "%d cases, %d violations; worst measured/bound %.9f" % (tot, nbad, worst))


# ------------------------------------------------------------------------------------------------- Lemma 4
def chk_lemma4():
    nbad = 0
    tot = 0
    wr1 = wr2 = wr3 = 0.0
    fd1 = fd2 = 0.0
    sgc = -1.0 if MUT == "signc" else 1.0
    for nm1 in (1, 3, 10, 100, 1000, 10000):
        for rep in range(2 if FAST else 4):
            x = float(RNG.uniform(0.05, 1.0))
            w = RNG.uniform(2.0, 6.0)
            fl = [rand_trig(3, 0.5) for _ in range(3)]            # p, m, c shapes
            th = np.linspace(0, np.pi, 2001)
            lp, cp = fl[0]
            lm, cm = fl[1]
            lc, cc = fl[2]
            cc = cc.copy()
            cc[lc == 0] = 0
            cc = cc * 0.1
            cc[lc == 0] = RNG.uniform(0.6, 1.4)
            cm = cm.copy()
            cp = cp.copy()
            # make p + m large and p - m small so that q < 0 where x < c
            lp, cp = lp, cp
            cm = -cp + 0.1 * cm
            P = lambda t, lp=lp, cp=cp: ev(lp, cp, t).real
            Mf = lambda t, lm=lm, cm=cm: ev(lm, cm, t).real
            Cf = lambda t, lc=lc, cc=cc: ev(lc, cc, t).real
            qf = lambda p, m, c: ((x - c) * p * p + (x + c) * m * m) / x
            q = qf(P(th), Mf(th), Cf(th))
            lam = 1.0
            if q.min() < 0:
                eps = float(RNG.choice([0.5, 0.1, 0.01]))
                lam = np.sqrt((1 - eps) * nm1 / abs(q.min()))
            else:
                lam = np.sqrt(0.5 * nm1 / max(q.max(), 1e-300))
            lam = min(lam, np.sqrt(3 * nm1 / max(abs(q).max(), 1e-300)))
            cp = cp * lam
            cm = cm * lam
            P = lambda t, lp=lp, cp=cp: ev(lp, cp, t).real
            Mf = lambda t, lm=lm, cm=cm: ev(lm, cm, t).real
            # q is a trig poly of degree <= 2*3*2: build its coefficients exactly by sampling (period pi)
            Nq = 64
            thg = np.pi * np.arange(Nq) / Nq

            def qcoef(p, m, c):
                qq = qf(p(thg), m(thg), c(thg))
                return np.fft.fftshift(np.fft.fftfreq(Nq, 1.0 / Nq)).astype(int), np.fft.fftshift(np.fft.fft(qq) / Nq)

            def Bsolve(p, m, c):
                lq, cq = qcoef(p, m, c)
                _, (Bm,) = march(nm1, w, lq, cq, [lambda t: -nm1 * np.ones_like(t, dtype=complex)])
                return lq, cq, Bm.real

            lq, cq, B0 = Bsolve(P, Mf, Cf)
            xs = np.linspace(0, np.pi, len(B0))
            qg = evr(lq, cq, xs)
            m0 = nm1 + trange(lq, cq)[0]
            if m0 <= 0:
                continue
            # direction fields, sup norm <= 1
            dirs = []
            for k in range(2):
                dd = []
                for j in range(3):
                    ld, cd = rand_trig(3, 0.5)
                    cd = cd / np.abs(evr(ld, cd, th)).max()
                    dd.append((ld, cd))
                dirs.append(dd)
            wp = lambda t: 2 * (x - Cf(t)) * P(t) / x
            wm = lambda t: 2 * (x + Cf(t)) * Mf(t) / x
            wc = lambda t: -sgc * (P(t) ** 2 - Mf(t) ** 2) / x
            W1 = np.abs(wp(th)).max() + np.abs(wm(th)).max() + np.abs(wc(th)).max()
            W2 = 2 * np.abs((x - Cf(th)) / x).max() + 2 * np.abs((x + Cf(th)) / x).max() \
                + 4 * np.abs(P(th) / x).max() + 4 * np.abs(Mf(th) / x).max()
            dp = [(lambda t, d=d: ev(d[0][0], d[0][1], t).real) for d in dirs]
            dm = [(lambda t, d=d: ev(d[1][0], d[1][1], t).real) for d in dirs]
            dc = [(lambda t, d=d: ev(d[2][0], d[2][1], t).real) for d in dirs]
            dq = [(lambda t, k=k: wp(t) * dp[k](t) + wm(t) * dm[k](t) + wc(t) * dc[k](t)) for k in range(2)]
            # first derivative by the formula: L dB = B dq   (march solves L u = f)
            from scipy.interpolate import CubicSpline
            spl = lambda v: CubicSpline(xs, v, bc_type="periodic")
            Bint = spl(B0)
            Bint = (lambda S: (lambda t: S(np.asarray(t).real)))(Bint)
            xs1, (dB,) = march(nm1, w, lq, cq, [lambda t: Bint(t) * dq[0](t.real)])
            dB = dB.real
            # central difference in the direction
            hh = min(1e-4, 0.05 * m0 / (W1 + 1e-300))
            _, _, Bp = Bsolve(lambda t: P(t) + hh * dp[0](t), lambda t: Mf(t) + hh * dm[0](t), lambda t: Cf(t) + hh * dc[0](t))
            _, _, Bm_ = Bsolve(lambda t: P(t) - hh * dp[0](t), lambda t: Mf(t) - hh * dm[0](t), lambda t: Cf(t) - hh * dc[0](t))
            fd = (Bp - Bm_) / (2 * hh)
            sc = max(np.abs(fd).max(), 1e-300)
            e = np.abs(fd - dB).max() / sc
            fd1 = max(fd1, e)
            tot += 1
            if e > 2e-4 and np.abs(fd).max() > 1e-12:
                nbad += 1
            # bounds: ||dB|| <= (n-1) W1 / m0^2 ; second derivative; c equation
            b1 = nm1 * W1 / m0 ** 2
            wr1 = max(wr1, np.abs(dB).max() / b1)
            if np.abs(dB).max() > b1 * (1 + 1e-9):
                nbad += 1
            qmax = trange(lq, cq)[1]
            dcx = nm1 * np.abs(dB / B0 ** 2).max()
            b3 = W1 * (nm1 + qmax) ** 2 / m0 ** 2
            wr3 = max(wr3, dcx / b3)
            if dcx > b3 * (1 + 1e-9):
                nbad += 1
            # second derivative along dirs 0,1: L d1d2B = B d1d2q + d1q d2B + d2q d1B
            def d1d2q(t):
                c_ = Cf(t)
                return (2 * (x - c_) / x * dp[0](t) * dp[1](t) + 2 * (x + c_) / x * dm[0](t) * dm[1](t)
                        - 2 * P(t) / x * (dp[0](t) * dc[1](t) + dc[0](t) * dp[1](t))
                        + 2 * Mf(t) / x * (dm[0](t) * dc[1](t) + dc[0](t) * dm[1](t)))
            _, (dB1,) = march(nm1, w, lq, cq, [lambda t: Bint(t) * dq[1](t.real)])
            dB1 = dB1.real
            S1, S2_ = spl(dB), spl(dB1)
            B1i = lambda t: S1(np.asarray(t).real)
            B2i = lambda t: S2_(np.asarray(t).real)
            rhs = lambda t: Bint(t) * d1d2q(t.real) + dq[0](t.real) * B2i(t) + dq[1](t.real) * B1i(t)
            _, (ddB,) = march(nm1, w, lq, cq, [rhs])
            ddB = ddB.real
            b2 = nm1 / m0 ** 2 * (W2 + 2 * W1 ** 2 / m0)
            wr2 = max(wr2, np.abs(ddB).max() / b2)
            if np.abs(ddB).max() > b2 * (1 + 1e-9):
                nbad += 1
            # mixed second difference by finite differences: d^2/(ds dt) B(p + s dp0 + t dp1, ...)
            def Bst(s, t_):
                return Bsolve(lambda u: P(u) + s * dp[0](u) + t_ * dp[1](u), lambda u: Mf(u) + s * dm[0](u) + t_ * dm[1](u),
                              lambda u: Cf(u) + s * dc[0](u) + t_ * dc[1](u))[2]
            def mixed_fd(hs):
                return (Bst(hs, hs) - Bst(hs, -hs) - Bst(-hs, hs) + Bst(-hs, -hs)) / (4 * hs * hs)
            hs = min(0.02, 0.05 * m0 / (W1 + 1e-300), np.sqrt(0.05 * m0 / (W2 + 1e-300)))       # keeps m0 > 0 over the stencil
            mixed = (4 * mixed_fd(hs / 2) - mixed_fd(hs)) / 3            # Richardson
            e2 = np.abs(mixed - ddB).max() / max(np.abs(ddB).max(), 1e-10)
            fd2 = max(fd2, e2)
            if e2 > 1e-3 and np.abs(ddB).max() > 1e-8:
                nbad += 1
            if OPT.get("v"):
                print("   lemma4 case n-1=%g x=%.3f m0/(n-1)=%.3g e1=%.1e e2=%.1e |ddB|=%.1e |dB|=%.1e" % (nm1, x, m0 / nm1, e, e2, np.abs(ddB).max(), np.abs(dB).max()))
    check("lemma4: L dB = B dq and the second-derivative identity against central differences; sup bounds with W1, W2; c eq",
          nbad == 0, "%d cases, %d violations; first-derivative FD mismatch %.1e, mixed second FD mismatch %.1e; "
          "worst measured/bound: dB %.3f, d1d2B %.3f, d(x c_x/c) %.3f" % (tot, nbad, fd1, fd2, wr1, wr2, wr3))


def chk_ball():
    nbad = 0
    tot = 0
    wr = 0.0
    th = np.linspace(0, np.pi, 801)
    for rep in range(200):
        x = float(RNG.uniform(0.02, 1.0))
        a = [rand_trig(3, 0.5) for _ in range(3)]
        p = evr(a[0][0], a[0][1], th)
        m = evr(a[1][0], a[1][1], th)
        c = evr(a[2][0], a[2][1], th) * 0.2 + RNG.uniform(0.5, 1.5)
        r = float(RNG.choice([1e-3, 1e-2, 0.1, 1.0, 3.0]))
        # worst-ish perturbations of sup norm r: random signs, and edge values
        dp = r * RNG.choice([-1, 1], size=th.size) * RNG.uniform(0.5, 1.0, size=th.size)
        dm = r * RNG.choice([-1, 1], size=th.size)
        dc = r * RNG.choice([-1, 1], size=th.size)
        q = ((x - c) * p * p + (x + c) * m * m) / x
        c2, p2, m2 = c + dc, p + dp, m + dm
        q2 = ((x - c2) * p2 * p2 + (x + c2) * m2 * m2) / x
        nP, nMm, nC = np.abs(p).max(), np.abs(m).max(), np.abs(c).max()
        rho = (1 + (nC + r) / x) * (2 * nP + 2 * nMm + 2 * r) * r + r * (nP ** 2 + nMm ** 2) / x
        if MUT == "rho":
            rho = (1 + nC / x) * (2 * nP + 2 * nMm) * r + r * (nP ** 2 + nMm ** 2) / x
        tot += 1
        wr = max(wr, np.abs(q2 - q).max() / rho)
        if np.abs(q2 - q).max() > rho * (1 + 1e-12):
            nbad += 1
    check("ball: sup|q' - q| <= rho(r) for sup-norm perturbations of size r", nbad == 0,
          "%d cases, %d violations, worst ratio %.3f" % (tot, nbad, wr))


# --------------------------------------------------------------------------------- symbolic checks
def chk_symbolic():
    import sympy as sp
    x, n, w, tau = sp.symbols("x n w tau", positive=True)
    p, m, c = sp.symbols("p m c")
    q = ((x - c) * p ** 2 + (x + c) * m ** 2) / x
    s, d = p + m, p - m
    lhs = sp.expand(q)
    rhs = sp.expand(sp.Rational(1, 2) * ((d - c * s / x) ** 2 + (1 - c ** 2 / x ** 2) * s ** 2))
    check("identity: q = (1/2)[(d - (c/x)s)^2 + (1 - c^2/x^2)s^2], d = p - m, s = p + m", sp.simplify(lhs - rhs) == 0)

    # centre: u = p + m, v = p - m,  (d_tau + x d_x) u = x d_x (c v / x),  (d_tau + x d_x) v = x^(1-n) d_x (x^(n-1) c u)
    P1, P2, P3, A2, M3 = (sp.Function(nm)(tau) for nm in ("P1", "P2", "P3", "A2", "M3"))
    C0, C1 = sp.Function("C0")(tau), sp.Function("C1")(tau)
    M2 = A2 - P2                                     # A2 = p2 + m2
    pp = x * P1 + x ** 2 * P2 + x ** 3 * P3
    mm = -x * P1 + x ** 2 * M2 + x ** 3 * M3
    cc = C0 + C1 * x
    u, v = pp + mm, pp - mm
    e1 = sp.diff(u, tau) + x * sp.diff(u, x) - x * sp.diff(cc * v / x, x)
    e2 = sp.diff(v, tau) + x * sp.diff(v, x) - (cc * sp.diff(u, x) + sp.diff(cc, x) * u + (n - 1) * cc * u / x)
    e1 = sp.expand(e1)
    e2 = sp.expand(e2)
    assert sp.simplify(e1.coeff(x, 0)) == 0 and sp.simplify(e2.coeff(x, 0)) == 0
    S2 = sp.solve(sp.Eq(e2.coeff(x, 1), 0), A2)[0]
    S2m = -S2 if MUT == "centre" else S2
    qx = sp.expand(((x - cc) * pp ** 2 + (x + cc) * mm ** 2) / x)
    q2 = qx.coeff(x, 2)
    q1c = qx.coeff(x, 1)
    q2s = sp.simplify(q2.subs(A2, S2m))
    p1p = sp.diff(P1, tau)
    note = 2 * (n - 1) / (n + 1) * (P1 - p1p / (n - 1)) ** 2 - 2 * p1p ** 2 / (n ** 2 - 1)
    dif = sp.simplify(q2s - note)
    check("centre: q = x^2[2(n-1)/(n+1) (p1 - p1'/(n-1))^2 - 2 p1'^2/(n^2-1)] + O(x^3), from the u,v equations",
          dif == 0 and sp.simplify(q1c) == 0 and sp.simplify(qx.coeff(x, 0)) == 0, "difference %s, order x^0 and x^1 of q: 0" % dif)
    # this form also equals 2 p1 [(n-1) p1 - 2 p1']/(n+1)
    alt = sp.simplify(q2s - 2 * P1 * ((n - 1) * P1 - 2 * p1p) / (n + 1))
    check("centre: and q2 = 2 p1[(n-1)p1 - 2p1']/(n+1)", alt == 0)


def chk_matrix_inf():
    rows = []
    for nm1 in (30, 300, 3000, 30000):
        M = 32
        A = 3.8 * dfold(M) - nm1 * np.eye(M)
        rows.append((nm1, nm1 * np.abs(np.linalg.inv(A)).sum(axis=1).max()))
    ok = rows[0][1] > 1.0 + 1e-3 and rows[-1][1] < rows[0][1]
    check("matrix_inf: (n-1) * ||inverse||_inf of w D - (n-1) at q = 0, M = 32 (> 1 at low n, falls toward 1)",
          ok, "; ".join("n-1=%d: %.4f" % r for r in rows))


# ------------------------------------------------------------------------------------------------- states
def chk_states():
    pat = OPT.get("states", os.path.expanduser("~/states/release_ls_h*_D*.0000.npz"))
    files = sorted(glob.glob(pat), key=lambda f: float(f.split("_D")[1].split(".0000")[0]))
    if not files:
        print("note: no state files match", pat)
        return
    nbad = 0
    cmax = 0.0
    out = []
    for f in files:
        z = np.load(f, allow_pickle=False)
        meta = json.loads(str(z["meta"]))
        y = sum(z[k].astype(float) for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in z.files)
        M, nodes = meta["M"], meta["nodes"]
        K = len(nodes)
        nm1 = meta["D"] - 3.0
        Delta = y[-1]
        w = 2 * np.pi / Delta
        D = dfold(M)
        worst_hi = 0.0
        winf = 0.0
        qmin = 1e300
        for i, x in enumerate(nodes):
            o = 2 * M + 3 * M * i
            p, m, c = (y[o + j * M:o + (j + 1) * M] for j in range(3))
            q = ((x - c) * p * p + (x + c) * m * m) / x
            cmax = max(cmax, c.max())
            mu = nm1 + q
            A = w * D - np.diag(mu)
            nrm = 1 / sig(A)[1]
            up = 1 / mu.min()
            lo = 1 / np.sqrt(np.mean(mu ** 2))
            if not (lo * (1 - 1e-9) <= nrm <= up * (1 + 1e-9)):
                nbad += 1
            worst_hi = max(worst_hi, nrm / up)
            qmin = min(qmin, q.min())
            winf = max(winf, nm1 * np.abs(np.linalg.inv(A)).sum(axis=1).max())
        o = 2 * M + 3 * M * K
        mh = y[o:o + M]
        mu = nm1 + 2 * mh * mh
        A = w * D - np.diag(mu)
        nrm = 1 / sig(A)[1]
        if not (1 / np.sqrt(np.mean(mu ** 2)) * (1 - 1e-9) <= nrm <= (1 / mu.min()) * (1 + 1e-9)) or mu.min() < nm1:
            nbad += 1
        worst_hi = max(worst_hi, nrm * mu.min())
        winf = max(winf, nm1 * np.abs(np.linalg.inv(A)).sum(axis=1).max())
        out.append("D %g: q_min %.2e, max (n-1)||L^-1||_2 %.9f, (n-1)||matrix^-1||_inf %.4f" % (meta["D"], qmin, worst_hi, winf))
    check("states: own solves, 1/rms(mu) <= ||L^-1||_2 <= 1/m0 at every node of every stored state; c <= 1",
          nbad == 0 and cmax <= 1.0 + 1e-12, "%d states (nodes and horizon), max c = %.9f; %s" % (len(files), cmax, "; ".join(out)))



# ======================================================================================= part B: the map's checks
def dfold_odd(M):
    """folded d/dtheta for odd fields (f(theta + pi) = -f(theta)) on the half grid: the full 2M-point cot sum, second half
    subtracted"""
    N = 2 * M
    D = np.zeros((M, M))
    for i in range(M):
        for j in range(M):
            for jj, sgn in ((j, 1.0), (j + M, -1.0)):
                if jj != i:
                    D[i, j] += sgn * 0.5 * (-1) ** (i - jj) / np.tan((i - jj) * np.pi / N)
    return D


def read_state(f):
    z = np.load(f, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    y = sum(z[k].astype(float) for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in z.files)
    M, nodes = meta["M"], meta["nodes"]
    K = len(nodes)
    n = meta["D"] - 2.0
    w = 2 * np.pi / y[-1]
    fields = []
    for i, x in enumerate(nodes):
        o = 2 * M + 3 * M * i
        fields.append((x,) + tuple(y[o + j * M:o + (j + 1) * M] for j in range(3)))
    return dict(gain=meta.get("delta_gain"), F=meta.get("F"), fullF=meta.get("full_F"), kfreeze=meta.get("kfreeze"), M=M, n=n, w=w, p1=y[:M], c0=y[M:2 * M], nodes=fields, mh=y[2 * M + 3 * M * K:2 * M + 3 * M * K + M],
                D=meta["D"])


def xderivs(st, mutate=""):
    """p_x, m_x, c_x and B at each node, from the x-equations (which hold on a solution) and the slaved B:
       x c_x/c = (n-1)(1/B - 1);  (x - c) p_x = -w p_th + c_x p - c p/x + n c (p+m)/(2x);
       (x + c) m_x = -w m_th - c_x m + c m/x - n c (p+m)/(2x)"""
    M, n, w = st["M"], st["n"], st["w"]
    De, Do = dfold(M), dfold_odd(M)
    out = []
    sg = -1.0 if mutate == "xder" else 1.0
    for (x, p, m, c) in st["nodes"]:
        q = ((x - c) * p * p + (x + c) * m * m) / x
        A = w * De - np.diag(n - 1 + q)
        B = 1 + np.linalg.solve(A, q)
        cx = c * (n - 1) * (1 / B - 1) / x
        pt, mt = w * Do @ p, w * Do @ m
        px = (-pt + cx * p - c * p / x + sg * n * c * (p + m) / (2 * x)) / (x - c)
        mx = (-mt - cx * m + c * m / x - sg * n * c * (p + m) / (2 * x)) / (x + c)
        out.append((x, p, m, c, B, px, mx, cx))
    return out


def lag_deriv(xs, vals, x0):
    """derivative at x0 of the Lagrange interpolant through (xs, vals[:, k]) for each column k"""
    xs = np.asarray(xs)
    d = np.zeros(vals.shape[1])
    for i in range(len(xs)):
        li = 0.0
        for j in range(len(xs)):
            if j == i:
                continue
            term = 1.0 / (xs[i] - xs[j])
            for k in range(len(xs)):
                if k != i and k != j:
                    term *= (x0 - xs[k]) / (xs[i] - xs[k])
            li += term
        d += li * vals[i]
    return d


def wnorm_row(st, mutate=""):
    """the quantities of section 2 of the note, for one state: sizes of the fields and of their x-derivatives in the weights"""
    n = st["n"]
    nd = xderivs(st, mutate)
    sq = np.sqrt(n)
    r = {}
    r["p1"] = np.abs(st["p1"]).max() * sq                                         # the centre datum, x -> 0 of p/x
    r["Cp"] = max(np.abs(p).max() / x for (x, p, m, c, B, px, mx, cx) in nd) * sq        # sup |p|/x
    r["Cm"] = max(np.abs(m).max() / x for (x, p, m, c, B, px, mx, cx) in nd) * sq
    r["Cc"] = max(np.abs(c - st["c0"]).max() / x ** 2 for (x, p, m, c, B, px, mx, cx) in nd) * n   # sup |c - c0|/x^2
    r["dCp"] = max(np.abs(px - p / x).max() for (x, p, m, c, B, px, mx, cx) in nd) * sq * n      # sup |x d_x(p/x)| n^(3/2)
    r["dCm"] = max(np.abs(mx - m / x).max() for (x, p, m, c, B, px, mx, cx) in nd) * sq * n
    # horizon side: R = (1 - x^2) |x f_x| / (n |f|_inf), at the last node, f = p, m
    x, p, m, c, B, px, mx, cx = nd[-1]
    r["Hp"] = (1 - x * x) * np.abs(x * px).max() / np.abs(p).max()                # = n * R: O(1) means no fast part
    r["Hm"] = (1 - x * x) * np.abs(x * mx).max() / np.abs(m).max()
    r["mh"] = np.abs(st["mh"]).max() * sq
    # the same on the last node's p, in the weight of the singular exponent: ln of sup |p| x^(n-1)  (the wrong weight)
    r["wrong_ln"] = float(max(np.log(np.abs(p).max()) + (n - 1) * np.log(x) for (x, p, m, c, B, px, mx, cx) in nd))
    if mutate == "weightC":
        r["Cp_ln"] = r["wrong_ln"] + 0.5 * np.log(n)                    # the weight x^(n-1) in place of 1/x
    return r, nd


def chk_xder(sts):
    """the x-equations' derivatives against the derivative of the degree-4 interpolant through the five nodes, at x = 0.5"""
    worst = 0.0
    for st in sts:
        nd = xderivs(st, MUT)
        xs = [t[0] for t in nd]
        if len(xs) != 5:
            continue
        for k, (nm, ix) in enumerate((("p", 5), ("m", 6))):
            vals = np.array([t[ix - 4] for t in nd])                 # p or m at the nodes
            d_int = lag_deriv(xs, vals, 0.5)
            d_ode = nd[2][ix]
            worst = max(worst, np.abs(d_int - d_ode).max() / np.abs(d_ode).max())
    check("xder: p_x, m_x from the x-equations = derivative of the interpolant through the nodes at x = 0.5 (rel 3e-2)",
          worst < 3e-2, "worst relative difference %.2e over %d states" % (worst, len(sts)))


def chk_centre_state(sts):
    """p/x at the first node against the centre datum p1: the regular series p = x p1 + O(x^2)"""
    worst = 0.0
    for st in sts:
        x, p, m, c = st["nodes"][0]
        worst = max(worst, np.abs(p / x - st["p1"]).max() / np.abs(st["p1"]).max())
    check("centre_state: p(0.3)/0.3 = p1 to the regular series' x^2 term (rel 0.1)", worst < 0.1, "worst %.2e over %d states" % (worst, len(sts)))


def chk_weights(sts, fc_in=None, fc_out=None):
    rows = [wnorm_row(st, MUT)[0] for st in sts]
    ns = np.array([st["n"] for st in sts])
    Ds = [st["D"] for st in sts]
    keys = ["p1", "Cp", "Cm", "Cc", "dCp", "dCm", "Hp", "Hm", "mh"]
    print("\n  weighted sizes (x sqrt(n) for p, m; x n for c; Hp, Hm are (1-x^2)|x f_x|/|f| at the last node):")
    print("  " + "D".rjust(8) + "".join(k.rjust(10) for k in keys))
    for D, r in zip(Ds, rows):
        print("  " + ("%g" % D).rjust(8) + "".join(("%.4f" % r[k]).rjust(10) for k in keys))
    ok = True
    spread = {}
    for k in keys:
        if MUT == "weightC" and k == "Cp":
            lv = np.array([r["Cp_ln"] for r in rows])
        else:
            lv = np.log(np.array([r[k] for r in rows]))
        spread[k] = float(np.expm1(min(lv.max() - lv.min(), 700.0)))
    # flatness: sizes times the power of n of the claim must not drift by more than 25% over D 250 .. 32000
    flat = all(spread[k] < 0.25 for k in keys)
    check("weights: sup |p|/x, |m|/x, |c - c0|/x^2, |x d_x(p/x)| and (1 - x^2)|x f_x|/|f| are flat after the n-power (n^(3/2) for the x-derivative; spread < 25%)",
          flat, "spreads " + ", ".join("%s %.1e" % (k, spread[k]) for k in keys))
    # the wrong weight, x^(n-1): ln sup |p| x^(n-1) must drift by far more than the flat quantities
    lw = np.array([r["wrong_ln"] for r in rows])
    wrong_flat = (lw.max() - lw.min()) < 1.0
    check("weights, control: the weight x^(n-1) (the singular exponent) is NOT flat: ln sup |p| x^(n-1) drifts",
          not wrong_flat, "ln sup = " + ", ".join("%.1f" % v for v in lw) + " at D " + ", ".join("%g" % d for d in Ds))
    # planted: the singular mode x^(1-n) has an infinite weighted norm at the centre, the regular x p1 a finite one;
    # the fast mode E = ((1-z)/z)^(n/2) is exactly 1 in the horizon weight
    n = ns[0]
    xs = np.array([1e-1, 1e-2, 1e-3])
    sing = (-n) * np.log(xs)                                         # ln of |x^(1-n)|/x
    reg = np.abs(xs * 1.0) / xs
    lnE = lambda x: 0.5 * n * (np.log1p(-x * x) - 2 * np.log(x))
    xE = 0.7
    dlnE = (lnE(xE * (1 + 1e-6)) - lnE(xE * (1 - 1e-6))) / (2e-6)       # x d_x ln E
    Hpl = (1 - xE * xE) * abs(dlnE) / n
    check("planted: x^(1-n)/x grows toward the centre, x p1/x does not; (1-x^2)|x E_x|/(n E) = 1 for the fast mode",
          sing[2] > sing[0] + 100 and abs(reg[2] - reg[0]) < 1e-12 and abs(Hpl - 1.0) < 1e-5,
          "ln singular at x = 0.1, 0.01, 0.001: %.0f, %.0f, %.0f; regular %.1f; fast-mode ratio %.8f" % (sing[0], sing[1], sing[2], reg[0], Hpl))
    # forecast
    if fc_out:
        lastn = float(os.environ.get("FC_N", "31998"))
        fc = {}
        for k in keys:
            v = np.array([r[k] for r in rows])
            b, a = np.polyfit(np.log(ns), np.log(v), 1)
            fc[k] = float(np.exp(a + b * np.log(lastn)))
        json.dump(dict(n=lastn, forecast=fc, fit_from=Ds), open(fc_out, "w"), indent=1)
        print("  forecast written to", fc_out, json.dumps(fc))
    if fc_in:
        fc = json.load(open(fc_in))
        r = rows[-1]
        errs = {k: r[k] / fc["forecast"][k] - 1 for k in keys}
        check("forecast: D %g from the three smaller D, each quantity within 10%%" % Ds[-1],
              max(abs(e) for e in errs.values()) < 0.10, ", ".join("%s %+.1e" % (k, e) for k, e in errs.items()))


def chk_memory():
    """bytes per arb entry at a given precision, measured in a fresh process, and a dense n x n inverse's memory"""
    import subprocess
    code = ("import sys\nfrom flint import arb, arb_mat, ctx\nbits=int(sys.argv[1]); n=int(sys.argv[2]); ctx.prec=bits\n"
            "r=lambda: int(open('/proc/self/statm').read().split()[1])*4096\nx=arb(1)/arb(3)\n"
            "vals=[x*(i+1)/(j+2) for i in range(n) for j in range(n)]\nr0=r()\nA=arb_mat(n,n,vals)\nprint((r()-r0)/n/n)\n")
    res = {}
    for bits in (128, 256, 512):
        out = subprocess.run([sys.executable, "-I", "-c", code, str(bits), "400"], capture_output=True, text=True).stdout
        res[bits] = float(out.strip())
    model = lambda bits: 48 + (0 if bits <= 128 else 8 * (-(-bits // 64)) + 16)
    ok = all(abs(res[b] - model(b)) / model(b) < 0.25 for b in res)
    check("memory: bytes per arb entry = 48 + 8 ceil(bits/64) + 16 above 128 bits (model within 25% of a fresh-process measure)",
          ok, "; ".join("%d bits: %.0f (model %d)" % (b, res[b], model(b)) for b in sorted(res)))
    return model



def theta_slope(v, odd):
    """slope of ln|a_k| against the harmonic number k of the full period (odd fields have odd k), a least-squares fit over
    the harmonics but the first and the last three"""
    M = len(v)
    full = np.concatenate([v, -v if odd else v])
    amp = np.abs(np.fft.rfft(full))[1:M + 1] / (2 * M)
    ks = np.arange(1, M + 1)
    sel = (ks % 2 == (1 if odd else 0)) if MUT != "theta" else (ks % 2 == (0 if odd else 1))
    sel &= amp > 1e-300
    if sel.sum() < 6:
        return float("nan")
    return float(np.polyfit(ks[sel][1:-3], np.log(amp[sel][1:-3]), 1)[0])


def chk_theta(sts):
    rows = []
    for st in sts:
        rows.append((st["D"], st["M"], theta_slope(st["mh"], True), theta_slope(st["nodes"][2][1], True),
                     theta_slope(st["nodes"][2][3], False), theta_slope(st["p1"], True)))
    print("\n  theta spectra: slope of ln|a_k| per harmonic number k (mh, p at x = 0.5, c at x = 0.5, p1)")
    for r in rows:
        print("  D %-8g M %-3d" % r[:2] + "".join("%9.3f" % v for v in r[2:]))
    big = [r for r in rows if r[1] == max(q[1] for q in rows)]
    ok = len(big) >= 2 and all(np.isfinite(r[2:]).all() for r in rows)
    spread = 0.0
    if ok:
        for j in (2, 3, 5):
            v = np.array([r[j] for r in big])
            spread = max(spread, float(np.abs(v).max() / np.abs(v).min() - 1))
    check("theta: the slope of ln|a_k| against k of m_h, p and p1 is the same at every D with the same M (spread < 10%) and between -0.8 and -2",
          ok and spread < 0.10 and all(-2.0 < r[j] < -0.8 for r in rows for j in (2, 3, 5)),
          "M %d: %d states, spread %.1e; slopes of m_h %s" % (big[0][1], len(big), spread, ", ".join("%.3f" % r[2] for r in rows)))



def chk_gauge(sts):
    """the horizon's surface-gravity mean: lambda = 4 pi mu / Delta = 1 - <c_x(1)>, c_x(1) = (n-1)(a_h^2 - 1) = (n-1)(1/B_h - 1)
    (RT_FORMULATION.md section 2). Lemma 1 with q_h = 2 m_h^2 >= 0 gives 0 <= c_x(1) <= max q_h = 2 max m_h^2"""
    ok = True
    rows = []
    for st in sts:
        M, n, w = st["M"], st["n"], st["w"]
        mh = st["mh"]
        q = 2 * mh * mh * (-1.0 if MUT == "gauge" else 1.0)
        B = 1 + np.linalg.solve(w * dfold(M) - np.diag(n - 1 + q), q)
        cx = (n - 1) * (1 / B - 1)
        hi = 2 * np.abs(mh).max() ** 2
        ok &= (cx.min() >= -1e-3 * hi) and (cx.max() <= hi * (1 + 1e-3))     # the grid B is not the continuous one (1e-9 in B)
        rows.append((st["D"], cx.mean() * n, cx.max() * n, hi * n))
    check("gauge: 0 <= c_x(1) = (n-1)(a_h^2 - 1) <= 2 max m_h^2 on the states, so lambda - 1 = -<c_x(1)> = O(1/n)", ok,
          "; ".join("D %g: n<c_x(1)> %.4f, n max c_x(1) %.4f, bound n 2 max m_h^2 %.4f" % r for r in rows))



def print_sizes():
    """the size of a certificate's finite part: unknowns, the precision a dense interval inverse needs (log2 kappa + 30 bits,
    rounded up to a multiple of 64) and its memory (48 + 8 limbs + 16 bytes an entry above 128 bits). The kappas are
    quoted from the notes named; the D 250 and RT rows are extrapolations, marked."""
    import math
    entry = lambda bits: 48 if bits <= 128 else 48 + 8 * (-(-bits // 64)) + 16
    bits_for = lambda kap: 64 * math.ceil((math.log2(kap) + 30) / 64)
    piv100, piv200 = 6.9e19, 5e39                      # LU pivot ratios of the pinned chain, RT_FORMULATION.md section 4
    slope = math.log(piv200 / piv100) / 100.0
    rows = []
    rows.append(("form S, D 60: M 32, K 5", 577, 1.7e31, "measured, form A at D 60, M 32, k > 13 frozen (T76)"))
    rows.append(("form S, D 250: M 32, K 5", 577, piv200 * math.exp(slope * 50), "extrapolated from the pivot ratios at D 100, 200"))
    rows.append(("two-series join, D 250 to 1000: M 32", 97, piv200 * math.exp(slope * 50), "same kappa, not measured for this layout"))
    rows.append(("two-series join: M 48", 145, piv200 * math.exp(slope * 50), "same"))
    kap41 = 7.4e16                                      # 32 x 41 at D 60, kappa after the first step (not a grid that holds Delta)
    for D in (60, 250):
        p = 10.2 + 1.4 * (D - 10)
        kap = kap41 * (101.0 / 41.0) ** p
        rows.append(("RT 32 x 101, D %d" % D, 11425, kap, "extrapolated: sigma_min ~ N^-p, p = 10.2 + 1.4 (D - 10), from 32 x 41; D 250: grid unknown, L a lower bound"))
    print("\n  sizes of a certificate's finite part (unknowns L, kappa, bits, bytes an entry, one dense L x L matrix):")
    for name, L, kap, src in rows:
        b = bits_for(kap)
        print("  %-40s L %6d  kappa %.1e  bits %4d  %3d B/entry  %9.3f GB  [%s]" % (name, L, kap, b, entry(b), L * L * entry(b) / 1e9, src))
    return rows


def part_map():
    pat = OPT.get("states", os.path.expanduser("~/states/release_ls_h*_D*.0000.npz"))
    Ds = [float(d) for d in OPT.get("Ds", "250,1000,4000,32000").split(",")]
    files = []
    for D in Ds:
        g = [f for f in glob.glob(pat) if abs(float(f.split("_D")[1].split(".0000")[0]) - D) < 1e-9]
        if not g:
            print("no state for D", D)
            return 1
        files.append(g[0])
    sts = [read_state(f) for f in files]
    chk_xder(sts)
    chk_centre_state(sts)
    chk_weights(sts, fc_in=OPT.get("forecast_in"), fc_out=OPT.get("forecast_out"))
    chk_theta(sts)
    chk_gauge(sts)
    print("\n  stored meta (informational): D, M, L = 3M(K+1)+1, kfreeze, delta_gain, F")
    for st in sts:
        print("  D %-8g M %-3d L %-5d kfreeze %-3s delta_gain %.3e  F %.2e  full_F %.2e" % (
            st["D"], st["M"], 3 * st["M"] * (len(st["nodes"]) + 1) + 1, st["kfreeze"], st["gain"] or float("nan"), st["F"] or float("nan"), st["fullF"] or float("nan")))
    model = chk_memory()
    print_sizes()
    print("\n%d checks, %d failed%s" % (len(ROWS), len(FAILS), (": " + ", ".join(FAILS)) if FAILS else ""))
    return 1 if FAILS else 0


def main():
    chk_matrix()
    chk_symbolic()
    chk_l2()
    chk_sup()
    chk_remarkB()
    chk_strip()
    chk_submult()
    chk_l1()
    chk_ball()
    chk_lemma4()
    chk_matrix_inf()
    chk_states()
    print("\n%d checks, %d failed%s" % (len(ROWS), len(FAILS), (": " + ", ".join(FAILS)) if FAILS else ""))
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(part_map() if OPT.get("part") == "map" else main())
