#!/usr/bin/env python3
"""nk_second.py: a Newton-Kantorovich proof that the echoing solution exists at D = infinity with every harmonic (#361).

The unknowns are the scaled coefficients Y[j, mu] = Y_(j,mu) rho^j (odd mu), c[p, nu] = c_(p,nu) rho^p (even nu) and omega.  Equations:
    F_Y = Y - A(c B(c Y)),   F_c = c - 1 - C(Y^2 c)/4,   F_w = Y[0,1] + Y[0,-1]
    A: 1/(2j+1+i mu w),   B: row j from row j+1 by 2(j+1)/(2j+2+i mu w)/rho,   C: row p from row p-1 by rho/p.
The notes are proof/A_all_second.md.  This file is the float part: the operators and the block of the derivative."""
import numpy as np
from scipy.signal import fftconvolve


def hw(a): return (a.shape[1] - 1) // 2


def pad(a, J, M):
    out = np.zeros((J, 2 * M + 1), complex); m = hw(a); j = min(J, a.shape[0]); k = min(m, M)
    out[:j, M - k:M + k + 1] = a[:j, m - k:m + k + 1]; return out


def mulmat(f, rj, rm, cj, cm):
    """dense matrix of multiplication by f from columns (cj, cm) to rows (rj, rm)"""
    M = hw(f); dj = rj[:, None] - cj[None, :]; dm = rm[:, None] - cm[None, :]
    ok = (dj >= 0) & (dj < f.shape[0]) & (np.abs(dm) <= M)
    return np.where(ok, f[np.clip(dj, 0, f.shape[0] - 1), np.clip(dm + M, 0, 2 * M)], 0)


class Float:
    """the operators of the system at a given omega and rho, on arrays of any shape"""

    def __init__(s, rho, w): s.rho, s.w = rho, w

    def mus(s, a): m = hw(a); return np.arange(-m, m + 1)[None, :]

    def alpha(s, J, M):
        return 1 / (2 * np.arange(J)[:, None] + 1 + 1j * np.arange(-M, M + 1)[None, :] * s.w)

    def beta(s, J, M):                                       # row jp of the table lowers to row jp - 1
        jp = np.arange(J)[:, None]; d = 2 * jp + 1j * np.arange(-M, M + 1)[None, :] * s.w
        return 2 * jp / np.where(d == 0, 1, d) / s.rho

    def A(s, f): return s.alpha(f.shape[0], hw(f)) * f

    def B(s, f): return (s.beta(f.shape[0], hw(f)) * f)[1:]

    def C(s, f):
        p = np.arange(1, f.shape[0] + 1)[:, None]; g = np.zeros((f.shape[0] + 1, f.shape[1]), complex); g[1:] = s.rho * f / p; return g

    def products(s, Y, c):
        P1 = fftconvolve(c, Y); Z = s.B(P1); P2 = fftconvolve(c, Z); Y2 = fftconvolve(Y, Y)
        M2 = hw(P2); da = -1j * np.arange(-M2, M2 + 1)[None, :] * s.alpha(P2.shape[0], M2) ** 2
        jp = np.arange(P1.shape[0])[:, None]; m1 = hw(P1); mu1 = np.arange(-m1, m1 + 1)[None, :]
        d1 = 2 * jp + 1j * mu1 * s.w; Zp = (-1j * mu1 * s.beta(P1.shape[0], m1) / np.where(d1 == 0, 1, d1) * P1)[1:]
        Gw = da * P2 + s.A(fftconvolve(c, Zp))
        return dict(P1=P1, Z=Z, P2=P2, Y2=Y2, P=P1, Gw=Gw)

    def residual(s, Y, c):
        """F_Y and F_c on arrays of the shape of the products"""
        q = s.products(Y, c); GY = s.A(q["P2"]); Y2c = fftconvolve(q["Y2"], c); Gc = s.C(Y2c) / 4
        J, M = GY.shape[0], hw(GY); FY = pad(Y, J, M) - GY
        J2, M2 = Gc.shape[0], hw(Gc); cc = pad(c, J2, M2); cc[0, M2] -= 1; Fc = cc - Gc
        return FY, Fc


class Block:
    """the derivative of F at a center, on the block j <= JB, |mu| <= MB for Y and p <= JB, |nu| <= NB for c, plus omega"""

    def __init__(s, fl, Y, c, JB, MB, NB, kappa=1.0):
        s.fl, s.Y, s.c, s.JB, s.MB, s.NB, s.kappa = fl, Y, c, JB, MB, NB, kappa
        s.yj, s.ym = [a.ravel() for a in np.meshgrid(np.arange(JB + 1), np.arange(-MB, MB + 1), indexing="ij")]
        k = s.ym % 2 == 1; s.yj, s.ym = s.yj[k], s.ym[k]
        s.cj, s.cm = [a.ravel() for a in np.meshgrid(np.arange(JB + 1), np.arange(-NB, NB + 1), indexing="ij")]
        k = s.cm % 2 == 0; s.cj, s.cm = s.cj[k], s.cm[k]
        s.nY, s.nC = len(s.yj), len(s.cj); s.n = s.nY + s.nC + 1
        MC = hw(c); s.ME = MB + MC
        e = np.arange(-s.ME, s.ME + 1); e = e[e % 2 == 1]
        jj, mm = np.meshgrid(np.arange(1, JB + 2), e, indexing="ij"); s.ej, s.em = jj.ravel(), mm.ravel()

    def weights(s): return np.concatenate([np.ones(s.nY), np.full(s.nC, s.kappa), [1.0]])

    def assemble(s, q):
        """DF as a dense complex matrix, in the unweighted coordinates; DF = I - DG.  q: the products of the center"""
        fl, Y, c, rho = s.fl, s.Y, s.c, s.fl.rho
        nY, nC, n = s.nY, s.nC, s.n; G = np.zeros((n, n), complex)
        al = 1 / (2 * s.yj + 1 + 1j * s.ym * fl.w)
        be = 2 * s.ej / (2 * s.ej + 1j * s.em * fl.w) / rho
        T1 = be[:, None] * mulmat(c, s.ej, s.em, s.yj, s.ym)
        T2 = mulmat(c, s.yj, s.ym, s.ej - 1, s.em)
        G[:nY, :nY] = al[:, None] * (T2 @ T1)
        Tc = be[:, None] * mulmat(Y, s.ej, s.em, s.cj, s.cm)
        G[:nY, nY:nY + nC] = al[:, None] * (mulmat(q["Z"], s.yj, s.ym, s.cj, s.cm) + T2 @ Tc)
        ok = s.cj >= 1; rr = np.where(ok, s.cj - 1, 0); pw = np.where(ok, rho / np.maximum(s.cj, 1), 0)
        G[nY:nY + nC, :nY] = 0.5 * pw[:, None] * np.where(ok[:, None], mulmat(q["P"], rr, s.cm, s.yj, s.ym), 0)
        G[nY:nY + nC, nY:nY + nC] = 0.25 * pw[:, None] * np.where(ok[:, None], mulmat(q["Y2"], rr, s.cm, s.cj, s.cm), 0)
        Gw = q["Gw"]; m = hw(Gw); ok = (s.yj < Gw.shape[0]) & (np.abs(s.ym) <= m)
        G[:nY, n - 1] = np.where(ok, Gw[np.clip(s.yj, 0, Gw.shape[0] - 1), np.clip(m + s.ym, 0, 2 * m)], 0)
        DF = -G; DF[np.arange(n - 1), np.arange(n - 1)] += 1
        i0 = np.where((s.yj == 0) & (s.ym == 1))[0][0]; i1 = np.where((s.yj == 0) & (s.ym == -1))[0][0]
        DF[n - 1, i0] = DF[n - 1, i1] = 1
        return DF

    def vec(s, Y, c, w):
        """unknowns -> the block's coordinates"""
        return np.concatenate([Y[s.yj, hw(Y) + s.ym], c[s.cj, hw(c) + s.cm], [w]])


def refine(Y, c, w, rho, B, Ainv, iters, J, M, show=True):
    """x <- x - A^dagger F(x) on the support (J, M): the block through Ainv, the rest through the identity (float, not rigorous)"""
    Y = pad(Y, J, M); c = pad(c, J, M); par = (np.arange(-M, M + 1) % 2 == 1)[None, :]
    for it in range(iters):
        fl = Float(rho, w); FY, Fc = fl.residual(Y, c)
        rY = pad(FY, J, M); rc = pad(Fc, J, M); r = B.vec(rY, rc, Y[0, M + 1] + Y[0, M - 1])
        d = Ainv @ r
        dY = np.where(par, rY, 0); dc = np.where(par, 0, rc)
        dY[B.yj, M + B.ym] = d[:B.nY]; dc[B.cj, M + B.cm] = d[B.nY:B.nY + B.nC]
        Y = Y - dY; c = c - dc; w = w - d[-1].real
        if show: print(f"  it {it}: |F_Y| {np.abs(FY).sum():.2e} (block rows {np.abs(r[:B.nY]).sum():.1e}) |F_c| {np.abs(Fc).sum():.2e}  dw {d[-1].real:.1e}", flush=True)
    return Y, c, w


# ---- exact and ball arithmetic of the center (python-flint) ----

def _flat(a, W):
    J, w1 = a.shape; out = [0] * ((J - 1) * W + w1)
    for j in range(J): out[j * W:j * W + w1] = a[j].tolist()
    return out


def _unflat(coeffs, J, W):
    out = np.empty((J, W), dtype=object); n = len(coeffs); coeffs = list(coeffs) + [0] * (J * W - n)
    for j in range(J): out[j] = coeffs[j * W:(j + 1) * W]
    return out


def conv_exact(a, b, poly, prec=None):
    """2D convolution of complex arrays given as (re, im) pairs of object arrays; poly is fmpz_poly or arb_poly"""
    (ar, ai), (br, bi) = a, b; J = ar.shape[0] + br.shape[0] - 1; W = ar.shape[1] + br.shape[1] - 1
    mk = lambda x: poly(_flat(x, W))
    A, Ai, Bq, Bi = mk(ar), mk(ai), mk(br), mk(bi)
    re = A * Bq - Ai * Bi; im = A * Bi + Ai * Bq
    co = lambda p: _unflat(p.coeffs(), J, W)
    return co(re), co(im)
