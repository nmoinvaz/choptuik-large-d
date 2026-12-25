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

    def assemble(s, q, ab=False):
        """DF as a dense complex matrix, in the unweighted coordinates; DF = I - DG.  q: the products of the center.
        With ab, every operand is replaced by its absolute value and the result is |DG| + I (nonnegative)"""
        f = np.abs if ab else (lambda x: x)
        fl, Y, c, rho = s.fl, f(s.Y), f(s.c), s.fl.rho
        nY, nC, n = s.nY, s.nC, s.n; G = np.zeros((n, n), complex)
        al = f(1 / (2 * s.yj + 1 + 1j * s.ym * fl.w))
        be = f(2 * s.ej / (2 * s.ej + 1j * s.em * fl.w) / rho)
        T1 = be[:, None] * mulmat(c, s.ej, s.em, s.yj, s.ym)
        T2 = mulmat(c, s.yj, s.ym, s.ej - 1, s.em)
        G[:nY, :nY] = al[:, None] * (T2 @ T1)
        Tc = be[:, None] * mulmat(Y, s.ej, s.em, s.cj, s.cm)
        G[:nY, nY:nY + nC] = al[:, None] * (mulmat(f(q["Z"]), s.yj, s.ym, s.cj, s.cm) + T2 @ Tc)
        ok = s.cj >= 1; rr = np.where(ok, s.cj - 1, 0); pw = np.where(ok, rho / np.maximum(s.cj, 1), 0)
        G[nY:nY + nC, :nY] = 0.5 * pw[:, None] * np.where(ok[:, None], mulmat(f(q["P"]), rr, s.cm, s.yj, s.ym), 0)
        G[nY:nY + nC, nY:nY + nC] = 0.25 * pw[:, None] * np.where(ok[:, None], mulmat(f(q["Y2"]), rr, s.cm, s.cj, s.cm), 0)
        Gw = f(q["Gw"]); m = hw(Gw); ok = (s.yj < Gw.shape[0]) & (np.abs(s.ym) <= m)
        G[:nY, n - 1] = np.where(ok, Gw[np.clip(s.yj, 0, Gw.shape[0] - 1), np.clip(m + s.ym, 0, 2 * m)], 0)
        DF = G if ab else -G; DF[np.arange(n - 1), np.arange(n - 1)] += 1
        i0 = np.where((s.yj == 0) & (s.ym == 1))[0][0]; i1 = np.where((s.yj == 0) & (s.ym == -1))[0][0]
        DF[n - 1, i0] = DF[n - 1, i1] = 1
        return DF

    def assemble_cols(s, q, yj2, ym2, cj2, cm2, ab=False):
        """DG on the block rows (without the omega row) for the extra columns given by index lists; same operands as assemble"""
        f = np.abs if ab else (lambda x: x)
        Y, c, rho, nY, nC = f(s.Y), f(s.c), s.fl.rho, s.nY, s.nC
        be = f(2 * s.ej / (2 * s.ej + 1j * s.em * s.fl.w) / rho); al = f(1 / (2 * s.yj + 1 + 1j * s.ym * s.fl.w))
        T2 = mulmat(c, s.yj, s.ym, s.ej - 1, s.em)
        G = np.zeros((nY + nC, len(yj2) + len(cj2)), complex); ny2 = len(yj2)
        G[:nY, :ny2] = al[:, None] * (T2 @ (be[:, None] * mulmat(c, s.ej, s.em, yj2, ym2)))
        G[:nY, ny2:] = al[:, None] * (mulmat(f(q["Z"]), s.yj, s.ym, cj2, cm2) + T2 @ (be[:, None] * mulmat(Y, s.ej, s.em, cj2, cm2)))
        ok = s.cj >= 1; rr = np.where(ok, s.cj - 1, 0); pw = np.where(ok, rho / np.maximum(s.cj, 1), 0)
        G[nY:, :ny2] = 0.5 * pw[:, None] * np.where(ok[:, None], mulmat(f(q["P"]), rr, s.cm, yj2, ym2), 0)
        G[nY:, ny2:] = 0.25 * pw[:, None] * np.where(ok[:, None], mulmat(f(q["Y2"]), rr, s.cm, cj2, cm2), 0)
        return G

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


S = 128                                                  # the center lives on the grid 2^-S
PREC = 700


def to_int(a):
    """complex float array -> pair of object arrays of integers on the grid 2^-S"""
    f = lambda x: int(round(float(x) * 2.0 ** S))
    return np.vectorize(f, otypes=[object])(a.real), np.vectorize(f, otypes=[object])(a.imag)


def to_acb(ints, sc):
    """pair of integer arrays -> object array of exact acb, scaled by 2^-sc"""
    from flint import acb, arb
    q = arb(2) ** (-sc); re, im = ints; out = np.empty(re.shape, dtype=object)
    for idx in np.ndindex(*re.shape): out[idx] = acb(arb(re[idx]) * q, arb(im[idx]) * q)
    return out


def conv_acb(a, b):
    """2D convolution of two object arrays of acb (rows j, centered harmonics)"""
    from flint import acb_poly
    J = a.shape[0] + b.shape[0] - 1; W = a.shape[1] + b.shape[1] - 1
    fl = lambda x: _flat(x, W)
    r = (acb_poly(fl(a)) * acb_poly(fl(b))).coeffs()
    return _unflat(r, J, W)


def conv_int(a, b):
    from flint import fmpz_poly
    return conv_exact(a, b, fmpz_poly)


class Centre:
    """an exact center: integers on the grid 2^-S for Y (odd harmonics), c (even) and omega, symmetric under mu -> -mu"""

    def __init__(s, Y, c, w, rho_num=5, rho_den=128):
        s.Yi, s.ci, s.wi = Y, c, w; s.rho_num, s.rho_den = rho_num, rho_den
        s.J, s.M = Y[0].shape[0], hw(Y[0])

    @staticmethod
    def from_float(Y, c, w, rho_num=5, rho_den=128):
        J, M = Y.shape[0], hw(Y); Y = Y.copy(); c = c.copy(); Y[0, M + 1] = 1j * Y[0, M + 1].imag
        for a in (Y, c): a[:, :M] = np.conj(a[:, M + 1:][:, ::-1])
        c[:, M] = c[:, M].real; Y[:, M] = 0
        return Centre(to_int(Y), to_int(c), int(round(w * 2.0 ** S)), rho_num, rho_den)

    def floats(s):
        f = lambda p: (np.array(p[0], dtype=float) + 1j * np.array(p[1], dtype=float)) * 2.0 ** -S
        return f(s.Yi), f(s.ci), s.wi * 2.0 ** -S

    def exact(s, qc=0.25):
        """F and the products of the center, as acb balls.  Everything is finitely supported, so nothing is cut."""
        from flint import acb, arb, ctx
        ctx.prec = PREC
        rho = arb(s.rho_num) / s.rho_den; w = arb(s.wi) * arb(2) ** (-S)
        Y = to_acb(s.Yi, S); c = to_acb(s.ci, S)
        P1i = conv_int(s.ci, s.Yi); P1 = to_acb(P1i, 2 * S)
        Y2i = conv_int(s.Yi, s.Yi); Y2 = to_acb(Y2i, 2 * S)
        Y2ci = conv_int(Y2i, s.ci); Y2c = to_acb(Y2ci, 3 * S)
        J1, W1 = P1.shape; m1 = (W1 - 1) // 2
        mu1 = np.arange(-m1, m1 + 1)
        def table(J, M):
            jp = np.arange(J)[:, None] + 0 * mu1[None, :]
            return jp, np.arange(-M, M + 1)[None, :] + 0 * jp
        jp, mu = table(J1, m1)
        den = np.empty(P1.shape, dtype=object); bet = np.empty(P1.shape, dtype=object)
        for (a, b) in np.ndindex(*P1.shape):
            j_, m_ = int(jp[a, b]), int(mu[a, b]); d = acb(2 * j_, arb(m_) * w); den[a, b] = d
            bet[a, b] = acb(0) if j_ == 0 else acb(2 * j_) / d / rho
        Z = (bet * P1)[1:]
        dZ = np.empty(P1.shape, dtype=object)
        for (a, b) in np.ndindex(*P1.shape):
            dZ[a, b] = acb(0) if jp[a, b] == 0 else -acb(0, 1) * int(mu[a, b]) * bet[a, b] / den[a, b]
        Zp = (dZ * P1)[1:]
        P2 = conv_acb(c, Z); cZp = conv_acb(c, Zp)
        J2, W2 = P2.shape; m2 = (W2 - 1) // 2
        al = np.empty(P2.shape, dtype=object); dal = np.empty(P2.shape, dtype=object)
        for (a, b) in np.ndindex(*P2.shape):
            m = b - m2; al[a, b] = 1 / acb(2 * a + 1, arb(m) * w); dal[a, b] = -acb(0, 1) * m * al[a, b] ** 2
        GY = al * P2; Gw = dal * P2 + al * cZp
        FY = np.empty(P2.shape, dtype=object); FY[:] = acb(0)
        FY[:J2, :] = -GY
        r0, c0 = s.J, (W2 - 1) // 2 - s.M
        FY[:s.J, c0:c0 + 2 * s.M + 1] = FY[:s.J, c0:c0 + 2 * s.M + 1] + Y
        J3, W3 = Y2c.shape; Gc = np.empty(Y2c.shape, dtype=object); Gc[:] = acb(0)
        Cc = np.empty((J3 + 1, W3), dtype=object); Cc[:] = acb(0)
        for p in range(1, J3 + 1): Cc[p] = Y2c[p - 1] * rho / p * qc
        Fc = -Cc; m3 = (W3 - 1) // 2; cc0 = m3 - s.M
        Fc[:s.J, cc0:cc0 + 2 * s.M + 1] = Fc[:s.J, cc0:cc0 + 2 * s.M + 1] + c
        Fc[0, m3] = Fc[0, m3] - 1
        Fw = Y[0, s.M + 1] + Y[0, s.M - 1]
        return dict(FY=FY, Fc=Fc, Fw=Fw, P1=P1, Z=Z, Y2=Y2, Gw=Gw, P2=P2)


def mids(a):
    """complex float array of the midpoints of an object array of acb"""
    from flint import acb
    f = lambda z: complex(float((z := acb(z)).real.mid()), float(z.imag.mid()))
    return np.vectorize(f, otypes=[complex])(a)


def block_residual(B, e):
    """the block's coordinates of the exact residual"""
    FY, Fc = mids(e["FY"]), mids(e["Fc"])
    return B.vec(FY, Fc, complex(float(e["Fw"].real.mid()), 0)).astype(complex)


def exact_products(e):
    """the products of the center rounded once to complex floats (relative error U per component)"""
    q = {k: mids(e[k]) for k in ("P1", "Z", "P2", "Y2", "Gw")}; q["P"] = q["P1"]; return q


def float_block(cen, JB, MB, NB, kappa, e=None):
    """B, DF, d; with e (the exact products) the entries are rounded exact values, otherwise FFT products (polish only)"""
    Yf, cf, wf = cen.floats(); fl = Float(cen.rho_num / cen.rho_den, wf)
    B = Block(fl, Yf, cf, JB, MB, NB, kappa); DF = B.assemble(fl.products(Yf, cf) if e is None else exact_products(e)); d = B.weights()
    return B, DF, d


def polish(cen, JB, MB, NB, kappa, steps, show=True):
    """exact Newton steps on the block rows with the float inverse; the symmetry mu -> -mu is kept exactly"""
    B, DF, d = float_block(cen, JB, MB, NB, kappa); Aw = np.linalg.inv(d[:, None] * DF / d[None, :])
    M = cen.M; Yi, ci = [list(map(np.copy, p)) for p in (cen.Yi, cen.ci)]
    for it in range(steps):
        e = cen.exact(); r = block_residual(B, e)
        if show: print(f"  polish {it}: block |F| {np.abs(r).sum():.3e}  F_Y total {sum(abs(complex(z.real.mid(), z.imag.mid())) for z in e['FY'].ravel()):.3e}", flush=True)
        if it == steps: break
        dl = (Aw @ (d * r)) / d
        f = lambda x: int(round(float(x) * 2.0 ** S))
        for k in range(B.nY):
            if B.ym[k] > 0:
                re, im = f(dl[k].real), f(dl[k].imag)
                Yi[0][B.yj[k], M + B.ym[k]] -= re; Yi[1][B.yj[k], M + B.ym[k]] -= im
                Yi[0][B.yj[k], M - B.ym[k]] -= re; Yi[1][B.yj[k], M - B.ym[k]] += im
        for k in range(B.nC):
            kk = B.nY + k
            if B.cm[k] > 0:
                re, im = f(dl[kk].real), f(dl[kk].imag)
                ci[0][B.cj[k], M + B.cm[k]] -= re; ci[1][B.cj[k], M + B.cm[k]] -= im
                ci[0][B.cj[k], M - B.cm[k]] -= re; ci[1][B.cj[k], M - B.cm[k]] += im
            elif B.cm[k] == 0: ci[0][B.cj[k], M] -= f(dl[kk].real)
        cen = Centre((Yi[0], Yi[1]), (ci[0], ci[1]), cen.wi - f(dl[-1].real), cen.rho_num, cen.rho_den)
        Yi, ci = [list(map(np.copy, p)) for p in (cen.Yi, cen.ci)]
    return cen


# ---- bounds ----

INF = 1 + 1e-9                                            # covers the float rounding of nonnegative sums
U = 2.0 ** -53


def gam(n): return n * U / (1 - n * U)


def upper(a):
    """float upper bounds of |z| for an object array of acb"""
    def f(z):
        m = np.hypot(abs(float(z.real.mid())), abs(float(z.imag.mid()))) * (1 + 1e-15)
        return m + float(z.real.rad()) + float(z.imag.rad())
    return np.vectorize(f, otypes=[float])(a) * INF


def corr(kern, g, sh, nj, Mw):
    """out[j0, Mw + m0] = sum_{a, nu} kern[a, nu] g[j0 + a + sh, m0 + nu] over the nonzeros of kern (floats >= 0)"""
    mk, mg = hw(kern), hw(g); out = np.zeros((nj, 2 * Mw + 1))
    assert mg >= Mw + mk and g.shape[0] >= nj + kern.shape[0] - 1 + sh
    for a in range(kern.shape[0]):
        for i in np.nonzero(kern[a])[0]:
            nu = i - mk; out += kern[a, i] * g[a + sh:a + sh + nj, mg + nu - Mw:mg + nu + Mw + 1]
    return out


class Bounds:
    """column bounds of A^dagger DG over the whole space, in the weighted norm |Y| + kappa |c| + |omega|"""

    def __init__(s, cen, JB, MB, NB, kappa, Jw, Mw, mutate=None, kout=None, kfar=None):
        s.ko = float(kappa if kout is None else kout); s.kf = float(s.ko if kfar is None else kfar)
        s.cen, s.JB, s.MB, s.NB, s.kappa, s.Jw, s.Mw, s.mut = cen, JB, MB, NB, kappa, Jw, Mw, mutate
        s.rho = cen.rho_num / cen.rho_den; s.e = cen.exact(0.5 if mutate == "cexp" else 0.25)
        s.cA = np.abs(np.array(cen.ci[0], float) + 1j * np.array(cen.ci[1], float)) * 2.0 ** -S * INF
        s.YA = np.abs(np.array(cen.Yi[0], float) + 1j * np.array(cen.Yi[1], float)) * 2.0 ** -S * INF
        s.ZA, s.PA, s.Y2A = upper(s.e["Z"]), upper(s.e["P1"]), upper(s.e["Y2"])
        s.w = cen.wi * 2.0 ** -S
        s.B, s.DF, s.d = float_block(cen, JB, MB, NB, kappa, s.e)
        if mutate == "ainv":
            fl = Float(s.rho, s.w * (1 + 1e-3)); Bm = Block(fl, *cen.floats()[:2], JB, MB, NB, kappa)
            DFm = Bm.assemble(fl.products(*cen.floats()[:2])); s.Aw = np.linalg.inv(s.d[:, None] * DFm / s.d[None, :])
        else: s.Aw = np.linalg.inv(s.d[:, None] * s.DF / s.d[None, :])
        s.DFw = s.d[:, None] * s.DF / s.d[None, :]
        s.v = np.abs(s.Aw).sum(0) * INF
        s.n, s.nY, s.nC = s.B.n, s.B.nY, s.B.nC

    def ab_grids(s, R, Mg):
        j = np.arange(R)[:, None]; m = np.arange(-Mg, Mg + 1)[None, :]
        al = 1 / np.hypot(2 * j + 1, m * s.w); jj = np.maximum(j, 1)
        be = np.where(j > 0, 2 * j / np.hypot(2 * jj, m * s.w) / s.rho, 0)
        return al * INF, be * INF

    def weights(s, R, Mg, blockcols):
        """row weights d_r (times v_r for the rows of the block, unless the column is a block column, which has 0 there)"""
        B, k = s.B, s.kappa
        WY = np.ones((R, 2 * Mg + 1)); Wc = np.full((R, 2 * Mg + 1), s.ko); Wc[B.JB + 1:] = s.kf
        if blockcols: WY[:B.JB + 1, Mg - B.MB:Mg + B.MB + 1] = 0; Wc[:B.JB + 1, Mg - B.NB:Mg + B.NB + 1] = 0
        else:
            WY[B.yj, Mg + B.ym] = s.v[:s.nY]; Wc[B.cj, Mg + B.cm] = k * s.v[s.nY:s.nY + s.nC]
        return WY, Wc

    def window(s, blockcols):
        """sums over rows of W |DG e_k| for k in the window, from the four path sums; returns (Y columns, c columns)"""
        Jw, Mw, rho, k = s.Jw, s.Mw, s.rho, s.kappa
        Jc, Mc = s.cA.shape[0], hw(s.cA)
        R = Jw + 2 * Jc + 4; Mg = Mw + 4 * Mc + 4
        al, be = s.ab_grids(R, Mg); WY, Wc = s.weights(R, Mg, blockcols)
        S2 = corr(s.cA, al * WY, 0, Jw + Jc, Mw + 2 * Mc)
        R1 = np.zeros((Jw + Jc + 1, 2 * (Mw + 2 * Mc) + 1)); R1[1:] = be[1:Jw + Jc + 1, Mg - Mw - 2 * Mc:Mg + Mw + 2 * Mc + 1] * S2
        pr = np.arange(R)[:, None]; pp = np.maximum(pr, 1)
        H1 = np.where(pr > 0, 0.5 * rho / pp * Wc, 0); H2 = np.where(pr > 0, s.qc() * rho / pp * Wc, 0)
        NYY = corr(s.cA, R1, 0, Jw + 1, Mw)
        NYc = corr(s.PA, H1, 1, Jw + 1, Mw)
        N1 = corr(s.ZA, al * WY, 0, Jw + 1, Mw)
        N2 = corr(s.YA, R1, 0, Jw + 1, Mw)
        Ncc = corr(s.Y2A, H2, 1, Jw + 1, Mw)
        kc = k if blockcols else np.where(np.arange(Jw + 1) <= s.B.JB, s.ko, s.kf)[:, None]
        return NYY + NYc, (N1 + N2 + Ncc) / kc, (NYY, NYc, N1 / kc, N2 / kc, Ncc / kc)

    def qc(s): return 0.25

    def block_part(s):
        """per block column: the block rows (I - A_B DF_BB), the rounding of that product and of DF, and the tail rows"""
        n, B, k = s.n, s.B, s.kappa
        R = np.eye(n) - s.Aw @ s.DFw; colR = np.abs(R).sum(0) * INF
        fl = B.fl; q = exact_products(s.e)
        Gab = B.assemble(q, ab=True); Gab[np.arange(n - 1), np.arange(n - 1)] -= 1
        Gab[n - 1, :] = 0; Gabw = s.d[:, None] * Gab.real / s.d[None, :]
        nin = len(B.ej)
        err = gam(n + 1) * (s.v @ np.abs(s.DFw)) + (4e-15 + gam(nin + 8)) * (s.v @ Gabw)
        return colR, err * INF

    def far_and_total(s):
        """the largest column sum over all columns; returns the pieces for the report"""
        B, k, rho, w = s.B, s.kappa, s.rho, s.w; Jw, Mw = s.Jw, s.Mw
        Jc, Mc = s.cA.shape[0], hw(s.cA); out = {}
        wY, wC, partsW = s.window(False); bY, bC, partsB = s.window(True)
        if s.mut == "tabs": wY, wC, bY, bC = wY * 0.5, wC * 0.5, bY * 0.5, bC * 0.5
        colR, err = s.block_part()
        Gw = upper(s.e["Gw"]); mg = hw(Gw)
        jj = np.arange(Gw.shape[0])[:, None]; mm = np.arange(-mg, mg + 1)[None, :]
        tailw = Gw[~((jj <= B.JB) & (abs(mm) <= B.MB))].sum() * INF
        tot = np.zeros(s.n)
        tot[:s.nY] = colR[:s.nY] + err[:s.nY] + bY[B.yj, Mw + B.ym]
        tot[s.nY:s.nY + s.nC] = colR[s.nY:s.nY + s.nC] + err[s.nY:s.nY + s.nC] + bC[B.cj, Mw + B.cm]
        if s.mut == "tailw": tailw *= 0.5
        tot[-1] = colR[-1] + err[-1] + tailw
        out["block"] = tot.max(); out["block_arg"] = int(tot.argmax()); out["block_cols"] = tot
        jw = np.arange(Jw + 1)[:, None]; mw = np.arange(-Mw, Mw + 1)[None, :]
        inB_Y = (jw <= B.JB) & (abs(mw) <= B.MB); inB_c = (jw <= B.JB) & (abs(mw) <= B.NB)
        wYm = np.where((mw % 2 == 1) & ~inB_Y, wY, 0); wCm = np.where((mw % 2 == 0) & ~inB_c, wC, 0)
        out["win_Y"] = wYm.max(); out["win_c"] = wCm.max()
        out["win_Y_arg"] = np.unravel_index(wYm.argmax(), wYm.shape); out["win_c_arg"] = np.unravel_index(wCm.argmax(), wCm.shape)
        nc, nY1, nZ, nP, nY2 = s.cA.sum() * INF, s.YA.sum() * INF, s.ZA.sum() * INF, s.PA.sum() * INF, s.Y2A.sum() * INF
        qc = s.qc()
        ko = s.kf
        farj_Y = nc * nc / (rho * (2 * Jw + 1)) + 0.5 * rho * ko * nP / (Jw + 2)
        farj_c = (nZ / (2 * Jw + 3) + nY1 * nc / (rho * (2 * Jw + 1)) + qc * rho * ko * nY2 / (Jw + 2)) / ko
        if s.mut == "tail": farj_Y = 5.0
        out["farj_Y"], out["farj_c"] = farj_Y, farj_c
        NYc_prof = partsW[1][:, [2 * Mw - 1, 2 * Mw, 0, 1]].max()      # the Y -> c coupling does not decay in mu
        Ncc_prof = partsW[4][:, [2 * Mw - 1, 2 * Mw, 0, 1]].max()
        gm = Mw + 1 - 2 * Mc
        farm_Y = nc * nc / (rho * w * gm) + NYc_prof
        farm_c = (nZ / (w * (Mw + 1 - hw(s.ZA))) + nY1 * nc / (rho * w * (Mw + 1 - hw(s.YA) - Mc))) / s.ko + Ncc_prof
        out["farm_Y"], out["farm_c"] = farm_Y, farm_c
        out["wY"], out["wC"], out["tot"], out["tailw"] = wY, wC, tot, tailw
        out["Z"] = max(out["block"], out["win_Y"], out["win_c"], farj_Y, farj_c, farm_Y, farm_c)
        out["parts"] = dict(nc=nc, nY=nY1, nZ=nZ, nP=nP, nY2=nY2)
        return out

    def y0(s):
        e = s.e; FY, Fc = upper(e["FY"]), upper(e["Fc"]); R = max(FY.shape[0], Fc.shape[0]); Mg = hw(FY)
        WY, Wc = s.weights(R, Mg, False)
        tot = (WY[:FY.shape[0]] * FY).sum() + (Wc[:Fc.shape[0]] * Fc).sum() + s.v[-1] * abs(float(e["Fw"].real.mid()) + float(e["Fw"].real.rad()))
        return tot * INF

    def Aop(s): return max(s.v.max(), 1.0)

    def Kbound(s, r):
        k, rho, w = min(s.kappa, s.ko, s.kf), s.rho, s.w; kM = max(s.kappa, s.ko, s.kf); g = 1 / (1 - r / w)
        a, b = g, g / rho; a1, b1 = g * g / w, g * g / (rho * w); a2, b2 = 2 * g ** 3 / w ** 2, 2 * g ** 3 / (rho * w ** 2)
        Ym = s.YA.sum() * INF + r; cm = s.cA.sum() * INF + r / k
        KY = 4 * a * b * cm / k + 2 * a * b * Ym / k ** 2 + 2 * (a1 * b + a * b1) * cm ** 2 + 4 * (a1 * b + a * b1) * cm * Ym / k + (a2 * b + 2 * a1 * b1 + a * b2) * cm ** 2 * Ym
        Kc = kM * s.qc() * rho * (2 * cm + 4 * Ym / k)
        return (KY + Kc) * INF

    def verdict(s, Z, Y0):
        Aop = max(s.v.max(), 1.0); res = {}
        if Z >= 1: return dict(ok=False, Z=Z, Y0=Y0, Aop=Aop)
        rs = [10.0 ** (-e / 4) for e in range(8, 80)]
        good = []
        for r in rs:
            Z2 = Aop * s.Kbound(r); p = Z2 * r * r - (1 - Z) * r + Y0
            if p < 0: good.append((r, Z2))
        if not good: return dict(ok=False, Z=Z, Y0=Y0, Aop=Aop)
        return dict(ok=True, Z=Z, Y0=Y0, Aop=Aop, rmin=min(g[0] for g in good), rmax=max(g[0] for g in good), Z2=good[0][1])


# ---- the center file and the driver ----

RHO = (5, 128)
SHAPE = (71, 91)                                         # J rows, M harmonics of the stored center


def make_centre(start, blk=(60, 51, 30), iters=12, steps=3, show=True):
    """start values (columns j, mu, re, im, unscaled; omega in the row j = -1) -> exact center on the grid 2^-S"""
    data = np.loadtxt(start, delimiter=",", skiprows=1); J, M = SHAPE; rho = RHO[0] / RHO[1]
    w = float(data[data[:, 0] == -1][0, 2]); Y = np.zeros((J, 2 * M + 1), complex)
    for j, mu, re, im in data[data[:, 0] >= 0]: Y[int(j), M + int(mu)] = (re + 1j * im) * rho ** int(j)
    fl = Float(rho, w); c = np.zeros((J, 2 * M + 1), complex); c[0, M] = 1
    for it in range(400):
        Gc = pad(fl.C(fftconvolve(fftconvolve(Y, Y), c)) / 4, J, M); Gc[0, M] += 1; d = np.abs(Gc - c).sum(); c = Gc
        if d < 1e-17: break
    B = Block(fl, Y, c, *blk); Ainv = np.linalg.inv(B.assemble(fl.products(Y, c)))
    Y, c, w = refine(Y, c, w, rho, B, Ainv, iters, J, M, show)
    cen = Centre.from_float(Y, c, w, *RHO)
    return polish(cen, 60, 51, 50, 4.0, steps, show)


def save_centre(cen, path):
    import json
    f = lambda p: [[str(int(x)) for x in row] for row in p]
    json.dump(dict(S=S, rho=list(RHO), Yre=f(cen.Yi[0]), Yim=f(cen.Yi[1]), cre=f(cen.ci[0]), cim=f(cen.ci[1]), w=str(int(cen.wi))), open(path, "w"))


def load_centre(path):
    import json
    d = json.load(open(path)); assert d["S"] == S
    g = lambda k: np.array([[int(x) for x in row] for row in d[k]], dtype=object)
    return Centre((g("Yre"), g("Yim")), (g("cre"), g("cim")), int(d["w"]), *d["rho"])


def addc(*arrs):
    """sum of centered arrays of different shapes (rows from 0)"""
    J = max(a.shape[0] for a in arrs); M = max(hw(a) for a in arrs); out = np.zeros((J, 2 * M + 1), complex)
    for a in arrs: m = hw(a); out[:a.shape[0], M - m:M + m + 1] += a
    return out


def at(a, j, mu):
    m = hw(a); return a[j, m + mu] if 0 <= j < a.shape[0] and abs(mu) <= m else 0


class Probe:
    """applies the exact derivative at the center to one unit column and measures the weighted norm of (I - A DF) e_k
    with its own FFT operators, to be compared with the bounds the tables give for that column"""

    def __init__(s, b):
        s.b = b; s.Y, s.c, s.w = b.cen.floats(); s.fl = Float(b.rho, s.w); s.B = b.B
        s.P1 = fftconvolve(s.c, s.Y); s.Zb = s.fl.B(s.P1); s.Y2 = fftconvolve(s.Y, s.Y)

    def dG(s, kind, j0, mu0):
        fl, Y, c = s.fl, s.Y, s.c; e = np.zeros((j0 + 1, 2 * abs(mu0) + 1), complex); e[j0, abs(mu0) + mu0] = 1
        if kind == "Y":
            inner = fl.B(addc(fftconvolve(c, e)))
            return fl.A(fftconvolve(c, inner)), fl.C(0.25 * 2 * fftconvolve(s.P1, e))
        inner = fl.B(addc(fftconvolve(e, Y)))
        return fl.A(addc(fftconvolve(e, s.Zb), fftconvolve(c, inner))), fl.C(0.25 * fftconvolve(s.Y2, e))

    def measure(s, kind, j0, mu0):
        b, B = s.b, s.b.B; dY, dc = s.dG(kind, j0, mu0); n = B.n
        xb = np.concatenate([[at(dY, j, m) for j, m in zip(B.yj, B.ym)], [at(dc, j, m) for j, m in zip(B.cj, B.cm)], [0]])
        inblk = (j0 <= B.JB) and abs(mu0) <= (B.MB if kind == "Y" else B.NB)
        ek = np.zeros(n, complex); u = -xb
        if inblk:
            i = np.where((B.yj == j0) & (B.ym == mu0))[0][0] if kind == "Y" else B.nY + np.where((B.cj == j0) & (B.cm == mu0))[0][0]
            ek[i] = 1; u = ek - xb
            if kind == "Y" and j0 == 0 and abs(mu0) == 1: u[-1] = 1
        dk = 1.0 if kind == "Y" else (b.kappa if inblk else (b.ko if j0 <= B.JB else b.kf))
        top = b.d * ek / dk - b.Aw @ (b.d * u / dk)
        tot = np.abs(top).sum()
        for a, isY in ((dY, True), (dc, False)):
            m = hw(a); jj = np.arange(a.shape[0])[:, None]; mm = np.arange(-m, m + 1)[None, :]
            lim = B.MB if isY else B.NB; wrow = np.ones_like(jj, dtype=float) if isY else np.where(jj <= B.JB, b.ko, b.kf)
            tot += (np.abs(a) * np.where((jj <= B.JB) & (abs(mm) <= lim), 0, wrow)).sum() / dk
        return tot

    def bound(s, out, kind, j0, mu0):
        b = s.b; B = b.B; lim = B.MB if kind == "Y" else B.NB
        if j0 <= B.JB and abs(mu0) <= lim:
            i = np.where((B.yj == j0) & (B.ym == mu0))[0][0] if kind == "Y" else B.nY + np.where((B.cj == j0) & (B.cm == mu0))[0][0]
            return out["tot"][i], "block"
        if j0 > b.Jw: return (out["farj_Y"] if kind == "Y" else out["farj_c"]), "far j"
        if abs(mu0) > b.Mw: return (out["farm_Y"] if kind == "Y" else out["farm_c"]), "far mu"
        return (out["wY"] if kind == "Y" else out["wC"])[j0, b.Mw + mu0], "window"

    def omega_column(s, out, k=40):
        """the omega column of DG by a central difference of the exact residual (ball arithmetic, step 2^-k): its tail rows
        against the bound, its block rows against DF"""
        b, B, cen = s.b, s.b.B, s.b.cen; hi = 1 << (S - k)
        Fp, Fm = (Centre(cen.Yi, cen.ci, cen.wi + sg * hi, *RHO).exact()["FY"] for sg in (1, -1))
        col = mids(Fm - Fp) * 2.0 ** (k - 1); jj = np.arange(col.shape[0])[:, None]; mm = np.arange(-hw(col), hw(col) + 1)[None, :]
        tail = np.abs(col)[~((jj <= B.JB) & (abs(mm) <= B.MB))].sum(); blk = col[B.yj, hw(col) + B.ym]
        dev = np.abs(blk + b.DF[:B.nY, -1]).max() / max(np.abs(blk).max(), 1e-300)
        return tail, out["tailw"], dev

    def run(s, out, count, seed=1, show=True):
        b, B = s.b, s.b.B; rng = np.random.default_rng(seed); cases = []
        for _ in range(count):
            for kind in "Yc":
                odd = 1 if kind == "Y" else 0; f = lambda m: m - ((m - odd) % 2)
                lim = B.MB if kind == "Y" else B.NB
                cases += [(kind, int(rng.integers(0, B.JB + 1)), f(int(rng.integers(-lim, lim + 1)))),
                          (kind, int(rng.integers(0, B.JB + 1)), f(int(rng.choice([-1, 1]) * rng.integers(lim + 1, lim + 12)))),
                          (kind, int(rng.integers(B.JB + 1, B.JB + 9)), f(int(rng.integers(-60, 61)))),
                          (kind, int(rng.integers(0, b.Jw + 1)), f(int(rng.integers(-b.Mw, b.Mw + 1)))),
                          (kind, int(rng.integers(b.Jw + 1, b.Jw + 80)), f(int(rng.integers(-300, 301)))),
                          (kind, int(rng.integers(0, 40)), f(int(rng.choice([-1, 1]) * rng.integers(b.Mw + 1, b.Mw + 400))))]
        for kind, key in (("Y", "win_Y_arg"), ("c", "win_c_arg")):
            j0, i0 = out[key]; cases.append((kind, int(j0), int(i0) - b.Mw))
        i = int(out["block_arg"])
        if i < B.nY: cases.append(("Y", int(B.yj[i]), int(B.ym[i])))
        elif i < B.nY + B.nC: cases.append(("c", int(B.cj[i - B.nY]), int(B.cm[i - B.nY])))
        worst = 0.0; bad = 0; kinds = {}
        for kind, j0, mu0 in cases:
            if kind == "c" and j0 == 0 and mu0 == 0 and False: continue
            m = s.measure(kind, j0, mu0); bd, where = s.bound(out, kind, j0, mu0); r = m / bd
            kinds.setdefault(where, []).append(r); worst = max(worst, r)
            if m > bd * (1 + 1e-6) + 1e-12: bad += 1; print(f"  PROBE FAIL {kind} j0={j0} mu0={mu0} {where}: measured {m:.4g} > bound {bd:.4g}")
        tail, tb, dev = s.omega_column(out)
        if tail > tb * (1 + 1e-6) or dev > 1e-9: bad += 1; print(f"  PROBE FAIL omega column: tail {tail:.6g} vs bound {tb:.6g}, block rows differ by {dev:.2e} (relative)")
        kinds["omega column"] = [tail / tb]
        if show:
            for k, v in kinds.items(): print(f"  probe {k}: {len(v)} columns, measured/bound in [{min(v):.3f}, {max(v):.3f}]")
        return bad == 0, worst, {k: (len(v), min(v), max(v)) for k, v in kinds.items()}


def original_radius(b, r):
    """largest r' such that every zero (Y, c(Y), omega) of the original problem with |Y - Ybar| + |omega - wbar| <= r' lies in the ball of radius r:
    c - cbar = (I - L_Y)^-1 (rho C((Y^2 - Ybar^2) cbar) / 4 - F_c), ||(I - L_Y)^-1|| <= exp(rho |Y|^2 / 4)"""
    km = max(b.kappa, b.ko, b.kf); rho = b.rho; Yb = b.YA.sum() * INF; cb = b.cA.sum() * INF
    Fc = upper(b.e["Fc"]).sum(); phi = km * Fc * INF
    ok = lambda x: x * (1 + km * np.exp(rho * (Yb + x) ** 2 / 4) * rho / 4 * (2 * Yb + x) * cb) + np.exp(rho * (Yb + x) ** 2 / 4) * phi <= r
    lo, hi = 0.0, r
    for _ in range(200):
        mid = (lo + hi) / 2
        if ok(mid): lo = mid
        else: hi = mid
    return lo


def verify(centre, blk, kap, Jw, Mw, mutate=None, probe=0, out=None):
    import json, time, flint
    from flint import arb, ctx
    t0 = time.time(); cen = load_centre(centre)
    if mutate == "wshift": cen = Centre(cen.Yi, cen.ci, cen.wi + int(round(1e-6 * 2.0 ** S)), *RHO)
    b = Bounds(cen, *blk, kap[0], Jw, Mw, mutate=mutate, kout=kap[1], kfar=kap[2])
    o = b.far_and_total(); Y0 = b.y0(); v = b.verdict(o["Z"], Y0)
    print(f"python-flint {flint.__version__}, FLINT {flint.__FLINT_VERSION__}, block j<={blk[0]} |mu|<={blk[1]} |nu|<={blk[2]} (n = {b.n}), kappa {kap}, Jw {Jw}, Mw {Mw}, mutate {mutate}")
    for k in ("block", "win_Y", "win_c", "farj_Y", "farj_c", "farm_Y", "farm_c", "Z"): print(f"  {k:7s} {o[k]:.6f}")
    print(f"  Y0 {Y0:.4e}  |A|op {v['Aop']:.4e}")
    res = dict(ok=bool(v["ok"]), mutate=mutate, python_flint=flint.__version__, FLINT=flint.__FLINT_VERSION__, blk=blk, kappa=kap, Jw=Jw, Mw=Mw,
               Z={k: float(o[k]) for k in ("block", "win_Y", "win_c", "farj_Y", "farj_c", "farm_Y", "farm_c", "Z")}, Y0=float(Y0), Aop=float(v["Aop"]), n=b.n)
    if v["ok"]:
        w = b.w; Z = o["Z"]; rs = [10.0 ** (-e / 40) for e in range(320, 640)]; good = []
        for r in rs:
            if b.Aop() * b.Kbound(r) * r * r - (1 - Z) * r + Y0 < 0: good.append(r)
        rmin, rmax = min(good), max(good); rp = original_radius(b, rmax)
        ctx.prec = 200; wl = arb(cen.wi) * arb(2) ** (-S); D = 2 * arb.pi() / (wl + arb(0, rmin))
        res.update(rmin=rmin, rmax=rmax, r_original=rp, omega=cen.wi * 2.0 ** -S, Delta=D.str(20, radius=True), Delta_mid=float(D.mid()), Delta_rad=float(D.rad()))
        print(f"  radii polynomial holds on [{rmin:.4e}, {rmax:.4e}] (the zero is within {rmin:.3e} of the center, unique within {rmax:.3e})")
        print(f"  original problem: unique within |Y - Ybar|_1 + |omega - wbar| <= {rp:.4e}")
        print(f"  omega in {cen.wi * 2.0 ** -S:.16f} +- {rmin:.2e}, Delta = 2 pi / omega in {D.str(18, radius=True)}")
    else: print("  the radii polynomial FAILS: Z >= 1 or no radius")
    good_probe = True
    if probe:
        good_probe, worst, kinds = Probe(b).run(o, probe); res.update(probe_ok=bool(good_probe), probe_worst=float(worst), probe=kinds)
        print(f"  probe {'passes' if good_probe else 'FAILS'} (largest measured/bound {worst:.4f})")
    res["seconds"] = time.time() - t0; res["ok_all"] = bool(v["ok"] and good_probe)
    if out: json.dump(res, open(out, "w"), indent=1, default=float)
    return res["ok_all"]


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("centre"); c.add_argument("--start", required=True); c.add_argument("--out", required=True)
    v = sub.add_parser("verify"); v.add_argument("--centre", required=True); v.add_argument("--blk", default="60,51,50")
    v.add_argument("--kappa", default="4,4,16", help="block, far harmonics, far powers (powers of 2)")
    v.add_argument("--Jw", type=int, default=120); v.add_argument("--Mw", type=int, default=600)
    v.add_argument("--mutate", default=None, choices=["ainv", "cexp", "tail", "wshift", "tabs", "tailw"]); v.add_argument("--probe", type=int, default=0)
    v.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.cmd == "centre": save_centre(make_centre(a.start), a.out); return 0
    return 0 if verify(a.centre, tuple(int(x) for x in a.blk.split(",")), tuple(float(x) for x in a.kappa.split(",")), a.Jw, a.Mw, a.mutate, a.probe, a.out) else 1


if __name__ == "__main__":
    raise SystemExit(main())
