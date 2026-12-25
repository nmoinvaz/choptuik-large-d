#!/usr/bin/env python3
"""low_symbol.py: the high-power part of 1 - A DF for the first solution at a finite D, in float64, for three ways of
building the space (#89, notes/A_FINITE_D_LOW.md). Nothing here is a bound. *numerical evidence*.

The map is Phi(Y) = A(c Z), Z = B(c Y), c = exp(I E), (1 + e1 (2T + 2)) E = P + e1 u E (P - E), P = (Y^2 + e u Z^2)/2
(proof/A_all_box_second.md section 1), in the variable u (T = u d/du, the powers p) or in v = u/(u + a) (T = v (1 - v) d/dv).
A column of d Phi at a power q beyond the block is the same recursion with a unit h at power q, harmonic nu. Its weighted
norm sum |K(p, mu)| r^(p - q) is the number that has to stay below 1: a single column gives it for every radius r at once.
Three numbers per column:
    exact   the column's coefficients as they are (cancellations kept)
    abs     the same recursion with every coefficient and every operator replaced by its absolute value (what a bound
            built from norms of products can reach at best)
    op      nk_point.py's closed form (|c|^2/rho + d0 (|c||W| + rho|G|)/2) (1/(2J+3) + e), in u only
and K^m h for m = 1..M: the growth rate of the far operator, ||K^m h||^(1/m) (3b).

    low_symbol.py fields STATE.npz                       the fields and a check against Z = B(cY)
    low_symbol.py table STATE.npz...  --out=FILE.csv     the table of the three ways
    low_symbol.py check [--mutate=e|abs|denominator]     controls; exit 1 when one fails"""
import sys

import numpy as np
from scipy.signal import fftconvolve

W0 = 2 * np.pi / 1.64389375


class Basis:
    """arrays F[k, mu + L] (power k of u in units of r, harmonic mu); ab=True gives the majorant operators (absolute values)"""
    def __init__(s, e, w, N, L, ab=False, mutate=None, r=1.0):
        s.r, s.e, s.w, s.N, s.L, s.ab = r, e, w, N, L, ab; s.mu = np.arange(-L, L + 1); s.k = np.arange(N)[:, None]
        if mutate == "e" and not ab: e = e * 1.01
        s.e, s.e1 = e, e / (1 - e)

    def z(s): return np.zeros((s.N, 2 * s.L + 1), complex)
    def mul(s, F, G): return fftconvolve(F, G)[:s.N, s.L:3 * s.L + 1]

    def up(s, F):
        """u F"""
        g = s.z(); g[1:] = s.r * F[:-1]; return g

    def den(s, base, lam):
        d = base + lam * 1j * s.mu[None, :] * s.w
        return np.abs(d) if s.ab else d

    def Dop(s, F):
        """(1 + e1 (2T + 2))^-1"""
        return F / (1 + s.e1 * (2 * s.k + 2.0))

    def A(s, F):
        """(1 + e (2T + 1)) (2T + 1 + i mu w)^-1"""
        return (1 + s.e * (2 * s.k + 1.0)) * F / s.den(2 * s.k + 1.0, 1)

    def B(s, F):
        """[u (2T + 2 + i mu w)]^-1 2T"""
        r = s.z(); r[:-1] = (2 * s.k * F)[1:] / s.r
        return r / s.den(2 * s.k + 2.0, 1)

    def I(s, F):
        """(1/2) int_0^u F du"""
        g = s.z(); g[1:] = s.r * F[:-1] / (2 * (s.k[:-1] + 1.0)); return g

    def exp(s, g):
        one = s.z(); one[0, s.L] = 1; c, t = one.copy(), one.copy()
        for n in range(1, s.N):
            t = s.mul(t, g) / n; c = c + t
            if np.abs(t).max() < 1e-19: break
        return c


class Far:
    """the columns of d Phi beyond the block, for fields (Y, Z, E, c, P) in a Basis"""
    def __init__(s, b, Y, Z, E, c, P):
        s.b = b; ab = b.ab; f = (lambda F: np.abs(F)) if ab else (lambda F: F)
        s.Y, s.Z, s.E, s.c, s.P = map(f, (Y, Z, E, c, P)); s.PE = (np.abs(P) + 2 * np.abs(E)) if ab else P - 2 * E; s.one = b.z(); s.one[0, b.L] = 1

    def K(s, h, its=None):
        """d Phi h; the causal system solved by iteration"""
        b = s.b; dE = b.z(); dZ = b.z(); cc = s.c; ch = b.mul(cc, h); out = None
        for _ in range(its or b.N + 5):
            dP = b.mul(s.Y, h) + b.e * b.up(b.mul(s.Z, dZ))
            dEn = b.Dop(dP + b.e1 * b.up(b.mul(s.E, dP)) + b.e1 * b.up(b.mul(s.PE, dE)))
            dc = b.mul(cc, b.I(dEn)); dZn = b.B(b.mul(dc, s.Y) + ch)
            new = b.A(b.mul(dc, s.Z) + b.mul(cc, dZn))
            if out is not None and np.abs(new - out).sum() < 1e-15 * max(np.abs(new).sum(), 1e-300): out = new; break
            dE, dZ, out = dEn, dZn, new
        return out

    def unit(s, q, nu):
        h = s.b.z(); h[q, s.b.L + nu] = 1; return h


def wnorm(F, r, q=0, lo=0):
    """sum |F(p, mu)| r^(p - q) over the powers p >= lo"""
    p = np.arange(F.shape[0]) - q; m = np.abs(F).sum(1) * r ** p.astype(float); return float(m[lo:].sum())


def phi(b, Y, its=200):
    """Phi(Y) = A(c Z) and the fields, Z = B(c Y) and E solved together by iteration"""
    P = b.mul(Y, Y) / 2; E = b.Dop(P); Z = b.z()
    for _ in range(its):
        c = b.exp(b.I(E)); Zn = b.B(b.mul(c, Y)); P = (b.mul(Y, Y) + b.e * b.up(b.mul(Zn, Zn))) / 2; En = b.Dop(P + b.e1 * b.up(b.mul(E, P - E)))
        d = max(np.abs(Zn - Z).max(), np.abs(En - E).max()); Z, E = Zn, En
        if d < 1e-17: break
    c = b.exp(b.I(E)); return b.A(b.mul(c, Z)), (E, c, Z, P)


def load_u(f, r, L=None):
    """a conv.py state: Y, Z with the coefficient of u^j times r^j (u = r x), omega, e, the Conv"""
    import conv
    s, x = conv.load(f); D, w = s.unpack(x); _, S = s.series_S(x); J = s.J; L = L or s.L; sc = (r / s.rho) ** np.arange(J + 1.0)
    Y = np.zeros((J + 1, 2 * L + 1), complex); Z = np.zeros_like(Y)
    Y[:, L - s.L:L + s.L + 1] = (D[:J + 1] * sc[:, None])[:, :2 * s.L + 1]; Z[:, L - s.L:L + s.L + 1] = (S[:J + 1] * sc[:, None])[:, :2 * s.L + 1]
    return Y, Z, w, s.e, s


def load_v(f, L=40):
    import conv_v
    z = np.load(f); s = conv_v.ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); Y, Z, w = s.unpack(z["x"]); J = s.J
    A = np.zeros((J + 1, 2 * L + 1), complex); B = np.zeros_like(A); A[:, L - s.L:L + s.L + 1] = Y[:J + 1, :2 * s.L + 1]; B[:, L - s.L:L + s.L + 1] = Z[:J + 1, :2 * s.L + 1]
    return A, B, w, s.e, s


def op_u(b, Y, Z, E, c, P, r, J):
    """nk_point.py's Op (Norms) and the high-power bound (1/(2J+3) + e) Op at radius r, from the fields in u"""
    n = lambda F: wnorm(F, 1.0); e, e1 = b.e, b.e1; one = b.z(); one[0, b.L] = 1
    Y1 = Y + e1 * b.up(b.mul(E, Y)); Z1 = e * b.up(Z + e1 * b.up(b.mul(E, Z))); R1 = e1 * b.up(P - 2 * E)
    nc, nW, nG, nY1, nZ1, nR1 = n(c), n(b.mul(c, Y)), n(b.mul(c, Z)), n(Y1), n(Z1), n(R1); q = nZ1 * nW / 2 + nR1
    d0 = (nY1 + nZ1 * nc / r) / (1 - q) if q < 1 else np.inf; op = nc ** 2 / r + d0 * (nc * nW + r * nG) / 2
    return op, (1 / (2 * J + 3) + e) * op


def column(F, b, q, nu, M=1, near=None):
    """K^m h for m = 1..M from a unit h at power q, harmonic nu, each projected on the powers >= q - 1 + (nothing): the far space is p >= q0"""
    h = F.unit(q, nu); out = []
    for m in range(M):
        h = F.K(h); out.append(h)
    return out


class VBasis:
    """the fields in v = u/(u + a) (conv_v.py's equations); arrays F[k, mu + L] hold the coefficient of v^k times r^k"""
    def __init__(s, a, e, w, N, L, r=1.0, mutate=None):
        s.a, s.w, s.N, s.L, s.r = a, w, N, L, r; s.mu = np.arange(-L, L + 1); s.k = np.arange(N)[:, None]
        if mutate == "e": e = e * 1.01
        s.e, s.e1 = e, e / (1 - e)

    def z(s): return np.zeros((s.N, 2 * s.L + 1), complex)
    def mul(s, F, G): return fftconvolve(F, G)[:s.N, s.L:3 * s.L + 1]

    def up(s, F):
        """u F = a (v + v^2 + ...) F"""
        g = s.z(); acc = np.zeros(2 * s.L + 1, complex)
        for k in range(1, s.N): acc = s.r * (acc + F[k - 1]); g[k] = s.a * acc
        return g

    def dl(s, F):
        """delta F = v (1 - v) F_v"""
        g = s.k * F; g[1:] -= s.r * s.k[:-1] * F[:-1]; return g

    def sweep(s, R, d, c1):
        """G_k d_k = R_k + c1 (k - 1) r G_(k-1)"""
        G = s.z()
        for k in range(s.N): G[k] = (R[k] + (c1 * s.r * (k - 1) * G[k - 1] if k else 0)) / d[k]
        return G

    def step(s, Y, E, c, Z):
        """one pass of E, c, Z from the previous pass (each pass fixes one more power)"""
        Qh = (s.mul(Y, Y) + s.e * s.up(s.mul(Z, Z))) / 2
        En = s.sweep(Qh + s.e1 * s.up(s.mul(E, Qh - E)), 1 + 2 * s.e1 * (1 + s.k), 2 * s.e1)
        g = s.mul(c, En); S = s.z(); h = s.z(); a1 = np.zeros(2 * s.L + 1, complex); a2 = a1.copy()
        for k in range(s.N): a1 = s.r * a1 + g[k]; a2 = s.r * a2 + a1; S[k] = a2
        cn = s.z(); cn[0, s.L] = 1; cn[1:] = s.r * s.a * S[:-1] / (2 * s.k[1:])
        dY = s.z(); dY[:-1] = s.k[1:] * Y[1:] / s.r; d1 = dY.copy(); d1[1:] -= 2 * s.r * dY[:-1]; d1[2:] += s.r ** 2 * dY[:-2]
        Zn = s.sweep(s.mul(cn, 2 * d1 / s.a + s.mul(En, Y)), 2 + 2 * s.k + 1j * s.mu[None, :] * s.w, 2.0)
        return En, cn, Zn

    def fields(s, Y, its=None):
        E, c, Z = s.z(), s.z(), s.z()
        for _ in range(its or s.N + 20):
            En, cn, Zn = s.step(Y, E, c, Z); d = max(np.abs(En - E).max(), np.abs(cn - c).max(), np.abs(Zn - Z).max()); E, c, Z = En, cn, Zn
            if d < 1e-17: break
        return E, c, Z

    def phi(s, Y):
        """Phi(Y): (1 + 2 delta + i mu w) Phi = c (Z + e [(1 + 2 delta) Z + u E Z]), and the fields"""
        E, c, Z = s.fields(Y); R = s.mul(c, Z + s.e * (Z + 2 * s.dl(Z) + s.up(s.mul(E, Z))))
        return s.sweep(R, 1 + 2 * s.k + 1j * s.mu[None, :] * s.w, 2.0), (E, c, Z)
