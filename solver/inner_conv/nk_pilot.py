#!/usr/bin/env python3
"""nk_pilot.py: how large the terms of a Newton-Kantorovich proof are for the center series with all harmonics (#361). Float64, no enclosure.

With 2Tc = c u E (T = u d/du) the equations of conv_vmp.py become, exactly and for every n = D - 2, e = 1/n, e1 = e/(1 - e),
    (2T + 1 + w d_theta) Y = (1 + e(2T + 1)) (c Z),      u (2T + 2 + w d_theta) Z = 2T(c Y),      c = exp((1/2) int_0^u E),
    (1 + e1(2T + 2)) E = P + e1 u E (P - E),   P = (Y^2 + e u Z^2)/2,
since c (2T Y + u E Y) = 2T(cY) and c ((2T + 1) Z + u E Z) = (2T + 1)(cZ). So Y is a fixed point of
    Y = A (c B(c Y)),   A = (1 + e(2j + 1))/(2j + 1 + i mu w),   B: u^(j+1) -> 2(j + 1)/(2j + 2 + i mu w) u^j,
in the algebra with the norm sum |f_(j,mu)| rho^j: B is bounded by 1/rho, A is compact at e = 0 and moves by at most e. This is D = infinity: E = Y^2/2.

    nk_pilot.py START.npz J M RHO [RHO...]      START from conv.py"""
import sys
import time

import numpy as np

W = None


def conv2(f, g, J, L):
    """the product of two coefficient arrays (power, harmonic + centre), cut to powers <= J and |mu| <= L"""
    a, b = f.shape[0] + g.shape[0] - 1, f.shape[1] + g.shape[1] - 1; h = np.fft.ifft2(np.fft.fft2(f, (a, b)) * np.fft.fft2(g, (a, b))); c = (b - 1) // 2; out = np.zeros((J + 1, 2 * L + 1), complex)
    j, l = min(J + 1, a), min(L, c); out[:j, L - l:L + l + 1] = h[:j, c - l:c + l + 1]; return out


class Inner:
    """fields scaled by rho^j, so every norm is a plain sum of moduli"""
    def __init__(s, J, M, rho, Jc=None, Lc=None):
        s.J, s.M, s.rho = J, M, rho; s.N, s.L = Jc or J + 30, Lc or M + 40        # the fields c, W, Z are kept to these; the unknown to J, M

    def c(s, Y):
        """exp((1/4) int Y^2) from 4 j c_j = sum (Y^2)_(i-1) c_(j-i) rho"""
        q = conv2(Y, Y, s.N, s.L) * s.rho; c = np.zeros((s.N + 1, 2 * s.L + 1), complex); c[0, s.L] = 1; F = np.zeros((s.N + 1, 4 * s.L + 1), complex); Q = np.fft.fft(np.pad(q, ((0, 0), (0, 2 * s.L))), axis=1); F = np.zeros((s.N + 1, 4 * s.L + 1), complex)
        F[0] = np.fft.fft(np.pad(c[0], (0, 2 * s.L)))
        for j in range(1, s.N + 1): c[j] = np.fft.ifft((Q[:j] * F[j - 1::-1][:j]).sum(0))[s.L:3 * s.L + 1] / (4 * j); F[j] = np.fft.fft(np.pad(c[j], (0, 2 * s.L)))
        return c

    def diag(s, w, N, L):
        j, m = np.arange(N + 1)[:, None], np.arange(-L, L + 1)[None]; return 1 / (2 * j + 1 + 1j * m * w), 2 * (j + 1) / (2 * j + 2 + 1j * m * w) / s.rho

    def B(s, f, w): b = s.diag(w, s.N, s.L)[1]; g = np.zeros_like(f); g[:-1] = b[:-1] * f[1:]; return g

    def F(s, Y, w, wide=False):
        """Y - A(c B(cY)), kept to the unknown's block or to N, L"""
        N, L = (s.N, s.L) if wide else (s.J, s.M); c = s.c(Y); Wf = conv2(c, Y, s.N, s.L); Z = s.B(Wf, w); a = s.diag(w, N, L)[0]; g = -a * conv2(c, Z, N, L); l = (Y.shape[1] - 1) // 2; g[:Y.shape[0], L - l:L + l + 1] += Y; return g, (c, Wf, Z)

    def toep(s, f, N1, L1, p1, N0, L0, p0):
        """the matrix of the product with f from |mu| <= L0 (parity p0), j <= N0 to L1, p1, N1"""
        m1, m0 = np.arange(-L1, L1 + 1), np.arange(-L0, L0 + 1); m1, m0 = m1[m1 % 2 == p1], m0[m0 % 2 == p0]; lf = (f.shape[1] - 1) // 2; g = np.zeros((max(N1 + 1, f.shape[0]) + 1, 2 * (L1 + L0) + 1), complex); l = min(lf, L1 + L0); g[:f.shape[0], L1 + L0 - l:L1 + L0 + l + 1] = f[:, lf - l:lf + l + 1]
        d = np.arange(N1 + 1)[:, None] - np.arange(N0 + 1)[None]; H = g[np.where(d >= 0, d, -1)[:, None, :, None], (m1[:, None] - m0[None] + L1 + L0)[None, :, None, :]]; return H.reshape((N1 + 1) * len(m1), (N0 + 1) * len(m0))

    def K(s, Y, w, fields, N1, L1, N0, L0):
        """the matrix of dY -> A[dc Z + c B(dc Y + c dY)], dc = c (1/2) int(Y dY), from the block N0, L0 to the block N1, L1"""
        c, Wf, Z = fields; Ni, Li = N1 + 1, max(L1, L0) + 24; odd = np.arange(-Li, Li + 1); odd = odd[odd % 2 == 1]; ev = np.arange(-Li, Li + 1); ev = ev[ev % 2 == 0]
        cl = s.toep(c, N1, L1, 1, Ni - 1, Li, 1); j = np.arange(Ni)[:, None]; b = (2 * (j + 1) / (2 * j + 2 + 1j * odd[None] * w) / s.rho).ravel(); r = len(odd)      # c B: shift by one power
        T = s.toep(c, Ni, Li, 1, N0, L0, 1); I = s.toep(Y, Ni, Li, 0, N0, L0, 1); k = np.zeros_like(I); q = len(ev); i = np.arange(1, Ni + 1)[:, None] * np.ones(q)[None]; k[q:] = I[:-q] * (s.rho / 2 / i.ravel())[:, None]        # (1/2) int(Y dY)
        T = T + s.toep(Wf, Ni, Li, 1, Ni, Li, 0) @ k; out = cl @ (b[:, None] * T[r:]) + s.toep(conv2(c, Z, s.N, s.L), N1, L1, 1, Ni, Li, 0) @ k
        m = np.arange(-L1, L1 + 1); m = m[m % 2 == 1]; return (1 / (2 * np.arange(N1 + 1)[:, None] + 1 + 1j * m[None] * w)).ravel()[:, None] * out

    def dw(s, w, fields, N, L):
        """the derivative of F by w on the block N, L"""
        c, Wf, Z = fields; a = s.diag(w, N, L)[0]; m = np.arange(-L, L + 1)[None]; Zw = np.zeros_like(Z); j = np.arange(s.N + 1)[:, None]; Zw = -1j * np.arange(-s.L, s.L + 1)[None] / (2 * j + 2 + 1j * np.arange(-s.L, s.L + 1)[None] * w) * Z
        return a * a * 1j * m * conv2(c, Z, N, L) - a * conv2(c, Zw, N, L)


def block(Y, M): m = np.arange(-M, M + 1); return Y[:, m % 2 == 1].ravel()


def newton(s, Y, w, it=8):
    odd = np.arange(-s.M, s.M + 1) % 2 == 1; k0 = [i for i, m in enumerate(np.arange(-s.M, s.M + 1)[odd]) if abs(m) == 1]
    for k in range(it):
        f, q = s.F(Y, w); n = (s.J + 1) * odd.sum(); Jm = np.zeros((n + 1, n + 1), complex); Jm[:n, :n] = np.eye(n) - s.K(Y, w, q, s.J, s.M, s.J, s.M); Jm[:n, n] = block(s.dw(w, q, s.J, s.M), s.M); Jm[n, k0] = 1
        r = np.concatenate([block(f, s.M), [Y[0, s.M - 1] + Y[0, s.M + 1]]]); d = np.linalg.solve(Jm, -r); X = np.zeros_like(Y); X[:, odd] = d[:n].reshape(s.J + 1, -1); Y, w = Y + X, w + d[n].real; print(f"    it {k}: |F| {abs(r).sum():.1e}  step {abs(d).sum():.1e}  Delta {2 * np.pi / w:.14f}", flush=True)
        if abs(d).sum() < 1e-11: break
    return Y, w, Jm


if __name__ == "__main__":
    import conv
    q, x = conv.load(sys.argv[1]); D, w = q.unpack(x); J, M = int(sys.argv[2]), int(sys.argv[3]); assert q.e == 0
    for rho in (float(v) for v in sys.argv[4:]):
        t0 = time.time(); s = Inner(J, M, rho); Y = np.zeros((J + 1, 2 * M + 1), complex); a, l = min(J, q.J) + 1, min(M, q.L); Y[:a, M - l:M + l + 1] = D[:a, q.L - l:q.L + l + 1] * ((rho / q.rho) ** np.arange(a))[:, None]
        Y, w1, Jm = newton(s, Y, w); f, fl = s.F(Y, w1, True); out = f.copy(); out[:J + 1, s.L - M:s.L + M + 1] = 0; n = len(Jm) - 1; X = np.linalg.inv(Jm); col = abs(X).sum(0)
        J2, M2 = J + 24, M + 24; k = s.K(Y, w1, fl, J2, M2, J2, M2); m = np.arange(-M2, M2 + 1); m = m[m % 2 == 1]; jj, mm = np.repeat(np.arange(J2 + 1), len(m)), np.tile(m, J2 + 1); In = (jj <= J) & (abs(mm) <= M); full = np.zeros_like(k); full[np.ix_(In, np.ones(len(jj), bool))] = X[:n, :n] @ k[In]; full[~In] = k[~In]; pw = abs(X[n, :n] @ k[In])
        z = abs(full).sum(0) + pw; zin = (abs(full[~In]).sum(0))[In]; inner = (jj <= J2 - 12) & (abs(mm) <= M2 - 12); out2 = ~In & inner
        print(f"rho {rho} J {J} M {M}: |Y| {abs(Y).sum():.2f}  |c| {abs(fl[0]).sum():.2f}  |inverse| {col.max():.1e} (w row {abs(X[n]).max():.1e})  residual outside the block {abs(out).sum():.1e}")
        print(f"   |inverse (I - ...)| from the block to outside {zin.max():.3f} (at j {jj[In][zin.argmax()]}, mu {mm[In][zin.argmax()]}); columns outside the block: largest {z[out2].max():.3f} (at j {jj[out2][z[out2].argmax()]}, mu {mm[out2][z[out2].argmax()]}), beyond J {z[out2 & (abs(mm) <= 5)].max():.3f}, beyond M {z[out2 & (jj <= 3)].max():.3f}   {time.time() - t0:.0f} s", flush=True)
