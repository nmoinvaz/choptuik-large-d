"""center.py: the center series of an echoing solution at D = infinity on a grid in theta, with the plane curve built from it (#1326).

Reads the centers of nk_point.py (json: Y_(j, mu) u^j e^(i mu theta) with weights rho^j, omega), as in the raw-data repository's
I361-modesdd-surface/center/.  Fields (proof/A_all.md section 1, e = 0): (2T+1+w d)Y = cZ, u(2T+2+w d)Z = 2T(cY), c = exp(1/4 int Y^2 du).
The curve (curve_flow_check.py): phi_u = Z/(2 sqrt 2), kappa = Y/(sqrt 2 (-t)), X +- T = (-t) P+-, (w d + 2T - 1) P+- = c e^(+-phi)."""
import json
from fractions import Fraction

import numpy as np


class Center:
    def __init__(s, path, N=512, J=None, dw=0.0):
        d = json.load(open(path)); s.rho = float(Fraction(d["rho"])); s.w = float(d["omega"]) * (1 + dw); s.N = N
        s.J = J or max(r[0] for r in d["Y"]); s.mu = np.fft.fftfreq(N, 1 / N)
        C = np.zeros((s.J + 1, N), complex)
        for r in d["Y"]:
            if r[0] <= s.J: C[r[0], r[1] % N] = complex(r[2] + r[4], r[3] + r[5])
        s.Y = s.val(C); jj = np.arange(s.J + 1)[:, None]; s.jj = jj
        E = s.mul(s.Y, s.Y) / 2; c = np.zeros_like(s.Y); c[0] = 1
        for j in range(1, s.J + 1): c[j] = s.rho * np.einsum("mt,mt->t", E[:j], c[j - 1::-1]) / (2 * j)
        s.c = c; s.W = s.mul(c, s.Y); Zc = np.zeros_like(C); Wc = s.co(s.W)
        Zc[:-1] = 2 * (jj[:-1] + 1) / s.rho * Wc[1:] / (2 * jj[:-1] + 2 + 1j * s.mu * s.w); s.Z = s.val(Zc)
        f = np.zeros_like(C); y0 = C[0] / np.sqrt(2); m = s.mu != 0; f[0, m] = y0[m] / (1j * s.mu[m] * s.w); f[1:] = s.rho * Zc[:-1] / (2 * np.sqrt(2) * jj[1:]); s.phi = s.val(f)
        s.ep = s.exp(s.phi); s.em = s.exp(-s.phi)
        s.Pp, s.Pm = (s.val(s.co(s.mul(c, g)) / (2 * jj - 1 + 1j * s.mu * s.w)) for g in (s.ep, s.em))

    def val(s, C): return np.fft.ifft(C, axis=1).real * s.N
    def co(s, F): return np.fft.fft(F, axis=1) / s.N

    def mul(s, a, b):
        n = 2 * (s.J + 1); return np.fft.irfft(np.fft.rfft(a, n, axis=0) * np.fft.rfft(b, n, axis=0), n, axis=0)[:s.J + 1]

    def exp(s, f):
        g = np.zeros_like(f); g[0] = np.exp(f[0])
        for j in range(1, s.J + 1): g[j] = np.einsum("mt,mt->t", np.arange(1, j + 1)[:, None] * f[1:j + 1], g[j - 1::-1]) / j
        return g

    def at(s, F, th, u):
        """the field F at the points (th, u), by its harmonics"""
        C = s.co(F); keep = np.abs(s.mu) < s.N // 3; th, u = np.broadcast_arrays(np.asarray(th, float), np.asarray(u, float)); r = (u.ravel() / s.rho)
        h = np.zeros((r.size, keep.sum()), complex)
        for j in range(s.J, -1, -1): h = h * r[:, None] + C[j, keep]
        return np.einsum("pm,pm->p", h, np.exp(1j * np.outer(th.ravel(), s.mu[keep]))).real.reshape(th.shape)
