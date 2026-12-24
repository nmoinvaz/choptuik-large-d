#!/usr/bin/env python3
"""trunc_fm.py: the M-harmonic system in the variables of proof/A_all.md, and its link to conv.py's system (#361, proof/A_all_truncation.md section 1).

With one projection P_M that keeps the harmonics |mu| <= M + 1 (odd fields then keep |mu| <= M, even ones |nu| <= M + 1), at D = infinity:
    E_M = (1/2) P(Y^2),   c_M = 1 + (1/2) int P(c_M E_M),   W_M = P(c_M Y),   Z_M = B W_M,   F_M(Y, w) = (Y - A P(c_M Z_M), Y_(0,1) + Y_(0,-1)).
Every product is projected where it is formed, and c_M solves the projected equation, not P(exp(...)). A zero of F_M is the series solution
of conv.py's system at M (conv.py's own projections are by the harmonic sets o and v of Conv). The fields are scaled by rho^j as conv.py's.

The check: take the zero conv.py finds (Newton, float64) and evaluate F_M at it with this file's code, which shares nothing with conv.py's residual.
The residual of the first component for the powers j < J must be at rounding level, and for wrongly placed cuts it must not be.

    trunc_fm.py [M=3] [J=30] [--rho=0.06] [--mutate=cutE|nocutc|end|wrongM]    exit 1 when the residual of the cut under test (the true one, or --mutate's) is above 1e-10
                                                                         or the residual of any of the four wrong cuts (the controls) is below 1e-7"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import conv

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]


def hmul(a, b, H, lim):
    """product of two harmonic vectors (index mu + H), cut to |mu| <= lim"""
    r = np.convolve(a, b)[H:3 * H + 1].copy(); r[np.abs(np.arange(-H, H + 1)) > lim] = 0; return r


def fm(Y, w, M, rho, J, cuts=None):
    """F_M's first component (scaled by rho^j) at Y[j][mu + H] (j <= J + 1), w; cuts = (E, c, W, Phi) harmonic limits, None for the true one (M + 1 for all)"""
    H = 2 * (M + 1) + 4; L = [M + 1] * 4 if cuts is None else cuts; mu = np.arange(-H, H + 1); n = J + 2; z = np.zeros(2 * H + 1, complex)
    E = [sum((hmul(Y[l], Y[k - l], H, L[0]) for l in range(k + 1)), z.copy()) / 2 for k in range(n)]
    G = [z.copy() for _ in range(n)]; G[0][H] = 1
    for m in range(1, n):
        s = sum((hmul(G[l], E[m - 1 - l], H, 10 ** 9) for l in range(m)), z.copy()); s[np.abs(mu) > L[1]] = 0; G[m] = rho * s / (2 * m)
    Wf = [sum((hmul(G[l], Y[j - l], H, L[2]) for l in range(j + 1)), z.copy()) for j in range(n)]
    Zf = [2 * (j + 1) * Wf[j + 1] / (rho * (2 * j + 2 + 1j * mu * w)) for j in range(n - 1)]
    out = []
    for j in range(n - 1):
        P = sum((hmul(G[l], Zf[j - l], H, L[3]) for l in range(j + 1)), z.copy()); out.append(Y[j] - P / (2 * j + 1 + 1j * mu * w))
    return np.array(out)


def residual(M, J, rho, mutate=None):
    """the zero of conv.py at M, and F_M's residual at it"""
    A, w0, H0 = conv.ZEROS["first"][1:]; s0 = conv.Conv(3, J, rho); x = s0.newton(s0.forward(A, w0 * conv.W0, H0))[0]
    s = conv.Conv(M, J, rho); x, r, st = s.newton(s.lift(s0, x)) if M != 3 else (x, 0, 0); s = s if M != 3 else s0
    D, w = s.unpack(x); Hh = 2 * (M + 1) + 4; Y = [np.zeros(2 * Hh + 1, complex) for _ in range(J + 2)]
    for j in range(J + 1):
        for m in range(-s.L, s.L + 1):
            if m % 2: Y[j][Hh + m] = D[j, s.L + m]
    Mf = M + 2 if mutate == "wrongM" else M; cuts = {None: None, "wrongM": [Mf + 1] * 4, "cutE": [M - 1, M + 1, M + 1, M + 1], "nocutc": [M + 1, 10 ** 9, M + 1, M + 1], "end": [10 ** 9, 10 ** 9, 10 ** 9, M + 1]}[mutate]
    f = fm(Y, w, M, rho, J, cuts); h = np.abs(f).max(1)
    return h[:J - 1].max(), h[J - 1], w / conv.W0, None


def main():
    M, J = int(args[0]) if args else 3, int(args[1]) if len(args) > 1 else 30; rho = float(kw.get("rho", 0.06)); mut = kw.get("mutate"); bad = 0
    t, last, w, _ = residual(M, J, rho, mut); print(f"M {M} J {J} rho {rho}: cut under test {mut or 'true'}: max |F_M| over powers < {J - 1}: {t:.2e}   (power {J - 1}: {last:.1e})   w/w0 {w:.10f}")
    if t > 1e-10: bad += 1; print("FAIL: the cut under test leaves a residual")
    for name in ["wrongM", "cutE", "nocutc", "end"]:
        r = residual(M, J, rho, name)[0]; ok = r > 1e-7; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} wrong cut '{name}': max |F| {r:.2e} (must be above 1e-7)")
    print("PASS" if not bad else f"{bad} FAILED"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
