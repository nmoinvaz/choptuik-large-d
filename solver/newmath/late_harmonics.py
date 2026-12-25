#!/usr/bin/env python3
"""late_harmonics.py STATE.npz [...]: the size of the late harmonics of the scalar at the center, at finite D (#1326).

From a state of hp (z starts with p1 and c0 on theta_j = pi j/M): d phi/d theta = sqrt(2n) c0 p1/omega, with phi normalized by Ric = d phi d phi.
Two clocks. Solver time tau: c = 1 at the light cone, the lapse at the center is c0(theta). Proper time at the center: T = -e^-tau G with
G - omega G' = c0, and the echo's phase in it theta_c = theta - omega ln G.
For the harmonics a_nu in theta (solver time) and in theta_c (proper time) it prints |a_nu| q^(-nu/2) with q = |a_(nu+2)/a_nu|, whose limits the big bang
at complex times forecasts: sqrt((D-1)/(D-2)) and 2 sqrt((D-2)/(D-1)).      --every=N, --max=N, --mutate=c0 (the lapse at the center left out)"""
import json
import sys

import mpmath as mp
import numpy as np

kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))


def center(path):
    z = np.load(path, allow_pickle=True); m = json.loads(str(z["meta"])); M = int(m["M"]); D = mp.mpf(str(m.get("D_str", m["D"])))
    parts = [k for k in ("zh", "zl", "z2", "z3") if k in z.files]
    v = [mp.fsum(mp.mpf(float(z[k][i])) for k in parts) for i in list(range(2 * M)) + [-1]]
    return D, M, v[:M], v[M:2 * M], v[-1]


def coefs(f, odd):
    """harmonics of a field given on half a period: {mu: coefficient}, mu odd or even, |mu| < M"""
    M = len(f); e = [mp.expjpi(-mp.mpf(k) / M) for k in range(2 * M)]
    return {mu: mp.fsum(f[j] * e[(mu * j) % (2 * M)] for j in range(M)) / M for mu in range(-M + 1, M) if (mu % 2 == 1) == odd}


def late(M, D, p1, c0, Delta, top, mutate=None, N=None):
    n = D - 2; w = 2 * mp.pi / Delta; N = N or 3 * M; P, C = coefs(p1, True), coefs(c0, False); e = [mp.expjpi(mp.mpf(k) / N) for k in range(2 * N)]; th = [mp.pi * j / N for j in range(N)]
    ev = lambda c: [mp.re(mp.fsum(v * e[(mu * j) % (2 * N)] for mu, v in c.items())) for j in range(N)]
    p, c, G = ev(P), ev(C), ev({mu: v / (1 - 1j * mu * w) for mu, v in C.items()}); f = [mp.sqrt(2 * n) * a * (1 if mutate == "c0" else b) / w for a, b in zip(p, c)]
    ec = [mp.expj(-(t - w * mp.log(g))) for t, g in zip(th, G)]; pw = ec[:]; sq = [a * a for a in ec]; r = {}
    for nu in range(1, top + 1, 2):
        r[nu] = (mp.fsum(a * mp.conj(e[(nu * j) % (2 * N)]) for j, a in enumerate(f)) / N, mp.fsum(a * b for a, b in zip(f, pw)) / N); pw = [a * b for a, b in zip(pw, sq)]
    return n, w, r


if __name__ == "__main__":
    mp.mp.dps = 34
    for path in [a for a in sys.argv[1:] if not a.startswith("--")]:
        D, M, p1, c0, Delta = center(path); top = int(kw.get("max", M - 1)); n, w, r = late(M, D, p1, c0, Delta, top, kw.get("mutate"))
        print(f"{path.split('/')[-1]}  D {mp.nstr(D, 10)}  M {M}  Delta {mp.nstr(Delta, 12)}  forecast: solver time {mp.nstr(mp.sqrt((n + 1) / n), 7)}, proper time {mp.nstr(2 * mp.sqrt(n / (n + 1)), 7)}")
        for nu in range(1, top - 1, 2 * int(kw.get("every", 1))):
            row = [f"{nu:4d}"]
            for k in (0, 1):
                a, b = r[nu][k], r[nu + 2][k]; q = abs(b / a); row.append(f"|a| {mp.nstr(abs(a), 4):>12}  ratio {mp.nstr(q, 7):>10}  size {mp.nstr(abs(a) / mp.sqrt(q)**nu, 7):>9}")
            print("   |  ".join(row))
