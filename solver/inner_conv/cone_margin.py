#!/usr/bin/env python3
"""cone_margin.py: at D = infinity, how far inside |u| < rho the past light cone would lie at a finite n (#361, proof/A_all_spacetime.md 3).

The sufficient condition of proof/A_all_spacetime.md 3 is e c_max^2 < rho, e = 1/n, with c_max the largest c(u, theta) over 0 <= u <= rho. At
D = infinity E = Y^2/2 and c = exp(1/4 int_0^u Y^2). This script reads a state of conv.py (the center's Y, scaled by its own rho), rescales it to
each rho and writes ||Y||, ||c|| (the norm of A_all.md 2, at least c_max), the c_max found on a grid of theta (64 points) and the n above which each
makes e c_max^2 < rho. Float64; numerical evidence for the size of the threshold, since E at finite n differs from Y^2/2 by O(e).

    conv.py zero first 46 0.05 3,7,13,21 --out=STATE.npz            (the start, 5 s)
    cone_margin.py STATE.npz 37/1024,41/1024,46/1024 --csv=data/cone_margin.csv"""
import sys
from fractions import Fraction

import numpy as np

import conv

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
a = [v for v in sys.argv[1:] if not v.startswith("--")]
s, x = conv.load(a[0])
D, w = s.unpack(x)                                   # D[j, mu + L]: coefficients of Y in u^j e^(i mu theta), scaled by s.rho^j
Jn = s.J + 1
rows = ["rho,norm_Y,norm_c,c_max,n_min_norm_c,n_min_c_max"]
th = np.arange(64) * 2 * np.pi / 64
for fr in a[1].split(","):
    rho = float(Fraction(fr))
    g = (rho / s.rho) ** np.arange(Jn)
    Ys = D[:Jn] * g[:, None]                         # scaled by rho^j
    mus = np.arange(-s.L, s.L + 2)[:Ys.shape[1]]
    Yth = np.array([[(Ys[j] * np.exp(1j * mus * t)).sum() for t in th] for j in range(Jn)]).real      # Y_j(theta), scaled
    sq = np.zeros((Jn, len(th)))
    for j in range(Jn):
        for k in range(Jn - j):
            sq[j + k] += Yth[j] * Yth[k]             # (Y^2)_j scaled by rho^j
    I = sum(sq[j] * rho / (j + 1) for j in range(Jn))     # int_0^rho Y^2 du
    cmax = np.exp(I / 4).max()
    nY = np.abs(Ys).sum()
    cj = np.zeros((Jn, len(th)))                       # c_j(theta), scaled by rho^j: 2 j c_j = sum_k c_k E_(j-1-k), E = Y^2/2
    cj[0] = 1
    for j in range(1, Jn):
        cj[j] = sum(cj[k] * sq[j - 1 - k] / 2 for k in range(j)) * rho / (2 * j)
    nc = sum(np.abs(np.fft.fft(cj[j])).sum() / len(th) for j in range(Jn))     # ||c|| = sum |c_(j,mu)| rho^j
    rows.append(f"{rho:.8f},{nY:.4f},{nc:.4f},{cmax:.4f},{nc ** 2 / rho:.2f},{cmax ** 2 / rho:.2f}")
print("\n".join(rows))
if "csv" in kw:
    open(kw["csv"], "w").write("\n".join(rows) + "\n")
