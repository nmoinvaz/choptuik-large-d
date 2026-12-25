#!/usr/bin/env python3
"""Referee's test of the extrapolated limit in paper/physics (its first displayed equation): solve the equations at D = infinity directly, at 50 digits.

  python3 paper_review_phys_limit.py CENTER.json [--J=170] [--M=61] [--N=128] [--steps=90] [--mutate=weight]
At e = 0 the unknowns are Y (powers of u to J, odd harmonics to M) and omega: Y = A(c Z), Z = B(c Y), c = exp(1/4 int Y^2 du) (paper/math, App. A).
Products and the exponential are formed as power series in u at N equidistant theta of half a period, in python-flint at 170 bits. Newton with a
fixed double precision matrix (paper_review_math_num.py) on a small block and the identity outside. CENTER.json is only the start, cut to 12 digits.
Prints Delta after each few steps and its distance from the paper's value. Exit 1 when it is outside the paper's error.
Control: weight (1/4 in c taken as 1/4 (1 + 1e-20)), exit 1."""
import json
import math
import os
import sys

import numpy as np
from flint import arb, arb_mat, arb_series, ctx

HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "paper_review_math_num.py")).read(); env = {"__name__": "part"}
keep = sys.argv; sys.argv = ["x"]; exec(src[: src.index("\nrho = 41 / 1024")], env); sys.argv = keep
opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", "")
J, M, N, steps = (int(opt.get(k, d)) for k, d in (("J", 170), ("M", 61), ("N", 128), ("steps", 90)))
ctx.prec = 170; ctx.cap = J + 2; PAPER, ERR = arb("1.643893745125357513722869"), arb("5.9e-24")
rho = arb(41) / 1024; ms = list(range(1, M + 1, 2)); H = len(ms); pi = arb.pi(); quarter = arb(1) / 4 * (1 + (arb("1e-20") if mut == "weight" else 0))
cos = [[(pi * m * k / N).cos().mid() for k in range(N)] for m in ms]; sin = [[(pi * m * k / N).sin().mid() for k in range(N)] for m in ms]
TO = arb_mat([[2 * v for v in r] for r in cos] + [[-2 * v for v in r] for r in sin]); BACK = arb_mat([[cos[i][k] / N for i in range(H)] + [-sin[i][k] / N for i in range(H)] for k in range(N)])


def values(re, im): return (arb_mat([re[j] + im[j] for j in range(len(re))]) * TO).table()
def harmonics(rows):
    t = (arb_mat(rows) * BACK).table(); return [[v.mid() for v in r[:H]] for r in t], [[v.mid() for v in r[H:]] for r in t]


def coeffs(s, n): v = [x.mid() for x in s.coeffs()][:n]; return v + [arb(0)] * (n - len(v))


def div(re, im, f, j0, w):
    """f(j) (re + i im) / (2j + j0 + i m w)"""
    R, I = [], []
    for j in range(len(re)):
        a = 2 * j + j0; g = f(j); r, i = [], []
        for h, m in enumerate(ms): b = m * w; d = g / (a * a + b * b); r.append(((re[j][h] * a + im[j][h] * b) * d).mid()); i.append(((im[j][h] * a - re[j][h] * b) * d).mid())
        R.append(r); I.append(i)
    return R, I


def image(re, im, w):
    """A(c Z)"""
    val = values(re, im); cs, W = [], []
    for k in range(N):
        y = arb_series([val[j][k].mid() for j in range(J + 1)]); c = ((y * y).integral() * rho * quarter).exp(); cs.append(arb_series(coeffs(c, J + 2))); W.append(coeffs(cs[-1] * y, J + 1))
    wr, wi = harmonics([[W[k][j] for k in range(N)] for j in range(1, J + 1)]); zr, zi = div(wr, wi, lambda j: 2 * (j + 1) / rho, 2, w); val = values(zr, zi); P = []
    for k in range(N): P.append(coeffs(cs[k] * arb_series([val[j][k].mid() for j in range(J)]), J))
    return div(*harmonics([[P[k][j] for k in range(N)] for j in range(J)]), lambda j: arb(1), 1, w)


r0 = float(41 / 1024); S = env["Sys"](44, 19, 40, r0, 0.0); Y, w0 = env["load"](keep[1], S); F, d = S.newton(Y, w0); b = S.basis(); n = len(b)
r = np.array([v[0] for v in b]); q = np.array([v[1] for v in b]); K = np.eye(n) - S.matrix(F); a = 1j * S.mu / (2 * S.j + 1 + 1j * S.mu * F["w"]); dz0 = -1j * S.mu / (2 * S.j + 2 + 1j * S.mu * F["w"]) * F["Z"]
col = (-a * S.A(F["w"]) * F["G"] + S.K(F, np.zeros((1,) + F["Y"].shape, complex), 0, dz0)[0])[r, q]; big = np.zeros((n + 1, n + 1), complex); big[:-1, :-1] = K; big[:-1, -1] = -col; big[-1, b.index((0, S.L + 1))] = big[-1, b.index((0, S.L - 1))] = 1; inv = np.linalg.inv(big)
o = json.load(open(keep[1])); re = [[arb(0)] * H for _ in range(J + 1)]; im = [[arb(0)] * H for _ in range(J + 1)]
for v in o["Y"]:
    if v[0] <= J and v[1] in ms: re[v[0]][ms.index(v[1])] = arb(float(f"{float(v[2]):.12g}")); im[v[0]][ms.index(v[1])] = arb(float(f"{float(v[3]):.12g}"))
w = arb(float(f"{float(o['omega']):.12g}")); hist = []
for it in range(steps):
    gr, gi = image(re, im, w); gr.append([arb(0)] * H); gi.append([arb(0)] * H); R = [[x - y for x, y in zip(p, s)] for p, s in zip(re, gr)]; I = [[x - y for x, y in zip(p, s)] for p, s in zip(im, gi)]
    size = max(max(abs(float(x)) for x in p) for p in R + I); sc = arb(2) ** (int(math.log2(size)) if size else 0); f = np.zeros((J + 1, 2 * S.L + 1), complex)
    for j in range(min(J, S.J) + 1):
        for h, m in enumerate(ms):
            if m <= S.M: v = complex(float(R[j][h] / sc), float(I[j][h] / sc)); f[j, S.L + m] = v; f[j, S.L - m] = v.conjugate()
    dx = inv @ np.append(f[r, q], float(2 * re[0][0] / sc)); at = {bb: dx[i] for i, bb in enumerate(b)}
    for j in range(J + 1):
        for h, m in enumerate(ms):
            v = at.get((j, S.L + m)); re[j][h] = (re[j][h] - (R[j][h] if v is None else arb(v.real) * sc)).mid(); im[j][h] = (im[j][h] - (I[j][h] if v is None else arb(v.imag) * sc)).mid()
    w = (w - arb(dx[-1].real) * sc).mid(); D = 2 * pi / w; hist.append(D)
    if it % 10 == 9 or it == steps - 1 or size < 1e-45: print(f"step {it + 1}: |F| {size:.1e}, Delta {D.str(38, radius=False)}, minus the paper's {float(D - PAPER):+.2e}", flush=True)
    if size < 1e-45: break
tail = max(abs(float(x)) for x in re[J - 2] + im[J - 2]), max(abs(float(p[-1])) for p in re); print(f"J {J}, M {M}, N {N}: last powers {tail[0]:.1e}, last harmonic {tail[1]:.1e}")
ok = abs(float(D - PAPER)) <= float(ERR); print("ok    the direct value lies within the paper's error" if ok else "FAIL  outside the paper's error"); sys.exit(0 if ok else 1)
