#!/usr/bin/env python3
"""Referee's direct solves of the echoing solutions 1 to 8 at D = infinity, each started from two numbers only: A, the size of the first harmonic of
Y(0,theta), and omega, rounded to five digits (START below). It reads no stored field.

  python3 paper_review_phys_limits.py [--sol=1,2,3] [--runs=41:110,61:110,61:150] [--csv=FILE] [--mutate=weight|start]
Equations at e = 0 (paper/math, App. A): Y = A(c Z), Z = B(c Y), c = exp(1/4 int Y^2 du). First Newton in double precision with 1, 3, 5, ... harmonics,
each step started from the one before (class Sys of paper_review_math_num.py). Then Newton with that fixed matrix at 200 bits in python-flint: products and
exp as power series in u at N theta of half a period (paper_review_phys_limit.py). A run is M:J, the highest harmonic and the highest power of u.
Prints the period of every run and its change with M and with J. The change is an estimate of the error, not a bound. Exit 1 if a run does not converge,
if omega moved by more than 1% from its start, or if M or J changes the period by more than 1e-9.
Controls, exit 1: weight (1/4 taken as 1/4 (1 + 1e-6): the period misses ladder_law_solutions.csv, KNOWN below), start (omega off by 8%)."""
import csv
import math
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat, arb_series, ctx

HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "paper_review_math_num.py")).read(); env = {"__name__": "part"}
keep = sys.argv; sys.argv = ["x"]; exec(src[: src.index("\nrho = 41 / 1024")], env); sys.argv = keep; Sys = env["Sys"]
opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); ctx.prec = 200; W1 = 3.82213590495805
START = {1: (2.7192, 1.0), 2: (3.6685, 1.0988), 3: (4.3652, 1.1867), 4: (4.9397, 1.2659), 5: (5.4394, 1.3384), 6: (5.887, 1.4056), 7: (6.296, 1.4686), 8: (6.6745, 1.52824)}
RADIUS = {1: .0744, 2: .0473, 3: .0355, 4: .0287, 5: .0242, 6: .0210, 7: .0186, 8: .0167}
KNOWN = {1: "1.6438937451253575137228694", 2: "1.496022781007737448646148", 3: "1.3852986176814631453387461", 4: "1.2986142107235038465428767", 5: "1.2282123363690319647066331", 6: "1.1694176447850851446464105", 7: "1.1192519034455138389471891", 8: "1.0757192556054054797637937"}
SHAPES = [(16, 1, 6), (20, 3, 10), (24, 5, 14), (26, 7, 18), (30, 11, 24), (36, 15, 30), (44, 19, 36), (52, 23, 42)]


def series(A, w, S):
    """the power series in u from Y(0,theta) = 2 A sin(theta), one harmonic"""
    Y = np.zeros((S.J + 1, 2 * S.L + 1), complex); mu = S.mu[0]; mul = lambda a, b: np.convolve(a, b)[S.L: 3 * S.L + 1]; Y[0, S.L + 1] = -1j * A; Y[0, S.L - 1] = 1j * A
    c = np.zeros_like(Y); c[0, S.L] = 1; Z = np.zeros_like(Y)
    for j in range(S.J):
        Z[j] = (2 * j + 1 + 1j * mu * w) * Y[j] - sum((mul(c[i], Z[j - i]) for i in range(1, j + 1)), 0 * Y[0])
        c[j + 1] = sum(mul(sum(mul(Y[i], Y[k - i]) for i in range(k + 1)), c[j - k]) for k in range(j + 1)) / 4 / (j + 1)
        Y[j + 1] = ((2 * j + 2 + 1j * mu * w) / (2 * (j + 1)) * Z[j] - sum((mul(c[i], Y[j + 1 - i]) for i in range(1, j + 2)), 0 * Y[0])) * (abs(mu) == 1)
    return Y * S.rho ** S.j


def grow(Y, S, T):
    N = np.zeros((T.J + 1, 2 * T.L + 1), complex); j = min(S.J, T.J) + 1; l = min(S.L, T.L); N[:j, T.L - l: T.L + l + 1] = Y[:j, S.L - l: S.L + l + 1]; return N


def double(s):
    """Newton with 1, 3, ... 23 harmonics; the last field and the inverse of its matrix"""
    A, w = START[s]; w *= W1 * (1.08 if mut == "start" else 1); w0 = START[s][1] * W1; S = Sys(*SHAPES[0], 0.54 * RADIUS[s], 0.0); Y = series(A, w, S); out = []
    for shape in SHAPES:
        T = Sys(*shape, S.rho, 0.0); F, d = T.newton(grow(Y, S, T), w, steps=14); S, Y, w = T, F["Y"], F["w"]; out.append(f"{shape[1]}: {2 * np.pi / w:.9f}")
        if not np.isfinite(d) or d > 1e-6 or abs(w / w0 - 1) > (0.03 if shape[1] < 7 else 0.01): print(f"FAIL  solution {s}: Newton with {shape[1]} harmonics, last step {d:.1e}, omega/omega_1 {w / W1:.5f}", flush=True); return None
    b = S.basis(); n = len(b); r = np.array([v[0] for v in b]); q = np.array([v[1] for v in b]); a = 1j * S.mu / (2 * S.j + 1 + 1j * S.mu * w); dz0 = -1j * S.mu / (2 * S.j + 2 + 1j * S.mu * w) * F["Z"]
    col = (-a * S.A(w) * F["G"] + S.K(F, np.zeros((1,) + F["Y"].shape, complex), 0, dz0)[0])[r, q]; big = np.zeros((n + 1, n + 1), complex); big[:-1, :-1] = np.eye(n) - S.matrix(F); big[:-1, -1] = -col; big[-1, b.index((0, S.L + 1))] = big[-1, b.index((0, S.L - 1))] = 1
    print(f"      solution {s}, double precision, highest harmonic and period: " + ", ".join(out), flush=True); return S, F, w, b, r, q, np.linalg.inv(big)


def exact(st, M, J, N):
    S, F, w, b, r, q, inv = st; ctx.cap = J + 2; ms = list(range(1, M + 1, 2)); H = len(ms); pi = arb.pi(); rho = arb(S.rho); quarter = arb(1) / 4 * (1 + (arb("1e-6") if mut == "weight" else 0))
    cos = [[(pi * m * k / N).cos().mid() for k in range(N)] for m in ms]; sin = [[(pi * m * k / N).sin().mid() for k in range(N)] for m in ms]
    TO = arb_mat([[2 * v for v in x] for x in cos] + [[-2 * v for v in x] for x in sin]); BACK = arb_mat([[cos[i][k] / N for i in range(H)] + [-sin[i][k] / N for i in range(H)] for k in range(N)])
    values = lambda re, im: (arb_mat([re[j] + im[j] for j in range(len(re))]) * TO).table(); coeffs = lambda s, n: (lambda v: v + [arb(0)] * (n - len(v)))([x.mid() for x in s.coeffs()][:n])

    def harmonics(rows): t = (arb_mat(rows) * BACK).table(); return [[v.mid() for v in x[:H]] for x in t], [[v.mid() for v in x[H:]] for x in t]

    def div(re, im, f, j0, w):
        R, I = [], []
        for j in range(len(re)):
            a = 2 * j + j0; g = f(j); x, y = [], []
            for h, m in enumerate(ms): e = m * w; d = g / (a * a + e * e); x.append(((re[j][h] * a + im[j][h] * e) * d).mid()); y.append(((im[j][h] * a - re[j][h] * e) * d).mid())
            R.append(x); I.append(y)
        return R, I

    def image(re, im, w):
        val = values(re, im); cs, W, P = [], [], []
        for k in range(N): y = arb_series([val[j][k].mid() for j in range(J + 1)]); cs.append(arb_series(coeffs(((y * y).integral() * rho * quarter).exp(), J + 2))); W.append(coeffs(cs[-1] * y, J + 1))
        z = values(*div(*harmonics([[W[k][j] for k in range(N)] for j in range(1, J + 1)]), lambda j: 2 * (j + 1) / rho, 2, w))
        for k in range(N): P.append(coeffs(cs[k] * arb_series([z[j][k].mid() for j in range(J)]), J))
        return div(*harmonics([[P[k][j] for k in range(N)] for j in range(J)]), lambda j: arb(1), 1, w)
    re = [[arb(float(F["Y"][j, S.L + m].real)) if j <= S.J and m <= S.M else arb(0) for m in ms] for j in range(J + 1)]; im = [[arb(float(F["Y"][j, S.L + m].imag)) if j <= S.J and m <= S.M else arb(0) for m in ms] for j in range(J + 1)]; w = arb(float(w)); sizes = []
    for it in range(400):
        gr, gi = image(re, im, w); gr.append([arb(0)] * H); gi.append([arb(0)] * H); R = [[x - y for x, y in zip(p, s)] for p, s in zip(re, gr)]; I = [[x - y for x, y in zip(p, s)] for p, s in zip(im, gi)]
        size = max(max(abs(float(x)) for x in p) for p in R + I); sizes.append(size)
        if size < 1e-34 or not np.isfinite(size) or size > 1e3 or (it > 60 and size > 0.5 * sizes[-40]): break
        sc = arb(2) ** int(math.log2(size)); f = np.zeros((S.J + 1, 2 * S.L + 1), complex)
        for j in range(min(J, S.J) + 1):
            for h, m in enumerate(ms):
                if m <= S.M: v = complex(float(R[j][h] / sc), float(I[j][h] / sc)); f[j, S.L + m] = v; f[j, S.L - m] = v.conjugate()
        dx = inv @ np.append(f[r, q], float(2 * re[0][0] / sc)); at = {bb: dx[i] for i, bb in enumerate(b)}
        for j in range(J + 1):
            for h, m in enumerate(ms):
                v = at.get((j, S.L + m)); re[j][h] = (re[j][h] - (R[j][h] if v is None else arb(v.real) * sc)).mid(); im[j][h] = (im[j][h] - (I[j][h] if v is None else arb(v.imag) * sc)).mid()
        w = (w - arb(dx[-1].real) * sc).mid()
    return 2 * pi / w, size, it, -float(im[0][0]), max(abs(float(p[-1])) for p in re + im)


bad = 0; rows = [["solution", "M", "J", "N", "Delta", "residual", "steps", "A", "last_harmonic", "minus_ladder", "seconds"]]
for s in map(int, opt.get("sol", "1").split(",")):
    t0 = time.time(); st = double(s)
    if st is None: bad += 1; continue
    got = {}
    for run in opt.get("runs", "41:110,61:110,61:150").split(","):
        M, J = map(int, run.split(":")); N = max(96, 2 * M + 6); t = time.time(); D, F, it, A, last = exact(st, M, J, N); got[M, J] = D; dl = float(D - arb(KNOWN[s])); conv = F < 1e-30; bad += not conv
        print(("ok    " if conv else "FAIL  ") + f"solution {s}, M {M}, J {J}, N {N}: Delta {D.str(32, radius=False)}, |F| {F:.1e} after {it} steps, A {A:.6f}, last harmonic {last:.0e}, minus the ladder's {dl:+.2e}  ({time.time() - t:.0f} s)", flush=True)
        rows.append([s, M, J, N, D.str(36, radius=False), f"{F:.1e}", it, f"{A:.12f}", f"{last:.1e}", f"{dl:.2e}", f"{time.time() - t:.0f}"])
    k = list(got); dM, dJ = (float(got[k[1]] - got[k[0]]), float(got[k[2]] - got[k[1]])) if len(k) > 2 else (0, 0); ok = abs(dM) < 1e-9 and abs(dJ) < 1e-9 and abs(float(got[k[-1]] - arb(KNOWN[s]))) < 1e-7; bad += not ok
    print(("ok    " if ok else "FAIL  ") + f"solution {s}: change with M {dM:+.1e}, with J {dJ:+.1e}  ({time.time() - t0:.0f} s in all)", flush=True)
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows(rows)
print(f"{bad} failures"); sys.exit(1 if bad else 0)
