#!/usr/bin/env python3
"""Referee's count of the growing modes of the first three echoing solutions at D = infinity (paper/physics, Table II), in double precision.

  python3 paper_review_phys_modes.py CENTERS.csv [--sol=1,2,3] [--J=50] [--M=25] [--L=40] [--rho=] [--mutate=half|step]
CENTERS.csv: the harmonics of Y(0,theta) of each solution (solver/inner_conv/data/ladder_law_centers.csv of origin/wip/i1326-rule), used as a start only.
The equations at e = 0 are Y = A(c Z), Z = B(c Y), c = exp(1/4 int Y^2 du) (paper/math, App. A), and a mode h e^(lam tau) solves h = K(lam) h,
  K(lam) h = A_lam [ c Z I(Y h) + c B_lam( c Y I(Y h) + c h ) ],  I = 1/2 int_0^u.
Only the diagonals A_lam and B_lam depend on lam, so the products are formed once. Newton first (|mu| <= 7, J = 24, then up), then the winding number of
det(1 - K) on -0.3 < Re < R, |Im - 0.37 omega| < omega. Every step along the path that turns the phase by more than 1 radian is halved, and no step above
1.5 is accepted. Beyond R the column sums of |K| stay below 1, so nothing lies there. Two of the zeros are the shifts, lam = 0 and 1.
Then the zeros themselves, by the secant method from the printed rates. Exit 1 if a count is not 1, 3, 5 or a printed rate is not a zero.
Controls, exit 1: half (lam left out of B); step (no halving, 24 points: the bound on the step fires)."""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "paper_review_math_num.py")).read(); env = {"__name__": "part"}
keep = sys.argv; sys.argv = ["x"]; exec(src[: src.index("\nrho = 41 / 1024")], env); sys.argv = keep; Sys = env["Sys"]
opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); J, M, L = (int(opt.get(k, d)) for k, d in (("J", 50), ("M", 25), ("L", 40)))
RATES = {"1": [2], "2": [2, 2.2069764849 + 1.1873818813j, 2.2069764849 - 1.1873818813j], "3": [2, 2.167 + 1.150j, 2.167 - 1.150j, 2.758 + 2.280j, 2.758 - 2.280j]}
DEL = {"1": 1.6438937451253575, "2": 1.4960227810077374, "3": 1.3852986}; RHO = {"1": 41 / 1024, "2": 1 / 36, "3": 1 / 48}


def start(rows, S):
    """the power series in u from Y(0,theta) and omega, harmonics to 7"""
    w = float(rows[0]["omega"]); Y = np.zeros((S.J + 1, 2 * S.L + 1), complex); mu = S.mu[0]; mul = lambda a, b: np.convolve(a, b)[S.L: 3 * S.L + 1] * (abs(mu) <= 9)
    for r in rows:
        m = int(r["harmonic"])
        if m <= 7: v = complex(float(r["re_Y"]), float(r["im_Y"])); Y[0, S.L + m] = v; Y[0, S.L - m] = v.conjugate()
    c = np.zeros_like(Y); c[0, S.L] = 1; Z = np.zeros_like(Y)
    for j in range(S.J):
        Z[j] = (2 * j + 1 + 1j * mu * w) * Y[j] - sum((mul(c[i], Z[j - i]) for i in range(1, j + 1)), 0 * Y[0])
        y2 = [sum(mul(Y[i], Y[k - i]) for i in range(k + 1)) for k in range(j + 1)]; c[j + 1] = sum(mul(y2[k], c[j - k]) for k in range(j + 1)) / 4 / (j + 1)
        Y[j + 1] = (2 * j + 2 + 1j * mu * w) / (2 * (j + 1)) * Z[j] - sum((mul(c[i], Y[j + 1 - i]) for i in range(1, j + 2)), 0 * Y[0]); Y[j + 1] *= abs(mu) <= 7
    return Y * S.rho ** S.j, w


def grow(Y, w, S, T):
    N = np.zeros((T.J + 1, 2 * T.L + 1), complex); j = min(S.J, T.J) + 1; l = min(S.L, T.L); N[:j, T.L - l: T.L + l + 1] = Y[:j, S.L - l: S.L + l + 1]; return N


def fixed(S, F):
    """the three products as matrices between the powers and harmonics"""
    odd = [m for m in range(-S.M, S.M + 1) if m % 2]; full = [m for m in range(-S.L, S.L + 1) if m % 2]; even = [m for m in range(-S.L, S.L + 1) if m % 2 == 0]; j = np.arange(S.J + 1)

    def times(a, out, inn):
        jo, mo = (v.ravel() for v in np.meshgrid(j, out, indexing="ij")); ji, mi = (v.ravel() for v in np.meshgrid(j, inn, indexing="ij")); dj, dm = jo[:, None] - ji[None], mo[:, None] - mi[None]
        ok = (dj >= 0) & (abs(dm) <= S.L); return np.where(ok, a[np.where(ok, dj, 0), np.where(ok, dm, 0) + S.L], 0)
    IY = times(F["Y"], even, odd); k = len(even); lift = np.zeros_like(IY); lift[k:] = IY[:-k] * (S.rho / 2 / (np.repeat(j[:-1], k) + 1))[:, None]
    g = lambda m: (np.repeat(j, len(m)), np.tile(m, S.J + 1))
    return times(F["c"], odd, full), times(F["W"], full, even) @ lift + times(F["c"], full, odd), times(F["G"], odd, even) @ lift, g(odd), g(full)


def K(lam, P, S, w, size=False):
    M1, M2, M3, (j, m), (jz, mz) = P; k = len(set(mz)); d = (lambda a, b: a + b.real + 0 * b) if size else (lambda a, b: a + b); lb = 0 if mut == "half" else lam
    a = 1 / d(2 * j + 1, lam + 1j * m * w); f = (2 * (jz + 1) / S.rho / d(2 * jz + 2, lb + 1j * mz * w))[:-k, None]; q = abs if size else (lambda x: x)
    return a[:, None] * (q(M1[:, :-k]) @ (f * q(M2[k:])) + q(M3))


def wind(f, c, n):
    tot = big = 0.0; cnt = 0; pts = [a + (b - a) * (t ** 3 if abs(b.real) > abs(a.real) + 1 else 1 - (1 - t) ** 3 if abs(a.real) > abs(b.real) + 1 else t) for a, b in zip(c, c[1:]) for t in np.linspace(0, 1, n, endpoint=False)]; pts.append(pts[0]); v = [f(p) for p in pts[:-1]]; v.append(v[0])
    for i in range(len(pts) - 1):
        todo = [(pts[i], v[i], pts[i + 1], v[i + 1])]
        while todo:
            p, a, q, b = todo.pop(); t = float(np.angle(b / a))
            if abs(t) > 1 and abs(p - q) > 1e-3 and mut != "step": h = (p + q) / 2; u = f(h); cnt += 1; todo += [(h, u, q, b), (p, a, h, u)]
            else: tot += t; big = max(big, abs(t))
    return tot / 2 / np.pi, big, len(pts) - 1 + cnt


bad = 0; allrows = list(csv.DictReader(open([v for v in sys.argv[1:] if not v.startswith("--")][0])))
for s in opt.get("sol", "1,2,3").split(","):
    rho = float(opt.get("rho", RHO[s])); S = Sys(24, 7, 12, rho, 0.0); Y, w = start([r for r in allrows if r["solution"] == s], S)
    for shape in ((24, 7, 12), (30, 11, 18), (36, 15, 26), (J, M, L)):
        T = Sys(*shape, rho, 0.0); F, d = T.newton(grow(Y, w, S, T), w, steps=12); S, Y, w = T, F["Y"], F["w"]
    D = 2 * np.pi / w; ok = abs(D - DEL[s]) < 1e-6 and d < 1e-9; bad += not ok; print(("ok    " if ok else "FAIL  ") + f"solution {s}: Delta {D:.12f}, last step {d:.1e}, J {J}, M {M}, L {L}, rho {rho:.5f}", flush=True)
    P = fixed(S, F); I = np.eye(P[1].shape[1]); probe = np.random.default_rng(1).normal(size=I.shape[0]); h = np.zeros((1, S.J + 1, 2 * S.L + 1), complex); b = S.basis(); r_, q_ = (np.array([v[i] for v in b]) for i in (0, 1)); h[0, r_, q_] = probe
    e = abs(K(0.3 + 0.7j, P, S, w) @ probe - S.K(F, h, 0.3 + 0.7j)[0][r_, q_]).max() if mut != "half" else 0; bad += e > 1e-9; print(("ok    " if e < 1e-9 else "FAIL  ") + f"  the split K(lam) against the direct one: {e:.1e}", flush=True)
    R = 20.0
    while K(R, P, S, w, True).sum(0).max() >= 1: R *= 1.25
    f = lambda z: np.linalg.slogdet(I - K(z, P, S, w))[0]; x0, sh = -0.3, 0.37 * w; W, big, cnt = wind(f, [complex(x0, sh - w), complex(R, sh - w), complex(R, sh + w), complex(x0, sh + w), complex(x0, sh - w)], 6 if mut == "step" else 24)
    ok = abs(W - 2 - (2 * int(s) - 1)) < 1e-6 and big < 1.5; bad += not ok; print(("ok    " if ok else "FAIL  ") + f"  winding number {W:.6f} on -0.3 < Re < {R:.1f}: {W - 2:.3f} growing modes besides the two shifts; {cnt} points, largest step {big:.2f} rad", flush=True)
    low = lambda l: (lambda v: v[np.argmin(abs(v))])(np.linalg.eigvals(I - K(l, P, S, w))); out = []
    for l in RATES[s]:
        a, c = l + 0j, l + 1e-4 + 0j; fa, fc = low(a), low(c)
        for _ in range(10):
            if fa == fc: break
            a, c, fa = c, c - fc * (c - a) / (fc - fa), fc; fc = low(c)
            if abs(a - c) < 1e-10: break
        out.append(c); bad += abs(c - l) > 2e-3
    print(("ok    " if all(abs(a - l) < 2e-3 for a, l in zip(out, RATES[s])) else "FAIL  ") + "  rates " + ", ".join(f"{v.real:.6f}{v.imag:+.6f}i" for v in out), flush=True)
print(f"{bad} failures"); sys.exit(1 if bad else 0)
