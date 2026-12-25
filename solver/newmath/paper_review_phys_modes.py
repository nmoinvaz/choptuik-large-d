#!/usr/bin/env python3
"""Referee's count of the growing modes of the echoing solutions at D = infinity (paper/physics, Table II).

  python3 paper_review_phys_modes.py DIR [--sol=1,2,3] [--J=] [--M=15] [--scale=0.75] [--right=20] [--csv=FILE] [--mutate=half|step|quarter]
DIR holds sol<s>.npz of paper_review_phys_limits.py (--save): the powers of Y at 240 bits. No other program's field is used.
The equations at e = 0 (paper/math, App. A) in T = u d/du: (2T + 1 + omega d) Y = c Z, (2T + 2 + omega d) Z = 2 (c Y)_u, c = exp(1/4 int Y^2 du). A mode
(y, z) e^(lam tau) solves, with g = 1/2 int Y y du,
  (2T + 1 + lam + omega d) y = c z + c Z g,   (2T + 2 + lam + omega d) z = 2 (c y + c Y g)_u.
Powers to J (y) and J - 1 (z), odd harmonics to M. c, c Y and c Z come from Y at 240 bits (products at N theta of half a period), then rounded. The powers
are eliminated from the highest down to the lowest; a power couples only to the next one above it, so this needs no exchange of rows between powers and
rounding errors do not feed the solutions that grow with the power. What is left is a matrix S(lam) for the harmonics of y at the center.
The number of zeros of the determinant on -0.3 < Re < right, |Im - 0.37 omega| < omega is its winding number, divided by the product of the diagonal,
which has no zero there. Every step along the path that turns the phase by more than 1 radian is halved. Two of the zeros are the shifts, lam = 0 and 1;
lam and lam + 2 i omega are the same mode. Second, on another path: the eigenvalues with |Im| <= omega nearest to 1.5 + 1.5 i n, by
Arnoldi's method (scipy eigs) with the inverse of the equations (paper_review_phys_powers.py). Two within 0.01
are taken as one, found from two of the points. Those in the strip must be as many as the winding number.
Exit 1 if a count is not a whole number, a step is above 1.5 radian, 0, 1 or 2 is missed by more than 1e-3, or the number of eigenvalues differs.
Controls, exit 1: half (lam left out of the second equation), step (24 points, no halving), quarter (g with 0.26 for 1/4)."""
import csv
import os
import sys
import time

import numpy as np
import scipy.linalg as sl
from flint import arb, arb_mat, arb_series, ctx
from scipy.sparse.linalg import LinearOperator, eigs

from paper_review_phys_powers import Powers

opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); ctx.prec = 240


def fields(name, J, L):
    """harmonics -L..L of Y, c, c Y, c Z for the powers 0..J (powers of u/scale), each from sums at 240 bits"""
    z = np.load(name); H = z["re"].shape[1]; Jf = len(z["re"]) - 1; rho = arb(float(z["rho"])); w = arb(str(z["w"])); ms = range(1, 2 * H, 2); pi = arb.pi(); N = 4 * H + 8; ctx.cap = Jf + 2; r = float(opt.get("scale", "0.75")) if "scale" in opt else 1.0
    y = [[arb(str(v)) for v in a] + [arb(str(v)) for v in b] for a, b in zip(z["re"], z["im"])]; mid = lambda s, n: (lambda v: v + [arb(0)] * (n - len(v)))([x.mid() for x in s.coeffs()][:n])
    cos = [[(pi * m * k / N).cos().mid() for k in range(N)] for m in ms]; sin = [[(pi * m * k / N).sin().mid() for k in range(N)] for m in ms]
    TO = arb_mat([[2 * v for v in x] for x in cos] + [[-2 * v for v in x] for x in sin]); values = lambda a: (arb_mat(a) * TO).table()

    def back(rows, ms):          # harmonics ms >= 0 from values at theta of half a period
        c = arb_mat([[(pi * m * k / N).cos().mid() / N for m in ms] + [-(pi * m * k / N).sin().mid() / N for m in ms] for k in range(N)]); t = (arb_mat(rows) * c).table(); return [[v.mid() for v in x] for x in t]
    odd = list(range(1, L + 1, 2)); even = list(range(0, L + 1, 2)); val = values(y); cs, W = [], []
    for k in range(N): s = arb_series([v[k].mid() for v in val]); cs.append(arb_series(mid(((s * s).integral() * rho / 4).exp(), Jf + 2))); W.append(mid(cs[-1] * s, Jf + 1))
    full = back([[v[j] for v in W] for j in range(1, Jf + 1)], ms); Z = []
    for j, v in enumerate(full):
        a = 2 * j + 2; g = 2 * (j + 1) / rho; p, q = [], []
        for h, m in enumerate(ms): e = m * w; d = g / (a * a + e * e); p.append(((v[h] * a + v[h + H] * e) * d).mid()); q.append(((v[h + H] * a - v[h] * e) * d).mid())
        Z.append(p + q)
    zv = values(Z); G = [mid(cs[k] * arb_series([v[k].mid() for v in zv]), Jf + 1) for k in range(N)]; cc = [mid(s, Jf + 1) for s in cs]

    def table(t, ms):
        o = np.zeros((J + 1, 2 * L + 1), complex); h = len(ms)
        for j in range(min(J, Jf) + 1):
            for i, m in enumerate(ms): v = float(t[j][i]) + 1j * float(t[j][i + h]); o[j, L + m] = v; o[j, L - m] = v.conjugate()
        return o * r ** np.arange(J + 1)[:, None]
    rows = lambda t: [[v[j] for v in t] for j in range(Jf + 1)]
    return float(w), float(rho) * r, table(back([[v.mid() for v in x] for x in val], odd), odd), table(back(rows(cc), even), even), table(back(rows(W), odd), odd), table(back(rows(G), odd), odd)


class Modes:
    def __init__(s, name, J, M):
        L = 2 * M + 2; s.J, s.M = J, M; s.w, s.rho, Y, c, W, G = fields(name, J, L); s.f = [Y, c, W, G]; s.odd = np.arange(-M, M + 1, 2); ev = np.arange(-M - 1, M + 2, 2); s.k, s.q = len(s.odd), len(ev)
        T = lambda a, out, inn: a[:, (out[:, None] - inn[None]) + L]; s.C, s.W, s.G, s.Y = T(c, s.odd, s.odd), T(W, s.odd, ev), T(G, s.odd, ev), T(Y, ev, s.odd)
        flat = lambda a: np.concatenate(list(a[::-1]), 1); s.fC, s.fW, s.fG, s.fY = flat(s.C), flat(s.W), flat(s.G), flat(s.Y); s.quarter = 1.04 if mut == "quarter" else 1.0      # fC[:, (J - n) k:] = C_n ... C_0

    def row(s, f, n, k): return f[:, (s.J - n) * k:]

    def small(s, lam):
        """S(lam) and the phase of the determinant over the product of the diagonal"""
        J, k, q, iw = s.J, s.k, s.q, 1j * s.odd * s.w; ph = 0.0; lz = 0 if mut == "half" else lam; E = np.eye(k)

        def solve(P, d):
            lu, p = sl.lu_factor(P, check_finite=False); u = np.diag(lu); nonlocal ph; ph += np.angle(u).sum() + np.pi * ((p != np.arange(k)).sum() % 2) - np.angle(d).sum(); return lambda b: sl.lu_solve((lu, p), b, check_finite=False)
        zy = np.zeros((k, 0)); zz = np.zeros((k, 0)); ze = np.zeros((k, 0))
        for j in range(J, -1, -1):
            # first equation at power j: y_j = Ay y_(<j) + Az z_(<j) + Ae g_(<=j); z_j = zy y_(<=j) + zz z_(<j) + ze g_(<=j) from the step before
            Az = s.row(s.fC, j, k)[:, : j * k].copy(); Ae = s.row(s.fG, j, q).copy(); Ay = np.zeros((k, (j + 1) * k), complex)
            if j < J: Ay += zy; Az += zz; Ae += ze
            Ge = Ae[:, j * q:]; d = 2 * j + 1 + lam + iw
            if j: Ay[:, : j * k] += Ge @ s.row(s.fY, j - 1, k) * (s.rho / 2 / j * s.quarter)              # g_j = rho/(2j) (Y y)_(j-1)
            Ae = Ae[:, : j * q]; P = np.diag(d) - Ay[:, j * k:]
            if j == 0: return P, np.exp(1j * (ph - np.angle(d).sum()))
            X = solve(P, d); Xy, Xz, Xe = X(Ay[:, : j * k]), X(Az), X(Ae)
            # second equation at power j - 1: z_(j-1) = beta (C_0 y_j + ... + W_0 g_j + ...)
            b = 2 * j / s.rho; By = s.row(s.fC, j, k)[:, : j * k] + Xy; We = s.row(s.fW, j, q); By = By + We[:, j * q:] @ s.row(s.fY, j - 1, k) * (s.rho / 2 / j * s.quarter); Be = We[:, : j * q] + Xe
            d = 2 * j + lz + iw; P = np.diag(d) - b * Xz[:, (j - 1) * k:]; X = solve(P, d); zy, zz, ze = X(b * By), X(b * Xz[:, : (j - 1) * k]), X(b * Be)

    def det(s, lam): P, ph = s.small(lam); return ph * np.linalg.slogdet(P)[0]

    def low(s, lam): v = np.linalg.eigvals(s.small(lam)[0]); return v[np.argmin(abs(v))]


def wind(f, c, n):
    tot = big = 0.0; cnt = 0; pts = [a + (b - a) * (t ** 3 if abs(b.real) > abs(a.real) + 1 else 1 - (1 - t) ** 3 if abs(a.real) > abs(b.real) + 1 else t) for a, b in zip(c, c[1:]) for t in np.linspace(0, 1, n, endpoint=False)]; pts.append(c[-1]); v = [f(p) for p in pts]
    for i in range(len(pts) - 1):
        todo = [(pts[i], v[i], pts[i + 1], v[i + 1])]
        while todo:
            p, a, q, b = todo.pop(); t = float(np.angle(b / a))
            if abs(t) > 1 and abs(p - q) > 1e-3 and mut != "step": h = (p + q) / 2; u = f(h); cnt += 1; todo += [(h, u, q, b), (p, a, h, u)]
            else: tot += t; big = max(big, abs(t))
    return tot / 2 / np.pi, big, len(pts) + cnt


def rates(S, lams, want=12):
    """eigenvalues with |Im| <= omega nearest to each of lams, by Arnoldi's method with the inverse of the equations at that lam"""
    k, n, near, out = S.k, (S.J + 1) * S.k, [], []; keep = 0 if mut == "half" else 1; Y = S.f[0]; f = [Y, *S.f[1:]] if mut != "quarter" else None
    if f is None: return []
    for l in lams:
        P = Powers(f, S.J, S.M, S.rho, S.w, l, l * keep); b = lambda x: x.reshape(2, S.J + 1, k)

        def inv(x): u = b(x.astype(complex)); y, z = P.solve(u[0], u[1] * keep); return np.concatenate([y.ravel(), z.ravel()])
        v = eigs(LinearOperator((2 * n, 2 * n), matvec=inv, dtype=complex), k=want, ncv=4 * want, tol=1e-11, v0=np.ones(2 * n, complex), return_eigenvectors=False)
        near += [(abs(1 / u), l - 1 / u) for u in v]
    for _, z in sorted(near, key=lambda t: t[0]):          # the copy found nearest to its lam stands for all within 0.01
        if abs(z.imag) <= S.w + 1e-9: out += [u for u in ([complex(z.real)] if abs(z.imag) < 5e-3 else [z, z.conjugate()]) if all(abs(u - v) > 1e-2 for v in out)]
    return sorted(out, key=lambda z: (-z.real, abs(z.imag)))


if __name__ == "__main__":
    bad = 0; out = [["solution", "J", "M", "scale", "winding", "growing_modes", "largest_step", "points", "eigenvalues"]]
    for s in opt.get("sol", "1,2").split(","):
        t0 = time.time(); J, M = int(opt.get("J", 40 + 15 * int(s))), int(opt.get("M", "15")); S = Modes(os.path.join([v for v in sys.argv[1:] if not v.startswith("--")][0], f"sol{s}.npz"), J, M); w = S.w; x0, x1, sh = -0.3, float(opt.get("right", "20")), 0.37 * w
        W, big, cnt = wind(S.det, [complex(x0, sh - w), complex(x1, sh - w), complex(x1, sh + w), complex(x0, sh + w), complex(x0, sh - w)], 6 if mut == "step" else 16); ok = abs(W - round(W)) < 1e-6 and big < 1.5; bad += not ok
        print(("ok    " if ok else "FAIL  ") + f"solution {s}, J {J}, M {M}: winding number {W:.6f} on -0.3 < Re < {x1:g}, {W - 2:.0f} growing modes besides the two shifts; {cnt} points, largest step {big:.2f} rad  ({time.time() - t0:.0f} s)", flush=True)
        inside = lambda z: x0 < z.real < x1; found = [z for z in rates(S, [1.5 + 1j * b for b in np.arange(0, w + 0.75, 1.5)]) if inside(z)]
        ok = all(min(abs(z - e) for z in found) < 1e-3 for e in (0, 1, 2)) and len([z for z in found if inside(z)]) == round(W); bad += not ok
        print(("ok    " if ok else "FAIL  ") + f"  eigenvalues: " + ", ".join(f"{z.real:.7f}{z.imag:+.7f}i" for z in found) + f"  ({time.time() - t0:.0f} s)", flush=True); out.append([s, J, M, opt.get("scale", "1"), f"{W:.6f}", round(W) - 2, f"{big:.2f}", cnt, " ".join(f"{z.real:.7f}{z.imag:+.7f}i" for z in found)])
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows(out)
    print(f"{bad} failures"); sys.exit(1 if bad else 0)
