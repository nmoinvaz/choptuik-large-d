#!/usr/bin/env python3
"""Referee's count of the growing modes of the echoing solutions at D = infinity (paper/physics, Table II).

  python3 paper_review_phys_modes.py DIR [--sol=1,2,3] [--J=] [--M=15] [--scale=1] [--right=20] [--csv=FILE] [--near=0,1,2,2.1+1.1j] [--shift=0.37] [--no-winding] [--mutate=half|step|quarter]
DIR holds sol<s>.npz of paper_review_phys_limits.py (--save): the powers of Y in 60 digits. No other program's field is used.
The equations at e = 0 (paper/math, App. A) in T = u d/du: (2T + 1 + omega d) Y = c Z, (2T + 2 + omega d) Z = 2 (c Y)_u, c = exp(1/4 int Y^2 du). A mode
(y, z) e^(lam tau) solves, with g = 1/2 int Y y du,
  (2T + 1 + lam + omega d) y = c z + c Z g,   (2T + 2 + lam + omega d) z = 2 (c y + c Y g)_u.
Powers to J (y) and J - 1 (z), odd harmonics to M. c, c Y and c Z come from Y at 240 bits (products at N theta of half a period). The powers are eliminated
in double-double from the highest down to the lowest (paper_review_phys_powers.py). What is left is a matrix S(lam) for the harmonics of y at the center.
First count: the zeros of the determinant on -0.1 < Re < right, |Im - 0.37 omega| < omega (--shift=0.37), by the winding number of its phase, divided by the product of the
diagonal, which has no zero there. A step along the path that turns the phase by more than a quarter circle, by itself or in one of its
halves, is halved (wind). Two of the zeros are the shifts, lam = 0
and 1; lam and lam + 2 i omega are the same mode.
Second count: the eigenvalues with |Im| <= omega nearest to 1.5 + 1.5 i n (12 each), or to the points of --near (3 each), by Arnoldi's method (scipy eigs) with the inverse of the equations. Each is
made exact by the secant method on det S. Those in the strip must be as many as the winding number.
Exit 1 if a count is not a whole number, a step is above a quarter circle, 0, 1 or 2 is missed by more than 1e-3, or the two counts differ.
--planted counts known zeros instead, and needs no DIR; its control is --planted --mutate=oldrule, exit 1.
Controls, exit 1: half (lam left out of the second equation), step (6 points a side, no halving), quarter (g with 0.26 for 1/4)."""
import csv
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, arb_series, ctx
from scipy.sparse.linalg import LinearOperator, eigs

from paper_review_phys_powers import Powers

opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); ctx.prec = 240


def two(x): h = float(x); return h, float(x - arb(h))


def fields(name, J, L):
    """omega, rho and the harmonics 0..L of Y, c, c Y, c Z for the powers 0..J of u/(scale rho) in double-double, each from sums at 240 bits"""
    z = np.load(name); H = z["re"].shape[1]; Jf = len(z["re"]) - 1; rho = arb(float(z["rho"])); w = arb(str(z["w"])).mid(); ms = range(1, 2 * H, 2); pi = arb.pi(); N = 4 * H + 8; ctx.cap = Jf + 2; r = Fraction(opt.get("scale", "1"))
    y = [[arb(str(v)) for v in a] + [arb(str(v)) for v in b] for a, b in zip(z["re"], z["im"])]; mid = lambda s, n: (lambda v: v + [arb(0)] * (n - len(v)))([x.mid() for x in s.coeffs()][:n])
    TO = arb_mat([[2 * (pi * m * k / N).cos().mid() for k in range(N)] for m in ms] + [[-2 * (pi * m * k / N).sin().mid() for k in range(N)] for m in ms]); values = lambda a: (arb_mat(a) * TO).table()

    def back(rows, ms):          # harmonics ms >= 0 from values at theta of half a period
        c = arb_mat([[(pi * m * k / N).cos().mid() / N for m in ms] + [-(pi * m * k / N).sin().mid() / N for m in ms] for k in range(N)]); return [[v.mid() for v in x] for x in (arb_mat(rows) * c).table()]
    val = values(y); cs, W = [], []
    for k in range(N): s = arb_series([v[k].mid() for v in val]); cs.append(arb_series(mid(((s * s).integral() * rho / 4).exp(), Jf + 2))); W.append(mid(cs[-1] * s, Jf + 1))
    full = back([[v[j] for v in W] for j in range(1, Jf + 1)], ms); Z = []
    for j, v in enumerate(full):
        a = 2 * j + 2; g = 2 * (j + 1) / rho; p, q = [], []
        for h, m in enumerate(ms): e = m * w; d = g / (a * a + e * e); p.append(((v[h] * a + v[h + H] * e) * d).mid()); q.append(((v[h + H] * a - v[h] * e) * d).mid())
        Z.append(p + q)
    zv = values(Z); G = [mid(cs[k] * arb_series([v[k].mid() for v in zv]), Jf + 1) for k in range(N)]; cc = [mid(s, Jf + 1) for s in cs]; r = arb(r.numerator) / r.denominator

    def table(rows, start):
        ms = list(range(start, L + 1, 2)); t = back(rows, ms); o = np.zeros((4, J + 1, L + 1)); h = len(ms)
        for j in range(min(J, Jf) + 1):
            for i, m in enumerate(ms): o[:2, j, m], o[2:, j, m] = two((t[j][i] * r ** j).mid()), two((t[j][i + h] * r ** j).mid())
        return o
    rows = lambda t: [[v[j] for v in t] for j in range(Jf + 1)]; a, b = two(w)
    return Fraction(a) + Fraction(b), Fraction(float(z["rho"])) * Fraction(opt.get("scale", "1")), [table([[v.mid() for v in x] for x in val], 1), table(rows(cc), 0), table(rows(W), 1), table(rows(G), 1)]


class Modes:
    def __init__(s, name, J, M): s.J, s.M = J, M; s.w, s.rho, s.f = fields(name, J, 2 * M + 2); s.k = M + 1

    def at(s, lam, keep=False): return Powers(s.f, s.J, s.M, s.rho, s.w, complex(lam), 0j if mut == "half" else None, Fraction(104, 100) if mut == "quarter" else 1, keep)

    def value(s, lam, P=None): a, b = (P or s.at(lam)).small; k = s.k; return acb_mat([[acb(arb(a[i, j]) + arb(b[i, j]), arb(a[i + k, j]) + arb(b[i + k, j])) for j in range(k)] for i in range(k)]).det()

    def det(s, lam): P = s.at(lam); v = s.value(lam, P); return np.exp(1j * P.phase) * complex(v / abs(v))

    def zero(s, a):
        """the zero of det S(lam) near a, by the secant method"""
        b = a + 1e-4 * (1 + 1j); fa, fb = s.value(a), s.value(b)
        for _ in range(12):
            q = complex(fb / (fb - fa)) if abs(fb - fa) > 0 else 0; a, b, fa = b, b - q * (b - a), fb
            if abs(a - b) < 1e-10 or not np.isfinite(b): break
            fb = s.value(b)
        return b, abs(a - b)


def wind(f, c, n):
    """turns of the phase of f along the corners c. A step counts only if it, and each of its halves, turns by at most a quarter circle and the halves
    add up to the whole; otherwise both halves are tried. Without the halves (oldrule) a turn of nearly a full circle passes as a small one"""
    seen = {}; pts = [a + (b - a) * (t ** 3 if abs(b.real) > abs(a.real) + 1 else 1 - (1 - t) ** 3 if abs(a.real) > abs(b.real) + 1 else t) for a, b in zip(c, c[1:]) for t in np.linspace(0, 1, n, endpoint=False)]; pts.append(c[-1])

    def at(p):
        if p not in seen: seen[p] = f(p)
        return seen[p]
    turn = lambda p, q: float(np.angle(at(q) / at(p))); tot = big = 0.0; todo = list(zip(pts, pts[1:]))
    while todo:
        p, q = todo.pop(); t = turn(p, q); h = (p + q) / 2; u, v = (turn(p, h), turn(h, q)) if mut not in ("step", "oldrule") else (t / 2, t / 2)
        if (abs(t) > 1 if mut == "oldrule" else max(abs(t), abs(u), abs(v)) > np.pi / 2 or abs(t - u - v) > 1e-6) and abs(p - q) > 1e-3 and mut != "step": todo += [(p, h), (h, q)]
        else: tot += t; big = max(big, abs(t))
    return tot / 2 / np.pi, big, len(seen)


def planted():
    """wind on a product of known zeros, those of solution 5 with their copies: 11 in the strip, on seven strips and with 6 to 48 points a side"""
    w = 5.1157158425509; up = [3.81453 + 4.39066j, 3.25313 + 3.28537j, 2.69278 + 2.19235j, 2.11836 + 1.10997j]; bad = 0
    zs = np.array([z + 2j * w * n for z in [0, 1, 2] + up + [v.conjugate() for v in up] for n in range(-3, 4)]); f = lambda l: complex(np.prod((l - zs) / np.abs(l - zs)))
    for sh in (0, 0.1, 0.25, 0.35, 0.37, 0.38, 0.45):
        a = sh * w; true = sum(-0.1 < v.real < 20 and abs(v.imag - a) < w for v in zs); got = [wind(f, [complex(-0.1, a - w), complex(20, a - w), complex(20, a + w), complex(-0.1, a + w), complex(-0.1, a - w)], n) for n in (6, 12, 16, 24, 48)]; ok = all(abs(v[0] - true) < 1e-6 for v in got); bad += not ok
        print(("ok    " if ok else "FAIL  ") + f"strip shifted by {sh} omega: {true} zeros, counted " + ", ".join(f"{v[0]:.4f} ({v[2]} points)" for v in got))
    print(f"{bad} failures"); sys.exit(1 if bad else 0)


def rates(S, lams, want=12):
    """eigenvalues with |Im| <= omega near lams"""
    k, n, near, out = S.k, (S.J + 1) * S.k, [], []; keep = 0 if mut == "half" else 1; w = float(S.w)
    for l in lams:
        P = S.at(l, True)

        def inv(x): u = x.astype(complex).reshape(2, S.J + 1, k); y, z = P.solve(u[0], u[1] * keep); return np.concatenate([y.ravel(), z.ravel()])
        v = eigs(LinearOperator((2 * n, 2 * n), matvec=inv, dtype=complex), k=want, ncv=max(12, 3 * want), tol=1e-9, v0=np.ones(2 * n, complex), return_eigenvectors=False); near += [(abs(1 / u), l - 1 / u) for u in v]
    for d, z in sorted(near, key=lambda t: t[0]):          # the copy found nearest to its lam first
        if -0.3 < z.real and -0.01 < z.imag <= w + 0.01 and all(abs(z - v) > 1e-3 for v in out):
            z, e = S.zero(z); z = complex(z.real) if abs(z.imag) < 1e-6 else z
            if e < 1e-8 and abs(z.imag) <= w + 1e-9: out += [u for u in ([z] if not z.imag else [z, z.conjugate()]) if all(abs(u - v) > 1e-6 for v in out)]
    return sorted(out, key=lambda z: (-z.real, abs(z.imag)))


if __name__ == "__main__":
    if "planted" in opt: planted()
    bad = 0; out = [["solution", "J", "M", "scale", "winding", "growing_modes", "largest_step", "points", "eigenvalues"]]
    for s in opt.get("sol", "1,2").split(","):
        t0 = time.time(); J, M = int(opt.get("J", 40 + 15 * int(s))), int(opt.get("M", "15")); S = Modes(os.path.join([v for v in sys.argv[1:] if not v.startswith("--")][0], f"sol{s}.npz"), J, M); w = float(S.w); x0, x1, sh = -0.1, float(opt.get("right", "20")), float(opt.get("shift", "0.37")) * w
        found = [z for z in rates(S, [complex(v) for v in opt["near"].split(",")] if "near" in opt else [1.5 + 1j * b for b in np.arange(0, w + 0.75, 1.5)], 3 if "near" in opt else 12) if x0 < z.real < x1]; ok = all(min((abs(z - e) for z in found), default=9) < 1e-3 for e in (0, 1, 2)); bad += not ok
        print(("ok    " if ok else "FAIL  ") + f"solution {s}, J {J}, M {M}: {len(found)} eigenvalues: " + ", ".join(f"{z.real:.7f}{z.imag:+.7f}i" for z in found) + f"  ({time.time() - t0:.0f} s)", flush=True); W, big, cnt = len(found), 0, 0
        if "no-winding" not in opt:
            W, big, cnt = wind(S.det, [complex(x0, sh - w), complex(x1, sh - w), complex(x1, sh + w), complex(x0, sh + w), complex(x0, sh - w)], 6 if mut == "step" else 12); ok = abs(W - round(W)) < 1e-6 and big < np.pi / 2 + 1e-9 and round(W) == len(found); bad += not ok
            print(("ok    " if ok else "FAIL  ") + f"  winding number {W:.6f} on -0.1 < Re < {x1:g}, {W - 2:.0f} growing modes besides the two shifts; {cnt} points, largest step {big:.2f} rad  ({time.time() - t0:.0f} s)", flush=True)
        out.append([s, J, M, opt.get("scale", "1"), f"{W:.6f}", round(W) - 2, f"{big:.2f}", cnt, " ".join(f"{z.real:.7f}{z.imag:+.7f}i" for z in found)])
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows(out)
    print(f"{bad} failures"); sys.exit(1 if bad else 0)
