#!/usr/bin/env python3
"""Referee's direct solves of the echoing solutions 1 to 11 at D = infinity. No stored field is read: each solution starts from two numbers, A, the size
of the first harmonic of Y(0,theta), and omega, rounded to four or five digits (START below).

  python3 paper_review_phys_limits.py [--to=11] [--runs=10:33,10:41,22:41] [--csv=FILE] [--save=DIR] [--from=S] [--trace] [--mutate=weight|start]
Equations at e = 0 (paper/math, App. A): Y = A(c Z), Z = B(c Y), c = exp(1/4 int Y^2 du), as series in u to the power J with odd harmonics to M.
 1 Solution 1 by Newton with 1, 3, 5, 9 harmonics, in double precision.
 2 From solution s - 1 to s: (A, omega) moves in a straight line to START[s], with the last equation (power J, first harmonic) left open, so that the
   first harmonic grows freely there. Double precision, J from order(), M = 15.
 3 The powers above 0.6 J, where the growing part sits, are dropped. All equations are closed, (A, omega) is free: Newton at 240 bits, J + 10, M = 33.
 4 The runs dJ:M, with the powers to J + dJ and the harmonics to M. The period of each, its change from the run before, and the difference from
   ladder_law_solutions.csv (KNOWN).
At 240 bits (python-flint) products and exp are formed at N theta of half a period; the matrix is in double precision, for M = 33 in 3
and M = 21 or 29 in 4, and the identity beyond it.
Shared with the ladder's program (solver/inner_conv/ladder_climb.py): the equations, START, the scale RADIUS of the powers (its column a), and order(), the
rule of notes/LADDER_LAW.md for the least J. No code. --save writes the field of the last run in 60 digits to DIR/sol<s>.npz, --from=S goes on from DIR/sol<S-1>.npz.
The changes are estimates of the error, not bounds. Exit 1 if a run does not converge, if omega ends more than 1e-3 from its start (relative), or if the
last run is further from KNOWN than 1e-6.
Controls, exit 1: weight (1/4 taken as 1/4 (1 + 1e-4) at 240 bits), start (every omega in START but the first off by 3%)."""
import csv
import math
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat, arb_series, ctx
from scipy.linalg import lu_factor, lu_solve

HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "paper_review_math_num.py")).read(); env = {"__name__": "part"}
keep = sys.argv; sys.argv = ["x"]; exec(src[: src.index("\nrho = 41 / 1024")], env); sys.argv = keep; Sys = env["Sys"]
opt = dict((v[2:].split("=", 1) + ["1"])[:2] for v in sys.argv[1:] if v.startswith("--")); mut = opt.get("mutate", ""); ctx.prec = 240; W1 = 3.82213590495805; np.seterr(all="ignore")
START = {1: (2.7192, 1.0), 2: (3.6685, 1.0988), 3: (4.3652, 1.1867), 4: (4.9397, 1.2659), 5: (5.4394, 1.3384), 6: (5.887, 1.4056), 7: (6.296, 1.4686), 8: (6.6745, 1.52824),
         9: (7.0297, 1.58459), 10: (7.3641, 1.63839), 11: (7.6812, 1.68992)}
if mut == "start": START = {k: (a, w * (1.03 if k > 1 else 1)) for k, (a, w) in START.items()}
RADIUS = {1: .0744, 2: .0473, 3: .0355, 4: .0287, 5: .0242, 6: .0210, 7: .0186, 8: .0167, 9: .0152, 10: .0139, 11: .0128}
KNOWN = {1: "1.6438937451253575137228694", 2: "1.496022781007737448646148", 3: "1.3852986176814631453387461", 4: "1.2986142107235038465428767", 5: "1.2282123363690319647066331", 6: "1.1694176447850851446464105", 7: "1.1192519034455138389471891", 8: "1.0757192556054054797637937",
         9: "1.0374245029912857064249068", 10: "1.0033578250455291978641586", 11: "0.97276694453826477712344336"}

SC = float(opt.get("scale", 0.75))


def order(R, w): return next(j for j in range(30, 400) if (j * math.log(2 * R) + math.lgamma(j + 1) + math.pi * w / 2 + 15.573 - 1.016 * w * w) / 1.2543 > 12)


class Lin:
    """the linearized equations at (Y, w) as a real matrix for (Re, Im) of the harmonics m > 0, with the open equation (J, 1) split off"""

    def __init__(s, S, Y, w):
        F = S.fields(Y, w); L, J = S.L, S.J; j = np.arange(J + 1); odd = np.arange(1, S.M + 1, 2); full = np.arange(-L, L + 1); full = full[full % 2 != 0]; even = np.arange(-L, L + 1); even = even[even % 2 == 0]; both = np.concatenate([odd, -odd])

        def times(a, out, inn):
            dj = j[:, None] - j[None]; dm = out[:, None] - inn[None]; ok = (dj >= 0)[:, None, :, None] & (abs(dm) <= L)[None, :, None, :]
            v = a[np.where(dj >= 0, dj, 0)[:, None, :, None], np.where(abs(dm) <= L, dm, 0)[None, :, None, :] + L]; return np.where(ok, v, 0).reshape(len(j) * len(out), -1)
        IY = times(F["Y"], even, both); k = len(even); lift = np.zeros_like(IY); lift[k:] = IY[:-k] * (S.rho / 2 / (np.repeat(j[:-1], k) + 1))[:, None]; n = len(j) * len(odd); k = len(full)
        M2 = times(F["W"], full, even) @ lift + times(F["c"], full, both); jz, mz = np.repeat(j, k), np.tile(full, len(j)); f = (2 * (jz + 1) / S.rho / (2 * jz + 2 + 1j * mz * w))[:-k, None]
        a = 1 / (2 * np.repeat(j, len(odd)) + 1 + 1j * np.tile(odd, len(j)) * w); K = a[:, None] * (times(F["c"], odd, full)[:, :-k] @ (f * M2[k:]) + times(F["G"], odd, even) @ lift)
        cols = np.arange(2 * n).reshape(len(j), 2, -1); A, B = np.eye(n) - K[:, cols[:, 0].ravel()], -K[:, cols[:, 1].ravel()]
        T = np.block([[(A + B).real, (B - A).imag], [(A + B).imag, (A - B).real]])
        d = 1j * S.mu; dz0 = -d / (2 * S.j + 2 + d * w) * F["Z"]; h = np.zeros((1,) + Y.shape, complex); col = (-d * S.A(w) ** 2 * F["G"] + S.K(F, h, 0, dz0)[0])[:, odd + L].ravel(); col = -np.append(col.real, col.imag)
        g = np.array([J * len(odd), J * len(odd) + n]); q = np.array([0, n]); s.r = np.setdiff1d(np.arange(2 * n), g); s.c = np.setdiff1d(np.arange(2 * n), q); s.g, s.n, s.lu = g, n, lu_factor(T[np.ix_(s.r, s.c)])
        B2 = np.stack([T[:, n], col], 1); s.C = T[np.ix_(g, s.c)]; s.V = lu_solve(s.lu, B2[s.r]); s.S = B2[g] - s.C @ s.V

    def held(s, f):
        """the step at fixed (A, omega), zero in Y_(0,1)"""
        x = np.zeros(2 * s.n); x[s.c] = lu_solve(s.lu, f[s.r]); return x

    def full(s, f):
        """the step in all unknowns, Re Y_(0,1) = 0 kept: x and the change of omega"""
        y = lu_solve(s.lu, f[s.r]); d = np.linalg.solve(s.S, f[s.g] - s.C @ y); x = np.zeros(2 * s.n); x[s.c] = y - s.V @ d; x[s.n] = d[0]; return x, d[1]


def defect(S, Y, w): f = (Y - S.A(w) * S.fields(Y, w)["G"])[:, S.L + 1: S.L + S.M + 1: 2].ravel(); return np.append(f.real, f.imag)


def minus(S, Y, x):
    n = len(x) // 2; h = (x[:n] + 1j * x[n:]).reshape(S.J + 1, -1); Y = Y.copy(); Y[:, S.L + 1: S.L + S.M + 1: 2] -= h; Y[:, S.L - 1: S.L - S.M - 1: -2] -= h.conj(); return Y


def grid(Y, S, T):
    N = np.zeros((T.J + 1, 2 * T.L + 1), complex); j = min(S.J, T.J) + 1; l = min(S.L, T.L); N[:j, T.L - l: T.L + l + 1] = Y[:j, S.L - l: S.L + l + 1] * ((T.rho / S.rho) ** np.arange(j))[:, None]; N[:, abs(T.mu[0]) > T.M] = 0; return N


def held(S, Y, A, w, lin=None):
    """solve all equations but the open one at given (A, omega); the matrix is formed again when it no longer contracts"""
    Y = Y.copy(); Y[0, S.L + 1] = -1j * A; Y[0, S.L - 1] = 1j * A; f = defect(S, Y, w); old = np.inf; low = np.inf
    for it in range(60):
        x = lin.held(f) if lin else None; size = abs(x).max() if lin else np.inf
        if size < 1e-11 or (lin and abs(f[lin.r]).max() < 1e-12): return Y, f[lin.g], lin
        if 'trace' in opt: print('        held', it, f'{size:.1e}', f'{abs(f).max():.1e}', flush=True)
        if not lin or size > 0.3 * old:
            lin = Lin(S, Y, w); x = lin.held(f); size = abs(x).max(); t = 1.0; e = abs(f[lin.r]).max()
            if e < 1e-9 and e > 0.5 * low: return Y, f[lin.g], lin          # the floor of double precision
            low = min(low, e)
            while t > 1e-3:
                N = minus(S, Y, t * x); f2 = defect(S, N, w)
                if abs(lin.held(f2)).max() < (1 - t / 4) * size: break
                t /= 2
            Y, f, old = N, f2, np.inf if t < 1 else size
        else: Y = minus(S, Y, x); f = defect(S, Y, w); old = size
    raise RuntimeError("the solve at fixed A and omega did not converge")


def down(S, y, w):
    """the field y of exact() on the arrays of S, in double precision"""
    Y = np.zeros((S.J + 1, 2 * S.L + 1), complex); H = len(y[0]) // 2
    for j in range(min(S.J + 1, len(y))):
        for h in range(min((S.M + 1) // 2, H)): v = float(y[j][h]) + 1j * float(y[j][h + H]); Y[j, S.L + 2 * h + 1] = v; Y[j, S.L - 2 * h - 1] = v.conjugate()
    return Y, float(w)


class Powers:
    """The linearized equations with (A, omega) free, eliminated from the highest power down to the lowest: solutions that grow with the power decay in
    this direction, so double precision is enough. f holds the harmonics -L..L of Y, c, c Y, c Z and Z by power, J powers, odd harmonics to M."""

    def __init__(s, f, J, M, rho, w):
        Y, c, W, G, Z = f; L = Y.shape[1] // 2; s.J = J; s.odd = np.arange(-M, M + 1, 2); ev = np.arange(-M - 1, M + 2, 2); s.k, s.q = k, q = len(s.odd), len(ev); T = lambda a, o, i: np.concatenate(list(a[::-1, (o[:, None] - i[None]) + L]), 1)
        fC, fW, fG, s.fY = T(c, s.odd, s.odd), T(W, s.odd, ev), T(G, s.odd, ev), T(Y, ev, s.odd); s.rho = rho; iw = 1j * s.odd * w; s.d = 2 * np.arange(J + 1)[:, None] + 1 + iw; s.up, s.lo = [None] * (J + 1), [None] * (J + 1); row = s.row
        zy = zz = ze = 0
        for j in range(J, -1, -1):
            # y_j = Ay y_(<=j) + Az z_(<j) + Ae g_(<=j) with g = 1/2 int Y y; z_j is gone, by the second equation (z_J = 0)
            Az = row(fC, j, k)[:, : j * k] + zz; Ae = row(fG, j, q) + ze; Ay = np.zeros((k, (j + 1) * k), complex) + zy
            if j: Ay[:, : j * k] += Ae[:, j * q:] @ s.g(j)
            if j == 0: s.small = np.diag(s.d[0]) - Ay; return
            lu = lu_factor(np.diag(s.d[j]) - Ay[:, j * k:]); Xy, Xz, Xe = lu_solve(lu, Ay[:, : j * k]), lu_solve(lu, Az), lu_solve(lu, Ae[:, : j * q]); s.up[j] = lu, Xy, Xz, Xe
            b = 2 * j / rho; We = row(fW, j, q); By = row(fC, j, k)[:, : j * k] + Xy + We[:, j * q:] @ s.g(j); lu = lu_factor(np.diag(2 * j + iw) - b * Xz[:, (j - 1) * k:])
            zy, zz, ze = lu_solve(lu, b * By), lu_solve(lu, b * Xz[:, : (j - 1) * k]), lu_solve(lu, b * (We[:, : j * q] + Xe)); s.lo[j - 1] = lu, zy, zz, ze

    def row(s, f, n, k): return f[:, (s.J - n) * k:]

    def g(s, j): return s.row(s.fY, j - 1, s.k) * (s.rho / 2 / j)

    def solve(s, r, Y, Z):
        """the step (x, d omega) for the defect r of Y = A(c Z), with Y_(0,1) + Y_(0,-1) = 0 kept"""
        J, k, q = s.J, s.k, s.q; mu = 1j * s.odd; b1 = np.stack([s.d * r, -mu * Y], 2); b2 = np.stack([0 * Z, -mu * Z], 2); et, ze = [0] * (J + 1), [0] * (J + 1)
        for j in range(J, 0, -1): et[j] = lu_solve(s.up[j][0], b1[j] + ze[j]); ze[j - 1] = lu_solve(s.lo[j - 1][0], 2 * j / s.rho * et[j] + b2[j - 1])
        b = b1[0] + ze[0]; P = np.zeros((k + 1, k + 1), complex); P[:k, :k] = s.small; P[:k, k] = -b[:, 1]; P[k, :k][abs(s.odd) == 1] = 1; v = np.linalg.solve(P, np.append(b[:, 0], 0)); dw = v[k].real; t = np.array([1, dw])
        y, z, g = np.zeros((J + 1) * k, complex), np.zeros((J + 1) * k, complex), np.zeros((J + 1) * q, complex); y[:k] = v[:k]
        for j in range(J + 1):
            if j: _, Xy, Xz, Xe = s.up[j]; g[j * q: (j + 1) * q] = s.g(j) @ y[: j * k]; y[j * k: (j + 1) * k] = Xy @ y[: j * k] + Xz @ z[: j * k] + Xe @ g[: j * q] + et[j] @ t
            if j < J: _, a, b, c = s.lo[j]; z[j * k: (j + 1) * k] = a @ y[: (j + 1) * k] + b @ z[: j * k] + c @ g[: (j + 1) * q] + ze[j] @ t
        return y.reshape(J + 1, k), dw


def exact(rho0, y0, w, J, M, N):
    """Newton from the field y0 with residuals at ctx.prec bits and the matrix of Powers, formed again when a step is not 1000 times smaller than the last"""
    ctx.cap = J + 2; ms = list(range(1, M + 1, 2)); H = len(ms); L = 2 * M + 2; pi = arb.pi(); rho = arb(rho0); quarter = arb(1) / 4 * (1 + (arb("1e-4") if mut == "weight" else 0)); mid = lambda s, n: (lambda v: v + [arb(0)] * (n - len(v)))([x.mid() for x in s.coeffs()][:n])
    cos = [[(pi * m * k / N).cos().mid() for k in range(N)] for m in ms]; sin = [[(pi * m * k / N).sin().mid() for k in range(N)] for m in ms]
    TO = arb_mat([[2 * v for v in x] for x in cos] + [[-2 * v for v in x] for x in sin]); BACK = arb_mat([[cos[i][k] / N for i in range(H)] + [-sin[i][k] / N for i in range(H)] for k in range(N)])
    values = lambda y: (arb_mat(y) * TO).table(); harmonics = lambda rows: [[v.mid() for v in x] for x in (arb_mat(rows) * BACK).table()]

    def div(y, f, j0, w):
        out = []
        for j, v in enumerate(y):
            a = 2 * j + j0; g = f(j); p, q = [], []
            for h, m in enumerate(ms): e = m * w; d = g / (a * a + e * e); p.append(((v[h] * a + v[h + H] * e) * d).mid()); q.append(((v[h + H] * a - v[h] * e) * d).mid())
            out.append(p + q)
        return out

    def table(v, ms):              # harmonics ms and -ms by power, in double precision, from the values v[theta][power]
        t = (arb_mat([[x[j] for x in v] for j in range(J + 1)]) * arb_mat([[(pi * m * k / N).cos().mid() / N for m in ms] + [-(pi * m * k / N).sin().mid() / N for m in ms] for k in range(N)])).table(); o = np.zeros((J + 1, 2 * L + 1), complex); h = len(ms)
        for j in range(J + 1):
            for i, m in enumerate(ms): a = complex(float(t[j][i]), float(t[j][i + h])); o[j, L + m] = a; o[j, L - m] = a.conjugate()
        return o

    def rest(y, w, want=False):
        val = values(y); cs, W, P = [], [], []
        for k in range(N): s = arb_series([v[k].mid() for v in val]); cs.append(arb_series(mid(((s * s).integral() * rho * quarter).exp(), J + 2))); W.append(mid(cs[-1] * s, J + 1))
        z = values(div(harmonics([[v[j] for v in W] for j in range(1, J + 1)]), lambda j: 2 * (j + 1) / rho, 2, w))
        for k in range(N): P.append(mid(cs[k] * arb_series([v[k].mid() for v in z]), J + 1))
        if want: odd = range(1, L, 2); turn = lambda v: [[x[k].mid() for x in v] + [arb(0)] * (J + 1 - len(v)) for k in range(N)]; return [table(v, o) for v, o in ((turn(val), odd), ([mid(c, J + 1) for c in cs], range(0, L + 1, 2)), (W, odd), (P, odd), (turn(z), odd))]
        return [[(p - q).mid() for p, q in zip(s, t)] for s, t in zip(y, div(harmonics([[v[j] for v in P] for j in range(J + 1)]), lambda j: arb(1), 1, w))]
    y = [[arb(0)] * (2 * H) for _ in range(J + 1)]; sizes = []; k = len(y0[0]) // 2
    for j in range(min(J + 1, len(y0))):
        for h in range(min(k, H)): y[j][h], y[j][h + H] = y0[j][h], y0[j][h + k]

    def form(y, w): f = rest(y, w, True); return Powers(f, J, M, float(rho), float(w)), f[0][:, L - M: L + M + 1: 2], f[4][:, L - M: L + M + 1: 2]

    def step(y, w):
        r = rest(y, w); size = max(abs(float(v)) for x in r for v in x); sc = arb(2) ** int(math.log2(size)) if size else arb(1); f = np.array([[complex(float(x[h] / sc), float(x[h + H] / sc)) for h in range(H)] for x in r])
        x, dw = lin[0].solve(np.concatenate([f[:, ::-1].conj(), f], 1), lin[1], lin[2]); x = x[:, H:]
        return [[arb(float(v)) * sc for v in np.append(a.real, a.imag)] for a in x], arb(float(dw)) * sc, max(size, float(sc) * max(abs(x).max(), abs(dw)))
    go = lambda y, x, t: [[(a - t * b).mid() for a, b in zip(p, q)] for p, q in zip(y, x)]; old = np.inf; lin = form(y, w)
    for it in range(40):
        x, dw, n = step(y, w)
        if n < 1e-50 or not np.isfinite(n): break
        if it and n > 1e-3 * old: lin = form(y, w); x, dw, n = step(y, w)
        t = 1.0; y2, w2 = go(y, x, arb(1)), (w - dw).mid(); n2 = step(y2, w2)[2] if n > 1e-3 else 0
        while n2 > (1 - t / 4) * n and t > 0.01: t /= 2; y2, w2 = go(y, x, arb(t)), (w - arb(t) * dw).mid(); n2 = step(y2, w2)[2]
        if "trace" in opt: print(f"        step {it}: |dx| {n:.1e}, t {t:.2g}, Delta {float(2 * pi / w2):.14f}", flush=True)
        y, w, old = y2, w2, n
    if "save" in opt: np.savez(os.path.join(opt["save"], f"sol{s}.npz"), Y=np.array([[float(v[h]) + 1j * float(v[h + H]) for h in range(H)] for v in y]), re=np.array([[v[h].str(60, radius=False) for h in range(H)] for v in y]), im=np.array([[v[h + H].str(60, radius=False) for h in range(H)] for v in y]), w=w.str(60, radius=False), rho=rho0)
    return 2 * pi / w, n, it, -float(y[0][H]), y, w


bad = 0; rows = [["solution", "M", "J", "N", "Delta", "last_step", "steps", "A", "omega", "minus_ladder", "seconds"]]; t0 = time.time()
S = Sys(16, 1, 12, 0.45 * RADIUS[1], 0.0); A, w = START[1]; w *= W1; mu = S.mu[0]; mul = lambda p, r: np.convolve(p, r)[S.L: 3 * S.L + 1]; Y = np.zeros((17, 2 * S.L + 1), complex); Y[0, S.L + 1] = -1j * A; Y[0, S.L - 1] = 1j * A; c = np.zeros_like(Y); c[0, S.L] = 1; Z = np.zeros_like(Y)
for j in range(16):                                   # the power series of one harmonic
    Z[j] = (2 * j + 1 + 1j * mu * w) * Y[j] - sum((mul(c[i], Z[j - i]) for i in range(1, j + 1)), 0 * Y[0]); c[j + 1] = sum(mul(sum(mul(Y[i], Y[k - i]) for i in range(k + 1)), c[j - k]) for k in range(j + 1)) / 4 / (j + 1)
    Y[j + 1] = ((2 * j + 2 + 1j * mu * w) / (2 * (j + 1)) * Z[j] - sum((mul(c[i], Y[j + 1 - i]) for i in range(1, j + 2)), 0 * Y[0])) * (abs(mu) == 1)
Y = Y * S.rho ** S.j; first = int(opt.get("from", "1"))
for J, M in ((20, 3), (24, 5), (30, 9)): T = Sys(J, M, M + 13, S.rho, 0.0); F, d = T.newton(grid(Y, S, T), w, steps=14); S, Y, w = T, F["Y"], F["w"]
if first > 1:                                         # this program's own field of the solution before
    z = np.load(os.path.join(opt["save"], f"sol{first - 1}.npz")); v = z["Y"]; S = Sys(len(v) - 1, 15, 30, float(z["rho"]), 0.0); w = float(str(z["w"])); Y = np.zeros((S.J + 1, 2 * S.L + 1), complex)
    for h in range(8): Y[:, S.L + 2 * h + 1] = v[:, h]; Y[:, S.L - 2 * h - 1] = v[:, h].conj()
A = -Y[0, S.L + 1].imag
for s in range(first, int(opt.get("to", "11")) + 1):
    t1 = time.time(); A1, w1 = START[s][0], START[s][1] * W1; J, M = order(RADIUS[s], w1), 15; T = Sys(J, M, M + 15, SC * RADIUS[s], 0.0); Y = grid(Y, S, T); S = T
    try:
        for x in (0.25, 0.5, 0.75, 1.0) if s > 1 else (1.0,): Y, g, lin = held(S, Y, A + x * (A1 - A), w + x * (w1 - w))
    except (RuntimeError, np.linalg.LinAlgError, ValueError) as e: bad += 1; print(f"FAIL  solution {s}: {e}", flush=True); break
    last = None
    y = [[arb(float(v.real)) for v in x[S.L + 1: S.L + S.M + 1: 2]] + [arb(float(v.imag)) for v in x[S.L + 1: S.L + S.M + 1: 2]] for x in Y]
    y = y[: int(0.6 * J)]; J += 10; D, n, it, a, y, w = exact(SC * RADIUS[s], y, arb(w1), J, 33, 104); conv = n < 1e-40
    print(("      " if conv else "FAIL  ") + f"solution {s} set free, J {J}, M 33: Delta {D.str(16, radius=False)}, A {a:.9f}, last step {n:.0e} after {it}  ({time.time() - t1:.0f} s)", flush=True)
    if not conv: bad += 1; break
    for run in opt.get("runs", "10:33,10:41,22:41").split(","):
        dJ, M = map(int, run.split(":")); Jx = J + dJ; N = max(96, 3 * M + 5); t = time.time()
        D, n, it, a, y, w = exact(SC * RADIUS[s], y, w, Jx, M, N); dl = float(D - arb(KNOWN[s])); conv = n < 1e-40 and abs(float(2 * arb.pi() / D) / w1 - 1) < 1e-3; bad += not conv
        print(("ok    " if conv else "FAIL  ") + f"solution {s}, M {M}, J {Jx}, N {N}: Delta {D.str(32, radius=False)}, last step {n:.0e} after {it}, A {a:.9f}, change {float(D - last) if last is not None else 0:+.1e}, minus the ladder's {dl:+.2e}  ({time.time() - t:.0f} s)", flush=True); last = D
        rows.append([s, M, Jx, N, D.str(36, radius=False), f"{n:.1e}", it, f"{a:.12f}", f"{float(2 * arb.pi() / D):.13f}", f"{dl:.2e}", f"{time.time() - t:.0f}"])
    Y, w = down(S, y, w); A = a
    if not abs(dl) < 1e-6: bad += 1; print("FAIL  the last run is further than 1e-6 from the ladder's period")
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows(rows)
print(f"{bad} failures, {time.time() - t0:.0f} s"); sys.exit(1 if bad else 0)
