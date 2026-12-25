#!/usr/bin/env python3
"""mode_cert.py: a certificate of the number of singular points of 1 - K(lam) at D = infinity, by a contour in lam (#361, proof/A_all_modes.md).

    python3 mode_cert.py run CENTER.json J M --radius=R --from=RE,IM --to=RE,IM --out=FILE.jsonl [--M2= --dm= --d1=] [--mutate=half|inverse]     one stretch of the contour, piece by piece; a stretch that was cut off goes on
    python3 mode_cert.py join FILE.jsonl... --corners=B,W,A [--want=3]     the stretches must join up from B over B + iW and A + iW to A; exit 0 when the count is certain (and is --want)
    python3 mode_cert.py right CENTER.json --radius=R      the B from which on |K(lam)| < 1 by norms alone

CENTER.json with --radius: a zero of F lies within R of it (nk_point.py's verdict for that file, --save). K(lam) h = A (G I(Y h) + c B(W I(Y h) + c h)), A = 1/(2j + 1 + lam + i mu w), B: u^(j+1) -> 2(j + 1)/(2j + 2 + lam + i mu w) u^j.
On a piece |t| <= r about l: X0 = the exact inverse of the block 1 - P K(l + t) P, through a bordered matrix B(t), X' = X0 on the block and 1 elsewhere. Every column of 1 - X'(1 - K) below 1 makes the homotopy from 1 - P K P to 1 - K invertible;
the phase of det(1 - P K P) = det B det s over the piece comes from log det(1 - N) = -sum tr(N^k)/k, N = 1 - X^ B(t), and from the integral of tr(s^-1 s'), with the error bounds of proof/A_all_modes.md 4.
half: lam left out of B. inverse: X0 times 2.1."""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import flint
import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpz, fmpz_poly

from nk_point import Point, kw

CODE = " ".join(hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), v), "rb").read()).hexdigest()[:12] for v in ("mode_cert.py", "nk_point.py", "nk_fixed.py", "nk_cert.py")); U = 2.0 ** -53; mutate = kw.get("mutate"); g4 = lambda k: 4 * (k + 4) * U * 1.01; point = lambda s: complex(*[float(v) for v in s.split(",")])


class Tail:
    """tail(s): the sum over shifts beyond s of a sum of (factor times convolution of the fields' profiles), by harmonic (axis 0) or by power (axis 1)"""
    def __init__(s, axis, parts):
        tot = np.zeros(1)
        for x, fs in parts:
            v = np.ones(1)
            for f in fs: v = np.convolve(v, np.abs(f).sum(axis))
            if axis == 0: h = len(v) // 2; v = np.concatenate([v[h:h + 1], v[h + 1:] + v[h - 1::-1]]) if h else v
            n = max(len(tot), len(v)); tot = np.pad(tot, (0, n - len(tot))) + x * np.pad(v, (0, n - len(v)))
        s.t = np.concatenate([tot[::-1].cumsum()[::-1][1:], [0.0]]) * (1 + 1e-9) + 1e-30
    def __call__(s, k): return s.t[min(int(k), len(s.t) - 1)] if k >= 0 else np.inf


class Fields:
    """the fields at the zero, as float64 arrays, the norms of their errors, and what the norms alone say"""
    def __init__(s, name, J, M):
        kw.setdefault("Jc", "130"); kw.setdefault("Mc", "71"); assert all(v[0] <= int(kw["Jc"]) and abs(v[1]) <= int(kw["Mc"]) for v in json.load(open(name))["Y"]), "the center is cut off: the radius does not cover it"; p = Point(arb(0), Fraction(kw.get("rho", "41/1024")), J, M); full, w, _ = p.load(name); p.defect([[v.mid() for v in r] for r in p.real(full)], w, None, True); st = p.st
        R = s.R = float(kw["radius"]) + 1e-25; r = s.r = float(p.rf); s.w = float(w); s.f, e, n = {}, {}, {}
        for k in ("Y", "c", "W", "Z", "G"): s.f[k], e[k] = getattr(st, k).floats(); n[k] = float(getattr(st, k).norm()) * (1 + 1e-12)
        s.kap = max(1.5 / s.w, 1 / 0.7); dw = s.dw = R + abs(float((w - arb(s.w)).abs_upper())); dY = R; dc = n["c"] * np.expm1(r * (n["Y"] * R + R * R / 2) / 2) * (1 + 1e-9) + 1e-300; dW = dc * (n["Y"] + R) + n["c"] * dY; dZ = dW / r + n["Z"] * dw * s.kap; dG = dc * (n["Z"] + dZ) + n["c"] * dZ
        s.e = {k: e[k] + d for k, d in (("Y", dY), ("c", dc), ("W", dW), ("G", dG))}; s.n = {k: n[k] + d for k, d in (("Y", dY), ("c", dc), ("W", dW), ("G", dG))}
    def defect(s, bB):
        """the norm of the change of K without its last factor A, from the fields' errors and from w; relative rounding of a and b is in the column bounds"""
        n, e, r = s.n, s.e, s.r; return 1.01 * (bB * (2 * n["c"] * e["c"] / r + (e["c"] * n["W"] * n["Y"] + n["c"] * e["W"] * n["Y"] + n["c"] * n["W"] * e["Y"]) / 2) + r / 2 * (e["G"] * n["Y"] + n["G"] * e["Y"]) + 2 * s.dw * s.kap * (bB * (n["c"] ** 2 / r + n["c"] * n["W"] * n["Y"] / 2) + r / 2 * n["G"] * n["Y"]))
    def right(s, R):
        """|K(lam)| for Re lam >= R > 1: 2p/((2p - 1 + R)(2p + R)) <= 1/(4R - 3)"""
        n = s.n; return (n["c"] ** 2 / s.r + n["c"] * n["W"] * n["Y"] / 2) / (4 * R - 3) + s.r / 2 * n["Y"] * n["G"] / (1 + R)


class Thin:
    """K(l + x) on the box, applied to a few columns (`columns`) or from the left to a few rows (`rows`), order by order in x, in integers times 2^-P.
    The fields' coefficients, l and w are the float64 numbers of `Count`, taken as exact, and no float64 matrix product enters. Each division or cut errs by at most 2^-P an entry, and SLACK covers all of them."""
    P = 160; SLACK = 1e-30

    def __init__(s, cnt):
        old, ctx.prec = ctx.prec, s.P + 40; s.c, s.one, s.R = cnt, fmpz(1) << s.P, cnt.N1 + 2; s.v = np.arange(-cnt.Lm, cnt.Lm + 1); s.v = s.v[s.v % 2 == 0]; s.mb = cnt.o[abs(cnt.o) <= cnt.M]; mi = np.arange(-cnt.M2, cnt.M2 + 1); s.mi = mi[mi % 2 != 0]; f = {}
        for n, odd in (("c", 0), ("W", 1), ("Y", 1), ("G", 1)): z = cnt.f[n][:s.R + 1]; h = z.shape[1] // 2; m = np.arange(-h, h + 1); m = m[(m - odd) % 2 == 0]; z = z[:, m + h]; k = np.nonzero(np.abs(z).max(0))[0]; f[n] = z[:, k[0]:k[-1] + 1], int(m[k[0]])
        s.S = len(cnt.o) + 2 + max(z.shape[1] for z, _ in f.values()); s.f = {n: (s.pack(s.ints(z)), m0) for n, (z, m0) in f.items()}; j = [arb(int(v) + 1) for v in range(s.R - 1)]; s.half_r, s.over_r = (np.array([[s.fixed(v)] for v in x], object) for x in ([arb(cnt.r) / 2 / v for v in j], [2 * v / arb(cnt.r) for v in j])); ctx.prec = old
    def fixed(s, x): m, k = x.mid().man_exp(); k = int(k) + s.P; return m << k if k >= 0 else m >> -k
    def ints(s, z): g = lambda x: np.array([fmpz(int(v)) for v in np.ldexp(x.ravel(), s.P)], object).reshape(x.shape); z = np.asarray(z, complex); return g(z.real), g(z.imag)
    def floats(s, z): g = lambda x: np.array([float(int(v)) for v in x.ravel()]).reshape(x.shape) * 2.0 ** -s.P; return g(z[0]) + 1j * g(z[1])
    def pack(s, z):
        def g(x): out = np.full((x.shape[0], s.S), fmpz(0), object); out[:, :x.shape[1]] = x; return fmpz_poly(out.ravel().tolist())
        return g(z[0]), g(z[1])
    def mul(s, z, a): return (z[0] * a[0] - z[1] * a[1]) // s.one, (z[0] * a[1] + z[1] * a[0]) // s.one
    def real(s, z, a): return tuple(v * a // s.one for v in z)
    def lift(s, z): return tuple(np.vstack([np.full((1, v.shape[1]), fmpz(0), object), v]) for v in z)

    def times(s, name, z, mz, top, ms):
        """(field z)(j, m) for j <= top and m in ms; z has the powers from 0 and the harmonics mz, mz + 2, ..."""
        ((fr, fi), mf), (zr, zi) = s.f[name], s.pack(z); x, y = fr * zr, fi * zi; w = (fr + fi) * (zr + zi) - x - y; n, k = (top + 1) * s.S, (ms - mz - mf) // 2; ok = (k >= 0) & (k < s.S); out = []
        for q in (x - y, w): q = q.coeffs()[:n]; q = np.array(q + [fmpz(0)] * (n - len(q)), object).reshape(top + 1, s.S); r = np.full((top + 1, len(ms)), fmpz(0), object); r[:, ok] = q[:, k[ok]] // s.one; out.append(r)
        return tuple(out)
    def adjoint(s, name, z, mz, top, ms):
        """sum over (j, m') of z(j, m') field(j - i, m' - m), for i <= top and m in ms"""
        n, q = z[0].shape; out = []
        for x in s.times(name, tuple(v[::-1, ::-1] for v in z), -(mz + 2 * (q - 1)), n - 1, -ms): r = np.full((top + 1, len(ms)), fmpz(0), object); k = min(n, top + 1); r[:k] = x[::-1][:k]; out.append(r)
        return tuple(out)

    def at(s, l, half=False):
        """the point l: 1/(2j + 1 + l + i m w) on the block, 1/(2j + 2 + l + i m w) on the middle rows"""
        old, ctx.prec = ctx.prec, s.P + 40; c, w, L = s.c, arb(s.c.w), acb(l.real, l.imag); s.half = half
        def table(n, ms, k, L): q = [[1 / (acb(2 * j + k, int(m) * w) + L) for m in ms] for j in range(n)]; return tuple(np.array([[s.fixed(getattr(v, part)) for v in x] for x in q], object) for part in ("real", "imag"))
        s.ia, s.ib = table(c.J + 1, s.mb, 1, L), table(c.N1 + 1, c.o, 2, 0 * L if half else L); ctx.prec = old; return s

    def columns(s):
        """step(z_m), m = 0, 1, ...: the coefficient m of K(l + x) z(x), as integers, and the coefficient m + 1 of the columns sent so far"""
        c, o, mb, v0, state = s.c, s.c.o, s.mb, int(s.v[0]), {}
        def step(z):
            x = s.ints(z.reshape(c.J + 1, len(mb))); g = s.lift(s.real(s.times("Y", x, int(mb[0]), s.R - 2, s.v), s.half_r)); low = tuple((a + b)[1:] for a, b in zip(s.times("W", g, v0, c.N1 + 1, o), s.times("c", x, int(mb[0]), c.N1 + 1, o)))
            e = s.mul(s.real(low, s.over_r), s.ib); S = tuple(a + b for a, b in zip(s.times("c", e, int(o[0]), c.J, mb), s.times("G", g, v0, c.J, mb)))
            if state: e, S = (tuple(a + b for a, b in zip(q, state[k])) for k, q in (("e", e), ("S", S))); S = tuple(a - b for a, b in zip(S, state["p"]))
            p = s.mul(S, s.ia); en = tuple(0 * v if s.half else -v for v in s.mul(e, s.ib)); state.update(e=en, S=s.times("c", en, int(o[0]), c.J, mb), p=p); return p, s.mul(tuple(a - b for a, b in zip(state["S"], p)), s.ia)
        return step

    def rows(s):
        """step(y_m): the coefficient m of y(x) K(l + x) on every column of the box, as integers, and the coefficient m + 1 of the rows sent so far"""
        c, o, mb, state = s.c, s.c.o, s.mb, {}
        def middle(p, e): q = s.real(s.adjoint("c", p, int(mb[0]), c.N1, o), s.over_r); return s.mul(q if e is None or s.half else tuple(a - b for a, b in zip(q, e)), s.ib)
        def end(p, e): e = s.lift(e); f = s.real(tuple((a + b)[1:] for a, b in zip(s.adjoint("G", p, int(mb[0]), s.R - 1, s.v), s.adjoint("W", e, int(o[0]), s.R - 1, s.v))), s.half_r); return tuple(a + b for a, b in zip(s.adjoint("Y", f, int(s.v[0]), c.J + 1, s.mi), s.adjoint("c", e, int(o[0]), c.J + 1, s.mi)))
        def step(y):
            x = s.ints(y.reshape(c.J + 1, len(mb))); p = s.mul(tuple(a - b for a, b in zip(x, state["p"])) if state else x, s.ia); e = middle(p, state.get("e")); state.update(p=p, e=e); q = tuple(-v for v in s.mul(p, s.ia)); return end(p, e), end(q, middle(q, e))
        return step


class Count(Fields):
    def __init__(s, name, J, M, say):
        super().__init__(name, J, M); s.J, s.M, s.say, s.thin = J, M, say, None; s.M2 = int(kw.get("M2", M + 34)) // 2 * 2 + 1; s.Lm = s.M2 + int(kw.get("dm", 24)) // 2 * 2; s.N1 = J + int(kw.get("d1", 16)); R = s.N1 + 2; r = s.r
        odd = lambda l: (lambda v: v[v % 2 != 0])(np.arange(-l, l + 1)); s.o = odd(s.Lm); v = np.arange(-s.Lm, s.Lm + 1); v = v[v % 2 == 0]; mi = odd(s.M2); q = len(s.o); s.jc, s.mc = np.repeat(np.arange(J + 2), len(mi)), np.tile(mi, J + 2)
        full = lambda name, ra, rb: s.toep(name, ra, R, rb, R); k = s.toep("Y", v, R, mi, J + 2); k = np.concatenate([np.zeros((len(v), k.shape[1]), complex), k[:-len(v)]]) * np.repeat(np.concatenate([[0], r / 2 / np.arange(1, R)]), len(v))[:, None]; ak = np.abs(k)
        g, s.top = (s.N1 + 1) * q, q; T = full("G", s.o, v); s.R0 = (T @ k)[:g]; s.aR0 = (np.abs(T) @ ak)[:g]; T = full("W", s.o, v); u = s.toep("c", s.o, R, mi, J + 2); low, alow = T @ k + u, np.abs(T) @ ak + np.abs(u); del T, u, k, ak
        s.low, s.alow = low[q:], alow[q:]; C = full("c", s.o, s.o)[:g, :g]; s.aC = np.abs(C); s.jr, s.mr = np.repeat(np.arange(s.N1 + 1), q), np.tile(s.o, s.N1 + 1); s.inr = (s.jr <= J) & (abs(s.mr) <= M); s.inc = (s.jc <= J) & (abs(s.mc) <= M)
        s.n0 = int(s.inc.sum()); s.Cin, s.Cout = C[s.inr], C[~s.inr]; del C; s.R0in, s.R0out = s.R0[s.inr], s.R0[~s.inr]; del s.R0; s.aR0b, s.aCb, s.alowb = s.aR0[s.inr][:, s.inc], s.aC[s.inr], s.alow[:, s.inc]; s.round = g4(len(v) * R) + g4(g) + g4(s.n0) + 4e-14
        c, W, Y, G = (s.f[x] for x in ("c", "W", "Y", "G")); al = [(1 / r, (c, c)), (0.5, (c, W, Y)), (r / 2, (G, Y))]; s.far, s.farj = Tail(0, al), Tail(1, al); s.first, s.onec = Tail(0, [(1, (c,)), (r / 2, (W, Y))]), Tail(0, [(1, (c,))]); s.tY, s.home = Tail(0, [(1, (Y,))]), Tail(0, [(1 / r, (c, W)), (1, (G,))])
        say(f"block {s.n0}, {len(s.jc)} columns, {g} rows; |Y| {s.n['Y']:.3f} |c| {s.n['c']:.4f} |cY| {s.n['W']:.3f} |cZ| {s.n['G']:.3f}, errors {s.e['Y']:.0e} {s.e['c']:.0e} {s.e['W']:.0e} {s.e['G']:.0e}; w {s.w:.15f}")

    def toep(s, name, ra, Ra, rb, Rb):
        """the matrix of the product with a field, from (power, harmonic) in Rb x rb to Ra x ra"""
        f = s.f[name]; h = f.shape[1] // 2; m = ra[:, None] - rb[None]; ok = abs(m) <= h; out = np.zeros((Ra * len(ra), Rb * len(rb)), complex); T = [np.where(ok, f[d][np.clip(m + h, 0, 2 * h)], 0) for d in range(min(Ra, len(f)))]
        for a in range(Ra):
            for b in range(max(0, a - len(T) + 1), min(a + 1, Rb)): out[a * len(ra):(a + 1) * len(ra), b * len(rb):(b + 1) * len(rb)] = T[a - b]
        return out

    def times_c(s, C, jr, v):
        """C diag(v) low, for the rows of powers jr: a row of power a needs the middle powers up to a, and these reach the columns j <= a + 1"""
        q, nm, out, X = len(s.o), len(s.jc) // (s.J + 2), np.zeros((len(jr), s.low.shape[1]), complex), v[:, None] * s.low
        for a in range(0, s.N1 + 1, 8):
            i, k = np.searchsorted(jr, (a, a + 8)); e, c = min(a + 8, s.N1 + 1) * q, min(a + 9, s.J + 2) * nm; out[i:k, :c] = C[i:k, :e] @ X[:e, :c]
        return out

    def left(s, wt, a, b, top, qa, qb, r):
        """S_m r^m, m < top: the sums of moduli over the paths of order m into each column, the rows weighted by wt"""
        g = [(wt * abs(a) * (r * qa) ** i) @ s.aC for i in range(top)]; return [(wt * abs(a) * (r * qa) ** m) @ s.aR0 + sum(g[i] * abs(b) * (r * qb) ** (m - i) for i in range(m + 1)) @ s.alow for m in range(top)]

    def piece(s, l, r, u, goal):
        """the columns on |lam - l| <= r and the change of log det(1 - P K P) over l + u [-r, r] with its error; None if a column passes goal"""
        J, M, w, n, inc, inr, half = s.J, s.M, s.w, s.n0, s.inc, s.inr, mutate == "half"; k = int(kw.get("border", 6)); sg = l.real - r; assert sg > -0.3 and abs(l.imag) <= w * (1 + 1e-12); hat = max(0.0, abs(l.imag) + r - w)
        da, db = 2 * s.jr + 1 + l + 1j * s.mr * w, 2 * s.jr + 2 + (0 if half else l) + 1j * s.mr * w; a, b = 1 / da, 2 * (s.jr + 1) / db / s.r; qa, qb = np.abs(1 / da), np.abs(1 / db) * (0 if half else 1); ain, aout = a[inr][:, None], a[~inr][:, None]; jin, jout = s.jr[inr], s.jr[~inr]; farc = ~inc
        q = r * max(qa.max(), qb.max()); assert q < 0.4; h = lambda d: (d + 2) * q ** (d + 1) / (1 - q) ** 2; g = g4(n + k); eta = s.round + g; Am, bB = 1 / (1 + sg), max(1.0, 2 / (2 + sg))
        # the border: the directions in which the inverse of the block is large
        K = [ain * (s.R0in + s.times_c(s.Cin, jin, b))]; F0 = np.eye(n) - K[0][:, inc]; X = np.linalg.inv(F0); Q = np.random.default_rng(1).normal(size=(n, k)) + 0j
        for _ in range(12): Q = np.linalg.qr(X @ (X.conj().T @ Q))[0]
        V = Q; Un = np.linalg.qr(X.conj().T @ V)[0]; Bh = np.zeros((n + k, n + k), complex); Bh[:n, :n] = F0; Bh[:n, n:] = Un * 50; Bh[n:, :n] = V.conj().T * np.abs(V).sum(0)[:, None]; big = float(np.abs(X).sum(0).max()); del X
        Xh = np.linalg.inv(Bh); Xh = Xh * 2.1 if mutate == "inverse" else Xh; col = np.abs(Xh).sum(0) * (1 + 1e-10); aB = np.abs(Bh)
        # orders in t: K_m, X^ K_m, the last k columns Z and rows Y of the bordered inverse
        N0 = -(Xh @ Bh); N0[np.arange(n + k), np.arange(n + k)] += 1; nb = np.abs(N0).sum(0) + g * (col @ aB + 1); H = Xh[:, :n] @ K[0][:, farc]; v = np.abs(H); Np, Nm = N0.copy(), N0.copy(); bm = b.copy(); first = None
        S = s.left(_put(inr, col[:n]), a, b, 40, qa, qb, r); rest = np.cumsum((S + [S[0] * h(39)])[::-1], 0)[::-1]; D = next(m for m in range(3, 40) if rest[m + 1].max() < 1e-13 or m == int(kw.get("D", 24)))
        for m in range(1, D + 1):
            bm = bm * (0 if half else -1 / db); K.append(-ain * K[-1] + ain * s.times_c(s.Cin, jin, bm)); H = (Xh[:, :n] @ K[m]) * r ** m; A = np.abs(H); nb[:n] += A[:, inc].sum(0); v += A[:, farc]; Np[:, :n] += u ** m * H[:, inc]; Nm[:, :n] += (-u) ** m * H[:, inc]; first = float(A.sum(0).max()) / r if m == 1 else first
        dlt = rest[D + 1] + eta * rest[0] * 1.01; nb[:n] += dlt[inc]; nu = float(nb.max()) * (1 + 1e-9); info = dict(nu=nu, slope=first, X=big, D=D)
        if nu >= 0.9: return None, dict(info, near=9.0, high=0.0, wide=0.0)
        # the columns Z and the rows Y as polynomials, and exactly what they miss: Bh(x) Z - (0, 1) and Y Bh(x) - (0, 1), order by order in integers
        s.thin = s.thin or Thin(s); th = s.thin.at(l, half); top, dot, off = 40, lambda x, y: tuple(v // th.one for v in (x[0] @ y[0] - x[1] @ y[1], x[0] @ y[1] + x[1] @ y[0])), lambda x, y, z: np.abs(th.floats(tuple(a_ - b_ + c_ for a_, b_, c_ in zip(x, y, z)))) * (1 + 1e-12) + 100 * th.SLACK
        flat = lambda v: tuple(x.reshape(-1) for x in v); every = lambda q: tuple(np.stack(v, 1) for v in zip(*map(flat, q))); unit = lambda m: tuple(np.array([[th.one * (i_ == j_ and m == 0 and c_ == 0) for j_ in range(k)] for i_ in range(k)], object) for c_ in (0, 1)); none = unit(-1); Un, Vn = th.ints(Bh[:n, n:]), th.ints(Bh[n:, :n])
        right = lambda x: abs(ain) * (s.aR0b @ x + s.aCb @ (abs(b)[:, None] * (s.alowb @ x))) * 1.01; Z, z, rz, Zn, cols = [], Xh[:, n:].copy(), np.zeros((n + k, k)), np.zeros((n + k, k)), [th.columns() for _ in range(k)]
        for m in range(top + 1):
            Z.append(z); p, nxt = map(every, zip(*[f_(z[:n, i]) for i, f_ in enumerate(cols)]))
            if m < 2: assert np.abs(th.floats(p) - sum(K[i][:, inc] @ Z[m - i][:n] for i in range(m + 1))).max() < 1e-9 * max(1.0, float(np.abs(Z[0][:n]).sum(0).max())), ("Thin and K disagree at order", m)
            zi, zk = th.ints(z[:n]), th.ints(z[n:]); az = np.abs(z) * r ** m; Zn += az; rz[:n] += off(zi, p, dot(Un, zk)) * r ** m; rz[n:] += off(dot(Vn, zi), unit(m), none) * r ** m
            if m >= D and az.sum(0).max() * h(0) < 1e-16 or m == top: break
            z = Xh[:, :n] @ th.floats(nxt)
        for m, z in enumerate(Z): rz[:n] += right(np.abs(z[:n]) * r ** m) * h(len(Z) - 1 - m)
        Zn = Zn.sum(0) + (col @ rz) / (1 - nu) * (1 + 1e-9); Y, y, ry, wy, L0, Yp, qc, lines = [], Xh[n:].copy(), np.zeros(n + k), np.zeros(n + k), np.zeros(len(s.jc)), np.zeros((k, n + k)), [], [th.rows() for _ in range(k)]
        for m in range(top + 1):
            Y.append(y); p, nxt = map(every, zip(*[f_(y[i, :n]) for i, f_ in enumerate(lines)])); p, nxt = (tuple(v_.T for v_ in q_) for q_ in (p, nxt))
            if m < 2: assert np.abs(th.floats(p) - sum(Y[m - i][:, :n] @ K[i] for i in range(m + 1))).max() < 1e-9 * max(1.0, float(np.abs(Y[0][:, :n]).sum(1).max())), ("Thin and K disagree at row order", m)
            yi, yk = th.ints(y[:, :n]), th.ints(y[:, n:]); ay = np.abs(y) * r ** m; Yp += ay; wy += ay.sum(0)
            ry[:n] += off(yi, tuple(v_[:, inc] for v_ in p), dot(yk, Vn)).sum(0) * r ** m; ry[n:] += off(dot(yi, Un), unit(m), none).sum(0) * r ** m; qc.append(th.floats(tuple(v_[:, farc] for v_ in p)) * r ** m)
            if m >= D and ay.sum(1).max() * h(0) < 1e-16 or m == top: break
            y = th.floats(tuple(v_[:, inc] for v_ in nxt)) @ Xh[:n]
        for m, y in enumerate(Y): c1 = s.left(_put(inr, (np.abs(y[:, :n]) * r ** m).sum(0)), a, b, 1, qa, qb, r)[0] * h(len(Y) - 1 - m) * 1.01; ry[:n] += c1[inc]; L0 += c1
        yb = wy + float(ry.max()) * col / (1 - nu); ec = (yb @ rz) * (1 + 1e-9)                        # |Y(t)| by column; the columns of the error of s
        # the far columns through the bordered inverse, without and with the border
        vs = v.sum(0) + dlt[farc]; reg = vs + (nb @ v + nu * dlt[farc]) / (1 - nu); aq = sum(np.abs(q_) for q_ in qc); eq = float(ry.max()) * vs / (1 - nu) + L0[farc] + 1e-15 * aq.sum(0) + 100 * th.SLACK
        ec = ec + 2e-15 * k * sum(float(np.abs(z[n:]).max()) * r ** m for m, z in enumerate(Z)); es = float(ec.max()); got = inverse_series([z[n:] * r ** m for m, z in enumerate(Z)], u)
        if got is None: return None, dict(info, near=9.0, high=0.0, wide=0.0)
        W, trunc, dlog, dtr = got; aW = sum(np.abs(x) for x in W); nW = float(aW.sum(0).max()); eps = es * nW / (1 - trunc) * (1 + 1e-9); info.update(orders=len(W), sinv=nW, es=eps, trunc=trunc, DZ=len(Z) - 1)
        if eps > 0.1: return None, dict(info, near=9.0, high=0.0, wide=0.0)
        x = np.zeros((k, vs.size))
        for m in range(len(W) + len(qc) - 1): x += np.abs(sum(W[i] @ qc[m - i] for i in range(max(0, m - len(qc) + 1), min(m, len(W) - 1) + 1)))
        x += (4e-16 * (len(W) + k + 4) * aW @ aq + nW / (1 - trunc) * (trunc * aq.sum(0) + eq)) * (1 + 1e-9); sing = Zn @ x + float(Zn.max()) * eps / (1 - eps) * x.sum(0); ends = [np.abs(sum(w * (v_ * u) ** m for m, w in enumerate(W))) + aW * 1e-13 + nW * trunc / (1 - trunc) for v_ in (1, -1)]
        derr = sum(float(ec @ v_.max(1)) for v_ in ends) + k * eps ** 2 / (1 - eps) + dtr          # tr of the inverse times the error at both ends, and the higher powers
        # the rows outside the block, and what the box leaves out
        So = s.left(np.where(inr, 0.0, 1.0), a, b, 8, qa, qb, r); Ro = np.cumsum((So + [So[0] * h(7)])[::-1], 0)[::-1]; Do = next(m for m in range(1, 8) if Ro[m + 1].max() < 4e-3 or m == 7); Kc = aout * (s.R0out + s.times_c(s.Cout, jout, b)); zo = np.abs(Kc).sum(0); bm = b.copy()
        for m in range(1, Do + 1): bm = bm * (0 if half else -1 / db); Kc = -aout * Kc + aout * s.times_c(s.Cout, jout, bm); zo += np.abs(Kc).sum(0) * r ** m
        zo += Ro[Do + 1] + eta * Ro[0]; f, rho = s.n, s.r; Y2 = (Yp + float(ry.max()) * col / (1 - nu))[:, :n]; ZW = Zn @ aW; XX = (col[:n] / (1 - nu) + ZW @ Y2 + float(ZW.max()) * trunc / (1 - trunc) * Y2.sum(0) + float(Zn.max()) * eps / (1 - eps) * (aW.sum(0) @ Y2 + float(aW.sum(0).max()) * trunc / (1 - trunc) * Y2.sum(0))) * np.abs(a[inr]) / (1 - r * qa[inr]) * (1 + 1e-9); XA = max(Am, float(XX.max()))
        hm = np.arange(1, M + 1, 2); env = np.array([float(XX[abs(s.mr[inr]) >= m].max()) for m in hm]); lev = env - np.append(env[1:], 0.0); land = lambda T, z: float(sum(v_ * T(z - m) for v_, m in zip(lev, hm)))      # paths from the harmonic z + 1 or beyond into the block, with X'A's weight where they land
        mc = abs(s.mc); wL = (s.Lm + 1) * w - hat
        Lc, Lh, Lf = land(s.onec, s.Lm), land(s.home, s.Lm), land(s.far, s.M2 + 1); cut = np.array([bB * s.far(s.Lm - v_) / wL + bB * s.farj(s.N1 - j - 1) / (2 * s.N1 + 3 + sg) for j, v_ in zip(s.jc, mc)]); into = np.array([s.first(s.Lm - v_) * bB / rho * Lc + rho / 2 * s.tY(s.Lm - v_) * Lh * bB for v_ in mc])
        back = into + np.array([s.first(s.Lm - v_) * bB / rho * f["c"] * Am + rho / 2 * s.tY(s.Lm - v_) * (f["c"] * f["W"] / rho * bB + f["G"]) * Am for v_ in mc]); err = XA * s.defect(bB); total = zo * (1 + 1e-9) + cut + back + err; total[farc] += (reg + sing) * (1 + 1e-9)
        high = bB * f["c"] ** 2 / rho / (2 * J + 3 + sg) + rho / 2 * f["Y"] / (J + 3) * (bB * f["c"] * f["W"] / rho + f["G"]) / (2 * J + 5 + sg) + err
        def beyond(z): x = (s.M2 + 1 - z) * w - hat; y = 1 / (2 * x) + (1 + max(0.0, -sg)) / x ** 2; return y * (f["c"] ** 2 / rho + f["c"] * f["W"] * f["Y"] / 2) + rho / 2 * f["Y"] * f["G"] / x + s.far(z) * bB * Am + s.first(z) * bB * f["c"] / rho / x + bB * Lf
        wide = min(beyond(z) for z in range(4, s.M2 - M)) + err; near = float(total.max()); at = int(total.argmax()); info.update(near=near, high=float(high), wide=float(wide), at=[int(s.jc[at]), int(s.mc[at])], XA=float(XA), out=float(zo.max()), regular=float(reg.max()), border=float(sing.max()), edge=float(env[-1]), cuts=float((cut + back).max()), errors=float(err))
        if not max(near, high, wide) < goal: return None, info
        # the phase of the bordered matrix: log det(1 - N) at both ends
        size = lambda x: (float(np.abs(x).sum(0).max()), min(float(np.abs(x).sum(0).sum()), float(np.abs(x).max(1).sum()))); nuc = float(dlt[inc].sum()) + g * float((col @ aB + 1).sum()); out = []
        for N in (Np, Nm):
            N2 = N @ N; N3 = N2 @ N; tr = [np.trace(N), np.sum(N * N.T), np.sum(N2 * N.T), np.sum(N2 * N2.T), np.sum(N3 * N2.T), np.sum(N3 * N3.T)]; v3, t3 = size(N3); assert v3 < 0.9, v3; derr += t3 * v3 * (nu / 7 + nu * nu / 8 + v3 / 9) / (1 - v3) + nuc / (1 - nu) + 1e-6; out.append(-sum(x / (i + 1) for i, x in enumerate(tr)))
        dlog += out[0] - out[1]; info.update(dlog=[float(dlog.real), float(dlog.imag)], derr=float(derr)); return info, info


def _put(mask, x): out = np.zeros(len(mask)); out[mask] = x; return out


def inverse_series(S, u, bits=400, most=160):
    """the polynomial W in x with s(x) W(x) = 1 + a rest for s(x) = sum S[m] x^m on |x| <= 1, as float arrays; the norm of the rest; the change of log det s from -u to u and its error. None if the series does not converge.
    S has entries of size 1 and an inverse of up to 1e10, and its large direction turns with x, hence the precision. W is any polynomial (midpoints only); the rest is an enclosure"""
    k = len(S[0]); ctx.prec, old = bits, ctx.prec
    try:
        S = [acb_mat(k, k, [acb(float(v.real), float(v.imag)) for v in x.ravel()]) for x in S]; size = lambda A: max(sum((abs(A[i, j]).upper() for i in range(k)), arb(0)) for j in range(k)); num = lambda A: np.array([[complex(A[i, j].mid()) for j in range(k)] for i in range(k)])
        W = [S[0].inv().mid()]; first = float(size(W[0]))
        while len(W) <= most:
            m = len(W); W.append(-W[0] * sum((S[i] * W[m - i] for i in range(1, min(m, len(S) - 1) + 1)), acb_mat(k, k))); W[-1] = W[-1].mid()
            if m >= 4 and all(float(size(w)) < 1e-30 * first for w in W[-3:]): break
        else: return None
        one = acb_mat(k, k, [int(i == j) for i in range(k) for j in range(k)]); rest = sum(float(size(sum((S[i] * W[m - i] for i in range(max(0, m - len(W) + 1), min(m, len(S) - 1) + 1)), acb_mat(k, k)) - (one if m == 0 else 0 * one))) for m in range(len(W) + len(S) - 1)) * (1 + 1e-9)
        if not rest < 1e-3: return None
        z = acb(float(u.real), float(u.imag)); log = acb(0); nW = sum(float(size(w)) for w in W); dS = sum(m * float(size(x)) for m, x in enumerate(S))
        for m in range(0, len(W) + len(S) - 2, 2):
            c = sum((sum((W[m + 1 - i][a, b] * S[i][b, a] for a in range(k) for b in range(k)), acb(0)) * i for i in range(max(1, m + 2 - len(W)), min(m + 1, len(S) - 1) + 1)), acb(0)); log += c * z ** (m + 1) * 2 / (m + 1)
        return [num(w) for w in W], rest, complex(log.mid()), float(log.rad()) * 2 + 2 * k * nW * rest * dS / (1 - rest) + 1e-12
    finally: ctx.prec = old



def run(name, J, M):
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); s = Count(name, J, M, say); p, q, goal = point(kw["from"]), point(kw["to"]), float(kw.get("goal", 0.95)); L = abs(q - p); u = (q - p) / L; t, r, calm = 0.0, float(kw.get("r", 0.05)), 0; file = kw["out"]
    if os.path.exists(file):
        for v in map(json.loads, open(file)): t, r = v["t"][1], v["r"]
    while t < L * (1 - 1e-13):
        h = min(r, (L - t) / 2, 0.29 + min(p.real, q.real), 0.28 * (1 + (p + u * t).real)); h = (L - t) / 2 if L - t - 2 * h < 1e-3 * h else h; ok, i = s.piece(p + u * (t + h), h, u, goal); best = float(kw.get("nu", 0.6)) / i["slope"]
        if ok is None: r = min(0.7 * h, best); calm = 5; say(f"  too long at {p + u * (t + h):.5f}: r {h:.4f}; " + ", ".join(f"{k} {v:.3g}" for k, v in i.items() if not isinstance(v, list))); assert r > 1e-4; continue
        b = q if t + 2 * h >= L * (1 - 1e-13) else p + u * (t + 2 * h); a = p + u * t; rec = dict(code=CODE, flint=flint.__version__ + " " + flint.__FLINT_VERSION__, sha=hashlib.sha256(open(name, "rb").read()).hexdigest()[:12], center=name.split("/")[-1], radius=kw["radius"], Jc=int(kw["Jc"]), Mc=int(kw["Mc"]), J=J, M=M, M2=s.M2, mutate=mutate, start=[a.real, a.imag], end=[b.real, b.imag], t=[t, t + 2 * h if b != q else L], r=h, **ok)
        with open(file, "a") as f: f.write(json.dumps(rec) + "\n")
        say(f"{a:.5f} to {b:.5f}: near {i['near']:.4f} at {i['at']} (outside {i['out']:.3f}, regular {i['regular']:.3f}, border {i['border']:.1e}, cuts {i['cuts']:.1e}, errors {i['errors']:.1e}), high {i['high']:.4f}, wide {i['wide']:.4f}; nu {i['nu']:.3f}, slope {i['slope']:.2f}, |X| {i['X']:.1e} ({i['XA']:.1e}), D {i['D']}, {i['orders']} orders of the border's inverse {i['sinv']:.1e}, X'A at M {i['edge']:.1e}, error {i['es']:.1e}; phase/pi {ok['dlog'][1] / np.pi:+.6f} +- {ok['derr'] / np.pi:.1e}"); t = rec["t"][1]; r = min(best, (1.02 if calm else 1.6) * h); calm = max(0, calm - 1)
    say("stretch done"); return 0


def join(files):
    B, W, A = (float(v) for v in kw["corners"].split(",")); rec = [json.loads(v) for f in files for v in open(f)]; key = lambda v: (round(v[0], 9), round(v[1], 9)); start = {key(v["start"]): v for v in rec}; assert len(start) == len(rec) and len({(v["code"], v["sha"], v["center"], v["radius"], v["J"], v["M"], v["M2"], v["Jc"], v["Mc"], str(v["mutate"])) for v in rec}) == 1
    at, n, phase, err, worst = [B, 0.0], 0, 0.0, 0.0, 0.0; goalpost = [[B, W], [A, W], [A, 0.0]]
    while goalpost:
        v = start.get(key(at)); assert v is not None, ("no piece starts at", at); g = goalpost[0]; assert (abs(v["end"][0] - at[0]) < 1e-12 or abs(v["end"][1] - at[1]) < 1e-12) and max(abs(x - y) for x, y in zip(v["start"], at)) < 1e-9
        f = 1 if len(goalpost) == 2 else 0; m = 1 - f; assert all(abs(x[f] - g[f]) < 1e-9 for x in (at, v["end"])) and abs(g[m] - v["end"][m]) < abs(g[m] - at[m]) and (g[m] - v["end"][m]) * (g[m] - at[m]) >= -1e-18, ("off the contour at", at)
        phase += v["dlog"][1]; err += v["derr"]; worst = max(worst, v["near"], v["high"], v["wide"]); n += 1; at = v["end"]; goalpost = goalpost[1:] if max(abs(x - y) for x, y in zip(at, g)) < 1e-9 else goalpost
    k, d = phase / np.pi, err / np.pi; near = round(k); sure = abs(k - near) <= d + 1e-9 and d < 0.5 and worst < 1 and n == len(rec) and rec[0]["mutate"] is None; print(f"{n} pieces of {len(rec)}, columns at most {worst:.4f}; singular points with Re lam from {A:g} to {B:g}: {k:.6f} +- {d:.1e}" + (f": {near}" if sure else ": NOT CERTAIN")); return int(not sure or "want" in kw and near != int(kw["want"]))


def right(name):
    s = Fields(name, 60, 31); R = 2.0
    while s.right(R) >= 0.99: R += 1.0
    print(f"|K(lam)| <= {s.right(R):.4f} for Re lam >= {R:g} (|Y| {s.n['Y']:.3f}, |c| {s.n['c']:.4f}, |cY| {s.n['W']:.3f}, |cZ| {s.n['G']:.3f}); w {s.w!r}"); return 0


def main(): a = [v for v in sys.argv[1:] if not v.startswith("--")]; return run(a[1], int(a[2]), int(a[3])) if a[0] == "run" else join(a[1:]) if a[0] == "join" else right(a[1])


if __name__ == "__main__": sys.exit(main())
