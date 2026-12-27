#!/usr/bin/env python3
"""log_chain.py: log_colloc.py's Newton step with the radius in pieces, eliminated from the center to the light cone (#1326).

On each line of theta F and g = ln c are integrated from the center, so a piece needs only their values at its first point.  What enters a piece from inside is
z = (Y, Z at the shared point; F, g there), what enters from outside is the slower characteristic's equation at the shared point, formed from the outer piece alone.  For each piece the factors
of one dense block S_e and W_e = S_e^-1 (that equation) are kept, in files when a folder is given: a pass reads the first once and the second once.
A block whose condition estimate is below BOUND, and always the one that holds the cone, gets a random shift U_e V_e^T of its own.  The solutions for all shifts and for
the columns of the light cone and w are refined to double-double together, kept by piece like the factors, and one small double-double system puts in the cone's own equations and takes the shifts out.
A step is judged by the residual of the whole system without the shifts, and repeated on it.

    log_chain.py solve STATE D M:N:UEND:U0[:BEND:CUT] ...  as log_colloc.py, with N such as 8x16+72, and [--dir=FOLDER]
    log_chain.py walk OUT D,D,... STATE.npz,... [--aim=1e-6] [--harm=12] [--fill=1] [--thin] [--cut=0.7] [--uend=1.2] [--order=6] [--dir=FOLDER]     down in D as log_colloc.py's, with M,
        N and the pieces set from the period (grids)
    log_chain.py check STATE_AT_D12 [--mutate=lnc]     the tangent against differences of the residual
    log_chain.py fine STATE_AT_D12 [--mutate=short]     the residual in quad-double (--fine of solve and walk)
    log_chain.py compare STATE D M:N:UEND:U0[:BEND:CUT] [--dir=FOLDER] [--plant=PIECE[+PIECE]] [--mutate=lnc|noshift]     the step against that of one dense matrix
--plant makes the blocks of those pieces singular by rank-one changes of the tangent; with --mutate=noshift that must fail; --mutate=lnc drops ln c at the cuts and must fail"""
import os
import sys
import time

import mpmath as mp
import multidouble as md
import numpy as np
import scipy.linalg

import log_colloc as lc
from log_colloc import DD, Factors, Log, Weak, bmm, binv, low, wide

BOUND = 1e-12                                                                                 # chosen: a pass leaves about 1e-16 / (1/condition of the worst block), so at least four digits a pass
SMALL, LEFT = 1e-2, 1.0                                                                       # error allowed to the small system, each sweep of `solve` gains at least that; largest change of a step by its last sweep


def move(a, *n): return DD(a.h.transpose(*n), a.l.transpose(*n))


def add(a, i, v): a[i] = a[i] + v


def side(a): return type(a[0])(*(np.hstack(v) for v in zip(*(q.p if isinstance(q, lc.QD) else (q.h, q.l) for q in a))))


def stack(*a): return DD(np.concatenate([v.h for v in a]), np.concatenate([v.l for v in a]))


class Pieces(Log):
    """the radius in pieces, 3x24@73+2x24@57+44@45: how many points each has and, after the @, its own M (or with a point its share
    of M, 24@0.8), not larger than that of the piece before.  The harmonics beyond it
    are 0 there.  At a cut to a smaller M the outer piece starts from the shared values without them, and for them the condition is that nothing comes in"""
    folder = mutate2 = plant = None

    def __init__(s, *a, **k):
        super().__init__(*a, dense=False, **k); u0, S, u = s.radii; s.loc = []; own = []
        for v in s.degrees.split("+"): v, _, m = v.partition("@"); m = s.M * float(m) if "." in m else int(m or s.M); own += [(round(m) + 1) // 2 * 2] * (int(v.split("x")[0]) if "x" in v else 1)
        s.own = own; assert own[0] == 2 * s.K and all(a >= b for a, b in zip(own, own[1:])), "M may only fall from the center out"
        if k.get("points"): return                                                                                                    # only to read a state there
        for k, (o, a, b, _) in zip(s.deg, s.parts):
            _, De, Ie, _ = lc.cheb(k); w = b - a; f = [1 / (S * w * (v + u0)) for v in u[o:o + k + 1]]; R = range(k + 1)
            s.loc.append((o, k, s.num([[u[o + i] * f[i] * De[i][j] for j in R] for i in R]), s.num([[f[i] * De[i][j] for j in R] for i in R]), s.num([[Ie[i][j] * w * S * (u[o + j] + u0) / 2 for j in R] for i in R])))

    def _deriv(s, f, w, first=None):
        """first: the values each piece starts from, where they are not those at the shared point"""
        r = s.arr(np.zeros(f.shape))
        for n, p in enumerate(s.loc): o, k = p[:2]; a = int(o > 0); r[:, o + a:o + k + 1] = s.on(f, n, first) @ p[w][a:].T
        return r
    def on(s, f, n, first): o, k = s.loc[n][:2]; return f[:, o:o + k + 1] if first is None or not n else side([first[:, n - 1:n], f[:, o + 1:o + k + 1]])
    def ddU(s, f): return s._deriv(f, 3)
    def delta(s, f): return s._deriv(f, 2)

    def sides(s, Y, Z, y, z):
        """at a shared point both equations are formed twice, with the derivatives of the piece that ends there and with those of the next one"""
        Y1, Z1 = (side([s.B[:, :c] @ v[:c, p[0]:p[0] + 1] for c, p in zip(s.own[1:], s.loc[1:])]) if s.own[-1] < s.own[0] else None for v in (y, z)); r = [(slice(None), s._deriv(Y, 2, Y1), s._deriv(Z, 2, Z1), s._deriv(Y, 3, Y1) * 2)]
        if len(s.loc) > 1: out = lambda f, w, q: side([s.on(f, n, q) @ s.loc[n][w][:1].T for n in range(1, len(s.loc))]); r.append((np.array([p[0] for p in s.loc[1:]]), out(Y, 2, Y1), out(Z, 2, Z1), out(Y, 3, Y1) * 2))
        return r

    def trim(s, x):
        """without the harmonics that a piece does not have"""
        h, l = x.h.copy(), x.l.copy()
        for n, c in enumerate(s.own): o, k = s.loc[n][:2]; [v[:s.nf].reshape(2, 2 * s.K, s.N + 1).__setitem__((slice(None), slice(c, None), slice(o + (o > 0), o + k + 1)), 0) for v in (h, l)]
        return DD(h, l)

    def join(s, x):
        """the combination k = (e u)^1/2 of the two equations at each shared point, a fixed matrix on the harmonic parts: (first + k second) is the equation of the
        slower characteristic, which comes from the light cone, and (first - k second) that of the other, which comes from the center"""
        y, z, l, w = s.unpack(x); h0, h = np.exp(l.h[0]), np.exp(s.C.h @ l.h)[:, None]; u = ((h0 * s.a0 + DD(h) * s.a1) * s.u).h; s.k = [DD((s.P.h * np.sqrt(s.e.h[0] * u[:, p[0]])) @ s.B.h) for p in s.loc[1:]]

    def mix(s, rows, y=None, z=None):
        """the rows at the shared points: the slower characteristic's equation from the outer piece alone, the other one from the inner piece alone; and y, z = 0 for the harmonics
        a piece does not have"""
        a, b = rows[0]
        for n, (k, p) in enumerate(zip(s.k, s.loc[1:]) if len(rows) > 1 else ()):
            i, j, c, d = slice(p[0], p[0] + 1), slice(n, n + 1), s.own[n], s.own[n + 1]; second = a[:c, i] - k[:c, :c] @ b[:c, i]; a[:d, i], b[:c, i] = rows[1][0][:d, j] + k[:d, :d] @ rows[1][1][:d, j], second
            if d < c: a[d:c, i] = y[d:c, i] + k[d:c, d:c] @ z[d:c, i] if y is not None else 0 * a[d:c, i]
        for n, c in enumerate(s.own):
            if c < 2 * s.K: o, k = s.loc[n][:2]; i = slice(o + 1, o + k + 1); a[c:, i], b[c:, i] = (y[c:, i], z[c:, i]) if y is not None else (0 * a[c:, i], 0 * b[c:, i])
        return a, b

    def integ(s, f):
        r = s.arr(np.zeros(f.shape))
        for o, k, _, _, I in s.loc: r[:, o + 1:o + k + 1] = f[:, o:o + k + 1] @ I[1:].T + r[:, o:o + 1]
        return r

    def inner(s, f):
        r = DD(np.zeros(f.shape))
        for (o, k, *_), (Li, L0) in zip(s.loc, s.Li): i = slice(o + (o > 0), o + k + 1); q = f[:, i] - L0 * r[:, o:o + 1] if o else f[:, i]; r[:, i] = bmm(Li, q[:, :, None])[:, :, 0]
        return r

    def fields(s, y, z, l):
        Y, Z, lam = s.B @ y, s.B @ z, s.C @ l[:, None]; h = lc.exp(lam); h0 = lc.exp(l[:1]); H = h0 * s.a0 + h * s.a1; rho = 1 / (1 + (h0 * s.b0 + h * s.b1) / H); u = H * s.u; Q = Y * Y + s.e * u * Z * Z; e1 = s.e1
        co, r2 = u * Q * e1 * 0.5 + (1 + 2 * e1), rho * e1 * 2; s.Li = []; s.ops = co, r2; co, r2 = low(co), low(r2)
        for o, k, d, _, _ in s.loc: a = int(o > 0); i = slice(o + a, o + k + 1); L = r2[:, i][:, :, None] * low(d)[a:]; s.Li.append((binv(L[:, :, a:] + co[:, i][:, :, None] * np.eye(k + 1 - a)), L[:, :, 0] if a else None))
        F = s.lsolve(Q * 0.5); A = 1 - e1 * u * F; E = F / A; g = s.integ(E * H / rho); return Y, Z, Q, s.Li, A, F, E, lc.exp(g), h, u, g, h0, H, rho

    def lines(s, w, Y, Z, Li, A, E, c, u, H, rho, sides, lt, ch, q):
        """for each piece the matrix of the lines [G, equation and new point; Y, Z at the piece's points, F and g at its first], the same for F and g at its last"""
        J = Chain(s, w); W, V = sides[0][4:6]; e = s.e; iA = 1 / (A * A); cEY, cEZ, cW, cV, AY, AZ, r2, Hr, t1, t2, t3 = c * Y, c * e * u * Z, c * W, c * V, A * Y, A * e * u * Z, (2 - w * lt) * rho, H / rho, c * rho / H * 2, c * E, c * e * u * E
        for n, ((o, k, d, du, I), (li, l0)) in enumerate(zip(s.loc, Li)):
            a = int(o > 0); i = slice(o + a, o + k + 1); al = slice(o, o + k + 1); m, kk = k + 1, k + 1 - a; cols = 2 * m + 2; G = s.G; one = DD(np.eye(m)[a:]); dF = DD(np.zeros((G, kk, cols))); on = float(a and s.mutate2 != "lnc")
            dF[:, :, a:m], dF[:, :, m + a:2 * m] = li * AY[:, i][:, None, :], li * AZ[:, i][:, None, :]
            if a: dF[:, :, -2] = -bmm(li, l0[:, :, None])[:, :, 0]
            dE = DD(np.zeros((G, m, cols))); dE[:, a:] = dF * iA[:, i][:, :, None]
            if a: dE[:, 0, -2] = iA[:, o]
            dg = bmm(I[a:][None] * Hr[:, al][:, None, :], dE); dg[:, :, -1] = dg[:, :, -1] + on; T = DD(np.zeros((G, 2 * kk, cols)))
            T[:, :kk], T[:, kk:] = -(cW[:, i][:, :, None] * dg) - cEZ[:, i][:, :, None] * dE[:, a:], -(cV[:, i][:, :, None] * dg) - cEY[:, i][:, :, None] * dE[:, a:]
            R = lambda f: f[:, i][:, :, None]; b1, b2, y, z, al_ = slice(0, kk), slice(kk, 2 * kk), slice(0, m), slice(m, 2 * m), slice(None); dn = R(r2) * d[a:]
            add(T, (al_, b1, y), dn + one); add(T, (al_, b2, z), dn + one * 2); add(T, (al_, b2, y), -(R(t1) * du[a:]) - R(t2) * one)
            add(T, (al_, b1, z), -(R(c) * (one * (1 + e) + R(rho) * d[a:] * e * (2 * q))) - R(t3) * one); nx = None
            if n + 1 < len(s.loc):                                                                                                    # the last point is shared: the other side of the derivative there
                j = o + k; row = -d[k]; f = (r2[:, j], -(c[:, j] * rho[:, j] * e * (2 * q))), (-(t1[:, j] / s.u[j:j + 1]), r2[:, j]); jump = DD(np.zeros((G, 2, cols))); nx = f, s.loc[n + 1][2][0], jump
                for x in (0, 1):
                    WV = sides[0][4 + x], sides[1][4 + x]; jump[:, x] = -(c[:, j] * (WV[1][:, n] - WV[0][:, j]))[:, None] * dg[:, -1]
                    for v, cc in enumerate((y, z)): add(jump, (al_, x, cc), f[x][v][:, None] * row)
            else: g0 = DD(np.zeros((G, m, cols))); g0[:, a:] = dg; g0.h[:, 0, -1] = on; J.last = bmm(DD(*(np.broadcast_to(v[:, o:], (G, 1, m)).copy() for v in (s.at1.h, s.at1.l))), g0) * ch[:, :, None]
            out = DD(np.zeros((G, 2, cols))); out[:, 0], out[:, 1] = dF[:, -1], dg[:, -1]; J.T.append(T); J.O.append(out); J.next.append(nx)
        return J

    def factors(s, J, rank): return Elim(J, max(8, rank - s.own[0] + s.own[-1]), s.folder, s.mutate2 != "noshift", s.plant or {})


class Chain:
    """the tangent in pieces, on arrays [Y or Z, harmonic part, point, column]"""

    def __init__(s, sys, w): s.s, s.w = sys, w; s.T, s.O, s.next, s.extra = [], [], [], []; s.cols = DD(np.zeros((sys.nf, sys.L + 1))); s.end = DD(np.zeros((sys.L + 1, sys.L + 1)))

    def at(s, X, i): q = s.s; return X.reshape(2, 2 * q.K, q.N + 1, -1)[:, :, i]

    def new(s, n): o, k = s.s.loc[n][:2]; return slice(o + (o > 0), o + k + 1)

    def on(s, P):
        """-> [line, Y or Z and point, column]"""
        q = s.s; _, k, m, c = P.shape; return wide(q.B, move(P, 1, 0, 2, 3).reshape(k, 2 * m * c)).reshape(q.G, 2 * m, c)

    def start(s, P, n):
        """the unknowns P at a shared point as piece n starts from them"""
        if s.s.own[n] == s.s.own[n - 1]: return P
        h, l = P.h.copy(), P.l.copy(); h[:, s.s.own[n]:] = l[:, s.s.own[n]:] = 0; return DD(h, l)

    def span(s, X, n):
        """X on piece n with the point it shares with the piece before"""
        v = X.get(n)
        if not n: return v
        u = s.start(X.get(n - 1)[:, :, -1:], n); return DD(np.concatenate([u.h, v.h], 2), np.concatenate([u.l, v.l], 2))

    def flat(s, n, V): return V[:, :s.s.own[n]].reshape(-1, V.shape[3])

    def pad(s, n, x):
        r = np.zeros((2, 2 * s.s.K, len(x) // (2 * s.s.own[n]), x.shape[1])); r[:, :s.s.own[n]] = x.reshape(2, s.s.own[n], -1, x.shape[1]); return r

    def piece(s, n, X, z):
        """piece n of the tangent on X, without the cone's columns, and F, g at its last point; z: F, g at its first"""
        q = s.s; o, k = q.loc[n][:2]; a = int(o > 0); P = s.span(X, n); c = P.shape[3]; kk = k + 1 - a; K2 = 2 * q.K; L = s.on(P); L = DD(np.concatenate([L.h, z.h], 1), np.concatenate([L.l, z.l], 1)); r, out = bmm(s.T[n], L), bmm(s.O[n], L); C = q.own[n]
        r = wide(q.P, r.reshape(q.G, 2 * kk * c)) + wide(q.Dt, move(P[:, :, a:], 1, 0, 2, 3).reshape(K2, 2 * kk * c)) * s.w; r = move(r.reshape(K2, 2, kk, c), 1, 0, 2, 3)
        if s.next[n]:                                                                                                                 # the jump of the derivatives, then the two characteristics
            co, d, jump = s.next[n]; m = len(d.h); E = P[:, :, -1:]; N, M = X.get(n + 1), s.start(E, n + 1); N = DD(np.concatenate([M.h, N.h], 2), np.concatenate([M.l, N.l], 2)); v = s.on((d[None] @ move(N, 2, 0, 1, 3).reshape(m, 2 * K2 * c)).reshape(2, K2, 1, c)); t = bmm(jump, L)
            for x in (0, 1): t[:, x] = t[:, x] + co[x][0][:, None] * v[:, 0] + co[x][1][:, None] * v[:, 1]
            t = (q.P @ t.reshape(q.G, 2 * c)).reshape(K2, 2, c); R = q.own[n + 1]; K = q.k[n]; r1, r2 = r[0, :, -1], r[1, :, -1]; second = r1[:C] - K[:C, :C] @ r2[:C]; r[0, :R, -1] = r1[:R] + t[:R, 0] + K[:R, :R] @ (r2[:R] + t[:R, 1]); r[1, :C, -1] = second
            if R < C: r[0, R:C, -1] = E[0, R:C, 0] + K[R:C, R:C] @ E[1, R:C, 0]
        if C < K2: r[:, C:] = P[:, C:, a:]
        for i, u, v in s.extra:
            if i == n: r[:, :C] = r[:, :C] + (DD(u[:, None]) @ (DD(v[None]) @ s.flat(n, P[:, :, a:]))).reshape(2, C, kk, c)
        return r, out

    def low(s, X, c):
        """the cone's own equations and the phase condition on X, c columns"""
        q = s.s; z = DD(np.zeros((q.G, 2, c)))
        for n in range(len(q.loc)):
            P = s.span(X, n); L = s.on(P); L = DD(np.concatenate([L.h, z.h], 1), np.concatenate([L.l, z.l], 1)); z = bmm(s.O[n], L)
            if n == 0: phase = P[0, 1:2, 0]
        return stack(q.PC @ bmm(s.last, L)[:, 0], phase)

    def __matmul__(s, X):
        q = s.s; c = X.shape[1]; x, b = Whole(s, X[:q.nf]), X[q.nf:]; z = DD(np.zeros((q.G, 2, c))); r = DD(np.zeros((2, 2 * q.K, q.N + 1, c)))
        for n in range(len(q.loc)): r[:, :, s.new(n)], z = s.piece(n, x, z)
        return stack(r.reshape(q.nf, -1) + s.cols @ b, s.low(x, c) + s.end @ b)

    def dense(s): n = s.s.size + 1; E = np.eye(n); return np.hstack([(s @ DD(E[:, i:i + 256])).h for i in range(0, n, 256)])


def blocks(q, T, R, C):
    """[line, row, column] of numbers on the lines -> their Galerkin matrix [harmonic part < R, row, harmonic part < C, column], float64"""
    (G, r, c), m = T.shape, (R + C) // 2; f, g = ((F.h[:m] @ T.reshape(G, r * c)).reshape(m, r, c) for F in (q.FC, q.FS)); i, j = np.arange(R // 2)[:, None], np.arange(C // 2); p, d = i + j + 1, i - j; sg = np.sign(d)[:, :, None, None]; cp, cd, sp, sd = f[p], f[np.abs(d)], g[p], g[np.abs(d)] * sg
    A = np.empty((R, r, C, c))
    for (u, v), b in {(0, 0): cd + cp, (1, 0): -(sp + sd), (0, 1): sd - sp, (1, 1): cd - cp}.items(): A[u::2, :, v::2] = b.transpose(0, 2, 1, 3)
    return A


class Store:
    """arrays by name, in memory or in files of the folder"""

    def __init__(s, folder): s.d, s.f, s.size = {}, folder, {}; folder and os.makedirs(folder, exist_ok=True)

    def put(s, name, *a):
        s.size[name] = sum(v.nbytes for v in a); s.d[name] = len(a) if s.f else a
        for i, v in enumerate(a if s.f else ()): np.save(f"{s.f}/{name}_{i}.npy", v)

    def get(s, name): return s.d[name] if not s.f else [np.load(f"{s.f}/{name}_{i}.npy") for i in range(s.d[name])]

    def GB(s, first): return sum(v for k, v in s.size.items() if k[0] in first) / 1e9


class Whole:
    """columns on all points in one array [unknown, column], read by piece as [Y or Z, harmonic part, point, column]"""

    def __init__(s, J, X): s.J, s.X = J, X
    def get(s, n): return s.J.at(s.X, s.J.new(n))


class Cols:
    """the same, kept by piece in a store; from files, only the last three pieces read are in memory"""

    def __init__(s, st, name): s.st, s.name, s.near = st, name, {}
    def put(s, n, v): s.near.pop(n, None); s.st.put(f"{s.name}{n}", v.h, v.l)

    def get(s, n):
        if not s.st.f: return DD(*s.st.get(f"{s.name}{n}"))
        if n not in s.near:
            while len(s.near) > 2: del s.near[min(s.near)]
            s.near[n] = DD(*s.st.get(f"{s.name}{n}"))
        return s.near[n]


def by_rows(f, S): return np.concatenate([f(S[i:i + 512]) for i in range(0, len(S), 512)])


class Elim:
    """the factors of a Chain plus the shifts, and the solution of the whole system.  A block is factored in place, as its transpose"""

    def __init__(s, J, rank, folder=None, shift=True, plant={}):
        q = s.q = J.s; s.J = J; s.st, s.mem = Store(folder), Store(None); s.H, s.Nc, s.sh, s.cond, s.plant, s.planted = [], [], [], [], plant, {}; t0 = time.time(); g = np.random.default_rng(0); lu_s = 0.0; E = len(q.loc)
        for n in range(E):
            last = n + 1 == E; sh = None; was = None; nr = rank if last else 8
            while True:
                S, r, Cy = s.block(n); ne = len(S); S *= r[:, None]; t = time.time()
                if (last or was is not None) and (shift or last):
                    u, v = g.normal(size=(ne, min(nr, ne))) / ne ** 0.5, g.normal(size=(min(nr, ne), ne)) / ne ** 0.5; sh = u / r[:, None], v
                    for i in range(0, ne, 512): S[i:i + 512] += u[i:i + 512] @ v
                one = by_rows(lambda a: np.abs(a).sum(1), S).max(); lu = scipy.linalg.lu_factor(S.T, overwrite_a=True, check_finite=False); rc = float(scipy.linalg.lapack.dgecon(lu[0], one)[0]); lu_s += time.time() - t; was = rc if was is None else was
                if rc >= BOUND or not shift or nr >= ne: break
                nr *= 2 if sh else 1
            s.sh.append(sh); s.cond.append((was, rc)); s.st.put(f"S{n}", lu[0], lu[1], r, *Cy); del S
            if last: break
            C, R = q.own[n:n + 2]; N1, N2 = (np.concatenate([blocks(q, v.h[:, None, None], R, R)[:, 0, :, 0] for v in f], 1) for f in J.next[n][0]); Nc = N1 + q.k[n].h[:R, :R] @ N2; s.Nc.append(Nc)
            i = np.arange(R); e = np.zeros((2 * C, ne // (2 * C), R)); e[i, -1, i] = 1; W = scipy.linalg.lu_solve(lu, e.reshape(ne, R) * r[:, None], trans=1, check_finite=False); s.st.put(f"W{n}", W); z = s.out(n, W, s.back(n, W)); s.H.append((z[0] @ Nc, z[1] @ Nc))
        del lu; print(f"  blocks, 1/condition (bound {BOUND:.0e}): " + ", ".join(f"{n}: {a:.0e}" + (f" with a shift of {len(v[1])}" if v and a == b else f" -> {b:.0e} with a shift of {len(v[1])}" if v else "") for n, ((a, b), v) in enumerate(zip(s.cond, s.sh))), flush=True)
        t1 = time.time(); s.V = [n for n, v in enumerate(s.sh) if v]; w = [len(s.sh[n][1]) for n in s.V]; s.r = nr = sum(w); m = nr + q.L + 1; first = dict(zip(s.V, np.cumsum([0] + w)))

        def rhs(n):
            c = J.flat(n, J.at(J.cols, J.new(n))); B = DD(np.zeros((len(c.h), m))); B[:, nr:] = c
            if n in first: u = s.sh[n][0]; B.h[:, first[n]:first[n] + u.shape[1]] = u
            return B
        s.X = Cols(s.st, "X"); passes, now = s.refine(rhs, s.X, m); C = DD(np.zeros((m, m))); v = s.dot(s.X, m); lo = J.low(s.X, m); C[:nr, :nr], C[:nr, nr:], C[nr:, :nr], C[nr:, nr:] = np.eye(nr) - v[:, :nr], v[:, nr:], lo[:, :nr], J.end - lo[:, nr:]; s.C = C
        sv = np.linalg.svd(C.h / np.abs(C.h).max(1)[:, None], compute_uv=False); cn, bound = sv[0] / sv[-1], SMALL / max(now, m * 1e-32)
        s.info = s.base = f"factors {t1 - t0:.1f} s (LU {lu_s:.1f}), {s.st.GB('SW'):.2f} GB and {s.st.GB('X'):.2f} of columns, {passes} passes to {now:.0e} in {time.time() - t1:.1f} s, small system {m} with condition {cn:.0e} (bound {bound:.0e})"
        if not cn < bound: raise Weak(f"the small system has condition {cn:.0e}, above {bound:.0e}")

    def block(s, n):
        """piece n's own block after the pieces inside it are eliminated, the powers of two that scale its rows, and what F, g, Y and Z at its first point put into it"""
        q, J = s.q, s.J; o, k = q.loc[n][:2]; C = q.own[n]; a = int(o > 0); m, kk = k + 1, k + 1 - a; ne = 2 * C * kk; T = J.T[n].h; S = np.empty((2, C, kk, 2, C, kk)); last = n + 1 == len(q.loc); D = J.w.h[0] * q.Dt.h[:C, :C]; Cy = []
        for x in (0, 1):
            for b in (0, 1): S[x, :, :, b] = blocks(q, T[:, x * kk:(x + 1) * kk, b * m + a:(b + 1) * m], C, C)
            for i in range(kk): S[x, :, i, x, :, i] += D
        S = S.reshape(ne, ne)
        if last: s.mixed(n, S)
        else:                                                                                                                         # the outer piece starts from its own harmonics of the shared values
            co, d, jump = J.next[n]; R = q.own[n + 1]; t = np.stack([np.stack([blocks(q, jump.h[:, x:x + 1, b * m + a:(b + 1) * m], R, C)[:, 0] for b in (0, 1)], 1) for x in (0, 1)])
            for x in (0, 1):
                for b in (0, 1): t[x, :, b, :R, -1] += blocks(q, co[x][b].h[:, None, None], R, R)[:, 0, :, 0] * d.h[0]
            s.mixed(n, S, t.reshape(2, R, ne))
            if R < C: i = np.arange(R, C); A = S.reshape(2, C, kk, 2, C, kk); A[0, i, -1, 0, i, -1] = 1; A[0, R:, -1, 1, R:, -1] = q.k[n].h[R:C, R:C]
        if a:                                                                                                                         # z = -H (d . x) depends on these unknowns too
            Cy = [np.stack([np.concatenate([blocks(q, T[:, x * kk:(x + 1) * kk, b * m:b * m + 1], C, C)[..., 0] for b in (0, 1)], 2) for x in (0, 1)]).reshape(ne, 2 * C)]; s.mixed(n, Cy[0], None if last else np.stack([np.concatenate([blocks(q, jump.h[:, x:x + 1, b * m:b * m + 1], R, C)[:, 0, :, 0] for b in (0, 1)], 1) for x in (0, 1)]))
            Hy, Hq = s.H[-1]; z = Cy[0] @ Hy + s.up(n, Hq); d = J.next[n - 1][1].h[1:]
            for i in range(kk): S.reshape(ne, 2 * C, kk)[:, :, i] -= z * d[i]
        if n in s.plant:
            if n not in s.planted: s.planted[n] = -(S @ s.plant[n]); J.extra.append((n, s.planted[n], s.plant[n]))
            S += np.outer(s.planted[n], s.plant[n])
        return S, 2.0 ** -np.round(np.log2(by_rows(lambda a: np.abs(a).max(1), S))), Cy

    def mixed(s, n, A, jump=0):
        """the rows A of piece n, made with its own derivatives, with the two characteristics at its last point; jump: what the other derivatives add, [equation, harmonic part, column]"""
        if n + 1 < len(s.q.loc): C, R = s.q.own[n:n + 2]; a = A.reshape(2, C, -1, A.shape[1]); r1, r2 = a[0, :, -1].copy(), a[1, :, -1].copy(); K = s.q.k[n].h; t = np.stack([r1[:R], r2[:R]]) + jump; a[0, :R, -1], a[0, R:, -1], a[1, :, -1] = t[0] + K[:R, :R] @ t[1], 0, r1 - K[:C, :C] @ r2
        return A

    def up(s, n, z):
        """the rows of piece n that F and g at its first point make"""
        q = s.q; c = z.shape[2]; on = lambda T, R: np.ascontiguousarray((q.P.h[:R] @ (T.h[:, :, -2:] @ z).reshape(q.G, -1)).reshape(R, 2, -1, c).transpose(1, 0, 2, 3)); return s.mixed(n, on(s.J.T[n], q.own[n]).reshape(-1, c), on(s.J.next[n][2], q.own[n + 1])[:, :, 0] if s.J.next[n] else 0)

    def cut(s, n, x):
        """d . x: what the unknowns of piece n + 1 put into the equations at the cut, on the harmonic parts"""
        d = s.J.next[n][1].h[1:]; return np.tensordot(d, x.reshape(2 * s.q.own[n + 1], len(d), -1), (0, 1))

    def back(s, n, x):
        """the change of z at the start of piece n that its own unknowns x cause through the equations at the cut"""
        if not n: return None
        v = s.cut(n - 1, x); Hy, Hq = s.H[n - 1]; return -(Hy @ v), -(Hq @ v)

    def out(s, n, x, z):
        """z at the end of piece n: Y and Z on the harmonic parts of the next piece, F and g on the lines"""
        q = s.q; o, k = q.loc[n][:2]; a = int(o > 0); m = k + 1; kk = m - a; c = x.shape[1]; C, R = q.own[n:n + 2]; x = x.reshape(2, C, kk, c); L = (q.B.h[:, :C] @ x.transpose(1, 0, 2, 3).reshape(C, -1)).reshape(q.G, 2, kk, c); O = s.J.O[n].h; r = O[:, :, a:m] @ L[:, 0] + O[:, :, m + a:2 * m] @ L[:, 1]
        return x[:, :R, -1].reshape(2 * R, c), r + O[:, :, -2:] @ z[1] if z else r

    def refine(s, rhs, X, c):
        """X = (tangent + shifts)^-1 rhs without the cone's columns: passes from the center out and back, the residual in double-double.  Each pass reads the factors once"""
        J, q, E, last = s.J, s.q, len(s.q.loc), 1.0
        for p in range(12):
            z = DD(np.zeros((q.G, 2, c))); zf = None
            for n in range(E):
                R = rhs(n)
                if p:
                    r, z = J.piece(n, X, z); R = R - J.flat(n, r)
                    if s.sh[n]: u, v = s.sh[n]; R = R - DD(u) @ (DD(v) @ J.flat(n, X.get(n)))
                lu, piv, sc, *Cy = s.st.get(f"S{n}"); f = R.h
                if n: f = f - Cy[0] @ zf[0] - s.up(n, zf[1])
                x = scipy.linalg.lu_solve((lu, piv), f * sc[:, None], trans=1, check_finite=False); s.st.put(f"d{n}", x)
                if n + 1 < E: b = s.back(n, x); zf = s.out(n, x, (zf[0] + b[0], zf[1] + b[1]) if n else None)
            size, step, y = np.full(c, 1e-300), np.zeros(c), None
            for n in range(E - 1, -1, -1):
                x, = s.st.get(f"d{n}")
                if n + 1 < E: x = x - s.st.get(f"W{n}")[0] @ (s.Nc[n] @ s.cut(n, y))
                y = x; d = J.pad(n, x); V = X.get(n) + d if p else DD(d); X.put(n, V); size, step = np.maximum(size, np.abs(V.h).max((0, 1, 2))), np.maximum(step, np.abs(x).max(0))
            now = (step / size).max(); left = now * now / last if p else 1.0                                                          # the next correction, were there one
            if left < 1e-28 or p and not now < 0.1 * last: break
            last = now
        if not left < 1e-22: raise Weak(f"refinement stalls at {now:.0e} after {p + 1} passes")
        return p + 1, left

    def dot(s, X, c):
        """V^T X"""
        r = [DD(s.sh[n][1]) @ s.J.flat(n, X.get(n)) for n in s.V]; return stack(*r) if r else DD(np.zeros((0, c)))

    def once(s, f):
        """the whole system's solution through the shifts and the small system"""
        J, q = s.J, s.q; nf = q.nf; F = Whole(J, f[:nf, None]); x = Cols(s.mem, "x"); s.refine(lambda n: J.flat(n, F.get(n)), x, 1); b = stack(s.dot(x, 1), f[nf:, None] - J.low(x, 1))[:, 0]; t = DD(*md.dd_solve(s.C.h, s.C.l, b.h, b.l)[:2]); t = t * float(q.mutate2 != "nosmall"); e = t[s.r:]; w = stack(t[:s.r], -e)[:, None]; r = DD(np.zeros((2, 2 * s.q.K, s.q.N + 1, 1)))
        for n in range(len(s.q.loc)): v = x.get(n); r[:, :, J.new(n)] = v + (s.X.get(n).reshape(-1, len(w.h)) @ w).reshape(*v.shape)
        return stack(r.reshape(-1), e)

    def solve(s, f):
        """`once`, repeated on what is left of the right side until that changes the step by less than 1e-4.  The residual alone does not judge a step: along a singular
        value of 1e-28 (solution 6 at D 11) the smallest residual is a large error"""
        x = s.once(f); last = np.inf
        for n in range(6):
            r = f - (s.J @ x[:, None])[:, 0]; d = s.once(r); s.left = d.max() / x.max()
            if s.left < 0.5 * last: x = x + d
            if s.left < 1e-4 or not s.left < 0.5 * last: break
            last = s.left
        s.info = f"{s.base}, residual of the whole system {r.max() / f.max():.0e}, the last of {n + 1} sweeps changed the step by {s.left:.0e}"
        if not s.left < LEFT: raise Weak(f"the last sweep over the whole system still changes the step by {s.left:.0e}")
        return x


def grids(kw):
    """the walk's grid: M = harm periods, and N points so that a piece inside has 24 to 28 and the one at the cone 17 + 4.8 for each period and unit of ln(U + u0): fitted at
    D 7.5, M 57, where 52 over 0.4..1.3, 40 over 0.6..1.3 and 32 over 0.7..1.2 were within 5e-10; the second factor, 3.65 for the pieces inside, is 28 points in 3x28+52.
    The harmonics beyond a tenth of the largest top harmonic end at 0.84, 0.72, 0.65 and 0.55 of M where s is 0.15, 0.3, 0.45 and more of its range (solution 4, D 6); --thin gives
    each piece a little more than its inner end needs, 0.58 + 0.42 exp(-t / 0.28) of M.  Do not use it: at D 12 one drop from M 45 to 41 moves the period by 1e-5"""
    cut = float(kw.setdefault("cut", "0.7")); kw.setdefault("uend", "1.2"); fill, harm = float(kw.get("fill", 1)), float(kw.get("harm", 12)); wide = lambda u0, ue: (4.8 * np.log((float(ue) + float(u0)) / (cut + float(u0))), 3.65 * np.log1p(cut / float(u0)))

    def grid(P, u0, ue): a, b = wide(u0, ue); N = round(17 + fill * P * (a + b)); return 4 * round(harm * P / 4) + 1, N, max(12, round(N / 12))

    def layout(N, u0, ue):
        a, b = wide(u0, ue); c = round(17 + (N - 17) * a / (a + b)); q = max(1, round((N - c) / 26)); v = [(N - c) // q + (i < (N - c) % q) for i in range(q)] + [c]; part = np.log1p(cut / float(u0)) / q / np.log1p(float(ue) / float(u0))
        return "+".join(str(n) + (f"@{0.58 + 0.42 * np.exp(-i * part / 0.28):.3f}" if i and "thin" in kw else "") for i, n in enumerate(v))
    kw["grid"], kw["layout"] = grid, layout


def check(path, mutate):
    """the tangent in pieces against central differences, M 9, also with fewer harmonics in the outer pieces; --mutate=lnc must fail"""
    good = True
    for spec in ("3x5+6", "2x5+5@7+6@5"):
        s = Pieces("12", 9, spec, "1.3", "0.08", "n1"); x = lc.start(s, path); s.bends(np.r_[0.02, 0.3, -0.2, 0.1, np.zeros(s.L - 4)]); s.join(x); s.mutate2 = mutate; J = s.res(x, True)[1]; v = np.random.default_rng(0).normal(size=s.size + 1); eps = 1e-9
        d = (s.res(x + DD(v) * eps) - s.res(x - DD(v) * eps)) * (0.5 / eps) - (J @ DD(v[:, None]))[:, 0]; ok = d.max() < 1e-9; print(f"{'ok  ' if ok else 'FAIL'} tangent against central differences, {spec}: largest difference {d.max():.1e}"); good &= ok
    return good


def fine(path, mutate):
    """the residual in quad-double, M 9: a change of the state by 1e-40 must come through as the tangent says; --mutate=short drops the state's last two parts and must fail"""
    a = "12", 9, "3x5+6", "1.3", "0.08", "n1"; s, q = Pieces(*a), Pieces(*a, num=lc.qd); x = lc.start(s, path); s.join(x); q.bends(s.gam); q.k = [lc.quad(k) for k in s.k]; f, J = s.res(x, True); X = lc.quad(x); F = q.res(X)
    v = np.random.default_rng(0).normal(size=s.size + 1); Y = X + lc.quad(v) * 1e-40; Y = lc.quad(low(Y)) if mutate == "short" else Y; d = ((q.res(Y) - F) * 1e40).low() - (J @ DD(v[:, None]))[:, 0]; e = (low(F) - f).max()
    ok = d.max() < 1e-9 and e < 1e-27; print(f"{'ok  ' if ok else 'FAIL'} quad-double residual: it is {e:.0e} from the double-double one; a change by 1e-40 against the tangent {d.max():.1e}"); return ok


def compare(path, D, spec, kw):
    """the step by elimination against the step from one dense matrix, which is the same tangent applied to all unit vectors"""
    M, N, ue, u0, bend, cut = (spec.split(":") + ["n1", None][spec.count(":") - 3:])[:6]; s = Pieces(D, int(M), N, ue, u0, bend, cut=cut); x = s.trim(lc.start(s, path)); s.join(x); s.folder, s.mutate2 = kw.get("dir"), kw.get("mutate"); rank = 2 * s.K + 30; g = np.random.default_rng(3); s.plant = {}; t = time.time(); f, J = s.res(x, True); t0 = time.time() - t; t = time.time()
    for n in map(int, kw["plant"].split("+") if "plant" in kw else ()): v = g.normal(size=2 * s.own[n] * len(range(s.N + 1)[J.new(n)])); s.plant[n] = v / np.linalg.norm(v)
    try: F1 = s.factors(J, rank); d1 = F1.solve(-f); print(f"pieces: tangent {t0:.1f} s, {time.time() - t:.1f} s: {F1.info}", flush=True)
    except Weak as e: print("FAIL: STOPPED,", e); return False
    if s.mutate2 == "lnc": s.mutate2 = None; J = s.res(x, True)[1]
    t = time.time(); F = Factors(J, rank + 10 * len(s.plant)); d = F.solve(-f); r = (d1 - d).max() / d.max(); ok = r < 1e-9; print(f"dense {time.time() - t:.1f} s: {F.info}, residual of the whole system {(J @ d[:, None] + f[:, None]).max() / f.max():.0e}\n{'ok  ' if ok else 'FAIL'} step {d.max():.3e}, dw {d.h[-1]:.6e} and {d1.h[-1]:.6e}, largest difference over the step {r:.1e}"); return ok


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[:1] == ["check"]: sys.exit(not check(a[1], kw.get("mutate")))
    if a[:1] == ["fine"]: sys.exit(not fine(a[1], kw.get("mutate")))
    if a[:1] == ["compare"]: sys.exit(not compare(a[1], a[2], a[3], kw))
    Pieces.folder = kw.get("dir"); kw["make"] = Pieces
    if a[:1] == ["solve"]: first = a[1].split(","); sys.exit(lc.solve(a[2], a[3:], first if len(first) > 1 else first[0], kw.get("out"), kw))
    if a[:1] == ["walk"]: grids(kw); kw.setdefault("aim", "1e-6"); sys.exit(lc.walk(a[1], a[2].split(","), a[3].split(","), None, None, kw))
    sys.exit(__doc__)
