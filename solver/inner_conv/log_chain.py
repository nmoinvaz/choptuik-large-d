#!/usr/bin/env python3
"""log_chain.py: log_colloc.py's Newton step with the radius in pieces, eliminated from the center to the light cone (#1326).

On each line of theta F and g = ln c are integrated from the center, so a piece needs only their values at its first point.  What enters a piece from inside is
z = (Y, Z at the shared point; F, g there), what enters from outside is the slower characteristic's equation at the shared point.  For each piece the factors
of one dense block S_e and W_e = S_e^-1 (that equation) are kept, in files when a folder is given: a pass reads the first once and the second once.
A block whose condition estimate is below BOUND, and always the one that holds the cone, gets a random shift U_e V_e^T of its own.  The solutions for all shifts and for
the columns of the light cone and w are refined to double-double together, and one small double-double system puts in the cone's own equations and takes the shifts out.
A step is judged by the residual of the whole system without the shifts.

    log_chain.py solve STATE D M:N:UEND:U0[:BEND:CUT] ...  as log_colloc.py, with N such as 8x16+72, and [--dir=FOLDER]
    log_chain.py compare STATE D M:N:UEND:U0[:BEND:CUT] [--dir=FOLDER] [--plant=PIECE[+PIECE]] [--mutate=lnc|noshift]     the step against log_colloc.py's
--plant makes the blocks of those pieces singular by rank-one changes of the tangent; with --mutate=noshift that must fail; --mutate=lnc drops ln c at the cuts and must fail"""
import os
import sys
import time

import mpmath as mp
import multidouble as md
import numpy as np
import scipy.linalg

import log_colloc as lc
from log_colloc import DD, Factors, Log, Weak, bmm, binv, dd, wide

BOUND = 1e-10                                                                                 # least reciprocal condition of a block: float64's 1e-16 over it is what a pass leaves, six digits a pass
FULL = 1e-6                                                                                   # largest residual of the whole system over the right side, and error allowed to the small system


def move(a, *n): return DD(a.h.transpose(*n), a.l.transpose(*n))


def add(a, i, v): a[i] = a[i] + v


def stack(*a): return DD(np.concatenate([v.h for v in a]), np.concatenate([v.l for v in a]))


class Pieces(Log):
    folder = mutate2 = plant = None

    def __init__(s, *a, **k):
        super().__init__(*a, dense=False, **k); u0, S, u = s.radii; s.loc = []
        for k, (o, a, b, _) in zip(s.deg, s.parts):
            _, De, Ie, _ = lc.cheb(k); w = b - a; f = [1 / (S * w * (v + u0)) for v in u[o:o + k + 1]]; R = range(k + 1)
            s.loc.append((o, k, dd([[u[o + i] * f[i] * De[i][j] for j in R] for i in R]), dd([[f[i] * De[i][j] for j in R] for i in R]), dd([[Ie[i][j] * w * S * (u[o + j] + u0) / 2 for j in R] for i in R])))

    def _deriv(s, f, w):
        r = DD(np.zeros(f.shape))
        for p in s.loc: o, k = p[:2]; a = int(o > 0); r[:, o + a:o + k + 1] = f[:, o:o + k + 1] @ p[w][a:].T
        return r
    def ddU(s, f): return s._deriv(f, 3)
    def delta(s, f): return s._deriv(f, 2)

    def other(s, f):
        r = DD(np.zeros(f.shape))
        for (o, k, d, *_), (o1, k1, d1, *_) in zip(s.loc, s.loc[1:]): r[:, o1:o1 + 1] = f[:, o1:o1 + k1 + 1] @ d1[:1].T - f[:, o:o + k + 1] @ d[k:].T
        return r

    def integ(s, f):
        r = DD(np.zeros(f.shape))
        for o, k, _, _, I in s.loc: r[:, o + 1:o + k + 1] = f[:, o:o + k + 1] @ I[1:].T + r[:, o:o + 1]
        return r

    def lsolve(s, f):
        r = DD(np.zeros(f.shape))
        for (o, k, *_), (Li, L0) in zip(s.loc, s.Li): i = slice(o + (o > 0), o + k + 1); q = f[:, i] - L0 * r[:, o:o + 1] if o else f[:, i]; r[:, i] = bmm(Li, q[:, :, None])[:, :, 0]
        return r

    def fields(s, y, z, l):
        Y, Z, lam = s.B @ y, s.B @ z, s.C @ l[:, None]; h = lc.exp(lam); h0 = lc.exp(l[:1]); H = h0 * s.a0 + h * s.a1; rho = 1 / (1 + (h0 * s.b0 + h * s.b1) / H); u = H * s.u; Q = Y * Y + s.e * u * Z * Z; e1 = s.e1
        co, r2 = u * Q * e1 * 0.5 + (1 + 2 * e1), rho * e1 * 2; s.Li = []
        for o, k, d, _, _ in s.loc: a = int(o > 0); i = slice(o + a, o + k + 1); L = r2[:, i][:, :, None] * d[a:]; s.Li.append((binv(L[:, :, a:] + co[:, i][:, :, None] * np.eye(k + 1 - a)), L[:, :, 0] if a else None))
        F = s.lsolve(Q * 0.5); A = 1 - e1 * u * F; E = F / A; g = s.integ(E * H / rho); return Y, Z, Q, s.Li, A, F, E, lc.exp(g), h, u, g, h0, H, rho

    def lines(s, w, Y, Z, Li, A, E, c, u, H, rho, W, V, lt, ch, q):
        """for each piece the matrix of the lines [G, equation and new point; Y, Z at the piece's points, F and g at its first], the same for F and g at its last"""
        J = Chain(s, w); e = s.e; iA = 1 / (A * A); cEY, cEZ, cW, cV, AY, AZ, r2, Hr, t1, t2, t3 = c * Y, c * e * u * Z, c * W, c * V, A * Y, A * e * u * Z, (2 - w * lt) * rho, H / rho, c * rho / H * 2, c * E, c * e * u * E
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
                D1 = s.loc[n + 1][2][0]; row = -d[k]; row[k:] = row[k:] + D1[:1]; at, ka = s.at[:, o + k], s.kap[:, o + k]; f = (at, at * ka), (at / ka, at); nx = f, D1[1:]
                for x in (0, 1):
                    for v, cc in enumerate((y, z)): add(T, (al_, (x + 1) * kk - 1, cc), f[x][v][:, None] * row)
            else: g0 = DD(np.zeros((G, m, cols))); g0[:, a:] = dg; g0.h[:, 0, -1] = on; J.last = bmm(DD(*(np.broadcast_to(v[:, o:], (G, 1, m)).copy() for v in (s.at1.h, s.at1.l))), g0) * ch[:, :, None]
            out = DD(np.zeros((G, 2, cols))); out[:, 0], out[:, 1] = dF[:, -1], dg[:, -1]; J.T.append(T); J.O.append(out); J.next.append(nx)
        return J

    def factors(s, J, rank): return Elim(J, rank, s.folder, s.mutate2 != "noshift", s.plant or {})


class Chain:
    """the tangent in pieces, on arrays [Y or Z, harmonic part, point, column]"""

    def __init__(s, sys, w): s.s, s.w = sys, w; s.T, s.O, s.next, s.extra = [], [], [], []; s.cols = DD(np.zeros((sys.nf, sys.L + 1))); s.end = DD(np.zeros((sys.L + 1, sys.L + 1)))

    def at(s, X, i): q = s.s; return X.reshape(2, 2 * q.K, q.N + 1, -1)[:, :, i]

    def new(s, n): o, k = s.s.loc[n][:2]; return slice(o + (o > 0), o + k + 1)

    def on(s, P):
        """-> [line, Y or Z and point, column]"""
        q = s.s; _, k, m, c = P.shape; return wide(q.B, move(P, 1, 0, 2, 3).reshape(k, 2 * m * c)).reshape(q.G, 2 * m, c)

    def piece(s, n, X, z):
        """piece n of the tangent on X, without the cone's columns, and F, g at its last point; z: F, g at its first"""
        q = s.s; o, k = q.loc[n][:2]; a = int(o > 0); P = s.at(X, slice(o, o + k + 1)); c = P.shape[3]; kk = k + 1 - a; K2 = 2 * q.K; f = np.s_[:]; L = s.on(P); L = DD(np.concatenate([L.h, z.h], 1), np.concatenate([L.l, z.l], 1)); r, out = bmm(s.T[n], L), bmm(s.O[n], L)
        if s.next[n]:
            co, d = s.next[n]; m = len(d.h); N = s.at(X, slice(o + k + 1, o + k + 1 + m)); v = s.on((d[None] @ move(N, 2, 0, 1, 3).reshape(m, 2 * K2 * c)).reshape(2, K2, 1, c))
            for x in (0, 1): add(r, (f, (x + 1) * kk - 1), co[x][0][:, None] * v[:, 0] + co[x][1][:, None] * v[:, 1])
        r = wide(q.P, r.reshape(q.G, 2 * kk * c)) + wide(q.Dt, move(P[:, :, a:], 1, 0, 2, 3).reshape(K2, 2 * kk * c)) * s.w; r = move(r.reshape(K2, 2, kk, c), 1, 0, 2, 3)
        for i, u, v in s.extra:
            if i == n: r = r + (DD(u[:, None]) @ (DD(v[None]) @ P[:, :, a:].reshape(-1, c))).reshape(*r.shape)
        return r, out

    def low(s, X):
        """the cone's own equations and the phase condition on X"""
        q = s.s; z = DD(np.zeros((q.G, 2, X.shape[1])))
        for n, (o, k, *_) in enumerate(q.loc): L = s.on(s.at(X, slice(o, o + k + 1))); L = DD(np.concatenate([L.h, z.h], 1), np.concatenate([L.l, z.l], 1)); z = bmm(s.O[n], L)
        return stack(q.PC @ bmm(s.last, L)[:, 0], X[q.N + 1:q.N + 2])

    def __matmul__(s, X):
        q = s.s; x, b = X[:q.nf], X[q.nf:]; z = DD(np.zeros((q.G, 2, X.shape[1]))); r = DD(np.zeros((2, 2 * q.K, q.N + 1, X.shape[1])))
        for n in range(len(q.loc)): r[:, :, s.new(n)], z = s.piece(n, x, z)
        return stack(r.reshape(q.nf, -1) + s.cols @ b, s.low(x) + s.end @ b)


def blocks(q, T):
    """[line, row, column] of numbers on the lines -> their Galerkin matrix [harmonic part, row, harmonic part, column], float64"""
    K, (G, r, c) = q.K, T.shape; C, S = ((F.h @ T.reshape(G, r * c)).reshape(2 * K, r, c) for F in (q.FC, q.FS)); i = np.arange(K); p, d = i[:, None] + i + 1, i[:, None] - i; sg = np.sign(d)[:, :, None, None]; cp, cd, sp, sd = C[p], C[np.abs(d)], S[p], S[np.abs(d)] * sg
    A = np.empty((2 * K, r, 2 * K, c))
    for (u, v), b in {(0, 0): cd + cp, (1, 0): -(sp + sd), (0, 1): sd - sp, (1, 1): cd - cp}.items(): A[u::2, :, v::2] = b.transpose(0, 2, 1, 3)
    return A


class Store:
    """arrays by name, in memory or in files of the folder"""

    def __init__(s, folder): s.d, s.f, s.size = {}, folder, 0; folder and os.makedirs(folder, exist_ok=True)

    def put(s, name, *a):
        s.size += sum(v.nbytes for v in a); s.d[name] = len(a) if s.f else a
        for i, v in enumerate(a if s.f else ()): np.save(f"{s.f}/{name}_{i}.npy", v)

    def get(s, name): return s.d[name] if not s.f else [np.load(f"{s.f}/{name}_{i}.npy") for i in range(s.d[name])]


class Elim:
    """the factors of a Chain plus the shifts, and the solution of the whole system"""

    def __init__(s, J, rank, folder=None, shift=True, plant={}):
        q = s.q = J.s; s.J = J; k4 = 4 * q.K; s.st = Store(folder); s.H, s.Nc, s.sh, s.cond, s.planted = [], [], [], [], {}; t0 = time.time(); g = np.random.default_rng(0); D = J.w.h[0] * q.Dt.h; lu_s = 0.0
        for n, (o, k, *_) in enumerate(q.loc):
            a = int(o > 0); m, kk = k + 1, k + 1 - a; ne = k4 * kk; T = J.T[n].h; S = np.empty((2, 2 * q.K, kk, 2, 2 * q.K, kk)); last = n + 1 == len(q.loc); Cy = []
            for x in (0, 1):
                for b in (0, 1): S[x, :, :, b] = blocks(q, T[:, x * kk:(x + 1) * kk, b * m + a:(b + 1) * m])
                for i in range(kk): S[x, :, i, x, :, i] += D
            S = S.reshape(ne, ne)
            if a:                                                                                                                     # what comes from inside depends on these unknowns too: z = -H (d . x)
                Cy = [np.stack([np.concatenate([blocks(q, T[:, x * kk:(x + 1) * kk, b * m:b * m + 1])[..., 0] for b in (0, 1)], 2) for x in (0, 1)]).reshape(ne, k4)]; Hy, Hq = s.H[-1]; S.reshape(ne, k4, kk)[:] -= (Cy[0] @ Hy + s.up(T[:, :, -2:] @ Hq, kk))[:, :, None] * J.next[n - 1][1].h
            if n in plant: s.planted[n] = u = -(S @ plant[n]); J.extra.append((n, u, plant[n])); S += np.outer(u, plant[n])
            r = 2.0 ** -np.round(np.log2(np.abs(S).max(1))); S *= r[:, None]; t = time.time(); con = lambda M, lu: float(scipy.linalg.lapack.dgecon(lu[0], np.abs(M).sum(0).max())[0]); lu = scipy.linalg.lu_factor(S, check_finite=False); rc = con(S, lu); sh = None; nr = rank if last else 8; was = rc
            while shift and (rc < BOUND or (last and sh is None)):
                u, v = g.normal(size=(ne, min(nr, ne))) / ne ** 0.5, g.normal(size=(min(nr, ne), ne)) / ne ** 0.5; sh = u / r[:, None], v; M = S + u @ v; lu = scipy.linalg.lu_factor(M, check_finite=False); rc = con(M, lu)
                if nr >= ne: break
                nr *= 2
            lu_s += time.time() - t; s.sh.append(sh); s.cond.append((was, rc)); s.st.put(f"S{n}", lu[0], lu[1], r, *Cy)
            if last: break
            f = J.next[n][0]; Nc = np.concatenate([np.concatenate([blocks(q, f[x][b].h[:, None, None])[:, 0, :, 0] for b in (0, 1)], 1) for x in (0, 1)]); s.Nc.append(Nc)
            e = np.zeros((k4, kk, k4)); e[np.arange(k4), -1, np.arange(k4)] = 1; W = scipy.linalg.lu_solve(lu, e.reshape(ne, k4) * r[:, None], check_finite=False); s.st.put(f"W{n}", W); z = s.out(n, W, s.back(n, W)); s.H.append((z[0] @ Nc, z[1] @ Nc))
        print(f"  blocks, 1/condition (bound {BOUND:.0e}): " + ", ".join(f"{n}: {a:.0e}" + (f" -> {b:.0e} with a shift of {len(v[1])}" if v else "") for n, ((a, b), v) in enumerate(zip(s.cond, s.sh))), flush=True)
        t1 = time.time(); s.V = [(n, v) for n, v in enumerate(s.sh) if v]; s.r = nr = sum(len(v[1]) for _, v in s.V); m = nr + q.L + 1; B = DD(np.zeros((q.nf, m))); c = 0
        for n, (u, _) in s.V: B.h.reshape(2, 2 * q.K, q.N + 1, m)[:, :, J.new(n), c:c + u.shape[1]] = u.reshape(2, 2 * q.K, -1, u.shape[1]); c += u.shape[1]
        B[:, nr:] = J.cols; s.X, passes, now = s.refine(B); C = DD(np.zeros((m, m))); v = s.dot(s.X); lo = J.low(s.X); C[:nr, :nr], C[:nr, nr:], C[nr:, :nr], C[nr:, nr:] = np.eye(nr) - v[:, :nr], v[:, nr:], lo[:, :nr], J.end - lo[:, nr:]; s.C = C
        sv = np.linalg.svd(C.h / np.abs(C.h).max(1)[:, None], compute_uv=False); cn, bound = sv[0] / sv[-1], FULL / max(now, m * 1e-32); s.info = s.base = f"factors {t1 - t0:.1f} s (LU {lu_s:.1f}), {s.st.size / 1e9:.2f} GB, {passes} passes to {now:.0e} in {time.time() - t1:.1f} s, small system {m} with condition {cn:.0e} (bound {bound:.0e})"
        if not cn < bound: raise Weak(f"the small system has condition {cn:.0e}, above {bound:.0e}")

    def up(s, r, kk):
        """[line, equation and new point, column] -> rows"""
        q = s.q; c = r.shape[2]; return (q.P.h @ r.reshape(q.G, -1)).reshape(2 * q.K, 2, kk, c).transpose(1, 0, 2, 3).reshape(-1, c)

    def cut(s, n, x):
        """d . x: what the unknowns of piece n + 1 put into the equations at the cut, on the harmonic parts"""
        d = s.J.next[n][1].h; return np.tensordot(d, x.reshape(4 * s.q.K, len(d), -1), (0, 1))

    def back(s, n, x):
        """the change of z at the start of piece n that its own unknowns x cause through the equations at the cut"""
        if not n: return None
        v = s.cut(n - 1, x); Hy, Hq = s.H[n - 1]; return -(Hy @ v), -(Hq @ v)

    def out(s, n, x, z):
        """z at the end of piece n: Y and Z on the harmonic parts, F and g on the lines"""
        q = s.q; o, k = q.loc[n][:2]; a = int(o > 0); m = k + 1; kk = m - a; c = x.shape[1]; x = x.reshape(2, 2 * q.K, kk, c); L = (q.B.h @ x.transpose(1, 0, 2, 3).reshape(2 * q.K, -1)).reshape(q.G, 2, kk, c); O = s.J.O[n].h; r = O[:, :, a:m] @ L[:, 0] + O[:, :, m + a:2 * m] @ L[:, 1]
        return x[:, :, -1].reshape(4 * q.K, c), r + O[:, :, -2:] @ z[1] if z else r

    def refine(s, B):
        """(tangent + shifts)^-1 B without the cone's columns: passes from the center out and back, the residual in double-double"""
        J, q = s.J, s.q; nf, c = B.shape; X = DD(np.zeros((nf, c))); last = np.inf; E = len(q.loc)
        for p in range(12):
            z = DD(np.zeros((q.G, 2, c))); zf = None; xs = []
            for n in range(E):
                R = J.at(B, J.new(n))
                if p:
                    r, z = J.piece(n, X, z); R = R - r
                    if s.sh[n]: u, v = s.sh[n]; R = R - (DD(u) @ (DD(v) @ J.at(X, J.new(n)).reshape(-1, c))).reshape(*R.shape)
                lu, piv, sc, *Cy = s.st.get(f"S{n}"); f = R.h.reshape(-1, c)
                if n: f = f - Cy[0] @ zf[0] - s.up(J.T[n].h[:, :, -2:] @ zf[1], len(f) // (4 * q.K))
                x = scipy.linalg.lu_solve((lu, piv), f * sc[:, None], check_finite=False); xs.append(x)
                if n + 1 < E: b = s.back(n, x); zf = s.out(n, x, (zf[0] + b[0], zf[1] + b[1]) if n else None)
            d = np.empty((2, 2 * q.K, q.N + 1, c))
            for n in range(E - 1, -1, -1):
                if n + 1 < E: xs[n] -= s.st.get(f"W{n}")[0] @ (s.Nc[n] @ s.cut(n, xs[n + 1]))
                d[:, :, J.new(n)] = xs[n].reshape(2, 2 * q.K, -1, c)
            d = d.reshape(nf, c); X = X + d; now = (np.abs(d).max(0) / np.maximum(np.abs(X.h).max(0), 1e-300)).max()
            if now < 1e-29 or not now < 0.1 * last: break
            last = now
        if not now < 1e-22: raise Weak(f"refinement stalls at {now:.0e} after {p + 1} passes")
        return X, p + 1, now

    def dot(s, X):
        """V^T X"""
        r = [DD(v) @ s.J.at(X, s.J.new(n)).reshape(-1, X.shape[1]) for n, (_, v) in s.V]; return stack(*r) if r else DD(np.zeros((0, X.shape[1])))

    def solve(s, f):
        nf = s.q.nf; x = s.refine(f[:nf, None])[0]; b = stack(s.dot(x), f[nf:, None] - s.J.low(x))[:, 0]; t = DD(*md.dd_solve(s.C.h, s.C.l, b.h, b.l)[:2]); e = t[s.r:]; x = stack((x + s.X @ stack(t[:s.r], -e)[:, None])[:, 0], e)
        s.full = (s.J @ x[:, None] - f[:, None]).max() / f.max(); s.info = f"{s.base}, residual of the whole system {s.full:.0e}"
        if not s.full < FULL: raise Weak(f"the residual of the whole system is {s.full:.0e} of the right side")
        return x


class Planted:
    """a Tangent of log_colloc.py plus u v^T"""
    def __init__(s, J, u, v): s.J, s.u, s.v = J, u, v
    def dense(s): return s.J.dense() + s.u @ s.v.T
    def __matmul__(s, X): return (s.J @ X) + DD(s.u) @ (DD(s.v.T) @ X)


def compare(path, D, spec, kw):
    M, N, ue, u0, bend, cut = (spec.split(":") + ["n1", None][spec.count(":") - 3:])[:6]; a = Log(D, int(M), N, ue, u0, bend, cut=cut); x = lc.start(a, path); b = Pieces(D, int(M), N, ue, u0, bend, cut=cut); b.bends(a.gam); a.join(x); b.join(x); b.folder, b.mutate2 = kw.get("dir"), kw.get("mutate"); rank = 2 * a.K + 30
    f, J = a.res(x, True); f1, J1 = b.res(x, True); print(f"residual {f.max():.1e}, the two differ by {(f - f1).max():.1e}", flush=True); t = time.time(); g = np.random.default_rng(3); b.plant = {}
    for n in map(int, kw["plant"].split("+") if "plant" in kw else ()): o, k = b.loc[n][:2]; v = g.normal(size=4 * a.K * (k + (o == 0))); b.plant[n] = v / np.linalg.norm(v)
    try: F1 = b.factors(J1, rank); d1 = F1.solve(-f1); print(f"pieces {time.time() - t:.1f} s: {F1.info}", flush=True)
    except Weak as e: print("FAIL: STOPPED,", e); return False
    if b.plant:
        U, V = [], []
        for n, v in b.plant.items():
            for q, Q in ((F1.planted[n], U), (v, V)): z = np.zeros((2, 2 * a.K, a.N + 1)); z[:, :, J1.new(n)] = q.reshape(2, 2 * a.K, -1); Q.append(np.r_[z.ravel(), np.zeros(a.L + 1)])
        J = Planted(J, np.array(U).T, np.array(V).T)
    t = time.time(); F = Factors(J, rank + 10 * len(b.plant)); d = F.solve(-f); r = (d1 - d).max() / d.max(); ok = r < 1e-9; print(f"dense {time.time() - t:.1f} s: {F.info}, residual of the whole system {(J @ d[:, None] + f[:, None]).max() / f.max():.0e}\n{'ok  ' if ok else 'FAIL'} step {d.max():.3e}, dw {d.h[-1]:.6e} and {d1.h[-1]:.6e}, largest difference over the step {r:.1e}"); return ok


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[:1] == ["compare"]: sys.exit(not compare(a[1], a[2], a[3], kw))
    Pieces.folder = kw.get("dir"); kw["make"] = Pieces
    if a[:1] == ["solve"]: first = a[1].split(","); sys.exit(lc.solve(a[2], a[3:], first if len(first) > 1 else first[0], kw.get("out"), kw))
    sys.exit(__doc__)
