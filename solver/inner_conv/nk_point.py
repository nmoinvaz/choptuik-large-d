#!/usr/bin/env python3
"""nk_point.py: the certificate of nk_cert.py at one finite dimension D = n + 2 (or D = infinity), every harmonic (#361, proof/A_all.md).

With e = 1/n, e1 = e/(1 - e), I f = (1/2) int_0^u f, and Z = B(cY):
    F(Y, w) = (Y - A_e(c B(cY)), Y_(0,1) + Y_(0,-1)),  c = exp(I E),  E = H (P + e1 u E (P - E)),  P = (Y^2 + e u Z^2)/2,
    A_e = (1 + e(2j + 1))/(2j + 1 + i mu w),  B: u^(j+1) -> 2(j + 1)/(2j + 2 + i mu w) u^j,  H = 1/(1 + e1(2j + 2)).
Derivative along h:  d = H(Y1 h + Z1 dZ + R1 d),  dZ = B(W I d + c h),  dK = A_e(G I d + c dZ),
    Y1 = (1 + e1 u E) Y,  Z1 = e u (1 + e1 u E) Z,  R1 = e1 u (P - 2E),  W = cY,  G = cZ.
What the matrices leave out is bounded with weighted norms: a path that moves the harmonic by s in all costs exp(-sigma s) times the operator's bound
Op = |c|^2/rho + d0 (|c||W| + rho|G|)/2, d0 = (|Y1| + |Z1||c|/rho)/(1 - q), q = |Z1||W|/2 + |R1|, taken with the weights exp(sigma|mu|); powers likewise with x^j.

    nk_point.py START D J M [--rho=41/1024] [--Jc=J --Mc=M] [--M2=...] [--save=FILE.json] [--centre=1] [--cut=M] [--mutate=...] [--trace=1] [--fresh=1] [--damp=N]      START: conv.py state or saved centre; D = inf allowed; --centre=1 stops once the centre is saved;
--cut=M (odd M, D = inf): the M-harmonic system of proof/A_all_truncation.md in place of the full one: every product keeps |mu| <= M + 1, c solves its projected equation, the block's M and the centre's Mc are
cut to M, and the box of the matrices ends at M + 1; the bounds of what leaves the box are then 0 and the linearized exponential is bounded by its propagator exp(rho |E| / 2) (Norms); the output states the cut.
--errv=weighted at a finite D: the same, column by column (nk_point_errv_check.py); the default there is one norm, enough where |X'A| is small (the first solution)
--chain=1 with --cut: the rounding of the matrices is bounded column by column (weighted, gamma) as without --cut, not by one norm; needed where |X'A| is large (the second solution and the later ones).
F_M restricts to the harmonics |mu| <= M, which hold its zeros, so the columns above M are not needed: with --M2 >= M the matrices hold every column of that subspace and the bound of the columns beyond M2 is 0. The pilot and the commands: proof/A_all_truncation.md section 9"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, arb, ctx

import conv
from nk_cert import U
from nk_fixed import Fld, add, apply_B, diagonal, exponential, integral, mid, scale, times_u, top, up

ctx.prec = 128; Z0 = acb(0)
if not __debug__: raise SystemExit("run without -O: some of the certificate's checks are asserts")
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")
g4 = lambda k: 4 * (k + 4) * U * 1.01
RISE = 0.5                                                 # the raise of every step of propagate in weighted
CUT = int(kw["cut"]) if "cut" in kw else None             # --cut=M: the M-harmonic system of proof/A_all_truncation.md, D = infinity only; off by default, and then nothing here changes


class Refused(AssertionError):
    """the program cannot enclose this case: main() prints the reason and exits 2 (Exact catches it as an AssertionError)"""


def pi(f):
    """the projection of the M-system: the harmonics above CUT + 1 are dropped, and the drop is no error (the M-system has no such terms); the identity without --cut"""
    if CUT is None or f.L <= CUT + 1: return f
    g = f.cut(f.N, CUT + 1); return Fld(g.re, g.im, g.N, g.L, f.e)


def drop_powers(f, N):
    """the powers above N dropped without a remainder (the iterates of cut_exponential)"""
    if N >= f.N: return f
    g = f.cut(N, f.L); return Fld(g.re, g.im, g.N, g.L, f.e)


def cut_exponential(E, rho, N, L):
    """c = 1 + (1/2) int pi(c E): the Picard steps are the partial sums of the series sum_n (I pi E)^n 1, whose n-th term has norm at most x^n / n! with x = rho |E| / 2 (all powers together),
    so K steps leave at most the tail of exp(x) beyond K, taken below 1e-38 and added to the remainder; the powers above N are dropped and bounded by the weight lam: lam^(-N-1) exp(rho lam |E|_lam / 2)"""
    one = Fld.of([[acb(1) if i == L else Z0 for i in range(2 * L + 1)]], L); c = one; E = E.widen(L) if E.L < L else E; x = float(rho) * E.norm() / 2; Ee = E.e; E = Fld(E.re, E.im, E.N, E.L)      # E's own remainder is added at the end, it must not grow with the steps
    tail = lambda K: x ** (K + 1) / float(np.prod(np.arange(1, K + 2, dtype=object))) / (1 - x / (K + 2))
    if x >= 38: raise Refused(f"rho |E| / 2 = {x:.1f} is 38 or more: the Picard series needs over 170 steps and the factorial of its tail overflows a float")      # Exact catches it and takes the next lower weight
    K = 1
    while K + 2 <= x or tail(K) > 1e-38: K += 1
    rnd = 0.0                                                                           # rounding of the steps, each from exact inputs: the step map has norm powers x^i / i!, so they add up to at most e^x times their sum
    for _ in range(K): c = drop_powers(add(one, scale(integral(drop_powers(pi(c * E), N), rho), arb(1) / 2)), N); rnd += c.e; c = Fld(c.re, c.im, c.N, c.L)
    rows = E.moduli().sum(1); k = np.arange(len(rows)); logs = [-(N + 1) * np.log(lam) + float(rho) * lam * (float((rows * lam ** k).sum()) + (0.0 if kw.get("chain") == "1" else Ee * lam ** (N + 1))) / 2 for lam in (1.02, 1.05, 1.1, 1.2, 1.3, 1.5, 1.8)]
    c.e += rnd * float(np.exp(x)) * 1.01 + tail(K) * 1.01 + 1e-38 + float(np.exp(min(logs))) * 1.01 + float(rho) / 2 * float(np.exp(2 * x)) * Ee * 1.01 if min(logs) < 700 and x < 300 else np.inf; return c                  # the powers above N: |c_(>N)| <= lam^(-N-1) |c|_lam <= lam^(-N-1) exp(rho lam |E|_lam / 2), E in the radius lam rho; c is the solution for E without its remainder Ee, whose effect is the last term, so Ee need not enter the norm (--chain leaves it out)


class State:
    """the fields at (Y, w), all enclosures; E is solved by iteration and enclosed by its contraction"""
    seen = []          # (radius, contraction constant on that ball, the constant used) of every enclosed state
    def __init__(s, Y, w, e, rho, N, L, Eh=None, its=1, rigorous=False, most=1e-9):
        s.Y, s.w, s.e, s.rho, s.N, s.L = Y, w, e, rho, N, L; e1 = s.e1 = e / (1 - e); YY = scale(pi(Y * Y).cut(N, L), arb(1) / 2); s.YY = YY
        E = mid(add(YY, Eh)) if Eh is not None and e != 0 else mid(YY)                      # Eh = E - Y^2/2, of order e, is what a step may lag
        for _ in range(its if e != 0 else 0): E = mid(s.phi(E)[0])
        new, c, W, Z, P = s.phi(E); s.E, eps, s.eps, s.out = E, 0.0, 0.0, new.e; s.Eh = mid(add(new, YY, 1, -1)) if e != 0 else None
        if e == 0: s.E = YY; c = cut_exponential(YY, rho, N, L) if CUT else exponential(scale(integral(YY, rho), arb(1) / 2), N, L); W = pi(c * Y).cut(N, L); Z = apply_B(W, w, rho); P = YY
        elif rigorous:
            s.d = add(new, E, 1, -1); d = s.d.norm(); r = up(rho); q = 1.02 * up(e1) * r * (add(P, E, 1, -2).norm() + E.norm() * up(e) * r * Z.norm() * W.norm() / 2) + 1.02 * up(e) * r * Z.norm() * W.norm() / 2; eps = d / (1 - q); assert q < 0.9 and eps < most, (q, eps)
            g = np.exp(r / 2 * eps); z0, w0 = Z.norm(), W.norm(); z1 = z0 + w0 * (g - 1) / r; s.q1 = up(e1) * r * (add(P, E, 1, -2).norm() + 2 * eps + up(e) * r * (z1 - z0) * (z1 + z0) / 2 + (E.norm() + eps) * up(e) * r * z1 * w0 * g / 2) + up(e) * r * z1 * w0 * g / 2; State.seen.append((eps, s.q1 * (1 + 1e-9), q)); assert s.q1 * (1 + 1e-9) <= q, (s.q1, q)          # q holds on the whole ball of radius eps
            s.eps, s.q, s.out = eps, q, new.e; s.E = Fld(E.re, E.im, E.N, E.L, eps); dc = c.norm() * np.expm1(r / 2 * eps) * 1.01; c.e += dc; W.e += dc * Y.norm() * 1.01; Z.e += dc * Y.norm() / r * 1.01; P.e += up(e) * r * (Z.norm() + 1) * dc * Y.norm() / r * 1.02
        s.c, s.W, s.Z, s.P = c, W, Z, P; s.G = pi(c * Z).cut(N, L); s.AG = diagonal(s.G, s.Ae, 1 + up(e))
    def Ae(s, j, m): return (1 + s.e * (2 * j + 1)) / acb(2 * j + 1, m * s.w)
    def phi(s, E):
        c = exponential(scale(integral(E, s.rho), arb(1) / 2), s.N, s.L); W = (c * s.Y).cut(s.N, s.L); Z = apply_B(W, s.w, s.rho)
        if s.e == 0: return s.YY, c, W, Z, s.YY
        P = add(s.YY, times_u((Z * Z).cut(s.N, s.L), s.rho), 1, s.e / 2).cut(s.N, s.L); X = add(P, times_u((E * add(P, E, 1, -1)).cut(s.N, s.L), s.rho), 1, s.e1).cut(s.N, s.L)
        return diagonal(X, lambda j, m: 1 / (1 + s.e1 * (2 * j + 2))), c, W, Z, P
    def derivative_fields(s):
        N, L = s.N, s.L; one = lambda f: add(f, times_u((s.E * f).cut(N, L), s.rho), 1, s.e1).cut(N, L) if s.e != 0 else f
        z = Fld.of([[Z0] * (2 * L + 1)], L); s.Y1 = one(s.Y); s.Z1 = scale(times_u(one(s.Z), s.rho), s.e).cut(N, L) if s.e != 0 else z; s.R1 = scale(times_u(add(s.P, s.E, 1, -2), s.rho), s.e1).cut(N, L) if s.e != 0 else z


class Matrices:
    """the derivative dK on the box j <= N1 + 1, |mu| <= Lm for the unit columns j <= J + 1, 0 < mu <= M2 and for w, by float64 products"""
    dt = complex; lo = 0                                                             # the products take and give the rows j >= lo of an array
    def __init__(s, st, J, M2, Lm, N1, tol):
        if CUT: Lm = min(Lm, CUT + 1)                                                    # the M-system has no harmonics above CUT + 1; columns above CUT stay: they have rows at most CUT + 1
        s.st, s.N1, s.Lm = st, N1, Lm; mu = lambda l, p: (lambda v: v[v % 2 == p])(np.arange(-l, l + 1)); s.o, s.v = mu(Lm, 1), mu(Lm, 0); s.mi = mu(M2, 1); s.mi = s.mi[s.mi > 0]; s.J1 = J + 1
        s.f, s.err = {}, {}
        for k in ("c", "W", "G", "Y1", "Z1", "R1", "Z", "Y", "E", "P"): s.f[k], s.err[k] = getattr(st, k).floats()
        w, e = float(st.w), float(st.e); s.w0, s.e0 = w, e; s.rf = r = float(st.rho); j = np.arange(N1 + 2)[:, None]; e1 = e / (1 - e)
        s.b = 2 * (j + 1) / (2 * j + 2 + 1j * s.o[None] * w) / r; s.a = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * s.o[None] * w); s.h = 1 / (1 + e1 * (2 * j + 2)); nc = (J + 2) * len(s.mi) + 1; s.nc = nc
        s.cols = (np.repeat(np.arange(J + 2), len(s.mi)), np.tile(s.mi, J + 2)); s.m_it, s.rem = 0, 0.0; s.q = Norms(s, extra=True).q if e else 0; s.ab, s.tol = False, tol; s.pro = bool(CUT) and mutate != "leibniz";                  # --mutate=leibniz: c times an integral, as without --cut (must fail trunc_cut_check.py)
        V = np.empty((N1 + 1, len(s.o), nc), s.dt)
        def put(c0, nk, P): V[:, :, c0:c0 + nk] = P
        s.sweep(put); s.V = V.reshape((N1 + 1) * len(s.o), nc)
        s.jr, s.mr = np.repeat(np.arange(N1 + 1), len(s.o)), np.tile(s.o, N1 + 1); s.ar = np.abs(s.a[:N1 + 1]).ravel()
    def sweep(s, put):
        """the columns in pieces of powers, then w's: the pieces are independent and the largest array is one piece's; put(first column, count, rows) takes each piece. Only B lowers a power, by one,
        so a piece whose columns start at power j0 has zeros in the rows below j0 - 1: its arrays start there"""
        N1, e, w, j, step, c0 = s.N1, s.e0, s.w0, np.arange(s.N1 + 2)[:, None], int(kw.get("chunk", 12)), 0
        for j0 in list(range(0, s.J1 + 1, step)) + [None]:                                      # the columns in pieces of step powers, then w's: the pieces are independent and the largest array is one piece's
            j1 = None if j0 is None else min(j0 + step, s.J1 + 1); nk = 1 if j0 is None else (j1 - j0) * len(s.mi); s.lo = max((j0 or 0) - 1, 0) if mutate != "low" else j0 or 0; lo = s.lo; S_Z = np.zeros((N1 + 2 - lo, len(s.o), nk), s.dt); S_Y = np.zeros((N1 + 2 - lo, len(s.v), nk), s.dt)
            if j0 is None:
                zf = s.box(s.f["Z"], s.o); fz = -1j * s.o[None] / (2 * j + 2 + 1j * s.o[None] * w); S_Z[:, :, -1] = zf * (np.abs(fz) if s.ab else fz); S_Z[N1 + 1] = 0
            else: S_Z = s.B(s.unit("c", s.o, j0, j1)); S_Y = s.unit("Y1", s.v, j0, j1)
            H = s.h[lo:, :, None]; d = H * S_Y; m_it = 0
            def rest(d):
                if s.pro: dc = s.propagate(d); return dc, S_Z + s.B(s.mul("Y", s.o, s.v, dc))                    # delta c of the projected equation, not c times an integral
                k = s.I(d); return k, S_Z + s.B(s.mul("W", s.o, s.v, k))
            while e:                                                                                      # what is left after the last step is at most q/(1 - q) times that step
                k, dZ = rest(d); new = H * (S_Y + s.mul("Z1", s.v, s.o, dZ) + s.mul("R1", s.v, s.v, d)); rem = float(np.abs(new - d).sum((0, 1)).max()) * s.q / (1 - s.q) * 1.001 if s.q < 1 else np.inf; d = new; m_it += 1
                if (m_it >= s.m_it if s.ab else rem < s.tol or m_it >= 12): break            # on the moduli (weighted): as many steps as the chain took
            k, dZ = rest(d); P = s.mul("Z" if s.pro else "G", s.o, s.v, k) + s.mul("c", s.o, s.o, dZ); P *= s.a[lo:, :, None]
            if j0 is None: gf = s.box(s.f["G"], s.o); fg = -1j * s.o[None] / (2 * j + 1 + 1j * s.o[None] * w); P[:, :, -1] += (np.abs(fg) if s.ab else fg) * s.a * gf
            full = np.zeros((N1 + 1, len(s.o), nk), P.dtype); full[lo:] = P[:N1 + 1 - lo]; s.lo = 0; put(c0, nk, full); c0 += nk
            if not s.ab: s.m_it = max(s.m_it, m_it); s.rem = max(s.rem, rem if e else 0.0)
    def weighted(s, wt):
        """the column sums of wt (one weight per row) times the entries of the same chain on the moduli of every operand: what bounds the rounding of V's entries, which is relative to the moduli of the terms summed. At e > 0 only with --errv=weighted"""
        assert not CUT or s.pro; keep = s.f, s.b, s.a, s.dt; s.f, s.b, s.a, s.dt, s.ab = {k: np.abs(f) for k, f in s.f.items()}, np.abs(s.b), np.abs(s.a), np.zeros(1, s.dt).real.dtype.type, True; t = np.zeros(s.nc); wt = np.asarray(wt)[:, None]
        def put(c0, nk, P): t[c0:c0 + nk] = (wt * P.real.reshape(len(wt), nk)).sum(0)
        try: s.sweep(put)
        finally: s.f, s.b, s.a, s.dt, s.ab = keep + (False,)
        return t
    def gamma(s):
        """what weighted is multiplied by to bound the rounding of V. Without --cut every path of the chain has at most 12 + 2 m_it products of sums. With --cut a path that takes p steps of propagate
        has a relative error of at most (1 + g)^p - 1 <= (g/RISE)((1 + RISE)^p - 1) more, g = g4(one step), and weighted raises each step by 1 + RISE"""
        return g4(len(s.o) + s.N1 + 2) * (2 * s.m_it + 12) + (1.01 * g4(len(s.v) + s.N1 + 6) / RISE if s.pro else 0.0)
    def propagate(s, d):
        """delta c = I(pi(delta c E + c d)) for the columns d = delta E: the equation is solved power by power (exact, no iteration left over), the term c d for all powers at once"""
        cd = s.mul("c", s.v, s.v, d); TE = s.toep("E", s.v, s.v); dc = np.zeros_like(d)
        for m in range(1, len(d)):
            acc = cd[m - 1].copy()
            for l in range(1, m):
                if m - 1 - l < len(TE): acc += TE[m - 1 - l] @ dc[l]
            dc[m] = acc * (s.rf / 2 / (m + s.lo) * (1 + RISE if s.ab else 1))
        return dc
    def box(s, f, r):
        h = f.shape[1] // 2; out = np.zeros((s.N1 + 2, len(r)), s.dt); n = min(s.N1 + 2, len(f)); ok = abs(r) <= h; out[:n, ok] = f[:n][:, r[ok] + h]; return out
    def toep(s, name, ra, rb):
        f = s.f[name]; h = f.shape[1] // 2; m = ra[:, None] - rb[None]; ok = abs(m) <= h; n = min(s.N1 + 2, len(f)); return [np.where(ok, f[d][np.clip(m + h, 0, 2 * h)], 0) for d in range(n)]
    def unit(s, name, ra, j0=0, j1=None):
        """the products with the unit columns of powers j0 to j1 - 1"""
        j1 = s.J1 + 1 if j1 is None else j1; T = s.toep(name, ra, s.mi); out = np.zeros((s.N1 + 2 - s.lo, len(ra), j1 - j0, len(s.mi)), s.dt)
        for j in range(j0, j1):
            for d in range(max(s.lo - j, 0), min(len(T), s.N1 + 2 - j)): out[j + d - s.lo, :, j - j0] = T[d]
        return out.reshape(len(out), len(ra), -1)
    def mul(s, name, ra, rb, X):
        T = s.toep(name, ra, rb); n = len(X); out = np.zeros((n, len(ra), X.shape[2]), s.dt)
        for d, t in enumerate(T[:n]):
            if t.any(): out[d:] += np.matmul(t, X[:n - d])
        return out
    def B(s, X): out = np.zeros_like(X); out[:-1] = s.b[s.lo:-1, :, None] * X[1:]; return out
    def I(s, X): out = np.zeros_like(X); out[1:] = X[:-1] * (s.rf / 2 / np.arange(s.lo + 1, s.N1 + 2))[:, None, None]; return out


def grow(n, r, e, de=0.0, y1=0.0, k=1.0, dE=0.0, gH=1.0):
    """norms of the fields for every (Y, w, e') with |Y' - Y| <= y1, |e' - e| <= de and 1/|a + i mu w'| <= k/|a + i mu w|; dE bounds |(H' - H)(E/H)|, gH bounds |H'|; None if E's equation does not contract"""
    b, t = e + de, lambda e: e / (1 - e); y = n["Y"] + y1; p = lambda y, z, e: (y * y + e * r * z * z) / 2; maj = lambda y, z, E, e: p(y, z, e) + t(e) * r * E * (p(y, z, e) + E)
    base = maj(n["Y"], n["Z"], n["E"], e); W = lambda d: n["c"] * (np.exp(r * d / 2) * y - n["Y"]); Z = lambda d: k * (n["Z"] + W(d) / r); step = lambda d: dE + gH * (maj(y, Z(d), n["E"] + d, b) - base) + 1e-12 * base; d = 0.0
    for _ in range(400):
        new = step(d)
        if not new < 200: return None
        if abs(new - d) < 1e-9 * new: break
        d = new
    d = new * (1 + 1e-6)
    if not (step(d) <= d and step(1.01 * d + 1e-9) - step(d) < 0.0099 * d + 1e-9): return None
    c, z, E = n["c"] * np.exp(r * d / 2), Z(d), n["E"] + d; P = n["P"] + p(y, z, b) - p(n["Y"], n["Z"], e); f = lambda e, E: 1 + t(e) * r * E; w = 1 + 1e-12
    return dict(Y=y * w, c=c * w, W=(n["W"] + W(d)) * w, Z=z * w, G=(n["G"] + c * z - n["c"] * n["Z"]) * w, E=E * w, P=P * w, Y1=(n["Y1"] + y * f(b, E) - n["Y"] * f(e, n["E"])) * w,
                Z1=(n["Z1"] + b * r * f(b, E) * z - e * r * f(e, n["E"]) * n["Z"]) * w, R1=(n["R1"] + t(b) * r * (P + 2 * E) - t(e) * r * (n["P"] + 2 * n["E"])) * w)


def slope(n, r, e, w0):
    """d/dt at t = 0 of k(t) G(t), G = grow(n, r, e, y1=t, k=k)["G"] with equality in E's relation and k = 1/(1 - t/w0)"""
    Y, c, Z, E = (n[v] for v in ("Y", "c", "Z", "E")); t = e / (1 - e); f = 1 + t * r * E; z, zE = Z / w0 + c / r, c * Y / 2          # dZ = z + zE dE
    q = t * r * ((Y * Y + e * r * Z * Z) / 2 + 2 * E) + f * e * r * Z * zE
    if not q < 1: return 0.0
    dE = f * (Y + e * r * Z * z) / (1 - q); return (n["G"] / w0 + c * r * dE / 2 * Z + c * (z + zE * dE)) * (1 - 1e-12)


class Exact:
    """norms of the exact fields at (Y, w), with weights exp(sigma |mu|) x^j: f(u, theta) -> f(x u, theta - i sigma) keeps the equations and only multiplies the coefficients, by exp(sigma mu) x^j.
    So nk_point.State at the moved Y encloses the moved fields, its remainder e in the moved norm; for a real f the weighted norm is |f_0| + 2 sum over mu > 0, at most twice the moved one"""
    KEYS = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")
    def __init__(s, st): s.st, s.N, s.memo = st, st.N, {}
    def __call__(s, sg, x):
        """the norms as a dict, the rows' sums of E, and the norm of what H multiplies beyond the box with the error of E"""
        if (sg, x) not in s.memo:
            st = s.st; a, b = arb(float(x)), arb(float(sg)); f = 2.0 if sg else 1.0
            if sg or x != 1:
                move = lambda F: (lambda pw, ex: Fld.of([[v * (pw[j] * ex[i]) if v is not Z0 else v for i, v in enumerate(q)] for j, q in enumerate(F.rows())], F.L, F.e * up(pw[-1] * ex[-1]) * (1 + 1e-9)))([a ** j for j in range(F.N + 1)], [(b * (i - F.L)).exp() for i in range(2 * F.L + 1)])
                try: st = State(move(st.Y), st.w, st.e, st.rho * a, st.N, st.L, mid(move(st.Eh)) if st.Eh is not None else None, its=3, rigorous=True, most=1e-2); st.derivative_fields()
                except AssertionError: st = None
            if st is None: s.memo[sg, x] = None
            else:
                n = {}
                for k in s.KEYS:
                    F = getattr(st, k); A = F.moduli()[:, F.L:]; A[:, 1:] *= 2; n[k] = A.sum() * (1 + 1e-10) + f * F.e
                    if k == "E": row = A.sum(1) * (1 + 1e-10)
                s.memo[sg, x] = n, row, f * (st.out + 2 * st.eps)
        return s.memo[sg, x]


def remainder_warning(mt, XA):
    """why errf may be too large to close: at e > 0 the iteration for E's derivative stops at --tol (or after 12 steps), and errf multiplies what is left by |X'A|"""
    if not mt.rem * XA > 1e-3: return None
    return f"WARNING: {mt.rem:.1e} is left of E's derivative after {mt.m_it} steps, and |X'A| {XA:.1e} times it is {mt.rem * XA:.1e}, in every column; give --tol={1e-4 / XA:.0e}"


class Norms:
    """the scalars q, d0, Op of the docstring from weighted norms: of the float fields (no bound: it only chooses weights), with extra their error added (a bound for the weight 1 only),
    from exact (an Exact) a bound for every weight; near(n, mt, sigma, x) enlarges the norms"""
    def __init__(s, mt, sigma=0.0, x=1.0, extra=False, near=None, exact=None):
        n = {k: float((np.abs(f) * (x ** np.arange(len(f)))[:, None] * np.exp(sigma * abs(np.arange(f.shape[1]) - f.shape[1] // 2))[None]).sum()) * (1 + 1e-9) + (mt.err[k] if extra else 0) for k, f in mt.f.items()}
        r = mt.rf * x; v = exact(sigma, x) if exact and not near else None; n = near(n, mt, sigma, x) if near else (v and v[0]) if exact else n
        assert near or sigma == 0 and x == 1 or not extra, "the error of the float fields has no weight"
        if n is None: s.q = s.d0 = s.op = s.opz = s.back = np.inf; return
        if CUT and mt.e0 == 0: k = np.exp(min(r * n["E"] / 2, 300.0)); n = dict(n); n["W"] = max(n["W"], k * n["c"] * n["Y"]); n["G"] = max(n["G"], k * n["c"] * n["Z"])        # delta c bounded by its propagator, not as c times an integral
        s.n, s.r = n, r; s.q = n["Z1"] * n["W"] / 2 + n["R1"]; s.d0 = (n["Y1"] + n["Z1"] * n["c"] / r) / (1 - s.q) if s.q < 1 else np.inf; s.back = (n["c"] * n["W"] + r * n["G"]) / 2; s.op = n["c"] ** 2 / r + s.d0 * s.back
        s.opz = n["c"] + n["Z1"] / (1 - s.q) * s.back if s.q < 1 else np.inf


def pack(rows, L):
    """[power, harmonic, real, imaginary] and the rest beyond float64, as two more numbers"""
    out = []
    for j, p in enumerate(rows):
        for i, z in enumerate(p):
            if abs(complex(z)) > 1e-40: x, y = float(z.real), float(z.imag); out.append([j, i - L, x, y, float(z.real - x), float(z.imag - y)])
    return out
def unpacked(v): return acb(arb(v[2]) + (v[4] if len(v) > 4 else 0), arb(v[3]) + (v[5] if len(v) > 4 else 0)).mid()


class Point:
    """one center: the box of its powers and harmonics, the block, the near columns and the matrices' box"""
    def __init__(s, e, fr, J, M, say=print):
        s.e, s.fr, s.J, s.M, s.say = e, fr, J, M, say; s.rho = arb(fr.numerator) / fr.denominator; s.rf = float(fr); s.Jc, s.Mc = int(kw.get("Jc", J)), min(int(kw.get("Mc", M)), CUT or 10 ** 9); s.N, s.L = s.Jc + int(kw.get("dN", 30)), CUT + 1 if CUT else s.Mc + int(kw.get("dL", 44)); Fld.S = 4 * max(s.L, 2 * s.Mc) + 3
        s.M2 = int(kw.get("M2", M + 58)) // 2 * 2 + 1; s.Lm = s.M2 + int(kw.get("dm", 30)); s.N1 = J + int(kw.get("d1", 24)); s.tol = float(kw.get("tol", 2e-9)); s.mo = np.arange(-M, M + 1); s.mo = s.mo[s.mo % 2 == 1]; s.n = (J + 1) * len(s.mo)
        s.half = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(np.repeat(np.arange(J + 1), len(s.mo)), np.tile(s.mo, J + 1)))}

    def load(s, name):
        """Y (scaled by rho^j), w and Eh of a saved center or a conv.py state"""
        Jc, Mc, N, L, e, rf = s.Jc, s.Mc, s.N, s.L, s.e, s.rf; full = [[Z0] * (2 * Mc + 1) for _ in range(Jc + 1)]; Eh = None
        if name.endswith(".json"):
            o = json.load(open(name)); w = arb(o["omega"]).mid(); g = s.fr / Fraction(o["rho"]); g = arb(g.numerator) / g.denominator
            for v in o["Y"]:
                if v[0] <= Jc and abs(v[1]) <= Mc: full[v[0]][v[1] + Mc] = unpacked(v) * g ** v[0]
            if o.get("Eh") and e != 0:
                k = float(e) * (float(Fraction(o["D"])) - 2); h = [[Z0] * (2 * L + 1) for _ in range(N + 1)]                # E - Y^2/2 is close to linear in e
                for v in o["Eh"]:
                    if v[0] <= N and abs(v[1]) <= L: h[v[0]][v[1] + L] = (unpacked(v) * g ** v[0] * k).mid()
                Eh = Fld.of(h, L)
        else:
            q, x = conv.load(name); D, w = q.unpack(x); l = min(Mc, q.L)
            for j in range(min(Jc, q.J) + 1):
                for m in range(-l, l + 1): v = D[j, q.L + m] * (rf / q.rho) ** j; full[j][m + Mc] = acb(float(v.real), float(v.imag))
        return full, w, Eh

    def real(s, Ya):
        Mc = s.Mc; Ya = [[((r[i] + r[2 * Mc - i].conjugate()) / 2) if (i - Mc) % 2 else Z0 for i in range(2 * Mc + 1)] for r in Ya]; Ya[0][Mc + 1] = (Ya[0][Mc + 1] - Ya[0][Mc + 1].conjugate()) / 2; Ya[0][Mc - 1] = -Ya[0][Mc + 1]; return Ya

    def defect(s, Ya, w, Eh, rig=False, its=2):
        """the fields at (Y, w) and F's first component, on the center's box and beyond it"""
        L, Mc = s.L, s.Mc; s.Ya, s.w = Ya, w; s.st = State(Fld.of(Ya, Mc), w, s.e, s.rho, s.N, L, Eh, rigorous=rig, its=its if rig else 0); s.r = s.st.AG.rows(); s.big = [[(y - v) for y, v in zip(p, q[L - Mc:L + Mc + 1])] for p, q in zip(Ya, s.r)]
    def inblock(s): dm, M = s.Mc - s.M, s.M; return [z for p in s.big[:s.J + 1] for z in p[dm:dm + 2 * M + 1][(M + 1) % 2::2]]

    def inverse(s, mt):
        """the approximate inverse of F' on the block and w, made to commute with the reflection; --tj=T: inverted with the coefficients of power j scaled by T^-j,
        which is the same matrix's inverse in exact arithmetic and loses less to rounding"""
        jj, m = mt.cols; n, half = s.n, s.half; p = np.nonzero((jj <= s.J) & (m <= s.M))[0]; K = mt.V[(mt.jr <= s.J) & (abs(mt.mr) <= s.M)]; full = np.zeros((n + 1, n + 1), complex)
        g = np.arange(n).reshape(s.J + 1, -1)[:, ::-1].ravel()                              # the reflection mu -> -mu of the rows
        for i in p: k = half[(int(jj[i]), int(m[i]))]; k2 = half[(int(jj[i]), -int(m[i]))]; full[:n, k] = -K[:, i]; full[:n, k2] = -K[g, i].conj()
        full[:n, n] = -K[:, -1]; full[np.arange(n), np.arange(n)] += 1; full[n, [half[(0, 1)], half[(0, -1)]]] = 1
        d = float(kw.get("tj", 1)) ** np.append(np.repeat(np.arange(s.J + 1), len(s.mo)), 0); X = np.linalg.inv(full * (d[None, :] / d[:, None])) * (d[:, None] / d[None, :]); g = np.append(g, n); return (X + X[np.ix_(g, g)].conj()) / 2

    def trace(s, what, a):
        """--trace=1: a[j, mu] >= 0 on the center's box; its sum inside and outside the block, and by power and by |harmonic| in tens"""
        j = np.arange(s.Jc + 1); mu = np.abs(np.arange(-s.Mc, s.Mc + 1)); inside = (j[:, None] <= s.J) & (mu[None, :] <= s.M)
        tens = lambda i, v: " ".join(f"{v[(i >= k) & (i < k + 10)].sum():.1e}" for k in range(0, int(i.max()) + 1, 10))
        s.say(f"  {what}: block {a[inside].sum():.2e}, outside {a[~inside].sum():.2e}\n      by power   {tens(j, a.sum(1))}\n      by |mu|    {tens(mu, a.sum(0))}")

    def step_to(s, t, d, Ya0, big0, w0, Eh):
        """the center moved by the fraction t of the step: d in the block, F itself outside it; returns |F| there"""
        J, M, Mc = s.J, s.M, s.Mc; dm, o1 = Mc - M, (Mc + 1) % 2; k = 0; Ya = [list(p) for p in Ya0]
        for j in range(s.Jc + 1):
            for i in range(o1, 2 * Mc + 1, 2):
                if j <= J and dm <= i <= dm + 2 * M: Ya[j][i] = Ya[j][i] - acb(float(t * d[k].real), float(t * d[k].imag)); k += 1
                else: Ya[j][i] = Ya[j][i] - (big0[j][i] if t == 1 else big0[j][i] * t)
        w = (w0 - arb(float(t * d[s.n].real))).mid(); s.defect([[v.mid() for v in p] for p in s.real(Ya)], w, Eh)
        return up(sum((abs(v) for p in s.big for v in p), arb(0)))

    def newton(s, full, w, Eh, goal, its):
        """--fresh=1: the inverse X of the block is formed again at every iterate, not only at the start; --damp=N: the step is halved, up to N times, until the
        correction X F at the new center is shorter than the step (Deuflhard's natural monotonicity test; |F| itself is no guide with a block this ill-conditioned)"""
        s.defect([[v.mid() for v in p] for p in s.real(full)], arb(w).mid(), Eh); J, M, Mc = s.J, s.M, s.Mc; dm = Mc - M
        halvings = int(kw.get("damp", 0)); X = None; past = [np.inf] * 3                              # the lag of E makes the steps gain in pairs
        size = up(sum((abs(v) for p in s.big for v in p), arb(0)))
        for it in range(its):
            if X is None or "fresh" in kw:
                s.st.derivative_fields(); X = s.inverse(Matrices(s.st, J, M, max(M + 14, 41), J + 6, 1e-3)); s.say("inverse of the block:", s.n + 1)
            s.say(f"centre {it}: |F| {size:.1e}  Delta {float(2 * arb.pi() / s.w):.17g}")
            if size < goal or it > 8 and size > past[-3] / 1.3 and (not halvings or size < 1e-6): break
            past.append(size); d = X @ np.array([complex(z.mid()) for z in s.inblock()] + [0])
            if "trace" in kw:
                F = np.array([[abs(complex(v)) for v in p] for p in s.big]); step = F.copy(); i0 = dm + (M + 1) % 2
                step[:J + 1, i0:dm + 2 * M + 1:2] = np.abs(d[:-1]).reshape(J + 1, -1)                # inside the block the Newton step, outside it F itself
                s.trace("|F|", F); s.trace("step", step); s.say(f"  step of omega {abs(d[-1]):.2e}")
            Ya0, big0, w0, Eh0 = s.Ya, s.big, s.w, s.st.Eh
            if not halvings:
                size = s.step_to(1, d, Ya0, big0, w0, Eh0); continue
            for h in range(halvings + 1):
                t = 0.5 ** h
                try:
                    new = s.step_to(t, d, Ya0, big0, w0, Eh0); short = np.linalg.norm(X @ np.array([complex(z.mid()) for z in s.inblock()] + [0])) / np.linalg.norm(d)
                except (OverflowError, AssertionError, ValueError, ZeroDivisionError): short = np.inf
                if short < 1 - t / 4: break
            else:
                s.say(f"no step of length 1 to 2^-{halvings} shortens the correction"); s.step_to(0, d, Ya0, big0, w0, Eh0); break
            s.say(f"  step length 2^-{h}, the correction shortened to {short:.2f} of the step"); size = new

    def save(s, name, D): json.dump(dict(rho=str(s.fr), D=D, omega=s.w.str(50, radius=False), Eh=pack(s.st.Eh.rows(), s.st.Eh.L) if s.e != 0 else [], Y=pack(s.Ya, s.Mc)), open(name, "w"))

    def bounds(s, X=None, near=None):
        """R and the bounds of every column of 1 - X'F' at the enclosed fields; X: the inverse to use; near: enlarges the norms behind the bounds of infinitely many columns"""
        st, J, M, M2, Lm, N1, n, half, rf, Jc, Mc, L, w = s.st, s.J, s.M, s.M2, s.Lm, s.N1, s.n, s.half, s.rf, s.Jc, s.Mc, s.L, s.w; st.derivative_fields(); o = s.o = {}
        out = up(sum((abs(v) for j, p in enumerate(s.r) for i, v in enumerate(p) if j > Jc or abs(i - L) > Mc), arb(0)) + sum((abs(v) for j, p in enumerate(s.big) for i, v in enumerate(p) if j > J or abs(i - Mc) > M), arb(0)))
        mt = s.mt = Matrices(st, J, M2, Lm, N1, s.tol); X = s.inverse(mt) if X is None else X; X = X * 2.1 if mutate == "inverse" else X; jj, mc = mt.cols; inside = (jj <= J) & (mc <= M); inb = (mt.jr <= J) & (abs(mt.mr) <= M); s.X, s.inside = X, inside
        ex = s.exact = Exact(st); col = np.abs(X).sum(0) * (1 + 1e-10); Xn = top(1.0, col.max()); R = float((col[:n] * np.array([up(abs(z)) for z in s.inblock()])).sum()) * 1.001 + out + st.AG.e * Xn
        wt = np.ones(len(mt.jr)); wt[inb] = col[:n]; w0, e0 = mt.w0, mt.e0; Amax = 1 / np.sqrt(1 + (w0 * 0.999999) ** 2) + e0; XA = top(Amax, (wt * mt.ar).max()) * (1 + 1e-12); late = remainder_warning(mt, XA); late and s.say(late); b0 = Norms(mt); o.update(R=R, out=out, Xn=Xn, XA=XA, b0=b0, w0=w0, e0=e0)
        V = mt.V; Vin = -V[inb]; idx = np.array([half[(int(x), int(y))] for x, y in zip(jj[inside], mc[inside])]); ci = np.nonzero(inside)[0]; Vin[idx, ci] += 1; H = X[:, :n] @ Vin; H[:, np.nonzero((jj == 0) & (mc == 1))[0]] += X[:, n:n + 1]; H[idx, ci] -= 1; H[n, -1] -= 1
        Zc = np.abs(H).sum(0) + np.concatenate([np.abs(V[:, c:c + 800][~inb]).sum(0) for c in range(0, V.shape[1], 800)]) + g4(n + 2) * ((col[:n] @ np.abs(Vin)) + col[n]) + 1e-14; big_ = Norms(mt, extra=True); far = Norms(mt, extra=True, near=near)
        gam = g4(len(mt.o) + N1 + 2) * (2 * mt.m_it + 12); errf = XA * (abs(big_.op - b0.op) + b0.op * (1e-13 + 2 * up(w - arb(w0)) / w0) + mt.rem * b0.back)
        columns = bool(CUT) and kw.get("chain") == "1"                                                      # the rounding of every column, w's too, from weighted
        if CUT and not columns: errV = XA * b0.op * g4(len(mt.jr)) * (2 * mt.m_it + 6) * np.ones(mt.nc); gam = g4(len(mt.jr)) * (2 * mt.m_it + 6)          # propagate's recursion is as deep as the powers
        else: gV = mt.gamma(); Tc = mt.weighted(np.ones_like(wt) if mutate == "wt_one" else wt) if (e0 == 0 or kw.get("errv") == "weighted") and mutate != "norm" else XA * b0.op * np.ones(mt.nc); errV = gV * Tc * (0 if mutate == "gam_drop" else 1)
        err = errf + errV.max()
        sg = np.arange(0.05, 0.9, 0.05); xs = np.arange(1.05, 1.75, 0.05); size = lambda b, f: b.op * f if b.q < 1 else np.inf; aN = 1 / (2 * N1 + 3) + e0
        fs, fx = [Norms(mt, sigma=g) for g in sg], [Norms(mt, x=x) for x in xs]; enclosed = lambda ws, i, at, ok=None: next((ws[k] for k in range(int(i), -1, -1) if (ok(ws[k]) if ok else ex(*at(ws[k])) is not None)), ws[0])
        at_s, at_x = lambda g: (g, 1.0), lambda x: (0.0, x)                                                       # the wanted weight, or the next lower one whose norms can be enclosed
        best_s = lambda *k, ok=None: sorted({enclosed(sg, np.argmin([size(b, np.exp(-g * q)) for g, b in zip(sg, fs)]), at_s, ok) for q in k}); best_x = lambda *k: sorted({enclosed(xs, np.argmin([size(b, x ** -float(q)) for x, b in zip(xs, fx)]), at_x) for q in k})
        sgc, xsc = best_s(Lm + 1 - M2, Lm + 1, 2 * Lm + 2 - M2 - M), best_x(N1 - J, N1 + 1); sig, pw = [Norms(mt, sigma=g, exact=ex) for g in sgc], [Norms(mt, x=x, exact=ex) for x in xsc]        # any choice gives a bound
        held = lambda **at: Norms(mt, exact=ex, near=near, **at).q < 1                                          # near raises the norms, so its own must contract too
        sgf = o["sgf"] = best_s((M2 + 2 - M) // 3, M2 + 2 - M, ok=lambda g: held(sigma=g)); sigf = o["sigf"] = [Norms(mt, sigma=g, exact=ex, near=near) for g in sgf]
        moved = lambda k, sig=sig, sg=sgc: min(size(b, np.exp(-g * k)) for g, b in zip(sg, sig)); raised = lambda k: min(size(b, x ** -float(k)) for x, b in zip(xsc, pw))
        leave = 0.0 if CUT and Lm >= CUT + 1 else 1.0                                           # no path leaves the box through the harmonics when the M-system ends inside it
        cut = np.array([leave * (Amax * moved(Lm + 1 - m) + XA * moved(2 * Lm + 2 - m - M)) + aN * raised(N1 + 1 - j) for j, m in zip(jj, mc)]); Zc[:-1] += cut + errf + errV[:-1]
        if CUT and mutate != "beyond": Zc[:-1][np.abs(mc) > CUT] = 0.0                              # F_M maps into |mu| <= CUT, so it is a map of that subspace, which holds each of its zeros
        # the column of w: its source is Z' = -i mu/(2j + 2 + i mu w) Z, of modulus at most |Z|/w; what of it and of G lies outside the box
        zf, gf = mt.f["Z"], mt.f["G"]; lost = lambda f: float(np.abs(f).sum() - np.abs(mt.box(f, mt.o)[:N1 + 1]).sum()) + 1e-13 * float(np.abs(f).sum())
        zw = Zc[-1] + XA * b0.opz * lost(zf) / w0 + Amax * lost(gf) / w0 + min(leave * (Amax * np.exp(-g * (Lm + 1)) + XA * np.exp(-g * (2 * Lm + 2 - M))) * b.n["Z"] / w0 * b.opz if b.q < 1 else np.inf for g, b in zip(sgc, sig)) + aN * min(x ** -float(N1 + 1) * b.n["Z"] / w0 * b.opz if b.q < 1 else np.inf for x, b in zip(xsc, pw))
        zw += XA * ((big_.opz - b0.opz) * b0.n["Z"] / w0 + b0.opz * (mt.err["Z"] + mt.err["G"]) / w0 + (b0.opz * b0.n["Z"] + b0.n["G"]) / w0 * (1e-13 + 3 * up(w - arb(w0)) / w0 + (0.0 if columns else gam)) + mt.rem * b0.back) + (errV[-1] if columns else 0.0)
        ef, wf = e0 + s.reach[0], w0 * 0.999999 / s.reach[1]                                          # the largest e and the smallest w that high and wide must serve
        high = (1 / (2 * J + 3) + ef) * (far.n["c"] ** 2 / rf + far.d0 * far.back / (J + 3)) + errf if far.q < 1 else np.inf; Af = 1 / np.sqrt(1 + wf ** 2) + ef
        xb = enclosed(xs, np.argmin([b.op / np.log(x) if b.q < 1 else np.inf for x, b in zip(xs, fx)]), at_x, lambda x: held(x=x)); lift = 2 * Norms(mt, x=xb, exact=ex, near=near).op / (np.e * np.log(xb)) * (1 + 1e-9)          # the paths' sizes times twice their rise
        hm = np.abs(mt.mr); aw = np.zeros(Lm + 2); np.maximum.at(aw, hm, mt.ar if mutate == "aw_nowt" else wt * mt.ar); aw = np.maximum(aw, Amax) * (1 + 1e-12) if mutate != "nolanding" else XA * np.ones(Lm + 2)
        def land(M2):
            """what lands in the block's rows of harmonic m (+m and -m together) comes from a shift of at least M2 + 2 - m, and X'A weighs those rows by aw[m]: a column's mass past a shift k is at most moved(k)"""
            return 0.0 if mutate == "land_zero" else sum(aw[m] * moved(M2 + 2 + m if mutate == "land_sign" else M2 + 2 - m, sigf, sgf) for m in range(1, M - 1 if mutate == "land_m" else M + 1, 2))
        def beyond(k, M2=M2): x = (M2 + 2 - k) * wf; g = 1 / (2 * x) + 1 / x ** 2; return g * (far.n["c"] ** 2 / rf + far.d0 * far.n["c"] * far.n["W"] / 2) + far.d0 * rf * far.n["G"] / (2 * x) + ef * min(far.op, ((2 * J + 3) * far.op + lift) / x) + Af * moved(k, sigf, sgf) + s.reach[2] * land(M2)
        wide = 0.0 if CUT and M2 >= (2 * CUT + 2 if mutate == "beyond" else CUT) else min(beyond(k) for k in range(4, M2 + 2 - M)) + errf if far.q < 1 else np.inf       # --cut: every column of the subspace |mu| <= CUT is in the matrices
        o.update(z=Zc[:-1], zw=zw, high=high, wide=wide, cut=cut.max(), err=err, far=far, beyond=beyond, land=land, aw=aw, errV=errV, gam=gam, wt=wt); return o

    reach = (0.0, 1.0, 1.0)

    def curvature(s, r, XA, n, w0, e0):
        """C with |X'F''(x)(h, k)| <= C |h||k| on the ball of radius r, K = A(G). S(t) = k(t) G(t) of grow majorizes K(x + h), |h| <= t, by a power series with positive coefficients: S''(r) <= 2 (S(t) - S(0) - t S'(0))/(t - r)^2.
        With --cut: Cauchy's estimate in s and t of x + s h + t k, each on a circle of radius (r2 - r)/2"""
        def sup(r2):
            k = 1 / (1 - r2 / w0) if r2 < 0.99 * w0 else np.inf
            if CUT: g2 = np.exp(s.rf * (n["E"] + n["Y"] * r2 + r2 * r2 / 2) / 2); return XA * k * k * g2 * g2 * (n["Y"] + r2) / s.rf if k < np.inf else np.inf       # the majorants of the projected exponential, trunc_bound.py's Lemma C
            g = grow(n, s.rf, e0, y1=r2, k=k) if k < np.inf else None; return XA * k * g["G"] if g else np.inf
        s0, s1 = (0.0, 0.0) if CUT else (XA * n["G"] * (1 - 1e-12), XA * slope(n, s.rf, e0, w0) * (2 if mutate == "slope" else 1)); f = (4 if CUT else 2) / (100 if mutate == "C_low" else 1)
        return min((f * (sup(x) - s0 - x * s1) / (x - r) ** 2 if x > 2 * r else np.inf, x) for x in np.geomspace(0.02, 2.5, 50))


def main():
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); say("code " + ", ".join(f"{v} {hashlib.sha256(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), v), 'rb').read()).hexdigest()[:12]}" for v in ("nk_point.py", "nk_fixed.py", "nk_cert.py")) + "; " + " ".join(sys.argv[1:])); a = [v for v in sys.argv[1:] if not v.startswith("--")]; assert not CUT or a[1] == "inf" and CUT % 2 == 1, "--cut=M needs D = inf and an odd M"; J, M = int(a[2]), min(int(a[3]), CUT or 10 ** 9); fr = Fraction(kw.get("rho", "41/1024"))
    ef = Fraction(0) if a[1] == "inf" else 1 / (Fraction(a[1]) - 2); e = arb(ef.numerator) / ef.denominator; s = Point(e, fr, J, M, say); s.newton(*s.load(a[0]), float(kw.get("goal", 1e-14)), int(kw.get("its", 60)))
    if "centre" in kw: s.save(kw["save"], a[1]); return 0
    s.defect(s.Ya, s.w + arb(1e-6) if mutate == "shift" else s.w, s.st.Eh, True)
    if "save" in kw: s.save(kw["save"], a[1])
    o = s.bounds(); st, mt, b0 = s.st, s.mt, o["b0"]; jj, mc = mt.cols; R = o["R"]
    say(f"D {a[1]} rho {s.rf:.6f} J {J} M {M}, centre {s.Jc}, {s.Mc}: |Y| {st.Y.norm():.3f} |c| {b0.n['c']:.4f} |E| {st.E.norm():.2f} |X'| {o['Xn']:.2e} |X'A| {o['XA']:.2e}; q {b0.q:.2e} ({mt.m_it} steps, {mt.rem:.0e} left), E within {getattr(st, 'eps', 0):.0e}; Op {b0.op:.1f}; defect outside the block {o['out']:.2e}; R {R:.2e}")
    z1, z2 = o["z"][s.inside], o["z"][~s.inside]; a1, a2 = z1.argmax(), z2.argmax(); Z_ = top(z1.max(), z2.max(), o["high"], o["wide"], o["zw"]) * (1 + 1e-12)
    say(f"columns: block {z1.max():.4f} at j {jj[s.inside][a1]}, mu {mc[s.inside][a1]}; next to it {z2.max():.4f} at j {jj[~s.inside][a2]}, mu {mc[~s.inside][a2]} (cuts {o['cut']:.1e}, errors {o['err']:.1e}); j > {J + 1}: {o['high']:.4f}; |mu| > {s.M2}: {o['wide']:.4f}; w: {o['zw']:.1e}   Z = {Z_:.4f}")
    r = 2 * R / max(1e-3, 1 - Z_); C, r2 = s.curvature(r, o["XA"], Norms(mt, extra=True).n, mt.w0, mt.e0); left = R + (Z_ - 1) * r + C * r * r / 2; ok = left < 0 and Z_ + C * r < 1; Dl = 2 * arb.pi() / arb(s.w, r)
    say(f"|X' F''| <= {C:.2e} (r2 {r2:.2f}); r {r:.2e}: R + (Z - 1) r + C r^2/2 = {left:.2e}, Z + C r = {Z_ + C * r:.4f}")
    print(f"{'CLOSES' if ok else 'DOES NOT CLOSE'}: D {a[1]} J {J} M {M} rho {fr}{f' (the M-system cut at {CUT}: harmonics up to {CUT + 1})' if CUT else ''}: one solution within {r:.1e} of the centre; Delta = {Dl.str(25)}", flush=True); return 0 if ok else 1


if __name__ == "__main__":
    try: sys.exit(main())
    except Refused as err: print(f"REFUSED: {err}", flush=True); sys.exit(2)
