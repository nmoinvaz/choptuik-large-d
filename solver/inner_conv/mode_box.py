#!/usr/bin/env python3
"""mode_box.py: no growing mode crosses the line Re lam = a, for every real e = 1/n in a box and every Im lam (#361, proof/A_all_modes_box.md).

A perturbation e^(lam tau) h is a mode when h = K(lam, e) h,
    d = H(Y1 h + Z1 z + R1 d),  z = B(W I d + c h),  K h = A(G I d + c z),    I f = (1/2) int_0^u f,  H = (1 - e)/(1 + e(2j + 1)),
    A = (1 + e(2j + 1))/(2j + 1 + lam + i mu w),  B: u^(j+1) -> 2(j + 1)/(2j + 2 + lam + i mu w) u^j.
lam and lam + 2 i w(e) are one mode, so the modes with Re lam > a live on a cylinder whose only edges are Re lam = a and Re lam = b, where |K| < 1. If 1 - K is invertible on Re lam = a for every e
of a box that starts at e = 0, the count at D = infinity (mode_cert.py) holds on the whole box.

    mode_box.py fields A B K DIR J M OUT.npz --radius=R      the fields as polynomials in y = (e - e_c)/h from nk_box.py's DIR/poly.json; R: the radius of nk_box.py's verdict; options as in nk_box.py
    mode_box.py check FIELDS.npz J M                         K against the two known modes, lam = 0 and 1
    mode_box.py run FIELDS.npz J M --re=-0.1 --from=S0 --to=S1 --out=FILE.jsonl     pieces of the line, |lam - l| <= r each
    mode_box.py sides FIELDS.npz J M --re=-0.1               the b, and the columns that make 1 - K Fredholm for Re lam >= a
    mode_box.py join FIELDS.npz FILE.jsonl... --re=-0.1      the pieces cover 0 <= Im lam <= max w
A piece: X' = the exact inverse of the block of 1 - K(l + r x, e) for |x| <= 1 and real y in [-1, 1], through a bordered matrix, and 1 elsewhere; every column of 1 - X'(1 - K) must stay below 1.
The large matrices are taken at a few y and orders of x; the few columns Z and rows Y of the bordered inverse are polynomials whose residuals are measured with split products (xmul).
--mutate=half (lam left out of B), energy (Z1 = 0), inverse (X times 2.1)"""
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from multiprocessing import get_context

import numpy as np

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--") and "=" in v); mutate = kw.get("mutate"); HERE = os.path.dirname(os.path.abspath(__file__))
U = 2.0 ** -53; NAMES = ("c", "W", "G", "Y1", "Z1", "R1"); KB = 6
g4 = lambda k: 4 * (k + 4) * U * 1.01
nodes = lambda N: np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N))
lebesgue = lambda N: 1.01 * (2 / np.pi * np.log(N) + 1)
to_cheb = lambda N: np.array([[(1 if k == 0 else 2) / N * np.cos(np.pi * k * (2 * i + 1) / (2 * N)) for i in range(N)] for k in range(N)])
to_mono = lambda N: np.linalg.inv(np.vander(nodes(N), N, increasing=True))
mix = lambda C, F: np.tensordot(C, F, 1)
odd = lambda l: (lambda v: v[v % 2 != 0])(np.arange(-l, l + 1))


# ---------------------------------------------------------------- products of a field with columns (mul) and of rows with a field (amul)
def toep(f, ra, rb, N):
    """T[d][a, b] = f[d, ra[a] - rb[b]]"""
    h = f.shape[1] // 2; m = ra[:, None] - rb[None]; ok = abs(m) <= h; return [np.where(ok, f[d][np.clip(m + h, 0, 2 * h)], 0) for d in range(min(N, len(f)))]


def mul(T, X):
    """X[power, harmonic, column] -> the product with the field"""
    N, b, n = X.shape; Xt = np.ascontiguousarray(X.transpose(1, 0, 2)); out = np.zeros((T[0].shape[0], N, n), complex)
    for d, t in enumerate(T[:N]): out[:, d:] += (t @ Xt[:, :N - d].reshape(b, -1)).reshape(-1, N - d, n)
    return out.transpose(1, 0, 2)


def amul(T, X):
    """X[power, harmonic, row]: rows; -> rows times the field"""
    N, a, n = X.shape; Xt = np.ascontiguousarray(X.transpose(1, 0, 2)); out = np.zeros((T[0].shape[1], N, n), complex)
    for d, t in enumerate(T[:N]): out[:, :N - d] += (t.T @ Xt[:, d:].reshape(a, -1)).reshape(-1, N - d, n)
    return out.transpose(1, 0, 2)


def grid(A, g): return np.round(A.real / g) * g + 1j * (np.round(A.imag / g) * g)


def xmul(T, X, op=mul):
    """(hi, lo, err): the product is hi + lo up to err per column, in the sum norm (mul) or the largest entry (amul). hi is exact: its factors lie on grids so coarse that every partial sum is a float64 number"""
    size = lambda V: np.abs(V).sum((0, 1)) if op is mul else np.abs(V).max((0, 1)); mass = lambda Q: sum(_mass(t) for t in Q)
    s = size(X); t = 2.0 ** np.ceil(np.log2(np.maximum(s, 1e-290))); T1 = [grid(v, 2.0 ** -19) for v in T]; T2 = [v - w for v, w in zip(T, T1)]; X1 = grid(X, t * 2.0 ** -20); X2 = X - X1; m1, m2 = mass(T1), mass(T2); assert m1 < 4000, m1
    return op(T1, X1), op(T1, X2) + op(T2, X), g4(max(T[0].shape) + len(X)) * (m1 * size(X2) + m2 * s) * 1.01


def _mass(t):
    """the largest column sum and the largest row sum of |t|, whichever is larger"""
    a = np.abs(t); return max(a.sum(0).max(), a.sum(1).max())


# ---------------------------------------------------------------- the operator at one e
class Node:
    """the fields at one e as Toeplitz blocks on the box |mu| <= Lm, powers j0 <= j < N, and the diagonal factors at lam = l + r x"""
    def __init__(s, F, e, w, rho, o, v, N, l, r):
        s.e, s.w, s.rho, s.o, s.v, s.N, s.l, s.r = e, w, rho, o, v, N, l, r; sets = dict(c=(o, o), W=(o, v), G=(o, v), Y1=(v, o), Z1=(v, o), R1=(v, v)); s.T = {k: toep(F[k] * (0 if mutate == "energy" and k == "Z1" else 1), *sets[k], N) for k in NAMES}
        j = np.arange(N)[:, None]; s.D1 = (2 * j + 1 + l + 1j * o[None] * w)[:, :, None]; s.half = mutate == "half"; s.D2 = (2 * j + 2 + (0 if s.half else l) + 1j * o[None] * w)[:, :, None]; s.r2 = 0.0 if s.half else r
        s.ap = (1 + e * (2 * j + 1))[:, :, None]; s.bp = (2 * (j + 1) / rho)[:, :, None]; s.H = (1 - e) / s.ap; s.i = (rho / 2 / np.arange(1, N))[:, None, None]
    def I(s, X, j0=0): out = np.zeros_like(X); out[1:] = X[:-1] * s.i[j0:]; return out
    def Ia(s, X): out = np.zeros_like(X); out[:-1] = X[1:] * s.i; return out                                   # rows times I
    @staticmethod
    def down(X): out = np.zeros_like(X); out[:-1] = X[1:]; return out
    @staticmethod
    def raise_(X): out = np.zeros_like(X); out[1:] = X[:-1]; return out

    def inner(s, cz, yz, base, its, j0=0):
        """d and z for given c h, Y1 h and base = what lower orders of x leave in z"""
        T, H, b = s.T, s.H[j0:], s.bp[j0:] / s.D2[j0:]; d = H * yz if yz is not None else None; z = base + (b * s.down(cz) if cz is not None else 0); step = None
        if d is not None: z = z + b * s.down(mul(T["W"], s.I(d, j0)))
        for _ in range(its):
            new = H * ((yz if yz is not None else 0) + mul(T["Z1"], z) + (mul(T["R1"], d) if d is not None else 0)); e = new - d if d is not None else new; d = new; z = z + b * s.down(mul(T["W"], s.I(e, j0)))
        return d, z
    def Kout(s, d, z, prev, j0=0): return (s.ap[j0:] * (mul(s.T["G"], s.I(d, j0)) + mul(s.T["c"], z)) - s.r * prev) / s.D1[j0:]


class Fields:
    """the polynomials in y, given by their values at the Ny nodes, the errors of the fields, and the box"""
    def __init__(s, name, J, M):
        o = np.load(name); s.name = name; s.sha = hashlib.sha256(open(name, "rb").read()).hexdigest()[:12]; s.F = {k: o[k] for k in NAMES}; s.Y = o["Y"]; s.w, s.e = o["w"], o["e"]; s.ec, s.h, s.rho, s.R = (float(o[k]) for k in ("ec", "h", "rho", "R")); s.err = dict(zip(NAMES, o["err"])); s.dw = float(o["dw"]); s.box = str(o["box"])
        if mutate == "energy": s.F["Z1"] = s.F["Z1"] * 0
        s.Ny = len(s.e); s.C = to_cheb(s.Ny); s.y = nodes(s.Ny); s.J, s.M = J, M; s.M2 = int(kw.get("M2", M + 34)) // 2 * 2 + 1; s.Lm = s.M2 + int(kw.get("dm", 30)) // 2 * 2; s.N1 = J + int(kw.get("d1", 18)); s.N = s.N1 + 2
        s.o, s.v, s.mi, s.mb = odd(s.Lm), np.arange(-s.Lm, s.Lm + 1), odd(s.M2), odd(M); s.v = s.v[s.v % 2 == 0]; s.ib = np.searchsorted(s.o, s.mb); s.ii = np.searchsorted(s.o, s.mi); s.n = (J + 1) * len(s.mb)
        s.co = {k: mix(s.C, f) for k, f in s.F.items()}; s.cn = {k: np.array([np.abs(c).sum() for c in f]) * (1 + 1e-9) for k, f in s.co.items()}; s.cw = np.abs(mix(s.C, s.w)) * (1 + 1e-9) + 1e-17; s.nn = {k: float(v.sum()) for k, v in s.cn.items()}
        s.short, s.cutoff = {}, {}
        for k, f in s.co.items():
            a = np.abs(f).sum((0, 2)); left = np.append(a[::-1].cumsum()[::-1], 0.0) * (1 + 1e-9); s.short[k] = max(1, int(np.argmax(left <= 1e-9 * max(left[0], 1e-3)))); s.cutoff[k] = float(left[s.short[k]])     # heavy takes the fields only up to this power
        s.w0 = float(mix(s.C, s.w)[0]); s.wmin, s.wmax = s.w0 - s.cw[1:].sum() - s.dw, s.w0 + s.cw[1:].sum() + s.dw; s.emax, s.emin = s.ec + s.h, s.ec - s.h
        s.jc, s.mc = np.repeat(np.arange(J + 2), len(s.mi)), np.tile(s.mi, J + 2); s.inc = (s.jc <= J) & (abs(s.mc) <= M); j, m = np.arange(s.N1 + 1)[:, None], s.o[None]; s.inr = ((j <= J) & (abs(m) <= M))
    def at(s, y): t = np.cos(np.arange(s.Ny) * np.arccos(y)); return {k: mix(t, c) for k, c in s.co.items()}, s.ec + s.h * y, float(t @ mix(s.C, s.w))
    def node(s, i, l, r): return Node({k: f[i] for k, f in s.F.items()}, float(s.e[i]), float(s.w[i]), s.rho, s.o, s.v, s.N, l, r)

    def ops(s, beta, gH=1.0, n=None, x=1.0):
        """q, d0, back, Op of nk_point.py with |B| <= beta/rho and |H| <= gH; x: the ellipse's sum of half axes for the fields' polynomials"""
        t = (x ** np.arange(s.Ny) + x ** -np.arange(s.Ny, dtype=float)) / 2 if x > 1 else 1.0; n = n or {k: float((v * t).sum()) for k, v in s.cn.items()}; r = s.rho; q = gH * (beta * n["Z1"] * n["W"] / 2 + n["R1"])
        if q >= 0.9: return None
        d0 = gH * (n["Y1"] + beta * n["Z1"] * n["c"] / r) / (1 - q); back = (beta * n["c"] * n["W"] + r * n["G"]) / 2; return dict(q=q, d0=d0, back=back, op=beta * n["c"] ** 2 / r + d0 * back, n=n)

    def factors(s, l, r, x=1.0):
        """arrays on the box: upper bounds of |A| and of rho |B| for |lam - l| <= r and e in the box (x = 1) or in the ellipse x around it; None where a denominator may vanish"""
        t = (x ** np.arange(s.Ny) + x ** -np.arange(s.Ny, dtype=float)) / 2 if x > 1 else np.ones(s.Ny); w1 = float((s.cw * t)[1:].sum()); e = s.ec + s.h * (x + 1 / x) / 2; j, m = np.arange(s.N)[:, None], s.o[None]; hl = 0 if mutate == "half" else 1
        D1, D2 = np.abs(2 * j + 1 + l + 1j * m * s.w0) - r - abs(m) * w1, np.abs(2 * j + 2 + hl * l + 1j * m * s.w0) - hl * r - abs(m) * w1
        if min(D1.min(), D2.min()) < 0.05: return None
        low = s.ec - s.h * (x + 1 / x) / 2; last = 1 + min(low, 0.0) * (2 * s.N + 1)
        return None if last < 0.05 else ((1 + e * (2 * j + 1)) / D1 * (1 + 1e-9), 2 * (j + 1) / D2 * (1 + 1e-9), (1 + e) / last if x > 1 else 1.0)

    def tails(s, sg):
        """tails of the paths' total size, by the sum of |shifts| of the harmonic and by the rise of the power from the fields alone"""
        beta = max(1.0, 2 / (2 + sg)); r = s.rho; q0 = s.ops(beta); assert q0; out = []; n = next(n for n in range(5, 60) if q0["q"] ** (n + 1) < 1e-16)
        for ax in (0, 1):
            p = {}
            for k, f in s.co.items():
                a = np.abs(f).sum(0); v = a.sum(1) if ax else a.sum(0)
                if not ax: h = len(v) // 2; v = np.concatenate([v[h:h + 1], v[h + 1:] + v[:h][::-1]])
                p[k] = v
            c = np.convolve; add = lambda a, b: np.pad(a, (0, max(0, len(b) - len(a)))) + np.pad(b, (0, max(0, len(a) - len(b)))); Q = add(beta / 2 * c(p["Z1"], p["W"]), p["R1"]); S, P = np.ones(1), np.ones(1)
            for _ in range(n): P = c(P, Q); S = add(S, P)
            D = c(add(p["Y1"], beta / r * c(p["Z1"], p["c"])), S); tot = add(beta / r * c(p["c"], p["c"]), c(add(beta / 2 * c(p["c"], p["W"]), r / 2 * p["G"]), D)); left = q0["d0"] * q0["back"] * q0["q"] ** (n + 1) + 1e-13 * q0["op"]
            out.append((np.concatenate([tot[::-1].cumsum()[::-1], [0.0]]) * (1 + 1e-9), left))
        return [lambda k, t=t, left=left: float(t[min(int(k), len(t) - 1)] + left) if k > 0 else np.inf for t, left in out]


# ---------------------------------------------------------------- the columns Z and the rows Y of the bordered inverse at one e, as polynomials in x
class Side:
    """solves B(x) Z = (0, 1) (columns) or Y B(x) = (0, 1) (rows) order by order in x and measures the residuals"""
    def __init__(s, f, i, l, r, X, Un, V, D, tol=1e-17):
        s.f, s.g, s.X, s.Un, s.V, s.D, s.tol = f, f.node(i, l, r), X, Un, V, D, tol; s.n = f.n; s.a = np.abs
        s.R1, s.R2 = s.a(s.g.D1) - r, s.a(s.g.D2) - s.g.r2
    def put(s, z): out = np.zeros((s.g.N, len(s.f.o), z.shape[1]), complex); out[:s.f.J + 1, s.f.ib] = z.reshape(s.f.J + 1, len(s.f.mb), -1); return out
    def get(s, x): return x[:s.f.J + 1][:, s.f.ib].reshape(s.n, -1)

    def columns(s, S1=None, S2=None, S3=None, S4=None):
        """(D1 + r x)(z + U s) - ap(G I d + c zeta) = S1, (D2 + r x) zeta - bp down(W I d + c z) = S2, ap d - (1 - e)(Y1 z + Z1 zeta + R1 d) = S3, V z = S4, by orders"""
        g, T, n = s.g, s.g.T, s.n; prev = np.zeros((g.N, len(s.f.o), KB), complex); t = prev; out = []; big = 0.0; top = len(S4)
        for m in range(s.D + 1):
            src = lambda S: S[m] if S is not None and m < len(S) else 0
            base = (src(S2) - g.r2 * prev) / g.D2; d0 = (g.H * mul(T["Z1"], base) + src(S3) / g.ap); z0 = base + g.bp / g.D2 * g.down(mul(T["W"], g.I(d0)))
            t0 = (g.ap * (mul(T["G"], g.I(d0)) + mul(T["c"], z0)) - g.r * t + src(S1)) / g.D1; b = np.vstack([s.get(t0), S4[m] if m < top else np.zeros((KB, KB))]); zs = s.X @ b; z = s.put(zs[:n])
            yz = mul(T["Y1"], z) + src(S3) / (1 - g.e); d, ze = g.inner(mul(T["c"], z), yz, base, 3); full = (g.ap * (mul(T["G"], g.I(d)) + mul(T["c"], ze)) - g.r * t + src(S1)) / g.D1
            t = np.zeros_like(full); t[:s.f.J + 1, s.f.ib] = full[:s.f.J + 1, s.f.ib]; prev = ze; out.append((zs, d, ze)); size = np.abs(zs).sum(0).max(); big = max(big, size)
            if m > 3 and size < s.tol * big and m >= top - 1: break
        return [np.stack(q) for q in zip(*out)]

    def columns_left(s, zs, d, ze):
        """the residuals S1..S4 by orders, and their bounds with rounding: (|S1/(D1 + r x)|, |S2/(D2 + r x)|, |S3/ap|, |S4|) per column"""
        g, n, a = s.g, s.n, s.a; K = len(zs); flat = lambda q: np.concatenate(list(q), 2); cut = lambda q: np.stack([q[:, :, i * KB:(i + 1) * KB] for i in range(K)]); Z = flat([s.put(v[:n]) for v in zs]); d_, ze_ = flat(d), flat(ze); Id = g.I(d_); T = g.T
        P = {k: xmul(T[f], x) for k, f, x in (("cz", "c", Z), ("yz", "Y1", Z), ("Wd", "W", Id), ("Rd", "R1", d_), ("Zz", "Z1", ze_), ("Gd", "G", Id), ("cze", "c", ze_))}; hi, lo = ({k: cut(v[i]) for k, v in P.items()} for i in (0, 1)); er = {k: v[2].reshape(K, KB).sum(0) for k, v in P.items()}
        rI = 3 * U * np.abs(Id).sum((0, 1)).reshape(K, KB).sum(0); er["Wd"] += rI * s.f.nn["W"]; er["Gd"] += rI * s.f.nn["G"]; pad = lambda q: np.concatenate([q, np.zeros_like(q[:1])]); up = lambda q: np.concatenate([np.zeros_like(q[:1]), q]); on = np.zeros(g.D1.shape, bool); on[:s.f.J + 1, s.f.ib] = True
        Us = np.stack([s.put(s.Un @ v[n:]) for v in zs]); aU = np.stack([s.put(a(s.Un) @ a(v[n:])) for v in zs]); t = cut(Z) + Us; at = a(cut(Z)) + aU * 3
        S1 = np.where(on, pad(g.D1 * t - g.ap * (hi["Gd"] + hi["cze"])) + up(g.r * t) - pad(g.ap * (lo["Gd"] + lo["cze"])), 0); m1 = np.where(on, pad(a(g.D1) * at + g.ap * (a(hi["Gd"]) + a(hi["cze"]) + a(lo["Gd"]) + a(lo["cze"]))) + up(g.r * at), 0)
        S2 = pad(g.D2 * ze - g.bp * (np.stack([g.down(v) for v in hi["Wd"]]) + np.stack([g.down(v) for v in hi["cz"]]))) + up(g.r2 * ze) - pad(g.bp * np.stack([g.down(v) for v in lo["Wd"] + lo["cz"]])); m2 = pad(a(g.D2) * a(ze) + g.bp * np.stack([g.down(a(p) + a(q)) for p, q in zip(hi["Wd"], hi["cz"])])) + up(g.r2 * a(ze)); S2[:, -1] = 0; m2[:, -1] = 0
        S3 = g.ap * d - (1 - g.e) * (hi["yz"] + hi["Zz"] + hi["Rd"]) - (1 - g.e) * (lo["yz"] + lo["Zz"] + lo["Rd"]); m3 = g.ap * a(d) + a(hi["yz"]) + a(hi["Zz"]) + a(hi["Rd"]); size = lambda S, D: (a(S) / D).sum((0, 1, 2)); u = 12 * U
        A1, B2 = (g.ap / s.R1)[on.nonzero()[0], on.nonzero()[1]].max(), (g.bp / s.R2).max(); V1 = grid(s.V, 2.0 ** -19); z1 = zs[:, :n]; sc = 2.0 ** np.ceil(np.log2(np.maximum(np.abs(z1).sum(1, keepdims=True), 1e-290))); q1 = grid(z1, sc * 2.0 ** -20); q2 = z1 - q1; V2 = s.V - V1; S4 = V1 @ q1; S4[0] -= np.eye(KB); S4 = S4 + (V1 @ q2 + V2 @ z1)
        e4 = (g4(n) * (a(V1) @ a(q2) + a(V2) @ a(z1)) + u * a(S4)).sum((0, 1)); b = (size(S1, s.R1) + u * size(m1, s.R1) + A1 * (er["Gd"] + er["cze"]), size(S2, s.R2) + u * size(m2, s.R2) + B2 * (er["Wd"] + er["cz"]), size(S3, g.ap) + u * size(m3, g.ap) + er["yz"] + er["Zz"] + er["Rd"], a(S4).sum((0, 1)) + e4)
        return (S1, S2, S3, S4), [v * (1 + 1e-9) for v in b]

    def rows(s, Sp=None, St=None, Se=None, S4=None, S5=None):
        """(D1 + r x) p - ap y = Sp, (D2 + r x) theta - bp (p c + eta Z1) = St (theta stored one power down), ap eta - (1 - e)((p G + theta W) I + eta R1) = Se, y - (eta Y1 + theta c) + y2 V = S4 on the block, y U = S5"""
        g, T, n = s.g, s.g.T, s.n; zero = np.zeros((g.N, len(s.f.o), KB), complex); pp, tp = zero, zero; out = []; big = 0.0; top = len(S5)
        def pair(p, src_t, src_e):
            pc, pG = amul(T["c"], p), amul(T["G"], p); base = (g.bp * pc - g.r2 * tp * src_t[1] + src_t[0]) / g.D2; base[-1] = 0; th = base; eta = g.H * g.Ia(pG + amul(T["W"], g.raise_(th))) + src_e / g.ap; first = eta
            for _ in range(3): more = g.bp / g.D2 * amul(T["Z1"], eta); more[-1] = 0; th = base + more; eta = first + g.H * (g.Ia(amul(T["W"], g.raise_(more))) + amul(T["R1"], eta))
            more = g.bp / g.D2 * amul(T["Z1"], eta); more[-1] = 0; return base + more, eta
        ends = lambda th, eta: amul(T["Y1"], eta) + amul(T["c"], g.raise_(th))
        for m in range(s.D + 1):
            src = lambda S: S[m] if S is not None and m < len(S) else 0
            p0 = (src(Sp) - g.r * pp) / g.D1; th0, et0 = pair(p0, (src(St), 1), src(Se)); b = np.hstack([(src(S4) + s.get(ends(th0, et0)).T) if m or S4 is not None else np.zeros((KB, n), complex), S5[m] if m < top else np.zeros((KB, KB))]); y = b @ s.X
            p1 = g.ap * s.put(y[:, :n].T) / g.D1; th1, et1 = pair(p1, (0, 0), 0); pp, tp, et = p0 + p1, th0 + th1, et0 + et1; out.append((y, pp, tp, et)); size = np.abs(y).max(); big = max(big, size)
            if m > 3 and size < s.tol * big and m >= top - 1: break
        return [np.stack(q) for q in zip(*out)]

    def rows_left(s, y, p, th, et):
        """the residuals by orders, their bounds (largest entries, added over the orders) per row, and q = y K on the far columns of the box with its rounding"""
        g, n, a, f = s.g, s.n, s.a, s.f; K = len(y); flat = lambda q: np.concatenate(list(q), 2); cut = lambda q: np.stack([q[:, :, i * KB:(i + 1) * KB] for i in range(K)]); T = g.T; th_ = np.stack([g.raise_(v) for v in th]); u = 12 * U
        P = {k: xmul(T[c], flat(x), amul) for k, c, x in (("pc", "c", p), ("pG", "G", p), ("tW", "W", th_), ("eZ", "Z1", et), ("eR", "R1", et), ("eY", "Y1", et), ("tc", "c", th_))}; hi, lo = ({k: cut(v[i]) for k, v in P.items()} for i in (0, 1)); er = {k: v[2].reshape(K, KB) for k, v in P.items()}
        pad = lambda q: np.concatenate([q, np.zeros_like(q[:1])]); up = lambda q: np.concatenate([np.zeros_like(q[:1]), q]); Y = np.stack([s.put(v[:, :n].T) for v in y]); on = np.zeros(g.D1.shape, bool); on[:f.J + 1, f.ib] = True; most = lambda S: a(S).max((1, 2)).sum(0)
        Sp = pad(g.D1 * p - g.ap * Y) + up(g.r * p); bp_ = most(Sp / s.R1) + u * most((pad(a(g.D1 * p) + a(g.ap * Y)) + up(g.r * a(p))) / s.R1)
        St = pad(g.D2 * th - g.bp * (hi["pc"] + hi["eZ"]) - g.bp * (lo["pc"] + lo["eZ"])) + up(g.r2 * th); St[:, -1] = 0; bt = most(St / s.R2) + u * most((pad(a(g.D2 * th) + g.bp * (a(hi["pc"]) + a(hi["eZ"]))) + up(g.r2 * a(th))) / s.R2) + (g.bp / s.R2).max() * (er["pc"] + er["eZ"]).sum(0)
        Ia = lambda q: np.stack([g.Ia(v) for v in q]); Se = g.ap * et - (1 - g.e) * (Ia(hi["pG"] + hi["tW"]) + hi["eR"]) - (1 - g.e) * (Ia(lo["pG"] + lo["tW"]) + lo["eR"]); be = most(Se / g.ap) + u * most((g.ap * a(et) + Ia(a(hi["pG"]) + a(hi["tW"])) + a(hi["eR"])) / g.ap) + g.rho / 2 * (er["pG"] + er["tW"]).sum(0) + er["eR"].sum(0)
        Kh, Kl = hi["eY"] + hi["tc"], lo["eY"] + lo["tc"]; cols = lambda q: np.stack([s.get(v).T for v in q]); y2 = y[:, :, n:]; S4 = y[:, :, :n] - cols(Kh) + y2 @ s.V - cols(Kl); m4 = a(y[:, :, :n]) + cols(a(hi["eY"]) + a(hi["tc"])) + 3 * (a(y2) @ a(s.V)); e4 = (er["eY"] + er["tc"]).sum(0)
        U1 = grid(s.Un, 2.0 ** -19); U2 = s.Un - U1; y1 = y[:, :, :n]; sc = 2.0 ** np.ceil(np.log2(np.maximum(a(y1).max(2, keepdims=True), 1e-290))); q1 = grid(y1, sc * 2.0 ** -20); q2 = y1 - q1; assert a(U1).sum(0).max() < 4000; S5 = q1 @ U1; S5[0] -= np.eye(KB); S5 = S5 + (q2 @ U1 + y1 @ U2)
        b4 = np.concatenate([(a(S4) + u * m4).sum((0, 1)) + e4.sum(), (a(S5) + g4(n) * (a(q2) @ a(U1) + a(y1) @ a(U2)) + u * a(S5)).sum((0, 1))]); far = np.stack([v[:f.J + 2][:, f.ii].reshape(-1, KB)[~f.inc].T for v in Kh + Kl]); ef = e4 + u * (a(hi["eY"]).max((1, 2)) + a(hi["tc"]).max((1, 2))).sum(0); return (Sp, St, Se, S4, S5), [bp_ * (1 + 1e-9), bt * (1 + 1e-9), be * (1 + 1e-9), b4 * (1 + 1e-9)], far, ef

    def solve_columns(s):
        one = [np.eye(KB)]; q = s.columns(S4=one); S, b = s.columns_left(*q); first = max(v.max() for v in b)
        for _ in range(int(kw.get("refine", 1))): c = s.columns(*[-v for v in S]); k = max(len(q[0]), len(c[0])); q = [np.concatenate([v, np.zeros((k - len(v),) + v.shape[1:], complex)]) + np.concatenate([w, np.zeros((k - len(w),) + w.shape[1:], complex)]) for v, w in zip(q, c)]; S, b = s.columns_left(*q)
        return q, b, first
    def solve_rows(s):
        one = [np.eye(KB)]; q = s.rows(S5=one); S, b, far, ef = s.rows_left(*q); first = max(v.max() for v in b)
        for _ in range(int(kw.get("refine", 1))): c = s.rows(*[-v for v in S]); k = max(len(q[0]), len(c[0])); q = [np.concatenate([v, np.zeros((k - len(v),) + v.shape[1:], complex)]) + np.concatenate([w, np.zeros((k - len(w),) + w.shape[1:], complex)]) for v, w in zip(q, c)]; S, b, far, ef = s.rows_left(*q)
        return q, b, far, ef, first


_f = None
def _start(name, J, M):
    global _f; _f = Fields(name, J, M)
def _side(a):
    kind, i, l, r, X, Un, V, D = a; s = Side(_f, i, l, r, X, Un, V, D); norm1 = lambda v: np.abs(v).sum((0, 1, 2)); t = time.time()
    if kind == "columns": (zs, d, ze), b, first = s.solve_columns(); return zs, d, ze, b, first, time.time() - t
    (y, p, th, et), b, far, ef, first = s.solve_rows(); return y, p, th, et, b, far, ef, first, time.time() - t


# ---------------------------------------------------------------- one piece
def alias(N, *seqs):
    """what a product of polynomials in y with these Chebyshev norms can lose between N nodes"""
    p = np.ones(1)
    for v in seqs: p = np.convolve(p, v)
    return float(p[N:].sum())


class Piece(Fields):
    def heavy(s, l, r, mx, yh):
        """K_m(y) for the orders m <= mx of x at the nodes yh: on the block rows all box columns, and per column the sum over orders in x and y of the outside rows"""
        J, N, q = s.J, s.N, len(s.mi); Kh = len(yh); G = []; Mo = to_mono(Kh); nc = len(s.jc); blk = np.zeros((mx + 1, Kh, s.n, nc), np.complex64); zo = np.zeros(nc); step = 2; its = int(kw.get("its", 3))
        for y in yh: F, e, w = s.at(y); G.append(Node({k: v[:s.short[k]] for k, v in F.items()}, e, w, s.rho, s.o, s.v, N, l, r))
        def part(a):
            b = min(a + step, J + 2); j0 = max(a - 1, 0); n = N - j0; cols = slice(a * q, b * q); inr = s.inr[j0:]; keep = [[None] * Kh for _ in range(mx + 1)]
            def unit(g, name):
                T = g.T[name]; out = np.zeros((n, T[0].shape[0], (b - a) * q), complex)
                for jc in range(a, b):
                    for d in range(min(len(T), N - jc)): out[jc - j0 + d, :, (jc - a) * q:(jc - a + 1) * q] = T[d][:, s.ii]
                return out
            for k, g in enumerate(G):
                d, z = g.inner(unit(g, "c"), unit(g, "Y1"), 0.0, its, j0); K = g.Kout(d, z, 0.0, j0); keep[0][k] = K[:s.N1 + 1 - j0]
                for m in range(1, mx + 1): d, z = g.inner(None, None, -g.r2 * z / g.D2[j0:], 1, j0); K = g.Kout(d, z, K, j0); keep[m][k] = K[:s.N1 + 1 - j0]
            for m in range(mx + 1):
                c = mix(Mo, np.stack(keep[m])); zo[cols] += np.abs(c[:, ~inr]).sum((0, 1)); w = np.zeros((Kh, J + 1, len(s.mb), (b - a) * q), complex); w[:, j0:] = c[:, :J + 1 - j0][:, :, s.ib]; blk[m, :, :, cols] = w.reshape(Kh, s.n, -1)
        with ThreadPoolExecutor(int(kw.get("procs", 8))) as ex: list(ex.map(part, range(0, J + 2, step)))
        return blk, zo

    def heavy_error(s, l, r, mx, Kh, its):
        """a bound, per unit column, of the part of K that the orders and nodes of heavy leave out"""
        best = (np.inf,)
        for Rx in np.geomspace(1.5, 40, 25):
            f = s.factors(l, r * Rx)
            if f is None: break
            A, B, _ = f; q = s.ops(max(1.0, B.max()))
            if q is None: continue
            tx = A.max() * q["op"] * Rx ** -(mx + 1) / (1 - 1 / Rx)
            if tx < best[0]: best = (tx, Rx)
        by = (np.inf,)
        for Rx in (1.5, 2.0, 3.0):
            for x in np.geomspace(3, 80, 30):
                f = s.factors(l, r * Rx, x)
                if f is None: continue
                A, B, gH = f; q = s.ops(max(1.0, B.max()), gH, x=x)
                if q is None: continue
                ty = 4 * A.max() * q["op"] * x ** -float(Kh - 1) / (x - 1) / (1 - 1 / Rx)
                if ty < by[0]: by = (ty, x)
        A, B, _ = s.factors(l, r); q = s.ops(max(1.0, B.max())); d = q["d0"] * q["q"] ** its + q["q"] / (1 - q["q"]) * 1.02 * q["n"]["Z1"] * (q["n"]["c"] + q["d0"] * q["n"]["W"] * s.rho / 2) / s.rho * max(1.0, B.max()) * r / (0.9 - r) * 1.3 if its else np.inf
        more = s.ops(max(1.0, B.max()), n={k: v + s.cutoff[k] for k, v in s.nn.items()}); return best, by, A.max() * q["back"] * d / (1 - q["q"]) + (g4(2 * len(s.o) + 2 * s.N) * 30 + 3e-7) * A.max() * q["op"] + 1.01 * A.max() * (more["op"] - q["op"])

    def piece(s, l, r, goal, pool, say=lambda *v: None):
        t0 = time.time(); mx, Kh, its = int(kw.get("mx", 6)), int(kw.get("Kh", 4)), int(kw.get("its", 3)); n, k, sg, ny = s.n, KB, l.real - r, s.Ny; assert sg > -0.3 and 0 <= l.imag <= s.wmax + 0.2; e = s.emax; fac = s.factors(l, r); assert fac is not None; Aup, Bup, _ = fac; beta = max(1.0, Bup.max()); Am = Aup.max(); o = s.ops(beta); nn = s.nn
        ex, ey, ei = s.heavy_error(l, r, mx, Kh, its); lost = (ex[0] + ey[0] + ei) * 1.01; yh = nodes(Kh); blk, zo = s.heavy(l, r, mx, yh); zo = zo * (1 + 1e-9) + lost; say(f"  heavy {time.time() - t0:.0f} s, left out {ex[0]:.1e} (x, {ex[1]:.1f}), {ey[0]:.1e} (y, {ey[1]:.1f}), {ei:.1e}")
        inc, far = s.inc, ~s.inc; co = blk; tk = lambda y: y ** np.arange(Kh)
        F0 = np.eye(n) - co[0, 0][:, inc].astype(complex); X = np.linalg.inv(F0); Q = np.random.default_rng(1).normal(size=(n, k)) + 0j
        for _ in range(12): Q = np.linalg.qr(X @ (X.conj().T @ Q))[0]
        Un = np.linalg.qr(X.conj().T @ Q)[0] * 50; V = Q.conj().T * np.abs(Q).sum(0)[:, None]; big = float(np.abs(X).sum(0).max()); del X
        def bordered(F): B = np.zeros((n + k, n + k), complex); B[:n, :n] = F; B[:n, n:] = Un; B[n:, :n] = V; return B
        Bh = bordered(F0); Xh = np.linalg.inv(Bh); Xh = Xh * 2.1 if mutate == "inverse" else Xh; col = np.abs(Xh).sum(0) * (1 + 1e-10); top_ = float(col.max()); N0 = -(Xh @ Bh); N0[np.arange(n + k), np.arange(n + k)] += 1; nb = np.abs(N0).sum(0) + g4(n + k) * (col @ np.abs(Bh) + 1); v = np.zeros((n + k, int(far.sum()))); small = np.zeros(int(far.sum()))
        # orders whose size is below a small share are bounded by |X| |K_mk| instead of the product
        for m in range(mx + 1):
            for a in range(Kh):
                C = co[m, a].astype(complex); w = col[:n] @ np.abs(C)
                if w.max() < 2e-4 and m + a: nb[:n] += w[inc]; small += w[far]; continue
                A = Xh[:, :n] @ C; A = np.abs(A); v += A[:, far]
                if m + a: nb[:n] += A[:, inc].sum(0)
        rest = top_ * lost + g4(n + k) * top_ * Am * o["op"] * 4; nb[:n] += rest; nu = float(nb.max()) * (1 + 1e-9); info = dict(nu=nu, X=big, Xh=top_, lost=lost)
        if nu >= 0.9: return None, dict(info, near=9.0)
        c0 = co[0][:, :, inc].astype(complex); Bi = [bordered(np.eye(n) - np.tensordot(tk(y), c0, 1)) for y in s.y]; Xi = [np.linalg.inv(B) for B in Bi]; del Bi, co, blk, c0; D = int(kw.get("D", 45)); t1 = time.time()
        jobs = [("columns", i, l, r, Xi[i], Un, V, D) for i in range(ny)] + [("rows", i, l, r, Xi[i], Un, V, D) for i in range(ny)]; res = list(pool.map(_side, jobs)); cs, rs = res[:ny], res[ny:]; del Xi
        full = lambda q: (lambda K: np.stack([np.concatenate([v_, np.zeros((K - len(v_),) + v_.shape[1:], complex)]) for v_ in q]))(max(len(v_) for v_ in q)); La = lebesgue(ny); C, Mn = s.C, to_mono(ny); n1 = lambda q: np.abs(mix(C, q)).sum((1, 2, 3)) if q.ndim == 5 else np.abs(mix(C, q)).sum((1, 2)); cheb1 = lambda q: np.array([np.abs(c).reshape(-1, c.shape[-1]).sum(0).max() for c in mix(C, q)])
        zs, d, ze = (full([c[i] for c in cs]) for i in range(3)); bz = [np.max([c[3][i] for c in cs], 0) for i in range(4)]; y, p, th, et = (full([c[i] for c in rs]) for i in range(4)); by = [np.max([c[4][i] for c in rs], 0) for i in range(4)]; qf, ef = full([c[5] for c in rs]), np.max([c[6] for c in rs], 0); dq, dz = qf.shape[1], zs.shape[1]
        # between the nodes in y: the products' orders beyond Ny, in norms
        cn, L = s.cn, s.Lm; cz, cd, ce = cheb1(zs), cheb1(d), cheb1(ze); ka = max(1.5 / s.wmin, 1 / 0.7); wd = np.concatenate([[(0.9 + r) / (0.9 - 2 * r) + 0.1], ka * 1.3 * s.cw[1:]]); ap = np.array([Am, 1.3 * s.h]); hp = np.array([1.1, s.h * 2 * s.N]); em = np.array([1.0, s.h]); al = lambda *q: alias(ny, *q); Un1 = np.abs(Un).sum(0).max(); rh = s.rho; bm = beta / rh
        a1 = al(wd, cz) * (1 + Un1) + al(ap, cn["G"], cd) * rh / 2 + al(ap, cn["c"], ce); a2 = al(wd, ce) + bm * (al(cn["W"], cd) * rh / 2 + al(cn["c"], cz)); a3 = al(hp, cd) + al(em, cn["Y1"], cz) + al(em, cn["Z1"], ce) + al(em, cn["R1"], cd); q_ = o["q"]
        r1, r2, r3, r4 = (La * b_ + 2 * a_ for b_, a_ in zip(bz, (a1, a2, a3, 0.0))); dd = (r3 + nn["Z1"] * r2) / (1 - q_); de = beta * nn["W"] * dd / 2 + r2; rz = (r1 + r4 + Am * (rh * nn["G"] / 2 * dd + nn["c"] * de)) * (1 + 1e-9)
        mostc = lambda q: np.array([np.abs(c).reshape(len(c), -1).max(1).sum() for c in mix(C, q)]); cy, cp, ct, ch = (mostc(q) for q in (y, p, th, et)); aP = al(wd, cp) + al(ap, cy); aT = al(wd, ct) + bm * (al(cn["c"], cp) + al(cn["Z1"], ch)); aE = al(hp, ch) + al(em, cn["G"], cp) * rh / 2 + al(em, cn["W"], ct) * rh / 2 + al(em, cn["R1"], ch); aK = al(cn["Y1"], ch) + al(cn["c"], ct)
        bp_, bt, be = (La * b_ + 2 * a_ for b_, a_ in zip(by[:3], (aP, aT, aE))); dh = (bp_ * o["back"] + bt * nn["W"] * rh / 2 + be) / (1 - q_); dt = beta / rh * (bp_ * nn["c"] + dh * nn["Z1"]) + bt; eK = dh * nn["Y1"] + dt * nn["c"]; ry = (La * by[3] + float(eK.sum()) + 2 * k * aK) * (1 + 1e-9); eq0 = eK + La * ef + 2 * aK
        say(f"  thin {time.time() - t1:.0f} s ({max(c[5] for c in cs):.0f}, {max(c[8] for c in rs):.0f}), orders {dz - 1}, {dq - 1}; residuals: columns {rz.max():.1e} (nodes {max(b_.max() for b_ in bz):.1e}, first {max(c[4] for c in cs):.1e}, between {max(a1, a2, a3):.1e}), rows {ry.max():.1e} (nodes {max(b_.max() for b_ in by):.1e}, between {max(aP, aT, aE, aK):.1e})")
        # Z, Y, s and q as polynomials in x and y
        zm, ym, qm = mix(Mn, zs), mix(Mn, y), mix(Mn, qf); Zn = np.abs(zm).sum((0, 1)).sum(0) * (1 + 1e-9) + top_ * rz / (1 - nu); Yp = np.abs(ym).sum((0, 1)) * (1 + 1e-9); yb = Yp.sum(0) + float(ry.max()) * col / (1 - nu); vs = v.sum(0) * (1 + 1e-9) + rest + small; ec = float(yb.max()) * rz * (1 + 1e-9) + 60 * U * k * La * np.abs(zs[:, :, n:]).sum((1, 2)).max(0); es = float(ec.max())
        reg = vs + (nb @ v + nu * (rest + small)) / (1 - nu); S = zm[:, :, n:].transpose(1, 0, 2, 3); "keep" in kw and np.savez(kw["keep"], S=S, es=es); dropped = 0.0
        for ax in (1, 0):                                                  # the last orders are rounding; without them the series of the inverse is short
            size = np.abs(S).sum(2).max(-1).sum(1 - ax); past = np.append(size[::-1].cumsum()[::-1], 0.0); top = max(2, int(np.argmax(past <= 0.1 * es))); dropped += float(past[top]); S = S[:, :top] if ax else S[:top]
        es += dropped * (1 + 1e-9); got = inverse_poly(S)
        if got is None: return None, dict(info, near=9.0, es=es)
        W, trunc = got; aW = np.abs(W).sum((0, 1)); nW = float(aW.sum(0).max()); eps = es * nW / (1 - trunc); info.update(sinv=nW, es=es, eps=eps, trunc=trunc, orders=[dz - 1, dq - 1, len(W) - 1, W.shape[1] - 1])
        if eps > 0.2: return None, dict(info, near=9.0)
        qx = qm.transpose(1, 0, 2, 3); aq = np.abs(qx).sum((0, 1)); eq = float(ry.max()) * vs / (1 - nu) + float(eq0.sum()) + 60 * U * La * aq.sum(0); acc = np.zeros((len(W) + len(qx) - 1, W.shape[1] + qx.shape[1] - 1, k, qx.shape[3]), complex)
        for a in range(len(W)):
            for b in range(W.shape[1]):
                if np.abs(W[a, b]).max() > 1e-14 * nW * 1e-6: acc[a:a + len(qx), b:b + qx.shape[1]] += np.matmul(W[a, b], qx)
                else: eq = eq + np.abs(W[a, b]).sum(0).max() / nW * aq.sum(0)
        x = np.abs(acc).sum((0, 1)) + (4e-16 * (W.shape[0] * W.shape[1] + k + 4) * aW @ aq + nW / (1 - trunc) * (trunc * aq.sum(0) + eq)) * (1 + 1e-9); sing = Zn @ x + float(Zn.max()) * eps / (1 - eps) * x.sum(0)
        # X'A on the block, and what the box leaves out
        Y2 = (Yp + float(ry.max()) * col / (1 - nu))[:, :n]; ZW = Zn @ aW; bd = lambda T: T.sum(0); XX = (col[:n] / (1 - nu) + ZW @ Y2 + (float(ZW.max()) * trunc + float(Zn.max()) * eps * (1 + trunc)) / (1 - trunc) / (1 - eps) * (aW.sum(0) @ Y2 + bd(Y2)) + float(Zn.max()) * nW * trunc / (1 - trunc) * bd(Y2)) * s.get_block(Aup) * (1 + 1e-9); XA = max(Am, float(XX.max())); mr = np.tile(abs(s.mb), s.J + 1); chi = {m: max(Am, float(XX[mr >= m].max())) for m in range(1, s.M + 1, 2)}; chi[s.M + 2] = 0.0; into = lambda T, z: sum((chi[m] - chi[m + 2]) * T(z - m) for m in range(1, s.M + 1, 2))   # paths from a harmonic >= z into the block: those that end at |mu| = m shift by z - m or more, and weigh chi[m] or less
        big_n = {q: nn[q] + s.err[q] for q in NAMES}; kap = max(1.5 / s.wmin, 1 / 0.7); g = 1 + 2 * kap * s.dw + 1e-15; o2 = s.ops(beta * g, n=big_n); err = XA * (o2["op"] * g - o["op"]) * (1 + 1e-9); T, TJ = s.tails(sg); mc = abs(s.mc); aN = (1 + e * (2 * s.N1 + 3)) / (2 * s.N1 + 3 + sg)
        cut = np.array([Am * T(L + 1 - m) + into(lambda k: T(L + 1 - m + k), L + 1) + aN * TJ(s.N1 - j) for j, m in zip(s.jc, mc)]); total = zo + cut + err; total[far] += (reg + sing) * (1 + 1e-9); high, wide, z = s.outside(sg, max(0.0, l.imag + r - s.wmin), s.J, s.M2, into(T, s.M2 + 2), o2, T, s.M); high += err; wide += err; near = float(total.max()); at = int(total.argmax())
        info.update(near=near, high=high, wide=wide, at=[int(s.jc[at]), int(s.mc[at])], XA=XA, land=float(into(T, s.M2 + 2)), out=float(zo.max()), regular=float(reg.max()), border=float(sing.max()), cuts=float(cut.max()), errors=float(err), seconds=time.time() - t0); return (info if max(near, high, wide) < goal else None), info
    def get_block(s, A): return A[:s.J + 1][:, s.ib].ravel()

    def outside(s, sg, hat, J, M2, land, o, T, M):
        """the columns j >= J + 2, and |mu| > M2 with j <= J + 1; land bounds the paths that end in the block"""
        n = o["n"]; e = s.emax; rh = s.rho; beta = max(1.0, 2 / (2 + sg)); Am = (1 + e) / (1 + sg); high = (1 + e * (2 * J + 3)) / (2 * J + 3 + sg) * (beta * n["c"] ** 2 / rh + o["d0"] * o["back"] / (J + 3)); best = (np.inf, 0)
        for z in range(4, M2 - 2):
            x = (M2 + 1 - z) * s.wmin - hat
            if x <= 1: break
            y = 1 / (2 * x) + (1 + max(0.0, -sg)) / x ** 2; v = y * (n["c"] ** 2 / rh + o["d0"] * n["c"] * n["W"] / 2) + rh / 2 * n["G"] * o["d0"] / x + e * max(1.0, 1 / (1 + sg)) * o["op"] + Am * T(z + 1) + land; best = min(best, (v, z))
        return float(high), float(best[0]), best[1]


def inverse_poly(S, bits=300, most=90):
    """W(x, y) with S W = 1 + a rest on |x|, |y| <= 1 for S(x, y) = sum S[m, a] x^m y^a: float arrays [m, a] and a bound of the rest; None if the series does not settle. W is any polynomial; the rest is an enclosure"""
    from flint import acb, acb_mat, arb, ctx
    k = S.shape[-1]; old, ctx.prec = ctx.prec, bits; Ky = S.shape[1]; Kw = int(kw.get("Kw", Ky + 6))
    try:
        mat = lambda x: acb_mat(k, k, [acb(float(v.real), float(v.imag)) for v in x.ravel()]); size = lambda A: max(float(sum((abs(A[i, j]).upper() for i in range(k)), arb(0))) for j in range(k)); num = lambda A: np.array([[complex(A[i, j].mid()) for j in range(k)] for i in range(k)]); amp = np.abs(S).sum(-2).max(-1); P = {(m, a): mat(S[m, a]) for m in range(len(S)) for a in range(Ky)}
        W = {(0, 0): P[0, 0].inv().mid()}; first = size(W[0, 0]); neg = -W[0, 0]; m = 0; tiny = 1e-24 * first; sz = {(0, 0): first}
        while True:
            worst = 0.0
            for a in range(Kw):
                if (m, a) == (0, 0): worst = first; continue
                acc = acb_mat(k, k)
                for i in range(min(m, len(S) - 1) + 1):
                    for b in range(min(a, Ky - 1) + 1):
                        if (i, b) != (0, 0) and (m - i, a - b) in W and amp[i, b] * sz[m - i, a - b] * first > 1e-2 * tiny: acc += P[i, b] * W[m - i, a - b]
                w = (neg * acc).mid(); sz[m, a] = size(w); W[m, a] = w; worst = max(worst, sz[m, a])
            if m >= 3 and worst < 1e3 * tiny: break
            if m >= most or worst > 1e8 * first: return None
            m += 1
        Mw = m; rest = arb(0)
        for t in range(Mw + len(S)):
            for a in range(Kw + Ky - 1):
                acc = acb_mat(k, k); lost = 0.0
                for i in range(max(0, t - Mw), min(t, len(S) - 1) + 1):
                    for b in range(max(0, a - Kw + 1), min(a, Ky - 1) + 1):
                        if amp[i, b] * sz[t - i, a - b] > 1e-22: acc += P[i, b] * W[t - i, a - b]
                        else: lost += amp[i, b] * sz[t - i, a - b] * (1 + 1e-9)
                if t == a == 0: acc -= acb_mat(k, k, [int(i == j) for i in range(k) for j in range(k)])
                rest += size(acc) + lost
        rest = float(rest) * (1 + 1e-9); out = np.zeros((Mw + 1, Kw, k, k), complex)
        for (m, a), w in W.items(): out[m, a] = num(w)
        return None if not rest < 1e-3 else (out, rest)
    finally: ctx.prec = old


# ---------------------------------------------------------------- commands
def moved_by(n, r, e, R, k, digits=50):
    """bounds of |f' - f| for the fields f at every Y' with |Y' - Y| <= R and 1/|a + i mu w'| <= k/|a + i mu w|: the recursion of nk_point.grow in 50 digits, where the differences need no allowance for rounding"""
    import mpmath as mp
    with mp.workdps(digits):
        n = {q: mp.mpf(float(v)) for q, v in n.items()}; r, e, R, k = (mp.mpf(float(v)) for v in (r, e, R, k)); t = e / (1 - e); y = n["Y"] + R; p = lambda y, z: (y * y + e * r * z * z) / 2; maj = lambda y, z, E: p(y, z) + t * r * E * (p(y, z) + E)
        base = maj(n["Y"], n["Z"], n["E"]); W = lambda d: n["c"] * (mp.exp(r * d / 2) * y - n["Y"]); Z = lambda d: k * (n["Z"] + W(d) / r); step = lambda d: maj(y, Z(d), n["E"] + d) - base; d = mp.mpf(0)
        for _ in range(400):
            new = step(d); assert new < 200, "E's equation does not contract"
            if abs(new - d) <= new * mp.mpf("1e-9"): break
            d = new
        d = new * (1 + mp.mpf("1e-6")); assert step(d) <= d and step(1.01 * d) - step(d) <= 0.0099 * d, "E's equation does not contract"
        c, z, E = n["c"] * mp.exp(r * d / 2), Z(d), n["E"] + d; P = n["P"] + p(y, z) - p(n["Y"], n["Z"]); f = lambda E: 1 + t * r * E
        out = dict(c=c - n["c"], W=W(d), G=c * z - n["c"] * n["Z"], Y1=y * f(E) - n["Y"] * f(n["E"]), Z1=e * r * (f(E) * z - f(n["E"]) * n["Z"]), R1=t * r * (P + 2 * E - n["P"] - 2 * n["E"])); return {q: float(v) * (1 + 1e-12) for q, v in out.items()}


def _state(a):
    lo, hi, K, folder, J, M, x = a; import nk_box; from fractions import Fraction; b = nk_box.Box(Fraction(lo), Fraction(hi), K, folder, J, M); x = Fraction(x); p = b.point(x); b.read(p); b.at(p, x); st = p.st; st.derivative_fields(); f, e = {}, {}
    for k in NAMES + ("Y",): f[k], e[k] = getattr(st, k).floats()
    out = dict(f=f, e=e, w=float(st.w), x=float(x))
    if x == 0:                                                       # the ellipses and the poles of H, as in nk_box.py
        from types import SimpleNamespace; ex = nk_box.nk_point.Exact(st); ns = SimpleNamespace(e0=float(st.e), w0=float(st.w), rf=float(st.rho)); h, ec, t_ = float(b.h) * (1 + 1e-12), float(p.e), np.arange(K); Kf = int(kw.get("Kf", 12)); err = {k: (np.inf, 0) for k in NAMES}
        for R in (4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 27, 30):
            al = (R + 1 / R) / 2; t = np.array([(R ** float(m) + R ** -float(m)) / 2 for m in t_]) * (1 + 1e-9); t1 = np.where(t_ > 0, t + 1, 0); low, high = ec - h * al, ec + h * al; last = 1 + min(low, 0) * (2 * ex.N + 1)
            if last <= 0.05 or high > 0.2: continue
            g = b.change(ex, ns, h * al, float(b.normY() @ t1), float(b.aw @ t1), 0.0, 1.0, low, (1 + high) / last)
            if g:
                for k in NAMES: err[k] = min(err[k], (4 * g[k] * R ** -float(Kf - 1) / (R - 1), R))
        tau = np.inf; k2 = np.where(t_ > 0, 2.0, 0.0); y1, w1 = lambda q: float(b.normY(0.0, q) @ k2), float(b.aw @ k2)
        for q in np.arange(1.7, 1.15, -0.05):
            u = b.change(ex, ns, h, y1(q), w1, 0.0, q, float(b.a)); v = b.change(ex, ns, h, y1(1.0), w1, 0.0, 1.0, float(b.a))
            if not u or not v: continue
            e1 = float(b.b) / (1 - float(b.b)); rf = ns.rf; TE = q ** -float(ex.N + 1) * (u["P"] + e1 * rf * q * u["E"] * (u["P"] + u["E"])); qq = v["Z1"] * v["W"] / 2 + v["R1"]
            if qq > 0.9: continue
            dE = 1.01 * TE / (1 - qq); dc = 1.01 * v["c"] * rf * dE / 2; dW = dc * v["Y"]; dZ = 1.05 * dW / rf; dG = 1.01 * (dc * v["Z"] + v["c"] * dZ); dP = 1.01 * float(b.b) * rf * v["Z"] * dZ; new = dict(c=dc, W=dW, G=dG, Y1=e1 * rf * dE * v["Y"], Z1=float(b.b) * rf * ((1 + e1 * rf * v["E"]) * dZ + 1.01 * e1 * rf * dE * v["Z"]), R1=e1 * rf * (dP + 2.01 * dE))
            if max(new.values()) < tau: tau = max(new.values()); keep = new
        R = float(kw["radius"]); v = b.change(ex, ns, h, y1(1.0), w1, 0.0, 1.0, float(b.a)); out.update(err=err, tau=keep, moved=moved_by(v, ns.rf, float(b.b), R, 1 / (1 - 1.01 * R / ns.w0) + 1e-15), ec=str(b.c), h=str(b.h))
    return out


def fields(a):
    from fractions import Fraction; lo, hi, K, folder, J, M, name = a[0], a[1], int(a[2]), a[3], int(a[4]), int(a[5]), a[6]; Kf, Ny = int(kw.get("Kf", 12)), int(kw.get("Ny", 9)); t0 = time.time(); xs = [str(Fraction(float(v))) for v in nodes(Kf)] + ["0"]
    with ProcessPoolExecutor(int(kw.get("procs", 6)), mp_context=get_context("spawn")) as pool: st = list(pool.map(_state, [(lo, hi, K, folder, J, M, x) for x in xs]))
    c = st.pop(); C = to_cheb(Kf); y = nodes(Ny); T = np.cos(np.arange(Kf)[None] * np.arccos(y)[:, None]); out = {}; err = []; La = lebesgue(Kf); lb = lebesgue(Ny); print(f"[{time.time() - t0:.0f} s] {Kf} states and the center")
    for k in NAMES + ("Y",):
        co = mix(C, np.stack([v["f"][k] for v in st])); out[k] = mix(T, co); s = np.array([np.abs(v).sum() for v in co]); err_ = [2 * s[Ny:].sum(), La * lb * max(v["e"][k] for v in st), 40 * U * lb * La * s.sum()]
        if k in NAMES: err_ += [lb * c["err"][k][0], lb * (1 + La) * c["tau"][k], c["moved"][k]]; err.append(sum(err_) * (1 + 1e-9)); print(f"{k:3s} norms of the orders in y: " + " ".join(f"{v:.1e}" for v in s) + f"; errors: orders beyond Ny {err_[0]:.1e}, states {err_[1]:.1e}, rounding {err_[2]:.1e}, between nodes {err_[3]:.1e} (ellipse {c['err'][k][1]}), H beyond the box {err_[4]:.1e}, radius {err_[5]:.1e}")
    wc = mix(C, np.array([v["w"] for v in st])); ec, h = Fraction(c["ec"]), Fraction(c["h"]); dw = float(kw["radius"]) + 2 * np.abs(wc[Ny:]).sum() + 1e-14; print("w:", " ".join(f"{abs(v):.1e}" for v in wc), f"; error {dw:.1e}")
    np.savez(name, **out, w=mix(T, wc), e=np.array([float(ec + h * Fraction(float(v))) for v in y]), ec=float(ec), h=float(h), rho=float(Fraction(kw.get("rho", "41/1024"))), R=float(kw["radius"]), err=np.array(err), dw=dw, box=f"{lo} {hi} {K} rho {kw.get('rho', '41/1024')} radius {kw['radius']}"); return 0


def check(a):
    """K h = h for the two known modes, h = Y_theta at lam = 0 and (2T + 1 + w d_theta) Y at lam = 1, at three e of the box"""
    s = Fields(a[0], int(a[1]), int(a[2])); bad = 0
    for i in (0, s.Ny // 2, s.Ny - 1):
        Y = s.Y[i]; h = Y.shape[1] // 2; j = np.arange(len(Y))[:, None]; m = np.arange(-h, h + 1)[None]; ok = abs(s.o) <= h
        for lam, H in ((0.0, 1j * m * Y), (1.0, (2 * j + 1 + 1j * m * s.w[i]) * Y)):
            g = s.node(i, complex(lam), 0.0); z = np.zeros((g.N, len(s.o), 1), complex); k = min(g.N, len(H)); z[:k, ok, 0] = H[:k][:, s.o[ok] + h]; d, ze = g.inner(mul(g.T["c"], z), mul(g.T["Y1"], z), 0.0, 6); K = g.Kout(d, ze, 0.0); b = K[:s.J + 1][:, s.ib] - z[:s.J + 1][:, s.ib]; v = np.abs(b).sum() / np.abs(z).sum(); bad += v > float(kw.get("tol", 1e-8)); print(f"D {2 + 1 / s.e[i]:.1f} lam {lam:.0f}: |K h - h|/|h| on the block {v:.1e}")
    print("PASS" if not bad else "FAIL"); return 1 if bad else 0


CODE = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:12]


def run(a):
    J, M = int(a[1]), int(a[2]); s = Piece(a[0], J, M); t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True); re, p, q, goal, file = float(kw["re"]), float(kw["from"]), float(kw["to"]), float(kw.get("goal", 0.97)), kw["out"]; r = float(kw.get("r", 0.05)); t = p
    if os.path.exists(file):
        for v in map(json.loads, open(file)): t, r = v["to"], v["r"]
    say(f"code {CODE}, fields {s.sha}: {s.box}; block {s.n}, {len(s.jc)} columns, |mu| <= {s.M2}, box {s.N1}, {s.Lm}; e {s.emin:.3e} to {s.emax:.3e}; w {s.wmin:.6f} to {s.wmax:.6f}; q {s.ops(1.06)['q']:.1e}, Op {s.ops(1.06)['op']:.1f}; field errors " + " ".join(f"{k} {v:.1e}" for k, v in s.err.items()))
    for v in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"): os.environ[v] = "1"
    with ProcessPoolExecutor(int(kw.get("procs", 8)), mp_context=get_context("spawn"), initializer=_start, initargs=(a[0], J, M)) as pool:
        while t < q * (1 - 1e-13):
            h = min(r, (q - t) / 2, 0.29 + re); h = (q - t) / 2 if q - t - 2 * h < 1e-3 else h; h = float(np.float32(h)); l = complex(re, t + h * (1 - 1e-6)); ok, i = s.piece(l, h, goal, pool, say); line = ", ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in i.items())
            if ok is None: say(f"  refused at {l:.5f}, r {h:.4f}: {line}"); r = 0.7 * h; assert r > 2e-3; continue
            to = l.imag + h * (1 - 1e-6); rec = dict(code=CODE, fields=s.sha, box=s.box, J=J, M=M, M2=s.M2, Lm=s.Lm, N1=s.N1, mutate=mutate, re=re, l=[l.real, l.imag], r=h, frm=t, to=to, **i)
            with open(file, "a") as g: g.write(json.dumps(rec) + "\n")
            say(f"{t:.5f} to {to:.5f}: {line}"); t = to; r = min(1.4 * h, h * 0.62 / max(i["nu"], 0.2), float(kw.get("rmax", 0.2)))
            if "one" in kw: return 0
    say("stretch done"); return 0


def sides(a):
    s = Piece(a[0], int(a[1]), int(a[2])); re = float(kw["re"]); big = {k: s.nn[k] + s.err[k] for k in NAMES}; o = s.ops(max(1.0, 2 / (2 + re)) * (1 + 4 * s.dw), n=big); T, _ = s.tails(re); hi, wi, z = s.outside(re, 0.0, int(kw.get("Jf", 150)), int(kw.get("Mf", 201)), 0.0, o, T, 0); o1 = s.ops(1.0, n=big); n, e = big, s.emax; b = 2.0
    size = lambda R: (1 / (4 * R - 3) + e) * (n["c"] ** 2 / s.rho + o1["d0"] * n["c"] * n["W"] / 2) + (1 / (1 + R) + e) * s.rho * n["G"] * o1["d0"] / 2
    while size(b) >= 1 and b < 1e6: b *= 1.05
    print(f"|K| <= {size(b):.4f} for Re lam >= {b:.1f}; for Re lam >= {re} the columns beyond the powers {int(kw.get('Jf', 150)) + 1} and the harmonics {kw.get('Mf', 201)} have norms below {hi:.4f}, {wi:.4f}"); ok = b < 1e6 and max(hi, wi) < 1; print("PASS" if ok else "FAIL"); return 0 if ok else 1


def join(a):
    s = Fields(a[0], 10, 5); re = float(kw["re"]); rec = sorted((json.loads(v) for f in a[1:] for v in open(f)), key=lambda v: v["frm"]); same = {(v["code"], v["fields"], v["J"], v["M"], v["M2"], v["Lm"], v["N1"], v["re"], str(v["mutate"])) for v in rec}; assert len(same) == 1 and rec[0]["fields"] == s.sha and rec[0]["re"] == re, "records of different runs"
    at = 0.0; worst = 0.0; ok = True
    for v in rec: ok &= v["l"][1] - v["r"] <= at and v["l"][0] == re and v["frm"] <= at + 1e-9; worst = max(worst, v["near"], v["high"], v["wide"]); at = max(at, v["l"][1] + v["r"] * (1 - 1e-7))
    ok &= at >= s.wmax and worst < 1; n = [("infinity" if e <= 0 else f"{2 + 1 / e:.2f}") for e in (s.emax, max(s.emin, 0.0))]; print(f"{'NO MODE' if ok else 'NOT SHOWN'} on Re lam = {re} for every real D from {n[0]} to {n[1]}: {len(rec)} pieces to Im lam = {at:.6f} (w up to {s.wmax:.6f}), largest column {worst:.4f}, code {rec[0]['code']}"); return 0 if ok else 1


if __name__ == "__main__":
    args = [v for v in sys.argv[1:] if not v.startswith("--")]; sys.path.insert(0, HERE); sys.exit(dict(fields=fields, check=check, run=run, sides=sides, join=join)[args[0]](args[1:]))
