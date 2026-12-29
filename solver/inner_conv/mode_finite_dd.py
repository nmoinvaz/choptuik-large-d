#!/usr/bin/env python3
"""mode_finite_dd.py: the pencil of mode_finite.py at finite D in double-double, its growing rates and their winding (#1326).

A of lam x = -A x on x = (y, z) is the one of mode_finite.py: odd harmonics |mu| <= M, powers v^0..v^J scaled by s^j, with eps and gam eliminated.  Here the background
series come from the state's decimal digits in python-flint balls, rounded once to double-double, and A is formed in double-double: every operator is a product by a
series (a Toeplitz matrix in the harmonics, lower triangular in the powers), a bidiagonal one, or a forward substitution, applied to the unit vectors of the columns of
A.  A has the symmetry A R = R A (R x)_mu = conj(x_-mu), so the columns of the odd harmonics mu > 0 give the rest.  The columns of the power g are kept as the row block
g of T = A^T, which is what multidouble's HessenbergCLu wants (nonzero from the block g - 1 on).

    mode_finite_dd.py build STATE --J= --M= --out=DIR [--frac=0.85 | --s=] [--procs=N] [--chunk=8]       A of the block, as DIR/T_<g>.npy and DIR/meta.json
    mode_finite_dd.py check [STATE] [--J=--M=] [--mutate=term|f64]                                       A against mode_finite.py's float64 operator, a flint-exact one, the known vectors
    mode_finite_dd.py spectrum DIR [--starts=FILE | --around=re+imj,...] [--walk=0.25,0.125]            roots (Newton on the eigenpair, dd residual), known modes, winding
"""
import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import multidouble as md
from flint import acb, acb_poly, arb, ctx

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
BLOCK = 3800


def say(*a):
    print(*a, flush=True)


# ---- double-double helpers on arrays of four parts [re_hi, re_lo, im_hi, im_lo] -------------------------------------------------------------------------------


def dd_of(x):
    hi = float(x)
    return hi, float(x - arb(hi))


def acb_parts(z):
    a, b = dd_of(z.real), dd_of(z.imag)
    return a[0], a[1], b[0], b[1]


def _f(fn, *arrs):
    """md.add / sub / mul on arrays of any (broadcast) shape"""
    shape = np.broadcast_shapes(*(a.shape for a in arrs))
    flat = [np.ascontiguousarray(np.broadcast_to(a, shape)).ravel() for a in arrs]
    h, l = fn(*flat)
    return h.reshape(shape), l.reshape(shape)


def cadd(a, b, sign=1):
    f = md.add if sign > 0 else md.sub
    re = _f(f, a[0], a[1], b[0], b[1]); im = _f(f, a[2], a[3], b[2], b[3])
    return [re[0], re[1], im[0], im[1]]


def cmul(a, b):
    """elementwise complex double-double product of broadcastable arrays"""
    p1 = _f(md.mul, a[0], a[1], b[0], b[1]); p2 = _f(md.mul, a[2], a[3], b[2], b[3])
    p3 = _f(md.mul, a[0], a[1], b[2], b[3]); p4 = _f(md.mul, a[2], a[3], b[0], b[1])
    re = _f(md.sub, p1[0], p1[1], p2[0], p2[1]); im = _f(md.add, p3[0], p3[1], p4[0], p4[1])
    return [re[0], re[1], im[0], im[1]]


def rmul(a, r):
    """the complex array a times the real double-double r = (hi, lo)"""
    re = _f(md.mul, a[0], a[1], r[0], r[1]); im = _f(md.mul, a[2], a[3], r[0], r[1])
    return [re[0], re[1], im[0], im[1]]


def zeros_like(a):
    return [np.zeros_like(x) for x in a]


def conj(a):
    return [a[0], a[1], -a[2], -a[3]]


def to_c(a):
    return a[0] + 1j * a[2]


def real_dd(x):
    """a real double-double scalar array from a list of arb"""
    v = np.array([dd_of(t) for t in x])
    return v[:, 0].copy(), v[:, 1].copy()


def cmatmul(A, B):
    """complex double-double product of A (n, m) and B (m, k), each four arrays, the inner dimension split to at most BLOCK"""
    n, m = A[0].shape; k = B[0].shape[1]; out = None
    for m0 in range(0, m, BLOCK):
        sl = slice(m0, min(m, m0 + BLOCK))
        a = [np.ascontiguousarray(x[:, sl]) for x in A]; b = [np.ascontiguousarray(x[sl]) for x in B]
        rr = md.dd_matmul(a[0], a[1], b[0], b[1]); ii = md.dd_matmul(a[2], a[3], b[2], b[3])
        ri = md.dd_matmul(a[0], a[1], b[2], b[3]); ir = md.dd_matmul(a[2], a[3], b[0], b[1])
        re = md.sub(rr[0].ravel(), rr[1].ravel(), ii[0].ravel(), ii[1].ravel()); im = md.add(ri[0].ravel(), ri[1].ravel(), ir[0].ravel(), ir[1].ravel())
        part = [re[0].reshape(n, k), re[1].reshape(n, k), im[0].reshape(n, k), im[1].reshape(n, k)]
        out = part if out is None else cadd(out, part)
    return out


# ---- the background in balls ---------------------------------------------------------------------------------------------------------------------------------


def state_D(path):
    name = os.path.basename(path)[:-4]
    return name.split("_")[1][1:]


class Background:
    """the series of mode_finite.State.series in flint balls (acb_poly, index mu + L), from the state's decimal digits; prec bits"""

    def __init__(s, path, J, prec=256):
        old = ctx.prec; ctx.prec = prec
        try:
            s._build(path, J, prec)
        finally:
            ctx.prec = old

    def _build(s, path, J, prec):
        data = open(path, "rb").read(); s.sha = hashlib.sha256(data).hexdigest(); t = data.split()
        s.Ms, s.Js = int(t[0]), int(t[1]); s.K = (s.Ms + 1) // 2; s.L = L = s.Ms + 1
        s.a_text, s.w_text = t[2].decode(), t[3].decode(); s.a_f, s.w_f = float(t[2]), float(t[3])
        s.D_text = state_D(path); s.J = J; s.prec = prec
        assert J <= s.Js
        a = arb(s.a_f); s.a_ball = a; s.w_ball = arb(s.w_text)
        D = arb(s.D_text); e = 1 / (D - 2); e1 = 1 / (D - 3); s.e, s.e1 = e, e1
        zero = acb(0); N = 2 * L + 1
        pad = lambda co: acb_poly(list(co) + [zero] * (N - len(co)))
        cut = lambda p: acb_poly((p.coeffs() + [zero] * (3 * L + 1))[L:3 * L + 1])
        raw = t[4:]; K = s.K
        Y = [[zero] * N for _ in range(J + 2)]; Z = [[zero] * N for _ in range(J + 2)]
        for j in range(min(J + 2, s.Js + 1)):
            for part, A in ((0, Y), (1, Z)):
                for i in range(K):
                    base = j * 4 * K + part * 2 * K + i * 2
                    z = acb(arb(raw[base].decode()), arb(raw[base + 1].decode())); m = 2 * i + 1
                    A[j][L + m] = z; A[j][L - m] = z.conjugate()
        Y = [acb_poly(v) for v in Y]; Z = [acb_poly(v) for v in Z]
        zz = [cut(sum((Z[i] * Z[k - i] for i in range(k + 1)), acb_poly([]))) for k in range(J + 1)]
        uZZ = []; acc = acb_poly([])
        for k in range(J + 1):
            uZZ.append(acc * acb(a)); acc = acc + zz[k]
        E = [None] * (J + 1); X = [None] * (J + 1); Q2 = [None] * (J + 1); uE = [None] * (J + 1); c = [None] * (J + 2)
        c[0] = acb_poly([zero] * L + [acb(1)] + [zero] * L); cum = acb_poly([])
        for k in range(J + 1):
            q = (cut(sum((Y[i] * Y[k - i] for i in range(k + 1)), acb_poly([]))) + uZZ[k] * acb(e)) * acb(arb(1) / 2)
            uE[k] = cum * acb(a); h = q
            if k:
                h = h + cut(sum((uE[l] * X[k - l] for l in range(1, k + 1)), acb_poly([]))) * acb(e1) + E[k - 1] * acb(2 * e1 * (k - 1))
            E[k] = h * acb(1 / (1 + 2 * e1 * (1 + k))); X[k] = q - E[k]; Q2[k] = q; cum = cum + E[k]
            g = cut(sum((c[i] * E[k - i] for i in range(k + 1)), acb_poly([]))) * acb(a / 2) + c[k] * acb(2 * k)
            if k > 1:
                g = g - c[k - 1] * acb(k - 1)
            c[k + 1] = g * acb(1 / arb(k + 1))
        c = c[:J + 1]; W = []; B = []
        for k in range(J + 1):
            w = Z[k] * acb(1 + e * (1 + 2 * k))
            if k:
                w = w + (cut(sum((uE[l] * Z[k - l] for l in range(1, k + 1)), acb_poly([]))) - Z[k - 1] * acb(2 * (k - 1))) * acb(e)
            W.append(w)
            b = cut(sum((E[i] * Y[k - i] for i in range(k + 1)), acb_poly([]))) - Y[k] * acb(4 * k / a)
            if k < J:
                b = b + Y[k + 1] * acb(2 * (k + 1) / a)
            if k > 1:
                b = b + Y[k - 1] * acb(2 * (k - 1) / a)
            B.append(b)
        G = [Q2[k] - E[k] * acb(2) for k in range(J + 1)]
        def cumsum(F):
            out = []; acc = acb_poly([])
            for k in range(J + 1):
                out.append(acc * acb(a)); acc = acc + F[k]
            return out
        s.ser = dict(Y=Y[:J + 1], Z=Z[:J + 1], E=E, c=c, uE=uE, W=W, B=B, G=G, uZ=cumsum(Z), uG=cumsum(G))


def coef_array(polys, L, factor, s_ball, prec):
    """dd parts [4, J + 1, 2L + 1] of factor * s^k * polys[k] coefficients (mu + L), the balls rounded once; also the largest radius"""
    old = ctx.prec; ctx.prec = prec
    try:
        J1 = len(polys); out = np.zeros((4, J1, 2 * L + 1)); rad = 0.0; sp = arb(1)
        for k in range(J1):
            co = (polys[k].coeffs() + [acb(0)] * (2 * L + 1))[:2 * L + 1]
            f = factor * sp
            for i, z in enumerate(co):
                if z == 0 and z.real.rad() == 0 and z.imag.rad() == 0:
                    continue
                z = z * acb(f)
                out[:, k, i] = acb_parts(z); rad = max(rad, float(z.real.rad()), float(z.imag.rad()))
            sp = sp * s_ball
        return out, rad
    finally:
        ctx.prec = old


def toep_all(C, out, inn, L):
    """T[d, mu_out, mu_in] = C[d, mu_out - mu_in + L] with |mu_out - mu_in| <= L: [4, J + 1, nout, nin]"""
    d = out[:, None] - inn[None, :]; ok = np.abs(d) <= L; idx = np.clip(d + L, 0, 2 * L)
    return np.where(ok[None, None], C[:, :, idx], 0.0)


class Series:
    """the operators of the pencil as Toeplitz arrays [4, J + 1, nout, nin] (the scale s^d and the constants of the equations folded in, rounded once from balls)"""

    def __init__(s, path, J, M, s_scale, prec=0, mutate=""):
        prec = prec or max(256, int(3.33 * (60 + 0.5 * J)))
        t0 = time.time(); s.bg = bg = Background(path, J, prec); s.mutate = mutate
        assert M <= bg.Ms and M % 2 == 1
        s.J, s.M, s.L, s.prec = J, M, bg.L, prec; L = bg.L
        s.s_ball = arb(float(s_scale)); s.s = float(s_scale)
        s.mo = np.arange(-M, M + 1, 2); s.me = np.arange(-(M + 1), M + 2, 2); s.no, s.ne = len(s.mo), len(s.me)
        a, e, e1 = bg.a_ball, bg.e, bg.e1
        old = ctx.prec; ctx.prec = prec
        try:
            spec = {  # name: (series, constant, out, in)
                "Py": ("Y", arb(1), "e", "o"), "Pz": ("uZ", e, "e", "o"), "F1": ("uE", e1, "e", "e"), "Lo": ("uG", -e1, "e", "e"),
                "aE": ("E", a / 2, "e", "e"), "ac": ("c", a / 2, "e", "e"), "dWE": ("uE", e, "o", "o"), "dWZ": ("uZ", e, "o", "e"),
                "dBE": ("E", arb(1), "o", "o"), "dBY": ("Y", arb(1), "o", "e"), "Cm": ("c", arb(1), "o", "o"), "Wg": ("W", arb(1), "o", "e"), "Bg": ("B", arb(1), "o", "e")}
            s.T = {}; s.radius = 0.0; cache = {}
            for name, (ser, const, o, i) in spec.items():
                key = (ser, str(const))
                if key not in cache:
                    cache[key], rad = coef_array(bg.ser[ser], L, const, s.s_ball, prec); s.radius = max(s.radius, rad)
                s.T[name] = toep_all(cache[key], s.mo if o == "o" else s.me, s.mo if i == "o" else s.me, L)
            if mutate == "term":
                s.T["dWZ"] = 0 * s.T["dWZ"]
            if mutate == "f64":
                for k in s.T:
                    s.T[k][1] = 0.0; s.T[k][3] = 0.0
            s._scalars(J, a, e, e1)
        finally:
            ctx.prec = old
        say(f"series to power {J}, harmonics {M}, {prec} bits, in {time.time() - t0:.0f} s; largest ball radius {s.radius:.1e}")

    def _scalars(s, J, a, e, e1):
        """per-power real double-double scalars as (hi, lo) arrays over j = 0..J + 1"""
        sb = s.s_ball; js = range(J + 2)
        s.sc = dict(
            j=real_dd([arb(j) for j in js]),
            dsub=real_dd([arb(max(j - 1, 0)) * sb for j in js]),                    # (j - 1) s: DL and DV's entry (j, j - 1)
            dsup=real_dd([arb(j + 1) / sb for j in js]),                              # (j + 1)/s: DV's entry (j, j + 1)
            ld=real_dd([1 + 2 * e1 * (1 + j) for j in js]),                           # Lop's diagonal
            lsub=real_dd([-2 * e1 * arb(max(j - 1, 0)) * sb for j in js]),            # Lop's entry (j, j - 1)
            gfac=real_dd([sb / (j + 1) for j in js]))                                 # gam_(j+1) = s/(j + 1) (...)
        w = s.bg.w_ball
        s.iw = np.array([acb_parts(acb(0, int(m) * w)) for m in s.mo]).T.copy()     # i mu omega as [4, no]
        s.e_dd = real_dd([e]); s.e1_dd = real_dd([e1]); s.two_over_a = real_dd([2 / a])
        s.invld = real_dd([1 / (1 + 2 * e1 * (1 + j)) for j in js])
        s.one_e = real_dd([1 + e]); s.two_e = real_dd([2 * e])


# ---- A in double-double ---------------------------------------------------------------------------------------------------------------------------------------


def conv(T, X, lo=0, diag=True):
    """(Toeplitz-in-the-powers product) out_r = sum_{r' = lo..r} T[r - r'] X[r'], X as four arrays [n, nin, C]; diag False leaves T[0] out"""
    n, nin, C = X[0].shape; nout = T.shape[2]
    out = [np.zeros((n, nout, C)) for _ in range(4)]
    for r in range(lo, n):
        hi = r if diag else r - 1
        if hi < lo:
            continue
        d = r - np.arange(lo, hi + 1)
        A = [np.ascontiguousarray(T[p][d].transpose(1, 0, 2).reshape(nout, len(d) * nin)) for p in range(4)]
        B = [np.ascontiguousarray(x[lo:hi + 1].reshape(len(d) * nin, C)) for x in X]
        res = cmatmul(A, B)
        for p in range(4):
            out[p][r] = res[p]
    return out


def hist(T, X, r, lo, diag=True):
    """one row of conv: sum_{r' = lo..r} T[r - r'] X[r'] (r' < r only when diag is False), as four arrays [nout, C]"""
    nin, C = X[0].shape[1:]; nout = T.shape[2]; hi = r if diag else r - 1
    if hi < lo:
        return [np.zeros((nout, C)) for _ in range(4)]
    d = r - np.arange(lo, hi + 1)
    A = [np.ascontiguousarray(T[p][d].transpose(1, 0, 2).reshape(nout, len(d) * nin)) for p in range(4)]
    B = [np.ascontiguousarray(x[lo:hi + 1].reshape(len(d) * nin, C)) for x in X]
    return cmatmul(A, B)


def down(X):
    """out_r = X_(r-1), the lower power"""
    return [np.concatenate([np.zeros_like(x[:1]), x[:-1]]) for x in X]


def up(X):
    return [np.concatenate([x[1:], np.zeros_like(x[:1])]) for x in X]


def pw(S, name, p0, n):
    h, l = S.sc[name]
    return h[p0:p0 + n, None, None], l[p0:p0 + n, None, None]


def operator(S, p0, y, z, lo):
    """A (y, z) for the columns y, z (four arrays [n, no, C] over the powers p0..J, zero below power lo + p0): returns (Ay, Az)"""
    n, no, C = y[0].shape; ne = S.ne; T = S.T
    sc = lambda name: pw(S, name, p0, n)
    q = cadd(conv(T["Py"], y, lo), conv(T["Pz"], z, lo))
    r1 = cadd(q, conv(T["F1"], q, lo))
    Em = [np.zeros((n, ne, C)) for _ in range(4)]
    for r in range(lo, n):
        j = p0 + r
        rhs = [x[r] for x in r1]
        if r > lo:
            ls = (S.sc["lsub"][0][j], S.sc["lsub"][1][j])
            rhs = cadd(rhs, rmul([x[r - 1] for x in Em], ls), -1)
        rhs = cadd(rhs, hist(T["Lo"], Em, r, lo, diag=False), -1)
        v = rmul(rhs, (S.invld[0][j], S.invld[1][j]))
        for p in range(4):
            Em[p][r] = v[p]
    rhs = conv(T["ac"], Em, lo)
    gam = [np.zeros((n, ne, C)) for _ in range(4)]
    for r in range(lo, n - 1):
        j = p0 + r
        t = [x[r] for x in rhs]
        if j:
            t = cadd(t, rmul([x[r] for x in gam], (np.array(2.0 * j), np.array(0.0))))
        if r > 0:
            t = cadd(t, rmul([x[r - 1] for x in gam], (S.sc["dsub"][0][j], S.sc["dsub"][1][j])), -1)
        t = cadd(t, hist(T["aE"], gam, r, lo))
        v = rmul(t, (S.sc["gfac"][0][j], S.sc["gfac"][1][j]))
        for p in range(4):
            gam[p][r + 1] = v[p]
    k = sc("j")
    dsub, dsup = sc("dsub"), sc("dsup")
    # dW z-part: (1 + e) z + 2 e (j z_j - (j - 1) s z_(j-1)) + e mm(uE) z, plus e mm(uZ) Em
    dW = rmul(z, (S.one_e[0], S.one_e[1]))
    dW = cadd(dW, rmul(rmul(z, k), (S.two_e[0], S.two_e[1])))
    dW = cadd(dW, rmul(rmul(down(z), dsub), (S.two_e[0], S.two_e[1])), -1)
    dW = cadd(dW, conv(T["dWE"], z, lo)); dW = cadd(dW, conv(T["dWZ"], Em, lo))
    # dB: 2/a (DV y) + mm(E) y + mm(Y) Em
    DVy = cadd(rmul(up(y), dsup), rmul(rmul(y, k), (np.array(2.0), np.array(0.0))), -1)
    DVy = cadd(DVy, rmul(down(y), dsub))
    dB = rmul(DVy, (S.two_over_a[0], S.two_over_a[1]))
    dB = cadd(dB, conv(T["dBE"], y, lo)); dB = cadd(dB, conv(T["dBY"], Em, lo))
    u = cadd(conv(T["Cm"], dW, max(lo - 1, 0)), conv(T["Wg"], gam, lo))
    v = cadd(conv(T["Cm"], dB, max(lo - 1, 0)), conv(T["Bg"], gam, lo))
    iw = [x[None, :, None] for x in S.iw]
    Ay = cadd(rmul(y, (1 + 2.0 * k[0], 2.0 * k[1])), rmul(down(y), (2.0 * dsub[0], 2.0 * dsub[1])), -1)
    Ay = cadd(cadd(Ay, cmul(y, iw)), u, -1)
    Az = cadd(rmul(z, (2 + 2.0 * k[0], 2.0 * k[1])), rmul(down(z), (2.0 * dsub[0], 2.0 * dsub[1])), -1)
    Az = cadd(cadd(Az, cmul(z, iw)), v, -1)
    return Ay, Az


def chunk_columns(S, g0, g1):
    """the columns of A for the powers g0..g1 - 1, harmonics mu > 0, y and z: returns {g: T block [4, nb, (J + 1 - first) nb]} with the columns of mu < 0 from the symmetry"""
    J, no = S.J, S.no; Jn = J + 1; h = no // 2; nb = 2 * no
    p0 = max(g0 - 1, 0); n = Jn - p0; C = (g1 - g0) * no
    y = [np.zeros((n, no, C)) for _ in range(4)]; z = [np.zeros((n, no, C)) for _ in range(4)]
    for g in range(g0, g1):
        for part, X in ((0, y), (1, z)):
            for v in range(h):
                X[0][g - p0, h + v, (g - g0) * no + part * h + v] = 1.0
    lo = g0 - p0
    Ay, Az = operator(S, p0, y, z, lo)
    out = {}
    for g in range(g0, g1):
        first = max(g - 1, 0); r0 = first - p0; nj = Jn - first
        Tg = np.zeros((4, nb, nj * nb)); Tv = Tg.reshape(4, 2, no, nj, 2, no)
        for pin in (0, 1):
            cols = (g - g0) * no + pin * h + np.arange(h)
            for pout, A in ((0, Ay), (1, Az)):
                blk = np.stack([a[r0:, :, cols] for a in A])                                       # [4, nj, i, v]
                Tv[:, pin, h:, :, pout, :] = blk.transpose(0, 3, 1, 2)
                neg = Tv[:, pin, h:, :, pout, :][:, ::-1, :, ::-1].copy(); neg[2:] *= -1
                Tv[:, pin, :h, :, pout, :] = neg
        out[g] = Tg
    return out


def make_series(path, J, M, s, mutate=""):
    return Series(path, J, M, s, mutate=mutate)
