#!/usr/bin/env python3
"""mode_finite_dd.py: the pencil of mode_finite.py at finite D in double-double, its growing rates and their winding (#1326).

A of lam x = -A x on x = (y, z) is the one of mode_finite.py: odd harmonics |mu| <= M, powers v^0..v^J scaled by s^j, with eps and gam eliminated.  Here the background
series come from the state's decimal digits in python-flint balls, rounded once to double-double, and A is formed in double-double: every operator is a product by a
series (a Toeplitz matrix in the harmonics, lower triangular in the powers), a bidiagonal one, or a forward substitution, applied to the unit vectors of the columns of
A.  A has the symmetry A R = R A (R x)_mu = conj(x_-mu), so the columns of the odd harmonics mu > 0 give the rest.  The columns of the power g are kept as the row block
g of T = A^T, which is what multidouble's HessenbergCLu wants (nonzero from the block g - 1 on).

    mode_finite_dd.py build STATE --J= --M= --out=DIR [--frac=0.85 | --s=] [--procs=N] [--chunk=8] [--product=exact]
                                                                                                         A of the block, as DIR/T_<g>.npy and DIR/meta.json
    mode_finite_dd.py check [STATE] [--J=--M=] [--mutate=term|f64]                                       A against mode_finite.py's float64 operator, a flint-exact one, the known vectors
    mode_finite_dd.py spectrum DIR [--list=FILE.json] [--shifts=re+imj,...] [--count=4] [--procs=N] [--walk=0.25,0.125] [--out=FILE.json] [--mutate=mirror]
                                                                                                         roots (Arnoldi shifts, Newton on the eigenpair, dd residual), known modes, winding
    mode_finite_dd.py winding DIR --spec=FILE.json --walk=0.5,0.25 [--procs=N]                           the winding, written into the spectrum file
    mode_finite_dd.py compare FILE.json --ref=re+imj,... [--tol=2e-3]                                    each reference rate against the nearest of the list, exit 1 when one is off
    mode_finite_dd.py csv FILE.json ... --out=data/mode_finite_dd.csv                                    the spectrum files as rows (solver/inner_conv/data/mode_finite_dd.csv)

The build multiplies with dd_matmul's fast sums, about 32 digits of sum |a||b|; --product=exact rounds each sum once.  `check` holds the fast block against an exact one.
`spectrum` searches --offset=0.01 (1 + i) away from each start: at a start within 1e-10 of a root the inverse's other eigenvalues drown in the rounding of that one.  A value
from which Newton does not converge exits 1, as --offset=0 with starts on the roots must.  The root
conj(lam) comes from the symmetry R when its residual is below 1e-20; --mutate=mirror breaks R by 1e-12 and must exit 1, and --mirrors=newton solves for conj(lam) instead.
"""
import hashlib
import json
import os
import platform
import sys
import time
from fractions import Fraction
from importlib.metadata import version

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import multidouble as md
from flint import acb, acb_poly, arb, ctx

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
FAST = kw.get("product", "fast") == "fast"
BLOCK = 512 if FAST and platform.machine() in ("x86_64", "AMD64") else 3800   # a larger one leaves an x86 core's cache
if kw.get("product", "fast") not in ("fast", "exact"):
    raise SystemExit("--product is fast or exact")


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
        rr = md.dd_matmul(a[0], a[1], b[0], b[1], fast=FAST); ii = md.dd_matmul(a[2], a[3], b[2], b[3], fast=FAST)
        ri = md.dd_matmul(a[0], a[1], b[2], b[3], fast=FAST); ir = md.dd_matmul(a[2], a[3], b[0], b[1], fast=FAST)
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


# ---- the blocks on disk, the factorization ------------------------------------------------------------------------------------------------------------------

import mode_dd as mdd
import mode_hlu as hlu

_SERIES = {}


def _chunk_job(job):
    path, J, M, s, mutate, g0, g1, folder = job
    key = (path, J, M, s, mutate)
    if key not in _SERIES:
        _SERIES.clear(); _SERIES[key] = Series(path, J, M, s, mutate=mutate)
    S = _SERIES[key]; t0 = time.time()
    for g, Tg in chunk_columns(S, g0, g1).items():
        np.save(os.path.join(folder, f"T_{g}.npy"), Tg)
    return g0, time.time() - t0, S.radius


def build(path, J, M, folder, s=None, frac=0.85, procs=1, chunk=8, mutate=""):
    """the block of A as folder/T_<g>.npy ([4, nb, (J + 1 - first) nb], row block g of T = A^T) and folder/meta.json"""
    import mode_finite as mf
    st = mf.State(path)
    rho = mf.rho_of(st, J)
    s = float(s) if s else round(frac * min(rho, 1.0), 4)
    os.makedirs(folder, exist_ok=True)
    t0 = time.time()
    jobs = [(path, J, M, s, mutate, g0, min(J + 1, g0 + chunk), folder) for g0 in range(0, J + 1, chunk)]
    if procs > 1:
        with workers(procs, factor=False) as pool:
            res = list(pool.map(_chunk_job, jobs))
    else:
        res = [_chunk_job(j) for j in jobs]
    for g0, dt, rad in sorted(res):
        say(f"  chunk {g0}: {dt:.0f} s")
    no = len(range(-M, M + 1, 2)); nb = 2 * no
    meta = dict(state=os.path.abspath(path), sha=hashlib.sha256(open(path, "rb").read()).hexdigest(), name=os.path.basename(path)[:-4], D=state_D(path), J=J, M=M, s=s, frac=frac,
                rho=rho, omega=st.w, no=no, nb=nb, N=nb * (J + 1), mutate=mutate, radius=max(r[2] for r in res), build_seconds=time.time() - t0,
                chunk_cpu_seconds=sum(r[1] for r in res), product="fast" if FAST else "exact", multidouble=version("multidouble"))
    json.dump(meta, open(os.path.join(folder, "meta.json"), "w"), indent=1)
    say(f"built {folder}: N {meta['N']}, {meta['build_seconds']:.0f} s wall, {meta['chunk_cpu_seconds']:.0f} s cpu in the chunks, ball radius {meta['radius']:.1e}")
    return meta


class Pencil:
    """A + lam of a built block as T = (A + lam)^T by row blocks, for multidouble's HessenbergCLu"""

    def __init__(s, folder):
        s.folder = folder; s.meta = json.load(open(os.path.join(folder, "meta.json")))
        s.J, s.M, s.nb, s.N, s.omega = s.meta["J"], s.meta["M"], s.meta["nb"], s.meta["N"], s.meta["omega"]

    def rows(s, g, z4, bcol=None, brow=None):
        J, nb, N = s.J, s.nb, s.N
        border = 0 if bcol is None else 1
        if g == J + 1:
            out = np.zeros((4, 1, N + 1))
            out[0, 0, :N], out[2, 0, :N] = brow.real, brow.imag
            return list(out)
        first = max(g - 1, 0); nj = J + 1 - first
        T = np.load(os.path.join(s.folder, f"T_{g}.npy"))
        out = np.zeros((4, nb, nj * nb + border)); out[:, :, :nj * nb] = T
        if kw.get("mutate") == "mirror" and g == 1:
            out[:, :nb // 4] *= 1 + 2.0 ** -40
        q = np.arange(nb); c = (g - first) * nb + q
        re = _f(md.add, out[0, q, c], out[1, q, c], np.full(nb, z4[0]), np.full(nb, z4[1]))
        im = _f(md.add, out[2, q, c], out[3, q, c], np.full(nb, z4[2]), np.full(nb, z4[3]))
        out[0, q, c], out[1, q, c], out[2, q, c], out[3, q, c] = re[0], re[1], im[0], im[1]
        if border:
            out[0, :, -1], out[2, :, -1] = bcol[g * nb:(g + 1) * nb].real, bcol[g * nb:(g + 1) * nb].imag
        return list(out)

    def factor(s, z4, bcol=None, brow=None, keep=True):
        border = 0 if bcol is None else 1
        return hlu.HessDD(md.HessenbergCLu(lambda g: s.rows(g, z4, bcol, brow), s.nb, s.J + 1, border, keep, "none"))

    def mul(s, z4, x):
        """(A + lam) x in double-double, x four arrays of length N"""
        nb, J, N = s.nb, s.J, s.N
        y = [np.zeros(N) for _ in range(4)]
        for g in range(J + 1):
            R = s.rows(g, z4); lo = max(g - 1, 0) * nb
            c = mdd.mv([np.ascontiguousarray(r.T) for r in R], [v[g * nb:(g + 1) * nb] for v in x])
            new = mdd.cadd([v[lo:] for v in y], c)
            for v, w in zip(y, new):
                v[lo:] = w
        return y

    def dense(s):
        """A of complex128 (the hi parts), for float64 eigenvalues of small blocks"""
        nb, J, N = s.nb, s.J, s.N
        A = np.zeros((N, N), complex)
        for g in range(J + 1):
            first = max(g - 1, 0); T = np.load(os.path.join(s.folder, f"T_{g}.npy"))
            A[first * nb:, g * nb:(g + 1) * nb] = (T[0] + T[1] + 1j * (T[2] + T[3])).T
        return A


def dd_complex(z):
    return [z.real, 0.0, z.imag, 0.0]


def dd_value(z4):
    return complex(z4[0] + z4[1], z4[2] + z4[3])


def dd_shift(z4, dz):
    re = md.add(np.array([z4[0]]), np.array([z4[1]]), np.array([dz.real]), np.zeros(1))
    im = md.add(np.array([z4[2]]), np.array([z4[3]]), np.array([dz.imag]), np.zeros(1))
    return [float(re[0][0]), float(re[1][0]), float(im[0][0]), float(im[1][0])]


def cfrom_(v):
    return [v.real.copy(), np.zeros(len(v)), v.imag.copy(), np.zeros(len(v))]


def ctop_(a):
    return a[0] + 1j * a[2]


def newton(P, lam, x0=None, steps=40, seed=5):
    """a root of det(A + lam) as the eigenpair (A + lam) x = 0, w^H x = 1 by Newton: the residual in double-double, the correction from the bordered matrix
    [[A + lam, x], [w^H, 0]] (lam' = 1 for this pencil), chord until the steps stop falling.  x0: a start vector, else inverse iteration at lam.
    Returns dict(lam, z4, size of the last step, relative residual, factorizations, steps)"""
    N = P.N; z4 = dd_complex(complex(lam)); nf = 0
    if x0 is None:
        f0 = P.factor(z4, keep=True); nf += 1
        rng = np.random.default_rng(seed)
        x = rng.standard_normal(N) + 1j * rng.standard_normal(N)
        for _ in range(4):
            x = f0.solve_t(x); x /= np.linalg.norm(x)
        del f0
    else:
        x = np.asarray(x0, complex)
    xd = cfrom_(x / np.linalg.norm(x))
    w = ctop_(xd) / np.vdot(ctop_(xd), ctop_(xd)).real
    f, last, size, ratio, hist, bad, resid = None, np.inf, np.inf, 0.0, [], 0, np.inf
    it = 0
    for it in range(steps):
        r = P.mul(z4, xd)
        nr = complex(np.vdot(w, ctop_(xd)) - 1)
        rhs = np.concatenate([-ctop_(r), [-nr]])
        if f is None or ratio > 0.1:
            f = None  # frees the old factors before the new ones are made
            f = P.factor(z4, w.conj(), ctop_(xd), keep=True); nf += 1
        sol = f.solve_t(rhs)
        if not np.all(np.isfinite(sol)):
            f = None; ratio = 1.0
            continue
        dz = sol[N]
        if abs(dz) > 0.1:
            sol = sol * (0.1 / abs(dz)); dz = sol[N]
        xd = mdd.cadd(xd, cfrom_(sol[:N]))
        z4 = dd_shift(z4, dz)
        size = abs(dz); ratio = size / last if np.isfinite(last) else 0.0
        hist.append(size)
        resid = float(np.linalg.norm(ctop_(r)) / np.linalg.norm(ctop_(xd)))
        if size < 1e-27 or (size > last / 2 and size < 1e-20 and it > 2):
            break
        bad = bad + 1 if it >= 2 and size > 1e-4 and size > last / 2 else 0
        if bad >= 2:
            break
        if ratio > 0.1 and size > 1e-6:
            f = None
        last = size
        if size > 1e-6 and it < 6:
            x64 = ctop_(xd); w = x64 / np.vdot(x64, x64).real
            f = None
    return dict(lam=dd_value(z4), z4=z4, size=size, resid=resid, nfact=nf, steps=it + 1, sizes=hist, x=xd)


def around(P, sigma, count=8, basis=40, tol=1e-10):
    """the `count` eigenvalues of A + lam nearest to sigma by Arnoldi's method on the inverse of A + sigma, solved by the double-double LU: (lam, vector)"""
    from scipy.sparse.linalg import LinearOperator, eigs
    f = P.factor(dd_complex(complex(sigma)), keep=True)
    op = LinearOperator((P.N, P.N), matvec=f.solve_t, dtype=complex)
    mu, V = eigs(op, k=count, ncv=min(basis, P.N - 1), which="LM", tol=tol, v0=np.random.default_rng(1).standard_normal(P.N) + 0j)
    return [(complex(sigma - 1 / m), V[:, i]) for i, m in enumerate(mu)]


# ---- spectrum and winding -----------------------------------------------------------------------------------------------------------------------------------

LINE, TOP = -0.1, 1.05
MIRROR = 1e-20  # the largest residual of a mirror image
_P = {}


def _pen(folder):
    if folder not in _P:
        _P.clear(); _P[folder] = Pencil(folder)
    return _P[folder]


def in_window(lam, w, line=LINE, top=TOP, pad=0.0):
    return lam.real > line - pad and abs(lam.imag) <= top * w + pad


def _arnoldi_job(a):
    folder, sigma, count, basis = a
    return [(lam, v) for lam, v in around(_pen(folder), sigma, count, basis)]


def _newton_job(a):
    folder, lam, x0, mirrored = a
    P = _pen(folder); r = newton(P, lam, x0); x = r.pop("x")
    if mirrored and r["size"] < 1e-12 and r["lam"].imag > 1e-9:
        z = r["z4"][:2] + [-v for v in r["z4"][2:]]
        y = [c * mirror(v, P).real for v, c in zip(x, (1, 1, -1, -1))]
        r["mirror"] = dict(r, lam=dd_value(z), z4=z, nfact=0, resid=float(np.linalg.norm(ctop_(P.mul(z, y))) / np.linalg.norm(ctop_(y))))
    return r


def mirror(x, P):
    """the eigenvector of conj(lam) from that of lam: (R x)_mu = conj(x_-mu) in each (power, y or z) block"""
    return np.conj(np.asarray(x).reshape(P.J + 1, 2, P.nb // 2)[:, :, ::-1]).reshape(-1)


def _mirror_job(a):
    folder, lam, x0 = a
    P = _pen(folder)
    r = newton(P, np.conj(lam), mirror(x0, P))
    r.pop("x")
    return r


def _phase_job(a):
    folder, z = a
    f = _pen(folder).factor(dd_complex(complex(z)), keep=False)
    return z, complex(f.logdet())


def _key(z):
    return (round(z.real, 10), round(z.imag, 10))


def winding(folder, a, b, c, d, h0, pool, cache, fine=0.01):
    """the winding of det(A + lam) round the rectangle Re a..b, Im c..d. The phase of the double-double LU's determinant turns by tens of radians per unit
    (the eigenvalues far outside), so a step is unwrapped by the slope of the steps before it, two steps of length fine opening each edge, and an interval is halved
    when the phase misses that prediction by more than 0.8. Points are spaced h0 (longer where Re lam is large), those of every round evaluated in the pool.
    Returns the winding, the number of points, the worst miss and the distance of the total from an integer."""
    P4 = [a + 1j * c, b + 1j * c, b + 1j * d, a + 1j * d, a + 1j * c]; edges = []
    for p, q in zip(P4, P4[1:]):
        L = abs(q - p); t = [0.0, fine / L, 2 * fine / L]
        while t[-1] < 1:
            t.append(min(1.0, t[-1] + max(h0, 0.06 * (p + t[-1] * (q - p)).real) / L))
        edges.append((p, q, t))
    while True:
        need = {}
        for p, q, t in edges:
            for tt in t:
                z = p + tt * (q - p)
                if _key(z) not in cache:
                    need[_key(z)] = z
        if need:
            jobs = [(folder, z) for z in need.values()]
            for z, ld in (pool.map if pool else map)(_phase_job, jobs):
                cache[_key(z)] = np.exp(1j * ld.imag)
        split = False; tot = 0.0; worst = 0.0
        for p, q, t in edges:
            L = abs(q - p); k = 1; slope = None
            while k < len(t):
                z0, z1 = p + t[k - 1] * (q - p), p + t[k] * (q - p)
                dl = (t[k] - t[k - 1]) * L
                ang = float(np.angle(cache[_key(z1)] / cache[_key(z0)]))
                pred = 0.0 if slope is None else slope * dl
                miss = (ang - pred + np.pi) % (2 * np.pi) - np.pi
                if abs(miss) > 0.8 and t[k] - t[k - 1] > 1e-5:
                    t.insert(k, (t[k - 1] + t[k]) / 2); split = True
                    break
                tot += pred + miss; worst = max(worst, abs(miss)); slope = (pred + miss) / dl; k += 1
        if not split:
            w = tot / (2 * np.pi)
            return w, len(cache), worst, abs(w - round(w))


def parse_list(txt):
    return [complex(v.replace("i", "j")) for v in txt.split(",") if v]


def starts_from(path):
    d = json.load(open(path))
    lst = d["list"] if isinstance(d, dict) else d
    return [complex(a, b) for a, b in lst]


def order(lst):
    return sorted(lst, key=lambda z: (-round(z.real, 9), -z.imag))


def workers(procs, factor=True):
    """a pool of new processes, for one too; a killed one raises BrokenProcessPool.  With factor: macOS keeps the memory a process frees, and it grows with each factorization,
    unless MallocLargeCache is 0 when the process starts; that slows a build"""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    if factor:
        os.environ.setdefault("MallocLargeCache", "0")
    return ProcessPoolExecutor(procs, mp_context=mp.get_context("spawn"))


def spectrum(folder, shifts, procs=1, count=4, basis=40, walk=(), out=None, pad=0.3, mirrors="symmetry"):
    P = _pen(folder); meta = P.meta; w = meta["omega"]
    pool = workers(procs); pm = pool.map
    t0 = time.time(); fold = mirrors == "symmetry"; ok = True
    cand = []
    for lam, v in sum(pm(_arnoldi_job, [(folder, sg, count, basis) for sg in shifts]), []):
        if fold and lam.imag < 0:
            lam, v = lam.conjugate(), mirror(v, P)
        if in_window(lam, w, pad=pad) and not any(abs(lam - c[0]) < 1e-3 for c in cand):
            cand.append((lam, v))
    say(f"  Arnoldi from {len(shifts)} shifts: {len(cand)} candidates in the window, {time.time() - t0:.0f} s")
    res = list(pm(_newton_job, [(folder, lam, v, fold) for lam, v in cand]))
    roots = []
    for r, (lam, _) in zip(res, cand):
        if r["size"] < 1e-12 and not any(abs(r["lam"] - q["lam"]) < 1e-8 for q in roots):
            roots.append(r); m = r.pop("mirror", None)
            if m and m["resid"] < MIRROR:
                roots.append(m)
            elif m:
                ok = False; say(f"  mirror image of {r['lam']:.6f}: residual {m['resid']:.1e} is over {MIRROR:.0e}  FAIL")
        elif r["size"] >= 1e-12:
            ok = False; say(f"  Newton from {lam:.6f} did not converge  FAIL: at {r['lam']:.6f}, last step {r['size']:.1e}, residual {r['resid']:.1e}, {r['nfact']} factorizations")
    if not fold:
        vec = {id(r): v for r, (lam, v) in zip(res, cand)}
        todo = [(folder, r["lam"], vec[id(r)]) for r in roots if r["lam"].imag > 1e-9]
        for r in pm(_mirror_job, todo):
            if r["size"] < 1e-12 and not any(abs(r["lam"] - q["lam"]) < 1e-8 for q in roots):
                roots.append(r)
            elif r["size"] >= 1e-12:
                ok = False; say(f"  mirror Newton from {r['lam']:.6f} did not converge  FAIL (last step {r['size']:.1e})")
    roots = [r for r in roots if in_window(r["lam"], w)]
    roots.sort(key=lambda r: (-round(r["lam"].real, 9), -r["lam"].imag))
    lst = [r["lam"] for r in roots]
    known = {k: min(abs(z - k) for z in lst) if lst else None for k in (0.0, 1.0)}
    say(f"  {len(lst)} roots in the window, {time.time() - t0:.0f} s; known modes off by 0: {known[0.0]:.1e}, 1: {known[1.0]:.1e}")
    for i, r in enumerate(roots):
        say(f"   {i:2d}  {r['lam'].real:.12f} {r['lam'].imag:+.12f}i   step {r['size']:.0e}  resid {r['resid']:.0e}  factorizations {r['nfact']}")
    wind = {}
    if walk:
        R = max(6.5, max(z.real for z in lst) + 1.0); cache = {}
        for h0 in walk:
            t1 = time.time(); k, pts, worst, off = winding(folder, LINE, R, -TOP * w, TOP * w, h0, pool, cache)
            wind[str(h0)] = [k, pts, worst, off]
            say(f"  winding along Re {LINE}..{R}, Im +-{TOP} omega, step {h0}: {k:+.6f} ({pts} points, worst miss of the phase prediction {worst:.2f}, {off:.1e} from an integer), list {len(lst)}, {time.time() - t1:.0f} s")
    pool.shutdown()
    rec = dict(meta=meta, list=[[z.real, z.imag] for z in lst], list_dd=[r["z4"] for r in roots], steps=[r["size"] for r in roots], resid=[r["resid"] for r in roots],
               known=known, winding=wind, seconds=time.time() - t0, mirrors=mirrors, ok=ok)
    if out:
        json.dump(rec, open(out, "w"), indent=1)
    return rec


# ---- checks ---------------------------------------------------------------------------------------------------------------------------------------------------

DEFAULT_STATE = os.path.expanduser("~/Source/rawpush-rt3/I1326-ninth-mm5/newton/nodes/s3b/s3_D24.4812_M33_J160_a0.08.txt")


def compare_f64(path, J, M, s, folder):
    """the largest entry-wise difference of the block on disk from mode_finite.Pencil's float64 A, over the largest entry"""
    import mode_finite as mf
    st = mf.State(path); Jn = J + 1; P = Pencil(folder); no = len(range(-M, M + 1, 2))
    perm = np.array([(pt * Jn + j) * no + i for j in range(Jn) for pt in (0, 1) for i in range(no)])
    Af = mf.Pencil(st, J, M, s).A[np.ix_(perm, perm)]; A = P.dense()
    return float(np.abs(A - Af).max() / np.abs(Af).max())


def exact_columns(S):
    """chunk_columns of the whole block with the exact product"""
    global FAST
    was, FAST = FAST, False
    try:
        return chunk_columns(S, 0, S.J + 1)
    finally:
        FAST = was


def check(path, J, M, mutate="", tol=1e-14, procs=1):
    """the block against float64's operator, against itself at doubled precision, its known modes, and the winding against a dense float64 list (--mutate=term|f64|drop)"""
    import tempfile
    import mode_finite as mf
    import scipy.linalg as sl
    st = mf.State(path); rho = mf.rho_of(st, J); s = round(0.85 * min(rho, 1.0), 4); w = st.w
    base = os.environ.get("MODE_FINITE_DD_TMP") or tempfile.mkdtemp(prefix="mfdd_check_")
    fa = os.path.join(base, "a"); fb = os.path.join(base, "b")
    say(f"{os.path.basename(path)}: D {state_D(path)}, block J {J} M {M}, s {s}, mutation '{mutate}'")
    mut = mutate if mutate in ("term", "f64") else ""
    build(path, J, M, fa, s=s, procs=procs, mutate=mut)
    ok = True
    d = compare_f64(path, J, M, s, fa)
    flag = d <= tol; ok &= flag
    say(f"  (a) block against mode_finite.Pencil.A, largest difference / largest entry: {d:.1e}  limit {tol:.0e}  {'ok' if flag else 'FAIL'}")
    old = _SERIES.pop((path, J, M, s, mut), None)
    S2 = Series(path, J, M, s, prec=max(512, 2 * int(3.33 * (60 + 0.5 * J))))
    os.makedirs(fb, exist_ok=True)
    for g, Tg in exact_columns(S2).items():
        np.save(os.path.join(fb, f"T_{g}.npy"), Tg)
    json.dump(dict(json.load(open(os.path.join(fa, "meta.json"))), product="exact"), open(os.path.join(fb, "meta.json"), "w"))
    worst = 0.0
    for g in range(J + 1):
        Ta = np.load(os.path.join(fa, f"T_{g}.npy")); Tb = np.load(os.path.join(fb, f"T_{g}.npy"))
        da = Ta[0] + 1j * Ta[2]; db = Tb[0] + 1j * Tb[2]
        lo = (Ta[1] - Tb[1]) + 1j * (Ta[3] - Tb[3])
        worst = max(worst, float(np.abs(lo + (da - db)).max() / np.abs(db).max()))
    flag = worst <= 1e-28; ok &= flag
    say(f"  (b) block at {S2.prec} bits with the exact product, unmutated, against the block, largest difference / largest entry: {worst:.1e}  limit 1e-28  {'ok' if flag else 'FAIL'}")
    P = Pencil(fa); A = P.dense()
    ev = sl.eigvals(-A, check_finite=False)
    lst = np.array(order([z for z in ev if in_window(z, w)]))
    ref = np.array(order([z for z in lst]))
    if mutate == "drop":
        lst = lst[1:]
    R = max(6.5, float(lst.real.max()) + 1.0); cache = {}
    k, pts, worst, off = winding(fa, LINE, R, -TOP * w, TOP * w, 0.5, None, cache)
    flag = abs(k - len(lst)) < 0.05; ok &= flag
    say(f"  (c) winding of det round Re {LINE}..{R:.2f}, Im +-{TOP} omega at step 0.5: {k:+.4f} ({pts} points) against the float64 list's {len(lst)}  {'ok' if flag else 'FAIL'}")
    z = min(ref, key=lambda q: abs(q))
    r = newton(P, complex(z))
    flag = r["size"] < 1e-12 and abs(r["lam"] - z) < 1e-6; ok &= flag
    say(f"  (d) Newton from float64's eigenvalue {z:.8f}: {r['lam']:.14f}, last step {r['size']:.1e}, residual {r['resid']:.1e}, {r['nfact']} factorizations  {'ok' if flag else 'FAIL'}")
    kn = {kk: min(abs(q - kk) for q in lst) for kk in (0.0, 1.0)}
    flag = "known_tol" not in kw or max(kn.values()) < float(kw["known_tol"]); ok &= flag
    say(f"  (e) known modes 0 and 1 of the float64 list off by {kn[0.0]:.1e} and {kn[1.0]:.1e}" + (f", limit {kw['known_tol']}  {'ok' if flag else 'FAIL'}" if "known_tol" in kw else " (no limit set)"))
    say(("PASS" if ok else "FAIL") + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1


def compare(path, ref, tol):
    """each reference rate against the nearest rate of a spectrum file; exit 1 when one is farther than tol (the float64 values carry their own error, so tol is theirs)"""
    rec = json.load(open(path)); lst = [complex(a, b) for a, b in rec["list"]]; ok = True
    for r in ref:
        z = min(lst, key=lambda q: abs(q - r)); dist = abs(z - r); flag = dist < tol; ok &= flag
        say(f"  reference {r.real:.7f}{r.imag:+.7f}i: nearest {z.real:.9f}{z.imag:+.9f}i, distance {dist:.2e}  {'ok' if flag else 'FAIL'}")
    say(("PASS" if ok else "FAIL") + f": {len(ref)} reference rates within {tol} of the list of {len(lst)} (known modes off by {rec['known']['0.0']:.1e}, {rec['known']['1.0']:.1e})")
    return 0 if ok else 1


def add_winding(folder, path, walk, procs):
    """the winding of the block's determinant against the list of a spectrum file, written into that file"""
    rec = json.load(open(path)); w = rec["meta"]["omega"]; n = len(rec["list"])
    R = max(6.5, max(z[0] for z in rec["list"]) + 1.0); cache = {}
    pool = workers(procs) if procs > 1 else None
    for h0 in walk:
        t1 = time.time(); k, pts, worst, off = winding(folder, LINE, R, -TOP * w, TOP * w, h0, pool, cache)
        rec["winding"][str(h0)] = [k, pts, worst, off]
        json.dump(rec, open(path, "w"), indent=1)
        say(f"  winding along Re {LINE}..{R}, Im +-{TOP} omega, step {h0}: {k:+.6f} ({pts} points, worst miss of the phase prediction {worst:.2f}, {off:.1e} from an integer), list {n}, {time.time() - t1:.0f} s")
    if pool:
        pool.shutdown()


def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not argv:
        print(__doc__); return 2
    cmd = argv[0]; procs = int(kw.get("procs", 1))
    if cmd == "build":
        build(argv[1], int(kw["J"]), int(kw["M"]), kw["out"], s=kw.get("s"), frac=float(kw.get("frac", 0.85)), procs=procs, chunk=int(kw.get("chunk", 8)), mutate=kw.get("mutate", ""))
        return 0
    if cmd == "check":
        return check(argv[1] if len(argv) > 1 else DEFAULT_STATE, int(kw.get("J", 12)), int(kw.get("M", 9)), kw.get("mutate", ""), procs=procs)
    if cmd == "spectrum":
        folder = argv[1]; shifts = [0.5 + 0j]
        if "list" in kw:
            shifts += [z for z in starts_from(kw["list"]) if z.imag > -1e-6]
        if "shifts" in kw:
            shifts += parse_list(kw["shifts"])
        dedup = []
        for z in shifts:
            if all(abs(z - q) > float(kw.get("merge", 0.3)) for q in dedup):
                dedup.append(z)
        mirrors = kw.get("mirrors", "symmetry"); offset = float(kw.get("offset", 0.01)) * (1 + 1j)
        if mirrors not in ("symmetry", "newton"):
            raise SystemExit("--mirrors is symmetry or newton")
        rec = spectrum(folder, [z + offset for z in dedup], procs, int(kw.get("count", 4)), int(kw.get("basis", 40)), [float(v) for v in kw["walk"].split(",")] if "walk" in kw else (), kw.get("out"), mirrors=mirrors)
        return 0 if rec["ok"] else 1
    if cmd == "compare":
        return compare(argv[1], parse_list(kw["ref"]), float(kw.get("tol", 2e-3)))
    if cmd == "winding":
        add_winding(argv[1], kw["spec"], [float(v) for v in kw["walk"].split(",")], procs)
        return 0
    if cmd == "csv":
        return write_csv(argv[1:], kw["out"])
    print(__doc__); return 2


CSV_COLUMNS = ["solution", "D", "J", "M", "position", "Re", "Im", "known_0", "known_1", "winding", "state_sha"]


def write_csv(files, out):
    """one row per root of each spectrum file, in the order of its list"""
    import csv
    rows = []
    for f in files:
        d = json.load(open(f)); m = d["meta"]; wd = d["winding"]
        wnd = "" if not wd else min(wd.items(), key=lambda kv: float(kv[0]))[1][0]
        for i, (re, im) in enumerate(d["list"]):
            rows.append([m["name"].split("_")[0][1:], m["D"], m["J"], m["M"], i, f"{re:.17g}", f"{im:.17g}", f"{d['known']['0.0']:.3e}", f"{d['known']['1.0']:.3e}",
                         "" if wnd == "" else f"{wnd:.4f}", m["sha"][:16]])
    rows.sort(key=lambda r: (int(r[0]), -float(r[1]), -int(r[2]) * int(r[3]), int(r[4])))
    with open(out, "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(CSV_COLUMNS); wr.writerows(rows)
    say(f"wrote {out}: {len(rows)} rows from {len(files)} files")
    return 0


if __name__ == "__main__":
    sys.exit(main())
