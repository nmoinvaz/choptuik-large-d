#!/usr/bin/env python3
"""mode_field_dd.py: the growing rates of mode_field.py's test field in double-double (#1326).

mode_field.py forms the arrays c (the product by the k-th coefficient of c) and d (the inverse of the truncated product by c, a power at a time) in float64, and
factorizes the pencil M(z) in float64.  From about solution 15 on that loses the low rates: a pair and its copy 2 i omega apart disagree by 5e-4 and more.  Here

  * c and d are formed from the state's decimal digits with python-flint balls at --prec bits (192 and up) and rounded once to double-double.  The balls' radii
    are kept: the largest is printed.  Hand-over: omega and Y are the decimal strings of the file, a is the double of the file's first line (--a=decimal takes its
    digits as written);
  * the pencil of mode_field.py (State.pencil) is formed in double-double, a column of blocks at a time, as the transpose T = M^T that multidouble's HessenbergCLu
    wants (block Hessenberg: row block g holds the blocks (j, g) of M for j >= g - 1);
  * refine is Newton on g(z), [[M, c], [b^T, 0]] [x; g] = [0; 1] as in State.newton, with the residual of every solve in double-double.  The correction comes first
    from a float64 LU of the same matrix (preconditioner); where that does not contract, from HessenbergCLu on the double-double entries (--factor=dd).

    mode_field_dd.py entries STATE --J= --M= [--prec=192] [--tj=0.7]    the exact c and d: radii, and the float64 State's distance from them
    mode_field_dd.py check STATE [--mutate=term|f64|q]                  M(z) in double-double against State.pencil's float64 (small block), and against det(z - L)
    mode_field_dd.py ...                                                (see the sections below)

--mutate=f64 rounds the entries to float64 before everything else: the float64 errors come back.  --mutate=term leaves a term out of M: check fails."""
import hashlib
import os
import sys
import time
from decimal import Decimal
from fractions import Fraction

import numpy as np

import flint
from flint import acb, acb_mat, acb_poly, arb

import mode_field as mf


def say(*a):
    print(*a, flush=True)


def options(argv):
    return mf.options(argv)


def dd_of(x):
    """an arb as the pair of doubles (hi, lo) with hi + lo the midpoint rounded"""
    hi = float(x)
    return hi, float(x - arb(hi))


def parts_of(entries, shape):
    """acb values (row-major list) as [re_hi, re_lo, im_hi, im_lo] arrays of the given shape"""
    out = np.empty((4, len(entries)))
    for i, z in enumerate(entries):
        out[0, i], out[1, i] = dd_of(z.real)
        out[2, i], out[3, i] = dd_of(z.imag)
    return [out[p].reshape(shape) for p in range(4)]


class StateDD:
    """the background of mode_field.State with exact entries: attributes J, M, n, N, a, omega (floats), mu, and the arrays c, d as [4, J + 2, n, n] (the parts
    re_hi, re_lo, im_hi, im_lo; the last row, index J + 1, is zero and stands for every negative power), rounded once from balls at `prec` bits"""

    def __init__(s, path, J, M, prec=0, a_mode="double", mutate="", bound=1e-40):
        """prec 0: the bits the series is expected to need (192 up, the d recursion's balls widen by about 0.4 digits a power), and the build is repeated with more
        bits while the largest ball radius exceeds `bound`"""
        old = flint.ctx.prec
        prec = prec or max(192, int(3.33 * (44 + 0.4 * J)))
        try:
            while True:
                flint.ctx.prec = prec
                s._build(path, J, M, prec, a_mode, mutate)
                if s.radius <= bound or mutate == "f64":
                    break
                prec += int(np.ceil(np.log2(s.radius / bound * 1e-4))) + 16
                say(f"radius above {bound:g}: again at {prec} bits")
        finally:
            flint.ctx.prec = old

    def _build(s, path, J, M, prec, a_mode, mutate):
        t0 = time.time()
        data = open(path, "rb").read(); s.sha = hashlib.sha256(data).hexdigest()
        t = data.split(); Ms, Js = int(t[0]), int(t[1])
        if J > Js or M > Ms:
            raise SystemExit(f"the block ({J}, {M}) is larger than the state ({Js}, {Ms})")
        s.a_text, s.omega_text = t[2].decode(), t[3].decode()
        s.a, s.omega = float(t[2]), float(t[3]); s.prec = prec
        a = arb(s.a) if a_mode == "double" else arb(s.a_text)
        s.a_ball = a
        s.omega_ball = arb(s.omega_text)
        K = (Ms + 1) // 2
        s.J, s.M, s.Ms, s.Js = J, M, Ms, Js
        H = 2 * Ms; s.H = H
        raw = t[4:]; assert len(raw) == (Js + 1) * 2 * K * 2
        zero = acb(0)
        Y = []
        for j in range(J + 1):
            co = [zero] * (2 * H + 1)
            for i in range(K):
                base = j * 4 * K + i * 2                                  # [j, Y, i, re / im]
                z = acb(arb(raw[base].decode()), arb(raw[base + 1].decode()))
                m = 2 * i + 1
                co[H + m] = z; co[H - m] = z.conjugate()
            Y.append(acb_poly(co))
        cut = lambda p: acb_poly((p.coeffs() + [zero] * (4 * H + 1))[H:3 * H + 1])
        E = []
        for k in range(J + 1):
            acc = acb_poly([])
            for i in range(k + 1):
                acc = acc + Y[i] * Y[k - i]
            E.append(cut(acc) * acb(arb(1) / 2))
        c = [acb_poly([zero] * H + [acb(1)] + [zero] * H)]
        for k in range(J):
            acc = acb_poly([])
            for i in range(k + 1):
                acc = acc + c[i] * E[k - i]
            g = cut(acc) * acb(a / 2) + 2 * k * c[k]
            if k > 1:
                g = g - (k - 1) * c[k - 1]
            c.append(g * acb(arb(1) / (k + 1)))
        say(f"series of c to power {J}, harmonics +-{H}, at {prec} bits in {time.time() - t0:.0f} s"); t1 = time.time()
        s.mu = np.arange(-M, M + 1, 2); n = s.n = len(s.mu); s.N = (J + 1) * n
        idx = (H + s.mu[:, None] - s.mu[None, :]).ravel()
        cm = []
        for k in range(J + 1):
            co = (c[k].coeffs() + [zero] * (2 * H + 1))[:2 * H + 1]
            cm.append(acb_mat(n, n, [co[i] for i in idx]))
        dm = [acb_mat(n, n, [acb(1) if i == j else zero for i in range(n) for j in range(n)])]
        for k in range(1, J + 1):
            acc = cm[1] * dm[k - 1]
            for m in range(2, k + 1):
                acc = acc + cm[m] * dm[k - m]
            dm.append(-acc)
        say(f"c and d as {n} x {n} blocks in {time.time() - t1:.0f} s"); t1 = time.time()
        radius = 0.0
        s.c = np.zeros((4, J + 2, n, n)); s.d = np.zeros((4, J + 2, n, n))
        for name, ms in (("c", cm), ("d", dm)):
            arr = s.c if name == "c" else s.d
            for k, m in enumerate(ms):
                ent = [m[i, j] for i in range(n) for j in range(n)]
                radius = max(radius, max(float(z.real.rad()) for z in ent), max(float(z.imag.rad()) for z in ent))
                for p, v in enumerate(parts_of(ent, (n, n))):
                    arr[p, k] = v
        s.radius = radius
        s.imu = np.zeros((4, n))
        for i, m in enumerate(s.mu):
            s.imu[2, i], s.imu[3, i] = dd_of(arb(int(m)) * s.omega_ball)
        s.ia = np.array([dd_of(arb(2 * g) / a) for g in range(J + 1)]).T
        s.d_scale = float(np.max(np.abs(s.d[0])))
        s.c_scale = float(np.max(np.abs(s.c[0])))
        if mutate == "f64":
            for arr in (s.c, s.d):
                arr[1] = 0; arr[3] = 0
        say(f"rounded to double-double in {time.time() - t1:.0f} s; largest ball radius {radius:.1e}, largest |c| {s.c_scale:.3g}, largest |d| {s.d_scale:.3g}")

    SAVED = ("c", "d")

    def save(s, file):
        np.savez(file, c=s.c, d=s.d, imu=s.imu, ia=s.ia, radius=s.radius, prec=s.prec, sha=s.sha, mu=s.mu, a=s.a, omega=s.omega, J=s.J, M=s.M, Ms=s.Ms, Js=s.Js, H=s.H)

    @classmethod
    def load(cls, file):
        z = np.load(file)
        o = cls.__new__(cls)
        o.imu, o.ia = z["imu"], z["ia"]
        o.c, o.d, o.radius, o.prec, o.sha, o.mu, o.a, o.omega = z["c"], z["d"], float(z["radius"]), int(z["prec"]), str(z["sha"]), z["mu"], float(z["a"]), float(z["omega"])
        o.J, o.M, o.Ms, o.Js, o.H = (int(z[k]) for k in ("J", "M", "Ms", "Js", "H"))
        o.n = len(o.mu); o.N = (o.J + 1) * o.n
        return o

    @classmethod
    def cached(cls, path, J, M, folder=None, **kw):
        """the state, read from FOLDER/<state's sha>_J_M.npz if it is there, else built and written"""
        if not folder:
            return cls(path, J, M, **kw)
        os.makedirs(folder, exist_ok=True)
        sha = hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]
        f = os.path.join(folder, f"{sha}_J{J}_M{M}_{kw.get('a_mode', 'double')}_{kw.get('mutate', '')}.npz")
        if os.path.exists(f):
            return cls.load(f)
        o = cls(path, J, M, **kw)
        o.save(f)
        return o

    def k(s, k):
        return np.where(np.asarray(k) < 0, s.J + 1, k)

    def float64_state(s):
        """a mode_field.State whose c and d are these arrays rounded once to float64, for comparisons with the float64 code"""
        o = mf.State.__new__(mf.State)
        o.a, o.omega, o.J, o.M, o.mu, o.n, o.N = s.a, s.omega, s.J, s.M, s.mu, s.n, s.N
        o.c = s.c[0] + 1j * s.c[2]; o.d = s.d[0] + 1j * s.d[2]
        return o


# ---- the pencil in double-double -----------------------------------------------------------------------------------------------------------------------------


import multidouble as md
import mode_dd as mdd
import mode_hlu as hlu


def _flat(a, shape):
    return [np.ascontiguousarray(np.broadcast_to(x, shape)).ravel() for x in a]


def _shape(*parts):
    return np.broadcast_shapes(*(x.shape for p in parts for x in p))


def cmul_(a, b):
    """complex double-double product of arrays [re_hi, re_lo, im_hi, im_lo] of broadcastable shapes"""
    shape = _shape(a, b)
    return [x.reshape(shape) for x in mdd.cmul(_flat(a, shape), _flat(b, shape))]


def cadd_(a, b, sign=1):
    shape = _shape(a, b)
    return [x.reshape(shape) for x in mdd.cadd(_flat(a, shape), _flat(b, shape), sign)]


def rmul_(a, r):
    """the complex array a times the real double-double r = (hi, lo), of broadcastable shapes"""
    shape = _shape(a, r)
    h, l = _flat(r, shape)
    re = md.mul(*_flat(a[:2], shape), h, l); im = md.mul(*_flat(a[2:], shape), h, l)
    return [re[0].reshape(shape), re[1].reshape(shape), im[0].reshape(shape), im[1].reshape(shape)]


def exact_scales(tj, lo, hi):
    """tj^e as (hi, lo) for e = lo..hi, tj the double taken exactly"""
    r = Fraction(float(tj))
    out = np.empty((2, hi - lo + 1))
    for e in range(lo, hi + 1):
        v = r ** e; h = float(v); out[0, e - lo], out[1, e - lo] = h, float(v - Fraction(h))
    return out


class Pencil:
    """M(z) of mode_field.State.pencil in double-double, as T = M^T by block rows for multidouble's HessenbergCLu (row block g of T: the blocks (j, g) of M,
    j >= g - 1).  S is a StateDD; mutate: term (a term left out), q (the Q term halved)"""

    def __init__(s, S, tj, mutate=""):
        s.S, s.tj, s.mutate = S, float(tj), mutate
        s.n, s.J, s.N = S.n, S.J, S.N
        s.scale = exact_scales(tj, -S.J - 2, S.J + 2)               # tj^e at index e + J + 2

    def column(s, g, z):
        """the blocks (j, g) of M for j = max(g - 1, 0) .. J, each [b, a] (b the row's harmonic): four arrays (nj, n, n); z = [re_hi, re_lo, im_hi, im_lo]"""
        S, J, n = s.S, s.J, s.n
        first = max(g - 1, 0); nm = J - g + 1; nj = J - first + 1
        j = first + np.arange(nj); m = np.arange(nm)
        be = mdd.cadd([np.full(n, v) for v in z], [np.full(n, 2.0 * g), np.zeros(n), S.imu[2], S.imu[3]])
        X = cmul_([S.d[p, :nm] for p in range(4)], [x[None, None, :] for x in be])
        if g and s.mutate != "term":
            D1 = [S.d[p][np.where(m - 1 < 0, J + 1, m - 1)] for p in range(4)]
            X = cadd_(X, rmul_(D1, (np.full((1, 1, 1), 2.0 * g), np.zeros((1, 1, 1)))), -1)
        if g:
            X = [np.concatenate([np.zeros((1, n, n)), x]) for x in X]               # the index m = -1
        al = cadd_([np.full((1, 1), v) for v in z], [(2.0 * j + 1)[:, None], np.zeros((nj, 1)), S.imu[2][None, :], S.imu[3][None, :]])
        blk = cmul_([x[:, :, None] for x in al], X)
        coef = np.where(j > 0, -2.0 * (j - 1), 0.0)
        Xp = [np.concatenate([np.zeros((1, n, n)), x[:-1]]) for x in X]
        blk = cadd_(blk, rmul_(Xp, (coef[:, None, None], np.zeros((nj, 1, 1)))))
        if g:
            mm = np.arange(-1, J - g + 1)
            q = cadd_([S.c[p][S.k(np.minimum(mm + 1, J))] for p in range(4)], [2 * S.c[p][S.k(mm)] for p in range(4)], -1)
            q = cadd_(q, [S.c[p][S.k(mm - 1)] for p in range(4)])
            f = 0.5 if s.mutate == "q" else 1.0
            blk = cadd_(blk, rmul_(q, (np.full((1, 1, 1), S.ia[0, g] * f), np.full((1, 1, 1), S.ia[1, g] * f))), -1)
        sc = s.scale[:, (g - j) + J + 2]
        return rmul_(blk, (sc[0][:, None, None], sc[1][:, None, None]))

    def rows(s, g, z, bcol=None, brow=None):
        """block row g of T = M^T (g = J + 1: the border row), as HessenbergCLu wants it: four arrays (n, columns from the block max(g - 1, 0) on [+ the border])"""
        n, J, N = s.n, s.J, s.N
        border = 0 if bcol is None else 1
        if g == J + 1:
            out = np.zeros((4, 1, N + 1))
            out[0, 0, :N], out[2, 0, :N] = brow.real, brow.imag
            return list(out)
        first = max(g - 1, 0); nj = J - first + 1
        blk = s.column(g, z)
        out = np.zeros((4, n, nj * n + border))
        for p in range(4):
            out[p, :, :nj * n] = blk[p].transpose(2, 0, 1).reshape(n, nj * n)
        if border:
            out[0, :, -1], out[2, :, -1] = bcol[g * n:(g + 1) * n].real, bcol[g * n:(g + 1) * n].imag
        return list(out)

    def dense64(s, z, bcol=None, brow=None):
        """T of complex128 (the hi parts), (N + border) square, for the float64 LU"""
        n, J, N = s.n, s.J, s.N
        border = 0 if bcol is None else 1
        T = np.zeros((N + border, N + border), complex)
        for g in range(J + 1):
            R = s.rows(g, z, bcol, brow)
            first = max(g - 1, 0); w = R[0].shape[1]
            T[g * n:(g + 1) * n, first * n:first * n + w] = R[0] + 1j * R[2]
        if border:
            T[-1, :N] = brow
        return T

    def tt_mul(s, z, x, bcol, brow):
        """the bordered matrix [[M, b], [c^T, 0]] = T^T times x (length N + 1, four arrays) in double-double"""
        n, J, N = s.n, s.J, s.N
        y = [np.zeros(N + 1) for _ in range(4)]
        for g in range(J + 2):
            R = s.rows(g, z, bcol, brow)
            if g == J + 1:
                xg = [v[N:N + 1] for v in x]; lo = 0
            else:
                xg = [v[g * n:(g + 1) * n] for v in x]; lo = max(g - 1, 0) * n
            c = mdd.mv([np.ascontiguousarray(r.T) for r in R], xg)
            new = mdd.cadd([v[lo:] for v in y], c)
            for v, w in zip(y, new):
                v[lo:] = w
        return y

    def derivative(s, z, x):
        """M'(z) x in complex128 for x of length N, from the hi parts"""
        n, J, N = s.n, s.J, s.N
        S = s.S
        out = np.zeros(N, complex)
        zc = z[0] + 1j * z[2]
        d = S.d[0] + 1j * S.d[2]; imu = S.imu[2] * 1j
        t = 0 if s.mutate == "term" else 1
        for g in range(J + 1):
            first = max(g - 1, 0); nj = J - first + 1; j = first + np.arange(nj)
            mm = j - g
            D0, D1, D2 = d[S.k(mm)], d[S.k(mm - 1)], d[S.k(mm - 2)]
            be = zc + 2 * g + imu; al = zc + 2 * j[:, None] + 1 + imu[None, :]
            X = D0 * be[None, None, :] - t * 2 * g * D1
            dblk = X + al[:, :, None] * D0 - (2.0 * np.where(j > 0, j - 1, 0))[:, None, None] * D1
            dblk *= (s.tj ** (g - j.astype(float)))[:, None, None]
            out[first * n:] += np.einsum("jba,a->jb", dblk, x[g * n:(g + 1) * n]).reshape(-1)
        return out
