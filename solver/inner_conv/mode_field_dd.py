#!/usr/bin/env python3
"""mode_field_dd.py: the growing rates of mode_field.py's test field in double-double (#1326).

mode_field.py forms the arrays c (the product by the k-th coefficient of c) and d (the inverse of the truncated product by c, a power at a time) in float64, and
factorizes the pencil M(z) in float64.  From about solution 15 on that loses the low rates: a pair and its copy 2 i omega apart disagree by 5e-4 and more.  Here

  * c and d are formed from the state's decimal digits with python-flint balls and rounded once to double-double (StateDD).  The precision is 192 bits and up,
    set from J so that the largest ball radius stays below 1e-40 (--prec=BITS fixes it and skips that test); the radius is printed.  omega and Y are the decimal
    strings of the file, a the double of the file's first line.  The d recursion widens the balls about 0.4 digits a power, while the values move far less
    (J 60: radius 3e-36 at 192 bits, values equal to 6e-47 against 320 bits), so the default is cautious and slow: --prec=256 is enough up to J 100;
  * the pencil of mode_field.State.pencil is formed in double-double a column of blocks at a time (Pencil), as the transpose T = M^T that multidouble's
    HessenbergCLu reads (block Hessenberg: row block g holds the blocks (j, g) of M, j >= g - 1).  Its rows are made on demand: no dense matrix is held;
  * newton refines a root by Newton on the eigenpair, M(z) x = 0, w^H x = 1.  The residual M(z) x is formed in double-double from the exact entries and the
    correction comes from the bordered matrix [[M, M' x], [w^H, 0]] of one factorization: a float64 LU (mode_hlu.HessLU, dense, up to --limit64 = 3000 unknowns)
    or multidouble's HessenbergCLu, chord Newton until the steps stop falling.  Newton on the bordered g(z) of State.newton, which the task named, was tried first:
    at J 120, n 44, tj 0.7 its g is 3e-17 both 1e-6 and 1e-4 from the root while g' at the root is 0.07, so a step from 3e-4 away jumps to another root;
  * around is mode_field.State.around with solves in double-double; logdet is the log of the double-double LU's pivots; walk, spectrum and table are mode_field.py's
    own, run on this State (the solves are the only change).

    mode_field_dd.py spectrum STATE --J= --M= --out=DIR [--start=FORECAST.csv] [--cache=DIR] [--factor=f64|dd|auto] [--mutate=f64|term|q] [--procs=N] [mode_field.py's options]
    mode_field_dd.py walk STATE --J= --M= --out=DIR --list=SPECTRUM.json [--cache=DIR] [--pieces=48] [--procs=N]
    mode_field_dd.py table DIR [--csv=...]                     (as mode_field.py's)
    mode_field_dd.py diff A.json --with=B.json [--max=] [--min=]   the roots of two spectrum files against each other
    mode_field_dd.py vs_table SPECTRUM.json --solution=N [--csv=] [--times=10] [--floor=1e-9] [--perturb=]   the roots against a table's rows of one solution
    mode_field_dd.py f64 STATE --list=SPECTRUM.json [--tj=0.7] [--offset=1e-4] [--max=] [--line=-1.5] [--upper=]   float64's Newton from each double-double root: its distance
    mode_field_dd.py check STATE [--J=8 --M=7] [--mutate=term|q|f64]
    mode_field_dd.py entries STATE --J= --M= [--prec=]         the balls' radius and how far float64's c and d are from the exact ones
    mode_field_dd.py tj STATE --J= --M= [--tjs=0.5,0.6,0.7,0.8,0.9] [--entries=f64,exact64,dd] [--target=Z]    the roots nearest to Z (default i omega) at each scaling
    mode_field_dd.py starts --solution=N [--csv=]    a start file from a table's pairs (rate + 0.02, swing + 0.01), to stdout
    mode_field_dd.py forecast [--J= --M=] [--k=6.2e-9]    the time and memory of one block from the benchmarks of bench
    mode_field_dd.py bench STATE --J= --M= [--keep=0|1] [--prec=192] [--around=1]    one factorization: seconds, peak memory (and one start's Arnoldi and Newton)

--procs=N runs the starts of --start, and then the refinements, in N worker processes, each holding its own factorization (16 N^2 bytes with the factors kept; `forecast` prints it).  A factorization is one thread whatever
RAYON_NUM_THREADS says (bench, 2026-12-29: 26.5 s at 4 threads and 26.0 s at 8, cpu seconds equal to wall), so the cores are used by --procs, not by threads.  --cache=DIR keeps the exact arrays (c, d) of each block in an npz, so that a pool's workers read them (default: a folder in the temporary directory).  Without
--start, spectrum takes its starts from the dense float64 eigenvalues of the exact entries rounded to float64, as mode_field.py does, which is only for blocks
below about 3000 unknowns; with --start=FORECAST.csv (columns rate, swing) it uses `around`.

check compares M(z) with flint's block by block (1e-27 of the largest entry), det M with det(z - L) of float64's dense L (1e-9), and a root with float64's (1e-9);
--mutate=term leaves a term out of M, q halves the Q term, f64 rounds the entries to float64: each must exit 1.  Numerical evidence, not a certificate.
"""
import hashlib
import json
import os
import sys
import tempfile
import time
from decimal import Decimal
from fractions import Fraction

import numpy as np

import flint
from flint import acb, acb_mat, acb_poly, arb

import mode_field as mf

STATE64 = mf.State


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

    def __init__(s, path, J, M, prec=0, a_mode="double", mutate="", bound=1e-40, keep_balls=False):
        """prec 0: the bits the series is expected to need (192 up, the d recursion's balls widen by about 0.4 digits a power), and the build is repeated with more
        bits while the largest ball radius exceeds `bound`"""
        old = flint.ctx.prec
        explicit = bool(prec)
        prec = prec or max(192, int(3.33 * (44 + 0.4 * J)))
        try:
            while True:
                flint.ctx.prec = prec
                s._build(path, J, M, prec, a_mode, mutate, keep_balls)
                if explicit or s.radius <= bound or mutate == "f64":
                    break
                prec += int(np.ceil(np.log2(s.radius / bound * 1e-4))) + 16
                say(f"radius above {bound:g}: again at {prec} bits")
        finally:
            flint.ctx.prec = old

    def _build(s, path, J, M, prec, a_mode, mutate, keep_balls=False):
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
        s.balls = (cm, dm) if keep_balls else None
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
        o = STATE64.__new__(STATE64)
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

    def second(s, x):
        """P2 x in complex128, P2 the coefficient of z^2 in M(z): the blocks tj^(g - j) d[j - g]"""
        n, J, N = s.n, s.J, s.N
        S = s.S
        out = np.zeros(N, complex)
        d = S.d[0] + 1j * S.d[2]
        for g in range(J + 1):
            first = max(g - 1, 0); j = first + np.arange(J - first + 1)
            blk = d[S.k(j - g)] * (s.tj ** (g - j.astype(float)))[:, None, None]
            out[first * n:] += np.einsum("jba,a->jb", blk, x[g * n:(g + 1) * n]).reshape(-1)
        return out


class Fact64:
    """mode_hlu.HessLU of the dense T, with the solves of mode_field.State"""

    def __init__(s, T, n, border):
        s.f = hlu.HessLU(T, n, border)

    def solve(s, b): return s.f.solve(b)
    def solve_t(s, b): return s.f.solve_t(b)
    def logdet(s): return s.f.logdet()


def factor(P, z4, bcol, brow, kind, keep=True):
    """the LU of T = M(z)^T (bordered when bcol is given): kind f64 (mode_hlu.HessLU, dense T in memory) or dd (multidouble's HessenbergCLu, the rows made on demand)"""
    border = 0 if bcol is None else 1
    if kind == "f64":
        return Fact64(P.dense64(z4, bcol, brow), P.n, border)
    return hlu.HessDD(md.HessenbergCLu(lambda g: P.rows(g, z4, bcol, brow), P.n, P.J + 1, border, keep, "none"))


def cfrom_(v):
    return [v.real.copy(), np.zeros(len(v)), v.imag.copy(), np.zeros(len(v))]


def ctop_(a):
    return a[0] + 1j * a[2]


def dd_complex(z):
    return [z.real, 0.0, z.imag, 0.0]


def dd_value(z4):
    return complex(z4[0] + z4[1], z4[2] + z4[3])


def dd_shift(z4, dz):
    """z4 + dz, dz a complex128"""
    re = md.add(np.array([z4[0]]), np.array([z4[1]]), np.array([dz.real]), np.zeros(1))
    im = md.add(np.array([z4[2]]), np.array([z4[3]]), np.array([dz.imag]), np.zeros(1))
    return [float(re[0][0]), float(re[1][0]), float(im[0][0]), float(im[1][0])]


class FieldDD:
    """what mode_field.State is for mode_field.py's spectrum, walk and table, with exact entries and double-double solves: newton, around, logdet.  FACTOR (env
    MODE_FIELD_DD_FACTOR, default auto) is f64 (a float64 LU as preconditioner), dd (HessenbergCLu) or auto (f64 while it contracts)"""

    def __init__(s, path, J, M, cache=None, factor_kind=None):
        cache = cache or os.environ.get("MODE_FIELD_DD_CACHE") or None
        s.path, s.cache = path, cache
        s.kind = factor_kind or os.environ.get("MODE_FIELD_DD_FACTOR", "auto")
        s.S = StateDD.cached(path, J, M, folder=cache)
        s.sha, s.a, s.omega, s.J, s.M, s.n, s.N, s.mu = s.S.sha, s.S.a, s.S.omega, s.S.J, s.S.M, s.S.n, s.S.N, s.S.mu
        s.c = s.S.c[0] + 1j * s.S.c[2]
        s.k = s.S.k
        s.states, s.pencils, s.stats, s.done = {"": s.S}, {}, {}, {}
        s.limit64 = int(os.environ.get("MODE_FIELD_DD_LIMIT64", 3000))
        s.cache_rows = int(os.environ.get("MODE_FIELD_DD_ROWS", 10000))

    def dense(s, tj, mutate=""):
        """L of order 2N from the exact entries rounded to float64: where the starts come from when no --start is given"""
        return s.S.float64_state().dense(tj, mutate)

    def pencil_of(s, tj, mutate=""):
        key = (float(tj), mutate)
        if key not in s.pencils:
            flag = "f64" if mutate == "f64" else ""
            if flag not in s.states:
                s.states[flag] = StateDD.cached(s.path, s.J, s.M, folder=s.cache, mutate=flag)
            s.pencils[key] = Pencil(s.states[flag], tj, "" if mutate == "f64" else mutate)
        return s.pencils[key]

    def logdet(s, z, tj, mutate=""):
        """log det M(z) over the free factors, the LU in double-double"""
        P = s.pencil_of(tj, mutate)
        f = factor(P, dd_complex(complex(z)), None, None, "dd", keep=False)
        v = f.logdet()
        free = z + mf.FREE + 2 * np.arange(s.J + 1)[:, None] + 1j * s.mu[None, :] * s.omega
        return v - np.sum(np.log(free)) - np.sum(np.log(free + 1))

    def m_rows(s, P, z4):
        """the block rows of T = M^T, kept when the matrix is small enough, else made again at every product"""
        if P.N > s.cache_rows:
            return None
        return [P.rows(g, z4) for g in range(P.J + 1)]

    def m_mul(s, P, z4, x, rows):
        """M(z) x in double-double (x: four arrays of length N)"""
        n, J, N = P.n, P.J, P.N
        y = [np.zeros(N) for _ in range(4)]
        for g in range(J + 1):
            R = rows[g] if rows is not None else P.rows(g, z4)
            lo = max(g - 1, 0) * n
            c = mdd.mv([np.ascontiguousarray(r.T) for r in R], [v[g * n:(g + 1) * n] for v in x])
            new = mdd.cadd([v[lo:] for v in y], c)
            for v, w in zip(y, new):
                v[lo:] = w
        return y

    def newton(s, z, tj, mutate="", steps=40):
        """a root of det M(z) as the eigenpair (x, z) of M(z) x = 0, w^H x = 1 by Newton: the residual M(z) x is formed in double-double, the correction from the
        bordered matrix [[M, M' x], [w^H, 0]] of one factorization (float64 LU while that contracts and the matrix is small, else HessenbergCLu), chord until the steps
        stop falling.  x starts from inverse iteration at z.  Returns z and the size of the last step; the double-double root is s.root.  (Newton on the bordered g(z)
        of State.newton needs border vectors that are the eigenvectors, and even then g is a pole beside its zero at J 120: see notes in the module docstring)"""
        P = s.pencil_of(tj, mutate)
        N = P.N
        for (t0, m0, z0), (z4, size, xd, stats) in s.done.items():
            if t0 == float(tj) and m0 == mutate and abs(z0 - complex(z)) < 1e-9 and size < 1e-12:
                s.root, s.eigenvector, s.stats = z4, xd, stats
                return dd_value(z4), size
        start = complex(z)
        z4 = dd_complex(start)
        kind = s.kind if s.kind != "auto" else ("f64" if N + 1 <= s.limit64 else "dd")
        s.stats = dict(factorizations=0, kind=kind, switched=0, residual=None)
        f0 = factor(P, z4, None, None, kind)
        s.stats["factorizations"] += 1
        x = np.random.default_rng(5).standard_normal(N) + 1j * np.random.default_rng(6).standard_normal(N)
        for _ in range(4):
            x = f0.solve_t(x); x /= np.linalg.norm(x)
        del f0
        xd = cfrom_(x)
        w = x / np.vdot(x, x).real
        f, last, size, ratio, hist, bad = None, np.inf, np.inf, 0.0, [], 0
        for it in range(steps):
            rows = s.m_rows(P, z4)
            r = s.m_mul(P, z4, xd, rows)
            nr = complex(np.vdot(w, ctop_(xd)) - 1)
            rhs = np.concatenate([-ctop_(r), [-nr]])
            if f is None or ratio > 0.1:
                x64 = ctop_(xd)
                dMx = P.derivative(z4, x64)
                f = factor(P, z4, w.conj(), dMx, s.stats["kind"])
                s.stats["factorizations"] += 1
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
            s.stats["residual"] = float(np.linalg.norm(ctop_(r)) / np.linalg.norm(ctop_(xd)))
            if size < 1e-27 or (size > last / 2 and size < 1e-20 and it > 2):
                break
            bad = bad + 1 if it >= 2 and size > 1e-4 and size > last / 2 else 0
            if bad >= 2:                                                # not contracting: a start that is no root's
                break
            if ratio > 0.1 and size > 1e-6:
                f = None
            last = size
            if size > 1e-6 and it < 6:
                x64 = ctop_(xd); w = x64 / np.vdot(x64, x64).real
                f = None
        s.root = z4; s.eigenvector = xd
        s.stats.update(steps=it + 1, last_step=size, sizes=hist)
        s.done[(float(tj), mutate, start)] = s.done[(float(tj), mutate, dd_value(z4))] = (z4, size, xd, dict(s.stats))
        return dd_value(z4), size

    def around(s, z, tj, count=8, basis=48, mutate=""):
        """the `count` roots of det M nearest to z by Arnoldi's method on the inverse of the quadratic pencil shifted to z; the solves are the double-double LU's"""
        from scipy.sparse.linalg import LinearOperator, eigs
        P = s.pencil_of(tj, mutate)
        N = P.N
        f = factor(P, dd_complex(complex(z)), None, None, "dd")

        def step(v):
            p, q = v[:N], v[N:]
            return np.concatenate([-f.solve_t(P.derivative(dd_complex(complex(z)), p) + P.second(q)), p])
        op = LinearOperator((2 * N, 2 * N), matvec=step, dtype=complex)
        w = eigs(op, k=count, ncv=basis, which="LM", tol=1e-10, return_eigenvectors=False, v0=np.random.default_rng(1).standard_normal(2 * N) + 0j)
        return [complex(v) for v in z + 1 / w]


# ---- the checks ----------------------------------------------------------------------------------------------------------------------------------------------


def exact_pencil(S, z, tj, prec=256):
    """M(z) of mode_field.State.pencil from S's balls (S built with keep_balls) by flint matrix arithmetic, a block at a time, as a dense N x N array of acb"""
    old = flint.ctx.prec; flint.ctx.prec = prec
    try:
        cm, dm = S.balls
        J, n = S.J, S.n
        zero = acb_mat(n, n)
        c = lambda k: cm[k] if 0 <= k <= J else zero
        d = lambda k: dm[k] if 0 <= k <= J else zero
        zb = acb(arb(z.real), arb(z.imag)); a = S.a_ball; om = S.omega_ball
        t = arb(Fraction(float(tj)).numerator) / arb(Fraction(float(tj)).denominator)
        imu = [acb(0, arb(int(m)) * om) for m in S.mu]
        Mx = acb_mat(S.N, S.N)
        for j in range(J + 1):
            al = [zb + 2 * j + 1 + v for v in imu]
            for i in range(min(j + 2, J + 1)):
                be = [zb + 2 * i + v for v in imu]
                def cinv(row):
                    D = d(row - i); E = d(row - i - 1)
                    return acb_mat(n, n, [D[r, q] * be[q] - 2 * i * E[r, q] for r in range(n) for q in range(n)])
                X = cinv(j)
                Xp = cinv(j - 1) if j else zero
                q = c(min(j - i + 1, J)) - c(j - i) * 2 + c(j - i - 1)
                sc = t ** (i - j)
                blk = acb_mat(n, n, [(al[r] * X[r, qq] - 2 * (j - 1) * Xp[r, qq] * (1 if j else 0) - 2 * i / a * q[r, qq]) * sc for r in range(n) for qq in range(n)])
                for r in range(n):
                    for qq in range(n):
                        Mx[j * n + r, i * n + qq] = blk[r, qq]
        return Mx
    finally:
        flint.ctx.prec = old


def check(path, kw):
    """the double-double pencil against flint's, entry by entry (1e-27 of the largest), its determinant against det(z - L) of float64's dense L (1e-9), and a dd root
    against float64's from the same start; mutations: term, q (a term left out or halved), f64 (entries rounded to float64)"""
    mutate = kw.get("mutate", "")
    J, M = int(kw.get("J", 8)), int(kw.get("M", 7))
    exact = StateDD(path, J, M, keep_balls=True)
    st = StateDD(path, J, M, mutate="f64") if mutate == "f64" else exact
    F = mf.State(path, J, M)
    worst = {"entries": 0.0, "determinant": 0.0, "root": 0.0}
    for tj in (0.7, 1.0):
        P = Pencil(st, tj, "" if mutate == "f64" else mutate)
        for z in (-2.1 + 0.5j, 0.3 + 4j, 2 + 1j):
            z4 = dd_complex(z)
            T = np.zeros((P.N, P.N), object)
            R = [P.rows(g, z4) for g in range(J + 1)]
            ref = exact_pencil(exact, z, tj)
            big = 0.0; err = 0.0
            flint.ctx.prec = 256
            for g in range(J + 1):
                first = max(g - 1, 0); w = R[g][0].shape[1]
                for r in range(P.n):
                    for q in range(w):
                        jr, qq = divmod(q, P.n)
                        row_m = (first + jr) * P.n + qq          # the row of M this entry of T lies in
                        e = ref[row_m, g * P.n + r]
                        x = arb(float(R[g][0][r, q])) + arb(float(R[g][1][r, q])); y = arb(float(R[g][2][r, q])) + arb(float(R[g][3][r, q]))
                        err = max(err, float(abs(acb(x, y) - e).mid()))
                        big = max(big, float(abs(e).mid()))
            flint.ctx.prec = 53
            worst["entries"] = max(worst["entries"], err / big / 1e-27)
            f = factor(P, z4, None, None, "dd", keep=False)
            sign, l1 = np.linalg.slogdet(z * np.eye(2 * P.N) - F.dense(tj))
            v = f.logdet()
            dev = abs(np.exp(v - l1) / sign - 1)
            worst["determinant"] = max(worst["determinant"], min(dev, 1e3) / 1e-9)
            say(f"tj {tj}, z {z}: entries {err / big:.1e} of the largest, det M / det(z - L) - 1 = {dev:.1e}")
    D = FieldDD.__new__(FieldDD)
    ev = np.linalg.eigvals(F.dense(0.7))
    z0 = min((z for z in ev if z.real > -1.5 and abs(z.imag) < 3), key=lambda z: -z.real)
    D.path, D.cache, D.kind, D.states, D.pencils, D.stats, D.done = path, None, "auto", {"": st}, {}, {}, {}
    D.S = st; D.J, D.M, D.n, D.N, D.limit64, D.cache_rows = J, M, st.n, st.N, 3000, 10000
    zr, _ = D.newton(z0 + 1e-3, 0.7, "" if mutate == "f64" else mutate)
    zf, _ = F.newton(z0, 0.7)
    worst["root"] = abs(zr - zf) / 1e-9
    say(f"largest dd root {zr:.15f} against float64's {zf:.15f}: {abs(zr - zf):.1e}")
    ok = all(v < 1 for v in worst.values())
    say(f"over the limits: entries {worst['entries']:.1e}, determinant {worst['determinant']:.1e}, root {worst['root']:.1e}")
    say(("PASS" if ok else "FAIL") + " check" + (f" (mutation {mutate})" if mutate else ""))
    return 0 if ok else 1



def entries(path, kw):
    """the exact c and d: the balls' radius, and how far the float64 State's arrays are from them"""
    J, M = int(kw["J"]), int(kw["M"])
    S = StateDD.cached(path, J, M, folder=kw.get("cache"), prec=int(kw.get("prec", 0)))
    F = mf.State(path, J, M); O = S.float64_state()
    say(f"state {os.path.basename(path)} ({S.sha[:16]}), block ({J}, {M}), order {S.N}, {S.prec} bits, largest ball radius {S.radius:.1e}")
    say(f"float64 State against the exact arrays: c {np.abs(F.c - O.c).max():.1e}, d {np.abs(F.d - O.d).max():.1e} (largest |d| {S.d_scale:.3g})")
    return 0


def bench(path, kw):
    """one factorization in double-double of the pencil at z = --z (default -1 + 1i): the seconds the rows take to make, the LU's, the peak memory; --keep=0 for a
    determinant only"""
    import resource
    J, M = int(kw["J"]), int(kw["M"])
    t0 = time.time()
    S = StateDD.cached(path, J, M, folder=kw.get("cache"), prec=int(kw.get("prec", 192)))
    t1 = time.time()
    P = Pencil(S, float(kw.get("tj", 0.7)))
    z = complex(kw.get("z", "-1+1j")); z4 = dd_complex(z)
    t2 = time.time()
    for g in range(0, J + 1, max(1, (J + 1) // 8)):
        P.rows(g, z4)
    rows_s = (time.time() - t2) / len(range(0, J + 1, max(1, (J + 1) // 8)))
    t3 = time.time(); c3 = sum(os.times()[:2])
    keep = kw.get("keep", "1") != "0"
    f = factor(P, z4, None, None, "dd", keep=keep)
    t4 = time.time(); c4 = sum(os.times()[:2])
    ld = f.logdet()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2
    say(f"order {P.N} (J {J}, n {S.n}), threads {os.environ.get('RAYON_NUM_THREADS', 'all')}: state {t1 - t0:.0f} s, rows {rows_s:.2f} s a block row (about {rows_s * (J + 1) / 2:.0f} s in all, "
        f"half-size rows on average), factorization {t4 - t3:.1f} s wall, {c4 - c3:.1f} s cpu, logdet {ld.real:.6f}, peak memory {rss:.2f} GB, keep={int(keep)}")
    if kw.get("around", "0") != "0":
        D = FieldDD(path, J, M, cache=kw.get("cache"), factor_kind="dd")
        z0 = 1j * S.omega + 0.01 + 0.01j
        t5 = time.time(); c5 = sum(os.times()[:2])
        roots = D.around(z0, 0.7, count=8)
        t6 = time.time(); c6 = sum(os.times()[:2])
        z, dz = D.newton(min(roots, key=lambda w: abs(w - z0)), 0.7)
        t7 = time.time()
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2
        say(f"order {P.N}: around (8 roots, one factorization and the Arnoldi solves) {t6 - t5:.0f} s wall, {c6 - c5:.0f} s cpu; Newton from its nearest root {t7 - t6:.0f} s "
            f"(step {dz:.1e}, stats {D.stats}); peak memory {rss:.2f} GB")
    return 0


def forecast(kw):
    """the cost of one block from the benchmarks of bench (J + 1 blocks of n = M + 1, N = (J + 1) n): a factorization takes k (J + 1)^2 n^3 seconds on one thread (k = 6.2e-9,
    from N 3000, 6000 and 9000 at n 50: 6.4, 5.8 and 6.5 e-9; threads change nothing), holds 16 N^2 bytes with its factors kept and about 0.07 GB + 1.9e-5 N n / 50 GB without them,
    and an Arnoldi pass (`around`, kept factors) takes 1.5e-6 N^2 seconds (14, 53 and 120 s on a loaded machine).  The same formulas are printed for the measured orders to compare"""
    k = float(kw.get("k", 6.2e-9))
    say(f"{'J':>4} {'M':>3} {'N':>6} {'factorization s':>16} {'keep=1 GB':>10} {'keep=0 GB':>10} {'Arnoldi s':>10}")
    for J, M in [(59, 49), (119, 49), (179, 49)] + ([(int(kw["J"]), int(kw["M"]))] if "J" in kw else []):
        n = M + 1; N = (J + 1) * n
        say(f"{J:>4} {M:>3} {N:>6} {k * (J + 1) ** 2 * n ** 3:>16.0f} {0.1 + 1.6e-8 * N * N:>10.2f} {0.07 + 1.9e-5 * N * n / 50:>10.2f} {1.5e-6 * N * N:>10.0f}")
    return 0


def scan_tj(path, kw):
    """the roots nearest to a target (default i omega, the known rate 0 of the test field) from Arnoldi's method at each radial scaling --tjs, with float64's own entries
    (f64), the exact entries rounded once to float64 (exact64) and double-double (dd); the nearest root is the known one, the others show where the arithmetic's
    spurious roots lie"""
    J, M = int(kw["J"]), int(kw["M"])
    S = StateDD.cached(path, J, M, folder=kw.get("cache"), prec=int(kw.get("prec", 0)))
    F = STATE64(path, J, M); O = S.float64_state()
    om = F.omega
    target = complex(kw["target"]) if "target" in kw else 1j * om
    which = kw.get("entries", "f64,exact64,dd").split(",")
    worst = 0.0
    for tj in (float(v) for v in kw.get("tjs", "0.5,0.6,0.7,0.8,0.9").split(",")):
        for name in which:
            t = time.time()
            if name == "dd":
                D = FieldDD(path, J, M, cache=kw.get("cache"), factor_kind="dd")
                roots = D.around(target + 0.01 + 0.01j, tj, count=8)
                if "refine" in kw:
                    z, _ = D.newton(min(roots, key=lambda z: abs(z - target)), tj)
                    roots = [z] + [r for r in roots if abs(r - z) > 1e-6]
            else:
                roots = (F if name == "f64" else O).around(target + 0.01 + 0.01j, tj, count=8)
            roots = sorted(roots, key=lambda z: abs(z - target))
            if name == "dd":
                worst = max(worst, abs(roots[0] - target))
            say(f"tj {tj} {name:7s}: miss {abs(roots[0] - target):.2e}; next roots " + ", ".join(f"{abs(z - target):.2e}" for z in roots[1:4]) + f"  [{time.time() - t:.0f} s]")
    return 0


def diff(a, kw):
    """compares the roots of two spectrum files (json of mode_field.py or of this module): each root of A against the nearest of B (mod 2 i omega is not taken),
    the largest and the sum of the differences; exit 1 if the largest is above --max or below --min (the control: an f64 run against an exact one must be above 1e-14)"""
    A, B = json.load(open(a)), json.load(open(kw["with"]))
    za = [complex(e["re"], e["im"]) for e in A["eigen"]]; zb = [complex(e["re"], e["im"]) for e in B["eigen"]]
    rows = sorted(((min(abs(z - w) for w in zb), z) for z in za), key=lambda r: -r[1].real)
    worst = max(r[0] for r in rows)
    for d, z in rows:
        say(f"  lam {z.real:+.12f} {z.imag:+.12f}i  nearest root of B {d:.1e} away")
    say(f"{len(za)} roots of A, {len(zb)} of B; largest difference {worst:.2e}")
    ok = worst <= float(kw.get("max", np.inf)) and worst >= float(kw.get("min", 0.0)) and len(za) == len(zb)
    say(("PASS" if ok else "FAIL") + " diff")
    return 0 if ok else 1


def starts_of(kw):
    """prints a start file (columns rate, swing) for --start from a table's spherical pairs of --solution=N (--csv=data/mode_field.csv): each rate plus 0.02 and each swing
    plus 0.01, so that the starts are not the answers; the known rates at Im 0 and +-omega are added by mode_field.starts"""
    import csv
    path = kw.get("csv", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "mode_field.csv"))
    say("rate,swing")
    for r in csv.DictReader(open(path)):
        if r["solution"] == kw["solution"] and r["role"] == "spherical" and float(r["rate_im"]) > 0 and float(r["rate_re"]) > 2.05:
            say(f"{float(r['rate_re']) + 0.02!r},{float(r['rate_im']) + 0.01!r}")
    return 0


def vs_table(a, kw):
    """the roots of a spectrum file against a table's rows of one solution (--solution=N, --csv=data/mode_field.csv): each spherical row's rate L = lam + 2 against the nearest root,
    next to the row's own `change` (float64's change from its smaller block to its larger).  Exit 1 if a spherical row is off by more than --times (default 10) of its change plus --floor
    (default 1e-9), or has no root.  --perturb=X moves one root by X first: the control, which must exit 1 at X = 1e-5"""
    A = json.load(open(a))
    sol = kw["solution"]
    import csv
    rows = [r for r in csv.DictReader(open(kw.get("csv", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "mode_field.csv")))) if r["solution"] == sol]
    za = [complex(e["re"], e["im"]) for e in A["eigen"]]
    if "perturb" in kw:
        za[0] += float(kw["perturb"])
    times, floor = float(kw.get("times", 10)), float(kw.get("floor", 1e-9))
    ok, worst = True, 0.0
    for r in rows:
        L = complex(float(r["rate_re"]), float(r["rate_im"]))
        lam = L - 2
        best = min(za, key=lambda z: abs(z - lam))
        d = abs(best - lam)
        if r["role"] == "spherical":
            ch = float(r["change"])
            good = d <= times * ch + floor
            worst = max(worst, d / (times * ch + floor))
            ok &= good
            say(f"  L {L.real:+.9f} {L.imag:+.9f}i  table (J {r['J']}, M {r['M']}) against ours: {d:.1e}; table's own change {ch:.1e}  {'ok' if good else 'OFF'}")
        else:
            say(f"  L {L.real:+.9f} {L.imag:+.9f}i  {r['role']}: {d:.1e} from our nearest root, which is at L {best.real + 2:+.9f} {best.imag:+.9f}i")
    spherical = sum(r["role"] == "spherical" for r in rows)
    say(f"solution {sol}: {spherical} spherical rows of the table, our block (J {A['J']}, M {A['M']}); the largest difference is {worst:.2f} of its allowance (times {times:g} the change + {floor:g})")
    say(("PASS" if ok else "FAIL") + " vs_table")
    return 0 if ok else 1


def f64_errors(path, kw):
    """float64's own Newton (mode_field.State.newton, float64 entries) from each root of a spectrum file (--list=, double-double or float64 values) moved by --offset
    (default 1e-4) at --tj (default 0.7): how far the float64 pencil's roots are from the double-double ones, root by root; exit 1 if --max is given and exceeded"""
    ref = json.load(open(kw["list"]))
    J, M = ref["J"], ref["M"]; tj = float(kw.get("tj", 0.7)); off = float(kw.get("offset", 1e-4))
    F = STATE64(path, J, M)
    if F.sha != ref["state_sha256"] if hasattr(F, "sha") else False:
        raise SystemExit("--list is of another state")
    worst = 0.0
    rows = []
    for e in sorted(ref["eigen"], key=lambda e: -e["re"]):
        z = complex(e["re"], e["im"])
        if abs(z.imag) > F.omega * float(kw.get("top", 1.05)) or z.imag < -1e-9 or z.real < float(kw.get("line", -1.5)) or z.real > float(kw.get("upper", np.inf)):
            continue
        t = time.time()
        z64, dz = F.newton(z + off, tj, "", 12)
        rows.append((z, abs(z64 - z), dz))
        worst = max(worst, abs(z64 - z))
        say(f"  lam {z.real:+.9f} {z.imag:+.9f}i  float64 root {abs(z64 - z):.1e} away (step {dz:.1e}, {time.time() - t:.0f} s)")
    say(f"largest {worst:.2e} over {len(rows)} roots at tj {tj}")
    ok = worst <= float(kw.get("max", np.inf))
    say(("PASS" if ok else "FAIL") + " f64")
    return 0 if ok else 1


PROCS, ARGS = 1, ()


def gather_job(job):
    """one start of gather_dd, in a pool worker: the polished roots near it"""
    z, tj, reach, mutate = job
    S = mf.W["S"]
    t = time.time()
    kept, dropped = [], 0
    for w in sorted((w for w in S.around(z + 0.01 + 0.01j, tj, mutate=mutate) if abs(w - z) < reach), key=lambda w: abs(w - z)):
        if any(abs(w - v) < 1e-4 for v in kept):
            continue
        r, size = S.newton(w, tj, mutate, 12)
        if size < 1e-12 and abs(r - w) < 0.3 and not any(abs(r - v) < 1e-6 for v in kept):
            kept.append(r)
        else:
            dropped += 1
    return z, kept, dropped, time.time() - t


def gather_dd(S, shifts, tj, reach, mutate=""):
    """mode_field.gather with each Arnoldi value polished by Newton at once and kept only if the polish converges (to 1e-12, within 0.3 of the value): the values
    that fail are float64 noise of the Krylov vectors, not roots (J 120: 0.03 to 0.1 from the known rate at Im omega); the polished roots are cached for refine"""
    found = []
    if PROCS > 1:
        starts = []
        for z in sorted((z for z in shifts if z.imag >= 0), key=lambda z: (-z.real, z.imag)):
            if not any(abs(z - w) < 0.05 for w in starts):
                starts.append(z)
        with mf.mp.get_context("spawn").Pool(PROCS, initializer=mf.attach, initargs=ARGS) as pool:
            for z, kept, dropped, sec in pool.imap(gather_job, [(z, tj, reach, mutate) for z in starts]):
                new = [r for r in kept if not any(abs(r - v) < 1e-6 for v in found)]
                found += new
                say(f"  near L {z.real + 2:.3f} {z.imag:+.3f}i, {sec:.0f} s: " + ", ".join(f"{w.real + 2:.6f} {w.imag:+.6f}i" for w in new) + (f"; {dropped} values dropped" if dropped else ""))
        return found + [w.conjugate() for w in found if w.imag > 1e-6 and not any(abs(w.conjugate() - v) < 1e-4 for v in found)]
    for z in sorted((z for z in shifts if z.imag >= 0), key=lambda z: (-z.real, z.imag)):
        if any(abs(z - w) < 0.05 for w in found):
            continue
        t = time.time()
        cand = sorted((w for w in S.around(z + 0.01 + 0.01j, tj, mutate=mutate) if abs(w - z) < reach), key=lambda w: abs(w - z))
        new, dropped = [], 0
        for w in cand:
            if any(abs(w - v) < 1e-4 for v in found + new):
                continue
            r, size = S.newton(w, tj, mutate, 12)
            if size < 1e-12 and abs(r - w) < 0.3 and not any(abs(r - v) < 1e-6 for v in found + new):
                new.append(r)
            else:
                dropped += 1
        found += new
        say(f"  near L {z.real + 2:.3f} {z.imag:+.3f}i, {time.time() - t:.0f} s: " + ", ".join(f"{w.real + 2:.6f} {w.imag:+.6f}i" for w in new) + (f"; {dropped} values dropped" if dropped else ""))
    return found + [w.conjugate() for w in found if w.imag > 1e-6 and not any(abs(w.conjugate() - v) < 1e-4 for v in found)]


def patched(cmd, path, kw):
    """mode_field.py's spectrum, walk and table with this module's State: the solves are double-double"""
    os.environ["MODE_FIELD_DD_CACHE"] = os.path.abspath(kw.get("cache") or os.path.join(tempfile.gettempdir(), "mode_field_dd_cache"))
    if "factor" in kw:
        os.environ["MODE_FIELD_DD_FACTOR"] = kw["factor"]
    global PROCS, ARGS
    PROCS, ARGS = int(kw.get("procs", 1)), (path, int(kw["J"]), int(kw["M"]))
    mf.State = lambda p, J, M: FieldDD(p, J, M)
    mf.attach = attach
    mf.gather = gather_dd
    return dict(spectrum=mf.spectrum, walk=mf.walk, table=mf.table)[cmd](path, kw)


def attach(path, J, M):
    mf.W["S"] = FieldDD(path, J, M)


def main():
    arg, kw = options(sys.argv[1:])
    if arg == ["forecast"]:
        return forecast(kw)
    if arg == ["starts"]:
        return starts_of(kw)
    if len(arg) != 2 or arg[0] not in ("check", "entries", "bench", "tj", "diff", "vs_table", "f64", "spectrum", "walk", "table"):
        print(__doc__)
        return 2
    if arg[0] in ("spectrum", "walk", "table"):
        return patched(arg[0], arg[1], kw)
    return dict(check=check, entries=entries, bench=bench, tj=scan_tj, diff=diff, vs_table=vs_table, f64=f64_errors)[arg[0]](arg[1], kw)


if __name__ == "__main__":
    sys.exit(main())
