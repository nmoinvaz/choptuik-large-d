#!/usr/bin/env python3
"""nk_box_low_check.py: an independent check of nk_box_second.py on e in [1/2000, 9/2500] (review of #361).

It shares no code with that program.  It reads the centre files (data) and, to compare, the interval records, and
rebuilds from the equations of section 1 of proof/A_all_box_second.md:
  * the slaved fields c, E, Z, P and Phi in fixed point (python-flint fmpz_poly, 192 bits), at the exact rational e;
  * the derivative of Phi on the block and on any column, as a linear recursion in float64;
  * the approximate inverse, as the polynomial in t through the exact inverses of the block at four Chebyshev nodes;
  * the cover: exact end points, the radius test in arb, and the join of neighbours.

    nk_box_low_check.py sample --centre=FILE --cut=N --k=K --e=P/Q --record=FILE [--J=60 --M=51 --out=FILE]
        at the exact e: the residual F of the centre (cut at degree 7 in t, as the program does, and uncut), the step
        ||A F|| against Y0 of the record, and 20 columns of 1 - A DF against the record's bounds
    nk_box_low_check.py cover --parts=CENTRE:DIR:CUT,... [--mutate=gap|join|endpoint|radius|first|last|kdeg]
        the cover, written here; exits 0 only when every interval closes, the ends touch and neighbours join
    nk_box_low_check.py delta --parts=... --D=300,2828.4271247461903 [--mutate=shift]
        rows of hp/data/delta_all.csv read as AGENTS.md says, against the centre's omega at e = 1/(D - 2)
    nk_box_low_check.py table --csv=data/nk_box_second.csv --note=../../proof/A_all_box_second.md
        the two tables of section 14 against the CSV
    nk_box_low_check.py perturb --centre=IN --out=OUT --dw=X --dy=Y --records=DIR --records_out=DIR2 -n=N
        a copy of a centre moved in omega / Y(0, 1), and its records re-tagged: made-up input for cover, not a certificate
    nk_box_low_check.py compare --record=A.json --record2=B.json [--tol=1e-9]
        two interval records, key by key (the times and the probe's fields left out)
    nk_box_low_check.py selftest      the pieces that need no centre file, each with a mutation that must fail
[--mutate=drope|noinv|stale|shiftw] for sample.  Every command exits 0 only when its check holds.
Needs python-flint; no 80-bit longdouble."""
import argparse
import gzip
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, ctx, fmpz_poly

RHO = Fraction(5, 128)
B = 192                                     # bits of the fixed point
KDEG = 7                                    # degree in t at which the program cuts the centre
RSTAR = 1e-6


def say(*a): print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)


# ------------------------------------------------------------------ the centre file

def load_centre(path):
    raw = gzip.open(path, "rt").read(); d = json.loads(raw)
    arr = lambda v: np.array([[[int(x) for x in row] for row in deg] for deg in v], dtype=object)
    c = {k: (arr(d[k][0]), arr(d[k][1])) for k in ("Y", "c", "E", "Z")}
    c["w"] = [int(x) for x in d["w"]]
    c.update(S=d["S"], rho=Fraction(*d["rho"]), amin=Fraction(d.get("amin", "0")), bmax=Fraction(d["bmax"]),
             sha=hashlib.sha256(raw.encode()).hexdigest(), JC=d["JC"], MC=d["MC"])
    assert c["rho"] == RHO
    return c


def weights(cen, a, b, cut_deg, t):
    """exact weights W_k with  x(t) = sum_k coef_k W_k, for the centre polynomial in s = 2 (e - amin)/(bmax - amin) - 1
    on the interval [a, b] with e = (a + b)/2 + (b - a)/2 t.  cut_deg None: the polynomial itself at e.  Otherwise
    the Taylor expansion in t, cut at that degree, at t."""
    wide = cen["bmax"] - cen["amin"]
    n = len(cen["w"])
    s0 = (a + b - 2 * cen["amin"]) / wide - 1; sig = (b - a) / wide
    t = Fraction(t)
    if cut_deg is None:
        s = s0 + sig * t
        return [s ** k for k in range(n)]
    return [sum(math.comb(k, j) * s0 ** (k - j) * sig ** j * t ** j for j in range(min(k, cut_deg) + 1)) for k in range(n)]


def centre_at(cen, W):
    """Y rows as fixed-point integer arrays (2^-B) with odd harmonics -MC..MC, and omega as an integer on 2^-B"""
    den = 1
    for w in W: den = den * w.denominator // math.gcd(den, w.denominator)
    Wi = [int(w * den) for w in W]
    sc = den << cen["S"]

    def ev(part):
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k, wk in enumerate(Wi): acc += part[k] * wk
        return np.frompyfunc(lambda x: (x << B) // sc if x >= 0 else -((-x << B) // sc), 1, 1)(acc)

    out = {k: (ev(cen[k][0]), ev(cen[k][1])) for k in ("Y", "c", "E", "Z")}
    wv = sum(cen["w"][k] * Wi[k] for k in range(len(Wi)))
    out["w"] = (wv << B) // sc if wv >= 0 else -((-wv << B) // sc)
    return out


# ------------------------------------------------------------------ the fields in fixed point

class Win:
    """harmonic windows: odd -K..K and even -(K+1)..K+1, both in steps of 2"""

    def __init__(s, K):
        assert K % 2 == 1
        s.K = K; s.Ko = K; s.Ke = K + 1
        s.no = s.Ko + 1; s.ne = s.Ke + 1
        s.mo = np.arange(-s.Ko, s.Ko + 1, 2); s.me = np.arange(-s.Ke, s.Ke + 1, 2)


def zero_pair(): return fmpz_poly(0), fmpz_poly(0)


def cm(a, b):
    """complex product of fmpz_poly pairs, unshifted (Karatsuba)"""
    ar, ai = a; br, bi = b
    k1 = br * (ar + ai); k2 = ar * (bi - br); k3 = ai * (br + bi)
    return k1 - k3, k1 + k2


def shr(x, b=B): return x >> b if x >= 0 else -((-x) >> b)


def fields(Yrows, w, e, P, win, mutate=None):
    """c, E, Z, Pf (rows 0..P), Phi (rows 0..P-1) in fixed point 2^-B on the windows, for Y rows (odd window, ints), omega
    w (int on 2^-B) and e a Fraction.  Rows: lists of (re list, im list)."""
    en, ed = e.numerator, e.denominator
    rn, rd = RHO.numerator, RHO.denominator
    one = 1 << B
    mo, me = win.mo, win.me
    Ke, Ko = win.Ke, win.Ko
    Yp = [(fmpz_poly(Yrows[p][0]), fmpz_poly(Yrows[p][1])) if p < len(Yrows) else zero_pair() for p in range(P + 2)]
    c, E, Z, Pf, Cp, Ep, Zp, PmE = [], [], [], [], [], [], [], []

    def acc_sum(pairs):
        re = fmpz_poly(0); im = fmpz_poly(0)
        for a, b in pairs:
            x, y = cm(a, b); re += x; im += y
        return re, im

    def take(pair, lo, olo, n):
        """coefficients of a product with lowest harmonic lo, on the window starting at harmonic olo (n entries), shifted"""
        i0 = (olo - lo) // 2
        out = []
        for part in pair:
            cf = part.coeffs()
            out.append([shr(int(cf[i])) if 0 <= i < len(cf) else 0 for i in range(i0, i0 + n)])
        return out

    def mk(pair): return fmpz_poly(pair[0]), fmpz_poly(pair[1])

    for p in range(P + 1):
        if p == 0:
            re = [0] * win.ne; re[Ke // 2] = one; cr = [re, [0] * win.ne]
        else:
            t = take(acc_sum((Ep[m], Cp[p - 1 - m]) for m in range(p)), -2 * Ke, -Ke, win.ne)
            cr = [[x * rn // (rd * 2 * p) if x >= 0 else -((-x) * rn // (rd * 2 * p)) for x in part] for part in t]
        c.append(cr); Cp.append(mk(cr))
        if p >= 1:
            t = take(acc_sum((Cp[m], Yp[p - m]) for m in range(p + 1)), -Ke - Ko, -Ko, win.no)
            a = (2 * p) << B
            zr = [[0] * win.no, [0] * win.no]
            for i, mu in enumerate(mo):
                b = int(mu) * w; den = (a * a + b * b) * rn
                x, y = t[0][i], t[1][i]; f = (2 * p * rd) << B
                zr[0][i] = (x * a + y * b) * f // den
                zr[1][i] = (y * a - x * b) * f // den
            Z.append(zr); Zp.append(mk(zr))
        if p > P: break
        yy = take(acc_sum((Yp[m], Yp[p - m]) for m in range(p + 1)), -2 * Ko, -Ke, win.ne)
        Pr = [[x // 2 for x in part] for part in yy]
        if p >= 1:
            zz = take(acc_sum((Zp[m], Zp[p - 1 - m]) for m in range(p)), -2 * Ko, -Ke, win.ne)
            Pr = [[x + y * en * rn // (2 * ed * rd) for x, y in zip(u, v)] for u, v in zip(Pr, zz)]
            ee = take(acc_sum((Ep[m], PmE[p - 1 - m]) for m in range(p)), -2 * Ke, -Ke, win.ne)
            e1n, e1d = en, ed - en
            P2 = [[x + y * e1n * rn // (e1d * rd) for x, y in zip(u, v)] for u, v in zip(Pr, ee)]
        else:
            P2 = Pr
        Pf.append(Pr)
        Er = [[x * (ed - en) // (ed - en + en * (2 * p + 2)) for x in part] for part in P2]
        E.append(Er); Ep.append(mk(Er))
        PmE.append(mk([[x - y for x, y in zip(u, v)] for u, v in zip(Pr, Er)]))
    Phi = []
    ee_ = 0 if mutate == "drope" else 1
    for p in range(P):
        t = take(acc_sum((Cp[m], Zp[p - m]) for m in range(p + 1)), -Ke - Ko, -Ko, win.no)
        a = (2 * p + 1) << B
        f = (ed + ee_ * en * (2 * p + 1)) << B
        fr = [[0] * win.no, [0] * win.no]
        for i, mu in enumerate(mo):
            b = int(mu) * w; den = (a * a + b * b) * ed
            x, y = t[0][i], t[1][i]
            fr[0][i] = (x * a + y * b) * f // den
            fr[1][i] = (y * a - x * b) * f // den
        Phi.append(fr)
    return dict(c=c, E=E, Z=Z, P=Pf, Phi=Phi)


def to_float(rows):
    arr = np.array([[[x for x in part] for part in r] for r in rows], dtype=object)       # rows x 2 x n
    s = 2.0 ** -B
    f = np.frompyfunc(lambda x: float(Fraction(x, 1 << B)), 1, 1)
    return f(arr[:, 0]).astype(float) + 1j * f(arr[:, 1]).astype(float)


def centre_rows(cen_at, win, P):
    """the centre's Y rows on the odd window (ints), rows 0..JC"""
    re, im = cen_at["Y"]
    MC = re.shape[1] - 1
    d = (win.no - (MC + 1)) // 2
    assert d >= 0 and (win.no - (MC + 1)) % 2 == 0, "the window must hold the centre's harmonics"
    rows = []
    for p in range(min(re.shape[0], P + 2)):
        r = [0] * win.no; i = [0] * win.no
        r[d:d + MC + 1] = [int(x) for x in re[p]]; i[d:d + MC + 1] = [int(x) for x in im[p]]
        rows.append((r, i))
    return rows


# ------------------------------------------------------------------ the derivative, float64

class Fl:
    """fields as float arrays rows x window, on the windows of Win"""

    def __init__(s, fx, Yrows, win, P):
        s.win = win
        s.c = to_float(fx["c"]); s.E = to_float(fx["E"]); s.Z = to_float(fx["Z"]); s.P = to_float(fx["P"])
        s.Phi = to_float(fx["Phi"])
        Y = np.zeros((P + 2, win.no), complex)
        for p, (r, i) in enumerate(Yrows):
            if p < P + 2: Y[p] = np.array([float(Fraction(x, 1 << B)) for x in r]) + 1j * np.array([float(Fraction(x, 1 << B)) for x in i])
        s.Y = Y
        s.cache = {}


def toep(s, name, par_in, par_out):
    """T[row][i_in, i_out] = f[row, mu_out - mu_in] with the windows of the parities"""
    key = (name, par_in, par_out)
    if key in s.cache: return s.cache[key]
    win = s.win
    arr = getattr(s, name)
    fpar = "o" if name in ("Y", "Z") else "e"
    mi = win.mo if par_in == "o" else win.me
    mo_ = win.mo if par_out == "o" else win.me
    fm = win.mo if fpar == "o" else win.me
    d = mo_[None, :] - mi[:, None]
    idx = (d - fm[0]) // 2
    ok = (idx >= 0) & (idx < len(fm)) & ((d - fm[0]) % 2 == 0)
    idx = np.clip(idx, 0, len(fm) - 1)
    rows = [np.where(ok, arr[r][idx], 0) if np.any(arr[r]) else None for r in range(arr.shape[0])]
    s.cache[key] = rows
    return rows


def dPhi(Fs, e, w, cols, pmax, win, with_omega, keep):
    """d Phi_p h for the columns, rows p = 0..pmax, by the linear recursion.  cols: list of (q, nu), sorted by q; nu odd,
    any sign.  with_omega: the first column is the direction omega.  keep(p, rows): called with Phi row p for all
    columns present at p (rows are the first n(p) columns)."""
    rho = float(RHO)
    ef = float(e); e1 = ef / (1 - ef)
    off = 1 if with_omega else 0
    qs = np.array([q for q, _ in cols]); nus = np.array([n for _, n in cols])
    assert (np.diff(qs) >= 0).all()
    ncol = lambda p: off + int(np.searchsorted(qs, p, side="right"))
    mo, me = win.mo, win.me
    pw = np.arange(pmax + 3)[:, None]
    mu = mo[None, :].astype(float)
    bz = 2 * (pw + 1) / (2 * pw + 2 + 1j * mu * w) / rho
    al = (1 + ef * (2 * pw + 1)) / (2 * pw + 1 + 1j * mu * w)
    dbz = -1j * mu / (2 * pw + 2 + 1j * mu * w); dal = -1j * mu / (2 * pw + 1 + 1j * mu * w)
    Dp = 1 / (1 + e1 * (2 * np.arange(pmax + 3) + 2))
    Pm = Fs.P - 2 * Fs.E
    Fs.Pm = Pm
    Tc_ee = toep(Fs, "c", "e", "e"); TE_ee = toep(Fs, "E", "e", "e"); TPm = toep(Fs, "Pm", "e", "e")
    TY_eo = toep(Fs, "Y", "e", "o"); TZ_oe = toep(Fs, "Z", "o", "e"); TZ_eo = toep(Fs, "Z", "e", "o")
    Tc_oo = toep(Fs, "c", "o", "o")
    # index maps for the direction terms: Y_{p-q}(mu - nu) on the even window, c_{p-q}(mu - nu) on the odd one
    atY = (me[None, :] - nus[:, None] - mo[0]) // 2; okY = (atY >= 0) & (atY < len(mo)); atY = np.clip(atY, 0, len(mo) - 1)
    atc = (mo[None, :] - nus[:, None] - me[0]) // 2; okc = (atc >= 0) & (atc < len(me)); atc = np.clip(atc, 0, len(me) - 1)
    dE, dc, dZ, dP = [], [], [], []

    def conv(n, width, terms):
        acc = np.zeros((n, width), complex)
        for X, T, pairs in terms:
            for m, r in pairs:
                if r >= len(T) or T[r] is None: continue
                k = min(n, X[m].shape[0])
                acc[:k] += X[m][:k] @ T[r]
        return acc

    for p in range(pmax + 2):
        n = ncol(p)
        if p >= 1:
            a = conv(n, win.ne, [(dE, Tc_ee, [(m, p - 1 - m) for m in range(p)]), (dc, TE_ee, [(m, p - 1 - m) for m in range(p)])])
            a *= rho / (2 * p)
        else:
            a = np.zeros((n, win.ne), complex)
        dc.append(a)
        if p >= 1:
            z = conv(n, win.no, [(dc, TY_eo, [(m, p - m) for m in range(p + 1)])])
            for i in range(off, n):                                   # the direction at power q <= p
                q = qs[i - off]
                if p - q < Fs.c.shape[0]:
                    z[i] += np.where(okc[i - off], Fs.c[p - q][atc[i - off]], 0)
            z *= bz[p - 1][None, :]
            if with_omega: z[0] += dbz[p - 1] * Fs.Z[p - 1]
            dZ.append(z)
            o = conv(n, win.no, [(dc, TZ_eo, [(m, p - 1 - m) for m in range(p)]), (dZ, Tc_oo, [(m, p - 1 - m) for m in range(p)])])
            o *= al[p - 1][None, :]
            if with_omega: o[0] += dal[p - 1] * Fs.Phi[p - 1]
            keep(p - 1, o)
        if p > pmax: break
        Pn = conv(n, win.ne, [(dZ, TZ_oe, [(m, p - 1 - m) for m in range(p)])])
        Pn *= ef * rho
        for i in range(off, n):
            q = qs[i - off]
            if p - q < Fs.Y.shape[0]:
                Pn[i] += np.where(okY[i - off], Fs.Y[p - q][atY[i - off]], 0)
        dP.append(Pn)
        g = conv(n, win.ne, [(dE, TPm, [(m, p - 1 - m) for m in range(p)]), (dP, TE_ee, [(m, p - 1 - m) for m in range(p)])])
        g *= e1 * rho
        g[:Pn.shape[0]] += Pn
        g *= Dp[p]
        dE.append(g)


# ------------------------------------------------------------------ the block

class Block:
    def __init__(s, J, M):
        s.J, s.M = J, M; s.nm = (M + 1)               # odd harmonics -M..M: M + 1 of them
        s.mu = np.arange(-M, M + 1, 2)
        s.ny = (J + 1) * s.nm; s.n = s.ny + 1
        s.nus = np.arange(1, M + 1, 2)                 # positive harmonics
        s.cols = [(q, int(v)) for q in range(J + 1) for v in s.nus]

    def idx(s, p, mu): return p * s.nm + (mu + s.M) // 2

    def matrix(s, Fs, e, w, win):
        """DF on the block: unknowns (Y rows p <= J, odd |mu| <= M), omega; equations Y - Phi, then Y(0,1) + Y(0,-1)"""
        J, M, nm = s.J, s.M, s.nm
        D = np.zeros((s.n, s.n), complex)
        sel = np.searchsorted(win.mo, s.mu)
        nc = len(s.cols)
        holder = {}

        def keep(p, o):
            if p <= J: holder[p] = o[:, sel].copy()                # rows: columns present at p+1, harmonics -M..M

        dPhi(Fs, e, w, s.cols, J, win, True, keep)
        for p in range(J + 1):
            o = holder[p]                                          # (1 + number of columns with q <= p + 1, nm)
            D[p * nm:(p + 1) * nm, s.ny] = -o[0]
            for ci, (q, nu) in enumerate(s.cols):
                if ci + 1 >= o.shape[0]: break
                D[p * nm:(p + 1) * nm, s.idx(q, nu)] = -o[ci + 1]
        # the columns of negative nu from the symmetry S:  D[(p, mu), (q, -nu)] = conj D[(p, -mu), (q, nu)]
        for q in range(J + 1):
            for nu in s.nus:
                cpos, cneg = s.idx(q, int(nu)), s.idx(q, -int(nu))
                for p in range(J + 1):
                    D[p * nm:(p + 1) * nm, cneg] = np.conj(D[p * nm:(p + 1) * nm, cpos][::-1])
        D[np.arange(s.ny), np.arange(s.ny)] += 1
        # the omega column must be symmetric the same way
        s.omega_asym = max(float(np.abs(D[p * nm:(p + 1) * nm, s.ny] - np.conj(D[p * nm:(p + 1) * nm, s.ny][::-1])).max()) for p in range(J + 1))
        D[s.ny, s.idx(0, 1)] = 1; D[s.ny, s.idx(0, -1)] = 1
        return D


def lagrange(nodes, t):
    out = []
    for i, ti in enumerate(nodes):
        v = 1.0
        for j, tj in enumerate(nodes):
            if j != i: v *= (t - tj) / (ti - tj)
        out.append(v)
    return out


def cheb_nodes(n): return [math.cos((2 * i + 1) * math.pi / (2 * n)) for i in range(n)]


# ------------------------------------------------------------------ the sample

def one_point(cen, a, b, t, cut, J, M, K, P, mutate):
    """fixed-point fields at t of the interval [a, b] and their float arrays"""
    win = Win(K)
    W = weights(cen, a, b, cut, t)
    at = centre_at(cen, W)
    e = (a + b) / 2 + (b - a) / 2 * Fraction(t)
    Yrows = centre_rows(at, win, P)
    w = at["w"]
    if mutate == "shiftw": w += int(2e-9 * (1 << B))
    fx = fields(Yrows, w, e, P, win, mutate)
    return e, win, Yrows, w, fx


def residual(fx, Yrows, win, J, M, A=None):
    """F = Y - Phi on rows 0..P-1: the sum of absolute values (total), the block part and the rest"""
    P = len(fx["Phi"])
    tot = 0.0; blk = np.zeros(((J + 1) * (M + 1) + 1), complex); rest = 0.0
    sel = np.searchsorted(win.mo, np.arange(-M, M + 1, 2))
    Fr = np.zeros((P, win.no), complex)
    Phi = to_float(fx["Phi"])
    for p in range(P):
        y = np.zeros(win.no, complex)
        if p < len(Yrows):
            y = np.array([float(Fraction(x, 1 << B)) for x in Yrows[p][0]]) + 1j * np.array([float(Fraction(x, 1 << B)) for x in Yrows[p][1]])
        Fr[p] = y - Phi[p]
    mask = np.zeros(Fr.shape, bool); mask[:J + 1][:, sel] = True
    return Fr, mask, sel


def check_sample(args):
    cen = load_centre(args.centre)
    rec = json.load(open(args.record))
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    J, M, K = rec["J"], rec["M"], args.K
    e = Fraction(args.e); t = (e - m) / h
    assert -1 <= t <= 1, "e is not in the record's interval"
    mut = args.mutate
    say(f"e = {e} = {float(e):.8e} in [{a}, {b}], t = {float(t):+.6f}, J = {J} M = {M}, window K = {K}")
    nodes_a = cheb_nodes(4)
    nodes_d = cheb_nodes(rec["PD"] + 1)
    assert all(abs(float(t) - x) > 1e-3 for x in nodes_a + nodes_d), "t is too close to a node"
    if mut == "stale": nodes_t = [x + 2 for x in nodes_a]
    else: nodes_t = nodes_a
    block = Block(J, M)
    invs = []
    t0 = time.time()
    for j, tj in enumerate(nodes_a):
        cache = None
        if args.cache and mut in (None, "noinv", "stale"):
            os.makedirs(args.cache, exist_ok=True)
            cache = os.path.join(args.cache, f"inv_{str(a).replace('/', '_')}_{str(b).replace('/', '_')}_{J}_{M}_{K}_{j}.npy")
        if cache and os.path.exists(cache):
            invs.append(np.load(cache)); block.omega_asym = float("nan"); ej = a
            say(f"A node {j + 1}/4 t = {tj:+.5f} from {cache}")
            continue
        tf = Fraction(tj).limit_denominator(10 ** 12)
        ej, win, Yr, w, fx = one_point(cen, a, b, tf, KDEG, J, M, K, J + 2, mut)
        Fs = Fl(fx, Yr, win, J + 2)
        D = block.matrix(Fs, ej, float(Fraction(w, 1 << B)), win)
        invs.append(np.linalg.inv(D))
        if cache: np.save(cache, invs[-1])
        say(f"A node {j + 1}/4 t = {tj:+.5f} e = {float(ej):.6e}; omega column asymmetry {block.omega_asym:.1e}; {time.time() - t0:.0f} s")
    L = lagrange(nodes_t, float(t))
    Ainv = sum(l * v for l, v in zip(L, invs))
    if mut == "noinv": Ainv = np.eye(block.n, dtype=complex)
    del invs
    # the point itself
    Pmax = args.pmax
    tf = t
    e_, win, Yr, w, fx = one_point(cen, a, b, tf, KDEG, J, M, K, Pmax, mut)
    wf = float(Fraction(w, 1 << B))
    say(f"fields at the point, rows 0..{Pmax}: {time.time() - t0:.0f} s")
    Fr, mask, sel = residual(fx, Yr, win, J, M)
    Fnorm = float(np.abs(Fr).sum())
    # A F : block part through A, the rest as it is
    Fblk = np.zeros(block.n, complex)
    for p in range(J + 1): Fblk[p * block.nm:(p + 1) * block.nm] = Fr[p][sel]
    AF = Ainv @ Fblk
    step = float(np.abs(AF).sum()) + float(np.abs(Fr[~mask]).sum())
    # the same with the centre uncut
    e_u, win_u, Yr_u, w_u, fx_u = one_point(cen, a, b, t, None, J, M, K, Pmax, mut)
    Fr_u, mask_u, _ = residual(fx_u, Yr_u, win_u, J, M)
    Fblk_u = np.zeros(block.n, complex)
    for p in range(J + 1): Fblk_u[p * block.nm:(p + 1) * block.nm] = Fr_u[p][sel]
    step_u = float(np.abs(Ainv @ Fblk_u).sum()) + float(np.abs(Fr_u[~mask_u]).sum())
    Fnorm_u = float(np.abs(Fr_u).sum())
    say(f"residual ||F|| cut {Fnorm:.3e} uncut {Fnorm_u:.3e};  ||A F|| cut {step:.3e} uncut {step_u:.3e};  record Y0 {rec['Y0']:.3e}")
    ok = True
    ok &= step <= rec["Y0"]
    # the columns
    Fs = Fl(fx, Yr, win, Pmax)
    specs = [("omega", None), ("block", (0, 1)), ("block", (0, 3)), ("block", (1, 1)), ("block", (10, 7)), ("block", (30, 25)),
             ("block", (J - 1, 51)), ("block", (J, 1)), ("block", (J, 51)),
             ("beside_mu", (5, 53)), ("beside_mu", (40, 91)),
             ("beside_j", (J + 1, 1)), ("beside_j", (J + 1, 3)), ("beside_j", (J + 1, 11)), ("beside_j", (J + 1, 91)),
             ("far_j", (J + 2, 1)), ("far_j", (J + 6, 1)), ("far_j", (J + 20, 5)),
             ("far_mu", (7, 103)), ("far_mu", (20, 121))]
    ordered = sorted(range(len(specs)), key=lambda i: (-1 if specs[i][1] is None else specs[i][1][0]))
    cols = [specs[i][1] for i in ordered if specs[i][1] is not None]
    store = {}

    def keep(p, o): store[p] = o.copy()

    dPhi(Fs, e_, wf, cols, Pmax - 1, win, True, keep)
    say(f"columns computed: {time.time() - t0:.0f} s")
    results = []
    for i in range(len(specs)):
        kind, sp = specs[i]
        ci = 0 if sp is None else 1 + cols.index(sp)
        rows = np.zeros((Pmax, win.no), complex)
        for p in range(Pmax):
            if p in store and store[p].shape[0] > ci: rows[p] = store[p][ci]
        u = np.zeros(block.n, complex)
        for p in range(J + 1): u[p * block.nm:(p + 1) * block.nm] = rows[p][sel]
        # P DF h: for h in the block  h - DPhi h, with the time-shift row;  outside: - DPhi h
        if sp is None:
            pdf = -u; pdf[block.ny] = 0.0
            hvec = np.zeros(block.n, complex); hvec[block.ny] = 1.0
            inblk = True
        else:
            q, nu = sp
            inblk = q <= J and nu <= M
            pdf = -u
            if inblk:
                hvec = np.zeros(block.n, complex); hvec[block.idx(q, nu)] = 1.0
                pdf += hvec
                if q == 0 and nu == 1: pdf[block.ny] += 1.0
                if q == 0 and nu == -1: pdf[block.ny] += 1.0
            else:
                hvec = np.zeros(block.n, complex)
        v = hvec - Ainv @ pdf
        offrows = rows.copy(); offrows[:J + 1][:, sel] = 0
        blk_part, tail_part = float(np.abs(v).sum()), float(np.abs(offrows).sum())
        norm = blk_part + tail_part
        results.append((kind, sp, norm, blk_part, tail_part))
    # comparison with the record's bounds
    bound = {"block": rec["Z_near"], "beside_mu": rec["Z_near"], "beside_j": rec["Z_near"], "omega": rec["Z_near"],
             "far_j": rec["Z_far_j"], "far_mu": rec["Z_far_mu"]}
    top = {tuple(x["at"]) if isinstance(x["at"], list) else x["at"]: x["Z"] for x in rec.get("near_top", [])}
    out = []
    parts = {tuple(x["at"]): x for x in rec.get("near_top", [])}
    for kind, sp, norm, blk_part, tail_part in results:
        bd = bound[kind] if kind != "block" or sp is not None else rec["Z_near"]
        if sp is not None and tuple(sp) in top: bd = top[tuple(sp)]
        ratio = norm / bd
        out.append(dict(kind=kind, col=sp, norm=norm, bound=bd, ratio=ratio, block_part=blk_part, tail_part=tail_part))
        extra = ""
        if sp is not None and tuple(sp) in parts:
            x = parts[tuple(sp)]
            extra = f"   block {blk_part:.4f} of {x['block']:.4f}, tail {tail_part:.4f} of {x['tail']:.4f}"
            ok &= blk_part <= x["block"] and tail_part <= x["tail"]
        say(f"  column {kind:9s} {str(sp):10s} ||(1 - A DF) h|| = {norm:.5f}   bound {bd:.5f}   ratio {ratio:.3f}{extra}")
        ok &= ratio <= 1
    zmax = max(r["ratio"] for r in out)
    say(f"largest ratio {zmax:.3f}; column of the record's worst: {rec['Z_near_at']}")
    res = dict(e=str(e), t=float(t), interval=[str(a), str(b)], Fnorm=Fnorm, Fnorm_uncut=Fnorm_u, step=step, step_uncut=step_u,
               Y0=rec["Y0"], columns=out, ok=bool(ok), mutate=mut, seconds=time.time() - t0, K=K, pmax=Pmax)
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        json.dump(res, open(args.out, "w"), indent=1)
    say("OK: every value is below the record's bound" if ok else "FAILS: a value is above the record's bound")
    return 0 if ok else 1


# ------------------------------------------------------------------ the cover

def check_cover(args):
    parts = [p.split(":") for p in args.parts.split(",")]
    recs = []
    ok = True
    for centre, folder, cut in parts:
        cen = load_centre(centre)
        for k in range(int(cut)):
            p = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(p):
                say(f"missing {p}"); ok = False; continue
            r = json.load(open(p))
            if args.mutate == "kdeg" and k == 1: r["KDEG"] = KDEG + 1          # a record cut at another degree must be refused
            if r["centre_sha256"] != cen["sha"]: say(f"{p}: another centre"); ok = False
            a, b = Fraction(r["a"]), Fraction(r["b"])
            wide = (cen["bmax"] - cen["amin"]) / int(cut)
            if (a, b) != (cen["amin"] + k * wide, cen["amin"] + (k + 1) * wide): say(f"{p}: its a, b are not the {k}-th of {cut}"); ok = False
            if r.get("KDEG") != KDEG: say(f"{p}: cut at degree {r.get('KDEG')}, not {KDEG}"); ok = False
            if r.get("mutate") is not None: say(f"{p}: a record of a mutated run"); ok = False
            recs.append((a, b, r, cen))
    recs.sort(key=lambda x: x[0])
    mut = args.mutate
    if mut == "gap": del recs[len(recs) // 2]
    if mut == "first": del recs[0]
    if mut == "last": del recs[-1]
    if mut == "endpoint": recs[len(recs) // 2] = (recs[len(recs) // 2][0] + Fraction(1, 10 ** 12),) + recs[len(recs) // 2][1:]
    if mut == "radius": recs[len(recs) // 2][2]["Z2"] *= 1e3
    pos = Fraction(0)
    ctx.prec = 200
    for a, b, r, cen in recs:
        if a != pos: say(f"gap or overlap at {pos} / {a}"); ok = False
        pos = b
        Z, Y0, Z2, r0, r1 = (arb(r[k]) for k in ("Z", "Y0", "Z2", "rmin", "rmax"))
        pr = lambda x: Y0 + (Z - 1) * x + Z2 * x * x / 2
        good = all(bool(pr(x) < 0) and bool(Z + Z2 * x < 1) for x in (r0, r1)) and r["rmin"] <= r["rmax"] <= RSTAR
        if not good: say(f"[{a}, {b}]: the radius test fails"); ok = False
        if not r["closes"]: say(f"[{a}, {b}]: does not close"); ok = False
    top = max(c["bmax"] for _, _, _, c in recs)
    if pos != top: say(f"nothing covers [{pos}, {top}]"); ok = False
    for (a0, b0, r0, c0), (a1, b1, r1, c1) in zip(recs, recs[1:]):
        if b0 != a1: continue
        d = join_distance(c0, a0, b0, 1, c1, a1, b1, -1)
        if mut == "join" and (a0, b0) == recs[len(recs) // 2 - 1][:2]: d += 2 * r1["rmax"]
        good = bool(arb(d) + arb(r0["rmin"]) <= arb(r1["rmax"]))
        say(f"join at {b0}: centres {d:.2e} apart, rmin(left) {r0['rmin']:.2e}, rmax(right) {r1['rmax']:.2e}: {'same' if good else 'NOT SHOWN'}")
        ok &= good
    say(f"[0, {pos}] by {len(recs)} intervals: " + ("covered, each closes, neighbours join" if ok else "the cover FAILS"))
    return 0 if ok else 1


def join_distance(c0, a0, b0, t0, c1, a1, b1, t1):
    """||Y_left - Y_right||_rho + |omega_left - omega_right| of the two centres at the shared end, exactly rounded up"""
    x0 = centre_at(c0, weights(c0, a0, b0, KDEG, t0)); x1 = centre_at(c1, weights(c1, a1, b1, KDEG, t1))
    (r0, i0), (r1, i1) = x0["Y"], x1["Y"]
    rows = max(r0.shape[0], r1.shape[0]); wide = max(r0.shape[1], r1.shape[1])
    tot = arb(0)

    def pad(a, rowsn, widen):
        out = np.zeros((rowsn, widen), dtype=object); out[:] = 0
        out[:a.shape[0], (widen - a.shape[1]) // 2:(widen - a.shape[1]) // 2 + a.shape[1]] = a
        return out

    # the arrays hold scaled coefficients (the factor rho^p is in them), so the norm is the sum of moduli
    re = pad(r0, rows, wide) - pad(r1, rows, wide); im = pad(i0, rows, wide) - pad(i1, rows, wide)
    s = arb(0)
    for x, y in zip(re.ravel(), im.ravel()):
        if x or y: s += (arb(int(x)) ** 2 + arb(int(y)) ** 2).sqrt()
    s = s / arb(2) ** B + abs(arb(x0["w"] - x1["w"])) / arb(2) ** B
    return float(s.upper())



# ------------------------------------------------------------------ stored Delta, two rows by hand

def check_delta(args):
    """rows of hp/data/delta_all.csv by their D text, read as AGENTS.md says: D from its decimal, the Delta parts as the
    doubles they name; against 2 pi / (omega +- rmin) from the centre at e = 1/(D - 2), omega evaluated exactly"""
    import csv
    from decimal import Decimal
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp", "data", "delta_all.csv")
    rows = {r["D"]: r for r in csv.DictReader(open(root))}
    parts = [p.split(":") for p in args.parts.split(",")]
    ctx.prec = 200
    ok = True
    for text in args.D.split(","):
        r = rows[text]
        assert r["kind"] in ("direct", "ladder_fit"), "this check reads only rows solved at the decimal of D"
        Dx = Fraction(Decimal(text)); e = 1 / (Dx - 2)
        stored = sum((Fraction(float(r[q])) for q in ("Delta_q0", "Delta_q1", "Delta_q2", "Delta_q3") if r[q]), Fraction(0))
        if args.mutate == "shift": stored *= 1 + Fraction(1, 10 ** 8)
        hit = None
        for centre, folder, cut in parts:
            cen = load_centre(centre)
            for k in range(int(cut)):
                rec = json.load(open(os.path.join(folder, f"interval_{k}_of_{cut}.json")))
                a, b = Fraction(rec["a"]), Fraction(rec["b"])
                if a <= e <= b and hit is None: hit = (cen, a, b, rec)
        assert hit, f"no interval holds e = {e}"
        cen, a, b, rec = hit
        t = (2 * e - a - b) / (b - a)
        w = centre_at(cen, weights(cen, a, b, KDEG, t))["w"]
        om = arb(w) / arb(2) ** B
        ball = 2 * arb.pi() / (om + arb(0, rec["rmin"]))
        err = arb(r["err"] or "0")
        gap = abs(arb(stored.numerator) / arb(stored.denominator) - ball.mid())
        good = bool(gap <= ball.rad() + err)
        # the same row read as float(D): how far Delta moves
        e_f = 1 / (Fraction(float(text)) - 2)
        w_f = centre_at(cen, weights(cen, a, b, KDEG, (2 * e_f - a - b) / (b - a)))["w"]
        dmove = abs(2 * arb.pi() / (arb(w_f) / arb(2) ** B) - 2 * arb.pi() / om)
        say(f"D = {text:>20s} ({r['kind']}) e = {float(e):.9e} in [{a}, {b}]: stored {float(stored):.16f}, centre "
            f"{float(ball.mid()):.16f}, |gap| {float(gap.mid()):.2e}, radius {float(ball.rad()):.2e}, row err {r['err']}; "
            f"reading D as float moves Delta by {float(dmove.mid()):.1e}: {'inside' if good else 'OUTSIDE'}")
        ok &= good
    return 0 if ok else 1



# ------------------------------------------------------------------ the numbers of section 14

SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


def num(text):
    """'8.09×10⁻¹³' or '0.7501' -> float"""
    text = text.strip().replace("$", "")
    if "×10" in text:
        m, x = text.split("×10"); return float(m) * 10.0 ** int(x.translate(SUP))
    return float(text)


def check_table(args):
    """the tables of section 14 of the note against the rows of the CSV: the largest Z, Y0, Z2, r_min and the smallest r_max
    of each range must be covered by the printed value (rounded to the safe side) and within 1 percent of it; the
    interval counts and the sizes"""
    import csv
    rows = list(csv.DictReader(open(args.csv)))
    text = open(args.note).read().split("## 14.")[1]
    lines = [l for l in text.split("\n") if l.startswith("| [")]
    res = [l for l in lines if "×10" in l and l.count("|") >= 9 and "intervals" not in l and len(l.split("|")) > 9]
    sizes = [l for l in lines if len(l.split("|")) == 12 and "×10" not in l]
    ranges = [(Fraction(0), Fraction(1, 2000)), (Fraction(1, 2000), Fraction(13, 10000)), (Fraction(13, 10000), Fraction(21, 6250)),
              (Fraction(21, 6250), Fraction(9, 2500))]
    ok = True
    assert len(res) == 4 and len(sizes) == 4, (len(res), len(sizes))
    cutoff = 0
    for (lo, hi), rl, sl in zip(ranges, res, sizes):
        sel = [r for r in rows if lo <= Fraction(r["e_lo"]) and Fraction(r["e_hi"]) <= hi]
        cells = [c.strip() for c in rl.split("|")[1:-1]]
        n_note = int(cells[2])
        got = dict(Z=max(float(r["Z"]) for r in sel), Y0=max(float(r["Y0"]) for r in sel), Z2=max(float(r["Z2"]) for r in sel),
                   r_min=max(float(r["r_min"]) for r in sel), r_max=min(float(r["r_max"]) for r in sel))
        note = dict(Z=num(cells[3]), Y0=num(cells[4]), Z2=num(cells[5]), r_min=num(cells[6]), r_max=num(cells[7]))
        if args.mutate == "value": note["Z"] *= 0.9
        for k in got:
            safe = note[k] >= got[k] if k != "r_max" else note[k] <= got[k]
            close = abs(note[k] - got[k]) <= 0.01 * got[k]
            if not (safe and close): ok = False
            print(f"  [{lo}, {hi}] {k:5s} CSV {got[k]:.5g} note {note[k]:.5g} {'ok' if safe and close else 'DIFFERS'}")
        if n_note != len(sel): ok = False; print(f"  intervals: CSV {len(sel)} note {n_note}")
        sc = [c.strip() for c in sl.split("|")[1:-1]]
        r0 = sel[0]
        want = [r0["J"], str(max(int(r["JC"]) for r in sel)), None, r0["Jw"], r0["L"], None, r0["rdisc"].replace("/", "/"), r0["PD"]]
        for r in sel:
            for k in ("J", "Jw", "L", "PD", "rdisc", "rhop"): assert r[k] == r0[k], f"{k} changes inside a range"
        got_sz = [r0["J"], r0["JC"], r0["Jw"], r0["L"], str(Fraction(r0["rhop"]) / Fraction(r0["rho"])), r0["rdisc"], r0["PD"]]
        note_sz = [sc[1], sc[2], sc[4], sc[5], sc[6], sc[7], sc[8]]
        if got_sz != note_sz: ok = False
        print(f"  sizes [{lo}, {hi}]: CSV J, JC, Jw, L, rho'/rho, disc, p = {got_sz}; note {note_sz}")
    say("the tables of section 14 agree with the CSV" if ok else "the tables of section 14 DIFFER from the CSV")
    return 0 if ok else 1



# ------------------------------------------------------------------ made-up inputs for the cover, from real ones

def check_perturb(args):
    """perturb: write a copy of a centre file with omega's constant term raised by --dw (and Y(0, +1), Y(0, -1) moved by
    --dy each, keeping Y(0,1) + Y(0,-1) = 0), and copies of its records (folder --records, N pieces) with the new
    centre's hash; the copies are what a cover would see if that centre had been run.  Not a certificate."""
    import shutil
    raw = json.loads(gzip.open(args.centre, "rt").read())
    scale = 1 << raw["S"]
    raw["w"][0] = str(int(raw["w"][0]) + int(Fraction(args.dw) * scale)) if isinstance(raw["w"][0], str) else raw["w"][0] + int(Fraction(args.dw) * scale)
    dy = int(Fraction(args.dy) * scale)
    if dy:
        im = raw["Y"][1]; mc = len(im[0][0]) - 1                         # degree 0, power 0, harmonics -MC..MC in steps of 2
        i_plus = mc // 2 + 1; i_minus = mc // 2
        assert mc % 2 == 1
        im[0][0][i_plus] = str(int(im[0][0][i_plus]) + dy); im[0][0][i_minus] = str(int(im[0][0][i_minus]) - dy)
    text = json.dumps(raw)
    with gzip.open(args.out, "wt") as f: f.write(text)
    sha = hashlib.sha256(text.encode()).hexdigest()
    os.makedirs(args.records_out, exist_ok=True)
    for k in range(args.n):
        r = json.load(open(os.path.join(args.records, f"interval_{k}_of_{args.n}.json")))
        r["centre_sha256"] = sha
        json.dump(r, open(os.path.join(args.records_out, f"interval_{k}_of_{args.n}.json"), "w"), indent=1)
    say(f"wrote {args.out} (dw {args.dw}, dy {args.dy}) and {args.n} records with its hash")
    return 0



# ------------------------------------------------------------------ two records

def check_compare(args):
    """compare two interval records key by key: every float to a relative tolerance --tol (default 1e-9), every other value
    for equality; the times and the probe's fields are left out.  Prints the worst relative difference."""
    a, b = json.load(open(args.record)), json.load(open(args.record2))
    tol = float(args.tol)
    skip = ("seconds", "probe", "probe_ok", "probe_mutate", "versions", "python", "flint")
    worst = (0.0, "")
    bad = []

    def walk(x, y, path):
        nonlocal worst
        if isinstance(x, dict):
            for k in x:
                if k in skip or path == "" and k in ("python", "numpy", "scipy", "flint", "mpmath"): continue
                if k not in y: bad.append(("missing in the second", path + k)); continue
                walk(x[k], y[k], path + k + ".")
        elif isinstance(x, list):
            if len(x) != len(y): bad.append(("length", path)); return
            for i, (u, v) in enumerate(zip(x, y)): walk(u, v, path + str(i) + ".")
        elif isinstance(x, float) and isinstance(y, float):
            rel = abs(x - y) / max(abs(x), 1e-300)
            if rel > worst[0]: worst = (rel, path)
            if rel > tol: bad.append(("float", path, x, y))
        elif x != y:
            bad.append(("value", path, x, y))
    walk(a, b, "")
    say(f"worst relative difference of a float: {worst[0]:.2e} at {worst[1]}; {len(bad)} entries differ")
    for x in bad[:10]: say("  " + str(x))
    return 0 if not bad else 1


# ------------------------------------------------------------------ self test of the pieces

def selftest(args):
    """the fixed point against mpmath on a toy Y; the join distance on a made-up centre; each with its mutation"""
    import mpmath as mp
    mp.mp.prec = 300
    ok = True
    # 1. fields: the recursion's Phi against a direct power series solution by mpmath at one e
    win = Win(11)
    e = Fraction(1, 300)
    w = int(Fraction(37, 10) * (1 << B))
    Yr = []
    rng = np.random.default_rng(1)
    for p in range(4):
        re = [0] * win.no; im = [0] * win.no
        for i in range(win.no):
            if abs(win.mo[i]) <= 5: re[i] = int(rng.integers(-5, 5)) * (1 << B) // 10 ** (p + 1); im[i] = int(rng.integers(-5, 5)) * (1 << B) // 10 ** (p + 1)
        Yr.append((re, im))
    fx = fields(Yr, w, e, 4, win, args.mutate)
    # direct: c_p, Z_{p-1}, P_p, E_p for p <= 2 with mpmath complex arrays by harmonic
    ro = mp.mpf(5) / 128
    def val(pair, p, mu, win_mu):
        i = int(np.where(win_mu == mu)[0][0]); return mp.mpf(pair[p][0][i]) / 2 ** B + 1j * mp.mpf(pair[p][1][i]) / 2 ** B
    Yv = lambda p, mu: val(Yr, p, mu, win.mo) if p < len(Yr) else mp.mpf(0)
    om = mp.mpf(37) / 10; ee = mp.mpf(1) / 300
    Zd = {}
    for p in range(1, 4):
        pass
    # Z_0(mu) = (2/rho) (c Y)_1 / (2 + i mu om)  with c_0 = 1, c_1 = rho/2 (E_0 c_0): E_0 = P_0 / (1 + 2 e1) , P_0 = Y_0^2 / 2
    def P0(mu): return sum(Yv(0, m1) * Yv(0, mu - m1) for m1 in range(-5, 6, 2) if abs(mu - m1) <= 5) / 2
    e1 = ee / (1 - ee)
    E0 = lambda mu: P0(mu) / (1 + 2 * e1)
    c1 = lambda mu: ro / 2 * E0(mu)
    cY1 = lambda mu: Yv(1, mu) + sum(c1(m1) * Yv(0, mu - m1) for m1 in range(-10, 11, 2) if abs(mu - m1) <= 5)
    Z0 = lambda mu: (2 / ro) * cY1(mu) / (2 + 1j * mu * om)
    got = val(fx["Z"], 0, 3, win.mo); want = Z0(3)
    err = abs(got - want)
    say(f"selftest 1: Z_0(3) fixed point {float(got.real):.6e}, direct {float(want.real):.6e}, |diff| {float(err):.1e}")
    ok &= bool(err < 1e-40)
    # 2. the linear recursion against a difference quotient of the fixed point, one column
    q, nu = 1, 3
    h = Fraction(1, 10 ** 12)
    Yp = [([x for x in r], [x for x in i]) for r, i in Yr]
    idx = int(np.where(win.mo == nu)[0][0])
    Yp[q][0][idx] += int(h * (1 << B))
    fxp = fields(Yp, w, e, 5, win, args.mutate); fx0 = fields(Yr, w, e, 5, win, args.mutate)
    dfx = [[[x - y for x, y in zip(a, b)] for a, b in zip(rp, r0)] for rp, r0 in zip(fxp["Phi"], fx0["Phi"])]     # exact
    num = to_float(dfx) / float(h)
    Fs = Fl(fx0, Yr, win, 5)
    got_rows = {}
    dPhi(Fs, e, float(Fraction(w, 1 << B)), [(q, nu)], 3, win, False, lambda p, o: got_rows.__setitem__(p, o.copy()))
    d = max(float(np.abs(got_rows[p][0] - num[p]).max()) for p in range(1, 4))
    say(f"selftest 2: d Phi column (1, 3) against a difference quotient of the fixed point: {d:.1e}")
    ok &= d < 1e-6
    # 3. the omega column against a difference quotient in omega
    wq = Fraction(1, 10 ** 12)
    fxw = fields(Yr, w + int(wq * (1 << B)), e, 5, win, args.mutate)
    dfx = [[[x - y for x, y in zip(a, b)] for a, b in zip(rp, r0)] for rp, r0 in zip(fxw["Phi"], fx0["Phi"])]
    numw = to_float(dfx) / float(wq)
    got_w = {}
    dPhi(Fs, e, float(Fraction(w, 1 << B)), [], 3, win, True, lambda p, o: got_w.__setitem__(p, o.copy()))
    d = max(float(np.abs(got_w[p][0] - numw[p]).max()) for p in range(1, 4))
    say(f"selftest 3: d Phi / d omega against a difference quotient of the fixed point: {d:.1e}")
    ok &= d < 1e-6
    say("selftest OK" if ok else "selftest FAILS")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["sample", "cover", "selftest", "delta", "table", "perturb", "compare"])
    ap.add_argument("--centre"); ap.add_argument("--record"); ap.add_argument("--e")
    ap.add_argument("--K", type=int, default=151); ap.add_argument("--pmax", type=int, default=140)
    ap.add_argument("--parts"); ap.add_argument("--out"); ap.add_argument("--csv"); ap.add_argument("--cache"); ap.add_argument("--note"); ap.add_argument("--dw", default="0"); ap.add_argument("--dy", default="0")
    ap.add_argument("--records"); ap.add_argument("--records_out"); ap.add_argument("--record2"); ap.add_argument("--tol", default="1e-9"); ap.add_argument("-n", type=int, default=4); ap.add_argument("--D", help="delta: D texts of rows of delta_all.csv, comma separated")
    ap.add_argument("--mutate", choices=["drope", "noinv", "stale", "shiftw", "gap", "join", "endpoint", "radius", "first", "last", "kdeg", "shift", "value"])
    args = ap.parse_args()
    if not __debug__: raise SystemExit("run without -O")
    ctx.prec = 200
    return {"sample": check_sample, "cover": check_cover, "selftest": selftest, "delta": check_delta, "table": check_table, "perturb": check_perturb, "compare": check_compare}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
