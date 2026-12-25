#!/usr/bin/env python3
"""nk_box_second.py: a second certificate for every real e = 1/(D - 2) in a range with every harmonic (#361).

The lemmas are proof/A_all_box_second.md.  Arrays hold scaled coefficients f_(p,mu) rho^p, a row for each power u^p.
Each field has one parity of harmonics (Y, Z odd; c, E, P even), with mu = -K, -K+2, ..., K.

    nk_box_second.py centre --out=FILE [--amin=A --bmax=B]     one centre polynomial in e on [A, B], default [0, 1/2000]
    nk_box_second.py interval K --centre=FILE --out=DIR        certify the K-th of --cut equal parts of the centre's range
        [--mutate=e0centre|drope|ainv] [--probe=N [--probe_mutate=noinverse]]
    nk_box_second.py cover --parts=CENTRE:DIR:CUT,... --out=DIR [--mutate=gap|join|radius]
Every command exits 0 only when its check holds."""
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
from flint import arb, ctx, fmpq, fmpq_mat, fmpz_poly

if not __debug__: raise SystemExit("run without -O: some of the certificate's checks are asserts")

RHO = Fraction(5, 128)
RATIO = Fraction(6, 5)                    # the second radius over the first
RHOP = RHO * RATIO                        # the second radius, for the powers above Jw
BMAX = Fraction(1, 2000)                 # the default upper end of the centre polynomial
S = 128                                  # the centre is stored on the grid 2^-S
W = 176                                  # working bits of the centre solver
JC, MC = 70, 111                         # powers and odd harmonics of the centre
CDEG = 11                                # degree of the centre polynomial over its range
KDEG = 7                                 # degree of the centre polynomial over one interval
PD, PA = 7, 3                            # degrees of the interpolants of DF and of the approximate inverse
RDISC = Fraction(2, 1000)                # radius in e of the disc on which DF is bounded
RSTAR = 1e-6                             # radius of the ball on which Z2 holds
UP = 1 + 1e-9                            # covers the rounding of sums of nonnegative floats
UNIT = 2.0 ** -53


def gam(n): return n * UNIT / (1 - n * UNIT)


def say(*a): print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)


def harm(K): return np.arange(-K, K + 1, 2)


# ---- the nonlinear recursion in fixed point (the centre solver and the probe) ----

def near_int(x, d):
    """x / d rounded to the nearest integer, halves away from zero, so that negation commutes"""
    q = (2 * abs(x) + d) // (2 * d)
    return q if x >= 0 else -q


def rshift(x, b): return (x + (1 << (b - 1))) >> b


def cmul(a, b):
    ar, ai = a; br, bi = b
    k1 = br * (ar + ai); k2 = ar * (bi - br); k3 = ai * (br + bi)
    return k1 - k3, k1 + k2


def fx_fields(Y, w, e, J, Mo, bits):
    """the slaved fields of Y (rows p <= J of integer pairs on 2^-bits, odd |mu| <= Mo) at omega = w 2^-bits.
    Returns c, E, Z, Phi as rows of pairs of integer lists; harmonics beyond Mo (Mo + 1 for c, E) are cut."""
    Ke = Mo + 1; no, ne = Mo + 1, Ke + 1; en, ed = e.numerator, e.denominator
    oh, ev = harm(Mo).tolist(), harm(Ke).tolist()
    zero = (fmpz_poly(0), fmpz_poly(0)); one = 1 << bits
    poly = lambda r: (fmpz_poly(r[0]), fmpz_poly(r[1]))

    def take(acc, start, n):                                  # coefficients start .. start+n-1, rounded to the grid
        out = []
        for p in acc:
            cf = p.coeffs()
            out.append([rshift(int(cf[i]), bits) if i < len(cf) else 0 for i in range(start, start + n)])
        return out

    def acc_sum(pairs):
        re, im = zero
        for a, b in pairs:
            x, y = cmul(a, b); re += x; im += y
        return re, im

    Yp = [poly(Y[p]) if p < len(Y) else zero for p in range(J + 2)]
    c, E, Z, cP, EP, ZP, PmE = [], [], [], [], [], [], []
    for p in range(J + 2):
        if p == 0:
            re = [0] * ne; re[Ke // 2] = one; cr = [re, [0] * ne]
        else:
            t = take(acc_sum((EP[m], cP[p - 1 - m]) for m in range(p)), Ke // 2, ne)
            cr = [[x * RHO.numerator // (RHO.denominator * 2 * p) for x in part] for part in t]
        c.append(cr); cP.append(poly(cr))
        if p >= 1:                                            # Z[p-1] from (cY)[p]
            t = take(acc_sum((cP[m], Yp[p - m]) for m in range(p + 1)), Ke // 2, no)
            zr = [[0] * no, [0] * no]
            a = (2 * p) << bits
            for i, mu in enumerate(oh):
                b = mu * w; den = (a * a + b * b) * RHO.numerator
                x, y = t[0][i], t[1][i]; f = 2 * p * RHO.denominator << bits
                zr[0][i] = (x * a + y * b) * f // den
                zr[1][i] = (y * a - x * b) * f // den
            Z.append(zr); ZP.append(poly(zr))
        if p > J:
            break
        yy = take(acc_sum((Yp[m], Yp[p - m]) for m in range(p + 1)), (Mo - 1) // 2, ne)
        P = [[x // 2 for x in part] for part in yy]
        if p >= 1:
            zz = take(acc_sum((ZP[m], ZP[p - 1 - m]) for m in range(p)), (Mo - 1) // 2, ne)
            P = [[x + y * en * RHO.numerator // (2 * ed * RHO.denominator) for x, y in zip(u, v)] for u, v in zip(P, zz)]
            ee = take(acc_sum((EP[m], PmE[p - 1 - m]) for m in range(p)), Ke // 2, ne)
            e1n, e1d = en, ed - en
            P2 = [[x + y * e1n * RHO.numerator // (e1d * RHO.denominator) for x, y in zip(u, v)] for u, v in zip(P, ee)]
        else:
            P2 = P
        # E (1 + e1 (2p+2)) = P2, with e1 = en/(ed-en)
        er = [[x * (ed - en) // (ed - en + en * (2 * p + 2)) for x in part] for part in P2]
        E.append(er); EP.append(poly(er))
        PmE.append(poly([[x - y for x, y in zip(u, v)] for u, v in zip(P, er)]))
    Phi = []
    for p in range(J + 1):
        t = take(acc_sum((cP[m], ZP[p - m]) for m in range(p + 1)), Ke // 2, no)
        fr = [[0] * no, [0] * no]; a = (2 * p + 1) << bits
        f = (ed + en * (2 * p + 1)) << bits
        for i, mu in enumerate(oh):
            b = mu * w; den = (a * a + b * b) * ed
            x, y = t[0][i], t[1][i]
            fr[0][i] = (x * a + y * b) * f // den
            fr[1][i] = (y * a - x * b) * f // den
        Phi.append(fr)
    return c[:J + 1], E, Z[:J + 1], Phi


# ---- the derivative, column by column (float64: exact operands, or absolute values) ----

class Fields:
    """c, E, Pm, Y, Z as float arrays rows x harmonics, with the largest harmonic of each"""

    def __init__(s, **kw): s.a = {k: (v, K) for k, (v, K) in kw.items()}; s.cache = {}; s.lcache = {}

    def toep(s, name, inm, outm):
        """T[row][i_in, i_out] = f[row, out - in]"""
        key = (name, len(inm), int(inm[0]), len(outm), int(outm[0]))
        if key not in s.cache:
            f, K = s.a[name]; d = outm[None, :] - inm[:, None]
            assert ((d + K) % 2 == 0).all()
            ok = np.abs(d) <= K; idx = np.clip((d + K) // 2, 0, K)
            rows = [np.where(ok, f[r][idx], 0) if np.any(f[r]) else None for r in range(f.shape[0])]
            s.cache[key] = rows
        return s.cache[key]

    def lost(s, name, inm, outm):
        """w[row][i_in] = sum of |f[row, mu]| over the mu with in + mu outside the output range"""
        key = (name, len(inm), int(inm[0]), len(outm), int(outm[0]))
        if key not in s.lcache:
            f, K = s.a[name]; L = int(outm[-1]); mu = harm(K)
            out = (np.abs(inm[:, None] + mu[None, :]) > L).astype(float)
            s.lcache[key] = np.abs(f) @ out.T
        return s.lcache[key]

    def row(s, name, p, at):
        """f[p] at the harmonics at (an int array of any shape)"""
        f, K = s.a[name]
        if p >= f.shape[0]: return np.zeros(at.shape, f.dtype)
        ok = np.abs(at) <= K
        return np.where(ok, f[p][np.clip((at + K) // 2, 0, K)], 0)


def deriv(F, fac, J, qmax, nus, mE, mZ, omega, track, keep):
    """d Phi of every column (q <= qmax, nu in nus), after the omega column when omega is set, by the recursion in u.
    F: the fields; fac: the factors; track: also bound what the cut in harmonics drops; keep(p, row) stores a row."""
    off = 1 if omega else 0; nn = len(nus); nc = off + nn * (qmax + 1)
    dtype = F.a["c"][0].dtype
    nE, nZ = len(mE), len(mZ)
    Tc_E = F.toep("c", mE, mE); TE_E = F.toep("E", mE, mE); TPm = F.toep("Pm", mE, mE)
    TY = F.toep("Y", mE, mZ); TZ_ZE = F.toep("Z", mZ, mE); TZ_EZ = F.toep("Z", mE, mZ); Tc_Z = F.toep("c", mZ, mZ)
    lost = {k: np.zeros(nc) for k in ("c", "Z", "P", "E", "O")}
    if track:
        Lc_E = F.lost("c", mE, mE); LE_E = F.lost("E", mE, mE); LPm = F.lost("Pm", mE, mE)
        LY = F.lost("Y", mE, mZ); LZ_ZE = F.lost("Z", mZ, mE); LZ_EZ = F.lost("Z", mE, mZ); Lc_Z = F.lost("c", mZ, mZ)
        fY, KY = F.a["Y"]; fc, Kc = F.a["c"]
        outY = (np.abs(harm(KY)[None, :] + nus[:, None]) > mE[-1]).astype(float)     # (nu, mu of Y)
        outc = (np.abs(harm(Kc)[None, :] + nus[:, None]) > mZ[-1]).astype(float)
    atY = mE[None, :] - nus[:, None]; atc = mZ[None, :] - nus[:, None]
    dE, dc, dZ, dP = [], [], [], []
    ncol = lambda p: off + nn * (min(p, qmax) + 1)

    def conv(n, width, terms, raw):
        """sum over (X, rows of T, rows of lost, m, r) of X[m] T[r] on the first n columns"""
        acc = np.zeros((n, width), dtype)
        for X, T, L, pairs in terms:
            for m, r in pairs:
                if r >= len(T) or T[r] is None: continue
                k = min(n, X[m].shape[0])
                acc[:k] += X[m][:k] @ T[r]
                if track: raw[:k] += X[m][:k] @ L[r]
        return acc

    for p in range(J + 2):
        n = ncol(p)
        raw = np.zeros(n)
        if p >= 1:
            a = conv(n, nE, [(dE, Tc_E, Lc_E if track else None, [(m, p - 1 - m) for m in range(p)]),
                             (dc, TE_E, LE_E if track else None, [(m, p - 1 - m) for m in range(p)])], raw)
            a *= fac["rho"] / (2 * p); lost["c"][:n] += raw * fac["rho"] / (2 * p)
        else:
            a = np.zeros((n, nE), dtype)
        dc.append(a)
        if p >= 1:
            raw = np.zeros(n)
            z = conv(n, nZ, [(dc, TY, LY if track else None, [(m, p - m) for m in range(p + 1)])], raw)
            for q in range(min(p, qmax) + 1):
                cols = slice(off + q * nn, off + (q + 1) * nn)
                z[cols] += F.row("c", p - q, atc)
                if track and p - q < fc.shape[0]: raw[cols] += outc @ np.abs(fc[p - q])
            z *= fac["bz"][p - 1][None, :]
            if track: lost["Z"][:n] += raw * fac["normB"]
            if omega: z[0] += fac["dbz"][p - 1] * F.row("Z", p - 1, mZ)
            dZ.append(z)
            raw = np.zeros(n)
            o = conv(n, nZ, [(dc, TZ_EZ, LZ_EZ if track else None, [(m, p - 1 - m) for m in range(p)]),
                             (dZ, Tc_Z, Lc_Z if track else None, [(m, p - 1 - m) for m in range(p)])], raw)
            o *= fac["al"][p - 1][None, :]
            if track: lost["O"][:n] += raw * fac["normA"]
            if omega:
                o[0] += fac["dal"][p - 1] * F.row("Phi", p - 1, mZ)
            keep(p - 1, o)
        if p > J:
            break
        raw = np.zeros(n)
        P = conv(n, nE, [(dZ, TZ_ZE, LZ_ZE if track else None, [(m, p - 1 - m) for m in range(p)])], raw)
        P *= fac["er"]; lost["P"][:n] += raw * abs(fac["er"])
        for q in range(min(p, qmax) + 1):
            cols = slice(off + q * nn, off + (q + 1) * nn)
            P[cols] += F.row("Y", p - q, atY)
            if track and p - q < fY.shape[0]: lost["P"][cols] += outY @ np.abs(fY[p - q])
        dP.append(P)
        raw = np.zeros(n)
        g = conv(n, nE, [(dE, TPm, LPm if track else None, [(m, p - 1 - m) for m in range(p)]),
                         (dP, TE_E, LE_E if track else None, [(m, p - 1 - m) for m in range(p)])], raw)
        g *= fac["e1r"]; lost["E"][:n] += raw * abs(fac["e1r"])
        k = P.shape[0]; g[:k] += P
        g *= fac["D"][p]
        dE.append(g)
    return lost


def factors(J, mZ, e, w, rho, absolute=False, b=None, wmin=None, mueff=None):
    """the multipliers of the recursion at (e, w), or their sup over e in [0, b] and omega >= wmin when absolute"""
    p = np.arange(J + 2)[:, None]
    if not absolute:
        mu = mZ[None, :]; e1 = e / (1 - e)
        bz = 2 * (p + 1) / (2 * p + 2 + 1j * mu * w) / rho
        al = (1 + e * (2 * p + 1)) / (2 * p + 1 + 1j * mu * w)
        dbz = -1j * mu / (2 * p + 2 + 1j * mu * w); dal = -1j * mu / (2 * p + 1 + 1j * mu * w)
        D = 1 / (1 + e1 * (2 * np.arange(J + 2) + 2))
        return dict(rho=rho, bz=bz, al=al, dbz=dbz, dal=dal, D=D, er=e * rho, e1r=e1 * rho)
    mu = (np.abs(mZ) if mueff is None else mueff)[None, :].astype(float); b1 = b / (1 - b)
    h2 = np.hypot(2 * p + 2, mu * wmin); h1 = np.hypot(2 * p + 1, mu * wmin)
    top = 1 + 1e-12
    return dict(rho=rho, bz=2 * (p + 1) / h2 / rho * top, al=(1 + b * (2 * p + 1)) / h1 * top, dbz=mu / h2 * top,
                dal=mu / h1 * top, D=np.ones(J + 2), er=b * rho * top, e1r=b1 * rho * top,
                normB=top / rho, normA=(1 / math.hypot(1, wmin) + b) * top)


# ---- exact arithmetic of the centre polynomial on one interval ----

def conv3(a, b):
    """product of two complex arrays (t degree, power, harmonic) of Python integers"""
    (ar, ai), (br, bi) = a, b
    T, R, Wd = (ar.shape[i] + br.shape[i] - 1 for i in range(3))

    def flat(x):
        out = [0] * (x.shape[0] * R * Wd)
        for t in range(x.shape[0]):
            for p in range(x.shape[1]):
                i = (t * R + p) * Wd
                out[i:i + x.shape[2]] = x[t, p].tolist()
        return fmpz_poly(out)

    re, im = cmul((flat(ar), flat(ai)), (flat(br), flat(bi)))

    def unflat(poly):
        cf = [int(v) for v in poly.coeffs()]; cf += [0] * (T * R * Wd - len(cf))
        return np.array(cf, dtype=object).reshape(T, R, Wd)

    return unflat(re), unflat(im)


def l1(pair, scale):
    """upper bounds of the sum of |f| over the harmonics, an array (t degree, power), of integers on 1/scale"""
    s = float(scale)
    return np.hypot(pair[0].astype(float) / s, pair[1].astype(float) / s).sum(axis=2) * (1 + 1e-12)


def pad_to(x, shape, shift=(0, 0, 0)):
    out = np.zeros(shape, dtype=object); out[:] = 0
    out[shift[0]:shift[0] + x.shape[0], shift[1]:shift[1] + x.shape[1], shift[2]:shift[2] + x.shape[2]] = x
    return out


def add(*terms):
    """sum of (pair, factor, shift_t, shift_p): factor an integer or an integer array that broadcasts over the pair;
    harmonics are centred"""
    shp = [max(t[0][0].shape[0] + t[2] for t in terms), max(t[0][0].shape[1] + t[3] for t in terms),
           max(t[0][0].shape[2] for t in terms)]
    re = np.zeros(shp, dtype=object); im = np.zeros(shp, dtype=object); re[:] = 0; im[:] = 0
    for (r, i), f, st, sp in terms:
        d = shp[2] - r.shape[2]; assert d % 2 == 0
        sl = (slice(st, st + r.shape[0]), slice(sp, sp + r.shape[1]), slice(d // 2, d // 2 + r.shape[2]))
        re[sl] += r * f; im[sl] += i * f
    return re, im


def imul(pair, f):
    """multiply by i times the integer array f"""
    return -pair[1] * f, pair[0] * f


# ---- the centre file ----

def set_sizes(jc, mc, rho):
    """the sizes of the centre file in use; the second radius keeps its ratio to the first"""
    global JC, MC, RHO, RHOP
    JC, MC, RHO, RHOP = jc, mc, rho, rho * RATIO


def load_centre(path):
    raw = gzip.open(path, "rt").read(); d = json.loads(raw)
    assert d["S"] == S
    set_sizes(d["JC"], d["MC"], Fraction(*d["rho"]))
    g = lambda v: np.array([[[int(x) for x in row] for row in deg] for deg in v], dtype=object)
    cen = {k: (g(d[k][0]), g(d[k][1])) for k in ("Y", "c", "E", "Z")}
    assert all(cen[k][0].shape == (len(d["w"]), JC + 1, MC + (1 if k in "YZ" else 2)) for k in cen)
    cen["w"] = [int(x) for x in d["w"]]
    cen["amin"], cen["bmax"] = Fraction(d.get("amin", "0")), Fraction(d["bmax"])
    assert 0 <= cen["amin"] <= cen["bmax"]
    return cen, hashlib.sha256(raw.encode()).hexdigest()


def shift_poly(cen, s0, sig, kdeg):
    """the centre as a polynomial in t, with s = s0 + sig t on [-1, 1] and s = 2 (e - amin)/(bmax - amin) - 1,
    cut at degree kdeg"""
    n = len(cen["w"])
    T = [[math.comb(k, j) * s0 ** (k - j) * sig ** j if k >= j else Fraction(0) for k in range(n)] for j in range(kdeg + 1)]
    den = 1
    for row in T:
        for x in row: den = den * x.denominator // math.gcd(den, x.denominator)
    Ti = [[int(x * den) for x in row] for row in T]
    rnd = np.frompyfunc(lambda x: near_int(x, den), 1, 1)

    def one(a):
        out = np.empty((kdeg + 1,) + a.shape[1:], dtype=object)
        for j in range(kdeg + 1):
            acc = np.zeros(a.shape[1:], dtype=object); acc[:] = 0
            for k in range(n):
                if Ti[j][k]: acc += a[k] * Ti[j][k]
            out[j] = rnd(acc)
        return out

    res = {k: (one(cen[k][0]), one(cen[k][1])) for k in ("Y", "c", "E", "Z")}
    res["w"] = [near_int(sum(cen["w"][k] * Ti[j][k] for k in range(n)), den) for j in range(kdeg + 1)]
    return res


def shift_to(cen, a, b, kdeg):
    """the centre on [a, b] as a polynomial in t"""
    wide = cen["bmax"] - cen["amin"]
    if not wide:
        assert a == b == cen["amin"], "a centre at one e serves that e only"
        assert len(cen["w"]) == 1, "a centre of degree above 0 needs a width"
        return shift_poly(cen, Fraction(0), Fraction(0), kdeg)
    return shift_poly(cen, (a + b - 2 * cen["amin"]) / wide - 1, (b - a) / wide, kdeg)


def check_symmetry(c):
    """the centre is fixed by mu -> -mu with conjugation, and Y(0,1) + Y(0,-1) = 0, exactly"""
    for k in ("Y", "c", "E", "Z"):
        re, im = c[k]
        if not (np.array_equal(re, re[:, :, ::-1]) and np.array_equal(im, -im[:, :, ::-1])): return False
    n = c["Y"][0].shape[2]
    return all(c["Y"][0][t, 0, n // 2] + c["Y"][0][t, 0, n // 2 - 1] == 0 for t in range(c["Y"][0].shape[0]))


def eval_poly(pair, w, t):
    """the centre's field at the rational t, rounded once to complex floats"""
    num, den = t.numerator, t.denominator; K = pair[0].shape[0] - 1
    out = []
    for part in pair:
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k in range(K + 1): acc += part[k] * (num ** k * den ** (K - k))
        out.append(np.frompyfunc(lambda x: x / (den ** K << S), 1, 1)(acc).astype(float))
    return out[0] + 1j * out[1]


# ---- norms, the slaved fields' enclosure and the scalar column bound ----

class Norms:
    """per t degree and per power, upper bounds of the harmonic sums of the centre, the defects and Pbar"""

    def __init__(s, rows, rho_scale=1.0): s.rows, s.sc = rows, rho_scale

    def get(s, name, r=1.0, level=None, rows_from=0):
        a = s.rows[name]; hi = a.shape[1] if level is None else min(level + 1, a.shape[1])
        p = s.sc ** np.arange(rows_from, hi)
        return float((a[:, rows_from:hi] @ p) @ (r ** np.arange(a.shape[0]))) * UP


def enclose(N, rho, r, level, c):
    """Lemma 1: eps with ||E - Ebar|| <= eps['E'] and so on, on powers <= level (None: all); c holds the constants"""
    up = None if level is None else level + 1
    y = N.get("Y", r, up); cb = N.get("c", r, up); Eb = N.get("E", r, level); Zb = N.get("Z", r, level)
    Pb = N.get("P", r, level)
    dc = N.get("dc", r, up); dZ = N.get("dZ", r, up); dE = N.get("dE", r, level)
    eps, beta, gamma, d, kap, e1 = c["eps"], c["beta"], c["gamma"], c["d"], c["kappa"], c["eps1"]

    def chain(x):
        ec = math.exp(rho * (Eb + x) / 2) * (rho / 2 * cb * x + dc)
        eZ = beta * y * ec + gamma * dZ
        eP = eps * rho / 2 * eZ * (2 * Zb + eZ)
        rhs = d * (eP + e1 * rho * (x * (Pb + eP + Eb + x) + Eb * (eP + x))) + kap * dE
        return ec, eZ, eP, rhs * UP

    x = 2 * chain(0.0)[3] + 1e-300
    for _ in range(3):
        ec, eZ, eP, rhs = chain(x)
        if rhs <= x: return dict(E=x, c=ec, Z=eZ, P=eP)
        x = 2 * rhs
    raise SystemExit(f"Lemma 1 does not close at level {level}, r = {r}")


def colbound(F, rho, c, eta=1.0, sZ=0.0, sO=0.0):
    """Lemma 3: F holds the norms y, c, Z, E, P; returns dict of the bounds for one unit column"""
    y, cc, Z, E, P = F["y"], F["c"], F["Z"], F["E"], F["P"]
    eps, beta, d, e1, al = c["eps"], c["beta"], c["d"], c["eps1"], c["alpha"]
    k = d * (1 + e1 * rho * E)
    g = k * eps * rho * Z * beta * cc * rho * y / 2 + d * e1 * rho * (P + 2 * E)
    if not g < 1: raise SystemExit(f"Lemma 3 does not close: g = {g}")
    dE = k * (y * eta + eps * rho * Z * (beta * cc * eta + sZ)) / (1 - g)
    dc = cc * rho / 2 * dE; dZ = beta * (dc * y + cc * eta) + sZ
    return dict(E=dE * UP, c=dc * UP, Z=dZ * UP, out=(al * (dc * Z + cc * dZ) + sO) * UP, g=g)


def colbound_w(F, rho, c, wlo):
    """the same for the omega column (no h; dZ and dPhi get the omega derivative of B and A)"""
    sZ = c["beta"] * F["c"] * F["y"] / wlo
    sO = c["alpha"] * F["c"] * F["Z"] / wlo
    return colbound(F, rho, c, 0.0, sZ, sO)


def fnorms(N, r, level, eps):
    up = None if level is None else level + 1
    return dict(y=N.get("Y", r, up), c=N.get("c", r, up) + eps["c"], Z=N.get("Z", r, level) + eps["Z"],
                E=N.get("E", r, level) + eps["E"], P=N.get("P", r, level) + eps["P"])


def lost_solve(lost, F, rho, c):
    """Lemma 6: the norm of the part of dPhi that the cut in harmonics drops, per column"""
    y, cc, Z, E, P = F["y"], F["c"], F["Z"], F["E"], F["P"]
    eps, beta, e1, al = c["eps"], c["beta"], c["eps1"], c["alpha"]
    amp = math.exp(rho * E / 2)                               # dc solves g = 1/2 int (E g + dE c) + source
    kc0 = amp * rho * cc / 2; rc = amp * lost["c"]
    rZ = beta * y * rc + lost["Z"]                            # dZ = beta y dc + source
    kZ = beta * y * kc0
    k = 1 + e1 * rho * E
    g = k * eps * rho * Z * kZ + e1 * rho * (P + 2 * E)
    if not g < 1: raise SystemExit(f"the lost harmonics do not close: g = {g}")
    dE = (k * (eps * rho * Z * rZ + lost["P"]) + lost["E"]) / (1 - g)
    dc = kc0 * dE + rc; dZ = kZ * dE + rZ
    return (al * (Z * dc + cc * dZ) + lost["O"]) * UP


# ---- the interval ----

def cheb(n):
    """n Chebyshev nodes (floats) and the exact inverse of their Vandermonde matrix"""
    t = [math.cos((2 * i + 1) * math.pi / (2 * n)) for i in range(n)]
    V = fmpq_mat(n, n)
    for i, x in enumerate(t):
        fr = Fraction(x)
        for k in range(n): V[i, k] = fmpq(fr.numerator, fr.denominator) ** k
    Vi = V.inv()
    Wm = np.array([[float(Fraction(int(Vi[k, i].p), int(Vi[k, i].q))) for i in range(n)] for k in range(n)])
    return t, Wm


def lebesgue(t):
    """an upper bound of max over [-1, 1] of the Lebesgue function (Markov's inequality between grid points)"""
    g = np.linspace(-1, 1, 20001); tot = np.zeros_like(g); n = len(t)
    for i in range(n):
        l = np.ones_like(g)
        for k in range(n):
            if k != i: l *= (g - t[k]) / (t[i] - t[k])
        tot += np.abs(l)
    return float(tot.max()) / (1 - (n - 1) ** 2 * 1e-4 / 2) * UP


class Block:
    """the unknowns (p <= J, odd |mu| <= M), then omega"""

    def __init__(s, J, M):
        s.J, s.M = J, M; s.mu = harm(M); s.nm = len(s.mu); s.ny = (J + 1) * s.nm; s.n = s.ny + 1
        p, m = np.meshgrid(np.arange(J + 1), np.arange(s.nm), indexing="ij")
        s.sigma = np.concatenate([(p * s.nm + (s.nm - 1 - m)).ravel(), [s.ny]])
        s.i1, s.im1 = int(np.where(s.mu == 1)[0][0]), int(np.where(s.mu == -1)[0][0])

    def square(s, Phi, nus, t_consts=True):
        """D = P DF on the block from the computed d Phi of the columns (omega, then q = 0.., nu in nus)"""
        nn = len(nus); pos = [i for i, v in enumerate(nus) if v <= s.M]
        D = np.zeros((s.n, s.n), complex); plus = []; minus = []; src = []
        for q in range(s.J + 1):
            for i in pos:
                col = q * s.nm + int(np.where(s.mu == nus[i])[0][0])
                plus.append(col); src.append(1 + q * nn + i)
                minus.append(q * s.nm + int(np.where(s.mu == -nus[i])[0][0]))
        D[:s.ny, plus] = -Phi[:s.ny, src]
        D[:, minus] = np.conj(D[s.sigma][:, plus])
        D[:s.ny, s.ny] = -Phi[:s.ny, 0]
        D[np.arange(s.ny), np.arange(s.ny)] += 1
        D[s.ny, s.i1] = D[s.ny, s.im1] = 1
        return D


def center_phi(F, J, mZ, al):
    """Phi = A(c Z) of the centre fields on mZ, rows 0..J, and what the cut drops"""
    fc, Kc = F.a["c"]; fZ, KZ = F.a["Z"]
    out = np.zeros((J + 1, len(mZ)), fc.dtype); lost = 0.0; L = int(mZ[-1])
    mu = harm(Kc + KZ); keep = np.abs(mu) <= L
    for p in range(J + 1):
        acc = np.zeros(len(mu), fc.dtype)
        for m in range(p + 1):
            if m < fc.shape[0] and p - m < fZ.shape[0]: acc += np.convolve(fc[m], fZ[p - m])
        inner = acc[keep]; d = (len(mZ) - len(inner)) // 2
        if d >= 0: out[p, d:d + len(inner)] = inner
        else: out[p] = inner[-d:-d + len(mZ)]
        out[p] *= al[p]
        lost += float(np.abs(acc[~keep]).sum())
    return out, lost


class Interval:
    def __init__(s, k, cfg):
        s.cfg = cfg; s.mut = cfg.mutate
        cen, s.hash = load_centre(cfg.centre)
        s.amin, s.bmax = cen["amin"], cen["bmax"]
        width = (s.bmax - s.amin) / cfg.cut
        s.a, s.b = s.amin + k * width, s.amin + (k + 1) * width
        s.m, s.h = (s.a + s.b) / 2, (s.b - s.a) / 2
        if s.mut == "e0centre":
            c0 = shift_poly(cen, Fraction(-1), Fraction(0), 0)
            s.cen = {k: (pad_to(c0[k][0], (KDEG + 1,) + c0[k][0].shape[1:]), pad_to(c0[k][1], (KDEG + 1,) + c0[k][1].shape[1:]))
                     for k in ("Y", "c", "E", "Z")}
            s.cen["w"] = c0["w"] + [0] * KDEG
        else:
            s.cen = shift_to(cen, s.a, s.b, KDEG)
        assert check_symmetry(s.cen), "the centre is not symmetric"
        s.blk = Block(cfg.J, cfg.M)
        s.nus = np.arange(1, cfg.nu1 + 1, 2)
        s.mE = harm(cfg.L + 1); s.mZ = harm(cfg.L)

    # exact defects
    def defects(s):
        c = s.cen; one = 1 << S
        den = 1
        for x in (s.m, s.h): den = den * x.denominator // math.gcd(den, x.denominator)
        em, eh = int(s.m * den), int(s.h * den)                # e = (em + eh t) / den
        rn, rd = RHO.numerator, RHO.denominator
        Y, cc, E, Z = c["Y"], c["c"], c["E"], c["Z"]
        wi = c["w"]
        say("products of the centre polynomial")
        cY = conv3(cc, Y); cZ = conv3(cc, Z); Ec = conv3(E, cc); YY = conv3(Y, Y); ZZ = conv3(Z, Z)
        # Pbar = (Y^2 + e u Z^2)/2 on the grid 1/(2 den rd 2^2S)
        Ps = 2 * den * rd * one * one
        Pb = add((YY, den * rd, 0, 0), (ZZ, em * rn, 0, 1), (ZZ, eh * rn, 1, 1))
        # delta_E = (1 + e (2p+1)) E - (1 - e) Pbar - e u E (Pbar - E)
        Es = one
        PmE = add((Pb, 1, 0, 0), (E, -(Ps // Es), 0, 0))       # on 1/Ps
        say("the triple product E (P - E)")
        EPm = conv3(E, PmE)                                    # on 1/(Es Ps)
        K, R = E[0].shape[0], E[0].shape[1]
        p1 = (2 * np.arange(R).astype(object) + 1)[None, :, None]
        sc = den * Es * Ps * rd                                # the scale of delta_E
        k1 = Ps * rd
        lin = add((E, (den + em * p1) * k1, 0, 0), (E, eh * p1 * k1, 1, 0))
        dE = add((lin, 1, 0, 0), (Pb, -(den - em) * Es * rd, 0, 0), (Pb, eh * Es * rd, 1, 0),
                 (EPm, -em * rn, 0, 1), (EPm, -eh * rn, 1, 1))
        s.scale = dict(P=Ps, dE=sc)
        # delta_c = c - 1 - rho/(2p) (E c)_(p-1)
        T, Rr, Wd = max(cc[0].shape[0], Ec[0].shape[0]), Ec[0].shape[1] + 1, Ec[0].shape[2]
        num_r = np.zeros((T, Rr, Wd), dtype=object); num_i = num_r.copy()
        num_r[:] = 0; num_i[:] = 0
        d0 = (Wd - cc[0].shape[2]) // 2
        for p in range(Rr):
            f = 2 * rd * p if p else 1
            if p < cc[0].shape[1]:
                num_r[:K, p, d0:d0 + cc[0].shape[2]] += cc[0][:, p] * (f * one)
                num_i[:K, p, d0:d0 + cc[0].shape[2]] += cc[1][:, p] * (f * one)
            if p:
                num_r[:Ec[0].shape[0], p] -= Ec[0][:, p - 1] * rn
                num_i[:Ec[0].shape[0], p] -= Ec[1][:, p - 1] * rn
        num_r[0, 0, Wd // 2] -= one * one
        ndc = l1((num_r, num_i), one * one)
        ndc[:, 1:] /= (2 * rd * np.arange(1, Rr))[None, :]
        # delta_Z at power p: rho (2p + i mu omega) Z_(p-1) - 2 p (cY)_p
        Zr = Z[0].shape[1]; muZ = harm(MC).astype(object)[None, None, :]
        zp = (2 * np.arange(1, Zr + 1).astype(object))[None, :, None]
        terms = [((Z[0] * zp * (rn * one), Z[1] * zp * (rn * one)), 1, 0, 1)]
        for j, wj in enumerate(wi):
            terms.append((imul(Z, muZ * (rn * wj)), 1, j, 1))
        pz = (2 * np.arange(cY[0].shape[1]).astype(object))[None, :, None]
        terms.append(((cY[0] * pz, cY[1] * pz), -rd, 0, 0))
        dZ = add(*terms)
        ndZ = l1(dZ, rd * one * one)
        # delta_Y = (2p+1 + i mu omega) Y - (1 + e (2p+1)) c Z on the grid 1/(den 2^2S)
        yr = Y[0].shape[1]; muY = harm(MC).astype(object)[None, None, :]
        yp = (2 * np.arange(yr).astype(object) + 1)[None, :, None]
        e_on = 0 if s.mut == "drope" else 1
        terms = [((Y[0] * yp * (den * one), Y[1] * yp * (den * one)), 1, 0, 0)]
        for j, wj in enumerate(wi):
            terms.append((imul(Y, muY * (den * wj)), 1, j, 0))
        zz = (2 * np.arange(cZ[0].shape[1]).astype(object) + 1)[None, :, None]
        terms.append(((cZ[0] * (den + e_on * em * zz), cZ[1] * (den + e_on * em * zz)), -1, 0, 0))
        terms.append(((cZ[0] * (e_on * eh * zz), cZ[1] * (e_on * eh * zz)), -1, 1, 0))
        s.dY = add(*terms); s.dYscale = den * one * one
        rows = dict(Y=l1(Y, one), c=l1(cc, one), E=l1(E, one), Z=l1(Z, one), P=l1(Pb, Ps), dc=ndc, dZ=ndZ,
                    dE=l1(dE, sc))
        s.N = Norms(rows)
        s.Np = Norms(rows, float(RHOP / RHO))
        say("defects: |dc| %.2e |dZ| %.2e |dE| %.2e" % tuple(s.N.get(k) for k in ("dc", "dZ", "dE")))

    # constants of Lemma 1 and 3
    def consts(s, level, rho, q=0.0, er=None):
        b = float(s.b) * (1 + 1e-12) if er is None else er
        e1 = b / (1 - b)
        if er is None:
            d, kap = 1.0, 1 / (1 - b)
        else:
            x = e1 * (2 * level + 2)
            if not x < 1: raise SystemExit("the disc is too large for D")
            d = 1 / (1 - x); kap = d / (1 - b)
        return dict(eps=b, eps1=e1, beta=UP / (rho * (1 - q)), gamma=UP / (2 * rho * (1 - q)), d=d * UP, kappa=kap * UP,
                    alpha=(1 / math.hypot(1, s.wlo) + b) * UP / (1 - q))

    def bounds(s):
        J, rho = s.cfg.J, float(RHO)
        wc = [x / 2.0 ** S for x in s.cen["w"]]
        s.w0 = wc[0]
        s.wlo = (wc[0] - sum(abs(x) for x in wc[1:])) * (1 - 1e-12)
        # real t in [-1, 1]
        low = s.consts(None, rho); s.cr = low
        s.eps_low = enclose(s.N, rho, 1.0, J + 1, low)
        s.eps_all = enclose(s.N, rho, 1.0, None, low)
        rp = float(RHOP)
        s.cp = s.consts(None, rp)
        s.eps_p = enclose(s.Np, rp, 1.0, None, s.cp)
        # complex disc; at one e nothing depends on t, so any radius serves and nothing is interpolated
        r = float(Fraction(s.cfg.rdisc) / s.h) if s.h else 1.0
        dw = sum(abs(x) * r ** k for k, x in enumerate(wc) if k) * UP
        q = dw / s.w0
        er = float(s.m + s.h * Fraction(r)) * (1 + 1e-12)
        if not q < 1: raise SystemExit("the disc is too large for omega")
        cd = s.consts(J + 1, rho, q, er)
        eps_d = enclose(s.N, rho, r, J + 1, cd)
        Fd = fnorms(s.N, r, J + 1, eps_d)
        s.Mh = colbound(Fd, rho, cd)["out"]
        s.Mw = colbound_w(Fd, rho, cd, s.w0 * (1 - q))["out"]
        tau = max(s.Mh, s.Mw) * r ** -(PD + 1) / (1 - 1 / r) if s.h else 0.0
        s.disc = dict(r=r, q=q, er=er, d=cd["d"], Mh=s.Mh, Mw=s.Mw, tau=tau, eps=eps_d["E"])
        say("disc: r %.0f q %.3f d %.2f M %.3g Mw %.3g tau %.2e" % (r, q, cd["d"], s.Mh, s.Mw, tau))
        say("field errors: low E %.2e, all E %.2e, at rho' E %.2e" % (s.eps_low["E"], s.eps_all["E"], s.eps_p["E"]))
        # column bounds: field errors and the second radius
        F0l = fnorms(s.N, 1.0, J + 1, dict(E=0, c=0, Z=0, P=0)); F1l = fnorms(s.N, 1.0, J + 1, s.eps_low)
        F0a = fnorms(s.N, 1.0, None, dict(E=0, c=0, Z=0, P=0)); F1a = fnorms(s.N, 1.0, None, s.eps_all)
        Fp = fnorms(s.Np, 1.0, None, s.eps_p)
        s.F1l, s.F1a = F1l, F1a

        def diff(f, F1, F0):
            d = f(F1)["out"] - f(F0)["out"]
            return max(d, 0.0) + 4e-15 * f(F1)["out"]          # the rounding of the two values

        h = lambda F: colbound(F, rho, low)
        hw_ = lambda F: colbound_w(F, rho, low, s.wlo)
        s.dlow, s.dall = diff(h, F1l, F0l), diff(h, F1a, F0a)
        s.dlow_w, s.dall_w = diff(hw_, F1l, F0l), diff(hw_, F1a, F0a)
        s.Cp = colbound(Fp, rp, s.cp)["out"]; s.Cpw = colbound_w(Fp, rp, s.cp, s.wlo)["out"]
        say("column bound at rho: %.3g, at rho': %.3g; field error in a column: low %.1e all %.1e"
            % (h(F1a)["out"], s.Cp, s.dlow, s.dall))

    def node_fields(s, t):
        tf = Fraction(t); c = s.cen
        cc = eval_poly(c["c"], None, tf); E = eval_poly(c["E"], None, tf); Z = eval_poly(c["Z"], None, tf)
        Y = eval_poly(c["Y"], None, tf)
        P = eval_poly_P(s, tf)
        w = float(sum(Fraction(x, 1 << S) * tf ** k for k, x in enumerate(c["w"])))
        e = float(s.m + s.h * tf)
        Fl = Fields(c=(cc, MC + 1), E=(E, MC + 1), Pm=(P, 2 * MC), Y=(Y, MC), Z=(Z, MC))
        return Fl, e, w

    def nodes(s):
        J, blk = s.cfg.J, s.blk
        t, Wm = cheb(PD + 1); s.t, s.Wm = t, Wm
        nc = 1 + len(s.nus) * (J + 2)
        sel = (np.searchsorted(s.mZ, blk.mu))
        s.Phi_nodes = []
        rows = {}
        for i, ti in enumerate(t):
            F, e, w = s.node_fields(ti)
            fac = factors(J, s.mZ, e, w, float(RHO))
            phi, _ = center_phi(F, J, s.mZ, fac["al"])
            F.a["Phi"] = (phi, int(s.mZ[-1]))
            Phi = np.zeros((blk.n - 1, nc), complex)

            def keep(p, o, Phi=Phi):
                if p <= J: Phi[p * blk.nm:(p + 1) * blk.nm, :o.shape[0]] = o[:, sel].T

            deriv(F, fac, J, J + 1, s.nus, s.mE, s.mZ, True, False, keep)
            assert np.isfinite(Phi).all()
            s.Phi_nodes.append(Phi)
            say(f"node {i + 1}/{PD + 1} e = {e:.6e} omega = {w:.10f}")

    def inverse(s):
        blk = s.blk
        ta, Wa = cheb(PA + 1)
        inv = []
        for j, tj in enumerate(ta):
            u = tj + 2 if s.mut == "ainv" else tj
            Phi = sum(s.Pk[k] * u ** k for k in range(PD + 1))
            inv.append(np.linalg.inv(blk.square(Phi, s.nus)))
        s.A = []
        sg = blk.sigma
        for i in range(PA + 1):
            Ai = sum(Wa[i, j] * inv[j] for j in range(PA + 1))
            s.A.append((Ai + np.conj(Ai[sg][:, sg])) / 2)
        s.v = sum(np.abs(Ai).sum(axis=0) for Ai in s.A) * UP
        s.adag = max(1.0, float(s.v.max()))
        say(f"approximate inverse: a = {s.adag:.3e}")

    def interpolate(s):
        s.Pk = [sum(s.Wm[k, i] * s.Phi_nodes[i] for i in range(PD + 1)) for k in range(PD + 1)]

    def near(s):
        """bounds of ||(1 - A DF) h|| for the omega column and the columns q <= J+1, 1 <= nu <= nu1"""
        J, blk, cfg = s.cfg.J, s.blk, s.cfg
        nus = s.nus; nn = len(nus); nc = 1 + nn * (J + 2); n = blk.n
        inblk = np.zeros(nc, bool); row_of = np.zeros(nc, int)
        inblk[0] = True; row_of[0] = blk.ny
        for q in range(J + 1):
            for i, v in enumerate(nus):
                if v <= blk.M:
                    k = 1 + q * nn + i
                    inblk[k] = True; row_of[k] = q * blk.nm + int(np.where(blk.mu == v)[0][0])
        col1 = [1 + i for i, v in enumerate(nus) if v == 1]       # the column (0, 1) meets the time-shift row
        # sup fields and the absolute recursion
        say("absolute recursion, near columns")
        sup = {k: sup_field(s.cen[k]) for k in ("Y", "c", "E", "Z")}
        Psup = sup_P(s)
        Pm = pad_h(Psup, 2 * MC)
        Pm[:sup["E"].shape[0]] += 2 * pad_h(sup["E"], 2 * MC)
        F = Fields(c=(sup["c"], MC + 1), E=(sup["E"], MC + 1), Pm=(Pm, 2 * MC), Y=(sup["Y"], MC), Z=(sup["Z"], MC))
        Jw = cfg.Jw
        fac = factors(Jw, s.mZ, None, None, float(RHO), absolute=True, b=float(s.b), wmin=s.wlo)
        phi, lostphi = center_phi(F, Jw, s.mZ, fac["al"])
        F.a["Phi"] = (phi, int(s.mZ[-1]))
        sel = np.searchsorted(s.mZ, blk.mu)
        outside = np.ones(len(s.mZ), bool); outside[sel] = False
        tail = np.zeros(nc); wblk = np.zeros(nc)
        vr = s.v[:blk.ny].reshape(J + 1, blk.nm)

        def keep(p, o):
            k = o.shape[0]
            if p <= J:
                tail[:k] += o[:, outside].sum(axis=1)
                wblk[:k] += o[:, sel] @ vr[p]
            else:
                tail[:k] += o.sum(axis=1)

        lost = deriv(F, fac, Jw, J + 1, nus, s.mE, s.mZ, True, True, keep)
        lost["O"][0] += fac["normA"] / s.wlo * lostphi
        cons = s.consts(None, float(RHO))
        lam = lost_solve(lost, s.F1a, float(RHO), cons)
        g = gam(4 * (Jw + 3) * (2 * len(s.mZ) + Jw + 20))       # operations on the longest path of the recursion
        q_of = np.concatenate([[0], np.repeat(np.arange(J + 2), nn)])
        rr = float(RHO / RHOP)
        far_rows = rr ** (Jw + 1 - q_of) * s.Cp
        far_rows[0] = rr ** (Jw + 1) * s.Cpw
        dlow = np.full(nc, s.dlow); dlow[0] = s.dlow_w
        dall = np.full(nc, s.dall); dall[0] = s.dall_w
        tail = tail * (1 + g) + far_rows + lam + dall
        delta = g * wblk * (1 + g) + s.adag * (lam + dlow)       # A times the error of one computed column
        say("largest tail %.4f, largest lost %.2e, largest A x (rounding) %.2e, A x (field error + lost) %.2e"
            % (tail.max(), lam.max(), (g * wblk).max(), (s.adag * (lam + dlow)).max()))
        # the matrix products
        say("block products")
        nk = PD + PA + 1
        total = np.zeros(nc); absD = np.zeros((n, nc)); absPhi = np.zeros((n - 1, nc))
        Dk = []
        for k in range(PD + 1):
            D = np.zeros((n, nc), complex); D[:n - 1] = -s.Pk[k]
            if k == 0:
                D[row_of[inblk], np.where(inblk)[0]] += 1
                D[blk.ny, 0] -= 1                               # the omega column has no identity part
                for c1 in col1: D[blk.ny, c1] += 1
            Dk.append(D); absD += np.abs(D)
        for k in range(nk):
            Ek = np.zeros((n, nc), complex)
            if k == 0: Ek[row_of[inblk], np.where(inblk)[0]] = 1
            for i in range(PA + 1):
                if 0 <= k - i <= PD: Ek -= s.A[i] @ Dk[k - i]
            total += np.abs(Ek).sum(axis=0)
        for i in range(PD + 1):
            absPhi += np.abs(s.Wm[:, i]).sum() * np.abs(s.Phi_nodes[i])
        lam_leb = lebesgue(s.t)
        rounding = gam(2 * n + 20) * (s.v @ absD) + gam(2 * PD + 20) * (s.v[:n - 1] @ absPhi) + 1e-14
        interp = s.adag * (1 + lam_leb) * s.disc["tau"]
        s.near_parts = dict(block=total, rounding=rounding, interp=interp, node=lam_leb * delta, tail=tail)
        s.zcol = (total + rounding + interp + lam_leb * delta + tail) * UP
        s.leb = lam_leb
        k = int(s.zcol.argmax())
        col = lambda k: "omega" if k == 0 else (int((k - 1) // nn), int(nus[(k - 1) % nn]))
        s.near_arg = col(k)
        s.near_top = [dict(at=col(int(i)), Z=float(s.zcol[i]),
                           **{n_: float(np.broadcast_to(v, nc)[i]) for n_, v in s.near_parts.items()})
                      for i in np.argsort(s.zcol)[::-1][:6]]
        for name, v in s.near_parts.items():
            say(f"  {name:8s} largest {np.max(v):.4g}")
        say("near columns: Z = %.4f at %s" % (s.zcol.max(), s.near_arg))
        inblock = np.zeros(nc, bool); inblock[1:] = (q_of[1:] <= J) & (np.tile(nus, J + 2) <= cfg.M)
        beside = ~inblock; beside[0] = False
        say("  omega column %.4g, block columns %.4g, beside the block %.4g"
            % (s.zcol[0], s.zcol[inblock].max(), s.zcol[beside].max()))
        s.F_abs = F

    def far_mu(s):
        """Lemma 8: columns p <= J+1 at harmonics |nu| > nu1, the harmonic counted from nu"""
        J, cfg = s.cfg.J, s.cfg
        F = s.F_abs; Jw = cfg.Jw
        mE = harm(cfg.L); mZ = harm(cfg.L + 1)                    # shifts: odd for c, E, P; even for Z, Phi
        mueff = np.maximum(1, cfg.nu1 + 1 - np.abs(mZ))
        fac = factors(Jw, mZ, None, None, float(RHO), absolute=True, b=float(s.b), wmin=s.wlo, mueff=mueff)
        nn = 1; nus = np.array([0]); nc = J + 2
        tot = np.zeros(nc); blkpart = np.zeros(nc)
        inside = np.abs(mZ) >= cfg.nu1 + 1 - cfg.M

        def keep(p, o):
            k = o.shape[0]
            tot[:k] += o.sum(axis=1)
            if p <= J: blkpart[:k] += o[:, inside].sum(axis=1)

        lost = deriv(F, fac, Jw, J + 1, nus, mE, mZ, False, True, keep)
        cons = s.consts(None, float(RHO))
        lam = lost_solve(lost, s.F1a, float(RHO), cons)
        g = gam(4 * (Jw + 3) * (2 * len(mZ) + Jw + 20))
        rr = float(RHO / RHOP)
        q_of = np.arange(J + 2)
        z = tot * (1 + g) + rr ** (Jw + 1 - q_of) * s.Cp + lam + s.dall + s.adag * (blkpart * (1 + g) + lam + s.dlow)
        s.zfar = z * UP
        s.far_parts = dict(tail=float(tot.max()), a_block=float((s.adag * blkpart).max()))
        say("far harmonics: Z = %.4f at power %d (tail %.4f, A x block %.2e)"
            % (s.zfar.max(), int(s.zfar.argmax()), s.far_parts["tail"], s.far_parts["a_block"]))

    def far_j(s):
        """Lemma 7: columns at powers q >= J+2"""
        J, rho = s.cfg.J, float(RHO)
        F = s.F1a; c = s.consts(None, rho)
        y, cc, Z, E, P = F["y"], F["c"], F["Z"], F["E"], F["P"]
        eps, e1, beta = c["eps"], c["eps1"], c["beta"]
        rh = rho / (2 * (J + 3))
        k = 1 + e1 * rho * E
        g = k * eps * rho * Z * beta * cc * rh * y + e1 * rho * (P + 2 * E)
        assert g < 1
        dE = k * (y + eps * rho * Z * beta * cc) / (1 - g)
        dc = cc * rh * dE; dZ = beta * (dc * y + cc)
        s.zj = (1 / (2 * J + 3) + eps) * (dc * Z + cc * dZ) * UP
        say("far powers: Z = %.4f" % s.zj)

    def defect(s):
        """Lemma 2"""
        blk, J = s.blk, s.cfg.J
        dY = s.dY; T, R, Wd = dY[0].shape
        mu = harm(Wd - 1)
        sc = float(s.dYscale)
        d = dY[0].astype(float) / sc + 1j * (dY[1].astype(float) / sc)
        p = np.arange(R)[None, :, None]
        f = d / (2 * p + 1 + 1j * mu[None, None, :] * s.w0)
        inside = np.zeros((R, Wd), bool)
        sel = np.where(np.abs(mu) <= blk.M)[0]
        inside[:J + 1, sel] = True
        fb = np.zeros((T, blk.n), complex)
        fb[:, :blk.ny] = f[:, :J + 1][:, :, sel].reshape(T, -1)
        main = 0.0                                                # the time-shift row is exactly zero for the centre
        for k in range(T + PA):
            acc = np.zeros(blk.n, complex)
            for i in range(PA + 1):
                if 0 <= k - i < T: acc += s.A[i] @ fb[k - i]
            main += float(np.abs(acc).sum())
        absf = np.abs(fb).sum(axis=0)
        main += gam(blk.n + 20) * float(s.v @ absf)
        q = sum(abs(x) for x in s.cen["w"][1:]) / s.cen["w"][0] * (1 + 1e-12)
        al0 = (1 / math.hypot(1, s.wlo) + float(s.b)) * UP
        eta = lambda ep, level: (s.N.get("c", 1.0, level if level is None else level + 1) + ep["c"]) * ep["Z"] \
            + ep["c"] * s.N.get("Z", 1.0, level)
        tail = float(np.abs(f[:, ~inside]).sum())
        parts = dict(main=main, omega=s.adag * q / (1 - q) * float(np.abs(fb).sum()), low=s.adag * al0 * eta(s.eps_low, J),
                     tail=tail / (1 - q), all=al0 * eta(s.eps_all, None))
        s.Y0 = sum(parts.values()) * UP
        s.y0_parts = parts
        say("Y0 = %.3e  (%s)" % (s.Y0, ", ".join(f"{k} {v:.2e}" for k, v in parts.items())))

    def second(s, rstar=RSTAR, sr=1.0):
        """Lemma 9"""
        rho = float(RHO); F = s.F1a; b = float(s.b) * (1 + 1e-12); b1 = b / (1 - b)
        y0, c0, Z0, E0, P0 = F["y"], F["c"], F["Z"], F["E"], F["P"]
        wl = s.wlo - rstar

        def dZf(dE, x):
            return (c0 * math.exp(rho * dE / 2) * (y0 + x) - c0 * y0 + c0 * y0 * x / wl) / (1 - x / wl) / rho

        def step(dE, x):
            dZ = dZf(dE, x)
            dP = y0 * x + x * x / 2 + b * rho * (Z0 * dZ + dZ * dZ / 2)
            return dP + b1 * rho * (dE * (P0 + E0) + (E0 + dE) * (dP + dE))

        def g(x):
            dE = 0.0
            for _ in range(200):
                new = step(dE, x)
                if new - dE < 1e-12 * new: break
                dE = new
            dE = dE * (1 + 1e-6) + 1e-12
            if not step(dE, x) <= dE: raise SystemExit("Lemma 9 does not close")
            al = (1 / math.hypot(1, s.wlo) + b) * UP
            return al / (1 - x / wl) * c0 * math.exp(rho * dE / 2) * (Z0 + dZf(dE, x))

        al = (1 / math.hypot(1, s.wlo) + b) * UP
        g0 = al * c0 * Z0
        best = None
        for x in (0.25, 0.5, 1.0, 1.5, 2.0):
            try: v = 2 * (g(x) - g0) / (x - rstar) ** 2
            except (SystemExit, OverflowError): continue
            if best is None or v < best[0]: best = (v, x)
        s.Z2 = s.adag * best[0] * (1 + 1e-6); s.rstar = rstar
        say("Z2 = %.3e (Cauchy radius %g)" % (s.Z2, best[1]))

    def verdict(s):
        Z = max(float(s.zcol.max()), float(s.zfar.max()), float(s.zj))
        rec = dict(a=str(s.a), b=str(s.b), mutate=s.mut, centre_sha256=s.hash, amin=str(s.amin), bmax=str(s.bmax),
                   rho=str(RHO), rhop=str(RHOP), rdisc=str(Fraction(s.cfg.rdisc)), near_top=s.near_top,
                   J=s.cfg.J, M=s.cfg.M, nu1=s.cfg.nu1, L=s.cfg.L, Jw=s.cfg.Jw, JC=JC, MC=MC, KDEG=KDEG, PD=PD, PA=PA,
                   Z=Z, Z_near=float(s.zcol.max()), Z_near_at=s.near_arg, Z_far_mu=float(s.zfar.max()), Z_far_j=float(s.zj),
                   near_parts={k: float(np.max(v)) for k, v in s.near_parts.items()}, far_parts=s.far_parts,
                   Y0=float(s.Y0), Y0_parts=s.y0_parts, Z2=float(s.Z2), adag=s.adag, lebesgue=s.leb, disc=s.disc,
                   eps_low=s.eps_low, eps_all=s.eps_all)
        ok = False
        ctx.prec = 200
        if Z < 1 and (1 - Z) ** 2 > 2 * s.Z2 * s.Y0:
            disc = math.sqrt((1 - Z) ** 2 - 2 * s.Z2 * s.Y0)
            rmin = 2 * s.Y0 / (1 - Z + disc) * (1 + 1e-6)
            rmax = min(s.rstar, (1 - Z) / s.Z2 * 0.999)
            poly = lambda r: arb(s.Y0) + (arb(Z) - 1) * arb(r) + arb(s.Z2) * arb(r) * arb(r) / 2
            ok = all(bool(poly(r) < 0) and bool(arb(Z) + arb(s.Z2) * arb(r) < 1) for r in (rmin, rmax)) and rmin <= rmax
            if ok:
                rec.update(rmin=rmin, rmax=rmax)
                for end, t in (("a", -1), ("b", 1)):
                    wx = arb(sum(x * t ** k for k, x in enumerate(s.cen["w"]))) / arb(2) ** S
                    D = 2 * arb.pi() / (wx + arb(0, rmin))
                    rec["omega_" + end] = wx.str(30, radius=False)
                    rec["Delta_" + end] = D.str(25)
                    rec["Delta_" + end + "_mid"] = float(D.mid()); rec["Delta_" + end + "_rad"] = float(D.rad())
        rec["closes"] = ok
        return rec


def pad_h(a, K):
    out = np.zeros((a.shape[0], K + 1), a.dtype); d = (K + 1 - a.shape[1]) // 2
    out[:, d:d + a.shape[1]] = a
    return out


def sup_field(pair):
    """coefficientwise upper bound over t in [-1, 1]: the sum of the absolute values of the t coefficients"""
    s = 2.0 ** -S
    return sum(np.hypot(pair[0][k].astype(float) * s, pair[1][k].astype(float) * s) for k in range(pair[0].shape[0])) * (1 + 1e-12)


def conv2_abs(a, b):
    out = np.zeros((a.shape[0] + b.shape[0] - 1, a.shape[1] + b.shape[1] - 1))
    for i in range(a.shape[0]):
        for j in range(b.shape[0]): out[i + j] += np.convolve(a[i], b[j])
    return out


def sup_P(s):
    """|Pbar| <= (|Y|^2 + b u |Z|^2)/2 coefficientwise, on even |mu| <= 2 MC"""
    Y = sup_field(s.cen["Y"]); Z = sup_field(s.cen["Z"])
    YY = conv2_abs(Y, Y); ZZ = conv2_abs(Z, Z)
    out = np.zeros((ZZ.shape[0] + 1, YY.shape[1]))
    out[:YY.shape[0]] += YY / 2
    out[1:] += float(s.b) * float(RHO) * ZZ / 2
    return out * (1 + 1e-9)


def eval_poly_P(s, tf):
    """Pbar - 2 Ebar at t, from the exact values of the centre's fields, rounded once"""
    num, den = tf.numerator, tf.denominator
    if not hasattr(s, "_P"):
        Y, Z, E = s.cen["Y"], s.cen["Z"], s.cen["E"]
        d = 1
        for x in (s.m, s.h): d = d * x.denominator // math.gcd(d, x.denominator)
        em, eh = int(s.m * d), int(s.h * d)
        YY = conv3(Y, Y); ZZ = conv3(Z, Z)
        one = 1 << S
        sc = 2 * d * RHO.denominator * one * one
        P = add((YY, d * RHO.denominator, 0, 0), (ZZ, em * RHO.numerator, 0, 1), (ZZ, eh * RHO.numerator, 1, 1))
        s._P = add((P, 1, 0, 0), (E, -(2 * sc // one), 0, 0)), sc
    pair, sc = s._P
    K = pair[0].shape[0] - 1
    out = []
    for part in pair:
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k in range(K + 1): acc += part[k] * (num ** k * den ** (K - k))
        out.append(np.frompyfunc(lambda x: x / (den ** K * sc), 1, 1)(acc).astype(float))
    return out[0] + 1j * out[1]


# ---- the probe ----

def probe(s, n, mutate):
    """(1 - A DF) h at e between the nodes, with d Phi as a central difference of the nonlinear recursion in fixed point,
    against the bound used for that column.  Rows above Jp are left out, so the measured value is from below."""
    rng = np.random.default_rng(361)
    blk, J, cfg = s.blk, s.cfg.J, s.cfg
    Jp, Mo, bits, hbits = J + 36, cfg.L, 200, 60
    assert Mo >= MC, "the probe needs --L at least the centre's harmonics"
    cases = [("block", int(rng.integers(0, J + 1)), int(rng.integers(0, (cfg.M + 1) // 2)) * 2 + 1),
             ("block low", 0, 1), ("omega", 0, 0)]
    if isinstance(s.near_arg, tuple): cases.append(("worst", s.near_arg[0], s.near_arg[1]))
    kinds = ["block", "beside_mu", "beside_j", "far_mu", "far_j"]
    for i in range(max(0, n - len(cases))):
        kind = kinds[i % len(kinds)]
        if kind == "block": q, nu = int(rng.integers(0, J + 1)), int(rng.integers(0, (cfg.M + 1) // 2)) * 2 + 1
        elif kind == "beside_mu": q, nu = int(rng.integers(0, J + 1)), cfg.M + 2 * int(rng.integers(1, 8))
        elif kind == "beside_j": q, nu = J + 1 + int(rng.integers(0, 2)), int(rng.integers(0, 12)) * 2 + 1
        elif kind == "far_mu": q, nu = int(rng.integers(0, 24)), cfg.nu1 + 2 * int(rng.integers(1, 10))
        else: q, nu = J + int(rng.integers(3, 14)), int(rng.integers(0, 12)) * 2 + 1
        cases.append((kind, q, nu))
    results = []; bad = 0
    nn = len(s.nus)
    ts = [Fraction(float(x)) for x in rng.uniform(-1, 1, size=3)]
    base = {}
    for i, (kind, q, nu) in enumerate(cases):
        t = ts[i % len(ts)]
        e = s.m + s.h * t
        if t not in base:
            val = lambda pair, k: [[int(sum(Fraction(int(pair[k][d][p][h])) * t ** d for d in range(pair[0].shape[0]))
                                        * Fraction(2) ** (bits - S)) for h in range(pair[0].shape[2])] for p in range(pair[0].shape[1])]
            re, im = val(s.cen["Y"], 0), val(s.cen["Y"], 1)
            Y = []
            d = (Mo - MC) // 2
            for p in range(Jp + 2):
                r = [0] * (Mo + 1); m = [0] * (Mo + 1)
                if p <= JC: r[d:d + MC + 1] = re[p]; m[d:d + MC + 1] = im[p]
                Y.append([r, m])
            w = int(sum(Fraction(x) * t ** k for k, x in enumerate(s.cen["w"])) * Fraction(2) ** (bits - S))
            base[t] = (Y, w)
        Y, w = base[t]
        step = 1 << (bits - hbits)
        out = []
        for sgn in (1, -1):
            Yh = [[list(r), list(m)] for r, m in Y]; wh = w
            if kind == "omega": wh += sgn * step
            else: Yh[q][0][(nu + Mo) // 2] += sgn * step
            out.append(fx_fields(Yh, wh, e, Jp, Mo, bits)[3])
        sc = 2.0 ** (hbits - 1 - bits)
        dPhi = np.array([[complex(float(a - b) * sc, float(c - d) * sc) for a, b, c, d in
                          zip(out[0][p][0], out[1][p][0], out[0][p][1], out[1][p][1])] for p in range(Jp + 1)])
        oh = harm(Mo)
        sel = np.where(np.abs(oh) <= cfg.M)[0]
        inside = np.zeros(dPhi.shape, bool); inside[:J + 1, sel] = True
        u = np.zeros(blk.n, complex); u[:blk.ny] = -dPhi[:J + 1][:, sel].ravel()
        h = np.zeros(blk.n, complex)
        if kind == "omega":
            h[blk.ny] = 1
        elif q <= J and abs(nu) <= cfg.M:
            idx = q * blk.nm + int(np.where(blk.mu == nu)[0][0])
            h[idx] = 1; u[idx] += 1
            if q == 0 and nu == 1: u[blk.ny] += 1
        tf = float(t)
        A = np.eye(blk.n) if mutate == "noinverse" else sum(Ai * tf ** k for k, Ai in enumerate(s.A))
        measured = float(np.abs(h - A @ u).sum() + np.abs(dPhi[~inside]).sum())
        if kind == "omega": bound, where = float(s.zcol[0]), "near"
        elif q >= J + 2: bound, where = float(s.zj), "far power"
        elif nu > cfg.nu1: bound, where = float(s.zfar[q]), "far harmonic"
        else: bound, where = float(s.zcol[1 + q * nn + (nu - 1) // 2]), "near"
        fail = measured > bound * (1 + 1e-9)
        bad += fail
        results.append(dict(kind=kind, q=q, nu=nu, t=tf, where=where, measured=measured, bound=bound, ok=not fail))
        say(f"probe {kind:10s} q={q:3d} nu={nu:3d} t={tf:+.3f} measured {measured:.5g} bound {bound:.5g} {'FAIL' if fail else 'ok'}")
    say(f"probe: {len(results)} columns, {bad} above their bound")
    return bad == 0, results


# ---- the centre solver ----

def solve_node(e, start_Y, start_w, J, M, nus, mE, mZ, L):
    """Y rows 0..JC on odd |mu| <= MC and omega at e: chord iterations with the float inverse of the block"""
    blk = Block(J, M)
    Yf, w = start_Y.copy(), start_w
    Ai = None
    Yi = None
    one = 1 << W
    fix = lambda x: int(math.ldexp(float(x), W))
    Yi = [[[fix(v.real) for v in row], [fix(v.imag) for v in row]] for row in Yf]
    wi = fix(w)
    d = (MC - M) // 2
    for it in range(80):
        c, E, Z, Phi = fx_fields(Yi, wi, e, JC, MC, W)
        res = [[[Yi[p][k][i] - Phi[p][k][i] for i in range(MC + 1)] for k in (0, 1)] for p in range(JC + 1)]
        r = np.array([[complex(res[p][0][i] / one, res[p][1][i] / one) for i in range(MC + 1)] for p in range(JC + 1)])
        rw = (Yi[0][0][(MC + 1) // 2] + Yi[0][0][(MC - 1) // 2]) / one
        size = float(np.abs(r).sum() + abs(rw))
        if Ai is None:
            cf = lambda rows: np.array([[complex(a / one, b / one) for a, b in zip(*row)] for row in rows])
            Yc = np.array([[complex(a / one, b / one) for a, b in zip(*Yi[p])] for p in range(JC + 1)])
            cc, Ec, Zc = cf(c), cf(E), cf(Z)
            YY = np.zeros((JC + 1, 2 * MC + 1), complex); ZZ = np.zeros_like(YY)
            for p in range(JC + 1):
                for m in range(p + 1): YY[p] += np.convolve(Yc[m], Yc[p - m])
                for m in range(p): ZZ[p] += np.convolve(Zc[m], Zc[p - 1 - m])
            Pm = YY / 2 + float(e) * float(RHO) * ZZ / 2 - 2 * pad_h(Ec, 2 * MC)
            F = Fields(c=(cc, MC + 1), E=(Ec, MC + 1), Pm=(Pm, 2 * MC), Y=(Yc, MC), Z=(Zc, MC))
            fac = factors(J, mZ, float(e), wi / one, float(RHO))
            phi, _ = center_phi(F, J, mZ, fac["al"]); F.a["Phi"] = (phi, int(mZ[-1]))
            sel = np.searchsorted(mZ, blk.mu)
            nus_b = np.arange(1, M + 1, 2)
            P = np.zeros((blk.n - 1, 1 + len(nus_b) * (J + 1)), complex)

            def keep(p, o):
                if p <= J: P[p * blk.nm:(p + 1) * blk.nm, :o.shape[0]] = o[:, sel].T

            deriv(F, fac, J, J, nus_b, mE, mZ, True, False, keep)
            Ai = np.linalg.inv(blk.square(P, nus_b))
        rb = np.concatenate([r[:J + 1, d:d + M + 1].ravel(), [rw]])
        dx = Ai @ rb
        dY = r.copy(); dY[:J + 1, d:d + M + 1] = dx[:blk.ny].reshape(J + 1, -1)
        dw = dx[blk.ny].real
        step = float(np.abs(dY).sum() + abs(dw))
        for p in range(JC + 1):
            for i in range((MC + 1) // 2, MC + 1):
                j = MC - i
                re = Yi[p][0][i] - fix(dY[p, i].real)
                im = Yi[p][1][i] - fix(dY[p, i].imag)
                if p == 0 and i == (MC + 1) // 2: re = 0
                Yi[p][0][i], Yi[p][0][j] = re, re
                Yi[p][1][i], Yi[p][1][j] = im, -im
        wi -= fix(dw)
        say(f"    it {it}: |F| {size:.2e} step {step:.2e}")
        if step < 1e-24: break
    else:
        raise SystemExit("the centre iteration did not converge")
    c, E, Z, Phi = fx_fields(Yi, wi, e, JC, MC, W)
    return dict(Y=Yi, c=c, E=E, Z=Z, w=wi)


def make_centre(path, J, M, L, amin, bmax, cdeg):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import conv
    M0, A, w0, H = conv.ZEROS["first"]
    s = conv.Conv(3, 30, float(RHO)); x = s.newton(s.forward(A, w0 * conv.W0, H))[0]
    t = conv.Conv(21, 46, float(RHO)); x = t.newton(t.lift(s, x))[0]
    say("start from conv.py at e = 0, J = 46, M = 21")
    nodes, _ = cheb(cdeg + 1)
    mE, mZ = harm(L + 1), harm(L)
    sols = []
    prev = None
    for i, sn in enumerate(nodes):
        e = amin + (1 + Fraction(sn)) * (bmax - amin) / 2
        if prev is None:
            u = conv.Conv(21, 46, float(RHO), e=float(e)); y = u.newton(u.lift(t, x))[0]
            D, w = u.unpack(y)
            Y = np.zeros((JC + 1, MC + 1), complex)
            mu = u.mu; od = np.where((mu % 2 == 1) & (np.abs(mu) <= MC))[0]
            for p in range(u.J + 1): Y[p, (mu[od] + MC) // 2] = D[p, od]
        else:
            Y, w = prev
            u = conv.Conv(21, 46, float(RHO), e=float(e)); y = u.newton(u.lift(t, x))[0]
            w = u.unpack(y)[1]
        say(f"centre node {i + 1}/{cdeg + 1}: e = {float(e):.6e}")
        sol = solve_node(e, Y, float(w), J, M, None, mE, mZ, L)
        one = 1 << W
        prev = (np.array([[complex(a / one, b / one) for a, b in zip(*row)] for row in sol["Y"]]), sol["w"] / one)
        sols.append(sol)
    say("interpolating in e")
    n = cdeg + 1
    V = fmpq_mat(n, n)
    for i, x_ in enumerate(nodes):
        fr = Fraction(x_)
        for k in range(n): V[i, k] = fmpq(fr.numerator, fr.denominator) ** k
    Vi = V.inv()
    Wq = [[Fraction(int(Vi[k, i].p), int(Vi[k, i].q)) for i in range(n)] for k in range(n)]
    den = 1
    for row in Wq:
        for q in row: den = den * q.denominator // math.gcd(den, q.denominator)
    Wi = [[int(q * den) for q in row] for row in Wq]
    sc = den << (W - S)
    rnd = np.frompyfunc(lambda v: near_int(v, sc), 1, 1)
    out = dict(S=S, rho=[RHO.numerator, RHO.denominator], bmax=str(bmax), JC=JC, MC=MC, degree=cdeg)
    if amin: out["amin"] = str(amin)
    for name in ("Y", "c", "E", "Z"):
        out[name] = []
        for part in (0, 1):
            arr = [np.array([so[name][p][part] for p in range(JC + 1)], dtype=object) for so in sols]
            coeffs = []
            for k in range(n):
                acc = np.zeros(arr[0].shape, dtype=object); acc[:] = 0
                for i in range(n): acc += arr[i] * Wi[k][i]
                acc = rnd(acc)
                wd = acc.shape[1]; low = acc[:, :wd // 2]; high = acc[:, wd - wd // 2:]
                low[:] = (1 - 2 * part) * high[:, ::-1]           # mu -> -mu with conjugation, exactly
                if part and wd % 2: acc[:, wd // 2] = 0
                coeffs.append([[str(v) for v in row] for row in acc])
            out[name].append(coeffs)
    out["w"] = [str(near_int(sum(sols[i]["w"] * Wi[k][i] for i in range(n)), sc)) for k in range(n)]
    with open(path, "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0) as z:
        z.write(json.dumps(out).encode())
    say(f"wrote {path}")


# ---- commands ----

def versions():
    import flint
    return dict(python_flint=flint.__version__, FLINT=flint.__FLINT_VERSION__, numpy=np.__version__)


def code_hash():
    return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


def record_path(cfg, k):
    tag = "" if not cfg.mutate else "_" + cfg.mutate
    return os.path.join(cfg.out, f"interval_{k}_of_{cfg.cut}{tag}.json")


def run_interval(cfg):
    path = record_path(cfg, cfg.k)
    if os.path.exists(path) and not cfg.redo and not cfg.probe:
        rec = json.load(open(path))
        cen, h = load_centre(cfg.centre)
        width = (cen["bmax"] - cen["amin"]) / cfg.cut
        now = dict(code_sha256=code_hash(), centre_sha256=h, a=str(cen["amin"] + cfg.k * width),
                   b=str(cen["amin"] + (cfg.k + 1) * width), J=cfg.J, M=cfg.M, nu1=cfg.nu1, L=cfg.L, Jw=cfg.Jw,
                   mutate=cfg.mutate, rdisc=str(Fraction(cfg.rdisc)), rhop=str(RHOP), PD=PD)
        if all(rec.get(k) == v for k, v in now.items()):
            say(f"{path} exists: closes = {rec['closes']}")
            return 0 if rec["closes"] else 1
    t0 = time.time()
    s = Interval(cfg.k, cfg)
    say(f"interval [{s.a}, {s.b}], block J = {cfg.J} M = {cfg.M} (n = {s.blk.n}), nu1 = {cfg.nu1}, L = {cfg.L}, Jw = {cfg.Jw}, mutate = {cfg.mutate}")
    s.defects()
    s.bounds()
    s.nodes()
    s.interpolate()
    s.inverse()
    s.near()
    s.far_mu()
    s.far_j()
    s.defect()
    s.second()
    rec = s.verdict()
    rec.update(seconds=time.time() - t0, code_sha256=code_hash(), **versions())
    good = True
    if cfg.probe:
        good, rec["probe"] = probe(s, cfg.probe, cfg.probe_mutate)
        rec["probe_ok"] = good; rec["probe_mutate"] = cfg.probe_mutate
        if cfg.probe_mutate: path = path[:-5] + "_probe_" + cfg.probe_mutate + ".json"
    os.makedirs(cfg.out, exist_ok=True)
    with open(path, "w") as f: json.dump(rec, f, indent=1)
    say("Z = %.4f  Y0 = %.3e  Z2 = %.3e" % (rec["Z"], rec["Y0"], rec["Z2"]))
    if rec["closes"]:
        say("closes: exactly one zero within [%.3e, %.3e] of the centre" % (rec["rmin"], rec["rmax"]))
        say("Delta(%s) = %s" % (rec["a"], rec["Delta_a"]))
        say("Delta(%s) = %s" % (rec["b"], rec["Delta_b"]))
    else:
        say("does NOT close")
    say(f"wrote {path} after {time.time() - t0:.0f} s")
    return 0 if rec["closes"] and good else 1


def radius_test(rec):
    """the two inequalities again, in arb, from the record's Z, Y0, Z2 and radii"""
    Z, Y0, Z2, r0, r1 = (rec.get(k) for k in ("Z", "Y0", "Z2", "rmin", "rmax"))
    if r0 is None or r1 is None or not (r0 <= r1 <= RSTAR and Z < 1): return False
    poly = lambda r: arb(Y0) + (arb(Z) - 1) * arb(r) + arb(Z2) * arb(r) * arb(r) / 2
    return all(bool(poly(r) < 0) and bool(arb(Z) + arb(Z2) * arb(r) < 1) for r in (r0, r1))


def cover(cfg):
    """the records of every part cover [0, the last end], each closes, and neighbors hold the same solution"""
    parts = [p.split(":") for p in cfg.parts.split(",")] if cfg.parts else [[cfg.centre, cfg.out, str(cfg.cut)]]
    ok = True
    recs = []
    for centre, out, cut in parts:
        cen, h = load_centre(centre)
        for k in range(int(cut)):
            p = record_path(argparse.Namespace(out=out, cut=int(cut), mutate=None), k)
            if not os.path.exists(p): continue
            r = json.load(open(p))
            if r["centre_sha256"] != h: say(f"[{r['a']}, {r['b']}] was run with another centre"); ok = False
            recs.append((Fraction(r["a"]), Fraction(r["b"]), r, cen, RHO))
    recs.sort(key=lambda x: x[0])
    if cfg.mutate == "gap": del recs[len(recs) // 2]
    if cfg.mutate == "radius": recs[len(recs) // 2][2]["Z2"] *= 1e3      # "closes" stays true
    pos = Fraction(0)
    for a, b, r, _, _ in recs:
        if a != pos: say(f"gap or overlap: covered up to {pos}, the next interval starts at {a}"); ok = False
        pos = b
        if not (r["closes"] and radius_test(r)): say(f"[{a}, {b}] does not close"); ok = False
        if r["code_sha256"] != recs[0][2]["code_sha256"]: say(f"[{a}, {b}] was run with other code"); ok = False
    top = max(Fraction(load_centre(c)[0]["bmax"]) for c, _, _ in parts)
    if pos != top: say(f"gap: nothing covers [{pos}, {top}]"); ok = False
    joins = []
    for left, right in zip(recs, recs[1:]):
        (a0, b0, r0, c0, rho0), (a1, b1, r1, c1, rho1) = left, right
        if not (r0["closes"] and r1["closes"]) or b0 != a1: continue
        assert rho0 == rho1, "a join between two radii is not coded"
        ends = []
        for a, b, cen, t in ((a0, b0, c0, 1), (a1, b1, c1, -1)):
            c = shift_to(cen, a, b, KDEG)
            Y = [sum(c["Y"][i][k] * t ** k for k in range(KDEG + 1)) for i in (0, 1)]
            ends.append((Y, sum(x * t ** k for k, x in enumerate(c["w"]))))
        rows = max(ends[0][0][0].shape[0], ends[1][0][0].shape[0]); wide = max(ends[0][0][0].shape[1], ends[1][0][0].shape[1])
        same_shape = lambda x: pad_to(x[None], (1, rows, wide), (0, 0, (wide - x.shape[1]) // 2))[0]
        d = [same_shape(ends[0][0][i]) - same_shape(ends[1][0][i]) for i in (0, 1)]
        dist = float(l1((d[0][None], d[1][None]), 1 << S).sum()) + abs(ends[0][1] - ends[1][1]) / 2.0 ** S * UP
        if cfg.mutate == "join": dist += 2 * r1["rmax"]
        same = dist + r0["rmin"] <= r1["rmax"]
        joins.append(dict(e=str(b0), distance=dist, ok=same))
        say(f"join at e = {b0}: centres differ by {dist:.2e}; {'same solution' if same else 'NOT shown to be the same'}")
        ok &= same
    if ok:
        say(f"[0, {pos}] is covered by {len(recs)} intervals that close and join, one unbroken range")
        say("radius: every solution within %.3e of its centre, unique within %.3e"
            % (max(r[2]["rmin"] for r in recs), min(r[2]["rmax"] for r in recs)))
        say(f"Delta(0) = {recs[0][2]['Delta_a']}")
        say(f"Delta({pos}) = {recs[-1][2]['Delta_b']}")
    else:
        say("the cover FAILS")
    tag = "" if not cfg.mutate else "_" + cfg.mutate
    os.makedirs(cfg.out, exist_ok=True)
    with open(os.path.join(cfg.out, f"cover{tag}.json"), "w") as f:
        json.dump(dict(ok=bool(ok), top=str(pos), parts=parts, mutate=cfg.mutate, joins=joins, code_sha256=code_hash(),
                       intervals=[{k: r[2].get(k) for k in ("a", "b", "closes", "Z", "Y0", "Z2", "rmin", "rmax", "Delta_a", "Delta_b")}
                                  for r in recs]), f, indent=1)
    return 0 if ok else 1


def main():
    global RATIO, PD
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["centre", "interval", "cover"])
    ap.add_argument("k", nargs="?", type=int, default=0)
    ap.add_argument("--centre")
    ap.add_argument("--out", required=True, help="interval: record folder; centre: file; cover: folder for cover.json")
    ap.add_argument("--amin", default="0", help="centre: the lower end in e")
    ap.add_argument("--bmax", default=str(BMAX), help="centre: the upper end in e")
    ap.add_argument("--cdeg", type=int, default=CDEG, help="centre: its degree in e")
    ap.add_argument("--JC", type=int, default=JC, help="centre: powers")
    ap.add_argument("--MC", type=int, default=MC, help="centre: odd harmonics")
    ap.add_argument("--rho", default=str(RHO), help="centre: the radius in u")
    ap.add_argument("--rdisc", default=str(RDISC), help="interval: radius in e of the disc on which DF is bounded")
    ap.add_argument("--ratio", default=str(RATIO), help="interval: the second radius over rho, above 1")
    ap.add_argument("--pd", type=int, default=PD, help="interval: degree in e at which DF is interpolated")
    ap.add_argument("--parts", help="cover: CENTRE:DIR:CUT,... for several ranges")
    ap.add_argument("--cut", type=int, default=4)
    ap.add_argument("--J", type=int, default=60)
    ap.add_argument("--M", type=int, default=51)
    ap.add_argument("--nu1", type=int, default=91)
    ap.add_argument("--L", type=int, default=131)
    ap.add_argument("--Jw", type=int, default=100)
    ap.add_argument("--mutate", choices=["e0centre", "drope", "ainv", "gap", "join", "radius"])
    ap.add_argument("--probe", type=int, default=0)
    ap.add_argument("--probe_mutate", choices=["noinverse"])
    ap.add_argument("--redo", action="store_true")
    cfg = ap.parse_args()
    RATIO, PD = Fraction(cfg.ratio), cfg.pd
    if not RATIO > 1: raise SystemExit("the second radius must be above rho")
    ctx.prec = 200
    if cfg.cmd == "centre":
        set_sizes(cfg.JC, cfg.MC, Fraction(cfg.rho))
        make_centre(cfg.out, cfg.J, cfg.M, cfg.L, Fraction(cfg.amin), Fraction(cfg.bmax), cfg.cdeg); return 0
    return run_interval(cfg) if cfg.cmd == "interval" else cover(cfg)


if __name__ == "__main__":
    raise SystemExit(main())
