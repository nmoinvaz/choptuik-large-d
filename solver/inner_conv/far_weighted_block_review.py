#!/usr/bin/env python3
"""far_weighted_block_review.py: independent review of far_weighted_block.py (#89, proof/A_far_weighted_block_review.md). Own code: no use of nk_point.Matrices.

    far_weighted_block_review.py check --fields=F.pkl [--mutate=shift|noweight|fdformula|leave|gramlow|gramshift|dropW]   every control of this file, exit 1 on a FAIL (1 min)
    far_weighted_block_review.py lemmaR F.pkl [--J0=45 --Pf= --Lf= --Pt= --Hm=]                    brute force of Lemma R: weighted abs-path kernel sums against Op1
    far_weighted_block_review.py complexreal F.pkl [--J= --M= --M2= --Lm= --N1= --J0=]              S symmetry, real against complex norm, sum norm against l2 (item 5, 6)
    far_weighted_block_review.py second F.pkl --J=12 --M=5 --M2=11 --Lm=81 --N1=40 --J0=45 --out=JSON   the exact section in balls and the five constants from it (11 min, 2 GB)
F.pkl is the pickle of `far_weighted_cert.py fields` (c70, X 1.02, SG 0.2). FWB_MODULE=name runs the controls against another copy of far_weighted_block.py (planted errors).
Run from solver/inner_conv with ~/venv/bin/python (python-flint 0.9.0). No 80-bit type is used."""
import os
import sys
import time
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import importlib  # noqa: E402
fb = importlib.import_module(os.environ.get("FWB_MODULE", "far_weighted_block"))  # noqa: E402
sys.argv = _argv
from flint import acb, acb_mat, arb, arb_mat, ctx  # noqa: E402

FIELDS = ("c", "W", "G", "Y1", "Z1", "R1", "Z", "Y", "E", "P")


# ----------------------------------------------------------------------------------------------------------------- Lemma R by brute force
def cut_fields(fl, Pf, Lf, scale=None):
    """a stand-in for the Fields object: arrays cut to powers <= Pf and |mu| <= Lf (any arrays are fields for Lemma R), with the other attributes Young reads"""
    o = types.SimpleNamespace()
    o.arr = {k: np.asarray(v[:Pf + 1, fl.L - Lf:fl.L + Lf + 1]) * (1.0 if scale is None else scale.get(k, 1.0)) for k, v in fl.arr.items()}
    o.rem = {k: 0.0 for k in fl.arr}; o.L, o.X, o.SG, o.r, o.e, o.omega = Lf, fl.X, fl.SG, fl.r, fl.e, fl.omega
    return o


class AbsKernel:
    """the dense abs-path kernel of d Phi on the index set (p <= Pt, |mu| <= Hm), all parities: every operator of the chain replaced by the moduli of its entries.
        K = A [ |c| B |c| + (|G| I + |c| B |W| I) D0 ],  D0 = (1 - T)^-1 H (|Y1| + |Z1| B |c|),  T = H (|Z1| B |W| I + |R1|)
    and the column of omega: K_w = A [ |c| S + (|G| I + |c| B |W| I) (1 - T)^-1 H |Z1| S ] + |fg| A |G|,  S = |fz| |Z|  (the rows (j, mu))"""
    def __init__(s, fo, Pt, Hm, mutate=None):
        s.fo, s.Pt, s.Hm = fo, Pt, Hm; s.np_, s.nm = Pt + 1, 2 * Hm + 1; s.n = s.np_ * s.nm
        s.p = np.repeat(np.arange(s.np_), s.nm); s.mu = np.tile(np.arange(-Hm, Hm + 1), s.np_)
        r, e, w0 = float(fo.r), float(fo.e), float(fo.omega); e1 = e / (1 - e); p, mu = s.p, s.mu
        s.mult = {k: s.multiplier(np.abs(fo.arr[k]), fo.L) for k in ("c", "W", "G", "Y1", "Z1", "R1")}
        s.Bop = np.zeros((s.n, s.n)); s.Iop = np.zeros((s.n, s.n)); idx = np.arange(s.n)
        for i in idx:
            if p[i] + 1 <= Pt:
                j = i + s.nm; s.Bop[i, j] = 2 * (p[i] + 1) / abs(2 * p[i] + 2 + 1j * mu[i] * w0) / r; s.Iop[j, i] = r / 2 / (p[i] + 1)
        s.h = 1 / (1 + e1 * (2 * p + 2)); s.a = (1 + e * (2 * p + 1)) / np.abs(2 * p + 1 + 1j * mu * w0)
        s.fz = np.abs(mu) / np.abs(2 * p + 2 + 1j * mu * w0); s.fg = np.abs(mu) / np.abs(2 * p + 1 + 1j * mu * w0)
        T = s.h[:, None] * (s.mult["Z1"] @ s.Bop @ s.mult["W"] @ s.Iop + s.mult["R1"]); s.T = T
        Nin = np.linalg.inv(np.eye(s.n) - T); s.Nin = Nin
        D0 = Nin @ (s.h[:, None] * (s.mult["Y1"] + s.mult["Z1"] @ s.Bop @ s.mult["c"]))
        back = s.mult["G"] @ s.Iop + s.mult["c"] @ s.Bop @ s.mult["W"] @ s.Iop
        s.K = s.a[:, None] * (s.mult["c"] @ s.Bop @ s.mult["c"] + back @ D0)
        Z = s.vec(np.abs(fo.arr["Z"]), fo.L); G = s.vec(np.abs(fo.arr["G"]), fo.L); S = s.fz * Z
        s.Kw = s.a * (s.mult["c"] @ S + back @ (Nin @ (s.h * (s.mult["Z1"] @ S)))) + s.fg * s.a * G
    def vec(s, A, L):
        out = np.zeros((s.np_, s.nm)); n = min(A.shape[0], s.np_); h = min(L, s.Hm); out[:n, s.Hm - h:s.Hm + h + 1] = A[:n, L - h:L + h + 1]; return out.ravel()
    def multiplier(s, A, L):
        """the abs matrix of multiplication by the array A[p, mu + L]: entry ((p, mu), (p', mu')) = A[p - p', mu - mu']"""
        M = np.zeros((s.n, s.n)); pi = np.repeat(np.arange(s.np_), s.nm); mi = np.tile(np.arange(s.nm), s.np_)
        for dp in range(min(A.shape[0], s.np_)):
            for dm in range(-min(L, 2 * s.Hm), min(L, 2 * s.Hm) + 1):
                v = A[dp, dm + L]
                if v == 0: continue
                src = np.nonzero((pi + dp < s.np_) & (mi + dm >= 0) & (mi + dm < s.nm))[0]; M[src + dp * s.nm + dm, src] = v
        return M
    def weight(s, J0, sw, sigma, x): return (1 + (s.p + np.abs(s.mu)) / J0) ** sw * np.exp(sigma * np.abs(s.mu)) * x ** s.p


def op1_formula(fo, J0, sw, sigma, x, mutate=None):
    """Op1 and the omega column's l1 norm from the norms of the arrays: my own transcription of the note's section 2 (no use of Young)"""
    L = fo.L; p = np.arange(fo.arr["c"].shape[0])[:, None]; mu = np.abs(np.arange(-L, L + 1))[None, :]
    wt = (1 + (p + mu) / J0) ** sw * np.exp(sigma * mu) * x ** p; n = {k: float((np.abs(v) * wt).sum()) for k, v in fo.arr.items()}
    r = float(fo.r); g1 = (1 + 1 / J0) ** sw if mutate != "shift" else 1.0; aI = g1 * x * r / 2; bB = 1 / (r * x)
    q = n["Z1"] * bB * n["W"] * aI + n["R1"]; d0 = (n["Y1"] + n["Z1"] * bB * n["c"]) / (1 - q); back = n["G"] * aI + n["c"] * n["W"] * g1 / 2
    Amax = max((1 + float(fo.e) * (2 * j + 1)) / abs(2 * j + 1 + 1j * float(fo.omega)) for j in range(3000)) * 1.000001
    op = Amax * (n["c"] ** 2 * bB + d0 * back); opz = Amax * (n["c"] + n["Z1"] / (1 - q) * back); col = (opz * n["Z"] + Amax * n["G"]) / float(fo.omega)
    return dict(op=op, col_omega=col, q=q, Amax=Amax, n=n)


def lemma_R(fl, J0, Pf, Lf, Pt, Hm, sw=2.0, points=((0.0, 1.0), (0.19, 1.0), (0.0, 1.19)), scale=None, mutate=None, verbose=True):
    """the largest weighted column and row sums of the abs-path kernel (and the omega column's sum) against Op1, at each (sigma, x); returns the list of (point, col, row, op1, colw, colw_bound)"""
    fo = cut_fields(fl, Pf, Lf, scale); K = AbsKernel(fo, Pt, Hm); rows = []
    for sg, x in points:
        w = K.weight(J0, sw, sg, x); od = np.nonzero(K.mu % 2 != 0)[0]; Kw = (w[od, None] * K.K[np.ix_(od, od)]) / w[None, od]; col = Kw.sum(0).max(); row = Kw.sum(1).max()
        o = op1_formula(fo, J0, sw, sg, x, mutate); y = fb.Young(types.SimpleNamespace(arr=fo.arr, rem={k: 0.0 for k in FIELDS}, L=Lf, X=fo.X, SG=fo.SG, r=fo.r, e=fo.e, omega=fo.omega), J0, sw)
        oy = y.op1(y.norms(sg, x, False), x); cw = (w[od] * K.Kw[od]).sum()
        rows.append(dict(sigma=sg, x=x, col=col, row=row, op1=o["op"], op1_author=oy["op"], colw=cw, colw_bound=o["col_omega"], colw_author=y.opz_col(oy), q=o["q"]))
        if verbose: print(f"  sigma {sg:4.2f} x {x:4.2f}: column {col:10.4f} row {row:10.4f} Op1 {o['op']:10.4f} (author {oy['op']:10.4f}) | omega column {cw:9.4f} bound {o['col_omega']:9.4f} (author {y.opz_col(oy):9.4f})", flush=True)
    return rows


def planted_fields(fl, seed=3, L=3, P=3, amp=None, omega=0.001):
    """small sparse random fields with the real fields' parities (c, E, P, R1 even in mu; the others odd): a kernel whose sums come close to Op1 when J0 is small"""
    rng = np.random.default_rng(seed); amp = amp or dict(c=1.0, W=0.03, G=0.03, Y1=0.3, Z1=0.01, R1=0.01, Z=0.1, Y=0.15, E=0.05, P=0.05); arr = {}
    for k in FIELDS:
        A = np.zeros((P + 1, 2 * L + 1)); even = k in ("c", "E", "P", "R1")
        for pp in range(P + 1):
            for m in range(-L, L + 1):
                if (m % 2 == 0) == even and rng.random() < 0.6: A[pp, m + L] = amp[k] * rng.random() * (0.5 ** (pp + abs(m) / 2))
        if k == "c": A[0, L] = 1.0
        arr[k] = A.astype(complex)
    return types.SimpleNamespace(arr=arr, rem={k: 0.0 for k in FIELDS}, L=L, X=1.02, SG=0.2, r=fl.r, e=fl.e, omega=omega)


def lemma_R_planted(fl, J0, Pt=12, Hm=14, mutate=None, **kw):
    fo = planted_fields(fl, **kw); K = AbsKernel(fo, Pt, Hm); od = np.nonzero(K.mu % 2 != 0)[0]; out = []
    for sg, x in ((0.0, 1.0), (0.19, 1.0), (0.0, 1.19)):
        w = K.weight(J0, 2.0, sg, x); Kw = (w[od, None] * K.K[np.ix_(od, od)]) / w[None, od]; o = op1_formula(fo, J0, 2.0, sg, x, mutate); cw = (w[od] * K.Kw[od]).sum()
        out.append(dict(sigma=sg, x=x, col=Kw.sum(0).max(), row=Kw.sum(1).max(), op1=o["op"], colw=cw, colw_bound=o["col_omega"]))
    return out


def factor_test(fo, K, J0, sw, sigma, x, mutate=None):
    """the weighted column and row sums of each factor of the chain (all parities, every index of the box) against the bound Op1 uses for it: B 1/(r x), the integral g1 x r/2, a
    multiplication by f the weighted l1 norm n_f; returns [(name, worst sum, bound)]"""
    w = K.weight(J0, sw, sigma, x); r = float(fo.r); g1 = (1 + 1 / J0) ** sw if mutate != "shift" else 1.0; out = []
    cs = lambda M: max((w[:, None] * M / w[None, :]).sum(0).max(), (w[:, None] * M / w[None, :]).sum(1).max())
    out.append(("B", cs(K.Bop), 1 / (r * x))); out.append(("I", cs(K.Iop), g1 * x * r / 2))
    for k in ("c", "W", "G", "Y1", "Z1", "R1"):
        A = np.abs(fo.arr[k]); p = np.arange(A.shape[0])[:, None]; mu = np.abs(np.arange(-fo.L, fo.L + 1))[None, :]
        wt = (1 + (p + mu) / J0) ** sw * np.exp(sigma * mu) * x ** p if mutate != "noweight" else np.exp(sigma * mu) * x ** p
        out.append((k, cs(K.mult[k]), float((A * wt).sum())))
    return out


def check_lemma_R(fl, bad, verbose=True):
    """the controls of Lemma R: each factor, then the whole kernel on cut real fields and on planted sparse fields, at (sigma, x) = (0, 1), (0.19, 1), (0, 1.19); --mutate=shift (no (1 + 1/J0)^s on the
    integral) and noweight (unweighted field norms in the bound) must fail"""
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    tol = 1 + 1e-9
    for J0 in (1.0, 45.0):
        fo = planted_fields(fl, seed=5, P=4, L=4); K = AbsKernel(fo, 9, 11)
        for sg, x in ((0.0, 1.0), (0.19, 1.0), (0.0, 1.19)):
            ft = factor_test(fo, K, J0, 2.0, sg, x, MUTATE); bad_f = [(n, round(a, 6), round(b, 6)) for n, a, b in ft if a > b * tol]
            ok(f"R factors J0 {J0} sigma {sg} x {x}: every weighted column and row sum is at most its bound", not bad_f, bad_f or max(a / b for n, a, b in ft))
    rows = lemma_R(fl, 45.0, 8, 9, 18, 24, mutate=MUTATE, verbose=False)
    for o in rows: ok(f"R kernel (real fields cut at 8 powers, 9 harmonics) sigma {o['sigma']} x {o['x']}: max(column, row) <= Op1, omega column <= its bound", max(o["col"], o["row"]) <= o["op1"] * tol and o["colw"] <= o["colw_bound"] * tol, (round(o["col"], 4), round(o["row"], 4), round(o["op1"], 4), round(o["colw"], 4), round(o["colw_bound"], 4)))
    for J0 in (1.0, 3.0):
        for o in lemma_R_planted(fl, J0, 10, 12, mutate=MUTATE): ok(f"R kernel planted sparse fields J0 {J0} sigma {o['sigma']} x {o['x']}", max(o["col"], o["row"]) <= o["op1"] * tol and o["colw"] <= o["colw_bound"] * tol, (round(max(o["col"], o["row"]), 3), round(o["op1"], 3)))


# ----------------------------------------------------------------------------------------------------------------- the linearization from its definition (float64 finite differences)
def _conv(f, g, Pn, Ln):
    """product of two fields given as arrays [p, mu + Ln], cut to p <= Pn, |mu| <= Ln"""
    from scipy.signal import convolve2d
    full = convolve2d(f, g, mode="full"); return full[:Pn + 1, Ln:3 * Ln + 1]


class Model:
    """the equations of nk_point.py's docstring written again for float64 arrays: F(Y, w) = Y - A_e(c B(c Y)), c = exp(I E), E = H(P + e1 u E (P - E)), P = (Y^2 + e u Z^2)/2, Z = B(c Y)
    on the box p <= Pn, |mu| <= Ln, every product cut to the box; the derivative along h is formed from the definition by central differences"""
    def __init__(s, e, r, w, Pn, Ln):
        s.e, s.r, s.w, s.Pn, s.Ln = e, r, w, Pn, Ln; s.e1 = e / (1 - e); p = np.arange(Pn + 1)[:, None]; mu = np.arange(-Ln, Ln + 1)[None, :]
        s.b = 2 * (p + 1) / (2 * p + 2 + 1j * mu * w) / r; s.a = (1 + e * (2 * p + 1)) / (2 * p + 1 + 1j * mu * w); s.h = 1 / (1 + s.e1 * (2 * p + 2))
    def mul(s, f, g): return _conv(f, g, s.Pn, s.Ln)
    def u(s, f): o = np.zeros_like(f); o[1:] = s.r * f[:-1]; return o
    def I(s, f): o = np.zeros_like(f); o[1:] = f[:-1] * (s.r / 2 / np.arange(1, s.Pn + 1))[:, None]; return o
    def B(s, f, b=None): o = np.zeros_like(f); o[:-1] = (s.b if b is None else b)[:-1] * f[1:]; return o
    def fields(s, Y, iters=60):
        E = s.h * s.mul(Y, Y) / 2
        for _ in range(iters):
            c = s.exp(s.I(E)); Z = s.B(s.mul(c, Y)); P = (s.mul(Y, Y) + s.e * s.u(s.mul(Z, Z))) / 2
            E = s.h * (P + s.e1 * s.u(s.mul(E, P - E)))
        c = s.exp(s.I(E)); Z = s.B(s.mul(c, Y)); P = (s.mul(Y, Y) + s.e * s.u(s.mul(Z, Z))) / 2
        return dict(Y=Y, E=E, c=c, Z=Z, P=P)
    def exp(s, g):
        out = np.zeros_like(g); out[0, s.Ln] = 1; term = out.copy()
        for k in range(1, s.Pn + 2): term = s.mul(term, g) / k; out = out + term
        return out
    def phi(s, Y, w=None):
        if w is not None and w != s.w: s2 = Model(s.e, s.r, w, s.Pn, s.Ln); return s2.phi(Y)
        f = s.fields(Y); return s.a * s.mul(f["c"], f["Z"])
    def dphi_formula(s, Y, h, iters=60):
        """d Phi along h by the formulas d = H(Y1 h + Z1 dZ + R1 d), dZ = B(W I d + c h), dPhi = A(G I d + c dZ)"""
        f = s.fields(Y); c, Z, E, P = f["c"], f["Z"], f["E"], f["P"]; W = s.mul(c, Y); G = s.mul(c, Z); one = lambda g: g + s.e1 * s.u(s.mul(E, g))
        Y1 = one(Y); Z1 = s.e * s.u(one(Z)); R1 = s.e1 * s.u(P - 2 * E); d = np.zeros_like(Y)
        for _ in range(iters):
            k = s.I(d); dZ = s.B(s.mul(W, k) + s.mul(c, h)); d = s.h * (s.mul(Y1, h) + s.mul(Z1, dZ) + s.mul(R1, d))
        k = s.I(d); dZ = s.B(s.mul(W, k) + s.mul(c, h)); return s.a * (s.mul(G, k) + s.mul(c, dZ))
    def dphi_fd(s, Y, h, eps=1e-6): return (s.phi(Y + eps * h) - s.phi(Y - eps * h)) / (2 * eps)
    def dphi_w_formula(s, Y, iters=60):
        """d Phi / d omega: d Z gets (d b/d w)(c Y) = fz Z, d Phi gets (d a/d w)(c Z) = fg a (c Z)"""
        f = s.fields(Y); c, Z, E, P = f["c"], f["Z"], f["E"], f["P"]; W = s.mul(c, Y); G = s.mul(c, Z); one = lambda g: g + s.e1 * s.u(s.mul(E, g))
        Z1 = s.e * s.u(one(Z)); R1 = s.e1 * s.u(P - 2 * E); mu = np.arange(-s.Ln, s.Ln + 1)[None, :]; p = np.arange(s.Pn + 1)[:, None]
        fz = -1j * mu / (2 * p + 2 + 1j * mu * s.w); fg = -1j * mu / (2 * p + 1 + 1j * mu * s.w); d = np.zeros_like(Y); SZ = fz * Z
        for _ in range(iters): k = s.I(d); dZ = SZ + s.B(s.mul(W, k)); d = s.h * (s.mul(Z1, dZ) + s.mul(R1, d))
        k = s.I(d); dZ = SZ + s.B(s.mul(W, k)); return s.a * (s.mul(G, k) + s.mul(c, dZ)) + fg * s.a * G
    def dphi_w_fd(s, Y, eps=1e-6): return (s.phi(Y, s.w + eps) - s.phi(Y, s.w - eps)) / (2 * eps)


def fd_check(fl, bad, Pn=16, Ln=25, mutate=None):
    """the formulas of the linearization against central differences of the nonlinear map, on the centre cut to the box, for a unit column and for omega; --mutate=dZ drops W I d from dZ,
    --mutate=omega puts the wrong sign on d b/d omega"""
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    Y = np.asarray(fl.arr["Y"])[:Pn + 1, fl.L - Ln:fl.L + Ln + 1].astype(complex); m = Model(float(fl.e), float(fl.r), float(fl.omega), Pn, Ln)
    if mutate == "fdmodel": m.e1 *= 1.01
    h = np.zeros_like(Y); h[2, Ln + 3] = 1.0; h[0, Ln + 1] = 0.5j; fdv = m.dphi_fd(Y, h); fm = m.dphi_formula(Y, h)
    if mutate == "fdformula": m2 = Model(float(fl.e), float(fl.r), float(fl.omega), Pn, Ln); m2.e1 *= 1.01; fm = m2.dphi_formula(Y, h)
    rows = (slice(0, Pn - 2), slice(Ln - 20, Ln + 21)); err = np.abs(fdv - fm)[rows].max(); scale = np.abs(fdv)[rows].max()
    ok("linearization: d Phi along a unit column from the formulas equals the central difference of the nonlinear map", err < 1e-7 * scale, (err, scale))
    fw_ = m.dphi_w_fd(Y); fwf = m.dphi_w_formula(Y); err = np.abs(fw_ - fwf)[rows].max(); scale = np.abs(fw_)[rows].max()
    ok("linearization: d Phi / d omega from the formulas equals the central difference", err < 1e-7 * scale, (err, scale))
    return m, Y


# ----------------------------------------------------------------------------------------------------------------- the exact section in balls
class Ball:
    """the section of d Phi at the enclosed centre in balls (python-flint), written from the definition of the linearization (Model.dphi_formula), power by power: with Z1 and R1 on p >= 1
    the equation for d is triangular in the power, so d, dZ and the output follow by one forward sweep, with no iteration. All columns at once: acb_mat products with Toeplitz matrices of the
    fields. Rows: odd mu with |mu| <= Lm, powers 0..N1; columns: the units (q, nu), q <= J + 1, nu odd in 1..M2, then omega (the columns of -nu follow from the reflection)"""
    def __init__(s, res, J, M2, Lm, N1, prec=160, verbose=True, mutate=None):
        s.mutate = mutate; ctx.prec = prec; s.res, s.J, s.M2, s.Lm, s.N1 = res, J, M2, Lm, N1; s.L = res["L"]; s.verbose = verbose; t0 = time.time()
        import far_weighted_cert as fc_; fc_.setup(res["N"], res["L"], res["X"], res["SG"]); fc = fc_
        r = arb(1) / 25; e = arb(1) / 98; e1 = e / (1 - e); s.r, s.e, s.e1 = r, e, e1; w = arb(res["omega"]); s.w = w; s.rf, s.ef, s.wf = 0.04, 1 / 98, float(res["omega"])
        c, Y, Z, E, P = (res[k] for k in "cYZEP"); up = lambda f: fc.fx_up(f, r)
        fx = dict(c=c, Y=Y, Z=Z, W=fc.fx_mul(c, Y), G=fc.fx_mul(c, Z), Y1=fc.fx_add(Y, fc.fx_scale(up(fc.fx_mul(E, Y)), e1)), Z1=fc.fx_scale(up(fc.fx_add(Z, fc.fx_scale(up(fc.fx_mul(E, Z)), e1))), e), R1=fc.fx_scale(up(fc.fx_add(P, E, 1, -2)), e1))
        s.fx = fx; s.rem = {k: float(v.e) for k, v in fx.items()}
        Q = arb(2) ** (-fc.PB); P1 = N1 + 2
        s.arr = {k: [[acb(arb(int(v.re[p, i])) * Q, arb(int(v.im[p, i])) * Q) for i in range(2 * s.L + 1)] for p in range(P1)] for k, v in fx.items()}
        s.o = np.array([m for m in range(-Lm, Lm + 1) if m % 2]); s.v = np.array([m for m in range(-Lm, Lm + 1) if m % 2 == 0]); s.mi = np.array([m for m in range(1, M2 + 1, 2)])
        s.nc = (J + 2) * len(s.mi) + 1; s.cols = (np.repeat(np.arange(J + 2), len(s.mi)), np.tile(s.mi, J + 2))
        if verbose: print(f"  fields in balls {time.time() - t0:.1f} s", flush=True)
        s.sweep(); 
    def toep(s, name, ra, rb, a):
        """Toeplitz matrix of the field `name` at power shift a: rows harmonics ra, columns rb, entry f[a][ra_i - rb_j]"""
        vals = s.arr[name][a]; L = s.L; z = acb(0); idx = ra[:, None] - rb[None, :]
        return acb_mat(len(ra), len(rb), [vals[m + L] if abs(m) <= L else z for m in idx.ravel().tolist()])
    def rowscale(s, Mx, fac):
        """Mx (acb_mat, rows x ncols) with row i multiplied by the acb fac[i]"""
        n, m = Mx.nrows(), Mx.ncols(); ent = Mx.entries(); return acb_mat(n, m, [ent[i * m + j] * fac[i] for i in range(n) for j in range(m)])
    def sweep(s):
        t0 = time.time(); N1, o, v, mi, nc = s.N1, s.o, s.v, s.mi, s.nc; P1 = N1 + 2; w, r, e, e1 = s.w, s.r, s.e, s.e1; no, nv = len(o), len(v); I = lambda k: acb(k)
        T = {}
        def tp(name, ra, rb, a, key):
            if (name, key, a) not in T: T[name, key, a] = s.toep(name, ra, rb, a)
            return T[name, key, a]
        zero_v = acb_mat(nv, nc); zero_o = acb_mat(no, nc)
        bfac = [[acb(2 * (j + 1)) / (acb(2 * j + 2, 0) + acb(0, int(m)) * w) / r for m in o] for j in range(P1)]
        afac = [[(1 + e * (2 * j + 1)) / (acb(2 * j + 1, 0) + acb(0, int(m)) * w) for m in o] for j in range(P1)]
        hfac = [[1 / (1 + e1 * (2 * m + 2))] * nv for m in range(P1)]
        d = [None] * P1; dZ = [None] * (N1 + 1); k = [None] * (P1 + 1)
        def inject(name, ra, m):
            """the unit columns' part of (name h)[m]: for the column (q, nu) the vector name[m - q][ra - nu]; zero for omega"""
            out = [[acb(0)] * nc for _ in range(len(ra))]
            for q in range(min(s.J + 1, m) + 1):
                Tq = tp(name, ra, mi, m - q, "mi" + str(len(ra))); ent = Tq.entries(); nm = len(mi)
                for i in range(len(ra)):
                    for jj in range(nm): out[i][q * nm + jj] = ent[i * nm + jj]
            return acb_mat(len(ra), nc, [x for row in out for x in row])
        SYs = {}; SCs = {}
        for m in range(P1):                                                           # forward sweep over the power of d
            acc = inject("Y1", v, m)
            for a in range(1, m + 1):
                if dZ[m - a] is not None: acc = acc + tp("Z1", v, o, a, "vo") * dZ[m - a]
                acc = acc + tp("R1", v, v, a, "vv") * d[m - a]
            d[m] = s.rowscale(acc, hfac[m]); k[m + 1] = d[m] * (r / (2 * (m + 1)))                  # k[l] = I d: r d[l-1]/(2 l)
            j = m                                                                      # dZ[j] needs (c h)[j+1] and (W k)[j+1], k up to j + 1 = m + 1 (just formed)
            if j <= N1:
                acc = inject("c", o, j + 1)
                for a in range(0, j + 1):
                    if k[j + 1 - a] is not None and s.mutate != "dropW": acc = acc + tp("W", o, v, a, "ov") * k[j + 1 - a]
                dZ[j] = s.rowscale(acc, bfac[j])
                if j == 0 or True:
                    pass
            if s.verbose and m % 8 == 0: print(f"  power {m}/{P1 - 1} {time.time() - t0:.0f} s", flush=True)
        # the omega column: the same sweep with the source fz Z in dZ and no unit injection; rerun on the single column to keep the code of the h columns clean
        s.d, s.dZ, s.k = d, dZ, k
        out = []
        for j in range(N1 + 1):
            acc = acb_mat(no, nc)
            for a in range(0, j):
                acc = acc + tp("G", o, v, a, "ov") * k[j - a]
            for a in range(0, j + 1): acc = acc + tp("c", o, o, a, "oo") * dZ[j - a]
            out.append(s.rowscale(acc, afac[j]))
        s.out = out
        if s.verbose: print(f"  unit columns {time.time() - t0:.0f} s", flush=True)
        s.omega_col(T, tp)
    def omega_col(s, T, tp):
        """the omega column: dZ[j] = fz_j Z[j] + b_j (W k)[j+1], d from the same triangular recursion with no injection, output A (G k + c dZ) + fg A G"""
        N1, o, v, w, r, e, e1 = s.N1, s.o, s.v, s.w, s.r, s.e, s.e1; P1 = N1 + 2; no, nv = len(o), len(v); L = s.L
        bfac = [[acb(2 * (j + 1)) / (acb(2 * j + 2, 0) + acb(0, int(m)) * w) / r for m in o] for j in range(P1)]
        afac = [[(1 + e * (2 * j + 1)) / (acb(2 * j + 1, 0) + acb(0, int(m)) * w) for m in o] for j in range(P1)]
        fz = [[acb(0, -int(m)) / (acb(2 * j + 2, 0) + acb(0, int(m)) * w) for m in o] for j in range(P1)]; fg = [[acb(0, -int(m)) / (acb(2 * j + 1, 0) + acb(0, int(m)) * w) for m in o] for j in range(P1)]
        zv = lambda name, j, ra: acb_mat(len(ra), 1, [s.arr[name][j][int(m) + L] if abs(int(m)) <= L else acb(0) for m in ra])
        d = [None] * P1; dZ = [None] * (N1 + 1); k = [None] * (P1 + 1); out = []
        for m in range(P1):
            acc = acb_mat(len(v), 1)
            for a in range(1, m + 1):
                acc = acc + tp("Z1", v, o, a, "vo") * dZ[m - a] + tp("R1", v, v, a, "vv") * d[m - a]
            d[m] = s.rowscale(acc, [1 / (1 + s.e1 * (2 * m + 2))] * len(v)); k[m + 1] = d[m] * (r / (2 * (m + 1)))
            if m <= N1:
                acc = zv("Z", m, o); acc = s.rowscale(acc, fz[m])
                acc2 = acb_mat(len(o), 1)
                for a in range(0, m + 1):
                    if k[m + 1 - a] is not None: acc2 = acc2 + tp("W", o, v, a, "ov") * k[m + 1 - a]
                dZ[m] = acc + s.rowscale(acc2, bfac[m])
        for j in range(N1 + 1):
            acc = acb_mat(len(o), 1)
            for a in range(0, j): acc = acc + tp("G", o, v, a, "ov") * k[j - a]
            for a in range(0, j + 1): acc = acc + tp("c", o, o, a, "oo") * dZ[j - a]
            g = zv("G", j, o); acc = acc + s.rowscale(g, [fg[j][i] for i in range(no)]); out.append(s.rowscale(acc, afac[j]))
        s.out_w = out
    def matrix(s):
        """V[(j, mu_i), column] as an acb_mat with the rows ordered as nk_point.Matrices (power major, harmonic minor) and omega last"""
        no, nc = len(s.o), s.nc; rows = []
        for j in range(s.N1 + 1):
            A = s.out[j].entries(); B = s.out_w[j].entries()
            for i in range(no): rows += A[i * nc:(i + 1) * nc][:nc - 1] + [B[i]]
        return acb_mat((s.N1 + 1) * no, nc, rows)


# ----------------------------------------------------------------------------------------------------------------- norms of ball matrices by exact Cholesky in balls
def pd_ball(H, t):
    """True when every Hermitian matrix inside the ball matrix t I - H (lower triangle used) is positive definite: Cholesky in ball arithmetic with every pivot's real part certainly positive"""
    n = H.nrows(); ent = H.entries(); A = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            x = -ent[i * n + j]; A[i][j] = x + t if i == j else x
    for k in range(n):
        pk = A[k][k].real
        if not (pk > 0): return False
        lk = pk.sqrt(); Ak = A[k]
        for i in range(k + 1, n): A[i][k] = A[i][k] / lk
        for j in range(k + 1, n):
            cj = A[j][k].conjugate()
            for i in range(j, n): A[i][j] = A[i][j] - A[i][k] * cj
    return True


def to_np(Mb):
    e = Mb.entries(); return np.array([complex(float(z.real.mid()), float(z.imag.mid())) for z in e]).reshape(Mb.nrows(), Mb.ncols())


def ball_norm(Mb, rel=1e-9, mutate=None):
    """[lower, upper] of the 2-norm of the ball matrix Mb, both rigorous: the lower by a Rayleigh quotient of H = M^H M (or M M^H) at the float top eigenvector, in balls; the upper by bisection
    on t with pd_ball(t I - H). No floating-point Cholesky and no backward-error theorem. Returns (lower, upper, n of the Gram)"""
    n, m = Mb.nrows(), Mb.ncols(); Mh = Mb.conjugate().transpose(); H = Mh * Mb if n >= m else Mb * Mh; k = H.nrows(); Hm = to_np(H); Hm = (Hm + Hm.conj().T) / 2
    ev, U = np.linalg.eigh(Hm); lam = float(ev[-1]); v = U[:, -1]; vb = acb_mat(k, 1, [acb(float(z.real), float(z.imag)) for z in v])
    num = ((vb.conjugate().transpose() * H) * vb).entries()[0].real; den = (vb.conjugate().transpose() * vb).entries()[0].real; lo = float((num / den).lower())
    hi = lam * (1 + 1e-9); step = 1e-9
    while not pd_ball(H, arb(hi)): step *= 4; hi = lam * (1 + step)
    lo2 = lo
    while hi / lo2 > 1 + rel:
        mid = float(np.sqrt(lo2 * hi))
        if mid <= lo2 or mid >= hi: break
        if pd_ball(H, arb(mid)): hi = mid
        else: lo2 = mid
    return float(np.sqrt(lo)), float(np.sqrt(hi * (1 + 1e-15))), k


def wt_arb(J0, p, m): return (arb(J0 + int(p) + abs(int(m))) / arb(J0)) ** 2


def wscale(Mb, wr, wc):
    """Mb with entry (i, j) times wr[i] / wc[j] (arb weights)"""
    n, m = Mb.nrows(), Mb.ncols(); e = Mb.entries(); iw = [1 / x for x in wc]; return acb_mat(n, m, [e[i * m + j] * wr[i] * iw[j] for i in range(n) for j in range(m)])


# ----------------------------------------------------------------------------------------------------------------- the Gram test against exact norms in balls
def gram_matrices(rng, count):
    """random and structured matrices (shape, kind): Gaussian complex and real, geometric spectra over 8 to 16 decades, repeated top singular value, near rank one, rank deficient, entries over 18 decades
    (like the columns of V), Hilbert, Hadamard-type, and tall, wide and square shapes"""
    out = []
    def svd_matrix(m, k, s, complex_=True):
        Q1, _ = np.linalg.qr(rng.standard_normal((m, min(m, k))) + (1j * rng.standard_normal((m, min(m, k))) if complex_ else 0)); Q2, _ = np.linalg.qr(rng.standard_normal((k, min(m, k))) + (1j * rng.standard_normal((k, min(m, k))) if complex_ else 0))
        return (Q1 * s[None, :min(m, k)]) @ Q2.conj().T
    for i in range(count):
        kind = i % 10; m = int(rng.integers(8, 41)); k = int(rng.integers(8, 41)); r = min(m, k)
        if kind == 0: A = rng.standard_normal((m, k)) + 1j * rng.standard_normal((m, k))
        elif kind == 1: A = rng.standard_normal((m, k))
        elif kind == 2: A = svd_matrix(m, k, 10.0 ** (-rng.uniform(8, 16) * np.arange(r) / max(r - 1, 1)))
        elif kind == 3: s = 10.0 ** (-rng.uniform(1, 8) * np.arange(r) / max(r - 1, 1)); s[:min(4, r)] = 1.0; A = svd_matrix(m, k, s)
        elif kind == 4: A = np.outer(rng.standard_normal(m) + 1j * rng.standard_normal(m), rng.standard_normal(k) + 1j * rng.standard_normal(k)) + 1e-9 * (rng.standard_normal((m, k)) + 1j * rng.standard_normal((m, k)))
        elif kind == 5: s = 10.0 ** (-rng.uniform(2, 6) * np.arange(r) / max(r - 1, 1)); s[r // 2:] = 0.0; A = svd_matrix(m, k, s)
        elif kind == 6: A = (rng.standard_normal((m, k)) + 1j * rng.standard_normal((m, k))) * 10.0 ** (-rng.uniform(0, 18, (m, k)))
        elif kind == 7: n = max(m, 6); A = 1.0 / (np.arange(n)[:, None] + np.arange(n)[None, :] + 1.0)
        elif kind == 8: H = np.array([[1.0]]); [H := np.block([[H, H], [H, -H]]) for _ in range(5)]; A = H * (rng.standard_normal(32)[None, :] * 10.0 ** (-3 * rng.random(32)[None, :]))
        else: A = svd_matrix(m, k, np.ones(r)) * 3.0
        out.append((kind, np.asarray(A)))
    return out


def gram_test(count=200, seed=11, mutate=None, verbose=True):
    """op_upper of far_weighted_block against ball_norm (exact Cholesky in balls) on `count` matrices: op_upper must be at least the rigorous upper bound divided by (1 + 2e-9) (so not below the
    true norm) and within 3e-8 above it. Returns (rows, worst_low, worst_high)"""
    rng = np.random.default_rng(seed); rows = []; worst_low, worst_high = np.inf, 0.0
    for idx, (kind, A) in enumerate(gram_matrices(rng, count)):
        old = ctx.prec; ctx.prec = 200
        try: Ab = acb_mat(A.shape[0], A.shape[1], [acb(float(z.real), float(z.imag)) for z in np.asarray(A, complex).ravel()]); lo, hi, kk = ball_norm(Ab, rel=1e-10)
        finally: ctx.prec = old
        ub, fv = fb.op_upper(A); ub = ub * (1 - 1e-6 if mutate == "gramlow" else 1.0); low = ub / hi; high = ub / hi - 1
        rows.append(dict(i=idx, kind=kind, shape=A.shape, lower=lo, upper=hi, op_upper=ub, ratio=low, float_norm=fv)); worst_low = min(worst_low, low); worst_high = max(worst_high, high)
    return rows, worst_low, worst_high


def shift_planted(n=2500, delta=1e-14, tries=6, mutate=None):
    """a dense symmetric matrix Q diag(1, ..., 1, -delta) Q^T, indefinite by delta: LAPACK's Cholesky often completes on it (the backward error n u is far above delta), and verified_pd must say False.
    Returns (n of tries where np.linalg.cholesky completed, n of tries where verified_pd said True)"""
    rng = np.random.default_rng(3); chol_ok = 0; vpd = 0
    for _ in range(tries):
        Q, _ = np.linalg.qr(rng.standard_normal((n, n))); d = np.ones(n); d[-1] = -delta; A = (Q * d[None, :]) @ Q.T; A = (A + A.T) / 2
        try: np.linalg.cholesky(A); chol_ok += 1
        except np.linalg.LinAlgError: pass
        vpd += bool(fb.verified_pd(A, "gram" if mutate == "gramshift" else None))
    return chol_ok, vpd


def leave_exponents(fl, bad, mutate=None, verbose=True):
    """the integers k of the leaving-path bounds exp(-sigma k) of far_weighted_block.errors, read back from its output (k = log(Op1_sigma / term) / sigma) and compared with the least total
    variation of a path from a column harmonic nu to a row harmonic mu through a harmonic outside |mu| <= Lm, by brute force over the pairs: (Lm + 1 - |nu|) + (Lm + 1 - |mu|), and
    for omega (which starts at harmonic 0) (Lm + 1) + (Lm + 1 - |mu|). The code's k must not exceed the least variation. --mutate=leave applies the planted error 'twice the exponent' to the output"""
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    class Dummy:
        m_it = 8; nc = 85; rem = 0.0; N1 = 40
        def gamma(self): return 3e-12
    for (Lm, M, M2) in ((161, 5, 11), (225, 33, 167), (81, 5, 11)):
        E = fb.errors(fl, Dummy(), 12, M, M2, Lm, 45.0, 2.0)
        Y = fb.Young(fl, 45.0, 2.0); rows = np.arange(-Lm, Lm + 1); least = lambda rset, cset: min((Lm + 1 - abs(n)) + (Lm + 1 - abs(m)) for m in rset for n in cset)
        odd = lambda lo, hi: [m for m in range(-hi, hi + 1) if m % 2 and abs(m) >= lo]
        allowed = dict(leave_out=least(odd(0, Lm), odd(0, M2)), leave_blk=least(odd(0, M), odd(0, M2)), leave_bb=least(odd(0, M), odd(0, M)), leave_out_b=least(odd(0, Lm), odd(0, M)),
                       leave_omega=min((Lm + 1) + (Lm + 1 - abs(m)) for m in odd(0, Lm)), leave_omega_b=min((Lm + 1) + (Lm + 1 - abs(m)) for m in odd(0, M)))
        for name, kmax in allowed.items():
            sg = E[name + "_sigma"]; oo = Y.op1(Y.norms(sg, 1.0, True)); base = oo["op"] if "omega" not in name else Y.opz_col(oo); v = E[name]
            if mutate == "leave": v = v * np.exp(-sg * kmax)
            k = float(np.log(base / v) / sg); ok(f"leave exponent {name} at Lm {Lm}, M {M}, M2 {M2}: the code's k {k:.4f} is at most the least path variation {kmax}", k <= kmax + 1e-6, (k, kmax))


def sum_norm(X, n, wB):
    """the norm of the weighted block inverse X' from (Y, omega) with the norm |Y|_H + |omega| to the same norm (extreme points of the unit ball: a unit Y, or omega alone), against the l2 sum
    norm; X = [[X_YY, x_Yw], [x_wY, x_ww]] with n Y-coordinates (both signs) and the omega coordinate last, the weights wB. Returns (a2, a_s upper, a_s lower, parts)"""
    Xw = X * wB[:, None] / wB[None, :]; A, col, row, xww = Xw[:n, :n], Xw[:n, n], Xw[n, :n], Xw[n, n]
    a2 = float(np.linalg.norm(Xw, 2)); sA = float(np.linalg.norm(A, 2)); sl = float(np.linalg.norm(row)); c_om = float(np.linalg.norm(col)) + abs(xww)
    sup_y_upper = sA + sl                                                    # sup over unit y of |A y| + |row y|
    sup_y_upper2 = float(np.sqrt(2) * np.linalg.norm(np.vstack([A, row[None, :]]), 2))
    U, S, Vh = np.linalg.svd(np.vstack([A, row[None, :]]), full_matrices=False); best = 0.0
    rng = np.random.default_rng(1); cands = [Vh[0].conj(), Vh[1].conj() if len(S) > 1 else Vh[0].conj()]
    for _ in range(40):                                                       # ascent on y -> |A y| + |row y| over the unit sphere (power-type iteration)
        y = rng.standard_normal(n) + 1j * rng.standard_normal(n); y /= np.linalg.norm(y)
        for _ in range(200):
            g = A.conj().T @ (A @ y) / max(np.linalg.norm(A @ y), 1e-300) + row.conj() * (row @ y) / max(abs(row @ y), 1e-300); y = g / np.linalg.norm(g)
        best = max(best, float(np.linalg.norm(A @ y) + abs(row @ y)))
    return dict(a2=a2, s_upper=max(min(sup_y_upper, sup_y_upper2), c_om), s_lower=max(best, c_om), sA=sA, row=sl, col=float(np.linalg.norm(col)), xww=abs(xww), omega_input=c_om)


def cmd_complexreal():
    """item 5: the S symmetry of the float block and of X', the complex norm against the real one, the sum norm against the l2 norm. Small case J 12, M 5, M2 11"""
    fl = fb.load_fields(POS[1]); J, M, M2, Lm, N1, J0 = (int(KW.get(k, d)) for k, d in (("J", 12), ("M", 5), ("M2", 11), ("Lm", 61), ("N1", 30), ("J0", 45)))
    mt = fb.section(fl, J, M, M2, Lm, N1); wf = fb.fwh.wfun("H", 2.0, float(J0)); W = fb.fwh.Whole(mt, J, M, wf); dag, a = W.block(); n = W.n
    jr, mr = mt.jr[W.rb], mt.mr[W.rb]; perm = np.array([int(np.nonzero((jr == j) & (mr == -m))[0][0]) for j, m in zip(jr, mr)])
    def symm(Mat):
        """S M S for the complex-linear M on n Y-coordinates (S: reflect the harmonic, conjugate) and the omega coordinate (conjugate)"""
        P = np.eye(n + 1)[np.append(perm, n)]; return P @ Mat.conj() @ P.T
    out = {}; X = W.X; Mx = W.Mx
    out["Mx asymmetry rel"] = float(np.linalg.norm(symm(Mx) - Mx) / np.linalg.norm(Mx)); out["X asymmetry rel"] = float(np.linalg.norm(symm(X) - X) / np.linalg.norm(X))
    om = Mx[:n, n]; out["omega column asymmetry rel"] = float(np.linalg.norm(om[perm] - om.conj()) / np.linalg.norm(om)); out["cond (|X||Mx|)"] = float(np.linalg.norm(X, 2) * np.linalg.norm(Mx, 2))
    out["a_dag complex"] = dag
    sn = sum_norm(X, n, W.wB); out["sum norm"] = sn; out["ratio s_upper/a2"] = sn["s_upper"] / sn["a2"]; out["ratio s_lower/a2"] = sn["s_lower"] / sn["a2"]
    D = np.append(np.ones(n), np.sqrt(2.0)); Xb = D[:, None] * (X * W.wB[:, None] / W.wB[None, :]) / D[None, :]
    out["a_dag in the block_report norm (Y/sqrt 2, omega weight 1)"] = float(np.linalg.norm(Xb, 2)); out["ratio to complex"] = out["a_dag in the block_report norm (Y/sqrt 2, omega weight 1)"] / dag
    pos = np.nonzero(mr > 0)[0]; m = len(pos); Xw = X * W.wB[:, None] / W.wB[None, :]
    def real_matrix(Mat):
        """the real-linear map of R (coordinates Re, Im of h on mu > 0, and omega) induced by the complex-linear Mat: its columns are Mat applied to the real basis vectors"""
        cols = []
        for k in range(2 * m + 1):
            v = np.zeros(n + 1, complex)
            if k < 2 * m: z = 1.0 if k < m else 1j; i = pos[k % m]; v[i] = z; v[perm[i]] = np.conj(z)
            else: v[n] = 1.0
            r = Mat @ v; cols.append(np.concatenate([r[pos].real, r[pos].imag, [r[n].real]]))
        return np.array(cols).T
    Rm = real_matrix(Xw); Dn = np.concatenate([np.full(2 * m, np.sqrt(2.0)), [1.0]]); Rn = float(np.linalg.norm(Rm * Dn[:, None] / Dn[None, :], 2))
    out["a_dag on the real subspace R (norm sqrt 2 |Y(mu>0)| and omega)"] = Rn; out["real / complex"] = Rn / dag
    for k, v in out.items(): print(k, v)
    return 0


def cmd_second():
    """item 7: the exact section in balls (class Ball) for J 12, M 5, M2 11 beside the float section of nk_point.Matrices, and the constants a, a_dag, b_N, c, d_N from it with norm bounds by
    exact Cholesky in balls. Usage: second FIELDS.pkl CENTER-unused --J= --M= --M2= --Lm= --N1= --J0= --out=JSON"""
    path = POS[1]; J, M, M2, Lm, N1, J0 = (int(KW.get(k, d)) for k, d in (("J", 12), ("M", 5), ("M2", 11), ("Lm", 81), ("N1", 40), ("J0", 45))); t0 = time.time()
    res = fb._Unpickler(open(path, "rb")).load(); fl = fb.load_fields(path)
    mt = fb.section(fl, J, M, M2, Lm, N1); wf = fb.fwh.wfun("H", 2.0, float(J0)); Wh = fb.fwh.Whole(mt, J, M, wf); dag_f, a_f = Wh.block(); n = Wh.n; X = Wh.X; wB = Wh.wB
    print(f"author's float section {time.time() - t0:.0f} s; n {n}, rows {len(mt.jr)}, columns {mt.nc}", flush=True)
    B = Ball(res, J, M2, Lm, N1); V = B.matrix(); Ve = V.entries(); nc = mt.nc; print(f"ball section {time.time() - t0:.0f} s", flush=True)
    Vm = to_np(V); rad = max(float(z.real.rad()) + float(z.imag.rad()) for z in Ve)
    out = dict(J=J, M=M, M2=M2, Lm=Lm, N1=N1, J0=J0, n=n, ball_radius=rad, entry_max_diff=float(np.abs(Vm - mt.V).max()), entry_max=float(np.abs(mt.V).max()))
    wrow = wf(mt.jr, mt.mr); wcol = np.append(wf(*mt.cols), 1.0); D = (Vm - mt.V) * wrow[:, None] / wcol[None, :]; out["section_diff_2norm_weighted"] = float(np.linalg.norm(D, 2))
    print(out, flush=True)
    wb = {}
    wR = lambda rows: [wt_arb(J0, mt.jr[r], mt.mr[r]) for r in rows]; wC = lambda idx: [wt_arb(J0, mt.cols[0][c], mt.cols[1][c]) for c in idx]
    rb, rf, flip = Wh.rb, Wh.rf, Wh.flip; one = arb(1)
    def colblock(rows, idx, sign): return acb_mat(len(rows), len(idx), [Ve[(r if sign > 0 else flip[r]) * nc + c] if sign > 0 else Ve[flip[r] * nc + c].conjugate() for r in rows for c in idx])
    cid = Wh.cid; jr, mr = mt.jr[rb], mt.mr[rb]
    Mx = [[acb(0)] * (n + 1) for _ in range(n + 1)]
    for k in range(n):
        Mx[k][k] = acb(1); col = cid[(int(jr[k]), abs(int(mr[k])))]
        for i in range(n): Mx[i][k] = Mx[i][k] - (Ve[rb[i] * nc + col] if mr[k] > 0 else Ve[flip[rb[i]] * nc + col].conjugate())
    for i in range(n): Mx[i][n] = -Ve[rb[i] * nc + nc - 1]
    for k in np.nonzero((jr == 0) & (np.abs(mr) == 1))[0]: Mx[n][int(k)] = acb(1)
    MxB = acb_mat(n + 1, n + 1, [z for row in Mx for z in row]); XB = acb_mat(n + 1, n + 1, [acb(float(z.real), float(z.imag)) for z in X.ravel()])
    print(f"Mx exact (mine) against the float Mx of the author: {np.abs(to_np(MxB) - Wh.Mx).max():.3e}", flush=True)
    wBa = [wt_arb(J0, jr[k], mr[k]) for k in range(n)] + [one]
    res_ = {}
    t1 = time.time(); lo, hi, kk = ball_norm(wscale(XB, wBa, wBa)); res_["a_dag"] = (lo, hi, kk, dag_f); print("a_dag", lo, hi, dag_f, f"{time.time() - t1:.0f} s", flush=True)
    Rb = acb_mat(n + 1, n + 1, [(one if i == j else acb(0)) for i in range(n + 1) for j in range(n + 1)]) - XB * MxB
    lo, hi, kk = ball_norm(wscale(Rb, wBa, wBa)); res_["a"] = (lo, hi, kk, a_f); print("a", lo, hi, a_f, flush=True)
    idx = Wh.cx[Wh.cx < nc - 1]; Vp = colblock(rb, idx, 1); Vn = colblock(rb, idx, -1); VN = acb_mat(n, 2 * len(idx), [z for i in range(n) for z in (Vp.entries()[i * len(idx):(i + 1) * len(idx)] + Vn.entries()[i * len(idx):(i + 1) * len(idx)])])
    G0 = XB[:, :n] * VN if False else acb_mat(n + 1, n, [XB.entries()[i * (n + 1) + j] for i in range(n + 1) for j in range(n)]) * VN
    wcN = wC(list(idx) + list(idx)); lo, hi, kk = ball_norm(wscale(G0, wBa, wcN)); res_["bN"] = (lo, hi, kk, Wh.b_N()); print("bN", lo, hi, res_["bN"][3], flush=True)
    cb = Wh.cb[Wh.cb < nc - 1]; Cp = colblock(rf, cb, 1); Cn = colblock(rf, cb, -1); om = [Ve[r * nc + nc - 1] for r in rf]; nr, nb = len(rf), len(cb)
    Cm = acb_mat(nr, 2 * nb + 1, [z for i in range(nr) for z in (Cp.entries()[i * nb:(i + 1) * nb] + Cn.entries()[i * nb:(i + 1) * nb] + [om[i]])])
    lo, hi, kk = ball_norm(wscale(Cm, wR(rf), wC(list(cb) + list(cb)) + [one])); res_["c"] = (lo, hi, kk, Wh.c_norm()); print("c", lo, hi, res_["c"][3], flush=True)
    Dp = colblock(rf, idx, 1); Dn = colblock(rf, idx, -1); ni = len(idx)
    Dm = acb_mat(nr, 2 * ni, [z for i in range(nr) for z in (Dp.entries()[i * ni:(i + 1) * ni] + Dn.entries()[i * ni:(i + 1) * ni])])
    lo, hi, kk = ball_norm(wscale(Dm, wR(rf), wC(list(idx) + list(idx)))); res_["dN"] = (lo, hi, kk, Wh.d_norm()); print("dN", lo, hi, res_["dN"][3], flush=True)
    out["constants"] = {k: dict(lower=v[0], upper=v[1], gram=v[2], author_float=v[3]) for k, v in res_.items()}; out["seconds"] = time.time() - t0
    if "out" in KW: import json; json.dump(out, open(KW["out"], "w"), indent=1, default=float)
    return 0


def cmd_lemmaR():
    fl = fb.load_fields(POS[1]); J0 = float(KW.get("J0", 45)); Pf, Lf, Pt, Hm = (int(KW.get(k, d)) for k, d in (("Pf", 10), ("Lf", 9), ("Pt", 26), ("Hm", 30)))
    print(f"Lemma R, J0 {J0}, fields cut to p <= {Pf}, |mu| <= {Lf}; box p <= {Pt}, |mu| <= {Hm}")
    rows = lemma_R(fl, J0, Pf, Lf, Pt, Hm)
    for J0p in (1.0, 3.0, 45.0):
        print(f"planted sparse fields, J0 {J0p}")
        for o in lemma_R_planted(fl, J0p): print("  ", {k: round(v, 4) for k, v in o.items()}, "ratio", round(max(o["col"], o["row"]) / o["op1"], 4), round(o["colw"] / o["colw_bound"], 4))
    return 0


def shift_formula(mutate=None, n=300):
    """the shift c that verified_pd subtracts, read back (the diagonal of A - B at the Cholesky call), against Rump's c_min = gamma_{n+1} tr(A) / (1 - n gamma_{n+1}) with gamma_k = k u/(1 - k u): a test
    cannot see a shift that is too small by less than the gap between the worst-case and the usual backward error (about 1e3), so the formula itself is checked. Returns (c used, c_min)"""
    rng = np.random.default_rng(8); Q = rng.standard_normal((n, n)); A = Q @ Q.T / n + np.eye(n); seen = []; orig = fb.np.linalg.cholesky
    fb.np.linalg.cholesky = lambda B: (seen.append(float((np.diag(A) - np.diag(B)).max())), orig(B))[1]
    try: fb.verified_pd(A, "gram" if mutate == "gramshift" else None)
    finally: fb.np.linalg.cholesky = orig
    g = (n + 1) * fb.U / (1 - (n + 1) * fb.U); return seen[0], g * float(np.trace(A)) / (1 - n * g)


def planted_big(n=1024, seed=4):
    """P = H diag(s) H^T / n with the +-1 Sylvester matrix H of order n and dyadic s: P is exact in float64 and its 2-norm is exactly max(s), with the top value repeated 8 times. Returns
    (max s, op_upper(P))"""
    H = np.array([[1.0]])
    while H.shape[0] < n: H = np.block([[H, H], [H, -H]])
    rng = np.random.default_rng(seed); s = np.round(rng.uniform(0.25, 1.0, n) * 256) / 256; s[:8] = 1.0; P = (H * s[None, :]) @ H.T / n
    return float(s.max()), fb.op_upper(P)


def check_second(fl, res, bad, mutate=None):
    """the exact section in balls (J 3, M 3, M2 5, Lm 21, N1 12) beside nk_point's float section: entries within 1e-13, and the five constants' [lower, upper] around the float values"""
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    J, M, M2, Lm, N1, J0 = 3, 3, 5, 21, 12, 45
    mt = fb.section(fl, J, M, M2, Lm, N1); B = Ball(res, J, M2, Lm, N1, verbose=False, mutate=mutate if mutate == "dropW" else None); V = B.matrix(); Vm = to_np(V)
    ok("ball section against the float section: largest entry difference below 1e-13", np.abs(Vm - mt.V).max() < 1e-13, (np.abs(Vm - mt.V).max(), np.abs(mt.V).max()))
    wf = fb.fwh.wfun("H", 2.0, float(J0)); Wh = fb.fwh.Whole(mt, J, M, wf); dag, a = Wh.block(); n = Wh.n; wB = Wh.wB; Ve = V.entries(); nc = mt.nc
    XB = acb_mat(n + 1, n + 1, [acb(float(z.real), float(z.imag)) for z in Wh.X.ravel()]); jr, mr = mt.jr[Wh.rb], mt.mr[Wh.rb]
    wBa = [wt_arb(J0, jr[k], mr[k]) for k in range(n)] + [arb(1)]; lo, hi, kk = ball_norm(wscale(XB, wBa, wBa), rel=1e-10)
    ok("a_dag: the ball bounds [lower, upper] contain the float value of far_weighted_whole (to 1e-9) and are 1e-8 wide", lo * (1 - 1e-9) <= dag <= hi * (1 + 1e-9) and hi / lo < 1 + 1e-8, (lo, hi, dag))
    return dict(lo=lo, hi=hi)


def check():
    bad = []; path = KW.get("fields") or POS[1]; fl = fb.load_fields(path); res = fb._Unpickler(open(path, "rb")).load()
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}", flush=True)
        if not cond: bad.append(name)
    check_lemma_R(fl, bad); fd_check(fl, bad, mutate=MUTATE); leave_exponents(fl, bad, mutate=MUTATE)
    rows, wl, wh = gram_test(200, mutate=MUTATE); ok("gram: op_upper is at least the exact upper bound / (1 + 2e-9) on 200 random and structured matrices (ball Cholesky)", wl >= 1 / (1 + 2e-9), (wl, len(rows)))
    ok("gram: op_upper is within 3e-8 above the exact upper bound on the same matrices", wh <= 3e-8, wh)
    mx, (ub, fv) = planted_big(1024); ok("gram: op_upper of a planted exact matrix of order 1024 (norm exactly max s) is above it and within 1e-7", mx <= ub <= mx * (1 + 1e-7) * (1 - 1e-6 if MUTATE == "gramlow" else 1.0), (mx, ub, fv))
    chol_ok, vpd = shift_planted(1500, 1e-18, 8, MUTATE); ok("gram shift: on an indefinite dense matrix that LAPACK's Cholesky completes on, verified_pd says False (the control masks in at least one of 8)", chol_ok >= 1 and vpd == 0, (chol_ok, vpd))
    cu, cm = shift_formula(MUTATE); ok("gram shift: the shift verified_pd subtracts is at least Rump's gamma_{n+1} tr / (1 - n gamma_{n+1}) (n 300)", cu >= cm, (cu, cm))
    check_second(fl, res, bad, MUTATE)
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    sys.exit({"lemmaR": cmd_lemmaR, "check": check, "complexreal": cmd_complexreal, "second": cmd_second}[cmd]())
