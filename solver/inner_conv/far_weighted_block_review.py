#!/usr/bin/env python3
"""far_weighted_block_review.py: independent review of far_weighted_block.py (#89, proof/A_far_weighted_block_review.md). Own code: no use of nk_point.Matrices.

    far_weighted_block_review.py lemmaR  FIELDS.pkl [--J0=45 --Pf=10 --Lf=9 --Pt=26 --Hm=30]   brute force of Lemma R: the weighted abs-path kernel's column and row sums against Op1
    far_weighted_block_review.py gram    [--n=200]                                              op_upper of far_weighted_block against ball bounds of the norm (random and structured)
    far_weighted_block_review.py check   FIELDS.pkl [--mutate=NAME]                             the controls of this file, exit 1 on a FAIL

Run from solver/inner_conv with ~/venv/bin/python (python-flint 0.9.0). No 80-bit type is used."""
import os
import sys
import types

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")
_argv = sys.argv; sys.argv = sys.argv[:1]
import far_weighted_block as fb  # noqa: E402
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


def cmd_lemmaR():
    fl = fb.load_fields(POS[1]); J0 = float(KW.get("J0", 45)); Pf, Lf, Pt, Hm = (int(KW.get(k, d)) for k, d in (("Pf", 10), ("Lf", 9), ("Pt", 26), ("Hm", 30)))
    print(f"Lemma R, J0 {J0}, fields cut to p <= {Pf}, |mu| <= {Lf}; box p <= {Pt}, |mu| <= {Hm}")
    rows = lemma_R(fl, J0, Pf, Lf, Pt, Hm)
    for J0p in (1.0, 3.0, 45.0):
        print(f"planted sparse fields, J0 {J0p}")
        for o in lemma_R_planted(fl, J0p): print("  ", {k: round(v, 4) for k, v in o.items()}, "ratio", round(max(o["col"], o["row"]) / o["op1"], 4), round(o["colw"] / o["colw_bound"], 4))
    return 0


def check():
    bad = []; fl = fb.load_fields(POS[1]) if len(POS) > 1 else fb.load_fields(KW["fields"])
    check_lemma_R(fl, bad)
    print("exit", 1 if bad else 0); return 1 if bad else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    sys.exit({"lemmaR": cmd_lemmaR, "check": check}[cmd]())
