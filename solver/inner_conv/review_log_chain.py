#!/usr/bin/env python3
"""review_log_chain.py: an independent review of log_chain.py's rows and tables (#1326 review of the radius in pieces; notes/LOW_D_CHAIN_REVIEW.md).

Extends solver/inner_conv/review_log_colloc.py (the first review's program, imported unchanged: its Grid, Chebyshev series, layout of a stored state and `constraint`) and imports log_chain.py /
log_colloc.py only where a command has to build the solver's own objects (`tables`, `resid64`, `elim`) or run it (`solve`).  Needs an 80-bit np.longdouble (x86-64 Linux or Windows; an ARM Mac has 64
bits and the script stops there) and, for `tables`, `resid64`, `elim` and `solve`, multidouble with qd_matmul (export PYTHONPATH=FOLDER) and mpmath.  STATES are the npz of log_chain.py; D12 is
x6_D12_M65_N3x32+64_1.3_0.0414_n1.npz, X7 x7_D14.75_M81_N3x32+64_1.3_0.0674_n1.npz, R6 r6_D9.4_M97_N28+28+28+28+28+42_1.2_0.0141_n1.npz, all in one folder INCHAIN.

    review_log_chain.py tables D12 [--out=CSV] [--tol=1e-45] [--mutate=dd]    the tables of the quad-double residual and the double-double tangent, built in the order that `solve` builds them, against
        mpmath at 120 digits made here (monomial basis, no cache); the largest error of each; exit 1 if a quad-double table is above --tol
        python3 review_log_chain.py tables D12 --out=data/review_log_chain_tables.csv
    review_log_chain.py cut STATE... [--out=CSV] [--tol=1e-8] [--tolj=1e-11] [--tolr=1e-9] [--mutate=jump|dim|harm|period]    pieces: the rows at each shared point, the two that are not imposed,
        the jump of dY/dx and dZ/dx, the residual of every piece off the lattice of angles and at 1e-5 to 1e-2 of a piece from each cut on both sides, the momentum constraint; exit 1 above the tolerances
        python3 review_log_chain.py cut INCHAIN/*.npz MINE/*.npz --out=data/review_log_chain_cut.csv
    review_log_chain.py resid64 STATE [--step] [--out=CSV] [--mutate=entry] [--tol=1e-40]    my residual in mpmath (own tables, own F and g) against the program's quad-double one at the stored state; with
        --step both go through the program's solver, and 1e-40 is planted in six rows to read the gain; exit 1 above --tol (--mutate=entry plants 1e-34 in one of my rows)
        python3 review_log_chain.py resid64 D12 --step --out=data/review_log_chain_resid64_x6.csv
        python3 review_log_chain.py resid64 X7 --step --out=data/review_log_chain_resid64_x7.csv
        python3 review_log_chain.py resid64 R6 --step --out=data/review_log_chain_resid64_r6.csv
        python3 review_log_chain.py resid64 MINE/t_control_D12_M65_N3x32+64_1.3_0.0414_n1.npz --step --out=data/review_log_chain_resid64_control.csv
    review_log_chain.py elim D12 [--out=CSV] [--mutate=hole]    M 17, 3x16+24: the elimination with a planted fault (shift, factor, small system, cut coupling), against the dense step; exit 1 if a fault
        is accepted wrongly, except the two holes found (shift 1e-3 and small system 1e-6, reported as NOT CAUGHT); --mutate=hole counts them too
        python3 review_log_chain.py elim D12 --out=data/review_log_chain_elim.csv
    review_log_chain.py values --states=INCHAIN --ser=SERIES --mine=MINE [--out=CSV]    periods against the RT table and the series (SERIES: the .txt.gz series states of the raw folders)
        python3 review_log_chain.py values --states=INCHAIN --ser=SERIES --mine=MINE --out=data/review_log_chain_values.csv
    review_log_chain.py diffs REF.npz STATE... --out=CSV    the period of each state minus the reference's
        python3 review_log_chain.py diffs D12 MINE/*D12*.npz --out=data/review_log_chain_diffs.csv
    review_log_chain.py runs OUT.csv RECORD.jsonl...    one row for each solve
        python3 review_log_chain.py runs data/review_log_chain_runs.csv INCHAIN/*.jsonl MINE/*.jsonl
    review_log_chain.py faults D12 [--out=CSV]    the planted faults of cut, tables and resid64: each must exit 1, the unmutated command 0
        python3 review_log_chain.py faults D12 --out=data/review_log_chain_faults.csv
    review_log_chain.py solve STATE[,STATE...] D M:N:UEND:U0[:BEND:CUT] ... [--out=PREFIX] [--exacttab] [--perturb=1e-40] [--kscale=1e-3] [--gamscale=1e-3] [--shiftseed=1000 --rankplus=10]
        log_chain.py solve (with --exact --fine) through this program's subclass of its Pieces: --exacttab clears the Chebyshev cache before the quad-double object (75-digit tables); --perturb a random
        relative error in every radial matrix of the quad-double object; --kscale, --gamscale scale the cut matrices k and the map's gam; --shiftseed, --rankplus other random shifts of the elimination

mutations (each makes its command exit 1): tables: dd (one table rounded to double-double); cut: jump (+1e-8 in dY/dx of piece 1), dim (D + 1e-6), harm (Y harmonic 10 + 1e-6 in piece 1 only), period (Delta + 1e-7);
resid64: entry (+1e-34 in one of my rows)"""
import csv
import os
import re
import sys
import time

import mpmath as mp
import numpy as np

import review_log_colloc as rv

if np.finfo(np.longdouble).nmant < 63: sys.exit("review_log_chain.py needs an 80-bit np.longdouble (x86-64); this platform has 64 bits")

LD = np.longdouble


def parts(a):
    """the numbers of a DD or QD array as mpf, summed exactly"""
    p = a.p if hasattr(a, "p") else [a.h, a.l]; p = [np.asarray(v) for v in p]
    return [[mp.fsum(mp.mpf(float(v)) for v in q) for q in zip(*(x.reshape(-1) for x in p))], p[0].shape]


def err(a, ref, rel=True):
    """largest |a - ref| (over the largest |ref|): a is a DD/QD array, ref a list of mpf in the same order"""
    v, sh = parts(a); ref = list(ref); assert len(v) == len(ref), (len(v), len(ref)); big = max(abs(r) for r in ref) or 1
    return float(max(abs(x - r) for x, r in zip(v, ref)) / (big if rel else 1))


def mp_cheb(k):
    """points t_j in [0, 1] (increasing), the derivative matrix, the integral from 0, and the values of the Lagrange basis function at t, from the monomial basis (exact integers, 400 digits)"""
    with mp.workdps(400):
        x = [mp.cos(mp.pi * (k - j) / k) for j in range(k + 1)]; c = [[0] * (k + 2) for _ in range(k + 1)]; c[0][0] = 1
        if k: c[1][1] = 1
        for m in range(1, k): c[m + 1] = [2 * (c[m][p - 1] if p else 0) - c[m - 1][p] for p in range(k + 2)]
        V = mp.matrix(k + 1, k + 1); Vp = mp.matrix(k + 1, k + 1); P = mp.matrix(k + 1, k + 1)
        for j in range(k + 1):
            for m in range(k + 1):
                V[j, m] = mp.polyval(c[m][:m + 1][::-1], x[j]); Vp[j, m] = mp.polyval([p * c[m][p] for p in range(m, 0, -1)], x[j]) if m else 0
                P[j, m] = sum(mp.mpf(c[m][p]) * (x[j] ** (p + 1) - (-1) ** (p + 1)) / (p + 1) for p in range(m + 1))
        Vi = V ** -1; D = 2 * Vp * Vi; I = P * Vi / 2
        return [(q + 1) / 2 for q in x], D, I


def mp_lagrange(t, tj):
    """values of the Lagrange basis on the points tj at t"""
    return [mp.fprod((t - b) / (a - b) for b in tj if b != a) for a in tj]


def mp_tables(D, M, N, uend, u0, bend, cut=None):
    """everything the quad-double residual builds from its constants, in mpmath: the layout, the pieces' matrices, the angle matrices, the radial map and the constants"""
    deg = [int(q.split("x")[-1]) for q in N.split("+") for _ in range(int(q.split("x")[0]) if "x" in q else 1)]; cut = cut or "0.4"; r = {}
    u0 = mp.mpf(u0); uend = mp.mpf(uend); S = mp.log1p(uend / u0); b = mp.log1p(mp.mpf(cut) / u0) / S; q = len(deg) - 1
    br = [b * i / q for i in range(q)] + [b, mp.mpf(1)] if q else [mp.mpf(0), mp.mpf(1)]; x = [mp.mpf(0)]; loc = []; pc = {}
    for n, (k, a, c) in enumerate(zip(deg, br, br[1:])):
        if k not in pc: pc[k] = mp_cheb(k)
        t, Dt, I = pc[k]; o = len(x) - 1; x += [a + (c - a) * v for v in t[1:]]; loc.append((o, k, a, c, t, Dt, I))
    u = [u0 * mp.expm1(S * v) for v in x]; r["u"] = u; r["loc"] = []
    for o, k, a, c, t, Dt, I in loc:
        w = c - a; f = [1 / (S * w * (u[o + i] + u0)) for i in range(k + 1)]
        r["loc"].append(([[u[o + i] * f[i] * Dt[i, j] for j in range(k + 1)] for i in range(k + 1)], [[f[i] * Dt[i, j] for j in range(k + 1)] for i in range(k + 1)], [[I[i, j] * w * S * (u[o + j] + u0) / 2 for j in range(k + 1)] for i in range(k + 1)]))
    n = mp.mpf(D) - 2; r["e"] = 1 / n; r["e1"] = 1 / (n - 1); r["nd"] = n; G = 2 * M; K = (M + 1) // 2
    ang = lambda mu, g: [[(mp.cos(m * g * mp.pi / G), -mp.sin(m * g * mp.pi / G)) for m in mu][i // 2][i % 2] for i in range(2 * len(mu))]
    odd = [2 * k + 1 for k in range(K)]; ev = [2 * k for k in range(K + 1)]
    r["B"] = [[(mp.cos(m * g * mp.pi / G) if j == 0 else -mp.sin(m * g * mp.pi / G)) for m in odd for j in (0, 1)] for g in range(G)]
    r["Bt"] = [[(-m * mp.sin(m * g * mp.pi / G) if j == 0 else -m * mp.cos(m * g * mp.pi / G)) for m in odd for j in (0, 1)] for g in range(G)]
    cols = [i for i, (m, j) in enumerate((m, j) for m in ev for j in (0, 1)) if not (m == 0 and j == 1)]
    Ce = [[(mp.cos(m * g * mp.pi / G) if j == 0 else -mp.sin(m * g * mp.pi / G)) for m in ev for j in (0, 1)] for g in range(G)]; Cd = [[(-m * mp.sin(m * g * mp.pi / G) if j == 0 else -m * mp.cos(m * g * mp.pi / G)) for m in ev for j in (0, 1)] for g in range(G)]
    r["C"] = [[row[i] for i in cols] for row in Ce]; r["Ct"] = [[row[i] for i in cols] for row in Cd]
    r["P"] = [[r["B"][g][i] * 2 / G for g in range(G)] for i in range(2 * K)]; r["PC"] = [[r["C"][g][i] * 2 / G * (mp.mpf(1) / 2 if i == 0 else 1) for g in range(G)] for i in range(len(cols))]
    r["FC"] = [[mp.cos(2 * k * g * mp.pi / G) / G for g in range(G)] for k in range(2 * K)]; r["FS"] = [[mp.sin(2 * k * g * mp.pi / G) / G for g in range(G)] for k in range(2 * K)]
    xs = [v if v >= 0 else v for v in x]; bn = bend; bb = mp.mpf(bn[1:] if bn[0] in "mn" else bn)
    def beta(U): d = 1 + U / bb; t = (1 - U) / d; return 1 - t * t
    def beta2(U): return 8 * U ** 2 * (U - 1) / (1 + U) ** 3
    r["beta"] = [beta(U) for U in u]; r["beta2"] = [beta2(U) for U in u]
    r["dbeta"] = [U * mp.diff(beta, U) for U in u]; r["dbeta2"] = [U * mp.diff(beta2, U) for U in u]
    o, k, a, c, t, Dt, I = loc[-1]; xc = 2 * (mp.log1p(1 / u0) / S - a) / (c - a) - 1; tc = (xc + 1) / 2; lag = mp_lagrange(tc, t); r["at1"] = [mp.mpf(0)] * o + lag
    return r


def flat(m): return [v for row in m for v in row]


def tables(path, kw):
    """build the objects the way log_colloc.one does (double-double first, then the quad-double one, the Chebyshev matrices cached by the first), then compare"""
    import log_chain as lch, log_colloc as lc
    q = np.load(path); D, M, N, ue, u0, bend, cut = str(q["D"]), int(q["M"]), str(q["degrees"]), str(q["uend"]), str(q["u0"]), str(q["bend"]), str(q["cut"]); mut = kw.get("mutate")
    s = lch.Pieces(D, M, N, ue, u0, bend, cut=cut); x = lc.start(s, path); dps_dd = mp.mp.dps; f = lch.Pieces(D, M, N, ue, u0, bend, cut=cut, num=lc.qd); dps_qd = mp.mp.dps; s.join(x)
    first = lc.cheb(s.deg[0]); mp.mp.dps = 120; ref = mp_tables(D, M, N, ue, u0, bend, cut); rows = []
    def add(name, kind, arr, refv, floor):
        e = err(arr, refv); rows.append((name, kind, e, floor)); print(f"  {name:28s} {kind:3s} {e:9.2e}", flush=True)
    if mut == "dd": f.loc[-1][2].p[2][3, 5] += 0; f.loc[-1][2].p[2][...] = 0; f.loc[-1][2].p[3][...] = 0
    print(f"mp.dps while the double-double object was built {dps_dd}, quad-double {dps_qd}; cheb({s.deg[0]}) was cached at {len(str(first[0][1]).split('.')[-1])} digits"); loc = ref["loc"]
    for kind, o in (("qd", f), ("dd", s)):
        add("u (points)", kind, o.u, ref["u"], 0)
        for n, (p, r) in enumerate(zip(o.loc, loc)):
            for nm, a, rr in (("U d/dU", p[2], r[0]), ("d/dU", p[3], r[1]), ("half integral", p[4], r[2])): add(f"piece {n} {nm}", kind, a, flat(rr), 0)
        for nm in ("B", "Bt", "C", "Ct", "P", "PC", "FC", "FS"): add(nm, kind, getattr(o, nm), flat(ref[nm]), 0)
        for nm, attr in (("e", "e"), ("e1", "e1"), ("n", "nd")): add(nm, kind, getattr(o, attr), [ref[nm if nm != "n" else "nd"]], 0)
        for nm in ("beta", "dbeta", "beta2", "dbeta2"): add(nm, kind, getattr(o, nm), ref[nm], 0)
        add("at1", kind, o.at1, ref["at1"], 0)
    t0 = time.time(); y, z, l, w = s.unpack(x); h = mp.mpf(0)
    kk = [lc.DD(v.h, v.l) for v in s.k]; mp.mp.dps = 120; K = (M + 1) // 2; G = 2 * M; y_, z_, l_ = (parts(v)[0] for v in (y, z, l)); lm = parts(l)[0]
    for n, kn in enumerate(kk):
        o = s.loc[n + 1][0]; Pm = ref["P"]; Bm = ref["B"]; lam = [mp.fsum(ref["C"][g][i] * lm[i] for i in range(len(lm))) for g in range(G)]; h0 = mp.exp(lm[0]); a0 = 1 - ref["beta"][o]; a1 = [ref["beta"][o] + ref["beta2"][o] * mp.fsum(ref["C"][g][i] * float(s.gam[i]) for i in range(len(lm))) for g in range(G)]
        uu = [(h0 * a0 + mp.exp(lam[g]) * a1[g]) * ref["u"][o] for g in range(G)]
        kref = [[mp.fsum(Pm[i][g] * mp.sqrt(ref["e"] * uu[g]) * Bm[g][j] for g in range(G)) for j in range(2 * K)] for i in range(2 * K)]
        add(f"k at cut {n}", "dd", kn, flat(kref), 0)
    print(f"{time.time() - t0:.0f} s for k")
    w = csv.writer(open(kw["out"], "w")) if "out" in kw else None
    if w: w.writerow(["state", "table", "kind", "largest_relative_error"]); [w.writerow([os.path.basename(path), a, b, f"{c:.3e}"]) for a, b, c, _ in rows]
    bad = [r for r in rows if r[1] == "qd" and r[2] > float(kw.get("tol", "1e-45"))]
    print(f"{'FAIL' if bad else 'ok  '} {len(bad)} quad-double tables above {kw.get('tol', '1e-45')}: " + ", ".join(f"{r[0]} {r[2]:.1e}" for r in bad[:8])); return 1 if bad else 0


def barw(z):
    """barycentric weights of the nodes z (longdouble), up to a common factor"""
    d = z[:, None] - z[None, :]; np.fill_diagonal(d, 1); sg = np.prod(np.sign(d), 1); l = -np.log(np.abs(d)).sum(1); return sg * np.exp(l - l.max())


def dnodes(z, w):
    """the differentiation matrix of the polynomial through the nodes z"""
    d = z[:, None] - z[None, :]; np.fill_diagonal(d, 1); D = (w[None, :] / w[:, None]) / d; np.fill_diagonal(D, 0); np.fill_diagonal(D, -D.sum(1)); return D


def bary(z, w, V, x):
    """the polynomial with values V[line, node] at the nodes z, at the points x (second barycentric formula)"""
    d = x[:, None] - z[None, :]; hit = d == 0; d[hit] = 1; c = w[None, :] / d; r = (V @ c.T) / c.sum(1)[None, :]
    for i, j in zip(*np.nonzero(hit)): r[:, i] = V[:, j]
    return r


def pload(path):
    """a stored state of log_chain.py: the pieces' degrees, the values at the points of each (shared points once), as review_log_colloc.load"""
    q = np.load(path); x = np.asarray(q["h"], LD) + np.asarray(q["l"], LD); deg = [int(v.split("x")[-1]) for v in str(q["degrees"]).split("+") for _ in range(int(v.split("x")[0]) if "x" in v else 1)]
    M, N = int(q["M"]), sum(deg); K = (M + 1) // 2; L = 2 * K + 1; nf = 2 * K * (N + 1); assert len(x) == 2 * nf + L + 1 and N == int(q["N"])
    gam = np.asarray(q["gam"], LD); return dict(D=str(q["D"]), M=M, N=N, K=K, L=L, uend=str(q["uend"]), u0=str(q["u0"]), bend=str(q["bend"]), cut=str(q["cut"]), deg=deg, y=x[:nf].reshape(2 * K, N + 1), z=x[nf:2 * nf].reshape(2 * K, N + 1),
                lc=x[2 * nf:2 * nf + L], w=x[-1], gam=np.concatenate([gam, np.zeros(L - len(gam), LD)]))


class PGrid(rv.Grid):
    """review_log_colloc.Grid with the radius in pieces: each piece has its own Chebyshev series of Y and Z (values at its points), its own Gauss-Legendre points (1.8 times its degree), and E and c
    are solved piece by piece from the center (F by collocation at the piece's Gauss points with the value at its start given, g by Legendre series) so that nothing of the program's
    elimination is used.  Points are listed with the piece whose series is read there, so that a cut is evaluated from each side.  mutate: jump (dY/dx of piece 1 + 1e-8), dim (D + 1e-6),
    harm (Y harmonic 10 + 1e-6 in piece 1 only), period (Delta + 1e-7)"""

    def __init__(s, st, mutate=None, rN=1.8, rG=2.2, around=(1e-5, 1e-4, 1e-3, 1e-2)):
        s.st = st; M, K = st["M"], st["K"]; s.mut = mutate or ""; n = LD(st["D"]) + (LD("1e-6") if s.mut == "dim" else 0) - 2; s.e = 1 / n; s.e1 = 1 / (n - 1); s.n = n; s.u0 = LD(st["u0"]); s.S = np.log1p(LD(st["uend"]) / s.u0)
        s.w = st["w"] if s.mut != "period" else 2 * rv.PI / (2 * rv.PI / st["w"] + LD("1e-7")); s.G = 2 * M; s.Gp = int(np.ceil(rG * s.G)) | 1; s.th = (np.arange(s.Gp, dtype=LD) + LD("0.5")) * rv.PI / s.Gp
        deg = st["deg"]; q = len(deg) - 1; b = np.log1p(LD(st["cut"]) / s.u0) / s.S; s.br = np.array([b * i / q for i in range(q)] + [b, LD(1)], LD) if q else np.array([LD(0), LD(1)]); s.deg = deg; s.off = np.r_[0, np.cumsum(deg)[:-1]]
        y, z = st["y"].copy(), st["z"].copy()
        if s.mut == "harm": o, k = s.off[1], deg[1]; y[10, o + 1:o + k] += LD("1e-6")
        s.ay = [rv.cheb_coef(y[:, o:o + k + 1]) for o, k in zip(s.off, deg)]; s.az = [rv.cheb_coef(z[:, o:o + k + 1]) for o, k in zip(s.off, deg)]
        s.gn = [int(np.ceil(rN * k)) + 3 for k in deg]; s.gt, s.gwt, s.gx = [], [], []
        for n_, (a, c) in enumerate(zip(s.br, s.br[1:])): t, om = rv.leg(s.gn[n_]); s.gt.append(t); s.gwt.append(om); s.gx.append(a + (c - a) * (t + 1) / 2)
        s.x = np.concatenate(s.gx); s.Np = len(s.x); s.og = np.r_[0, np.cumsum(s.gn)]; s.xc = np.log1p(1 / s.u0) / s.S; s.xe = LD(1); piece = lambda x: min(int(np.searchsorted(s.br, x, side="right")) - 1, len(deg) - 1)
        pts = list(s.x); pp = [n_ for n_, v in enumerate(s.gx) for _ in v]
        for x in (s.xc, s.xe): pts.append(x); pp.append(piece(x))
        s.cutpts = []
        for n_ in range(q):
            c = s.br[n_ + 1]; ln = c - s.br[n_]
            for eps in (0,) + tuple(around): s.cutpts.append((n_, eps, len(pts), len(pts) + 1)); pts += [c - eps * ln, c + eps * ln * (1 if n_ + 1 < len(deg) else 1)]; pp += [n_, n_ + 1]
        g = np.random.default_rng(1); extra = np.sort(g.uniform(0, 1, 40)).astype(LD); pts += list(extra); pp += [piece(x) for x in extra]; s.xx = np.array(pts, LD); s.pp = np.array(pp); s.Gp_ = s.Gp

    def fields(s, xs):
        st = s.st; K = st["K"]; r = {}; Bf, Bd = rv.basis([2 * k + 1 for k in range(K)], s.th); out = {nm: np.zeros((s.Gp, len(xs)), LD) for nm in ("Y", "Yx", "Yt", "Z", "Zx", "Zt")}
        for n_, (a, c) in enumerate(zip(s.br, s.br[1:])):
            sel = np.nonzero(s.pp == n_)[0]; t = 2 * (xs[sel] - a) / (c - a) - 1; Tm, dTm = rv.chebmat(t, s.deg[n_]); sc = 2 / (c - a)
            for nm, A in (("Y", s.ay[n_]), ("Z", s.az[n_])): v, dv = A @ Tm.T, sc * (A @ dTm.T); out[nm][:, sel] = Bf @ v; out[nm + "x"][:, sel] = Bf @ dv; out[nm + "t"][:, sel] = Bd @ v
            if s.mut == "jump" and n_ == 1: out["Yx"][:, sel] += LD("1e-8")
        r.update(out); Cf, Cd = rv.basis(list(range(0, 2 * K + 1, 2)), s.th); idx = np.r_[0, 2:2 * K + 2]; Cf, Cd = Cf[:, idx], Cd[:, idx]; lam = Cf @ st["lc"]; l1t = Cd @ st["lc"]; ga = Cf @ st["gam"]; gt = Cd @ st["gam"]
        h = np.exp(lam)[:, None]; h0 = np.exp(st["lc"][0]); l1t = l1t[:, None]; ga = ga[:, None]; gt = gt[:, None]; U = (s.u0 * np.expm1(s.S * xs))[None, :]; dUdx = s.S * (U + s.u0); beta, db, b2, db2 = rv.sh(st["bend"], U)
        H = h0 + beta * (h - h0) + b2 * ga * h; UHU = db * (h - h0) + db2 * ga * h; Ht = h * ((beta + b2 * ga) * l1t + b2 * gt); D0 = H + UHU
        r.update(U=U + 0 * h, H=H, D0=D0, Ht=Ht, l1t=l1t, h=h, dUdx=dUdx + 0 * h, u=U * H, xs=xs); return r

    def line(s, r):
        """F by collocation piece by piece (the value at the start of the piece given by the piece before), E, and g = 1/2 int E ux dx, c = exp(g)"""
        e, e1, Np = s.e, s.e1, s.Np; u = r["u"]; Q = r["Y"] ** 2 + e * u * r["Z"] ** 2; ux = r["D0"] * r["dUdx"]; m = u / ux; a = 1 + 2 * e1 + e1 * u * Q / 2; nx = len(s.xx)
        F, Fx, g, gx = (np.zeros((s.Gp, nx), LD) for _ in range(4)); cur = None; g0 = np.zeros(s.Gp, LD)
        for n_ in range(len(s.deg)):
            cols = slice(s.og[n_], s.og[n_ + 1]); xg = s.gx[n_]; z = xg if n_ == 0 else np.r_[s.br[n_], xg]; w = barw(z); Dm = dnodes(z, w); Dg, Ds = (Dm, None) if n_ == 0 else (Dm[1:, 1:], Dm[1:, 0]); Fg = np.empty((s.Gp, len(xg)), LD)
            for j in range(s.Gp):
                A = 2 * e1 * m[j, cols][:, None] * Dg + np.diag(a[j, cols]); rhs = Q[j, cols] / 2
                if n_: rhs = rhs - 2 * e1 * m[j, cols] * Ds * cur[j]
                lu = rv._lu(A.astype(float)); x = rv._solve(lu, rhs.astype(float)).astype(LD)
                for _ in range(5): x = x + rv._solve(lu, (rhs - A @ x).astype(float)).astype(LD)
                Fg[j] = x
            vals = Fg if n_ == 0 else np.hstack([cur[:, None], Fg]); sel = np.nonzero(s.pp == n_)[0]; F[:, sel] = bary(z, w, vals, s.xx[sel]); Fx[:, sel] = bary(z, w, vals @ Dm.T, s.xx[sel])
            cur = bary(z, w, vals, np.array([s.br[n_ + 1]]))[:, 0]; a_, c_ = s.br[n_], s.br[n_ + 1]; ln = (c_ - a_) / 2; Fn = F[:, cols]; En = Fn / (1 - e1 * u[:, cols] * Fn); f = 0.5 * En * ux[:, cols]
            Pn, _ = rv.legmat(s.gt[n_], s.gn[n_]); coefm = ((2 * np.arange(s.gn[n_]) + 1) / LD(2))[:, None] * (Pn * s.gwt[n_][:, None]).T; cg = f @ coefm.T
            tp = 2 * (s.xx[sel] - a_) / (c_ - a_) - 1; Pe, _ = rv.legmat(tp, s.gn[n_] + 1); I = np.empty((len(tp), s.gn[n_]), LD); I[:, 0] = tp + 1; I[:, 1:] = (Pe[:, 2:s.gn[n_] + 1] - Pe[:, :s.gn[n_] - 1]) / (2 * np.arange(1, s.gn[n_]) + 1)
            g[:, sel] = g0[:, None] + ln * (cg @ I.T); gx[:, sel] = cg @ Pe[:, :s.gn[n_]].T; Pt, _ = rv.legmat(np.array([LD(1)]), s.gn[n_] + 1); g0 = g0 + ln * (cg @ (np.r_[LD(2), (Pt[0, 2:s.gn[n_] + 1] - Pt[0, :s.gn[n_] - 1]) / (2 * np.arange(1, s.gn[n_]) + 1)]))
        d = 1 - e1 * u * F; E = F / d; Ex = (Fx + e1 * ux * F * F) / (d * d); return dict(F=F, Fx=Fx, E=E, Ex=Ex, g=g, gx=gx, c=np.exp(g), Q=Q)


def cut(paths, kw):
    """steps 2 and 3: the conditions at each shared point and the residual in every piece"""
    out = []; bad = 0; tol = float(kw.get("tol", "1e-8")); rows = [["state", "where", "quantity", "max_abs", "note"]]
    for path in paths:
        st = pload(path); name = os.path.basename(path)[:-4]; t0 = time.time(); g = PGrid(st, mutate=kw.get("mutate")); res = g.residual(); r, q = g.r, g.q; U = r["U"][0].astype(float); M = st["M"]
        print(f"{name}: {len(st['deg'])} pieces {st['deg']}, Gp {g.Gp}, Gauss points {g.Np}, {time.time() - t0:.0f} s")
        k = np.sqrt(g.e * r["u"]); both = {}
        for n_, eps, iL, iR in g.cutpts:
            r1L, r2L, r1R, r2R = res["r1"][:, iL], res["r2"][:, iL], res["r1"][:, iR], res["r2"][:, iR]; kk = k[:, iL]
            v = dict(slow_inner=r1L + kk * r2L, fast_inner=r1L - kk * r2L, slow_outer=r1R + kk * r2R, fast_outer=r1R - kk * r2R)
            for nm, a in v.items(): rows.append([name, f"cut {n_} eps {eps:g}", nm, f"{float(np.abs(a).max()):.3e}", "imposed" if nm in ("slow_outer", "fast_inner") else "not imposed"])
            if eps == 0:
                for nm in ("Y", "Z"): j = float(np.abs(r[nm + "x"][:, iR] - r[nm + "x"][:, iL]).max()); rows.append([name, f"cut {n_}", f"jump of d{nm}/dx", f"{j:.3e}", "radial derivative, own series both sides"])
                both[n_] = max(float(np.abs(v["slow_inner"]).max()), float(np.abs(v["fast_outer"]).max()))
            print(f"  cut {n_} eps {eps:<6g} U {U[iL]:.4f}: imposed slow_outer {np.abs(v['slow_outer']).max():.1e} fast_inner {np.abs(v['fast_inner']).max():.1e}; not imposed slow_inner {np.abs(v['slow_inner']).max():.1e} fast_outer {np.abs(v['fast_outer']).max():.1e}")
        jmp = max(float(np.abs(r[nm + "x"][:, iR] - r[nm + "x"][:, iL]).max()) for n_, eps, iL, iR in g.cutpts if eps == 0 for nm in ("Y", "Z")) if False else max([float(np.abs(r[nm + "x"][:, iR] - r[nm + "x"][:, iL]).max()) for n_, eps, iL, iR in g.cutpts if eps == 0 for nm in ("Y", "Z")] or [0.0]); worst = max(both.values()) if both else 0
        ok = jmp < float(kw.get("tolj", "1e-11")) and worst < tol; bad += not ok; print(f"{'ok  ' if ok else 'FAIL'} {name}: the two rows that are not imposed, largest at a cut {worst:.2e} (tolerance {tol:g}); largest jump of dY/dx, dZ/dx {jmp:.1e} (tolerance {kw.get('tolj', '1e-11')})")
        inband = 0.0
        for n_ in range(len(st["deg"])):
            for k_ in ("r1", "r2", "r3", "r4"):
                sel = np.nonzero((g.pp == n_) & (np.arange(len(g.xx)) < g.Np))[0]; v = np.abs(res[k_][:, sel]).astype(float)
                if k_ in ("r1", "r2"): mm, amp = rv.split_harmonics(res[k_][:, sel], g.th, M); a = amp[mm <= M]; b = amp[mm > M]; rows.append([name, f"piece {n_}", k_ + " in band", f"{a.max():.3e}", ""]); inband = max(inband, float(a.max())); rows.append([name, f"piece {n_}", k_ + " above M", f"{b.max():.3e}", ""])
                rows.append([name, f"piece {n_}", k_ + " total", f"{v.max():.3e}", f"U {U[sel[0]]:.3f}..{U[sel[-1]]:.3f}"]); inband = max(inband, float(v.max()) if k_ in ("r3", "r4") else 0)
            print(f"  piece {n_}: U {U[g.pp == n_].min():.3f}..{U[g.pp == n_].max():.3f}  r1 {max(r[0] for r in [[float(np.abs(res['r1'][:, (g.pp == n_) & (np.arange(len(g.xx)) < g.Np)]).max())]]):.1e} r2 {float(np.abs(res['r2'][:, (g.pp == n_) & (np.arange(len(g.xx)) < g.Np)]).max()):.1e} r3 {float(np.abs(res['r3'][:, (g.pp == n_) & (np.arange(len(g.xx)) < g.Np)]).max()):.1e} r4 {float(np.abs(res['r4'][:, (g.pp == n_) & (np.arange(len(g.xx)) < g.Np)]).max()):.1e}")
        cone = float(np.abs(res["r5"]).max()); rows.append([name, "cone", "r5", f"{cone:.3e}", ""]); print(f"  cone row r5 {cone:.1e}"); okr = inband < float(kw.get("tolr", "1e-9")); bad += not okr
        print(f"{'ok  ' if okr else 'FAIL'} {name}: largest residual of r1, r2 in the band of harmonics up to M and of r3, r4 over every piece {inband:.2e} (tolerance {kw.get('tolr', '1e-9')})"); rows.append([name, "all pieces", "in-band residual", f"{inband:.3e}", ""])
        K, sz, _ = rv.constraint(g); K = np.abs(K).astype(float)
        for n_ in range(len(st["deg"])): c = (g.pp[:g.Np] == n_); rows.append([name, f"piece {n_}", "momentum constraint", f"{K[:, c].max():.3e}", f"terms {[f'{float(v):.1e}' for v in sz]}"]); print(f"  piece {n_} momentum constraint {K[:, c].max():.1e}")
    if "out" in kw: csv.writer(open(kw["out"], "w")).writerows(rows)
    return 1 if bad else 0


def mp_resid(path, k_mats, dps=80, lines=None):
    """the residual of log_chain.py's discrete system at the stored state, in mpmath: my own tables (`mp_tables`), my own F by collocation on each piece, g by the piece's integral matrix, the rows of the
    four equations as the docstring of log_colloc.py gives them, projected on the harmonics, mixed at the shared points with the matrices k_mats (the program's, float64: they define the system).
    Returns the vector in the program's layout [first rows (2K x points), second rows, cone rows, phase] as mpf, and the pieces of it"""
    q = np.load(path); D, M, N, ue, u0, bend, cut = str(q["D"]), int(q["M"]), str(q["degrees"]), str(q["uend"]), str(q["u0"]), str(q["bend"]), str(q["cut"]); mp.mp.dps = dps; T = mp_tables(D, M, N, ue, u0, bend, cut); mp.mp.dps = dps
    deg = [int(v.split("x")[-1]) for v in N.split("+") for _ in range(int(v.split("x")[0]) if "x" in v else 1)]; off = [0] + list(np.cumsum(deg)[:-1]); n1 = sum(deg) + 1; K = (M + 1) // 2; G = 2 * M; L = 2 * K + 1
    ob = lambda a: np.array(a, dtype=object); x = np.asarray(q["h"], np.longdouble); xm = [mp.mpf(float(a)) + mp.mpf(float(b)) for a, b in zip(q["h"], q["l"])]; nf = 2 * K * n1
    y = ob(xm[:nf]).reshape(2 * K, n1); z = ob(xm[nf:2 * nf]).reshape(2 * K, n1); l = ob(xm[2 * nf:2 * nf + L]); w = xm[-1]; gam = ob([mp.mpf(float(v)) for v in np.r_[np.asarray(q["gam"]), np.zeros(L - len(q["gam"]))]])
    B, Bt, C, Ct, P, PC = (ob(T[k]) for k in ("B", "Bt", "C", "Ct", "P", "PC")); u0m = mp.mpf(u0); e, e1, nd = T["e"], T["e1"], T["nd"]; ug = ob(T["u"]); ex = lambda a: np.vectorize(mp.exp, otypes=[object])(a)
    beta, dbeta, beta2, dbeta2 = (ob(T[k]) for k in ("beta", "dbeta", "beta2", "dbeta2")); at1 = ob(T["at1"]); loc = [(ob(a), ob(b), ob(c)) for a, b, c in T["loc"]]
    Y, Z = B @ y, B @ z; lam = C @ l; h = ex(lam)[:, None]; h0 = mp.exp(l[0]); ga = (C @ gam)[:, None]; gt = (Ct @ gam)[:, None]; l1t = (Ct @ l)[:, None]
    a0, a1, b0, b1 = 1 - beta, beta + beta2 * ga, -dbeta, dbeta + dbeta2 * ga; H = h0 * a0 + h * a1; rho = 1 / (1 + (h0 * b0 + h * b1) / H); u = H * ug; Q = Y * Y + e * u * Z * Z; tau = h * (a1 * l1t + beta2 * gt) / H
    F = np.zeros(Y.shape, dtype=object); Fl = None
    for n, (o, k) in enumerate(zip(off, deg)):
        a = int(o > 0); d = loc[n][0]; r2 = rho * e1 * 2; co = u * Q * e1 / 2 + (1 + 2 * e1)
        for g in range(G):
            A = np.array([[r2[g, o + i] * d[i, j] for j in range(a, k + 1)] for i in range(a, k + 1)], dtype=object)
            for i in range(k + 1 - a): A[i, i] += co[g, o + a + i]
            b = np.array([Q[g, o + a + i] / 2 - (r2[g, o + a + i] * d[a + i, 0] * F[g, o] if a else 0) for i in range(k + 1 - a)], dtype=object); Af = A.astype(float); xs = np.array([mp.mpf(float(v)) for v in np.linalg.solve(Af, b.astype(float))], dtype=object)
            for _ in range(8):
                res = b - A @ xs; dx = np.linalg.solve(Af, res.astype(float)); xs = xs + np.array([mp.mpf(float(v)) for v in dx], dtype=object)
                if np.abs(dx).max() < 1e-70 * (np.abs(xs.astype(float)).max() + 1e-300): break
            F[g, o + a:o + k + 1] = xs
    A_ = 1 - e1 * u * F; E = F / A_; f_ = E * H / rho; gI = np.zeros(Y.shape, dtype=object)
    for n, (o, k) in enumerate(zip(off, deg)): gI[:, o + 1:o + k + 1] = f_[:, o:o + k + 1] @ loc[n][2][1:].T + gI[:, o:o + 1]
    c = ex(gI); c1 = ex(gI @ at1)[:, None] if False else ex(gI @ at1); xh = ex((C @ l + mp.log(nd)) * mp.mpf("0.5"))
    dY, dZ, dYU, dZU = (np.zeros(Y.shape, dtype=object) for _ in range(4))
    for n, (o, k) in enumerate(zip(off, deg)):
        a = int(o > 0)
        for dst, src, mi in ((dY, Y, 0), (dZ, Z, 0)): dst[:, o + a:o + k + 1] = (src[:, o:o + k + 1] @ loc[n][mi].T)[:, a:]
        dYU[:, o + a:o + k + 1] = 2 * (Y[:, o:o + k + 1] @ loc[n][1].T)[:, a:]
    Bty, Btz = Bt @ y, Bt @ z; lt = tau
    def rows(i, dY0, dZ0, YU):
        W = Z[:, i] + e * (Z[:, i] + rho[:, i] * dZ0 * 2 + u[:, i] * E[:, i] * Z[:, i]); V = YU * rho[:, i] / H[:, i] + E[:, i] * Y[:, i]; yt = Bty[:, i] - lt[:, i] * rho[:, i] * dY0; zt = Btz[:, i] - lt[:, i] * rho[:, i] * dZ0
        return P @ (Y[:, i] + rho[:, i] * dY0 * 2 + w * yt - c[:, i] * W), P @ (Z[:, i] * 2 + rho[:, i] * dZ0 * 2 + w * zt - c[:, i] * V)
    allp = np.arange(n1); a_, b_ = rows(allp, dY, dZ, dYU); a_, b_ = a_.copy(), b_.copy()
    for n, kk in enumerate(k_mats):
        o = off[n + 1]; kmat = ob([[mp.mpf(float(v)) for v in row] for row in kk]); ii = np.array([o]); loc_n = loc[n + 1]
        dy0 = (Y[:, o:o + deg[n + 1] + 1] @ loc_n[0][:1].T)[:, 0]; dz0 = (Z[:, o:o + deg[n + 1] + 1] @ loc_n[0][:1].T)[:, 0]; yu = 2 * (Y[:, o:o + deg[n + 1] + 1] @ loc_n[1][:1].T)[:, 0]
        ao, bo = rows(ii, dy0[:, None], dz0[:, None], yu[:, None]); ai, bi = a_[:, o].copy(), b_[:, o].copy(); a_[:, o] = ao[:, 0] + kmat @ bo[:, 0]; b_[:, o] = ai - kmat @ bi
    cone = PC @ (c1 / xh - 1 + w * l1t[:, 0] * mp.mpf("0.5")); f = list(a_.reshape(-1)) + list(b_.reshape(-1)) + list(cone) + [y[1, 0]]; return f, dict(a=a_, b=b_, cone=cone, n1=n1, K=K, F=F, E=E, c=c, g=gI, rho=rho, H=H, u=u, Q=Q, Y=Y, Z=Z, h=h)


def resid64(path, kw):
    """steps 5: the author's quad-double residual at the stored state against mine (mpmath, own tables), and the step each gives through the author's solver"""
    import log_chain as lch, log_colloc as lc
    q = np.load(path); D, M, N, ue, u0, bend, cut = str(q["D"]), int(q["M"]), str(q["degrees"]), str(q["uend"]), str(q["u0"]), str(q["bend"]), str(q["cut"])
    s = lch.Pieces(D, M, N, ue, u0, bend, cut=cut); x0 = lc.DD(q["h"], q["l"]); fine = lch.Pieces(D, M, N, ue, u0, bend, cut=cut, num=lc.qd); s.bends(q["gam"]); s.join(x0); fine.bends(s.gam); fine.k = [lc.quad(v) for v in s.k]
    t0 = time.time(); f, parts_ = mp_resid(path, [v.h for v in s.k]); print(f"my residual in mpmath: {time.time() - t0:.0f} s, {len(f)} rows", flush=True)
    X = lc.quad(x0); fa = fine.res(X); mine = lc.qd(f); a, b = np.array(parts_["a"].shape), None
    if kw.get("mutate") == "entry": mine.p[0][s.nf + 3] += 1e-34
    size = len(f); nf = s.nf; blocks = {"first rows": slice(0, nf // 2), "second rows": slice(nf // 2, nf), "cone rows": slice(nf, size - 1), "phase": slice(size - 1, size)}; d = mine - fa; rows = [["block", "max_author", "max_mine", "max_difference"]]
    for nm, sl in blocks.items():
        ma, mi, md_ = (float(np.abs(v.p[0][sl]).max()) for v in (fa, mine, d)); rows.append([nm, f"{ma:.3e}", f"{mi:.3e}", f"{md_:.3e}"]); print(f"  {nm:12s} author {ma:.2e}  mine {mi:.2e}  difference {md_:.2e}")
    if "save" in kw: np.savez(kw["save"], mine=np.array(mine.p), author=np.array(fa.p))
    if "step" in kw:
        t0 = time.time(); f0, J = s.res(x0, True); fq, Jq = fine.res(X, True); F = s.factors(J, 2 * s.K + 30, Jq); print(f"factors {time.time() - t0:.0f} s: {F.info}", flush=True); w = float(x0.h[-1]); per = lambda d: -2 * np.pi / w ** 2 * float(d.h[-1])
        da, dm = F.solve(-fq), F.solve(-mine); rows.append(["step", "author's residual", f"{da.max():.3e}", f"period {per(da):+.3e}"]); rows.append(["step", "my residual", f"{dm.max():.3e}", f"period {per(dm):+.3e}"])
        print(f"  step from the author's residual: largest {da.max():.2e}, period {per(da):+.2e}\n  step from my residual:           largest {dm.max():.2e}, period {per(dm):+.2e}\n  the two differ in the period by {per(dm) - per(da):+.2e}  (state by {(dm - da).max():.2e})", flush=True)
        U = np.array([float(v) for v in fine.u.h]); nn = s.N + 1; plants = [("first rows", 0, 10, int(np.abs(U - 1).argmin()), "at the cone"), ("second rows", nf // 2, 10, int(np.abs(U - 1).argmin()), "at the cone"), ("first rows", 0, 10, int(np.abs(U - 0.4).argmin()), "at the last cut"), ("first rows", 0, 10, int(np.abs(U - 0.05).argmin()), "at the first cut"), ("first rows", 0, 10, 1, "next to the center"), ("cone rows", nf, 10, 0, "cone equation, harmonic 10")]
        for nm, base, hh, pt, where in plants:
            unit = lc.QD(np.zeros(size)); idx = base + (hh * nn + pt if nm != "cone rows" else hh); unit.p[0][idx] = 1e-40; dp = F.solve(-(fq + unit)) - da; rows.append(["gain", f"{nm} harmonic {hh} point {pt} {where}", f"{per(dp) / 1e-40:+.3e}", "period per unit residual"]); print(f"  1e-40 in {nm}, harmonic {hh}, point {pt} (U {U[pt] if nm != 'cone rows' else 1:.3f}, {where}): period {per(dp):+.2e}, gain {abs(per(dp)) / 1e-40:.1e}", flush=True)
        for nm, kind, eps in (("float64", "relative 1.1e-16", 1.1e-16), ("double-double", "relative 1e-32", 1e-32), ("quad-double", "relative 1e-64", 1e-64)):
            rows.append(["bound", nm, f"{eps:g}", "a relative error of every residual row of that size moves the period by at most (gain of the cone row) x eps x |row|, see the gain lines"])
    if "out" in kw: csv.writer(open(kw["out"], "w")).writerows(rows)
    worst = max(float(r[3]) for r in rows[1:5]); ok = worst < float(kw.get("tol", "1e-40")); print(f"{'ok  ' if ok else 'FAIL'} my residual differs from the author's by {worst:.1e} at most (tolerance {kw.get('tol', '1e-40')})"); return 0 if ok else 1


def elim(path, kw):
    """step 6: try to make the elimination return a wrong step without stopping.  M 17, 3x16+24, the stored D 12 state.  The step by pieces is compared with the dense one after each planted fault:
    a wrong shift, a wrong factor, a wrong small system, a wrong cut coupling.  A fault counts as caught when the solve stops (exit 1) or the step is right to --tol over the step"""
    import log_chain as lch, log_colloc as lc
    tol = float(kw.get("tol", "1e-9")); D = "12"; q = np.load(path); a = (D, 17, "3x16+24", "1.3", "0.0414", "n1"); s = lch.Pieces(*a); x = s.trim(lc.start(s, path)); s.join(x); f, J = s.res(x, True); rank = 2 * s.K + 30
    d0 = lc.Factors(J, rank + 10).solve(-f); rows = []; bad = 0
    for fault in ("none", "shift", "shift1000", "factor", "factor1e-3", "small", "cut", "nosmall"):
        try:
            F = s.factors(J, rank); n = len(s.loc) - 1
            if fault.startswith("shift"): u, v = F.sh[n]; F.sh[n] = (u * (1 + (1e-3 if fault == "shift" else 1.0)), v)
            if fault.startswith("factor"): lu = F.st.d["S1"][0]; g = np.random.default_rng(2); lu *= 1 + (1e-7 if fault == "factor" else 1e-3) * g.uniform(-1, 1, lu.shape)
            if fault == "small": F.C.h[5, 5] *= 1 + 1e-6
            if fault == "cut": F.Nc[0][...] = F.Nc[0] * (1 + 1e-6)
            if fault == "nosmall": F.C.h[:] = np.eye(len(F.C.h)) * F.C.h.max()
            d = F.solve(-f); err = (d - d0).max() / d0.max(); res = "returned"; left = F.left
        except lch.Weak as e: d, err, res, left = None, float("nan"), f"stopped: {str(e)[:70]}", float("nan")
        caught = res.startswith("stopped") or err < tol; bad += (not caught) and (fault not in ("shift", "small") or kw.get("mutate") == "hole")
        rows.append([fault, res, f"{err:.1e}", f"{left:.1e}", "caught" if caught else "NOT CAUGHT"]); print(f"  fault {fault:11s}: {res:60s} step differs from the dense one by {err:.1e} (last sweep changed it by {left:.1e})  {'caught' if caught else 'NOT CAUGHT (a hole, reported)'}", flush=True)
    if "out" in kw: csv.writer(open(kw["out"], "w")).writerows([["fault", "result", "difference_over_step", "last_sweep", "verdict"]] + rows)
    print(f"{'FAIL' if bad else 'ok  '} {bad} faults that must stop returned a wrong step; the two holes (shift, small) are findings, and --mutate=hole makes them fail"); return 1 if bad else 0


def runs(out, files):
    """one row for each solve of the given run records (*.jsonl of log_chain.py): D, M, layout, uend, u0, cut, period (13 digits), last Newton step, steps and factorings; sorted by D, then M"""
    import json
    rows = []
    for f in files:
        for r in map(json.loads, open(f)):
            if r.get("ok"): rows.append([os.path.basename(f)[:-6], r["D"], r["M"], r["degrees"], r["uend"], r["u0"], r.get("cut", ""), r["Delta"], f"{r['newton_step']:.1e}", r["steps"], r["factorings"], r["GB"], r["seconds"]])
    rows.sort(key=lambda r: (float(r[1]), r[0], r[2], r[3])); csv.writer(open(out, "w")).writerows([["file", "D", "M", "degrees", "uend", "u0", "cut", "Delta", "newton_step", "steps", "factorings", "GB", "seconds"]] + rows); print(len(rows), "solves ->", out); return 0


def faults(path, kw):
    """step 10: every planted fault in this program must make its command exit 1, the unmutated command 0: cut (jump, dim, harm, period), tables (dd), resid64 (entry, without --step)"""
    import contextlib, io
    runs = [("cut", None), ("cut", "jump"), ("cut", "dim"), ("cut", "harm"), ("cut", "period"), ("tables", None), ("tables", "dd"), ("resid64", None), ("resid64", "entry")]; missed = 0; rows = [["command", "mutate", "exit", "expected"]]
    for cmd, m in runs:
        k = dict(kw, mutate=m or ""); buf = io.StringIO()
        with contextlib.redirect_stdout(buf): rc = {"cut": lambda: cut([path], k), "tables": lambda: tables(path, k), "resid64": lambda: resid64(path, k)}[cmd]()
        want = 0 if m is None else 1; missed += rc != want; rows.append([cmd, m or "none", rc, want]); print(f"  {cmd:8s} --mutate={m or '':7s} exit {rc} (expected {want}){'' if rc == want else '  WRONG'}", flush=True)
    if "out" in kw: csv.writer(open(kw["out"], "w")).writerows(rows)
    print(f"{'FAIL' if missed else 'ok  '} {missed} of {len(runs)} commands gave the wrong exit code"); return 1 if missed else 0


def diffs(ref, paths, out):
    """the period of each solved state against the reference state's, and (same layout) the largest difference of the states"""
    mp.mp.dps = 40; per = lambda q: 2 * mp.pi / (mp.mpf(float(q["h"][-1])) + mp.mpf(float(q["l"][-1]))); r = np.load(ref); p0 = per(r); rows = [["state", "D", "M", "degrees", "uend", "u0", "cut", "period", "minus_reference", "max_state_difference"]]
    for f in paths:
        q = np.load(f); same = all(str(q[k]) == str(r[k]) for k in ("degrees", "uend", "u0", "cut", "D", "M")); d = float(np.abs((q["h"] - r["h"]) + (q["l"] - r["l"])).max()) if same else float("nan")
        rows.append([os.path.basename(f)[:-4], str(q["D"]), int(q["M"]), str(q["degrees"]), str(q["uend"]), str(q["u0"]), str(q["cut"]), mp.nstr(per(q), 15), mp.nstr(per(q) - p0, 4), f"{d:.2e}"]); print("  ", *rows[-1][:1], rows[-1][7:], flush=True)
    csv.writer(open(out, "w")).writerows(rows); return 0


def lag(xs, ys, x):
    """the polynomial through (xs, ys), exactly, at x"""
    return mp.fsum(y * mp.fprod((x - b) / (a - b) for b in xs if b != a) for a, y in zip(xs, ys))


VARS = {"1/(D-2)": lambda D: 1 / (mp.mpf(D) - 2), "ln(D-3)": lambda D: mp.log(mp.mpf(D) - 3)}


def extrap(rows, D, k, var, below=None):
    """the value at D from the k rows (D, Delta) nearest to it, other than D itself, in the variable VARS[var]"""
    base = sorted([r for r in rows if abs(r[0] - D) > 1e-9 and (below is None or r[0] >= below)], key=lambda r: abs(r[0] - D))[:k]
    return lag([VARS[var](r[0]) for r in base], [mp.mpf(r[1]) for r in base], VARS[var](D)), [r[0] for r in base]


def period(path): q = np.load(path); return mp.mpf(float(q["h"][-1])) + mp.mpf(float(q["l"][-1])), q


def values(kw):
    """the periods of the claim and of the neighbors against what does not share the solver: RT table (solution 3), the series (solutions 6 and 7), and extrapolation from the rows at higher D
    (solution 4, and solution 6 at D 9.4) with the same extrapolation tested on rows that are known"""
    import glob, gzip
    mp.mp.dps = 40; S, SER, ROOT = os.path.expanduser(kw["states"]), os.path.expanduser(kw["ser"]), os.path.dirname(os.path.abspath(__file__)); out = []
    per = lambda f: 2 * mp.pi / period(f)[0]
    def add(sol, D, what, mine, ref, kind, err, note=""): out.append([sol, D, what, mp.nstr(mine, 15), mp.nstr(ref, 15), f"{float(mine - ref):+.2e}", kind, err, note]); print(f"  s{sol} D {D:<6} {what:34s} {mp.nstr(mine, 14)}  {kind:9s} {mp.nstr(ref, 14)}  diff {float(mine - ref):+.2e}  (reference's own {err})  {note}", flush=True)
    st = lambda pat: sorted(glob.glob(f"{S}/{pat}"))
    rt = [(float(r["D"]), mp.mpf(r["Delta"]), r["error"]) for r in csv.DictReader(open(f"{ROOT}/../../hp/data/points_rt_third.csv")) if r["solution"] == "3"]
    print("solution 3, D 5.4")
    for f in st("d3_D5.4_*") + sorted(glob.glob(os.path.expanduser(kw.get("mine", "")) + "/n_d3m81*.npz")):
        ref = [r for r in rt if r[0] == 5.4][0]; q = np.load(f); add(3, 5.4, f"chain M{int(q['M'])} {q['degrees']}", per(f), ref[1], "RT", ref[2])
    low = [(r[0], r[1]) for r in rt if 4.4 <= r[0] <= 5.4 + 1e-9 or 5.4 < r[0] <= 5.8 and False]; below = [(r[0], r[1]) for r in rt if r[0] <= 5.2 and r[0] >= 4.4]
    for var in VARS:
        for k in (4, 5, 6):
            v, base = extrap(rt, 5.4, k, var, below=4.4)
            add(3, 5.4, f"RT neighbors, {var}, {k} rows", mp.mpf(per(st('d3_D5.4_M73_N4x28+64*')[0])), v, "poly", "-", f"rows {base}")
    print("leave-out test of the same polynomial on RT rows (error of the prediction)")
    leave = []
    for D0 in (5.2, 5.0, 4.85, 4.7):
        for var in VARS:
            for k in (4, 5, 6): v, base = extrap([r for r in rt if r[0] >= 4.4 and r[0] <= 5.4 + 1e-9], D0, k, var); r0 = [r for r in rt if r[0] == D0][0]; leave.append((D0, var, k, float(v - r0[1]))); print(f"  leave out D {D0} {var} {k} rows: {float(v - r0[1]):+.2e} (row's error {r0[2]})")
    print("solution 6 and 7 against the series")
    ser = {}
    for f in glob.glob(f"{SER}/*.gz"):
        t = gzip.open(f, "rt").read(400).split(); D = re.search(r"_D(\d+(?:\.\d+)?)(?=[_.])", f).group(1); ser[D] = (2 * mp.pi / mp.mpf(t[3]), t[0], t[1], os.path.basename(f))
    for D, sol, pat in (("12", 6, "x6_D12*"), ("12", 6, "y6_D12*"), ("12", 6, "m6a_D12*"), ("12", 6, "n_m*_D12*.npz"), ("12", 6, "q_ue*_D12*.npz"), ("14.75", 7, "n_x7*.npz"), ("14.75", 7, "w_x7*.npz"), ("14.75", 7, "g_x7*.npz"), ("13", 6, "r6_D13*"), ("14", 6, "r6_D14*"), ("11", 6, "r6_D11*"), ("14.75", 7, "x7_D14.75*"), ("15", 7, "x7_D15*")):
        for f in st(pat) + sorted(glob.glob(os.path.expanduser(kw.get("mine", "")) + "/" + pat)):
            q = np.load(f); r = ser.get(D)
            if r: add(sol, D, f"chain M{int(q['M'])} {q['degrees']}", per(f), r[0], "series", f"M{r[1]} J{r[2]}", os.path.basename(f)[:3])
    if "out" in kw: csv.writer(open(kw["out"], "w")).writerows([["solution", "D", "what", "chain_period", "reference_period", "difference", "reference", "reference_error", "note"]] + out)
    return out


def solve(a, kw):
    """log_chain.py's solve with its own objects, but with the quad-double tables made at 75 digits (--exacttab: the Chebyshev cache is cleared before the quad-double object is built) or with a random relative
    error of size --perturb in every entry of the radial matrices of every piece (--perturb=1e-50 in the quad-double residual and tangent: the gain from a table error to the period)"""
    import log_chain as lch, log_colloc as lc
    pert = float(kw.get("perturb", 0)); fix = "exacttab" in kw; ksc = float(kw.get("kscale", 0)); gsc = float(kw.get("gamscale", 0))

    class Own(lch.Pieces):
        def join(s, x):
            super().join(x)
            if ksc and s.arr is lc.DD: s.k = [lc.DD(v.h * (1 + ksc), v.l * (1 + ksc)) for v in s.k]

        def factors(s, J, rank, exact=None):
            if not kw.get("shiftseed"): return super().factors(J, rank, exact)
            real = np.random.default_rng; np.random.default_rng = lambda seed=None: real(int(kw["shiftseed"]) + (seed or 0))
            try: return super().factors(J, rank + int(kw.get("rankplus", 0)), exact)
            finally: np.random.default_rng = real

        def bends(s, gam):
            super().bends(np.asarray(gam) * (1 + gsc) if gsc and s.arr is lc.DD else gam)

        def __init__(s, *args, **k):
            if k.get("num") is lc.qd and fix: lc.cheb.cache_clear()
            super().__init__(*args, **k)
            if k.get("num") is lc.qd and pert:
                g = np.random.default_rng(int(kw.get("seed", 7)))
                for p in s.loc:
                    for t in p[2:]:
                        for j in (2, 3): t.p[j][...] += pert * np.abs(t.p[0]) * g.uniform(-1, 1, t.p[0].shape) * 2.0 ** (-106 * (j - 2))

    lch.Pieces.folder = kw.get("dir"); kw = dict(kw, make=Own, fine="", exact=""); first = a[0].split(",")
    return lc.solve(a[1], a[2:], first if len(first) > 1 else first[0], kw.get("out"), kw)


if __name__ == "__main__":
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[2:] if v.startswith("--")); a = [v for v in sys.argv[2:] if not v.startswith("--")]
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "tables": sys.exit(tables(a[0], kw))
    if cmd == "solve": sys.exit(solve(a, kw))
    if cmd == "values": values(kw); sys.exit(0)
    if cmd == "cut": sys.exit(cut(a, kw))
    if cmd == "diffs": sys.exit(diffs(a[0], a[1:], kw["out"]))
    if cmd == "faults": sys.exit(faults(a[0], kw))
    if cmd == "runs": sys.exit(runs(a[0], a[1:]))
    if cmd == "elim": sys.exit(elim(a[0], kw))
    if cmd == "resid64": sys.exit(resid64(a[0], kw))
    print(__doc__); sys.exit(2)
