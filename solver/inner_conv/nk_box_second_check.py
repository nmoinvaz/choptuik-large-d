#!/usr/bin/env python3
"""nk_box_second_check.py: an independent check of the column bounds of nk_box_second.py (review of #361).

It shares no code with that program.  It reads only the centre file (data) and the interval record that the program
wrote (data), and rebuilds everything else from the equations of section 1 of proof/A_all.md in float64:
the slaved fields c, E, Z as a causal recursion in the power of u, Phi = A(cZ), the derivative of Phi by a fourth-order
central difference of that map, the block of 1 - DPhi with the time-shift row, its exact inverse at four Chebyshev
nodes of the interval (the program's A is the polynomial through those), and the norms of columns of 1 - A DF.

    nk_box_second_check.py residual                          the centre in the system written here, at e = 0, 1/4000, 1/2000
    nk_box_second_check.py columns RECORD.json --centre=FILE  at least ten columns, against the bounds in the record
    nk_box_second_check.py interp RECORD.json --centre=FILE   the error of the interpolation in t, against Lemma 5  [--mutate=deg0]
    nk_box_second_check.py fields RECORD.json --centre=FILE   Lemma 1: the stored c, E, Z against the fields computed here
    nk_box_second_check.py second RECORD.json --centre=FILE   Lemma 9: ||D2 Phi(h, h)|| by second differences, against Z2 / a
    nk_box_second_check.py percolumn DUMP.npz --centre=FILE   Lemmas 6 to 8 per column, against the vectors of nk_box_second_dump.py [--mutate=halve]
    nk_box_second_check.py disc RECORD.json --centre=FILE     Lemma 4: ||P d Phi h|| on circles in complex t, against the record's M [--mutate=pole]
    nk_box_second_check.py defects --centre=FILE (--e=0|1/4000|1/2000 | --interval=K --t=+-1) [--expect=|dc|,|dZ|,|dE|,|A dY|]   the exact defects of the centre, in integers
    nk_box_second_check.py matprod --centre=FILE [--n=50 --spread=3 --scale=1 --wrong=1e-12]   a float64 product against gamma_(2n+20) |M||N|
        [--mutate=freezec|scalew|noinv] [--afree]   (residual: --mutate=drope)
Every command exits 0 only when its check holds.  The program's record must have been made with --probe=N for the same
sizes (J, M, nu1, L, Jw); the columns are the probe's, at the probe's t, and the bound is the one the program used."""
import argparse
import gzip
import json
import math
import sys
from fractions import Fraction

import numpy as np

RHO = 5 / 128
BMAX = Fraction(1, 2000)
NODES_A = 4                                    # nodes of the approximate inverse in t


def load_centre(path):
    d = json.load(gzip.open(path, "rt"))
    arr = lambda v: np.array([[[int(x) for x in row] for row in deg] for deg in v], dtype=object)
    cen = {k: (arr(d[k][0]), arr(d[k][1])) for k in "YcEZ"}
    cen["w"] = [int(x) for x in d["w"]]
    cen["S"] = d["S"]
    return cen


def centre_at(cen, e, field="Y"):
    """Y (rows, odd harmonics -MC..MC) and omega of the centre polynomial at the rational e; field: Y, c, E or Z"""
    s = 2 * e / BMAX - 1
    n, dn = s.numerator, s.denominator
    S = cen["S"]
    deg = len(cen["w"]) - 1

    def ev(part):
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k in range(deg + 1):
            acc += part[k] * (n ** k * dn ** (deg - k))
        return np.frompyfunc(lambda x: x / (dn ** deg << S), 1, 1)(acc).astype(float)

    Y = ev(cen[field][0]) + 1j * ev(cen[field][1])
    w = sum(cen["w"][k] * n ** k * dn ** (deg - k) for k in range(deg + 1)) / (dn ** deg << S)
    return Y, float(w)


class System:
    """the equations of section 1 on scaled coefficients f(p, mu) rho^p, mu = -K..K (every integer), rows 0..P"""

    def __init__(self, K, mutate=None):
        self.K = K; self.mu = np.arange(-K, K + 1); self.mut = mutate

    def cv(self, a, b):
        K = self.K
        return np.convolve(a, b)[K:3 * K + 1]

    def lay(self, Y, P):
        """Y with odd harmonics -MC..MC in rows -> full arrays (P + 2 rows, 2K + 1)"""
        K = self.K
        out = np.zeros((P + 2, 2 * K + 1), complex)
        MC = Y.shape[1] - 1; mu = np.arange(-MC, MC + 1, 2)
        keep = np.abs(mu) <= K
        for p in range(min(P + 2, Y.shape[0])):
            out[p, mu[keep] + K] = Y[p][keep]
        return out

    def fields(self, Y, w, e, P, cfix=None):
        """c, E, Z, Phi for rows 0..P (Y: full arrays, P + 2 rows).  cfix: use these c rows in Z and Phi (mutation)"""
        K, mu = self.K, self.mu
        if self.mut == "drope": e = 0.0
        e1 = e / (1 - e)
        z = lambda: np.zeros(2 * K + 1, complex)
        c, E, Z, Pm, Pr = [], [], [], [], []
        for p in range(P + 2):
            if p == 0:
                cp = z(); cp[K] = 1.0
            else:
                cp = sum(self.cv(E[m], c[p - 1 - m]) for m in range(p)) * (RHO / (2 * p))
            c.append(cp)
            if p >= 1:
                cc = c if cfix is None else cfix
                cY = sum(self.cv(cc[m], Y[p - m]) for m in range(p + 1))
                Z.append(cY * (2 * p / (2 * p + 1j * mu * w)) / RHO)
            if p > P:
                break
            Pp = sum(self.cv(Y[m], Y[p - m]) for m in range(p + 1))
            if p >= 1:
                Pp = Pp + e * RHO * sum(self.cv(Z[m], Z[p - 1 - m]) for m in range(p))
            Pp = Pp / 2
            rhs = Pp.copy()
            if p >= 1:
                rhs = rhs + e1 * RHO * sum(self.cv(E[m], Pm[p - 1 - m]) for m in range(p))
            Ep = rhs / (1 + e1 * (2 * p + 2))
            E.append(Ep); Pr.append(Pp); Pm.append(Pp - Ep)
        cc = c if cfix is None else cfix
        Phi = []
        for p in range(P + 1):
            t = sum(self.cv(cc[m], Z[p - m]) for m in range(p + 1))
            Phi.append(t * (1 + e * (2 * p + 1)) / (2 * p + 1 + 1j * mu * w))
        return c, E, Z, np.array(Phi)

    def phi(self, Y, w, e, P, cfix=None):
        return self.fields(Y, w, e, P, cfix)[3]


def residual(sysm, Y, w, e, P):
    """Y - Phi on rows 0..P (all harmonics up to K) and the time-shift value"""
    Yf = sysm.lay(Y, P)
    Phi = sysm.phi(Yf, w, e, P)
    K = sysm.K
    R = Yf[:P + 1] - Phi
    return R, Yf[0, K + 1] + Yf[0, K - 1]


def cmd_residual(cfg):
    cen = load_centre(cfg.centre)
    sysm = System(cfg.K, cfg.mutate)
    ok = True
    print("residual of the centre in the system of section 1, rows p <= %d, |mu| <= %d" % (cfg.P, cfg.K))
    for e in (Fraction(0), Fraction(1, 4000), Fraction(1, 2000)):
        Y, w = centre_at(cen, e)
        R, ts = residual(sysm, Y, w, float(e), cfg.P)
        low = np.abs(R[:cfg.Jlow + 1]).sum(); high = np.abs(R[cfg.Jlow + 1:]).sum()
        print(f"  e = {e}: omega {w:.12f}  |rows <= {cfg.Jlow}| {low:.3e}  |rows above| {high:.3e}  time shift {abs(ts):.1e}")
        ok &= low < 1e-12 and high < cfg.resmax and abs(ts) < 1e-18
    print("residual check:", "ok" if ok else "FAILS")
    return 0 if ok else 1


# ---- the derivative and the block ----

def odd(M): return np.arange(-M, M + 1, 2)


class Block:
    def __init__(self, J, M, K):
        self.J, self.M, self.K = J, M, K
        self.mu = odd(M); self.nm = len(self.mu); self.ny = (J + 1) * self.nm; self.n = self.ny + 1
        self.cols = [(q, int(m)) for q in range(J + 1) for m in self.mu]
        self.idx = {c: i for i, c in enumerate(self.cols)}

    def rows_of(self, u):
        """block entries of an array u (rows, 2K+1) in the order of cols"""
        return np.array([u[q, m + self.K] for q, m in self.cols])


HFD = 1e-3


def dPhi(sysm, Yf, w, e, P, q, nu, Pc=None):
    """d Phi / d Y(q, nu) on rows 0..P (scaled coordinates), or d / d omega when q < 0; fourth-order central difference"""
    out = 0
    for k, a in ((-2, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)):
        Yh = Yf; wh = w
        if q < 0:
            wh = w + k * HFD
        else:
            Yh = Yf.copy(); Yh[q, nu + sysm.K] += k * HFD
        cfix = None
        if sysm.mut == "freezec":
            cfix = sysm.fields(Yf, w, e, P)[0]
        v = sysm.phi(Yh, wh, e, P, cfix)
        out = out + a * v
    d = out / (12 * HFD)
    return d


def block_matrix(sysm, blk, Yf, w, e):
    """DF restricted to the block: rows and columns (p <= J, odd |mu| <= M) then omega"""
    n = blk.n; D = np.zeros((n, n), complex)
    for j, (q, m) in enumerate(blk.cols):
        D[:blk.ny, j] = -blk.rows_of(dPhi(sysm, Yf, w, e, blk.J, q, m))
        D[j, j] += 1
    D[:blk.ny, blk.ny] = -blk.rows_of(dPhi(sysm, Yf, w, e, blk.J, -1, 0))
    for j, (q, m) in enumerate(blk.cols):
        if q == 0 and abs(m) == 1: D[blk.ny, j] = 1
    return D


def cheb(n): return [math.cos((2 * i + 1) * math.pi / (2 * n)) for i in range(n)]


def lagrange(nodes, t):
    out = []
    for i, ti in enumerate(nodes):
        l = 1.0
        for k, tk in enumerate(nodes):
            if k != i: l *= (t - tk) / (ti - tk)
        out.append(l)
    return out


def column_norm(sysm, blk, A, Yf, w, e, q, nu, Prow):
    """||(1 - A DF) h|| for the column of Y(q, nu) (q < 0: omega), over rows <= Prow; A the block's approximate inverse"""
    K = blk.K
    u = dPhi(sysm, Yf, w, e, Prow, q, nu)                    # d Phi h, rows 0..Prow
    if sysm.mut == "scalew" and q < 0: u = 1.1 * u           # only here, not in the block: the omega column is 10% off
    inb = np.zeros(u.shape, bool)
    for (p, m) in blk.cols: inb[p, m + K] = True
    outside = float(np.abs(u[~inb]).sum())
    if A is None: return outside                              # a column that A does not reach (far powers or far harmonics)
    hB = np.zeros(blk.n, complex)
    if q < 0: hB[blk.ny] = 1
    elif (q, nu) in blk.idx: hB[blk.idx[(q, nu)]] = 1
    uB = blk.rows_of(u)
    dfh = np.zeros(blk.n, complex)
    dfh[:blk.ny] = (hB[:blk.ny] - uB) if q >= 0 else -uB
    if q >= 0 and q == 0 and abs(nu) == 1: dfh[blk.ny] = 1
    res = hB - A @ dfh
    if sysm.mut == "noinv": res = hB - dfh
    # outside the block A is the identity: (1 - DF) h there is d Phi h; a column outside the block has no h in the block
    return float(np.abs(res).sum()) + outside


def cmd_columns(cfg):
    rec = json.load(open(cfg.record))
    cen = load_centre(cfg.centre)
    J, M, L = rec["J"], rec["M"], rec["L"]
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    K = L + 1
    sysm = System(K, cfg.mutate); blk = Block(J, M, K)
    Jp = J + 36
    probes = rec.get("probe")
    if not probes:
        print("the record has no probe: run the program with --probe=N at the same sizes"); return 1
    if cfg.afree:       # only the columns that A does not reach: powers above J + 1 or harmonics above nu1
        probes = [pr for pr in probes if pr["q"] >= J + 2 or pr["nu"] > rec["nu1"]]
    # A at the nodes (own exact inverses of the block at four Chebyshev nodes of the interval)
    ta = cheb(NODES_A)
    inv = []
    for tj in (ta if not cfg.afree else []):
        e = m + h * Fraction(tj)
        Y, w = centre_at(cen, e)
        Yf = sysm.lay(Y, Jp)
        inv.append(np.linalg.inv(block_matrix(sysm, blk, Yf, w, float(e))))
        print(f"  inverse at t = {tj:+.4f}  e = {float(e):.6e}  |A| = {np.abs(inv[-1]).sum(axis=0).max():.3e}", flush=True)
    bad = 0; worst = 0.0; nch = 0
    print(f"{'kind':10s} {'q':>3s} {'nu':>4s} {'t':>7s} {'here':>12s} {'program':>12s} {'ratio':>8s} {'bound':>12s}")
    for pr in probes:
        t = pr["t"]
        e = m + h * Fraction(t)
        Y, w = centre_at(cen, e)
        Yf = sysm.lay(Y, Jp)
        lag = lagrange(ta, t)
        A = sum(l * Ai for l, Ai in zip(lag, inv)) if not cfg.afree else None
        q, nu = (-1, 0) if pr["kind"] == "omega" else (pr["q"], pr["nu"])
        v = column_norm(sysm, blk, A, Yf, w, float(e), q, nu, Jp)
        ratio = v / pr["measured"]
        worst = max(worst, abs(ratio - 1)); nch += 1
        below = v <= pr["bound"] * (1 + 1e-9)
        agree = abs(ratio - 1) <= cfg.tol
        bad += (not below) + (not agree)
        print(f"{pr['kind']:10s} {pr['q']:3d} {pr['nu']:4d} {t:+7.3f} {v:12.5g} {pr['measured']:12.5g} {ratio:8.5f} {pr['bound']:12.5g}"
              f"{'' if below else '  ABOVE BOUND'}{'' if agree else '  DISAGREES'}", flush=True)
    ok = bad == 0 and nch >= (10 if not cfg.afree else 3)
    print(f"{nch} columns, largest relative difference from the program's measured value {worst:.2e}, {bad} failures:",
          "ok" if ok else "FAILS")
    return 0 if ok else 1


# ---- the bound of the interpolation in t, measured ----

def cmd_interp(cfg):
    """the error of the degree-7 interpolation in t of the block rows of d Phi h, at 21 values of t, against
    (1 + Lebesgue) tau of the record (Lemma 5)"""
    rec = json.load(open(cfg.record)); cen = load_centre(cfg.centre)
    J, M, L = rec["J"], rec["M"], rec["L"]
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    K = L + 1; sysm = System(K); blk = Block(J, M, K); Jr = J + 1
    nnode = 8 if cfg.mutate != "deg0" else 1
    nodes = cheb(nnode)
    # the constants of Lemma 5, recomputed here from the record's M and the nodes
    rr = float(Fraction(2, 1000) / h)
    tau = max(rec["disc"]["Mh"], rec["disc"]["Mw"]) * rr ** -8 / (1 - 1 / rr)
    g = np.linspace(-1, 1, 400001); lam = np.zeros_like(g)
    for i, ti in enumerate(cheb(8)):
        l = np.ones_like(g)
        for k, tk in enumerate(cheb(8)):
            if k != i: l *= (g - tk) / (ti - tk)
        lam += np.abs(l)
    lam = float(lam.max())
    okc = abs(rec["disc"]["tau"] / tau - 1) < 1e-6 and lam <= rec["lebesgue"] <= 1.01 * lam
    print(f"tau: record {rec['disc']['tau']:.4e}, here {tau:.4e}; Lebesgue constant: record {rec['lebesgue']:.4f}, here {lam:.4f}:",
          "ok" if okc else "DIFFERS")
    if not okc: return 1
    cols = [(0, 1), (0, 11), (5, 5), (J, 1), (J, 11), (J, -11), (J - 3, 3), (6, 9), (1, -7), (9, 1), (J, M), (3, 5), (-1, 0)]
    bound = (1 + rec["lebesgue"]) * rec["disc"]["tau"]
    tt = np.linspace(-1, 1, 21)
    sets = {}
    def data(t):
        e = m + h * Fraction(float(t)); Y, w = centre_at(cen, e)
        return sysm.lay(Y, Jr), w, float(e)
    nodedata = [data(t) for t in nodes]
    testdata = [data(t) for t in tt]
    worst = 0.0; bad = 0
    print(f"{'q':>3s} {'nu':>4s}  {'largest error of the interpolant':>34s}   bound (1 + Lebesgue) tau = {bound:.3e}")
    for (q, nu) in cols:
        def col(dd):
            Yf, w, e = dd
            return blk.rows_of(dPhi(sysm, Yf, w, e, J, q, nu))
        nv = [col(dd) for dd in nodedata]
        err = 0.0
        for t, dd in zip(tt, testdata):
            lag = lagrange(nodes, t)
            ip = sum(l * v for l, v in zip(lag, nv))
            err = max(err, float(np.abs(ip - col(dd)).sum()))
        worst = max(worst, err); bad += err > bound
        print(f"{q:3d} {nu:4d}  {err:34.3e}  {'ABOVE' if err > bound else 'below'}", flush=True)
    ok = bad == 0
    print(f"{len(cols)} columns, {nnode} nodes, largest error {worst:.3e}, bound {bound:.3e}:", "ok" if ok else "FAILS")
    return 0 if ok else 1


# ---- the bound of a float64 matrix product, measured ----

def cmd_matprod(cfg):
    """|fl(M N) - M N| <= gamma_(2n+20) |M||N| entry by entry, against an exact product (mpmath, 700 bits), on random
    complex matrices with entries over many orders of magnitude; and the same test with one entry of fl(M N) made
    wrong by --wrong (default 0)"""
    import mpmath as mp
    mp.mp.prec = 700
    rng = np.random.default_rng(cfg.seed)
    n = cfg.n; U = 2.0 ** -53
    g = (2 * n + 20) * U / (1 - (2 * n + 20) * U)
    worst = 0.0; bad = 0
    for trial in range(cfg.trials):
        def rnd(shape):
            mag = 10.0 ** rng.uniform(-cfg.spread, cfg.spread, shape)
            return cfg.scale * mag * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
        Mm, Nn = rnd((n, n)), rnd((n, n))
        # the sum of four products, as the program forms A_k = sum_i A_i D_(k-i) (here: M N + M2 N2 + ...)
        parts = [(Mm, Nn)] + [(rnd((n, n)), rnd((n, n))) for _ in range(3)]
        comp = sum(a @ b for a, b in parts)
        absb = sum(np.abs(a) @ np.abs(b) for a, b in parts)
        mat = lambda x: mp.matrix(x.tolist())
        ex = sum((mat(a) * mat(b) for a, b in parts), mp.zeros(n, n))
        exn = np.array([[complex(ex[i, j]) for j in range(n)] for i in range(n)])
        # complex(ex) rounds the exact value once, which is within U of it and below the bound by a wide margin
        err = np.abs(comp - exn)
        if cfg.wrong:
            i, j = np.unravel_index(np.argsort((g * absb).ravel())[(n * n) // 2], (n, n))     # an entry with the median bound
            err[i, j] = abs(comp[i, j] + cfg.wrong - exn[i, j])
            print(f"    wrong entry {i},{j}: its bound is {g * absb[i, j]:.2e}, the error added {cfg.wrong:.1e}")
        r = (err / (g * absb)).max()
        worst = max(worst, r); bad += r > 1
        print(f"trial {trial}: n = {n}, largest error / gamma |M||N| = {r:.3e}", flush=True)
    ok = bad == 0
    print(f"largest ratio {worst:.3e} (must stay below 1):", "ok" if ok else "FAILS")
    return 0 if ok else 1


def cmd_fields(cfg):
    """Lemma 1: the stored c, E, Z of the centre against the fields of the same Y computed here, in the rho norm, against
    the errors the record gives for the whole line of e (eps_all) at e = 1/2000, the largest e of the interval"""
    rec = json.load(open(cfg.record)); cen = load_centre(cfg.centre)
    sysm = System(cfg.K, cfg.mutate)
    e = Fraction(rec["b"])
    Y, w = centre_at(cen, e)
    P = cfg.P
    Yf = sysm.lay(Y, P)
    c, E, Z, Phi = sysm.fields(Yf, w, float(e), P)
    K = sysm.K
    out = {}
    for name, mine in (("c", c), ("E", E), ("Z", Z)):
        sto, _ = centre_at(cen, e, name)
        MCs = sto.shape[1] - 1
        mu = np.arange(-MCs, MCs + 1, 2)
        keep = np.abs(mu) <= K
        rows = min(len(mine), sto.shape[0])
        err = 0.0
        for p in range(len(mine)):
            row = np.array(mine[p])
            ref = np.zeros(2 * K + 1, complex)
            if p < sto.shape[0]: ref[mu[keep] + K] = sto[p][keep]
            err += float(np.abs(row - ref).sum())
        out[name] = err
    print("rho-norm of (true field of the centre's Y) - (the centre's stored field), rows 0..%d, |mu| <= %d, at e = %s:" % (P, K, e))
    ok = True
    for name in ("c", "E", "Z"):
        bound = rec["eps_all"][name]
        print(f"  {name}: here {out[name]:.3e}   record's enclosure {bound:.3e}   ratio {out[name] / bound:.3f}")
        ok &= out[name] <= bound
    print("fields check:", "ok" if ok else "FAILS")
    return 0 if ok else 1


def cmd_second(cfg):
    """Lemma 9: the norm of d^2 Phi (h, h), by a central second difference of the map here, for unit vectors h and for
    random combinations of unit vectors (and omega), against Z2 / a of the record, the program's bound for ||D^2 Phi||"""
    rec = json.load(open(cfg.record)); cen = load_centre(cfg.centre)
    J, L = rec["J"], rec["L"]; a, b = Fraction(rec["a"]), Fraction(rec["b"])
    K = L + 1; sysm = System(K, cfg.mutate); Pr = J + 24
    bound = rec["Z2"] / rec["adag"]
    rng = np.random.default_rng(7)
    dl = 1e-3
    worst = 0.0; bad = 0; rows = []
    for e in (a, (a + b) / 2, b):
        Y, w = centre_at(cen, e); Yf = sysm.lay(Y, Pr)
        base = sysm.phi(Yf, w, float(e), Pr)
        dirs = [("unit", [(q, nu, 1.0)]) for q, nu in ((0, 1), (3, 5), (J, 1), (5, -9))] + [("omega", [(-1, 0, 1.0)])]
        for k in range(6):
            n = 30; qs = rng.integers(0, J + 1, n); nus = 2 * rng.integers(0, 14, n) + 1; sg = rng.choice([-1, 1], n)
            wts = (rng.standard_normal(n) + 1j * rng.standard_normal(n)); wts = wts / np.abs(wts).sum() * (1 - 0.1 * (k % 2)) 
            dirs.append(("mixed", [(int(q), int(nu * s_), wt) for q, nu, s_, wt in zip(qs, nus, sg, wts)] + ([(-1, 0, 0.1)] if k % 2 else [])))
        for name, comb in dirs:
            def at(sgn):
                Yh = Yf.copy(); wh = w
                for q, nu, wt in comb:
                    if q < 0: wh = wh + sgn * dl * wt
                    else: Yh[q, nu + K] += sgn * dl * wt
                return sysm.phi(Yh, wh, float(e), Pr)
            d2 = (at(1) - 2 * base + at(-1)) / dl ** 2
            nrm = float(np.abs(d2).sum()) * (1.0 if cfg.mutate != "d2x" else 1000.0)
            worst = max(worst, nrm); bad += nrm > bound
            rows.append((str(e), name, nrm))
            print(f"  e = {str(e):8s} {name:6s} ||D2 Phi(h, h)|| = {nrm:10.3f}", flush=True)
    ok = bad == 0
    print(f"{len(rows)} directions, largest {worst:.3f}, bound Z2/a = {bound:.3f}:", "ok" if ok else "FAILS")
    return 0 if ok else 1


def exact_values(cen, e, field):
    """the centre polynomial's field at e = BMAX (s = 1), BMAX / 2 (s = 0) or 0 (s = -1), as exact integer pairs on 2^-S"""
    s = 2 * e / BMAX - 1
    assert s in (1, 0, -1), "only the three values of e where the polynomial's s is an integer"
    k = len(cen["w"])
    f = lambda part: sum(part[j] * int(s) ** j for j in range(k)) if s != 0 else part[0]
    if field == "w": return f(np.array(cen["w"], dtype=object))
    return f(cen[field][0]), f(cen[field][1])


def ocv(a, b):
    """exact complex convolution in the harmonic of two (re, im) pairs of 1-d integer object arrays"""
    (ar, ai), (br, bi) = a, b
    c = lambda x, y: np.convolve(x, y)
    return c(ar, br) - c(ai, bi), c(ar, bi) + c(ai, br)


def cmd_defects(cfg):
    """the defects delta_c, delta_Z, delta_E of the centre at e = 0, BMAX / 2, BMAX in exact integers, their rho norms
    (the sum of |coefficient| rho^p), against the record's printed bounds (sup over the interval and its t polynomial)"""
    cen = load_centre(cfg.centre); S = cen["S"]; F = 1 << S
    rn, rd = 5, 128
    if cfg.interval is None:
        e = Fraction(cfg.e)
        Y = exact_values(cen, e, "Y"); c = exact_values(cen, e, "c"); E = exact_values(cen, e, "E"); Z = exact_values(cen, e, "Z")
        w = exact_values(cen, e, "w")
    else:        # the degree-7 polynomial in t of interval K (the program's own centre), at t = +1 or -1
        K = cfg.interval; tt = cfg.t; e = Fraction(2 * K + 1, 16000) + tt * Fraction(1, 16000)
        n = len(cen["w"]); d4 = 4 ** (n - 1)
        def cut(a):                     # a: coefficients in s, s = (2K - 3)/4 + t/4, rounded to the grid, value at t
            tot = 0
            for j in range(8):
                Nj = sum(math.comb(k, j) * (2 * K - 3) ** (k - j) * 4 ** (n - 1 - k) * a[k] for k in range(j, n))
                rj = (2 * abs(Nj) + d4) // (2 * d4)      # halves away from zero
                tot = tot + (tt ** j) * (np.where(Nj >= 0, rj, -rj) if isinstance(Nj, np.ndarray) else (rj if Nj >= 0 else -rj))
            return tot
        pair = lambda f: (cut(cen[f][0]), cut(cen[f][1]))
        Y, c, E, Z = pair("Y"), pair("c"), pair("E"), pair("Z")
        w = cut(cen["w"])
    en, ed = e.numerator, e.denominator
    R = Y[0].shape[0]; MC = Y[0].shape[1] - 1; ME = E[0].shape[1] - 1
    row = lambda A, p: (A[0][p], A[1][p]) if p < A[0].shape[0] else (np.zeros_like(A[0][0]), np.zeros_like(A[1][0]))
    zero = lambda n: np.array([0] * n, dtype=object)
    def prod(A, B, shift=0, lim=None):
        """(A B)(p) = sum_m A(m) B(p - m - shift): a list of (re, im) pairs, p = shift .. """
        la, lb = A[0].shape[0], B[0].shape[0]
        out = []
        for p in range(la + lb - 1 + shift):
            re = None
            for m in range(la):
                j = p - shift - m
                if 0 <= j < lb:
                    r_, i_ = ocv(row(A, m), row(B, j))
                    re = (r_, i_) if re is None else (re[0] + r_, re[1] + i_)
            out.append(re if re is not None else (zero(1), zero(1)))
        return out
    def padto(v, n):
        d = (n - len(v)) // 2
        return np.concatenate([zero(d), v, zero(d)]) if d > 0 else v
    def norm(vals, scale, rows=None):
        t = 0.0
        for re, im in vals:
            t += float(np.abs(np.array([complex(float(x), float(y)) for x, y in zip(re, im)])).sum())
        return t / scale
    say = lambda *a: print(*a, flush=True)
    say("products ...")
    EC = prod(E, c)                    # E c on F^2, harmonic width 2 ME + 1
    cY = prod(c, Y)
    YY = prod(Y, Y)
    ZZ = prod(Z, Z)
    # delta_c (p >= 1): 2 p rd F c(p) - rn (E c)(p-1), over 2 p rd F^2; p = 0: c(0) - 1
    dc = 0.0
    for p in range(len(EC) + 1):
        wd = 2 * ME + 1
        cr = padto(row(c, p)[0], wd) * (2 * p * rd * F) if p else padto(row(c, 0)[0] - 0, wd) * F
        ci = padto(row(c, p)[1], wd) * (2 * p * rd * F) if p else padto(row(c, 0)[1], wd) * F
        if p >= 1 and p - 1 < len(EC): cr = cr - EC[p - 1][0] * rn; ci = ci - EC[p - 1][1] * rn
        if p == 0: cr = cr.copy(); cr[ME] -= F * F
        sc = (2 * p * rd * F * F) if p else F * F
        dc += norm([(cr, ci)], sc)
    # delta_Z at power p: rho (2p + i mu omega) Z(p-1) - 2 p (c Y)(p)
    dZ = 0.0; dZ_hi = 0.0
    muZ = np.arange(-MC, MC + 1, 2).astype(object)
    for p in range(1, len(cY) + 1):
        wd = len(cY[0][0])
        zr, zi = (padto(row(Z, p - 1)[0], wd), padto(row(Z, p - 1)[1], wd)) if p - 1 < Z[0].shape[0] else (zero(wd), zero(wd))
        muw = padto(muZ, wd) * 0 + np.arange(-(wd - 1), wd, 2).astype(object)
        # (2 p F + i mu w) (zr + i zi) = (2pF zr - mu w zi) + i (2pF zi + mu w zr)
        re = rn * (2 * p * F * zr - muw * w * zi); im = rn * (2 * p * F * zi + muw * w * zr)
        if p < len(cY): re = re - rd * 2 * p * cY[p][0]; im = im - rd * 2 * p * cY[p][1]
        dZ += norm([(re, im)], rd * F * F)
        if p >= 71: dZ_hi += norm([(re, im)], rd * F * F)
    # delta_E = (1 + e (2p+1)) E(p) - (1 - e) Pbar(p) - e rho (E (Pbar - E))(p-1);  Pbar = (Y Y + e rho u Z Z)/2
    Pb = []
    for p in range(max(len(YY), len(ZZ) + 1)):
        re = zero(len(YY[0][0])); im = zero(len(YY[0][0]))
        if p < len(YY): re = re + YY[p][0] * (ed * rd); im = im + YY[p][1] * (ed * rd)
        if 1 <= p <= len(ZZ):
            z_ = padto(ZZ[p - 1][0], len(re)); zi_ = padto(ZZ[p - 1][1], len(re))
            if cfg.mutate != "drope": re = re + z_ * (en * rn); im = im + zi_ * (en * rn)
        Pb.append((re, im))                            # on 1 / (2 ed rd F^2) after the factor 1/2 below
    PS = 2 * ed * rd * F * F
    Pm = []
    for p in range(len(Pb)):
        er_, ei_ = row(E, p)
        wd = len(Pb[p][0])
        Pm.append((Pb[p][0] - padto(er_, wd) * (PS // F), Pb[p][1] - padto(ei_, wd) * (PS // F)))   # (P - E) on 1 / PS
    EPm = prod(E, (np.array([x[0] for x in Pm], dtype=object), np.array([x[1] for x in Pm], dtype=object))) if False else None
    # E (P - E) through the rows, harmonic by harmonic
    EPm = []
    for p in range(E[0].shape[0] + len(Pm) - 1):
        acc = None
        for m in range(E[0].shape[0]):
            j = p - m
            if 0 <= j < len(Pm):
                r_, i_ = ocv(row(E, m), Pm[j])
                acc = (r_, i_) if acc is None else (acc[0] + r_, acc[1] + i_)
        EPm.append(acc)
    dE = 0.0
    for p in range(len(Pb) + 1):
        wd = len(EPm[0][0])
        mu0 = padto(row(E, p)[0], wd) * ((ed + en * (2 * p + 1)) * PS * rd) if p < E[0].shape[0] else zero(wd)
        mu1 = padto(row(E, p)[1], wd) * ((ed + en * (2 * p + 1)) * PS * rd) if p < E[0].shape[0] else zero(wd)
        # on denominator ed * PS * F ... keep everything over  ed * F * PS
        re = mu0.copy(); im = mu1.copy()
        if p < len(Pb):
            re = re - padto(Pb[p][0], wd) * ((ed - en) * F * rd) * 1; im = im - padto(Pb[p][1], wd) * ((ed - en) * F * rd) * 1
        if 1 <= p <= len(EPm):
            re = re - padto(EPm[p - 1][0], wd) * (en * rn); im = im - padto(EPm[p - 1][1], wd) * (en * rn)
        dE += norm([(re, im)], ed * F * PS * rd)
    # delta_Y = (2p + 1 + i mu omega) Y - (1 + e (2p+1)) c Z, then A_omega delta_Y: its rho norm over every row and harmonic
    cZ = prod(c, Z)
    dY = 0.0
    wf = float(w) / float(F)
    for p in range(len(cZ)):
        wd = len(cZ[0][0])
        yr, yi = (padto(row(Y, p)[0], wd), padto(row(Y, p)[1], wd)) if p < Y[0].shape[0] else (zero(wd), zero(wd))
        muy = np.arange(-(wd - 1), wd, 2).astype(object)
        re = ed * ((2 * p + 1) * F * yr - muy * w * yi) - (ed + en * (2 * p + 1)) * cZ[p][0]
        im = ed * ((2 * p + 1) * F * yi + muy * w * yr) - (ed + en * (2 * p + 1)) * cZ[p][1]
        v = np.array([complex(float(a), float(b)) for a, b in zip(re, im)]) / float(ed * F * F)
        dY += float(np.abs(v / (2 * p + 1 + 1j * muy.astype(float) * wf)).sum())
    say(f"e = {e}: |delta_c| {dc:.3e}   |delta_Z| {dZ:.3e} (powers >= 71: {dZ_hi:.3e})   |delta_E| {dE:.3e}   |A delta_Y| {dY:.3e}")
    if not cfg.expect: return 0
    ex = [float(v) for v in cfg.expect.split(",")]
    ok = all(m <= x * 1.01 and m >= x / 10 for m, x in zip((dc, dZ, dE, dY), ex))     # the program prints three digits
    say(f"the program's printed bounds {ex}: here at most 1.01 times those and at least a tenth of them:", "ok" if ok else "FAILS")
    return 0 if ok else 1


def centre_poly_t(cen, s0, sig, kdeg=7):
    """the centre as a polynomial in t (s = s0 + sig t), Taylor-shifted exactly and cut at degree kdeg: floats, per field"""
    n = len(cen["w"]); S = cen["S"]
    out = {}
    for name in ("Y", "w"):
        coef = []
        for j in range(kdeg + 1):
            tot = None
            for k in range(j, n):
                f = math.comb(k, j) * s0 ** (k - j) * sig ** j
                if name == "w": term = cen["w"][k] * f
                else: term = (cen[name][0][k] * f, cen[name][1][k] * f)
                if tot is None: tot = term
                elif name == "w": tot = tot + term
                else: tot = (tot[0] + term[0], tot[1] + term[1])
            if name == "w": coef.append(float(tot / (1 << S)))
            else:
                ev = lambda a: np.frompyfunc(lambda x: float(x / (1 << S)), 1, 1)(a).astype(float)
                coef.append(ev(tot[0]) + 1j * ev(tot[1]))
        out[name] = coef
    return out


def cmd_disc(cfg):
    """Lemma 4: the block rows of d Phi h at complex t on circles |t| = r, r = RDISC / h, against the record's M and Mw"""
    rec = json.load(open(cfg.record)); cen = load_centre(cfg.centre)
    J, M, L = rec["J"], rec["M"], rec["L"]
    a, b = Fraction(rec["a"]), Fraction(rec["b"]); m, h = (a + b) / 2, (b - a) / 2
    s0, sig = 2 * m / BMAX - 1, 2 * h / BMAX
    poly = centre_poly_t(cen, s0, sig)
    K = L + 1; sysm = System(K, cfg.mutate); blk = Block(J, M, K)
    r = float(Fraction(2, 1000) / h)
    cols = [(0, 1), (3, 5), (J, 1), (J, 11), (J - 2, 7), (-1, 0)]
    worst = {"col": 0.0, "om": 0.0}; bad = 0
    print(f"disc radius r = {r:g} in t; the record's bounds: columns {rec['disc']['Mh']:.3f}, omega {rec['disc']['Mw']:.3f}")
    radii = (r / 4, r / 2, r) if cfg.mutate != "pole" else (float((Fraction(1, 2 * J - 1) + m) / h),)     # a circle through the pole e = -1/(2J-1) of 1/(1 + e1 (2p+2)), p = J-1
    for rad in radii:
        for ang in np.linspace(0, 2 * math.pi, 12, endpoint=False):
            t = rad * np.exp(1j * ang)
            Yc = sum(poly["Y"][j] * t ** j for j in range(len(poly["Y"])))
            w = sum(poly["w"][j] * t ** j for j in range(len(poly["w"])))
            e = float(m) + float(h) * t
            Yf = sysm.lay(Yc, J + 1)
            for (q, nu) in cols:
                u = dPhi(sysm, Yf, w, e, J, q, nu)
                v = float(np.abs(u).sum()); v = v if np.isfinite(v) else float('inf')      # all rows <= J: at most the whole column
                key = "om" if q < 0 else "col"
                worst[key] = max(worst[key], v)
    for key, nm in (("col", "Mh"), ("om", "Mw")):
        bound = rec["disc"][nm]; bad += worst[key] > bound
        print(f"  largest ||d Phi h|| over rows <= {J} on |t| <= {r:g}: {worst[key]:.3f}   record's {nm} {bound:.3f}   ratio {worst[key] / bound:.3f}")
    ok = bad == 0
    print("disc check:", "ok" if ok else "FAILS")
    return 0 if ok else 1


def cmd_percolumn(cfg):
    """Lemmas 6 to 8 on single columns: the part of d Phi h that A does not touch, measured here at t = -1, 0, 1, against the
    per-column bounds that nk_box_second_dump.py saved from the program (near columns: the tail; far harmonics: the whole
    column; far powers: the whole column)"""
    z = np.load(cfg.record, allow_pickle=False)
    J, M, nu1, L = int(z["J"]), int(z["M"]), int(z["nu1"]), int(z["L"])
    a, b = Fraction(str(z["a"])), Fraction(str(z["b"])); m, h = (a + b) / 2, (b - a) / 2
    cen = load_centre(cfg.centre); K = L + 1; sysm = System(K, cfg.mutate); Pr = J + 36
    nus = z["nus"]; nn = len(nus)
    tail, zfar, zj = z["part_tail"], z["zfar"], float(z["zj"])
    cols = [("near", q, nu) for q in (0, 1, J // 2, J, J + 1) for nu in (1, 3, 5, 11, 21, 41, 61, 81, nu1) if nu <= nu1]
    cols += [("far_mu", q, nu) for q in (0, 5, J + 1) for nu in (nu1 + 2, nu1 + 10, nu1 + 30)]
    cols += [("far_j", q, nu) for q in (J + 2, J + 5, J + 20, J + 33) for nu in (1, 31)] + [("omega", -1, 0)]
    scale = 0.5 if cfg.mutate == "halve" else 1.0
    bad = 0; worst = 0.0; table = []
    print(f"{'kind':7s} {'q':>3s} {'nu':>4s} {'t':>3s} {'here':>11s} {'bound':>11s} {'ratio':>7s}")
    for tval in (-1, 0, 1):
        e = m + h * tval
        Y, w = centre_at(cen, e); Yf = sysm.lay(Y, Pr)
        for kind, q, nu in cols:
            u = dPhi(sysm, Yf, w, float(e), Pr, q, nu)
            if kind == "near":
                inb = np.zeros(u.shape, bool)
                mu = np.arange(-M, M + 1, 2)
                for p in range(J + 1): inb[p, mu + K] = True
                v = float(np.abs(u[~inb]).sum()); bound = float(tail[1 + q * nn + list(nus).index(nu)])
            elif kind == "omega":
                inb = np.zeros(u.shape, bool)
                mu = np.arange(-M, M + 1, 2)
                for p in range(J + 1): inb[p, mu + K] = True
                v = float(np.abs(u[~inb]).sum()); bound = float(tail[0])
            elif kind == "far_mu": v = float(np.abs(u).sum()); bound = float(zfar[q])
            else: v = float(np.abs(u).sum()); bound = zj
            bound *= scale
            r = v / bound; worst = max(worst, r); bad += r > 1 + 1e-9
            table.append((kind, q, nu, tval, v, bound, r))
            if tval == 0 or r > 0.9: print(f"{kind:7s} {q:3d} {nu:4d} {tval:+3d} {v:11.4e} {bound:11.4e} {r:7.4f}{'  ABOVE' if r > 1 + 1e-9 else ''}", flush=True)
    ok = bad == 0
    print(f"{len(table)} column values, largest measured/bound {worst:.4f}, {bad} above:", "ok" if ok else "FAILS")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["residual", "columns", "interp", "matprod", "fields", "second", "defects", "disc", "percolumn"])
    ap.add_argument("record", nargs="?")
    ap.add_argument("--centre", required=True)
    ap.add_argument("--K", type=int, default=132)
    ap.add_argument("--P", type=int, default=90)
    ap.add_argument("--Jlow", type=int, default=60)
    ap.add_argument("--resmax", type=float, default=2e-12)
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--afree", action="store_true", help="columns: only those A does not reach, so no block is built (full size)")
    ap.add_argument("--e", default="0", help="defects: 0, 1/4000 or 1/2000")
    ap.add_argument("--interval", type=int, help="defects: the degree-7 centre of interval K of 4, at --t")
    ap.add_argument("--t", type=int, default=1, choices=[-1, 1])
    ap.add_argument("--expect", help="defects: the program's printed |dc|,|dZ|,|dE| of an interval with this e at one end")
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--trials", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--wrong", type=float, default=0.0)
    ap.add_argument("--spread", type=float, default=3.0)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--mutate", choices=["freezec", "scalew", "noinv", "drope", "deg0", "d2x", "pole", "halve"])
    cfg = ap.parse_args()
    return dict(residual=cmd_residual, columns=cmd_columns, interp=cmd_interp, matprod=cmd_matprod, fields=cmd_fields, second=cmd_second, defects=cmd_defects, disc=cmd_disc, percolumn=cmd_percolumn)[cfg.cmd](cfg)


if __name__ == "__main__":
    sys.exit(main())
