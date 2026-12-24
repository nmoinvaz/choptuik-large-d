#!/usr/bin/env python3
"""nk_box_second_check.py: an independent check of the column bounds of nk_box_second.py (review of #361).

It shares no code with that program.  It reads only the centre file (data) and the interval record that the program
wrote (data), and rebuilds everything else from the equations of section 1 of proof/A_all.md in float64:
the slaved fields c, E, Z as a causal recursion in the power of u, Phi = A(cZ), the derivative of Phi by a fourth-order
central difference of that map, the block of 1 - DPhi with the time-shift row, its exact inverse at four Chebyshev
nodes of the interval (the program's A is the polynomial through those), and the norms of columns of 1 - A DF.

    nk_box_second_check.py residual                          the centre in the system written here, at e = 0, 1/4000, 1/2000
    nk_box_second_check.py columns RECORD.json --centre=FILE  at least ten columns, against the bounds in the record
        [--mutate=freezec|scalew|noinv]   (residual: --mutate=drope)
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


def centre_at(cen, e):
    """Y (rows, odd harmonics -MC..MC) and omega of the centre polynomial at the rational e"""
    s = 2 * e / BMAX - 1
    n, dn = s.numerator, s.denominator
    S = cen["S"]
    deg = len(cen["w"]) - 1

    def ev(part):
        acc = np.zeros(part.shape[1:], dtype=object); acc[:] = 0
        for k in range(deg + 1):
            acc += part[k] * (n ** k * dn ** (deg - k))
        return np.frompyfunc(lambda x: x / (dn ** deg << S), 1, 1)(acc).astype(float)

    Y = ev(cen["Y"][0]) + 1j * ev(cen["Y"][1])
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
    # A at the nodes (own exact inverses of the block at four Chebyshev nodes of the interval)
    ta = cheb(NODES_A)
    inv = []
    for tj in ta:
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
        A = sum(l * Ai for l, Ai in zip(lag, inv))
        q, nu = (-1, 0) if pr["kind"] == "omega" else (pr["q"], pr["nu"])
        v = column_norm(sysm, blk, A, Yf, w, float(e), q, nu, Jp)
        ratio = v / pr["measured"]
        worst = max(worst, abs(ratio - 1)); nch += 1
        below = v <= pr["bound"] * (1 + 1e-9)
        agree = abs(ratio - 1) <= cfg.tol
        bad += (not below) + (not agree)
        print(f"{pr['kind']:10s} {pr['q']:3d} {pr['nu']:4d} {t:+7.3f} {v:12.5g} {pr['measured']:12.5g} {ratio:8.5f} {pr['bound']:12.5g}"
              f"{'' if below else '  ABOVE BOUND'}{'' if agree else '  DISAGREES'}", flush=True)
    ok = bad == 0 and nch >= 10
    print(f"{nch} columns, largest relative difference from the program's measured value {worst:.2e}, {bad} failures:",
          "ok" if ok else "FAILS")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["residual", "columns"])
    ap.add_argument("record", nargs="?")
    ap.add_argument("--centre", required=True)
    ap.add_argument("--K", type=int, default=132)
    ap.add_argument("--P", type=int, default=90)
    ap.add_argument("--Jlow", type=int, default=60)
    ap.add_argument("--resmax", type=float, default=2e-12)
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--mutate", choices=["freezec", "scalew", "noinv", "drope"])
    cfg = ap.parse_args()
    return cmd_residual(cfg) if cfg.cmd == "residual" else cmd_columns(cfg)


if __name__ == "__main__":
    sys.exit(main())
