#!/usr/bin/env python3
"""Lemma U's closing step with omega a ball (#361; proof/route3_const_review.md, Part 3 (a), (b)).

Imports route3_const_second (my own constants) and lemmau_second (the reviewed closing step).  Nothing from route3_rest/route3_super.

What it does, for omega = 2 pi/1.64389375 (1 +- r):
  1. the constants of 10.10.2 as balls over the whole interval (route3_const_second.table, the interval cut into --split pieces; each constant is the worst piece);
  2. Crude's table for the odd orders nu <= 149 again, in balls: the recursion of lemmau_second.MyCrude (mode "mine": L1 to L5 of 10.17.2) written in arb/acb with omega a ball, the sups U_j, V'_j, V_j
     of the pieces, and Psi from the closed form (|A| + |B|/j0)/2 of lemmau_second.psi1_mine at the order's own nu (a bound for every omega in the ball), not the numerical sup that MyCrude takes;
  3. lemmau_second.closes(K, "mine"), with its omega() set to the ball, my_consts() to the constants of 1 (upper ends, r1 the lower end) and its base set to 2.
Every ball bound is valid for each omega in the interval: a function of omega evaluated on the ball contains its values.

  python3 route3_const_interval.py --check             at r = 0 the balls reproduce lemmau_second.MyCrude's table (psi numeric) to 1e-6; exit 0
  python3 route3_const_interval.py --close R [K]       does the step close at relative radius R (K = 4.2)?
  python3 route3_const_interval.py --scan K OUT.csv    the table of constants and the closing for r = 0, 1e-6, ..., and the largest r by bisection
  python3 route3_const_interval.py --crude_sens        how Crude's level at m = 101 to 351 grows with r (the Crude side of the gate G)
  --N 300 --split S --prec 200 --mutate=ball_ba_half (--check: B_a halved in the ball recursion only; must exit 1)
  Controls that exit 1: `--close 0 4.0` (K below the smallest K that closes), `--close 0.0208` (past the largest r), `--close 0.03` (c above 3.859: R2 fails).
  Scan command that writes data/route3_const_interval.csv (from solver/proof, 16 min): python3 route3_const_interval.py --scan 4.2 data/route3_const_interval.csv
"""
import csv
import functools
import math
import sys

from flint import acb, arb, ctx

import lemmau_second as LU
import route3_const_second as S2

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
I = acb(0, 1)
UP = 1 + 2.0 ** -40


def up(x):
    return float(x.upper()) * UP


def consts_ball(rel, N, split, prec):
    S2.QUIET = True
    """-> (omega ball, C dict of floats rounded outward, result dict of S2.table, S pieces list for the finite sups)"""
    ctx.prec = prec
    wb, res, _ = S2.table(rel, N, split, prec)
    C = dict(t1=up(res["t1"]["val"]), tau=up(res["tau"]["val"]), r1=float(res["r1"]["val"]) / UP, cS=up(res["cS"]["val"]), Ba=up(res["Ba"]["val"]), Bb=up(res["Bb"]["val"]),
             Ths=up(res["Ths"]["val"]), Thv=up(res["Thv"]["val"]), Thd=up(res["Thd"]["val"]), cbar=up(res["cbar"]["val"]))
    if MUT == "ba_half":
        C["Ba"] /= 2
    if MUT == "r1_up":
        C["r1"] = float(S2.Seq(wb, 3).r[1].upper())
    return wb, C, res


def pieces_of(wb, split):
    lo, hi = wb.lower(), wb.upper()
    h = (hi - lo) / split
    ps = [wb if split == 1 else (lo + i * h).union(lo + (i + 1) * h) for i in range(split)]
    return [arb(p.mid()) for p in ps] if MUT == "ball_mid" else ps


# ---------------------------------------------------------------------------------------------------------------------------- Crude's table in balls
class BallCrude:
    """lemmau_second.MyCrude, mode 'mine', in balls, for one omega piece w.  X, vs, eps, Q hold balls."""

    def __init__(self, nmax, C, w, psi="rig", psi_float=None):
        self.w, self.C, self.psi_mode, self.psi_float = w, {k: arb(v) for k, v in C.items()}, psi, psi_float
        L = 2 * nmax + 8
        self.S = S2.Seq(w, L + 4)
        S = self.S
        self.U = [arb(0)] + [S2.exact_sum(S, "U", j + 1) for j in range(1, L)]
        self.Vp = [arb(0)] + [S2.exact_sum(S, "Vp", j + 1) for j in range(1, L)]
        self.V = [arb(0)] + [S2.exact_sum(S, "V", j + 1) for j in range(1, L)]
        self.X, self.vs, self.eps, self.Q = {1: arb(1)}, {1: arb(0)}, {1: arb(0)}, {1: arb(1)}
        self.gam, self.G, self.Gb, self.Pb = {}, {}, {0: arb(1)}, {}

    def a(self, kap, j):
        s = I * kap * self.w
        return (j + (1 + s) / 2) * (j + (2 + s) / 2) / (j + 1)

    def psi(self, nu, j0):
        w = self.w
        if self.psi_mode == "numeric":
            return arb(self.psi_float(nu, j0))
        A = w * (4 * w * w + 1).sqrt() * (nu - 1) / 2
        B = (nu - 1) * w * w * (1 + (nu + 1) ** 2 * w * w).sqrt() / 4
        return (A + B / j0) / 2

    def order(self, nu):
        C, w, S = self.C, self.w, self.S
        X, vs, eps, Q, gam, G, Gb, Pb = self.X, self.vs, self.eps, self.Q, self.gam, self.G, self.Gb, self.Pb
        tau, cS, r1, cb = C["tau"], C["cS"], C["r1"], C["cbar"]
        k = nu - 1
        gam[k] = sum((X[k1] * X[k - k1] for k1 in range(1, k, 2)), arb(0)) / 8
        G[k] = tau * gam[k] + cS * tau * sum((G[k1] * gam[k - k1] for k1 in range(2, k - 1, 2)), arb(0))
        Pb[k] = 2 * gam[k] / (k * w)
        Gb[k] = sum((m * Pb[m] * Gb[k - m] for m in range(2, k + 1, 2)), arb(0)) / k
        Q[nu] = Gb[k]
        ks = list(range(2, nu, 2))
        vs[nu] = sum((X[nu - kk] * (gam[kk] * (2 + (nu - kk) * w / r1) + G[kk] * (C["Ba"] + (nu - kk) * w * C["Bb"])) + vs[nu - kk] * (gam[kk] / r1 + G[kk] * C["Bb"]) for kk in ks), arb(0))
        j0 = max(2 * nu, 10)
        lam = sum((G[kk] * (cb * (C["Ths"] * X[nu - kk] + C["Thv"] * vs[nu - kk]) + C["Thd"] * X[nu - kk]) for kk in ks), arb(0))
        f = arb(j0 * j0) / (j0 * j0 - arb(1) / 4)
        psi = self.psi(nu, j0)
        S1 = sum((gam[kk] * (nu - kk - 1) * Q[nu - kk] for kk in ks), arb(0))
        tail_q = psi * Q[nu] + S1 * cb * w * f
        tail_d = sum((gam[kk] * (eps[nu - kk] * (cb * (2 + w / 2) * f + 1) + vs[nu - kk] * cb * f) for kk in ks), arb(0))
        C2 = tail_q + tail_d + lam
        # head j < j0: sums over the channels, then one pass over j
        mm = lambda kk: nu - kk
        SgX = sum((gam[kk] * X[mm(kk)] for kk in ks), arb(0))
        SgXm = sum((gam[kk] * X[mm(kk)] * mm(kk) for kk in ks), arb(0))
        SgV = sum((gam[kk] * vs[mm(kk)] for kk in ks), arb(0))
        SGX = sum((G[kk] * X[mm(kk)] for kk in ks), arb(0))
        SGXm = sum((G[kk] * X[mm(kk)] * mm(kk) for kk in ks), arb(0))
        SGV = sum((G[kk] * vs[mm(kk)] for kk in ks), arb(0))
        r = S.r
        ZB, R = [], []
        for j in range(j0):
            rj = self.a(1, j) / self.a(nu, j)
            Rj = abs(rj)
            cc = abs((2 * j + 2 + I * nu * w) / (4 * (j + 1)))
            if j == 0:
                bz = SgX / r[0]
            else:
                bz = cc * ((2 * j - 1) * SgX + w * SgXm + SgV) / (r[j - 1] * r[j]) + SgX / r[j]
                bz += cc * (SGX * self.U[j] + w * SGXm * self.Vp[j] + SGV * self.Vp[j]) + SGX * self.V[j]
            ZB.append(abs(rj - 1) * Q[nu] + Rj * bz)
            R.append(Rj)
        Vl = [None] * (j0 + 1)
        Vl[j0] = C2 / (j0 - 1)
        for l in range(j0 - 1, -1, -1):
            Vl[l] = ZB[l] + R[l] * Vl[l + 1]
        Xl = [Q[nu] + Vl[l] for l in range(j0)]
        top = Q[nu] + C2 / (j0 - 1)
        X[nu] = max(max(Xl, key=lambda v: float(v.upper())), top, key=lambda v: float(v.upper()))
        lo = max(2 * nu + 4, 10) - 1
        e0 = max(lo, j0)
        eps[nu] = C2 * (e0 + 1) / (e0 - 1) + sum(((l + 1) * (Xl[l] - Q[nu]) for l in range(lo, j0)), arb(0))
        return X[nu]


def base_ball(nmax, C, wb, split, psi="rig", psi_float=None):
    """Crude's table to nmax over the pieces of wb: the worst piece for each order"""
    res = {"X": {1: 1.0}, "vs": {1: 0.0}, "eps": {1: 0.0}, "Q": {1: 1.0}}
    for w in pieces_of(wb, split):
        M = BallCrude(nmax, C, w, psi, psi_float)
        for nu in range(3, nmax + 1, 2):
            M.order(nu)
            if (psi == "numeric") and False:
                pass
        for nm, d in (("X", M.X), ("vs", M.vs), ("eps", M.eps), ("Q", M.Q)):
            for nu, v in d.items():
                res[nm][nu] = max(res[nm].get(nu, 0.0), up(v) if v.upper() > 0 else 0.0)
    return res


class Base:
    def __init__(self, d):
        self.X, self.vs, self.eps, self.Q = d["X"], d["vs"], d["eps"], d["Q"]


# ---------------------------------------------------------------------------------------------------------------------------- the closing step
_ORIG_PAIR_SUP = LU.pair_sup


@functools.lru_cache(maxsize=None)
def _pair_sup(kind, lo, par, Nd, style):
    return _ORIG_PAIR_SUP(kind, lo, par, Nd, style)


def patch(wb, C, base):
    LU.omega = lambda: wb
    LU.my_consts = lambda: dict(C)
    LU.CCACHE.clear()
    LU.BASE.clear()
    LU.BASE["mine"] = dict(C=dict(C), M=Base(base))


LU.pair_sup = lambda kind, lo, par, Nd=1200, style="mine": _pair_sup(kind, lo, par, Nd, style)


def close_at(rel, K, N=300, split=1, prec=200, nmax=149, verbose=False, psi="rig", sbase=None):
    ctx.prec = prec
    wb, C, res = consts_ball(rel, N, split, prec)
    base = base_ball(nmax, C, wb, sbase or split, psi)
    patch(wb, C, base)
    ok, y, c = LU.closes(K, "mine")
    if verbose:
        print(f"r = {rel:g}: omega {wb.str(10)}  closes at K = {K}: {ok}; fixed point (x, v, e) = ({y[0].str(6, radius=False)}, {y[1].str(6, radius=False)}, {y[2].str(6, radius=False)})")
    return ok, y, C, base, wb


def smallest_K(rel, N=300, split=1, prec=200, **kw):
    ctx.prec = prec
    wb, C, res = consts_ball(rel, N, split, prec)
    base = base_ball(149, C, wb, kw.get("sbase") or split)
    patch(wb, C, base)
    lo, hi = 3.0, 6.0
    for _ in range(18):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if LU.closes(mid, "mine")[0] else (mid, hi)
    return hi


# ---------------------------------------------------------------------------------------------------------------------------- check against MyCrude at r = 0
def cmd_check(nmax=149):
    S2.QUIET = False
    ctx.prec = 200
    wb, C, res = consts_ball(0, 300, 1, 200)
    S2.QUIET = False
    LU.omega = lambda: wb
    M = LU.MyCrude(nmax, C, "mine")
    for nu in range(3, nmax + 1, 2):
        M.order(nu)
    w = float(wb.mid())
    pf = lambda nu, j0: LU.psi_mine(nu, j0, w)
    Cb = dict(C, Ba=C["Ba"] / 2) if MUT == "ball_ba_half" else C
    B = BallCrude(nmax, Cb, wb, "numeric", pf)
    for nu in range(3, nmax + 1, 2):
        B.order(nu)
    worst = 0.0
    for nm, d, mine in (("X", M.X, B.X), ("vs", M.vs, B.vs), ("eps", M.eps, B.eps), ("Q", M.Q, B.Q)):
        for nu in range(3, nmax + 1, 2):
            a, b = float(mine[nu].mid()), d[nu]
            e = abs(a / b - 1)
            if e > worst:
                worst, arg = e, (nm, nu)
    S2.chk(f"the ball recursion (psi numeric, r = 0) equals MyCrude 'mine' for odd nu <= {nmax}: worst relative difference {worst:.2e} at {arg} (bar 1e-6)", worst < 1e-6)
    wid = max(float(B.X[nu].rad() / B.X[nu].mid()) for nu in B.X)
    S2.chk(f"the balls are tight at r = 0: widest relative radius of X_nu {wid:.1e} (bar 1e-20)", wid < 1e-20)
    # psi closed form against the numeric sup at nu = 3, 51, 149
    for nu in (3, 51, 149):
        j0 = max(2 * nu, 10)
        r_ = BallCrude(3, C, wb, "rig").psi(nu, j0)
        n_ = LU.psi_mine(nu, j0, w)
        S2.chk(f"Psi closed form {float(r_.mid()):.4f} >= numeric sup {n_:.4f} at nu = {nu}", float(r_.lower()) >= n_)
    # the ball recursion contains MyCrude's float table at omega' = lower end, middle and upper end of a ball of r = 1e-2 (8 pieces), the same constants in both
    rel, sp = 1e-2, 8
    wb2, C2, _ = consts_ball(rel, 300, sp, 200)
    S2.QUIET = False
    ball = base_ball(nmax, C2, wb2, sp)
    for tag, wp in (("lower", wb2.lower()), ("mid", wb2.mid()), ("upper", wb2.upper())):
        LU.omega = lambda wp=wp: arb(wp)
        Mf = LU.MyCrude(nmax, C2, "mine")
        for nu in range(3, nmax + 1, 2):
            Mf.order(nu)
        bad = [(nm, nu) for nm, d in (("X", Mf.X), ("vs", Mf.vs), ("eps", Mf.eps), ("Q", Mf.Q)) for nu in range(3, nmax + 1, 2) if d[nu] > ball[nm][nu]]
        tight = max(ball["X"][nu] / Mf.X[nu] for nu in range(3, nmax + 1, 2))
        S2.chk(f"ball table (r = {rel:g}) contains MyCrude at omega' = {tag} end for every odd nu <= {nmax}; violations {bad[:3]}; largest ball/float for X {tight:.3g}", not bad)
    LU.omega = lambda: wb
    print("FAILED: " + "; ".join(S2.BAD) if S2.BAD else "all checks passed")
    return 1 if S2.BAD else 0


def pieces_for(rel):
    return 1 if rel <= 1e-5 else (4 if rel <= 1e-4 else (8 if rel <= 1e-2 else 16))


# |omega_M/omega_inf - 1| for M = 3, 5, 7, 9 from inner_stokes/data/zeros_by_M.csv (w_over_winf), plus 1e-8 for omega_inf against 2 pi/1.64389375 (2.7e-9)
NEEDED = {"M=3": 1.5603013e-2 + 1e-8, "M=5": 7.715969e-4 + 1e-8, "M=7": 2.55631990e-5 + 1e-8, "M=9": 5.556479e-7 + 1e-8}


def cmd_scan(K, out, N, prec, rels=((0, ""), (1e-6, ""), (1e-5, ""), (1e-4, ""), (1e-3, ""), (3e-3, ""), (1e-2, ""))):
    """the table of constants (their upper ends), the fixed point of the step and the smallest K that closes, for each r, then the largest r that closes at K by bisection"""
    rows = []
    for rel, lab in tuple(rels) + tuple((v, k) for k, v in NEEDED.items()):
        sp = pieces_for(rel)
        ctx.prec = prec
        wb, C, res = consts_ball(rel, N, sp, prec)
        ok, y, _, base, _ = close_at(rel, K, N, sp, prec)
        Kmin = smallest_K(rel, N, sp, prec)
        row = dict(label=lab, rel="%.7g" % rel, split=sp, omega_lo=wb.lower().str(10, radius=False), omega_hi=wb.upper().str(10, radius=False),
                   **{k: "%.9g" % v for k, v in C.items()}, closes=int(ok), x_h="%.6g" % float(y[0].upper()), v_h="%.6g" % float(y[1].upper()), e_h="%.6g" % float(y[2].upper()),
                   smallest_K="%.4f" % Kmin)
        rows.append(row)
        print(row, flush=True)
    lo, hi = 1.56e-2, 2.7e-2
    for _ in range(9):
        mid = (lo + hi) / 2
        ok = close_at(mid, K, N, 16, prec)[0]
        print(f"bisect r = {mid:.5f}: closes {ok}", flush=True)
        lo, hi = (mid, hi) if ok else (lo, mid)
    print(f"largest r that closes at K = {K}: between {lo:.5f} and {hi:.5f} (16 pieces)")
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    return lo


def cmd_crude_sens(rels, orders=(101, 151, 251, 351), N=300, prec=200):
    """how Crude's level X_m moves with omega, for the gate G of 10.19.3 (U_m is Crude's level for m <= 351): log10 of the upper end over the value at r = 0"""
    ctx.prec = prec
    rows = []
    for rel in (0,) + tuple(rels):
        sp = pieces_for(rel)
        wb, C, res = consts_ball(rel, N, sp, prec)
        base = base_ball(max(orders), C, wb, sp)
        rows.append((rel, {m: base["X"][m] for m in orders}))
    r0 = rows[0][1]
    print("log10( upper end of Crude's X_m at r / X_m at r = 0 ), rig. psi, constants as in the scan")
    print("r        " + "  ".join(f"m={m:<4d}" for m in orders))
    for rel, d in rows[1:]:
        print(f"{rel:<8g} " + "  ".join(f"{math.log10(d[m] / r0[m]):7.3f}" for m in orders))
    return rows


def main(argv):
    arg = lambda k, d: next((a.split("=", 1)[1] if "=" in a else argv[argv.index(a) + 1] for a in argv if a == k or a.startswith(k + "=")), d)
    N, prec, split = int(arg("--N", 300)), int(arg("--prec", 200)), int(arg("--split", 1))
    if "--check" in argv:
        return cmd_check()
    if "--crude_sens" in argv:
        cmd_crude_sens((1e-4, 1e-3, 3e-3, 1e-2), N=N, prec=prec)
        return 0
    if "--scan" in argv:
        i = argv.index("--scan")
        cmd_scan(float(argv[i + 1]), argv[i + 2], N, prec)
        return 0
    if "--close" in argv:
        i = argv.index("--close")
        rel = float(argv[i + 1])
        K = float(argv[i + 2]) if i + 2 < len(argv) and not argv[i + 2].startswith("--") else 4.2
        ok, y, C, base, wb = close_at(rel, K, N, split, prec, verbose=True)
        return 0 if ok and not S2.BAD else 1
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
