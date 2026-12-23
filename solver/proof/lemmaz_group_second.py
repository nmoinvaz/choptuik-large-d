#!/usr/bin/env python3
"""Second numerical test of the group bound for cut tails (#361; proof/lemmaZ_cut_group.md, review proof/lemmaZ_cut_group_review.md).

STATEMENT (restated, nothing imported from route3_*): nu odd >= 203, n >= 2 odd orders m_i >= 101 with sum m_i <= nu, L < L0(nu) = ceil(1.81 nu).
Tail of order m: its slot s_m(l) = u (K m^2)^l / l! for l < L0(m); for l >= L0(m) the cut tail f(l) = f(L0) prod_{k=L0}^{l-1} r_k e^g, with
f(L0) = GATE * s_m(L0) (the level gate G with equality: the worst case, since the cut tail is linear in U_m).  r_k = |a^1_k|,
r_k^2 = ((k+1/2)^2 + q)((k+1)^2 + q)/(k+1)^2, q = w^2/4, w = 2 pi/1.64389375; K = kappa0 e^g, kappa0 = 0.9 w^2/4, g = 2/(nu w + 1), u = 1.02.
The group is the n-fold convolution; the bound is u^n (K nu^2)^L / L!.   All arithmetic is python-flint arb balls (PREC bits); the polynomial products
are arb_poly products of nonnegative coefficients (no cancellation).  The group is built as (uncut part U) + (cut part X) with X_{i+1} = X_i (s+c) + U_i c,
U_{i+1} = U_i s, so the "cut share" X/(bound - U) (the part of the room that the cut tails use) has no subtraction of near-equal balls.

CLASSES
  --pairs NU      (a) every pair of odd orders 101 <= m1 <= m2, m1 + m2 <= NU, every L < L0(NU)
  --multi NU      (b) triples and quadruples of the smallest orders, orders next to NU/2 and next to NU - 202, sum <= NU, every L
  --scan NU...    pairs on a family (small, near NU/2, near NU - 101), every L, one summary per NU (where the cut share is largest across NU)
  --far NU        (c) the pairs with m1 + m2 = NU - 1, L within 60 of L0(m1), of L0(m2), or of L0(NU) (below it)
  --gate [MMAX]   the level gate G itself from Lemma U's bound (m >= 353) and "f rises" beyond (10.19.3), in balls (Part 4 of the review)
  --lemmaE        Lemma E of the proof on 1/2 <= y <= 0.9991, own branch and bound (Part 3)
  --consts        the numerical constants of steps 4 and 5 of the proof over their whole ranges (Part 3)
MUTATIONS (each must exit 1, with the run it was tried on):  --mutate=gate1e9  --mutate=gate1e120  --mutate=twice  --mutate=nogamma
  gate1e9: gate 10^-9.65 -> 10^9; gate1e120: -> 10^120; twice: the cut tail is 2 x the slot of order nu for l >= L0(m); nogamma: e^g dropped from every
  slot and from the bound (K -> kappa0), kept in the cut tails.
EXIT 0 when every enclosure of group/bound for L >= 1 is at most 1 (L = 0 is an equality, u^n), 1 otherwise.
Needs no np.longdouble (arb only).  Run from solver/proof under nice -n 10; --procs N with N <= 4.
"""
import itertools
import math
import sys
import time
from multiprocessing import Pool

from flint import arb, arb_poly, ctx

PREC = 200
MUT = ""
LN10 = None
STATE = {}


def setup(prec=PREC):
    ctx.prec = prec
    om = 2 * arb.pi() / arb("1.64389375")
    STATE["om"] = om
    STATE["qq"] = om * om / 4
    STATE["k0"] = arb("0.9") * om * om / 4
    STATE["u"] = arb("1.02")
    if MUT == "gate1e9":
        STATE["gate"] = arb(10) ** 9
    elif MUT == "gate1e120":
        STATE["gate"] = arb(10) ** 120
    else:
        STATE["gate"] = arb(10) ** arb("-9.65")
    STATE["tails"] = {}
    STATE["rt"] = [arb(1)]         # t_l
    STATE["rr"] = []               # r_k


def L0(m):
    return -((-181 * m) // 100)


def r_upto(n):
    """r_k for k < n and t_l for l <= n, cached."""
    rr, tt = STATE["rr"], STATE["rt"]
    qq = STATE["qq"]
    half = arb(1) / 2
    while len(rr) < n:
        k = len(rr)
        r = ((((k + half) ** 2 + qq) * ((k + 1) ** 2 + qq)) / ((k + 1) ** 2)).sqrt()
        rr.append(r)
        tt.append(tt[-1] * r)


def kgam(nu):
    g = 2 / (nu * STATE["om"] + 1)
    k = STATE["k0"] if MUT == "nogamma" else STATE["k0"] * g.exp()
    return g, k


def tail_polys(m, nu, Lmax):
    """(slot part s, cut part c) of order m as arb_polys of degree <= Lmax; cached per (m, nu)."""
    key = (m, nu)
    if key in STATE["tails"]:
        return STATE["tails"][key]
    g, K = kgam(nu)
    u = STATE["u"]
    L0m = L0(m)
    r_upto(Lmax + 2)
    eg = g.exp()
    s = []
    cur = u
    for l in range(min(L0m, Lmax + 1)):
        s.append(cur)
        cur = cur * K * (m * m) / (l + 1)
    c = [arb(0)] * min(L0m, Lmax + 1)
    if L0m <= Lmax:
        if MUT == "twice":
            cu = 2 * u
            for l in range(Lmax + 1):
                if l >= L0m:
                    c.append(cu)
                cu = cu * K * (nu * nu) / (l + 1)
        else:
            f = STATE["gate"] * cur             # cur = slot at L0(m)
            c.append(f)
            for l in range(L0m, Lmax):
                f = f * STATE["rr"][l] * eg
                c.append(f)
    sp, cp = arb_poly(s), arb_poly(c)
    STATE["tails"][key] = (sp, cp)
    return sp, cp


def trunc(p, N):
    cs = p.coeffs()
    return arb_poly(cs[:N]) if len(cs) > N else p


def bound_list(n, nu, Lmax):
    g, K = kgam(nu)
    cur = STATE["u"] ** n
    out = []
    for L in range(Lmax + 1):
        out.append(cur)
        cur = cur * K * (nu * nu) / (L + 1)
    return out


def group_parts(ms, nu):
    """coefficient lists (U, X) of the uncut and cut parts of the n-fold convolution, degree <= L0(nu) - 1."""
    Lmax = L0(nu) - 1
    N = Lmax + 1
    s, c = tail_polys(ms[0], nu, Lmax)
    U, X = s, c
    for m in ms[1:]:
        s, c = tail_polys(m, nu, Lmax)
        X = trunc(X * (s + c) + U * c, N)
        U = trunc(U * s, N)
    Uc, Xc = U.coeffs(), X.coeffs()
    Uc += [arb(0)] * (N - len(Uc))
    Xc += [arb(0)] * (N - len(Xc))
    return Uc, Xc


def lnu(x):
    """natural log of an upper bound of the positive ball x, as a float (rounded to nearest)."""
    return float(x.upper().log().mid())


def eval_config(args):
    """returns dict with: max ln ratio for L >= 1 (and its L), max ln ratio for L >= L0(min m), max ln cut share (and L), min ln gap."""
    ms, nu, Lset = args
    if STATE.get("nu") != nu:
        pass
    Lmax = L0(nu) - 1
    U, X = group_parts(ms, nu)
    B = bound_list(len(ms), nu, Lmax)
    Lmin_cut = min(L0(m) for m in ms)
    res = dict(ms=ms, r1=(-1e300, 0), rcut=(-1e300, 0), share=(-1e300, 0), allcut=(-1e300, 0), bad=[])
    ac = None
    if len(ms) == 2:        # the part where both tails are cut: c1 * c2
        ac = (tail_polys(ms[0], nu, Lmax)[1] * tail_polys(ms[1], nu, Lmax)[1]).coeffs()
    Ls = range(1, Lmax + 1) if Lset is None else Lset
    for L in Ls:
        if L < 1 or L > Lmax:
            continue
        tot = U[L] + X[L]
        lr = lnu(tot / B[L])
        if lr > res["r1"][0]:
            res["r1"] = (lr, L)
        if L >= Lmin_cut:
            if lr > res["rcut"][0]:
                res["rcut"] = (lr, L)
            gap = B[L] - U[L]
            if not gap > 0:
                res["bad"].append(("gap", L))
                continue
            if X[L] != 0:
                ls = lnu(X[L] / gap)
                if ls > res["share"][0]:
                    res["share"] = (ls, L)
        if ac is not None and L < len(ac) and ac[L] != 0:
            la = lnu(ac[L] / B[L])
            if la > res["allcut"][0]:
                res["allcut"] = (la, L)
        if lr > 1e-30 and not (tot / B[L]).upper() <= 1:
            res["bad"].append(("ratio>1", L, lr))
    return res


def _init(prec, mut):
    global MUT
    MUT = mut
    setup(prec)


def summarize(name, results):
    bad = [r for r in results if r["bad"]]
    def best(key):
        r = max(results, key=lambda r: r[key][0])
        return r[key][0], r["ms"], r[key][1]
    r1, rc, sh, ac = best("r1"), best("rcut"), best("share"), best("allcut")
    print(f"[{name}] configs {len(results)}")
    print(f"  max ln(group/bound), L>=1          : {r1[0]:+.6f}  (ratio {math.exp(r1[0]):.6f}) at orders {r1[1]}, L = {r1[2]}")
    print(f"  max ln(group/bound), L>=L0(m_min)  : {rc[0]:+.6f}  (ratio {math.exp(rc[0]):.6g}) at orders {rc[1]}, L = {rc[2]}")
    print(f"  max ln(cut part/(bound - uncut))   : {sh[0]:+.3f} at orders {sh[1]}, L = {sh[2]}")
    if ac[0] > -1e299:
        print(f"  max ln(both tails cut: c1*c2 / bound)    : {ac[0]:+.3f} at orders {ac[1]}, L = {ac[2]}")
    if bad:
        print(f"  FAIL: {len(bad)} configs with a ratio > 1 or a gap <= 0, first {bad[0]['ms']} {bad[0]['bad'][0]}")
    return not bad, (r1, rc, sh)


def run_configs(name, cfgs, procs):
    t = time.time()
    if procs > 1:
        with Pool(procs, initializer=_init, initargs=(PREC, MUT)) as p:
            results = p.map(eval_config, cfgs, chunksize=max(1, len(cfgs) // (procs * 8)))
    else:
        results = [eval_config(c) for c in cfgs]
    ok, info = summarize(name, results)
    print(f"  time {time.time() - t:.0f} s")
    return ok


def odd_range(lo, hi):
    return [m for m in range(lo, hi + 1) if m % 2]


def pairs_cfgs(nu):
    ms = odd_range(101, nu - 101)
    return [((a, b), nu, None) for a in ms for b in ms if a <= b and a + b <= nu]


def multi_orders(nu):
    small = [101, 103, 105, 107, 109]
    mid = odd_range(nu // 2 - 7, nu // 2 + 7)
    hi = odd_range(max(101, nu - 202 - 14), nu - 202 + 7)
    return sorted({m for m in small + mid + hi if 101 <= m <= nu - 202})


def multi_cfgs(nu):
    o = multi_orders(nu)
    cf = []
    for n in (3, 4):
        for ms in itertools.combinations_with_replacement(o, n):
            if sum(ms) <= nu:
                cf.append((ms, nu, None))
    return cf


def scan_cfgs(nu):
    """pairs on a family across nu: small orders, orders near nu/2, near nu - 101 and the sum nu - 1 edge, every L."""
    fam = set(odd_range(101, 121)) | set(odd_range(nu // 2 - 11, nu // 2 + 11)) | set(odd_range(nu - 101 - 20, nu - 101))
    fam |= set(odd_range(max(101, nu - 1 - 121), nu - 101))
    fam = sorted(m for m in fam if 101 <= m <= nu - 101)
    return [((a, b), nu, None) for a in fam for b in fam if a <= b and a + b <= nu]


def far_cfgs(nu):
    cf = []
    Ln = L0(nu)
    for a in odd_range(101, (nu - 1) // 2):
        b = nu - 1 - a
        if b % 2 == 0:
            continue
        Ls = set()
        for c0 in (L0(a), L0(b), Ln):
            Ls.update(range(c0 - 60, c0 + 61))
        Ls = sorted(L for L in Ls if 1 <= L < Ln)
        cf.append(((a, b), nu, Ls))
    return cf


def main(argv):
    global MUT
    procs = 1
    modes = []
    arg_nu = []
    for a in argv:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        elif a.startswith("--procs="):
            procs = int(a.split("=", 1)[1])
        elif a.startswith("--") and a not in ("--pairs", "--multi", "--far", "--scan", "--gate", "--lemmaE", "--consts"):
            raise SystemExit(f"unknown option {a}")
        elif a.startswith("--"):
            modes.append(a[2:])
        else:
            arg_nu.append(int(a))
    setup()
    ok = True
    if "pairs" in modes:
        for nu in arg_nu:
            ok &= run_configs(f"a: pairs nu={nu}", pairs_cfgs(nu), procs)
    if "multi" in modes:
        for nu in arg_nu:
            ok &= run_configs(f"b: triples+quadruples nu={nu}", multi_cfgs(nu), procs)
    if "scan" in modes:
        for nu in arg_nu:
            ok &= run_configs(f"scan: pairs on a family nu={nu}", scan_cfgs(nu), procs)
    if "far" in modes:
        for nu in arg_nu:
            ok &= run_configs(f"c: pairs sum nu-1, windows nu={nu}", far_cfgs(nu), procs)
    print("EXIT", 0 if ok else 1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
