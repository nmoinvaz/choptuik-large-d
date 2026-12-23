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
  --pairs=NU,NU   (a) every pair of odd orders 101 <= m1 <= m2, m1 + m2 <= NU, every L < L0(NU)
  --multi=NU,NU   (b) triples and quadruples of the smallest orders, orders next to NU/2 and next to NU - 202, sum <= NU, every L
  --scan=NU,NU    pairs on a family (small, near NU/2, near NU - 101), every L, one summary per NU (where the cut share is largest across NU)
  --far=NU        (c) the pairs with m1 + m2 = NU - 1, L within 60 of L0(m1), of L0(m2), or of L0(NU) (below it)
  --gate[=MMAX] CRUDE.pkl TABLE.pkl   the level gate G itself from Lemma U's bound (m >= 353) and "f rises" beyond (10.19.3), in balls (Part 4 of the review)
  --F             the scalar inequality (F) of step 5 in balls: every (k, m_S) at nu <= 737, lattices to 10^300 + 1
  --l2            (L2) of the proof, subset by subset, against the true cut part
  --crit          the largest gate for which the group bound still holds (bisection)
  --lemmaE        Lemma E of the proof on 1/2 <= y <= 0.9991, own branch and bound (Part 3)
  --consts        the numerical constants of steps 4 and 5 of the proof over their whole ranges (Part 3)
MUTATIONS (--mutate=NAME; exit codes measured in the review):  gate1e9 (group: exit 0, the claim does not need the gate; --F: exit 1)  gate1e120 (1)  twice (1)  nogamma (0, predicted)
  lemE_rest, lemE_T (--lemmaE: 1)  l2_dec (--l2: 1)  gate_need970, gate_K10 (--gate: 1)  consts_stirling, consts_063 (--consts: 1)
  gate1e9: gate 10^-9.65 -> 10^9; gate1e120: -> 10^120; twice: the cut tail is 2 x the slot of order nu for l >= L0(m); nogamma: e^g dropped from every
  slot and from the bound (K -> kappa0), kept in the cut tails.
EXIT 0 when every enclosure of group/bound for L >= 1 is at most 1 (L = 0 is an equality, u^n), 1 otherwise.
--gate reads two pickles of the first author's tables (shared: Crude's levels for m <= 351, X_99(0)); nothing else here reads a file.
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


# ------------------------------------------------------------------------------------------------------------ the level gate G (Part 4)
def unt(t):
    m, e, r, re = t
    return arb(m) * arb(2) ** e + arb(0, arb(r) * arb(2) ** re)


def load_levels(crude_pkl, table_pkl):
    """Crude's levels (read from the shared pickle, a data file of the first author) and X_99(0): shared inputs, not recomputed here."""
    import pickle
    cd = pickle.load(open(crude_pkl, "rb"))
    tb = pickle.load(open(table_pkl, "rb"))
    crude = {nu: dict(j0=v["j0"], Q=unt(v["Q"]), C2=unt(v["C2"]), Xl=[unt(x) for x in v["Xl"]]) for nu, v in cd.items()}
    return crude, unt(tb["X"][99][0]).upper()


def U_level(crude, m):
    """sup of |u_m| for l >= L0(m): Crude's pointwise level for m <= 351, Lemma U's bound x_h 4.2^m / m^2 above."""
    if m <= 351:
        c = crude[m]
        L = L0(m)
        U = c["Q"] + c["C2"] / (max(L, c["j0"]) - 1)
        for l in range(L, c["j0"]):
            U = max(U, c["Xl"][l])
        return U.upper()
    return arb("0.27018") * arb("4.2") ** m / arb(m) ** 2


def log10f(m, x99, lt, UL):
    """log10 of T_m(L0(m)) / (t_L0 U_m), T_m(l) = C q^(m/2) (99/m)^2 u kappa0^l m^(2l)/l!, C = X_99(0) q^(-99/2), q = 0.035"""
    q = arb("0.035")
    Lm = L0(m)
    lnT = x99.log() + (arb(m) - 99) / 2 * q.log() + 2 * (arb(99) / m).log() + STATE["u"].log() + Lm * STATE["k0"].log() \
        + 2 * Lm * arb(m).log() - arb(Lm + 1).lgamma()
    return (lnT - lt[Lm] - UL.log()) / arb(10).log()


def gate_run(crude_pkl, table_pkl, mmax):
    setup()
    crude, x99 = load_levels(crude_pkl, table_pkl)
    n = L0(mmax) + 3
    r_upto(n)
    lt = [arb(0)]
    for k in range(n):
        lt.append(lt[-1] + STATE["rr"][k].log())
    need = arb("9.70") if MUT == "gate_need970" else arb("9.65")
    worst, arg = None, None
    prev = None
    nonrise = []
    fs = {}
    for m in range(101, mmax + 1, 2):
        f = log10f(m, x99, lt, U_level(crude, m))
        fs[m] = f
        if worst is None or f.lower() < worst:
            worst, arg = f.lower(), m
    for m in range(353, mmax - 1, 2):
        if not fs[m + 2].lower() >= fs[m].upper():
            nonrise.append(m)
    print(f"gate G, own code: min over odd m in [101, {mmax}] of log10 T_m(L0)/(t_L0 U_m) >= {float(worst.mid()):.5f} at m = {arg} (needs {need}); "
          f"{'ok' if worst >= need else 'FAILS'}")
    print(f"  X_99(0) = {x99.str(8, radius=False)} (shared with the first script: read from the pickle)")
    for m in (101, 103, 351, 353, 551, 1001, 2001, 6001):
        if m in fs:
            print(f"  log10 f({m}) = {float(fs[m].mid()):.4f}")
    print(f"  m in [353, {mmax}] where f is not shown to rise (balls overlap or f falls): {nonrise[:10]} ({len(nonrise)} of {(mmax - 353) // 2})")
    ok = bool(worst >= need)
    # closed argument "f rises" for odd nu >= nu0: f(nu+2)/f(nu) >= q K^-2 (1 + 2/nu)^(2 c nu) (kappa0/(c + 1/(nu+2))^2)^(b - a), b - a >= 3
    q, Kk, c = arb("0.035"), arb("10" if MUT == "gate_K10" else "4.2"), arb("1.81")
    k0 = STATE["k0"]
    for nu0 in (353, 551, 6001):
        low = q / Kk ** 2 * (1 + arb(2) / nu0) ** (2 * c * nu0) * (k0 / (c + arb(1) / (nu0 + 2)) ** 2) ** 3
        print(f"  closed lower bound of f(nu+2)/f(nu) at nu = {nu0}: {float(low.lower().mid()):.4f} (>= 1: {bool(low >= 1)})")
        ok &= bool(low >= 1)
    # monotone in nu: both factors increase with nu, so the value at nu0 bounds every nu >= nu0
    # exact ratios, own code, for a sample of nu beyond mmax (U_m = Lemma U's bound)
    worstR = None
    for nu in range(mmax, mmax + 2000, 2):
        n2 = L0(nu + 2) + 3
        if len(lt) < n2:
            r_upto(n2)
            while len(lt) < n2 + 1:
                lt.append(lt[-1] + STATE["rr"][len(lt) - 1].log())
        d = log10f(nu + 2, x99, lt, U_level(crude, nu + 2)) - log10f(nu, x99, lt, U_level(crude, nu))
        if worstR is None or d.lower() < worstR[0]:
            worstR = (d.lower(), nu)
    print(f"  exact log10 f(nu+2) - log10 f(nu) over odd nu in [{mmax}, {mmax + 2000}): min {float(worstR[0].mid()):.5f} at nu = {worstR[1]} (must be >= 0)")
    ok &= bool(worstR[0] >= 0)
    return ok


# ------------------------------------------------------------------------------------------------------------ Lemma E (Part 3)
def xi_const():
    return arb("1.81") / STATE["k0"].sqrt()


def _nzlz(z):
    """upper bound ball of -z ln z for a ball z >= 0 (z may contain 0)"""
    if z.lower() > 0:
        return -z * z.log()
    zu = z.upper()
    if zu <= arb(1) / arb(1).exp():
        return -zu * zu.log() if zu > 0 else arb(0)
    return arb(1) / arb(1).exp()


def lemmaE_box(y, x, xi):
    """upper bound ball of max over X in [x, xi] of E(y, x, X; lambda = min(x, y)) - T(y) on the ball box (y, x).
    E = X ln X + x ln x - (X-x) ln(X-x) - 2 l ln l - 2x + 2 l + 2 l ln y + 2 (X-x) ln(1-y)  (l = lambda), T = -xi y (ln(1/y) + (1-y)/2)."""
    norest = MUT == "lemE_rest"
    ly1 = arb(0) if norest else (1 - y).log()
    T = -xi * y * (-y.log() + (1 - y) / 2)
    if MUT == "lemE_T":
        T = T * 6 / 5
    x_lt_y = x.upper() < y.lower()
    Xs = x / (y * (2 - y))

    def E(X):
        z = X - x
        base = X * X.log() + x * x.log() + _nzlz(z) + 2 * z * ly1 - 2 * x
        if x_lt_y:                      # lambda = x:  -2x ln x + 2x + 2x ln y  with the -2x above replaced
            return base + 2 * x + 2 * x * y.log() - 2 * x * x.log()
        return base + 2 * y             # lambda = y (the maximum over lambda; also an upper bound when the box straddles x = y)

    def V():
        # the maximum over all X >= x of E (closed form), valid as an upper bound whatever xi is
        if norest:
            return None
        if x_lt_y:
            return x * (y / (2 - y)).log()
        return x * (x * x / (y * (2 - y))).log() - 2 * x + 2 * y

    if Xs.upper() <= xi and V() is not None:
        F = V()
    elif Xs.lower() >= xi or V() is None:
        F = E(xi)
    else:
        F = V()
    return F - T


def lemmaE_run(ylo, yhi, maxbox=4_000_000):
    setup()
    xi = xi_const()
    ylo, yhi = arb(ylo), arb(yhi)
    stack = [(ylo, yhi, arb(0), arb(1), 0)]
    nbox, worst, depth = 0, None, 0
    fails = []
    while stack:
        a, b, s0, s1, d = stack.pop()
        y = arb(0, 1) * 0 + (a + b) / 2 + arb(0, (b - a) / 2)
        sm = (s0 + s1) / 2 + arb(0, (s1 - s0) / 2)
        x = xi * (y + sm * (1 - y))
        g = lemmaE_box(y, x, xi)
        nbox += 1
        depth = max(depth, d)
        ub = g.upper()
        if ub < 0:
            if worst is None or ub > worst[0]:
                worst = (ub, a, b, s0, s1)
            continue
        if nbox > maxbox or d > 60:
            fails.append((float(a.mid()), float(b.mid()), float(s0.mid()), float(s1.mid()), float(ub.mid())))
            if len(fails) > 5:
                break
            continue
        # bisect the dimension with the larger relative width
        if (b - a) / (1 - a + arb("1e-12")) >= (s1 - s0) * (1 - b) / (1 - a + arb("1e-12")) * 0 + (s1 - s0) * 0.5:
            m = (a + b) / 2
            stack += [(a, m, s0, s1, d + 1), (m, b, s0, s1, d + 1)]
        else:
            m = (s0 + s1) / 2
            stack += [(a, b, s0, m, d + 1), (a, b, m, s1, d + 1)]
    return nbox, worst, fails, depth


def lemmaE_main(ylo=0.5, yhi=0.9991):
    nbox, worst, fails, depth = lemmaE_run(ylo, yhi)
    if fails:
        print(f"Lemma E on y in [{ylo}, {yhi}]: FAILS, {len(fails)}+ boxes with upper bound >= 0 (first: y~{fails[0][0]:.6f}, s~{fails[0][2]:.4f}, bound {fails[0][4]:+.3e}); {nbox} boxes")
        return False
    print(f"Lemma E on y in [{ylo}, {yhi}] (x = xi (y + s (1-y)), s in [0,1]; maximum over X by concavity): {nbox} boxes, depth {depth}, "
          f"every box has max(E) - T <= {float(worst[0].mid()):.3e} (least negative; at y in [{float(worst[1].mid()):.5f}, {float(worst[2].mid()):.5f}])")
    return True


# ------------------------------------------------------------------------------------------------------------ the scalar inequality (F) and its constants (Part 3)
def lnbinom(n, k):
    return (arb(n + 1).lgamma() - arb(k + 1).lgamma() - arb(n - k + 1).lgamma())


def F_margin(nu, k, mS):
    """saving minus cost of (F), proof/lemmaZ_cut_group.md step 5, with the worst n = k + floor(T/101) and the least Lambda = c m_S (all costs fall in Lambda)."""
    c = arb("1.81")
    k0 = STATE["k0"]
    q = k0.sqrt() * nu                      # q = sqrt(kappa0) nu of the proof (not the template's 0.035)
    T = nu - mS
    y = arb(mS) / nu
    Lam = c * mS
    delta = arb(202) * (nu - 101) / (arb(nu) * nu)
    Phi = 1 - (1 - delta) ** Lam
    n = k + T // 101
    if n < 2:
        return None
    save = -STATE["gate"].log() * k + c * mS * ((1 / y).log() + (1 - y) / 2)
    cost = (c * T + 1).log() + (q / Lam).log() + (k - 1) * ((c * nu + k) / Lam).log() + arb(n).log() + lnbinom(n, k) + (1 / Phi).log() + arb("0.001")
    return save - cost


def check_F(nus_all, nus_lat):
    setup()
    worst = None
    cnt = 0
    for nu in nus_all:
        for k in range(1, nu // 101 + 1):
            for mS in range(101 * k, nu + 1):
                m = F_margin(nu, k, mS)
                if m is None:
                    continue
                cnt += 1
                lo = m.lower()
                if worst is None or lo < worst[0]:
                    worst = (lo, nu, k, mS)
    for nu in nus_lat:
        kmax = nu // 101
        ks = sorted({k for k in [1, 2, 3, 4, 5, 6, 8, 12, 16, 32, 64, 128, 1000, 10 ** 6, kmax // 2, kmax] if 1 <= k <= kmax})
        for k in ks:
            lo_m, hi_m = 101 * k, nu
            pts = {hi_m - d for d in (0, 1, 2, 3, 4, 100, 101, 102, 202, 203) if hi_m - d >= lo_m}
            pts |= {lo_m + d for d in (0, 1, 2, 100, 101) if lo_m + d <= hi_m}
            span = max(hi_m - lo_m, 1)
            for i in range(0, 400):
                v = lo_m + int(math.exp(math.log(span) * i / 399)) - 1 if span > 1 else lo_m
                pts.add(min(max(v, lo_m), hi_m))
                pts.add(max(lo_m, hi_m - (int(math.exp(math.log(span) * i / 399)) - 1)))
            for mS in sorted(pts):
                m = F_margin(nu, k, mS)
                if m is None:
                    continue
                cnt += 1
                lo = m.lower()
                if worst is None or lo < worst[0]:
                    worst = (lo, nu, k, mS)
    return cnt, worst


def F_main():
    nus_all = [203, 253, 303, 353, 553, 737]
    nus_lat = [1437, 2001, 5001, 10 ** 4 + 1, 10 ** 5 + 1, 10 ** 6 + 1, 10 ** 9 + 1, 10 ** 30 + 1, 10 ** 100 + 1, 10 ** 300 + 1]
    t = time.time()
    cnt, worst = check_F(nus_all, nus_lat)
    ok = bool(worst[0] > 0)
    print(f"(F): {cnt} points (every (k, m_S) at nu in {nus_all}, lattices at nu in 1437 .. 10^300+1); least margin {float(worst[0].mid()):.3f} nats "
          f"at nu = {worst[1]}, k = {worst[2]}, m_S = {worst[3]}; {'ok' if ok else 'FAILS'} ({time.time() - t:.0f} s)")
    return ok


def consts_main(trials=300000, seed=7):
    """the numerical constants of steps 4 and 5 of the proof, each over its whole range; own code, exact lgamma (no Stirling) for the first."""
    import random
    setup()
    rnd = random.Random(seed)
    ok = True
    c = 1.81
    k0 = float(STATE["k0"].mid())
    sk = math.sqrt(k0)
    xi = c / sk
    # 1. ln(summand) <= q T(y) + ln(q/Lambda) + 0.001, the summand of (L2) without Phi, on random integer sets (exact lgamma)
    worst1 = (-1e9, None)
    worst1b = (-1e9, None)
    for _ in range(trials):
        nu = rnd.choice([203, 253, 303, 553, 1437, 3001, 10 ** 4 + 1, 10 ** 5 + 1]) if rnd.random() < 0.5 else 2 * rnd.randrange(101, 30000) + 1
        k = rnd.choice([1, 1, 2, 2, 3, 4, 5])
        if 101 * k > nu:
            continue
        mS = rnd.choice([101 * k, nu - 1, nu, rnd.randrange(101 * k, nu + 1), int(101 * k * (1 + 3 * rnd.random()))])
        mS = min(max(mS, 101 * k), nu)
        if k == 1:
            Lam = L0(mS)
        else:
            parts = [101] * k
            rest = mS - 101 * k
            for i in range(k - 1):
                d = rnd.randrange(0, rest + 1) if rnd.random() < 0.5 else 0
                parts[i] += d
                rest -= d
            parts[-1] += rest
            Lam = sum(L0(m) for m in parts)
        Lmax = L0(nu) - 1
        if Lam > Lmax:
            continue
        l = rnd.choice([Lam, Lmax, rnd.randrange(Lam, Lmax + 1), Lam + rnd.randrange(0, min(5, Lmax - Lam) + 1)])
        L = rnd.choice([l, Lmax, rnd.randrange(l, Lmax + 1)])
        y = mS / nu
        R = L - l
        if y >= 1 and R > 0:
            continue
        lg = math.lgamma
        lns = lg(L + 1) - lg(l + 1) - lg(R + 1) + 2 * lg(l + 1) - 2 * lg(Lam + 1) + (Lam - l) * math.log(k0 * nu * nu) + 2 * Lam * math.log(y) \
            + (2 * R * math.log(1 - y) if R > 0 else 0.0)
        q = sk * nu
        lam, x, X = Lam / q, l / q, L / q
        lam_eff = lam
        # E at lambda = Lam/q (not the maximum over lambda)
        xl = lambda z: z * math.log(z) if z > 0 else 0.0
        E = xl(X) + xl(x) - xl(X - x) - 2 * xl(lam) - 2 * x + 2 * lam + 2 * lam * math.log(y) + (2 * (X - x) * math.log(1 - y) if R > 0 else 0.0)
        c0 = -0.002 if MUT == "consts_stirling" else 0.001
        d1 = lns - (q * E + math.log(q / Lam) + c0)
        Ty = -xi * y * (math.log(1 / y) + (1 - y) / 2)
        d2 = lns - (q * Ty + math.log(q / Lam) + 0.001)
        if d1 > worst1[0]:
            worst1 = (d1, (nu, mS, Lam, l, L))
        if d2 > worst1b[0]:
            worst1b = (d2, (nu, mS, Lam, l, L))
    print(f"1. Stirling step (own lgamma): max ln(summand) - (qE + ln(q/Lambda) + 0.001) = {worst1[0]:+.5f} at (nu, m_S, Lambda, l, L) = {worst1[1]};  "
          f"max ln(summand) - (q T(y) + ln(q/Lambda) + 0.001) = {worst1b[0]:+.5f} at {worst1b[1]}  (<= 0 needed)")
    ok &= worst1[0] <= 0 and worst1b[0] <= 0
    # 2. q/Lambda <= 1.01/y and (c nu + k)/Lambda <= 1.01/y, Lambda >= c m_S, k <= nu/101
    r1 = 1 / float(xi)
    r2 = 1 + 1 / (101 * c)
    print(f"2. q/Lambda * y <= 1/xi = {r1:.5f}; (c nu + k)/Lambda * y <= 1 + 1/(101 c) = {r2:.5f}; both <= 1.01: {max(r1, r2) <= 1.01}")
    ok &= max(r1, r2) <= 1.01
    # 3. Phi(Lambda) >= 0.63 min(1, 183 y)  (Lambda >= c y nu; delta = 202 (nu-101)/nu^2)
    worst3 = None
    for nu in [203, 205, 253, 303, 403, 553, 1001, 10 ** 4 + 1, 10 ** 6 + 1, 10 ** 12 + 1]:
        for i in range(0, 600):
            y = (101 / nu) * math.exp(math.log(nu / 101) * i / 599)
            Lam = c * y * nu
            delta = 202 * (nu - 101) / nu ** 2
            Phi = -math.expm1(Lam * math.log1p(-delta))
            rr = Phi / ((0.9 if MUT == "consts_063" else 0.63) * min(1.0, 183 * y))
            if worst3 is None or rr < worst3[0]:
                worst3 = (rr, nu, y)
    print(f"3. min over nu, y of Phi(c y nu) / (0.63 min(1, 183 y)) = {worst3[0]:.4f} at nu = {worst3[1]}, y = {worst3[2]:.4g} (>= 1 needed); 202 c (1 - 101/203) = {202 * c * (1 - 101 / 203):.3f} >= 183")
    ok &= worst3[0] >= 1
    # 4-8 algebra
    print(f"4. 1 - (k+2)/(c 101 k) >= 1 - 3/(c 101) = {1 - 3 / (c * 101):.5f} >= 0.98: {1 - 3 / (c * 101) >= 0.98}")
    print(f"5. 0.98 c 101 = {0.98 * c * 101:.3f} >= 179; L0(101) = {L0(101)} (183 per tail)")
    gmin = min(-y * math.log(y) for y in (1 / math.e, 0.5))
    print(f"6. min of g(y) = y ln(1/y) on [1/e, 1/2] = {gmin:.5f} (at y = 1/2: (ln 2)/2); 0.98 c g = {0.98 * c * gmin:.4f} >= 0.6: {0.98 * c * gmin >= 0.6}")
    print(f"7. c y / 2 at y = 1/2: {c / 4:.4f} >= 0.45: {c / 4 >= 0.45}")
    print(f"8. 9.65 ln 10 = {9.65 * math.log(10):.5f}  (the proof writes 22.22: 5e-5 k too large, no effect)")
    ok &= 0.98 * c * 101 >= 179 and 0.98 * c * gmin >= 0.6 and c / 4 >= 0.45
    # 9. y > 1/2, T >= 101: exact cost <= ln(1.81 T + 1) + 0.02 T + 2.7 k + 1.9 ; and 0.43 T - ln(1.81 T + 1)
    worst9 = None
    for nu in [203, 303, 553, 1437, 10 ** 4 + 1, 10 ** 6 + 1, 10 ** 12 + 1]:
        for k in (1, 2, 3, 5, 10, 50):
            for T in sorted({101, 102, 103, 150, 202, 303, 500, nu // 4, nu // 3, nu // 2 - 1}):
                if T < 101 or T >= nu / 2 or 101 * k > nu - T:
                    continue
                mS = nu - T
                y = mS / nu
                if y <= 0.5:
                    continue
                n = k + T // 101
                Lam = c * mS
                q = sk * nu
                delta = 202 * (nu - 101) / nu ** 2
                Phi = -math.expm1(Lam * math.log1p(-delta))
                cost = math.log(c * T + 1) + math.log(q / Lam) + (k - 1) * math.log((c * nu + k) / Lam) + math.log(n) \
                    + (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)) + math.log(1 / Phi) + 0.001
                bound = math.log(c * T + 1) + 0.02 * T + 2.7 * k + 1.9
                if worst9 is None or cost - bound > worst9[0]:
                    worst9 = (cost - bound, nu, k, T)
    print(f"9. cost - (ln(1.81 T + 1) + 0.02 T + 2.7 k + 1.9) over the grid: max {worst9[0]:+.3f} at nu = {worst9[1]}, k = {worst9[2]}, T = {worst9[3]} (<= 0 needed)")
    ok &= worst9[0] <= 0
    Ts = [1 + i * 0.001 for i in range(0, 20000)]
    mn = min(0.43 * T - math.log(1.81 * T + 1) for T in Ts)
    print(f"11. min over T >= 0 of 0.43 T - ln(1.81 T + 1) = {mn:.4f}  (the proof writes >= -0.67: false as a global inequality by 0.005, and harmless: for T >= 101 it is {0.43 * 101 - math.log(1.81 * 101 + 1):.2f})")
    # 12. facts on r_k: r_k <= k + 1 from k = 7 on, r_k >= k + 1/2, r increasing from k = 1; kappa0 > c^2; the vertex of sum m^2
    r_upto(4000)
    rr = STATE["rr"]
    qq = STATE["qq"]
    first_bad = max(k for k in range(0, 60) if not rr[k] <= k + 1)
    allok = all(rr[k] <= k + 1 for k in range(first_bad + 1, 4000))
    x = arb(8)
    cub = lambda x: x ** 3 - (arb(1) / 4 + 2 * qq) * x ** 2 + qq * x - qq * (arb(1) / 4 + qq)
    d1 = 3 * x ** 2 - 2 * (arb(1) / 4 + 2 * qq) * x + qq
    print(f"12. r_k <= k+1 for every k in ({first_bad}, 4000) in balls: {allok}; the cubic (k+1)^3 - (1/4+2q)(k+1)^2 + q(k+1) - q(1/4+q) at k = 7 is {float(cub(x).mid()):.1f} > 0 "
          f"and its derivative {float(d1.mid()):.1f} > 0 (convex beyond), so r_k <= k+1 for all k >= 7; false at k = {first_bad}")
    print(f"    r_k >= k+1/2 (k < 4000): {all(rr[k] >= k + arb(1) / 2 for k in range(4000))}; r_(k+1) >= r_k for k in [1, 4000): {all(rr[k + 1] >= rr[k] for k in range(1, 3999))}; r_0 = {float(rr[0].mid()):.3f} > r_1 = {float(rr[1].mid()):.3f}")
    xi_b = xi_const()
    print(f"    kappa0 = {float(STATE['k0'].mid()):.5f} > c^2 = 3.2761: {bool(STATE['k0'] > arb('3.2761'))}; xi = c/sqrt(kappa0) = {float(xi_b.mid()):.6f}")
    worst_rho = (-1, None)
    for nu in (203, 253, 303, 405, 553, 1001):
        ms = [m for m in range(101, nu + 1, 2)]
        for n in (2, 3, 4):
            def rec(prefix, left, depth):
                if depth == n:
                    return sum(m * m for m in prefix)
                best = 0
                for m in ms:
                    if m >= (prefix[-1] if prefix else 0) and m <= left - 101 * (n - depth - 1):
                        best = max(best, rec(prefix + [m], left - m, depth + 1))
                return best
            if 101 * n > nu:
                continue
            best = rec([], nu, 0)
            rho = best / nu ** 2
            one_minus_delta = 1 - 202 * (nu - 101) / nu ** 2
            if rho - one_minus_delta > worst_rho[0] or worst_rho[1] is None:
                worst_rho = (rho - one_minus_delta, (nu, n))
    print(f"    max over orders of sum m_i^2 / nu^2 minus (1 - delta): {worst_rho[0]:+.2e} at (nu, n) = {worst_rho[1]} (<= 0 needed; 0 = the vertex (101, nu - 101) for n = 2)")
    return bool(ok) and allok and worst_rho[0] <= 1e-12


def l2_main():
    """(L2) of the proof, subset by subset: the true cut part r_S (cut tails of S at the gate, full slots for the rest, all in balls) against
    D_S = 10^-9.65k sum_l Phi_k(l) y_S^(2 Lambda) binom(L,l) (l!/Lambda!)^2 (kappa0 nu^2)^(Lambda-l) (1-y_S)^(2(L-l)).  float64 logs for D_S."""
    import numpy as np
    from math import lgamma
    setup()
    k0f = float(STATE["k0"].mid())
    lg10 = math.log(10)
    cases = [(203, (101, 101)), (253, (101, 151)), (253, (125, 127)), (303, (101, 101, 101)), (303, (101, 201)), (353, (101, 101, 151)), (403, (101, 103, 105, 107))]
    worst = (-1e9, None)
    for nu, ms in cases:
        Lmax = L0(nu) - 1
        g, K = kgam(nu)
        r_upto(Lmax + 2)
        Bn = bound_list(len(ms), nu, Lmax)
        cuts = {m: tail_polys(m, nu, Lmax)[1] for m in ms}
        full = {}
        for m in ms:
            cur, lst = STATE["u"], []
            for l in range(Lmax + 1):
                lst.append(cur)
                cur = cur * K * (m * m) / (l + 1)
            full[m] = arb_poly(lst)
        n = len(ms)
        for mask in range(1, 2 ** n):
            S = [i for i in range(n) if mask >> i & 1]
            poly = arb_poly([1])
            for i in range(n):
                poly = trunc(poly * (cuts[ms[i]] if i in S else full[ms[i]]), Lmax + 1)
            co = poly.coeffs()
            k = len(S)
            mS = sum(ms[i] for i in S)
            Lam = sum(L0(ms[i]) for i in S)
            y = mS / nu
            for L in range(Lam, Lmax + 1):
                if L >= len(co) or co[L] == 0:
                    continue
                lr = lnu(co[L] / Bn[L])
                ls = np.arange(Lam, L + 1)
                lf = np.array([lgamma(x + 1) for x in ls])
                lLam = lgamma(Lam + 1)
                Phi = np.zeros(len(ls))
                for i in range(1, k):
                    Phi += np.log((ls + i) / (Lam + i))
                lt = (-9.65 * lg10 * k + Phi + 2 * Lam * math.log(y) + (lgamma(L + 1) - lf - np.array([lgamma(L - x + 1) for x in ls]))
                      + 2 * (lf - lLam) + (Lam - ls) * math.log(k0f * nu * nu) + (2 * (L - ls) * math.log(1 - y) if y < 1 else 0 * ls))
                mx = lt.max()
                lD = mx + math.log(np.exp(lt - mx).sum())
                if MUT == "l2_dec":
                    lD -= 0.01
                d = lr - lD
                if d > worst[0]:
                    worst = (d, (nu, ms, tuple(S), L))
    print(f"(L2) subset by subset, {len(cases)} orders sets at nu = 203 .. 403: max ln(r_S / D_S) = {worst[0]:+.5f} at (nu, orders, S, L) = {worst[1]}  (<= 0 needed; = 0 at L = Lambda_S, S = one tail: the bound is tight there)")
    return worst[0] <= 1e-9


def crit_main():
    """the largest gate (as 10^e) for which the group bound still holds, per order set, by bisection on e (the claim itself, in balls)"""
    setup()
    out = []
    for nu, ms in [(203, (101, 101)), (303, (101, 201)), (553, (101, 451)), (553, (275, 277)), (553, (101, 101, 351)), (1437, (101, 1335)), (3001, (101, 2899))]:
        def fails(e):
            STATE["gate"] = arb(10) ** e
            STATE["tails"] = {}
            r = eval_config((ms, nu, None))
            return bool(r["bad"])
        lo, hi = -10.0, 400.0
        if not fails(hi):
            out.append((nu, ms, None))
            continue
        for _ in range(30):
            mid = (lo + hi) / 2
            if fails(mid):
                hi = mid
            else:
                lo = mid
        out.append((nu, ms, lo))
        print(f"nu = {nu}, orders {ms}: the group bound holds for every gate up to 10^{lo:.1f} (the proof's gate is 10^-9.65)")
    return all(o[2] is not None and o[2] > -9.65 for o in out)


def main(argv):
    global MUT
    procs = 1
    opts = {}
    pkls = []
    for a in argv:
        if a.startswith("--mutate="):
            MUT = a.split("=", 1)[1]
        elif a.startswith("--procs="):
            procs = int(a.split("=", 1)[1])
        elif a.startswith("--"):
            k, _, v = a[2:].partition("=")
            if k not in ("pairs", "multi", "far", "scan", "gate", "lemmaE", "consts", "F", "l2", "crit"):
                raise SystemExit(f"unknown option {a}")
            opts[k] = [int(x) for x in v.split(",")] if v else []
        elif a.endswith(".pkl"):
            pkls.append(a)
        else:
            raise SystemExit(f"unknown argument {a}")
    setup()
    ok = True
    for nu in opts.get("pairs", []):
        ok &= run_configs(f"a: pairs nu={nu}", pairs_cfgs(nu), procs)
    for nu in opts.get("multi", []):
        ok &= run_configs(f"b: triples+quadruples nu={nu}", multi_cfgs(nu), procs)
    for nu in opts.get("scan", []):
        ok &= run_configs(f"scan: pairs on a family nu={nu}", scan_cfgs(nu), procs)
    for nu in opts.get("far", []):
        ok &= run_configs(f"c: pairs sum nu-1, windows nu={nu}", far_cfgs(nu), procs)
    if "crit" in opts:
        ok &= crit_main()
    if "l2" in opts:
        ok &= l2_main()
    if "consts" in opts:
        ok &= consts_main()
    if "F" in opts:
        ok &= F_main()
    if "lemmaE" in opts:
        ok &= lemmaE_main()
    if "gate" in opts:
        ok &= gate_run(pkls[0], pkls[1], opts["gate"][0] if opts["gate"] else 6001)
    print("EXIT", 0 if ok else 1)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
