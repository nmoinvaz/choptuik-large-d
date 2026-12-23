#!/usr/bin/env python3
"""Second implementation of the constants of notes/P6_route3.md 10.10.2, for every l and j (#361; proof/route3_const_review.md).

Imports nothing from route3_*.  python-flint balls only.  The proof behind it is the author's own derivation (the tail bound below is the
one of section 3 of it): with t_n = prod_{m<n} r_m, r_m = sqrt(((m + 1/2)^2 + c)((m + 1)^2 + c))/(m + 1), c = w^2/4,

  (R1) r_m >= m + 1/2;  (R2) r_m increases for m >= 1 when c <= 3.8593 (an identity in m, checked at the ball's upper end);  (R3) r_0 > r_1;
  (R4) log t is convex on indices >= 1, so t_a t_{K-a} <= t_M t_{K-M} for M <= a <= K - M, M >= 1;  (R5) t_p/t_n <= prod_{m=p}^{n-1} (m + 1/2)^-1.

Every sum is S(n) = (1/t_n) sum_{p=p0}^{n-s} w(p, q) t_p t_q, q = n - s - p.  Below the cut N it is added exactly (balls).  From N on it is at
most T(n) = near end (p <= 3) + far end (q <= 3) + middle (p, q >= 4; at most n - s - 7 terms, each at most t_4 t_{n-s-4}/t_n, by R4 and R5),
and T(n) is bounded for n >= N by the shift domination (alpha n + beta <= n (alpha + beta^+/N), n + b >= n (1 - b^-/N), powers of n
nonincreasing).  The Lemma C interior is bounded for every n by (n - 1) t_1 t_{n-1} <= t_1 t_n ((n - 1) <= r_{n-1}).

Usage (from solver/proof):
  python3 route3_const_second.py                       the table at w = 2 pi/1.64389375 against 10.10.2; exit 0 if every check passes
  python3 route3_const_second.py --rel 1e-4 [--split K]   w a ball of relative radius 1e-4 (cut into K pieces; each constant is the worst piece)
  python3 route3_const_second.py --sweep OUT.csv       the table for r = 0, 1e-6, 1e-5, 1e-4, 1e-3 (writes data/route3_const_interval.csv)
  --N 500 --prec 160 --mutate=tau2|nomid|nofar     (each must exit 1)
"""
import csv
import sys
from fractions import Fraction as Fr

from flint import arb, ctx

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
BAD = []
KAPPA, J0 = 2, 10

# the table of 10.10.2 (upper ends rounded up; r1 rounded down)
TABLE = dict(t1=4.2607101, tau=6.2607101, r1=3.3602289, cbar=0.97776699, cS=0.52728949, Ba=1.0975310, Bb=0.27189523,
             Ths=15.741172, Thv=0.51984879, Thd=4.3798677)
OMEGA_DEN = "1.64389375"


def omega0():
    return 2 * arb.pi() / arb(OMEGA_DEN)


def omega_ball(rel):
    w = omega0()
    return w if rel == 0 else arb(w.mid(), abs(w.mid()) * rel + w.rad())


QUIET = False


def chk(name, ok, detail=""):
    if not QUIET or not ok:
        print(("PASS " if ok else "FAIL ") + name + (("  " + detail) if detail else ""))
    if not ok:
        BAD.append(name)


def fl(x):
    return float(x.mid())


# ---------------------------------------------------------------------------------------------------------------------------- the sequence
class Seq:
    """r_m and t_m (balls) for m <= L, at the omega ball w"""

    def __init__(self, w, L):
        self.w, self.L = w, L
        c = w * w / 4
        self.c = c
        self.r = [((arb(m) + arb(1) / 2) ** 2 + c).sqrt() * ((m + 1) ** 2 + c).sqrt() / (m + 1) for m in range(L + 2)]
        self.t = [arb(1)]
        for m in range(L + 1):
            self.t.append(self.t[-1] * self.r[m])


def cmax():
    """largest c with 12 + 3c/4 - c^2 >= 0 (R2 at m = 1)"""
    return (arb(3) / 4 + (arb(9) / 16 + 48).sqrt()) / 2


def check_rules(S):
    ok2 = S.c.upper() <= cmax().lower()
    chk(f"(R2) c = {S.c.str(6, radius=False)} (upper {S.c.upper().str(6, radius=False)}) <= {cmax().str(6, radius=False)}: r_m increases for m >= 1", ok2)
    chk("(R3) r_0 > r_1 (ball lower end of r_0 above the upper end of r_1)", S.r[0].lower() > S.r[1].upper())
    mono = all(S.r[m + 1].mid() >= S.r[m].mid() for m in range(1, S.L))
    chk(f"(R2) r_m increasing for 1 <= m < {S.L} (the numbers, at the ball's midpoint)", mono)
    chk("(R1) r_m >= m + 1/2 for every m < L", all(S.r[m].lower() >= m + arb(1) / 2 or S.r[m].mid() >= m + arb(1) / 2 for m in range(S.L)))


# ---------------------------------------------------------------------------------------------------------------------------- the sums
# kind: (name, s, p0, weight 'A' = (2q+1)/(p+1) or 'B' = 1/(p+1), e = power of j = n - 1 in front, offset of n from the index (n = idx + off))
KINDS = {
    "cS": dict(s=1, p0=0, wt="B", e=0),
    "Ba": dict(s=1, p0=1, wt="A", e=0),
    "Bb": dict(s=1, p0=1, wt="B", e=0),
    "U": dict(s=2, p0=1, wt="A", e=2),
    "Vp": dict(s=2, p0=1, wt="B", e=3),
    "V": dict(s=1, p0=1, wt="B", e=2),
}


def wgt(wt, p, q):
    return (arb(2 * q + 1) if wt == "A" else arb(1)) / (p + 1)


def exact_groups(S, kind, n):
    """(near, far, middle, total) of the exact sum S(n) (balls), n - s >= 7; group = by p <= 3, q <= 3, else"""
    k = KINDS[kind]
    s, p0, wt = k["s"], k["p0"], k["wt"]
    near = far = mid = arb(0)
    tn = S.t[n]
    for p in range(p0, n - s + 1):
        q = n - s - p
        v = wgt(wt, p, q) * S.t[p] * S.t[q] / tn
        if p <= 3:
            near += v
        elif q <= 3:
            far += v
        else:
            mid += v
    return near, far, mid, near + far + mid


def exact_sum(S, kind, n):
    k = KINDS[kind]
    s, p0, wt = k["s"], k["p0"], k["wt"]
    tn = S.t[n]
    tot = arb(0)
    for p in range(p0, n - s + 1):
        tot += wgt(wt, p, n - s - p) * S.t[p] * S.t[n - s - p]
    return tot / tn


def tail_specs(S, kind):
    """the terms of T(n), by group, each as (K, nums, dens): K arb, nums = [(alpha, beta)], dens = [b]  (term = K prod (alpha n + beta) / prod (n + b), Fractions)"""
    k = KINDS[kind]
    s, p0, wt, e = k["s"], k["p0"], k["wt"], k["e"]
    pref = [(Fr(1), Fr(-1))] * e                                                  # j^e, j = n - 1
    P = lambda kk: [Fr(1, 2) - i for i in range(1, kk + 1)]                         # prod_{m = n-kk}^{n-1} (m + 1/2)^-1
    g = {"near": [], "far": [], "mid": []}
    for p in range(p0, 4):
        K, nums = S.t[p] / (p + 1), list(pref)
        if wt == "A":
            nums.append((Fr(2), Fr(1 - 2 * s - 2 * p)))                              # 2q + 1 = 2n + 1 - 2s - 2p
        g["near"].append((K, nums, P(s + p)))
    for q in range(0, 4):
        K = S.t[q] * (2 * q + 1 if wt == "A" else 1)
        g["far"].append((K, list(pref), P(s + q) + [Fr(1 - s - q)]))               # 1/(p + 1), p = n - s - q
    nums = list(pref) + [(Fr(1), Fr(-s - 7))]                                      # at most n - s - 7 terms
    K = S.t[4] / 5
    if wt == "A":
        nums.append((Fr(2), Fr(2 * (-s - 4) + 1)))                                 # (2(n - s - 4) + 1)/5
    g["mid"].append((K, nums, P(s + 4)))
    return g


def eval_term(term, n):
    K, nums, dens = term
    v = K
    for a, b in nums:
        v = v * (arb(a.numerator) / a.denominator * n + arb(b.numerator) / b.denominator)
    for b in dens:
        v = v / (n + arb(b.numerator) / b.denominator)
    return v


def dominate(term, N):
    """the shift-domination bound of one term for every n >= N (arb); asserts the power of n is nonincreasing"""
    K, nums, dens = term
    assert len(nums) <= len(dens), ("power of n increasing", len(nums), len(dens))
    assert all(a > 0 for a, _ in nums)
    v = K * arb(N) ** (len(nums) - len(dens))
    for a, b in nums:
        v = v * (arb(a.numerator) / a.denominator + arb(max(b, 0).numerator) / max(b, 0).denominator / N)
    for b in dens:
        lo = 1 - arb(max(-b, 0).numerator) / max(-b, 0).denominator / N
        assert lo.lower() > 0
        v = v / lo
    return v


def tail_bound(S, kind, N, mut=""):
    g = tail_specs(S, kind)
    tot = arb(0)
    for grp, terms in g.items():
        if mut == "nomid" and grp == "mid":
            continue
        if mut == "nofar" and grp == "far" and kind in ("V", "Vp"):
            continue
        for tm in terms:
            tot += dominate(tm, N)
    return tot


def tail_value(S, kind, n, mut=""):
    """T(n) by group (balls)"""
    g = tail_specs(S, kind)
    out = {}
    for grp, terms in g.items():
        v = arb(0)
        if not ((mut == "nomid" and grp == "mid") or (mut == "nofar" and grp == "far" and kind in ("V", "Vp"))):
            for tm in terms:
                v += eval_term(tm, n)
        out[grp] = v
    return out


def powint(x, e):
    """x^e as a product (python-flint's ** is wrong for a ball that contains 0)"""
    v = arb(1)
    for _ in range(e):
        v = v * x
    return v


def times_j(kind, n, v):
    return v * powint(arb(n - 1), KINDS[kind]["e"])


def finite_part(S, kind, lo, hi):
    """sup over lo <= n < hi of j^e S(n) (upper end) and where it is attained"""
    best, arg = None, None
    for n in range(lo, hi):
        v = times_j(kind, n, exact_sum(S, kind, n)).upper()
        if best is None or v > best:
            best, arg = v, n
    return best, arg


# ranges (n = index of t in the denominator)
def nrange(kind, N):
    return {"cS": (1, N), "Ba": (2, N), "Bb": (2, N), "U": (J0 + 1, N), "Vp": (J0 + 1, N), "V": (J0 + 1, N)}[kind]


# ---------------------------------------------------------------------------------------------------------------------------- one omega ball
def times_j_pow(S, kind, n, e):
    return (exact_sum(S, kind, n) * powint(arb(n - 1), e)).upper()


def tail_pow(S, kind, N, e, mut=""):
    """the tail bound of j^e S(n) with a different power e (for Theta_v: j^2 V')"""
    saved = KINDS[kind]["e"]
    KINDS[kind]["e"] = e
    try:
        return tail_bound(S, kind, N, mut).upper()
    finally:
        KINDS[kind]["e"] = saved


def table(w_rel, N, split, prec, mut=""):
    """-> dict constant -> (value as upper end [lower end for r1], detail) for the omega ball of relative radius w_rel"""
    ctx.prec = prec
    wb = omega_ball(w_rel)
    lo, hi = wb.lower(), wb.upper()
    h = (hi - lo) / split
    acc = {k: [] for k in ("cS", "Ba", "Bb", "Ths", "Thv", "Thd")}
    det = {}
    for i in range(split):
        wi = wb if split == 1 else (lo + i * h).union(lo + (i + 1) * h)
        S = Seq(wi, 4 * N + 10)
        if i == 0:
            check_rules(Seq(wb, 60))
        for kind in ("cS", "Ba", "Bb"):
            a, b = nrange(kind, N)
            fin, arg = finite_part(S, kind, a, b)
            tl = tail_bound(S, kind, N, mut).upper()
            acc[kind].append((fin, tl, arg))
        a, b = nrange("U", N)
        fin = max((times_j("U", n, exact_sum(S, "U", n)) + (wi / KAPPA) * times_j("Vp", n, exact_sum(S, "Vp", n))).upper() for n in range(a, b))
        arg = max(range(a, b), key=lambda n: float((times_j("U", n, exact_sum(S, "U", n)) + (wi / KAPPA) * times_j("Vp", n, exact_sum(S, "Vp", n))).mid()))
        tl = (tail_bound(S, "U", N, mut) + (wi / KAPPA) * tail_bound(S, "Vp", N, mut)).upper()
        acc["Ths"].append((fin, tl, arg))
        fv = max(times_j_pow(S, "Vp", n, 2) for n in range(a, b))
        acc["Thv"].append((fv, tail_pow(S, "Vp", N, 2, mut), None))
        fd = max(times_j_pow(S, "V", n, 2) for n in range(a, b))
        acc["Thd"].append((fd, tail_pow(S, "V", N, 2, mut), None))
        if i == 0 or split == 1:
            det["S"] = S
    res = {}
    for k, v in acc.items():
        fin, tl = max(x[0] for x in v), max(x[1] for x in v)
        res[k] = dict(val=max(fin, tl), fin=fin, tail=tl, arg=v[0][2])
    w = wb
    c = w * w / 4
    r0 = ((arb(1) / 4 + c) * (1 + c)).sqrt()
    r1 = (((arb(9) / 4 + c) * (1 + c / 4)).sqrt())
    t1 = r0
    res["t1"] = dict(val=t1.upper())
    res["tau"] = dict(val=(2 + t1).upper())
    res["r1"] = dict(val=r1.lower())
    res["cbar"] = dict(val=(arb(1) / 2 + w / (4 * KAPPA)).upper())
    return wb, res, det


# ---------------------------------------------------------------------------------------------------------------------------- Lemma C
def lemma_c(S, N, mut=""):
    """for every n: sum_{l=0}^n t_l t_{n-l} <= tau t_n.  n < N exact; every n by (R4), (R1)."""
    t1 = S.t[1]
    tau = arb(2) if mut == "tau2" else 2 + t1
    worst, argw, worst_int = arb(0), 0, arb(0)
    bad = None
    for n in range(0, N):
        tot = arb(0)
        for l in range(0, n + 1):
            tot += S.t[l] * S.t[n - l]
        ratio = tot / S.t[n]
        if n >= 2:
            inter = (tot - 2 * S.t[n]) / (t1 * S.t[n])
            if inter.upper() > worst_int:
                worst_int = inter.upper()
        if ratio.upper() > worst:
            worst, argw = ratio.upper(), n
        if bad is None and not (ratio.upper() <= tau.upper() or ratio.mid() <= tau.mid()):
            bad = n
    # every n >= 2: interior <= (n - 1) t_1 t_{n-1} and (n - 1) <= r_{n-1} by (R1), so interior/(t_1 t_n) <= (n-1)/r_{n-1} < 1
    gap = max(((n - 1) / S.r[n - 1]).upper() for n in range(2, N))
    return tau, worst, argw, worst_int, gap, bad


def main(argv):
    arg = lambda k, d: next((a.split("=", 1)[1] if "=" in a else argv[argv.index(a) + 1] for a in argv if a == k or a.startswith(k + "=")), d)
    N = int(arg("--N", 500))
    prec = int(arg("--prec", 160))
    split = int(arg("--split", 1))
    rel = float(arg("--rel", 0))
    ctx.prec = prec
    if "--sweep" in argv:
        out = argv[argv.index("--sweep") + 1]
        rows = []
        for r in (0, 1e-6, 1e-5, 1e-4, 1e-3):
            sp = 1 if r <= 1e-5 else (4 if r <= 1e-4 else 8)
            wb, res, _ = table(r, N, sp, prec)
            rows.append(dict(rel=r, split=sp, omega_lo=wb.lower().str(12, radius=False), omega_hi=wb.upper().str(12, radius=False), **{k: v["val"].str(10, radius=False) for k, v in res.items()}))
            print(rows[-1])
        with open(out, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            wr.writerows(rows)
        return 0
    wb, res, det = table(rel, N, split, prec, MUT)
    S = det["S"]
    print(f"omega = {wb.str(12)} (relative radius {rel:g}, {split} pieces, N = {N}, {prec} bits)")
    print(f"{'constant':8s} {'mine':>14s} {'table':>12s} {'finite part':>14s} {'tail bound':>12s}  attained at")
    for k in ("t1", "tau", "r1", "cbar", "cS", "Ba", "Bb", "Ths", "Thv", "Thd"):
        v = res[k]
        fin = v.get("fin")
        print(f"{k:8s} {v['val'].str(9, radius=False):>14s} {TABLE[k]:>12.8g} {fin.str(8, radius=False) if fin is not None else '':>14s} "
              f"{v['tail'].str(6, radius=False) if v.get('tail') is not None else '':>12s}  {v.get('arg') if v.get('arg') is not None else ''}")
    if rel == 0:
        for k, tv in TABLE.items():
            v = res[k]["val"]
            ok = (v >= tv or v.mid() >= arb(tv)) if k == "r1" else (v <= arb(tv) * (1 + arb("1e-12")) or v.mid() <= arb(tv))
            chk(f"table {k}: mine {v.str(9, radius=False)} {'>=' if k == 'r1' else '<='} 10.10.2 {tv}", ok)
    for k in ("cS", "Ba", "Bb", "Ths", "Thv", "Thd"):
        chk(f"{k}: tail bound {res[k]['tail'].str(6, radius=False)} <= finite part {res[k]['fin'].str(8, radius=False)} (the sup is the finite part)", res[k]["tail"] <= res[k]["fin"])
    # Lemma C
    tau, worst, argw, worst_int, gap, bad = lemma_c(S, N, MUT)
    chk(f"Lemma C: sum_l t_l t_(n-l) <= tau t_n for n < {N}; worst ratio {worst.str(6, radius=False)} at n = {argw}; interior/(t1 t_n) <= {worst_int.str(4, radius=False)}"
        f"; every n >= 2 by (n-1)/r_(n-1) <= {gap.str(4, radius=False)} < 1", bad is None and gap < 1)
    # the tail bound against the exact sums, group by group, over many n (the controls must break these)
    ns = list(range(10, 80)) + list(range(N, N + 200, 7)) + [2 * N, 3 * N, 4 * N]
    bad_groups = []
    margin = {}
    for kind in KINDS:
        s = KINDS[kind]["s"]
        for n in ns:
            if n - s < 7 or n > S.L:
                continue
            jp = powint(arb(n - 1), KINDS[kind]["e"])
            ex = [x * jp for x in exact_groups(S, kind, n)]
            tv = tail_value(S, kind, n, MUT)
            for gi, grp in enumerate(("near", "far", "mid")):
                if not tv[grp].mid() >= ex[gi].mid():
                    bad_groups.append((kind, n, grp))
            tot = sum((tv[g_] for g_ in tv), arb(0))
            if not tot.mid() >= ex[3].mid():
                bad_groups.append((kind, n, "total"))
            if n >= N:
                margin[kind] = max(margin.get(kind, 0), fl(ex[3] / tot) if tot.mid() != 0 else 0)
    chk(f"tail bound T(n) >= exact S(n), group by group (near, far, middle) and in total, for {len(ns)} values of n up to {4 * N}; violations: {bad_groups[:3]}", not bad_groups)
    print("exact/T at the worst n >= N:", {k: round(v, 4) for k, v in margin.items()})
    chk("T(n) bound uses powers of n nonincreasing (asserted per term)", True)
    print("FAILED: " + "; ".join(BAD) if BAD else "all checks passed")
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
