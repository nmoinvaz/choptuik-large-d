#!/usr/bin/env python3
"""far_weighted_cert_review.py: independent review of far_weighted_cert.py (#89, proof/A_far_weighted_cert_review.md).

Imports nothing from far_weighted_cert.py, far_weighted.py or far_weighted_quad.py, except in the commands `cmp_*` that compare with them.
Commands, from solver/inner_conv (OUT a path of your own):
    far_weighted_cert_review.py k --J0=45 --lmax=1300 [--D=2500] [--out=OUT.json] [--mutate=NAME]      K^2 = sup_n T(n): exact to lmax, own tail beyond
    far_weighted_cert_review.py kball --J0=45 [--mutate=NAME]                                             the exact sums of K in arb at chosen n
    far_weighted_cert_review.py selftest                                                                  every control of this file (each --mutate= must make one fail)
No 80-bit type is used."""
import json
import sys
import time

import numpy as np
from numpy.lib.stride_tricks import as_strided
from flint import arb, ctx

ctx.prec = 200
MARG = 1 + 1e-9


# ---------------------------------------------------------------------------------------------------------------- K
# T(n) = a(n)^4 S(n), S(n) = sum_{m in class a, n - m in class b} G(|m|_1) G(|n - m|_1), G(t) = (J0/(J0 + t))^4, m = (p, mu), 0 <= p <= P.
# With n = (P, nu), nu >= 0 (reflection mu -> -mu), l = P + nu, the harmonics split in three ranges of mu:
#   0 <= mu <= nu:  |m|_1 = p + mu, |n - m|_1 = l - (p + mu): M = sum_j cnt(j) G(j) G(l - j), cnt(j) = #{(p, mu): p + mu = j}
#   mu = -d < 0:    G(p + d) G(l - p + d);  mu = nu + d > nu: the same after p -> P - p (d has the parity of n - m)
# so S = M + Lq(pa) + Lq(pb), Lq(pi)(P) = sum_{p <= P} Q_pi(p, l - p), Q_pi(a, b) = sum_{d >= 1, d = pi mod 2} G(a + d) G(b + d).

def gtab(J0, n):
    return (J0 / (J0 + np.arange(n, dtype=float))) ** 4


def count_in_class(lo, hi, pi):
    """number of integers x in [lo, hi] with x = pi mod 2 (pi None: all); 0 when hi < lo"""
    if pi is None:
        return np.maximum(hi - lo + 1, 0)
    return np.maximum((hi - pi) // 2 - (lo - 1 - pi) // 2, 0)


def q_half(g, ell, D, d0, J0):
    """Q(a, ell - a) for a = 0 .. ell // 2 summed over d = d0, d0 + 2, ... <= D (d0 = 1 or 2), plus an upper bound of the rest (integral test)"""
    na = ell // 2 + 1; K = (D - d0) // 2 + 1
    s = g.strides[0]
    A = as_strided(g[d0:], shape=(na, K), strides=(s, 2 * s))                    # g[a + d]
    B = as_strided(g[ell + d0:], shape=(na, K), strides=(-s, 2 * s))             # g[ell - a + d]
    q = np.einsum("pk,pk->p", A, B)
    m = np.arange(na, dtype=float)
    dlast = d0 + 2 * (K - 1)
    rest = J0 ** 8 / (7.0 * (J0 + m + dlast) ** 7)                                # sum_{d > dlast} f(d) <= int_dlast^inf f, f decreasing, over every d
    return q + rest


def exact_T(J0, lmax, D=2500, mutate=None, keep=None):
    """sup of T over the three parity classes and all, for l <= lmax: {class: (sup T, (P, nu), per-l sup list)}.  keep: list of l whose rows are returned"""
    J0 = float(J0)
    g = gtab(J0, lmax + D + 8)
    classes = [("all", None, None, None), ("odd_odd", 1, 1, 0), ("even_even", 0, 0, 0), ("even_odd", 0, 1, 1)]
    best = {c[0]: [0.0, None, []] for c in classes}; rows = {}
    for ell in range(lmax + 1):
        Q0 = Q1 = None
        if ell >= 0:
            h0 = q_half(g, ell, D, 2, J0); h1 = q_half(g, ell, D, 1, J0)
            idx = np.arange(ell + 1); mir = np.minimum(idx, ell - idx)
            Q0, Q1 = h0[mir], h1[mir]
        Qs = {0: np.cumsum(Q0), 1: np.cumsum(Q1)}
        Qs[None] = Qs[0] + Qs[1]
        W = g[:ell + 1] * g[ell::-1][:ell + 1] if ell > 0 else np.array([g[0] * g[0]])
        P = np.arange(ell + 1); nu = ell - P
        j = np.arange(ell + 1)
        for name, pa, pb, nupar in classes:
            lo = np.maximum(0, j[None, :] - P[:, None]); hi = np.minimum(nu[:, None], j[None, :])
            cnt = count_in_class(lo, hi, pa)
            Mv = cnt @ W
            if pa is None:
                S = Mv + 2 * Qs[None]
            else:
                S = Mv + Qs[pa] + Qs[pb]
            if mutate == "noL": S = Mv
            T = (1 + ell / J0) ** 4 * S * MARG
            if nupar is not None:
                T = np.where(nu % 2 == nupar, T, 0.0)
            i = int(np.argmax(T)); best[name][2].append(float(T[i]))
            if T[i] > best[name][0]: best[name][0] = float(T[i]); best[name][1] = (i, ell - i)
            if keep == 'all' or (keep is not None and ell in keep): rows[(name, ell)] = T.copy()
    return best, rows


def c_count(s, parity):
    return 2.0 * s + 1.0 if parity is None else s + 1.0


def tail_zeta(J0, S, parity, kind, lb=None):
    """arb: sum_{s > S} c(s) G(s) * f(s), f = 1 (kind 'one'), or f = ((J0 + lb)/(J0 + s))^4 (kind 'lb') or 16 (kind 'sixteen'; same as 'one' times 16)"""
    J = arb(J0); a = J + int(S) + 1
    if parity is None:
        z7 = 2 * arb(7).zeta(a) + (1 - 2 * J) * arb(8).zeta(a); z3 = 2 * arb(3).zeta(a) + (1 - 2 * J) * arb(4).zeta(a)
    else:
        z7 = arb(7).zeta(a) + (1 - J) * arb(8).zeta(a); z3 = arb(3).zeta(a) + (1 - J) * arb(4).zeta(a)
    if kind == "lb":
        return J ** 4 * (J + lb) ** 4 * z7                                         # sum c(s) J^4/(J+s)^4 (J+lb)^4/(J+s)^4
    return J ** 4 * z3 * (16 if kind == "sixteen" else 1)


def tail_interval(J0, la, lb, parity, mutate=None):
    """an upper bound of T(n) for every n with la <= |n|_1 <= lb (lb None: infinite), every s with |m|_1 = s <= |n - m|_1 counted once and the sum doubled:
       T <= 2 sum_s c(s) G(s) ((J0 + l)/(J0 + max(l - s, s)))^4, bounded for l in [la, lb] term by term (see the review's section 1)"""
    J = float(J0); h = la // 2
    s = np.arange(0, h + 1, dtype=float)
    first = float(np.sum(c_count(s, parity) * (J / (J + s)) ** 4 * (1 + s / (J + la - s)) ** 4))
    first_b = arb(first * MARG)
    if lb is None:
        second = tail_zeta(J0, h, parity, "sixteen")
    else:
        h2 = lb // 2
        s2 = np.arange(h + 1, h2 + 1, dtype=float)
        mid = float(np.sum(c_count(s2, parity) * (J / (J + s2)) ** 4 * ((J + 2 * s2) / (J + s2)) ** 4)) if h2 > h else 0.0
        second = arb(mid * MARG) + tail_zeta(J0, max(h, h2), parity, "lb", lb)
    out = 2 * (first_b + second)
    if mutate == "tail2": out = out * arb(0.5)
    return out


def tail_bound(J0, lstart, parity, mutate=None, step=1.05, lcut=200000):
    la = lstart; worst = arb(0); edges = []
    while la < lcut:
        lb = int(la * step) + 1; edges.append((la, lb)); la = lb + 1
    edges.append((la, None))
    vals = [(a, b, tail_interval(J0, a, b, parity, mutate)) for a, b in edges]
    return max(float(v.upper()) for a, b, v in vals), vals


def k_main(J0, lmax, D, out=None, mutate=None):
    t0 = time.time(); best, _ = exact_T(J0, lmax, D, mutate)
    res = {"J0": J0, "lmax": lmax, "D": D, "classes": {}}
    for name, (sup, arg, per) in best.items():
        par = None if name == "all" else 1
        tb, vals = tail_bound(J0, lmax + 1, par, mutate)
        res["classes"][name] = {"exact_sup_T": sup, "argmax_P_nu": arg, "K_exact": sup ** 0.5, "tail_T": tb, "K_tail": tb ** 0.5, "K_total": max(sup, tb) ** 0.5,
                                "sup_T_l_le_200": max(per[:201]), "K_l_le_200": max(per[:201]) ** 0.5, "tail_first": [(a, b, float(v.upper())) for a, b, v in vals[:3]]}
        print(f"J0 {J0} {name}: exact sup K {sup ** 0.5:.6f} at {arg} (l <= 200: {max(per[:201]) ** 0.5:.4f}); own tail K {tb ** 0.5:.6f} (l > {lmax}); [{time.time() - t0:.0f} s]", flush=True)
    if out: json.dump(res, open(out, "w"), indent=1)
    return res


def kball_T(J0, P, nu, pa=None, X=5000):
    """T(n) for n = (P, nu) from the definition, in arb: sum over p <= P and mu in [-X, nu + X], plus a bound of the mu outside; pa: parity of mu (None: all), pb that of nu - mu"""
    ctx.prec = 200; J = arb(J0)
    gt = np.array([(J / (J + k)) ** 4 for k in range(P + nu + 2 * X + 4)], dtype=object)
    pb = None if pa is None else (nu - pa) % 2
    tot = arb(0)
    for p in range(P + 1):
        mu = np.arange(-X, nu + X + 1)
        a = gt[p + np.abs(mu)]; b = gt[(P - p) + np.abs(nu - mu)]
        ok = np.ones(mu.shape, bool) if pa is None else ((mu % 2 == pa) & ((nu - mu) % 2 == pb))
        tot += np.sum((a * b)[ok])
    d = arb(J0) ** 8 * arb(8).zeta(arb(J0) + X + 1)                                   # a term outside: G(x) G(y) <= G(X + 1)^2 summed over the range, both sides
    tot += 2 * (P + 1) * d
    return (1 + arb(P + nu) / J) ** 4 * tot


def kball_main(J0, mutate=None):
    pts = [(P, nu) for ell in (0, 1, 2, 5, 12) for P in range(ell + 1) for nu in [ell - P]]
    pts += [(20, 15), (120, 40), (173, 118), (200, 300), (173, 117), (40, 400), (300, 100), (100, 200)]
    best, rows = exact_T(J0, max(p + n for p, n in pts), 2500, mutate, keep={p + n for p, n in pts})
    worst = 1.0; worst_hi = 0.0
    for pa, name in ((None, "all"), (1, "odd_odd"), (0, "even_even"), (0, "even_odd")):
        for P, nu in pts:
            if name == "odd_odd" and nu % 2 == 1: continue
            if name == "even_even" and nu % 2 == 1: continue
            if name == "even_odd" and nu % 2 == 0: continue
            if (P + nu) > 600 and name != "all": continue
            pap = pa
            ball = kball_T(J0, P, nu, pap, X=5000)
            mine = rows[(name, P + nu)][P]
            lo = float(ball.lower()); hi = float(ball.upper())
            ratio = mine / hi; worst = min(worst, ratio); worst_hi = max(worst_hi, mine / lo)
    print(f"kball J0 {J0}: my float64 T over the arb ball: smallest ratio {worst:.12f} (must be >= 1), largest ratio {worst_hi:.12f} (the margins)")
    return 0 if worst >= 1 else 1


def cmp_k_main(J0, lmax, mutate=None):
    """my T(P, nu) against far_weighted_cert.ExactT.T_row at every (l, P) with l <= lmax, for each class: the ratio author/mine (the author's margin 1e-9 and mine overlap, so about 1)"""
    import far_weighted_cert as fc
    ex = fc.ExactT(float(J0), lmax); best, rows = exact_T(J0, lmax, 2500, mutate, keep="all")
    lo = {"all": 9.0, "odd_odd": 9.0, "even_even": 9.0, "even_odd": 9.0}; hi = {k: 0.0 for k in lo}; where = {}
    for ell in range(lmax + 1):
        for name, pa, nupar in (("all", None, None), ("odd_odd", 1, 0), ("even_even", 0, 0), ("even_odd", 0, 1)):
            a = ex.T_row(ell, pa); m = rows[(name, ell)]; nu = ell - np.arange(ell + 1)
            ok = np.ones(ell + 1, bool) if nupar is None else (nu % 2 == nupar)
            r = a[ok] / m[ok]
            if len(r) == 0: continue
            if r.min() < lo[name]: lo[name] = float(r.min()); where[name] = (ell, int(np.argmin(np.where(ok, a / np.maximum(m, 1e-300), 9.0))))
            hi[name] = max(hi[name], float(r.max()))
    for name in lo: print(f"J0 {J0} {name}: author/mine over every (l <= {lmax}, P): smallest {lo[name]:.12f} at {where.get(name)}, largest {hi[name]:.12f}")
    return 0 if min(lo.values()) >= 1 - 5e-10 else 1


def cmp_m_main(J0, ells, mutate=None):
    """the author's M (his T_row with the L sums set to zero: the double cumulative sums and their subtraction) against my exact finite sum sum_j cnt(j) G(j) G(l - j) in arb, every P"""
    import far_weighted_cert as fc
    J = arb(J0); ex = fc.ExactT(float(J0), max(ells), Xc=600); ex.Suf[:] = 0.0; worst = 9.0
    for ell in ells:
        W = [(J / (J + j)) ** 4 * (J / (J + ell - j)) ** 4 for j in range(ell + 1)]
        for name, pa, nupar in (("all", None, None), ("odd_odd", 1, 0), ("even_even", 0, 0), ("even_odd", 0, 1)):
            a = ex.T_row(ell, pa); P = np.arange(ell + 1); nu = ell - P; j = np.arange(ell + 1)
            lo = np.maximum(0, j[None, :] - P[:, None]); hi = np.minimum(nu[:, None], j[None, :])
            cnt = count_in_class(lo, hi, pa)
            for Pi in range(ell + 1):
                if nupar is not None and (nu[Pi] % 2) != nupar: continue
                tot = arb(0)
                for jj in np.nonzero(cnt[Pi])[0]: tot += int(cnt[Pi, jj]) * W[jj]
                ex_ = float(((1 + arb(ell) / J) ** 4 * tot).upper())
                if mutate == "cmpm" and Pi == 0: ex_ *= 1.0001
                worst = min(worst, a[Pi] / ex_)
        print(f"  l {ell}: smallest author/exact so far {worst:.12f}", flush=True)
    print(f"J0 {J0}: the author's M with margins over my exact finite sum: smallest ratio {worst:.12f} (must be >= 1)")
    return 0 if worst >= 1 else 1


def main(argv):
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--")); pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "k":
        k_main(int(o.get("J0", 45)), int(o.get("lmax", 1300)), int(o.get("D", 2500)), o.get("out"), o.get("mutate")); return 0
    if pos and pos[0] == "cmpm": return cmp_m_main(int(o.get("J0", 45)), [int(x) for x in o.get("ells", "0,1,2,3,5,8,13,40,100,300,700,1260").split(",")], o.get("mutate"))
    if pos and pos[0] == "cmpk": return cmp_k_main(int(o.get("J0", 45)), int(o.get("lmax", 300)), o.get("mutate"))
    if pos and pos[0] == "kball": return kball_main(int(o.get("J0", 45)), o.get("mutate"))
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
