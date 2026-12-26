#!/usr/bin/env python3
"""far_weighted_cert_review.py: independent review of far_weighted_cert.py (#89, proof/A_far_weighted_cert_review.md).

Imports nothing of the author's code except in `boxtest`, `boxref`, `d2box` (they run his solver, or a planted copy of it given by --plant=PATH) and `cmpk`, `cmpm` (his tables).
The pickles of his fields (f70.pkl, f90.pkl) run code when loaded: they are read with a stub class here, which runs none of his. No 80-bit type is used.
Commands, from solver/inner_conv, with IN the input folder of the task (centers c*.npz, f*.pkl, b*.json, d2_*.json) and each command's exit code 0 when it holds;
the mutation in brackets, `--mutate=NAME`, must make it exit 1:
    k --J0=45 --lmax=1300 [--out=F]      my exact sup of K^2 = T(n) for l <= lmax (counting formula for M, direct d-sums for L) and my own tail beyond
    kball --J0=45                        my float64 T against arb sums from the definition, at chosen n           [noL]
    cmpk --J0=45 --lmax=300              author's T_row over mine, every (l, P) and class                          [noL]
    cmpm --J0=45 --ells=0,1,2,300        author's M (with its margins) over my exact finite sums, every P           [cmpm]
    tailcheck --J0=45 --lmax=700         my tail bound on intervals inside the exact range, against the exact T    [tail2]
    cmpf --center=C --fields=F --N=100 --LB=220       fields by power-by-power recursion in acb_poly, against his arrays and remainder   [H]
    cmpms --fields=F --b=B               T and M_s of his arrays by my FFT grid, against his rows                    [lip]
    bounds --fields=F --b=B --J0=45,70   Lemma C, D1, K Z2 recomputed in mpmath from my M_s, against his rows        [alpha, z2]
    d2 --fields=F --d2=D --nu1=91        Phi^abs by my float64 recursion, sums C, R, sqrt(CR), against his            [noPE]
    dom --fields=F                       |d Phi| <= Phi^abs entry by entry on the real operator                       [mmin]
    lip --fields=F                       his q at eps 0 against the norm of the derivative of G on single coefficients  [lipq]
    unpack --center=C                    my unpacking of the state against conv.Conv.unpack                         [unpack]
    boxref|boxtest --center=C --fields=F --N=75 --L=60 [--plant=P]   his solver on a small box, his remainder against the distance to the big-box fields
    d2box --center=C --fields=F --nu1=91 --N2=100 --L2=30 [--plant=P]    his d2_main sums on a small box against my recursion on the large one"""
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
    return 0 if min(lo.values()) >= 1 - 1e-7 and max(hi.values()) <= 1 + 1e-6 else 1


# ---------------------------------------------------------------------------------------------------------------- the fields, power by power
# Scaled coefficients F[p] (a Laurent polynomial in z = e^(i theta), |mu| <= LB, an acb_poly with offset LB) of u^p r^p, r = 1/25, e = 1/98, e1 = 1/97.  Equations of
# A_all_box_second.md section 1 (c = exp(I E), I = 1/2 integral; c' = (I E)' c gives p c[p] = sum_k k a[k] c[p-k], a = I E):
#   c[p] = (1/p) sum_{k=1..p} k a[k] c[p-k], a[k] = r E[k-1]/(2k);  W = cY;  Z[p-1][mu] = 2p W[p][mu]/(r (2p + i mu w));  P[p] = (Y^2[p] + e r Z^2[p-1])/2;
#   E[p] = (P[p] + e1 r (E (P - E))[p-1])/(1 + e1 (2p + 2)).
# Every field at power p is (an array of balls) + (an error d with sum |d[mu]| e^(SG |mu|) <= delta[p]).  A product keeps the exact ball product inside |mu| <= LB and
# puts what lies outside, and the cross terms, into delta; linear steps scale delta by the norm of their symbol (<= 1, 1/r for B).  Nothing assumes a decay of the fields.
from flint import acb, acb_poly


class Field:
    """arr[p]: acb_poly of length 2 LB + 1 (index mu + LB); dl[p]: float, a bound of the weighted l1 norm of the error at power p"""
    def __init__(s, LB, SG):
        s.LB, s.SG = LB, SG; s.arr = []; s.dl = []; s.nm = []


def weights(LB, SG, K=1):
    return np.exp(SG * np.abs(np.arange(-K * LB, K * LB + 1, dtype=float))) * (1 + 1e-12)


def pnorm(coeffs, w):
    """weighted l1 norm bound (float, margin) of a list of acb coefficients with weights w (same length)"""
    return float(sum(float(c.abs_upper().upper()) * wi for c, wi in zip(coeffs, w))) * MARG


def padded(poly, n):
    c = poly.coeffs(); return c + [acb(0)] * (n - len(c))


class Fields:
    def __init__(s, LB=130, SG=0.2, mutate=None):
        s.LB, s.SG, s.mutate = LB, SG, mutate; s.n = 2 * LB + 1
        s.w1 = weights(LB, SG); s.w2 = weights(LB, SG, 2)

    def mulpair(s, a, da, b, db):
        """product of two (acb_poly, delta) pairs: (ball array inside the box, the delta of the result)"""
        full = padded(a * b, 2 * (2 * s.LB) + 1)                                   # index mu + 2 LB
        inside = full[s.LB:3 * s.LB + 1]                                           # |mu| <= LB
        out = sum(float(c.abs_upper().upper()) * wi for c, wi in zip(full[:s.LB], s.w2[:s.LB])) + sum(float(c.abs_upper().upper()) * wi for c, wi in zip(full[3 * s.LB + 1:], s.w2[3 * s.LB + 1:]))
        na, nb = pnorm(padded(a, s.n), s.w1), pnorm(padded(b, s.n), s.w1)
        return acb_poly(inside), (out * MARG + na * db + da * nb + da * db) * MARG

    def conv(s, A, dA, B, dB, lo, hi, p):
        """sum over i + j = p, with i in [lo, hi], of the products A[i] B[j]"""
        tot = [acb(0)] * s.n; dl = 0.0
        for i in range(lo, hi + 1):
            j = p - i
            if j < 0 or i >= len(A) or j >= len(B): continue
            pr, d = s.mulpair(A[i], dA[i], B[j], dB[j]); tot = [x + y for x, y in zip(tot, padded(pr, s.n))]; dl += d
        return acb_poly(tot), dl * MARG

    def run(s, rows, omega, N, verbose=True):
        """rows[p]: list of acb (index mu + LB) for Y at power p (scaled to r), p <= J; returns dict of fields: lists over p of (acb_poly, delta)"""
        LB, n = s.LB, s.n; r = arb(1) / 25; e = arb(1) / 98; e1 = arb(1) / 97; mu = np.arange(-LB, LB + 1)
        Y = [acb_poly(rw) for rw in rows]; dY = [0.0] * len(Y); zero = acb_poly([acb(0)] * n)
        c, dc, W, dW, Z, dZ, P, dP, E, dE, a, da, PE, dPE = ([] for _ in range(14))
        wb = arb(omega); t0 = time.time()
        def lin(poly, f):
            return acb_poly([x * f for x in padded(poly, n)])
        for p in range(N + 1):
            # c[p]
            if p == 0: c.append(acb_poly([acb(0)] * LB + [acb(1)] + [acb(0)] * LB)); dc.append(0.0); a.append(zero); da.append(0.0)
            else:
                a.append(lin(E[p - 1], r / (2 * p))); da.append(dE[p - 1] * float((r / (2 * p)).upper()) * MARG)
                tot = [acb(0)] * n; dl = 0.0
                for k in range(1, p + 1):
                    pr, d = s.mulpair(a[k], da[k], c[p - k], dc[p - k]); tot = [x + y * k for x, y in zip(tot, padded(pr, n))]; dl += d * k
                c.append(acb_poly([x / p for x in tot])); dc.append(dl / p * MARG)
            # W[p] = (cY)[p]
            Wp, dWp = s.conv(c, dc, Y, dY, max(0, p - len(Y) + 1), p, p); W.append(Wp); dW.append(dWp)
            # Z[p-1] = B W[p]
            if p >= 1:
                cf = padded(Wp, n)
                zc = [cf[i] * (2 * p / (r * acb(2 * p, int(mu[i]) * wb))) for i in range(n)]
                Z.append(acb_poly(zc)); dZ.append(dWp / float(r.lower()) * MARG)
            # P[p]
            y2, dy2 = s.conv(Y, dY, Y, dY, 0, p, p)
            if p >= 1:
                z2, dz2 = s.conv(Z, dZ, Z, dZ, 0, p - 1, p - 1)
                Pp = acb_poly([(x + y * (e * r)) / 2 for x, y in zip(padded(y2, n), padded(z2, n))]); dPp = (dy2 + dz2 * float((e * r).upper())) / 2 * MARG
            else:
                Pp = acb_poly([x / 2 for x in padded(y2, n)]); dPp = dy2 / 2
            P.append(Pp); dP.append(dPp)
            # E[p]
            if p >= 1:
                # (E (P - E))[p-1]: PE[k] = P[k] - E[k] needs E[k] for k <= p-1
                ep, dep = s.conv(E, dE, PE, dPE, 0, p - 1, p - 1)
                inner = [x + y * (e1 * r) for x, y in zip(padded(Pp, n), padded(ep, n))]; di = (dPp + dep * float((e1 * r).upper())) * MARG
            else:
                inner = padded(Pp, n); di = dPp
            f = 1 / (1 + e1 * (2 * p + 2))
            if s.mutate == "H": f = f * 1.000001
            Ep = acb_poly([x * f for x in inner]); E.append(Ep); dE.append(di * float(f.upper()) * MARG)
            PE.append(acb_poly([x - y for x, y in zip(padded(Pp, n), padded(Ep, n))])); dPE.append((dPp + dE[-1]) * MARG)
            if verbose and p % 10 == 0: print(f"  p {p}: delta E {dE[-1]:.3e} c {dc[-1]:.3e} Z {dZ[-1] if Z else 0:.3e} [{time.time() - t0:.0f} s]", flush=True)
        return dict(c=(c, dc), W=(W, dW), Z=(Z, dZ), P=(P, dP), E=(E, dE))


def load_center_rows(path, LB, r=None):
    """my own unpacking of conv.py's state (Conv.unpack): D[j, mu] for odd mu > 0 from the pair (re, im) at x[(j*K + i)*2], conjugate at -mu, scaled by (r/rho)^j"""
    z = np.load(path); M, J, x, rho = int(z["M"]), int(z["J"]), z["x"], float(z["rho"]); K = (M + 1) // 2; n = 2 * K * (J + 1)
    assert len(x) == n + 1
    om = float(x[n]); f = (arb(1) / 25) / arb(rho); rows = []
    zz = x[:n].reshape(J + 1, K, 2)
    for p in range(J + 1):
        row = [acb(0)] * (2 * LB + 1); fp = f ** p
        for i in range(K):
            m_ = 2 * i + 1; a_, b_ = arb(float(zz[p, i, 0])) * fp, arb(float(zz[p, i, 1])) * fp
            row[LB + m_] = acb(a_, b_); row[LB - m_] = acb(a_, -b_)
        rows.append(row)
    return rows, om, J, M, float(z["e"])


class Fx:
    """a stub for unpickling the author's Fx (attributes re, im, e only: no code of his is run)"""


def cmp_fields_main(center, pkl, N, LB=130, SG=0.2, mutate=None):
    """my enclosure of the fields at powers <= N against the author's: the largest |difference| over the sum of the two radii, per field"""
    import pickle, __main__
    __main__.Fx = Fx
    res = pickle.load(open(pkl, "rb")); Lr = res["L"]; Xr = res["X"]; SGr = res["SG"]
    rows, om, J, M, e_stored = load_center_rows(center, LB)
    assert abs(e_stored - 1 / 98) < 1e-15
    F = Fields(LB, SG, mutate); t0 = time.time(); out = F.run(rows, om, N)
    worst = {}
    for name in "cWZPE":
        arrs, dl = out[name]; wmax = 0.0; rmax = 0.0; dmax = 0.0
        key = {"c": "c", "W": "W", "Z": "Z", "P": "P", "E": "E"}[name]; fx = res[key]
        two = arb(2) ** 256
        for p in range(len(arrs)):
            mine = padded(arrs[p], 2 * LB + 1)
            for i in range(2 * LB + 1):
                m_ = i - LB
                if abs(m_) > Lr: continue
                th = acb(arb(int(fx.re[p][Lr + m_])) / two, arb(int(fx.im[p][Lr + m_])) / two)
                mid = acb(mine[i].real.mid(), mine[i].imag.mid())
                diff = float((mid - th).abs_upper().upper())
                r1 = float((mine[i].real.rad() + mine[i].imag.rad()).upper()) + dl[p] * float(np.exp(-SG * abs(m_))) * MARG
                r2 = fx.e / (Xr ** p * np.exp(SGr * abs(m_))) * MARG
                rr = r1 + r2
                ratio = diff / rr if rr > 0 else (0.0 if diff == 0 else 9e9)
                if ratio > wmax: wmax = ratio; rmax = diff
                dmax = max(dmax, diff)
        worst[name] = (wmax, rmax, dmax)
        print(f"  {name}: largest |mine - theirs| / (my radius + his remainder per coefficient) = {wmax:.4g} (|diff| {rmax:.3e}; largest |diff| {dmax:.3e}); my delta at p = {len(arrs) - 1}: {dl[-1]:.3e}", flush=True)
    ok = all(v[0] <= 1.0 for v in worst.values())
    print(f"fields p <= {N}: {'overlap in every coefficient' if ok else 'NO OVERLAP'} (author's remainder {res['eps']:.3e}) [{time.time() - t0:.0f} s]")
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------- T and M_s of the fields
def load_pickle_arrays(pkl):
    import pickle, __main__
    __main__.Fx = Fx
    res = pickle.load(open(pkl, "rb")); out = {}
    for k in "YcZEP":
        fx = res[k]; re = np.frompyfunc(float, 1, 1)(fx.re).astype(float) * 2.0 ** -256; im = np.frompyfunc(float, 1, 1)(fx.im).astype(float) * 2.0 ** -256
        out[k] = (re + 1j * im, float(fx.e))
    out["PE"] = (out["P"][0] - 2 * out["E"][0], out["P"][1] + 2 * out["E"][1])
    return out, res


def fft_grid_max(F, sigma, Ng):
    """max over the Ng x Ng grid of |sum F[p, mu] e^(-sigma mu) e^(i p phi) e^(i mu theta)| by a 2D FFT (the author uses matrix products), and the sums for the Lipschitz term"""
    N1, M1 = F.shape; L = (M1 - 1) // 2; mu = np.arange(-L, L + 1)
    Fs = F * np.exp(-sigma * mu.astype(float))[None, :]
    G = np.zeros((Ng, Ng), dtype=complex)
    G[:N1, mu % Ng] = Fs
    A = np.abs(np.fft.ifft2(G)) * (Ng * Ng); best = float(A.max()); ij = np.unravel_index(int(A.argmax()), A.shape)
    a = np.abs(Fs); S0 = float(a.sum()); p = np.arange(N1)[:, None]
    lip = np.pi / Ng * float((a * (p + np.abs(mu)[None, :])).sum())
    return best, lip, S0, ij


def refine_sup(F, sigma, start, Ng, mutate=None):
    """a lower bound of the sup of |f| near a grid maximum, by local ascent on the continuous function (for the width of the grid bound)"""
    from scipy.optimize import minimize
    N1, M1 = F.shape; L = (M1 - 1) // 2; mu = np.arange(-L, L + 1); p = np.arange(N1)
    Fs = F * np.exp(-sigma * mu.astype(float))[None, :]
    def f(v):
        return -abs(np.exp(1j * p * v[0]) @ Fs @ np.exp(1j * mu * v[1]))
    v0 = np.array([2 * np.pi * start[0] / Ng, 2 * np.pi * start[1] / Ng])
    r = minimize(f, v0, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-14, maxiter=2000))
    return -r.fun


_GRID = {}


def ms_mine(F, e_rem, sigma, J0, j, s, X, SG, Ng=4096, mutate=None, tag=None):
    N1, M1 = F.shape; L = (M1 - 1) // 2
    key = (tag, sigma, Ng)
    if tag is None or key not in _GRID: _GRID[key] = fft_grid_max(F, sigma, Ng)
    best, lip, S0, ij = _GRID[key]
    if mutate == "lip": lip = 0.0
    T = (best + lip + 1e-10 * S0) * MARG
    mu = np.arange(-L, L + 1); p = np.arange(N1)[:, None]; J1 = J0 + j
    a = np.abs(F) * np.exp(-sigma * mu.astype(float))[None, :]
    eps = float((a * ((1 + (p + np.abs(mu)[None, :]) / J1) ** s - 1)).sum()) * MARG
    # kappa = sup over all (p, mu) of V e^(sigma |mu|) / Om, bounded on a box large enough that the maximum sits inside, and by the product bound beyond
    pp = np.arange(0, 3000, dtype=float)[:, None]; mm = np.arange(0, 3000, dtype=float)[None, :]
    kap = float(((1 + (pp + mm) / J1) ** s * np.exp(-pp * np.log(X)) * np.exp((sigma - SG) * mm)).max()) * MARG
    if mutate == "kappa": kap = 1.0
    return T + eps + kap * e_rem + 3e-16 * S0 * (1 + (N1 + L) / J1) ** s, dict(T=T, grid=best, lip=lip, eps=eps, kap=kap, ij=ij, S0=S0)


def cmp_ms_main(pkl, bjson, J0s, sigmas, js, mutate=None):
    arr, res = load_pickle_arrays(pkl); b = json.load(open(bjson)); rows = {(r["J0"], r["sigma"], r["quantity"]): float(r["bound"]) for r in b["rows"] if r["quantity"].startswith(("M_s", "T("))}
    X, SG = res["X"], res["SG"]; worst_lo = 9.0; worst_hi = 0.0; detail = []
    refined = {}
    for name in ("Y", "c", "Z", "E", "P", "PE"):
        F, er = arr[name]
        for sg in sigmas:
            for J0 in J0s:
                for j in js:
                    mine, d = ms_mine(F, er, sg, J0, j, 2, X, SG, mutate=mutate, tag=(pkl, name))
                    theirs = rows.get((J0, sg, f"M_s({name};j={j})"))
                    if theirs is None: continue
                    ratio = theirs / mine; worst_lo = min(worst_lo, ratio); worst_hi = max(worst_hi, ratio); detail.append((name, sg, J0, j, ratio))
            key = (name, sg)
            if key not in refined:
                sup = refine_sup(F, sg, d["ij"], 4096); refined[key] = (sup, d["T"], rows.get((J0s[0], sg, f"T({name})")))
    for (name, sg), (sup, tmine, ttheirs) in refined.items():
        print(f"  T({name}) sigma {sg}: refined sup {sup:.9f} <= my bound {tmine:.9f}; author's T {ttheirs if ttheirs is None else '%.9f' % ttheirs}")
    print(f"M_s: author's certified / my bound over {len(detail)} rows: smallest {worst_lo:.9f}, largest {worst_hi:.9f}")
    ok = worst_lo >= 1 - 1e-6 and all(sup <= tm for sup, tm, _ in refined.values())
    return 0 if ok else 1


def tail_check_main(J0, lmax, mutate=None):
    """my tail bound on intervals [la, lb] inside the exact range against the exact maximum of T over l in [la, lb]: the bound must be above (and how far)"""
    best, rows = exact_T(J0, lmax, 2500, None, keep="all"); allworst = 9.0
    for name in ("all", "odd_odd", "even_even", "even_odd"):
        par = None if name == "all" else 1; la = 100; worst = 9.0
        while la < lmax:
            lb = min(lmax, int(la * 1.05) + 1)
            ex = max(float(rows[(name, l)].max()) for l in range(la, lb + 1))
            tb = float(tail_interval(J0, la, lb, par, mutate).upper()); worst = min(worst, tb / ex)
            la = lb + 1
        print(f"  {name}: smallest (tail bound / exact max T) over the intervals of 5 % in [100, {lmax}]: {worst:.4f}", flush=True); allworst = min(allworst, worst)
    return 0 if allworst >= 1 else 1


# ---------------------------------------------------------------------------------------------------------------- D2 by my own recursion (float64, non-negative arrays)
# d Phi of (Y, omega) for a unit input h at power pin, harmonic 0 (differentiate Phi = A(cZ), Z = B(cY), c = 1 + 1/2 int(E c), P = (Y^2 + e u Z^2)/2, E = D[P + e1 u E (P - E)]):
#   dP = Y h + e u Z dZ,  dE = D[(1 + e1 u E) dP + e1 u (P - 2E) dE],  dc = c I(dE),  dZ = B(dc Y + c h),  out = A(dc Z + c dZ)
# with every field in absolute value (|P| + 2|E| for P - 2E) and the symbols of A and B at |mu| >= mmin(s) = max(0, nu1 + 1 - |s|), s the shift of the array they act on.
# Arrays are [p, s + L2]; I solve by the Picard iteration of dE (causal: after k sweeps the powers < pin + k are exact), a 2D FFT convolution for every product.

def conv2(a, b, N2, L2):
    """the product of two arrays [p, s + L2] (power and harmonic series), cut to the box"""
    from scipy.signal import fftconvolve
    full = fftconvolve(a, b)
    return np.maximum(full[:N2 + 1, L2:3 * L2 + 1], 0.0)


def d2_symbols(nu1, r, e, om, N2, L2):
    s = np.abs(np.arange(-L2, L2 + 1)); mm = np.maximum(0, nu1 + 1 - s).astype(float)[None, :]; p = np.arange(N2 + 1, dtype=float)[:, None]
    A = (1 + e * (2 * p + 1)) / np.sqrt((2 * p + 1) ** 2 + (om * mm) ** 2)
    B = (2 * (p + 1) / r) / np.sqrt((2 * p + 2) ** 2 + (om * mm) ** 2)
    return A, B


def shift_p(a, k=1):
    out = np.zeros_like(a); out[k:] = a[:-k]; return out


def d2_column_mine(pin, F, sym, N2, L2, r, e, e1, iters=400, tol=1e-15, mutate=None):
    """absolute majorant column of d Phi for the unit input at (pin, 0); F: dict of |Y|, |c|, |Z|, |E|, |PE| arrays [p, mu + L2]; returns the output array [p, s + L2]"""
    A, B = sym; p = np.arange(N2 + 1, dtype=float)[:, None]
    h = np.zeros((N2 + 1, 2 * L2 + 1)); h[pin, L2] = 1.0
    ch = conv2(F["c"], h, N2, L2); Yh = conv2(F["Y"], h, N2, L2)
    Iop = r / (2 * np.maximum(p, 1.0)); Hop = 1.0 / (1 + e1 * (2 * p + 2))
    def psi(dE):
        dc = conv2(F["c"], shift_p(dE) * Iop, N2, L2)
        zin = conv2(dc, F["Y"], N2, L2) + ch
        dZ = np.zeros_like(zin); dZ[:-1] = zin[1:] * B[:-1]
        dP = Yh + e * r * shift_p(conv2(F["Z"], dZ, N2, L2))
        inner = dP + e1 * r * shift_p(conv2(F["E"], dP, N2, L2)) + e1 * r * shift_p(conv2(F["PE"], dE, N2, L2))
        if mutate == "noPE": inner = dP + e1 * r * shift_p(conv2(F["E"], dP, N2, L2))
        return inner * Hop, dc, dZ
    dE = np.zeros_like(h)
    for it in range(iters):
        dEn, dc, dZ = psi(dE)
        if np.abs(dEn - dE).max() < tol * max(1.0, np.abs(dEn).max()) and it > 3: dE = dEn; break
        dE = dEn
    dEn, dc, dZ = psi(dE)
    out = (conv2(dc, F["Z"], N2, L2) + conv2(F["c"], dZ, N2, L2)) * A
    return out


def d2_mine_main(pkl, nu1, J0s, N2, L2, pins, mutate=None, verbose=True):
    arr, res = load_pickle_arrays(pkl); J = res["J"]; Lr = res["L"]
    om = res["omega"]; r = 1.0 / 25; e = 1.0 / 98; e1 = 1.0 / 97
    def crop(F): return np.abs(F[:N2 + 1, Lr - L2:Lr + L2 + 1])
    F = {k: crop(arr[k][0]) for k in "YcZE"}; F["PE"] = crop(arr["P"][0]) + 2 * crop(arr["E"][0])
    sym = d2_symbols(nu1, r, e, om, N2, L2); P = np.arange(N2 + 1.0)[:, None]; S = np.abs(np.arange(-L2, L2 + 1.0))[None, :]
    C = {J0: 0.0 for J0 in J0s}; Rrow = {J0: np.zeros(N2 + 1) for J0 in J0s}; cols = {J0: {} for J0 in J0s}
    for pin in pins:
        out = d2_column_mine(pin, F, sym, N2, L2, r, e, e1, mutate=mutate)
        for J0 in J0s:
            rho = (1 + (np.abs(P - pin) + S) / (J0 + nu1)) ** 2
            w_ = out * rho; col = float(w_.sum()); C[J0] = max(C[J0], col); Rrow[J0] += w_.sum(1); cols[J0][pin] = col
        if verbose: print(f"  pin {pin}: column sum (J0 {J0s[0]}) {cols[J0s[0]][pin]:.6f}, unweighted {float(out.sum()):.6f}", flush=True)
    return {J0: dict(C=C[J0], R=float(Rrow[J0].max()), sqrtCR=(C[J0] * float(Rrow[J0].max())) ** 0.5, argC=max(cols[J0], key=cols[J0].get), argR=int(np.argmax(Rrow[J0]))) for J0 in J0s}


def cmp_d2_main(pkl, d2json, nu1, J0s, N2, L2, pins, mutate=None):
    d2 = json.load(open(d2json)); mine = d2_mine_main(pkl, nu1, J0s, N2, L2, pins, mutate)
    ok = True
    for J0 in J0s:
        q = {r["quantity"]: float(r["bound"]) for r in d2["rows"] if r["J0"] == J0}
        a = [q[f"D2_C_nu1_{nu1}"], q[f"D2_R_nu1_{nu1}"], q[f"D2_sqrtCR_nu1_{nu1}"]]; m = mine[J0]
        print(f"J0 {J0} nu1 {nu1}: mine C {m['C']:.6f} (column p' {m['argC']}), R {m['R']:.6f} (row p {m['argR']}), sqrtCR {m['sqrtCR']:.6f}; author's certified C {a[0]:.6f} R {a[1]:.6f} sqrtCR {a[2]:.6f}; ratio author/mine {a[2] / m['sqrtCR']:.6f}")
        ok &= (1 - 1e-6 <= a[2] / m["sqrtCR"] <= 1 + 1e-4) if len(pins) == res_J(pkl) + 2 else True
    print("D2:", "my sqrt(CR) is within 1e-4 below the author's certified one in every case" if ok else "DIFFERENT")
    return 0 if ok else 1


def res_J(pkl):
    import pickle, __main__
    __main__.Fx = Fx; return pickle.load(open(pkl, "rb"))["J"]


# ---------------------------------------------------------------------------------------------------------------- Lemma C, D1 and K Z2 in mpmath, from the lemmas' statements
def lemma_c_mine(m, r, e, e1, om, J, J0, s, jh, mutate=None):
    """A_far_weighted.md section 3: m = M_s(.; j) of Y, c, Z, E, PE, j = max(jh - 1, 0); the near bound is jh = 0"""
    import mpmath as mp
    j = max(jh - 1, 0); mY, mc, mZ, mE, mPE = [mp.mpf(m[k]) for k in ("Y", "c", "Z", "E", "PE")]
    sg = (1 + mp.mpf(1) / (J0 + j)) ** s; rh = r * sg / (2 * (jh + 1))
    t = 2 * j + 1
    if jh > J: al = e + 1 / mp.mpf(2 * J + 3) if mutate != "alpha" else e + 1 / mp.mpf(2 * J + 1)                   # the far operator: alpha = e + 1/(2J + 3)
    else: al = (1 + e * t) / mp.sqrt(t * t + om * om)                                                                   # inputs at every power: odd harmonics, mu = +-1 at least
    k = 1 + e1 * r * sg * mE; g = e1 * r * sg * mPE; den = 1 - g - k * e * sg * mZ * mY * mc * rh
    if den <= 0: return None
    xE = k * (mY + e * sg * mZ * mc) / den; xc = rh * mc * xE; xZ = (mY * xc + mc) / r
    return al * (mZ * xc + mc * xZ)


def z2_mine(costs, r, e, e1, om, J0, s, K, mutate=None):
    """K Z2~ at S -> 0 and S = 0.01 from the table of A_far_weighted_lemmas.md section 1 (L9), g by iterating the majorant system in 60 digits"""
    import mpmath as mp
    y0, c0, Z0, E0, P0 = [mp.mpf(x) for x in costs]; ru = r * (1 + mp.mpf(1) / J0) ** s; a0 = (1 + e) / mp.sqrt(1 + om * om); K = mp.mpf(K)
    def g_of(S):
        S = mp.mpf(S); xw = S / (K * om); vs = S / om
        d = mp.mpf(0)
        for it in range(3000):
            x = ru * d / 2
            dZ = (c0 * (mp.exp(x) * (y0 + S) - y0) + c0 * y0 * vs) / (r * (1 - xw))
            dP = y0 * S + S * S / 2 + e * ru * (Z0 * dZ + dZ * dZ / 2)
            nd = dP + e1 * ru * (d * (P0 + E0) + (E0 + d) * (dP + d))
            if abs(nd - d) < mp.mpf(10) ** -55 * max(1, abs(nd)): d = nd; break
            d = nd
        x = ru * d / 2
        dZ = (c0 * (mp.exp(x) * (y0 + S) - y0) + c0 * y0 * vs) / (r * (1 - xw))
        return a0 * c0 * ((mp.exp(x) * (Z0 + dZ) - Z0 + Z0 * vs) / (1 - xw) + Z0)
    g0 = a0 * c0 * Z0; h = mp.mpf(10) ** -30; g1 = (g_of(h) - g0) / h
    out = {}
    for name, S in (("S0", mp.mpf(10) ** -6), ("S0.01", mp.mpf(1) / 100)):
        q = (g_of(S) - g0 - g1 * S) / (S * S); out[name] = K * (2 if name == "S0" else 8) * q * (1 if mutate != "z2" else mp.mpf("0.9"))
    return out


def cmp_bounds_main(pkl, bjson, J0s, sigmas, mutate=None):
    import mpmath as mp
    mp.mp.dps = 60
    arr, res = load_pickle_arrays(pkl); b = json.load(open(bjson)); R = {(r["J0"], r["sigma"], r["quantity"]): float(r["bound"]) for r in b["rows"] if r["bound"] not in ("inf", "none")}
    J = res["J"]; X, SG = res["X"], res["SG"]; r = mp.mpf(1) / 25; e = mp.mpf(1) / 98; e1 = mp.mpf(1) / 97; om = mp.mpf(res["omega"]); worst = 0.0; lowest = 9.0; n = 0; lines = []
    def cmp(key, mine, note=""):
        nonlocal worst, lowest, n
        a = R.get(key)
        if a is None: return
        ratio = a / float(mine); lowest = min(lowest, ratio); worst = max(worst, ratio); n += 1; lines.append((key, a, float(mine), ratio))
    for J0 in J0s:
        Kall = R[(J0, None, "K_all")]
        for sg in sigmas:
            ms = {}
            for name in ("Y", "c", "Z", "E", "P", "PE"):
                F, er = arr[name]
                for j in (0, J + 1):
                    ms[(name, j)] = ms_mine(F, er, sg, J0, j, 2, X, SG, mutate=mutate, tag=(pkl, name))[0]; cmp((J0, sg, f"M_s({name};j={j})"), ms[(name, j)])
            if sg == 0.0:
                far = lemma_c_mine({k: ms[(k, J + 1)] for k in ("Y", "c", "Z", "E", "PE")}, r, e, e1, om, J, J0, 2, J + 2, mutate)
                cmp((J0, 0.0, "Lemma_C_far_Op"), far)
                z = z2_mine([ms[(k, 0)] for k in ("Y", "c", "Z", "E", "P")], r, e, e1, om, J0, 2, Kall, mutate)
                for nm, v in z.items(): cmp((J0, 0.0, f"K_Z2_{nm}"), v)
            near = lemma_c_mine({k: ms[(k, 0)] for k in ("Y", "c", "Z", "E", "PE")}, r, e, e1, om, J, J0, 2, 0, mutate)
            cmp((J0, sg, "Lemma_C_near_Op_sigma"), near)
            for Mb in (13, 33):
                for nu1 in (45, 57, 73, 109, 123):
                    cmp((J0, sg, f"D1_cut_M{Mb}_nu1_{nu1}"), mp.sqrt(2) * near * mp.exp(-mp.mpf(sg) * (nu1 + 1 - Mb)))
    for key, a, m_, ratio in lines:
        if key[2].startswith(("Lemma", "K_Z2")) or ratio < 1 - 1e-9: print(f"  {key}: author {a:.9g}, mine {m_:.9g}, ratio {ratio:.9f}")
    print(f"{n} constants recomputed: author/mine between {lowest:.9f} and {worst:.9f} (must be >= 1 up to the 9 printed digits)")
    return 0 if lowest >= 1 - 2e-9 and worst < 1.001 else 1


# ---------------------------------------------------------------------------------------------------------------- the remainder on a small box (a test that can fail)
def load_author(path=None):
    """the author's module (or a planted copy of it, by path), imported under another name; used only by the commands boxtest and d2box"""
    import importlib.util, os
    path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)), "far_weighted_cert.py")
    spec = importlib.util.spec_from_file_location("fwc_author", path); m = importlib.util.module_from_spec(spec); sys.modules["fwc_author"] = m; spec.loader.exec_module(m); return m


def boxtest_main(center, N, L, plant=None, X=1.02, SG=0.2, NM=60, LB=130, iters=10):
    """the author's solver on a box so small that what falls outside it dominates: every coefficient of my enclosure outside the box, and every difference inside it, is a lower bound of
    the distance between the true field and the author's array, in the weighted norm of the box; his remainder must not be below it"""
    fc = load_author(plant); fc.setup(N, L, X, SG); ct = fc.Center(center, N, L)
    res = fc.solve_fields(ct, iters=iters, tol=1e-30, verbose=False)
    rows, om, J, M, _ = load_center_rows(center, LB); F = Fields(LB, 0.2); out = F.run(rows, om, NM, verbose=False)
    out["Y"] = ([acb_poly(rw) for rw in rows], [0.0] * len(rows))
    two = arb(2) ** 256; worst = 0.0; lines = []
    for name in "YcWZPE":
        arrs, dl = out[name]; fx = res[name]; lb = 0.0
        for p in range(len(arrs)):
            mine = padded(arrs[p], 2 * LB + 1)
            for i in range(2 * LB + 1):
                m_ = i - LB; c_ = mine[i]
                if p <= N and abs(m_) <= L:
                    th = acb(arb(int(fx.re[p][L + m_])) / two, arb(int(fx.im[p][L + m_])) / two)
                    diff = float((acb(c_.real.mid(), c_.imag.mid()) - th).abs_upper().upper())
                else:
                    diff = float(acb(c_.real.mid(), c_.imag.mid()).abs_upper().upper())
                slack = float((c_.real.rad() + c_.imag.rad()).upper()) + dl[p] * np.exp(-SG * abs(m_))
                if diff > slack: lb += (diff - slack) * X ** p * np.exp(SG * abs(m_))
        ratio = lb / fx.e if fx.e > 0 else (0.0 if lb == 0 else 9e9); worst = max(worst, ratio)
        lines.append(f"  {name}: lower bound of the distance to the true field {lb:.4e}, the author's remainder {fx.e:.4e}, ratio {ratio:.4f}")
    print(f"box N {N} L {L}: author's fixed point d {res['d']:.3e} q {res['q']:.3f} eps {res['eps']:.3e}"); print("\n".join(lines))
    print(f"largest ratio {worst:.4f} (must be <= 1)")
    return 0 if worst <= 1 else 1


def boxtest_ref_main(center, pkl, N, L, plant=None, X=1.02, SG=0.2, iters=10):
    """as boxtest, with the author's big-box fields (the pickle, which I compared with my own recursion for p <= 60) as the reference: the weighted distance between the small-box
    arrays and the reference, less the reference's own remainder, must not exceed the small box's remainder"""
    import pickle
    fc = load_author(plant); __import__("__main__").Fx = fc.Fx
    ref = pickle.load(open(pkl, "rb")); Lr = ref["L"]; Nr = ref["N"]
    fc.setup(N, L, X, SG); ct = fc.Center(center, N, L)
    res = fc.solve_fields(ct, iters=iters, tol=1e-30, verbose=False)
    Om = np.power(X, np.arange(Nr + 1.0))[:, None] * np.exp(SG * np.abs(np.arange(-Lr, Lr + 1.0)))[None, :]
    worst = 0.0
    print(f"box N {N} L {L}: author's fixed point d {res['d']:.3e} q {res['q']:.3f} eps {res['eps']:.3e} (reference box {Nr} x {Lr}, remainder {ref['eps']:.2e})")
    for name in "YcWZPE":
        a = np.frompyfunc(float, 1, 1)(ref[name].re).astype(float) * 2.0 ** -256 + 1j * np.frompyfunc(float, 1, 1)(ref[name].im).astype(float) * 2.0 ** -256
        sm = res[name]; b = np.zeros_like(a)
        b[:N + 1, Lr - L:Lr + L + 1] = np.frompyfunc(float, 1, 1)(sm.re).astype(float) * 2.0 ** -256 + 1j * np.frompyfunc(float, 1, 1)(sm.im).astype(float) * 2.0 ** -256
        dist = float((np.abs(a - b) * Om).sum()) - ref[name].e
        ratio = max(dist, 0.0) / sm.e if sm.e > 0 else 0.0; worst = max(worst, ratio)
        print(f"  {name}: distance to the reference less its remainder {max(dist, 0.0):.4e}, the small box's remainder {sm.e:.4e}, ratio {ratio:.4f}")
    print(f"largest ratio {worst:.4f} (must be <= 1)")
    return 0 if worst <= 1 else 1


def d2box_main(center, pkl, nu1, N2, L2, plant=None, mutate=None, jin=3):
    """the author's d2_main (its column and row sums with the outside terms) on a small box and the first jin + 1 input powers, against my recursion on the large box for the same
    input powers: his C and R must not be below mine"""
    import pickle
    fc = load_author(plant); __import__("__main__").Fx = fc.Fx
    res = pickle.load(open(pkl, "rb")); fc.setup(N2, L2, res["X"], 0.1); ct = fc.Center(center, N2, L2)
    rows = fc.d2_main(res, ct, nu1, [70], N2, L2, 2, jin, SG2=0.1, verbose=False)
    q = {r["quantity"]: float(r["bound"]) for r in rows}
    mine = d2_mine_main(pkl, nu1, [70], res["J"] + 60, 70, list(range(jin + 1)), verbose=False)[70]
    rc, rr = q[f"D2_C_nu1_{nu1}"] / mine["C"], q[f"D2_R_nu1_{nu1}"] / mine["R"]
    print(f"box ({N2}, {L2}), input powers 0..{jin}: author's C {q[f'D2_C_nu1_{nu1}']:.9f} R {q[f'D2_R_nu1_{nu1}']:.9f}; mine on the large box C {mine['C']:.9f} R {mine['R']:.9f}; ratios {rc:.9f} {rr:.9f}")
    return 0 if min(rc, rr) >= 1 - 1e-7 else 1


def dom_main(pkl, nu1, N, pins, nus, mutate=None, iters=300):
    """Phi^abs dominates d Phi entry by entry: the true column of d Phi (complex fields, symbols with the harmonic mu = nu + s) for the unit input at (pin, nu), nu > nu1 or nu < -nu1,
    against my majorant column for the same input power; the largest ratio |d Phi[p, nu + s]| / Phi^abs[p, s] over |s| <= L - |nu|"""
    import pickle, __main__
    __main__.Fx = Fx
    res = pickle.load(open(pkl, "rb")); L = res["L"]; om = res["omega"]; r = 1 / 25; e = 1 / 98; e1 = 1 / 97
    A = {}
    for k in "YcZEP":
        fx = res[k]; A[k] = (np.frompyfunc(float, 1, 1)(fx.re).astype(float) * 2.0 ** -256 + 1j * np.frompyfunc(float, 1, 1)(fx.im).astype(float) * 2.0 ** -256)[:N + 1]
    F = {k: np.abs(A[k]) for k in "YcZE"}; F["PE"] = np.abs(A["P"]) + 2 * np.abs(A["E"])
    mu = np.arange(-L, L + 1.0); p = np.arange(N + 1.0)[:, None]
    Asym = (1 + e * (2 * p + 1)) / (2 * p + 1 + 1j * mu[None, :] * om); Bsym = 2 * (p + 1) / (r * (2 * p + 2 + 1j * mu[None, :] * om)); Hs = 1 / (1 + e1 * (2 * p + 2)); Is = r / (2 * np.maximum(p, 1.0))
    sh = lambda a: np.concatenate([np.zeros((1, a.shape[1]), a.dtype), a[:-1]])
    worst = -1.0; worst_t = 0.0; where = None
    if mutate == "mmin": nu1_m = nu1 + 12
    else: nu1_m = nu1
    sym = d2_symbols(nu1_m, r, e, om, N, L)
    for pin in pins:
        maj = d2_column_mine(pin, F, sym, N, L, r, e, e1)
        for nu0 in nus:
            h = np.zeros((N + 1, 2 * L + 1), complex); h[pin, L + nu0] = 1.0
            ch = cconv(A["c"], h, N, L); Yh = cconv(A["Y"], h, N, L)
            def psi(dE):
                dc = cconv(A["c"], sh(dE) * Is, N, L); zin = cconv(dc, A["Y"], N, L) + ch
                dZ = np.zeros_like(zin); dZ[:-1] = zin[1:] * Bsym[:-1]
                dP = Yh + e * r * sh(cconv(A["Z"], dZ, N, L)); inner = dP + e1 * r * sh(cconv(A["E"], dP, N, L)) + e1 * r * sh(cconv(A["P"] - 2 * A["E"], dE, N, L))
                return inner * Hs, dc, dZ
            dE = np.zeros_like(h)
            for it in range(iters):
                dEn, dc, dZ = psi(dE)
                if np.abs(dEn - dE).max() < 1e-15 and it > 3: dE = dEn; break
                dE = dEn
            dEn, dc, dZ = psi(dE)
            out = (cconv(dc, A["Z"], N, L) + cconv(A["c"], dZ, N, L)) * Asym
            for s_ in range(-(L - abs(nu0)) + 1, (L - abs(nu0))):
                col = np.abs(out[:, L + nu0 + s_]); m = maj[:, L + s_]; peak = float(maj.max())
                ex = float((col - m).max()) / peak                                     # excess over the majorant, relative to its largest entry (the FFT's noise is about 1e-16)
                big = m > 1e-6 * peak
                tight = float((col[big] / m[big]).max()) if big.any() else 0.0
                worst_t = max(worst_t, tight)
                if ex > worst: worst, where = ex, (pin, nu0, s_)
    print(f"domination: largest excess of |d Phi| over Phi^abs, relative to the largest entry of Phi^abs, over inputs (p', nu) in {pins} x {nus} and every output (p, s): {worst:.3e} at (p', nu, s) = {where}; "
          f"largest ratio |d Phi|/Phi^abs among the entries above 1e-6 of the peak {worst_t:.6f}")
    return 0 if worst <= 1e-12 else 1


def unpack_main(center, mutate=None):
    """my unpacking of the state (load_center_rows, scaled to r) against conv.py's Conv.unpack, which made the state: every coefficient, as exact numbers"""
    import conv
    z = np.load(center); M, J, rho, x = int(z["M"]), int(z["J"]), float(z["rho"]), z["x"]
    D, w = conv.Conv(M, J, rho).unpack(x); Lc = M + 1
    rows, om, J2, M2, e = load_center_rows(center, Lc)
    f = (arb(1) / 25) / arb(rho); worst = 0.0
    if mutate == "unpack": x = x.copy(); x[7] = np.nextafter(x[7], 9.0); D, w = conv.Conv(M, J, rho).unpack(x)
    for p in range(J + 1):
        for i in range(2 * Lc + 1):
            mu = i - Lc; ref = D[p, mu + Lc]; got = rows[p][i]
            expect = acb(arb(float(ref.real)) * f ** p, arb(float(ref.imag)) * f ** p)
            worst = max(worst, float((got - expect).abs_upper().upper()))
    print(f"unpack: largest |mine - conv.Conv.unpack scaled by (r/rho)^p| = {worst:.3e}; omega {om!r} = {float(w)!r}: {om == float(w)}; e {e!r}")
    return 0 if worst < 1e-50 and om == float(w) else 1


# ---------------------------------------------------------------------------------------------------------------- the Lipschitz constant of G, by its derivative
def cconv(a, b, N, L):
    from scipy.signal import fftconvolve
    full = fftconvolve(a, b); return full[:N + 1, L:3 * L + 1]


def lip_main(pkl, mutate=None, X=1.02, SG=0.2):
    """q at eps = 0 from my derivation of section 3 (|.| the weighted l1 norm of the pickled arrays) against the norm of the derivative of G at E, which for an l1 norm is
    the largest norm of its image of a single coefficient (p0, mu0), taken over a set of (p0, mu0)"""
    import pickle, __main__
    __main__.Fx = Fx
    res = pickle.load(open(pkl, "rb")); N, L = res["N"], res["L"]; om = res["omega"]; r = 1 / 25; e = 1 / 98; e1 = 1 / 97
    A = {}
    for k in "YcWZPE":
        fx = res[k]; A[k] = np.frompyfunc(float, 1, 1)(fx.re).astype(float) * 2.0 ** -256 + 1j * np.frompyfunc(float, 1, 1)(fx.im).astype(float) * 2.0 ** -256
    Om = np.power(X, np.arange(N + 1.0))[:, None] * np.exp(SG * np.abs(np.arange(-L, L + 1.0)))[None, :]
    nm = lambda a: float((np.abs(a) * Om).sum())
    tau = r * X; a_ = tau / 2
    Lz = nm(A["W"]) / 2; Lp = e * tau * nm(A["Z"]) * Lz
    if mutate == "lipq": Lp = Lp / 10
    q0 = 97 / 99 * (Lp * (1 + e1 * tau * nm(A["E"])) + e1 * tau * (nm(A["P"] - 2 * A["E"]) + 0.0))
    mu = np.arange(-L, L + 1.0); p = np.arange(N + 1.0)[:, None]
    Bsym = 2 * (p + 1) / (r * (2 * p + 2 + 1j * mu[None, :] * om)); Hs = 1 / (1 + e1 * (2 * p + 2)); Is = r / (2 * np.maximum(p, 1.0))
    def sh(a): out = np.zeros_like(a); out[1:] = a[:-1]; return out
    def dG(h):
        dc = cconv(A["c"], sh(h) * Is, N, L); dZ = np.zeros_like(h); zin = cconv(dc, A["Y"], N, L); dZ[:-1] = zin[1:] * Bsym[:-1]
        dP = e * r * sh(cconv(A["Z"], dZ, N, L))
        inner = dP + e1 * r * sh(cconv(h, A["P"] - A["E"], N, L) + cconv(A["E"], dP - h, N, L))
        return inner * Hs
    best = 0.0; arg = None
    for p0 in (0, 1, 2, 3, 5, 10, 20, 40, 80):
        for mu0 in (0, 1, 2, 5, 20, 60):
            h = np.zeros((N + 1, 2 * L + 1), complex); h[p0, L + mu0] = 1.0
            ratio = nm(dG(h)) / Om[p0, L + mu0]
            if ratio > best: best, arg = ratio, (p0, mu0)
    print(f"q at eps 0 from the formulas of section 3: {q0:.6f}; norm of the derivative of G on single coefficients: {best:.6f} at (p, mu) = {arg}; the author's q at his eps: {res['q']:.6f}")
    return 0 if best <= q0 else 1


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
    if pos and pos[0] == "cmpf": return cmp_fields_main(o["center"], o["fields"], int(o.get("N", 40)), int(o.get("LB", 130)), float(o.get("SG", 0.2)), o.get("mutate"))
    if pos and pos[0] == "cmpms": return cmp_ms_main(o["fields"], o["b"], [int(x) for x in o.get("J0", "45,70").split(",")], [float(x) for x in o.get("sigmas", "0,0.1,0.19").split(",")], [int(x) for x in o.get("js", "0,71").split(",")], o.get("mutate"))
    if pos and pos[0] == "tailcheck": return tail_check_main(int(o.get("J0", 45)), int(o.get("lmax", 600)), o.get("mutate"))
    if pos and pos[0] == "d2":
        J = res_J(o["fields"]); pins = [int(x) for x in o["pins"].split(",")] if "pins" in o else list(range(J + 2))
        return cmp_d2_main(o["fields"], o["d2"], int(o.get("nu1", 91)), [int(x) for x in o.get("J0", "45,70").split(",")], int(o.get("N2", J + 60)), int(o.get("L2", 70)), pins, o.get("mutate"))
    if pos and pos[0] == "bounds": return cmp_bounds_main(o["fields"], o["b"], [int(x) for x in o.get("J0", "45,70").split(",")], [float(x) for x in o.get("sigmas", "0,0.05,0.1,0.15,0.19").split(",")], o.get("mutate"))
    if pos and pos[0] == "boxref": return boxtest_ref_main(o["center"], o["fields"], int(o.get("N", 75)), int(o.get("L", 60)), o.get("plant"))
    if pos and pos[0] == "boxtest": return boxtest_main(o["center"], int(o.get("N", 30)), int(o.get("L", 64)), o.get("plant"))
    if pos and pos[0] == "d2box": return d2box_main(o["center"], o["fields"], int(o.get("nu1", 91)), int(o.get("N2", 80)), int(o.get("L2", 14)), o.get("plant"))
    if pos and pos[0] == "unpack": return unpack_main(o["center"], o.get("mutate"))
    if pos and pos[0] == "lip": return lip_main(o["fields"], o.get("mutate"))
    if pos and pos[0] == "dom": return dom_main(o["fields"], int(o.get("nu1", 91)), int(o.get("N", 100)), [int(x) for x in o.get("pins", "0,30,71").split(",")], [int(x) for x in o.get("nus", "92,100,-92,-120").split(",")], o.get("mutate"))
    if pos and pos[0] == "cmpm": return cmp_m_main(int(o.get("J0", 45)), [int(x) for x in o.get("ells", "0,1,2,3,5,8,13,40,100,300,700,1260").split(",")], o.get("mutate"))
    if pos and pos[0] == "cmpk": return cmp_k_main(int(o.get("J0", 45)), int(o.get("lmax", 300)), o.get("mutate"))
    if pos and pos[0] == "kball": return kball_main(int(o.get("J0", 45)), o.get("mutate"))
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
