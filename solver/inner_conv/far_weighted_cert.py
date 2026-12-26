#!/usr/bin/env python3
"""far_weighted_cert.py: rigorous upper bounds of the constants of the weighted norm at D 100 (#89, proof/A_far_weighted_cert.md).

Space H, weight w = (1 + (p + |mu|)/J0)^s, s = 2. Every number printed is an upper bound in ball arithmetic (python-flint arb) from the
center's bits, except the inputs listed under "what is trusted" in the note. No float64 program of the repository is imported for a
certified number (far_weighted.py and far_weighted_quad.py are imported only by the `compare` command, for the float64 values beside it).

    far_weighted_cert.py k --J0=90 --out=K90.json [--mutate=tail|ellmax|parity|count]     the product constant K (step 2)
    far_weighted_cert.py check [--mutate=...]                                              self-test of the K machinery, exit 1 on failure

Each command writes a JSON with outward rounded decimal bounds, the arb precision, the sha256 of its inputs and of this file."""
import hashlib
import json
import os
import sys
import time

import numpy as np
from flint import arb, ctx

ctx.prec = 200
U = 2.0 ** -53
SELF_HASH = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


def up(x, rel=1e-9):
    """a float64 upper bound of an arb or float, rounded up and padded by rel"""
    return float(arb(x).upper()) * (1 + rel) if not isinstance(x, float) else x * (1 + rel)


def dec(x, digits=8):
    """decimal string of an upper bound of the arb x, rounded outward"""
    return str(arb(x).upper().str(digits, radius=False, more=False)) if False else "%.*e" % (digits, float(arb(x).upper()) * (1 + 10.0 ** -digits))


# ---------------------------------------------------------------------------------------------------- K, the product constant
# K^2 = sup_n w(n)^2 sum_m w(m)^-2 w(n - m)^-2 over m = (p, mu), n - m = (P - p, nu - mu), both with power >= 0; w^-2 = a^-4,
# a = 1 + |m|_1/J0.  The summand depends on |m|_1 and |n - m|_1 only.  With G(s) = (J0/(J0 + s))^4, n = (P, nu), ell = P + |nu|,
# T(n) = (1 + ell/J0)^4 S(n), S(n) = sum_m G(|m|_1) G(|n - m|_1).  K^2 = sup T.
#   exact part (ell <= ellmax): S = M + L(pa) + L(pb) with M the sum over 0 <= mu <= nu and L(pi) the sum over mu = -d (d >= 1, d = pi mod 2)
#   (the same by symmetry for mu = nu + d), see the note, section K.  pa, pb: the parities of mu and nu - mu (None: no restriction).
#   tail part (ell > ellmax): region split of the sum, in balls.

def gvec(J0, n):
    return (J0 / (J0 + np.arange(n, dtype=float))) ** 4


class ExactT:
    """T(n) upper bounds for every n = (P, nu >= 0) with P + nu <= ellmax, as float64 sums of non-negative terms (relative error below 1e-11,
    padded by 1e-9) with the one subtraction of M bounded by an absolute term"""
    def __init__(s, J0, ellmax, Xc=40000, mutate=None):
        s.J0, s.ellmax, s.Xc, s.mutate = float(J0), int(ellmax), int(Xc), mutate
        s.g = gvec(s.J0, Xc + 2 * ellmax + 10)
        ctx.prec = 200
        j0 = arb(s.J0)
        # an upper bound of sum_{x > Xc} G(x) G(x + delta) for |delta| <= ellmax: G(x + delta) <= G(x - ellmax) for x > Xc
        s.tail_x = float((j0 ** 8 * arb(8).zeta(j0 + Xc + 1 - ellmax)).upper()) if mutate != "tail" else 0.0
        s.build_tables()

    def build_tables(s):
        """Suf[delta][q][x0] = sum_{x >= x0, x = q mod 2, x <= Xc} G(x) G(x + delta) + tail, for x0 = 0 .. ellmax + 2"""
        E, X0 = s.ellmax, s.ellmax + 3
        s.Suf = np.zeros((2 * E + 1, 2, X0), dtype=np.float64)
        xs = np.arange(s.Xc + 1)
        for di, delta in enumerate(range(-E, E + 1)):
            lo = max(0, -delta); x = xs[lo:]; v = s.g[x] * s.g[x + delta]
            for q in (0, 1):
                vq = np.where(x % 2 == q, v, 0.0)
                suf = np.cumsum(vq[::-1])[::-1]
                # suf[i] is the sum over x >= lo + i; keep x0 = 0 .. X0 - 1 (x0 < lo cannot occur: x0 = p + d >= -delta)
                row = np.zeros(X0)
                for x0 in range(lo, min(X0, s.Xc + 1)):
                    row[x0] = suf[x0 - lo]
                s.Suf[di, q, :] = row + s.tail_x

    def T_row(s, ell, pa):
        """T(P, nu = ell - P) for P = 0 .. ell, class pa in {None, 0, 1} (mu = pa mod 2; pb = nu - pa mod 2).  Returns T, and a mask of the (P) where the class is non-empty"""
        J0, g, E = s.J0, s.g, s.ellmax
        sidx = np.arange(ell + 1)
        w = g[sidx] * g[ell - sidx]
        Pw = np.cumsum(w)
        P = np.arange(ell + 1); nu = ell - P
        pb = None if pa is None else (nu - pa) % 2
        # M: sum over mu in [0, nu] (mu = pa mod 2) of Pw[mu + P] - Pw[mu - 1]
        if pa is None:
            R = np.cumsum(Pw); Rm = np.concatenate([[0.0], R])                      # Rm[j + 1] = sum_{i <= j} Pw[i]
            Mval = Rm[ell + 1] - Rm[P] - Rm[nu]                                   # sum_{mu=0}^{nu} Pw[mu + P] = R[ell] - R[P - 1]; sum Pw[mu - 1] = R[nu - 1]
        else:
            Q = np.zeros(ell + 3); Qfull = np.zeros(ell + 1)
            for j in range(ell + 1): Qfull[j] = Pw[j] + (Qfull[j - 2] if j >= 2 else 0.0)
            def Qs(j):
                j = np.asarray(j); out = np.zeros(j.shape); ok = j >= 0; out[ok] = Qfull[j[ok]]; return out
            mu0 = np.full_like(P, pa); mu1 = nu - ((nu - pa) % 2)
            ne = mu1 >= mu0
            a1 = Qs(np.where(ne, mu1 + P, -1)) - Qs(np.where(ne, mu0 + P - 2, -1))
            a2 = Qs(np.where(ne, mu1 - 1, -1)) - Qs(np.where(ne, mu0 - 3, -1))
            Mval = np.where(ne, a1 - a2, 0.0)
        merr = 16 * (ell + 10) * U * Pw.sum() * (ell + 1)                          # the subtraction: absolute error of the cumulative sums
        Mval = np.maximum(Mval, 0.0) + merr
        # L(pi): sum over p = 0 .. P of Suf[delta = ell - 2p][q][x0] with x = p + d, d >= 1 (d = pi mod 2)
        def Lcum(pi):
            p = np.arange(ell + 1); di = (ell - 2 * p) + E
            if pi is None:
                v = s.Suf[di, 0, p + 1] + s.Suf[di, 1, p + 1]
            else:
                d0 = 1 if pi == 1 else 2
                v = s.Suf[di, (p + pi) % 2, p + d0]
            return np.cumsum(v)
        if pa is None:
            L1 = Lcum(None); Ltot = 2 * L1
        else:
            La = Lcum(pa); Lb0, Lb1 = Lcum(0), Lcum(1)
            Lb = np.where(pb == 0, Lb0, Lb1); Ltot = La + Lb
        S = Mval + Ltot
        T = (1 + ell / J0) ** 4 * S * (1 + 1e-9)
        return T


def count_pts(parity, s):
    """an upper bound of the number of m = (p, mu) with |m|_1 = s and mu = pi mod 2 (parity None: all)"""
    return 2 * s + 1 if parity is None else s + 1


def tail_sum(J0, S, parity):
    """sum_{s > S} cnt(s) G(s) in balls (cnt = 2 s + 1 or s + 1), as an arb"""
    J = arb(J0); a = J + int(S) + 1
    if parity is None:
        return J ** 4 * (2 * arb(3).zeta(a) + (1 - 2 * J) * arb(4).zeta(a))
    return J ** 4 * (arb(3).zeta(a) + (1 - J) * arb(4).zeta(a))


def region_bound(J0, la, lb, parity):
    """an upper bound of T(n) for every n with la <= |n|_1 <= lb (lb None: infinity), as an arb: R1 + R2 + mid (region split of the sum)"""
    J = arb(J0); h0 = la // 2
    s = np.arange(0, h0 + 1)
    first = arb(0)
    for si in range(0, h0 + 1):
        first += count_pts(parity, si) * (J / (J + si)) ** 4 * (1 + arb(si) / (J + la - si)) ** 4
    if lb is None:
        second = 16 * tail_sum(J0, h0, parity)
    else:
        second = arb(0)
        for si in range(h0 + 1, lb // 2 + 1):
            second += count_pts(parity, si) * (J / (J + si)) ** 4 * (1 + arb(si) / (J + si)) ** 4
        second += 16 * tail_sum(J0, lb // 2, parity) * 0   # s above lb/2 does not occur in R1 for ell <= lb
    R1 = first + second
    mid = 16 * tail_sum(J0, h0, parity)
    return 2 * R1 + mid


def k_main(J0, ellmax, out, mutate=None):
    ctx.prec = 200
    t0 = time.time(); res = {"J0": J0, "s": 2, "ellmax": ellmax, "classes": {}}
    ex = ExactT(J0, ellmax, mutate=mutate)
    classes = [("all", None, None), ("parity_odd_odd", 1, 0), ("parity_even_even", 0, 0), ("parity_even_odd", 0, 1)]
    for name, pa, nupar in classes:
        best = 0.0; arg = None
        for ell in range(0, ellmax + 1):
            T = ex.T_row(ell, pa)
            if nupar is not None:
                nu = ell - np.arange(ell + 1); mask = (nu % 2) == nupar
                if not mask.any(): continue
                T = np.where(mask, T, 0.0)
            i = int(np.argmax(T))
            if T[i] > best: best, arg = float(T[i]), (i, ell - i)
        parity = None if pa is None else 1
        # tail intervals
        la = ellmax + 1; edges = []
        while la < 200000:
            lb = int(la * 1.5); edges.append((la, lb)); la = lb + 1
        edges.append((la, None))
        tb = []
        for la_, lb_ in edges:
            tb.append((la_, lb_, region_bound(J0, la_, lb_, parity)))
        tail_max = max(float(t[2].upper()) for t in tb)
        res["classes"][name] = {"exact_T_max": best, "at_P_nu": arg, "tail_T_max": tail_max,
                                "K_bound": float(arb(max(best, tail_max)).sqrt().upper()) * (1 + 1e-9), "K_exact_sup": best ** 0.5 * (1 + 1e-9), "tail": [(a, b, float(c.upper())) for a, b, c in tb]}
        print(name, "exact sup K", best ** 0.5, "at", arg, "tail K", tail_max ** 0.5, "K bound", res["classes"][name]["K_bound"], f"[{time.time() - t0:.0f} s]", flush=True)
    res["K_bound_all"] = res["classes"]["all"]["K_bound"]
    res["K_bound_parity"] = max(res["classes"][c]["K_bound"] for c in ("parity_odd_odd", "parity_even_even", "parity_even_odd"))
    res["code_sha256"] = SELF_HASH; res["prec_bits"] = ctx.prec
    if out: json.dump(res, open(out, "w"), indent=1)
    return res


def main(argv):
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--")); pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "k":
        J0 = float(o.get("J0", 90)); k_main(J0, int(o.get("ellmax", 28 * int(J0))), o.get("out"), o.get("mutate")); return 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
