#!/usr/bin/env python3
"""#1313: exact and high-precision check of Lemmas O, L, C and Identity H of proof/B_tail_M7.md §6 (proof/FORMAL.md
row 42, `DSS/OrderCounting.lean`). It shares with the Lean proof only the statements: no induction is used here.

Checks:
 (a) Lemma O by closure. For M = 1, 3, 5, 7 the least set D of pairs (k, h), |h| ≤ k, h ≡ k (mod 2), that contains the
     pairs outside the space (reason (i)) and is closed under reasons (ii) and (iii), is computed by iteration up to
     k = 4M + 12, with "different" pairs entering by (ii) from every (k1, h1) in D with k1 < k and |h − h1| ≤ k − k1, and
     by (iii) from every split k = k' + k'' with (k', μ) in D, k'' ≥ |h − μ| or (k'', h − μ) in D, k' ≥ |μ|.
     Then min over D of k + |h| is exactly 2M + 4 (Lemma O, and sharp), D is exactly {k + |h| ≥ 2M + 4}, and for the
     truncation of `amp_trunc.py` the minimum is 2M + 2. Corollaries: (2j + 1, 1) is outside D for j ≤ M and in D for
     j = M + 1 (σ_{M+1} is the first coefficient to change), and for amp_trunc.py in D exactly from j = M.
 (b) Lemma L. At k = 2M + 4 − |h|, h ≠ 0, no split k = k1 + k2, h = h1 + h2 has both (k1, h1) and (k2, h2) in D;
     at h = 0 (k = 2M + 4) there is one: (M + 2, M + 2) and (M + 2, −(M + 2)). Also no split of k < 2M + 4 into three
     parts has two different parts.
 (b') the linear form (`lemmaL_linear`): for integer tables A, B that differ exactly on D, products of factors of
     total order < 2M + 4 have at most one different factor and ∏A − ∏B = (A_j − B_j) ∏_{i ≠ j} A_i.
 (c) Lemma C. For random increments with |δ_{j+1}| ≤ κ |δ_j|, the sum s_∞ − s_7 = Σ_{j ≥ 1} δ_{5+2j} is within
     κ/(1 − κ) |δ_5| (mpmath, 60 digits, tail summed to 400 terms), with equality for δ_{j+1} = κ δ_j.
 (d) Identity H. Ŝ_H(λ, f) = 0 for f ∈ ℝ² (two tuning rows) and Ŝ₁(λ, f), polynomial test functions. f(λ) is solved
     by Newton in mpmath at 40 digits; G = ∂_λ Ŝ₁ − ∂_f Ŝ₁ (∂_f Ŝ_H)⁻¹ ∂_λ Ŝ_H is integrated over [0, 1] by
     Gauss–Legendre and equals Ŝ₁(1, f(1)) − Ŝ₁(0, f(0)) to 1e-25.

Run from lean/:   ~/venv/bin/python review/numeric_1313.py            exit 0
Mutations, each of which must exit 1:
    --mutate=out_low      (a) reason (i) with the odd threshold M in place of M + 2 and the even one M − 1
    --mutate=loose_order  (a) reason (ii) with |h − h1| ≤ k − k1 + 2 (the other factors' order short by 2)
    --mutate=claim_plus   (a) the claimed minimum 2M + 5
    --mutate=l_with_zero  (b) Lemma L also at h = 0
    --mutate=lin_sign     (b') the product difference with the sign of the factor's difference reversed
    --mutate=c_kappa      (c) the bound κ |δ_5| in place of κ/(1 − κ) |δ_5|
    --mutate=h_plus       (d) the Schur term with a plus sign
    --mutate=h_noinv      (d) without the inverse of ∂_f Ŝ_H
    --mutate=h_transpose  (d) with the inverse of the transpose of ∂_f Ŝ_H
"""
import itertools
import sys

import mpmath as mp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


def pairs(K):
    return [(k, h) for k in range(K + 1) for h in range(-k, k + 1) if (k - h) % 2 == 0]


def closure(M, trunc=False):
    K = 4 * M + 12
    allp = pairs(K)

    def outside(h):
        a = abs(h)
        if h % 2 != 0:
            return a >= (M if mut == "out_low" else M + 2)
        if trunc:
            return a >= M + 1
        return a >= (M - 1 if mut == "out_low" else M + 3)

    slack = 2 if mut == "loose_order" else 0
    D = {p for p in allp if outside(p[1])}
    changed = True
    while changed:
        changed = False
        for (k, h) in allp:
            if (k, h) in D:
                continue
            new = False
            for (k1, h1) in D:                                              # reason (ii)
                if k1 < k and abs(h - h1) <= k - k1 + slack:
                    new = True
                    break
            if not new:                                                     # reason (iii)
                for k1 in range(0, k + 1):
                    k2 = k - k1
                    for mu in range(-k1, k1 + 1):                           # (k', μ) different, k'' ≥ |h − μ|
                        if (k1, mu) in D and k1 < k and k2 + slack >= abs(h - mu):
                            new = True
                    for mu in range(-k1, k1 + 1):                           # (k'', h − μ) different, k' ≥ |μ|
                        if (k2, h - mu) in D and k2 < k and k1 + slack >= abs(mu):
                            new = True
                    if new:
                        break
            if new:
                D.add((k, h))
                changed = True
    return D, allp


# (a) and (b)
for M in (1, 3, 5, 7):
    for trunc in (False, True):
        D, allp = closure(M, trunc)
        T = 2 * M + (2 if trunc else 4)
        claim = T + 1 if mut == "claim_plus" else T
        low = min(k + abs(h) for k, h in D)
        if low != claim:
            fail("M=%d trunc=%s: min k+|h| over D is %d, claimed %d" % (M, trunc, low, claim))
        if D != {p for p in allp if p[0] + abs(p[1]) >= T}:
            fail("M=%d trunc=%s: D is not {k + |h| >= %d}" % (M, trunc, T))
        first = [j for j in range(0, 2 * M + 4) if (2 * j + 1, 1) in D]
        want = M if trunc else M + 1
        if not first or first[0] != want:
            fail("M=%d trunc=%s: first sigma_j that changes is %s, want %d" % (M, trunc, first[:1], want))
        if not trunc:
            for nu in range(3, M + 1, 2):
                for k in range(nu, 2 * M + 3 - nu + 1, 2):
                    if (k, nu) in D:
                        fail("M=%d: f_%d^(%d) differs" % (M, nu, k))
        if not trunc:
            # Lemma L at the threshold, two parts
            for h in range(-(2 * M + 3), 2 * M + 4):
                if h == 0 and mut != "l_with_zero":
                    continue
                k = 2 * M + 4 - abs(h)
                if k < 0:
                    continue
                for k1 in range(0, k + 1):
                    for h1 in range(-k1, k1 + 1):
                        if (k1, h1) in D and (k - k1, h - h1) in D:
                            fail("M=%d: two different factors at k=%d, h=%d: (%d,%d) (%d,%d)"
                                 % (M, k, h, k1, h1, k - k1, h - h1))
            if ((M + 2, M + 2) not in D) or ((M + 2, -(M + 2)) not in D) or 2 * (M + 2) != 2 * M + 4:
                fail("M=%d: the h = 0 witness is missing" % M)
            # three parts, total order below 2M + 4: at most one different
            if M <= 3:
                for k in range(0, 2 * M + 4):
                    for ks in itertools.product(range(0, k + 1), repeat=2):
                        if sum(ks) > k:
                            continue
                        k3 = k - sum(ks)
                        kk = ks + (k3,)
                        dif = [i for i in range(3) if any((kk[i], h) in D for h in range(-kk[i], kk[i] + 1))]
                        if len(dif) >= 2:
                            fail("M=%d: three parts of order %d with two different parts %s" % (M, k, kk))
print("(a), (b): closure for M = 1, 3, 5, 7 done")

# (b') the linear form: coefficient tables A, B that differ exactly on D, products of total order < 2M + 4
rng0 = __import__("random").Random(7)
for M in (1, 3):
    D, allp = closure(M)
    A = {p: rng0.randint(-5, 5) for p in allp}
    B = {p: (A[p] + rng0.choice([-3, -2, -1, 1, 2, 3]) if p in D else A[p]) for p in allp}
    for trial in range(400):
        r = rng0.randint(1, 4)
        fac = [rng0.choice(allp) for _ in range(r)]
        if sum(p[0] for p in fac) >= 2 * M + 4:
            continue
        pa = 1
        pb = 1
        for p in fac:
            pa *= A[p]
            pb *= B[p]
        diff = [i for i, p in enumerate(fac) if A[p] != B[p]]
        if len(diff) > 1:
            fail("M=%d: two different factors in a product of order %d" % (M, sum(p[0] for p in fac)))
        if diff:
            j = diff[0]
            rest = 1
            for i, p in enumerate(fac):
                if i != j:
                    rest *= A[p]
            sign = -1 if mut == "lin_sign" else 1
            if pa - pb != sign * (A[fac[j]] - B[fac[j]]) * rest:
                fail("M=%d: the product difference is not linear in the different factor" % M)
        elif pa != pb:
            fail("M=%d: equal factors, different products" % M)
print("(b'): the linear form of a product's difference checked")

# (c) Lemma C
mp.mp.dps = 60
import random

rng = random.Random(13)
for kappa in (mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(9) / 10):
    for trial in range(6):
        d = [mp.mpf(rng.randint(1, 9)) * (-1) ** rng.randint(0, 1)]
        for j in range(1, 400):
            ratio = kappa if trial == 0 else mp.mpf(rng.random()) * kappa
            d.append(d[-1] * ratio * (-1) ** rng.randint(0, 1))
        # d[j] = delta_{5+2j}; s_inf - s_7 = sum_{j >= 1} d[j]
        tail = abs(sum(d[1:]))
        bound = (kappa if mut == "c_kappa" else kappa / (1 - kappa)) * abs(d[0])
        if trial == 0:
            d = [d[0] * kappa ** j for j in range(400)]
            tail = abs(sum(d[1:]))
        if tail > bound * (1 + mp.mpf(10) ** -40):
            fail("Lemma C: |s_inf - s_7| = %s > %s (kappa %s)" % (mp.nstr(tail, 8), mp.nstr(bound, 8), kappa))
        if trial == 0 and abs(tail - kappa / (1 - kappa) * abs(d[0])) > mp.mpf(10) ** -30 * abs(d[0]) and kappa < 0.6:
            fail("Lemma C: equality case misses by %s" % mp.nstr(tail - kappa / (1 - kappa) * abs(d[0]), 5))
print("(c): Lemma C done")

# (d) Identity H
mp.mp.dps = 40


def S1(l, f):
    f1, f2 = f
    return f1 + 3 * f2 ** 2 + l * f1 * f2 + l ** 2 * (1 - f1) + mp.mpf(1) / 3 * f2 * l


def SH(l, f):
    f1, f2 = f
    return [f1 - l * (1 + f2) + f1 ** 2 / 5 + 2 * l ** 2 * f2,
            2 * f2 + f1 * l - l ** 2 + f2 ** 2 / 3 - 3 * l * f1 ** 2 / 7]


def grad_S1(l, f):
    return mp.diff(lambda t: S1(t, f), l), [mp.diff(lambda t: S1(l, (t, f[1])), f[0]),
                                            mp.diff(lambda t: S1(l, (f[0], t)), f[1])]


def jac_f(l, f):
    J = mp.matrix(2, 2)
    for a in range(2):
        for b in range(2):
            if b == 0:
                J[a, b] = mp.diff(lambda t: SH(l, (t, f[1]))[a], f[0])
            else:
                J[a, b] = mp.diff(lambda t: SH(l, (f[0], t))[a], f[1])
    return J


def solve_f(l):
    f = mp.findroot(lambda a, b: SH(l, (a, b)), (mp.mpf(l) * 0.8, mp.mpf(l) * 0.1))
    return (f[0], f[1])


def G(l):
    f = solve_f(l)
    dl1, df1 = grad_S1(l, f)
    dlH = mp.matrix([mp.diff(lambda t: SH(t, f)[0], l), mp.diff(lambda t: SH(t, f)[1], l)])
    J = jac_f(l, f)
    if mut == "h_transpose":
        J = J.T
    if mut == "h_noinv":
        corr = sum(df1[a] * dlH[a] for a in range(2))
    else:
        sol = mp.lu_solve(J, dlH)
        corr = sum(df1[a] * sol[a] for a in range(2))
    return dl1 + corr if mut == "h_plus" else dl1 - corr


f0, f1 = solve_f(0), solve_f(1)
delta = S1(1, f1) - S1(0, f0)
integral = mp.quad(G, [0, 1], method="gauss-legendre")
err = abs(delta - integral)
print("(d): s1 - s0 = %s, integral of G = %s, |difference| = %s" % (mp.nstr(delta, 20), mp.nstr(integral, 20), mp.nstr(err, 3)))
if err > mp.mpf(10) ** -25:
    fail("Identity H: |s1 - s0 - int G| = %s" % mp.nstr(err, 5))
if abs(delta) < mp.mpf(10) ** -3:
    fail("Identity H: the test increment is too small to discriminate")

print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
