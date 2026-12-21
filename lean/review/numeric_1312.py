#!/usr/bin/env python3
"""#1312: exact check of the weak-direction bound and the grip on Δ (notes/FACTORED_HORIZON.md §2, proof/FORMAL.md row
48, `DSS/WeakDirections.lean`). It shares with the Lean proof only the statements. The matrices are built from rational
orthogonal factors (Cayley transforms of rational skew matrices), J = U diag(σ) Vᵀ with rational σ, so the singular
values and vectors are known exactly and the checks run in ℚ (sympy Rational), without an eigen-solver.

Checks, n = 5, for several seeds, k = 1, 2, 3 weakest directions S, e a rational unit vector:
 (a) ‖eᵀ J⁻¹‖² = Σᵢ (vᵢ·e)² / σᵢ²                                   (`rowNorm_sq`)
 (b) |P_V e|² ≤ σ_k² ‖eᵀ J⁻¹‖², σ_k the largest singular value in S   (`weak_bound`), and for e = v_k the equality
 (c) σ₁² ‖eᵀ J⁻¹‖² ≤ 1                                              (`sigmaMin_le`)
 (d) eᵀ (J T)⁻¹ = eᵀ J⁻¹ for a random invertible T with eᵀ T = eᵀ    (`grip_invariant`)
 (e) σ₁(J T) ≤ σ_k/|P_V e| (σ₁(J T) by mpmath, 60 digits, from the eigenvalues of (J T)ᵀ(J T)), also for e = v₁, T = 1,
     k = 1, where it is an equality                                  (`reparam_bound`)
 (f) the note's number: |P_V e|² = 0.99949 gives 1/|P_V e| − 1 between 0.02% and 0.03%
 (g) the Lean controls: J = 1, T = diag(2, 1), e = (1, 0): eᵀ (J T)⁻¹ = (1/2, 0) ≠ eᵀ J⁻¹; and σ₁ ‖eᵀ J⁻¹‖ = 1 > 1/2.

Run from lean/:   ~/venv/bin/python review/numeric_1312.py            exit 0
Mutations, each of which must exit 1:
    --mutate=sigma_sq    (a) with σᵢ in place of σᵢ²
    --mutate=small_s     (b) with σ_{k−1} in place of σ_k (e = v_k then breaks it)
    --mutate=sigma_max   (c) with the largest singular value in place of the smallest
    --mutate=keep_T      (d) with a T that does not fix eᵀ
    --mutate=half        (e) with σ_k/(2 |P_V e|)
    --mutate=pct         (f) with |P_V e|² = 0.9990
"""
import random
import sys

import mpmath as mp
import sympy as sp

mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
N = 5
mp.mp.dps = 60
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


def rand_orth(rng):
    X = sp.Matrix(N, N, lambda i, j: rng.randint(-3, 3))
    A = X - X.T
    I = sp.eye(N)
    return (I - A) * (I + A).inv()


def rand_unit(rng):
    return rand_orth(rng)[:, rng.randrange(N)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def rand_T_fixing(rng, e):
    """Invertible T with eᵀ T = eᵀ: T = B⁻¹ M B, B's first row e, M's first row (1, 0, ..., 0)."""
    while True:
        B = sp.Matrix(N, N, lambda i, j: rng.randint(-3, 3))
        B[0, :] = e.T
        M = sp.Matrix(N, N, lambda i, j: rng.randint(-3, 3))
        M[0, :] = sp.Matrix([[1] + [0] * (N - 1)])
        if B.det() != 0 and M.det() != 0:
            return B.inv() * M * B


def rand_T_free(rng):
    while True:
        T = sp.Matrix(N, N, lambda i, j: rng.randint(-3, 3))
        if T.det() != 0:
            return T


def sigma_min_mp(K):
    G = (K.T * K)
    Gm = mp.matrix([[mp.mpf(sp.Rational(G[i, j]).p) / mp.mpf(sp.Rational(G[i, j]).q) for j in range(N)]
                    for i in range(N)])
    ev = mp.eigsy(Gm, eigvals_only=True)
    return mp.sqrt(min(ev))


cases = 0
for seed in range(6):
    rng = random.Random(1312 + seed)
    U, V = rand_orth(rng), rand_orth(rng)
    sig = sorted(sp.Rational(rng.randint(1, 60), rng.randint(20, 90)) for _ in range(N))
    if len(set(sig)) < N:
        continue
    J = U * sp.diag(*sig) * V.T
    Jinv = J.inv()
    vs = [V[:, i] for i in range(N)]
    es = [rand_unit(rng), vs[0], vs[2]]
    for e in es:
        w = (e.T * Jinv)
        wn2 = sum(x * x for x in w)
        c = [dot(vs[i], e) for i in range(N)]
        # (a)
        pw = 1 if mut == "sigma_sq" else 2
        rhs = sum(c[i] ** 2 / sig[i] ** pw for i in range(N))
        cases += 1
        if wn2 != rhs:
            fail("(a) seed %d: %s != %s" % (seed, wn2, rhs))
        for k in (1, 2, 3):
            S = range(k)
            Pe2 = sum(c[i] ** 2 for i in S)
            s = sig[k - 2] if (mut == "small_s" and k > 1) else sig[k - 1]
            # (b)
            if not Pe2 <= s ** 2 * wn2:
                fail("(b) seed %d k %d: |Pe|^2 %s > s^2 |w|^2 %s" % (seed, k, Pe2, s ** 2 * wn2))
            # (c)
            sm = sig[-1] if mut == "sigma_max" else sig[0]
            if not sm ** 2 * wn2 <= 1:
                fail("(c) seed %d: sigma^2 |w|^2 = %s > 1" % (seed, sm ** 2 * wn2))
            # (d), (e)
            T = rand_T_free(rng) if mut == "keep_T" else rand_T_fixing(rng, e)
            if (e.T * T - e.T) != sp.zeros(1, N) and mut != "keep_T":
                fail("T does not fix e")
            if e.T * (J * T).inv() != e.T * Jinv:
                fail("(d) seed %d k %d: grip changed" % (seed, k))
            if Pe2 != 0:
                smin = sigma_min_mp(J * T)
                bound = mp.mpf(s.p) / mp.mpf(s.q) / mp.sqrt(mp.mpf(Pe2.p) / mp.mpf(Pe2.q))
                if mut == "half":
                    bound /= 2
                if not smin <= bound * (1 + mp.mpf(10) ** -50):
                    fail("(e) seed %d k %d: sigma_min(JT) %s > %s" % (seed, k, mp.nstr(smin, 12), mp.nstr(bound, 12)))
    # e = v_k: equality in (b), and (e) with T = 1 is an equality at k = 1
    for k in (1, 2, 3):
        e = vs[k - 1]
        wn2 = sum(x * x for x in (e.T * Jinv))
        s = sig[k - 2] if (mut == "small_s" and k > 1) else sig[k - 1]
        if not 1 <= s ** 2 * wn2:
            fail("(b) e = v_%d seed %d: 1 > %s" % (k, seed, s ** 2 * wn2))
        if mut != "small_s" and s ** 2 * wn2 != 1:
            fail("(b) e = v_%d: not an equality" % k)
    e = vs[0]
    smin = sigma_min_mp(J)
    bound = mp.mpf(sig[0].p) / mp.mpf(sig[0].q) / (2 if mut == "half" else 1)
    if not smin <= bound * (1 + mp.mpf(10) ** -50):
        fail("(e) e = v_1, T = 1: %s > %s" % (mp.nstr(smin, 12), mp.nstr(bound, 12)))
    cases += 1

# (f) the note's 0.03%
pe2 = mp.mpf("0.9990") if mut == "pct" else mp.mpf("0.99949")
gain = 1 / mp.sqrt(pe2) - 1
print("(f) 1/|P_V e| - 1 at |P_V e|^2 = %s: %s %%" % (pe2, mp.nstr(100 * gain, 6)))
if not (mp.mpf("0.02") < 100 * gain < mp.mpf("0.03")):
    fail("(f) the gain is not between 0.02%% and 0.03%%: %s" % mp.nstr(100 * gain, 6))

# (g) the controls of the Lean file
T = sp.diag(2, 1)
e = sp.Matrix([[1], [0]])
if not (e.T * (sp.eye(2) * T).inv() == sp.Matrix([[sp.Rational(1, 2), 0]]) and e.T * sp.eye(2).inv() == e.T):
    fail("(g) control: the row did not change")
if not (1 * 1 > sp.Rational(1, 2)):
    fail("(g) control: sigma_1 |w| = 1 should exceed 1/2")

print("cases:", cases)
print("PASS" if ok else "FAIL", "(mutation: %s)" % mut if mut else "")
sys.exit(0 if ok else 1)
