#!/usr/bin/env python3
"""#1309: numeric check of the linear algebra of Lemma R (proof/B_tail_M7.md section 6, FORMAL.md row 27).

For random blocks (50 draws, m and n up to 9) it checks, in numpy float64:

 (a)  det T = det T_HH det Ttilde, Ttilde = T_11 - T_1H T_HH^-1 T_H1, and Ttilde invertible;
 (S)  det(I - G h') = det(I - h' G) (Sylvester), and D - h' B = (I - h' G) D;
 (c)  with A, B, C, D the blocks of the Jacobian of S-hat in (p, f) (D = d_f S_H invertible), G = B D^-1,
      h' = -T_HH^-1 T_H1, J = A - G C: the derivative of r_1 on {r_H = 0}, found by solving the constraint
      C + D f' = h' (A + B f') for f' and setting a = A + B f', equals Ttilde a, and
        a = J + G h' a   and   Ttilde a = Ttilde (I - G h')^-1 J ;
 (K)  the same number from K = T DS-hat: K_1p + K_1f f' with K_Hp + K_Hf f' = 0 (part 3 of the lemma).

Run from lean/:   python3 review/numeric_1309.py            exit 0
Mutations, each of which must exit 1:
    --mutate=drop_schur       J = A (the Schur correction G C left out of J_s)
    --mutate=swap_Gh          h' G in place of G h' in (I - G h')^-1 (m = n so that it has a shape)
    --mutate=t11_for_tilde    T_11 in place of Ttilde in (a) and (c)
"""
import sys
import numpy as np

TOL = 1e-8


def main(mutate=None):
    rng = np.random.default_rng(1309)
    worst = {"a": 0.0, "S": 0.0, "c": 0.0, "K": 0.0, "alg": 0.0}
    fails = []
    draws = 0
    maxm = 0
    while draws < 50:
        m = int(rng.integers(1, 10))
        n = int(rng.integers(1, 10))
        k = int(rng.integers(1, 10))
        if mutate == "swap_Gh":
            n = m
        T = rng.standard_normal((m + n, m + n))
        A = rng.standard_normal((m, k))
        B = rng.standard_normal((m, n))
        C = rng.standard_normal((n, k))
        D = rng.standard_normal((n, n))
        T11, T1H, TH1, THH = T[:m, :m], T[:m, m:], T[m:, :m], T[m:, m:]
        # keep the draw well conditioned: the check is of algebra, not of rounding
        h_ = -np.linalg.solve(THH, TH1)
        G = B @ np.linalg.inv(D)
        Wm = np.eye(m) - G @ h_
        if max(np.linalg.cond(M) for M in (T, THH, D, Wm, np.eye(n) - h_ @ G)) > 1e5:
            continue
        draws += 1
        maxm = max(maxm, m, n)
        Tt = T11 if mutate == "t11_for_tilde" else T11 - T1H @ np.linalg.solve(THH, TH1)

        # (a)
        lhs, rhs = np.linalg.det(T), np.linalg.det(THH) * np.linalg.det(Tt)
        e = abs(lhs - rhs) / max(1.0, abs(lhs))
        worst["a"] = max(worst["a"], e)
        if e > TOL or np.linalg.cond(Tt) > 1e8:
            fails.append(("a", e))

        # (S)
        d1 = np.linalg.det(np.eye(m) - G @ h_)
        d2 = np.linalg.det(np.eye(n) - h_ @ G)
        e = abs(d1 - d2) / max(1.0, abs(d1))
        e2 = np.abs((D - h_ @ B) - (np.eye(n) - h_ @ G) @ D).max()
        worst["S"] = max(worst["S"], e, e2)
        if e > TOL or e2 > TOL:
            fails.append(("S", max(e, e2)))

        # (c): solve the constraint for f' and compare with the closed form
        fp = np.linalg.solve(D - h_ @ B, h_ @ A - C)
        a = A + B @ fp
        direct = (T11 - T1H @ np.linalg.solve(THH, TH1)) @ a  # the true Ttilde, applied to a
        J = A if mutate == "drop_schur" else A - G @ C
        W = np.eye(m) - h_ @ G if mutate == "swap_Gh" else Wm
        formula = Tt @ np.linalg.solve(W, J)
        e = np.abs(direct - formula).max() / max(1.0, np.abs(direct).max())
        worst["c"] = max(worst["c"], e)
        if e > TOL:
            fails.append(("c", e))
        e = np.abs(a - (A - G @ C) - G @ h_ @ a).max() / max(1.0, np.abs(a).max())
        worst["alg"] = max(worst["alg"], e)
        if e > TOL:
            fails.append(("alg", e))

        # (K): the leakage Jacobian K = T DS-hat on (p, f)
        DS = np.block([[A, B], [C, D]])
        K = T @ DS
        K1p, K1f, KHp, KHf = K[:m, :k], K[:m, k:], K[m:, :k], K[m:, k:]
        fk = np.linalg.solve(KHf, -KHp)
        viaK = K1p + K1f @ fk
        e = np.abs(viaK - formula).max() / max(1.0, np.abs(viaK).max())
        worst["K"] = max(worst["K"], e)
        if e > TOL:
            fails.append(("K", e))

    print(f"draws={draws} max(m,n)={maxm} mutate={mutate}")
    for key, v in worst.items():
        print(f"  worst relative error {key}: {v:.2e}")
    if fails:
        print(f"FAIL: {len(fails)} checks failed, first {fails[0]}")
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    mut = None
    for arg in sys.argv[1:]:
        if arg.startswith("--mutate="):
            mut = arg.split("=", 1)[1]
    sys.exit(main(mut))
