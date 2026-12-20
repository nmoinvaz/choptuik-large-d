#!/usr/bin/env python3
"""#1310: numeric check of the existence of f^r in Lemma R (proof/B_tail_M7.md section 6 part 2, FORMAL.md row 27,
`DSS/LemmaRExist.lean`).

Smooth nonlinear maps with a zero at the origin: Phi(s) = T s + a quadratic, S-hat(p, f) = (A p + B f, C p + D f) +
a quadratic, r = Phi(S-hat). 40 random draws (dim E = m, dim F = n, dim P = m, each 1..6). Checks, in numpy float64:

 (i)   d_f r_H = T_H1 B + T_HH D = T_HH (I - h' G) D, with G = B D^-1 and h' = -T_HH^-1 T_H1;
 (ii)  its inverse is D^-1 (I + h' W^-1 G) T_HH^-1 with W = I - G h' (the operator form of the Sylvester step);
 (iii) f^r exists: Newton's method on r_H(p, f) = 0 from f = 0 converges for small p, and the finite-difference
       derivative of f^r at 0 is -(d_f r_H)^-1 d_p r_H;
 (iv)  d/dp r_1(p, f^r(p)) at 0, by central differences, is Ttilde W^-1 J with Ttilde = T_11 - T_1H T_HH^-1 T_H1,
       J = A - G C;
 (v)   det(d_f r_H) = det T_HH det W det D (so the fiber map is invertible iff W is), and with G = h'^-1 (m = n)
       W = 0 and d_f r_H is singular.

Run from lean/:   python3 review/numeric_1310.py            exit 0
Mutations, each of which must exit 1:
    --mutate=drop_Winv     (I + h' G) in place of (I + h' W^-1 G) in the inverse of (ii)
    --mutate=sign_h        h' = +T_HH^-1 T_H1
    --mutate=drop_TH1B     d_f r_H = T_HH D (the T_H1 B term left out)
    --mutate=det_plus      det(I + G h') in place of det W in (v)
    --mutate=drop_schur    J = A in (iv) (the G C term left out)
"""
import sys
import numpy as np

TOL = 1e-6


def main(mutate=None):
    rng = np.random.default_rng(1310)
    worst = {"i": 0.0, "ii": 0.0, "iii_res": 0.0, "iii_der": 0.0, "iv": 0.0, "v": 0.0, "sing": 0.0}
    fails = []
    draws = 0
    while draws < 40:
        m = int(rng.integers(1, 7))
        n = int(rng.integers(1, 7))
        k = m
        T = rng.standard_normal((m + n, m + n))
        A = rng.standard_normal((m, k))
        B = rng.standard_normal((m, n))
        C = rng.standard_normal((n, k))
        D = rng.standard_normal((n, n))
        T11, T1H, TH1, THH = T[:m, :m], T[:m, m:], T[m:, :m], T[m:, m:]
        sgn = 1.0 if mutate == "sign_h" else -1.0
        hp = sgn * np.linalg.solve(THH, TH1)
        G = B @ np.linalg.inv(D)
        W = np.eye(m) - G @ hp
        Wsq = np.eye(n) - hp @ G
        if max(np.linalg.cond(M) for M in (T, THH, D, W, Wsq, TH1 @ B + THH @ D)) > 1e3:
            continue
        draws += 1
        # quadratic terms, small
        cq = 0.3 * rng.standard_normal((m + n, m + n, m + n))
        dq = 0.3 * rng.standard_normal((m + n, k + n, k + n))

        def Phi(s):
            return T @ s + np.einsum("ijk,j,k->i", cq, s, s)

        def Sh(p, f):
            x = np.concatenate([p, f])
            lin = np.concatenate([A @ p + B @ f, C @ p + D @ f])
            return lin + np.einsum("ijk,j,k->i", dq, x, x)

        def rH(p, f):
            return Phi(Sh(p, f))[m:]

        def r1(p, f):
            return Phi(Sh(p, f))[:m]

        # (i)
        dfr = TH1 @ B + THH @ D
        if mutate == "drop_TH1B":
            dfr_used = THH @ D
        else:
            dfr_used = dfr
        e = np.linalg.norm(dfr_used - THH @ Wsq @ D) / np.linalg.norm(dfr)
        worst["i"] = max(worst["i"], e)
        if e > TOL:
            fails.append(("i", e))
        # (ii)
        if mutate == "drop_Winv":
            mid = np.eye(n) + hp @ G
        else:
            mid = np.eye(n) + hp @ np.linalg.solve(W, G)
        inv = np.linalg.inv(D) @ mid @ np.linalg.inv(THH)
        e = np.linalg.norm(inv @ dfr - np.eye(n))
        worst["ii"] = max(worst["ii"], e)
        if e > TOL:
            fails.append(("ii", e))
        # (iii) Newton on r_H(p, .) = 0 at p = eps u
        h = 2e-6

        def fr(p):
            f = np.zeros(n)
            for _ in range(30):
                res = rH(p, f)
                Jf = np.empty((n, n))
                for j in range(n):
                    d = np.zeros(n)
                    d[j] = 1e-7
                    Jf[:, j] = (rH(p, f + d) - rH(p, f - d)) / 2e-7
                f = f - np.linalg.solve(Jf, res)
                if np.linalg.norm(res) < 1e-14:
                    break
            return f

        pt = 2e-7 * rng.standard_normal(k)
        ft = fr(pt)
        res = np.linalg.norm(rH(pt, ft))
        worst["iii_res"] = max(worst["iii_res"], res)
        if res > 1e-10:
            fails.append(("iii_res", res))
        dfp = np.empty((n, k))
        Hmat = np.empty((m, k))
        for j in range(k):
            d = np.zeros(k)
            d[j] = h
            fp, fm = fr(d), fr(-d)
            dfp[:, j] = (fp - fm) / (2 * h)
            Hmat[:, j] = (r1(d, fp) - r1(-d, fm)) / (2 * h)
        dprH = TH1 @ A + THH @ C
        pred = -np.linalg.solve(dfr, dprH)
        e = np.linalg.norm(dfp - pred) / max(1.0, np.linalg.norm(pred))
        worst["iii_der"] = max(worst["iii_der"], e)
        if e > 1e-4:
            fails.append(("iii_der", e))
        # (iv)
        J = A if mutate == "drop_schur" else A - G @ C
        Tt = T11 - T1H @ np.linalg.solve(THH, TH1)
        want = Tt @ np.linalg.solve(W, J)
        e = np.linalg.norm(Hmat - want) / max(1.0, np.linalg.norm(want))
        worst["iv"] = max(worst["iv"], e)
        if e > 1e-4:
            fails.append(("iv", e))
        # (v)
        Wd = np.eye(m) + G @ hp if mutate == "det_plus" else W
        lhs = np.linalg.det(dfr)
        rhs = np.linalg.det(THH) * np.linalg.det(Wd) * np.linalg.det(D)
        e = abs(lhs - rhs) / max(1.0, abs(lhs))
        worst["v"] = max(worst["v"], e)
        if e > TOL:
            fails.append(("v", e))
        # singular case: m = n and G = h'^-1, so G h' = I
        if m == n:
            Gs = np.linalg.inv(hp)
            Ws = np.eye(m) - Gs @ hp
            Bs = Gs @ D
            dfs = TH1 @ Bs + THH @ D
            scale = np.linalg.norm(TH1 @ Bs) + np.linalg.norm(THH @ D)
            sing = max(np.linalg.svd(Ws, compute_uv=False)[0], np.linalg.svd(dfs, compute_uv=False)[-1] / scale)
            worst["sing"] = max(worst["sing"], sing)
            if sing > 1e-8:
                fails.append(("sing", sing))
    print("draws", draws, "worst", {k_: float("%.2e" % v) for k_, v in worst.items()})
    if fails:
        print("FAIL", fails[:5])
        return 1
    print("ok")
    return 0


if __name__ == "__main__":
    mut = None
    for a in sys.argv[1:]:
        if a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
    sys.exit(main(mut))
