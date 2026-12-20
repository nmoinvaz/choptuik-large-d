#!/usr/bin/env python3
"""#1311: numeric check of the J-M relation (notes/L1_BRANCH_OVERLAP.md section 1, FORMAL.md row 40,
`DSS/BorderedJacobi.lean`).

60 random draws, dimension n = 2..8, in numpy float64. M(s) = M0 + s M1 + s^2 M2 with M0 of rank n - 1 and kernel
spanned by t, J = [[M0, b], [c^T, 0]], b = -k M1 t. Checks:

 (i)   bordered determinant: det [[A, b], [c^T, 0]] = -c^T adj(A) b, for a singular A (M0) and for a random A,
       with adj(A) from cofactors (no inverse);
 (ii)  Jacobi: d/ds det M(s) at 0 (central differences at h = 0.001 and 0.0005, Richardson-extrapolated) equals
       tr(adj(M0) M1);
 (iii) rank one: adj(M0) = t w^T for some w (its columns are multiples of t);
 (iv)  det J = k (c . t) d/ds det M(0).

Run from lean/:   python3 review/numeric_1311.py            exit 0
Mutations, each of which must exit 1:
    --mutate=sign_b        b = +k M1 t
    --mutate=bordered_plus +c^T adj(A) b in (i)
    --mutate=drop_adj      tr(M1) in place of tr(adj(M0) M1) in (ii)
    --mutate=drop_ct       (iv) without the factor c . t
"""
import sys
import numpy as np

TOL = 1e-7


def adj(A):
    n = A.shape[0]
    C = np.zeros_like(A)
    for i in range(n):
        for j in range(n):
            minor = np.delete(np.delete(A, i, 0), j, 1)
            C[i, j] = (-1) ** (i + j) * (np.linalg.det(minor) if n > 1 else 1.0)
    return C.T


def bordered(A, b, c):
    n = A.shape[0]
    J = np.zeros((n + 1, n + 1))
    J[:n, :n] = A
    J[:n, n] = b
    J[n, :n] = c
    return J


def rel(a, b):
    return abs(a - b) / max(1.0, abs(a), abs(b))


def main(mutate=None):
    rng = np.random.default_rng(1311)
    worst = {"i_sing": 0.0, "i_gen": 0.0, "ii": 0.0, "iii": 0.0, "iv": 0.0}
    fails = []
    for d in range(60):
        n = int(rng.integers(2, 9))
        t = rng.standard_normal(n)
        # M0 = R (I - t t^T/|t|^2) with R random: kernel spanned by t, rank n - 1
        P = np.eye(n) - np.outer(t, t) / (t @ t)
        M0 = rng.standard_normal((n, n)) @ P
        M1 = rng.standard_normal((n, n))
        M2 = rng.standard_normal((n, n))
        c = rng.standard_normal(n)
        k = float(rng.uniform(0.5, 2.0))
        b = (k if mutate == "sign_b" else -k) * (M1 @ t)
        # (i)
        sgn = 1.0 if mutate == "bordered_plus" else -1.0
        for key, A in (("i_sing", M0), ("i_gen", rng.standard_normal((n, n)))):
            bb = rng.standard_normal(n) if key == "i_gen" else b
            lhs = np.linalg.det(bordered(A, bb, c))
            worst[key] = max(worst[key], rel(lhs, sgn * (c @ adj(A) @ bb)))
        # (ii)
        h = 1e-3
        dets = lambda s: np.linalg.det(M0 + s * M1 + s * s * M2)
        cd = lambda h: (dets(h) - dets(-h)) / (2 * h)
        dd = (4 * cd(h / 2) - cd(h)) / 3  # Richardson: error O(h^4)
        rhs = np.trace(M1) if mutate == "drop_adj" else np.trace(adj(M0) @ M1)
        worst["ii"] = max(worst["ii"], rel(dd, rhs))
        # (iii)
        Aj = adj(M0)
        w = Aj[np.argmax(np.abs(t)), :] / t[np.argmax(np.abs(t))]
        worst["iii"] = max(worst["iii"], np.max(np.abs(Aj - np.outer(t, w))) / max(1.0, np.max(np.abs(Aj))))
        # (iv)
        detJ = np.linalg.det(bordered(M0, b, c))
        fac = 1.0 if mutate == "drop_ct" else (c @ t)
        worst["iv"] = max(worst["iv"], rel(detJ, k * fac * dd))
    for key, v in worst.items():
        ok = v < TOL
        print("%-7s worst relative error %.3e  %s" % (key, v, "ok" if ok else "FAIL"))
        if not ok:
            fails.append(key)
    print("PASS" if not fails else "FAIL: " + ",".join(fails), "(mutation: %s)" % mutate if mutate else "")
    return 0 if not fails else 1


if __name__ == "__main__":
    mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
    sys.exit(main(mut))
