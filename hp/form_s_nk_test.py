#!/usr/bin/env python3
"""Planted truth for form_s_nk.gcr_q (#1117, notes/FORM_S_NK.md): A x = b with A = U diag(sigma) V^T of size n,
sigma a bulk from 1 to 1e-3 and --weak near-null values down to 10^-cond (U, V random orthogonal at 120 digits), A
and b rounded to quad-double. The
preconditioner is the QDLu of A' = A + E, E a rank-2 change of two rows (as raising kfreeze changes the horizon
block's p rows) plus a drift of relative size --drift in every entry (a state moved since the Jacobian was formed).
The products A u are exact: summed at 120 digits from A's parts and u's, then rounded to quad-double. Pass: GCR
reports convergence within --max products, and the true relative residual |b - A x| / |b| (at 120 digits, not GCR's
own r) is at most --bar. Control (--mutate col): the products use A with one column scaled by 1 + 1e-6, so GCR
solves the wrong system and the true residual must exceed the bar.

    python3 form_s_nk_test.py [--n 40] [--cond 30] [--weak 4] [--drift 1e-8] [--bar 1e-24] [--max 25]
        [--mutate none|col]

Exit 1 when the check fails, with --mutate col too: there exit 1 means the control fires, as it must.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402


def split4(x):
    """an mpf as four doubles summing to it to about 2^-212 relative"""
    out = []
    for _ in range(4):
        f = float(x)
        out.append(f)
        x -= mp.mpf(f)
    return out


def to_parts(M):
    """an mpmath matrix or vector as four part arrays"""
    if isinstance(M, mp.matrix) and M.cols > 1:
        P = np.zeros((4, M.rows, M.cols))
        for i in range(M.rows):
            for j in range(M.cols):
                P[:, i, j] = split4(M[i, j])
        return [np.ascontiguousarray(P[q]) for q in range(4)]
    P = np.zeros((4, len(M)))
    for i in range(len(M)):
        P[:, i] = split4(M[i])
    return [np.ascontiguousarray(P[q]) for q in range(4)]


def of_parts(parts):
    """part arrays (any count, 1-D) as an mpmath vector of their exact sums"""
    n = len(parts[0])
    return mp.matrix([mp.fsum(mp.mpf(float(p[i])) for p in parts) for i in range(n)])


def orth(n, rng):
    """a random orthogonal n x n matrix at the working precision (Gram-Schmidt twice on a Gaussian one)"""
    G = mp.matrix([[mp.mpf(float(x)) for x in row] for row in rng.standard_normal((n, n))])
    Q = mp.matrix(n, n)
    for j in range(n):
        v = G[:, j]
        for _ in range(2):
            for k in range(j):
                v = v - (Q[:, k].T * v)[0] * Q[:, k]
        v = v / mp.sqrt((v.T * v)[0])
        for i in range(n):
            Q[i, j] = v[i]
    return Q


def opts(argv, d):
    o = dict(d)
    for i, a in enumerate(argv):
        if a.startswith("--"):
            k, v = a[2:].split("=", 1) if "=" in a else (a[2:], argv[i + 1])
            o[k] = v
    return [], o


def main():
    from form_s_nk import gcr_q
    from multidouble import QDLu
    pos, o = opts(sys.argv[1:], dict(n="40", cond="30", weak="4", drift="1e-8", bar="1e-24", max="25",
                                    mutate="none", stall="0"))
    n, cond, drift = int(o["n"]), float(o["cond"]), float(o["drift"])
    rng = np.random.default_rng(1117)
    mp.mp.dps = 120
    U, V = orth(n, rng), orth(n, rng)
    # a bulk from 1 to 1e-3 and --weak near-null values down to 10^-cond (the top harmonics' directions)
    nw = int(o["weak"])
    sig = [mp.mpf(10) ** (-3 * i / (n - nw - 1)) for i in range(n - nw)]
    sig += [mp.mpf(10) ** (-cond * (i + 1) / nw) for i in range(nw)]
    A = U * mp.diag(sig) * V.T
    E = mp.matrix(n, n)
    for r in (n - 2, n - 1):  # two rows replaced, as kfreeze's projector changes two of the horizon block's rows
        for j in range(n):
            E[r, j] = mp.mpf(float(rng.standard_normal())) * 1e-3
    for i in range(n):
        for j in range(n):
            E[i, j] += A[i, j] * mp.mpf(float(rng.uniform(-1, 1))) * drift
    Ap = A + E
    Aq, Apq = to_parts(A), to_parts(Ap)
    Am = mp.matrix(A)
    if o["mutate"] == "col":
        for i in range(n):
            Am[i, 3] = A[i, 3] * (1 + mp.mpf("1e-6"))
    Aex = mp.matrix([[mp.fsum(mp.mpf(float(Aq[q][i, j])) for q in range(4)) for j in range(n)] for i in range(n)])
    if o["mutate"] == "col":
        Aex_apply = mp.matrix(Aex)
        for i in range(n):
            Aex_apply[i, 3] = Aex[i, 3] * (1 + mp.mpf("1e-6"))
    else:
        Aex_apply = Aex
    lu = QDLu(*Apq)

    def apply(u):
        return to_parts(Aex_apply * of_parts(u))

    def precond(r):
        return tuple(np.asarray(p) for p in lu.solve(*[np.ascontiguousarray(np.asarray(x)) for x in r]))
    b = mp.matrix([mp.mpf(float(x)) for x in rng.uniform(-1, 1, n)])
    bq = to_parts(b)
    x, info = gcr_q(apply, precond, bq, max_products=int(o["max"]), res_tol=1e-26, step_tol=1e-12, stall=int(o["stall"]))
    xv = of_parts(x)
    bv = of_parts(bq)
    r = bv - Aex * xv
    rel = float(mp.sqrt((r.T * r)[0]) / mp.sqrt((bv.T * bv)[0]))
    ok = bool(info["converged"]) and rel <= float(o["bar"])
    print(f"gcr_q planted: n {n}, cond 1e{cond:g}, rank-2 change and drift {drift:g}; {info['products']} products, "
          f"converged {info['converged']}, GCR's |r|/|b| {info['res'][-1]:.1e}, true |b - A x|/|b| {rel:.2e} against "
          f"{o['bar']}{' (control: one column of A u off by 1e-6)' if o['mutate'] != 'none' else ''}", flush=True)
    print("  GCR |r|/|b| by product: " + ", ".join(f"{x:.0e}" for x in info["res"]), flush=True)
    if o["mutate"] != "none":
        print(f"check FAIL: the control {'fires' if not ok else 'DOES NOT FIRE'}", flush=True)
        return 1 if not ok else 0
    print(f"check {'PASS' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
