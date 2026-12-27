#!/usr/bin/env python3
"""far_box_plan.py: a measured plan for a certificate of every D in [100, 175] in the weighted norm (#89, proof/A_far_box_plan.md). *numerical evidence*, float64.
No 80-bit type is used (ARM Macs run it). Imports from far_weighted.py (Fields), far_weighted_whole.py (Mats, Whole, lam_test, high_terms), far_weighted_quad.py (z2_star) and
conv.py (the centre's continuation in D); the existing far_weighted files are not edited. Writes data/far_box_plan.csv (command `table`).

    far_box_plan.py ellipse [--mutate=nofactor|lowdeg]      the matrix-polynomial inequality of section 5 on planted polynomials; exit 1 when a check fails
    (more commands are added below as the steps are done)"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")


# ---------------------------------------------------------------- section 5: from the values at N Chebyshev nodes to every s in [-1, 1]
def nodes(N):
    return np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N))


def eval_matpoly(Ck, s):
    """sum_k Ck[k] T_k(s) for coefficient matrices Ck[k] (shape (d + 1, m, n)) at the points s: returns (len(s), m, n)"""
    V = np.polynomial.chebyshev.chebvander(np.asarray(s, float), Ck.shape[0] - 1)
    return np.einsum("sk,kmn->smn", V, Ck)


def ez_factor(d, N):
    """1/cos(pi d / (2 N)): the largest ratio of a polynomial of degree d < N to its maximum over the zeros of T_N (Ehlich and Zeller 1964)"""
    assert 0 <= d < N
    return 1.0 / np.cos(np.pi * d / (2 * N))


def op2(A):
    return np.linalg.norm(A, 2, axis=(-2, -1))


def sup_from_nodes(Ck, N, mutate=None):
    """max over [-1, 1] of the 2-norm of the matrix polynomial sum Ck[k] T_k, bounded from its values at the N nodes: max_i |P(s_i)|_2 / cos(pi d / 2 N)"""
    d = Ck.shape[0] - 1; most = op2(eval_matpoly(Ck, nodes(N))).max()
    return most * (1.0 if mutate == "nofactor" else ez_factor(d, N))


def box_from_nodes(most, tau, d, N, B, rho):
    """the whole inequality of nk_box.py for a function analytic in the ellipse of sum of half axes rho with |f| <= B there:
    sup |f| <= (max_i |f(s_i)| + eps) / cos(pi d / 2N) + eps, eps = 2 B rho^-d / (rho - 1); tau is the node rounding (rows nodes at multiples of 2^-30)"""
    eps = 2 * B * rho ** (-float(d)) / (rho - 1); cs = np.cos(np.pi * d / (2 * N)) - d * N * 2.0 ** -30
    return (most + eps) / cs + eps if cs > 0 else np.inf


def extremal_poly(d, N, s0):
    """the real polynomial of degree d with |p(s_i)| <= 1 at the nodes that is largest at s0 (a linear programme in its Chebyshev coefficients)"""
    from scipy.optimize import linprog
    V = np.polynomial.chebyshev.chebvander(nodes(N), d); v0 = np.polynomial.chebyshev.chebvander(np.array([s0]), d)[0]
    r = linprog(-v0, A_ub=np.vstack([V, -V]), b_ub=np.ones(2 * N), bounds=[(None, None)] * (d + 1), method="highs")
    return r.x


def cmd_ellipse():
    bad = []; rng = np.random.default_rng(7); fine = np.linspace(-1, 1, 20001); rows = []
    def ok(name, cond, val):
        print(f"{'ok  ' if cond else 'FAIL'} {name}: {val}"); (None if cond else bad.append(name))
    # (1) random complex matrix polynomials: the inequality holds and the ratio of the true maximum to the node maximum stays below the factor
    worst = 0.0
    for d, N in ((3, 6), (5, 9), (8, 12), (11, 16), (14, 40), (20, 61)):
        for t in range(40):
            Ck = (rng.normal(size=(d + 1, 4, 3)) + 1j * rng.normal(size=(d + 1, 4, 3))) * (1.5 ** -np.arange(d + 1))[:, None, None] ** (t % 3)
            true = op2(eval_matpoly(Ck, fine)).max(); b = sup_from_nodes(Ck, N, MUTATE); worst = max(worst, true / b)
            if true > b * (1 + 1e-12): bad.append("random"); print("FAIL random", d, N, true, b); break
    ok("random complex matrix polynomials, true max / bound at most 1", "random" not in bad, f"largest ratio {worst:.4f}")
    # (2) planted: a polynomial whose maximum lies between two nodes, times a rank-one complex matrix and a second singular value; the version without the factor must fail
    for d, N in ((5, 9), (11, 16), (14, 40), (20, 61), (60, 61)):
        best = None
        for s0 in np.linspace(0.0, 1.0, 241):                                                    # the polynomial is real, so s0 >= 0 suffices by symmetry of the node set
            c = extremal_poly(d, N, s0); mx = np.abs(np.polynomial.chebyshev.chebval(fine, c)).max(); nm = np.abs(np.polynomial.chebyshev.chebval(nodes(N), c)).max()
            if best is None or mx / nm > best[0]: best = (mx / nm, s0, c)
        ratio, s0, c = best; u = rng.normal(size=4) + 1j * rng.normal(size=4); v = rng.normal(size=3) + 1j * rng.normal(size=3); u /= np.linalg.norm(u); v /= np.linalg.norm(v)
        A = np.outer(u, v.conj()) * 3.0 + 0.2 * np.outer(rng.normal(size=4), rng.normal(size=3)) * 0                            # norm 3, rank one
        Ck = c[:, None, None] * A[None]; true = op2(eval_matpoly(Ck, fine)).max(); b = sup_from_nodes(Ck, N, MUTATE); most = op2(eval_matpoly(Ck, nodes(N))).max()
        rows.append((d, N, true / most, ez_factor(d, N)))
        ok(f"planted d {d} N {N}: true max {true:.4f} between nodes (node max {most:.4f}, ratio {true / most:.4f}); bound {b:.4f}", true <= b * (1 + 1e-12) and true > most * 1.0001, f"factor {ez_factor(d, N):.4f}")
    # (3) the whole inequality with the tail: f = (1 - s/ 1.6)^-1 times a matrix, B and rho of its ellipse, against its true maximum
    d, N = 8, 24; q = 1.6; rho = q + np.sqrt(q * q - 1) - 0.01; M0 = rng.normal(size=(3, 3))
    f = lambda s: M0[None] / (q - np.asarray(s))[:, None, None]; sg = np.array(sorted(nodes(N))); most = op2(f(nodes(N))).max()
    th = np.linspace(0, 2 * np.pi, 4001); ell = (rho * np.exp(1j * th) + np.exp(-1j * th) / rho) / 2; B = (np.linalg.norm(M0, 2) / np.abs(q - ell)).max()
    lim = box_from_nodes(most, 0, d, N, B, rho); true = op2(f(fine)).max(); ok("the whole inequality (cut at degree 8, ellipse) holds on a pole at 1.6", true <= lim, f"true {true:.4f} <= {lim:.4f}")
    print("exit", 1 if bad else 0); return 1 if bad else 0


def main():
    cmd = POS[0] if POS else "ellipse"
    if cmd == "ellipse": return cmd_ellipse()
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
