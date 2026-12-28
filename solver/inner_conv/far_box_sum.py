#!/usr/bin/env python3
"""far_box_sum.py: the maximum over a box of a sum of norms from the nodes' sums (#89, proof/A_far_box.md 4.4, Lemma S).

For matrix polynomials P_j(s) of degree <= d < N in s = (e - e_c)/h and numbers p_j >= 0:
    max_s sum_j p_j |P_j(s)|_2  <=  max_i sum_j p_j |P_j(s_i)|_2 / cos(pi d / 2N),     s_i the zeros of T_N (Ehlich and Zeller 1964)
and the same with Phi(p_1 |P_1|, ..., p_m |P_m|) for any Phi that is a maximum of such sums with fixed coefficients (the Euclidean norm of the vector is one).
Proof: p |P|_2 = max over unit x, y of Re y* P x, so the left side is the maximum over the unit vectors of the real part of a scalar polynomial of degree <= d, and the
node maximum of that one is at most the node maximum of the sum.

    far_box_sum.py check [--mutate=nofactor|max_of_sums]     planted polynomials, one rising and one falling; exit 1 when a check fails"""
import sys

import numpy as np

_argv = sys.argv; sys.argv = sys.argv[:1]
import far_box_plan as bp  # noqa: E402
sys.argv = _argv
MUT = next((a[9:] for a in _argv if a.startswith("--mutate=")), None)


def node_sum(fams, ps, N, euclid=False):
    """max_i of sum_j p_j |P_j(s_i)| (or of sqrt(sum_j (p_j |P_j(s_i)|)^2)) over the nodes, times the factor"""
    v = np.array([p * bp.op2(bp.eval_matpoly(C, bp.nodes(N))) for p, C in zip(ps, fams)]); d = max(C.shape[0] - 1 for C in fams)
    tot = np.sqrt((v ** 2).sum(0)) if euclid else v.sum(0)
    if MUT == "max_of_sums": return float(sum(vv.max() for vv in v)) * bp.ez_factor(d, N)
    return float(tot.max()) * (1.0 if MUT == "nofactor" else bp.ez_factor(d, N))


def true_sup(fams, ps, euclid=False, M=6001):
    s = np.linspace(-1, 1, M); v = np.array([p * bp.op2(bp.eval_matpoly(C, s)) for p, C in zip(ps, fams)]); return float((np.sqrt((v ** 2).sum(0)) if euclid else v.sum(0)).max())


def check():
    rng = np.random.default_rng(11); bad = []; ok = lambda n, c, v: (print(f"{'ok  ' if c else 'FAIL'} {n}: {v}"), None if c else bad.append(n))
    # (1) random matrix polynomials, one family rising in s and one falling
    for d, N in ((8, 17), (13, 49), (13, 45), (20, 61)):
        worst = 0.0; gain = []
        for t in range(30):
            A = rng.normal(size=(d + 1, 3, 3)) * (0.6 ** np.arange(d + 1))[:, None, None]; B = rng.normal(size=(d + 1, 3, 3)) * (0.6 ** np.arange(d + 1))[:, None, None]
            A[1] = np.abs(A[1]) * 2; B[1] = -np.abs(B[1]) * 2
            for ps, eu in (((1.0, 1.0), False), ((0.7, 0.3), False), ((1.0, 1.0), True)):
                ts = true_sup([A, B], ps, eu); bd = node_sum([A, B], ps, N, eu); worst = max(worst, ts / bd)
                if ts > bd * (1 + 1e-12): bad.append("random"); print("FAIL random", d, N, ts, bd)
                if not eu: gain.append(bd / (sum(p * bp.sup_from_nodes(C, N) for p, C in zip(ps, [A, B]))))
        ok(f"random d {d} N {N}", True, f"largest true/bound {worst:.4f}; bound / (sum of separate bounds) {np.mean(gain):.3f}")
    # (2) planted extremal: the polynomial of degree d largest at s = +1 under |P(s_i)| <= 1, and the one largest at -1 (a scalar is a 1x1 matrix)
    for d, N in ((13, 49), (13, 45), (13, 41)):
        c1 = bp.extremal_poly(d, N, 1.0); c2 = bp.extremal_poly(d, N, -1.0); fam = [c1.reshape(-1, 1, 1), c2.reshape(-1, 1, 1)]
        for ps in ((1.0, 1.0), (1.0, 0.0)):
            ts = true_sup(fam, ps); bd = node_sum(fam, ps, N)
            ok(f"extremal d {d} N {N} p {ps}", ts <= bd * (1 + 1e-12), f"true sup {ts:.5f}, bound {bd:.5f}, node maximum {bd * np.cos(np.pi * d / (2 * N)):.5f}")
    # (3) the planted pair where the factor is needed: the true maximum exceeds the node maximum
    d, N = 13, 41; c1 = bp.extremal_poly(d, N, 1.0).reshape(-1, 1, 1); ts = true_sup([c1], (1.0,)); nm = float(bp.op2(bp.eval_matpoly(c1, bp.nodes(N))).max())
    ok("the node maximum alone is too small (so the factor is needed)", ts > nm * 1.01, f"true {ts:.5f}, node maximum {nm:.5f}")
    # (4) the sum helps: one family rising in s and one falling, as dN and dH move in opposite directions over the box
    for d, N in ((13, 49), (13, 45)):
        r = np.zeros((d + 1, 1, 1)); r[0] = 1.0; r[1] = 0.4; f = r.copy(); f[1] = -0.4; fam = [r, f]; ts = true_sup(fam, (1.0, 1.0)); bd = node_sum(fam, (1.0, 1.0), N)
        sep = sum(bp.sup_from_nodes(C, N) for C in fam)
        ok(f"rising + falling d {d} N {N}", ts <= bd * (1 + 1e-12) and bd < 0.8 * sep, f"true sup {ts:.4f}, sum-first bound {bd:.4f}, sum of the separate bounds {sep:.4f}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(check() if (len(_argv) > 1 and _argv[1] == "check") else 0)
