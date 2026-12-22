#!/usr/bin/env python3
"""How many theta-derivatives does each order of the outer 1/n expansion carry? (P6_scope.md 9.3, item 1; #365)

Runs solver/largeD_expand.py (Proposition 1, symbolic in a free function F(theta), no harmonic truncation) to
order NORD and counts, in every monomial of S_k, D_k, B_{k+1} and G_k, the total number of theta-derivatives of
F and of the corrections K_j. It then checks the structure that the strip-width cost rests on:

  (a) D_k has at most 2k theta-derivatives per monomial, and exactly 2k; S_k has exactly 2k - 1;
  (b) the monomial that is linear in F and has 2k derivatives is w0^(2k) F^(2k) x^(2k+1) / (2^(k-1) k!),
      the series of exp(eps w0^2 x^2 d^2/2) (a backward heat kernel in theta);
  (c) K_j enters D_k with 2(k - j) derivatives.

   python3 outer_derivatives.py [--order 3]            exit 0 when every check holds
   python3 outer_derivatives.py --mutate=w0            sets w0 = 0 (no transport): (a) must fail
   python3 outer_derivatives.py --mutate=claim         asserts one derivative per order: must fail
"""
import argparse
import os
import runpy
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EXPAND = os.path.join(HERE, "..", "..", "largeD_expand.py")


def theta_weight(expr, th):
    """Largest total count of theta-derivatives over the monomials of expr."""
    expr = sp.expand(expr)
    if expr == 0:
        return -1
    derivs = sorted(expr.atoms(sp.Derivative), key=str)
    funcs = sorted(expr.atoms(sp.core.function.AppliedUndef), key=str)
    gens = derivs + [f for f in funcs]
    if not gens:
        return 0
    poly = sp.Poly(expr, *gens)
    order = []
    for g in gens:
        order.append(len(g.variables) if isinstance(g, sp.Derivative) else 0)
    return max(sum(e * o for e, o in zip(mon, order)) for mon in poly.monoms())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--order", type=int, default=3)
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    nord = a.order

    old = sys.argv, sys.stdout
    sys.argv = ["largeD_expand.py", str(nord)]
    sys.stdout = open(os.devnull, "w")
    try:
        g = runpy.run_path(EXPAND)
    finally:
        sys.argv, sys.stdout = old
    th, x = g["th"], g["x"]
    D, S, G, B, F = g["D"], g["S"], g["G"], g["Bs"], g["F"]
    w0 = g["w"][0]
    K = {j: g["Kf"][j] for j in range(1, nord + 1)}
    if a.mutate == "w0":
        D = [sp.expand(sp.sympify(e).subs(w0, 0)) for e in D]
        S = [sp.expand(sp.sympify(e).subs(w0, 0)) for e in S]
        G = [sp.expand(sp.sympify(e).subs(w0, 0)) for e in G]
        B = [sp.expand(sp.sympify(e).subs(w0, 0)) for e in B]

    ok = True

    def check(name, cond, detail=""):
        nonlocal ok
        print(("ok   " if cond else "FAIL ") + name + (("  " + detail) if detail else ""))
        ok = ok and cond

    print(f"order  max theta-derivatives per monomial: D_k  S_k  B_(k+1)  G_k")
    for k in range(1, nord + 1):
        wd, ws = theta_weight(D[k], th), theta_weight(S[k], th)
        wb, wg = theta_weight(B[k + 1], th), theta_weight(G[k], th)
        print(f"  {k}     {wd:>3} {ws:>4} {wb:>7} {wg:>5}")
        per_order = 1 if a.mutate == "claim" else 2
        check(f"D_{k}: {per_order}k = {per_order * k} derivatives", wd == per_order * k, f"got {wd}")
        check(f"S_{k}: {per_order}k - 1 derivatives", ws == per_order * k - 1, f"got {ws}")

    for k in range(1, nord + 1):
        dtop = sp.Derivative(F, (th, 2 * k))
        top = sp.expand(D[k]).coeff(x, 2 * k + 1).coeff(w0, 2 * k).coeff(dtop)
        want = sp.Rational(1, 2 ** (k - 1) * sp.factorial(k))
        check(f"D_{k}: top linear term = F^({2 * k}) / (2^{k - 1} {k}!)", sp.simplify(top - want) == 0, f"got {top}")

    for k in range(2, nord + 1):
        for j in range(1, k):
            e = sp.expand(D[k])
            dj = max((len(d.variables) for d in e.atoms(sp.Derivative) if d.expr == K[j]), default=0)
            check(f"D_{k}: K{j} carries {2 * (k - j)} derivatives", dj == 2 * (k - j), f"got {dj}")
    print("all checks hold" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
