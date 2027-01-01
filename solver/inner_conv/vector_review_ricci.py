#!/usr/bin/env python3
"""vector_review_ricci.py: brute-force check of the vector-sector equation on a warped product (#1335, proof/A_all_modes_vector_review.md).

Background ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n, Schwarzschild-Tangherlini (alpha^2 = 1/a^2 = 1 - mu / r^(n-1)), a vacuum
solution, so R_mn = 0 is the equation with the scalar field off. Perturbation h_ai = r f_a(t, r) V_i with f_a explicit and arbitrary
and V a divergence-free vector harmonic of S^n, l = 2. The first-order Ricci tensor is
    dR_mn = nabla_s dGamma^s_mn - nabla_n dGamma^s_sm,   dGamma^s_mn = (1/2) g^sl (nabla_m h_ln + nabla_n h_lm - nabla_l h_mn)
built here from Christoffel symbols and partial derivatives only. It is compared with the equation derived by hand (review, section 1)
    dR_ai / V_i = (J_a + m r^n A_a) / (2 r^n),   A_a = f_a / r, F_ab = D_a A_b - D_b A_a, J_a = D^b (r^(n+2) F_ab), m = (l - 1)(l + n)
at random points and both a, and dR_ij against nabla_(i V_j) D_a (r^(n-1) f^a) (the second equation, factor r-dependent only).
The sphere's V is checked to be an eigenvector, (nabla^2 + k_V^2) V_i = 0, k_V^2 = l (l + n - 1) - 1.
A background that is not a solution gives extra terms in dR_ai that the field equations remove, so it is no test of the equation.

    vector_review_ricci.py [--n=2,3] [--seed=1] [--mutate=sign|alpha|eig|mass]

Exit 0 when every check passes. --mutate=sign flips the sign of the m term, --mutate=alpha drops the 1/alpha of F_tr / (alpha a),
--mutate=mass uses m = k_V^2 (no -(n-1)), --mutate=eig uses a V that is not an eigenvector. Each must exit 1. float64 not used: sympy
rationals and 12-digit evaluation."""
import random
import sys

import sympy as sp

mutate = next((x.split("=")[1] for x in sys.argv if x.startswith("--mutate=")), "")
NS = [int(v) for v in next((x.split("=")[1] for x in sys.argv if x.startswith("--n=")), "2,3").split(",")]
SEED = int(next((x.split("=")[1] for x in sys.argv if x.startswith("--seed=")), "1"))


def christoffel(g, ginv, X):
    N = len(X)
    return [[[sum(ginv[s, k] * (sp.diff(g[k, m], X[nn]) + sp.diff(g[k, nn], X[m]) - sp.diff(g[m, nn], X[k])) for k in range(N)) / 2
              for nn in range(N)] for m in range(N)] for s in range(N)]


def cov_h(h, G, X):
    """nabla_m h_ln as C[m][l][n]"""
    N = len(X)
    return [[[sp.diff(h[l, nn], X[m]) - sum(G[k][m][l] * h[k, nn] + G[k][m][nn] * h[l, k] for k in range(N)) for nn in range(N)]
             for l in range(N)] for m in range(N)]


def dricci(g, h, X):
    N = len(X)
    ginv = g.inv()
    G = christoffel(g, ginv, X)
    C = cov_h(h, G, X)
    dG = [[[sum(ginv[s, l] * (C[m][l][nn] + C[nn][l][m] - C[l][m][nn]) for l in range(N)) / 2 for nn in range(N)] for m in range(N)] for s in range(N)]
    tr = [sum(dG[s][s][m] for s in range(N)) for m in range(N)]
    R = sp.zeros(N, N)
    for m in range(N):
        for nn in range(m, N):
            t1 = sum(sp.diff(dG[s][m][nn], X[s]) for s in range(N))
            t1 += sum(G[s][s][l] * dG[l][m][nn] for s in range(N) for l in range(N))
            t1 -= sum(G[l][s][m] * dG[s][l][nn] + G[l][s][nn] * dG[s][m][l] for s in range(N) for l in range(N))
            t2 = sp.diff(tr[m], X[nn]) - sum(G[l][nn][m] * tr[l] for l in range(N))
            R[m, nn] = R[nn, m] = t1 - t2
    return R


def sphere(n):
    """angles, metric gamma (diagonal entries), V_i (lower index, divergence free, l = 2), k_V^2"""
    if n == 2:
        th, ph = sp.symbols("th ph")
        ang = [th, ph]; gam = [1, sp.sin(th) ** 2]
        Vl = [0, -3 * sp.cos(th) * sp.sin(th) ** 2]
    elif n == 3:
        ps, th, ph = sp.symbols("ps th ph")
        ang = [ps, th, ph]; gam = [1, sp.sin(ps) ** 2, (sp.sin(ps) * sp.sin(th)) ** 2]
        f = sp.sin(ps) * sp.cos(th)
        Vl = [0, 0, f * gam[2]]
        if mutate == "eig":
            Vl = [0, 0, f ** 2 * gam[2]]
    else:
        raise SystemExit("n = 2 or 3")
    return ang, gam, Vl


def sphere_eig(n, ang, gam, Vl):
    """returns (nabla^2 V)_i / V_i and div V at a random point; for an eigenvector, nabla^2 V = -k^2 V"""
    g = sp.diag(*gam); gi = g.inv(); N = len(ang)
    G = christoffel(g, gi, ang)
    C = [[sp.diff(Vl[j], ang[i]) - sum(G[k][i][j] * Vl[k] for k in range(N)) for j in range(N)] for i in range(N)]
    div = sum(gi[i, i] * C[i][i] for i in range(N))
    CC = [[[sp.diff(C[j][k], ang[i]) - sum(G[q][i][j] * C[q][k] + G[q][i][k] * C[j][q] for q in range(N)) for k in range(N)] for j in range(N)] for i in range(N)]
    lap = [sum(gi[i, i] * CC[i][i][k] for i in range(N)) for k in range(N)]
    return lap, div, C


def main():
    random.seed(SEED)
    ok = True
    l = 2
    for n in NS:
        ang, gam, Vl = sphere(n)
        lap, div, Cs = sphere_eig(n, ang, gam, Vl)
        kV2 = l * (l + n - 1) - 1
        pt = {a: sp.Rational(random.randint(3, 9), 10) for a in ang}
        i = n - 1
        eig = sp.simplify((lap[i] + kV2 * Vl[i]).subs(pt)), sp.simplify(div.subs(pt))
        print(f"n = {n}: sphere check (nabla^2 V + k_V^2 V)_phi = {eig[0]}, div V = {eig[1]} at the test point")
        if eig[0] != 0 or eig[1] != 0:
            print("  FAIL: V is not a divergence-free eigenvector"); ok = False; continue
        t, r = sp.symbols("t r")
        X = [t, r] + ang
        F = 1 - sp.Rational(3, 10) / r ** (n - 1)
        al = sp.sqrt(F); aa = 1 / sp.sqrt(F)
        ft = sp.exp(r * t / 3) + r ** 2 / 2 + t
        fr = sp.sin(t) * r + t * r ** 3 / 5 + 1
        N = n + 2
        g = sp.zeros(N, N); g[0, 0] = -al ** 2; g[1, 1] = aa ** 2
        for k in range(n): g[2 + k, 2 + k] = r ** 2 * gam[k]
        h = sp.zeros(N, N)
        for k in range(n):
            h[0, 2 + k] = h[2 + k, 0] = r * ft * Vl[k]
            h[1, 2 + k] = h[2 + k, 1] = r * fr * Vl[k]
        dR = dricci(g, h, X)
        m = (l - 1) * (l + n) if mutate != "mass" else kV2
        sgn = -1 if mutate == "sign" else 1
        At, Ar = ft / r, fr / r
        W = sp.diff(Ar, t) - sp.diff(At, r)
        St = r ** (n + 2) * W / (al * aa) if mutate != "alpha" else r ** (n + 2) * W / aa
        Jt = (al / aa) * sp.diff(St, r)
        Jr = (aa / al) * sp.diff(St, t)
        ratios = []
        for _ in range(3):
            p = {t: sp.Rational(random.randint(-3, 3), 10), r: sp.Rational(random.randint(8, 19), 10)}
            p.update({a: sp.Rational(random.randint(3, 9), 10) for a in ang})
            row = []
            for ia, (J, A) in enumerate([(Jt, At), (Jr, Ar)]):
                lhs = (dR[ia, 2 + i] / Vl[i]).subs(p)
                base = ((J + sgn * m * r ** n * A) / (2 * r ** n)).subs(p)
                row.append(sp.N(lhs / base, 12))
            ratios.append(row)
        print(f"  dR_ai / V_i over (J_a + m r^n A_a) / (2 r^n), at 3 points (a = t, a = r): " + "; ".join(f"({x}, {y})" for x, y in ratios))
        good = all(abs(x - 1) < 1e-9 and abs(y - 1) < 1e-9 for x, y in ratios)
        print(f"  {'ok' if good else 'FAIL'}: dR_ai = (J_a + m r^n A_a) / (2 r^n)")
        ok &= good
        div_f = (1 / (al * aa)) * (sp.diff(al * aa * r ** (n - 1) * (-ft / al ** 2), t) + sp.diff(al * aa * r ** (n - 1) * fr / aa ** 2, r))
        rows = []
        for _ in range(3):
            p = {t: sp.Rational(random.randint(-3, 3), 10), r: sp.Rational(random.randint(8, 19), 10)}
            p.update({a: sp.Rational(random.randint(3, 9), 10) for a in ang})
            sym = [[(Cs[x][y] + Cs[y][x]).subs(p) / 2 for y in range(n)] for x in range(n)]
            vals = []
            for x in range(n):
                for y in range(x, n):
                    if abs(sym[x][y]) > 1e-12:
                        vals.append(sp.N(dR[2 + x, 2 + y].subs(p) / sym[x][y] / div_f.subs(p), 12))
            rows.append(vals)
        same = all(max(row) - min(row) < 1e-9 * max(1, abs(max(row))) for row in rows)
        print(f"  ij part: dR_ij / (nabla_(i V_j) D_a(r^(n-1) f^a)) per point: {[float(row[0]) for row in rows]} (one value at each point, same for all components)")
        print(f"  {'ok' if same else 'FAIL'}: dR_ij has the sphere tensor nabla_(i V_j) times one factor")
        ok &= same
    print("ALL OK" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
