#!/usr/bin/env python3
"""A second evaluation of Lemma Z's constants (notes/P6_route3.md 10.16.1, #361), written from the note's formulas in mpmath.

    python3 route3_lemmaz_check.py [--mutate=lapse|slot]

Shared with route3_super.py --lemmaz: the exact tables X_r, r <= 99, the template's u_l and C.  That code keeps the parts of degree 0, 1 and >= 2 in
lambda apart and never subtracts; here beta is evaluated at lambda = 0, 10^-150 and C W at 400 digits and the parts come from differences.  Exit 0 iff
the three parts over D_l agree to 1e-20 relative at every nu.  Controls (exit 1): `lapse` halves the lapse's quadratic term, `slot` leaves the tail
out of S-hat's base.
"""
import sys

from flint import arb
from mpmath import mp, mpf, sqrt

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
sys.argv = sys.argv[:1]                      # route3_super reads its own --mutate at import
import route3_super as RS                    # noqa: E402

L, N0, P, RHO = 25, 99, 2, "1.2"


def dec(v):
    return mpf(v.mid().str(70, radius=False))


def beta(X, u, w, eps, nu, lam):
    """beta_nu(j), j < L, with every order summed at once and the tail lam u_l nu^(2l)"""
    n = mpf(nu)
    tail = [lam * u[k] * n ** (2 * k) for k in range(L + 1)]
    H = [sum(X[r][k] * eps ** r for r in X) + tail[k] for k in range(L + 1)]
    base = [sum(sqrt((2 * k + 1) ** 2 + (r * w) ** 2) * X[r][k] * eps ** r for r in X) + (0 if MUT == "slot" else tail[k] * (2 * k + 1 + n * w))
            for k in range(L + 1)]
    E = [mpf(0)] + [sum(H[a] * H[i - 1 - a] for a in range(i)) / (8 if MUT == "lapse" else 4) for i in range(1, L + 1)]
    G = [mpf(1)]
    for i in range(1, L + 1):
        G.append(sum(G[a] * E[i - a] for a in range(i)) / (2 * i))
    S = []
    for k in range(L + 1):
        S.append(base[k] + sum(G[i] * S[k - i] for i in range(1, k + 1)))
    return [(2 * j + 2 + n * w) / (4 * (j + 1)) * sum(G[i] * S[j - i] for i in range(1, j + 1)) + sum(G[i] * H[j + 1 - i] for i in range(1, j + 2))
            for j in range(L)]


def main():
    mp.dps = 400
    M = RS.make_arb(L)
    for nu in range(3, N0 + 1, 2):
        M.add_order(nu)
    Q, _, ua, Ca = RS.lz_consts(M, N0, "1/50", P, 1.02)
    rho = RS.parse_q(RHO)
    X = {r: [dec(v) for v in M.X[r][:L + 1]] for r in M.X}
    u, C, w, W = [dec(v) for v in ua], dec(Ca), dec(M.w), mpf(N0) / 2
    r0, eps, d, ok = mpf(12) / 10, mpf(12) / 10 * sqrt(50), mpf(10) ** -150, True
    print("| nu | B0/D | B1/D | B2/D | sum | largest relative difference |\n|---|---|---|---|---|---|")
    for nu in (301, 501, 1001, 5101, 10 ** 8 + 1):
        wn, n = mpf(N0) ** 2 / mpf(nu) ** 2, mpf(nu)
        Sw = 4 / (r0 ** 2 - 1) + n ** 3 * r0 ** (-(nu // 2)) / (2 * 101 ** 2)
        b0 = beta(X, u, w, eps, nu, mpf(0))
        b1 = [(y - x) / d for x, y in zip(b0, beta(X, u, w, eps, nu, d))]
        full = beta(X, u, w, eps, nu, C * W)
        mine = [[b0[k] * r0 ** (-nu) / (C * wn) / n ** (2 * k + 2), Sw * b1[k] / n ** (2 * k + 2),
                 (full[k] - b0[k] - C * W * b1[k]) / (C * wn) / n ** (2 * k + 2)] for k in range(L)]
        Sa = 4 / (rho * rho - 1) + arb(nu) ** 3 * rho ** (-(nu // 2)) / (2 * 101 ** 2)
        B1, B2, Da, _, _, B0 = RS.lz_bound(M, ua, Ca, Q, N0, P, nu, rho, rho * Q.sqrt() ** (-1), arb(N0) / 2, Sw=Sa)
        worst = max(abs(a / dec(b) - 1) for k in range(L) for a, b in zip(mine[k], (B0[k], B1[k], B2[k])))
        D = [dec(v) for v in Da]
        cols = [max(mine[k][i] / D[k] for k in range(L)) for i in range(3)] + [max(sum(mine[k]) / D[k] for k in range(L)), worst]
        print(f"| {nu} | " + " | ".join(mp.nstr(v, 5) for v in cols) + " |", flush=True)
        ok &= worst < mpf(10) ** -20
    print("PASS: both evaluations give the same three parts" if ok else "FAIL: the two evaluations differ")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
