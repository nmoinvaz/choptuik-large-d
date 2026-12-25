"""How the 1/n terms change the backward map (#361, section 6 of proof/series_second.md).

For the model of notes/CONVERGENT_SERIES.md (c(0, theta) = 1) at M harmonics and J powers, in the units
lambda (the unknowns a_j lambda^(2j+1), so that they are of order one), compute T' = I - dR/da at the solution for
D = infinity and for finite D, in the norm sum |z_{j,mu}| rho^j e^{s mu} (rho is given for the unscaled a_j; the
program divides it by lambda^2). Prints, per D: the norm of T'_D - T'_inf over the whole truncated space, 1/(n rho),
the norm of T'_D, and the tail of T'_D outside the blocks (jb, mb).

    python3 series_second_tails_d.py STATEFILE M J LAM RHO S D1,D2,.. [--out=FILE] [--mutate=drop]

STATEFILE: series_second.py build state of the D = infinity zero (lam = 1 units). --mutate=drop leaves the 1/n terms out
of T'_D (it uses T'_inf for every D), so that the first column must be 0 and the check 'difference grows like 1/(n rho)'
fails: exit 1.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_second import Series, rescale, inf_at_J  # noqa: E402
from series_second_backward import T_from_full, weighted_norm_matrix, tail_norm  # noqa: E402


def Tmat(S, v, rho_t, s):
    alpha, beta, la, lb, w = T_from_full(S, v)
    J, nh = S.J, S.Mo // 2
    aT = -alpha.copy(); bT = -beta.copy()
    for j in range(J + 1):
        for m in range(nh):
            aT[j, m, j, m] += 1.0
    return aT, bT


def op_norm_diff(a1, b1, a2, b2, rho_t, s, mu):
    N = weighted_norm_matrix(a1 - a2, b1 - b2, rho_t, s, mu)
    return N.sum(axis=(0, 1)).max()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    state, M, J, lam, rho, s = args[0], int(args[1]), int(args[2]), float(args[3]), float(args[4]), float(args[5])
    Ds = [float(q) for q in args[6].split(",")]
    rho_t = rho / lam**2
    Sinf, vinf, h = inf_at_J(M, J, state, lam=lam)
    mu = Sinf.mu.astype(float)
    a0, b0 = Tmat(Sinf, vinf, rho_t, s)
    nh = Sinf.Mo // 2
    out = open(kw["out"], "w") if "out" in kw else None
    hdr = "D,n,eps_over_rho,norm_T_D_minus_T_inf,ratio_to_eps_over_rho,norm_T_D,tail_j24_mu21,tail_j32_mu21,tail_j40_mu21,Delta"
    print(hdr)
    if out:
        out.write(hdr + "\n")
    w, a, s_ = Sinf.blocks(vinf)
    v = None
    for D in Ds:
        eps = 1.0 / (D - 2)
        S = Series(M, J, eps, scale=lam, c0const=True)
        if v is None:
            v = S.pack(np.array([w]), None, np.concatenate([a, np.zeros((1, S.Mo))])[None], s_[None])[0]
        v, r, hh = S.newton(v, verbose=False)
        aD, bD = Tmat(S, v, rho_t, s)
        if kw.get("mutate") == "drop":
            aD, bD = a0, b0
        dn = op_norm_diff(aD, bD, a0, b0, rho_t, s, mu)
        NT = weighted_norm_matrix(aD, bD, rho_t, s, mu)
        tails = [tail_norm(NT, jb, 21, nh)[0] for jb in (24, 32, 40)]
        er = eps / rho
        row = f"{D:g},{1 / eps:.1f},{er:.4f},{dn:.4g},{dn / er:.4g},{NT.sum(axis=(0, 1)).max():.4g}," + ",".join(f"{t:.4g}" for t in tails) + f",{2 * np.pi / v[0]:.12f}"
        print(row, flush=True)
        if out:
            out.write(row + "\n")
    if kw.get("mutate") == "drop":
        sys.exit(1)


if __name__ == "__main__":
    main()
