"""Section 6 of proof/series_second.md: the backward map for the pair (a, s) instead of a alone, and the multiplier c^(-1).

At D = infinity the two series lines are  la_j a_j = (c * s)_j  and  lb_j s_j = (2j+2) (c * a)_(j+1),  that is
    a = T_a(s) = (1/la)(c * s),      s = T_s(a) = m (c * a)_(+1),     m_j = (2j+2)/lb_j,   |m| <= 1,
(the first is the equation for y, the second for sigma). Eliminating s by the first line, as in the other note
(its S_j is computed from D_j and the S_l, l < j), gives R_j = a_j - (shift of c a)_j * 2(j+1)/(la_j lb_j) - ... with the
couplings (c^(-1) * (la a))_j / la_j, which are NOT small: la_(j-k)/la_j -> 1 at fixed k. This program computes, at the
solution:
  (1) norm of the multiplier c^(-1) - 1 in the norm sum |z| rho^j e^(s mu) (the non-decaying part of T'),
  (2) the tails of the Jacobian of the pair map (a, s) -> (T_a, T_s) with the weights rho^j for a_j and
      t_j rho^(j+1) for s_j, t_j = sqrt(2j+2) (the factor that balances the 1/la gain against the shift s_j ~ a_(j+1)).

    python3 series_second_pair.py STATEFILE M J LAM RHO S [--mutate=drop_c]
    python3 series_second_pair.py STATEFILE M J LAM --scan --out=FILE.csv [--rhos=.. --ss=.. --jbs=.. --mb=..]

Files: data/series_second_pair_M7_J130.csv is written by
    series_second_pair.py inf_M7_J46.npy 7 130 0.2646 --scan --rhos=0.02,0.035,0.05 --ss=0 --jbs=8,16,24,32,40,60,80,100,120 --mb=7 --out=data/series_second_pair_M7_J130.csv
and data/series_second_pair_M21_J46.csv by
    series_second_pair.py inf_M21_J46.npy 21 46 0.2646 --scan --rhos=0.02,0.035 --ss=0,0.35 --jbs=8,16,24,32,40 --mb=21 --out=data/series_second_pair_M21_J46.csv

--mutate=drop_c sets c = 1 in the multiplier: (1) is then 0, the check that it is not 0 fails, exit 1.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_second import Series, inf_at_J  # noqa: E402


def c_inverse_norm(S, v, rho_t, s, mutate=None):
    """sum over k >= 1 and harmonics of |(c^(-1))_{k,mu}| rho^k e^(s mu), and the same for c - 1"""
    w, a, sg = S.blocks(v)
    a2 = np.zeros((1, S.J + 2, S.Mo)); a2[0, :S.J + 1] = a
    g, gg, h = S.gh(a2, np.zeros((1, S.J + 1, S.Mo)), None)           # g_k (even coefficients), g_0 = 1/lam
    N = S.N
    gk = gg[0] * S.lam                                               # grid values of c_k / c_0 (g_0 = 1/lam)
    if mutate == "drop_c":
        gk = gk * 0.0
        gk[0] = 1.0
    L = gk.shape[0]
    inv = np.zeros_like(gk)                                          # series inverse at every theta
    inv[0] = 1.0
    for k in range(1, L):
        inv[k] = -(gk[1:k + 1] * inv[k - 1::-1][:k]).sum(axis=0) if k > 0 else 0
    coef = inv @ S.Pe                                                # (L, Me) projected on the even basis
    nu = np.concatenate([[0], np.repeat(S.nu, 2)]).astype(float)
    wt = (rho_t ** np.arange(L))[:, None] * np.exp(s * nu)[None, :]
    wt1 = wt.copy(); wt1[0, :] = wt[0, :]
    Ainv = (np.abs(coef) * wt)[1:].sum()
    # harmonic weights count cos and sin as two numbers; this is within a factor sqrt(2) of the amplitude sum
    cc = gk @ S.Pe
    Ac = (np.abs(cc) * wt)[1:].sum()
    return Ainv, Ac, np.abs(coef[0]).sum()


def scan(state, M, J, lam, rhos, sss, jbs, mb, out):
    """tails of the pair map (balanced norm) over rho, s and blocks; csv rows"""
    S, v, h = inf_at_J(M, J, state, lam=lam)
    al, be = pair_blocks(S, v)
    nh = S.Mo // 2
    mu = S.mu.astype(float)
    with open(out, "w") as f:
        f.write("rho,s,balanced,jb,mb,tail_norm\n")
        for rho in rhos:
            for s in sss:
                for bal in (0, 1):
                    N = pair_norm(al, be, rho / lam**2, s, mu, J, bool(bal))
                    for jb in jbs:
                        if jb < J - 4:
                            f.write(f"{rho},{s},{bal},{jb},{mb},{pair_tail(N, jb, mb, nh):.6g}\n")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if "scan" in [a[2:] for a in sys.argv[1:] if a.startswith("--") and "=" not in a]:
        scan(args[0], int(args[1]), int(args[2]), float(args[3]), [float(q) for q in kw.get("rhos", "0.02,0.035,0.05").split(",")],
             [float(q) for q in kw.get("ss", "0").split(",")], [int(q) for q in kw.get("jbs", "8,16,24,32,40,60,80,100,120").split(",")],
             int(kw.get("mb", args[1])), kw["out"])
        return
    state, M, J, lam, rho, s = args[0], int(args[1]), int(args[2]), float(args[3]), float(args[4]), float(args[5])
    S, v, h = inf_at_J(M, J, state, lam=lam)
    rho_t = rho / lam**2
    Ainv, Ac, c0 = c_inverse_norm(S, v, rho_t, s, kw.get("mutate"))
    print(f"M {M} J {J} rho {rho} s {s}: ||c^-1 - 1|| = {Ainv:.4g}, ||c - 1|| = {Ac:.4g}   (cos and sin counted separately)")
    # the check: at the solution c is not 1, so the multiplier c^(-1) - 1 has a norm that is not zero
    ok = Ainv > 1e-3 and Ac > 1e-3
    print("ok" if ok else "FAIL: c^(-1) - 1 is zero")
    sys.exit(0 if ok else 1)



def pair_blocks(S, v):
    """alpha, beta of I - T~' for the pair (a, s): shape (2, J+1, nh, 2, J+1, nh); T~'= I - diag(1/la, 1/lb) dF/d(a, s)."""
    J, Mo = S.J, S.Mo
    nh = Mo // 2
    w, a, s = S.blocks(v)
    Jf = S.jac(v)
    na = (Mo - 1) + J * Mo
    ia = np.arange(1, 1 + na)
    isg = np.arange(1 + na, S.nv)
    n1 = (J + 1) * Mo
    full = np.zeros((2 * n1, 2 * n1))
    cols = np.concatenate([np.arange(1, Mo), np.arange(Mo, n1)])
    full[:, cols] = Jf[:, ia]                                      # derivative w.r.t. a (gauge column left at zero)
    full[:, n1:] = Jf[:, isg]
    mu = S.mu.astype(float)
    la = (2 * np.arange(J + 1)[:, None] + 1) + 1j * mu[None, :] * w
    lb = (2 * np.arange(J + 1)[:, None] + 2) + 1j * mu[None, :] * w
    rows = np.stack([la, lb])                                      # (2, J+1, nh)
    Z = full.reshape(2, J + 1, nh, 2, 2 * n1)
    Zc = (Z[:, :, :, 0, :] - 1j * Z[:, :, :, 1, :]) / rows[..., None]
    Zc = Zc.reshape(2, J + 1, nh, 2, J + 1, nh, 2)
    dx, dy = Zc[..., 0], Zc[..., 1]
    alpha, beta = (dx + 1j * dy) / 2, (dx - 1j * dy) / 2           # dF/d(a,s), rows already divided by la, lb
    return -alpha, -beta                                           # T~' = I - that; the identity is added by the caller


def pair_norm(alpha, beta, rho, s, mu, J, tbal, mutate=None):
    """weights: a_j: rho^j e^(s mu); s_j: tb_j rho^(j+1) e^(s mu); returns the matrix of column-sum contributions
    (2, J+1, nh, 2, J+1, nh) of T~' = I - dF"""
    nh = alpha.shape[2]
    aT, bT = alpha.copy(), beta.copy()
    for f in range(2):
        for j in range(J + 1):
            for m in range(nh):
                aT[f, j, m, f, j, m] += 1.0
    j = np.arange(J + 1)
    wa = (rho ** j)[:, None] * np.exp(s * mu)[None, :]
    tb = 1.0 / np.sqrt(rho * (2.0 * j + 2.0)) if tbal else np.ones(J + 1)
    ws = (tb * rho ** (j + 1))[:, None] * np.exp(s * mu)[None, :]
    W = np.stack([wa, ws])                                         # (2, J+1, nh)
    return (np.abs(aT) + np.abs(bT)) * W[:, :, :, None, None, None] / W[None, None, None, :, :, :].reshape(1, 1, 1, 2, J + 1, nh)


def pair_tail(N, jb, mb, nh):
    J1 = N.shape[1]
    mus = 2 * np.arange(nh) + 1
    inside = (np.arange(J1)[:, None] <= jb) & (mus[None, :] <= mb)
    out = ~inside
    M6 = N * out[None, :, :, None, None, None] * out[None, None, None, None, :, :]
    col = M6.sum(axis=(0, 1, 2))
    return col.max()


def pair_tail_parts(N, jb, mb, nh):
    """largest column sums of the four pieces (target field, source field) outside the block"""
    J1 = N.shape[1]
    mus = 2 * np.arange(nh) + 1
    inside = (np.arange(J1)[:, None] <= jb) & (mus[None, :] <= mb)
    out = ~inside
    M6 = N * out[None, :, :, None, None, None] * out[None, None, None, None, :, :]
    return {(f, g): M6[:, :, :, g].sum(axis=(1, 2))[f].max() for f in range(2) for g in range(2) if True} if False else \
        {(f, g): M6[f].sum(axis=(0, 1))[g].max() for f in range(2) for g in range(2)}


if __name__ == "__main__":
    main()
