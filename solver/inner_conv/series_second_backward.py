"""Section 4 of notes/CONVERGENT_SERIES.md as a skeptic (#361): the linearization of the backward map at the solution.

At D = infinity (eps = 0) the series equations of proof/series_second.md 1.4 are, for the amplitudes z_{j,mu} of a_j
(a_j = Re sum_mu z_{j,mu} e^{i mu theta}, mu odd > 0, so that the odd real basis cos, sin is read as z = c - i s):

    s_j = la_j a_j - sum_{i>=1} g_i * s_{j-i},                la_j = 2j + 1 + i mu omega     (first line)
    lb_j s_j = (2j+2) [ a_{j+1} + sum_{i>=1} g_i * a_{j+1-i} ],     lb_j = 2j + 2 + i mu omega     (second line)
    g_m = 1/(2m) sum_{i<m} g_i * h_{m-i},   h_m = 1/2 sum_{i+k=m-1} a_i * a_k                    (c, eta)

where * is the product of the real fields projected on the harmonics kept. The backward map is T(a) = a - R(a), with

    R_j(a) = [ lb_j s_j - (2j+2) (a_{j+1} + sum_{i>=1} g_i * a_{j+1-i}) ] / (la_j lb_j),   a_{J+1} = 0,

so that R_j = a_j - 2(j+1) a_{j+1} / (la_j lb_j) - (couplings to a_0 .. a_j) and T' = I - dR/da at fixed omega.
This is the map of the other note's section 4 (its D_{j,mu} = 2(j+1) D_{j+1,mu} / (la lb) + ...). The program builds dR/da
exactly (complex step), writes each (target mu, source mu') block as the real-linear map z -> alpha z + beta conj(z), whose
operator norm in |.| is |alpha| + |beta|, and evaluates the operator norm on the space with the norm
sum |z_{j,mu}| rho^j e^{s mu} (the column sums of |alpha| + |beta| times the weight of the target over the weight of the source).

    python3 series_second_backward.py STATEFILE M J [--rho=0.05 --s=0] [--mutate=norm]
    python3 series_second_backward.py STATEFILE M J --scan [--lam=0.2646 --rhos=.. --ss=.. --jbs=.. --mbs=.. --out=FILE.csv]

Files: data/series_second_backward_M21_J46.csv is written by
    series_second_backward.py inf_M21_J46.npy 21 46 --scan --lam=0.2646 --out=data/series_second_backward_M21_J46.csv
and data/series_second_backward_M7_J130.csv by
    series_second_backward.py inf_M7_J46.npy 7 130 --scan --lam=0.2646 --rhos=0.02,0.035,0.05,0.065 --ss=0 --jbs=8,16,24,32,40,60,80,100 --mbs=7 --out=data/series_second_backward_M7_J130.csv

STATEFILE: the D = infinity vector (series_second.py build, files inf_M{M}_J{J}.npy).
Prints, for the blocks j <= jb, mu <= mb: the norm of the whole T', of T' restricted to the outside of the block (both
the source and the target outside), and of its two pieces: the displayed linear term 2(j+1) / (la lb) alone, and the
couplings to the lower orders. --mutate=norm drops the weight rho^j of the sources (a wrong norm): the check that the
displayed linear term has norm 1/(rho*min|la lb|/(2(j+1))) fails to match its closed form, exit 1.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_second import Series, W_INF  # noqa: E402


def reduced_residual(S, A, w):
    """R_j(a) for a batch A of shape (K, J+1, Mo) at fixed omega w; complex-step safe. Returns amplitudes of shape
    (K, J+1, Mo/2) as complex z = c - i s (first harmonic first)."""
    K = A.shape[0]
    J, Mo = S.J, S.Mo
    a = np.zeros((K, J + 2, Mo), dtype=A.dtype)
    a[:, :J + 1] = A
    s0 = np.zeros((K, J + 1, Mo), dtype=A.dtype)
    g, gg, h = S.gh(a, s0, None)                       # eps = 0: g, h depend on a only
    ag = a @ S.EoT
    s = np.zeros((K, J + 1, Mo), dtype=A.dtype)
    sg = np.zeros((K, J + 1, S.N), dtype=A.dtype)
    for j in range(J + 1):
        acc = np.zeros((K, Mo), dtype=A.dtype)
        for i in range(1, j + 1):
            acc = acc + (gg[:, i] * sg[:, j - i]) @ S.Po
        s[:, j] = (2 * j + 1) * a[:, j] + w * S.dth(a[:, j]) - acc
        sg[:, j] = s[:, j] @ S.EoT
    ca = S.conv(gg[:, :J + 2], ag, J + 2)[:, 1:] @ S.Po            # sum_{i<=j+1} g_i a_{j+1-i}, index j
    jj = np.arange(J + 1)
    E = (2 * jj + 2)[None, :, None] * s + w * S.dth(s) - (2 * jj + 2)[None, :, None] * ca
    return E


def amp(X, S):
    """real coefficients (cos, sin) -> complex amplitudes z = c - i s per harmonic"""
    return X[..., 0::2] - 1j * X[..., 1::2]


def build_T(S, v, h=1e-30, chunk=64):
    """dR/da as blocks. Returns alpha, beta of shape (J+1, nh, J+1, nh) for target (j, mu) and source (j', mu'),
    with R = D/(la lb) applied, and the weights' ingredients."""
    J, Mo = S.J, S.Mo
    nh = Mo // 2
    w, a, s = S.blocks(v)
    n = (J + 1) * Mo
    base = a.reshape(-1)
    mu = S.mu.astype(float)
    la = (2 * np.arange(J + 1)[:, None] + 1) + 1j * mu[None, :] * w
    lb = (2 * np.arange(J + 1)[:, None] + 2) + 1j * mu[None, :] * w
    Jm = np.zeros((J + 1, nh, n), dtype=complex)           # d (R amplitude) / d (real coordinate k)
    for k0 in range(0, n, chunk):
        k1 = min(n, k0 + chunk)
        V = np.tile(base.astype(complex), (k1 - k0, 1))
        V[np.arange(k1 - k0), np.arange(k0, k1)] += 1j * h
        E = reduced_residual(S, V.reshape(k1 - k0, J + 1, Mo), w)
        Z = amp(E.imag / h, S) / (la * lb)[None]
        Jm[:, :, k0:k1] = np.transpose(Z, (1, 2, 0))
    # columns 2m, 2m+1 of source block (j', mu'): derivative w.r.t. the cos and sin coordinate x, y of z = x - i y... :
    # dz = dx - i dy, so z -> alpha z + beta conj z with  alpha = (d_x + i d_y)/2 ... see below
    Jm = Jm.reshape(J + 1, nh, J + 1, nh, 2)
    dx, dy = Jm[..., 0], Jm[..., 1]                      # response to dc and ds
    # source variation: dz' = dc - i ds. Response R = alpha dz' + beta conj(dz') with dc = Re dz', ds = -Im dz'
    #   R = dx dc + dy ds = dx (dz' + conj dz')/2 + dy i (dz' - conj dz')/2 ... (ds = (dz' - conj dz')/(2i) * (-1) * ... )
    # dc = (dz' + conj dz')/2 ; ds = -(dz' - conj dz')/(2i) = i (dz' - conj dz')/2
    alpha = (dx + 1j * dy) / 2
    beta = (dx - 1j * dy) / 2
    return alpha, beta, la, lb, w


def weighted_norm_matrix(alpha, beta, rho, s, mu, mutate=None):
    """N[t, src] = (|alpha| + |beta|) w_t / w_src, with w = rho^j e^{s mu}; rows/cols indexed (j, mu)."""
    J1, nh = alpha.shape[0], alpha.shape[1]
    j = np.arange(J1)
    wt = (rho ** j)[:, None] * np.exp(s * mu)[None, :]
    ws = wt if mutate != "norm" else np.exp(s * mu)[None, :] * np.ones((J1, 1))
    N = (np.abs(alpha) + np.abs(beta)) * wt[:, :, None, None] / ws[None, None, :, :]
    return N


def tail_norm(N, jb, mb, nh):
    """operator norm of the part with the source and the target outside {j <= jb, mu <= mb}: the largest column sum"""
    J1 = N.shape[0]
    mus = 2 * np.arange(nh) + 1
    tmask = np.ones((J1, nh), bool)
    tmask[:jb + 1, :] &= False if False else True
    inside = (np.arange(J1)[:, None] <= jb) & (mus[None, :] <= mb)
    out = ~inside
    M4 = N * out[:, :, None, None] * out[None, None, :, :]
    col = M4.sum(axis=(0, 1))
    return col.max(), np.unravel_index(col.argmax(), col.shape)


def T_from_full(S, v):
    """The same blocks as build_T, from the full Jacobian of series_second.py's unknowns (a, s) by eliminating s:
    dE/da = dR2/da - dR2/ds (dR1/ds)^(-1) dR1/da, E_j = R2_j, divided by la_j lb_j. Works at eps != 0 too (model with
    c(0, theta) = 1, S = Series(M, J, eps, c0const=True)); the cos(theta) coordinate of a_0 (the phase gauge) is not an
    unknown there and its column is left at zero (it only touches the block j = 0)."""
    assert not S.free_c0 and S.mut is None
    J, Mo = S.J, S.Mo
    nh = Mo // 2
    w, a, s = S.blocks(v)
    Jf = S.jac(v)
    ia = np.arange(1, 1 + (Mo - 1) + J * Mo)                    # a_0 without cos 1, a_1 .. a_J
    isg = np.arange(1 + (Mo - 1) + J * Mo, S.nv)
    r1 = np.arange(0, (J + 1) * Mo)
    r2 = np.arange((J + 1) * Mo, 2 * (J + 1) * Mo)
    A1, B1 = Jf[np.ix_(r1, ia)], Jf[np.ix_(r1, isg)]
    A2, B2 = Jf[np.ix_(r2, ia)], Jf[np.ix_(r2, isg)]
    Dred = A2 - B2 @ np.linalg.solve(B1, A1)                     # rows: E_j coefficients, cols: reduced a
    full = np.zeros(((J + 1) * Mo, (J + 1) * Mo))
    cols = np.concatenate([np.arange(1, Mo), np.arange(Mo, (J + 1) * Mo)])
    full[:, cols] = Dred
    mu = S.mu.astype(float)
    la = (2 * np.arange(J + 1)[:, None] + 1) + 1j * mu[None, :] * w
    lb = (2 * np.arange(J + 1)[:, None] + 2) + 1j * mu[None, :] * w
    Z = full.reshape(J + 1, nh, 2, (J + 1) * Mo)
    Zc = (Z[:, :, 0, :] - 1j * Z[:, :, 1, :]) / (la * lb)[:, :, None]
    Zc = Zc.reshape(J + 1, nh, J + 1, nh, 2)
    dx, dy = Zc[..., 0], Zc[..., 1]
    f = 1.0 / S.lam            # c(0) = 1/lam in the units lam: the rows are scaled by c(0) so that T' = I - dR/da is the
    #                            same operator, conjugated by the powers of lam, as in the units lam = 1
    return f * (dx + 1j * dy) / 2, f * (dx - 1j * dy) / 2, la, lb, w


def tails_at(S, v, rho, s, blocks, finite_T=True):
    alpha, beta, la, lb, w = T_from_full(S, v)
    J, nh = S.J, S.Mo // 2
    aT = -alpha.copy(); bT = -beta.copy()
    for j in range(J + 1):
        for m in range(nh):
            aT[j, m, j, m] += 1.0
    NT = weighted_norm_matrix(aT, bT, rho, s, S.mu.astype(float))
    return [tail_norm(NT, jb, mb, nh)[0] for jb, mb in blocks], aT, bT


def scan(state, M, J, rhos, sss, jbs, mbs, out=None, lam=0.2646):
    """Tail norms of T' over a grid of weights (rho, s) and blocks (jb, mb); also of the displayed linear term alone.
    The solution is taken in the units lam (inf_at_J ramps J up from the state's J); rho is for the unscaled a_j."""
    from series_second import inf_at_J
    S, v, h = inf_at_J(M, J, state, lam=lam)
    alpha, beta, la, lb, w = T_from_full(S, v)
    nh = S.Mo // 2
    mu = S.mu.astype(float)
    aT = -alpha.copy(); bT = -beta.copy()
    for j in range(J + 1):
        for m in range(nh):
            aT[j, m, j, m] += 1.0
    rows = []
    mus = 2 * np.arange(nh) + 1
    for rho in rhos:
        rt = rho / lam**2
        for s in sss:
            NT = weighted_norm_matrix(aT, bT, rt, s, mu)
            lin = np.abs(2 * (np.arange(J + 1)[:, None] + 1) / (la * lb)) / rho           # source (j+1, mu) -> target (j, mu); the conjugation by lam leaves it unchanged
            for jb in jbs:
                for mb in mbs:
                    tn, arg = tail_norm(NT, jb, mb, nh)
                    inside = (np.arange(J + 1)[:, None] <= jb) & (mus[None, :] <= mb)
                    ln = max((lin[j, m] for j in range(J) for m in range(nh) if not inside[j, m] and not inside[j + 1, m]), default=0.0)
                    rows.append((rho, s, jb, mb, tn, ln, NT.sum(axis=(0, 1)).max()))
    if out:
        with open(out, "w") as f:
            f.write("rho,s,jb,mb,tail_norm_of_Tprime,tail_norm_of_displayed_linear_term,norm_of_Tprime_whole_space\n")
            for r in rows:
                f.write(",".join("%.6g" % q for q in r) + "\n")
    return rows


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], True) for a in sys.argv[1:] if a.startswith("--"))
    state, M, J = args[0], int(args[1]), int(args[2])
    if "scan" in kw:
        rows = scan(state, M, J, [float(q) for q in kw.get("rhos", "0.02,0.035,0.05,0.065").split(",")],
                    [float(q) for q in kw.get("ss", "0,0.35").split(",")],
                    [int(q) for q in kw.get("jbs", "8,16,24,32,40,44").split(",")],
                    [int(q) for q in kw.get("mbs", "1,5,9,21").split(",")], kw.get("out"), float(kw.get("lam", 0.2646)))
        for r in rows:
            print("rho %.3f s %.2f jb %2d mb %2d  tail norm of T' %9.4g  of the linear term %9.4g  (T' whole: %.4g)" % r)
        return 0
    rho = float(kw.get("rho", 0.05)); s = float(kw.get("s", 0.0))
    S = Series(M, J)
    v = np.load(state)
    assert len(v) == S.nv, (len(v), S.nv)
    alpha, beta, la, lb, w = build_T(S, v)
    nh = S.Mo // 2
    mu = S.mu.astype(float)
    # T' = I - dR/da : alpha_T = delta - alpha, beta_T = - beta
    aT = -alpha.copy(); bT = -beta.copy()
    for j in range(J + 1):
        for m in range(nh):
            aT[j, m, j, m] += 1.0
    NT = weighted_norm_matrix(aT, bT, rho, s, mu, kw.get("mutate"))
    print(f"M {M} J {J} omega/winf {w / W_INF:.9f} rho {rho} s {s}")
    print(f"norm of T' (largest weighted column sum, all of the truncated space): {NT.sum(axis=(0, 1)).max():.4g}")
    # the displayed linear term alone: R_j ~ a_j - 2(j+1)/(la lb) a_{j+1}: source (j+1, mu) -> target (j, mu)
    lin = np.abs(2 * (np.arange(J + 1)[:, None] + 1) / (la * lb))
    ratio = (rho ** -1.0) * lin * np.exp(0)              # weight of target / source: rho^j / rho^{j+1}
    ratio = ratio if kw.get("mutate") != "norm" else lin
    print(f"norm of the displayed linear term 2(j+1)/(la lb): {ratio[:J].max():.4g} at (j, mu) = "
          f"{np.unravel_index(ratio[:J].argmax(), ratio[:J].shape)} ; closed form max_j,mu 2(j+1)/(rho |la lb|) = "
          f"{(2 * (np.arange(J) + 1)[:, None] / (rho * np.abs(la[:J] * lb[:J]))).max():.4g}")
    if kw.get("mutate") == "norm":
        closed = (2 * (np.arange(J) + 1)[:, None] / (rho * np.abs(la[:J] * lb[:J]))).max()
        sys.exit(1 if abs(ratio[:J].max() - closed) > 1e-12 * closed else 0)
    print("\nblock (j <= jb, mu <= mb)   norm of T' outside the block   (source column of the largest sum)")
    for jb in (0, 2, 4, 6, 8, 12, 16, 24):
        row = []
        for mb in (1, 3, 5, 9, 13, 21):
            n_, arg = tail_norm(NT, jb, mb, nh)
            row.append(f"mb={mb}: {n_:7.3f}")
        print(f"jb = {jb:2d}   " + "   ".join(row))
    return 0


if __name__ == "__main__":
    sys.exit(main())
