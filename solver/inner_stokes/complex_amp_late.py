"""Late-order read of S_1 at (complex) amplitude: the amplitude series' own normalization (#363).

The formal inner series d_j (harmonic arrays, inner_np.Inner.series_at's recursion, here as matrix products) of a tuned F
gives R_j = [e^{-Pi} d~_j]_1 j!/(Gamma(a + j - h) Gamma(b + j - h)) (d~_j = d_j/2^j, h = <F^2>/2, a = (1+i w)/2,
b = (2+i w)/2, the R_j of solver/inner_amp/amp_flint.py's late-order fit), whose limit over d~_0[1] K, K = 1/(Gamma(a) Gamma(b)),
is S_1/S_1^(1) = sum sigma_k x^k. R_j = S (1 + a_1/j + ...) + j^{-2 i w} (b_0 + b_1/j + ...) (the -1 family): both series are
fitted over j0 <= j <= J. No conjugate or absolute value: holomorphic in the harmonics F_mu, F_-mu.
"""
import numpy as np
from scipy.special import loggamma
import inner_np as I


def series_coeffs(m, J, q, full=False, dt=complex):
    """D[j] = d_j q^j (odd harmonics), as inner_np.Inner.series_at, vectorized; arrays are (J+1, 2L+1)"""
    L, k = m.L, m.k
    nk = 2 * L + 1
    o, e = m.odd.astype(float), m.even.astype(float)
    ia = np.arange(nk)
    IDX = ia[:, None] + ia[None, :] - L
    ok = (IDX >= 0) & (IDX < nk)
    Iflat = IDX[ok]

    def fold(P, space):
        out = np.zeros(nk, dt)
        np.add.at(out, Iflat, P[ok])
        return out * space

    D = np.zeros((J + 2, nk), dt); S = np.zeros_like(D); G = np.zeros_like(D); E = np.zeros_like(D); CE = np.zeros_like(D)
    D[0] = 2 * m.F
    q = dt(q)
    imw = m.imw.astype(dt)
    G[0] = e * (k == 0) * (1.0 + 0j)
    for j in range(J + 1):
        sj = (2 * j + 1) * D[j] + imw * D[j]
        if j >= 1:
            sj = sj - fold(G[1:j + 1].T @ S[j - 1::-1][:j], o)
        S[j] = sj * o
        mm = j + 1
        em = fold(D[:mm].T @ D[mm - 1::-1][:mm], e) if mm >= 1 else 0
        E[mm] = q * em / 2
        # [g E]_m = sum_{i<m} g_i e_{m-i}: rows G[0..m-1], E[m..1]
        CE[mm] = fold(G[:mm].T @ E[mm:0:-1][:mm], e)
        G[mm] = CE[mm] / (2 * mm)
        num = q * ((2 * j + 2) * S[j] + imw * S[j])
        wts = (2 * np.arange(j, -1, -1))[:, None]
        num = num - fold(G[1:j + 2].T @ (D[j::-1][:j + 1] * wts), o)
        num = num - fold(CE[1:j + 2].T @ D[j::-1][:j + 1], o)
        D[j + 1] = num * o / (2 * j + 2)
    return (D[:J + 1], S[:J + 1], G[:J + 1]) if full else D[:J + 1]


def lgam_comb(J, a, b, h, q):
    """-j ln(2q) + ln j! - ln Gamma(a + j - h) - ln Gamma(b + j - h), j = 0..J, in mpmath (30 digits): the terms are ~1e4 and
    their difference ~1, so double precision alone leaves 1e-12 noise in R_j"""
    import mpmath as mp
    with mp.workdps(30):
        a_, b_, h_ = mp.mpc(a), mp.mpc(b), mp.mpc(h)
        l2q = mp.log(2 * mp.mpf(q))
        out = np.empty(J + 1, complex)
        for j in range(J + 1):
            out[j] = complex(-j * l2q + mp.loggamma(j + 1) - mp.loggamma(a_ + j - h_) - mp.loggamma(b_ + j - h_))
    return out


def late_R(Fh, M, wf, J=400, NTH=64, dt=complex, sgn=1, hscale=1.0):
    """returns R_j/(d~_0[1] K) for j = 0..J (complex array)"""
    import mpmath as mp
    w = I.W0 * wf
    m = I.Inner(M, w, Fh, True)
    q = 1.0 / (2.0 * min(J, 600))
    D = series_coeffs(m, J, q, dt=dt)
    th = 2 * np.pi * np.arange(NTH) / NTH
    kk = np.fft.fftfreq(NTH, 1 / NTH)
    Fth = sum(v * np.exp(1j * mu * th) for mu, v in Fh.items())
    F2h = np.fft.fft(Fth ** 2) / NTH
    Pi = np.fft.ifft(np.where(kk != 0, F2h / (1j * kk + (kk == 0)), 0)) * NTH / w
    h = hscale * sum(Fh[mu] * Fh[-mu] for mu in Fh) / 2
    a, b = (1 + 1j * sgn * w) / 2, (2 + 1j * sgn * w) / 2
    ph = np.exp(-Pi)
    j = np.arange(J + 1)
    dth = np.einsum("jk,kt->jt", D[:, m.L - M:m.L + M + 1], np.exp(1j * np.arange(-M, M + 1)[:, None] * th[None, :]).astype(dt))
    q1 = np.einsum("jt,t->j", dth * ph[None, :], np.exp(-1j * sgn * th).astype(dt)) / NTH
    lsc = lgam_comb(J, a, b, h, q)
    K = complex(mp.rgamma(a) * mp.rgamma(b))
    d0 = 2 * Fh[sgn]
    return (q1 * np.exp(lsc.astype(dt)) / dt(d0 * K)).astype(complex)


def fit_S(R, w, j0=100, P=6, Pb=6, sgn=1):
    """R_j = sum_{k<=P} a_k j^-k + j^{-2iw} sum_{k<=Pb} b_k j^-k, least squares over j0 <= j <= J; returns a_0, fit info"""
    J = len(R) - 1
    j = np.arange(j0, J + 1).astype(float)
    cols = [j ** (-k) for k in range(P + 1)] + [j ** (-2j * sgn * w - k) for k in range(Pb + 1)]
    Mx = np.array(cols).T
    sc = np.linalg.norm(Mx, axis=0)
    sol, res, rk, sv = np.linalg.lstsq(Mx / sc, R[j0:], rcond=None)
    sol = sol / sc
    resid = np.abs(Mx @ sol - R[j0:]).max()
    return sol[0], resid, sv[-1] / sv[0]


def S1_late(Fh, M, wf, J=1500, sgn=1, hscale=1.0):
    """S_1/S_1^(1) from the late-order series: median over fits (j0 in J/6, J/4, J/3; P = 2, 3) and the largest deviation"""
    R = late_R(Fh, M, wf, J=J, sgn=sgn, hscale=hscale)
    w = I.W0 * wf
    vals = np.array([fit_S(R, w, j0, P, P, sgn)[0] for j0 in (J // 6, J // 4, J // 3) for P in (2, 3)])
    med = np.median(vals.real) + 1j * np.median(vals.imag)
    return med, float(np.abs(vals - med).max())
