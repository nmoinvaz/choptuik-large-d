#!/usr/bin/env python3
"""mode_tail.py: a bound on the part of the monodromy beyond the kept powers and harmonics (#361, proof/A_all_modes_tail.md).

The scaled system of proof/A_all_modes_second.md section 3 is y' = A(theta) y, A = (-D + C(theta))/omega, on l2 over (type h or k, power j), with the entries of C
written from the fields c, W = cY, Z = B(W), G = cZ.  This program bounds the blocks of E = M - (M_head + 0), M the monodromy of the whole system and M_head that of
the head (powers j <= J, theta harmonics |nu| <= N) put in the same space with zeros beyond, and the left side of (*) of the note.  It solves nothing in theta: it takes
the largest eigenvalue of the weighted Hermitian part of the exact block of the system, for the weights exp(a(theta) phi(j)), on cells of theta with an allowance, adds the
tail beyond the block by Gershgorin and a Schur complement, and the entries beyond |nu| = 90 and the data error by norms of nonnegative matrices of sums of moduli.

    mode_tail.py CENTER.json bound --Js=80,88 --Ns=inf,61,101 --nth=1200 --JM=128 --af=0.3 --B=0.4 [--q=0.70 --kappa=1e-4 --out=RUN.csv]
    mode_tail.py CENTER.json check                      the entry bounds against the entries of mode_second.lam_nu (every theta-harmonic of every entry)
    mode_tail.py CENTER.json measured --measured=DIR/blocks_J80.json --Js=40,48,56,64 ...    the bounds against the blocks of mode_second.py blocks --out=DIR
    mode_tail.py selftest                               planted systems with a known monodromy, a known largest eigenvalue
    mode_tail.py merge data/mode_tail.csv RUN.csv...    solver/inner_conv/data/mode_tail.csv is written by this command from the RUN.csv files of the bound and measured runs
options: --JM (exact block, <= 128), --af, --B (the weight slopes), --q (H_decay), --kappa (H_data), --nth (cells), --NUc (harmonics of the exact block), --mutate=NAME.
Mutations (each makes selftest or check exit 1): halve (log norms halved; entries h<-k halved), noschur (the Schur correction left out), nosuper (the entry k_j <- h_(j+1) left out).
Needs numpy and scipy only; the fields come from mode_second.py (float64, direct convolution).  Use OMP_NUM_THREADS=1.
Exit 0 if the checks of the command pass, 1 if one fails.  The bound is *conditional* on H1 to H4 of the note."""
import csv
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
mutate = kw.get("mutate", "")
INF = 1 + 1e-12
JM = int(kw.get("JM", 120))                       # the exact block: layers 0..JM (matrices from the centre); beyond it sums of moduli
JT = JM + 80                                      # rows of the coupling to the tail kept one by one
NUC = int(kw.get("NUc", 90))                      # theta harmonics of the exact block
NTH = int(kw.get("nth", 1200))                    # theta cells
JE = int(kw.get("JE", 800))                      # the power series are kept to JE; what is beyond is bounded by REM
KAPPA = float(kw.get("kappa", 1e-4))              # H_data: |Y_true - Y_stored| <= KAPPA |Y_stored| in the sum of moduli of every power (and of the same weighted sums)
Q = float(kw.get("q", 0.70))                      # H_decay: beyond the stored powers the sums of moduli of Y fall by at least Q per power (measured 0.685 from j = 60 to 130)
EPS = KAPPA
SIGMAS = [float(s) for s in kw.get("sigmas", "0.05,0.1,0.15,0.2,0.3,0.4").split(",")]
X0 = 1.05                                         # the weight of the remainder estimate (< XS)


def say(*a): print(*a, flush=True)


def series_maj(Yp, rho):
    """nonnegative majorants of Y, c = exp(1/4 int Y^2), W = cY, Z = B(W), G = cZ as sequences in the power j: (f g)_j <= sum_a f_a g_(j-a).  No cancellation is used."""
    n = len(Yp); E = 0.5 * np.convolve(Yp, Yp)[:n] * INF; c = np.zeros(n); c[0] = 1.0
    for j in range(1, n): c[j] = rho / (2 * j) * float(np.dot(E[:j], c[j - 1::-1])) * INF
    W = np.convolve(c, Yp)[:n] * INF; Z = np.zeros(n); Z[:-1] = W[1:] / rho * INF; G = np.convolve(c, Z)[:n] * INF
    return dict(Y=Yp, c=c, W=W, Z=Z, G=G)


def slack_series(Ys, S, rho):
    """true field minus the field of the stored Y, per power, for |Y_true - Y_stored|_j <= KAPPA Y_j: D(c) = c_stored (exp_maj(1/4 int (2 Y d + d^2)) - 1) and the products"""
    n = len(Ys); dl = KAPPA * Ys; Ed = (np.convolve(Ys, dl)[:n] + 0.5 * np.convolve(dl, dl)[:n]) * INF; e = np.zeros(n); e[0] = 1.0
    for j in range(1, n): e[j] = rho / (2 * j) * float(np.dot(Ed[:j], e[j - 1::-1])) * INF
    e[0] = 0.0; Dc = np.convolve(S["c"], e)[:n] * INF
    DW = (np.convolve(Dc, Ys + dl)[:n] + np.convolve(S["c"], dl)[:n]) * INF; DZ = np.zeros(n); DZ[:-1] = DW[1:] / rho * INF
    DG = (np.convolve(Dc, S["Z"] + DZ)[:n] + np.convolve(S["c"], DZ)[:n]) * INF
    return dict(Y=dl, c=Dc, W=DW, Z=DZ, G=DG)


def load(path):
    """the fields of the stored centre by mode_second's fld (direct convolution), and their per-power sums of moduli"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mode_second as ms
    ms.kw["direct"] = "1"; F = ms.fld(path); return F["rho"], F["om"], F, ms.MF, ms.JF


def sequences(F, MF, JF, rho, sig, n):
    """per power sum_mu |f[j, mu]| e^(sig |mu|) of the stored centre's fields (j <= JF - 2), plus: the rounding of the float64 products (1e-10 of the cancellation-free majorant),
    what the fields beyond |mu| = MF would add (Chernoff with sigma + 0.15), and the relative slack of H_data; beyond power JF - 2 every sequence falls by Q per power (H_decay),
    and Y_j = Y_JF Q^(j - JF) after the stored powers (the cancellation-free majorant Ym, made from that Y, is used for the rounding terms).  Returns (total, majorant, stored without slack)"""
    mu = np.abs(np.arange(-MF, MF + 1)); w = np.exp(sig * mu) * (1 + 1e-12); out = {}; Yb = F["Y"]
    ext = lambda Y0: np.concatenate([Y0[:JF + 1], Y0[JF] * Q ** np.arange(1, n - JF)])
    Yh = np.zeros(n); Yh[:JF + 1] = (np.abs(Yb) * w[None, :]).sum(1) * INF; Yh = ext(Yh)
    Ym = series_maj(Yh, rho)
    Y2 = np.zeros(n); Y2[:JF + 1] = (np.abs(Yb) * np.exp((sig + 0.15) * mu)[None, :]).sum(1) * INF; M2 = series_maj(ext(Y2), rho); ovf = math.exp(-0.15 * (MF + 1)); lim = JF - 2
    for k in ("Y", "c", "W", "Z", "G"):
        a = np.zeros(n); a[:lim + 1] = (np.abs(F[k][:lim + 1]) * w[None, :]).sum(1) * INF + 1e-10 * Ym[k][:lim + 1] + ovf * M2[k][:lim + 1]
        a[lim + 1:] = a[lim] * Q ** np.arange(1, n - lim); out[k] = a
    out["Y"] = Yh.copy()
    dl = slack_series(Yh, dict(c=out["c"], Z=out["Z"]), rho); tot = {k: out[k] + dl[k] for k in out}
    return tot, Ym, out


def remainder(S, rho):
    """a bound for sum_(j > JE) of every sequence times the weights used below: x0^-JE times the series at x0 (Y(x0)^2 x0 bounds the integral of Y^2 on [0, x0])"""
    Yx = float(np.sum(S["Y"][:300] * X0 ** np.arange(300))) * (1 + KAPPA) + 1.0
    Cx = math.exp(rho * X0 * Yx * Yx / 4); return X0 ** (-JE) * Cx * (1 + Yx) * (1 + Yx / rho) * 1e3 * JE ** 2


def entries(S, rho, nb):
    """sup_theta majorants of the scaled entries for the layers 0..nb: B00 (h_j <- h_j'), B01 (h_j <- k_j'), B10 (k_j <- h_j', j' <= j+1), in the scaling k -> k / s_j"""
    Y, c, W, G = S["Y"], S["c"], S["W"], S["G"]; s = np.sqrt(2 * (np.arange(nb + 2) + 1) / rho)
    B00 = np.zeros((nb + 1, nb + 1)); B01 = np.zeros((nb + 1, nb + 1)); B10 = np.zeros((nb + 1, nb + 2))
    for j in range(nb + 1):
        w = rho / (2 * (j - np.arange(j))) if j else np.zeros(0)
        for d in range(j): B00[j, j - 1 - d] = np.dot(w[:d + 1] * G[:d + 1], Y[d::-1][:d + 1])
        w2 = rho / (2 * (j + 1 - np.arange(j + 1)))
        for jp in range(j + 1):
            B01[j, jp] = c[j - jp] * s[jp]
            B10[j, jp] = s[j] * (c[j + 1 - jp] + np.dot(w2[:j - jp + 1] * W[:j - jp + 1], Y[j - jp::-1][:j - jp + 1]))
        B10[j, j + 1] = s[j] * c[0]
    if mutate == "nosuper":
        for j in range(nb + 1): B10[j, j + 1] = 0.0
    if mutate == "halve": B01 = B01 / 2
    return B00 * INF, B01 * INF, B10 * INF


def norm22(p, q, r):
    """spectral norm of the nonnegative 2 x 2 block [[p, q], [r, 0]] (arrays)"""
    f2 = p * p + q * q + r * r; return np.sqrt(0.5 * (f2 + np.sqrt(np.maximum(f2 * f2 - 4 * q * q * r * r, 0.0)))) * INF



def block_matrix(B00, B01, B10, n):
    """the nonnegative (2n x 2n) matrix of the majorants on layers 0..n-1 (rows h then k)"""
    M = np.zeros((2 * n, 2 * n)); M[:n, :n] = B00[:n, :n]; M[:n, n:] = B01[:n, :n]; M[n:, :n] = B10[:n, :n]; return M


def tail_terms(S, rho, om, amin, amax, adot, Jc):
    """what the tail j > JM adds, for weights x^j with e^amin <= x <= e^amax and slope adot: Delta_i (the diagonal bound of B B^* / (lam - d) on the exact block, from the
    rows JM+1..JT one by one and the rows beyond by closed forms), and d, a bound of the largest eigenvalue of the Hermitian part of the weighted tail block (Gershgorin; per unit theta).
    Returns (Delta (2(JM+1)), d, monotone)"""
    B00, B01, B10 = entries(S, rho, JT); n = JM + 1; Ch, Wh, Yh, Gh = S["c"], S["W"], S["Y"], S["G"]; ns = len(Ch); s = np.sqrt(2 * (np.arange(ns + 2) + 1) / rho)
    wl = lambda m: np.exp(amax * np.asarray(m, float)); wd = 1.0                                         # the weights are e^(a min(j, JM)): flat on the tail
    rows = np.arange(n, JT + 1); Hm = np.zeros((2 * n, 2 * (len(rows))))                                  # Hm[i, t], t = (type, row)
    for q, j in enumerate(rows):
        jp = np.arange(n); w = wl(Jc - np.minimum(jp, Jc))
        Hm[:n, q] = 0.5 * B00[j, jp] * w / om; Hm[n:, q] = 0.5 * B01[j, jp] * w / om                # t = (h, j): couplings to (h, jp) and (k, jp)
        Hm[:n, len(rows) + q] = 0.5 * B10[j, jp] * w / om                                             # t = (k, j): to (h, jp)
    Hm[n + JM, 0] += 0.5 * B10[JM, JM + 1] * wd / om                                                  # the descending entry k_JM <- h_(JM+1)
    R = Hm.sum(0); Dl = (Hm * R[None, :]).sum(1)
    # rows beyond JT: entries and row sums by closed forms (m = j - j', 1/(j - a) <= 1/(j' + 1) <= 1)
    GY = np.convolve(Gh, Yh)[:ns]; WY = np.convolve(Wh, Yh)[:ns]; g = np.zeros(ns); g[:ns - 1] = Ch[:ns - 1] + Ch[1:]; g[1:] += rho / 2 * (WY[1:] + GY[:-1]); g[0] += rho / 2 * WY[0]
    j = np.arange(JT + 1, ns); sj = np.sqrt(2 * (j + 1) / rho); K1 = float(g[1:].sum())
    ent = lambda i: 0.5 * sj * wl(Jc - min(i, Jc)) * g[j - i] / om; Rj = 0.5 * sj * 2 * K1 / om
    Dl = Dl + float((ent(JM) * Rj).sum())
    # d: Gershgorin on the Hermitian part of the weighted tail block, per row j > JM
    ar = np.arange(ns); wlm = np.ones(ns); wpm = np.ones(ns)                                            # weights 1 inside the tail
    Cl = float(Ch.sum()); Cu = lambda jj: float((Ch * (1 + ar / (2 * (jj + 1)))).sum())
    Yw = float(Yh.sum()); Gw = float(Gh.sum()); Ww = float(Wh.sum())
    jl = np.arange(JM + 1, ns); sl = np.sqrt(2 * (jl + 1) / rho)
    ga = np.array([float((Gh[:jj] * wl(np.arange(jj) + 1) / (jj - np.arange(jj))).sum()) for jj in jl]); wa = np.array([float((Wh[:jj + 1] * wlm[:jj + 1] / (jj + 1 - np.arange(jj + 1))).sum()) for jj in jl])
    Rh = 0.5 * (rho / 2 * Yw * ga + sl * Cl + sl * np.array([Cu(x) for x in jl]) + rho / 2 * Gw * Yw / (jl + 1) + sl * rho / (2 * (jl + 1)) * Ww * Yw * (1 + 1 / (jl + 1)) * 2)
    Rk = 0.5 * sl * (Cl + float((Ch * wpm).sum()) + rho / 2 * Yw * wa)
    f = np.maximum(-(2.0 * jl + 1) / om + adot * Jc + Rh / om, -(2.0 * jl + 2) / om + adot * Jc + Rk / om)
    Kc = 0.5 * (Cl + Cu(JM))                                                                          # the coefficient of s_j in Rh and Rk; the other terms of R fall like 1/j
    mono = Kc * math.sqrt(2 / rho) / (2 * math.sqrt(ns + 1)) < 2                                         # then -(2 j + 1) + Kc s_j falls from j = ns on, and the maximum of f is inside the range
    return Dl, float(f.max()), mono


def head_harmonics(F, J, NU):
    """the harmonic matrices of the scaled system on layers 0..J (mode_second.lam_nu), Cn[nu] and the diagonal D, both without the 1/omega"""
    import mode_second as ms
    n = J + 1; Lam = ms.lam_nu(F, J, NU); rho = F["rho"]; s = np.concatenate([np.ones(n), np.sqrt(2 * (np.arange(n) + 1) / rho)])
    Cn = np.zeros((2 * NU + 1, 2 * n, 2 * n), complex)
    for r in range(2):
        for c in range(2): Cn[:, r * n:(r + 1) * n, c * n:(c + 1) * n] = np.moveaxis(Lam[r, c], -1, 0)
    return (Cn * s[None, None, :]) / s[None, :, None], np.concatenate([2.0 * np.arange(n) + 1, 2.0 * np.arange(n) + 2])


def cut_matrix(S, rho, nb, N):
    """entrywise bound of the entries beyond |nu| = N: the least over sigma of exp(-sigma (N+1)) times the entries made with the weights exp(sigma |mu|); S per sigma"""
    best = None
    for sg, Ss in S.items():
        b = entries(Ss, rho, nb); fac = math.exp(-sg * (N + 1)) * INF; c = [x * fac for x in b]; best = c if best is None else [np.minimum(x, y) for x, y in zip(best, c)]
    return best


def schur_bound(H, lam0, Dl, d):
    """largest eigenvalue of the Hermitian [[H, B], [B^*, H2]] with lambda_max(H) = lam0, lambda_max(H2) <= d < lam0 and B B^* <= diag(Dl): at lam1 = lambda_max(H + diag(Dl)/(lam0 - d)) the
    Schur complement lam1 - H - B (lam1 - H2)^-1 B^* is >= 0, since lam1 >= lam0 and B (lam1 - H2)^-1 B^* <= B B^* / (lam1 - d) <= diag(Dl)/(lam0 - d)"""
    if mutate == "noschur": return lam0
    return float(np.linalg.eigvalsh(H + np.diag(Dl) / (lam0 - d))[-1]) if lam0 > d else float("inf")


def profile_mu(Cn, D, om, Jlist, a0, a1, tails, allow, nth, Jc):
    """for the weights e^(a(theta) j), a linear from a0 to a1: mu_k (whole system, exact block + tail), and the head-only mu_k for each J in Jlist, on nth cells of [0, pi]"""
    n2 = len(D); n = n2 // 2; jj = np.concatenate([np.arange(n), np.arange(n)]).astype(float); nus = np.arange(-(Cn.shape[0] // 2), Cn.shape[0] // 2 + 1)
    h = math.pi / nth; adot = (a1 - a0) / math.pi; Dl, d, mono = tails; mu = np.zeros(nth); muJ = {J: np.zeros(nth) for J in Jlist}; idx = {J: np.where(jj <= J)[0] for J in Jlist}
    ph = np.minimum(jj, Jc); dj = ph[:, None] - ph[None, :]
    for k in range(nth):
        th = (k + 0.5) * h; ak = a0 + adot * th; A = (np.tensordot(np.exp(1j * nus * th), Cn, axes=(0, 0)) - np.diag(D)) / om
        E = np.exp(ak * dj); Aw = A * E; H = (Aw + Aw.conj().T) / 2 + np.diag(adot * ph)
        dA = np.tensordot(1j * nus * np.exp(1j * nus * th), Cn, axes=(0, 0)) / om; dAw = dA * E + adot * dj * Aw; Hd = np.abs((dAw + dAw.conj().T) / 2); nd = float(math.sqrt(Hd.sum(0).max() * Hd.sum(1).max())); al = allow[0] + h / 2 * (nd + h / 2 * allow[1])
        lam0 = float(np.linalg.eigvalsh(H)[-1])
        lam1 = schur_bound(H, lam0, Dl, d)
        mu[k] = lam1 + al
        for J in Jlist:
            ix = idx[J]; muJ[J][k] = float(np.linalg.eigvalsh(H[np.ix_(ix, ix)])[-1]) + al
    if mutate == "halve": mu = mu / 2; 
    return mu, muJ, h


def lipschitz_allow(Cn, D, om, amin, amax, adot, h, Mdiff, Jc):
    """the constant part of the allowance (other entry errors, per unit theta) and L2, a bound of the second derivative of the weighted Hermitian matrix (per unit theta^2): over a cell of width h the
    largest eigenvalue moves by at most h/2 (|H'(theta_k)| + h/2 L2), with H' the exact derivative at the cell's centre"""
    n2 = Cn.shape[1]; n = n2 // 2; jj = np.minimum(np.concatenate([np.arange(n), np.arange(n)]).astype(float), Jc); dj = jj[:, None] - jj[None, :]
    Wext = np.exp(np.maximum(amax * dj, amin * dj)); nus = np.arange(-(Cn.shape[0] // 2), Cn.shape[0] // 2 + 1); Aa = [np.abs(Cn[i]) * Wext / om for i in range(len(nus))]
    ad = abs(adot)
    L2 = sum(nu * nu * np.linalg.norm(Aa[i], 2) + 2 * ad * abs(nu) * np.linalg.norm(Aa[i] * np.abs(dj), 2) + ad * ad * np.linalg.norm(Aa[i] * dj * dj, 2) for i, nu in enumerate(nus))
    return float(np.linalg.norm(Mdiff * Wext / om, 2)) + 1e-9, float(L2)


def colnorms(S, rho, om, J):
    """nt[j'] for j' <= J: sup_theta of the norm of the coupling of layer j' into the rows j > J (rows to JT one by one, the rest by closed forms)"""
    B00, B01, B10 = entries(S, rho, JT); Ch, Wh, Yh, Gh = S["c"], S["W"], S["Y"], S["G"]; ns = len(Ch); s = np.sqrt(2 * (np.arange(ns + 2) + 1) / rho)
    GY = np.convolve(Gh, Yh)[:ns]; WY = np.convolve(Wh, Yh)[:ns]; g = np.zeros(ns); g[:ns - 1] = Ch[:ns - 1] + Ch[1:]; g[1:] += rho / 2 * (WY[1:] + GY[:-1]); g[0] += rho / 2 * WY[0]
    out = np.zeros(J + 1); jr = np.arange(J + 1, JT + 1); jx = np.arange(JT + 1, ns)
    for jp in range(J + 1):
        near = float((B00[jr, jp] ** 2 + B01[jr, jp] ** 2 + B10[jr, jp] ** 2).sum()); far = float(((s[jx] * g[jx - jp]) ** 2).sum()); out[jp] = (math.sqrt(near + far) * INF) / om
    return out


def run_all(path, Js, Ns, af, B):
    t0 = time.time(); rho, om, F, MF, JF = load(path); n = JE + 1; om_lo = om * (1 - 1e-12) - EPS
    tot, Ym, sto = sequences(F, MF, JF, rho, 0.0, n)[0:3]; Ssig = {sg: sequences(F, MF, JF, rho, sg, n)[0] for sg in SIGMAS}
    say(f"fields and series: {time.time() - t0:.0f} s")
    Cn, D = head_harmonics(F, JM, NUC); say(f"harmonic matrices of the exact block (J={JM}, |nu|<={NUC}): {time.time() - t0:.0f} s")
    nb = JM + 1
    cutM = block_matrix(*cut_matrix(Ssig, rho, JM, NUC), nb); e1 = entries(tot, rho, JM); e0 = entries(sto, rho, JM)
    slk = block_matrix(*[np.maximum(x - y, 0) for x, y in zip(e1, e0)], nb); Mdiff = cutM + slk
    say(f"entries beyond |nu| = {NUC}: norm {np.linalg.norm(cutM, 2) / om:.2e}; data slack: norm {np.linalg.norm(slk, 2) / om:.2e}; fields rounding included in the series")
    h = math.pi / NTH; th = (np.arange(NTH) + 0.5) * hh if False else (np.arange(NTH) + 0.5) * h; rows = []
    def prof(a0, a1, Jc, Jl):
        amin, amax, adot = min(a0, a1), max(a0, a1), (a1 - a0) / math.pi
        tails = tail_terms(tot, rho, om_lo, amin, amax, adot, Jc); allow = lipschitz_allow(Cn, D, om_lo, amin, amax, adot, h, Mdiff, Jc)
        m, mJ, _ = profile_mu(Cn, D, om_lo, Jl, a0, a1, tails, allow, NTH, Jc)
        say(f"  profile a {a0:+.2f} -> {a1:+.2f}, flat from power {Jc}: d(tail) = {tails[1]:.1f}, monotone {tails[2]}, allowance const {allow[0]:.1e}, L2 {allow[1]:.1e}, max mu {m.max():+.2f}, int mu = {m.sum() * h:.3f}  ({time.time() - t0:.0f} s)")
        return m, mJ, tails
    mu0, mu0J, _ = prof(0.0, 0.0, JM, Js)
    for J in Js:
        Jc = J + 1; mu1, mu1J, t1 = prof(0.0, af, Jc, [J]); mu2, _, t2 = prof(-B, 0.0, Jc, [])
        I1 = float(mu1.sum() * h); I2 = float(mu2.sum() * h); I0 = float(mu0.sum() * h); ok = t1[2] and t2[2] and t1[1] < 0 and t2[1] < 0
        nt = colnorms(tot, rho, om_lo, J); a1r = af * th / math.pi; a2r = -B * (1 - th / math.pi)
        I1J = np.cumsum(mu1J[J]) * h; I2rev = (np.cumsum(mu2[::-1]) * h)[::-1]
        F1 = np.array([float((nt * np.exp(-a1r[k] * np.arange(J + 1) + I1J[k])).sum()) for k in range(NTH)]); F2 = np.exp(a2r * (J + 1) + I2rev)
        ehh2 = float((F1 * F2).sum() * h)
        eth = math.exp(-af * (J + 1) + I1); eht = math.exp(-B * (J + 1) + I2); ett = eth
        I0J = np.cumsum(mu0J[J]) * h; I0rev = (np.cumsum(mu0J[J][::-1]) * h)[::-1]
        for N in Ns:
            if N is None: ed = 0.0
            else:
                bb = cut_matrix(Ssig, rho, J, N); nd = float(np.linalg.norm(block_matrix(*bb, J + 1), 2)) / om_lo
                ed = float((np.exp(I0J + I0rev) * nd).sum() * h)
            ehh = ehh2 + ed; comb = ehh + eht * eth / (1 - ett) if ett < 1 else float("inf")
            rows.append(dict(J=J, N=N if N is not None else "inf", af=af, B=B, kappa=KAPPA, q=Q, JM=JM, nth=NTH, eps_th=eth, eps_ht=eht, eps_tt=ett, eps_hh2=ehh2, eps_delta=ed, comb=comb,
                             I0=I0, I1=I1, I2=I2, sound=ok))
            say(f"J={J} N={N}: eps_th {eth:.2e}  eps_ht {eht:.2e}  eps_tt {ett:.2e}  eps_hh(2nd order) {ehh2:.2e}  eps_delta {ed:.2e}   (*) {comb:.2e}  tail ok {ok}")
    return rows


def write_rows(rows, out):
    if not out: return
    new = not os.path.exists(out)
    with open(out, "a", newline="") as f:
        w = csv.writer(f)
        if new: w.writerow(["centre"] + list(rows[0].keys()))
        for r in rows: w.writerow([os.path.basename(kw.get("_centre", ""))] + [(f"{v:.6e}" if isinstance(v, float) else v) for v in r.values()])


def cmd_bound(path):
    Js = [int(x) for x in kw.get("Js", "80,88,96").split(",")]; Ns = [None if x == "inf" else int(x) for x in kw.get("Ns", "inf,61,81,101").split(",")]
    rows = run_all(path, Js, Ns, float(kw.get("af", 0.2)), float(kw.get("B", 0.25))); write_rows(rows, kw.get("out")); return 0


def merge(out, ins):
    rows = []; head = None
    for f in ins:
        r = list(csv.reader(open(f)))
        if r: head = head or r[0]; rows += r[1:]
    for x in rows: x[0] = {"c2.json": "centre_36_m131.json", "c3.json": "s3.json"}.get(os.path.basename(x[0]), os.path.basename(x[0]))     # the runs were made on copies
    rows.sort(key=lambda x: (x[0], int(x[1]), x[2], x[4], x[5])); w = csv.writer(open(out, "w", newline="")); w.writerow(head); w.writerows(rows); return 0


def cmd_measured(path):
    """the bound at the heads J0 of mode_second.py blocks --out=DIR (--measured=DIR/blocks_J80.json) against the measured blocks of the J = 80 system: |M_ht| (head from tail) and |M_th| (tail from head).
    Exit 1 if a bound is below a measured value"""
    meas = json.load(open(kw["measured"]))["blocks"]; J0s = [int(x) for x in kw.get("Js", "40,48,56,64").split(",")]; rows = run_all(path, J0s, [None], float(kw.get("af", 0.3)), float(kw.get("B", 0.4))); ok = True
    say("  J0   measured |M_ht|   bound     ratio   |   measured |M_th|   bound     ratio")
    for r in rows:
        m = meas[str(r["J"])]; okj = r["eps_ht"] >= m[1] and r["eps_th"] >= m[2]; ok &= okj
        say(f"  {r['J']:3d}   {m[1]:.2e}   {r['eps_ht']:.2e}   {r['eps_ht'] / m[1]:.1e}   |   {m[2]:.2e}   {r['eps_th']:.2e}   {r['eps_th'] / m[2]:.1e}   {'ok' if okj else 'FAIL'}")
    write_rows(rows, kw.get("out")); say(("PASS" if ok else "FAIL") + " measured" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not arg: print(__doc__); return 2
    if arg[0] == "selftest": return selftest()
    if arg[0] == "merge": return merge(arg[1], arg[2:])
    if len(arg) < 2: print(__doc__); return 2
    kw["_centre"] = arg[0]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    return dict(bound=cmd_bound, check=cmd_check, measured=cmd_measured)[arg[1]](arg[0])


def planted_profile(A, om, a0, a1, Jc, nth=200):
    """profile_mu on a theta-independent matrix A (no tail): returns the integral of mu (the whole system, nothing to add)"""
    n2 = A.shape[0]; Cn = (A + 0j)[None]; D = np.zeros(n2)
    mu, _, h = profile_mu(Cn, D, om, [], a0, a1, (np.zeros(n2), -1e9, True), (0.0, 0.0), nth, Jc); return float(mu.sum() * h)


def selftest():
    """planted systems with a known monodromy: (1) a symmetric matrix, where the log-norm integral is sharp: e^I must be >= |expm(pi A)| and within 1e-6 of it; (2) a lower-triangular chain
    with the structure of the real one (down-couplings of one power, up-couplings that fall off), where the bounds of the four blocks must hold; (3) a Hermitian block with a coupled tail,
    where the Schur bound must be >= the largest eigenvalue of the whole.  A control is a mutation that must make one of them fail."""
    from scipy.linalg import expm
    rng = np.random.default_rng(7); ok = True; np.set_printoptions(precision=3)
    n = 10; S = rng.normal(size=(n, n)); S = (S + S.T) / 2; S = S / np.linalg.norm(S, 2) * 3; I = planted_profile(S, 1.0, 0.0, 0.0, n); true = np.linalg.norm(expm(math.pi * S), 2)
    t1 = math.exp(I) >= true * (1 - 1e-9) and math.exp(I) <= true * (1 + 1e-6)
    say(f"planted 1 (symmetric, a = 0): e^I = {math.exp(I):.6e}, |exp(pi A)| = {true:.6e}  {'ok' if t1 else 'FAIL'}"); ok &= t1
    L = 8; Jp = 3; nn = 2 * L; A = np.zeros((nn, nn)); j = np.concatenate([np.arange(L), np.arange(L)])
    for r in range(nn):
        A[r, r] = -(2.0 * j[r] + 1) * 1.5
        for c in range(nn):
            if r != c and j[r] - j[c] >= 0: A[r, c] = 3.0 * 0.5 ** (j[r] - j[c]) * rng.uniform(0.5, 1.0)
            if j[r] - j[c] == -1 and r < L <= c: A[r, c] = 5.0
    M = expm(math.pi * A); idx_t = np.where(j > Jp)[0]; idx_h = np.where(j <= Jp)[0]; af, B = 0.3, 0.4; Jc = Jp + 1
    # the planted A is real and not symmetric: its weighted Hermitian part is what profile_mu takes
    I1 = planted_profile(A, 1.0, 0.0, af, Jc); I2 = planted_profile(A, 1.0, -B, 0.0, Jc)
    eth = math.exp(-af * (Jp + 1) + I1); eht = math.exp(-B * (Jp + 1) + I2)
    th = np.linalg.norm(M[np.ix_(idx_t, np.arange(nn))], 2); ht = np.linalg.norm(M[np.ix_(idx_h, idx_t)], 2)
    t2 = eth >= th * (1 - 1e-9) and eht >= ht * (1 - 1e-9)
    say(f"planted 2 (chain): |P_>J M| = {th:.3e} <= {eth:.3e};  |P_<=J M P_>J| = {ht:.3e} <= {eht:.3e}  {'ok' if t2 else 'FAIL'}"); ok &= t2
    n1, m = 6, 10; H11 = rng.normal(size=(n1, n1)); H11 = (H11 + H11.T) / 2; H11 -= np.eye(n1) * (np.linalg.eigvalsh(H11)[-1] - 1.0); Bm = rng.normal(size=(n1, m)) * 1.2; H2 = -3.0 * np.eye(m)
    Hall = np.block([[H11, Bm], [Bm.T, H2]]); lam = np.linalg.eigvalsh(Hall)[-1]; lam0 = np.linalg.eigvalsh(H11)[-1]; R = np.abs(Bm).sum(0); Dl = (np.abs(Bm) * R[None, :]).sum(1)
    l1 = schur_bound(H11, lam0, Dl, -3.0); t3 = l1 >= lam - 1e-12 and lam > lam0 + 0.05
    say(f"planted 3 (Schur): lambda_max(all) = {lam:.4f}, lambda_max(block) = {lam0:.4f}, bound {l1:.4f}  {'ok' if t3 else 'FAIL'}"); ok &= t3
    say(("PASS" if ok else "FAIL") + " selftest" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def cmd_check(path):
    """the entry majorants against the entries of mode_second.lam_nu (a program that builds them from the equations and keeps every harmonic): sum_nu |entry| <= majorant, for J = 40, |nu| <= 70"""
    rho, om, F, MF, JF = load(path); J = 40; n = JF + 1 + 800 - JF; tot = sequences(F, MF, JF, rho, 0.0, JE + 1)[0]; B00, B01, B10 = entries(tot, rho, J)
    import mode_second as ms
    Lam = ms.lam_nu(F, J, 70); s = np.sqrt(2 * (np.arange(J + 1) + 1) / rho); L00 = np.abs(Lam[0, 0]).sum(-1); L01 = np.abs(Lam[0, 1]).sum(-1) * s[None, :]; L10 = np.abs(Lam[1, 0]).sum(-1) / s[:, None]
    worst = 0.0; ok = True
    for nm, L, Bm in (("h<-h", L00, B00[:, :J + 1]), ("h<-k", L01, B01[:, :J + 1]), ("k<-h", L10, B10[:, :J + 1])):
        mask = L > 1e-30; r = float((L[mask] / Bm[mask]).max()); worst = max(worst, r); bad = int((L > Bm * (1 + 1e-9)).sum()); ok &= bad == 0
        say(f"  {nm}: largest ratio sum_nu |entry| / majorant {r:.3f}, entries above the majorant: {bad}")
    say(("PASS" if ok else "FAIL") + " check" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
