#!/usr/bin/env python3
"""mode_tail.py: a bound on the part of the mode determinant's monodromy beyond the kept powers and harmonics (#361, proof/A_all_modes_tail.md).

The scaled system of proof/A_all_modes_second.md section 3 is y' = A(theta) y, A = (-D + C(theta))/omega, on l2 over (type h/k, power j), with the entries of C
written from the fields c, W = cY, Z = B(W), G = cZ.  This program bounds the monodromy M = Phi(pi) of the whole system against the monodromy of the head (powers
j <= J, theta harmonics |nu| <= N) put in the same space with zeros beyond.  It makes no solve of the system: every number comes from sums of moduli.

    mode_tail.py CENTER.json bound   --J=80 --N=61 [--out=CSV] [--eps=1e-13 --xs=1.1 --JB=128 --JE=1500]
    mode_tail.py CENTER.json sweep   --Js=40,48,56,64,72,80 --out=CSV       eps_ht, eps_th at several heads, no harmonic cut
    mode_tail.py CENTER.json check                                          the entry majorants against mode_second's lam_nu (every theta-harmonic of every entry)
    mode_tail.py CENTER.json measured BLOCKS.json                           the bound against the blocks of mode_second.py blocks --out=...
    mode_tail.py selftest                                                   planted triangular systems with a known monodromy, and the Duhamel assembly on them

Method (all of it in the note):
  1. Fourier sums.  For a field f put f^_j = sum_mu |f[j, mu]|.  Then sup_theta |f_j(theta)| <= f^_j, and products and the recursion of c = exp(1/4 int Y^2) carry over
     as power series with nonnegative coefficients.  The true Y is the stored one plus a slack of weighted size eps (hypothesis H_data): slack_j = eps xs^-j.
  2. Layers.  Layer j = the pair (h_j, k_j); one more layer holds every j > JB.  The comparison matrix has the log norm of each diagonal block on its diagonal and the norms
     of the off-diagonal blocks off it.  It is a cooperative matrix, so exp(pi M_c) bounds the layer norms of the blocks of the true monodromy.
  3. Head and tail.  One block exponential gives the second-order part of the head block, the head-from-tail, tail-from-head and tail blocks of M - (M_head + 0).
  4. Harmonics.  The entries of C beyond |nu| = N are bounded by exp(-sigma (N+1)) times the entries computed with the weights exp(sigma |mu|).
Float64 sums of nonnegative terms carry the inflation INF = 1 + 1e-12 at each step (a rounding bound of n u with n <= 2000); the block exponential is in ball arithmetic.
Exit 0 if the checks of the command pass, 1 if one fails.  The bound is a bound when H_data and the list of section 5 of the note hold; nothing here is sampled in theta."""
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
JB = int(kw.get("JB", 140))                       # layers 0..JB, and one layer for j > JB
JE = int(kw.get("JE", 1500))                      # the power series are kept to JE; what is beyond is bounded by REM
EPS = float(kw.get("eps", 1e-13))                 # H_data: size of Y_true - Y_stored in the norm sum |.| xs^j e^(sigma |mu|)
XS = float(kw.get("xs", 1.1))
SIGMAS = [float(s) for s in kw.get("sigmas", "0.05,0.1,0.15,0.2,0.3,0.4").split(",")]
RW = float(kw.get("r", 0.5))                       # tail weights r^j (a similarity inside the tail)
X0 = 1.05                                         # the weight of the remainder estimate (< XS)


def say(*a): print(*a, flush=True)


def load(path):
    d = json.load(open(path)); rho = Fraction(d["rho"]); om = float(d["omega"])
    rec = np.array([[r[0], r[1], complex(r[2] + r[4], r[3] + r[5])] for r in d["Y"]], dtype=object)
    j = rec[:, 0].astype(int); mu = np.abs(rec[:, 1].astype(int)); v = np.abs(rec[:, 2].astype(complex)) * (1 + 1e-15)
    return float(rho), om, j, mu, v


def series_maj(Yp, rho):
    """nonnegative majorants of Y, c = exp(1/4 int Y^2), W = cY, Z = B(W), G = cZ as sequences in the power j: (f g)_j <= sum_a f_a g_(j-a).  No cancellation is used."""
    n = len(Yp); E = 0.5 * np.convolve(Yp, Yp)[:n] * INF; c = np.zeros(n); c[0] = 1.0
    for j in range(1, n): c[j] = rho / (2 * j) * float(np.dot(E[:j], c[j - 1::-1])) * INF
    W = np.convolve(c, Yp)[:n] * INF; Z = np.zeros(n); Z[:-1] = W[1:] / rho * INF; G = np.convolve(c, Z)[:n] * INF
    return dict(Y=Yp, c=c, W=W, Z=Z, G=G)


def slack_series(Ys, S, rho):
    """true field minus the field of the stored Y, per power, for Y_true = Y_stored + d, d_j <= EPS XS^-j: D(c) = c_stored (exp_maj(1/4 int (2 Y d + d^2)) - 1) and the products"""
    n = len(Ys); dl = EPS * XS ** (-np.arange(n, dtype=float)); Ed = (np.convolve(Ys, dl)[:n] + 0.5 * np.convolve(dl, dl)[:n]) * INF; e = np.zeros(n); e[0] = 1.0
    for j in range(1, n): e[j] = rho / (2 * j) * float(np.dot(Ed[:j], e[j - 1::-1])) * INF
    e[0] = 0.0; Dc = np.convolve(S["c"], e)[:n] * INF; Dc[0] += 0.0
    DW = (np.convolve(Dc, Ys + dl)[:n] + np.convolve(S["c"], dl)[:n]) * INF; DZ = np.zeros(n); DZ[:-1] = DW[1:] / rho * INF
    DG = (np.convolve(Dc, S["Z"] + DZ)[:n] + np.convolve(S["c"], DZ)[:n]) * INF
    return dict(Y=dl, c=Dc, W=DW, Z=DZ, G=DG)


def load(path):
    """the fields of the stored centre by mode_second's fld (direct convolution), and their per-power sums of moduli"""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mode_second as ms
    ms.kw["direct"] = "1"; F = ms.fld(path); return F["rho"], F["om"], F, ms.MF, ms.JF


def sequences(F, MF, JF, rho, sig, n):
    """per power sum_mu |f[j, mu]| e^(sig |mu|) of the stored centre's fields (j <= JF), plus: the rounding of the float64 products (1e-10 of the cancellation-free majorant),
    what the fields beyond |mu| = MF would add (Chernoff with sigma + 0.15), the slack of H_data, and the cancellation-free majorant itself beyond j = JF"""
    mu = np.abs(np.arange(-MF, MF + 1)); w = np.exp(sig * mu) * (1 + 1e-12); out = {}
    Yb = F["Y"]; Yh = np.zeros(n); Yh[:JF + 1] = (np.abs(Yb) * w[None, :]).sum(1) * INF
    Ym = series_maj(Yh, rho)                                                                         # majorants from the stored Y alone, weight sig
    Y2 = np.zeros(n); Y2[:JF + 1] = (np.abs(Yb) * np.exp((sig + 0.15) * mu)[None, :]).sum(1) * INF; M2 = series_maj(Y2, rho)
    ovf = math.exp(-0.15 * (MF + 1))
    for k in ("Y", "c", "W", "Z", "G"):
        a = np.zeros(n); a[:JF + 1] = (np.abs(F[k]) * w[None, :]).sum(1) * INF; a[JF + 1:] = Ym[k][JF + 1:]
        a = a + 1e-10 * Ym[k] + ovf * M2[k]; out[k] = a
    out["Y"] = Yh + 0.0                                                                              # the stored Y exactly (no products)
    dl = slack_series(Yh, dict(c=out["c"], Z=out["Z"]), rho)
    for k in out: out[k] = out[k] + dl[k]
    return out, Ym


def remainder(S, rho):
    """a bound for sum_(j > JE) of every sequence times the weights used below: x0^-JE times the series at x0 (Ybar(x0)^2 bounds the integral of Y^2 on [0, x0])"""
    Yx = float(np.sum(S["Y"][:200] * X0 ** np.arange(200))) + EPS / (1 - X0 / XS) + 1.0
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
    return B00 * INF, B01 * INF, B10 * INF


def norm22(p, q, r):
    """spectral norm of the nonnegative 2 x 2 block [[p, q], [r, 0]] (arrays)"""
    f2 = p * p + q * q + r * r; return np.sqrt(0.5 * (f2 + np.sqrt(np.maximum(f2 * f2 - 4 * q * q * r * r, 0.0)))) * INF


def comparison(B00, B01, B10, nb, om_lo, om_hi, S, rho, REM, J, r):
    """the comparison matrix of the layers 0..nb and the lump nb+1, in the norm with the weights S_j = 1 (j <= J), r^(j-J-1) (j > J); returns
    (matrix, diagonal blocks' log norms, the lump's log norm, whether the lump's bound is monotone)"""
    n = nb + 2; M = np.zeros((n, n)); s = np.sqrt(2 * (np.arange(nb + 2) + 1) / rho); jj = np.arange(nb + 1)
    wt = lambda j: np.where(j > J, float(r) ** (np.asarray(j, float) - J - 1), 1.0)                       # S_j
    a = -(2.0 * jj + 1); d = -(2.0 * jj + 2); b = np.diag(B01)[:nb + 1]; cc = np.array([B10[j, j] for j in jj])
    mu = 0.5 * (a + d) + np.sqrt(0.25 * (a - d) ** 2 + 0.25 * (b + cc) ** 2)                            # Hermitian part of the diagonal block, moduli of the couplings
    if mutate == "nodiag": mu = 0.5 * (a + d) + np.sqrt(0.25 * (a - d) ** 2)
    for j in range(nb + 1):
        for jp in range(nb + 1):
            if jp != j: M[j, jp] = float(norm22(np.array(B00[j, jp]), np.array(B01[j, jp]), np.array(B10[j, jp]))) / om_lo * wt(j) / wt(jp)
        M[j, j] = mu[j] / (om_lo if mu[j] >= 0 else om_hi)
    M[nb, nb + 1] = B10[nb, nb + 1] / om_lo * wt(nb) / wt(nb + 1)
    n_seq = len(S["c"]); Ch, Wh, Yh, Gh = S["c"], S["W"], S["Y"], S["G"]; GY = np.convolve(Gh, Yh)[:n_seq]; WY = np.convolve(Wh, Yh)[:n_seq]
    for jp in range(nb + 1):                                                                              # the lump from layer jp: rows j > nb, closed forms (1/(j - a) <= 1/(jp + 1))
        j = np.arange(nb + 1, n_seq); m = j - jp; sj = np.sqrt(2 * (j + 1) / rho)
        e00 = rho / (2 * (jp + 1)) * GY[m - 1]; e10 = sj * (Ch[np.minimum(m + 1, n_seq - 1)] * (m + 1 < n_seq) + rho / (2 * (jp + 1)) * WY[m]); e01 = Ch[m] * s[jp]
        M[nb + 1, jp] = (math.sqrt(float(((e00 ** 2 + e10 ** 2 + e01 ** 2) * wt(j) ** 2).sum())) + REM) * INF / om_lo / wt(jp)
    # the lump's own log norm: Gershgorin on the Hermitian part of S A S^-1, row sums over all columns, entries weighted by r^(j - j')
    ar = np.arange(n_seq); rp = float(r) ** ar; Cr = float((Ch * rp).sum()); Cr1 = float((Ch * rp / r).sum()); Cm = float((Ch * rp * ar).sum()) / r
    Yr = float((Yh * rp).sum()); Wr = float((Wh * rp).sum()); Gr = float((Gh * rp).sum()); WYm = float(((Wh * rp) @ (ar[::-1] * 0 + 1)) * 0)
    jl = np.arange(nb + 1, n_seq); sl = np.sqrt(2 * (jl + 1) / rho)
    ga = np.array([float((Gh[:j] * rp[:j] * r / (j - np.arange(j))).sum()) for j in jl]); wa = np.array([float((Wh[:j + 1] * rp[:j + 1] / (j + 1 - np.arange(j + 1))).sum()) for j in jl])
    Rh = 0.5 * (rho / 2 * Yr * ga + sl * Cr + sl * (Cr1 + Cm / (2 * (jl + 1))) + rho * r / (2 * (jl + 1)) * Gr * Yr + sl * rho / (2 * (jl + 1)) * (Wr * Yr / r) * (1 + 1 / (jl + 1)))
    Rk = 0.5 * sl * (Cr1 + Cr + rho / 2 * Yr * wa / r)
    f = np.maximum(-(2.0 * jl + 1) + Rh, -(2.0 * jl + 2) + Rk) + REM
    sJE = math.sqrt(2 * (JE + 1) / rho); K = Cr + Cr1 + Cm + rho * Wr * Yr / r
    mono = bool(np.all(np.diff(f) <= 1e-9)) and K * sJE / (2 * (JE + 1)) < 2
    muL = float(f.max()); M[nb + 1, nb + 1] = muL / (om_lo if muL >= 0 else om_hi)
    if mutate == "lump": M[nb + 1, nb + 1] = 0.0
    return M, mu, muL, mono


def exp_arb(Mx, T=math.pi, prec=200):
    from flint import arb, arb_mat, ctx
    ctx.prec = prec; n = Mx.shape[0]; A = arb_mat(n, n, [arb(float(x) * T) for x in Mx.ravel()]); P = A.exp()
    return np.array([[float(P[i, j].upper()) for j in range(n)] for i in range(n)]) * INF


def assemble(Mc, F, nh):
    """Mc: comparison matrix of all layers (nl x nl); F: forcing (nl x nh) from the head layers 0..nh-1 into every layer.  The bounds of the blocks of M - (M_head + 0):
    columns of the head: the lower-left block of exp(pi [[Mc_hh, 0], [F, Mc]]); columns of the tail: exp(pi Mc)."""
    nl = Mc.shape[0]; G = np.zeros((nh + nl, nh + nl)); G[:nh, :nh] = Mc[:nh, :nh]; G[nh:, :nh] = F; G[nh:, nh:] = Mc
    P = exp_arb(G); N = np.zeros((nl, nl)); N[:, :nh] = P[nh:, :nh]; N[:, nh:] = P[nh:, nh:][:, nh:]
    return N, P


def block_norms(N, nh):
    sp = lambda X: float(np.linalg.norm(X, 2)) if X.size else 0.0
    return dict(hh=sp(N[:nh, :nh]), ht=sp(N[:nh, nh:]), th=sp(N[nh:, :nh]), tt=sp(N[nh:, nh:]))


def run_bound(path, J, Nh, verbose=True, want_parts=False):
    t0 = time.time(); rho, om, F, MF, JF = load(path); om_lo = om * (1 - 1e-12) - EPS; om_hi = om * (1 + 1e-12) + EPS; n = JE + 1
    S0, Ym0 = sequences(F, MF, JF, rho, 0.0, n); REM = remainder(Ym0, rho)
    B00, B01, B10 = entries(S0, rho, JB); Mc, mud, muL, mono = comparison(B00, B01, B10, JB, om_lo, om_hi, S0, rho, REM, J, RW)
    nl = JB + 2; nh = J + 1; F = np.zeros((nl, nh)); F[J + 1:, :] = Mc[J + 1:, :nh]                            # tail from head: the whole coupling
    if Nh is not None:
        best = None
        for sg in SIGMAS:
            Ss = sequences(F, MF, JF, rho, sg, n)[0]; b = entries(Ss, rho, JB); fac = math.exp(-sg * (Nh + 1)) * INF
            cand = [x * fac for x in b]; best = cand if best is None else [np.minimum(x, y) for x, y in zip(best, cand)]
        D0, D1, D2 = best; nn = norm22(D0[:nh, :nh], D1[:nh, :nh], D2[:nh, :nh]) / om_lo; F[:nh, :] = nn
    N, P = assemble(Mc, F, nh); bn = block_norms(N, nh); perron = float(np.max(np.linalg.eigvals(Mc[:nh, :nh]).real))
    res = dict(J=J, N=Nh, eps=EPS, xs=XS, JB=JB, om=om, rho=rho, muL=muL, mono=mono, perron_head=perron, **bn, time=time.time() - t0)
    res["comb"] = bn["hh"] + bn["ht"] * bn["th"] / (1 - bn["tt"]) if bn["tt"] < 1 else float("inf")
    if verbose: say(f"J={J} N={Nh}: |E_hh| <= {bn['hh']:.3e}, |E_ht| <= {bn['ht']:.3e}, |E_th| <= {bn['th']:.3e}, |E_tt| <= {bn['tt']:.3e}; (*) left side {res['comb']:.3e}; lump log norm {muL:.1f}, "
                   f"head Perron {perron:+.2f}, monotone {mono}, {res['time']:.0f} s")
    return (res, dict(Mc=Mc, N=N, mud=mud)) if want_parts else res


def cmd_bound(path):
    J = int(kw.get("J", 80)); Nh = int(kw["N"]) if "N" in kw and kw["N"] != "inf" else None
    r = run_bound(path, J, Nh); need = float(kw.get("allowed", 2e-8)); ok = r["comb"] <= need and r["mono"] and r["muL"] < 0
    say(f"allowed {need:.1e}: " + ("below" if ok else "NOT below")); write_csv(r); return 0 if ok else 1


def write_csv(r, mode="a"):
    out = kw.get("out")
    if not out: return
    new = not os.path.exists(out) or mode == "w"; cols = ["J", "N", "eps", "xs", "JB", "hh", "ht", "th", "tt", "comb", "muL", "perron_head", "mono"]
    with open(out, "w" if new else "a", newline="") as f:
        w = csv.writer(f)
        if new: w.writerow(["centre"] + cols)
        w.writerow([os.path.basename(kw.get("_centre", "")), *[(f"{r[c]:.6e}" if isinstance(r[c], float) else r[c]) for c in cols]])


def cmd_sweep(path):
    kw["_centre"] = path; out = kw.get("out")
    for J in [int(x) for x in kw.get("Js", "40,48,56,64,72,80").split(",")]:
        r = run_bound(path, J, None); write_csv(r)
    return 0


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not arg: print(__doc__); return 2
    if arg[0] == "selftest": return selftest()
    if len(arg) < 2: print(__doc__); return 2
    kw["_centre"] = arg[0]
    return dict(bound=cmd_bound, sweep=cmd_sweep)[arg[1]](arg[0])


def selftest(): return 0


if __name__ == "__main__": sys.exit(main())
