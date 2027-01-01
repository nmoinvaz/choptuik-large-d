#!/usr/bin/env python3
"""far_inverse.py: the far operator K = d Phi at powers q >= J + 2 as a dense matrix, an explicit inverse of its leading part
(Wiener-Hopf factors of 1 - kappa c^2/u) and the defect of that parametrix (#89, proof/A_far_inverse.md). float64,
*numerical evidence*; nothing here is a bound.

The arrays of low_symbol.py hold the coefficient of u^p times r^p, so the weighted l1 norm of a vector is the plain l1 norm of
its array and the norm of a matrix is its largest column sum of absolute values. Rows and columns of the dense matrices run over
the powers J+2..J+N and the odd harmonics |mu| < L, the power the slow index.

    far_inverse.py dense STATE.npz --r=R --J=90 --N=60 --L=14 --out=FILE.npz     K (low_symbol.py's Far.K), one column at a time
    far_inverse.py report FILE.npz --state=STATE.npz [--nc=30] [--mutate=kappa|noq|nomu] [--only=V1,V2]
                                                                            norms of K, (I-K)^-1 and the defect of each A
    far_inverse.py scan STATE.npz --r=R --J=90 --N=60 --L=14 [--nc=N/2] --csv=FILE.csv    the same with K0 in place of K
    far_inverse_table.sh STATES_DIR LOG_DIR                              writes data/far_inverse.csv (run from solver/inner_conv)
    far_inverse.py factors STATE.npz --r=R --csv=FILE.csv                  the l1 norms of the factors of V1: x_h, 1/k and the series of powers of x_h
    far_inverse.py svmin STATE.npz --rho=0.04,0.055 --csv=FILE.csv [--mutate=e]   smallest singular values of the block Jacobian of conv.py (all harmonics, ratios r)
    far_inverse.py check [--states=DIR] [--mutate=kappa|noq|nomu|e]         controls; exit 1 when one fails. DIR holds
        u_13_90_60.npz: folder I89-low-dh370/states of the raw-data repository

The parametrices A (the defect is the largest column sum of I - A (I - K) over the first nc powers):
    I     A = identity (the present certificate)
    V1    kappa = e at every power and harmonic, A = T(1/k) T(1/(1 - x_h/x)) from 1 - (e/r) c^2/x = (1 - x_h/x) k, x = u/r
    V2    kappa = e + 1/(2q+1) at the column's power q
    V2c   kappa = (1 + e(2q+1))/(2q+1+i nu w) 2q/(2q+i nu w) at the column's power q and harmonic nu
    V3    the exact inverse of K0 (K without the dE and dc terms) with its multipliers frozen at the column's power q
--mutate=kappa multiplies kappa by 1.1 in V1 to V2c (the zero x_h moves by 10%); noq drops the 1/(2q+1) of V2 and V2c; nomu takes
nu = 0 in the multipliers of V2c."""
import sys
import time

import numpy as np
from scipy.signal import fftconvolve

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import low_symbol as ls


def far_state(f, r, L, Nb):
    """the Basis, the Far operator of low_symbol.py and the state's numbers, at Nb powers and L harmonics"""
    Y, Z, w, e, s = ls.load_u(f, r, L)
    Y = np.vstack([Y, np.zeros((Nb - Y.shape[0], Y.shape[1]), complex)])
    b = ls.Basis(e, w, Nb, L, r=r)
    _, (E, c, Zn, P) = ls.phi(b, Y)
    return b, ls.Far(b, Y, Zn, E, c, P), dict(e=e, w=w, J=s.J, M=s.M, c=c)


def dense(fun, b, J, N, mus):
    """the matrix of the linear map fun on the powers J+2..J+N and the harmonics mus (rows and columns the same set)"""
    qs = np.arange(J + 2, J + N + 1); n = len(qs) * len(mus); K = np.zeros((n, n), complex); cols = [b.L + m for m in mus]
    for iq, q in enumerate(qs):
        for im, nu in enumerate(mus):
            h = b.z(); h[q, b.L + nu] = 1
            K[:, iq * len(mus) + im] = fun(h)[J + 2:J + N + 1][:, cols].reshape(-1)
    return K


def k0_fun(b, c):
    """K without the dE and dc terms: A (c B (c h))"""
    return lambda h: b.A(b.mul(c, b.B(b.mul(c, h))))


def colnorm(M):
    return float(np.abs(M).sum(0).max())


def mulm(f, G, L):
    """the harmonic vector f times each row of G (convolution in mu), cut to |mu| <= L"""
    return fftconvolve(f[None, :], G, axes=1)[:, L:3 * L + 1]


class Factors:
    """the Wiener-Hopf factors of 1 - (kappa/r) c^2 / x on the torus |x| = 1, theta in [0, 2 pi): the zero x_h(theta) of
    x - (kappa/r) c^2 in the unit disc (harmonic vector xh) and 1/k = (x - x_h)/(x - (kappa/r) c^2) (array kinv[k, mu]).
    neg is the largest coefficient of 1/k at a negative power (0 when 1/k is analytic in the disc), tail the weight outside the
    harmonics and the powers kept"""
    def __init__(s, b, c, kappa, Nx=512, Nt=128):
        L = b.L; c2 = b.mul(c, c); kp = kappa / b.r; th = 2 * np.pi * np.arange(Nt) / Nt
        C2 = c2 @ np.exp(1j * np.outer(np.arange(-L, L + 1), th))                  # C2[k, j] = sum_mu c2[k, mu] e^(i mu th_j)
        x = kp * C2[0]
        for _ in range(100):
            P = np.zeros(Nt, complex); dP = np.zeros(Nt, complex)
            for k in range(C2.shape[0] - 1, -1, -1): dP = dP * x + P; P = P * x + C2[k]
            step = (x - kp * P) / (1 - kp * dP); x = x - step
            if np.abs(step).max() < 1e-16: break
        s.step = float(np.abs(step).max()); s.xmax = float(np.abs(x).max()); fx = np.fft.fft(x) / Nt; idx = np.arange(-L, L + 1) % Nt
        s.xh = fx[idx]; ph = np.exp(2j * np.pi * np.arange(Nx) / Nx)
        P = np.fft.ifft(C2, n=Nx, axis=0) * Nx; a = np.fft.fft((ph[:, None] - x[None, :]) / (ph[:, None] - kp * P), axis=0) / Nx
        s.neg = float(np.abs(a[Nx // 2:]).max()); a = np.fft.fft(a[:b.N], axis=1) / Nt; s.kinv = a[:, idx]
        s.tail = float(max(np.abs(fx).sum() - np.abs(s.xh).sum(), np.abs(a).sum() - np.abs(s.kinv).sum(), np.abs(a[b.N - 8:]).max()))


def apply_V(fac, b, q, nu, J):
    """T(1/k) T(1/(1 - x_h/x)) applied to a unit at power q and harmonic nu: g_p = x_h^(q-p) e_nu, then the product with 1/k"""
    g = b.z(); g[q, b.L + nu] = 1
    for p in range(q - 1, J + 1, -1): g[p] = mulm(fac.xh, g[p + 1:p + 2], b.L)[0]
    return b.mul(fac.kinv, g)


def kappa_of(kind, e, w, q, nu, mut):
    """kappa of the variants V1, V2, V2c at the column (q, nu)"""
    if kind == "V1": k = e
    elif kind == "V2": k = e + (0 if mut == "noq" else 1 / (2 * q + 1))
    else:
        m = 0 if mut == "nomu" else nu
        k = ((0 if mut == "noq" else 1) + e * (2 * q + 1)) / (2 * q + 1 + 1j * m * w) * 2 * q / (2 * q + 1j * m * w)
    return k * (1.1 if mut == "kappa" else 1)


def parametrix(kind, b, c, info, J, N, mus, mut=None):
    """the dense matrix of V1, V2 or V2c; the factors are computed once per distinct kappa. Also the worst factor check"""
    qs = np.arange(J + 2, J + N + 1); n = len(qs) * len(mus); A = np.zeros((n, n), complex); cols = [b.L + m for m in mus]; fac = {}; worst = [0.0, 0.0]
    for iq, q in enumerate(qs):
        for im, nu in enumerate(mus):
            k = kappa_of(kind, info["e"], info["w"], q, nu, mut); key = complex(k)
            if key not in fac:
                fac[key] = Factors(b, c, k); worst = [max(worst[0], fac[key].neg), max(worst[1], fac[key].tail)]
            A[:, iq * len(mus) + im] = apply_V(fac[key], b, q, nu, J)[J + 2:J + N + 1][:, cols].reshape(-1)
    return A, worst


def frozen_inverse(b, c, info, J, N, mus, mut=None):
    """V3: for each power q the inverse of K0 with A and B frozen at q (block Toeplitz in the power), its columns at q"""
    e, w, r, L = info["e"], info["w"], b.r, b.L; qs = np.arange(J + 2, J + N + 1); nm = len(mus); n = len(qs) * nm; A = np.zeros((n, n), complex)
    mu = np.arange(-L, L + 1); cols = [L + m for m in mus]
    for iq, q in enumerate(qs):
        Aq = (1 + e * (2 * q + 1)) / (2 * q + 1 + 1j * mu * w) * (1.1 if mut == "kappa" else 1); Bq = 2 * q / (r * (2 * q + 1j * mu * w))
        T = np.zeros((n, nm), complex); Tm = np.zeros((nm, nm), complex)      # a unit at the first power: its rows, and its row J+1
        for im, nu in enumerate(mus):
            h = b.z(); h[J + 2, L + nu] = 1; g = b.mul(c, h); t = b.z(); t[:-1] = g[1:] * Bq[None, :]; col = Aq[None, :] * b.mul(c, t)
            T[:, im] = col[J + 2:J + N + 1][:, cols].reshape(-1); Tm[:, im] = col[J + 1, cols]
        M = np.zeros((n, n), complex)
        for jq in range(len(qs)):
            M[jq * nm:, jq * nm:(jq + 1) * nm] = T[:n - jq * nm]
            if jq: M[(jq - 1) * nm:jq * nm, jq * nm:(jq + 1) * nm] = Tm
        A[:, iq * nm:(iq + 1) * nm] = np.linalg.inv(np.eye(n) - M)[:, iq * nm:(iq + 1) * nm]
    return A


def defect(A, K, nm, nc, right=False):
    """the largest column sum of |I - A (I - K)| (right: |I - (I - K) A|) over the first nc powers, and where"""
    n = K.shape[0]; D = np.eye(n) - ((np.eye(n) - K) @ A if right else A @ (np.eye(n) - K)); s = np.abs(D).sum(0)[:nc * nm]; i = int(s.argmax()); return float(s.max()), i // nm, i % nm


def analyze(K, K0, b, info, J, N, mus, nc, mut, only=None):
    """norms of K and (I - K)^-1 and, for each parametrix, its defect on K and on K0 over the first nc powers"""
    nm = len(mus); n = K.shape[0]; X = np.linalg.inv(np.eye(n) - K); rows = []
    print(f"|K| {colnorm(K):.4f} |K0| {colnorm(K0):.4f} |K - K0| {colnorm(K - K0):.2e} |(I-K)^-1| {colnorm(X):.4f}", flush=True)
    for v in only or ("I", "V1", "V2", "V2c", "V3"):
        w0 = [0.0, 0.0]
        if v == "I": A = np.eye(n, dtype=complex)
        elif v == "V3": A = frozen_inverse(b, info["c"], info, J, N, mus, mut)
        else: A, w0 = parametrix(v, b, info["c"], info, J, N, mus, mut)
        d, iq, im = defect(A, K, nm, nc); d0 = defect(A, K0, nm, nc)[0]; dr = defect(A, K, nm, nc, True)[0]
        rows.append(dict(variant=v, defect=d, right=dr, q=J + 2 + iq, nu=mus[im], defect_K0=d0, normA=colnorm(A), neg=w0[0], tail=w0[1]))
        print(f"  {v:4} defect {d:.4f} at q {J + 2 + iq} nu {mus[im]}, with K0 {d0:.4f}, right {dr:.4f}, |A| {colnorm(A):.3f}, factor checks {w0[0]:.1e} {w0[1]:.1e}", flush=True)
    return dict(K=colnorm(K), K0=colnorm(K0), inv=colnorm(X), rows=rows)


def report(f, state, nc, mut, only=None):
    z = np.load(f); mus = [int(m) for m in z["mus"]]; N = int(z["N"]); J = int(z["J"]); r = float(z["r"]); L = max(mus) + 1
    b, F, info = far_state(state, r, L, J + N + 1); K0 = dense(k0_fun(b, info["c"]), b, J, N, mus)
    print(f"{f} nc {nc}", flush=True); return analyze(z["K"], K0, b, info, J, N, mus, nc, mut, only)


def scan(state, r, J, N, L, nc, mut, only, csv_out):
    """the same with K0 in place of K (K - K0 is about 1e-2 of K), appending one row per parametrix to csv_out"""
    b, F, info = far_state(state, r, L, J + N + 1); mus = [m for m in range(-L + 1, L) if m % 2]; K0 = dense(k0_fun(b, info["c"]), b, J, N, mus)
    print(f"{state} r {r} J {J} N {N} L {L} nc {nc} mutate {mut}", flush=True); R = analyze(K0, K0, b, info, J, N, mus, nc, mut, only)
    import csv, os, re
    D = re.search(r"_(\d+)\.npz$", state).group(1); new = not os.path.exists(csv_out)
    with open(csv_out, "a", newline="") as h:
        w = csv.writer(h)
        if new: w.writerow(["D", "r", "J", "N", "L", "nc", "mutate", "variant", "defect", "q", "nu", "right", "normA", "norm_K", "norm_inv"])
        for q in R["rows"]: w.writerow([D, r, J, N, L, nc, mut or "", q["variant"], f"{q['defect']:.5g}", q["q"], q["nu"], f"{q['right']:.5g}", f"{q['normA']:.5g}", f"{R['K']:.5g}", f"{R['inv']:.5g}"])
    return R


def factors(state, r, out, L=14, Nb=152, nmax=60):
    """sup and l1 norm (over the harmonics) of the zero x_h of V1, the l1 norm of 1/k and the sum over n < nmax of the l1 norms of x_h^n; appended to out"""
    import csv, os, re
    b, F, info = far_state(state, r, L, Nb); fac = Factors(b, info["c"], info["e"]); z = b.z()[0]; z[L] = 1; tot = 0.0
    for n in range(nmax): tot += np.abs(z).sum(); z = mulm(fac.xh, z[None, :], L)[0]
    new = not os.path.exists(out); D = re.search(r"_(\d+)\.npz$", state).group(1)
    with open(out, "a", newline="") as h:
        w = csv.writer(h)
        if new: w.writerow(["D", "r", "sup_xh", "l1_xh", "l1_kinv", "sum_l1_xh_powers", "last_power", "neg", "tail"])
        w.writerow([D, r, f"{fac.xmax:.5g}", f"{np.abs(fac.xh).sum():.5g}", f"{np.abs(fac.kinv).sum():.5g}", f"{tot:.5g}", f"{np.abs(z).sum():.3g}", f"{fac.neg:.2g}", f"{fac.tail:.2g}"])


STATES = "/home/nathan/Source/out-89low/states/"
CHECK = dict(v3=0.1, v2c=0.2, v3_fail=0.5, col=2e-3)


def svmin(f, rhos, out, mut=None):
    """the three smallest singular values of conv.py's exact Jacobian (pinned, with w) of the state f lifted to each radius rho, and |F| there; --mutate=e uses 1.01 e in the equations"""
    import conv
    t, x = conv.load(f); rows = []
    for rho in rhos:
        s = conv.Conv(t.M, t.J, rho, t.e * (1.01 if mut == "e" else 1.0)); r, Jm = s.res(s.lift(t, x), True); sv = np.linalg.svd(Jm, compute_uv=False)
        rows.append((f.rsplit("/", 1)[-1], t.e, t.M, t.J, rho, np.linalg.norm(r), sv[-1], sv[-2], sv[-3], sv[0]))
    with open(out, "a") as h:
        for r in rows: h.write(",".join(str(v) for v in r) + "\n")
    return rows


def check(mut, states=STATES):
    """controls on the D 60 state: A = I reproduces the exact l1 column of data/low_columns.csv (D 60, r 0.055, q 91, m 1), V2c and V3 have a defect
    below CHECK at J 90, and --mutate=kappa|noq|nomu must break the second; returns the number of checks that failed"""
    import csv
    f = states + "u_13_90_60.npz"; bad = 0
    b, F, info = far_state(f, 0.055, 14, 151); got = ls.wnorm(F.K(F.unit(91, 1)), 1.0)
    want = next(float(r["exact_l1"]) for r in csv.DictReader(open(__file__.rsplit("/", 1)[0] + "/data/low_columns.csv")) if (r["D"], r["r"], r["q"], r["m"]) == ("60", "0.055", "91", "1"))
    ok = abs(got - want) < CHECK["col"]; bad += not ok; print(f"A = I: column {got:.4f}, data/low_columns.csv {want:.4f}: {'ok' if ok else 'FAIL'}")
    b, F, info = far_state(f, 0.055, 14, 90 + 12 + 1); mus = [m for m in range(-13, 14) if m % 2]; K0 = dense(k0_fun(b, info["c"]), b, 90, 12, mus)
    R = analyze(K0, K0, b, info, 90, 12, mus, 4, mut, ("V2c", "V3"))
    for v, lim in (("V2c", CHECK["v2c"]), ("V3", CHECK["v3"])):
        d = next(r["defect"] for r in R["rows"] if r["variant"] == v); ok = d < lim; bad += not ok; print(f"{v}: defect {d:.4f} (limit {lim}): {'ok' if ok else 'FAIL'}")
    rows = svmin(f, [0.04], "/dev/null", mut); r = rows[0]; ok = r[5] < 1e-12 and 1.0e-11 < r[6] < 2.2e-11; bad += not ok
    print(f"svmin D 60 rho 0.04: |F| {r[5]:.1e}, smallest {r[6]:.2e} (want |F| < 1e-12 and 1.0e-11 to 2.2e-11): {'ok' if ok else 'FAIL'}")
    return bad


def main(argv):
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "") for a in argv if a.startswith("--")); pos = [a for a in argv if not a.startswith("--")]
    if pos and pos[0] == "dense":
        r, J, N, L = float(o["r"]), int(o.get("J", 90)), int(o.get("N", 60)), int(o.get("L", 14))
        b, F, info = far_state(pos[1], r, L, J + N + 1); mus = [m for m in range(-L + 1, L) if m % 2]
        t = time.time(); K = dense(F.K, b, J, N, mus)
        np.savez(o["out"], K=K, mus=mus, J=J, N=N, r=r, e=info["e"], w=info["w"])
        print(f"{pos[1]} r {r} J {J} N {N} L {L}: n {K.shape[0]}, |K| {colnorm(K):.4f}, {time.time() - t:.0f} s"); return 0
    if pos and pos[0] == "report":
        report(pos[1], o["state"], int(o.get("nc", 30)), o.get("mutate"), o["only"].split(",") if o.get("only") else None); return 0
    if pos and pos[0] == "scan":
        scan(pos[1], float(o["r"]), int(o.get("J", 90)), int(o["N"]), int(o.get("L", 14)), int(o.get("nc", int(o["N"]) // 2)), o.get("mutate"), o["only"].split(",") if o.get("only") else None, o["csv"]); return 0
    if pos and pos[0] == "factors": factors(pos[1], float(o["r"]), o["csv"]); return 0
    if pos and pos[0] == "svmin":
        out = o["csv"]
        if not __import__("os").path.exists(out): open(out, "w").write("state,e,M,J,rho,F,sv_min,sv_2,sv_3,sv_max\n")
        for r in svmin(pos[1], [float(v) for v in o["rho"].split(",")], out, o.get("mutate")): print(r)
        return 0
    if pos and pos[0] == "check": return 1 if check(o.get("mutate"), o.get("states", STATES).rstrip("/") + "/") else 0
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
