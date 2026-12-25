#!/usr/bin/env python3
"""mode_cut.py: a bound on the cut of the mode monodromy that uses the computed head (#361, proof/A_all_modes_cut.md).

The system, the log-norm tool and the fields are those of mode_second.py and mode_tail.py (imported, not edited).  Here the part of the monodromy M beyond power J is
bounded after the head's resolvent has been applied to the one column that couples the tail back into the head, so no condition number of a weighted norm appears.

    mode_cut.py logprofile CENTER.json --Js=64,80 --af=0.2 --B=0.4 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --out=CACHE.npz
    mode_cut.py run CENTER.json CACHE.npz [--Ns=81,...,121] --out=FILE.csv
    mode_cut.py selftest | check CENTER.json | rescheck CENTER.json | plant CENTER.json | blocks CENTER.json CACHE.npz --old=data/mode_tail.csv --out=data/mode_cut_blocks.csv (old hypotheses; with the proved ones --old=/dev/null --J0s=68,72,80 --out=data/mode_cut_blocks_cert.csv) | cost CENTER.json --out=data/mode_cut_cost.csv
    mode_cut.py merge data/mode_cut.csv RUN.csv...                   data/mode_cut.csv is written by this command from the RUN.csv files of `run`

Since the closing of P13's gaps (proof/A_all_modes_cut.md sections 10 to 12), `logprofile` takes --h2=plain (default; the certificate's plain per-power bound with the envelope --h2env=Jb:C:xe of Lemma H2x, the exact slack matrix, omega
in the budget), --h3=extend (default; the centre's fields beyond the stored powers by recursion, Lemma E) and, as the first version, --h2=legacy --h3=legacy.  New commands (CENTER = centre_36_m131.json, P = --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 --JM=128):
    mode_cut.py h2x CENTER $P --Js=100,110,120,130,140,150 --xs=1.21,1.23,1.25 --csv=data/mode_cut_h2x.csv      Lemma H2x: the constants theta, s and J* (exit 1 with --mutate=nogain)
    mode_cut.py h2xcheck CENTER $P --Jmax=200 [--mutate=shrink]                                              the fixed point of Theta from the centre against the lemma's s (planted truth)
    mode_cut.py h1const CENTER $P --NUc=90 --sigmas=0.05 --csv=data/mode_cut_h1.csv [--mutate=h1small]       the constants of the hypotheses of section 12 (H1)
    mode_cut.py run CENTER CACHE.npz --Ns=101 --Nmax=101 --K=400 --label=NAME --out=data/mode_cut_h2scan.csv       one float64 run per envelope (the scan of section 10.5; a cache without the centre id is refused)
    mode_cut.py run CENTER CACHE.npz --Ns=91,96,101 --Nmax=101 --K=400 --label=NAME --out=data/mode_cut_h2plain.csv   the table of section 9 (rows J = 72, 80)

Float64 throughout: numerical evidence, not a certificate.  --mutate=NAME makes the check of its command fail (exit 1).  Needs numpy and scipy; OMP_NUM_THREADS=1 or 2."""
import csv
import math
import os
import sys
import time

import numpy as np
from scipy.linalg import expm, schur

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = KW.get("mutate", "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def say(*a): print(*a, flush=True)


def import_modules():
    """mode_second and mode_tail parse sys.argv when imported, so they get only the options they know"""
    keep = ["--direct"] + [f"--{k}={v}" for k, v in KW.items() if k in ("q", "kappa", "JM", "nth", "NUc", "JE", "sigmas")]
    sys.argv = ["mode_cut.py"] + keep; sys.path.insert(0, HERE)
    import mode_second as ms
    import mode_tail as mt
    return ms, mt


# ---- the head: matrices, steps, monodromy ----------------------------------------------------------------------------------------------

def head_matrices(ms, F, J, N):
    """harmonic matrices of the scaled system y' = A y on layers 0..J, rows (h_0..h_J, k_0..k_J) with k scaled by 1/s_j, |nu| <= N, without the diagonal; D = diagonal; s the scale"""
    Lam = ms.lam_nu(F, J, N); n = J + 1; s = np.concatenate([np.ones(n), np.sqrt(2 * (np.arange(n) + 1) / F["rho"])]); C = np.zeros((2 * N + 1, 2 * n, 2 * n), complex)
    for r in range(2):
        for c in range(2): C[:, r * n:(r + 1) * n, c * n:(c + 1) * n] = np.moveaxis(Lam[r, c], -1, 0)
    return C * s[None, None, :] / s[None, :, None], np.concatenate([2.0 * np.arange(n) + 1, 2.0 * np.arange(n) + 2]), s


def sub_head(C, D, Jmax, J, N):
    """the head (J, N) cut out of the matrices of (Jmax, Nmax)"""
    nm = Jmax + 1; Nm = (len(C) - 1) // 2; ix = np.concatenate([np.arange(J + 1), nm + np.arange(J + 1)]); return C[np.ix_(np.arange(Nm - N, Nm + N + 1), ix, ix)], D[ix]


def A_of(C, D, om):
    nus = np.arange(len(C)) - len(C) // 2
    return lambda th: (np.tensordot(np.exp(1j * nus * th), C, axes=(0, 0)) - np.diag(D)) / om


def mag_step(A, h, t0):
    """fourth-order Magnus step from t0 to t0 + h (two Gauss nodes)"""
    g = math.sqrt(3) / 6; a, b = A(t0 + (0.5 - g) * h), A(t0 + (0.5 + g) * h)
    return expm(h / 2 * (a + b) + math.sqrt(3) / 12 * h * h * (b @ a - a @ b))


def steps(A, K): h = math.pi / K; return [mag_step(A, h, k * h) for k in range(K)]


def product(P):
    M = np.eye(P[0].shape[0], dtype=complex)
    for p in P: M = p @ M
    return M


def monodromy(A, K=400):
    """Richardson of K and K/2 Magnus steps (error order 6 in h): the base matrix of the head"""
    P = steps(A, K); M1 = product(P); M2 = product(steps(A, K // 2)); return M1 + (M1 - M2) / 15, P


# ---- the resolvent of the head on the circle |z| = r, without sampling z -------------------------------------------------------------------

class Resolvent:
    """Bounds, for every z on |z| = r at once, of |(z - M) X| for a matrix X.  M = Q T Q^H (ordered Schur, the eigenvalues outside the circle first, T11 of size sd), and X1 solves the
    Sylvester equation T11 X1 - X1 T22 = T12, so that  (z - M)^-1 = Q [[R11, R11 X1 - X1 R22], [0, R22]] Q^H,  R11 = (z-T11)^-1, R22 = (z-T22)^-1.  Then for x = Q (x1, x2)
        |(z-M)^-1 x| <= |R11 (x1 + X1 x2)| + |X1 u| + |u|,   u = R22 x2 = sum_k z^-(k+1) T22^k x2.
    R11 is rational with the poles of T11 = V diag(w) V^-1, so |R11 y| <= sum_i |v_i| |(V^-1 y)_i| / (|w_i| - r) for every z on the circle; the series of u is summed to K1 terms by moduli and the
    rest through R22 bounds with theta = |T22^K0| r^-K0 < 1 (sub-multiplicativity); likewise |X1 T22^i| for the term with X1."""
    def __init__(self, M, r, K0max=400, K2=160):
        self.r = r; n = len(M); T, Q, sd = schur(M, output="complex", sort=lambda x: abs(x) > r); self.n, self.sd, self.Q, self.T = n, sd, Q, T
        self.T11, self.T12, self.T22 = T[:sd, :sd], T[:sd, sd:], T[sd:, sd:]; self.ev = np.diag(T)[:sd].copy()
        w, V = np.linalg.eig(self.T11); self.w, self.V, self.Vi = w, V, np.linalg.inv(V); self.dist = np.abs(w) - r; self.delta = float(self.dist.min()) if sd else 1.0; self.vn = np.linalg.norm(V, axis=0)
        self.R11 = float(np.linalg.cond(V)) / self.delta if sd else 0.0; self.t12 = float(np.linalg.norm(self.T12, 2)) if sd else 0.0
        P = np.eye(n - sd, dtype=complex); acc = 0.0; self.K0 = None; self.theta = None; self.R22 = None
        for k in range(1, K0max + 1):
            acc += float(np.linalg.norm(P, 2)) / r ** (k); P = self.T22 @ P; th = float(np.linalg.norm(P, 2)) / r ** k
            if th < 0.5 and k >= 4: self.K0 = k; self.theta = th; self.R22 = acc / (1 - th); break
        if self.K0 is None: raise RuntimeError("the interior block's Neumann series does not close: |T22^k| r^-k >= 0.5 to k = %d" % K0max)
        from scipy.linalg import solve_sylvester
        self.X1 = solve_sylvester(self.T11, -self.T22, self.T12) if sd else np.zeros((0, n - sd), complex); Y = self.X1.copy(); acc = 0.0
        for k in range(1, K2 + 1): acc += float(np.linalg.norm(Y, 2)) / r ** k; Y = Y @ self.T22
        self.S2 = acc + float(np.linalg.norm(Y, 2)) / r ** K2 * self.R22
        self.RX = float(sum(self.vn[i] * np.linalg.norm(self.Vi[i] @ self.X1) / self.dist[i] for i in range(sd))) if sd else 0.0
        self.Rnorm = self.R11 + self.RX + self.S2 + self.R22                                  # |(z-M)^-1| <= |R11| + |R11 X1| + |X1 R22| + |R22|

    def apply(self, X, K1=None, plain=False):
        """per column c of X, an upper bound of sup_z |(z - M)^-1 X[:, c]|"""
        if plain: return np.linalg.norm(X, axis=0)
        if MUT == "noresolvent": return np.linalg.norm(X, axis=0) / self.r
        K1 = K1 or 2 * self.K0; Xt = self.Q.conj().T @ X; x1, x2 = Xt[:self.sd], Xt[self.sd:]; r = self.r; U = np.zeros(X.shape[1]); V = np.zeros(X.shape[1]); Y = x2.copy()
        for j in range(K1):
            U += np.linalg.norm(Y, axis=0) / r ** (j + 1)
            if self.sd: V += np.linalg.norm(self.X1 @ Y, axis=0) / r ** (j + 1)
            Y = self.T22 @ Y
        ty = np.linalg.norm(Y, axis=0) / r ** K1; U = U + ty * self.R22; V = V + ty * self.S2
        A = (self.vn[:, None] * np.abs(self.Vi @ (x1 + self.X1 @ x2)) / self.dist[:, None]).sum(0) if self.sd else 0.0
        return A + V + U

    def norm_bound(self): return self.Rnorm


# ---- the criterion ---------------------------------------------------------------------------------------------------------------------

def cell_F(mu1, af, J, K, hf):
    """sup over each of the K cells of F(s) = exp(-a(s)(J+1) + I1(0 -> s)), a(s) = af s / pi, from the log-norm cells mu1 (nth of them, a multiple of K)"""
    nth = len(mu1); q = nth // K; Ic = np.concatenate([[0.0], np.cumsum(mu1) * hf])[:-1]; lo = np.arange(nth) * hf
    f = np.exp(-af * lo / math.pi * (J + 1) + Ic + np.maximum(mu1, 0) * hf); return f.reshape(K, q).max(1)


def head_data(ms, F, Cm, Dm, Jmax, Nmax, J, N, K):
    C, D = sub_head(Cm, Dm, Jmax, J, N); A = A_of(C, D, F["om"]); M, P = monodromy(A, K); return C, D, M, P


def majorant(C, D, om, h):
    """Wm = exp(h |A|) with |A| the entrywise majorant sum_nu |C_nu| + diag D, per omega: |Phi(s', s)| <= Wm entrywise for s' - s <= h (Dyson series)"""
    return expm(h * (np.abs(C).sum(0) / om + np.diag(D / om)))


def eta_nodes(P, wk, kJ, Fc, b, h, I0J, nL=8):
    """eta[m]: a bound of |Phi_hh(s_m, 0) - Phi_J(s_m, 0)| (the true head block of the whole system against the head's own propagator) from the coupling through the one entry:
    b int_0^s_m |Phi_J(s_m, r) e_(k_J)| F(r) dr, the cell of r by wk (the entrywise majorant of Phi_J(r_k+1, r) e_(k_J)) and the columns of Phi_J(s_m, r_k+1) for the top nL layers, the rest by e^I0J"""
    K = len(P); n = P[0].shape[0]; nh = n // 2; L = np.concatenate([np.arange(nh - nL, nh), nh + np.arange(nh - nL, nh)]); rest = np.ones(n, bool); rest[L] = False; wrest = float(np.linalg.norm(wk[rest])); wl = wk[L]
    eta = np.zeros(K + 1)
    for k in range(K):
        Y = np.eye(n, dtype=complex)[:, L]
        for m in range(k + 1, K + 1):
            eta[m] += b * h * Fc[k] * (float(wl @ np.linalg.norm(Y, axis=0)) + math.exp(I0J) * wrest)
            if m < K: Y = P[m] @ Y
    return eta


def core(C, D, om, b, J, M, P, pj, r, K, Ns, plain=False, R=None):
    """the left side of the new (*) for a head given by its matrices C (harmonics), D, the base matrix M and the K step matrices P.  pj: the log-norm profile of the system for this head
    (mu1, af, I0J, I0, slk, nd, bd, sl, tail_ok).  A cell [s_k, s_k+1] of the K: R Phi(pi, s) = R Psi(s_k+1) Phi(s_k+1, s), |Phi(s_k+1, s)| <= Wm entrywise (Wm = exp(h |A|)), so the
    column bounds cb of R Psi(s_k+1) give c = cb Wm over the whole cell; the rows of Phi(s, 0) are bounded by Wm times the row norms of Phi(s_k, 0).  plain: no resolvent, the bound of
    |E_hh| and |E_ht| themselves.  Returns a dict per N"""
    af = float(pj["af"]); nth = len(pj["mu1"]); hf = math.pi / nth; h = math.pi / K; n = len(D); nh = n // 2; kJ = nh + J
    R = R or (None if plain else Resolvent(M, r)); Wm = majorant(C, D, om, h); Fc = pj["Fcell"] if "Fcell" in pj else cell_F(pj["mu1"], af, J, K, hf); rows = np.zeros((K + 1, n)); Ph = np.eye(n, dtype=complex); rows[0] = 1.0
    for k in range(K): Ph = P[k] @ Ph; rows[k + 1] = np.linalg.norm(Ph, axis=1)
    I1 = float(pj["mu1"].sum() * hf); eth = math.exp(-af * (J + 1) + I1); I0J = pj["I0J"]; Ns = list(Ns); en = eta_nodes(P, Wm[:, kJ], kJ, Fc, b, h, I0J) if not plain else np.zeros(K + 1)
    eta = {N: float(KW.get("etascale", 1)) * (en + math.exp(I0J + pj["I0"]) * math.pi * (pj["nd"][N] + pj["slk"])) for N in Ns}                       # per node: rows of the true head block against the computed ones
    Psi = np.eye(n, dtype=complex); a1 = 0.0; aD = {N: 0.0 for N in Ns}; aT = 0.0; aO = 0.0; intF = 0.0; first = None; wk = Wm[:, kJ]
    for k in range(K - 1, -1, -1):
        cb = (R.apply(Psi) if not plain else np.linalg.norm(Psi, axis=0)); cg = float(cb @ wk); a1 += b * h * cg * Fc[k]; intF += h * Fc[k]
        if k == K - 1: first = float(cb[kJ])
        if not plain:
            c = cb @ Wm; cell = {N: np.minimum(Wm @ (rows[k] + eta[N][k]) + b * h * Fc[k] * wk, math.exp(pj["I0"])) for N in Ns}      # the rows for every s of the cell: carried from s_k by Wm, plus what enters inside it
            aT += h * float(c @ (pj["sl"] @ cell[Ns[0]])); aO += h * float(c @ (pj["slo"] @ cell[Ns[0]])) if "slo" in pj else 0.0
            for N in Ns: aD[N] += h * float(c @ (pj["bd"][N] @ cell[N]))
        Psi = Psi @ P[k]
    if MUT == "nosuper": a1 = 0.0
    out = []; a21 = a22 = eth / r; Rn = R.norm_bound() if R else 0.0
    for N in Ns:
        a11 = a1 + aD[N] + aT + aO; lhs = a11 + a11 * a21 / (1 - a22) if a22 < 1 else float("inf")      # a12 <= a11: the rows of Phi_ht obey the bounds of Phi_hh
        out.append(dict(J=J, N=N, a1=a1, aD=aD[N], adat=aT, aom=aO, eps_th=eth, lhs=lhs, Rnorm=Rn, Rfactors=R.R22 if R else 0.0, K0=R.K0 if R else 0, theta=R.theta if R else 0.0, sd=R.sd if R else 0, first_cb=first, b=b,
                        intF=intF, I0J=I0J, I1=I1, nd=pj["nd"][N], slk=pj["slk"], eta=float(eta[N].max()), eps_num_allowed=0.1 / Rn if Rn else 0.0, tail_ok=pj["tail_ok"]))
    return out, R


def profile_of(prof, J, Ns):
    """the cached log-norm arrays of one head as the dict core takes"""
    nd = dict((int(a), float(b)) for a, b in prof[f"nd_{J}"]); hf = math.pi / len(prof[f"mu1_{J}"])
    return dict(mu1=prof[f"mu1_{J}"], af=float(prof["meta"][0]), I0J=float(prof[f"mu0J_{J}"].sum() * hf), I0=float(prof["mu0"].sum() * hf), slk=float(prof[f"slk_{J}"][0]), nd=nd, sl=prof[f"sl_{J}"], slo=prof[f"slo_{J}"] if f"slo_{J}" in prof.files else np.zeros_like(prof[f"sl_{J}"]),
                bd={N: prof[f"bd_{J}_{N}"] for N in Ns}, tail_ok=bool(prof[f"ok_{J}"][0]))


def criterion(ms, F, Cm, Dm, Jmax, Nmax, J, prof, r, K=400, Ns=(121,), plain=False):
    """the left side of the new (*) at head J, one head per harmonic cut N of Ns (the head keeps the harmonics |nu| <= N, the entries beyond N are bounded by the cached majorant of the profile)"""
    out = []
    for N in Ns:
        C, D, M, P = head_data(ms, F, Cm, Dm, Jmax, Nmax, J, N, K); b = math.sqrt(2 * (J + 1) / F["rho"]) / F["om"]; out += core(C, D, F["om"], b, J, M, P, profile_of(prof, J, [N]), r, K, [N], plain)[0]
    return out


# ---- planted truth: a small system with the structure of the real one -------------------------------------------------------------------

def exact_monodromy(A, n, rtol=1e-13):
    """Phi(pi, 0) of y' = A(theta) y by an adaptive Runge-Kutta (DOP853), for the small planted systems only"""
    from scipy.integrate import solve_ivp
    f = lambda t, y: (A(t) @ y.reshape(n, n)).ravel(); sol = solve_ivp(f, (0.0, math.pi), np.eye(n, dtype=complex).ravel(), method="DOP853", rtol=rtol, atol=1e-40); return sol.y[:, -1].reshape(n, n)


def planted(L=30, seed=3, om=2.0, beta=2.0, q=0.5, amp=0.25):
    """layers j < L, rows (h_0..h_L-1, k_0..k_L-1): up-couplings that fall off like q^(j-j'), the one down entry k_j <- h_(j+1) of size beta, theta harmonics 0, +-2 (and +-4 small), the damping
    D = 0.3 + 0.9 j (h), 0.4 + 0.9 j (k) for j < 2 and 0.3 + 3 j, 0.4 + 3 j beyond, per omega, so that the monodromy has multipliers outside the circle"""
    rng = np.random.default_rng(seed); n = 2 * L; C = np.zeros((9, n, n), complex); nus = np.arange(-4, 5)
    for nu in (0, 2, -2, 4, -4):
        amp = {0: 1.0, 2: 0.35, -2: 0.35, 4: 0.05, -4: 0.05}[nu]; Cn = np.zeros((n, n), complex)
        for j in range(L):
            for jp in range(L):
                if jp < j: Cn[j, jp] = 2.5 * amp * q ** (j - jp) * (rng.normal() + 1j * rng.normal()) * 0.7
                if jp <= j: Cn[j, L + jp] = 3.5 * amp * q ** (j - jp) * (rng.normal() + 1j * rng.normal()) * 0.7; Cn[L + j, jp] = 3.5 * amp * q ** (j - jp) * (rng.normal() + 1j * rng.normal()) * 0.7
        C[nu + 4] = amp * Cn
    for j in range(L - 1): C[4, L + j, j + 1] = beta
    for j in range(L): C[4, j, L + j] += 2.0 * amp
    j = np.arange(L); D = np.concatenate([np.where(j < 2, 0.3 + 0.9 * j, 0.3 + 3.0 * j), np.where(j < 2, 0.4 + 0.9 * j, 0.4 + 3.0 * j)]); return C, D, om, L


def planted_profile_data(C, D, om, L, J, af, nth=800):
    """the log-norm profile arrays of a planted system for head J: mode_tail's profile_mu with no tail (the system is finite), a(theta) from 0 to af, flat from layer J + 1"""
    ms, mt = import_modules(); n = len(D); h = math.pi / nth; z = np.zeros(n)
    def prof(a0, a1, Jc, Jl, Md):
        amin, amax, adot = min(a0, a1), max(a0, a1), (a1 - a0) / math.pi; allow = mt.lipschitz_allow(C, D, om, amin, amax, adot, h, Md, Jc); m, mJ, _ = mt.profile_mu(C, D, om, Jl, a0, a1, (z, -1e9, True), allow, nth, Jc); return m, mJ
    mu0, mu0J = prof(0.0, 0.0, L, [J], np.zeros((n, n))); mu1, _ = prof(0.0, af, J + 1, [], np.zeros((n, n)))
    return dict(mu1=mu1, af=af, I0J=float(mu0J[J].sum() * h), I0=float(mu0.sum() * h), slk=0.0, nd={0: 0.0}, sl=np.zeros((2 * (J + 1),) * 2), bd={0: np.zeros((2 * (J + 1),) * 2)}, tail_ok=True)


def cmd_selftest():
    """(a) planted truth: the new bound against the true E_hh, E_ht and the true sup |R(z) E_hh| of a small system with the real structure, with the weighted log norm of the tail rows (which
    loses 1e3 here, as it does for the real system) and with the true row of the tail response in its place (the bound's own structure: within 100)"""
    ok = True; r = 0.8; K = 400; af = 0.6
    for seed, J in ((3, 14), (4, 17), (5, 20)):
        C, D, om, L = planted(seed=seed); n = 2 * L; nh = J + 1; Af = A_of(C, D, om); Mf = exact_monodromy(Af, n); ix = np.concatenate([np.arange(nh), L + np.arange(nh)]); Ch, Dh = C[np.ix_(range(9), ix, ix)], D[ix]
        Ahd = A_of(Ch, Dh, om); Mj = exact_monodromy(Ahd, 2 * nh); _, P = monodromy(Ahd, K); E = Mf.copy(); E[np.ix_(ix, ix)] -= Mj; t = np.setdiff1d(np.arange(n), ix); M0 = np.zeros((n, n), complex); M0[np.ix_(ix, ix)] = Mj
        Ehh = E[np.ix_(ix, ix)]; Eht = E[np.ix_(ix, t)]; Eth = E[np.ix_(t, ix)]; pj = planted_profile_data(C, D, om, L, J, af); b = beta_of(C, L, J) / om
        _, Pf = monodromy(Af, K); Ph = np.eye(n, dtype=complex); Fn = np.zeros(K + 1)
        for k in range(K + 1):
            Fn[k] = np.linalg.norm(Ph[nh, :])                                                  # the row h_(J+1) of Phi(s_k, 0), all columns: it bounds r_h and r_t
            if k < K: Ph = Pf[k] @ Ph
        pe = dict(pj); pe["Fcell"] = 1.05 * np.maximum(Fn[:-1], Fn[1:]) + 1e-30
        outs, R = core(Ch, Dh, om, b, J, Mj, P, pj, r, K, [0]); o = outs[0]; pl = core(Ch, Dh, om, b, J, Mj, P, pj, r, K, [0], plain=True)[0][0]["a1"]; oe = core(Ch, Dh, om, b, J, Mj, P, pe, r, K, [0], R=R)[0][0]
        sh = 1e-3 if MUT == "shrink" else 1.0; o["lhs"] *= sh; o["a1"] *= sh; pl *= sh; oe["a1"] *= sh
        zs = r * np.exp(2j * np.pi * np.arange(96) / 96); sup_hh = max(np.linalg.norm(np.linalg.solve(z * np.eye(nh * 2) - Mj, Ehh), 2) for z in zs)
        sup_norm = max(np.linalg.norm(np.linalg.solve(z * np.eye(n) - M0, E), 2) for z in zs)
        okk = (pl >= np.linalg.norm(Ehh, 2) and pl >= np.linalg.norm(Eht, 2) and o["a1"] >= sup_hh and o["lhs"] >= sup_norm and oe["a1"] >= sup_hh and oe["a1"] <= 100 * sup_hh)
        ok &= okk
        say(f"planted J={J} (L={L}, {R.sd} multipliers outside r={r}): |E_hh| {np.linalg.norm(Ehh, 2):.2e}, |E_ht| {np.linalg.norm(Eht, 2):.2e}, |E_th| {np.linalg.norm(Eth, 2):.2e}; sup|R E_hh| {sup_hh:.2e}; "
            f"bound with the log norm {o['a1']:.2e} (x{o['a1'] / max(sup_hh, 1e-300):.0f}), with the true tail row {oe['a1']:.2e} (x{oe['a1'] / max(sup_hh, 1e-300):.1f}); plain {pl:.2e}; sup|(z-M0)^-1 E| {sup_norm:.2e}, left side {o['lhs']:.2e}  {'ok' if okk else 'FAIL'}")
    say(("PASS" if ok else "FAIL") + " selftest" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def beta_of(C, L, J): return float(abs(C[4, L + J, J + 1]))


# ---- the log-norm profile of the whole system (mode_tail's machinery), cached ----------------------------------------------------------

def extend_tail(out, rho, lim, JF, n, INF):
    """H3 for the centre, proved by a recursion from its own window (proof/A_all_modes_cut.md, section 11).  The sums per power of the stored fields are valid for the powers j <= lim = JF - 2 (they include the rounding and the harmonics beyond the stored ones).
    Beyond them: Y is a polynomial of degree JF, so its sums are 0 for j > JF; c = 1 + (1/4) C(Y^2 c) gives c_j <= rho/(2j) sum_a E_a c_(j-1-a) with E = (1/2) Y * Y (sums of moduli multiply, and the
    algebra of all harmonics is an algebra for every weight e^(sigma |mu|)); W = c Y, Z_j = W_(j+1) / rho (|B| <= 1/rho), G = c Z, each by the sums of products.  The last entry of Z (power n - 1, about 1e-100) is set to its neighbour's value: it is not bounded here.  The values are nonnegative sums, each product
    taken times INF.  Returns the sequences with the stored window and this extension (clipped at 1e200)"""
    Y = np.zeros(n); Y[:JF + 1] = out["Y"][:JF + 1]; E = 0.5 * np.convolve(Y, Y)[:n] * INF; c = out["c"].copy()
    with np.errstate(over="ignore", invalid="ignore"):
        for j in range(lim + 1, n):
            a = np.arange(0, j); c[j] = min(rho / (2 * j) * float(np.dot(E[a], c[j - 1 - a])) * INF, 1e200)
        W = out["W"].copy(); W[lim + 1:] = np.minimum(np.convolve(c, Y)[:n][lim + 1:] * INF, 1e200); Z = out["Z"].copy(); Z[lim + 1:n - 1] = W[lim + 2:] / rho * INF; Z[lim] = max(Z[lim], W[lim + 1] / rho * INF); Z[n - 1] = Z[n - 2]
        G = out["G"].copy(); G[lim + 1:] = np.minimum(np.convolve(c, Z)[:n][lim + 1:] * INF, 1e200)
    res = dict(Y=Y.copy(), c=c, W=W, Z=Z, G=G); res["Y"][:lim + 1] = out["Y"][:lim + 1]; res["Y"][lim + 1:JF + 1] = out["Y"][lim + 1:JF + 1]; return res


def patch_hypotheses(mt, ysum_stored, om_lo=None):
    """H2 with the certificate's radius (--abs) and H3 with the proved decay (--q) and envelope (--tailmult), the wrapping of review_mode_tail.py's `sens`.
    --h2=plain (default): the certificate's bound is used as it is given, |dY|_j <= R for every power j (the norm is sum |Y_(j,mu)| rho^j, so each power's sum of moduli is at most R) and |d omega| <= R, in
    the plain sums only; dZ carries the factor of B_omega, |B_omega' - B_omega| <= |d omega| / (rho omega_lo) per coefficient.  --h2=legacy: the relative form of the first version (R / plain sum of the stored power
    times the weighted sum; 1e-4 relative beyond the stored powers), kept to reproduce old runs"""
    R = float(KW["abs"]) if "abs" in KW else None; mult = float(KW.get("tailmult", 1.0)); orig_seq = mt.sequences; plain = KW.get("h2", "plain" if om_lo is not None else "legacy") == "plain"      # a caller that gives no om_lo (review_mode_ball.py) gets the first version
    if plain and (R is None or om_lo is None): raise SystemExit("--h2=plain needs --abs (the certificate's radius) and the centre's omega")
    def slack(Ys, S, rho_):
        n = len(Ys); dl = mt.KAPPA * Ys
        if plain:
            dl = np.full(n, R)
            if "h2env" in KW:
                Jb, Ce, xe = (float(v) for v in KW["h2env"].split(":")); dl = R * np.minimum(1.0, Ce * np.exp(-xe * np.maximum(np.arange(n) - Jb, 0.0)))
        elif R is not None:
            kj = np.full(n, mt.KAPPA); kj[:len(ysum_stored)] = R / np.maximum(ysum_stored, 1e-300); dl = kj * Ys
        Ed = (np.convolve(Ys, dl)[:n] + 0.5 * np.convolve(dl, dl)[:n]) * mt.INF; e = np.zeros(n); e[0] = 1.0
        for j in range(1, n): e[j] = rho_ / (2 * j) * float(np.dot(Ed[:j], e[j - 1::-1])) * mt.INF
        e[0] = 0.0; Dc = np.convolve(S["c"], e)[:n] * mt.INF; DW = (np.convolve(Dc, Ys + dl)[:n] + np.convolve(S["c"], dl)[:n]) * mt.INF; DZ = np.zeros(n); DZ[:-1] = DW[1:] / rho_ * mt.INF
        if plain and MUT != "noomegaz": Wc = np.convolve(S["c"], Ys)[:n] * mt.INF; DZ[:-1] += R / (rho_ * om_lo) * Wc[1:] * mt.INF
        DG = (np.convolve(Dc, S["Z"] + DZ)[:n] + np.convolve(S["c"], DZ)[:n]) * mt.INF; return dict(Y=dl, c=Dc, W=DW, Z=DZ, G=DG)
    def seq(F, MF_, JF, rho_, sig, n):
        tot, Ym, out = orig_seq(F, MF_, JF, rho_, sig, n); lim = JF - 2
        if KW.get("h3", "extend" if om_lo is not None else "legacy") == "extend":
            ext = extend_tail(out, rho_, lim, JF, n, mt.INF)
            for k in out: out[k] = ext[k]
            dl = mt.slack_series(out["Y"], dict(c=out["c"], Z=out["Z"]), rho_); tot.clear(); tot.update({k: out[k] + dl[k] for k in out}); return tot, Ym, out
        for Dd in (tot, Ym, out):
            for k in Dd: Dd[k] = Dd[k].copy(); Dd[k][lim + 1:] *= mult
        return tot, Ym, out
    mt.slack_series = slack; mt.sequences = seq


TRUNC = 1000.0           # the head's fields keep the harmonics |mu| <= MF = 215 (each product is cut there): what that leaves out of an entry is below this many times the centre's cut bound at N = MF (about 1e-28 at J = 128)


def entries_delta(S, Dl, rho, nb, INF):
    """the change of mode_tail.entries when the sequences S (Y, c, W, G) get the slack Dl, from nonnegative terms only (no subtraction): the entries are linear in c and bilinear in (G, Y) and (W, Y), so
    P(S + Dl) - P(S) = P(Dl; c) + G dY + dG Y + dG dY.  Returns B00, B01, B10 as float64 arrays of the shapes of mode_tail.entries.  The difference of the two float64 entry matrices, max(e1 - e0, 0), is not
    this matrix: the stored sums at low powers are 1e-4 and more, so e1 = e0 + 1.4e-20 rounds to e0 there, and the slack is lost (review F1, a_dat 2.2e-4 instead of 1.1e-3)"""
    Y, c, W, G = S["Y"], S["c"], S["W"], S["G"]; dY, dc, dW, dG = Dl["Y"], Dl["c"], Dl["W"], Dl["G"]; s = np.sqrt(2 * (np.arange(nb + 2) + 1) / rho)
    B00 = np.zeros((nb + 1, nb + 1)); B01 = np.zeros((nb + 1, nb + 1)); B10 = np.zeros((nb + 1, nb + 2))
    for j in range(nb + 1):
        w = rho / (2 * (j - np.arange(j))) if j else np.zeros(0)
        for d in range(j): B00[j, j - 1 - d] = np.dot(w[:d + 1] * (G[:d + 1] * dY[d::-1][:d + 1] + dG[:d + 1] * Y[d::-1][:d + 1] + dG[:d + 1] * dY[d::-1][:d + 1]), np.ones(d + 1))
        w2 = rho / (2 * (j + 1 - np.arange(j + 1)))
        for jp in range(j + 1):
            k = j - jp; B01[j, jp] = dc[j - jp] * s[jp]
            B10[j, jp] = s[j] * (dc[j + 1 - jp] + np.dot(w2[:k + 1], W[:k + 1] * dY[k::-1][:k + 1] + dW[:k + 1] * Y[k::-1][:k + 1] + dW[:k + 1] * dY[k::-1][:k + 1]))
    return B00 * INF, B01 * INF, B10 * INF


def slack_matrices(mt, sto, rho, nb, mut=""):
    """the data-slack matrix of the exact block (layers 0..nb-1, rows h then k) by entries_delta; mut = oldslack: the float64 difference max(e1 - e0, 0) of the first version (the control: it must come out below the exact one)"""
    dl = mt.slack_series(sto["Y"], dict(c=sto["c"], Z=sto["Z"]), rho)
    if mut == "oldslack":
        tot = {k: sto[k] + dl[k] for k in sto}; e1 = mt.entries(tot, rho, mt.JM); e0 = mt.entries(sto, rho, mt.JM); return mt.block_matrix(*[np.maximum(x - y, 0) for x, y in zip(e1, e0)], nb)
    return mt.block_matrix(*entries_delta(sto, dl, rho, mt.JM, mt.INF), nb)


def tails_both(mt, tot, rho, om_lo, om_hi, amin, amax, adot, Jc):
    """mode_tail.tail_terms at om_lo for Delta (it rises with 1/omega) and at om_hi for d (it falls with 1/omega: -(2j + 1) / omega + ...), so that both hold for every omega between"""
    lo = mt.tail_terms(tot, rho, om_lo, amin, amax, adot, Jc)
    if om_hi == om_lo: return lo
    hi = mt.tail_terms(tot, rho, om_hi, amin, amax, adot, Jc); return lo[0], max(lo[1], hi[1]), bool(lo[2] and hi[2])


def om_interval(mt, om, R):
    """omega's three values of the profile: om_lo, om_hi and the radius dom_prof of the allowance (Lemma Omega, section 10.3).  The profile is computed at om_lo = om (1 - 5e-16), below the float64 omega by more than the float64
    rounding of the stored omega (4.4e-16) and the certificate's radius R together; the head's block is perturbed by dom_prof (the matrix of omega_matrix in the allowance), the tail's Gershgorin bound d is taken at om_hi and its
    coupling Delta at om_lo (d falls and Delta rises with 1/omega).  --h2=legacy keeps the first version's om (1 - 1e-12) - 1e-4 for both"""
    if KW.get("h2", "plain") != "plain": o = om * (1 - 1e-12) - mt.EPS; return o, o, 0.0
    return om * (1 - 5e-16), om * (1 + 5e-16), 3e-15 + R


def omega_matrix(Bmaj, D, ix, om_lo, dom):
    """Lemma Omega (proof/A_all_modes_cut.md, section 10.3): with the fields fixed, A = (C(theta) - D) u, u = 1/omega, is linear in u, and |u' - u| = |omega' - omega| / (omega omega') <= dom / om_lo^2, so the change of omega adds
    du (C(theta) - D) to A.  Returns its entrywise majorant on the layers ix: Bmaj (the block matrix of mode_tail.entries of the centre's sums: sup over theta of the entries of C, harmonics all together, nonnegative) plus the
    diagonal D, times dom / om_lo^2 (the units of the data-slack matrix, which is divided by om_lo too)"""
    B = Bmaj + np.diag(D); return B[np.ix_(ix, ix)] * (dom / om_lo ** 2) * (1 + 1e-9)


def centre_id(path):
    """the sha256 of the centre file and its omega string: what a profile cache is bound to"""
    import hashlib, json
    return hashlib.sha256(open(path, "rb").read()).hexdigest(), str(json.load(open(path))["omega"])


def check_cache_id(prof, path):
    """refuse a cache made for another centre or another omega (a perturbed omega gives a different file, so a stale cache cannot meet it); returns the message of the refusal or None.  --mutate=nocheck skips it"""
    if MUT == "nocheck": return None
    if "sha" not in prof.files or "omega_str" not in prof.files: return "the cache has no centre id (made before the slack fix of F1/F3): rerun logprofile"
    sha, om = centre_id(path); a, b = str(prof["sha"]), str(prof["omega_str"])
    if a != sha: return f"the cache is for another centre file (sha256 {a[:12]}, this one {sha[:12]})"
    if b != om: return f"the cache is for another omega ({b}, this one {om})"
    return None


def cmd_logprofile(path):
    ms, mt = import_modules(); t0 = time.time(); rho, om, F, MF, JF = mt.load(path); ysum = np.abs(F["Y"]).sum(1); R0 = float(KW.get("abs", 0)); om_lo, om_hi, dom_prof = om_interval(mt, om, R0); patch_hypotheses(mt, ysum, om_lo); plain = KW.get("h2", "plain") == "plain"
    Js = [int(x) for x in KW.get("Js", "80").split(",")]; Ns = [int(x) for x in KW.get("Ns", "61,71,81,91,101,111,121").split(",")]; af = float(KW.get("af", 0.3)); n = mt.JE + 1; dom = R0; sha, omstr = centre_id(path)
    tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; Ssig = {sg: mt.sequences(F, MF, JF, rho, sg, n)[2 if plain else 0] for sg in mt.SIGMAS}
    Cn, D = mt.head_harmonics(F, mt.JM, mt.NUC); nb = mt.JM + 1
    cutM = mt.block_matrix(*mt.cut_matrix(Ssig, rho, mt.JM, mt.NUC), nb) + TRUNC * mt.block_matrix(*mt.cut_matrix(Ssig, rho, mt.JM, MF), nb); slk = slack_matrices(mt, sto, rho, nb, MUT)
    Bm = mt.block_matrix(*mt.entries(sto, rho, mt.JM), nb); slo_all = omega_matrix(Bm, D, np.arange(2 * nb), om_lo, dom) * om_lo if plain else np.zeros((2 * nb, 2 * nb)); slo_prof = omega_matrix(Bm, D, np.arange(2 * nb), om_lo, dom_prof) * om_lo if plain else slo_all
    Mdiff = cutM + slk + slo_prof; h = math.pi / mt.NTH; out = {}
    say(f"setup {time.time() - t0:.0f} s; slack norm {np.linalg.norm(slk, 2) / om_lo:.2e}, omega part {np.linalg.norm(slo_all, 2) / om_lo:.2e}")
    def prof(a0, a1, Jc, Jl):
        amin, amax, adot = min(a0, a1), max(a0, a1), (a1 - a0) / math.pi
        tails = tails_both(mt, tot, rho, om_lo, om_hi, amin, amax, adot, Jc); allow = mt.lipschitz_allow(Cn, D, om_lo, amin, amax, adot, h, Mdiff, Jc)
        m, mJ, _ = mt.profile_mu(Cn, D, om_lo, Jl, a0, a1, tails, allow, mt.NTH, Jc); return m, mJ, tails
    mu0, mu0J, _ = prof(0.0, 0.0, mt.JM, Js); out["mu0"] = mu0; say(f"a = 0: I0 = {mu0.sum() * h:.4f}  ({time.time() - t0:.0f} s)")
    for J in Js:
        mu1, _, t1 = prof(0.0, af, J + 1, []); out[f"mu1_{J}"] = mu1; out[f"mu0J_{J}"] = mu0J[J]; ok = bool(t1[2] and t1[1] < 0)
        ix = np.concatenate([np.arange(J + 1), nb + np.arange(J + 1)]); sd = slk[np.ix_(ix, ix)] / om_lo; so = slo_all[np.ix_(ix, ix)] / om_lo; out[f"slk_{J}"] = np.array([np.linalg.norm(sd + so, 2)])
        out[f"sl_{J}"] = sd; out[f"slo_{J}"] = so; nd = []
        for N in Ns:
            Bd = (mt.block_matrix(*mt.cut_matrix(Ssig, rho, J, N), J + 1) + TRUNC * mt.block_matrix(*mt.cut_matrix(Ssig, rho, J, MF), J + 1)) / om_lo; out[f"bd_{J}_{N}"] = Bd; nd.append([N, np.linalg.norm(Bd, 2)])
        out[f"nd_{J}"] = np.array(nd); out[f"ok_{J}"] = np.array([ok])
        say(f"J={J}: I1 = {mu1.sum() * h:.3f}, eps_th = {math.exp(-af * (J + 1) + mu1.sum() * h):.3e}, I0J = {mu0J[J].sum() * h:.3f}, tail sound {ok}  ({time.time() - t0:.0f} s)")
    out["meta"] = np.array([af, om, rho, mt.KAPPA, mt.Q, mt.NTH, float(KW.get("abs", 0)), float(KW.get("tailmult", 1))]); out["sha"] = np.array(sha); out["omega_str"] = np.array(omstr); out["h2"] = np.array(KW.get("h2", "plain")); out["h3"] = np.array(KW.get("h3", "extend")); out["h2env"] = np.array(KW.get("h2env", "flat"))
    np.savez(KW["out"], **out); return 0


def h2x_constants(rho, om, Fc, Yp, out_ext, ymaj_G, lim, JF, x, J, R, dom, row0, n, s_min=0.0):
    """the constants of Lemma H2x (proof/A_all_modes_cut.md, section 10.4) for the weight x and the first high power J: Yp the per-power sums of the centre's Y (zero beyond JF), out_ext the sums of c, W, Z, G with the proved extension,
    Fc = (F['Y'], F['G']) the stored harmonic arrays for the residual rows, ymaj_G the cancellation-free majorant of G per power (rounding 1e-10 of it).  Returns a dict: theta_hh, theta_low, s (the bound of
    sum_(j >= J) sum_mu |Y*_(j,mu) - Y_(j,mu)| x^j), the fixed point of the radius, and the residual parts"""
    jj = np.arange(n); w = x ** jj; Yx = float((Yp * w).sum()); cx = float((out_ext["c"] * w).sum()); Zx = float((out_ext["Z"] * w).sum()); Pq = np.convolve(Yp, Yp); k = np.arange(len(Pq)); intY2 = float((Pq * x ** (k + 1) / (k + 1)).sum()); intY = float((Yp * x ** (jj + 1) / (jj + 1)).sum())
    sl = x ** (J - 1) * R; s = s_min
    for _ in range(30):
        sb = s + sl; NY = Yx + sb; Cm = math.exp(rho / 4 * (intY2 + 2 * sb * intY + sb * sb * x)); eps_c = Cm * rho * x / 4 * 2 * NY * Cm * sb; Nc = cx + eps_c; NZ = Zx + (eps_c * NY + cx * sb) / (rho * x); qL = rho * x * NY ** 2 / (4 * (J + 2))
        if qL >= 1: return dict(ok=False, why=f"q_L {qL:.3f} >= 1")
        Sh = 1 / (1 - qL); keh = Sh * rho * x / (4 * (J + 1)) * 2 * NY * Nc; kel = Cm * rho * x / 4 * 2 * NY * Nc
        th_hh = (keh * NZ + Nc * (keh * NY + Nc) / (rho * x)) / (2 * J + 1); th_lo = (kel * NZ + Nc * (kel * NY + Nc) / (rho * x)) / (2 * J + 1)
        FY, FG = Fc; Fres = 0.0
        for j in range(J, lim + 1):
            miss = max(out_ext["G"][j] - float(np.abs(FG[j]).sum()), 0.0)                       # the harmonics beyond the stored ones and the rounding of the stored G: what the sums of mode_tail.sequences add to the stored sum
            Fres += x ** j * (float(np.abs(FY[j] - FG[j] / (2 * j + 1 + 1j * np.arange(-(FY.shape[1] // 2), FY.shape[1] // 2 + 1) * om)).sum()) + (1e-10 * ymaj_G[j] + miss) / (2 * j + 1) + 1e-15 * Yp[j])
        Ftail = float(sum(x ** j * (Yp[j] + out_ext["G"][j] / (2 * j + 1)) for j in range(lim + 1, JF + 1))) + float(sum(x ** j * out_ext["G"][j] / (2 * j + 1) for j in range(JF + 1, n)))
        Fw = dom / om * (Nc * NZ + Nc * Nc * NY / (rho * x)) / (2 * J + 1) * 4; F = (Fres + Ftail + Fw) * 1.001
        if th_hh >= 1: return dict(ok=False, why=f"theta_hh {th_hh:.3f} >= 1", th_hh=th_hh)
        s2 = max((th_lo * sl + F) / (1 - th_hh) * 1.001, s_min)
        if abs(s2 - s) < 1e-6 * s2: s = s2; break
        s = s2
    return dict(ok=True, x=x, J=J, th_hh=th_hh, th_low=th_lo, s=s, sl=sl, Fres=Fres, Ftail=Ftail, Fw=Fw, NY=NY, Nc=Nc, NZ=NZ, qL=qL, Cm=Cm, Jstar=(math.log(s / R) / math.log(x) if x > 1 else float("inf")))


def cmd_h2x(path):
    """Lemma H2x: the power-weighted bound of the true solution against the centre at high powers (proof/A_all_modes_cut.md, section 10.4).  For every weight x of --xs and first high power J of --Js prints the contraction constants
    of the map Theta (rows >= J of T(Y) = A(c B(c Y)) for the low part fixed) in the norm sum |f_(j,mu)| x^j, the radius s of the weighted ball and J* = ln(s / R) / ln x, the power from which the envelope s x^-j is below the
    certificate's R (--abs).  Exit 0 when some pair has theta_hh < 1 at the weight x and at weight 1 and x above e^(a_f), --af (default 0.2): the profile's weights e^(a j) must be summable against s x^-j.  --mutate=nogain drops the factor 1/(2J + 1) of theta (the check must fail)"""
    ms, mt = import_modules(); rho, om, F, MF, JF = mt.load(path); n = mt.JE + 1; lim = JF - 2; R = float(KW["abs"]); xs = [float(v) for v in KW.get("xs", "1.23,1.24,1.25").split(",")]; Js = [int(v) for v in KW.get("Js", "110,120,130,140,150").split(",")]
    tot, Ym, out = mt.sequences(F, MF, JF, rho, 0.0, n); ext = extend_tail(out, rho, lim, JF, n, mt.INF); Yp = ext["Y"]; row0 = float(np.abs(F["Y"][0]).sum()); best = None; rows = []
    for x in xs:
        for J in Js:
            r = h2x_constants(rho, om, (F["Y"], F["G"]), Yp, ext, Ym["G"], lim, JF, x, J, R, R, row0, n); r1 = h2x_constants(rho, om, (F["Y"], F["G"]), Yp, ext, Ym["G"], lim, JF, 1.0, J, R, R, row0, n, s_min=r.get("s", 0.0))      # the plain ball has the radius of the weighted one
            if MUT == "nogain" and r.get("ok"): r["th_hh"] = r["th_hh"] * (2 * J + 1)
            good = r.get("ok") and r1.get("ok") and r["th_hh"] < 1 and r1["th_hh"] < 1 and not (MUT == "nogain") and x > math.exp(float(KW.get("af", 0.2)))
            say(f"x {x:.3f} J {J}: " + (f"theta_hh {r['th_hh']:.4f} (x = 1: {r1.get('th_hh', float('nan')):.4f}) theta_low {r['th_low']:.3g}  s {r['s']:.3e} (low part {r['th_low'] * r['sl']:.2e}, residual {r['Fres']:.2e} + {r['Ftail']:.2e})  J* {r['Jstar']:.1f}" if r.get("ok") else f"refused: {r.get('why')}") + ("" if good else "   (not usable)"))
            if good: r["th1"] = r1["th_hh"]; rows.append(r)
            if good and (best is None or r["Jstar"] < best["Jstar"]): best = r
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["x", "J", "theta_hh", "theta_hh_x1", "theta_low", "s", "Jstar", "low_part", "residual_rows", "tail_part"])
            for r in rows: w.writerow([f"{r['x']:.3f}", r["J"], f"{r['th_hh']:.6f}", f"{r['th1']:.6f}", f"{r['th_low']:.4e}", f"{r['s']:.4e}", f"{r['Jstar']:.2f}", f"{r['th_low'] * r['sl']:.4e}", f"{r['Fres']:.4e}", f"{r['Ftail']:.4e}"])
    ok = best is not None
    if ok: say(f"best: x {best['x']}, J {best['J']}: sum over j >= J of |Y* - Y|_j x^j <= {best['s']:.3e}, so the per-power sum is at most min(R, s x^-j), below R from the power {best['Jstar']:.1f}: --h2env={max(best['Jstar'], best['J']):.1f}:1:{math.log(best['x']):.4f}")
    say(("PASS" if ok else "FAIL") + " h2x" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def h1_constants(S, rho, n):
    """the constants of section 12 (H1): gamma with ||C(theta) y|| <= gamma ||D^(1/2) y|| for every theta, from the sequences S (Y, c, W, G: sums of moduli per power, with the slack) by Young's inequality: the entries of the three blocks are
    h <- h: b00_m = (rho/2)(G * Y)_(m-1) (m = j - j' >= 1); h <- k: c_(j-j') s_j' with s_j' = D_k^(1/2) / sqrt(rho); k <- h: s_j (c_m + (rho/2)(W * Y)_(m-1)), m = j + 1 - j' >= 0, and s_j <= sqrt(2 D_h(j') / rho) sqrt(max(m, 1))"""
    Y, c, W, G = S["Y"][:n], S["c"][:n], S["W"][:n], S["G"][:n]; GY = np.convolve(G, Y)[:n]; WY = np.convolve(W, Y)[:n]; b00 = rho / 2 * GY.sum(); b01 = c.sum() / math.sqrt(rho)
    beta = np.zeros(n); beta[0] = c[0]; beta[1:] = c[1:] + rho / 2 * WY[:n - 1]; b10 = math.sqrt(2 / rho) * float((np.sqrt(np.maximum(np.arange(n), 1)) * beta).sum()); return (b00 + b01 + b10) * 1.001, b00, b01, b10


def cmd_h1const(path):
    """the hypotheses of Pazy's Theorem 5.6.1 (Tanabe and Sobolevskii) for the system y' = (C(theta) - D) y / omega on l^2 (proof/A_all_modes_cut.md, section 12): gamma, the bound of C(theta) relative to D^(1/2) over the centre's sums plus the slack
    (sigma = 0); the same at sigma = --sigma (0.05) with the factor sup (1 + |nu|) e^(-sigma |nu|) that bounds sum |nu| gamma_nu (the Hoelder constant); the relative bound epsilon and K of ||C y|| <= epsilon ||D y|| + K ||y||.  The check: the
    largest singular value of C(theta) D^(-1/2) on the exact block (layers 0..JM, harmonics to NUc, 64 values of theta) must be at most gamma.  --mutate=h1small takes gamma times 0.05 (below the measured value: the check must fail)"""
    ms, mt = import_modules(); rho, om, F, MF, JF = mt.load(path); om_lo = om_interval(mt, om, float(KW.get("abs", 0)))[0]; patch_hypotheses(mt, np.abs(F["Y"]).sum(1), om_lo); n = mt.JE + 1; tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]
    g, b00, b01, b10 = h1_constants(tot, rho, n); sg = float(KW.get("sigma", 0.05)); gs = h1_constants(mt.sequences(F, MF, JF, rho, sg, n)[2], rho, n)[0]; fac = max((1 + k) * math.exp(-sg * k) for k in range(0, 400)); Cn, D = mt.head_harmonics(F, mt.JM, mt.NUC)
    nus = np.arange(-(Cn.shape[0] // 2), Cn.shape[0] // 2 + 1); Dm = D ** -0.5; best = 0.0
    for k in range(64):
        th = (k + 0.5) * math.pi / 64; Cth = np.tensordot(np.exp(1j * nus * th), Cn, axes=(0, 0)); best = max(best, float(np.linalg.norm(Cth * Dm[None, :], 2)))
    gg = g * (0.05 if MUT == "h1small" else 1.0); eps = 0.01; say(f"gamma (all theta, sigma 0, with the slack) {g:.4f}: h <- h {b00:.3f}, h <- k {b01:.3f}, k <- h {b10:.3f}; at sigma {sg}: {gs:.4f}, so sum |nu| gamma_nu <= {gs * fac:.3f}; relative bound: ||C y|| <= {eps} ||D y|| + {g * g / (4 * eps):.3g} ||y||")
    say(f"measured largest singular value of C(theta) D^(-1/2) on the exact block (J {mt.JM}, |nu| <= {mt.NUC}, 64 values of theta): {best:.4f} (gamma {gg:.4f})")
    if "csv" in KW:
        new = not os.path.exists(KW["csv"])
        with open(KW["csv"], "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new: w.writerow(["gamma", "gamma_hh", "gamma_hk", "gamma_kh", "gamma_sigma", "sigma", "holder", "measured"])
            w.writerow([f"{g:.6f}", f"{b00:.6f}", f"{b01:.6f}", f"{b10:.6f}", f"{gs:.6f}", sg, f"{gs * fac:.6f}", f"{best:.6f}"])
    ok = best <= gg; say(("PASS" if ok else "FAIL") + " h1const" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_h2xcheck(path):
    """a planted truth for Lemma H2x (proof/A_all_modes_cut.md, section 10.4): the rows >= J of the true solution are the fixed point of Theta (the low rows fixed at the centre's), found here by iterating the map Y = A(c B(c Y)) in float64
    (rows of harmonics as FFTs, the Volterra equation of c by its recursion in the power, harmonics to the stored 215) from the centre.  The weighted norm sum_(j >= J) sum_mu |Y - Ybar|_(j,mu) x^j of the fixed point must be at or below the lemma's
    s (printed by `h2x`, recomputed here for --x, --J), and the plain norm at or below r_t.  The truncation at the power --Jmax and the harmonics 215 and the float64 noise make this evidence, not a proof.
    --mutate=shrink divides the lemma's s by 1e3 (the check must fail)"""
    ms, mt = import_modules(); rho, om, F, MF, JF = mt.load(path); x = float(KW.get("x", 1.25)); J = int(KW.get("J", 110)); Jm = int(KW.get("Jmax", 240)); R = float(KW["abs"]); n = mt.JE + 1; lim = JF - 2
    tot, Ym, out = mt.sequences(F, MF, JF, rho, 0.0, n); ext = extend_tail(out, rho, lim, JF, n, mt.INF); row0 = float(np.abs(F["Y"][0]).sum()); c = h2x_constants(rho, om, (F["Y"], F["G"]), ext["Y"], ext, Ym["G"], lim, JF, x, J, R, R, row0, n); s_lem = c["s"] / (1e3 if MUT == "shrink" else 1.0)
    M = MF; NF = 1; 
    while NF < 4 * M + 2: NF *= 2
    mu = np.arange(-M, M + 1); Yc = np.zeros((Jm + 1, 2 * M + 1), complex); Yc[:min(JF, Jm) + 1] = F["Y"][:min(JF, Jm) + 1, :2 * M + 1] if F["Y"].shape[1] == 2 * M + 1 else 0
    fft = lambda a: np.fft.fft(a, n=NF, axis=1); crop = lambda a: np.fft.ifft(a, axis=1)[:, M:M + 2 * M + 1]
    def mul(ah, bh):
        oh = np.empty_like(ah)
        for j in range(Jm + 1): oh[j] = (ah[:j + 1] * bh[j::-1]).sum(0)
        return crop(oh)
    def T(Y):
        Yh = fft(Y); E = 0.5 * mul(Yh, Yh); Eh = fft(E); ch = np.zeros((Jm + 1, NF), complex); cc = np.zeros((Jm + 1, 2 * M + 1), complex); cc[0, M] = 1.0; ch[0] = fft(cc[:1])[0]
        for j in range(1, Jm + 1):
            acc = (Eh[:j] * ch[j - 1::-1][:j]).sum(0); cc[j] = crop(acc[None, :])[0] * (rho / (2 * j)); ch[j] = fft(cc[j:j + 1])[0]
        W = mul(ch, Yh); Z = np.zeros_like(W); jj = np.arange(Jm)[:, None]; Z[:-1] = W[1:] * (2 * (jj + 1) / (2 * (jj + 1) + 1j * mu[None, :] * om)) / rho; G = mul(ch, fft(Z)); jj = np.arange(Jm + 1)[:, None]; return G / (2 * jj + 1 + 1j * mu[None, :] * om)
    Y = Yc.copy(); t0 = time.time()
    for it in range(80):
        Tn = T(Y); Yn = Yc.copy(); Yn[J:] = Tn[J:]; d = float(np.abs(Yn[J:] - Y[J:]).sum()); Y = Yn
        if it % 5 == 0: say(f"  iteration {it}: change {d:.3e}  ({time.time() - t0:.0f} s)")
        if d < 1e-12 * max(float(np.abs(Y[J:]).sum()), 1e-300) or d < 1e-40: break
    dh = np.abs(Y[J:] - Yc[J:]).sum(1); w = x ** np.arange(J, Jm + 1); wn = float((dh * w).sum()); pn = float(dh.sum()); last = float(dh[-1] * w[-1]) / max(float((dh * w).max()), 1e-300)
    say(f"fixed point of Theta from the centre: weighted norm sum_(j >= {J}) |Y - Ybar| x^j = {wn:.3e} (x = {x}), plain {pn:.3e}; the lemma's s = {s_lem:.3e}, r_t = {R:.3e}; the last row's share {last:.1e}; per power j x^j: " + ", ".join(f"{j}: {dh[j - J]:.2e}" for j in (110, 130, 131, 150, 175, 200) if j <= Jm))
    ok = wn <= s_lem and pn <= R; say(("PASS" if ok else "FAIL") + " h2xcheck" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_run(path, cache):
    ms, mt = import_modules(); F = ms.fld(path); prof = np.load(cache); bad = check_cache_id(prof, path)
    if bad: say("REFUSED: " + bad); return 1
    om = F["om"]; r = math.exp(-0.1 * math.pi / om); Nmax = int(KW.get("Nmax", 121))
    have = sorted(int(k[4:]) for k in prof.files if k.startswith("mu1_")); Js = [int(x) for x in KW["Js"].split(",")] if "Js" in KW else have
    Ns = [int(x) for x in KW.get("Ns", "81,91,101,111,121").split(",")]; K = int(KW.get("K", 400)); t0 = time.time(); Jmax = max(Js)
    Cm, Dm, s = head_matrices(ms, F, Jmax, Nmax); say(f"matrices J={Jmax}, |nu| <= {Nmax}: {time.time() - t0:.0f} s; circle r = {r:.6f}"); rows = []
    for J in Js:
        for d in criterion(ms, F, Cm, Dm, Jmax, Nmax, J, prof, r, K=K, Ns=Ns):
            rows.append(d)
        d = rows[-1]; say(f"J={J}: outside {d['sd']}  a_D {d['aD']:.1e} a_dat {d['adat']:.1e} a_om {d['aom']:.1e} |R|sup {d['Rnorm']:.2e} (factors {d['Rfactors']:.1e}, K0 {d['K0']})  a1 {d['a1']:.2e}  eps_th {d['eps_th']:.2e}  b {d['b']:.1f}  intF {d['intF']:.2e}  " +
                          "  ".join(f"N={x['N']}: {x['lhs']:.2e}" for x in rows if x['J'] == J) + f"  ({time.time() - t0:.0f} s)")
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as f:
            w = csv.writer(f)
            if new: w.writerow(["label"] + list(rows[0].keys()))
            for d in rows: w.writerow([KW.get("label", "")] + [(f"{v:.6e}" if isinstance(v, float) else v) for v in d.values()])
    return 0


def cmd_plant(path):
    """(c) the planted change of mode_margin_check.py: the smallest change of the quotient (by the three closed-form modes) that puts a multiplier on the circle, planted into the whole head.
    At 0.5 times it the count stays, at +-1.5 times it moves; the criterion's bound of sup |R E| must be >= 1 where the count moves (refused) and >= the true sup |R E|"""
    from scipy.linalg import qr
    ms, mt = import_modules(); F = ms.fld(path); om = F["om"]; r = math.exp(-0.1 * math.pi / om); J = int(KW.get("J", 80)); N = int(KW.get("N", 60)); K = int(KW.get("K", 400))
    C, D, s = head_matrices(ms, F, J, N); M, _ = monodromy(A_of(C, D, om), K); Rm, share = ms.sel_vectors(F, J, s); Q = qr(Rm)[0][:, 3:]; Mq = Q.conj().T @ M @ Q; I = np.eye(len(Mq))
    f = lambda t: np.linalg.svd(r * np.exp(1j * t) * I - Mq, compute_uv=False)[-1]; ts = np.linspace(0, 2 * np.pi, 361); t = ts[int(np.argmin([f(x) for x in ts]))]
    for step in (2e-3, 2e-4, 2e-5):
        g = t + np.linspace(-10, 10, 21) * step; t = g[int(np.argmin([f(x) for x in g]))]
    U, S, V = np.linalg.svd(r * np.exp(1j * t) * I - Mq); E0 = Q @ (S[-1] * np.outer(U[:, -1], V[-1])) @ Q.conj().T; sig = S[-1]
    say(f"J={J}, |nu| <= {N}: smallest change of the quotient that reaches the circle {sig:.3e} (mode_margin_check's weights T = 1: 5.4e-11 on the scaled circle, here the circle is {r:.4f})")
    R = Resolvent(M, r); count = lambda X: int((np.abs(np.linalg.eigvals(X)) > r).sum()); ok = True; zs = r * np.exp(2j * np.pi * np.arange(48) / 48)
    for fac in (0.5, 1.0, 1.5, -1.5):
        X = M + fac * E0; c = count(X); b = abs(fac) * float(np.sqrt((R.apply(E0) ** 2).sum())); tr = max(np.linalg.norm(np.linalg.solve(z * np.eye(len(M)) - M, fac * E0), 2) for z in zs); moved = c != count(M)
        refused = b >= 1.0; good = refused or not moved; good &= b >= tr * 0.999
        if abs(fac) >= 1.0: good &= refused
        ok &= good; say(f"  planted {fac:+.1f} x the change: multipliers outside {c} (unplanted {count(M)}), true sup|R E| >= {tr:.2e}, bound {b:.2e}: {'refused' if refused else 'accepted'}  {'ok' if good else 'FAIL'}")
    say(("PASS" if ok else "FAIL") + " plant" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def old_bounds(csvpath, centre, J):
    """the old note's bounds at head J (N = inf, a_f 0.3, B 0.4, kappa 1e-4, Q 0.7) from data/mode_tail.csv: eps_th, eps_ht, eps_hh2"""
    for row in csv.DictReader(open(csvpath)):
        if row["centre"] == centre and int(row["J"]) == J and row["N"] == "inf" and float(row["af"]) == 0.3 and float(row["q"]) == 0.7 and float(row["kappa"]) == 1e-4:
            return float(row["eps_th"]), float(row["eps_ht"]), float(row["eps_hh2"])
    return None


def cmd_blocks(path, cache):
    """(b) the real system: the monodromy of the head J = 120 against the heads J0, the measured blocks E_hh, E_ht, E_th of E = M_120 - (M_J0 + 0) and sup_z |R E_hh|, with the new bounds
    (plain: |E_hh| and |E_ht| themselves; with the resolvent: |R E_hh|) and the old ones of data/mode_tail.csv.  Exit 1 if a bound is below a measured value or the new one is not below the old"""
    ms, mt = import_modules(); F = ms.fld(path); prof = np.load(cache); bad = check_cache_id(prof, path)
    if bad: say("REFUSED: " + bad); return 1
    om = F["om"]; r = math.exp(-0.1 * math.pi / om); Jf = int(KW.get("J", 120)); K = int(KW.get("K", 400)); J0s = [int(x) for x in KW.get("J0s", "40,48,56,64").split(",")]
    t0 = time.time(); Cf, Df, sf = head_matrices(ms, F, Jf, 121); Mf, Pfull = monodromy(A_of(Cf, Df, om), K); Phi_k = [np.eye(2 * (Jf + 1), dtype=complex)]
    for k in range(K): Phi_k.append(Pfull[k] @ Phi_k[-1])
    nf = Jf + 1; say(f"the J = {Jf} system, |M| = {np.linalg.norm(Mf, 2):.4f} ({time.time() - t0:.0f} s); circle {r:.5f}")
    ok = True; rows = []; zs = r * np.exp(2j * np.pi * np.arange(24) / 24); floor = float(KW.get("floor", 3e-3))      # sup |R E_hh| below the floor is the float64 noise of the difference of two monodromies times |R| (a plateau at 1.3e-3 for J0 = 64 to 80)
    say("  J0 | measured |E_hh| |E_ht| |E_th| | new plain bound (E_hh, E_ht) | old eps_hh2, eps_ht | new eps_th (old) | sup|R E_hh| measured, bound")
    for J0 in J0s:
        ix = np.concatenate([np.arange(J0 + 1), nf + np.arange(J0 + 1)]); t = np.setdiff1d(np.arange(2 * nf), ix); C0, D0, M0, P0 = head_data(ms, F, Cf, Df, Jf, 121, J0, 121, K)
        E = Mf.copy(); E[np.ix_(ix, ix)] -= M0; Ehh = E[np.ix_(ix, ix)]; Eht = E[np.ix_(ix, t)]; Eth = E[np.ix_(t, ix)]; nrm = lambda X: float(np.linalg.norm(X, 2))
        pj = profile_of(prof, J0, [121]); b = math.sqrt(2 * (J0 + 1) / F["rho"]) / om; pl = core(C0, D0, om, b, J0, M0, P0, pj, r, K, [121], plain=True)[0][0]
        Psi = np.eye(len(D0), dtype=complex); Eid = np.zeros((len(D0), len(D0)), complex); hh = math.pi / K; kJ0 = J0 + 1 + J0                      # Lemma 2: E_hh = b int g rho_h ds, trapezoid in s on the 400 nodes
        for k in range(K, -1, -1):
            g = Psi[:, kJ0]; rho_h = Phi_k[k][J0 + 1, ix]; Eid += (0.5 if k in (0, K) else 1.0) * hh * np.outer(g, rho_h)
            if k > 0: Psi = Psi @ P0[k - 1]
        Eid *= b * (0.0 if MUT == "nosuper" else 1.0); idrel = nrm(Eid - Ehh) / nrm(Ehh) if nrm(Ehh) > 0 else 0.0
        o, R = core(C0, D0, om, b, J0, M0, P0, pj, r, K, [121]); o = o[0]; sup = max(nrm(np.linalg.solve(z * np.eye(len(D0)) - M0, Ehh)) for z in zs); old = old_bounds(KW["old"], os.path.basename(path), J0)
        sh = 1e-7 if MUT == "shrink" else 1.0; plb = pl["a1"] * sh; eth = pl["eps_th"] * sh; a1r = o["a1"] * sh
        good = (idrel < 0.1 or nrm(Ehh) < 1e-10) and plb >= max(nrm(Ehh), nrm(Eht)) and eth >= nrm(Eth) and (a1r >= sup or sup < floor) and (old is None or plb < old[2])
        ok &= good; rows.append(dict(J0=J0, identity_rel_err=idrel, E_hh=nrm(Ehh), E_ht=nrm(Eht), E_th=nrm(Eth), new_plain=plb, old_eps_hh2=old[2] if old else "", old_eps_ht=old[1] if old else "", new_eps_th=eth, old_eps_th=old[0] if old else "", sup_R_Ehh=sup, new_R_bound=a1r, ok=good))
        ob = f"{old[2]:.2e} {old[1]:.2e}" if old else "-"; oe = f"({old[0]:.2e})" if old else ""
        say(f"  {J0:3d} | {nrm(Ehh):.2e} (b int g rho_h: {idrel:.1e} off) {nrm(Eht):.2e} {nrm(Eth):.2e} | {plb:.2e} (x{plb / max(nrm(Ehh), 1e-300):.0f}) | {ob} | {eth:.2e} {oe} | {sup:.2e}{'(noise)' if sup < floor else ''}, {a1r:.2e}  {'ok' if good else 'FAIL'}  ({time.time() - t0:.0f} s)")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as f:
            w = csv.writer(f); w.writerow(list(rows[0].keys()))
            for d in rows: w.writerow([(f"{v:.6e}" if isinstance(v, float) else v) for v in d.values()])
    say(("PASS" if ok else "FAIL") + " blocks" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_cost(path):
    """step 5: the cost of one theta step of the head's monodromy in python-flint at --prec bits (default 128) at head --J and harmonics --N: a Taylor step of order --m with step h = pi / --steps,
    P_(p+1) = (1/(p+1)) sum_l A_l P_(p-l), A_l the l-th Taylor coefficient of A at the step's start; the step is run once and timed (assembly of the A_l, the matrix products), and the total over
    the steps and --threads is extrapolated.  The head's size and the memory of one step are printed"""
    from flint import acb, acb_mat, ctx
    ms, mt = import_modules(); F = ms.fld(path); om = F["om"]; J = int(KW.get("J", 80)); N = int(KW.get("N", 101)); m = int(KW.get("m", 36)); steps_ = int(KW.get("steps", 256)); thr = int(KW.get("threads", 12)); ctx.prec = int(KW.get("prec", 128))
    C, D, s = head_matrices(ms, F, J, N); n = len(D); nus = np.arange(-N, N + 1); h = math.pi / steps_; t0 = time.time()
    to = lambda X: acb_mat(n, n, [acb(float(z.real), float(z.imag)) for z in X.ravel()]); Cs = [to(C[i]) for i in range(len(nus))]; tconv = time.time() - t0; om_a = acb(om)
    Dm = acb_mat(n, n, [acb(float(D[i // n])) if i // n == i % n else acb(0) for i in range(n * n)]); t1 = time.time(); th = acb(0.3); I = acb(0, 1)
    ph = [(I * int(nu) * th).exp() for nu in nus]; Al = []
    for l in range(m + 1):
        A = None
        for i, nu in enumerate(nus):
            c = ph[i] * (I * int(nu)) ** l / math.factorial(l) * (acb(h) ** (l + 1)) / om_a; T = Cs[i] * c; A = T if A is None else A + T
        if l == 0: A = A - Dm * (acb(h) / om_a)
        Al.append(A)
    tasm = time.time() - t1; t2 = time.time(); Pm = [acb_mat(n, n, [acb(1) if i // n == i % n else acb(0) for i in range(n * n)])]
    for p in range(m):
        S = None
        for l in range(p + 1):
            T = Al[l] * Pm[p - l]; S = T if S is None else S + T
        Pm.append(S * (acb(1) / (p + 1)))
    tmm = time.time() - t2; Phi = Pm[0]
    for p in range(1, m + 1): Phi = Phi + Pm[p]
    mf = int(KW.get("mfull", 36)); unit = tmm / (m * (m + 1) / 2); per = tasm / (m + 1); step_full = per * (mf + 1) + unit * mf * (mf + 1) / 2; tot = step_full * steps_ / thr
    say(f"head J = {J}: {n} x {n} matrices, |nu| <= {N} ({len(nus)} harmonic matrices), {ctx.prec} bits; conversion of the data to acb {tconv:.0f} s")
    say(f"one step measured at order {m} (h = pi/{steps_}): assembly of A_0..A_{m} {tasm:.1f} s ({per:.2f} s per order), {m * (m + 1) // 2} products {tmm:.1f} s ({unit:.3f} s each)")
    say(f"at order {mf}: {step_full:.0f} s a step ({per * (mf + 1):.0f} assembly, {unit * mf * (mf + 1) / 2:.0f} products); {steps_} steps on {thr} threads: {tot / 3600:.1f} h; {(mf + 1) * 2 * n * n * 32 / 1e9:.2f} GB for the A_l and P_p of one step")
    say(f"|Phi| entries finite: {bool(np.isfinite(float(abs(Phi[0, 0]))))}")
    if "out" in KW:
        new = not os.path.exists(KW["out"])
        with open(KW["out"], "a", newline="") as f:
            w = csv.writer(f)
            if new: w.writerow(["J", "N", "n", "prec", "m_measured", "m_full", "steps", "assembly_s", "products_s", "per_product_s", "step_full_s", "threads", "total_h"])
            w.writerow([J, N, n, ctx.prec, m, mf, steps_, f"{tasm:.2f}", f"{tmm:.2f}", f"{unit:.4f}", f"{step_full:.0f}", thr, f"{tot / 3600:.2f}"])
    return 0


def cmd_check(path):
    """the structure the bound rests on, against mode_second.lam_nu (written from the equations): in the system of layers 0..J+1 the head rows (layers <= J) take from layer J+1 only the entry k_J <- h_(J+1),
    it has no theta dependence, and its value in the scaled coordinates is s_J (b = s_J / omega).  Also: no entry takes from a higher layer except k_j <- h_(j+1)"""
    ms, mt = import_modules(); F = ms.fld(path); rho = F["rho"]; ok = True
    for J in (12, 30):
        N = 121; Lam = ms.lam_nu(F, J + 1, N); n = J + 2; tot = np.abs(Lam).sum(-1); mid = N; down = tot[1, 0, J, J + 1]; s = math.sqrt(2 * (J + 1) / rho) * (1.1 if MUT == "wrongb" else 1.0)
        tail_col = np.abs(Lam[:, :, :J + 1, J + 1, :]).sum(-1); other = float(tail_col.sum() - down)                # every head row, column layer J + 1, both types, all harmonics
        scaled = abs(Lam[1, 0, J, J + 1, mid]) / math.sqrt(2 * (J + 1) / rho); nonzero0 = float(np.abs(np.delete(Lam[1, 0, J, J + 1], mid)).sum())
        above = 0.0
        for j in range(n):
            for jp in range(j + 1, n):
                if not (jp == j + 1): above += tot[:, :, j, jp].sum()
                else: above += tot[0, 0, j, jp] + tot[0, 1, j, jp] + tot[1, 1, j, jp]
        good = abs(scaled - s) < 1e-9 * s and other < 1e-9 * down and nonzero0 < 1e-9 * down and above < 1e-9 * down
        ok &= good; say(f"J = {J}: entry k_J <- h_(J+1): scaled value {scaled:.9f}, s_J {math.sqrt(2 * (J + 1) / rho):.9f}; other harmonics {nonzero0:.1e}; the rest of column J+1 in the head rows {other:.1e}; entries up from a lower layer except k_j <- h_(j+1): {above:.1e}  {'ok' if good else 'FAIL'}")
    say(("PASS" if ok else "FAIL") + " check" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_merge(out, ins):
    """solver/inner_conv/data/mode_cut.csv is written by this command from the RUN.csv files of `run` (labels sol2_new, sol1_test, ...), sorted by label, J, N"""
    rows = []; head = None
    for f in ins:
        r = list(csv.reader(open(f)))
        if r: head = head or r[0]; rows += r[1:]
    for x in rows: x[0] = {"sol1_test": "sol1_kappa1e-10", "sol1_test_k14": "sol1_kappa1e-14", "sol2_new": "sol2_cert_q0.8_af0.2", "K200": "sol2_cert_K200", "K600": "sol2_cert_K600"}.get(x[0], x[0])      # the runs were labelled before the hypotheses were named
    seen = set(); rows = [x for x in rows if not ((x[0], x[1], x[2]) in seen or seen.add((x[0], x[1], x[2])))]       # the same (label, J, N) from two runs: the first
    rows.sort(key=lambda x: (x[0], int(x[1]), int(x[2]))); w = csv.writer(open(out, "w", newline=""), lineterminator="\n"); w.writerow(head); w.writerows(rows); return 0


def cmd_rescheck(path):
    """Lemma 4 against sampling: the bounds of sup_z |R(z) x| for columns x of Psi(s) (the top 8 layers and 12 lower ones, at five nodes) and the bound of |R| must be at least the maximum over 96 values of z
    on the circle (exact solves) and within a factor 3 of it where that maximum exceeds 1e-8.  --mutate=halve halves the bounds (exit 1)"""
    ms, mt = import_modules(); F = ms.fld(path); om = F["om"]; r = math.exp(-0.1 * math.pi / om); J = int(KW.get("J", 80)); K = int(KW.get("K", 400)); Nh = int(KW.get("N", 121))
    C, D, s = head_matrices(ms, F, J, Nh); M, P = monodromy(A_of(C, D, om), K); R = Resolvent(M, r); n = len(D); nh = J + 1; zs = r * np.exp(2j * np.pi * (np.arange(96) + 0.5) / 96)
    sh = 0.5 if MUT == "halve" else 1.0; cols = np.concatenate([np.arange(nh - 8, nh), nh + np.arange(nh - 8, nh), np.linspace(0, nh - 9, 12).astype(int)]); Ls = [np.linalg.inv(z * np.eye(n) - M) for z in zs]
    ok = True; worst = 0.0; low = 1e9
    for k in (K - 1, K - 2, K - 10, K - 40, K // 2):
        Psi = np.eye(n, dtype=complex)
        for kk in range(K - 1, k, -1): Psi = Psi @ P[kk]
        X = Psi[:, cols]; b = sh * R.apply(X); t = np.max([np.linalg.norm(Li @ X, axis=0) for Li in Ls], axis=0); sig = t > 1e-8
        good = bool(np.all(b >= t * 0.999)) and (not sig.any() or bool(np.all(b[sig] <= 3 * t[sig]))); ok &= good; worst = max(worst, float((b[sig] / t[sig]).max()) if sig.any() else 0.0); low = min(low, float((b / t).min()))
        say(f"  node {k}: {sig.sum()} columns above 1e-8, bound / sampled from {(b / t).min():.2f} to {(b[sig] / t[sig]).max() if sig.any() else 0:.2f}  {'ok' if good else 'FAIL'}")
    tn = max(np.linalg.norm(Li, 2) for Li in Ls[::6]); bn = sh * R.norm_bound(); good = bn >= 0.999 * tn and bn <= 3 * tn; ok &= good
    say(f"  |R|: bound {bn:.3e}, sampled (16 of 96 values of z) {tn:.3e}  {'ok' if good else 'FAIL'}"); say(("PASS" if ok else "FAIL") + " rescheck" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def main():
    if not ARGS: print(__doc__); return 2
    c = ARGS[0]
    if c == "logprofile": return cmd_logprofile(ARGS[1])
    if c == "run": return cmd_run(ARGS[1], ARGS[2])
    if c == "h2x": return cmd_h2x(ARGS[1])
    if c == "h1const": return cmd_h1const(ARGS[1])
    if c == "h2xcheck": return cmd_h2xcheck(ARGS[1])
    if c == "selftest": return cmd_selftest()
    if c == "plant": return cmd_plant(ARGS[1])
    if c == "blocks": return cmd_blocks(ARGS[1], ARGS[2])
    if c == "cost": return cmd_cost(ARGS[1])
    if c == "check": return cmd_check(ARGS[1])
    if c == "rescheck": return cmd_rescheck(ARGS[1])
    if c == "merge": return cmd_merge(ARGS[1], ARGS[2:])
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
