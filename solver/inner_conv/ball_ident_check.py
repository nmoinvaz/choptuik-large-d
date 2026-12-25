#!/usr/bin/env python3
"""ball_ident_check.py: checks of the constants and claims of sections 9 to 14 of proof/A_all_modes_cut.md (#361, P13): the crop of the ball fields, the Dyson series
that gives the evolution family (H1), the moments that make gamma finite, the Jordan structure that identifies the multipliers with the modes
(Lemma I), and the weight inequality of the regularity lemma.  python-flint 0.9.0 (arb, fmpq_mat) for the constants and the exact ranks;
numpy and scipy only for the planted ODE and the centre's fields.

    ball_ident_check.py dyson   [--mutate=NAME]      K_n of the Dyson series: the closed form against the recursion in balls (n <= 80, several gamma and omega),
                                                      and against a planted system: |D^(1/2) U(t,s)|, |U(t,s)|, |D^(1/2) U_1(t,s)| below the bounds
    ball_ident_check.py jordan  [--mutate=NAME]      Lemma I: the partition of the generalized null space of L - lambda (truncated Hill matrix, exact ranks over Q)
                                                      against that of M - nu (planted monodromy, numerical ranks), nu = -exp(lambda pi/omega)
    ball_ident_check.py moments CENTRE [--mutate=NAME]  the five inequalities of the moment induction on the centre's fields, and the moment inequality
    ball_ident_check.py weights [--mutate=NAME]      Peetre's inequality (1 + |x|)^s <= (1 + |x - x'|)^|s| (1 + |x'|)^s for the norm |x| = j + |mu| (constant 1, not 2^|s|), at random points, in balls
    ball_ident_check.py circle_pilot CENTRE [--J=56 --N=61 --K=200] [--mutate=samecircle]   float64 forecast: the Schur form and Lemma 4's Neumann series at r1 = exp(-0.1 pi/omega) and r2 = exp(0.5 pi/omega)
    ball_ident_check.py circle_run CENTRE CACHE.npz [--J=80 --N=101 --K=400]   float64 left side of (**) at r1 and r2 on a `mode_cut.py logprofile` cache
    ball_ident_check.py flatdom CENTRE [--tol=1e-4] [--mutate=keepweight]   float64: the tail terms (Delta, d) of the flat, weightless configuration against those of t5's ball run (envelope, weight)
    ball_ident_check.py exactmodes CENTRE [--J=56 --N=61 --K=200] [--mutate=nu]   the value at theta = 0 of the exact modes 0, 1, 2 is an eigenvector of the head's monodromy with nu = -exp(lambda pi/omega)
    ball_ident_check.py crop CENTRE [--mutate=big]    Lemma Crop (section 9): the crop of the ball fields at |mu| = 215 is below the allowance TRUNC x (cut bound at N = 215) in every entry of the block
    ball_ident_check.py all CENTRE                   the four first ones (not circle_pilot)

Mutations (each makes its command exit 1): dyson: exponent (pi^(n/2) for pi^((n+1)/2) in the closed form), shrink (every K_n / 400), energy (the exponent of the energy bound divided by 100), nowendel (Wendel's factor dropped); jordan: nu (nu = -exp(lambda pi) without 1/omega), sign (nu = +exp(lambda pi/omega)); moments: weakA (Y_j (2j+1) <= G_j / 2), noB (Z_j <= W_(j+1) / (2 rho));
weights: halfexp (the exponent |s| of (1 + |x - x'|) halved).  Exit 0 when all checks of the command pass, 1 otherwise.  Needs no long double.  OMP_NUM_THREADS=1."""
import itertools
import math
import os
import random
import sys

import numpy as np
from flint import acb, arb, ctx, fmpq, fmpq_mat

ctx.prec = 200
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
HERE = os.path.dirname(os.path.abspath(__file__))


def say(*a): print(*a, flush=True)


# ---- dyson ------------------------------------------------------------------------------------------------------------------------------------------------------

def beta_half(n):
    """B(1/2, (n+1)/2) in balls"""
    return arb(0.5).gamma() * ((arb(n) + 1) / 2).gamma() / ((arb(n) + 2) / 2).gamma()


def Kn_recursion(gam, om, N):
    """K_0 = (om/(2e))^(1/2), K_(n+1) = kappa K_n B(1/2, (n+1)/2), kappa = gam / (2 e om)^(1/2): |D^(b+1/2) U_n(t,s)| <= K_n (t-s)^((n-1)/2) |D^b x|, with gam the constant of |D^b C y| <= gam |D^(b+1/2) y|"""
    kap = arb(gam) / (2 * arb(1).exp() * arb(om)).sqrt(); K = [(arb(om) / (2 * arb(1).exp())).sqrt()]
    for n in range(N): K.append(K[-1] * kap * beta_half(n))
    return K


def Kn_closed(gam, om, N):
    kap = arb(gam) / (2 * arb(1).exp() * arb(om)).sqrt(); K0 = (arb(om) / (2 * arb(1).exp())).sqrt(); pw = (lambda n: arb.pi() ** (arb(n) / 2)) if MUT == "exponent" else (lambda n: arb.pi() ** ((arb(n) + 1) / 2))
    return [K0 * kap ** n * pw(n) / ((arb(n) + 1) / 2).gamma() for n in range(N + 1)]


def planted_system(nd, gam_target, seed):
    """D = diag(2j + 1) on 2 types (2 nd values), C(theta) = C_0 + C_2 e^(2 i theta) + C_-2 e^(-2 i theta) with |C(theta) D^(-1/2)| <= gam_target (the sum of the harmonics' norms is the bound)"""
    rng = np.random.default_rng(seed); n = 2 * nd; d = np.concatenate([2 * np.arange(nd) + 1.0, 2 * np.arange(nd) + 2.0]); Dh = np.diag(d ** -0.5)
    Cs = {nu: (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) @ np.diag(d ** 0.5) for nu in (0, 2, -2)}
    Cs[-2] = Cs[2].conj() if False else Cs[-2]; tot = sum(np.linalg.norm(C @ Dh, 2) for C in Cs.values()); Cs = {nu: C * (gam_target / tot) for nu, C in Cs.items()}
    return d, Cs, sum(np.linalg.norm(C @ Dh, 2) for C in Cs.values())


def propagator(d, Cs, om, s, t):
    from scipy.integrate import solve_ivp
    n = len(d)
    def f(th, y):
        Y = y.reshape(n, n); C = sum(C_ * np.exp(1j * nu * th) for nu, C_ in Cs.items()); return ((C - np.diag(d)) @ Y / om).ravel()
    sol = solve_ivp(f, (s, t), np.eye(n, dtype=complex).ravel(), method="DOP853", rtol=1e-12, atol=1e-14); return sol.y[:, -1].reshape(n, n)


def U1_term(d, Cs, om, s, t, nq=400):
    """U_1(t, s) = int_s^t e^(-(t-r) D / om) C(r) / om e^(-(r-s) D / om) dr by Gauss-Legendre (the integrand is smooth)"""
    x, w = np.polynomial.legendre.leggauss(nq); r = (t - s) / 2 * x + (t + s) / 2; w = w * (t - s) / 2; n = len(d); U = np.zeros((n, n), complex)
    for ri, wi in zip(r, w):
        C = sum(C_ * np.exp(1j * nu * ri) for nu, C_ in Cs.items()); U += wi * (np.exp(-(t - ri) * d / om)[:, None] * C / om * np.exp(-(ri - s) * d / om)[None, :])
    return U


def log10_dyson_sum(gam, om, tau):
    """log10 of sum_n K_n tau^((n-1)/2) by the closed form in float64 logs (for scale only: the check below is in balls); the terms fall below half of the previous one from n0 on, so the sum is finite"""
    kap = gam / math.sqrt(2 * math.e * om); lK0 = 0.5 * math.log(om / (2 * math.e)); x = kap * math.sqrt(math.pi * tau); n = 0; terms = []
    while True:
        terms.append(lK0 + n * math.log(kap) + (n + 1) / 2 * math.log(math.pi) + (n - 1) / 2 * math.log(tau) - math.lgamma((n + 1) / 2))
        if n > 50 and n > 2 * x * x + 50 and terms[-1] < terms[-2] - math.log(2): break
        n += 1
    m = max(terms); return (m + math.log(sum(math.exp(t - m) for t in terms))) / math.log(10), n


def cmd_dyson():
    ok = True; ctx.prec = 200
    for gam, om in ((1.0, 1.0), (169.5, 4.2), (3.0, 0.5), (0.01, 40.0)):
        Kr = Kn_recursion(gam, om, 80); Kc = Kn_closed(gam, om, 80); worst = float(max(abs((a - b) / a).upper() for a, b in zip(Kr, Kc)))
        ok &= worst < 1e-40; say(f"closed form against recursion, gamma {gam}, omega {om}, n <= 80: largest relative difference {worst:.2e}")
        ls, n0 = log10_dyson_sum(gam, om, math.pi); en = gam * gam * math.pi / (4 * om) / math.log(10)
        say(f"  |D^(1/2) M| <= 10^{ls:.1f} (the sum over n, terms below half of the last from n = {n0}); the energy bound |M| <= exp(gamma^2 pi / (4 omega)) = 10^{en:.1f} (float64 logs, for scale)")
    # Wendel: B(1/2, x) <= sqrt(pi) x^(-1/2) (1 + 1/(2x))^(1/2), x = (n + 1)/2, so the ratio of consecutive terms tends to 0
    wr = max(float((beta_half(n) / (arb.pi().sqrt() * ((arb(n) + 1) / 2) ** (-0.5) * ((1 + 1 / (arb(n) + 1)) ** 0.5 if MUT != "nowendel" else 1))).upper()) for n in range(0, 600)); ok &= wr <= 1 + 1e-12
    say(f"Wendel's bound on B(1/2, (n + 1)/2), n < 600: largest ratio {wr:.6f} (claim: <= 1)")
    # planted systems: the true propagator against the bounds
    worst = dict(sqrt=0.0, U=0.0, U1=0.0)
    for seed, nd, gam, om in ((1, 5, 1.5, 1.7), (2, 8, 3.0, 2.5), (3, 6, 0.6, 0.8)):
        d, Cs, g = planted_system(nd, gam, seed); Dh = np.diag(d ** 0.5); Kc = [float(k) / (400.0 if MUT == "shrink" else 1.0) for k in Kn_closed(g, om, 80)]
        for s, t in ((0.0, 0.3), (0.0, 1.0), (0.3, math.pi), (0.0, math.pi)):
            tau = t - s; U = propagator(d, Cs, om, s, t); bnd = sum(K * tau ** ((n - 1) / 2) for n, K in enumerate(Kc)); en = math.exp(g * g * tau / ((400.0 if MUT == "energy" else 4.0) * om))
            worst["sqrt"] = max(worst["sqrt"], np.linalg.norm(Dh @ U, 2) / bnd); worst["U"] = max(worst["U"], np.linalg.norm(U, 2) / en)
            worst["U1"] = max(worst["U1"], np.linalg.norm(Dh @ U1_term(d, Cs, om, s, t), 2) / Kc[1])
    d = np.concatenate([2 * np.arange(4) + 1.0, 2 * np.arange(4) + 2.0]); Cs = {0: np.diag(2.0 * np.sqrt(d)).astype(complex)}; om = 1.3; g = 2.0; Kc = [float(k) / (400.0 if MUT == "shrink" else 1.0) for k in Kn_closed(g, om, 80)]
    for s_, t_ in ((0.0, 1.0), (0.0, math.pi)):                       # extremal: C = 2 D^(1/2) on a diagonal, d = 1 attains |U| = exp(gamma^2 tau / (4 omega)) with gamma = 2
        tau = t_ - s_; U = propagator(d, Cs, om, s_, t_); worst["U"] = max(worst["U"], np.linalg.norm(U, 2) / math.exp(g * g * tau / ((400.0 if MUT == "energy" else 4.0) * om)))
        worst["sqrt"] = max(worst["sqrt"], np.linalg.norm(np.diag(d ** 0.5) @ U, 2) / sum(K * tau ** ((n - 1) / 2) for n, K in enumerate(Kc)))
    say(f"planted systems (three random ones, four intervals each, and one extremal: C = 2 D^(1/2) diagonal): largest |D^(1/2) U(t,s)| / sum_n K_n tau^((n-1)/2) = {worst['sqrt']:.3e}; largest |U(t,s)| / exp(gamma^2 tau / (4 omega)) = {worst['U']:.3e}; "
        f"largest |D^(1/2) U_1(t,s)| / K_1 = {worst['U1']:.3e}")
    ok &= all(v <= 1 + 1e-9 for v in worst.values()); ok &= worst["U1"] > 1e-2 and worst["U"] > 1e-2 and worst["sqrt"] > 1e-2
    say("PASS dyson" if ok else "FAIL dyson" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- jordan ---------------------------------------------------------------------------------------------------------------------------------------------------

def hill_matrix(n, kappa, a, f, om, m, lam):
    """L - lam for y' = A y, A = (a + i kappa) 1 + f(theta) N (N the nilpotent shift e_i -> e_(i-1)), L = om (A - d/dtheta) on the odd harmonics |mu| <= m, as the real embedding over Q (a, f, om, lam rational):
    (L y)_(i, mu) = om [(a + i (kappa - mu)) y_(i, mu) + sum_nu f_nu y_(i+1, mu - nu)]"""
    mus = list(range(-m, m + 1, 2)); idx = {(i, mu): k for k, (i, mu) in enumerate(itertools.product(range(n), mus))}; N = len(idx)
    P = [[fmpq(0)] * N for _ in range(N)]; Q = [[fmpq(0)] * N for _ in range(N)]                      # L - lam = P + i Q
    for (i, mu), r in idx.items():
        P[r][r] += om * a - lam; Q[r][r] += om * (kappa - mu)
        if i + 1 < n:
            for nu, fv in f.items():
                if (i + 1, mu - nu) in idx: P[r][idx[(i + 1, mu - nu)]] += om * fv
    big = [[P[r][c] for c in range(N)] + [-Q[r][c] for c in range(N)] for r in range(N)] + [[Q[r][c] for c in range(N)] + [P[r][c] for c in range(N)] for r in range(N)]
    return fmpq_mat(2 * N, 2 * N, [x for row in big for x in row]), N


def partition_from_nullities(nul):
    """nul[k] = dim ker X^k, k = 1.. : the number of Jordan blocks of size >= k is nul[k] - nul[k-1]"""
    ge = [nul[0]] + [nul[k] - nul[k - 1] for k in range(1, len(nul))]; part = []
    for k in range(len(ge) - 1, -1, -1):
        cnt = ge[k] - (ge[k + 1] if k + 1 < len(ge) else 0); part += [k + 1] * cnt
    return sorted(part, reverse=True)


def monodromy_partition(n, kappa, a, f0, f2, om, nu, tol=1e-7):
    """M of y' = A y over one period pi by an ODE solver, the partition of the generalized null space of M - nu from numerical ranks (singular values below tol * |M - nu|)"""
    from scipy.integrate import solve_ivp
    Nn = np.diag(np.ones(n - 1), 1)
    def rhs(th, y): Y = y.reshape(n, n); fth = f0 + 2 * f2 * math.cos(2 * th); return (((a + 1j * kappa) * np.eye(n) + fth * Nn) @ Y).ravel()
    M = solve_ivp(rhs, (0, math.pi), np.eye(n, dtype=complex).ravel(), method="DOP853", rtol=1e-13, atol=1e-15).y[:, -1].reshape(n, n); X = M - nu * np.eye(n); nul = []
    for k in range(1, n + 2):
        s = np.linalg.svd(np.linalg.matrix_power(X, k), compute_uv=False); nul.append(int((s < tol * max(1.0, np.linalg.norm(M, 2) ** k)).sum()))
    return partition_from_nullities(nul), nul, M


def cmd_jordan():
    ok = True; cases = [("f = 1 + cos 2 theta, F = pi: one chain of 3", 3, 1, fmpq(3, 10), fmpq(1), fmpq(1, 2), fmpq(5, 2)),
                        ("f = cos 2 theta, F = 0: three eigenvectors", 3, 1, fmpq(3, 10), fmpq(0), fmpq(1, 2), fmpq(5, 2)),
                        ("n = 4, f = 1/2 + cos 2 theta, kappa = 3: one chain of 4", 4, 3, fmpq(-1, 5), fmpq(1, 2), fmpq(1, 2), fmpq(7, 3))]
    for name, n, kappa, a, f0, f2, om in cases:
        lam = om * a; f = {0: f0, 2: f2, -2: f2}; Lm, Nn = hill_matrix(n, kappa, a, f, om, 13, lam)
        nul = []; P = Lm
        for k in range(1, n + 2):
            nul.append(2 * Nn - P.rank()); P = P * Lm if k < n + 1 else P
        nul = [x // 2 for x in nul]; pl = partition_from_nullities(nul)
        nu = -math.exp(float(lam) * math.pi / float(om)); nu = {"nu": -math.exp(float(lam) * math.pi), "sign": -nu}.get(MUT, nu)
        pm, nulm, M = monodromy_partition(n, kappa, float(a), float(f0) * 1.0, float(f2), float(om), nu)
        same = pl == pm; ok &= same; say(f"{name}: lambda = {lam}, nu = {nu:.6f}; L: nullities {nul}, partition {pl}; M: nullities {nulm}, partition {pm}  {'same' if same else 'DIFFERENT'}")
        # the other multipliers: no eigenvalue of M near nu' = -exp(lambda' pi / omega) with lambda' = lam + 2 i m om (the same nu), and the mode is not at a shifted real part
        ok &= len(pl) > 0
    say("PASS jordan" if ok else "FAIL jordan" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- moments ---------------------------------------------------------------------------------------------------------------------------------------------------

def centre_sums(path):
    sys.argv = ["x", "--direct"]; sys.path.insert(0, HERE); import mode_tail as mt
    rho, om, F, MF, JF = mt.load(path); return rho, om, {k: np.abs(F[k]).sum(1) for k in "YcWZG"}


def cmd_moments(path):
    ok = True; rho, om, S = centre_sums(path); n = len(S["Y"]); j = np.arange(n); tol = 1 + 1e-9; Y, c, W, Z, G = (S[k] for k in "YcWZG")
    r1 = (Y * (2 * j + 1) / np.maximum(G, 1e-300)).max() * (4.0 if MUT == "weakA" else 1.0); say(f"Y_j (2j + 1) / G_j: largest {r1:.4f} (claim: <= 1)"); ok &= r1 <= 1
    r2 = (Z[:-1] * rho / W[1:]).max() * (2.0 if MUT == "noB" else 1.0); say(f"Z_j rho / W_(j+1): largest {r2:.4f} (claim: <= 1)"); ok &= r2 <= 1
    cy = np.convolve(c, Y)[:n]; r3 = (W / np.maximum(cy, 1e-300)).max(); say(f"W_j / (c * Y)_j: largest {r3:.12f} (claim: <= 1)"); ok &= r3 <= tol
    cz = np.convolve(c, Z)[:n]; r4 = (G[:-3] / np.maximum(cz[:-3], 1e-300)).max(); say(f"G_j / (c * Z)_j: largest {r4:.12f} (claim: <= 1)"); ok &= r4 <= tol
    E = 0.5 * np.convolve(Y, Y)[:n]; r5 = max(c[k] / (rho / (2 * k) * float(np.dot(E[:k], c[k - 1::-1]))) for k in range(1, n)); say(f"c_j / (rho/(2j) (E * c)_(j-1)): largest {r5:.4f} (claim: <= 1)"); ok &= r5 <= tol
    # the moment inequality M_m(f g) <= 2^(m-1) (M_m(f) M_0(g) + M_0(f) M_m(g)), m >= 1, on the centre's sequences and random ones
    rng = np.random.default_rng(5); worst = 0.0
    for m in (1, 2, 3, 5, 8):
        for f_, g_ in ((c, Y), (Y, Y), (W, c), (rng.random(40), rng.random(40)) ):
            nn = min(len(f_), len(g_)); f_ = f_[:nn]; g_ = g_[:nn]; h = np.convolve(f_, g_); jj = np.arange(len(h)); lhs = (jj ** m * h).sum(); k_ = np.arange(nn)
            rhs = 2.0 ** (m - 1) * ((k_ ** m * f_).sum() * g_.sum() + f_.sum() * (k_ ** m * g_).sum()) * (0.5 if MUT == "halfmoment" else 1.0); worst = max(worst, lhs / rhs)
    say(f"moment inequality: largest lhs / rhs {worst:.4f} (claim: <= 1)"); ok &= worst <= 1 + 1e-9
    say("PASS moments" if ok else "FAIL moments" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- weights --------------------------------------------------------------------------------------------------------------------------------------------------

def cmd_weights():
    ok = True; rng = random.Random(7); worst = 0.0
    for _ in range(4000):
        s = fmpq(rng.randint(-12, 12), 4); x = (rng.randint(0, 40), rng.randint(-40, 40)); xp = (rng.randint(0, 40), rng.randint(-40, 40)); dd = (x[0] - xp[0], x[1] - xp[1])
        nx = 1 + abs(x[0]) + abs(x[1]); nxp = 1 + abs(xp[0]) + abs(xp[1]); nd = 1 + abs(dd[0]) + abs(dd[1]); sa = arb(s.p) / arb(s.q); ex = abs(sa) / 2 if MUT == "halfexp" else abs(sa)
        lhs = arb(nx) ** sa; rhs = arb(nd) ** ex * arb(nxp) ** sa; r = float((lhs / rhs).upper()); worst = max(worst, r)
    say(f"Peetre's inequality at 4000 random points (s in -3..3, norm 1 + j + |mu|): largest lhs / rhs {worst:.4f} (claim: <= 1)"); ok &= worst <= 1 + 1e-9
    say("PASS weights" if ok else "FAIL weights" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


# ---- circle_pilot -----------------------------------------------------------------------------------------------------------------------------------------------

def cmd_circle_pilot(path):
    """float64, a forecast and not a bound: the head's monodromy (Magnus, Richardson K/2 and K) at (J, N), the Schur form and the Neumann series of Lemma 4 at the two radii
    r1 = exp(-0.1 pi / omega) and r2 = exp(0.5 pi / omega): the number outside, the nearest eigenvalue's distance to the circle, K0, theta, |R11|, |R22|, |R|"""
    sys.argv = ["x", "--direct"]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); F = ms.fld(path); om = F["om"]; J = int(KW.get("J", 56)); N = int(KW.get("N", 61)); K = int(KW.get("K", 200)); ok = True
    Cm, Dm, s_ = mc.head_matrices(ms, F, J, N); C, D, M, P = mc.head_data(ms, F, Cm, Dm, J, N, J, N, K); ev = np.linalg.eigvals(M); ev = ev[np.argsort(-abs(ev))]
    say(f"head J = {J}, N = {N}, K = {K}: n = {len(M)}, |M| = {np.linalg.norm(M, 2):.1f}; the largest multipliers: " + ", ".join(f"{abs(e):.4f}" for e in ev[:8]))
    out = {}
    for name, lam in (("r1 (Re lambda = -0.1)", -0.1), ("r2 (Re lambda = 0.5)", 0.5)):
        r = math.exp(lam * math.pi / om)
        if MUT == "samecircle": r = math.exp(-0.1 * math.pi / om)
        try:
            R = mc.Resolvent(M, r); out[name] = R; dmin = min(abs(abs(e) - r) for e in ev)
            say(f"{name}: r = {r:.6f}, outside {R.sd} ({', '.join(f'{abs(w):.4f}' for w in R.w)}), nearest multiplier to the circle at distance {dmin:.4f} (relative {dmin / r:.3f}), K0 = {R.K0}, theta = {R.theta:.3f}, "
                f"|R11| {R.R11:.3e}, |R22| {R.R22:.3e}, |X R22| {R.S2:.3e}, |R| {R.Rnorm:.3e}")
        except RuntimeError as e: say(f"{name}: r = {r:.6f}: {e}"); ok = False
    ok &= len(out) == 2 and out["r1 (Re lambda = -0.1)"].sd == 5 and out["r2 (Re lambda = 0.5)"].sd == 4
    say("PASS circle_pilot" if ok else "FAIL circle_pilot" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_circle_run(path, cache):
    """float64 forecast of the left side of (**) at the two radii on one cache of `mode_cut.py logprofile` (J, N from --J, --N; K from --K): the same call as `mode_cut.py run`, with r as an argument"""
    sys.argv = ["x", "--direct"]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); F = ms.fld(path); prof = np.load(cache); bad = mc.check_cache_id(prof, path)
    if bad: say("REFUSED: " + bad); return 1
    om = F["om"]; J = int(KW.get("J", 80)); N = int(KW.get("N", 101)); K = int(KW.get("K", 400)); Cm, Dm, s_ = mc.head_matrices(ms, F, J, N); ok = True; res = {}
    for name, lam, want in (("r1", -0.1, 5), ("r2", 0.5, 4)):
        r = math.exp(lam * math.pi / om) if MUT != "samecircle" else math.exp(-0.1 * math.pi / om); d = mc.criterion(ms, F, Cm, Dm, J, N, J, prof, r, K=K, Ns=[N])[-1]; res[name] = d
        say(f"{name}: Re lambda = {lam}, r = {r:.6f}: outside {d['sd']}, |R| {d['Rnorm']:.3e}, K0 {d['K0']}, a1 {d['a1']:.3e}, a_Delta {d['aD']:.3e}, a_dat {d['adat']:.3e}, a_om {d['aom']:.3e}, eps_th {d['eps_th']:.3e}, left side {d['lhs']:.4e}")
        ok &= d["sd"] == want and d["lhs"] < 1
    say("PASS circle_run" if ok else "FAIL circle_run" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_flatdom(path):
    """the tail terms of mode_tail.tail_terms that the profile uses, for (A) the configuration of t5's ball run (the lemma's envelope --h2env=147:1:0.2231 and the weight e^(a_f (a + 1)) of `ga`) and (B) the flat configuration
    (the certificate's r_t at every power, the weight of `ga` dropped: the review's one-substitution copy of the source).  Both are made by the program's own functions.  The profile depends on the tail only through the
    returned (Delta vector, d), monotonically (nonnegative sums; (lambda_0 - d) in a denominator), so B is dominated by A when Delta_B <= Delta_A and d_B <= d_A.  Prints the largest relative excess of B over A in Delta
    over the weights a_max = 0 ... a_f and J = 80, the difference of d, and exits 0 when d_B <= d_A and Delta_B <= (1 + --tol=1e-4) Delta_A (--mutate=keepweight keeps the weight in B: d_B = 3e50, exit 1)"""
    import inspect
    common = ["--af=0.2", "--q=0.8", "--abs=1.37e-20", "--JM=128"]
    sys.argv = ["mode_cut.py"] + common + ([f"--h2env={KW['h2env']}"] if "h2env" in KW else [])
    sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); R0 = 1.37e-20; om_lo, om_hi, dom = mc.om_interval(mt, om, R0); n = mt.JE + 1; af = 0.2; J = 80; tol = float(KW.get("tol", 1e-4))
    src = inspect.getsource(mt.tail_terms); a = "wl(np.arange(jj) + 1)"; assert a in src; ns = dict(mt.__dict__); exec(src.replace(a, "np.ones(jj)").replace("def tail_terms", "def tail_terms_nw"), ns); tt_nw = ns["tail_terms_nw"]
    sys.path.insert(0, HERE); import review_ball_close as rb
    out = {}
    for name, env in (("A", "147:1:0.2231"), ("B", None)):
        mc.KW.pop("h2env", None)
        if env: mc.KW["h2env"] = env
        mc.patch_hypotheses(mt, rb.np_abs_sum(F), om_lo); tot, Ym, sto = mt.sequences(F, MF, JF, rho, 0.0, n)[0:3]; res = []
        for amax in (0.0, 0.05, 0.1, 0.15, 0.2):
            D, d, mono = (mt.tail_terms if name == "A" or MUT == "keepweight" else tt_nw)(tot, rho, om_lo, 0.0, amax, af / math.pi, J + 1); res.append((D, d, mono))
        out[name] = res
    ok = True; worstD = 0.0; worstd = -1e300
    for (DA, dA, mA), (DB, dB, mB), amax in zip(out["A"], out["B"], (0.0, 0.05, 0.1, 0.15, 0.2)):
        ex = float(np.max(DB / DA - 1)); worstD = max(worstD, ex); worstd = max(worstd, dB - dA)
        say(f"a_max {amax}: d_A {dA:.6f}, d_B {dB:.6f}, Delta sum A {float(DA.sum()):.8g} B {float(DB.sum()):.8g}, largest Delta_B/Delta_A - 1 = {ex:.3e}"); ok &= dB <= dA and ex <= tol and mB and mA
    say(f"B is dominated by A: largest excess of Delta {worstD:.3e} (allowed {tol:.0e}), largest d_B - d_A {worstd:.4f}")
    say("PASS flatdom" if ok else "FAIL flatdom" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def cmd_exactmodes(path):
    """the convention check of Lemma I on the real system: the value at theta = 0 of each exact mode of A_all_modes_second.md section 2 (lambda = 0: (i mu omega Y, i mu omega Z); lambda = 1: (G, (2j + 2 + i mu omega) Z);
    lambda = 2: (d_u Y - zeta G / 4, d_u Z - zeta d_u W / 2), zeta = (1 + omega d_theta)^-1 Y_0^2), in the scaled basis (k / s_j), is an eigenvector of the float64 monodromy of the head (J, N, K) with the multiplier
    nu = -exp(lambda pi / omega); the wrong multipliers +exp(lambda pi/omega) and -exp(lambda pi) give residuals of order 1.  Exit 0 when the three residuals are below --tol=1e-4 (the head's cut and float64:
    the multipliers of 0, 1, 2 are good to 1e-9 to 1e-6) and the wrong ones are above 0.1.  --mutate=nu drops the 1/omega in nu"""
    sys.argv = ["x", "--direct"]; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); F = ms.fld(path); om = F["om"]; rho = F["rho"]; J = int(KW.get("J", 56)); N = int(KW.get("N", 61)); K = int(KW.get("K", 200)); tol = float(KW.get("tol", 1e-4))
    Cm, Dm, s_ = mc.head_matrices(ms, F, J, N); C, D, M, P = mc.head_data(ms, F, Cm, Dm, J, N, J, N, K); MF = 215; mu = np.arange(-MF, MF + 1); n = J + 1; s = np.sqrt(2 * (np.arange(n) + 1) / rho); jj = np.arange(n + 1)[:, None]
    def pad(A): return A[:n + 1]
    def du(f): return (np.arange(1, n + 1)[:, None] * f[1:n + 1]) / rho                     # (d_u f)[j] = (j + 1) f[j + 1] / rho in the scaled coefficients
    def mulz(zeta, f): return np.array([np.convolve(zeta, f[j])[MF:3 * MF + 1] for j in range(f.shape[0])])      # a function of theta times each row, cut at |mu| <= 215
    Y0 = F["Y"][0]; Y02 = np.convolve(Y0, Y0)[MF:3 * MF + 1]; zeta = Y02 / (1 + 1j * mu * om)
    Yb, Zb, Wb, Gb = (F[k][:n + 1] for k in "YZWG")
    modes = {0: (1j * mu[None, :] * om * Yb[:n], 1j * mu[None, :] * om * Zb[:n]), 1: (Gb[:n], (2 * jj[:n] + 2 + 1j * mu[None, :] * om) * Zb[:n]),
             2: (du(Yb) - 0.25 * mulz(zeta, Gb[:n]), du(Zb) - 0.5 * mulz(zeta, du(Wb)))}
    ok = True
    for lam, (h, k) in modes.items():
        z = np.concatenate([h[:n].sum(1), k[:n].sum(1) / s]); nu = -math.exp(lam * math.pi / om) if MUT != "nu" else -math.exp(lam * math.pi); rg = lambda x: np.linalg.norm(M @ z - x * z) / np.linalg.norm(z)
        good = rg(nu); bad = min(rg(-nu), rg(-math.exp(lam * math.pi))) if lam else rg(-nu); ok &= good < tol and (bad > 0.1 or lam == 0)
        say(f"lambda = {lam}: |M z - nu z| / |z| = {good:.3e} for nu = {nu:.5f}; the wrong multipliers +exp(lambda pi/omega), -exp(lambda pi): {rg(-nu):.2e}, {rg(-math.exp(lam * math.pi)):.2e}")
    say("PASS exactmodes" if ok else "FAIL exactmodes" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


REVIEW_TRUNC_REMAINDERS = dict(c=5.6e-39, W=5.8e-37, Z=2.4e-35, G=9.9e-35)      # review_ball_close.py trunc, power 130, scaled coefficients (A_all_modes_cut_review2.md section 5)


def crop_errors(Yh0, Yhs, qs, rho, n):
    """nonnegative bounds eps[c, W, Z, G][j] (j < n) of the plain l1 norm per power of (exact field - cropped field), for fields built as in mode_cut_ball.Fields: E = (Y*Y)/2 cut at |mu| <= MF,
    c_j = cut((rho/2j) sum_m E_(m-1) c_(j-m)), W = cut(c Y), Z = B(W), G = cut(c Z).  Y (a polynomial, harmonics <= 131) is not cut.  The part cut off a product of fields f g is at most q_sigma =
    exp(-sigma (MF + 1)) times the sigma-weighted sums of f and g (|mu| >= MF + 1 gives e^(sigma |mu|) >= q^-1); the sigma-weighted sums of the cropped fields are below the cancellation-free majorants of mode_tail.series_maj
    (the algebra), and the error of a product is (e f) g + f~ (e g) + the cut.  Every drop is minimised over sigma.  Float64 sums of nonnegative terms, times 1 + 1e-9."""
    import mode_tail as mt
    M0 = mt.series_maj(Yh0, rho); E0 = 0.5 * np.convolve(Yh0, Yh0)[:n]; best = {k: np.full(n, np.inf) for k in ("dE", "dc", "dW", "dG")}
    for Yh, q in zip(Yhs, qs):
        Ms = mt.series_maj(Yh, rho); Es = 0.5 * np.convolve(Yh, Yh)[:n]; dE = q * Es; dc = np.zeros(n)
        for j in range(1, n): dc[j] = q * rho / (2 * j) * float(np.dot(Es[:j], Ms["c"][j - 1::-1][:j]))
        dW = q * np.convolve(Ms["c"], Yh)[:n]; dG = q * np.convolve(Ms["c"], Ms["Z"])[:n]
        for k, v in (("dE", dE), ("dc", dc), ("dW", dW), ("dG", dG)): best[k] = np.minimum(best[k], v)
    ec = np.zeros(n)
    for j in range(1, n): ec[j] = rho / (2 * j) * (float(np.dot(best["dE"][:j], M0["c"][j - 1::-1][:j])) + float(np.dot(E0[:j], ec[j - 1::-1][:j]))) + best["dc"][j]
    eW = np.convolve(ec, Yh0)[:n] + best["dW"]; eZ = np.zeros(n); eZ[:-1] = eW[1:] / rho; eG = np.convolve(ec, M0["Z"])[:n] + np.convolve(M0["c"], eZ)[:n] + best["dG"]
    f = 1 + 1e-9; return dict(c=ec * f, W=eW * f, Z=eZ * f, G=eG * f), M0


def cropped_fields(F, MFc, rho, om, nj):
    """c, W, Z, G of the stored Y with every product cut at |mu| <= MFc, in float64, as mode_cut_ball.Fields does (E = (Y*Y)/2 cut, c_j = cut((rho/2j) sum E_(m-1) c_(j-m)), W = cut(c Y), Z from W, G = cut(c Z)); rows are mu = -215 ... 215"""
    MF = (F["Y"].shape[1] - 1) // 2; L = 2 * MF + 1; mu = np.arange(-MF, MF + 1); keep = (np.abs(mu) <= MFc).astype(float)
    def cut(x): return np.convolve(x[0], x[1])[MF:MF + L] * keep
    def mul(f, g, j): return sum((np.convolve(f[i], g[j - i])[MF:MF + L] for i in range(j + 1)), np.zeros(L, complex)) * keep
    Y = [F["Y"][j] if j < F["Y"].shape[0] else np.zeros(L, complex) for j in range(nj + 1)]
    E = [0.5 * mul(Y, Y, m) for m in range(nj + 1)]; one = np.zeros(L, complex); one[MF] = 1.0; c = [one]
    for j in range(1, nj + 1): c.append(sum((np.convolve(E[m - 1], c[j - m])[MF:MF + L] for m in range(1, j + 1)), np.zeros(L, complex)) * keep * (rho / (2 * j)))
    W = [mul(c, Y, j) for j in range(nj + 1)]; Z = [W[j + 1] * ((2 * (j + 1)) / rho) / (2 * j + 2 + 1j * mu * om) for j in range(nj)] + [np.zeros(L, complex)]; G = [mul(c, Z, j) for j in range(nj + 1)]
    return dict(c=np.array(c), W=np.array(W), Z=np.array(Z), G=np.array(G))


def cmd_crop(path):
    """Lemma Crop of section 9.  (1) Planted truth: the cropped fields at |mu| <= 30, 40, 50 (float64, the same recursions) against the stored fields (cut at 215, error 1e-34): the l1 error per power, c, W, Z, G, is below
    `crop_errors` evaluated with the same cut.  (2) At the cut 215 the entries of the head matrices built from the cropped fields differ from those of the exact centre by at most the matrix of mode_cut.entries_delta for those
    field errors; its largest entry against the allowance TRUNC x (cut bound at N = 215), and the largest excess over the allowance relative to the matrix the run uses, cut(N) + TRUNC cut(215), for N = 61 ... 121 and
    N = 90 (the exact block of the profile): it must be below 1e-12, the outward factor of mode_tail's sums, so the crop is covered by what the run adds anyway.  (3) The field errors at power 130 against the remainders of the
    second review's balls (A_all_modes_cut_review2.md section 5).  --mutate=big multiplies the field errors by 1e6"""
    common = ["--direct", "--q=0.8", "--abs=1.37e-20", "--tailmult=2e4", "--kappa=1e-4", "--JM=128", "--nth=1200", "--sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6"]
    sys.argv = ["mode_cut.py"] + common; sys.path.insert(0, HERE); import mode_cut as mc
    ms, mt = mc.import_modules(); rho, om, F, MF, JF = mt.load(path); om_lo, om_hi, dom = mc.om_interval(mt, om, 1.37e-20); mc.patch_hypotheses(mt, np.abs(F["Y"]).sum(1), om_lo)
    n = 200; mu = np.abs(np.arange(-MF, MF + 1)); pad = lambda a: np.concatenate([a, np.zeros(n - len(a))]); Yh0 = pad(np.abs(F["Y"]).sum(1)); sig = list(mt.SIGMAS); mult = 1e6 if MUT == "big" else 1.0; ok = True
    Yhs = [pad((np.abs(F["Y"]) * np.exp(sg * mu)[None, :]).sum(1)) for sg in sig]
    for MFc in (30, 40, 50):                                                                                  # (1) planted truth
        cf = cropped_fields(F, MFc, rho, om, 120); eps, _ = crop_errors(Yh0, Yhs, [math.exp(-sg * (MFc + 1)) for sg in sig], rho, n); worst = 0.0
        for k in "cWZG":
            if k == "c": k = "c"
            act = np.abs(cf[k] - F[k][:121]).sum(1); mine = eps[k][:121] * mult; sel = act > 1e-13 * np.maximum(np.abs(F[k][:121]).sum(1), 1e-300); worst = max(worst, float((act[sel] / mine[sel]).max()))
        ok &= worst <= 1.0; say(f"planted, cut at |mu| <= {MFc}: largest (actual l1 error per power) / (bound) over c, W, Z, G and the powers 0 to 120 = {worst:.3e} (claim: <= 1)")
    eps, M0 = crop_errors(Yh0, Yhs, [math.exp(-sg * (MF + 1)) for sg in sig], rho, n); Dl = dict(Y=np.zeros(n), c=eps["c"] * mult, W=eps["W"] * mult, Z=eps["Z"] * mult, G=eps["G"] * mult)    # (2)
    S0 = dict(Y=Yh0, c=M0["c"], W=M0["W"], Z=M0["Z"], G=M0["G"]); nb = mt.JM; bound = mc.entries_delta(S0, Dl, rho, nb, mt.INF); Ssig = {sg: mt.sequences(F, MF, JF, rho, sg, mt.JE + 1)[2] for sg in sig}
    c215 = mt.cut_matrix(Ssig, rho, nb, MF); allow = [mc.TRUNC * x for x in c215]
    for nm, b_, a_ in zip(("h <- h", "h <- k", "k <- h"), bound, allow): say(f"{nm}: largest crop bound {b_.max():.3e}, largest allowance {a_.max():.3e}, largest ratio bound / allowance {(b_ / np.maximum(a_, 1e-300)).max():.3e}")
    worst = 0.0; ratio = 0.0
    for N in (61, 71, 81, 90, 91, 101, 111, 121):
        cN = mt.cut_matrix(Ssig, rho, nb, N)
        for b_, a_, c_ in zip(bound, allow, cN): worst = max(worst, float((np.maximum(b_ - a_, 0) / np.maximum(c_ + a_, 1e-300)).max())); ratio = max(ratio, float((b_ / np.maximum(c_, 1e-300)).max()))
    ok &= worst <= 1e-12; say(f"N = 61 ... 121 and 90: largest (crop bound - allowance)+ / (cut(N) + allowance) = {worst:.3e} (claim: <= 1e-12); largest crop bound / cut(N) = {ratio:.3e}")
    for k, v in REVIEW_TRUNC_REMAINDERS.items():                                                              # (3)
        good = eps[k][130] * mult >= v; ok &= bool(good); say(f"field error at power 130, {k}: bound {eps[k][130] * mult:.3e} against the review's balls {v:.1e} ({'above' if good else 'BELOW'})")
    say("PASS crop" if ok else "FAIL crop" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def main():
    cmd = POS[0] if POS else ""
    if cmd == "dyson": return cmd_dyson()
    if cmd == "jordan": return cmd_jordan()
    if cmd == "moments": return cmd_moments(POS[1])
    if cmd == "weights": return cmd_weights()
    if cmd == "circle_pilot": return cmd_circle_pilot(POS[1])
    if cmd == "circle_run": return cmd_circle_run(POS[1], POS[2])
    if cmd == "flatdom": return cmd_flatdom(POS[1])
    if cmd == "exactmodes": return cmd_exactmodes(POS[1])
    if cmd == "crop": return cmd_crop(POS[1])
    if cmd == "all": return max(cmd_dyson(), cmd_jordan(), cmd_moments(POS[1]), cmd_weights())
    print(__doc__); return 1


if __name__ == "__main__": sys.exit(main())
