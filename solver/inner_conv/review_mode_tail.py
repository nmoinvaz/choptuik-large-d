#!/usr/bin/env python3
"""review_mode_tail.py: an independent check of proof/A_all_modes_tail.md (#361, P13), review in proof/A_all_modes_tail_review.md.

Own code from the equations of proof/A_all.md sections 1 and 2 and of proof/A_all_modes_second.md section 1.  It does not use mode_tail.py or
mode_second.py's field code or lam_nu; mode_second is imported only by `own` (the comparison) and mode_tail only by `sens`.

    review_mode_tail.py selftest                              planted truth for the log norm bound, the Schur step and the quotient norm
    review_mode_tail.py h2 CENTRE_36.json CENTRE_48.json      the largest power at which a certificate's radius is a relative KAPPA of the stored Y
    review_mode_tail.py own CENTRE_36.json --J=16 --NU=60     own C(theta) (pseudo-spectral in theta, series in u at each theta) against mode_second.lam_nu
    review_mode_tail.py lognorm CENTRE_36.json --Js=80,112    own log norm bound of the head systems (and a finite section) against the note's
    review_mode_tail.py direct CENTRE_36.json                 the monodromy of the J = 120 system against the heads J0: the four blocks against the bounds
    review_mode_tail.py margin CENTRE_36.json --J=80 --N=61   the change of the monodromy the count tolerates (solution 2)
    review_mode_tail.py tailh3 CENTRE_36.json                 a bound on the powers beyond J0 by a contraction at a larger weight, in arb
    review_mode_tail.py oblique CENTRE_36.json --J=112        the three closed forms as eigenvectors of the head monodromy, and their share beyond power J
    review_mode_tail.py sens CENTRE_36.json --Js=112 ...      mode_tail.py's bound with H2 (--abs) and H3 (--q, --tailmult) replaced

Options: --mutate=NAME (each makes the command exit 1: see the commands), --out=FILE.csv.  Needs numpy, scipy; margin and tailh3 also python-flint.
Run with OMP_NUM_THREADS=1 under nice.  Exit 0 if the checks pass, 1 if one fails.  Everything here is float64 (complex128; the 80-bit np.longdouble
is not used, so it runs on an ARM Mac) unless the command says arb: numerical evidence about the note's claim, not a certificate.
Tables written (solver/inner_conv/data/): review_mode_tail_h2.csv (h2), review_mode_tail_own.csv (own), review_mode_tail_lognorm.csv (lognorm),
review_mode_tail_direct.csv (direct), review_mode_tail_margin.csv (margin), review_mode_tail_oblique.csv (oblique), review_mode_tail_tailh3.csv (tailh3),
review_mode_tail_sens.csv (sens, one --label per scenario, appended).  The commands are in proof/A_all_modes_tail_review.md section 7."""
import json
import math
import os
import sys
import time

import numpy as np

kw = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
mutate = kw.get("mutate", "")
P = int(kw.get("P", 1024))                       # theta grid over [0, 2 pi)


def say(*a): print(*a, flush=True)


# ------------------------------------------------------------------ the centre and the fields, own code

def load_centre(path, JF=130):
    """scaled coefficients Yc[j, mu + MF], mu from -MF to MF, double-double rows [j, mu, re_hi, im_hi, re_lo, im_lo] summed"""
    d = json.load(open(path)); rho = eval(d["rho"]); om = float(d["omega"]); MF = max(abs(r[1]) for r in d["Y"])
    Yc = np.zeros((JF + 1, 2 * MF + 1), complex)
    for r in d["Y"]:
        if r[0] <= JF: Yc[r[0], r[1] + MF] = complex(r[2] + r[4], r[3] + r[5])
    return rho, om, Yc, MF


def to_grid(Cc, MF):
    """coefficients (j, mu) -> values on theta_p = 2 pi p / P, p = 0..P-1, as (P, j)"""
    A = np.zeros((Cc.shape[0], P), complex)
    for m in range(-MF, MF + 1): A[:, m % P] += Cc[:, m + MF]
    return np.fft.ifft(A, axis=1).T * P


def from_grid(V, MF):
    """values (P, j) -> coefficients (j, mu), |mu| <= MF"""
    F = np.fft.fft(V.T, axis=1) / P
    return np.stack([F[:, m % P] for m in range(-MF, MF + 1)], axis=1)


def series_fields(Yv, rho, om, MF):
    """Y, c, W, Z, G on the theta grid as (P, powers); scaled series in u at each theta: c' = c Y^2 / 4, W = cY, Z = B W (a multiplier in mu), G = c Z"""
    n = Yv.shape[1]
    Y2 = np.zeros_like(Yv)
    for j in range(n): Y2[:, j] = np.einsum("pa,pa->p", Yv[:, :j + 1], Yv[:, j::-1][:, :j + 1])
    c = np.zeros_like(Yv); c[:, 0] = 1.0
    for j in range(1, n): c[:, j] = rho / j * np.einsum("pa,pa->p", Y2[:, :j] / 4, c[:, j - 1::-1][:, :j])
    def mul(f, g):
        h = np.zeros_like(f)
        for j in range(n): h[:, j] = np.einsum("pa,pa->p", f[:, :j + 1], g[:, j::-1][:, :j + 1])
        return h
    W = mul(c, Yv); Wc = from_grid(W, MF); mu = np.arange(-MF, MF + 1)[None, :]; jj = np.arange(n)[:, None]
    Zc = np.zeros_like(Wc); Zc[:-1] = (2 * (jj[:-1] + 1) / rho) / (2 * jj[:-1] + 2 + 1j * mu * om) * Wc[1:]
    Z = to_grid(Zc, MF); G = mul(c, Z)
    return dict(Y=Yv, c=c, W=W, Z=Z, G=G)


def build_C(F, rho, p, nb):
    """the matrix C(theta_p) on layers 0..nb-1, ordering (h_0..h_nb-1, k_0..k_nb-1), after the similarity k -> k / s_j, s_j = (2(j+1)/rho)^(1/2).
    A = (-D + C) / omega.  From: h-equation G I(Y h) + c k;  k-equation (2(j+1)/rho) [W I(Y h) + c h]_(j+1);  I f = (1/2) int f: (I f)_j = rho f_(j-1) / (2 j)."""
    m = nb + 1
    from scipy.linalg import toeplitz
    def T(f): return toeplitz(f[p, :m], np.zeros(m))
    Iop = np.diag(rho / (2 * np.arange(1, m)), -1)
    TY, TW, TG, Tc = T(F["Y"]), T(F["W"]), T(F["G"]), T(F["c"])
    HH = (TG @ Iop @ TY)[:nb, :nb]; HK = Tc[:nb, :nb]
    Q = TW @ Iop @ TY + Tc; KH = ((2 * (np.arange(nb) + 1) / rho)[:, None]) * Q[1:nb + 1, :nb]
    s = np.sqrt(2 * (np.arange(nb) + 1) / rho)
    if mutate == "drop": KH = KH - ((2 * (np.arange(nb) + 1) / rho)[:, None]) * Tc[1:nb + 1, :nb]
    C = np.zeros((2 * nb, 2 * nb), complex); C[:nb, :nb] = HH; C[:nb, nb:] = HK * s[None, :]; C[nb:, :nb] = KH / s[:, None]
    return C


def diagD(nb): return np.concatenate([2.0 * np.arange(nb) + 1, 2.0 * np.arange(nb) + 2])


def all_C(F, rho, nb, ps):
    return np.stack([build_C(F, rho, p, nb) for p in ps])


# ------------------------------------------------------------------ the log norm bound, own code

def lam_max_herm(A): return float(np.linalg.eigvalsh((A + A.conj().T) / 2)[-1])


def weighted_mu(Cs, om, nb, a0, a1, thetas, Jc, harm):
    """mu(theta) at the points: lambda_max(Herm(W A W^-1) + a' diag phi), W = diag exp(a(theta) phi(j)), phi = min(j, Jc), a linear from a0 at 0 to a1 at pi.
    Cs: C at the points.  Returns the values (no allowance)."""
    ph = np.minimum(np.concatenate([np.arange(nb), np.arange(nb)]), Jc).astype(float); dj = ph[:, None] - ph[None, :]; D = diagD(nb); out = np.zeros(len(thetas)); adot = (a1 - a0) / math.pi
    for k, th in enumerate(thetas):
        a = a0 + adot * th; A = (Cs[k] - np.diag(D)) / om; Aw = A * np.exp(a * dj); H = (Aw + Aw.conj().T) / 2 + np.diag(adot * ph); out[k] = np.linalg.eigvalsh(H)[-1]
    return out


def trig_eval(Lam, nus, th): return np.tensordot(np.exp(1j * nus * th), Lam, axes=(0, 0))


def mu_allowance(Lam, nus, D, om, a0, a1, Jc, h, nb):
    """a rigorous allowance for taking lambda_max at the centre of a cell of width h: lambda_max(H(theta)) <= lambda_max(H(theta_k)) + (h/2)|H'(theta_k)| + (h^2/8) L2,
    with L2 >= |H''| over the cell (norms of the entrywise-modulus matrices of the harmonics, times the largest weights): own formula."""
    ph = np.minimum(np.concatenate([np.arange(nb), np.arange(nb)]), Jc).astype(float); dj = ph[:, None] - ph[None, :]
    wmax = np.exp(np.maximum(a0 * dj, a1 * dj)); adot = abs((a1 - a0) / math.pi)
    L2 = 0.0
    for i, nu in enumerate(nus):
        Aa = np.abs(Lam[i]) * wmax / om
        L2 += nu * nu * np.linalg.norm(Aa, 2) + 2 * adot * abs(nu) * np.linalg.norm(Aa * np.abs(dj), 2) + adot * adot * np.linalg.norm(Aa * dj * dj, 2)
    return L2


def head_system(F, rho, om, nb, harm):
    """C at theta_p = 2 pi p / P, p < P/2 (the period is pi), and its harmonics exp(i nu theta), nu even, |nu| <= harm: returns (nus, Lam) with C(theta) = sum_nu Lam[nu] exp(i nu theta)"""
    H = P // 2; Cs = np.stack([build_C(F, rho, p, nb) for p in range(H)]); Lm = np.fft.fft(Cs, axis=0) / H
    ms = np.arange(-(harm // 2), harm // 2 + 1); return 2 * ms, Lm[ms % H]


def monodromy(Lam, nus, D, om, nsteps, K=28):
    """Phi(pi, 0) of y' = (sum_nu Lam_nu e^(i nu theta) - D) y / om: Taylor steps of order K, the coefficients of A(theta0 + s) from the harmonics"""
    n2 = len(D); h = math.pi / nsteps; M = np.eye(n2, dtype=complex); fac = np.array([math.factorial(m) for m in range(K)], float); ks = np.arange(K)
    for st in range(nsteps):
        th0 = st * h; w = (np.exp(1j * nus * th0)[None, :] * (1j * nus[None, :]) ** ks[:, None]) / fac[:, None] / om
        As = np.tensordot(w, Lam, axes=(1, 0)); As[0] -= np.diag(D) / om
        Ph = [M]; acc = M.copy(); pw = 1.0
        for k in range(K - 1):
            nxt = sum(As[m] @ Ph[k - m] for m in range(k + 1)) / (k + 1); Ph.append(nxt); pw *= h; acc = acc + nxt * pw
        M = acc
    return M


# ------------------------------------------------------------------ commands

def cmd_h2(p36, p48):
    """H2 from a certificate: the radius r of a certificate in the norm sum |f_(j,mu)| rho^j bounds sum_mu |delta_(j,mu)| rho^j for every power; relative to the stored Y"""
    rho, om, Yc, MF = load_centre(p36); a36 = np.abs(Yc).sum(1); j = np.arange(len(a36))
    d = json.load(open(p48)); S = d["S"]; Yre = np.array([[int(x) for x in r] for r in d["Yre"]], dtype=object); Yim = np.array([[int(x) for x in r] for r in d["Yim"]], dtype=object)
    a48f = np.array([sum(math.hypot(float(Yre[i, k]), float(Yim[i, k])) for k in range(Yre.shape[1])) / 2.0 ** S for i in range(Yre.shape[0])])
    a48 = a36 * 0.75 ** j                         # the same Y at the weight 1/48; the 1/48 file is a start, noisy beyond power 50 (1e-19 absolute)
    kappa = float(kw.get("kappa", 1e-4)); r48 = float(kw.get("r48", 5.31e-23)); r36 = float(kw.get("r36", 1.37e-20)); ratio = a48f[:41] / a48[:41]
    say(f"the 1/48 file's sum |Y_j| against the 1/36 file's times (3/4)^j, j <= 40: ratio {ratio.min():.9f} .. {ratio.max():.9f} (the same Y in two scalings)")
    rel48 = r48 / a48; rel36 = r36 / a36
    if mutate == "radius": rel48 = rel48 * 100
    j48 = next(i for i in range(131) if rel48[i] > kappa) - 1; j36 = next(i for i in range(131) if rel36[i] > kappa) - 1
    for i in (40, 50, 60, 63, 64, 65, 80, 90, 97, 98, 100, 110, 120, 128, 130): say(f"  j={i:3d}  sum|Y_j| (1/36) {a36[i]:.3e}   r48/sum|Y_j| (1/48) {rel48[i]:.2e}   r36/sum|Y_j| (1/36) {rel36[i]:.2e}")
    say(f"largest j with a relative {kappa:g}: {j48} from the 1/48 certificate (r = {r48:g}), {j36} from the 1/36 certificate (r = {r36:g})")
    if kw.get("out"):
        import csv
        with open(kw["out"], "w", newline="") as f:
            w = csv.writer(f); w.writerow(["j", "sum_abs_Y_rho36", "rel_1_48_certificate", "rel_1_36_certificate"]); [w.writerow([i, f"{a36[i]:.6e}", f"{rel48[i]:.6e}", f"{rel36[i]:.6e}"]) for i in range(len(a36))]
    ok = j48 == 63 and j36 == 97
    say(("PASS" if ok else "FAIL") + " h2" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def cmd_direct(path):
    """the monodromy of the system on layers 0..JREF (|nu| <= NH) against the head-only monodromies at J0: E = M_ref - (M_head + 0), its four blocks (2-norms), against the note's bounds
    (data/mode_tail.csv rows of this centre: af 0.3, B 0.4, N = inf) for the same J0.  Exit 1 if a measured block is above its bound"""
    import csv
    rho, om, Yc, MF = load_centre(path); F = series_fields(to_grid(Yc, MF), rho, om, MF); JR = int(kw.get("Jref", 120)); NH = int(kw.get("NH", 90)); ns = int(kw.get("steps", 64)); J0s = [int(x) for x in kw.get("J0s", "40,48,56,64,80").split(",")]
    t0 = time.time(); nb = JR + 1; nus, Lam = head_system(F, rho, om, nb, NH); D = diagD(nb); Mr = monodromy(Lam, nus, D, om, ns); say(f"reference J = {JR}, |nu| <= {NH}: |M| = {np.linalg.norm(Mr, 2):.6f}  ({time.time() - t0:.0f} s)")
    Mr2 = monodromy(Lam, nus, D, om, int(ns * 3 // 2)); fl = float(np.abs(Mr - Mr2).max()); say(f"steps {ns} against {ns * 3 // 2}: largest entry difference {fl:.2e} (the resolution of every block below)")
    bounds = {}
    for r in csv.DictReader(open(kw.get("csv", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "mode_tail.csv")))):
        if r["centre"] == "centre_36_m131.json" and r["N"] == "inf" and float(r["af"]) == 0.3 and float(r["B"]) == 0.4 and float(r["kappa"]) == 1e-4 and float(r["q"]) == 0.7 and r["JM"] == "128":
            bounds[int(r["J"])] = {k: float(r[k]) for k in ("eps_th", "eps_ht", "eps_tt", "eps_hh2")}
    ok = True; rows = []; sc = 1e-3 if mutate == "bound" else 1.0
    say("  J0   |E_hh|  bound    ratio |  |E_ht|  bound    ratio |  |E_th|  bound    ratio |  |E_tt|  bound    ratio")
    for J0 in J0s:
        n0 = J0 + 1; idx = np.concatenate([np.arange(n0), nb + np.arange(n0)]); tl = np.setdiff1d(np.arange(2 * nb), idx)
        nu0, Lam0 = head_system(F, rho, om, n0, NH); M0 = monodromy(Lam0, nu0, diagD(n0), om, ns)
        E = {"hh": np.linalg.norm(Mr[np.ix_(idx, idx)] - M0, 2), "ht": np.linalg.norm(Mr[np.ix_(idx, tl)], 2), "th": np.linalg.norm(Mr[np.ix_(tl, idx)], 2), "tt": np.linalg.norm(Mr[np.ix_(tl, tl)], 2)}
        b = bounds[J0]; B = {"hh": b["eps_hh2"] * sc, "ht": b["eps_ht"] * sc, "th": b["eps_th"] * sc, "tt": b["eps_tt"] * sc}; line = f"  {J0:3d}"
        for k in ("hh", "ht", "th", "tt"):
            res = E[k] < fl * 10; okk = E[k] <= B[k] or res; ok &= okk; line += f"  {E[k]:.1e} {B[k]:.1e} {B[k] / max(E[k], 1e-300):.0e}{'*' if res else ' '}{'' if okk else ' FAIL'} |"
            rows.append((J0, k, E[k], B[k]))
        say(line)
    say("(* = below ten times the resolution: unresolved)")
    if kw.get("out"):
        import csv as c2
        with open(kw["out"], "w", newline="") as f: w = c2.writer(f); w.writerow(["J0", "block", "measured", "bound", "resolution"]); [w.writerow([a, b, f"{c:.6e}", f"{d:.6e}", f"{fl:.2e}"]) for a, b, c, d in rows]
    say(("PASS" if ok else "FAIL") + " direct" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def stability_radius(Mq, npts=1440):
    """min over |z| = 1 of sigma_min(z - Mq): the largest delta such that every change of norm <= delta keeps the eigenvalues of Mq off the circle (the best a weighted norm can give for a change measured in the 2-norm).
    A grid of npts and a golden-section refinement around the three lowest; float64, so good to about 1e-13 |Mq| in absolute terms"""
    from scipy.optimize import minimize_scalar
    I = np.eye(len(Mq)); f = lambda t: np.linalg.svd(np.exp(1j * t) * I - Mq, compute_uv=False)[-1]
    ts = np.linspace(0, 2 * math.pi, npts, endpoint=False); v = np.array([f(t) for t in ts]); best = (float(v.min()), float(ts[v.argmin()]))
    for k in np.argsort(v)[:3]:
        r = minimize_scalar(f, bounds=(ts[k] - 2 * math.pi / npts, ts[k] + 2 * math.pi / npts), method="bounded", options=dict(xatol=1e-13))
        if r.fun < best[0]: best = (float(r.fun), float(r.x))
    return best


def split_schur(M, om, keep, line=-0.1):
    """Schur form of M with the eigenvalues for which keep(nu_hat) is true first (nu_hat = nu e^(-line pi / om)); returns the number split off and the compression on the rest, scaled so the line is the unit circle"""
    from scipy.linalg import schur
    sc = math.exp(-line * math.pi / om); T, Z, sd = schur(M, output="complex", sort=lambda x: keep(x * sc)); return sd, T[sd:, sd:] * sc


def weighted_delta(Mq, rps, prec=420):
    """the weighted-norm tolerance of the count, in arb at `prec` bits on the real embedding [[Re, -Im], [Im, Re]] of Mq (float64 entries taken exactly): for each rho' the X of
    X - Mq^H X Mq / rho'^2 = 1 by doubling, C the upper Cholesky factor (own code), a0 = |C Mq C^-1|_2, kC = |C||C^-1|, and delta = (1 - a0) / kC.  Returns rows (rho', a0, kC, delta, |A^(2^k)|)"""
    from flint import arb, arb_mat, ctx
    ctx.prec = prec; n = len(Mq); E = np.block([[Mq.real, -Mq.imag], [Mq.imag, Mq.real]]); m = 2 * n
    Mb = arb_mat(m, m, [arb(float(x)) for x in E.ravel()]); I = arb_mat(m, m, [arb(1) if i == j else arb(0) for i in range(m) for j in range(m)]); rows = []
    for rp in rps:
        A = Mb * (arb(1) / arb(rp)); X = I; Pw = A
        for it in range(16):
            X = X + Pw.transpose() * X * Pw; Pw = Pw * Pw
            if max(abs(float(v.mid())) for v in Pw.entries()) < 1e-60 * 0 + 1e-45 and it > 3: break
        # lower Cholesky X = L L^T by rows
        L = [[arb(0)] * m for _ in range(m)]; Xe = X.tolist()
        for i in range(m):
            for j in range(i + 1):
                t = Xe[i][j] - sum((L[i][k] * L[j][k] for k in range(j)), arb(0))
                L[i][j] = t.sqrt() if i == j else t / L[j][j]
        Lm = arb_mat(m, m, [L[i][j] for i in range(m) for j in range(m)]); C = Lm.transpose(); Ci = C.inv()
        B = C * Mb * Ci; f = lambda Z: np.array([float(v.mid()) for v in Z.entries()]).reshape(m, m)
        a0 = float(np.linalg.norm(f(B), 2)); kC = float(np.linalg.norm(f(C), 2) * np.linalg.norm(f(Ci), 2)); pn = max(abs(float(v.mid())) for v in Pw.entries())
        rows.append((rp, a0, kC, (1 - a0) / kC if a0 < 1 else 0.0, pn))
    return rows


def quotient_budget(M, om, nsplit, line=-0.1, rhos=None):
    """the change of the quotient the weighted norm tolerates.  Multipliers nu of M (|nu| = exp(Re lambda pi / om)); the nsplit outside the line's circle |nu| > e^(line pi / om) are split off by a
    Schur form, Mq is the compression on the rest, scaled by e^(-line pi / om) so the circle is the unit circle.  For rho' in (r(Mq), 1): X - Mq^H X Mq / rho'^2 = 1, X = C^H C, a0 = |C Mq C^-1|_2
    (computed directly), kC = |C||C^-1|, and delta = (1 - a0) / kC.  Returns the table over rho' and the multipliers outside"""
    from scipy.linalg import schur, solve_discrete_lyapunov, cholesky
    sc = math.exp(-line * math.pi / om); nu = np.linalg.eigvals(M); outside = np.sort(np.abs(nu))[::-1]
    T, Z, sdim = schur(M, output="complex", sort=lambda x: abs(x) > 1 / sc); Mq = T[sdim:, sdim:] * sc; rq = float(np.abs(np.diag(Mq)).max())
    rows = []
    for rp in (rhos if rhos is not None else [min(0.99, rq + f * (1 - rq)) for f in (0.1, 0.25, 0.5, 0.75, 0.9, 0.97)]):
        try:
            X = solve_discrete_lyapunov((Mq / rp).conj().T, np.eye(len(Mq))); X = (X + X.conj().T) / 2; C = cholesky(X).astype(complex)
            Ci = np.linalg.inv(C); a0 = float(np.linalg.norm(C @ Mq @ Ci, 2)); kC = float(np.linalg.norm(C, 2) * np.linalg.norm(Ci, 2)); rows.append((rp, a0, kC, (1 - a0) / kC if a0 < 1 else 0.0))
        except Exception as e: rows.append((rp, float("nan"), float("nan"), 0.0))
    return sdim, outside, rq, rows


def cmd_margin(path):
    """delta_allowed for the solution of the centre, from the head J, |nu| <= N: the multipliers outside the line's circle, the quotient by them, and the change of the quotient the count tolerates"""
    rho, om, Yc, MF = load_centre(path); F = series_fields(to_grid(Yc, MF), rho, om, MF); J = int(kw.get("J", 80)); N = int(kw.get("N", 61)); ns = int(kw.get("steps", 64)); claim = int(kw.get("claim", 5))
    t0 = time.time(); nb = J + 1; nus, Lam = head_system(F, rho, om, nb, N - 1 if N % 2 else N); D = diagD(nb); M = monodromy(Lam, nus, D, om, ns); say(f"J = {J}, |nu| <= {nus.max()}: |M| = {np.linalg.norm(M, 2):.4f} ({time.time() - t0:.0f} s)")
    sdim, outside, rq, rows = quotient_budget(M, om, claim)
    lam = np.log(np.linalg.eigvals(M) * -1 + 0j) * om / math.pi; lam = lam[np.argsort(-lam.real)][:8]
    say(f"multipliers outside the circle {math.exp(-0.1 * math.pi / om):.4f}: {sdim}  (the claim is {claim});  |nu| largest: {', '.join(f'{x:.4g}' for x in outside[:7])}")
    say("lambda (mod 2 i om): " + ", ".join(f"{z.real:.6f}{z.imag:+.4f}i" for z in lam))
    s3, Mq3 = split_schur(M, om, lambda x: abs(x) > 1 and abs(x.imag) < 1e-6 * abs(x)); s5, Mq5 = split_schur(M, om, lambda x: abs(x) > 1)
    say(f"quotients: by the real multipliers outside ({s3}: the three closed forms), by all outside ({s5}); spectral radius of the rest, scaled to the line: {max(abs(np.linalg.eigvals(Mq3)[np.abs(np.linalg.eigvals(Mq3)) < 1])):.4f} (3), {rq:.4f} (5)")
    for nm, Mq, cnt in (("M itself", M * math.exp(0.1 * math.pi / om), 0), ("quotient by 3", Mq3, 3), ("quotient by 5", Mq5, 5)):
        b, t = stability_radius(Mq); nrm = np.linalg.norm(Mq, 2); pw = max(np.linalg.norm(np.linalg.matrix_power(Mq / max(1.0, 1.0), k), 2) for k in (1, 2, 4, 8, 16, 32)) if cnt == 5 else float("nan")
        say(f"  stability radius min_|z|=1 sigma_min(z - {nm}): {b:.3e} at angle {t:.4f}   (|Mq| = {nrm:.3e}; largest |Mq^k|, k <= 32: {pw:.2e})")
        if cnt == 5: beta5 = b
        if cnt == 3: beta3 = b
        if cnt == 0: beta0 = b
    say("  float64 Lyapunov solve of the 5-quotient (nan: X is not positive definite in float64, as the transient growth |Mq^k| = 1e9 makes cond X about 1e19):")
    for r in rows: say(f"    rho' {r[0]:.4f}  a0 {r[1]:.5f}  kC {r[2]:.3e}  delta {r[3]:.3e}")
    prec = int(kw.get("prec", 256)); wd = weighted_delta(Mq5, [float(x) for x in kw.get("wd", "0.6,0.8,0.9").split(",")], prec) if kw.get("wd", "0.6,0.8,0.9") else []
    say(f"  arb at {prec} bits, the quotient by 5 as float64 numbers taken exactly:")
    for r in wd: say(f"    rho' {r[0]:.4f}  a0 {r[1]:.9f}  kC=|C||C^-1| {r[2]:.3e}  delta=(1-a0)/kC {r[3]:.3e}  (|A^(2^k)| at the last doubling {r[4]:.1e})")
    best = max([r[3] for r in wd] + [0.0])
    if mutate == "delta": best = best * 1e3
    say(f"stability radius of the quotient by 5, {beta5:.3e}; the weighted norm gives {best:.3e}, {beta5 / max(best, 1e-300):.0f} times less (the weighted norm cannot beat the radius)")
    ok = sdim == claim and 0 < best <= beta5 * (1 + 1e-6)
    if kw.get("out"):
        import csv
        with open(kw["out"], "w", newline="") as f:
            w = csv.writer(f); w.writerow(["J", "N", "quantity", "value"])
            for q, v in (("outside_circle", sdim), ("norm_M", float(np.linalg.norm(M, 2))), ("spectral_radius_rest", rq), ("stability_radius_M", beta0), ("stability_radius_quotient3", beta3), ("stability_radius_quotient5", beta5),
                         ("weighted_delta_best", best)) + tuple((f"weighted_a0_rho{r[0]}", r[1]) for r in wd) + tuple((f"weighted_kC_rho{r[0]}", r[2]) for r in wd) + tuple((f"weighted_delta_rho{r[0]}", r[3]) for r in wd): w.writerow([J, N, q, f"{v:.6e}" if isinstance(v, float) else v])
    say(("PASS" if ok else "FAIL") + " margin" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def centre_norms(path, xs, nmax=400, Pg=2048, cut=130):
    """sums of moduli sum_(j,mu) |f_(j,mu)| x^j (scaled coefficients: x = rho'/rho) of the centre's Y and of c, W, Z, G made from the centre as a polynomial (Y_j = 0 beyond 130), with every power
    to nmax (they do not stop at 130), on a theta grid of Pg points.  Returns the norms for each x and the per-power sums (needed for the sources beyond power 130)."""
    global P
    P0 = P; P = Pg
    try:
        rho, om, Yc, MF = load_centre(path, cut); Yv = np.zeros((nmax + 1, Pg), complex); Yv[:cut + 1] = to_grid(Yc, MF).T; F = series_fields(Yv.T.copy(), rho, om, MF)
    finally: P = P0
    return rho, om, F


def fsum(Fv, MF=None, Pg=2048):
    """per power sum over mu of |f_(j,mu)| of a field given by its values on the theta grid (P, powers): coefficients by FFT"""
    C = np.fft.fft(Fv, axis=0) / Fv.shape[0]; return np.abs(C).sum(0)


def cmd_tailh3(path):
    """a bound on the powers beyond J0 = 130 of the true Y by a contraction at the weight rho' = x rho (x > 1), from the 1/36 certificate (radius r_t in the rho-norm) and the centre's norms:
    the true Y* = Y + e, e = e_L (powers <= 130, |e_L|_rho <= r_t, so |e_L|_rho' <= r_t x^130) + e_H (powers > 130).  e_H is a fixed point of T(V) = P_(>J) [K(Y + e_L + V) - Y], K = A c B c.
    With L_H the contraction constant on the powers > J (A_Banach: |A| <= 1/(2j+1), |B| <= 1/rho', |I f| <= rho'/2 |Y| |f| / (J+2)), s = |P_(>J) K(Y)|_rho' from the centre's G,
    R = (s + L_gen |e_L|)/(1 - L_H(|e_L| + R)).  Arithmetic: the norms are float64 sums of moduli times 1 + 1e-6; the algebra is in arb.  The decay it proves: the sum over mu of |Y*_(j,mu)| rho^j <= R x^-j for j > J."""
    from flint import arb, ctx
    ctx.prec = 200; J = int(kw.get("J", 130)); planted = "planted" in kw; rho, om, F = centre_norms(path, None, int(kw.get("nmax", 400)), int(kw.get("Pg", 2048)), J if planted else 130); rt = arb(0 if planted else kw.get("rt", "1.37e-20")); infl = arb("1.000001"); xs = [float(v) for v in kw.get("xs", "1.0,1.1,1.2,1.25,1.3,1.35").split(",")]
    n = F["Y"].shape[1]; ps = {k: fsum(F[k]) for k in ("Y", "c", "W", "Z", "G")}; j = np.arange(n); rows = []; ok = True
    say(f"centre fields to power {n - 1}; sum_mu |G_j| at j = 131, 200, 300: {ps['G'][131]:.2e}, {ps['G'][200]:.2e}, {ps['G'][300]:.2e}; |c|_rho = {ps['c'].sum():.4f}")
    say("  x    rho'     |Y|     |c|     |Z|      |G|        s            L_H(J=130)   R=|Y*_>130|_rho'    Delta_c      Delta_G     eps_L=rt x^130   decay Q'=1/x   closes")
    for x in xs:
        wx = x ** j; N = {k: float((ps[k] * wx).sum()) for k in ps}; rp = arb(1) / arb(36) * arb(x); xa = arb(x)
        Ny, Nc, Nz, Ng = [arb(N[k]) * infl for k in ("Y", "c", "Z", "G")]
        s = arb(float((ps["G"][J + 1:] * wx[J + 1:] / (2 * j[J + 1:] + 1)).sum())) * infl
        if mutate == "nosource": s = arb(0)
        epsL = rt * xa ** J; R = arb(0); closes = False
        for it in range(60):
            eps = epsL + R; Phi = ((rp * (2 * Ny * eps + eps * eps)) / 4).exp(); Nc_t = Nc * Phi; Ny_t = Ny + eps; Nw_t = Nc_t * Ny_t; Nz_t = Nw_t / rp; Ng_t = Nc_t * Nz_t
            Ng_t = (Ng + Nc * (Phi - 1) * Nz_t + Nc * (Nz_t - arb(N["Z"])) if False else Ng_t)
            LH = Nc_t * Nc_t / rp / (2 * J + 3) + rp / 2 * Ny_t / (J + 2) * (Nc_t * Nz_t + Nc_t * Nc_t * Ny_t / rp) / (2 * J + 5)
            Lg = (Nc_t * Nz_t * rp / 2 * Ny_t + Nc_t / rp * (Nc_t * rp / 2 * Ny_t * Ny_t + Nc_t)) / (2 * J + 3)
            if LH >= 1: break
            Rn = (s + Lg * epsL) / (1 - LH)
            if Rn <= R * (1 + arb("1e-12")) and it > 3: R = Rn; closes = True; break
            R = Rn
        eps = epsL + R; Phi = ((rp * (2 * Ny * eps + eps * eps)) / 4).exp(); Dc = Nc * (Phi - 1); Dw = Dc * (Ny + eps) + Nc * Phi * eps; Dz = Dw / rp; Dg = Dc * (arb(N["Z"]) * infl + Dz) + Nc * Phi * Dz
        rows.append((x, closes, float(rp * 36 * 0 + 1 / (1 / 36 * x)) if False else x / 36, N, float(s.mid()), float(LH.mid()) if LH < 1e9 else float("inf"), float(R.upper()) if closes else float("nan"), float(Dc.upper()) if closes else float("nan"), float(Dg.upper()) if closes else float("nan"), float(epsL.upper())))
        say(f"  {x:.3f}  1/{36 / x:.2f}  {N['Y']:7.2f} {N['c']:6.3f} {N['Z']:8.2f} {N['G']:9.2f}  {float(s.mid()):.3e}   {float(LH.mid()):.4f}   {float(R.upper()) if closes else float('nan'):.3e}   {float(Dc.upper()) if closes else float('nan'):.2e}   {float(Dg.upper()) if closes else float('nan'):.2e}   {float(epsL.upper()):.2e}   {1 / x:.4f}   {'yes' if closes else 'NO'}")
    if planted:
        rho, om, Yc, MF = load_centre(path, 130); at = np.abs(Yc).sum(1); bad = 0
        for r in rows:
            if r[1]:
                actual = float((at[J + 1:] * r[0] ** np.arange(J + 1, 131)).sum()); okx = actual <= r[6]; bad += not okx; say(f"  planted x = {r[0]:.3f}: actual |Y_(>{J})|_rho' = {actual:.3e} <= R = {r[6]:.3e}  {'ok' if okx else 'FAIL'}")
        ok = bad == 0 and any(r[1] for r in rows); say(("PASS" if ok else "FAIL") + " tailh3 planted" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1
    if kw.get("out"):
        import csv
        with open(kw["out"], "w", newline="") as f:
            w = csv.writer(f); w.writerow(["x", "closes", "rho_prime_over_rho", "norm_Y", "norm_c", "norm_Z", "norm_G", "s", "L_H", "R", "Delta_c", "Delta_G", "eps_L"])
            for r in rows: w.writerow([f"{r[0]:.3f}", r[1], f"{r[0]:.3f}", f"{r[3]['Y']:.6e}", f"{r[3]['c']:.6e}", f"{r[3]['Z']:.6e}", f"{r[3]['G']:.6e}", f"{r[4]:.6e}", f"{r[5]:.6e}", f"{r[6]:.6e}", f"{r[7]:.6e}", f"{r[8]:.6e}", f"{r[9]:.6e}"])
    best = max([r[0] for r in rows if r[1]] + [0.0])
    say(f"largest x that closes: {best:.3f}, so the decay proved is Q' = 1/x = {1 / best if best else float('nan'):.4f} per power (the note assumes 0.70; the fields fall by 0.686)")
    ok = best > 1.0
    say(("PASS" if ok else "FAIL") + " tailh3" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def log_integral(Lam, nus, D, om, a0, a1, Jc, nth, extra=0.0):
    """I = integral over [0, pi] of mu(theta) <= sum over nth cells of (lambda_max of H at the cell's centre + allowance + extra) h, H = Herm(W A W^-1) + a' diag phi, W = diag exp(a(theta) phi(j)),
    phi = min(j, Jc), a linear from a0 to a1; allowance = (h/2)|H'(centre)| + (h^2/8) L2 (Weyl and Taylor), |H'| by the Schur test bound sqrt(row sum col sum), L2 from the harmonics (own formula).
    Returns I and the table of the cell values."""
    n2 = len(D); nb = n2 // 2; ph = np.minimum(np.concatenate([np.arange(nb), np.arange(nb)]), Jc).astype(float); dj = ph[:, None] - ph[None, :]; adot = (a1 - a0) / math.pi; h = math.pi / nth
    L2 = mu_allowance(Lam, nus, D, om, a0, a1, Jc, h, nb); vals = np.zeros(nth)
    for k in range(nth):
        th = (k + 0.5) * h; a = a0 + adot * th; E = np.exp(a * dj); A = (trig_eval(Lam, nus, th) - np.diag(D)) / om; Aw = A * E; H = (Aw + Aw.conj().T) / 2 + np.diag(adot * ph)
        dA = np.tensordot(1j * nus * np.exp(1j * nus * th), Lam, axes=(0, 0)) / om; dAw = E * (dA + adot * dj * A); Hd = np.abs((dAw + dAw.conj().T) / 2); nd = math.sqrt(Hd.sum(0).max() * Hd.sum(1).max())
        vals[k] = np.linalg.eigvalsh(H)[-1] + h / 2 * nd + h * h / 8 * L2 + extra
    I = float(vals.sum() * h)
    if mutate == "halve": I = I / 2
    return I, vals


def planted_system(rng, n=12, harm=2, scale=1.0):  # n = 2 * layers (h then k)
    """a planted theta-dependent system with a known monodromy (by tight Taylor steps), non-normal, with the structure of the real one: a strong diagonal -D, lower couplings, and a few upward ones"""
    nus = np.arange(-harm, harm + 1, 2); Lam = np.zeros((len(nus), n, n), complex); D = diagD(n // 2)
    for i, nu in enumerate(nus):
        for r in range(n):
            for c in range(n):
                if c <= r + 1: Lam[i, r, c] = scale * (rng.normal() + 1j * rng.normal()) * 0.6 ** abs(r - c) * (0.5 if nu else 1.0)
    return nus, Lam, D


def cmd_selftest():
    rng = np.random.default_rng(11); ok = True
    from scipy.linalg import expm
    n = 10; S = rng.normal(size=(n, n)); S = (S + S.T) / 2; S = S / np.linalg.norm(S, 2) * 3
    I, _ = log_integral(S[None] + 0j, np.array([0]), np.zeros(n), 1.0, 0.0, 0.0, n, 60); true = np.linalg.norm(expm(math.pi * S), 2)
    t1 = math.exp(I) >= true * (1 - 1e-9) and math.exp(I) <= true * (1 + 1e-6)
    say(f"planted 1 (symmetric, constant): e^I = {math.exp(I):.6e}, |exp(pi A)| = {true:.6e}  {'ok' if t1 else 'FAIL'}"); ok &= t1
    nus, Lam, D = planted_system(rng, scale=3.0); om = 1.3; Mtrue = monodromy(Lam, nus, D, om, 24, 30); tn = np.linalg.norm(Mtrue, 2)
    I, _ = log_integral(Lam, nus, D, om, 0.0, 0.0, 6, 200); t2 = math.exp(I) >= tn * (1 - 1e-9) and math.exp(I) <= tn * 1e3
    say(f"planted 2 (theta-dependent, non-normal): e^I = {math.exp(I):.4e} >= |M| = {tn:.4e} (and within 1e3)  {'ok' if t2 else 'FAIL'}"); ok &= t2
    J = 2; Jc = J + 1; af = 0.5; I1, _ = log_integral(Lam, nus, D, om, 0.0, af, Jc, 200); idx_t = np.arange(J + 1, 6); bound = math.exp(-af * (J + 1) + I1)
    idx = np.concatenate([idx_t, 6 + idx_t]); tail_rows = np.linalg.norm(Mtrue[idx, :], 2); t3 = bound >= tail_rows
    say(f"planted 3 (weighted, rows beyond J = {J}): |P_>J M| = {tail_rows:.3e} <= e^(-a (J+1) + I1) = {bound:.3e}  {'ok' if t3 else 'FAIL'}"); ok &= t3
    Q, _ = np.linalg.qr(rng.normal(size=(8, 8))); Mq = Q @ np.diag([0.5, 0.3, -0.2, 0.1, 0.4, -0.45, 0.2, 0.0]) @ Q.T + np.triu(rng.normal(size=(8, 8)), 1) * 20 * 0
    Mj = np.array([[0.5, 1e3], [0.0, 0.5]], complex); beta, _ = stability_radius(Mj); exact = (math.sqrt(1e6 + 4 * 0.25) - 1e3) / 2; wdl = weighted_delta(Mj, [0.6, 0.8, 0.9], 200); best = max(r[3] for r in wdl)
    if mutate == "delta": best = best * 10
    t4 = abs(beta - exact) < 1e-9 * exact + 1e-12 and 0 < best <= beta * (1 + 1e-9) and best > beta / 100
    say(f"planted 4 (Jordan block [[.5, 1e3], [0, .5]]): stability radius {beta:.6e} (exact {exact:.6e}); weighted-norm tolerance {best:.3e} <= radius, within 100  {'ok' if t4 else 'FAIL'}"); ok &= t4
    d5, a5 = 0.1, 0.9; rs = lambda e: float(max(abs(np.linalg.eigvals(np.array([[a5, e], [e, 0.0]]))))); lhs = lambda e: (0.0 if mutate == "noproduct" else e * e / (1 - 0.0)); e1, e2 = 0.30, 0.35
    t5 = rs(e1) < 1 and lhs(e1) <= d5 and rs(e2) >= 1 and not lhs(e2) <= d5
    say(f"planted 5 ((*) is sharp for [[0.9, e], [e, 0]]): e = {e1}: radius {rs(e1):.4f}, (*) side {lhs(e1):.3f} <= {d5}; e = {e2}: radius {rs(e2):.4f} >= 1, (*) side {lhs(e2):.3f} > {d5}  {'ok' if t5 else 'FAIL'}"); ok &= t5
    say(("PASS" if ok else "FAIL") + " selftest" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def cmd_lognorm(path):
    """own log norm bound for the head systems J (layers 0..J, |nu| <= NH) at a = 0 and at the profile 0 -> af (weights flat from power J + 1), against |M_J| (the true monodromy of the head) and against the note's
    values for the whole system (I0 = 8.761, I1 = 11.15 to 11.2: they include the tail and the data slack, so they must be above mine).  Also the tail block's true largest Hermitian eigenvalue against the
    note's Gershgorin value d = -21.4 (rows from 129)."""
    rho, om, Yc, MF = load_centre(path); Jl = [int(x) for x in kw.get("Js", "80,112").split(",")]; af = float(kw.get("af", 0.3)); nth = int(kw.get("nth", 1200)); NH = int(kw.get("NH", 90)); ok = True
    nbt = int(kw.get("nbt", 330)); F = series_fields(to_grid(Yc, MF), rho, om, MF) if nbt <= 131 else None
    Yv = np.zeros((nbt + 1, P), complex); Yv[:131] = to_grid(Yc, MF).T; Fx = series_fields(Yv.T.copy(), rho, om, MF); t0 = time.time()
    lm = []
    for p in np.linspace(0, P // 2 - 1, 12).astype(int):
        C = build_C(Fx, rho, p, nbt); A = (C - np.diag(diagD(nbt))) / om; n = nbt; ix = np.concatenate([np.arange(129, n), n + np.arange(129, n)]); lm.append(lam_max_herm(A[np.ix_(ix, ix)]))
    d_note = float(kw.get("d", -21.4)); say(f"tail block (rows 129..{nbt - 1}, truncated there): largest Hermitian eigenvalue over 12 theta: {max(lm):.2f}; the note's Gershgorin value {d_note} (must be above): {'ok' if max(lm) <= d_note else 'FAIL'}  ({time.time() - t0:.0f} s)"); ok &= max(lm) <= d_note
    out_rows = []
    for J in Jl:
        nb = J + 1; nus, Lam = head_system(Fx, rho, om, nb, NH); D = diagD(nb); Mj = monodromy(Lam, nus, D, om, 64); tn = float(np.linalg.norm(Mj, 2))
        I0, _ = log_integral(Lam, nus, D, om, 0.0, 0.0, nb, nth); I1, _ = log_integral(Lam, nus, D, om, 0.0, af, J + 1, nth); okj = math.exp(I0) >= tn and I0 <= 8.761; out_rows += [["norm_M_J", J, f"{tn:.4f}"], ["own_I0", J, f"{I0:.4f}"], ["own_I1_af", J, f"{I1:.4f}"], ["bound_eps_th_head_only", J, f"{math.exp(-af * (J + 1) + I1):.4e}"]]
        say(f"J = {J}: |M_J| = {tn:.2f} (ln {math.log(tn):.4f}); own I0 = {I0:.4f} (e^I0 = {math.exp(I0):.1f}); note's whole-system I0 = 8.761; own I1 (a: 0 -> {af}) = {I1:.4f} (note: 11.2); e^(-a (J+1) + I1) = {math.exp(-af * (J + 1) + I1):.3e}  {'ok' if okj else 'FAIL'}  ({time.time() - t0:.0f} s)"); ok &= okj
    sec = int(kw.get("sec", 0))
    if sec:
        Jx = int(kw.get("Jsec", 112)); nus, Lam = head_system(Fx, rho, om, sec, NH); Is, _ = log_integral(Lam, nus, diagD(sec), om, 0.0, af, Jx + 1, nth); okj = Is <= float(kw.get("note_I1", 11.271))
        say(f"finite section of {sec} layers (the centre as a polynomial beyond power 130), profile 0 -> {af} flat from {Jx + 1}: I1 = {Is:.4f} against the note's whole-system {kw.get('note_I1', 11.271)} (must be below)  {'ok' if okj else 'FAIL'}"); ok &= okj; out_rows.append(["section_I1_af", sec, f"{Is:.4f}"])
    if kw.get("out"):
        import csv
        with open(kw["out"], "w", newline="") as f:
            w = csv.writer(f); w.writerow(["quantity", "J", "value"]); w.writerow(["tail_block_lambda_max", "", f"{max(lm):.4f}"]); [w.writerow(r) for r in out_rows]
    say(("PASS" if ok else "FAIL") + " lognorm" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def closed_modes(F, rho, om, MF, nb, Yc):
    """the three exact modes at theta = 0 as vectors (h_j, k_j / s_j), j < nb, scaled coefficients, from proof/A_all_modes_second.md section 2 (own code):
    0: (i mu om Y, i mu om Z);  1: (G, (2j + 2 + i mu om) Z);  2: (d_u Y - zeta G / 4, d_u Z - zeta d_u W / 2), (1 + om d_theta) zeta = Y_0^2, (d_u f)_j = (j + 1) f_(j+1) / rho.
    Values at theta = 0 are sums over mu of the coefficients; derivatives in theta by the grid's Fourier coefficients."""
    nmax = F["Y"].shape[1]; mu = np.arange(-MF, MF + 1)[None, :]; jj = np.arange(nmax)[:, None]
    def val(Cc): return Cc.sum(1)
    Cy, Cz, Cg, Cw = [from_grid(F[k], MF) for k in ("Y", "Z", "G", "W")]
    def dth(Cc): return val(1j * mu * om * Cc)
    h0 = dth(Cy); k0 = dth(Cz); h1 = val(Cg); k1 = (2 * np.arange(nmax) + 2) * val(Cz) + dth(Cz)
    y0sq = np.convolve(Cy[0], Cy[0])[MF:3 * MF + 1]; nu = np.arange(-MF, MF + 1); zeta0 = (y0sq / (1 + 1j * nu * om)).sum()
    du = lambda v: np.concatenate([(np.arange(1, nmax)) / rho * v[1:], [0]])
    h2 = du(val(Cy)) - zeta0 * val(Cg) / 4; k2 = du(val(Cz)) - zeta0 * du(val(Cw)) / 2
    s = np.sqrt(2 * (np.arange(nmax) + 1) / rho); out = []
    for h, k in ((h0, k0), (h1, k1), (h2, k2)): out.append(np.concatenate([h[:nb], k[:nb] / s[:nb]]))
    return out


def cmd_oblique(path):
    """the three closed forms as eigenvectors of the head monodromy (residual |M y - nu y| / |y|, nu = -exp(lambda pi / om)) and their share beyond the power J (the oblique term of proof/A_all_modes_second.md
    section 6 is that share times |R+||R^H M W|)"""
    rho, om, Yc, MF = load_centre(path); om = om + (1e-3 if mutate == "omega" else 0.0); Yv = np.zeros((131, P), complex); Yv[:] = to_grid(Yc, MF).T; F = series_fields(Yv.T.copy(), rho, om, MF); Jh = int(kw.get("J", 112)); nb = Jh + 1; NH = int(kw.get("NH", 90))
    nus, Lam = head_system(F, rho, om, nb, NH); M = monodromy(Lam, nus, diagD(nb), om, 64); modes = closed_modes(F, rho, om, MF, nb, Yc); ok = True
    resid = []
    for i, y in enumerate(modes):
        nu = -math.exp(i * math.pi / om); res = np.linalg.norm(M @ y - nu * y) / np.linalg.norm(y); resid.append(float(res)); ok &= res < 1e-6
        yy = np.concatenate([np.arange(nb), np.arange(nb)]); say(f"mode {i}: |M y - nu y| / |y| = {res:.2e}  (|y| = {np.linalg.norm(y):.3e}, nu = {nu:.4f})")
    from scipy.linalg import schur
    sc = math.exp(0.1 * math.pi / om); T, Z, sd = schur(M, output="complex", sort=lambda x: abs(x) > 1 / sc); t12 = float(np.linalg.norm(T[:sd, sd:], 2)); say(f"Schur: {sd} outside; |T12| (rest -> modes) = {t12:.3e}")
    shares = []
    for Jc in (64, 72, 80, 88, 96, 104, 112, 120, 128):
        nbc = Jc + 1; full = [np.concatenate([m[:nb], m[nb:]]) for m in modes]
        sh = []
        for m in closed_modes(F, rho, om, MF, 130, Yc):
            n0 = 130; hh, kk = m[:n0], m[n0:]; sh.append(math.sqrt((np.abs(hh[Jc + 1:]) ** 2).sum() + (np.abs(kk[Jc + 1:]) ** 2).sum()) / math.sqrt((np.abs(hh) ** 2).sum() + (np.abs(kk) ** 2).sum()))
        shares.append((Jc, max(sh), max(sh) * t12)); say(f"  J = {Jc:3d}: share of the closed forms beyond J: {sh[0]:.2e}, {sh[1]:.2e}, {sh[2]:.2e};  largest share * |T12| = {max(sh) * t12:.2e}")
    if kw.get("out"):
        import csv
        with open(kw["out"], "w", newline="") as f:
            w = csv.writer(f); w.writerow(["kind", "J", "value", "oblique_estimate"]); [w.writerow(["residual_mode", Jh, f"{r:.4e}", ""]) for r in resid]; w.writerow(["norm_T12", Jh, f"{t12:.4e}", ""])
            [w.writerow(["share_beyond_J", a, f"{b:.4e}", f"{c:.4e}"]) for a, b, c in shares]
    say(("PASS" if ok else "FAIL") + " oblique" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def cmd_sens(path):
    """mode_tail.py's bound with H2 and H3 replaced (the module is imported and two of its functions wrapped; nothing is edited):
    --abs=R  H2: the slack of the stored Y at power j is R (the radius of a certificate in the rho-norm) instead of KAPPA times the sums of moduli, for the powers of the stored centre (kappa_j = R / sum|Y_j|, the same factor for the weighted sums);
    --tailmult=m  H3: every sequence beyond the exact block's last stored power is multiplied by m (a proved envelope starts above the stored value; --q is the proved decay).
    Prints the left side of (*) for --Js, --Ns.  Pass the options of mode_tail (--q, --JM, --nth, --kappa) as usual."""
    for o, v in (("JM", "128"), ("nth", "1200")):
        if "--" + o not in " ".join(sys.argv): sys.argv.append(f"--{o}={v}")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import mode_tail as mt
    rho, om, Yc, MF = load_centre(path); ysum = np.abs(Yc).sum(1); R = float(kw["abs"]) if "abs" in kw else None; mult = float(kw.get("tailmult", 1.0)); orig_seq = mt.sequences; orig_slack = mt.slack_series
    def slack(Ys, S, rho_):
        n = len(Ys); dl = mt.KAPPA * Ys
        if R is not None:
            kj = np.full(n, mt.KAPPA); kj[:len(ysum)] = R / np.maximum(ysum, 1e-300); dl = kj * Ys
        Ed = (np.convolve(Ys, dl)[:n] + 0.5 * np.convolve(dl, dl)[:n]) * mt.INF; e = np.zeros(n); e[0] = 1.0
        for j in range(1, n): e[j] = rho_ / (2 * j) * float(np.dot(Ed[:j], e[j - 1::-1])) * mt.INF
        e[0] = 0.0; Dc = np.convolve(S["c"], e)[:n] * mt.INF; DW = (np.convolve(Dc, Ys + dl)[:n] + np.convolve(S["c"], dl)[:n]) * mt.INF; DZ = np.zeros(n); DZ[:-1] = DW[1:] / rho_ * mt.INF
        DG = (np.convolve(Dc, S["Z"] + DZ)[:n] + np.convolve(S["c"], DZ)[:n]) * mt.INF; return dict(Y=dl, c=Dc, W=DW, Z=DZ, G=DG)
    def seq(F, MF_, JF, rho_, sig, n):
        tot, Ym, out = orig_seq(F, MF_, JF, rho_, sig, n); lim = JF - 2
        for D in (tot, Ym, out):
            for k in D: D[k] = D[k].copy(); D[k][lim + 1:] *= mult
        return tot, Ym, out
    mt.slack_series = slack; mt.sequences = seq
    Js = [int(x) for x in kw.get("Js", "112").split(",")]; Ns = [None if x == "inf" else int(x) for x in kw.get("Ns", "inf").split(",")]
    rows = mt.run_all(path, Js, Ns, float(kw.get("af", 0.3)), float(kw.get("B", 0.4)))
    comb = [r["comb"] for r in rows]; say(f"(*) left side: {', '.join(f'J={r['J']} N={r['N']}: {r['comb']:.3e}' for r in rows)}")
    if kw.get("out"):
        import csv
        new = not os.path.exists(kw["out"])
        with open(kw["out"], "a", newline="") as f:
            w = csv.writer(f)
            if new: w.writerow(["label", "J", "N", "af", "B", "q", "abs", "tailmult", "kappa", "eps_th", "eps_ht", "eps_hh2", "eps_delta", "comb"])
            for r in rows: w.writerow([kw.get("label", ""), r["J"], r["N"], r["af"], r["B"], r["q"], kw.get("abs", ""), mult, r["kappa"], f"{r['eps_th']:.6e}", f"{r['eps_ht']:.6e}", f"{r['eps_hh2']:.6e}", f"{r['eps_delta']:.6e}", f"{r['comb']:.6e}"])
    return 0


def cmd_own(path):
    """own C(theta) (series in u at each theta of a pseudo-spectral grid, matrices from Toeplitz products) against mode_second.lam_nu summed over the harmonics at four values of theta, J layers, |nu| <= NU:
    the largest entry difference over the largest entry.  Exit 1 above 1e-12.  (--mutate=drop leaves the c h term out of the k equation of my matrices.)"""
    rho, om, Yc, MF = load_centre(path); F = series_fields(to_grid(Yc, MF), rho, om, MF); J = int(kw.get("J", 16)); NU = int(kw.get("NU", 60)); n = J + 1
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sv = sys.argv; sys.argv = ["x", "--direct"]
    import mode_second as ms
    sys.argv = sv; ms.kw["direct"] = "1"; Fm = ms.fld(path); Lam = ms.lam_nu(Fm, J, NU); s = np.concatenate([np.ones(n), np.sqrt(2 * (np.arange(n) + 1) / rho)]); nus = np.arange(-NU, NU + 1); worst = 0.0
    for p in (0, 37, 100, 201):
        th = 2 * math.pi * p / P; C = build_C(F, rho, p, n); Cn = np.zeros((2 * n, 2 * n), complex)
        for r in range(2):
            for c in range(2): Cn[r * n:(r + 1) * n, c * n:(c + 1) * n] = (Lam[r, c] * np.exp(1j * nus * th)[None, None, :]).sum(-1)
        Cn = (Cn * s[None, :]) / s[:, None]; err = float(np.abs(C - Cn).max()); sc = float(np.abs(Cn).max()); worst = max(worst, err / sc)
        say(f"  theta = 2 pi {p}/{P}: largest entry {sc:.4f}, largest difference {err:.2e}  (relative {err / sc:.1e})")
    if kw.get("out"):
        import csv
        with open(kw["out"], "w", newline="") as f: w = csv.writer(f); w.writerow(["J", "NU", "largest_relative_difference"]); w.writerow([J, NU, f"{worst:.4e}"])
    ok = worst < 1e-12; say(("PASS" if ok else "FAIL") + f" own: largest relative difference {worst:.1e}" + (f" (mutation {mutate})" if mutate else "")); return 0 if ok else 1


def main():
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    if not arg: print(__doc__); return 2
    c = arg[0]
    if c == "selftest": return cmd_selftest()
    if c == "h2": return cmd_h2(arg[1], arg[2])
    if c == "direct": return cmd_direct(arg[1])
    if c == "margin": return cmd_margin(arg[1])
    if c == "own": return cmd_own(arg[1])
    if c == "sens": return cmd_sens(arg[1])
    if c == "oblique": return cmd_oblique(arg[1])
    if c == "lognorm": return cmd_lognorm(arg[1])
    if c == "tailh3": return cmd_tailh3(arg[1])
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
