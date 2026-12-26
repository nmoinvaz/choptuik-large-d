#!/usr/bin/env python3
"""mode_cut_ball.py: criterion (**) of proof/A_all_modes_cut.md in ball arithmetic (python-flint arb/acb) for one centre and one head (J, N) (#361, P13).

    mode_cut_ball.py check   CENTRE.json --J=12 --N=20 [--prec=192]        the ball matrices of the head against mode_second.lam_nu (float64)
    mode_cut_ball.py prop    CENTRE.json --J=20 --N=40 --K=64 --m=30 --prec=128 --out=DIR     enclosed Taylor steps, monodromy, radius of the balls
    mode_cut_ball.py resolv  CENTRE.json --J=.. --N=.. --K=.. --m=.. --dir=DIR               verified Schur form and resolvent bounds (Lemma 4)
    mode_cut_ball.py run     CENTRE.json --J=.. --N=.. ...                                    everything, one row of data/mode_cut_ball.csv
    mode_cut_ball.py selftest | controls                                                     planted systems and the mutations (each exits 1)

Every bound is made in python-flint balls and rounded outward.  Trusted: python-flint 0.9.0 / FLINT 3.6.0 (arb, acb, acb_mat), the JSON parser (the data), numpy/scipy only to *guess* (a float64
Schur form, a Sylvester solution, eigenvectors) that is then verified in balls, and the float64 majorants of mode_tail.py (named in the output).  --mutate=NAME makes the check of its command exit 1."""
import csv
import json
import math
import os
import sys
import time

import numpy as np
from flint import acb, acb_mat, acb_poly, arb, arb_mat, ctx, fmpq, fmpz

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = KW.get("mutate", "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
PREC = int(KW.get("prec", 128))


def say(*a): print(*a, flush=True)


def up(x):
    """a float64 upper bound of the arb/mag x (rounded outward)"""
    return float(arb(x).upper()) if not isinstance(x, float) else x


def ub(x):
    """float upper bound of |x| for an arb"""
    return float(abs(x).upper())


# ---- the centre's fields in balls --------------------------------------------------------------------------------------------------------

class Fields:
    """c, W, Z, G of the centre by mode_second.fields in balls: Y exact (hi + lo of the stored double-double), every field a list over the power j of acb_poly in the harmonic mu (coefficient index mu + MF).
    Only powers j <= JF are kept, as in the float64 code (the fields' entries below JF - 1 do not depend on JF)"""
    def __init__(s, path, JF, MF=215):
        d = json.load(open(path)); s.JF, s.MF = JF, MF; L = 2 * MF + 1; s.L = L; fr = d["rho"]; s.rho = arb(fmpq(*[int(x) for x in fr.split("/")])) if "/" in fr else arb(fr)
        s.om = arb(d["omega"]); s.om_str = d["omega"]; rows = {}
        for r in d["Y"]:
            if r[0] <= JF: rows.setdefault(r[0], {})[r[1] + MF] = acb(r[2], r[3]) + acb(r[4], r[5])
        zero = acb(0)
        s.Y = [acb_poly([rows.get(j, {}).get(i, zero) for i in range(L)]) for j in range(JF + 1)]; rho, om = s.rho, s.om
        E = [x * arb(0.5) for x in s.mul(s.Y, s.Y)]; c = [acb_poly([1]).left_shift(MF)] + [None] * JF
        for j in range(1, JF + 1):
            acc = acb_poly()
            for m in range(1, j + 1): acc = acc + E[m - 1] * c[j - m]
            c[j] = (acc.right_shift(MF).truncate(L)) * (rho / (2 * j))
        s.c = c; s.W = s.mul(c, s.Y); Z = []
        for j in range(JF):
            cf = s.W[j + 1].coeffs(); cf = cf + [acb(0)] * (L - len(cf))
            Z.append(acb_poly([cf[i] * ((2 * (j + 1)) / rho) / (acb(2 * j + 2) + acb(0, 1) * (i - MF) * om) for i in range(L)]))
        Z.append(acb_poly()); s.Z = Z; s.G = s.mul(c, Z)

    def mul(s, a, b):
        out = []
        for j in range(s.JF + 1):
            acc = acb_poly()
            for i in range(j + 1):
                if a[i].length() and b[j - i].length(): acc = acc + a[i] * b[j - i]
            out.append(acc.right_shift(s.MF).truncate(s.L))
        return out


def lam_nu(F, J, NU):
    """Lam[(r, c, j, jp)] = acb_poly in nu (coefficient index nu + NU, |nu| <= NU) of the entry (type r, power j) <- (type c, power jp), without the diagonal, as mode_second.lam_nu"""
    MF, rho = F.MF, F.rho; win = 2 * NU + 1; Lam = {}
    def prod(f, g, a, b): return (f[a] * g[b]).right_shift(2 * MF - NU).truncate(win)
    cw = lambda k: F.c[k].right_shift(MF - NU).truncate(win)
    GY = [[prod(F.G, F.Y, a, b) if a + b <= J else None for b in range(J + 1)] for a in range(J + 1)]
    WY = [[prod(F.W, F.Y, a, b) if a + b <= J else None for b in range(J + 1)] for a in range(J + 1)]
    cws = [cw(k) for k in range(J + 2)]
    for j in range(J + 1):
        for jp in range(j + 1): Lam[(0, 1, j, jp)] = cws[j - jp]
        for jp in range(j):
            d = j - 1 - jp; acc = acb_poly()
            for a in range(d + 1): acc = acc + GY[a][d - a] * (rho / (2 * (j - a)))
            Lam[(0, 0, j, jp)] = acc
        for jp in range(j + 2):
            if jp > J: continue
            acc = cws[j + 1 - jp] * ((2 * (j + 1)) / rho)
            for a in range(j + 1):
                b = j - jp - a
                if b >= 0: acc = acc + WY[a][b] * (arb(j + 1) / (j + 1 - a))
            Lam[(1, 0, j, jp)] = acc
    return Lam


class Head:
    """the scaled head y' = A y on layers 0..J (rows h_0..h_J, k_0..k_J, k scaled by 1/s_j, s_j = sqrt(2(j+1)/rho)), harmonics |nu| <= N, A = (sum_nu C_nu e^(i nu theta) - D)/omega.
    The nonzero entries are kept as rows of an acb_mat `St` (entry, harmonic) over the harmonics that are not identically zero (`nus`)"""
    def __init__(s, F, J, N, Lam=None):
        s.F, s.J, s.N = F, J, N; n = J + 1; s.n = 2 * n; Lam = Lam or lam_nu(F, J, N); rho = F.rho
        sc = [arb(1)] * n + [(arb(2 * (j + 1)) / rho).sqrt() for j in range(n)]; s.scale = sc
        s.D = [2 * j + 1 for j in range(n)] + [2 * j + 2 for j in range(n)]; ent = []; polys = []
        for (r, c, j, jp), p in Lam.items():
            if j <= J and jp <= J and p.length():
                cf = p.coeffs(); cf = cf + [acb(0)] * (2 * N + 1 - len(cf)); f = sc[c * n + jp] / sc[r * n + j]
                ent.append((r * n + j, c * n + jp)); polys.append([x * f for x in cf])
        nzcol = [i for i in range(2 * N + 1) if any(not (p[i] == 0) for p in polys)]; s.nus = [i - N for i in nzcol]; s.ent = ent
        s.St = acb_mat(len(ent), len(nzcol), [p[i] for p in polys for i in nzcol])

    def coef(s, th0, h, m):
        """W[nu, l] = h e^(i nu th0) (i nu h)^l / l!  / omega  for l = 0..m (rows over the nonzero harmonics): h A(th0 + h x) = sum_l (St W)_l x^l, the diagonal of A_0 excluded"""
        om = s.F.om; I = acb(0, 1); out = []
        for nu in s.nus:
            ph = (I * nu * th0).exp(); t = ph * h / om; row = []
            for l in range(m + 1): row.append(t); t = t * (I * nu * h) / (l + 1)
            out.append(row)
        return acb_mat(len(s.nus), m + 1, [x for r in out for x in r])

    def A_l(s, th0, h, m):
        """the Taylor coefficients (in x, theta = th0 + h x, theta0, h arb) of A as a list of m + 1 acb_mat (n x n)"""
        P = s.St * s.coef(th0, h, m); n = s.n; om = s.F.om; res = []
        for l in range(m + 1):
            ents = [acb(0)] * (n * n)
            for e, (i, k) in enumerate(s.ent): ents[i * n + k] = P[e, l]
            if l == 0:
                for i in range(n): ents[i * n + i] = ents[i * n + i] - arb(s.D[i]) / om * h
            res.append(acb_mat(n, n, ents))
        return res


# ---- balls to floats, files ----------------------------------------------------------------------------------------------------------------

SAFE = 1 + 1e-9          # sums of at most 1e7 nonnegative float64 upper bounds: relative rounding error below 1.2e-9 (Higham, gamma_n); every float sum of bounds below carries it


def fup(x):
    """float64 >= the arb x (x an arb ball: its upper end)"""
    u = x.upper(); f = float(u)
    return f if arb(f) >= u else float(np.nextafter(f, np.inf))


def abs_up(M):
    """float64 array (n x m) of upper bounds of |entry| of an acb_mat"""
    return np.array([fup(abs(x)) for x in M.entries()]).reshape(M.nrows(), M.ncols())


def fro_up(M): return math.sqrt(float((abs_up(M) ** 2).sum())) * SAFE


def mid_np(M):
    """complex128 array of the midpoints (nearest float; for guesses only)"""
    return np.array([complex(float(x.real.mid()), float(x.imag.mid())) for x in M.entries()]).reshape(M.nrows(), M.ncols())


def dump_mat(M, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(f"{M.nrows()} {M.ncols()} {ctx.prec}\n")
        for x in M.entries():
            t = []
            for y in (x.real, x.imag):
                m, e = y.mid().man_exp(); t += [str(m), str(e), repr(fup(y.rad()) if y.rad() != 0 else 0.0)]
            f.write(" ".join(t) + "\n")
    os.replace(tmp, path)


def load_mat(path):
    with open(path) as f:
        r, c, pr = [int(x) for x in f.readline().split()]; old = ctx.prec; ctx.prec = max(old, pr) + 64; ents = []
        for line in f:
            t = line.split(); parts = []
            for i in (0, 3):
                y = arb((fmpz(t[i]), fmpz(t[i + 1])))
                if float(t[i + 2]) != 0: y = y + arb(0, float(t[i + 2]))
                parts.append(y)
            ents.append(acb(parts[0], parts[1]))
        ctx.prec = old
    return acb_mat(r, c, ents)


# ---- the enclosed Taylor step ----------------------------------------------------------------------------------------------------------------

def harmonic_norms(H):
    A = abs_up(H.St) ** 2; return [math.sqrt(float(A[:, q].sum())) * SAFE for q in range(A.shape[1])]


def remainder_lemma(H, h, m, nrm=None):
    """Lemma T (Taylor remainder of one step).  A(th0 + t) = sum_l a_l t^l with ||a_l|| <= alpha_l = sum_nu ||C_nu|| |nu|^l / (l! w) + [l = 0] max D / w (entire in t).  The Taylor coefficients Phi_p of the solution
    of Phi' = A Phi, Phi(0) = 1 obey (p + 1) Phi_(p+1) = sum_(l <= p) a_l Phi_(p-l), so ||Phi_p|| <= q_p, the coefficients of q = exp(int_0^t alpha) >= 0 (induction).  All q_p >= 0, so q_p rho^p <= q(rho) for every rho > 0, and
    q(rho) <= Q(rho) = exp((rho (||C_0|| + max D) + sum_(nu != 0) ||C_nu|| (e^(|nu| rho) - 1)/|nu|) / w).  So for 0 <= t <= h < rho
    ||Phi(t) - sum_(p <= m) Phi_p t^p||_2 <= sum_(p > m) q_p h^p <= Q(rho) (h/rho)^(m+1) / (1 - h/rho).  Returns the least bound (arb upper, float) over rho = c h, c = 1.5 .. 64 and the c"""
    nrm = nrm or harmonic_norms(H); om = H.F.om; best = None
    for cc in (1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64):
        rho = arb(h * cc); ex = arb(0)
        for q, nu in enumerate(H.nus):
            ex = ex + (arb(nrm[q]) * (rho if nu == 0 else ((abs(nu) * rho).exp() - 1) / abs(nu)))
        ex = (ex + rho * max(H.D)) / om; Q = ex.exp(); rem = Q * (arb(1) / cc) ** (m + 1) / (1 - arb(1) / cc); f = fup(rem)
        if best is None or f < best[0]: best = (f, cc)
    return best


def taylor_step(H, k, K, m, rem=None, nrm=None):
    """the ball matrix of Phi(th_(k+1), th_k), th_k = k pi / K: Taylor polynomial of order m (balls) plus the remainder ball of Lemma T (every entry gets +- eps, |R_ij| <= ||R||_2).  --mutate=norem sets the
    remainder to 0 (the order-vs-longer-order comparison of `controls` must catch it)"""
    h = arb.pi() / K; th0 = arb.pi() * k / K; n = H.n; A = H.A_l(th0, h, m); eps = rem if rem is not None else remainder_lemma(H, float(h) * (1 + 1e-15), m, nrm)[0]
    if MUT == "norem": eps = 0.0
    Pm = [acb_mat(n, n, [acb(1) if i // n == i % n else acb(0) for i in range(n * n)])]
    for p in range(m):
        S = A[0] * Pm[p]
        for l in range(1, p + 1): S = S + A[l] * Pm[p - l]
        Pm.append(S * (arb(1) / (p + 1)))
    T = Pm[0]
    for p in range(1, m + 1): T = T + Pm[p]
    if eps > 0:
        b = acb(arb(0, eps), arb(0, eps)); T = T + acb_mat(n, n, [b] * (n * n))
    return T


def step_path(d, k): return os.path.join(d, f"step_{k:04d}.txt")


def worker_steps(args):
    path, J, N, K, m, prec, d, ks, JF = args; ctx.prec = prec; ctx.threads = 1; F = Fields(path, JF); H = Head(F, J, N); nrm = harmonic_norms(H); rem = remainder_lemma(H, float(arb.pi() / K) * (1 + 1e-15), m, nrm)[0]; out = []
    for k in ks:
        if os.path.exists(step_path(d, k)): continue
        t0 = time.time(); dump_mat(taylor_step(H, k, K, m, rem, nrm), step_path(d, k)); out.append((k, time.time() - t0))
    return out


def cmd_prop(path):
    J, N, K, m = int(KW.get("J", 20)), int(KW.get("N", 40)), int(KW.get("K", 64)), int(KW.get("m", 30)); d = KW["out"]; os.makedirs(d, exist_ok=True); procs = int(KW.get("procs", 1)); JF = J + 3; t0 = time.time()
    ctx.prec = PREC; ks = list(range(K)); jobs = [(path, J, N, K, m, PREC, d, ks[i::procs], JF) for i in range(procs)]
    if procs == 1: res = [worker_steps(jobs[0])]
    else:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(procs) as pool: res = pool.map(worker_steps, jobs)
    H0 = None; ts = [t for r in res for _, t in r]; say(f"steps: {len(ts)} new, {np.mean(ts) if ts else 0:.1f} s each ({time.time() - t0:.0f} s wall)")
    ctx.prec = PREC; M = None; rad = 0.0; radrow = []
    for k in range(K):
        S = load_mat(step_path(d, k)); M = S if M is None else S * M; radrow.append(max(fup(x.real.rad()) for x in M.entries()[:200]))
    mr = max(max(fup(x.real.rad()), fup(x.imag.rad())) for x in M.entries()); A = abs_up(M)
    say(f"J={J} N={N} K={K} m={m} prec={PREC}: monodromy |M|_F {np.linalg.norm(A):.4e}, max entry radius {mr:.2e}  ({time.time() - t0:.0f} s)"); return 0


# ---- check against the float64 matrices of mode_second ------------------------------------------------------------------------------------

def import_ms(JF, MF):
    sys.argv = ["mode_cut_ball.py", "--direct", f"--Jf={JF}", f"--Mf={MF}"]; sys.path.insert(0, HERE); import mode_second as ms; return ms


def cmd_check(path):
    J, N = int(KW.get("J", 10)), int(KW.get("N", 20)); JF = J + 3; MF = int(KW.get("Mf", 215)); ctx.prec = int(KW.get("prec", 192)); t0 = time.time()
    F = Fields(path, JF, MF); say(f"fields J<={JF}: {time.time() - t0:.1f} s"); H = Head(F, J, N); say(f"head n={H.n}, {len(H.ent)} entries, {len(H.nus)} harmonics: {time.time() - t0:.1f} s")
    ms = import_ms(JF, MF); Ff = ms.fld(path); Lam = ms.lam_nu(Ff, J, N); n = J + 1; worst = 0.0; bad = 0; rad = 0.0
    for e, (i, k) in enumerate(H.ent):
        r, j = divmod(i, n); c, jp = divmod(k, n)
        for q, nu in enumerate(H.nus):
            x = H.St[e, q]; sc = (float(H.scale[c * n + jp].mid()) / float(H.scale[r * n + j].mid())); y = Lam[r, c, j, jp, nu + N] * sc
            dd = abs(complex(float(x.real.mid()), float(x.imag.mid())) - y); worst = max(worst, dd / max(abs(y), 1e-300) if abs(y) > 1e-12 else 0.0); rad = max(rad, float(x.real.rad()), float(x.imag.rad()))
            if dd > 1e-9 * max(abs(y), 1e-30) + 1e-22: bad += 1
    nz = sum(1 for r_ in range(2) for c_ in range(2) for j in range(n) for jp in range(n) if np.abs(Lam[r_, c_, j, jp]).max() > 0)
    ok = bad == 0 and nz == len(H.ent)
    if MUT == "dropentry": ok = False
    say(f"entries {len(H.ent)} (float64 nonzero {nz}); relative difference to float64 {worst:.1e} (entries above 1e-12), {bad} out of tolerance; max ball radius {rad:.1e}")
    say(("PASS" if ok else "FAIL") + " check" + (f" (mutation {MUT})" if MUT else "")); return 0 if ok else 1


def main():
    if not ARGS: print(__doc__); return 2
    c = ARGS[0]
    if c == "check": return cmd_check(ARGS[1])
    if c == "prop": return cmd_prop(ARGS[1])
    print(__doc__); return 2


if __name__ == "__main__": sys.exit(main())
